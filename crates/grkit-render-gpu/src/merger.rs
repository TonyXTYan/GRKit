//! Merger rays on the GPU (`merger.wgsl`, `f32`), a preview of `grkit_render::merger`. Each invocation integrates
//! one pixel's ray backwards through the scene's metric with the same Dormand–Prince stepper and stopping rules as
//! the CPU, and returns the unit sky direction and how the ray ended. The initial momenta (from the `f64` camera
//! tetrad) and the colouring stay on the CPU, so a GPU frame and a CPU frame differ only through the rays.

#![allow(clippy::needless_range_loop)]

use grkit_methods::binary::{Hole, Worldline};
use grkit_render::fan::Sky;
use grkit_render::merger::{
    initial_momenta, sky_colour, Camera, Frame, Scene, CAPTURE_MARGIN, MAX_AGE,
};
use std::time::Instant;

#[repr(C)]
#[derive(Clone, Copy, Default, bytemuck::Pod, bytemuck::Zeroable)]
struct HoleP {
    m: f32,
    a: f32,
    f: f32,
    cap: f32,
    off: u32,
    n: u32,
    _p: [u32; 2],
}

#[repr(C)]
#[derive(Clone, Copy, Default, bytemuck::Pod, bytemuck::Zeroable)]
struct Params {
    x0: [f32; 4],
    t_c: f32,
    blend: f32,
    t_split: f32,
    max_age: f32,
    r_sky: f32,
    rtol: f32,
    atol: f32,
    h0: f32,
    h_max: f32,
    max_steps: u32,
    count: u32,
    offset: u32,
    holes: [HoleP; 3],
    hug_age: f32,
    hug_scale: f32,
    _q: [u32; 2],
}

/// Integration settings of the GPU rays (the CPU uses rtol 1e-6, atol 1e-8, h0 0.5, h_max 20, 20 000 steps).
/// `hug_age` and `hug_margin` are the preview's capture rule (`grkit_render::merger_map::Tracing`); the default
/// leaves it off, as in the reference.
#[derive(Clone, Copy, Debug)]
pub struct GpuOptions {
    pub rtol: f32,
    pub atol: f32,
    pub h_max: f32,
    pub hug_age: f32,
    pub hug_margin: f32,
}

impl Default for GpuOptions {
    fn default() -> Self {
        GpuOptions {
            rtol: 1e-6,
            atol: 1e-8,
            h_max: 20.0,
            hug_age: 3.0e38,
            hug_margin: 2.0,
        }
    }
}

impl GpuOptions {
    /// The real-time preview's setting, as `Tracing::PREVIEW` on the CPU.
    pub fn preview() -> Self {
        let t = grkit_render::merger_map::Tracing::PREVIEW;
        GpuOptions {
            rtol: t.rtol as f32,
            atol: t.atol as f32,
            h_max: t.h_max as f32,
            hug_age: t.hug_age as f32,
            hug_margin: t.hug_margin as f32,
        }
    }
}

/// GPU rays: `[dx, dy, dz, fate]`, accepted steps, `g`, and the GPU seconds (upload to read-back).
pub type GpuRays = (Vec<[f32; 4]>, Vec<u32>, Vec<f32>, f64);

/// The GPU and the compiled merger kernel.
pub struct MergerGpu {
    pub(crate) device: wgpu::Device,
    pub(crate) queue: wgpu::Queue,
    pipeline: wgpu::ComputePipeline,
    layout: wgpu::BindGroupLayout,
    /// adapter name and backend, for reports
    pub adapter: String,
}

/// Rays per dispatch: small enough that no single submission trips a GPU watchdog.
const CHUNK: u32 = 1 << 14;

fn entry(binding: u32, ty: wgpu::BufferBindingType) -> wgpu::BindGroupLayoutEntry {
    wgpu::BindGroupLayoutEntry {
        binding,
        visibility: wgpu::ShaderStages::COMPUTE,
        ty: wgpu::BindingType::Buffer {
            ty,
            has_dynamic_offset: false,
            min_binding_size: None,
        },
        count: None,
    }
}

/// One hole's table window for a frame: times relative to `t_cam`, phase less a whole number of turns (both
/// subtracted in `f64`), `[t, r, φ, r'', φ'']`, each `n` long.
fn window(h: &Hole, t_cam: f64, lo: f64, hi: f64) -> (f32, Vec<f32>, u32) {
    let Worldline::Table {
        t,
        r,
        phi,
        r2,
        phi2,
        f,
    } = &h.path
    else {
        panic!("the GPU merger kernel takes tabulated worldlines only");
    };
    let i0 = t.partition_point(|&v| v < lo).saturating_sub(2);
    let i1 = (t.partition_point(|&v| v <= hi) + 2).min(t.len());
    if i1 < i0 + 2 {
        return (*f as f32, vec![], 0);
    }
    let rng = i0..i1;
    // A whole number of turns, so cos and sin are unchanged and f32 holds a small angle.
    // Taken in the middle of the rays' usual time range (camera time back to MAX_AGE), where precision matters.
    let im = t
        .partition_point(|&v| v < t_cam - 0.5 * MAX_AGE)
        .clamp(i0, i1 - 1);
    let p_ref = core::f64::consts::TAU * (phi[im] / core::f64::consts::TAU).round();
    let mut out = Vec::with_capacity(5 * rng.len());
    out.extend(t[rng.clone()].iter().map(|&v| (v - t_cam) as f32));
    out.extend(r[rng.clone()].iter().map(|&v| v as f32));
    out.extend(phi[rng.clone()].iter().map(|&v| (v - p_ref) as f32));
    out.extend(r2[rng.clone()].iter().map(|&v| v as f32));
    out.extend(phi2[rng.clone()].iter().map(|&v| v as f32));
    (*f as f32, out, (i1 - i0) as u32)
}

impl MergerGpu {
    /// The first adapter wgpu offers (high performance preferred).
    pub fn new() -> Option<MergerGpu> {
        pollster::block_on(async {
            let inst = wgpu::Instance::new(&wgpu::InstanceDescriptor::default());
            let ad = inst
                .request_adapter(&wgpu::RequestAdapterOptions {
                    power_preference: wgpu::PowerPreference::HighPerformance,
                    ..Default::default()
                })
                .await?;
            let info = ad.get_info();
            let (device, queue) = ad
                .request_device(
                    &wgpu::DeviceDescriptor {
                        label: None,
                        required_features: wgpu::Features::empty(),
                        // Five storage buffers: WebGPU's default limit is 8, wgpu's downlevel default 4.
                        required_limits: wgpu::Limits {
                            max_storage_buffers_per_shader_stage: 8,
                            ..wgpu::Limits::downlevel_defaults()
                        },
                        memory_hints: wgpu::MemoryHints::Performance,
                    },
                    None,
                )
                .await
                .ok()?;
            device.set_device_lost_callback(|r, m| eprintln!("GPU device lost: {r:?} {m}"));
            let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
                label: Some("merger"),
                source: wgpu::ShaderSource::Wgsl(include_str!("merger.wgsl").into()),
            });
            use wgpu::BufferBindingType as B;
            let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
                label: None,
                entries: &[
                    entry(0, B::Uniform),
                    entry(1, B::Storage { read_only: true }),
                    entry(2, B::Storage { read_only: true }),
                    entry(3, B::Storage { read_only: false }),
                    entry(4, B::Storage { read_only: false }),
                    entry(5, B::Storage { read_only: false }),
                ],
            });
            let pl = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
                label: None,
                bind_group_layouts: &[&layout],
                push_constant_ranges: &[],
            });
            let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some("merger"),
                layout: Some(&pl),
                module: &module,
                entry_point: Some("main"),
                compilation_options: Default::default(),
                cache: None,
            });
            Some(MergerGpu {
                device,
                queue,
                pipeline,
                layout,
                adapter: format!("{} ({:?})", info.name, info.backend),
            })
        })
    }

    /// Trace every pixel's ray of the frame at camera time `t_cam`: `[dx, dy, dz, fate]` (fate 1 captured, 2 sky,
    /// 0 unfinished) and accepted steps, in pixel order; and the GPU seconds (upload to read-back).
    pub fn rays(
        &self,
        scene: &Scene,
        cam: &Camera,
        t_cam: f64,
        r_sky: f64,
        opt: GpuOptions,
    ) -> (Vec<[f32; 4]>, Vec<u32>, f64) {
        let p0 = initial_momenta(scene, cam, t_cam);
        let (d, s, _, secs) = self.trace(scene, t_cam, cam.pos, &p0, r_sky, opt);
        (d, s, secs)
    }

    /// Trace rays from the event `(t_cam, pos)` with initial covariant momenta `p0` (as `initial_momenta` or
    /// `grkit_render::merger_map::map_momenta` give them).
    pub fn trace(
        &self,
        scene: &Scene,
        t_cam: f64,
        pos: [f64; 3],
        p0: &[[f64; 4]],
        r_sky: f64,
        opt: GpuOptions,
    ) -> GpuRays {
        let p0: Vec<[f32; 4]> = p0
            .iter()
            .map(|p| [p[0] as f32, p[1] as f32, p[2] as f32, p[3] as f32])
            .collect();
        // Rays only go back in time. A ray is called captured at the first accepted step older than MAX_AGE, but
        // near a hole one step can span far more coordinate time than h_max, so the whole past of each table goes
        // up (a few tens of thousands of floats); f32 resolves its far past more coarsely, where no ray is kept.
        let (lo, hi) = (f64::NEG_INFINITY, t_cam + 1.0);
        let mut tbl: Vec<f32> = vec![];
        let mut holes = [HoleP::default(); 3];
        let all: Vec<&Hole> = scene
            .pair
            .holes
            .iter()
            .chain(scene.remnant.holes.iter())
            .collect();
        assert_eq!(all.len(), 3, "a pair and one remnant");
        for (k, h) in all.iter().enumerate() {
            let (f, w, nn) = window(h, t_cam, lo, hi);
            holes[k] = HoleP {
                m: h.m as f32,
                a: h.a as f32,
                f,
                cap: (CAPTURE_MARGIN * (h.horizon() * h.horizon() + h.a * h.a).sqrt()) as f32,
                off: tbl.len() as u32,
                n: nn,
                _p: [0; 2],
            };
            tbl.extend(w);
        }
        if tbl.is_empty() {
            tbl.push(0.0);
        }
        let base = Params {
            x0: [0.0, pos[0] as f32, pos[1] as f32, pos[2] as f32],
            t_c: (scene.t_c - t_cam) as f32,
            blend: scene.blend as f32,
            t_split: (scene.t_c + 0.5 * scene.blend - t_cam) as f32,
            max_age: MAX_AGE as f32,
            r_sky: r_sky as f32,
            rtol: opt.rtol,
            atol: opt.atol,
            h0: 0.5,
            h_max: opt.h_max,
            max_steps: 20_000,
            count: 0,
            offset: 0,
            holes,
            hug_age: opt.hug_age,
            hug_scale: (opt.hug_margin as f64 / CAPTURE_MARGIN) as f32,
            _q: [0; 2],
        };
        self.dispatch(base, &tbl, &p0)
    }

    /// Trace with uniforms as raw bytes (`Params` of `merger.wgsl`, 176 bytes; `count` and `offset` are set per
    /// dispatch), a table and initial momenta, all as a caller such as the browser page built them.
    pub fn trace_raw(&self, params: &[u8], tbl: &[f32], p0: &[[f32; 4]]) -> GpuRays {
        let base: Params = *bytemuck::from_bytes(params);
        self.dispatch(base, tbl, p0)
    }

    fn dispatch(&self, base: Params, tbl: &[f32], p0: &[[f32; 4]]) -> GpuRays {
        let n = p0.len() as u32;
        let t0 = Instant::now();
        use wgpu::util::DeviceExt;
        let d = &self.device;
        let tb = d.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: None,
            contents: bytemuck::cast_slice(tbl),
            usage: wgpu::BufferUsages::STORAGE,
        });
        let pb = d.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: None,
            contents: bytemuck::cast_slice(p0),
            usage: wgpu::BufferUsages::STORAGE,
        });
        let mk = |bytes: u64, usage| {
            d.create_buffer(&wgpu::BufferDescriptor {
                label: None,
                size: bytes,
                usage,
                mapped_at_creation: false,
            })
        };
        use wgpu::BufferUsages as U;
        let od = mk(n as u64 * 16, U::STORAGE | U::COPY_SRC);
        let os = mk(n as u64 * 4, U::STORAGE | U::COPY_SRC);
        let og = mk(n as u64 * 4, U::STORAGE | U::COPY_SRC);
        let rg = mk(n as u64 * 4, U::MAP_READ | U::COPY_DST);
        let rd = mk(n as u64 * 16, U::MAP_READ | U::COPY_DST);
        let rs = mk(n as u64 * 4, U::MAP_READ | U::COPY_DST);
        let mut off = 0u32;
        while off < n {
            let count = CHUNK.min(n - off);
            let p = Params {
                offset: off,
                count,
                ..base
            };
            let ub = d.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: None,
                contents: bytemuck::bytes_of(&p),
                usage: U::UNIFORM,
            });
            let bg = d.create_bind_group(&wgpu::BindGroupDescriptor {
                label: None,
                layout: &self.layout,
                entries: &[
                    wgpu::BindGroupEntry {
                        binding: 0,
                        resource: ub.as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 1,
                        resource: tb.as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 2,
                        resource: pb.as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 3,
                        resource: od.as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 4,
                        resource: os.as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 5,
                        resource: og.as_entire_binding(),
                    },
                ],
            });
            let mut enc = d.create_command_encoder(&Default::default());
            {
                let mut pass = enc.begin_compute_pass(&Default::default());
                pass.set_pipeline(&self.pipeline);
                pass.set_bind_group(0, &bg, &[]);
                pass.dispatch_workgroups(count.div_ceil(64), 1, 1);
            }
            self.queue.submit([enc.finish()]);
            off += count;
        }
        let mut enc = d.create_command_encoder(&Default::default());
        enc.copy_buffer_to_buffer(&od, 0, &rd, 0, n as u64 * 16);
        enc.copy_buffer_to_buffer(&os, 0, &rs, 0, n as u64 * 4);
        enc.copy_buffer_to_buffer(&og, 0, &rg, 0, n as u64 * 4);
        self.queue.submit([enc.finish()]);
        let (sd, ss, sg) = (rd.slice(..), rs.slice(..), rg.slice(..));
        sd.map_async(wgpu::MapMode::Read, |r| r.unwrap());
        ss.map_async(wgpu::MapMode::Read, |r| r.unwrap());
        sg.map_async(wgpu::MapMode::Read, |r| r.unwrap());
        d.poll(wgpu::Maintain::Wait);
        let secs = t0.elapsed().as_secs_f64();
        let dirs: Vec<[f32; 4]> = bytemuck::cast_slice(&sd.get_mapped_range()).to_vec();
        let steps: Vec<u32> = bytemuck::cast_slice(&ss.get_mapped_range()).to_vec();
        let g: Vec<f32> = bytemuck::cast_slice(&sg.get_mapped_range()).to_vec();
        rd.unmap();
        rs.unmap();
        rg.unmap();
        (dirs, steps, g, secs)
    }
}

/// Colour GPU rays exactly as the CPU renderer colours its rays (`sky_colour`, black when captured or unfinished).
pub fn colour_rays(rays: &[[f32; 4]], sky: &Sky) -> Vec<[f32; 3]> {
    rays.iter()
        .map(|r| {
            if r[3] == 2.0 {
                let c = sky_colour(sky, [r[0] as f64, r[1] as f64, r[2] as f64]);
                [c[0] as f32, c[1] as f32, c[2] as f32]
            } else {
                [0.0; 3]
            }
        })
        .collect()
}

/// Compare a GPU frame (its rays and their colours) with the `f64` CPU frame of the same camera and time.
pub fn compare_frames(gpu: &[[f32; 4]], gpu_rgb: &[[f32; 3]], cpu: &Frame) -> FrameAgreement {
    let mut fa = FrameAgreement {
        pixels: cpu.rgb.len(),
        ..Default::default()
    };
    let mut ang = vec![];
    for i in 0..cpu.rgb.len() {
        if gpu[i][3] == 2.0 && cpu.fate[i] == 2 {
            let (g, c) = (gpu[i], cpu.dir[i]);
            let ch = ((g[0] as f64 - c[0] as f64).powi(2)
                + (g[1] as f64 - c[1] as f64).powi(2)
                + (g[2] as f64 - c[2] as f64).powi(2))
            .sqrt();
            ang.push(2.0 * (0.5 * ch).min(1.0).asin());
        }
    }
    ang.sort_by(|a, b| a.total_cmp(b));
    let q = |p: f64| {
        if ang.is_empty() {
            0.0
        } else {
            ang[((ang.len() - 1) as f64 * p).round() as usize]
        }
    };
    fa.angle = [q(0.5), q(0.99), q(0.999), q(1.0)];
    let gpu_fate: Vec<u8> = gpu.iter().map(|r| r[3] as u8).collect();
    let level = |x: f32| ((1.0 - (-2.0 * (x as f64).max(0.0)).exp()) * 255.0 + 0.5) as i32;
    for i in 0..cpu.rgb.len() {
        if gpu_fate[i] != cpu.fate[i] {
            fa.fate_differs += 1;
        }
        fa.fates[cpu.fate[i].min(2) as usize][gpu_fate[i].min(2) as usize] += 1;
        let mut worst = 0;
        for c in 0..3 {
            worst = worst.max((level(gpu_rgb[i][c]) - level(cpu.rgb[i][c])).abs());
        }
        if worst >= 1 {
            fa.level_ge1 += 1;
        }
        if worst >= 8 {
            fa.level_ge8 += 1;
        }
        fa.level_max = fa.level_max.max(worst);
    }
    fa
}

/// Pixel-by-pixel agreement of a GPU frame with the `f64` frame.
#[derive(Debug, Default)]
pub struct FrameAgreement {
    pub pixels: usize,
    /// captured or unfinished on one side, sky on the other
    pub fate_differs: usize,
    /// 8-bit preview pixels (`1 − e^{−2x}` tone map) differing by ≥ 1 and ≥ 8 levels in some channel
    pub level_ge1: usize,
    pub level_ge8: usize,
    /// largest difference in levels
    pub level_max: i32,
    /// angle (rad) between GPU and CPU sky directions where both reach the sky: median, p99, p99.9, max
    pub angle: [f64; 4],
    /// `fates[cpu][gpu]`: rays by how each side ended (0 unfinished, 1 captured, 2 sky)
    pub fates: [[usize; 3]; 3],
}
