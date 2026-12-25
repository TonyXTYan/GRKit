//! Kerr pixel rays on the GPU (wgpu compute, WGSL, `f32`): a port of `grkit_render::kerr`'s closed forms.
//!
//! The GPU traces every (sub)pixel ray and returns, per ray, the unit sky direction and the image order
//! (`−1` captured). Colouring, subpixel averaging and the order cap stay on the CPU and reuse
//! `grkit_render::fan::Sky`, so a GPU frame and a CPU frame differ only through the rays. The `f64` CPU renderer
//! is the oracle: [`compare`] measures the GPU against it ray by ray. Unboosted cameras only (`beta = 0`).

pub mod exotic;
pub mod merger;
pub mod merger_view;

use grkit_render::kerr::ray::{trace, Fate, Hole, Station};
use grkit_render::kerr::render::{KerrCam, NF};
use std::time::Instant;

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Params {
    a: f32,
    rp: f32,
    ro: f32,
    uo: f32,
    so: f32,
    alpha: f32,
    omega: f32,
    varpi: f32,
    sig: f32,
    f: f32,
    aspect: f32,
    offset: u32,
    w: u32,
    h: u32,
    ss: u32,
    count: u32,
    look: [f32; 4],
    up: [f32; 4],
    right: [f32; 4],
}

/// One GPU and the compiled Kerr kernel.
pub struct Gpu {
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::ComputePipeline,
    layout: wgpu::BindGroupLayout,
    /// adapter name and backend, for reports
    pub adapter: String,
}

/// Rays per dispatch: small enough that no single submission trips a GPU watchdog.
const CHUNK: u32 = 1 << 16;

impl Gpu {
    /// The first adapter wgpu offers (high performance preferred).
    pub fn new() -> Option<Gpu> {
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
                        required_limits: wgpu::Limits::downlevel_defaults(),
                        memory_hints: wgpu::MemoryHints::Performance,
                    },
                    None,
                )
                .await
                .ok()?;
            let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
                label: Some("kerr"),
                source: wgpu::ShaderSource::Wgsl(include_str!("kerr.wgsl").into()),
            });
            let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
                label: None,
                entries: &[
                    wgpu::BindGroupLayoutEntry {
                        binding: 0,
                        visibility: wgpu::ShaderStages::COMPUTE,
                        ty: wgpu::BindingType::Buffer {
                            ty: wgpu::BufferBindingType::Uniform,
                            has_dynamic_offset: false,
                            min_binding_size: None,
                        },
                        count: None,
                    },
                    wgpu::BindGroupLayoutEntry {
                        binding: 1,
                        visibility: wgpu::ShaderStages::COMPUTE,
                        ty: wgpu::BindingType::Buffer {
                            ty: wgpu::BufferBindingType::Storage { read_only: false },
                            has_dynamic_offset: false,
                            min_binding_size: None,
                        },
                        count: None,
                    },
                ],
            });
            let pl = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
                label: None,
                bind_group_layouts: &[&layout],
                push_constant_ranges: &[],
            });
            let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some("kerr"),
                layout: Some(&pl),
                module: &module,
                entry_point: Some("main"),
                compilation_options: Default::default(),
                cache: None,
            });
            Some(Gpu {
                device,
                queue,
                pipeline,
                layout,
                adapter: format!("{} ({:?})", info.name, info.backend),
            })
        })
    }

    /// Trace every (sub)pixel ray of `cam`: `[x, y, z, order]` per ray (order `−1` captured), rays in pixel order
    /// with each pixel's `ss²` subpixels together. Returns the rays and the GPU seconds (submit to read-back).
    pub fn rays(&self, cam: &KerrCam) -> (Vec<[f32; 4]>, f64) {
        assert!(
            cam.beta == [0.0; 3],
            "the GPU path handles unboosted cameras only"
        );
        let hole = Hole::new(cam.a);
        let st = Station::new(&hole, cam.r, cam.theta);
        let ss = cam.ss.max(1) as u32;
        let n = (cam.w * cam.h) as u32 * ss * ss;
        let (look, up, right) = basis(cam);
        let f = 1.0 / libm::tan(cam.fov_deg.to_radians() / 2.0) * (cam.w as f64 / cam.h as f64);
        let base = Params {
            a: cam.a as f32,
            rp: hole.rp as f32,
            ro: st.r as f32,
            uo: st.u as f32,
            so: st.s as f32,
            alpha: st.alpha() as f32,
            omega: st.omega() as f32,
            varpi: st.varpi() as f32,
            sig: st.sig() as f32,
            f: f as f32,
            aspect: (cam.w as f64 / cam.h as f64) as f32,
            offset: 0,
            w: cam.w as u32,
            h: cam.h as u32,
            ss,
            count: 0,
            look: [look[0] as f32, look[1] as f32, look[2] as f32, 0.0],
            up: [up[0] as f32, up[1] as f32, up[2] as f32, 0.0],
            right: [right[0] as f32, right[1] as f32, right[2] as f32, 0.0],
        };
        let bytes = n as u64 * 16;
        let out = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: None,
            size: bytes,
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
            mapped_at_creation: false,
        });
        let read = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: None,
            size: bytes,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let t0 = Instant::now();
        let mut off = 0u32;
        while off < n {
            let count = CHUNK.min(n - off);
            let p = Params {
                offset: off,
                count,
                ..base
            };
            let ubuf = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: None,
                size: std::mem::size_of::<Params>() as u64,
                usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            });
            self.queue.write_buffer(&ubuf, 0, bytemuck::bytes_of(&p));
            let bg = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: None,
                layout: &self.layout,
                entries: &[
                    wgpu::BindGroupEntry {
                        binding: 0,
                        resource: ubuf.as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 1,
                        resource: out.as_entire_binding(),
                    },
                ],
            });
            let mut enc = self.device.create_command_encoder(&Default::default());
            {
                let mut pass = enc.begin_compute_pass(&Default::default());
                pass.set_pipeline(&self.pipeline);
                pass.set_bind_group(0, &bg, &[]);
                pass.dispatch_workgroups(count.div_ceil(64), 1, 1);
            }
            self.queue.submit([enc.finish()]);
            off += count;
        }
        let mut enc = self.device.create_command_encoder(&Default::default());
        enc.copy_buffer_to_buffer(&out, 0, &read, 0, bytes);
        self.queue.submit([enc.finish()]);
        let slice = read.slice(..);
        slice.map_async(wgpu::MapMode::Read, |r| r.unwrap());
        self.device.poll(wgpu::Maintain::Wait);
        let secs = t0.elapsed().as_secs_f64();
        let v: Vec<[f32; 4]> = bytemuck::cast_slice(&slice.get_mapped_range()).to_vec();
        read.unmap();
        (v, secs)
    }
}

/// The camera's look, up and right vectors in `(r, θ, φ)` ZAMO components, exactly as `KerrCam::direction`.
fn basis(cam: &KerrCam) -> ([f64; 3], [f64; 3], [f64; 3]) {
    let (cy, sy, cp, sp) = (
        libm::cos(cam.yaw),
        libm::sin(cam.yaw),
        libm::cos(cam.pitch),
        libm::sin(cam.pitch),
    );
    (
        [-cy * cp, -sp, sy * cp],
        [cy * sp, -cp, -sy * sp],
        [sy, 0.0, cy],
    )
}

/// The same rays from the `f64` CPU renderer (the oracle), in the same layout.
pub fn rays_cpu(cam: &KerrCam) -> Vec<[f64; 4]> {
    use rayon::prelude::*;
    let hole = Hole::new(cam.a);
    let st = Station::new(&hole, cam.r, cam.theta);
    let ss = cam.ss.max(1);
    let aspect = cam.w as f64 / cam.h as f64;
    (0..cam.w * cam.h * ss * ss)
        .into_par_iter()
        .map(|id| {
            let (pix, sub) = (id / (ss * ss), id % (ss * ss));
            let (px, py, sx, sy) = (pix % cam.w, pix / cam.w, sub % ss, sub / ss);
            let fx = (px as f64 + (sx as f64 + 0.5) / ss as f64) / cam.w as f64;
            let fy = (py as f64 + (sy as f64 + 0.5) / ss as f64) / cam.h as f64;
            let d = cam.direction((2.0 * fx - 1.0) * aspect, 1.0 - 2.0 * fy);
            match trace(&hole, &st, d).0 {
                Fate::Captured => [0.0, 0.0, 0.0, -1.0],
                Fate::Sky { dir, order } => [dir[0], dir[1], dir[2], order as f64],
            }
        })
        .collect()
}

/// Colour a ray map into a frame exactly as `KerrCam::render` does (sky colour averaged over subpixels, rays
/// above `max_order` black, centre-ray order in the fourth float).
pub fn colour<T: Copy + Into<f64>>(
    cam: &KerrCam,
    rays: &[[T; 4]],
    sky: &grkit_render::fan::Sky,
) -> Vec<f32> {
    let ss = cam.ss.max(1);
    let mut data = vec![0f32; cam.w * cam.h * NF];
    for p in 0..cam.w * cam.h {
        let mut c = [0.0f64; 3];
        let mut order_c = -1.0f32;
        for s in 0..ss * ss {
            let r = rays[p * ss * ss + s];
            let (x, y, z, o): (f64, f64, f64, f64) =
                (r[0].into(), r[1].into(), r[2].into(), r[3].into());
            let centre = s == (ss / 2) * ss + ss / 2;
            if o < 0.0 {
                continue;
            }
            if o as u32 > cam.max_order {
                if centre {
                    order_c = -2.0;
                }
                continue;
            }
            if centre {
                order_c = o as f32;
            }
            let col = sky.colour([x, y, z]);
            c[0] += col[0];
            c[1] += col[1];
            c[2] += col[2];
        }
        let k = 1.0 / (ss * ss) as f64;
        data[p * NF] = (c[0] * k) as f32;
        data[p * NF + 1] = (c[1] * k) as f32;
        data[p * NF + 2] = (c[2] * k) as f32;
        data[p * NF + 3] = order_c;
    }
    data
}

/// Ray-by-ray agreement of a GPU ray map with the `f64` oracle.
#[derive(Debug, Default)]
pub struct Agreement {
    /// rays compared
    pub rays: usize,
    /// captured on one side, sky on the other
    pub fate_differs: usize,
    /// both reach the sky, different image order
    pub order_differs: usize,
    /// angle between the GPU and CPU sky directions over rays with the same fate and order (rad):
    /// median, 99th percentile, 99.9th percentile, maximum
    pub angle: [f64; 4],
    /// the same angle by CPU image order 0, 1, 2, 3+: (rays, maximum, 99th percentile)
    pub by_order: [(usize, f64, f64); 4],
}

/// Compare a GPU ray map with the oracle's.
pub fn compare(gpu: &[[f32; 4]], cpu: &[[f64; 4]]) -> Agreement {
    let mut ag = Agreement {
        rays: cpu.len(),
        ..Default::default()
    };
    let mut ang = Vec::new();
    let mut per: [Vec<f64>; 4] = Default::default();
    for (g, c) in gpu.iter().zip(cpu) {
        let (gc, cc) = (g[3] < 0.0, c[3] < 0.0);
        if gc != cc {
            ag.fate_differs += 1;
            continue;
        }
        if cc {
            continue;
        }
        if g[3] as f64 != c[3] {
            ag.order_differs += 1;
            continue;
        }
        let gv = [g[0] as f64, g[1] as f64, g[2] as f64];
        let gn = (gv[0] * gv[0] + gv[1] * gv[1] + gv[2] * gv[2]).sqrt();
        // angle via the chord, accurate for small angles
        let ch = ((gv[0] / gn - c[0]).powi(2)
            + (gv[1] / gn - c[1]).powi(2)
            + (gv[2] / gn - c[2]).powi(2))
        .sqrt();
        let a = 2.0 * libm::asin((0.5 * ch).min(1.0));
        ang.push(a);
        per[(c[3] as usize).min(3)].push(a);
    }
    let q = |v: &mut Vec<f64>, p: f64| -> f64 {
        if v.is_empty() {
            return 0.0;
        }
        v.sort_by(|a, b| a.total_cmp(b));
        v[((v.len() - 1) as f64 * p).round() as usize]
    };
    ag.angle = [
        q(&mut ang, 0.5),
        q(&mut ang, 0.99),
        q(&mut ang, 0.999),
        q(&mut ang, 1.0),
    ];
    for (i, v) in per.iter_mut().enumerate() {
        ag.by_order[i] = (v.len(), q(v, 1.0), q(v, 0.99));
    }
    ag
}
