//! The rays of `grkit-exotic` on the GPU, in `f32`: a white hole's and a warp bubble's. The viewing directions are
//! made in `f64` on the CPU, so a GPU picture and a CPU one differ through the rays alone. Previews only.

use grkit_exotic::bubble::{Eye, Flight};
use grkit_exotic::hole::{Inside, WhiteHole};
use grkit_exotic::{Fate, Hit};
use grkit_warp::Flow;
use std::time::Instant;
use wgpu::util::DeviceExt;

#[repr(C)]
#[derive(Clone, Copy, Default, bytemuck::Pod, bytemuck::Zeroable)]
struct Params {
    mode: u32,
    offset: u32,
    count: u32,
    natario: u32,
    q2: f32,
    r_eye: f32,
    root_a: f32,
    u_in: f32,
    fine: f32,
    v: f32,
    inner: f32,
    outer: f32,
    ship: f32,
    inside: u32,
    centre: u32,
    pad: u32,
    eye: [f32; 4],
}

/// Either scene.
#[derive(Clone, Copy, Debug)]
pub enum Scene {
    Hole(WhiteHole),
    Bubble(Flight),
}

impl Scene {
    fn params(&self, fine: f64) -> Params {
        let fine = fine as f32;
        match self {
            Scene::Hole(s) => {
                let (inside, u_in) = match s.inside {
                    Inside::Dark => (0, 0.5),
                    Inside::Dust(r) => (1, 1.0 / r),
                    Inside::Universe => (2, 0.0),
                };
                Params {
                    fine,
                    q2: (s.q * s.q) as f32,
                    r_eye: s.r_eye as f32,
                    root_a: libm::sqrt(s.a(s.r_eye)) as f32,
                    u_in: u_in as f32,
                    inside,
                    ..Params::default()
                }
            }
            Scene::Bubble(f) => {
                let p = f.at();
                Params {
                    mode: 1,
                    fine,
                    natario: (f.flow == Flow::Natario) as u32,
                    v: f.v as f32,
                    inner: f.inner as f32,
                    outer: f.outer as f32,
                    ship: f.ship as f32,
                    centre: (f.eye == Eye::Centre) as u32,
                    eye: [p[0] as f32, p[1] as f32, p[2] as f32, 0.0],
                    ..Params::default()
                }
            }
        }
    }
}

/// Rays per dispatch, so that no submission runs long enough to trip a watchdog.
const CHUNK: usize = 1 << 15;

/// A device with the kernel compiled.
pub struct Gpu {
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::ComputePipeline,
    /// Adapter name and backend, for reports.
    pub adapter: String,
}

impl Gpu {
    /// The first adapter that wgpu offers, the fast one preferred.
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
                label: Some("exotic"),
                source: wgpu::ShaderSource::Wgsl(include_str!("exotic.wgsl").into()),
            });
            let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some("exotic"),
                layout: None,
                module: &module,
                entry_point: Some("main"),
                compilation_options: Default::default(),
                cache: None,
            });
            Some(Gpu {
                device,
                queue,
                pipeline,
                adapter: format!("{} ({:?})", info.name, info.backend),
            })
        })
    }

    /// Trace the rays seen along `dirs`; the hits and the seconds from submission to read-back.
    pub fn rays(&self, scene: &Scene, dirs: &[[f64; 3]], fine: f64) -> (Vec<Hit>, f64) {
        // a storage binding may hold 128 MB
        let mut hits = Vec::with_capacity(dirs.len());
        let mut secs = 0.0;
        for part in dirs.chunks(1 << 21) {
            let (h, t) = self.part(scene, part, fine);
            hits.extend(h);
            secs += t;
        }
        (hits, secs)
    }

    fn part(&self, scene: &Scene, dirs: &[[f64; 3]], fine: f64) -> (Vec<Hit>, f64) {
        let look: Vec<[f32; 4]> = dirs
            .iter()
            .map(|d| [d[0] as f32, d[1] as f32, d[2] as f32, 0.0])
            .collect();
        let bytes = (dirs.len() * 32) as u64;
        let input = self
            .device
            .create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: None,
                contents: bytemuck::cast_slice(&look),
                usage: wgpu::BufferUsages::STORAGE,
            });
        let buffer = |usage| {
            self.device.create_buffer(&wgpu::BufferDescriptor {
                label: None,
                size: bytes,
                usage,
                mapped_at_creation: false,
            })
        };
        let out = buffer(wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC);
        let read = buffer(wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST);
        let base = scene.params(fine);
        let t0 = Instant::now();
        for off in (0..dirs.len()).step_by(CHUNK) {
            let count = CHUNK.min(dirs.len() - off) as u32;
            let p = Params {
                offset: off as u32,
                count,
                ..base
            };
            let ubuf = self
                .device
                .create_buffer_init(&wgpu::util::BufferInitDescriptor {
                    label: None,
                    contents: bytemuck::bytes_of(&p),
                    usage: wgpu::BufferUsages::UNIFORM,
                });
            let group = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: None,
                layout: &self.pipeline.get_bind_group_layout(0),
                entries: &[
                    wgpu::BindGroupEntry {
                        binding: 0,
                        resource: ubuf.as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 1,
                        resource: input.as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 2,
                        resource: out.as_entire_binding(),
                    },
                ],
            });
            let mut enc = self.device.create_command_encoder(&Default::default());
            {
                let mut pass = enc.begin_compute_pass(&Default::default());
                pass.set_pipeline(&self.pipeline);
                pass.set_bind_group(0, &group, &[]);
                pass.dispatch_workgroups(count.div_ceil(64), 1, 1);
            }
            self.queue.submit([enc.finish()]);
        }
        let mut enc = self.device.create_command_encoder(&Default::default());
        enc.copy_buffer_to_buffer(&out, 0, &read, 0, bytes);
        self.queue.submit([enc.finish()]);
        let slice = read.slice(..);
        slice.map_async(wgpu::MapMode::Read, |r| r.unwrap());
        self.device.poll(wgpu::Maintain::Wait);
        let secs = t0.elapsed().as_secs_f64();
        let raw: Vec<[f32; 8]> = bytemuck::cast_slice(&slice.get_mapped_range()).to_vec();
        read.unmap();
        let hits = raw
            .iter()
            .map(|r| {
                let v = [r[0] as f64, r[1] as f64, r[2] as f64];
                let n = libm::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
                Hit {
                    fate: match r[3] as u8 {
                        1 => Fate::Sky,
                        2 => Fate::Surface,
                        3 => Fate::OtherSky,
                        _ => return Hit::DARK,
                    },
                    dir: v.map(|c| c / n),
                    g: r[4] as f64,
                }
            })
            .collect();
        (hits, secs)
    }
}
