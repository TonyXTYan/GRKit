//! Views of the merger scene from sky maps (`merger_view.wgsl`), and the `f64` direct reference they are checked
//! against. The same shader runs in the browser's real-time flight demo; here it runs through wgpu so that it can be
//! tested without a browser.
//!
//! A view is an observer at a map's event with an orientation (`right`, `up`, `fwd`, in the normal observer's triad)
//! and a velocity `beta` relative to the normal observer. Pixel `(x, y)` of `w × h` looks along
//! `normalise(fwd + sx right + sy up)`, `sx = ((x + ½)/w · 2 − 1) tan_half · w/h`, `sy = (1 − (y + ½)/h · 2) tan_half`.

#![allow(clippy::needless_range_loop)]

use crate::merger::MergerGpu;
use grkit_render::merger::Scene;
use grkit_render::merger_map::{trace_dirs, Inset, RayEnd, Tracing};
use std::time::Instant;

/// Uniforms of `merger_view.wgsl` (`View`), same layout.
#[repr(C)]
#[derive(Clone, Copy, Default, bytemuck::Pod, bytemuck::Zeroable)]
pub struct ViewParams {
    pub right: [f32; 4],
    pub up: [f32; 4],
    pub fwd: [f32; 4],
    pub beta: [f32; 4],
    pub inset_c: [f32; 4],
    pub inset_a: [f32; 4],
    pub inset_b: [f32; 4],
    pub sky0: [f32; 4],
    pub sky1: [f32; 4],
    pub sky2: [f32; 4],
    pub width: u32,
    pub height: u32,
    pub tan_half: f32,
    pub gain: f32,
    pub cube_res: u32,
    pub inset_res: u32,
    pub maps: u32,
    pub w_b: f32,
    pub shift: u32,
    pub coherence: f32,
    pub lon0: f32,
    pub _p: f32,
}

/// An observer: orientation and velocity in the normal observer's triad, and the picture.
#[derive(Clone, Copy, Debug)]
pub struct Observer {
    pub right: [f64; 3],
    pub up: [f64; 3],
    pub fwd: [f64; 3],
    pub beta: [f64; 3],
    pub w: usize,
    pub h: usize,
    /// Vertical field of view (degrees).
    pub fov_deg: f64,
}

impl Observer {
    /// Looking along `fwd` with `ẑ` up.
    pub fn looking(fwd: [f64; 3], beta: [f64; 3], w: usize, h: usize, fov_deg: f64) -> Observer {
        let f = nrm(fwd);
        let r = nrm(cross(f, [0.0, 0.0, 1.0]));
        let u = cross(r, f);
        Observer {
            right: r,
            up: u,
            fwd: f,
            beta,
            w,
            h,
            fov_deg,
        }
    }
    /// Rest-frame direction (light arrives from it) of pixel `(x, y)`.
    pub fn pixel(&self, x: usize, y: usize) -> [f64; 3] {
        let t = (0.5 * self.fov_deg).to_radians().tan();
        let sx = ((x as f64 + 0.5) / self.w as f64 * 2.0 - 1.0) * t * self.w as f64 / self.h as f64;
        let sy = (1.0 - (y as f64 + 0.5) / self.h as f64 * 2.0) * t;
        nrm([
            self.fwd[0] + sx * self.right[0] + sy * self.up[0],
            self.fwd[1] + sx * self.right[1] + sy * self.up[1],
            self.fwd[2] + sx * self.right[2] + sy * self.up[2],
        ])
    }
    /// The normal-frame direction and the Doppler factor `k0` (`ν_normal / ν_observer`) of a rest-frame direction:
    /// the photon `k' = (1, −d)` boosted by `beta`, as the shader does.
    pub fn to_normal(&self, d: [f64; 3]) -> ([f64; 3], f64) {
        let b = self.beta;
        let b2 = b[0] * b[0] + b[1] * b[1] + b[2] * b[2];
        let gam = 1.0 / (1.0 - b2).sqrt();
        let kp = [-d[0], -d[1], -d[2]];
        let bk = b[0] * kp[0] + b[1] * kp[1] + b[2] * kp[2];
        let k0 = gam * (1.0 + bk);
        let c = if b2 > 0.0 {
            (gam - 1.0) * bk / b2 + gam
        } else {
            0.0
        };
        let kv = [kp[0] + c * b[0], kp[1] + c * b[1], kp[2] + c * b[2]];
        ([-kv[0] / k0, -kv[1] / k0, -kv[2] / k0], k0)
    }
    /// An inset that covers this view in the normal frame: centred on the aberrated centre direction, wide enough
    /// for the aberrated corners and edge midpoints, times `margin`, at most `max_deg`.
    pub fn inset(&self, res: usize, margin: f64, max_deg: f64) -> Inset {
        let (c, _) = self.to_normal(self.fwd);
        let mut half: f64 = 0.0;
        for (x, y) in [
            (0, 0),
            (self.w - 1, 0),
            (0, self.h - 1),
            (self.w - 1, self.h - 1),
            (self.w / 2, 0),
            (0, self.h / 2),
            (self.w - 1, self.h / 2),
            (self.w / 2, self.h - 1),
        ] {
            let (n, _) = self.to_normal(self.pixel(x, y));
            half = half.max(
                (n[0] * c[0] + n[1] * c[1] + n[2] * c[2])
                    .clamp(-1.0, 1.0)
                    .acos(),
            );
        }
        // The gnomonic square must contain the cone of that half-angle: its half-width covers it along the axes.
        Inset::towards(c, (half.to_degrees() * margin).min(max_deg), res)
    }
}

/// The inset the real-time view uses: centred on the direction from `pos` to the origin (the binary's centre of
/// mass, in Kerr–Schild coordinates, taken as normal-triad components, which they nearly are far from the holes),
/// half-width `atan(radius / distance)` clamped to 5°–60°.
pub fn focus_inset(pos: [f64; 3], radius: f64, res: usize) -> Inset {
    let dist = (pos[0] * pos[0] + pos[1] * pos[1] + pos[2] * pos[2]).sqrt();
    let half = (radius / dist).atan().to_degrees().clamp(5.0, 60.0);
    Inset::towards([-pos[0], -pos[1], -pos[2]], half, res)
}

fn nrm(a: [f64; 3]) -> [f64; 3] {
    let l = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    [a[0] / l, a[1] / l, a[2] / l]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// A sky panorama: equirectangular, `u = fract(atan2(y, x)/2π + lon0)`, `v = ½ − asin(z)/π`, linear RGB, `w × h`.
pub struct Panorama {
    pub w: usize,
    pub h: usize,
    pub rgb: Vec<[f32; 3]>,
}

impl Panorama {
    /// GRKit's procedural sky (`grkit_render::merger::sky_colour`: two tones, a 15° grid and stars), `lon0 = 0`.
    pub fn grkit(w: usize, h: usize) -> Panorama {
        use rayon::prelude::*;
        let sky = grkit_render::fan::Sky::new();
        let rgb = (0..w * h)
            .into_par_iter()
            .map(|k| {
                let (i, j) = (k % w, k / w);
                let lon = ((i as f64 + 0.5) / w as f64) * 2.0 * core::f64::consts::PI;
                let lat = (0.5 - (j as f64 + 0.5) / h as f64) * core::f64::consts::PI;
                let d = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
                let c = grkit_render::merger::sky_colour(&sky, d);
                [c[0] as f32, c[1] as f32, c[2] as f32]
            })
            .collect();
        Panorama { w, h, rgb }
    }
    /// Bilinear lookup as the GPU's linear sampler does it (wrapping in u, clamped in v); `d` already rotated.
    pub fn sample(&self, d: [f64; 3]) -> [f64; 3] {
        let lon = d[1].atan2(d[0]) / (2.0 * core::f64::consts::PI);
        let u = (lon + 1.0).fract();
        let v = 0.5 - d[2].clamp(-1.0, 1.0).asin() / core::f64::consts::PI;
        let x = u * self.w as f64 - 0.5;
        let y = (v * self.h as f64 - 0.5).clamp(0.0, self.h as f64 - 1.0);
        let (x0, y0) = (x.floor(), y.floor());
        let (fx, fy) = (x - x0, y - y0);
        let xi = |k: f64| (k as i64).rem_euclid(self.w as i64) as usize;
        let yi = |k: f64| (k as i64).clamp(0, self.h as i64 - 1) as usize;
        let at = |xx: f64, yy: f64| self.rgb[yi(yy) * self.w + xi(xx)];
        let mut c = [0.0; 3];
        for (xx, yy, wt) in [
            (x0, y0, (1.0 - fx) * (1.0 - fy)),
            (x0 + 1.0, y0, fx * (1.0 - fy)),
            (x0, y0 + 1.0, (1.0 - fx) * fy),
            (x0 + 1.0, y0 + 1.0, fx * fy),
        ] {
            let p = at(xx, yy);
            for k in 0..3 {
                c[k] += wt * p[k] as f64;
            }
        }
        c
    }
}

/// `observed()` of the shader in `f64`.
pub fn observed(s: [f64; 3], g0: f64) -> [f64; 3] {
    let g = g0.clamp(0.08, 3.0);
    let gg = g * g;
    let sh = [s[0] / (gg * g), s[1], s[2] * gg * g];
    let l = |c: [f64; 3]| 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2];
    let k = l(s) / l(sh).max(1e-12) * gg * gg;
    [sh[0] * k, sh[1] * k, sh[2] * k]
}

/// 8-bit tone map of the shader: `1 − e^{−2 gain c}`.
pub fn tone(c: [f64; 3], gain: f64) -> [u8; 3] {
    let f = |x: f64| ((1.0 - (-2.0 * gain * x.max(0.0)).exp()) * 255.0 + 0.5) as u8;
    [f(c[0]), f(c[1]), f(c[2])]
}

/// The `f64` direct reference of a view: one reference ray per pixel (no map), coloured by the same panorama
/// lookup, frequency shift and tone map as the shader. Returns RGB8 and the seconds.
pub fn direct_reference(
    scene: &Scene,
    event: [f64; 4],
    obs: &Observer,
    sky: &Panorama,
    gain: f64,
    tr: &Tracing,
) -> (Vec<[u8; 3]>, f64) {
    let t0 = Instant::now();
    let mut dirs = Vec::with_capacity(obs.w * obs.h);
    let mut k0s = Vec::with_capacity(obs.w * obs.h);
    for y in 0..obs.h {
        for x in 0..obs.w {
            let (n, k0) = obs.to_normal(obs.pixel(x, y));
            dirs.push(n);
            k0s.push(k0);
        }
    }
    let ends = trace_dirs(scene, event, &dirs, 150.0, tr);
    let img = ends
        .iter()
        .zip(&k0s)
        .map(|(r, &k0)| {
            if r.fate != 2 {
                return [0, 0, 0];
            }
            let c = observed(observed(sky.sample(r.dir), r.g), 1.0 / k0);
            tone(c, gain)
        })
        .collect();
    (img, t0.elapsed().as_secs_f64())
}

/// Map rays as the shader reads them: `[dx, dy, dz, fate]` and `g`.
pub fn pack(ends: &[RayEnd]) -> (Vec<[f32; 4]>, Vec<f32>) {
    (
        ends.iter()
            .map(|r| {
                [
                    r.dir[0] as f32,
                    r.dir[1] as f32,
                    r.dir[2] as f32,
                    r.fate as f32,
                ]
            })
            .collect(),
        ends.iter().map(|r| r.g as f32).collect(),
    )
}

/// Round to IEEE half precision (nearest, ties away; no subnormal care below 6e-5, which the sky never reaches).
pub fn f16_bits(x: f32) -> u16 {
    let b = x.to_bits();
    let sign = ((b >> 16) & 0x8000) as u16;
    let a = x.abs();
    if a.is_nan() {
        return 0x7e00;
    }
    if a >= 65504.0 {
        return sign | 0x7bff;
    }
    if a < 6.103_515_6e-5 {
        return sign;
    }
    let e = ((a.to_bits() >> 23) as i32) - 127 + 15;
    let m = a.to_bits() & 0x7f_ffff;
    let mut h = ((e as u32) << 10) | (m >> 13);
    if m & 0x1000 != 0 {
        h += 1;
    }
    sign | h as u16
}

/// One map's buffers for the shader.
pub struct MapBuffers<'a> {
    pub cube: &'a [[f32; 4]],
    pub cube_g: &'a [f32],
    pub inset: &'a [[f32; 4]],
    pub inset_g: &'a [f32],
}

impl MergerGpu {
    /// Render a view from one or two maps (`b` with weight `w_b`). `params` carries the observer, inset and sky
    /// orientation; sizes and map counts are filled in here. Returns RGBA8 and the GPU seconds.
    pub fn view(
        &self,
        params: ViewParams,
        a: &MapBuffers,
        b: Option<(&MapBuffers, f32)>,
        sky: &Panorama,
    ) -> (Vec<[u8; 4]>, f64) {
        use wgpu::util::DeviceExt;
        let d = &self.device;
        let module = d.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("merger_view"),
            source: wgpu::ShaderSource::Wgsl(include_str!("merger_view.wgsl").into()),
        });
        let pipeline = d.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("merger_view"),
            layout: None,
            module: &module,
            entry_point: Some("main"),
            compilation_options: Default::default(),
            cache: None,
        });
        let cat = |x: &[[f32; 4]], y: Option<&[[f32; 4]]>| {
            let mut v = x.to_vec();
            if let Some(y) = y {
                v.extend_from_slice(y);
            }
            if v.is_empty() {
                v.push([0.0; 4]);
            }
            v
        };
        let catg = |x: &[f32], y: Option<&[f32]>| {
            let mut v = x.to_vec();
            if let Some(y) = y {
                v.extend_from_slice(y);
            }
            if v.is_empty() {
                v.push(0.0);
            }
            v
        };
        let p = ViewParams {
            maps: if b.is_some() { 2 } else { 1 },
            w_b: b.map(|x| x.1).unwrap_or(0.0),
            ..params
        };
        let t0 = Instant::now();
        let buf = |bytes: &[u8], usage| {
            d.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: None,
                contents: bytes,
                usage,
            })
        };
        use wgpu::BufferUsages as U;
        let ub = buf(bytemuck::bytes_of(&p), U::UNIFORM);
        let cb = buf(
            bytemuck::cast_slice(&cat(a.cube, b.map(|x| x.0.cube))),
            U::STORAGE,
        );
        let cg = buf(
            bytemuck::cast_slice(&catg(a.cube_g, b.map(|x| x.0.cube_g))),
            U::STORAGE,
        );
        let ib = buf(
            bytemuck::cast_slice(&cat(a.inset, b.map(|x| x.0.inset))),
            U::STORAGE,
        );
        let ig = buf(
            bytemuck::cast_slice(&catg(a.inset_g, b.map(|x| x.0.inset_g))),
            U::STORAGE,
        );
        let half: Vec<u16> = sky
            .rgb
            .iter()
            .flat_map(|c| {
                [
                    f16_bits(c[0]),
                    f16_bits(c[1]),
                    f16_bits(c[2]),
                    f16_bits(1.0),
                ]
            })
            .collect();
        let size = wgpu::Extent3d {
            width: sky.w as u32,
            height: sky.h as u32,
            depth_or_array_layers: 1,
        };
        let tex = d.create_texture_with_data(
            &self.queue,
            &wgpu::TextureDescriptor {
                label: None,
                size,
                mip_level_count: 1,
                sample_count: 1,
                dimension: wgpu::TextureDimension::D2,
                format: wgpu::TextureFormat::Rgba16Float,
                usage: wgpu::TextureUsages::TEXTURE_BINDING,
                view_formats: &[],
            },
            wgpu::util::TextureDataOrder::LayerMajor,
            bytemuck::cast_slice(&half),
        );
        let samp = d.create_sampler(&wgpu::SamplerDescriptor {
            address_mode_u: wgpu::AddressMode::Repeat,
            address_mode_v: wgpu::AddressMode::ClampToEdge,
            mag_filter: wgpu::FilterMode::Linear,
            min_filter: wgpu::FilterMode::Linear,
            ..Default::default()
        });
        let (w, h) = (p.width, p.height);
        let out = d.create_texture(&wgpu::TextureDescriptor {
            label: None,
            size: wgpu::Extent3d {
                width: w,
                height: h,
                depth_or_array_layers: 1,
            },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: wgpu::TextureFormat::Rgba8Unorm,
            usage: wgpu::TextureUsages::STORAGE_BINDING | wgpu::TextureUsages::COPY_SRC,
            view_formats: &[],
        });
        let tv = tex.create_view(&Default::default());
        let ov = out.create_view(&Default::default());
        let bg = d.create_bind_group(&wgpu::BindGroupDescriptor {
            label: None,
            layout: &pipeline.get_bind_group_layout(0),
            entries: &[
                wgpu::BindGroupEntry {
                    binding: 0,
                    resource: ub.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 1,
                    resource: cb.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 2,
                    resource: cg.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 3,
                    resource: ib.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 4,
                    resource: ig.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 5,
                    resource: wgpu::BindingResource::TextureView(&tv),
                },
                wgpu::BindGroupEntry {
                    binding: 6,
                    resource: wgpu::BindingResource::Sampler(&samp),
                },
                wgpu::BindGroupEntry {
                    binding: 7,
                    resource: wgpu::BindingResource::TextureView(&ov),
                },
            ],
        });
        let row = (4 * w).div_ceil(256) * 256;
        let rb = d.create_buffer(&wgpu::BufferDescriptor {
            label: None,
            size: (row * h) as u64,
            usage: U::MAP_READ | U::COPY_DST,
            mapped_at_creation: false,
        });
        let mut enc = d.create_command_encoder(&Default::default());
        {
            let mut pass = enc.begin_compute_pass(&Default::default());
            pass.set_pipeline(&pipeline);
            pass.set_bind_group(0, &bg, &[]);
            pass.dispatch_workgroups(w.div_ceil(8), h.div_ceil(8), 1);
        }
        enc.copy_texture_to_buffer(
            wgpu::TexelCopyTextureInfo {
                texture: &out,
                mip_level: 0,
                origin: wgpu::Origin3d::ZERO,
                aspect: wgpu::TextureAspect::All,
            },
            wgpu::TexelCopyBufferInfo {
                buffer: &rb,
                layout: wgpu::TexelCopyBufferLayout {
                    offset: 0,
                    bytes_per_row: Some(row),
                    rows_per_image: Some(h),
                },
            },
            wgpu::Extent3d {
                width: w,
                height: h,
                depth_or_array_layers: 1,
            },
        );
        self.queue.submit([enc.finish()]);
        let s = rb.slice(..);
        s.map_async(wgpu::MapMode::Read, |r| r.unwrap());
        d.poll(wgpu::Maintain::Wait);
        let secs = t0.elapsed().as_secs_f64();
        let data = s.get_mapped_range();
        let mut img = Vec::with_capacity((w * h) as usize);
        for y in 0..h as usize {
            for x in 0..w as usize {
                let o = y * row as usize + 4 * x;
                img.push([data[o], data[o + 1], data[o + 2], data[o + 3]]);
            }
        }
        drop(data);
        rb.unmap();
        (img, secs)
    }
}

/// View parameters for an observer, an inset and map sizes (identity sky rotation, `lon0 = 0`, shift on).
pub fn params(obs: &Observer, inset: Option<&Inset>, cube_res: usize, gain: f64) -> ViewParams {
    let v = |a: [f64; 3], w: f64| [a[0] as f32, a[1] as f32, a[2] as f32, w as f32];
    let (ic, ia, ib, ires, it) = match inset {
        Some(i) => (i.c, i.a, i.b, i.res, i.tan_half),
        None => ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 0, 1.0),
    };
    ViewParams {
        right: v(obs.right, 0.0),
        up: v(obs.up, 0.0),
        fwd: v(obs.fwd, 0.0),
        beta: v(obs.beta, 0.0),
        inset_c: v(ic, it),
        inset_a: v(ia, 0.0),
        inset_b: v(ib, 0.0),
        sky0: [1.0, 0.0, 0.0, 0.0],
        sky1: [0.0, 1.0, 0.0, 0.0],
        sky2: [0.0, 0.0, 1.0, 0.0],
        width: obs.w as u32,
        height: obs.h as u32,
        tan_half: (0.5 * obs.fov_deg).to_radians().tan() as f32,
        gain: gain as f32,
        cube_res: cube_res as u32,
        inset_res: ires as u32,
        maps: 1,
        w_b: 0.0,
        shift: 1,
        coherence: 3.0,
        lon0: 0.0,
        _p: 0.0,
    }
}
