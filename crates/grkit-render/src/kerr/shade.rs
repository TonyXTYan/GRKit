//! The Kerr camera with frequency shift and brightness: the sky at infinity and, optionally, a thin
//! Novikov–Thorne disc, each pixel shifted by `g = ν_obs/ν_emit` and shaded by Liouville's theorem
//! (`crate::shift`). The plain renderer (`render.rs`) is unchanged; this is a separate entry point.
//!
//! Per subpixel: the camera-frame direction is carried to the ZAMO frame by the camera's boosts
//! (`shift::Camera::pixel`, which also gives the Doppler factor); if a disc is drawn, the first equatorial crossing
//! inside it (`disc::Path`) is the emitter, a prograde Keplerian ring; otherwise the ray is traced to the sky
//! (`ray::trace`), whose emitter is static at infinity. Then
//! `g = D (1 − ωλ)/α / [uᵗ_emit (1 − Ω_emit λ)]`, with `D` the camera's Doppler factor relative to the ZAMO.
//!
//! Output per pixel (`NFS = 6` floats): rgb averaged over subpixels (linear sRGB, scaled by the exposure), the
//! centre ray's image order (sky: polar half-oscillations; disc: equatorial crossings before the hit; `−1` captured,
//! `−2` beyond the order cap), its `g` (0 where nothing is seen), and where it was emitted (disc radius, `0` for
//! the sky, `−1` for none).

use super::disc::Path;
use super::ray::{trace, Fate, Hole, Station};
use super::render::{KerrCam, KerrFrame};
use crate::fan::Sky;
use crate::shift::{keplerian, BlackbodyTable, Camera, Disc, Frame, KerrPoint, Shade, Stationary};
use rayon::prelude::*;

/// Floats per pixel: `r, g, b, order, g-factor, emission radius`.
pub const NFS: usize = 6;

/// How to shift and shade.
#[derive(Clone, Copy, Debug)]
pub struct Shading {
    /// the frame the camera's `beta` is relative to
    pub frame: Frame,
    /// colour model
    pub shade: Shade,
    /// a thin disc, if any
    pub disc: Option<Disc>,
    /// multiplies the colour
    pub exposure: f64,
}

/// What one subpixel sees.
#[derive(Clone, Copy, Debug)]
pub struct Sample {
    /// linear sRGB
    pub rgb: [f64; 3],
    /// image order (see the module notes)
    pub order: f32,
    /// `ν_obs/ν_emit`, 0 if nothing is seen
    pub g: f64,
    /// emission radius: disc radius, 0 for the sky, −1 for none
    pub r_emit: f64,
}

/// The shifted, shaded camera.
pub struct Shaded<'a> {
    /// geometry
    pub cam: KerrCam,
    /// shift and shading
    pub sh: Shading,
    hole: Hole,
    st: Station,
    camera: Camera,
    sky: &'a Sky,
    bb: &'a BlackbodyTable,
    y_disc: f64,
}

impl<'a> Shaded<'a> {
    /// `None` if the camera frame cannot exist there (static frame inside the ergosurface) or `|beta| ≥ 1`.
    pub fn new(cam: KerrCam, sh: Shading, sky: &'a Sky, bb: &'a BlackbodyTable) -> Option<Self> {
        let hole = Hole::new(cam.a);
        let st = Station::new(&hole, cam.r, cam.theta);
        let th = cam.theta.clamp(1e-9, core::f64::consts::PI - 1e-9);
        let camera = Camera::new(KerrPoint::new(cam.a, cam.r, th), sh.frame, cam.beta)?;
        let y_disc = sh.disc.map(|d| bb.rgby(d.t_peak)[3]).unwrap_or(1.0);
        Some(Shaded {
            cam,
            sh,
            hole,
            st,
            camera,
            sky,
            bb,
            y_disc,
        })
    }

    /// The camera (frame, boosts) used for the shift.
    pub fn camera(&self) -> &Camera {
        &self.camera
    }

    /// What the camera sees at image-plane point `(u, v)`.
    pub fn sample(&self, u: f64, v: f64) -> Sample {
        let mut c0 = self.cam;
        c0.beta = [0.0; 3];
        let px = self.camera.pixel(c0.direction(u, v));
        let d = px.d_zamo;
        if let Some(disc) = self.sh.disc {
            if let Some(path) = Path::new(&self.hole, &self.st, d) {
                if let Some((n, r)) = path.disc_hit(disc.r_in, disc.r_out, self.cam.max_order) {
                    if let Some(em) = keplerian(disc.a, r) {
                        let g = self.camera.g(&px, path.lambda, &em);
                        let t = disc.temperature(r);
                        let k = self.sh.exposure / self.y_disc;
                        let c = match self.sh.shade {
                            Shade::None => self.bb.rgby(t),
                            Shade::Bolometric => {
                                let c = self.bb.rgby(t);
                                let g4 = (g * g) * (g * g);
                                [c[0] * g4, c[1] * g4, c[2] * g4, 0.0]
                            }
                            Shade::Blackbody => self.bb.rgby(g * t),
                            Shade::Hue => {
                                let (y, c) = (self.bb.rgby(t)[3], self.bb.hue(g * t));
                                [y * c[0], y * c[1], y * c[2], 0.0]
                            }
                        };
                        return Sample {
                            rgb: [k * c[0], k * c[1], k * c[2]],
                            order: n as f32,
                            g,
                            r_emit: r,
                        };
                    }
                }
            }
        }
        let (fate, tr) = trace(&self.hole, &self.st, d);
        match fate {
            Fate::Captured => Sample {
                rgb: [0.0; 3],
                order: -1.0,
                g: 0.0,
                r_emit: -1.0,
            },
            Fate::Sky { order, .. } if order > self.cam.max_order => Sample {
                rgb: [0.0; 3],
                order: -2.0,
                g: 0.0,
                r_emit: -1.0,
            },
            Fate::Sky { dir, order } => {
                let g = self.camera.g(&px, tr.lambda, &Stationary::INFINITY);
                let c = self.sky.colour_shaded(dir, g, self.sh.shade, self.bb);
                let k = self.sh.exposure;
                Sample {
                    rgb: [k * c[0], k * c[1], k * c[2]],
                    order: order as f32,
                    g,
                    r_emit: 0.0,
                }
            }
        }
    }

    /// Render the frame.
    pub fn render(&self) -> KerrFrame {
        let t0 = std::time::Instant::now();
        let (w, h, ss) = (self.cam.w, self.cam.h, self.cam.ss.max(1));
        let aspect = w as f64 / h as f64;
        let rows: Vec<Vec<f32>> = (0..h)
            .into_par_iter()
            .map(|py| {
                let mut row = vec![0f32; w * NFS];
                for px in 0..w {
                    let mut c = [0.0f64; 3];
                    let mut centre = None;
                    for sy in 0..ss {
                        for sx in 0..ss {
                            let fx = (px as f64 + (sx as f64 + 0.5) / ss as f64) / w as f64;
                            let fy = (py as f64 + (sy as f64 + 0.5) / ss as f64) / h as f64;
                            let s = self.sample((2.0 * fx - 1.0) * aspect, 1.0 - 2.0 * fy);
                            for (ck, sk) in c.iter_mut().zip(s.rgb) {
                                *ck += sk;
                            }
                            if sx == ss / 2 && sy == ss / 2 {
                                centre = Some(s);
                            }
                        }
                    }
                    let k = 1.0 / (ss * ss) as f64;
                    let s = centre.expect("ss ≥ 1");
                    let o = px * NFS;
                    row[o] = (c[0] * k) as f32;
                    row[o + 1] = (c[1] * k) as f32;
                    row[o + 2] = (c[2] * k) as f32;
                    row[o + 3] = s.order;
                    row[o + 4] = s.g as f32;
                    row[o + 5] = s.r_emit as f32;
                }
                row
            })
            .collect();
        KerrFrame {
            data: rows.concat(),
            seconds: t0.elapsed().as_secs_f64(),
            evals: 0,
        }
    }
}

/// A binary PPM preview of a shaded frame, tone-mapped as `1 − e^(−2x)` per channel (as `render::ppm`) and then
/// sRGB-encoded.
pub fn ppm(frame: &KerrFrame, w: usize, h: usize) -> Vec<u8> {
    let mut out = format!("P6\n{w} {h}\n255\n").into_bytes();
    for p in 0..w * h {
        for c in 0..3 {
            let x = frame.data[p * NFS + c].max(0.0) as f64;
            out.push((srgb(1.0 - libm::exp(-2.0 * x)) * 255.0 + 0.5) as u8);
        }
    }
    out
}

fn srgb(x: f64) -> f64 {
    if x <= 0.003_130_8 {
        12.92 * x
    } else {
        1.055 * libm::pow(x, 1.0 / 2.4) - 0.055
    }
}

/// A false-colour PPM of `g`: `log₂ g` from −`span` (blue) through 0 (white) to +`span` (red); black where nothing
/// is seen.
pub fn g_ppm(frame: &KerrFrame, w: usize, h: usize, span: f64) -> Vec<u8> {
    let mut out = format!("P6\n{w} {h}\n255\n").into_bytes();
    for p in 0..w * h {
        let g = frame.data[p * NFS + 4] as f64;
        let rgb = if g > 0.0 {
            let t = (libm::log2(g) / span).clamp(-1.0, 1.0);
            if t < 0.0 {
                [1.0 + t, 1.0 + t, 1.0]
            } else {
                [1.0, 1.0 - t, 1.0 - t]
            }
        } else {
            [0.0; 3]
        };
        for x in rgb {
            out.push((x * 255.0 + 0.5) as u8);
        }
    }
    out
}
