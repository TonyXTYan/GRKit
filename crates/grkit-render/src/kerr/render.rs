//! A Kerr camera: one closed-form null geodesic per (sub)pixel, the sky remapped through it, multithreaded.
//!
//! The camera sits at Boyer–Lindquist `(r, θ, φ = 0)` around a unit-mass hole of spin `a` (spin axis = world
//! `z`, camera in the `x–z` half-plane). Its frame is the local ZAMO frame `(e_r, e_θ, e_φ)`, optionally boosted by
//! `beta` (the camera's velocity relative to the ZAMO, in that triad): the pixel direction is taken in the camera
//! frame and carried to the ZAMO frame by exact special-relativistic aberration (`srkit_core::kinematics::aberrate`).
//! Unboosted, the camera looks at the hole (`−e_r`), with `−e_θ` (towards `+z`) up and `e_φ` right.
//!
//! Output per pixel: the sky colour averaged over `ss × ss` subpixels, and the image order of the centre ray
//! (`−1` captured, `−2` beyond the order cap). Rays of order above `max_order` are painted black, like a path
//! tracer's bounce limit; the closed forms cost the same at every order, so the cap only shapes the picture.
//! Drawing only: nothing here decides arrival.

use super::ray::{trace, Fate, Hole, Station};
use crate::fan::Sky;
use rayon::prelude::*;
use srkit_core::Vec3;

/// Floats per pixel: `r, g, b, order`.
pub const NF: usize = 4;

/// One Kerr camera.
#[derive(Clone, Copy, Debug)]
pub struct KerrCam {
    /// spin `a`, `|a| < 1`
    pub a: f64,
    /// BL radius of the camera
    pub r: f64,
    /// BL polar angle of the camera (rad), kept off the axis by `1e-9`
    pub theta: f64,
    /// image width, pixels
    pub w: usize,
    /// image height, pixels
    pub h: usize,
    /// horizontal field of view, degrees
    pub fov_deg: f64,
    /// look direction: yaw about the up axis and pitch towards it (rad), from `−e_r`
    pub yaw: f64,
    /// see `yaw`
    pub pitch: f64,
    /// camera velocity relative to the ZAMO, components on `(e_r, e_θ, e_φ)`, `|beta| < 1`
    pub beta: [f64; 3],
    /// subpixels per axis
    pub ss: usize,
    /// highest image order drawn (0 direct only, 1 adds the first lensed image, …)
    pub max_order: u32,
}

/// A finished frame.
pub struct KerrFrame {
    /// `NF` floats per pixel, row-major
    pub data: Vec<f32>,
    /// seconds spent tracing
    pub seconds: f64,
    /// total quadrature evaluations (cost diagnostic)
    pub evals: u64,
}

fn nrm(v: [f64; 3]) -> [f64; 3] {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    [v[0] / n, v[1] / n, v[2] / n]
}

impl KerrCam {
    /// The viewing direction of the point `(u, v)` on the image plane (`u` right, `v` up, `u = ±w/h` at the
    /// side edges), as ZAMO components `(d_r, d_θ, d_φ)` after aberration.
    pub fn direction(&self, u: f64, v: f64) -> [f64; 3] {
        let f = 1.0 / libm::tan(self.fov_deg.to_radians() / 2.0) * (self.w as f64 / self.h as f64);
        let (cy, sy, cp, sp) = (
            libm::cos(self.yaw),
            libm::sin(self.yaw),
            libm::cos(self.pitch),
            libm::sin(self.pitch),
        );
        // look, up, right in (r, θ, φ) components: yaw turns −e_r towards e_φ, pitch towards −e_θ
        let l = [-cy * cp, -sp, sy * cp];
        let up = [cy * sp, -cp, -sy * sp];
        let right = [sy, 0.0, cy];
        let d = nrm([
            f * l[0] + u * right[0] + v * up[0],
            f * l[1] + u * right[1] + v * up[1],
            f * l[2] + u * right[2] + v * up[2],
        ]);
        if self.beta == [0.0; 3] {
            return d;
        }
        let n_cam = Vec3::new(-d[0], -d[1], -d[2]);
        let beta = Vec3::new(-self.beta[0], -self.beta[1], -self.beta[2]);
        let n = srkit_core::kinematics::aberrate(n_cam, beta).expect("|beta| < 1");
        [-n.x, -n.y, -n.z]
    }

    /// Render the frame with the given sky.
    pub fn render(&self, sky: &Sky) -> KerrFrame {
        let t0 = std::time::Instant::now();
        let hole = Hole::new(self.a);
        let st = Station::new(&hole, self.r, self.theta);
        let (w, h, ss) = (self.w, self.h, self.ss.max(1));
        let aspect = w as f64 / h as f64;
        let rows: Vec<(Vec<f32>, u64)> = (0..h)
            .into_par_iter()
            .map(|py| {
                let mut row = vec![0f32; w * NF];
                let mut ev = 0u64;
                for px in 0..w {
                    let mut c = [0.0f64; 3];
                    let mut order_c = -1.0f32;
                    for sy in 0..ss {
                        for sx in 0..ss {
                            let fx = (px as f64 + (sx as f64 + 0.5) / ss as f64) / w as f64;
                            let fy = (py as f64 + (sy as f64 + 0.5) / ss as f64) / h as f64;
                            let u = (2.0 * fx - 1.0) * aspect;
                            let v = 1.0 - 2.0 * fy;
                            let d = self.direction(u, v);
                            let (fate, tr) = trace(&hole, &st, d);
                            ev += tr.evals as u64;
                            let centre = sx == ss / 2 && sy == ss / 2;
                            match fate {
                                Fate::Captured => {}
                                Fate::Sky { dir, order } => {
                                    if order > self.max_order {
                                        if centre {
                                            order_c = -2.0;
                                        }
                                        continue;
                                    }
                                    if centre {
                                        order_c = order as f32;
                                    }
                                    // the sky direction is given in the hole frame with the camera at φ = 0
                                    let col = sky.colour(dir);
                                    c[0] += col[0];
                                    c[1] += col[1];
                                    c[2] += col[2];
                                }
                            }
                        }
                    }
                    let k = 1.0 / (ss * ss) as f64;
                    let o = px * NF;
                    row[o] = (c[0] * k) as f32;
                    row[o + 1] = (c[1] * k) as f32;
                    row[o + 2] = (c[2] * k) as f32;
                    row[o + 3] = order_c;
                }
                (row, ev)
            })
            .collect();
        let mut data = Vec::with_capacity(w * h * NF);
        let mut evals = 0;
        for (r, e) in rows {
            data.extend_from_slice(&r);
            evals += e;
        }
        KerrFrame {
            data,
            seconds: t0.elapsed().as_secs_f64(),
            evals,
        }
    }
}

/// A binary PPM preview (`P6`), tone-mapped as `1 − e^(−2x)` per channel.
pub fn ppm(frame: &KerrFrame, w: usize, h: usize) -> Vec<u8> {
    let mut out = format!("P6\n{w} {h}\n255\n").into_bytes();
    for p in 0..w * h {
        for c in 0..3 {
            let x = frame.data[p * NF + c].max(0.0) as f64;
            out.push(((1.0 - libm::exp(-2.0 * x)) * 255.0 + 0.5) as u8);
        }
    }
    out
}
