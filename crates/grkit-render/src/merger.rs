//! A binary black-hole merger, seen by a static camera, built from GRKit's tagged methods and labelled by them.
//!
//! The spacetime changes representation with time (simulation coordinate time t of the SXS run):
//!
//! 1. **Inspiral** (`t < t_h`): superposed boosted Kerr–Schild holes (approximate) on a TaylorT4 orbit
//!    (approximate), matched in phase to the SXS run's (2,2) mode; `t_h` is where the post-Newtonian separation
//!    falls to `d_h` (10 M by default).
//! 2. **Approximate band** (`t_h ≤ t < t_c + blend`): the same superposition, its holes now moved along the SXS run's
//!    apparent-horizon tracks (data), blended in over `blend` from the post-Newtonian positions. The metric here is
//!    illustrative: the superposition's field-equation error is ≳ 10% at these separations.
//! 3. **Remnant** (`t ≥ t_c + blend`): one exact Kerr hole of the remnant's mass and spin, on the common horizon's
//!    track. Between `t_c` and `t_c + blend` the two metrics are blended (part of the band).
//!
//! Light is traced backwards from the camera through the time-dependent metric, so each ray sees the holes where they
//! were when it passed. The demo labels a frame by the retarded time t − r_cam, when light from the holes left them.

#![allow(clippy::needless_range_loop)]

use crate::fan::Sky;
use grkit_methods::binary::{Hole, SuperposedKerrSchild, Worldline};
use grkit_methods::pn::TaylorT4;
use grkit_methods::pn_match::match_to_sxs;
use grkit_methods::sxs::{cubic4, Horizon, SxsRun};
use grkit_metric::metric::{geodesic_rhs, geodesic_rhs_jet, Metric, M4};
use grkit_metric::ode::{integrate, Options, Stop};
use grkit_metric::real::Real;
use rayon::prelude::*;

/// The scene: the two representations and the times that join them.
pub struct Scene {
    /// The SXS run.
    pub run: SxsRun,
    /// Two holes: PN orbit then SXS horizon tracks.
    pub pair: SuperposedKerrSchild,
    /// The remnant on the common horizon's track.
    pub remnant: SuperposedKerrSchild,
    /// Handover from the PN orbit to the horizon tracks.
    pub t_h: f64,
    /// Common horizon time.
    pub t_c: f64,
    /// Blending time (M).
    pub blend: f64,
    /// Time shift: SXS horizon time = PN time + `shift`.
    pub shift: f64,
}

fn polar_table(t: &[f64], x: &[f64], y: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let r: Vec<f64> = x.iter().zip(y).map(|(a, b)| a.hypot(*b)).collect();
    let mut phi: Vec<f64> = x.iter().zip(y).map(|(a, b)| b.atan2(*a)).collect();
    for k in 1..phi.len() {
        while phi[k] - phi[k - 1] > core::f64::consts::PI {
            phi[k] -= 2.0 * core::f64::consts::PI;
        }
        while phi[k] - phi[k - 1] < -core::f64::consts::PI {
            phi[k] += 2.0 * core::f64::consts::PI;
        }
    }
    let _ = t;
    (r, phi)
}

fn smoothstep(u: f64) -> f64 {
    let u = u.clamp(0.0, 1.0);
    u * u * (3.0 - 2.0 * u)
}

fn track(h: &Horizon, t: f64) -> [f64; 2] {
    [cubic4(&h.t, &h.x, t).0, cubic4(&h.t, &h.y, t).0]
}

impl Scene {
    /// Build the scene for `run`, with handover at post-Newtonian separation `d_h`, starting the tables early enough
    /// for rays launched from `t_first` (allowing `lookback` of light travel time).
    pub fn build(run: SxsRun, d_h: f64, blend: f64, t_first: f64, lookback: f64) -> Scene {
        let model = TaylorT4 {
            m1: run.mass1,
            m2: run.mass2,
            chi1: run.chi1_z,
            chi2: run.chi2_z,
            order: 7,
        };
        let t0 = run.reference_time + 100.0;
        let m = match_to_sxs(&model, &run, t0, t0 + 1500.0);
        // Waveform (retarded) time ↔ horizon (simulation) time: aligned at the peak / common horizon (approximate).
        let wave_to_sim = run.common_horizon_time - run.t_peak;
        let shift = m.tau + wave_to_sim;
        let a = run.horizons.iter().find(|h| h.name == "AhA").unwrap();
        let b = run.horizons.iter().find(|h| h.name == "AhB").unwrap();
        let c = run.horizons.iter().find(|h| h.name == "AhC").unwrap();
        let t_c = run.common_horizon_time;
        // Handover: PN separation reaches d_h.
        let pn = &m.pn;
        let r_pn: Vec<f64> = pn.x.iter().map(|&x| model.separation(x)).collect();
        let k_h = r_pn
            .iter()
            .position(|&r| r <= d_h)
            .unwrap_or(r_pn.len() - 1);
        let t_h = pn.t[k_h] + shift;
        // PN orbital phase rotated so that hole 1 sits where AhA is at the handover (PN hole 1 is at angle Φ + π).
        let pa = track(a, t_h);
        let phi_pn_h = cubic4(&pn.t, &pn.phi, t_h - shift).0;
        let rot = pa[1].atan2(pa[0]) - (phi_pn_h + core::f64::consts::PI);
        let mt = run.mass1 + run.mass2;
        // One table per hole, every 0.5 M, from t_first − lookback to the end of the two-hole tracks.
        let t_start = t_first - lookback;
        assert!(t_start - shift >= pn.t[0], "PN table starts too late");
        let t_end = a.t.last().unwrap().min(*b.t.last().unwrap());
        // The individual horizons end at the common horizon; for the blend into the remnant the two holes are carried
        // on into the centre over `blend` (illustrative, inside the approximate band).
        let t_last = t_c + blend + 2.0;
        let n = ((t_last - t_start) / 0.5) as usize;
        let ts: Vec<f64> = (0..=n).map(|k| t_start + 0.5 * k as f64).collect();
        let mut tabs = [(vec![], vec![]), (vec![], vec![])];
        for (hole, (f, sxs, ang)) in [
            (-run.mass2 / mt, a, core::f64::consts::PI),
            (run.mass1 / mt, b, 0.0),
        ]
        .into_iter()
        .enumerate()
        {
            let (mut xs, mut ys) = (vec![], vec![]);
            for &t in &ts {
                let tp = t - shift;
                let (rr, ph) = if tp <= *pn.t.last().unwrap() {
                    let x = cubic4(&pn.t, &pn.x, tp).0;
                    (
                        f.abs() * model.separation(x),
                        cubic4(&pn.t, &pn.phi, tp).0 + ang + rot,
                    )
                } else {
                    (f64::NAN, f64::NAN)
                };
                let p_pn = [rr * ph.cos(), rr * ph.sin()];
                let p_sx = if t >= sxs.t[0] && t <= t_end {
                    track(sxs, t)
                } else if t > t_end {
                    // Spiral into the remnant's centre: radius shrinks smoothly to zero, angle keeps its last rate.
                    let (p1, p0) = (track(sxs, t_end), track(sxs, t_end - 1.0));
                    let c0 = track(c, c.t[0]);
                    let (r1, a1) = (
                        (p1[0] - c0[0]).hypot(p1[1] - c0[1]),
                        (p1[1] - c0[1]).atan2(p1[0] - c0[0]),
                    );
                    let a0 = (p0[1] - c0[1]).atan2(p0[0] - c0[0]);
                    let mut da = a1 - a0;
                    if da > core::f64::consts::PI {
                        da -= 2.0 * core::f64::consts::PI;
                    } else if da < -core::f64::consts::PI {
                        da += 2.0 * core::f64::consts::PI;
                    }
                    let rr = r1 * (1.0 - smoothstep((t - t_end) / blend));
                    let aa = a1 + da * (t - t_end);
                    [c0[0] + rr * aa.cos(), c0[1] + rr * aa.sin()]
                } else {
                    [f64::NAN; 2]
                };
                let w = smoothstep((t - t_h) / blend);
                let p = if w <= 0.0 {
                    p_pn
                } else if w >= 1.0 || p_pn[0].is_nan() {
                    p_sx
                } else {
                    [
                        (1.0 - w) * p_pn[0] + w * p_sx[0],
                        (1.0 - w) * p_pn[1] + w * p_sx[1],
                    ]
                };
                xs.push(p[0]);
                ys.push(p[1]);
            }
            tabs[hole] = polar_table(&ts, &xs, &ys);
        }
        let hole = |m: f64, chi: f64, (r, phi): (Vec<f64>, Vec<f64>)| Hole {
            m,
            a: chi * m,
            path: Worldline::table(ts.clone(), r, phi, 1.0),
        };
        let [ta, tb] = tabs;
        let pair = SuperposedKerrSchild::new(vec![
            hole(run.mass1, run.chi1_z, ta),
            hole(run.mass2, run.chi2_z, tb),
        ]);
        let (rc, pc) = polar_table(&c.t, &c.x, &c.y);
        let remnant = SuperposedKerrSchild::new(vec![Hole {
            m: run.remnant_mass,
            a: run.remnant_chi * run.remnant_mass,
            path: Worldline::table(c.t.clone(), rc, pc, 1.0),
        }]);
        Scene {
            run,
            pair,
            remnant,
            t_h,
            t_c,
            blend,
            shift,
        }
    }

    /// Which regime holds at simulation time `t`: 0 inspiral (PN + superposition), 1 approximate band, 2 remnant.
    pub fn regime(&self, t: f64) -> u8 {
        if t < self.t_h {
            0
        } else if t < self.t_c + self.blend {
            1
        } else {
            2
        }
    }
}

/// The time-dependent metric of a scene.
pub struct Spacetime<'a>(pub &'a Scene);

impl Metric for Spacetime<'_> {
    const COORDS: [&'static str; 4] = ["t", "x", "y", "z"];
    const CHART: &'static str =
        "superposed Kerr-Schild, then Kerr-Schild of the remnant (Cartesian)";
    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        let s = self.0;
        let t = x[0].val();
        if t < s.t_c {
            s.pair.components(x)
        } else if t >= s.t_c + s.blend {
            s.remnant.components(x)
        } else {
            // Smoothstep blend in time, differentiable through the duals.
            let u = (x[0] - T::cst(s.t_c)) * T::cst(1.0 / s.blend);
            let w = u * u * (T::cst(3.0) - T::cst(2.0) * u);
            let (g1, g2) = (s.pair.components(x), s.remnant.components(x));
            let mut g = g1;
            for i in 0..4 {
                for j in 0..4 {
                    g[i][j] = g1[i][j] + w * (g2[i][j] - g1[i][j]);
                }
            }
            g
        }
    }
}

/// Camera: static at `pos`, looking at the origin, field of view `fov_deg` across the width.
#[derive(Clone, Copy, Debug)]
pub struct Camera {
    /// Position (Kerr–Schild Cartesian).
    pub pos: [f64; 3],
    /// Horizontal field of view, degrees.
    pub fov_deg: f64,
    /// Width in pixels.
    pub w: usize,
    /// Height in pixels.
    pub h: usize,
}

/// One frame: linear RGB, and the earliest time any ray reached.
pub struct Frame {
    /// RGB, row-major.
    pub rgb: Vec<[f32; 3]>,
    /// Earliest simulation time reached by a ray.
    pub t_min: f64,
    /// Rays that ended inside a hole.
    pub captured: usize,
    /// Accepted integrator steps of each pixel's ray, row-major (for profiling).
    pub steps: Vec<u32>,
    /// How each pixel's ray ended: 1 captured, 2 reached the sky, 0 otherwise (step limit or failure).
    pub fate: Vec<u8>,
    /// Unit sky direction of each pixel's ray (rounded to `f32`; zero unless it reached the sky), for comparisons.
    pub dir: Vec<[f32; 3]>,
}

/// One-line ray statistics of a frame: steps per ray (mean, largest) and the share of steps spent on captured
/// rays.
pub fn stats(f: &Frame) -> String {
    let n = f.steps.len().max(1) as f64;
    let tot: u64 = f.steps.iter().map(|&s| s as u64).sum();
    let cap: u64 = f
        .steps
        .iter()
        .zip(&f.fate)
        .filter(|(_, &c)| c == 1)
        .map(|(&s, _)| s as u64)
        .sum();
    let other = f.fate.iter().filter(|&&c| c == 0).count();
    format!(
        "steps/ray {:.0} (max {}), {:.0}% of steps on captured rays, {} rays unfinished",
        tot as f64 / n,
        f.steps.iter().max().copied().unwrap_or(0),
        100.0 * cap as f64 / tot.max(1) as f64,
        other
    )
}

/// The movie's frame times (camera time t), from `t_start` to 120 M after the common horizon's light reaches the
/// camera at `r_cam`: spacing follows the orbital frequency so each orbit gets about 18 frames, the settled
/// remnant fewer.
pub fn frame_times(scene: &Scene, r_cam: f64, t_start: f64) -> Vec<f64> {
    let wave_to_sim = scene.run.common_horizon_time - scene.run.t_peak;
    let t_peak = scene.run.t_peak;
    let t_stop = scene.t_c + r_cam + 120.0;
    let mut times = vec![];
    let mut t = t_start;
    while t <= t_stop {
        times.push(t);
        let t_wave = t - r_cam - wave_to_sim;
        let w_orb = 0.5
            * grkit_methods::pn_match::sxs_psi(&scene.run, t_wave.min(t_peak))
                .1
                .abs();
        let dt = if t - r_cam > scene.t_c + scene.blend + 40.0 {
            6.0
        } else {
            (0.35 / w_orb).clamp(2.0, 12.0)
        };
        t += dt;
    }
    times
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn nrm(a: [f64; 3]) -> [f64; 3] {
    let l = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    [a[0] / l, a[1] / l, a[2] / l]
}

/// Static observer's orthonormal tetrad at `x`: e₀ along ∂_t, e₁₂₃ by Gram–Schmidt from ∂_x, ∂_y, ∂_z.
fn tetrad<M: Metric>(m: &M, x: &[f64; 4]) -> [[f64; 4]; 4] {
    let g: M4<f64> = m.components(x);
    let dot = |a: &[f64; 4], b: &[f64; 4]| {
        let mut s = 0.0;
        for i in 0..4 {
            for j in 0..4 {
                s += g[i][j] * a[i] * b[j];
            }
        }
        s
    };
    let mut e = [[0.0; 4]; 4];
    e[0] = [1.0 / (-g[0][0]).sqrt(), 0.0, 0.0, 0.0];
    for k in 1..4 {
        let mut v = [0.0; 4];
        v[k] = 1.0;
        let c0 = dot(&v, &e[0]);
        for i in 0..4 {
            v[i] += c0 * e[0][i];
        }
        for j in 1..k {
            let cj = dot(&v, &e[j]);
            for i in 0..4 {
                v[i] -= cj * e[j][i];
            }
        }
        let n = dot(&v, &v).sqrt();
        for i in 0..4 {
            v[i] /= n;
        }
        e[k] = v;
    }
    e
}

/// Sky colour: a smooth two-tone sphere (warm towards +x, cool towards −x, dimmer at the poles), a 15° grid and the
/// star field, so that the shadows and the lensing of the background both read clearly.
pub fn sky_colour(sky: &Sky, d: [f64; 3]) -> [f64; 3] {
    let c = sky.colour(d);
    let lat = d[2].clamp(-1.0, 1.0).asin().to_degrees();
    let lon = d[1].atan2(d[0]).to_degrees();
    let near = |v: f64| {
        let r = (v / 15.0 - (v / 15.0).round()).abs() * 15.0;
        (-(r / 0.5) * (r / 0.5)).exp()
    };
    let gl = 0.35 * near(lat).max(near(lon) * lat.to_radians().cos());
    let w = 0.5 + 0.5 * d[0];
    let base = 0.10 + 0.08 * (1.0 - d[2].abs());
    [
        c[0] + base * (0.4 + 0.9 * w) + gl * 0.7,
        c[1] + base * (0.5 + 0.3 * w) + gl * 0.8,
        c[2] + base * (1.3 - 0.9 * w) + gl,
    ]
}

/// Capture margin on the horizon spheroid's equatorial radius √(r₊² + a²).
pub const CAPTURE_MARGIN: f64 = 1.08;
/// Rays traced further back than this (in M) are taken as captured (they are circling a hole).
pub const MAX_AGE: f64 = 300.0;

fn near_a_hole(s: &SuperposedKerrSchild, x: &[f64; 4], margin: f64) -> bool {
    s.holes.iter().any(|h| {
        let (z, _) = h.path.state(x[0]);
        let d2 = (x[1] - z[0]).powi(2) + (x[2] - z[1]).powi(2) + (x[3] - z[2]).powi(2);
        let r = margin * (h.horizon() * h.horizon() + h.a * h.a).sqrt();
        d2 < r * r
    })
}

/// Each pixel's initial photon momentum `p_μ` (row-major), for a static camera at `cam.pos` at time `t_cam`
/// looking at the origin: the look direction `n` in the static observer's tetrad, `k = e₀ − nⁱ eᵢ` (a photon
/// arriving from `n`), lowered with the metric. Shared by the CPU renderer and the GPU preview.
pub fn initial_momenta(scene: &Scene, cam: &Camera, t_cam: f64) -> Vec<[f64; 4]> {
    let st = Spacetime(scene);
    let x0 = [t_cam, cam.pos[0], cam.pos[1], cam.pos[2]];
    let e = tetrad(&st, &x0);
    let fwd = nrm(sub([0.0; 3], cam.pos));
    let right = nrm(cross(fwd, [0.0, 0.0, 1.0]));
    let up = cross(right, fwd);
    let tan_h = (0.5 * cam.fov_deg).to_radians().tan();
    let g: M4<f64> = st.components(&x0);
    (0..cam.w * cam.h)
        .map(|ix| {
            let (px, py) = (ix % cam.w, ix / cam.w);
            let sx = ((px as f64 + 0.5) / cam.w as f64 * 2.0 - 1.0) * tan_h;
            let sy = (1.0 - (py as f64 + 0.5) / cam.h as f64 * 2.0) * tan_h * cam.h as f64
                / cam.w as f64;
            // Look direction in the coordinate-aligned tetrad.
            let n = nrm([
                fwd[0] + sx * right[0] + sy * up[0],
                fwd[1] + sx * right[1] + sy * up[1],
                fwd[2] + sx * right[2] + sy * up[2],
            ]);
            // Photon arriving from n travels along −n: k = e₀ − nⁱ eᵢ.
            let mut k = [0.0; 4];
            for i in 0..4 {
                k[i] = e[0][i] - n[0] * e[1][i] - n[1] * e[2][i] - n[2] * e[3][i];
            }
            let mut p = [0.0; 4];
            for a in 0..4 {
                for b in 0..4 {
                    p[a] += g[a][b] * k[b];
                }
            }
            p
        })
        .collect()
}

/// Render the scene at camera time `t_cam` (fast path; the same frame as [`render_reference`], bit for bit).
pub fn render(scene: &Scene, cam: &Camera, t_cam: f64, sky: &Sky, r_sky: f64) -> Frame {
    render_path(scene, cam, t_cam, sky, r_sky, false)
}

/// Render with the reference geodesic equations ([`geodesic_rhs`]: one `f64` and four `Dual` metric evaluations
/// per call), the oracle that the fast path ([`geodesic_rhs_jet`]) is checked against.
pub fn render_reference(scene: &Scene, cam: &Camera, t_cam: f64, sky: &Sky, r_sky: f64) -> Frame {
    render_path(scene, cam, t_cam, sky, r_sky, true)
}

/// Render with the reference (`true`) or fast (`false`) geodesic equations.
pub fn render_path(
    scene: &Scene,
    cam: &Camera,
    t_cam: f64,
    sky: &Sky,
    r_sky: f64,
    reference: bool,
) -> Frame {
    let st = Spacetime(scene);
    let x0 = [t_cam, cam.pos[0], cam.pos[1], cam.pos[2]];
    let p0 = initial_momenta(scene, cam, t_cam);
    let opts = Options {
        rtol: 1e-6,
        atol: 1e-8,
        h0: 0.5,
        h_max: 20.0,
        max_steps: 20_000,
    };
    let rhs = |y: &[f64; 8]| {
        if reference {
            geodesic_rhs(&st, y)
        } else {
            geodesic_rhs_jet(&st, y)
        }
    };
    // One task per pixel (rayon splits the range adaptively), so slow rays near the shadows balance across cores.
    // (colour, earliest time, fate, steps, sky direction) per pixel.
    type Px = ([f32; 3], f64, u8, u32, [f32; 3]);
    let px_out: Vec<Px> = (0..cam.w * cam.h)
        .into_par_iter()
        .map(|ix| {
            {
                let p = p0[ix];
                let y0 = [x0[0], x0[1], x0[2], x0[3], p[0], p[1], p[2], p[3]];
                let out = integrate(
                    rhs,
                    y0,
                    -1e6,
                    opts,
                    |y| {
                        let xx = [y[0], y[1], y[2], y[3]];
                        let holes = if y[0] < scene.t_c + 0.5 * scene.blend {
                            &scene.pair
                        } else {
                            &scene.remnant
                        };
                        // Traced backwards, a ray that would have fallen in hugs the horizon as t → −∞ instead of
                        // crossing it (ingoing Kerr–Schild coordinates), so capture is called at a small margin
                        // outside the horizon spheroid, and a ray older than `max_age` is taken as captured too.
                        if near_a_hole(holes, &xx, CAPTURE_MARGIN) || y[0] < t_cam - MAX_AGE {
                            Some(1)
                        } else if y[1] * y[1] + y[2] * y[2] + y[3] * y[3] > r_sky * r_sky {
                            Some(2)
                        } else {
                            None
                        }
                    },
                    |_, _| {},
                );
                let mut dir = [0.0f32; 3];
                let c = if out.stop == Stop::Event(2) {
                    let xx = [out.y[0], out.y[1], out.y[2], out.y[3]];
                    let u = grkit_metric::metric::raise(
                        &st,
                        &xx,
                        &[out.y[4], out.y[5], out.y[6], out.y[7]],
                    );
                    // The photon came from −u (forward velocity), i.e. from direction −u_spatial.
                    let d = nrm([-u[1], -u[2], -u[3]]);
                    dir = [d[0] as f32, d[1] as f32, d[2] as f32];
                    sky_colour(sky, d)
                } else {
                    [0.0, 0.0, 0.0]
                };
                let fate = match out.stop {
                    Stop::Event(c) => c as u8,
                    _ => 0,
                };
                (
                    [c[0] as f32, c[1] as f32, c[2] as f32],
                    out.y[0],
                    fate,
                    out.steps as u32,
                    dir,
                )
            }
        })
        .collect();
    let mut rgb = Vec::with_capacity(cam.w * cam.h);
    let mut t_min = f64::INFINITY;
    let (mut steps, mut fate, mut dir) = (Vec::with_capacity(cam.w * cam.h), vec![], vec![]);
    for (c, t, f, n, d) in px_out {
        rgb.push(c);
        dir.push(d);
        t_min = t_min.min(t);
        fate.push(f);
        steps.push(n);
    }
    let captured = fate.iter().filter(|&&f| f == 1).count();
    Frame {
        rgb,
        t_min,
        captured,
        steps,
        fate,
        dir,
    }
}

/// 8-bit binary PPM with the Kerr camera's tone map, `1 − e^{−2x}`.
pub fn ppm(frame: &Frame, w: usize, h: usize, gain: f64) -> Vec<u8> {
    let mut out = format!("P6\n{w} {h}\n255\n").into_bytes();
    for p in &frame.rgb[..w * h] {
        for c in p {
            let x = (*c as f64 * gain).max(0.0);
            out.push(((1.0 - (-2.0 * x).exp()) * 255.0 + 0.5) as u8);
        }
    }
    out
}
