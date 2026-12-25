//! From a warp bubble's centre, and from outside as one goes by.
//!
//! The metric is prescribed, `ds² = −dt² + |dx − β dt|²`, with [`Wall`] for profile: exactly flat inside and outside,
//! so a ray is a straight line but for its crossings of the wall. Constant speed `v` along +x, any `v`: the bubble is
//! eternal, neither made nor stopped, and no picture here is a journey.
//!
//! In the bubble's chart `X = x − vt`, with `w = β − v x̂`, light of momentum `p` and direction `n = p/|p|` moves as
//!
//! `dX/dt = n + w`,  `dp/dt = −∇(β·p)`,  `E = |p| + w·p` constant.
//!
//! # Whose light arrives
//!
//! A clock at the centre and a clock at rest far away both read `t`, and both measure `|p|`. So with `n` the light's
//! direction of travel outside, whatever happened in the wall,
//!
//! - the **passenger** sees the far sky at `g = 1 − v n_x`, and for `v > 1` nothing with `n_x ≥ 1/v`: a cap of the sky around
//!   the point astern, `(1 − 1/v)/2` of all of it, never arrives;
//! - an **observer outside** sees the ship at `g = 1/(1 − v n_x)`, and for `v > 1` *only* light with `n_x < 1/v`, because
//!   light from the ship has `E > 0`. A source faster than light in flat space would show two images, one running backwards.
//!   The backward one is made of light with `n_x > 1/v`, that is `E < 0`, which no light from inside has, so it is missing.
//!   (The wall can still bend light from the ship to the eye by two ways at once, as Natário's does for a while.) The ship appears
//!   when the edge of its signals, the Mach cone, sweeps over the eye, without warning and raised without bound at
//!   first, and then recedes ahead at `g → 1/(1 + v)`;
//! - the sky seen through or past the wall has `g = (1 − v n_far)/(1 − v n_eye)`.
//!
//! **Black parts.** Two kinds. Light that lingered at a horizon arrives with `g` as good as zero: it is sky, and too low to
//! see. And in Natário's flow the wall itself streams against the flight at up to 3.3 v (for a wall from 1 to 1.5), so
//! light can be caught in the wall although the bubble is slower than light; such a ray, followed back, never leaves
//! it. That is a past horizon, and as with a white hole nothing says what shines there: [`Fate::Dark`].

use crate::camera::dot;
use crate::hit::{Fate, Hit};
use grkit_metric::geodesic::trace_wide;
use grkit_metric::metric::{geodesic_rhs_jet, norm_covector};
use grkit_metric::ode::{integrate_high_order, Options, Stop};
use grkit_prec::BigF;
use grkit_warp::{Bubble, Comoving, Flow, Wall};
use libm::{atan2, cos, fabs, sin, sqrt};
use rayon::prelude::*;

/// Who looks.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Eye {
    /// The passenger, at rest at the centre.
    Centre,
    /// Someone at rest outside, at this place from the bubble's centre at the moment of looking.
    Outside([f64; 3]),
}

/// The scene. The far sky is at rest; the eye's axes are the world's.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Flight {
    pub v: f64,
    pub flow: Flow,
    /// Radii between which the wall lies.
    pub inner: f64,
    pub outer: f64,
    /// Radius of the ship, a ball at rest at the centre; 0 for none. The passenger does not see it.
    pub ship: f64,
    pub eye: Eye,
}

/// Longest time a ray is followed back, in units of the outer radius.
const T_MAX: f64 = 60.0;
/// Light whose frequency, followed back, has grown this much without leaving the wall is held at a horizon there.
const HELD: f64 = 1e100;

impl Flight {
    /// `None` unless `0 < inner < outer`, `0 ≤ ship < inner`, and an eye outside is outside.
    pub fn new(v: f64, flow: Flow, inner: f64, outer: f64, ship: f64, eye: Eye) -> Option<Self> {
        let out = match eye {
            Eye::Centre => true,
            Eye::Outside(p) => dot(&p, &p) > outer * outer,
        };
        (v.is_finite() && inner > 0.0 && outer > inner && (0.0..inner).contains(&ship) && out)
            .then_some(Flight {
                v,
                flow,
                inner,
                outer,
                ship,
                eye,
            })
    }
    /// The metric of `grkit-warp`.
    pub fn bubble(&self) -> Bubble<Wall> {
        Bubble {
            v: self.v,
            shape: Wall::new(self.inner, self.outer),
            flow: self.flow,
        }
    }
    /// The part of the sky that never reaches the passenger.
    pub fn unseen(&self) -> f64 {
        if self.v > 1.0 {
            0.5 * (1.0 - 1.0 / self.v)
        } else {
            0.0
        }
    }
    /// Where the eye is in the bubble's chart.
    pub fn at(&self) -> [f64; 3] {
        match self.eye {
            Eye::Centre => [0.0; 3],
            Eye::Outside(p) => p,
        }
    }
    /// `E` of light that the eye receives with frequency 1 and direction of travel `n`.
    pub fn energy(&self, n: &[f64; 3]) -> f64 {
        match self.eye {
            Eye::Centre => 1.0,
            Eye::Outside(_) => 1.0 - self.v * n[0],
        }
    }
    /// The far sky, for light that travels along `n` there with frequency `size` for each unit at the eye. With `e` that
    /// is `g = (1 − v n_x)/E`, but where light has lingered at a horizon `g` is as good as zero, and only `1/size` keeps
    /// its figures.
    fn far(&self, n: &[f64; 3], size: f64) -> Hit {
        Hit {
            fate: Fate::Sky,
            dir: n.map(|c| -c),
            g: 1.0 / size,
        }
    }
    /// Light that never met the bubble. Said outright, since `E` may be 0 here.
    fn untouched(n: &[f64; 3]) -> Hit {
        Hit {
            fate: Fate::Sky,
            dir: n.map(|c| -c),
            g: 1.0,
        }
    }
    fn sky(&self, e: f64, n: &[f64; 3]) -> Hit {
        Hit {
            fate: Fate::Sky,
            dir: n.map(|c| -c),
            g: (1.0 - self.v * n[0]) / e,
        }
    }
    /// Straight back in time outside the bubble, from `x` with direction of travel `n`: the time to its outer sphere,
    /// if the line meets it. The point moves as `x − (n − v x̂)s`.
    pub fn entry(&self, x: &[f64; 3], n: &[f64; 3]) -> Option<f64> {
        let c = [self.v - n[0], -n[1], -n[2]];
        first(x, &c, self.outer)
    }
    /// Straight back through the flat inside, from `x`: the ship, if the line meets it.
    pub fn ship_hit(&self, x: &[f64; 3], n: &[f64; 3], e: f64) -> Option<Hit> {
        if self.ship == 0.0 {
            return None;
        }
        let c = n.map(|v| -v);
        let s = first(x, &c, self.ship)?;
        Some(Hit {
            fate: Fate::Surface,
            dir: core::array::from_fn(|i| (x[i] + c[i] * s) / self.ship),
            g: 1.0 / e,
        })
    }
}

/// The first `s > 0` with `|x + c s| = r`, for `x` outside the sphere.
pub(crate) fn first(x: &[f64; 3], c: &[f64; 3], r: f64) -> Option<f64> {
    let (c2, xc) = (dot(c, c), dot(x, c));
    if !(xc < 0.0) {
        return None;
    }
    // distance² of the line from the centre, without the difference of two squares
    let m = crate::camera::cross(x, c);
    let d = r * r * c2 - dot(&m, &m);
    if d < 0.0 {
        return None;
    }
    let gap = dot(x, x) - r * r;
    Some(gap / (-xc + sqrt(d)))
}

/// The gradient of the flow in the wall at `x`: returns `∇(β·p)` and `β`, by hand.
#[inline(always)]
pub(crate) fn drag(f: &Flight, x: &[f64; 3], p: &[f64; 3]) -> ([f64; 3], [f64; 3]) {
    let r2 = dot(x, x);
    let r = sqrt(r2);
    let w = f.outer - f.inner;
    let q = ((f.outer - r) / w).clamp(0.0, 1.0);
    let k = 1.0 - q;
    let q2 = q * q;
    let (qk, h0) = (q * k, 1.0 / (r + 1e-300));
    let prof = q2 * q2 * (35.0 - q * (84.0 - q * (70.0 - 20.0 * q)));
    // h = f′/2r, and its own derivative over r
    let d1 = -140.0 * qk * qk * qk / w;
    let h = 0.5 * d1 * h0;
    let v = f.v;
    match f.flow {
        Flow::Alcubierre => {
            let c = 2.0 * v * h * p[0];
            (x.map(|a| c * a), [v * prof, 0.0, 0.0])
        }
        Flow::Natario => {
            let d2 = 420.0 * qk * qk * (1.0 - 2.0 * q) / (w * w);
            let hr = 0.5 * (d2 - d1 * h0) * h0 * h0;
            let rho2 = x[1] * x[1] + x[2] * x[2];
            let side = x[1] * p[1] + x[2] * p[2];
            // β·p = v[(f + hρ²)p_x − h X s], s = y p_y + z p_z
            let common = v * ((2.0 * h + hr * rho2) * p[0] - hr * x[0] * side);
            let vh = v * h;
            (
                [
                    common * x[0] - vh * side,
                    common * x[1] + vh * (2.0 * x[1] * p[0] - x[0] * p[1]),
                    common * x[2] + vh * (2.0 * x[2] * p[0] - x[0] * p[2]),
                ],
                [v * (prof + h * rho2), -vh * x[0] * x[1], -vh * x[0] * x[2]],
            )
        }
    }
}

/// Engine 1: ray optics in a moving medium, in coordinate time, eight rays at a time by a fixed fourth-order rule. The
/// flat parts are crossed in one stride each.
pub mod optics {
    use super::*;

    /// Rays per batch.
    pub const LANES: usize = 8;
    type V = [f64; LANES];
    type S = [V; 6];

    /// Worst change of `E` along a ray, over `|p|` where it is worst.
    #[derive(Clone, Copy, Debug, Default)]
    pub struct Drift(pub f64);

    /// Right side for all lanes; `∇(β·p)` as in [`drag`], written so that it vectorises.
    #[inline(always)]
    fn rhs(f: &Flight, y: &S) -> S {
        let mut o = [[0.0; LANES]; 6];
        for i in 0..LANES {
            let x = [y[0][i], y[1][i], y[2][i]];
            let p = [y[3][i], y[4][i], y[5][i]];
            let (g, b) = drag(f, &x, &p);
            let inv = 1.0 / sqrt(dot(&p, &p));
            // back in time
            o[0][i] = -(p[0] * inv + b[0] - f.v);
            o[1][i] = -(p[1] * inv + b[1]);
            o[2][i] = -(p[2] * inv + b[2]);
            o[3][i] = g[0];
            o[4][i] = g[1];
            o[5][i] = g[2];
        }
        o
    }

    #[inline(always)]
    fn step(f: &Flight, y: &S, h: f64) -> S {
        let go = |c: f64, k: &S| -> S {
            let mut o = *y;
            for (o, k) in o.iter_mut().zip(k) {
                for i in 0..LANES {
                    o[i] += c * h * k[i];
                }
            }
            o
        };
        let k1 = rhs(f, y);
        let k2 = rhs(f, &go(0.5, &k1));
        let k3 = rhs(f, &go(0.5, &k2));
        let k4 = rhs(f, &go(1.0, &k3));
        let mut o = *y;
        for c in 0..6 {
            for i in 0..LANES {
                o[c][i] += h / 6.0 * (k1[c][i] + 2.0 * (k2[c][i] + k3[c][i]) + k4[c][i]);
            }
        }
        o
    }

    /// Up to [`LANES`] rays, each step `1/n` of the time in which the fastest light crosses the wall.
    pub fn batch(f: &Flight, d: &[[f64; 3]], n: f64, out: &mut [Hit]) -> Drift {
        let m = d.len();
        let h = (f.outer - f.inner) / (n * (1.0 + fabs(f.v)));
        let mut y: S = [[0.0; LANES]; 6];
        let mut e = [1.0; LANES];
        let mut open = [false; LANES];
        for i in 0..LANES {
            let dir = d[i.min(m - 1)].map(|c| -c);
            let mut x = f.at();
            e[i] = f.energy(&dir);
            let live = match f.eye {
                Eye::Centre => {
                    // to the wall, in one stride
                    x = dir.map(|c| -c * f.inner);
                    true
                }
                Eye::Outside(_) => match f.entry(&x, &dir) {
                    Some(s) => {
                        x = [
                            x[0] - (dir[0] - f.v) * s,
                            x[1] - dir[1] * s,
                            x[2] - dir[2] * s,
                        ];
                        true
                    }
                    None => false,
                },
            };
            for c in 0..3 {
                y[c][i] = x[c];
                y[3 + c][i] = dir[c];
            }
            if i < m {
                open[i] = live;
                if !live {
                    out[i] = Flight::untouched(&dir);
                }
            } else {
                // idle lane: anywhere harmless
                y[0][i] = 3.0 * f.outer;
            }
        }
        let mut drift = 0.0f64;
        let steps = (T_MAX * f.outer / h) as usize;
        for _ in 0..steps {
            if !open.iter().any(|&o| o) {
                break;
            }
            y = step(f, &y, h);
            for i in 0..m {
                if !open[i] {
                    continue;
                }
                let x = [y[0][i], y[1][i], y[2][i]];
                let p = [y[3][i], y[4][i], y[5][i]];
                let r2 = dot(&x, &x);
                let size2 = dot(&p, &p);
                if !(size2 < HELD * HELD) {
                    open[i] = false;
                    out[i] = Hit::DARK;
                    continue;
                }
                if r2 < f.outer * f.outer && r2 > f.inner * f.inner {
                    continue;
                }
                let size = sqrt(size2);
                let nn = p.map(|c| c / size);
                if r2 >= f.outer * f.outer {
                    let vr = -(x[0] * (nn[0] - f.v) + x[1] * nn[1] + x[2] * nn[2]);
                    if vr > 0.0 {
                        open[i] = false;
                        out[i] = f.far(&nn, size);
                        drift = drift.max(fabs(size * (1.0 - f.v * nn[0]) - e[i]) / size.max(1.0));
                    }
                } else if dot(&x, &nn) > 0.0 {
                    // in the flat inside, on the way in: the ship, or across to the wall
                    drift = drift.max(fabs(size - e[i]) / size.max(1.0));
                    if let Some(hit) = f.ship_hit(&x, &nn, e[i]) {
                        open[i] = false;
                        out[i] = hit;
                        continue;
                    }
                    let b = dot(&x, &nn);
                    let s = b + sqrt((b * b + f.inner * f.inner - r2).max(0.0));
                    for c in 0..3 {
                        y[c][i] = x[c] - nn[c] * s;
                    }
                }
            }
        }
        for i in 0..m {
            if open[i] {
                out[i] = Hit::DARK;
            }
        }
        Drift(drift)
    }
}

/// Engine 2: Hamilton's equations in four dimensions for `grkit-warp`'s metric, differentiated by forward-mode duals,
/// order 8, adaptive, in affine parameter. The steps are short enough not to jump over the wall.
pub mod hamilton {
    use super::*;

    /// A traced ray, with the worst `|g^μν p_μ p_ν|/|p|²` on the way. `p_t` is constant to the last bit.
    #[derive(Clone, Copy, Debug)]
    pub struct Traced {
        pub hit: Hit,
        pub null: f64,
        pub steps: usize,
    }

    /// One ray at tolerance `rtol` a step.
    pub fn ray(f: &Flight, d: &[f64; 3], rtol: f64) -> Traced {
        let m = Comoving(f.bubble());
        let n = d.map(|c| -c);
        let (mut x, e) = (f.at(), f.energy(&n));
        if let Eye::Outside(_) = f.eye {
            // up to the wall nothing happens; start just short of it
            match f.entry(&x, &n) {
                Some(s) => {
                    let s = s * (1.0 - 1e-9);
                    x = [x[0] - (n[0] - f.v) * s, x[1] - n[1] * s, x[2] - n[2] * s];
                }
                None => {
                    return Traced {
                        hit: Flight::untouched(&n),
                        null: 0.0,
                        steps: 0,
                    }
                }
            }
        }
        let y0 = [0.0, x[0], x[1], x[2], -e, n[0], n[1], n[2]];
        let wall = f.outer - f.inner;
        // The affine step is dt/ω, so it is bounded through ω: steps are taken in t instead.
        let rhs = |y: &[f64; 8]| {
            let v = geodesic_rhs_jet(&m, y);
            let k = -1.0 / v[0];
            v.map(|c| c * k)
        };
        let opts = Options {
            rtol,
            atol: rtol,
            h0: 1e-3 * wall,
            h_max: wall / (4.0 * (1.0 + fabs(f.v))),
            max_steps: 100_000,
        };
        let split = |y: &[f64; 8]| ([y[1], y[2], y[3]], [y[5], y[6], y[7]]);
        let mut hit = None;
        let mut null = 0.0f64;
        let o = integrate_high_order(
            rhs,
            y0,
            T_MAX * f.outer,
            opts,
            |y| {
                let (x, p) = split(y);
                let r2 = dot(&x, &x);
                let size = sqrt(dot(&p, &p));
                let nn = p.map(|c| c / size);
                if r2 <= f.inner * f.inner {
                    if f.eye != Eye::Centre && dot(&x, &nn) > 0.0 {
                        hit = f.ship_hit(&x, &nn, e);
                    }
                    return hit.map(|_| 1);
                }
                let vr = -(x[0] * (nn[0] - f.v) + x[1] * nn[1] + x[2] * nn[2]);
                (r2 > f.outer * f.outer && vr > 0.0).then_some(2)
            },
            |_, y| {
                let (_, p) = split(y);
                let g = norm_covector(&m, &[y[0], y[1], y[2], y[3]], &[y[4], y[5], y[6], y[7]]);
                null = null.max(fabs(g) / dot(&p, &p));
            },
        );
        let hit = match o.stop {
            Stop::Event(1) => hit.unwrap_or(Hit::DARK),
            Stop::Event(_) => {
                let p = split(&o.y).1;
                let size = sqrt(dot(&p, &p));
                f.far(&p.map(|c| c / size), size)
            }
            _ => Hit::DARK,
        };
        Traced {
            hit,
            null,
            steps: o.steps,
        }
    }
}

/// Engine 3, for the passenger only: every ray through the centre stays in a plane with the axis, so the whole view
/// is one function of one angle. Tabulated and interpolated, it colours a picture at no cost.
pub mod meridian {
    use super::*;

    /// The angle from the direction of flight at which the light set out, against the angle at which it is seen.
    #[derive(Clone, Debug)]
    pub struct Table {
        f: Flight,
        /// 1, or -1 for flight towards -x: the mirror image of flight towards x.
        way: f64,
        /// At equal steps of the seen angle from 0 to π, both angles from the direction of flight.
        from: Vec<f64>,
    }

    impl Table {
        /// `n` intervals, each ray traced by [`optics`] with `fine` steps to the wall.
        pub fn new(f: &Flight, n: usize, fine: f64) -> Self {
            assert_eq!(f.eye, Eye::Centre);
            let ahead = Flight { v: fabs(f.v), ..*f };
            let mut from = vec![0.0; n + 1];
            from.par_iter_mut().enumerate().for_each(|(i, a)| {
                let t = core::f64::consts::PI * i as f64 / n as f64;
                let mut h = [Hit::DARK];
                optics::batch(&ahead, &[[cos(t), sin(t), 0.0]], fine, &mut h);
                *a = if h[0].fate == Fate::Dark {
                    f64::NAN
                } else {
                    atan2(h[0].dir[1], h[0].dir[0])
                };
            });
            // straight astern the ray never gets out: carry the limit
            for i in 1..=n {
                if from[i].is_nan() {
                    from[i] = from[i - 1];
                }
            }
            if ahead.v <= 1.0 {
                from[n] = core::f64::consts::PI;
            }
            Table {
                f: *f,
                way: if f.v < 0.0 { -1.0 } else { 1.0 },
                from,
            }
        }
        /// One ray, by a cubic through the four nearest entries.
        pub fn ray(&self, d: &[f64; 3]) -> Hit {
            let s = sqrt(d[1] * d[1] + d[2] * d[2]);
            let n = self.from.len() - 1;
            let x = atan2(s, self.way * d[0]) / core::f64::consts::PI * n as f64;
            let i = (x as usize).clamp(1, n - 2);
            let t = x - i as f64;
            let y = &self.from[i - 1..i + 3];
            let a = -t * (t - 1.0) * (t - 2.0) / 6.0 * y[0]
                + (t + 1.0) * (t - 1.0) * (t - 2.0) / 2.0 * y[1]
                - (t + 1.0) * t * (t - 2.0) / 2.0 * y[2]
                + (t + 1.0) * t * (t - 1.0) / 6.0 * y[3];
            let k = if s > 0.0 { sin(a) / s } else { 0.0 };
            self.f.sky(1.0, &[-self.way * cos(a), -k * d[1], -k * d[2]])
        }
    }
}

/// The reference: Hamilton's equations for `grkit-warp`'s metric in a 128-bit float by extrapolation, 1e-20 a step. The
/// flat parts are straight lines, and every piece of the integration starts and ends on a side of the wall, where the
/// profile has a joint that a high-order rule must not step across. Slow; for samples.
pub mod reference {
    use super::*;
    use grkit_metric::real::Real;
    type Wide = BigF<4>;
    type P = [Wide; 3];

    fn c(x: f64) -> Wide {
        <Wide as Real>::cst(x)
    }
    fn wdot(a: &P, b: &P) -> Wide {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }
    /// The nearer (or farther) `s` with `|x + k s| = r`.
    fn meet(x: &P, k: &P, r: f64, far: bool) -> Wide {
        let (k2, xk) = (wdot(k, k), wdot(x, k));
        let root = Real::sqrt(xk * xk - k2 * (wdot(x, x) - c(r) * c(r)));
        (if far { root - xk } else { -xk - root }) / k2
    }

    /// One ray.
    pub fn ray(f: &Flight, d: &[f64; 3]) -> Hit {
        let m = Comoving(f.bubble());
        // the f64 direction is taken as exact, and made a unit vector in the wide type
        let dw = d.map(c);
        let size = Real::sqrt(wdot(&dw, &dw));
        let mut p: P = dw.map(|x| -(x / size));
        let mut x: P = f.at().map(c);
        let e = match f.eye {
            Eye::Centre => c(1.0),
            Eye::Outside(_) => c(1.0) - c(f.v) * p[0],
        };
        let vals = |a: &P| a.map(Real::val);
        let end = |p: &P| {
            let n = Real::sqrt(wdot(p, p));
            f.far(&vals(&p.map(|a| a / n)), n.val())
        };
        let k: P = match f.eye {
            Eye::Centre => p.map(|a| -a),
            Eye::Outside(_) => [c(f.v) - p[0], -p[1], -p[2]],
        };
        let s = match f.eye {
            Eye::Centre => meet(&x, &k, f.inner, true),
            Eye::Outside(_) => {
                if f.entry(&vals(&x), &vals(&p)).is_none() {
                    return end(&p);
                }
                meet(&x, &k, f.outer, false)
            }
        };
        x = core::array::from_fn(|i| x[i] + k[i] * s);
        let mut age = 0.0;
        while age < T_MAX * f.outer {
            // through the wall, from one of its sides to the next
            let mut y = [c(0.0), x[0], x[1], x[2], -e, p[0], p[1], p[2]];
            let radius = |y: &[Wide; 8]| Real::sqrt(wdot(&[y[1], y[2], y[3]], &[y[1], y[2], y[3]]));
            let mut left = false;
            let side = loop {
                let om = Real::sqrt(wdot(&[y[5], y[6], y[7]], &[y[5], y[6], y[7]])).val();
                let h = (f.outer - f.inner) / (6.0 * (1.0 + fabs(f.v)) * om);
                let opts = Options {
                    rtol: 1e-20,
                    atol: 1e-20,
                    h0: h,
                    h_max: h,
                    max_steps: 1000,
                };
                let go = |y: [Wide; 8], l: Wide| trace_wide(&m, y, l, opts, |_| None, None);
                let next = go(y, c(-h)).y;
                let r = radius(&next).val();
                let side = if r <= f.inner {
                    f.inner
                } else if r >= f.outer {
                    f.outer
                } else {
                    left = true;
                    y = next;
                    if fabs(y[0].val()) + age > T_MAX * f.outer {
                        return Hit::DARK;
                    }
                    continue;
                };
                if !left && fabs(radius(&y).val() - side) < 1e-12 {
                    // a graze: it left the side where it came in within one step
                    break side;
                }
                // land on it: secant from inside, never beyond, so the profile stays smooth
                let (mut a, mut ra) = (c(0.0), radius(&y) - c(side));
                let (mut b, mut rb) = (c(-0.5 * h), radius(&go(y, c(-0.5 * h)).y) - c(side));
                for _ in 0..60 {
                    if fabs(rb.val()) < 1e-26 || (ra - rb).is_zero() {
                        break;
                    }
                    let n = b - rb * (b - a) / (rb - ra);
                    (a, ra) = (b, rb);
                    b = n;
                    rb = radius(&go(y, b).y) - c(side);
                }
                y = go(y, b).y;
                break side;
            };
            age += fabs(y[0].val());
            x = [y[1], y[2], y[3]];
            p = [y[5], y[6], y[7]];
            if side == f.outer {
                return end(&p);
            }
            let n = Real::sqrt(wdot(&p, &p));
            let k: P = p.map(|a| -(a / n));
            if f.eye != Eye::Centre {
                if let Some(h) = f.ship_hit(&vals(&x), &vals(&k.map(|a| -a)), e.val()) {
                    return h;
                }
            }
            let s = meet(&x, &k, f.inner, true);
            x = core::array::from_fn(|i| x[i] + k[i] * s);
        }
        Hit::DARK
    }
}
