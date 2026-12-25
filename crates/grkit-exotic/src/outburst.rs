//! A ball of dust that comes out of a white hole, rises to rest and falls back into a black hole, watched from a
//! fixed place. M = 1.
//!
//! This is the whole of a closed, dust-filled Friedmann ball joined to the empty space round it (Oppenheimer &
//! Snyder's collapse, 1939, together with its own time reverse): an exact solution, still idealised, since nothing
//! prepares the singularity it starts from. Outside the ball the metric is Schwarzschild's, in regions IV, I and II of
//! the extension; the surface is the [`Cycloid`](grkit_bridges::Cycloid) of `grkit-bridges`. Only light from the surface and from the sky is
//! drawn. The surface keeps one temperature, which is a drawing choice: real dust would start hot and cool.
//!
//! # What must be seen, before any picture
//!
//! With `u = t − r*` constant along light that leaves radially, the eye at time `t` looks at the surface at
//! `u = t − r*(eye)`. The first light left the singularity itself, and comes with `g → ∞` in the middle of the disc. There
//! the light has `ω/E = (1 + ṙ²b²/r²)/(E₀ + ṙw)`, so off the middle, where `b > 0`, the same early light is *lowered*
//! without bound. The eye sees a blue point that opens into a disc, and the disc fills before the ball has grown past
//! `r = 3`. Later the edge of the ball is the edge. At the end the surface nears `r = 2` going in, `u → ∞`, and the
//! light fades with `e^{−t/4}` like any collapse.

use crate::hit::{Fate, Hit};
use crate::hole::{tortoise, Inside, Launch, WhiteHole};
use core::f64::consts::PI;
use libm::{asin, cos, fabs, log, sin, sqrt};
use rayon::prelude::*;

/// The scene.
#[derive(Clone, Debug)]
pub struct Outburst {
    /// The eye's place; its `inside` is what is seen before the ball comes out.
    pub hole: WhiteHole,
    /// Largest radius of the ball, between 2 and the eye's.
    pub r_max: f64,
    /// `(u, r)` of the surface at equal steps of the cycloid's angle, up to the black hole's horizon.
    path: Vec<(f64, f64)>,
    /// The angle at which the surface enters the black hole.
    eta_in: f64,
}

/// `(u, r)` of the surface at angle `eta`: `u = −4 ln(−U)` with Kruskal's `U` in closed form, its exponential undone.
pub fn surface(r_max: f64, eta: f64) -> (f64, f64) {
    let (sh, ch) = (sin(0.5 * eta), cos(0.5 * eta));
    let r = r_max * ch * ch;
    let alpha = sqrt(0.5 * r_max - 1.0);
    let phase = 0.5 * alpha * (eta + 0.25 * r_max * (eta + sin(eta)));
    (-4.0 * (log(alpha * ch - sh) + 0.25 * r - phase), r)
}

impl Outburst {
    /// `None` unless `2 < r_max < r_eye` and the eye is outside `r = 3`.
    pub fn new(r_eye: f64, r_max: f64) -> Option<Self> {
        let hole = WhiteHole::neutral(r_eye, Inside::Dark)?;
        if !(r_max > 2.0 && r_max < r_eye) {
            return None;
        }
        // tan ½η = α, held a little short of the horizon, where u is infinite
        let eta_in = 2.0 * libm::atan(sqrt(0.5 * r_max - 1.0));
        let n = 20_000;
        let path = (0..=n)
            .map(|i| {
                // closer together at both ends
                let s = i as f64 / n as f64;
                let e = -PI + (eta_in + PI) * s * s * (3.0 - 2.0 * s);
                surface(r_max, e.min(eta_in * (1.0 - 1e-14)))
            })
            .collect();
        Some(Outburst {
            hole,
            r_max,
            path,
            eta_in,
        })
    }
    /// When light that leaves the singularity radially with the surface reaches the eye, in its clock's time from the
    /// moment at which it sees the ball at its largest. Negative.
    pub fn first_light(&self) -> f64 {
        (self.path[0].0 - surface(self.r_max, 0.0).0) * sqrt(self.hole.a(self.hole.r_eye))
    }
    /// Radius of the surface at `u`, 0 before it comes out.
    fn radius(&self, u: f64) -> f64 {
        let p = &self.path;
        if u <= p[0].0 {
            return 0.0;
        }
        let i = p.partition_point(|q| q.0 < u).min(p.len() - 1);
        let (a, b) = (p[i - 1], p[i]);
        if u >= b.0 {
            return b.1;
        }
        a.1 + (b.1 - a.1) * (u - a.0) / (b.0 - a.0)
    }
    /// The surface's cycloid angle at `u`, by bisection on the closed form.
    fn eta(&self, u: f64) -> f64 {
        let (mut lo, mut hi) = (-PI, self.eta_in);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if surface(self.r_max, m).0 < u {
                lo = m;
            } else {
                hi = m;
            }
        }
        0.5 * (lo + hi)
    }

    /// What is seen along `d` when the eye's clock reads `tau`, zero when the middle of the disc shows the ball at its
    /// largest. The path is stepped with `n` steps to a radian; `u` comes along by `du/dσ = −b²/(1 + w)`.
    pub fn ray(&self, tau: f64, d: &[f64; 3], n: f64) -> Hit {
        let s = &self.hole;
        let l: Launch = s.launch(d);
        let b2 = l.b * l.b;
        let top = surface(self.r_max, 0.0).0;
        let u_eye = top + tau / sqrt(s.a(s.r_eye));
        let f = |y: &[f64; 3]| {
            let (x, w) = (y[0], y[1]);
            // (1 − w)/A without its cancellation at w = 1; away from it on the way in from the sky
            let back = if w > -0.5 {
                b2 / (1.0 + w)
            } else {
                (1.0 - w) / (x * x * (1.0 - 2.0 * x))
            };
            [w, -b2 * x * (1.0 - 3.0 * x), -back]
        };
        let step = |y: &[f64; 3], h: f64| {
            let go = |c: f64, k: &[f64; 3]| {
                [
                    y[0] + c * h * k[0],
                    y[1] + c * h * k[1],
                    y[2] + c * h * k[2],
                ]
            };
            let k1 = f(y);
            let k2 = f(&go(0.5, &k1));
            let k3 = f(&go(0.5, &k2));
            let k4 = f(&go(1.0, &k3));
            let z: [f64; 3] =
                core::array::from_fn(|i| y[i] + h / 6.0 * (k1[i] + 2.0 * (k2[i] + k3[i]) + k4[i]));
            z
        };
        // > 0 outside the ball. The interpolated radius only brackets; the landing uses the closed form.
        let gap = |y: &[f64; 3]| 1.0 / y[0] - self.radius(y[2]);
        let exact = |y: &[f64; 3]| 1.0 / y[0] - surface(self.r_max, self.eta(y[2])).1;
        let mut y = [1.0 / s.r_eye, l.w, u_eye];
        let mut sig = 0.0;
        let still = 1.0 / sqrt(s.a(s.r_eye));
        for _ in 0..100_000 {
            let x = y[0];
            let mut h = 1.0 / (n * sqrt(0.25 + b2 * (1.0 + 6.0 * x)));
            if y[1] < -0.5 && x < 1.0 / self.r_max {
                // on the way out to the sky, clear of the ball: straight to the closed form
                let (_, phi) = crate::hole::closed::sweep(s, &l);
                return Hit {
                    fate: Fate::Sky,
                    dir: [cos(phi), sin(phi) * l.across[1], sin(phi) * l.across[2]],
                    g: still,
                };
            }
            h = h.min(0.2 * x / fabs(y[1]).max(1e-3) + 1e-3);
            let z = step(&y, h);
            if z[0] <= 0.0 {
                let (_, phi) = crate::hole::closed::sweep(s, &l);
                return Hit {
                    fate: Fate::Sky,
                    dir: [cos(phi), sin(phi) * l.across[1], sin(phi) * l.across[2]],
                    g: still,
                };
            }
            if gap(&z) <= 0.0 {
                let (mut lo, mut hi) = (0.0, h);
                for _ in 0..50 {
                    let m = 0.5 * (lo + hi);
                    if exact(&step(&y, m)) > 0.0 {
                        lo = m;
                    } else {
                        hi = m;
                    }
                }
                let e = step(&y, hi);
                return self.lit(&l, &e, l.b * (sig + hi));
            }
            if z[0] > 200.0 || l.b * sig > 60.0 {
                return Hit::DARK; // the past singularity, or circling
            }
            y = z;
            sig += h;
        }
        Hit::DARK
    }

    /// The hit on the surface where the ray's state is `y`.
    fn lit(&self, l: &Launch, y: &[f64; 3], phi: f64) -> Hit {
        let eta = self.eta(y[2]);
        let r = 1.0 / y[0];
        let e2 = 1.0 - 2.0 / self.r_max;
        let a = self.hole.a(r);
        let rdot = -libm::copysign(sqrt((e2 - a).max(0.0)), eta);
        let along = rdot * y[1];
        let e = sqrt(e2);
        // ω/E = (E₀ − ṙw)/A
        let omega = if along > 0.0 {
            (1.0 + (e2 - a) * l.b * l.b * y[0] * y[0]) / (e + along)
        } else {
            (e - along) / a
        };
        if !(omega > 0.0) {
            return Hit::DARK;
        }
        Hit {
            fate: Fate::Surface,
            dir: [cos(phi), sin(phi) * l.across[1], sin(phi) * l.across[2]],
            g: 1.0 / (omega * sqrt(self.hole.a(self.hole.r_eye))),
        }
    }

    /// Everything seen at `tau`, as a function of the one angle it depends on.
    pub fn table(&self, tau: f64, n: f64) -> Table<'_> {
        let edge = self.hole.edge();
        let far = 1.05 * self.widest().max(edge);
        let mut psi: Vec<f64> = (0..=2400).map(|i| far * i as f64 / 2400.0).collect();
        // closer and closer to the critical ray, from both sides
        for i in 0..800 {
            let e = edge * libm::pow(10.0, -1.0 - 9.0 * i as f64 / 800.0);
            psi.extend([edge - e, edge + e]);
        }
        psi.sort_by(f64::total_cmp);
        let rows = psi
            .par_iter()
            .map(|&a| (a, self.ray(tau, &[-cos(a), sin(a), 0.0], n)))
            .collect::<Vec<_>>();
        // unwrap the angle round the ball, so that neighbours can be interpolated
        let mut phi = Vec::with_capacity(rows.len());
        let mut last = 0.0;
        for (_, h) in &rows {
            let mut p = libm::atan2(h.dir[1], h.dir[0]);
            while p < last - PI {
                p += 2.0 * PI;
            }
            if h.fate == Fate::Surface {
                last = p;
            }
            phi.push(p);
        }
        Table {
            burst: self,
            tau,
            n,
            rows,
            phi,
        }
    }

    /// Light time zero: `u` of the light that the eye receives at `tau`.
    pub fn u_at(&self, tau: f64) -> f64 {
        surface(self.r_max, 0.0).0 + tau / sqrt(self.hole.a(self.hole.r_eye))
    }
    /// The eye's static time when its clock reads `tau`, with `u = t − r*`.
    pub fn t_at(&self, tau: f64) -> f64 {
        self.u_at(tau) + tortoise(self.hole.r_eye)
    }
    /// Angle from the middle to the edge of the ball at its largest, at rest: `sin ψ = b√A/r_eye` with `b = r/√A(r)`.
    pub fn widest(&self) -> f64 {
        let (r, s) = (self.r_max.max(3.0), &self.hole);
        asin(r / sqrt(s.a(r)) * sqrt(s.a(s.r_eye)) / s.r_eye)
    }
}

/// [`Outburst::ray`] tabulated for one moment: where two neighbours see the ball the hit is interpolated, where they
/// see the sky the closed form is used, and where they differ the ray is traced.
pub struct Table<'a> {
    burst: &'a Outburst,
    tau: f64,
    n: f64,
    rows: Vec<(f64, Hit)>,
    phi: Vec<f64>,
}

impl Table<'_> {
    /// What is seen along `d`.
    pub fn ray(&self, d: &[f64; 3]) -> Hit {
        let s = sqrt(d[1] * d[1] + d[2] * d[2]);
        let psi = libm::atan2(s, -d[0]);
        let i = self.rows.partition_point(|r| r.0 <= psi);
        if i == self.rows.len() {
            return crate::hole::closed::ray(&self.burst.hole, d);
        }
        let (a, b) = (&self.rows[i - 1], &self.rows[i]);
        match (a.1.fate, b.1.fate) {
            (Fate::Sky, Fate::Sky) => crate::hole::closed::ray(&self.burst.hole, d),
            (Fate::Dark, Fate::Dark) => Hit::DARK,
            (Fate::Surface, Fate::Surface) if s > 0.0 => {
                let t = (psi - a.0) / (b.0 - a.0);
                let phi = self.phi[i - 1] + t * (self.phi[i] - self.phi[i - 1]);
                Hit {
                    fate: Fate::Surface,
                    dir: [cos(phi), sin(phi) * d[1] / s, sin(phi) * d[2] / s],
                    g: a.1.g * libm::pow(b.1.g / a.1.g, t),
                }
            }
            _ => self.burst.ray(self.tau, d, self.n),
        }
    }
}
