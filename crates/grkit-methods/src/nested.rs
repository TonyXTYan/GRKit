//! Two black holes without spin on a circle or a slow spiral, each put into the field of the other. Approximate, and close to the holes far better than two fields added up.
//!
//! [`crate::coalescence`] adds the fields of two holes. For light that passes them that is a fair picture. For gas that goes round one of them it is not good enough: near one hole the other one's
//! field is almost even, `Φ = m'/d`, and an even field does nothing but slow clocks and stretch rulers. Two fields that are only added up miss that the first hole has to be slowed and
//! stretched along with everything else, and the error, about `Φ` of that hole's own pull, is as large as the tide that one is after.
//!
//! **One hole** at rest has in isotropic coordinates, with `q = m/2r`,
//!
//! ```text
//!     ds² = −N² dt² + ψ⁴ dx²,    ψ = 1 + q,    N = (1 − q)/(1 + q),
//! ```
//!
//! and one that moves at `V` is that after a Lorentz transformation: with `4s = 1 − N²/ψ⁴` and `C = 4γ²s/(1 + 4γ²sV²)`,
//!
//! ```text
//!     lapse² = N² (1 − C V²),    shift = −C V,    inverse of the space part = ψ⁻⁴ (1 − C V⊗V),    r² = e² + γ² (V·e)².
//! ```
//!
//! **Two holes.** At the place of hole `a` the other one's field is taken as even. In the frame of somebody at rest there the hole is a hole like any other, of the mass `m` and with the speed `V` that it
//! has *there*. Brought back to the coordinates of both, that is two sums with slightly changed masses, and a slightly changed speed:
//!
//! ```text
//!     ψ = 1 + Σ m^ψ/2r,     N ψ = 1 − Σ m^N/2r,     m^ψ = m/(1 + Φ/2),     m^N = m (1 − Φ/2)/(1 + Φ/2)²,
//!     shift = −Σ C w,       w = v − 4s' v',          V = w (1 + Φ/2)³/(1 − Φ/2).
//! ```
//!
//! A term `s a·e` with the hole's acceleration `a` in the lapse makes the first order after Newton complete in this gauge (Blanchet 2014, §9; the metric there is the expansion of this one). Round one hole alone all of it is exact.
//!
//! **How good it is** is measured with Einstein's equations: what is left of the Ricci tensor, over the whole curvature, is 0.0012 round either of two equal holes 15.8 M apart where it is 0.025 for the
//! fields added up, and it falls as `1/d²` instead of `1/d` (`tests/nested.rs`). Nearer together than about 8 M it is an illustration like the other. There the correction is
//! [faded out](FADE), so that what is left in the end is one hole of the last mass at rest, without its spin.
//!
//! **Distances.** These coordinates are isotropic. [`Nested::drawn`] gives places in which a circle round a lonely hole is as long as `2π` times its radius, as in the coordinates of [`crate::coalescence`].

use crate::coalescence::{Coalescence, Two};
use grkit_metric::metric::{Metric, M4};
use grkit_metric::real::Real;

/// Closer than this, M, the holes stop being corrected for each other, as `1/(1 + (FADE/d)⁴)`.
pub const FADE: f64 = 5.0;
/// Inside so many times `m/2` from a hole, in isotropic coordinates, nothing comes back out. It is 2.5 m by the circumference: what moves inwards inside of 3 m, the orbit of light, never turns.
pub const LOST: f64 = 2.618_033_988_749_895;

/// So often [`Nested::undrawn`] comes nearer.
pub const UNDRAW: usize = 8;
/// So near, M, it has to have come, or the place is inside a hole, where nothing is drawn.
pub const FOUND: f64 = 0.05;

/// Two holes on their way.
#[derive(Clone, Debug)]
pub enum Pair<'a> {
    /// As they fall together.
    Falling(&'a Coalescence),
    /// Held on a circle as they never are, so that there is time for something else to settle.
    Held(Held),
}
/// Two holes that stay as far apart as they are.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Held {
    /// Masses, the heavier first. Together they are 1.
    pub m: [f64; 2],
    /// How far apart they are, M, in isotropic coordinates.
    pub apart: f64,
    /// How fast they go round, 1/M.
    pub omega: f64,
    /// The time at which the lighter one is in the direction `phase` from the heavier, M, and that angle.
    pub since: f64,
    /// See [`since`](Held::since).
    pub phase: f64,
}
/// The separation in isotropic coordinates for one of [`Coalescence`], which is larger by the mass of both. It goes to nothing with that one.
fn nearer<T: Real>(s: T) -> T {
    s * s / (s + T::cst(1.0))
}
impl Held {
    /// The holes of `c` at the time `t`, and from then on the same circle for ever.
    pub fn at(c: &Coalescence, t: f64) -> Held {
        let ([x, y], [vx, vy]) = c.separation(t);
        let r2 = x * x + y * y;
        Held {
            m: [c.model.m1, c.model.m2],
            apart: nearer(libm::sqrt(r2)),
            omega: (x * vy - y * vx) / r2,
            since: t,
            phase: libm::atan2(y, x),
        }
    }
}

/// One hole at one moment, with everything that is the same for every place.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct One<T = f64> {
    /// Its place, M.
    pub at: [T; 2],
    /// How fast it goes, by the coordinates.
    pub v: [T; 2],
    /// Its mass for somebody at rest beside it, M.
    pub m: T,
    /// `V`, its speed for somebody at rest there without it.
    pub own: [T; 2],
    /// `w`, its speed in the shift.
    pub shift: [T; 2],
    /// `γ²` of `V`.
    pub gamma: T,
    /// `m^ψ/2`.
    pub half: T,
    /// `m^N/2`.
    pub lapse: T,
    /// Its acceleration over its place from the middle, `−ω²`.
    pub turn: T,
    /// How much longer a ruler is there than without the other hole, `(1 + Φ/2)²`.
    pub long: T,
}
/// The space round both holes at one moment.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Nested<T = f64>(pub [One<T>; 2]);

/// `s = (1 − N²/ψ⁴)/4` of a lonely hole at `q = m/2r`, which is `m/r` far out and ¼ at the horizon, and its derivative by `ln r`.
#[inline]
fn drag<T: Real>(q: T) -> (T, T) {
    let c = T::cst;
    let p = c(1.0) / (c(1.0) + q);
    let (u, p2) = (c(1.0) - q, p * p);
    let p6 = p2 * p2 * p2;
    (
        c(0.25) * (c(1.0) - u * u * p6),
        c(-0.5) * q * u * p6 * (c(1.0) + c(3.0) * u * p),
    )
}

/// Both holes' places, velocities and masses, how far apart they are, and the square of the orbit's rate.
struct Track<T> {
    at: [[T; 2]; 2],
    v: [[T; 2]; 2],
    m: [T; 2],
    d: T,
    w2: T,
}
impl Pair<'_> {
    fn track<T: Real>(&self, t: T) -> Track<T> {
        let c = T::cst;
        match self {
            Pair::Held(h) => {
                let (s, k) = (c(h.phase) + c(h.omega) * (t - c(h.since))).sin_cos();
                let b = T::Base::cst; // products in the numbers of T, so that a ball has their rounding in it
                let (apart, omega) = (b(h.apart), b(h.omega));
                let shares = [T::lift(-b(h.m[1]) * apart), T::lift(b(h.m[0]) * apart)];
                Track {
                    at: shares.map(|r| [r * k, r * s]),
                    v: shares.map(|r| [c(0.0) - r * c(h.omega) * s, r * c(h.omega) * k]),
                    m: h.m.map(c),
                    d: c(h.apart),
                    w2: T::lift(omega * omega),
                }
            }
            Pair::Falling(it) => {
                let Two { m, .. } = it.two(t);
                let ([x, y], [vx, vy]) = it.separation(t);
                let r2 = x * x + y * y;
                // both in one place, or not a number where that can't be told of all that a ball holds
                let one = match r2.at_least(c(1e-12)) {
                    Some(true) => None,
                    Some(false) => Some(0.0),
                    None => Some(f64::NAN),
                };
                if let Some(o) = one {
                    return Track {
                        at: [[c(o); 2]; 2],
                        v: [[c(o); 2]; 2],
                        m,
                        d: c(o),
                        w2: c(o),
                    };
                }
                let s = r2.sqrt();
                let by = s / (s + c(1.0));
                // the rate of by: ds/dt / (1 + s)²
                let rate = (x * vx + y * vy) / s / ((s + c(1.0)) * (s + c(1.0)));
                let omega = (x * vy - y * vx) / r2;
                let shares = [c(-it.model.m2), c(it.model.m1)];
                Track {
                    at: shares.map(|k| [k * by * x, k * by * y]),
                    v: shares.map(|k| [k * (by * vx + rate * x), k * (by * vy + rate * y)]),
                    m,
                    d: by * s,
                    w2: omega * omega,
                }
            }
        }
    }
    /// The space round both at the time `t`.
    pub fn nested<T: Real>(&self, t: T) -> Nested<T> {
        let c = T::cst;
        let Track { at, v, m, d, w2 } = self.track(t);
        let (one, two) = (c(1.0), c(0.5));
        // 1/d, faded out
        let d2 = d * d;
        let by = d * d2 / (d2 * d2 + c(FADE * FADE * FADE * FADE));
        let fade = by * d;
        let hole = |a: usize| {
            let b = 1 - a;
            let phi = two * m[b] * by;
            let (up, down) = (one + phi, one - phi);
            let pull = c(4.0) * fade * drag(phi).0;
            let shift: [T; 2] = core::array::from_fn(|i| v[a][i] - pull * v[b][i]);
            let faster = up * up * up / down;
            let own = shift.map(|w| faster * w);
            let half = two * m[a] / up;
            One {
                at: at[a],
                v: v[a],
                m: m[a],
                own,
                shift,
                gamma: one / (one - own[0] * own[0] - own[1] * own[1]),
                half,
                lapse: half * down / up,
                turn: c(0.0) - w2,
                long: up * up,
            }
        };
        Nested([hole(0), hole(1)])
    }
}

/// A body's place and its momentum for a unit of its mass, `p_x` and `p_y`.
pub type Body = [f64; 4];

impl Nested {
    /// How a body moves and how its momentum changes, by the time of the coordinates, and `−p_t`. Hamilton's equations for
    /// `H = lapse √(1 + ψ⁻⁴ K) − shift·p`, with `K = p² − Σ C (V·p)²`.
    #[inline]
    pub fn flow(&self, b: &Body) -> (Body, f64) {
        let [x, y, px, py] = *b;
        let (mut psi, mut low, mut slow, mut k) = (1.0, 1.0, 1.0, px * px + py * py);
        let (mut dpsi, mut dlow, mut dslow, mut dk, mut ds) =
            ([0.0; 2], [0.0; 2], [0.0; 2], [0.0; 2], [0.0; 2]);
        let (mut shift, mut turn) = ([0.0; 2], [0.0; 2]);
        for h in &self.0 {
            let e = [x - h.at[0], y - h.at[1]];
            let ve = h.own[0] * e[0] + h.own[1] * e[1];
            let over = 1.0 / libm::sqrt(e[0] * e[0] + e[1] * e[1] + h.gamma * ve * ve);
            // ∇ ln r
            let (o2, g) = (over * over, h.gamma * ve);
            let n = [(e[0] + g * h.own[0]) * o2, (e[1] + g * h.own[1]) * o2];
            let (u, w) = (h.half * over, h.lapse * over);
            psi += u;
            low -= w;
            let (s, s_) = drag(0.5 * h.m * h.long.recip() * over);
            let v2 = 1.0 - 1.0 / h.gamma;
            let q = 1.0 / (1.0 + 4.0 * h.gamma * s * v2);
            let (c, c_) = (4.0 * h.gamma * s * q, 4.0 * h.gamma * s_ * q * q);
            let (vp, wp) = (
                h.own[0] * px + h.own[1] * py,
                h.shift[0] * px + h.shift[1] * py,
            );
            let acc = h.turn * (h.at[0] * e[0] + h.at[1] * e[1]);
            slow -= c * v2 - s * acc;
            k -= c * vp * vp;
            for i in 0..2 {
                dpsi[i] -= u * n[i];
                dlow[i] += w * n[i];
                dslow[i] -= (c_ * v2 - s_ * acc) * n[i] - s * h.turn * h.at[i];
                dk[i] -= c_ * vp * vp * n[i];
                // shift = −C w
                ds[i] -= c_ * wp * n[i];
                shift[i] -= c * h.shift[i];
                turn[i] -= c * vp * h.own[i];
            }
        }
        let (one, i2) = (1.0 / psi, 1.0 / (psi * psi));
        let i4 = i2 * i2;
        let energy = libm::sqrt(1.0 + i4 * k);
        let root = libm::sqrt(slow);
        let lapse = low * one * root;
        let over = 1.0 / energy;
        let out = core::array::from_fn(|i| {
            if i < 2 {
                let p = if i == 0 { px } else { py };
                lapse * i4 * over * (p + turn[i]) - shift[i]
            } else {
                let i = i - 2;
                let dl = one * root * (dlow[i] - low * one * dpsi[i])
                    + 0.5 * low * one * dslow[i] / root;
                -energy * dl - 0.5 * lapse * over * i4 * (dk[i] - 4.0 * k * one * dpsi[i]) + ds[i]
            }
        });
        (out, lapse * energy - shift[0] * px - shift[1] * py)
    }
    /// What turns a body's momentum into its speed, `v = lapse·up·p/√(1 + p·up·p) − shift`: the lapse, the shift, and `up`, the inverse of the space part, by its parts xx, xy and yy.
    #[inline]
    pub fn turns(&self, x: f64, y: f64) -> (f64, [f64; 2], [f64; 3]) {
        let (mut psi, mut low, mut slow) = (1.0, 1.0, 1.0);
        let (mut shift, mut up) = ([0.0; 2], [1.0, 0.0, 1.0]);
        for h in &self.0 {
            let e = [x - h.at[0], y - h.at[1]];
            let ve = h.own[0] * e[0] + h.own[1] * e[1];
            let over = 1.0 / libm::sqrt(e[0] * e[0] + e[1] * e[1] + h.gamma * ve * ve);
            psi += h.half * over;
            low -= h.lapse * over;
            let (s, _) = drag(0.5 * h.m * h.long.recip() * over);
            let v2 = 1.0 - 1.0 / h.gamma;
            let c = 4.0 * h.gamma * s / (1.0 + 4.0 * h.gamma * s * v2);
            slow -= c * v2 - s * h.turn * (h.at[0] * e[0] + h.at[1] * e[1]);
            shift = [shift[0] - c * h.shift[0], shift[1] - c * h.shift[1]];
            up = [
                up[0] - c * h.own[0] * h.own[0],
                up[1] - c * h.own[0] * h.own[1],
                up[2] - c * h.own[1] * h.own[1],
            ];
        }
        let one = 1.0 / psi;
        let i4 = one * one * one * one;
        (low * one * libm::sqrt(slow), shift, up.map(|u| i4 * u))
    }
    /// The body at `x` that goes with the coordinate velocity `u`. NaN if nothing can go like that.
    pub fn launch(&self, x: [f64; 2], u: [f64; 2]) -> Body {
        let g = self.at(&[x[0], x[1], 0.0]);
        let low = |i: usize| g[i][0] + g[i][1] * u[0] + g[i][2] * u[1];
        let ut = 1.0 / libm::sqrt(-(low(0) + u[0] * low(1) + u[1] * low(2)));
        [x[0], x[1], ut * low(1), ut * low(2)]
    }
    /// The hole from which a body at this place does not come back, if there is one.
    #[inline]
    pub fn within(&self, x: f64, y: f64) -> Option<usize> {
        (0..2).find(|&k| {
            let (r, m) = self.0[k].far(x, y);
            !(r > 0.5 * LOST * m)
        })
    }
    /// The time in which a circular orbit round either hole would turn by a radian there, whichever is shorter, M.
    #[inline]
    pub fn round(&self, x: f64, y: f64) -> f64 {
        let one = |k: usize| {
            let (r, m) = self.0[k].far(x, y);
            r * r * r / m
        };
        libm::sqrt(one(0).min(one(1)))
    }
    /// The place where a point is drawn: moved away from each hole by about its mass, so that round a lonely one a circle of radius `r` is `2πr` long, and the horizon is at `2m`.
    pub fn drawn(&self, x: [f64; 2]) -> [f64; 2] {
        let mut out = x;
        for h in &self.0 {
            let (r, _) = h.far(x[0], x[1]);
            let by = (h.m + 0.25 * h.m * h.m / r.max(0.5 * h.m)) / r.max(0.25 * h.m);
            out[0] += by * (x[0] - h.at[0]);
            out[1] += by * (x[1] - h.at[1]);
        }
        out
    }
    /// The point that is drawn at `y`, and how much larger a small area there is drawn. Nothing is drawn inside a hole: a place there counts as a thousand times larger, so what lies on it is as good as none.
    pub fn undrawn(&self, y: [f64; 2]) -> ([f64; 2], f64) {
        let mut x = y;
        for _ in 0..UNDRAW {
            let z = self.drawn(x);
            let off = [y[0] - z[0], y[1] - z[1]];
            x = [x[0] + off[0], x[1] + off[1]];
            let left = off[0] * off[0] + off[1] * off[1];
            if left < 1e-12 {
                return (x, self.stretch(x)); // far from both holes the first few steps are enough
            }
        }
        let z = self.drawn(x);
        let left = libm::hypot(y[0] - z[0], y[1] - z[1]);
        (x, if left < FOUND { self.stretch(x) } else { 1e3 })
    }
    /// How much larger a small area at `x` is [`drawn`](Nested::drawn): the determinant of its derivatives, at least a thousandth.
    fn stretch(&self, x: [f64; 2]) -> f64 {
        let (mut a, mut b, mut c, mut d) = (1.0, 0.0, 0.0, 1.0);
        for h in &self.0 {
            let e = [x[0] - h.at[0], x[1] - h.at[1]];
            let (r, _) = h.far(x[0], x[1]);
            let (q, s) = (r.max(0.5 * h.m), r.max(0.25 * h.m));
            let top = h.m + 0.25 * h.m * h.m / q;
            // `by` falls with r: by its numerator outside half of m, and by its denominator outside a quarter
            let less = if r > 0.5 * h.m {
                0.25 * h.m * h.m / (q * q) / s
            } else {
                0.0
            } + if r > 0.25 * h.m { top / (s * s) } else { 0.0 };
            let ve = h.own[0] * e[0] + h.own[1] * e[1];
            let to = [0, 1].map(|i: usize| {
                -less * h.long * h.long * (e[i] + h.gamma * ve * h.own[i]) / r.max(1e-12)
            });
            let by = top / s;
            a += by + e[0] * to[0];
            b += e[0] * to[1];
            c += e[1] * to[0];
            d += by + e[1] * to[1];
        }
        (a * d - b * c).abs().max(1e-3)
    }
    /// The coordinate velocity, and the place, of something that is at `own` and goes at `w` in the isotropic coordinates in which hole `k` is at rest.
    pub fn beside(&self, k: usize, own: [f64; 2], w: [f64; 2]) -> ([f64; 2], [f64; 2]) {
        let h = &self.0[k];
        let (v, gamma) = (h.own, libm::sqrt(h.gamma));
        let short = gamma / (gamma + 1.0);
        let q = short * (v[0] * own[0] + v[1] * own[1]);
        let along = v[0] * w[0] + v[1] * w[1];
        let (c, by) = (1.0 + short * along, 1.0 / (1.0 + along));
        // V is the shift's w times this
        let clock = if v[0] * v[0] + v[1] * v[1] > 0.0 {
            (h.shift[0] * v[0] + h.shift[1] * v[1]) / (v[0] * v[0] + v[1] * v[1])
        } else {
            1.0
        };
        (
            core::array::from_fn(|i| h.at[i] + (own[i] - q * v[i]) / h.long),
            core::array::from_fn(|i| clock * by * (w[i] / gamma + c * v[i]) + h.v[i] - h.shift[i]),
        )
    }
    /// The mass of both for somebody far away, M: less than the sum by what binds them, and more by their motion, `3/2 m v²`.
    pub fn mass(&self) -> f64 {
        let moving = |h: &One| 1.5 * h.m * (h.v[0] * h.v[0] + h.v[1] * h.v[1]);
        self.0.iter().map(|h| h.half + h.lapse + moving(h)).sum()
    }
}
impl One {
    /// How far a place is from the hole in the isotropic coordinates in which that is at rest, and the hole's mass.
    #[inline]
    pub fn far(&self, x: f64, y: f64) -> (f64, f64) {
        let e = [x - self.at[0], y - self.at[1]];
        let ve = self.own[0] * e[0] + self.own[1] * e[1];
        (
            self.long * libm::sqrt(e[0] * e[0] + e[1] * e[1] + self.gamma * ve * ve),
            self.m,
        )
    }
}
impl<T: Real> Nested<T> {
    /// The metric at a place, in the coordinates t, x, y, z.
    pub fn at(&self, x: &[T; 3]) -> M4<T> {
        let c = T::cst;
        let (zero, one) = (c(0.0), c(1.0));
        let (mut psi, mut low, mut slow) = (one, one, one);
        let mut shift = [zero; 2];
        let mut k = [[one, zero], [zero, one]]; // the inverse of the space part, times ψ⁴
        for h in &self.0 {
            let e = [x[0] - h.at[0], x[1] - h.at[1], x[2]];
            let ve = h.own[0] * e[0] + h.own[1] * e[1];
            let r = (e[0] * e[0] + e[1] * e[1] + e[2] * e[2] + h.gamma * ve * ve).sqrt();
            psi = psi + h.half / r;
            low = low - h.lapse / r;
            let (s, _) = drag(c(0.5) * h.m / (h.long * r));
            let v2 = one - one / h.gamma;
            let big = c(4.0) * h.gamma * s;
            let big = big / (one + big * v2);
            slow = slow - big * v2 + s * h.turn * (h.at[0] * e[0] + h.at[1] * e[1]);
            for i in 0..2 {
                shift[i] = shift[i] - big * h.shift[i];
                for j in 0..2 {
                    k[i][j] = k[i][j] - big * h.own[i] * h.own[j];
                }
            }
        }
        let p2 = psi * psi;
        let p4 = p2 * p2;
        let by = p4 / (k[0][0] * k[1][1] - k[0][1] * k[1][0]);
        let space = [
            [by * k[1][1], zero - by * k[0][1]],
            [zero - by * k[1][0], by * k[0][0]],
        ];
        let lower: [T; 2] =
            core::array::from_fn(|i| space[i][0] * shift[0] + space[i][1] * shift[1]);
        let lapse = low / psi;
        let mut g = [[zero; 4]; 4];
        g[0][0] = lower[0] * shift[0] + lower[1] * shift[1] - lapse * lapse * slow;
        for i in 0..2 {
            (g[0][i + 1], g[i + 1][0]) = (lower[i], lower[i]);
            for j in 0..2 {
                g[i + 1][j + 1] = space[i][j];
            }
        }
        g[3][3] = p4;
        g
    }
}
impl Metric for Pair<'_> {
    const COORDS: [&'static str; 4] = ["t", "x", "y", "z"];
    const CHART: &'static str = "two holes, each in the field of the other (isotropic)";
    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        self.nested(x[0]).at(&[x[1], x[2], x[3]])
    }
}
