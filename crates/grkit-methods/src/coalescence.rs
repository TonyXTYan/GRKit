//! Two black holes from inspiral to one Kerr hole, for any masses and aligned spins, and light round them. Approximate.
//!
//! The signal is [`PhenomD`]'s. The rest is a picture that goes with it, in the manner of [`crate::binary`]:
//!
//! - **The orbit.** Its angle is half the phase of the signal, `Φ = (ψ + π)/2`. Its size is the post-Newtonian separation at the
//!   signal's frequency (harmonic coordinates, 2PN: [`TaylorT4::separation`]) plus the total mass, because that is by how much
//!   the radius of Kerr–Schild coordinates exceeds the harmonic one round a single hole. That formula knows no plunge, so near
//!   the peak a logistic function of the time, [`PLUNGE`], takes it to nothing; its two numbers were put through the horizons
//!   of the two shipped SXS runs. Those have no better-defined separation either, coordinates being free.
//! - **The metric.** Two boosted Kerr–Schild terms, `g = η + Σ fᵢ lᵢ⊗lᵢ`, on that orbit. While they fall together, during [`BLEND`],
//!   the masses add up to the remnant's and both spins become the remnant's, and the separation goes to zero. Two such
//!   terms at one place with one spin are one term of the summed mass, so what is left is Kerr's metric, exactly. In
//!   between it solves nothing: the residual of Einstein's equations is about 13% of the curvature at a separation of
//!   10 M already ([`crate::binary`]), and inside of that the picture is an illustration.
//!
//! **Light.** Since `H = ½ g^{μν} p_μ p_ν` vanishes, `p_t` follows from the rest, and a ray needs only `x(t)` and `p_i(t)`:
//!
//! ```text
//!     dxⁱ/dt = uⁱ/uᵗ,    dp_i/dt = ∂_i S/uᵗ,    S = ½ Σ fₖ (lₖ·u)²  at fixed u,    u = g⁻¹p.
//! ```
//!
//! No derivative by the time is needed, so none of the holes' accelerations. With two null terms the inverse metric is closed,
//! `g⁻¹ = η − U(K⁻¹ + V)⁻¹Uᵀ`, and the gradient of `S` is written out below. [`Coalescence::flow`] takes about a hundredth of the
//! arithmetic of a derivative of all ten components, and agrees with it to rounding (`tests/coalescence.rs`).

use crate::gas::{Gas, Layer, Lit, CLOSE, SIGMAS};
use crate::method::{Evaluation, Kind, Method, MethodInfo};
use crate::phenom_d::{PhenomD, Signal};
use crate::pn::TaylorT4;
use grkit_metric::metric::{Metric, M4};
use grkit_metric::real::Real;

/// The separation goes as `1/(1 + e^{(t − t₀)/τ})` near the peak of the signal: `t₀` and `τ`, M.
pub const PLUNGE: [f64; 2] = [-1.5, 7.0];
/// From when to when after the peak the two terms turn into the remnant's, M.
pub const BLEND: [f64; 2] = [0.0, 30.0];
/// A ray this close to a hole, against `√(r₊² + a²)`, is taken as captured, as in `grkit_render::merger`.
pub const MARGIN: f64 = 1.08;
/// Beyond this distance a ray has left, M.
pub const SKY: f64 = 150.0;
/// A ray that has been under way for longer than the eye's distance and this is taken as captured, M.
pub const OLDEST: f64 = 260.0;
/// And so is one that has been for longer than the eye's distance and this, and is then within twice the radius of capture, M: it has gone round a hole
/// several times, and does not come away any more.
pub const HANGS: f64 = 60.0;
/// How far an eye may be from the middle so that all of its light's way is known, M.
pub const FARTHEST: f64 = 120.0;

type V3 = [f64; 3];
fn dot(a: &V3, b: &V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn unit(a: V3) -> V3 {
    let l = libm::sqrt(dot(&a, &a));
    a.map(|v| v / l)
}

/// The binary over time. Its total mass at infinite separation is 1, and time is 0 at the peak of the signal.
#[derive(Clone, Debug)]
pub struct Coalescence {
    /// The model of the signal, with the masses, the spins and the remnant.
    pub model: PhenomD,
    /// Its signal, from before [`start`](Coalescence::start).
    pub signal: Signal,
    /// When the rounds that were asked for begin, M.
    pub start: f64,
    /// The separation, from the lighter hole's side: x, y and their rates, at the samples of the signal.
    way: Vec<[f64; 4]>,
}

/// Where the two terms are at one moment, and what they are.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Two<T = f64> {
    /// Place in the orbit's plane, heavier hole first.
    pub at: [[T; 2]; 2],
    /// Coordinate velocity.
    pub v: [[T; 2]; 2],
    /// Mass.
    pub m: [T; 2],
    /// Spin over mass, along z.
    pub a: [T; 2],
}

/// 0 below 0, 1 above 1, and a smooth step between. NaN where the type cannot prove which of the three it is: a ball that lies across a seam says
/// nothing rather than something false.
fn step<T: Real>(u: T) -> T {
    let (zero, one) = (T::cst(0.0), T::cst(1.0));
    match (zero.at_least(u), u.at_least(one)) {
        (Some(true), _) => zero,
        (_, Some(true)) => one,
        (Some(false), Some(false)) => u * u * (T::cst(3.0) - T::cst(2.0) * u),
        _ => T::cst(f64::NAN),
    }
}

impl Coalescence {
    /// `orbits` rounds before the peak of the signal, and `after` M after it, with 400 M more before for the light that is still on
    /// its way to an eye as far off as [`FARTHEST`]. `ratio` = m₁/m₂ ≥ 1. `None` where [`PhenomD`] does not hold.
    pub fn new(ratio: f64, chi1: f64, chi2: f64, orbits: f64, after: f64) -> Option<Coalescence> {
        let model = PhenomD::new(ratio, chi1, chi2)?;
        let start = model.signal(orbits, after).from;
        let mut more = 2.0;
        let signal = loop {
            let s = model.signal(orbits + more, after);
            if s.from <= start - OLDEST - FARTHEST - 20.0 {
                break s;
            }
            more *= 1.5;
        };
        let pn = TaylorT4 {
            m1: model.m1,
            m2: model.m2,
            chi1,
            chi2,
            order: 7,
        };
        let n = signal.omega.len();
        let r: Vec<f64> = (0..n)
            .map(|k| {
                let t = signal.from + signal.step * k as f64;
                let x = libm::cbrt(0.25 * signal.omega[k] * signal.omega[k]);
                let left = 1.0 / (1.0 + libm::exp((t - PLUNGE[0]) / PLUNGE[1]));
                let one = step((t - BLEND[0]) / (BLEND[1] - BLEND[0]));
                (pn.separation(x) + 1.0) * left * (1.0 - one)
            })
            .collect();
        let way = (0..n)
            .map(|k| {
                let (a, b) = (k.saturating_sub(1), (k + 1).min(n - 1));
                let dr = (r[b] - r[a]) / (signal.step * (b - a) as f64);
                let (s, c) = libm::sincos(0.5 * (signal.psi[k] + core::f64::consts::PI));
                let w = 0.5 * signal.omega[k];
                [
                    r[k] * c,
                    r[k] * s,
                    dr * c - r[k] * w * s,
                    dr * s + r[k] * w * c,
                ]
            })
            .collect();
        Some(Coalescence {
            model,
            signal,
            start,
            way,
        })
    }

    /// The vector from the heavier hole to the lighter one, and its rate. It stands still beyond the ends of the signal. NaN for a ball of times that
    /// is not proven to lie between two samples: the table is a function in pieces.
    pub fn separation<T: Real>(&self, t: T) -> ([T; 2], [T; 2]) {
        let c = T::cst;
        let last = self.way.len() - 1;
        let h = c(self.signal.step);
        let u = (t - c(self.signal.from)) / h;
        let still = |k: usize| {
            let w = self.way[k];
            ([c(w[0]), c(w[1])], [c(0.0); 2])
        };
        if c(0.0).at_least(u) == Some(true) {
            return still(0);
        }
        if u.at_least(c(last as f64)) == Some(true) {
            return still(last);
        }
        // the midpoint only guesses the piece, which is then proven
        let k = (u.val() as usize).min(last - 1);
        let within = (u.at_least(c(k as f64)), c((k + 1) as f64).at_least(u));
        if within != (Some(true), Some(true)) {
            return ([c(f64::NAN); 2], [c(f64::NAN); 2]);
        }
        let s = u - c(k as f64);
        let (a, b) = (self.way[k], self.way[k + 1]);
        // the cubic through both places with both rates
        let one = |i: usize| {
            let (two, three) = (c(2.0), c(3.0));
            let (p, q, z, d) = (c(a[i]), h * c(a[i + 2]), h * c(b[i + 2]), c(b[i]) - c(a[i]));
            let (c2, c3) = (three * d - two * q - z, q + z - two * d);
            let place = p + s * (q + s * (c2 + s * c3));
            let rate = q + s * (two * c2 + s * (three * c3));
            (place, rate / h)
        };
        let (x, y) = (one(0), one(1));
        ([x.0, y.0], [x.1, y.1])
    }

    /// The samples behind [`separation`](Coalescence::separation): place and rate, at the times of the signal's.
    pub fn way(&self) -> &[[f64; 4]] {
        &self.way
    }

    /// How far the two terms have turned into the remnant's, 0 to 1.
    pub fn merged<T: Real>(&self, t: T) -> T {
        step((t - T::cst(BLEND[0])) / (T::cst(BLEND[1]) - T::cst(BLEND[0])))
    }

    /// The two terms at the time `t`.
    pub fn two<T: Real>(&self, t: T) -> Two<T> {
        let c = &self.model;
        let (m1, m2) = (T::cst(c.m1), T::cst(c.m2));
        let (s, v) = self.separation(t);
        let w = self.merged(t);
        let shares = [-m2, m1];
        let all = T::cst(1.0) + w * (T::cst(c.mass) - T::cst(1.0));
        let left = T::cst(c.chi) * T::cst(c.mass);
        let spin = |chi: f64, m: T| {
            let own = T::cst(chi) * m;
            own + w * (left - own)
        };
        Two {
            at: shares.map(|k| s.map(|x| k * x)),
            v: shares.map(|k| v.map(|x| k * x)),
            m: [m1 * all, m2 * all],
            a: [spin(c.chi1, m1), spin(c.chi2, m2)],
        }
    }

    /// The radii within which a ray counts as captured by each term.
    pub fn catches(&self, t: f64) -> [f64; 2] {
        let c = &self.model;
        let w = self.merged(t);
        let edge = |m: f64, chi: f64| {
            let r = m * (1.0 + libm::sqrt(1.0 - chi * chi));
            MARGIN * libm::sqrt(r * r + m * m * chi * chi)
        };
        let whole = edge(c.mass, c.chi);
        [(c.m1, c.chi1), (c.m2, c.chi2)].map(|(m, chi)| {
            let own = edge(m, chi);
            own + w * (whole - own)
        })
    }
}

/// One term `f l⊗l` where a ray is: `f`, `l` in the frame of the coordinates, and what the gradient needs.
struct Term {
    v: V3,
    gamma: f64,
    kappa: f64,
    f: f64,
    l0: f64,
    l: V3,
    own: V3,
    m: f64,
    a: f64,
    r: f64,
}
impl Term {
    fn new(two: &Two, k: usize, x: &V3) -> Term {
        let (z, v) = (two.at[k], [two.v[k][0], two.v[k][1], 0.0]);
        let (m, a) = (two.m[k], two.a[k]);
        let d = [x[0] - z[0], x[1] - z[1], x[2]];
        let gamma = 1.0 / libm::sqrt(1.0 - dot(&v, &v));
        let kappa = gamma * gamma / (gamma + 1.0);
        let q = kappa * dot(&v, &d);
        let own: V3 = core::array::from_fn(|i| d[i] + q * v[i]);
        let e = dot(&own, &own) - a * a;
        let r2 = 0.5 * (e + libm::sqrt(e * e + 4.0 * a * a * own[2] * own[2]));
        let r = libm::sqrt(r2);
        let s = 1.0 / (r2 + a * a);
        let n = [
            (r * own[0] + a * own[1]) * s,
            (r * own[1] - a * own[0]) * s,
            own[2] / r,
        ];
        let along = dot(&v, &n);
        let c = kappa * along - gamma;
        Term {
            v,
            gamma,
            kappa,
            f: 2.0 * m * r2 * r / (r2 * r2 + a * a * own[2] * own[2]),
            l0: gamma * (1.0 - along),
            l: core::array::from_fn(|i| n[i] + c * v[i]),
            own,
            m,
            a,
            r,
        }
    }
    /// `∂_x ½ f (l·u)²` at fixed `u = (u0, u)`.
    fn pull(&self, u0: f64, u: &V3) -> V3 {
        let (x, a, r) = (&self.own, self.a, self.r);
        let along = dot(&self.v, u);
        let c = self.kappa * along - self.gamma * u0;
        // u in the hole's own frame
        let w0 = self.gamma * (u0 - along);
        let w: V3 = core::array::from_fn(|i| u[i] + c * self.v[i]);
        let (r2, a2, z2) = (r * r, a * a, x[2] * x[2]);
        let (q, s) = (1.0 / (r2 + a2), 1.0 / (r2 * r2 + a2 * z2));
        let flat = x[0] * w[0] + x[1] * w[1];
        let turn = r * flat + a * (x[1] * w[0] - x[0] * w[1]);
        let lu = w0 + turn * q + x[2] * w[2] / r;
        // first at fixed r, then through r(x, y, z)
        let dl_r = flat * q - 2.0 * r * turn * q * q - x[2] * w[2] / r2;
        let df_r = 2.0 * self.m * r2 * s * (3.0 - 4.0 * r2 * r2 * s);
        let df_z = -2.0 * self.f * a2 * x[2] * s;
        let by_r = lu * (0.5 * lu * df_r + self.f * dl_r);
        let (k, rx) = (self.f * lu, r2 * r * s);
        let g = [
            k * (r * w[0] - a * w[1]) * q + by_r * rx * x[0],
            k * (r * w[1] + a * w[0]) * q + by_r * rx * x[1],
            k * w[2] / r + 0.5 * lu * lu * df_z + by_r * x[2] * r * (r2 + a2) * s,
        ];
        let b = self.kappa * dot(&self.v, &g);
        core::array::from_fn(|i| g[i] + b * self.v[i])
    }
}

/// `dx/dt`, `dp/dt` and `p_t` of a light ray at `x` with the spatial momentum `p_i`, the future's side.
pub fn flow(two: &Two, x: &V3, p: &V3) -> (V3, V3, f64) {
    let (a, b) = (Term::new(two, 0, x), Term::new(two, 1, x));
    let c = dot(&a.l, &b.l) - a.l0 * b.l0;
    let ff = a.f * b.f;
    let d = 1.0 / (1.0 - c * c * ff);
    let (fa, fb, fc) = (a.f * d, b.f * d, c * ff * d);
    let (pa, pb) = (dot(&a.l, p), dot(&b.l, p));
    // the null condition, A p_t² − 2B p_t + C = 0
    let qa = 1.0 + fa * a.l0 * a.l0 + fb * b.l0 * b.l0 - 2.0 * fc * a.l0 * b.l0;
    let qb = fa * pa * a.l0 + fb * pb * b.l0 - fc * (pa * b.l0 + pb * a.l0);
    let qc = fa * pa * pa + fb * pb * pb - 2.0 * fc * pa * pb - dot(p, p);
    let pt = (qb - libm::sqrt(qb * qb - qa * qc)) / qa;
    let (ga, gb) = (pa - a.l0 * pt, pb - b.l0 * pt);
    let (wa, wb) = (fa * ga - fc * gb, fb * gb - fc * ga);
    let u0 = -pt + wa * a.l0 + wb * b.l0;
    let u: V3 = core::array::from_fn(|i| p[i] - wa * a.l[i] - wb * b.l[i]);
    let (ka, kb) = (a.pull(u0, &u), b.pull(u0, &u));
    let q = 1.0 / u0;
    (
        u.map(|v| v * q),
        core::array::from_fn(|i| (ka[i] + kb[i]) * q),
        pt,
    )
}

/// An eye at rest at a place and a time, looking at the middle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Eye {
    /// Place.
    pub at: V3,
    /// Time.
    pub t: f64,
    /// Ahead, right and up.
    pub axes: [V3; 3],
    /// `p_i` of light that arrives from the direction `n` is `lower[0] − Σ nₖ lower[k]`: the eye's own time and three axes, lowered.
    pub lower: [V3; 4],
}

/// Where a ray came from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Came {
    /// The direction on the sky, a unit vector.
    Sky(V3),
    /// Out of a hole's edge, that is from nowhere: black.
    Hole,
    /// Gas that was in its way, for a ray that looks for it ([`Coalescence::trace_gas`]).
    Gas(Lit),
}

/// What is in the way of a ray.
enum Way<'a> {
    Free,
    /// Gas that lets no light through.
    Ends(&'a Gas),
    Through(&'a Gas, &'a Layer, &'a mut dyn FnMut(&Lit, f64) -> bool),
}

/// A ray at one moment: where it is, its momentum, and the rates of both by the time.
#[derive(Clone, Copy)]
struct Ray {
    t: f64,
    x: V3,
    p: V3,
    dx: V3,
    dp: V3,
}
impl Ray {
    /// The cubic through the values `a` and `b` at both ends of a step of length `h` with both rates.
    fn cube(h: f64, a: f64, b: f64, da: f64, db: f64) -> [f64; 4] {
        let (d, p, q) = (b - a, h * da, h * db);
        [a, p, 3.0 * d - 2.0 * p - q, p + q - 2.0 * d]
    }
    /// The ray at the share `s` of the way to `end`: time, place and momentum.
    fn between(&self, end: &Ray, s: f64) -> (f64, V3, V3) {
        let h = end.t - self.t;
        let of = |a: &V3, b: &V3, da: &V3, db: &V3| -> V3 {
            core::array::from_fn(|i| {
                let c = Ray::cube(h, a[i], b[i], da[i], db[i]);
                c[0] + s * (c[1] + s * (c[2] + s * c[3]))
            })
        };
        let x = of(&self.x, &end.x, &self.dx, &end.dx);
        let p = of(&self.p, &end.p, &self.dp, &end.dp);
        (self.t + s * h, x, p)
    }
    /// Where between itself and `end` it goes through the plane of the orbit: time, place and momentum.
    fn through(&self, end: &Ray) -> (f64, V3, V3) {
        let h = end.t - self.t;
        let at = |c: &[f64; 4], s: f64| c[0] + s * (c[1] + s * (c[2] + s * c[3]));
        let z = Ray::cube(h, self.x[2], end.x[2], self.dx[2], end.dx[2]);
        let mut s = self.x[2] / (self.x[2] - end.x[2]);
        for _ in 0..4 {
            let slope = z[1] + s * (2.0 * z[2] + s * 3.0 * z[3]);
            let next = s - at(&z, s) / slope;
            if !(0.0..=1.0).contains(&next) {
                break;
            }
            s = next;
        }
        let (t, x, p) = self.between(end, s);
        (t, [x[0], x[1], 0.0], p)
    }
}

/// Where from 0 to 1 `off` is nothing, which is `a` at one end and `b`, of the other sign, at the other: by false position, with the end that stays halved (Illinois).
fn crossing(off: impl Fn(f64) -> f64, mut a: f64, mut b: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, 1.0);
    let mut s = a / (a - b);
    for _ in 0..8 {
        s = (lo * b - hi * a) / (b - a);
        let c = off(s);
        if c * b < 0.0 {
            (lo, a) = (hi, b);
        } else {
            a *= 0.5;
        }
        (hi, b) = (s, c);
        if libm::fabs(c) < 1e-12 {
            break;
        }
    }
    s
}

impl Coalescence {
    /// An eye `r` from the middle, `tilt` from the axis of the orbit and turned by `turn` about it, at the time `t`.
    pub fn eye(&self, r: f64, tilt: f64, turn: f64, t: f64) -> Eye {
        let ((st, ct), (sp, cp)) = (libm::sincos(tilt), libm::sincos(turn));
        let at = [r * st * cp, r * st * sp, r * ct];
        let ahead = [-st * cp, -st * sp, -ct];
        let up = [-ct * cp, -ct * sp, st];
        let right = [
            ahead[1] * up[2] - ahead[2] * up[1],
            ahead[2] * up[0] - ahead[0] * up[2],
            ahead[0] * up[1] - ahead[1] * up[0],
        ];
        let g: M4<f64> = self.components(&[t, at[0], at[1], at[2]]);
        // Gram and Schmidt, from ∂_t and then ∂_x, ∂_y, ∂_z
        let with = |a: &[f64; 4], b: &[f64; 4]| {
            (0..16)
                .map(|k| g[k / 4][k % 4] * a[k / 4] * b[k % 4])
                .sum::<f64>()
        };
        let mut e = [[0.0; 4]; 4];
        for k in 0..4 {
            let mut v = [0.0; 4];
            v[k] = 1.0;
            for (j, b) in e[..k].iter().enumerate() {
                let c = with(&v, b) * if j == 0 { -1.0 } else { 1.0 };
                for i in 0..4 {
                    v[i] -= c * b[i];
                }
            }
            let n = libm::sqrt(libm::fabs(with(&v, &v)));
            e[k] = v.map(|x| x / n);
        }
        let lower =
            e.map(|b| core::array::from_fn(|i| (0..4).map(|j| g[i + 1][j] * b[j]).sum::<f64>()));
        Eye {
            at,
            t,
            axes: [ahead, right, up],
            lower,
        }
    }

    /// The time at which the light arrives at an eye at `r` that belongs to the moment `t` of the signal.
    ///
    /// Far away light and waves arrive together. Close by one has to say where the light set out: here from `r = 3`, where light can go
    /// round the total mass. From there to `r` it takes `r + 4 ln(r/2 − 1)` less the same at 3.
    pub fn arrives(t: f64, r: f64) -> f64 {
        let way = |r: f64| r + 4.0 * libm::log(0.5 * r - 1.0);
        t + way(r) - way(3.0)
    }

    /// Follows the light that arrives at `eye` from the direction `n` (in its own axes x, y, z, a unit vector) back to where it came
    /// from, by steps of fourth order, each `fine` times the distance to the nearer hole.
    pub fn trace(&self, eye: &Eye, n: &V3, fine: f64) -> Came {
        self.follow(eye, n, fine, Way::Free)
    }
    /// The same with [`Gas`] in the way. It lets no light through, so a ray ends at the first that it meets.
    pub fn trace_gas(&self, eye: &Eye, n: &V3, fine: f64, gas: &Gas) -> Came {
        self.follow(eye, n, fine, Way::Ends(gas))
    }
    /// The same through [`Gas`] with a thickness, which a ray goes into and may come out of: `see` is told of each bit of gas on its way back from the eye, and how long the way through that is for
    /// the gas itself, M. It answers whether anything further back can still be seen.
    pub fn trace_through(
        &self,
        eye: &Eye,
        n: &V3,
        fine: f64,
        gas: &Gas,
        layer: &Layer,
        see: &mut dyn FnMut(&Lit, f64) -> bool,
    ) -> Came {
        self.follow(eye, n, fine, Way::Through(gas, layer, see))
    }
    /// The gas that a ray of momentum `p` meets at `x` at the time `t`, with its shift. `p` has to be as large as at an eye that
    /// sees the ray at the frequency 1. And how long the way of the light is for the gas in each M of time: `ν dλ/dt`, with `dλ/dt = 1/p^t`.
    fn lit(&self, gas: &Gas, t: f64, x: &V3, p: &V3) -> Option<(Lit, f64)> {
        let two = self.two(t);
        let (which, r, phi, rise, v) = gas.at(&two, *x)?;
        // the clock of something with the velocity v, and the frequency that it has for the ray: −p·u
        let (d, _, pt) = flow(&two, x, p);
        // p_t = p^t (g_tt + g_ti dx^i/dt)
        let (mut slow, mut down) = (1.0 - dot(&v, &v), -1.0);
        for k in 0..2 {
            let it = Term::new(&two, k, x);
            let l = it.l0 + dot(&it.l, &v);
            slow -= it.f * l * l;
            down += it.f * it.l0 * (it.l0 + dot(&it.l, &d));
        }
        let g = -libm::sqrt(slow) / (pt + dot(p, &v));
        let it = Lit {
            which,
            r,
            phi,
            rise,
            outer: if which == 2 {
                gas.ring[1]
            } else {
                let [one, other] = two.at;
                gas.share[which] * libm::hypot(other[0] - one[0], other[1] - one[1])
            },
            t,
            g,
        };
        (g > 0.0).then_some((it, down / (pt * g)))
    }
    fn follow(&self, eye: &Eye, n: &V3, fine: f64, mut way: Way) -> Came {
        let mut large = 1.0; // by how much p has been made smaller
        let mut x = eye.at;
        let mut p: V3 = core::array::from_fn(|i| {
            eye.lower[0][i]
                - n[0] * eye.lower[1][i]
                - n[1] * eye.lower[2][i]
                - n[2] * eye.lower[3][i]
        });
        let mut t = eye.t;
        let mut two = self.two(t);
        let far = libm::sqrt(dot(&x, &x));
        for _ in 0..4000 {
            let near = |k: usize| {
                let d = [x[0] - two.at[k][0], x[1] - two.at[k][1], x[2]];
                libm::sqrt(dot(&d, &d))
            };
            let (da, db) = (near(0), near(1));
            let [ca, cb] = self.catches(t);
            let age = eye.t - t;
            let k = if age > far + HANGS { 2.0 } else { 1.0 };
            if da < k * ca || db < k * cb || age > far + OLDEST {
                return Came::Hole;
            }
            let (d1, k1, _) = flow(&two, &x, &p);
            if dot(&x, &x) > SKY * SKY && dot(&x, &d1) < 0.0 {
                return Came::Sky(unit(d1.map(|v| -v)));
            }
            let h = -fine * da.min(db);
            let mid = self.two(t + 0.5 * h);
            let go = |s: f64, d: &V3, k: &V3| -> (V3, V3) {
                (
                    core::array::from_fn(|i| x[i] + s * d[i]),
                    core::array::from_fn(|i| p[i] + s * k[i]),
                )
            };
            let (y, q) = go(0.5 * h, &d1, &k1);
            let (d2, k2, _) = flow(&mid, &y, &q);
            let (y, q) = go(0.5 * h, &d2, &k2);
            let (d3, k3, _) = flow(&mid, &y, &q);
            let end = self.two(t + h);
            let (y, q) = go(h, &d3, &k3);
            let (d4, k4, _) = flow(&end, &y, &q);
            let from = Ray {
                t,
                x,
                p,
                dx: d1,
                dp: k1,
            };
            for i in 0..3 {
                x[i] += h / 6.0 * (d1[i] + 2.0 * (d2[i] + d3[i]) + d4[i]);
                p[i] += h / 6.0 * (k1[i] + 2.0 * (k2[i] + k3[i]) + k4[i]);
            }
            let close = |x: &V3| {
                let off = [x[0] - eye.at[0], x[1] - eye.at[1], x[2] - eye.at[2]];
                dot(&off, &off) <= CLOSE * CLOSE
            };
            let there = || {
                let (dx, dp, _) = flow(&end, &x, &p);
                Ray {
                    t: t + h,
                    x,
                    p,
                    dx,
                    dp,
                }
            };
            match &mut way {
                // three planes, one through each hole and one through the middle
                Way::Ends(gas) if gas.lean[1] != 0.0 => {
                    let (a, b) = (gas.above(&two, from.x), gas.above(&end, x));
                    if (0..3).any(|k| a[k] * b[k] < 0.0) {
                        let to = there();
                        let mut first: Option<(f64, Lit)> = None;
                        for k in (0..3).filter(|&k| a[k] * b[k] < 0.0) {
                            let off = |s: f64| {
                                let (t, x, _) = from.between(&to, s);
                                gas.above(&self.two(t), x)[k]
                            };
                            let s = crossing(off, a[k], b[k]);
                            let (t, x, p) = from.between(&to, s);
                            if close(&x) || first.as_ref().is_some_and(|(at, _)| *at <= s) {
                                continue;
                            }
                            // near a hole the plane through the middle has no gas of its own
                            if let Some((it, _)) = self
                                .lit(gas, t, &x, &p.map(|v| large * v))
                                .filter(|(it, _)| it.which == k)
                            {
                                first = Some((s, it));
                            }
                        }
                        if let Some((_, it)) = first {
                            return Came::Gas(it);
                        }
                    }
                }
                Way::Ends(gas) if from.x[2] * x[2] < 0.0 => {
                    let (t, x, p) = from.through(&there());
                    if !close(&x) {
                        if let Some((it, _)) = self.lit(gas, t, &x, &p.map(|v| large * v)) {
                            return Came::Gas(it);
                        }
                    }
                }
                Way::Through(gas, layer, see) => {
                    // no gas is further from its hole than from the middle and half of the way between both holes
                    let apart =
                        libm::hypot(two.at[1][0] - two.at[0][0], two.at[1][1] - two.at[0][1]);
                    let size = |x: &V3| libm::sqrt(dot(x, x));
                    let bound = SIGMAS * layer.high * (size(&from.x).max(size(&x)) + apart);
                    let (a, b) = (gas.above(&two, from.x), gas.above(&end, x));
                    let low = (0..3).fold(f64::INFINITY, |low, k| {
                        low.min(if a[k] * b[k] < 0.0 {
                            0.0
                        } else {
                            libm::fabs(a[k]).min(libm::fabs(b[k]))
                        })
                    });
                    if low < bound {
                        let to = there();
                        for k in 0..layer.parts {
                            let s = (k as f64 + 0.5) / layer.parts as f64;
                            let (t, x, p) = from.between(&to, s);
                            if close(&x) {
                                continue;
                            }
                            let Some((it, long)) = self.lit(gas, t, &x, &p.map(|v| large * v))
                            else {
                                continue;
                            };
                            if libm::fabs(it.rise) < SIGMAS * layer.high
                                && !see(&it, -h * long / layer.parts as f64)
                            {
                                return Came::Hole;
                            }
                        }
                    }
                }
                _ => (),
            }
            // only the direction of p counts for the way, and near a horizon its size runs away
            let size = 1.0 / libm::sqrt(dot(&p, &p));
            large /= size;
            p = p.map(|v| v * size);
            t += h;
            two = end;
            if !(x[0] + x[1] + x[2] + p[0]).is_finite() {
                return Came::Hole;
            }
        }
        Came::Hole
    }
}

impl Metric for Coalescence {
    const COORDS: [&'static str; 4] = ["t", "x", "y", "z"];
    const CHART: &'static str = "two boosted Kerr-Schild terms, then one (Cartesian)";
    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        let two = self.two(x[0]);
        let c = T::cst;
        let mut g = [[c(0.0); 4]; 4];
        for (i, row) in g.iter_mut().enumerate() {
            row[i] = c(if i == 0 { -1.0 } else { 1.0 });
        }
        for k in 0..2 {
            let (v, a) = (two.v[k], two.a[k]);
            let d = [x[1] - two.at[k][0], x[2] - two.at[k][1], x[3]];
            let gamma = (c(1.0) / (c(1.0) - v[0] * v[0] - v[1] * v[1])).sqrt();
            let kappa = gamma * gamma / (gamma + c(1.0));
            let q = kappa * (v[0] * d[0] + v[1] * d[1]);
            let y = [d[0] + q * v[0], d[1] + q * v[1], d[2]];
            let e = y[0] * y[0] + y[1] * y[1] + y[2] * y[2] - a * a;
            let r2 = c(0.5) * (e + (e * e + c(4.0) * a * a * y[2] * y[2]).sqrt());
            let r = r2.sqrt();
            let f = c(2.0) * two.m[k] * r2 * r / (r2 * r2 + a * a * y[2] * y[2]);
            let s = r2 + a * a;
            let n = [
                (r * y[0] + a * y[1]) / s,
                (r * y[1] - a * y[0]) / s,
                y[2] / r,
            ];
            let along = v[0] * n[0] + v[1] * n[1];
            let b = kappa * along - gamma;
            let l = [
                gamma * (c(1.0) - along),
                n[0] + b * v[0],
                n[1] + b * v[1],
                n[2],
            ];
            for i in 0..4 {
                for j in 0..4 {
                    g[i][j] = g[i][j] + f * l[i] * l[j];
                }
            }
        }
        g
    }
}

impl Method for Coalescence {
    fn info(&self) -> MethodInfo {
        let c = &self.model;
        MethodInfo {
            id: "coalescence",
            name: "Two holes into one: superposed Kerr-Schild terms on the orbit of an IMRPhenomD signal",
            kind: Kind::Approximate,
            model: "Cartesian Kerr-Schild; orbit from the signal's phase and the post-Newtonian separation; terms joined into the remnant",
            evaluation: Evaluation::Integration,
            domain: "as IMRPhenomD; the metric is a fair approximation at separations over 10 M, exact 30 M after the peak, and an illustration in between",
            error: "separation within 0.6 M of the shipped SXS runs' horizons, which are gauge-dependent themselves; field equations off by about 1.6 M/d",
            reference: "Matzner, Huq and Shoemaker 1999 for the superposition; Blanchet 2014 eq. 376 for the separation",
            params: vec![
                ("m1", c.m1),
                ("m2", c.m2),
                ("chi1", c.chi1),
                ("chi2", c.chi2),
            ],
            source: None,
        }
    }
}
