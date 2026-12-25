//! A static observer outside a white hole, M = 1.
//!
//! **What is seen is decided in two parts.** A ray followed back from the eye with impact parameter `b > b_c` turns
//! round outside and ends on the sky: that part of the picture is the same as for a black hole, because the outside
//! is the same. A ray with `b < b_c` goes in. Outside a hole made by collapse it would hug the surface of the star
//! for ever; here it crosses the past horizon at a finite affine parameter into the white hole, and there the metric
//! no longer answers: what shines at a past singularity is free data. [`Inside`] is that choice.
//!
//! With charge the ray turns again inside `r₋`, in front of the singularity, and leaves backwards through another
//! pair of horizons to the sky of another universe. That needs no data at a singularity, only an inner horizon that
//! stands up to its own blueshift, and `docs/bridges.md` says why it would not.
//!
//! # The path
//!
//! In units of the ray's Killing energy, with `u = 1/r`, `w = du/dσ` along the ray backwards and
//! `A = 1 − 2u + Q²u²`,
//!
//! `w² + b²u²A = 1`,  `dφ/dσ = b`,  `dw/dσ = −b²(u − 3u² + 2Q²u³)`.
//!
//! Regular at every horizon and at `b = 0`. At the eye `w = cos ψ`, `ψ` the angle from the hole's middle, and
//! `b = r sin ψ/√A`. `dσ = u² dλ`, so the sky, `u = 0`, is at finite `σ`.
//!
//! # The shift
//!
//! A static eye sees every static source on either sky raised by `1/√A(r)`. The [`Inside::Dust`] is a stream of free
//! bodies of energy 1 that comes out of the white hole and just reaches infinity; it measures
//!
//! `ω/E = (1 + s²b²u²)/(1 + s w)`,  `s = ṙ = √(1 − A)`,
//!
//! finite on the horizon. For `b = 0` that is less than 1: light from the middle is raised, by `2/√A(r)` from the
//! horizon and without bound from deeper. At `b ≠ 0` it grows as `b/r` near the singularity, and the light arrives lowered.

use crate::camera::dot;
use crate::hit::{Fate, Hit};
use grkit_bridges::TimeReversed;
use grkit_metric::metric::{geodesic_rhs_jet, norm_covector, raise, Metric};
use grkit_metric::ode::{extrapolate, integrate_high_order, Options, Stop};
use grkit_metric::real::Approximate;
use grkit_metric::KerrSchild;
use grkit_num::integrate;
use grkit_prec::BigF;
use grkit_render::kerr::cx::C64;
use grkit_render::kerr::ell::{rf, rf_c};
use libm::{acos, cbrt, cos, fabs, log, sin, sqrt};

/// What shines where the metric does not say.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Inside {
    /// Nothing. The picture is then that of a black hole.
    Dark,
    /// Dust of energy 1 streaming out, each grain shining as it passes this areal radius, `0 < r ≤ 2`. Inside the horizon a
    /// sphere of given `r` is a moment and not a place: the same everywhere along it, so the picture stands still.
    Dust(f64),
    /// The sky of the universe before, through a charged hole. Needs `0 < q < 1`.
    Universe,
}

/// The scene: the eye rests at areal radius `r_eye` on the +x axis, its axes along the world's, so the hole is
/// towards −x.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WhiteHole {
    /// Charge over mass, `0 ≤ q < 1`.
    pub q: f64,
    /// Areal radius of the eye, outside the photon sphere.
    pub r_eye: f64,
    pub inside: Inside,
}

/// The ray's constants: `b²` in the scalar in use, `b`, `cos ψ`, and the unit vector across the line of sight.
#[derive(Clone, Copy, Debug)]
pub struct Launch {
    pub b: f64,
    pub w: f64,
    pub across: [f64; 3],
}

impl WhiteHole {
    /// An uncharged white hole. `None` if the eye is not outside `r = 3`, or the dust shines outside `r = 2`.
    pub fn neutral(r_eye: f64, inside: Inside) -> Option<Self> {
        let fine = match inside {
            Inside::Dark => true,
            Inside::Dust(r) => r > 0.0 && r <= 2.0,
            Inside::Universe => false,
        };
        (r_eye > 3.0 && r_eye.is_finite() && fine).then_some(WhiteHole {
            q: 0.0,
            r_eye,
            inside,
        })
    }
    /// A charged one, seen through to the universe before. `None` for a charge below 1e-30, whose turn at `r ≈ Q²/2`
    /// overflows. Below about 0.01 only the closed form is to be trusted: the other engines step too close to `r = 0`.
    pub fn charged(q: f64, r_eye: f64) -> Option<Self> {
        let s = WhiteHole {
            q,
            r_eye,
            inside: Inside::Universe,
        };
        ((1e-30..1.0).contains(&q) && r_eye > s.photon_radius() && r_eye.is_finite()).then_some(s)
    }
    /// `A(r) = 1 − 2/r + Q²/r²`.
    pub fn a(&self, r: f64) -> f64 {
        1.0 - (2.0 - self.q * self.q / r) / r
    }
    /// Radius of the circular light orbits, `(3 + √(9 − 8Q²))/2`.
    pub fn photon_radius(&self) -> f64 {
        0.5 * (3.0 + sqrt(9.0 - 8.0 * self.q * self.q))
    }
    /// Impact parameter of the edge of the disc.
    pub fn b_edge(&self) -> f64 {
        let r = self.photon_radius();
        r / sqrt(self.a(r))
    }
    /// Angle of the disc's edge from its middle.
    pub fn edge(&self) -> f64 {
        libm::asin(self.b_edge() * sqrt(self.a(self.r_eye)) / self.r_eye)
    }
    /// The ray seen along the unit vector `d`.
    pub fn launch(&self, d: &[f64; 3]) -> Launch {
        let n = sqrt(dot(d, d));
        let s = sqrt(d[1] * d[1] + d[2] * d[2]);
        let across = if s > 0.0 {
            [0.0, d[1] / s, d[2] / s]
        } else {
            [0.0, 1.0, 0.0]
        };
        Launch {
            b: self.r_eye * (s / n) / sqrt(self.a(self.r_eye)),
            w: -d[0] / n,
            across,
        }
    }
    /// Does the ray go in?
    pub fn enters(&self, l: &Launch) -> bool {
        l.w > 0.0 && l.b < self.b_edge()
    }
    /// Where the ray is stopped inside: `1/r` of the dust, or the horizon's if dark. Infinite if charged.
    fn u_stop(&self) -> f64 {
        match self.inside {
            Inside::Dark => 0.5,
            Inside::Dust(r) => 1.0 / r,
            Inside::Universe => f64::INFINITY,
        }
    }
    /// Frequency at the eye over that in the dust at `r`, where the ray has slope `w`.
    pub fn dust_shift(&self, l: &Launch, r: f64, w: f64) -> f64 {
        let u = 1.0 / r;
        let s2 = 1.0 - self.a(r);
        let bu = l.b * u;
        (1.0 + sqrt(s2) * w) / ((1.0 + s2 * bu * bu) * sqrt(self.a(self.r_eye)))
    }
    /// The hit, given the angle swept round the hole.
    fn hit(&self, l: &Launch, entered: bool, phi: f64) -> Hit {
        let (s, c) = (sin(phi), cos(phi));
        let dir = [c, s * l.across[1], s * l.across[2]];
        let still = 1.0 / sqrt(self.a(self.r_eye));
        let (fate, g) = match (entered, self.inside) {
            (false, _) => (Fate::Sky, still),
            (true, Inside::Universe) => (Fate::OtherSky, still),
            (true, Inside::Dark) => return Hit::DARK,
            (true, Inside::Dust(r)) => {
                let bu = l.b / r;
                (
                    Fate::Surface,
                    self.dust_shift(l, r, sqrt(1.0 - self.a(r) * bu * bu)),
                )
            }
        };
        if !phi.is_finite() {
            return Hit::DARK;
        }
        Hit { fate, dir, g }
    }
}

/// `∫ dt/√p(t)` between `x` and `y`, where `p` is a quartic with no zero between them (one may be an end), without its
/// roots: with `℘ = [F(x, y) + √p(x)√p(y)]/2(x − y)²`, `F` the polar form of `p`, the integral is
/// `R_F(℘ − e₁, ℘ − e₂, ℘ − e₃)`, `e` the zeros of `4z³ − g₂z − g₃` with `p`'s invariants (Weierstrass; Carlson 1999).
///
/// `c = [a₀..a₄]` with `p = a₀t⁴ + 4a₁t³ + 6a₂t² + 4a₃t + a₄`; `root` is `√p(x)√p(y)`.
fn quartic_integral(c: &[f64; 5], x: f64, y: f64, root: f64) -> f64 {
    let [a0, a1, a2, a3, a4] = *c;
    let polar = a0 * x * x * y * y
        + 2.0 * a1 * x * y * (x + y)
        + a2 * (x * x + 4.0 * x * y + y * y)
        + 2.0 * a3 * (x + y)
        + a4;
    let d = x - y;
    let wp = (polar + root) / (2.0 * d * d);
    let g2 = a0 * a4 - 4.0 * a1 * a3 + 3.0 * a2 * a2;
    let g3 = a0 * a2 * a4 + 2.0 * a1 * a2 * a3 - a2 * a2 * a2 - a0 * a3 * a3 - a1 * a1 * a4;
    // z³ + Pz + R = 0
    let (p, r) = (-0.25 * g2, -0.25 * g3);
    let disc = 0.25 * r * r + p * p * p / 27.0;
    if disc < 0.0 {
        let k = 2.0 * sqrt(-p / 3.0);
        let t = acos((3.0 * r / (p * k)).clamp(-1.0, 1.0)) / 3.0;
        let e = |n: f64| k * cos(t - n * 2.0 * core::f64::consts::PI / 3.0);
        rf(wp - e(0.0), wp - e(1.0), wp - e(2.0))
    } else {
        let s = -0.5 * r;
        let q = cbrt(s + libm::copysign(sqrt(disc), s));
        let v = if q == 0.0 { 0.0 } else { -p / (3.0 * q) };
        let e = q + v;
        let im = 0.5 * sqrt(3.0) * (q - v);
        rf_c(
            C64::re(wp - e),
            C64::new(wp + 0.5 * e, im),
            C64::new(wp + 0.5 * e, -im),
        )
        .re
    }
}

/// Engine 1: closed form. Each ray is one Carlson integral, or two if it turns.
pub mod closed {
    use super::*;

    /// The angle swept, and whether the ray went in.
    pub fn sweep(s: &WhiteHole, l: &Launch) -> (bool, f64) {
        let b2 = l.b * l.b;
        let q2 = s.q * s.q;
        // p = 1 − b²(u² − 2u³ + Q²u⁴)
        let c = [-b2 * q2, 0.5 * b2, -b2 / 6.0, 0.0, 1.0];
        let p = |u: f64| 1.0 - b2 * u * u * (1.0 - u * (2.0 - q2 * u));
        let slope = |u: f64| -2.0 * b2 * u * (1.0 - u * (3.0 - 2.0 * q2 * u));
        let u0 = 1.0 / s.r_eye;
        let enters = s.enters(l);
        if !(l.w > 0.0) {
            let i = quartic_integral(&c, 0.0, u0, fabs(l.w));
            return (false, l.b * i);
        }
        if enters && s.inside != Inside::Universe {
            let u1 = s.u_stop();
            return (true, l.b * quartic_integral(&c, u1, u0, l.w * sqrt(p(u1))));
        }
        // the turn: the first zero of p beyond u0, bracketed, then Newton
        let (mut lo, mut hi) = if enters {
            // p falls for good beyond the inner stationary point, where it is still positive
            // (its radius (3 − √(9 − 8Q²))/2, turned over so that a small charge keeps its figures)
            let inner = 0.25 * (3.0 + sqrt(9.0 - 8.0 * q2)) / q2;
            let mut h = 2.0 * inner;
            while p(h) > 0.0 {
                h *= 2.0;
            }
            (inner, h)
        } else {
            (u0, 1.0 / s.photon_radius())
        };
        let mut t = 0.5 * (lo + hi);
        for _ in 0..80 {
            let v = p(t);
            if v > 0.0 {
                lo = t;
            } else {
                hi = t;
            }
            let n = t - v / slope(t);
            // settled, asked before the bracket is: a settled step may land on the bracket's end, and to refuse it there
            // would send the search away again
            if fabs(n - t) <= 4e-16 * t {
                t = n;
                break;
            }
            t = if n > lo && n < hi { n } else { 0.5 * (lo + hi) };
        }
        let legs = quartic_integral(&c, u0, t, 0.0) + quartic_integral(&c, 0.0, t, 0.0);
        (enters, l.b * legs)
    }

    /// One ray.
    pub fn ray(s: &WhiteHole, d: &[f64; 3]) -> Hit {
        let l = s.launch(d);
        let (entered, phi) = sweep(s, &l);
        s.hit(&l, entered, phi)
    }
}

/// Engine 2: the path stepped by a fixed-order Runge–Kutta rule, eight rays at a time, in plain lanes that the
/// compiler can put in SIMD registers. Knows nothing of elliptic functions or of `b_c`: whether a ray goes in is
/// whether it gets there.
pub mod binet {
    use super::*;

    /// Rays per batch.
    pub const LANES: usize = 8;
    type V = [f64; LANES];

    /// Worst `|w² + b²u²A − 1|` on the way, over `1 + w²`.
    #[derive(Clone, Copy, Debug, Default)]
    pub struct Drift(pub f64);

    #[inline(always)]
    fn bend(b2: &V, q2: f64, u: &V) -> V {
        core::array::from_fn(|i| -b2[i] * u[i] * (1.0 - u[i] * (3.0 - 2.0 * q2 * u[i])))
    }

    /// One classical fourth-order step of `u″ = −b²(u − 3u² + 2Q²u³)`.
    #[inline(always)]
    fn step(b2: &V, q2: f64, u: &V, w: &V, h: &V) -> (V, V) {
        let go = |a: &V, c: f64, k: &V| -> V { core::array::from_fn(|i| a[i] + c * h[i] * k[i]) };
        let k1 = bend(b2, q2, u);
        let (u2, w2) = (go(u, 0.5, w), go(w, 0.5, &k1));
        let k2 = bend(b2, q2, &u2);
        let (u3, w3) = (go(u, 0.5, &w2), go(w, 0.5, &k2));
        let k3 = bend(b2, q2, &u3);
        let (u4, w4) = (go(u, 1.0, &w3), go(w, 1.0, &k3));
        let k4 = bend(b2, q2, &u4);
        (
            core::array::from_fn(|i| u[i] + h[i] / 6.0 * (w[i] + 2.0 * (w2[i] + w3[i]) + w4[i])),
            core::array::from_fn(|i| w[i] + h[i] / 6.0 * (k1[i] + 2.0 * (k2[i] + k3[i]) + k4[i])),
        )
    }

    /// Up to [`LANES`] rays with `n` steps to a radian of the local swing. The error falls as `n⁻⁴`.
    pub fn batch(s: &WhiteHole, d: &[[f64; 3]], n: f64, out: &mut [Hit]) -> Drift {
        let m = d.len();
        let l: [Launch; LANES] = core::array::from_fn(|i| s.launch(&d[i.min(m - 1)]));
        let q2 = s.q * s.q;
        let (u_out, u_in) = (0.0, s.u_stop());
        // inside the outer horizon there is no turning back before r₋
        let u_plus = 1.0 / (1.0 + sqrt(1.0 - q2));
        let b2: V = core::array::from_fn(|i| l[i].b * l[i].b);
        let mut u: V = [1.0 / s.r_eye; LANES];
        let mut w: V = core::array::from_fn(|i| l[i].w);
        let mut sig: V = [0.0; LANES];
        let mut open: [bool; LANES] = core::array::from_fn(|i| i < m);
        let mut deep = [false; LANES];
        let mut drift = 0.0f64;
        let inv = 1.0 / n;
        for _ in 0..200_000 {
            if !open.iter().any(|&o| o) {
                break;
            }
            let h: V = core::array::from_fn(|i| {
                let v = u[i];
                inv / sqrt(0.25 + b2[i] * (1.0 + v * (6.0 + 6.0 * q2 * v)))
            });
            let (u1, w1) = step(&b2, q2, &u, &w, &h);
            for i in 0..LANES {
                if !open[i] {
                    continue;
                }
                deep[i] |= u1[i] > u_plus;
                let end = if u1[i] <= u_out {
                    u_out
                } else if u1[i] >= u_in {
                    u_in
                } else {
                    u[i] = u1[i];
                    w[i] = w1[i];
                    sig[i] += h[i];
                    if sig[i] * l[i].b > 60.0 {
                        open[i] = false; // circling: on the edge to rounding
                        out[i] = Hit::DARK;
                    }
                    continue;
                };
                // land on the end: Newton on the length of the last step
                let mut x = h[i] * (end - u[i]) / (u1[i] - u[i]);
                let (mut ue, mut we) = (0.0, 0.0);
                for _ in 0..6 {
                    let (a, c) = step(
                        &[b2[i]; LANES],
                        q2,
                        &[u[i]; LANES],
                        &[w[i]; LANES],
                        &[x; LANES],
                    );
                    (ue, we) = (a[0], c[0]);
                    let dx = (end - ue) / we;
                    x += dx;
                    if fabs(dx) <= 1e-16 * h[i] {
                        break;
                    }
                }
                let e = we * we + b2[i] * ue * ue * (1.0 - ue * (2.0 - q2 * ue)) - 1.0;
                drift = drift.max(fabs(e) / (1.0 + we * we));
                open[i] = false;
                let entered = if s.q > 0.0 { deep[i] } else { end == u_in };
                out[i] = s.hit(&l[i], entered, l[i].b * (sig[i] + x));
                if let (Fate::Surface, Inside::Dust(r)) = (out[i].fate, s.inside) {
                    out[i].g = s.dust_shift(&l[i], r, we);
                }
            }
        }
        Drift(drift)
    }
}

/// Engine 3: Hamilton's equations in four dimensions for any [`Metric`], here the time reverse of Kerr–Schild's
/// Cartesian chart, which covers the outside and the white hole with no pole and no singular horizon. Order 8,
/// adaptive. It uses nothing special to spherical holes but, beyond `r = 400`, the last bit of bending by quadrature.
pub mod hamilton {
    use super::*;

    /// A traced ray, with what should have been conserved.
    #[derive(Clone, Copy, Debug)]
    pub struct Traced {
        pub hit: Hit,
        /// Worst `|g^μν p_μ p_ν|` over the largest `p_i²` met.
        pub null: f64,
        /// Relative change of the angular momentum (`p_t` is constant to the last bit).
        pub spin: f64,
        pub steps: usize,
    }

    const FAR: f64 = 400.0;

    fn radius(y: &[f64; 8]) -> f64 {
        sqrt(y[1] * y[1] + y[2] * y[2] + y[3] * y[3])
    }
    fn spin(y: &[f64; 8]) -> [f64; 3] {
        crate::camera::cross(&[y[1], y[2], y[3]], &[y[5], y[6], y[7]])
    }

    /// The momentum of the light seen along `d` with frequency 1, in the reversed chart. With `t = t′ + r* − r` its
    /// radial part is `p_r′ = p_r + p_t(1/A − 1)`.
    pub fn start(s: &WhiteHole, d: &[f64; 3]) -> [f64; 8] {
        let n = sqrt(dot(d, d));
        let a = s.a(s.r_eye);
        let root = sqrt(a);
        let px = -d[0] / n / root - root * (1.0 / a - 1.0);
        [0.0, s.r_eye, 0.0, 0.0, -root, px, -d[1] / n, -d[2] / n]
    }

    struct Watch {
        null: f64,
        size: f64,
    }

    /// Steps until `stop` fires; then to the exact place where `gap` is zero if asked.
    fn run<M: Metric>(
        m: &M,
        y: &mut [f64; 8],
        rtol: f64,
        w: &mut Watch,
        mut stop: impl FnMut(&[f64; 8]) -> Option<u32>,
        land: Option<f64>,
    ) -> (Option<u32>, usize) {
        let opts = Options {
            rtol,
            atol: rtol * 1e-2,
            h0: 0.05,
            max_steps: 20_000,
            ..Options::default()
        };
        let y0 = *y;
        let mut watch = |_: f64, y: &[f64; 8]| {
            let p = [y[4], y[5], y[6], y[7]];
            let n = norm_covector(m, &[y[0], y[1], y[2], y[3]], &p);
            w.null = w.null.max(fabs(n));
            w.size = w.size.max(p[1] * p[1] + p[2] * p[2] + p[3] * p[3]);
        };
        let rhs = |y: &[f64; 8]| geodesic_rhs_jet(m, y);
        let o = integrate_high_order(rhs, y0, f64::NEG_INFINITY, opts, &mut stop, &mut watch);
        *y = o.y;
        let mut code = match o.stop {
            Stop::Event(c) => Some(c),
            _ => None,
        };
        if let (Some(1), Some(r)) = (code, land) {
            for _ in 0..6 {
                let v = rhs(y);
                let (x, now) = ([y[1], y[2], y[3]], radius(y));
                let rdot = dot(&x, &[v[1], v[2], v[3]]) / now;
                let dl = (r - now) / rdot;
                if fabs(r - now) <= 4e-16 * r {
                    break;
                }
                let o = integrate_high_order(rhs, *y, dl, opts, |_| None, |_, _| ());
                *y = o.y;
                if o.stop != Stop::End {
                    code = None;
                    break;
                }
            }
        }
        (code, o.steps)
    }

    /// One ray at tolerance `rtol` a step.
    pub fn ray(s: &WhiteHole, d: &[f64; 3], rtol: f64) -> Traced {
        let hole = KerrSchild::new(1.0, 0.0, s.q);
        let back = TimeReversed(hole);
        let mut y = start(s, d);
        let l0 = spin(&y);
        let mut w = Watch {
            null: 0.0,
            size: 0.0,
        };
        let r_in = 1.0 / s.u_stop();
        let r_minus = 1.0 - sqrt(1.0 - s.q * s.q);
        // 1: at the surface inside. 2: far away. 3: past the turn inside r₋. 4: circling.
        let outward = |y: &[f64; 8], m: &dyn Fn(&[f64; 8]) -> [f64; 4]| {
            let v = m(y);
            -(y[1] * v[1] + y[2] * v[2] + y[3] * v[3]) > 0.0
        };
        let vel = |y: &[f64; 8]| raise(&back, &[y[0], y[1], y[2], y[3]], &[y[4], y[5], y[6], y[7]]);
        let stop = |y: &[f64; 8]| {
            let r = radius(y);
            if s.q == 0.0 && r <= r_in {
                Some(1)
            } else if r > FAR && outward(y, &vel) {
                Some(2)
            } else if s.q > 0.0 && r < r_minus && outward(y, &vel) {
                Some(3)
            } else {
                None
            }
        };
        let land = (s.q == 0.0).then_some(r_in);
        let (mut code, mut steps) = run(&back, &mut y, rtol, &mut w, stop, land);
        let entered = matches!(code, Some(1 | 3));
        if code == Some(3) {
            // Between r₋ and the singularity both charts hold, and share t: p_r changes by −2p_t(1/A − 1).
            let r = radius(&y);
            let k = -2.0 * y[4] * (1.0 / s.a(r) - 1.0) / r;
            for i in 1..4 {
                y[4 + i] += k * y[i];
            }
            let (c, n) = run(
                &hole,
                &mut y,
                rtol,
                &mut w,
                |y| (radius(y) > FAR).then_some(2),
                None,
            );
            code = c;
            steps += n;
        }
        let hit = finish(s, &y, code, entered);
        let l1 = spin(&y);
        let (n0, dl) = (
            sqrt(dot(&l0, &l0)),
            sqrt((0..3).map(|i| (l1[i] - l0[i]) * (l1[i] - l0[i])).sum()),
        );
        Traced {
            hit,
            null: w.null / w.size,
            spin: if n0 > 0.0 { dl / n0 } else { dl },
            steps,
        }
    }

    fn finish(s: &WhiteHole, y: &[f64; 8], code: Option<u32>, entered: bool) -> Hit {
        let r = radius(y);
        let x = [y[1] / r, y[2] / r, y[3] / r];
        let still = 1.0 / sqrt(s.a(s.r_eye));
        match (code, s.inside) {
            (Some(1), Inside::Dust(re)) => {
                // the grain's velocity in this chart: ṙ = s, u̇ = 1/(1 + ṙ), t̄ = u + r
                let rd = sqrt(1.0 - s.a(re));
                let td = 1.0 / (1.0 + rd) + rd;
                let omega = -(y[4] * td + rd * dot(&x, &[y[5], y[6], y[7]]));
                Hit {
                    fate: Fate::Surface,
                    dir: x,
                    g: 1.0 / omega,
                }
            }
            (Some(2), _) => {
                // what is left of the sweep, from the ray's own constants
                let l = spin(y);
                let ln = sqrt(dot(&l, &l));
                let b = ln / -y[4];
                let (b2, q2) = (b * b, s.q * s.q);
                let f = |u: f64| b / sqrt(1.0 - b2 * u * u * (1.0 - u * (2.0 - q2 * u)));
                let phi = integrate(f, 0.0, 1.0 / r, 1e-14).0;
                // backwards the point moves about −l
                let t = crate::camera::cross(&x, &l);
                let k = if ln > 0.0 { sin(phi) / ln } else { 0.0 };
                Hit {
                    fate: if entered { Fate::OtherSky } else { Fate::Sky },
                    dir: core::array::from_fn(|i| cos(phi) * x[i] + k * t[i]),
                    g: still,
                }
            }
            _ => Hit::DARK,
        }
    }
}

/// The reference: the path in a wide float by extrapolation, `f64` inputs taken as exact. Slow; for samples.
pub mod reference {
    use super::*;

    /// 256-bit floats, tolerance 1e-30 a step.
    pub type Wide = BigF<8>;

    /// The angle swept and whether the ray went in; NaN if it circles beyond 60 radians.
    pub fn sweep<T: Approximate>(s: &WhiteHole, d: &[f64; 3], rtol: f64) -> (bool, f64) {
        let c = |x: f64| T::cst(x);
        let (r, q) = (c(s.r_eye), c(s.q));
        let q2 = q * q;
        let a = c(1.0) - (c(2.0) - q2 / r) / r;
        let across = c(d[1]) * c(d[1]) + c(d[2]) * c(d[2]);
        let n2 = c(d[0]) * c(d[0]) + across;
        let b2 = r * r * across / (a * n2);
        let b = b2.sqrt();
        let w0 = -(c(d[0]) / n2.sqrt());
        let bf = b.val();
        let f = |y: &[T; 2]| {
            let u = y[0];
            [y[1], -(b2 * u * (c(1.0) - u * (c(3.0) - c(2.0) * q2 * u)))]
        };
        let opts = Options {
            rtol,
            atol: rtol,
            h0: 0.01,
            h_max: 0.4 / sqrt(0.02 + bf * bf),
            max_steps: 100_000,
        };
        let u_in = s.u_stop();
        let u_plus = 1.0 / (1.0 + sqrt(1.0 - s.q * s.q));
        let mut deep = false;
        let o = extrapolate(
            f,
            [c(1.0) / r, w0],
            c(60.0 / bf.max(1e-3)),
            opts,
            |y| {
                let u = y[0].val();
                deep |= u > u_plus;
                (u <= 0.0 || u >= u_in).then_some(1)
            },
            |_, _| (),
        );
        if o.stop != Stop::Event(1) {
            return (false, f64::NAN);
        }
        let inside = o.y[0].val() > 0.0;
        let end = if inside {
            match s.inside {
                Inside::Dust(r) => c(1.0) / c(r),
                _ => c(0.5),
            }
        } else {
            c(0.0)
        };
        let (mut y, mut sig) = (o.y, o.lambda);
        for _ in 0..12 {
            let h = (end - y[0]) / y[1];
            if fabs(h.val()) <= rtol {
                sig = sig + h;
                break;
            }
            let o = extrapolate(f, y, h, opts, |_| None, |_, _| ());
            y = o.y;
            sig = sig + h;
        }
        (inside || deep, (b * sig).val())
    }

    /// One ray.
    pub fn ray(s: &WhiteHole, d: &[f64; 3]) -> Hit {
        let (entered, phi) = sweep::<Wide>(s, d, 1e-30);
        s.hit(&s.launch(d), entered, phi)
    }
}

/// The brightest thing on the disc: `g` at its middle and at its edge, for dust at `r`.
pub fn disc_shifts(s: &WhiteHole, r: f64) -> (f64, f64) {
    let at = |b: f64| {
        let l = Launch {
            b,
            w: 1.0,
            across: [0.0, 1.0, 0.0],
        };
        s.dust_shift(&l, r, sqrt(1.0 - s.a(r) * b * b / (r * r)))
    };
    (at(0.0), at(s.b_edge()))
}

/// `r* = r + 2 ln(r/2 − 1)`, uncharged.
pub fn tortoise(r: f64) -> f64 {
    r + 2.0 * log(0.5 * r - 1.0)
}
