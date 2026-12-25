//! Maximal Schwarzschild in the null form of Kruskal–Szekeres coordinates, (U, V, θ, φ) (Kruskal 1960; Szekeres 1960):
//!
//! ds² = −F dU dV + r² dΩ²,   F = (32M³/r) e^{−r/2M},   (r/2M − 1) e^{r/2M} = −UV.
//!
//! Regular through r = 2M. U and V are constant along outgoing and ingoing radial light and both grow to the future.
//! The usual time and space coordinates are T = ½(V + U), X = ½(V − U), and −UV = X² − T². The code keeps U and V because
//! at a static time t they differ by a factor e^{t/2M}: formed as T − X, the smaller one would lose all its digits.
//! The horizons are U = 0 and V = 0:
//!
//! | region | U | V | |
//! |---|---|---|---|
//! | I | − | + | our exterior |
//! | II | + | + | black hole, ends at r = 0 |
//! | III | + | − | the other exterior |
//! | IV | − | − | white hole, begins at r = 0 |
//!
//! **No causal curve joins I and III.** A future causal vector has F U̇V̇ ≥ r²|Ω̇|² ≥ 0 and U̇ + V̇ > 0, hence U̇ ≥ 0
//! and V̇ ≥ 0. Neither U nor V can come back from positive to negative, so the only order is IV → (I or III) → II.
//!
//! The time translation of the exteriors is ξ = (V ∂_V − U ∂_U)/4M, with conserved E = −p·ξ. In III it points to the past.
//!
//! Exact vacuum solution, idealised: a hole made by collapse has only parts of I and II. UV grows as e^{r/2M},
//! so `f64` ends near r = 1400 M.

use grkit_metric::metric::M4;
use grkit_metric::real::Real;
use grkit_metric::Metric;
use libm::{exp, expm1, fabs, log, sqrt};

/// The four regions of the maximal extension. A horizon counts as part of the region to its future.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Region {
    /// I: r > 2M, our side.
    Exterior,
    /// II: r < 2M, everything ends at r = 0.
    BlackHole,
    /// III: r > 2M, the other side.
    OtherExterior,
    /// IV: r < 2M, everything leaves.
    WhiteHole,
}

/// Maximal Schwarzschild of mass `m` in null Kruskal–Szekeres coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Kruskal {
    pub m: f64,
}

/// y ≥ 0 with (y − 1) e^y = s, that is y = 1 + W₀(s/e), for s ≥ −1; NaN below. By Newton's method. The error is a few
/// ULP, plus the error of s times dy/ds = e^{−y}/y: near the singularity (s → −1) that factor is 1/√(2(1 + s)).
pub fn areal_ratio(s: f64) -> f64 {
    if !(s >= -1.0) || s == f64::INFINITY {
        return f64::NAN;
    }
    let p = sqrt(2.0 * (1.0 + s));
    if p == 0.0 {
        return 0.0;
    }
    let far = s > 7.0;
    let mut y = if far {
        log(s)
    } else if s < 1.0 {
        p - p * p / 3.0 + 11.0 / 72.0 * p * p * p
    } else {
        2.0
    };
    for _ in 0..30 {
        let step = if far {
            // y + ln(y − 1) = ln s, whose slope is y/(y − 1)
            (y - 1.0) / y * (y + log(y - 1.0) - log(s))
        } else {
            // h = (y − 1) − s e^{−y}, whose slope is y − h; near the singularity with 1 + s kept whole
            let h = if y < 0.5 {
                y + expm1(-y) - (1.0 + s) * exp(-y)
            } else {
                y - 1.0 - s * exp(-y)
            };
            h / (y - h)
        };
        y -= step;
        if fabs(step) <= 4e-16 * (y + 1.0 / y) {
            break;
        }
    }
    y
}

/// [`areal_ratio`] over any [`Real`], with e^{−y}: exact derivatives up to third order, from Newton's steps taken in
/// `T` about the `f64` root y₀ (each step doubles the number of right orders).
///
/// The equation is taken about the root, with y = y₀ + d, s = s₀ + δ and (y₀ − 1) e^{y₀} = s₀, so that y₀ − 1 cancels
/// on paper: y₀ d + (1 − y₀)(e^{−d} − 1 + d) = δ e^{−y}. Near r = 0 both y − 1 and s e^{−y} are close to −1 and their
/// difference is of order y², so subtracting them would spoil the root by about 1e−16/y.
///
/// The value itself is `f64`-accurate in every type, so a wide type gains nothing. The root and its exponential come
/// from `f64` with no error bound, so in a type that keeps one (a certified ball) the answer is NaN and not a false proof.
fn ratio_and_exp<T: Real>(s: T) -> (T, T) {
    let one = T::cst(1.0);
    // Only a type with an error bound cannot tell that a rounded number is not less than itself.
    let third = one / T::cst(3.0);
    if third.at_least(third).is_none() {
        return (T::cst(f64::NAN), T::cst(f64::NAN));
    }
    let y0 = areal_ratio(s.val());
    let (c, e0) = (T::cst(y0), T::cst(exp(-y0)));
    let ds = s - T::cst(s.val());
    // e^{−d} − 1 + d, to the third order that the derivatives need
    let bend = |d: T| d * d * T::cst(0.5) * (one - d / T::cst(3.0));
    let mut d = T::cst(0.0);
    for _ in 0..2 {
        let b = bend(d);
        d = d - (c * d + (one - c) * b - ds * e0 * (one - d + b)) / (c + d);
    }
    (c + d, e0 * (one - d + bend(d)))
}

impl Kruskal {
    pub fn new(m: f64) -> Self {
        Kruskal { m }
    }
    /// Areal radius r at (U, V); NaN beyond either singularity.
    pub fn radius(&self, x: &[f64; 4]) -> f64 {
        2.0 * self.m * areal_ratio(-(x[0] * x[1]))
    }
    /// F = (32M³/r) e^{−r/2M}; g_UV = −F/2, or g_TT = −F and g_XX = F.
    pub fn conformal_factor(&self, x: &[f64; 4]) -> f64 {
        -2.0 * self.components(x)[0][1]
    }
    /// The region at (U, V), or `None` at and beyond the singularities.
    pub fn region(&self, x: &[f64; 4]) -> Option<Region> {
        if !(self.radius(x) > 0.0) {
            return None;
        }
        Some(match (x[0] >= 0.0, x[1] >= 0.0) {
            (false, true) => Region::Exterior,
            (true, true) => Region::BlackHole,
            (true, false) => Region::OtherExterior,
            (false, false) => Region::WhiteHole,
        })
    }
    /// (U, V) at static time `t` and areal radius `r` in region I (r ≥ 2M):
    /// V, −U = √(r/2M − 1) e^{(r ± t)/4M}.
    pub fn from_static(&self, t: f64, r: f64) -> [f64; 2] {
        let root = sqrt(r / (2.0 * self.m) - 1.0);
        let k = 0.25 / self.m;
        [-root * exp((r - t) * k), root * exp((r + t) * k)]
    }
    /// E = −p·ξ = (U p_U − V p_V)/4M, conserved; the energy at infinity of a body in region I.
    pub fn energy(&self, x: &[f64; 4], p: &[f64; 4]) -> f64 {
        (x[0] * p[0] - x[1] * p[1]) / (4.0 * self.m)
    }
    /// The radial velocity (U̇, V̇) of a body (`mu2` = 1) or of light (`mu2` = 0) of Killing energy `e`, with ṙ > 0
    /// if `outward`. From E = (F/8M)(V U̇ − U V̇) and F U̇V̇ = μ²:
    /// V U̇ = (4M/F)(E − ṙ), U V̇ = −(4M/F)(E + ṙ), ṙ² = E² − μ²(1 − 2M/r).
    /// Regular on the horizon that the motion crosses. NaN where that motion does not exist.
    pub fn radial_velocity(&self, x: &[f64; 4], e: f64, mu2: f64, outward: bool) -> [f64; 2] {
        let (u, v) = (x[0], x[1]);
        let y = self.radius(x) / (2.0 * self.m);
        let f = self.conformal_factor(x);
        let speed = sqrt(e * e - mu2 * (1.0 - 1.0 / y));
        let rdot = if outward { speed } else { -speed };
        let m4 = 4.0 * self.m;
        // The factor of the pair E ∓ ṙ that cancels is replaced through (E − ṙ)(E + ṙ) = μ²A.
        if e * rdot > 0.0 {
            [-u * mu2 / (m4 * (e + rdot)), -m4 * (e + rdot) / (f * u)]
        } else {
            [m4 * (e - rdot) / (f * v), v * mu2 / (m4 * (e - rdot))]
        }
    }
    /// Areal radius of the narrowest sphere of the slice T = const: (1 − r/2M) e^{r/2M} = T². It is 2M at T = 0 and
    /// 0 at T = ±1: the Einstein–Rosen bridge opens and pinches off (Fuller & Wheeler 1962). A clock at X = 0
    /// lives 2πM in all, πM of it after T = 0.
    pub fn bridge_radius(&self, t: f64) -> f64 {
        self.radius(&[t, t, 0.0, 0.0])
    }
}

impl Metric for Kruskal {
    const COORDS: [&'static str; 4] = ["U", "V", "theta", "phi"];
    const CHART: &'static str = "Kruskal-Szekeres (null)";
    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        let (y, e) = ratio_and_exp(-(x[0] * x[1]));
        let m = T::Base::cst(self.m);
        let f = T::lift(T::Base::cst(16.0) * m * m) * e / y;
        let r = T::cst(2.0 * self.m) * y;
        let s = x[2].sin();
        let (z, h) = (T::cst(0.0), -(f * T::cst(0.5)));
        [
            [z, h, z, z],
            [h, z, z, z],
            [z, z, r * r, z],
            [z, z, z, r * r * s * s],
        ]
    }
}

/// A body that leaves the white hole, rises to rest at `r_max` > 2M in region I at T = 0, and falls into the black
/// hole: E² = 1 − 2M/r_max. Closed form in the angle η ∈ (−π, π), zero at the top:
///
/// r = ½ r_max (1 + cos η),   τ = √(r_max³/8M) (η + sin η),
/// V, −U = (α cos ½η ± sin ½η) exp{r/4M ± ½α [η + (r_max/4M)(η + sin η)]},   α = √(r_max/2M − 1).
///
/// The first two are the textbook cycloid. The third follows from its static time t(η), with the two factors that
/// vanish at the horizons cancelled against √|r/2M − 1|, so one formula holds in IV, I and II. The body leaves the
/// white hole at tan ½η = −α and enters the black hole at tan ½η = α.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cycloid {
    pub m: f64,
    pub r_max: f64,
}

/// A point of a [`Cycloid`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Event {
    /// Proper time, zero at the top.
    pub tau: f64,
    pub r: f64,
    pub u: f64,
    pub v: f64,
}

impl Cycloid {
    pub fn new(m: f64, r_max: f64) -> Self {
        Cycloid { m, r_max }
    }
    /// Killing energy per unit mass, √(1 − 2M/r_max).
    pub fn energy(&self) -> f64 {
        sqrt(1.0 - 2.0 * self.m / self.r_max)
    }
    /// The event at angle `eta`; NaN for r_max < 2M (such a body never leaves the two holes).
    pub fn at(&self, eta: f64) -> Event {
        let (m, big) = (self.m, self.r_max);
        let (sh, ch) = (libm::sin(0.5 * eta), libm::cos(0.5 * eta));
        let r = big * ch * ch;
        let swing = eta + libm::sin(eta);
        let alpha = sqrt(big / (2.0 * m) - 1.0);
        let phase = 0.5 * alpha * (eta + 0.25 * big / m * swing);
        Event {
            tau: sqrt(big * big * big / (8.0 * m)) * swing,
            r,
            u: (sh - alpha * ch) * exp(0.25 * r / m - phase),
            v: (sh + alpha * ch) * exp(0.25 * r / m + phase),
        }
    }
    /// |η| at areal radius `r` ≤ r_max.
    pub fn angle(&self, r: f64) -> f64 {
        2.0 * libm::acos(sqrt(r / self.r_max))
    }
    /// Proper time spent outside: from the white hole's horizon to the black hole's.
    pub fn time_outside(&self) -> f64 {
        2.0 * self.at(self.angle(2.0 * self.m)).tau
    }
}
