//! Equatorial circular orbits of any stationary, axisymmetric,
//! reflection-symmetric metric in coordinates (t, r, θ, φ), from the metric
//! alone. Used to find photon orbits and innermost stable circular orbits
//! (ISCOs) numerically, independently of each spacetime's closed forms,
//! which the tests then compare against.
//!
//! Derivation. On the equator a circular orbit has u = u^t (1, 0, 0, Ω).
//! The r-component of the geodesic equation reduces to
//! ∂_r g_tt + 2 Ω ∂_r g_tφ + Ω² ∂_r g_φφ = 0, so
//! Ω = (−g'_tφ ± √(g'_tφ² − g'_tt g'_φφ)) / g'_φφ (prime = ∂_r).
//! Normalisation gives u^t = 1/√(−N), N = g_tt + 2 g_tφ Ω + g_φφ Ω². Then
//! E = −u_t = −(g_tt + g_tφ Ω) u^t and L = u_φ = (g_tφ + g_φφ Ω) u^t.
//! A circular photon orbit is where N → 0 (u^t → ∞). The ISCO is where
//! dE/dr = 0 along the family (equivalently dL/dr = 0).

use crate::metric::{Metric, M4};
use crate::real::{Dual, Real};
use grkit_num::root;

const HALF_PI: f64 = core::f64::consts::FRAC_PI_2;

fn eq_point<T: Real>(r: T) -> [T; 4] {
    [T::cst(0.0), r, T::cst(HALF_PI), T::cst(0.0)]
}

/// Orbital angular velocity dφ/dt of the circular geodesic at radius `r`.
/// `prograde = true` takes the + root (co-rotating for a > 0).
pub fn omega<M: Metric, T: Real>(m: &M, r: T, prograde: bool) -> T {
    let g: M4<Dual<T>> = m.components(&eq_point(Dual::var(r)));
    let (tt, tp, pp) = (g[0][0].d, g[0][3].d, g[3][3].d);
    let s = (tp * tp - tt * pp).sqrt();
    let s = if prograde { s } else { -s };
    (-tp + s) / pp
}

/// N = g_tt + 2 g_tφ Ω + g_φφ Ω²: negative where the circular geodesic is
/// timelike, zero at a circular photon orbit.
pub fn norm_n<M: Metric, T: Real>(m: &M, r: T, prograde: bool) -> T {
    let w = omega(m, r, prograde);
    let g: M4<T> = m.components(&eq_point(r));
    g[0][0] + T::cst(2.0) * g[0][3] * w + g[3][3] * w * w
}

/// Specific energy E and angular momentum L of the circular geodesic at `r`.
pub fn energy_momentum<M: Metric, T: Real>(m: &M, r: T, prograde: bool) -> (T, T) {
    let w = omega(m, r, prograde);
    let g: M4<T> = m.components(&eq_point(r));
    let n = g[0][0] + T::cst(2.0) * g[0][3] * w + g[3][3] * w * w;
    let ut = T::cst(1.0) / (-n).sqrt();
    (-(g[0][0] + g[0][3] * w) * ut, (g[0][3] + g[3][3] * w) * ut)
}

/// dE/dr along the circular family, exact to rounding (nested duals).
pub fn de_dr<M: Metric>(m: &M, r: f64, prograde: bool) -> f64 {
    energy_momentum(m, Dual::var(r), prograde).0.d
}

/// Bisection on `[lo, hi]` for the boundary of `inside(r)`, which must be
/// true at `lo` and false at `hi`. Runs to the last representable bit.
pub fn bisect(mut lo: f64, mut hi: f64, mut inside: impl FnMut(f64) -> bool) -> f64 {
    if !inside(lo) || inside(hi) {
        return f64::NAN;
    }
    for _ in 0..2000 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if inside(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The root of `f` on `[lo, hi]`, which must be positive at `hi` and not at
/// `lo` (undefined there will do), by `grkit_num::root`: about a dozen
/// evaluations, where [`bisect`] takes fifty-five for the same digits.
fn outside_from(lo: f64, hi: f64, mut f: impl FnMut(f64) -> f64) -> f64 {
    let (mut at_lo, mut at_hi) = (f64::NAN, f64::NAN);
    let r = root(
        |r| {
            let v = f(r);
            if r == lo {
                at_lo = v;
            } else if r == hi {
                at_hi = v;
            }
            v
        },
        lo,
        hi,
    );
    if at_lo > 0.0 || !(at_hi > 0.0) {
        return f64::NAN;
    }
    r
}

/// Equatorial circular photon orbit in `[lo, hi]`: the root of N. `lo`
/// must be inside the orbit (N ≥ 0 or undefined) and `hi` outside (N < 0).
pub fn photon_orbit<M: Metric>(m: &M, prograde: bool, lo: f64, hi: f64) -> f64 {
    outside_from(lo, hi, |r| -norm_n(m, r, prograde))
}

/// Innermost stable circular orbit in `[lo, hi]`: the root of dE/dr. `lo`
/// is between the photon orbit and the ISCO, `hi` outside the ISCO.
pub fn isco<M: Metric>(m: &M, prograde: bool, lo: f64, hi: f64) -> f64 {
    outside_from(lo, hi, |r| de_dr(m, r, prograde))
}

/// For a static metric: the photon sphere is the extremum of the impact
/// parameter of circular light, b²(r) = g_φφ/(−g_tt) on the equator.
/// Returns the root of d(b²)/dr in `[lo, hi]` (inside: decreasing).
pub fn static_photon_sphere<M: Metric>(m: &M, lo: f64, hi: f64) -> f64 {
    outside_from(lo, hi, |r| {
        let g: M4<Dual<f64>> = m.components(&eq_point(Dual::var(r)));
        let b2 = g[3][3] / (-g[0][0]);
        b2.d
    })
}

/// Critical impact parameter b = L/E of the circular photon orbit at `r`
/// (any stationary metric): solves N = 0 with p = (−E, 0, 0, L), i.e.
/// b = −(g_tφ + g_φφ Ω)/(g_tt + g_tφ Ω) at Ω of the photon orbit.
pub fn photon_impact<M: Metric>(m: &M, r: f64, prograde: bool) -> f64 {
    let w = omega(m, r, prograde);
    let g: M4<f64> = m.components(&eq_point(r));
    -(g[0][3] + g[3][3] * w) / (g[0][0] + g[0][3] * w)
}
