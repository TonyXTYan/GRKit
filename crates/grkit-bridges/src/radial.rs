//! Radial motion in Schwarzschild and Reissner–Nordström, A = 1 − 2M/r + Q²/r², in closed form.
//!
//! ṙ² = E² − A. With charge, A → +∞ at r → 0, so a neutral body turns at
//! r_min = Q²/(M + √(M² + (E² − 1)Q²)), inside r₋, and comes out through another pair of horizons
//! (Graves & Brill 1960). ṙ² depends on r alone, so the way out takes the same proper time as the way in.
//!
//! Exact consequences of exact solutions; that the inner horizon is passable is the idealisation. See
//! [`light_shift`] for what is wrong with it.

use grkit_metric::real::{Dual, Real};
use grkit_metric::StaticSpherical;
use libm::{asin, asinh, fabs, sqrt};

/// Inner turning radius of a radial neutral body of energy `e` per unit mass. 0 for q = 0: the singularity.
pub fn turning_radius(m: f64, q: f64, e: f64) -> f64 {
    let q2 = q * q;
    q2 / (m + sqrt(m * m + (e - 1.0) * (e + 1.0) * q2))
}

/// ∫₀¹ du/√(1 + zu²) and ∫₀¹ u² du/√(1 + zu²), z ≥ −1.
fn legs(z: f64) -> (f64, f64) {
    let w = sqrt(fabs(z));
    let s = if w == 0.0 {
        1.0
    } else if z > 0.0 {
        asinh(w) / w
    } else {
        asin(w) / w
    };
    if fabs(z) > 0.25 {
        return (s, (sqrt(1.0 + z) - s) / (2.0 * z));
    }
    // Σ C(−½, n) zⁿ/(2n + 3)
    let (mut c, mut g) = (1.0, 0.0);
    for n in 0..40 {
        let t = c / (2 * n + 3) as f64;
        g += t;
        if fabs(t) < 1e-18 {
            break;
        }
        c *= -z * (2 * n + 1) as f64 / (2 * n + 2) as f64;
    }
    (s, g)
}

/// Proper time of a radial neutral geodesic from its inner turning point (q ≠ 0) or from the singularity (q = 0) out
/// to `r`, for any energy: bound, just bound (E = 1) or free. NaN where it does not get to.
///
/// With k = E² − 1, r = r_min + x² and c = 2√(M² + kQ²), the radicand r²ṙ² = x²(c + kx²), so
/// τ = ∫ 2(r_min + x²) dx/√(c + kx²). At E = 1 this is (Mr + Q²)√(2Mr − Q²)/3M², and (2/3)√(r³/2M) for q = 0.
pub fn proper_time(m: f64, q: f64, e: f64, r: f64) -> f64 {
    let k = (e - 1.0) * (e + 1.0);
    let c = 2.0 * sqrt(m * m + k * q * q);
    let lo = turning_radius(m, q, e);
    let x2 = r - lo;
    let (s, g) = legs(k * x2 / c);
    2.0 * sqrt(x2 / c) * (lo * s + x2 * g)
}

/// Proper time of a bound neutral body in Reissner–Nordström between two inner turns, or from its highest point in one
/// universe of the idealised extension to that in the next: 2πM/(1 − E²)^{3/2}, whatever the charge.
pub fn bounce_period(m: f64, e: f64) -> f64 {
    let k = (1.0 - e) * (1.0 + e);
    2.0 * core::f64::consts::PI * m / (k * sqrt(k))
}

/// ½ dA/dr at a zero of A: the surface gravity κ, positive at an event horizon and negative at an inner one.
pub fn surface_gravity<S: StaticSpherical>(s: &S, r: f64) -> f64 {
    0.5 * s.a(Dual::var(r)).d
}

/// The frequency that a radial body measures for radial light of unit Killing energy: (ingoing light, outgoing
/// light) = ((E + ṙ)/A, (E − ṙ)/A) = (dv/dτ, du/dτ). Between horizons E may have either sign. A negative result there
/// means that light of that family has negative Killing energy: it comes from the other exterior.
///
/// The product is 1/A, so at a horizon at least one of them diverges: that of the light which runs along the horizon
/// instead of crossing it. A proper time Δτ from the crossing |A| ≈ 2|κE|Δτ, so the shift is 1/(|κ|Δτ), or e^{|κ|v} in
/// terms of the advanced time v of the ray. A body that crosses r₋ meets all the light that ever falls in from
/// one of the two outside universes in a finite time: from its own if E < 0 there, from the other if E > 0.
/// This is a test ray's shift. That real radiation then turns r₋ into a singularity is Poisson & Israel's
/// result (1990), not computed here.
pub fn light_shift<T: Real>(a: T, e: T, rdot: T) -> (T, T) {
    let one = T::cst(1.0);
    if (e * rdot).at_least(T::cst(0.0)) == Some(true) {
        ((e + rdot) / a, one / (e + rdot))
    } else {
        (one / (e - rdot), (e - rdot) / a)
    }
}
