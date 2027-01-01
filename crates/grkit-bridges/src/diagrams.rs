//! Coordinate charts for Penrose–Carter and Kruskal–Szekeres diagrams.
//!
//! G = c = 1. A Penrose diagram here is the conformal compactification of a double-null chart:
//! U′ = arctan U, V′ = arctan V, then T′ = ½(V′ + U′), R′ = ½(V′ − U′). Radial light is at 45° in
//! (T′, R′) because U and V are null. The maps are pointwise: a lab samples the curves.
//!
//! Maximal Schwarzschild, Reissner–Nordström and Kerr diagrams are exact solutions and idealised
//! extensions. Collapse has no white hole and no second exterior. Nothing here says that a real
//! black hole leads anywhere. Ellis's wormhole is speculative: its throat needs matter that breaks
//! the null-energy condition.
//!
//! Kruskal's (U, V) of Schwarzschild stay those of [`crate::Kruskal`]. This module adds the
//! time-space pair (T, X), the inverse in every region, and the compactification. `f64` overflows
//! on (U, V) for |t| ≳ 2800 M; the compactified coordinates stay finite, from the logarithms.

use crate::kruskal::{areal_ratio, Cycloid, Kruskal, Region};
use grkit_metric::{KerrNewman, Kottler, ReissnerNordstrom, StaticSpherical};
use libm::{atan, exp, fabs, hypot, log, sqrt, tan, tanh};

const PI: f64 = core::f64::consts::PI;
const HALF_PI: f64 = core::f64::consts::FRAC_PI_2;
const NAN: f64 = f64::NAN;

/// arctan of a number that may overflow, from its sign and the logarithm of its absolute value.
/// For |x| > 1, arctan x = sign(x) (π/2 − arctan(1/|x|)), and 1/|x| = e^{−ln|x|}.
pub fn atan_from_ln(sign: f64, ln_abs: f64) -> f64 {
    if !ln_abs.is_finite() {
        return if ln_abs == f64::INFINITY {
            sign.signum() * HALF_PI
        } else {
            NAN
        };
    }
    if sign == 0.0 {
        return 0.0;
    }
    let s = if sign > 0.0 { 1.0 } else { -1.0 };
    if ln_abs > 0.0 {
        s * (HALF_PI - atan(exp(-ln_abs)))
    } else {
        atan(s * exp(ln_abs))
    }
}

/// Compactified null coordinates (U′, V′) = (arctan U, arctan V), then (T′, R′).
pub fn compactify_null(u: f64, v: f64) -> [f64; 2] {
    let up = atan(u);
    let vp = atan(v);
    [0.5 * (vp + up), 0.5 * (vp - up)]
}

/// Inverse of [`compactify_null`]: U = tan U′, V = tan V′.
pub fn expand_null(tp: f64, rp: f64) -> [f64; 2] {
    let up = tp - rp;
    let vp = tp + rp;
    if !(fabs(up) < HALF_PI && fabs(vp) < HALF_PI) {
        return [NAN, NAN];
    }
    [tan(up), tan(vp)]
}

/// (T, X) from null Kruskal–Szekeres (U, V): T = ½(V + U), X = ½(V − U).
pub fn uv_to_tx(u: f64, v: f64) -> [f64; 2] {
    [0.5 * (v + u), 0.5 * (v - u)]
}

/// (U, V) from (T, X): U = T − X, V = T + X.
pub fn tx_to_uv(t: f64, x: f64) -> [f64; 2] {
    [t - x, t + x]
}

// ---------------------------------------------------------------------------------------------
// Minkowski
// ---------------------------------------------------------------------------------------------

/// Minkowski (t, r) with r ≥ 0, compactified: u = t − r, v = t + r, then [`compactify_null`].
/// The diamond is |T′| + R′ < π/2, R′ ≥ 0. i⁺ is (π/2, 0), i⁰ is (0, π/2), ℐ⁺ is T′ + R′ = π/2.
pub fn minkowski_penrose(t: f64, r: f64) -> [f64; 2] {
    if !(r >= 0.0) || !t.is_finite() {
        return [NAN, NAN];
    }
    compactify_null(t - r, t + r)
}

/// Inverse of [`minkowski_penrose`].
pub fn minkowski_from_penrose(tp: f64, rp: f64) -> [f64; 2] {
    let [u, v] = expand_null(tp, rp);
    let t = 0.5 * (v + u);
    let r = 0.5 * (v - u);
    if r >= -1e-15 {
        [t, r.max(0.0)]
    } else {
        [NAN, NAN]
    }
}

/// Where a named point of Minkowski's Penrose diagram sits: i⁺, i⁻, i⁰, or a point of ℐ⁺ or ℐ⁻
/// at compactified radius `rp` ∈ (0, π/2). `which` is `"i+"`, `"i-"`, `"i0"`, `"scri+"`, `"scri-"`.
pub fn minkowski_boundary(which: &str, rp: f64) -> [f64; 2] {
    match which {
        "i+" => [HALF_PI, 0.0],
        "i-" => [-HALF_PI, 0.0],
        "i0" => [0.0, HALF_PI],
        "scri+" if rp > 0.0 && rp < HALF_PI => [HALF_PI - rp, rp],
        "scri-" if rp > 0.0 && rp < HALF_PI => [rp - HALF_PI, rp],
        _ => [NAN, NAN],
    }
}

// ---------------------------------------------------------------------------------------------
// Schwarzschild tortoise, Kruskal, Penrose
// ---------------------------------------------------------------------------------------------

/// Schwarzschild tortoise r* = r + 2M ln|r/2M − 1|. Diverges at r = 2M; NaN for r ≤ 0.
pub fn tortoise_schwarzschild(m: f64, r: f64) -> f64 {
    if !(m > 0.0 && r > 0.0) {
        return NAN;
    }
    let two_m = 2.0 * m;
    if r == two_m {
        return f64::NEG_INFINITY;
    }
    r + two_m * log(fabs(r / two_m - 1.0))
}

/// Sign and ln|·| of Kruskal's (U, V) at Schwarzschild (t, r) in `region`. Finite when (U, V)
/// themselves overflow. On r = 2M the chart is singular: NaN.
pub fn schwarzschild_ln_uv(m: f64, t: f64, r: f64, region: Region) -> [f64; 4] {
    if !(m > 0.0 && r > 0.0) || r == 2.0 * m || !t.is_finite() {
        return [NAN, NAN, NAN, NAN];
    }
    let two_m = 2.0 * m;
    let k = 0.25 / m;
    let outside = r > two_m;
    let half = 0.5 * log(fabs(r / two_m - 1.0));
    // ln|U| and ln|V| share ½ ln|r/2M − 1| + r/4M, and differ by ± t/4M.
    let mid = half + r * k;
    let (su, lu, sv, lv) = match (region, outside) {
        (Region::Exterior, true) => (-1.0, mid - t * k, 1.0, mid + t * k),
        (Region::OtherExterior, true) => (1.0, mid + t * k, -1.0, mid - t * k),
        (Region::BlackHole, false) => (1.0, mid - t * k, 1.0, mid + t * k),
        (Region::WhiteHole, false) => (-1.0, mid + t * k, -1.0, mid - t * k),
        _ => return [NAN, NAN, NAN, NAN],
    };
    [su, lu, sv, lv]
}

fn exp_signed(sign: f64, ln_abs: f64) -> f64 {
    if !ln_abs.is_finite() {
        return if ln_abs == f64::INFINITY {
            sign.signum() * f64::INFINITY
        } else {
            NAN
        };
    }
    if ln_abs > 709.78 {
        sign.signum() * f64::INFINITY
    } else if ln_abs < -745.0 {
        0.0 * sign.signum()
    } else {
        sign.signum() * exp(ln_abs)
    }
}

/// Kruskal–Szekeres (U, V) at Schwarzschild (t, r) in `region`. Agrees with
/// [`Kruskal::from_static`] in region I for r > 2M. Overflows for |t| ≳ 2800 M.
pub fn schwarzschild_to_uv(m: f64, t: f64, r: f64, region: Region) -> [f64; 2] {
    let [su, lu, sv, lv] = schwarzschild_ln_uv(m, t, r, region);
    [exp_signed(su, lu), exp_signed(sv, lv)]
}

/// (T, X) = (½(V+U), ½(V−U)) from [`schwarzschild_to_uv`].
pub fn schwarzschild_to_tx(m: f64, t: f64, r: f64, region: Region) -> [f64; 2] {
    let [u, v] = schwarzschild_to_uv(m, t, r, region);
    uv_to_tx(u, v)
}

/// Inverse: (t, r, region) from Kruskal (U, V). On a horizon t is ±∞. Beyond a singularity, NaN.
pub fn kruskal_to_schwarzschild(m: f64, u: f64, v: f64) -> (f64, f64, Option<Region>) {
    let k = Kruskal::new(m);
    let r = k.radius(&[u, v, 0.0, 0.0]);
    if !(r > 0.0) {
        return (NAN, NAN, None);
    }
    let region = k.region(&[u, v, 0.0, 0.0]);
    let two_m = 2.0 * m;
    if u == 0.0 && v == 0.0 {
        return (0.0, two_m, region);
    }
    if u == 0.0 {
        let t = if v > 0.0 {
            f64::INFINITY
        } else {
            f64::NEG_INFINITY
        };
        return (t, two_m, region);
    }
    if v == 0.0 {
        let t = if u > 0.0 {
            f64::INFINITY
        } else {
            f64::NEG_INFINITY
        };
        return (t, two_m, region);
    }
    // log|V| − log|U|, not log of the ratio: for |t| ≳ 1400 M one of U, V is tiny and the
    // ratio overflows or underflows while both coordinates are still finite.
    let t = match region {
        Some(Region::Exterior) => two_m * (log(v) - log(-u)),
        Some(Region::OtherExterior) => two_m * (log(u) - log(-v)),
        Some(Region::BlackHole) => two_m * (log(v) - log(u)),
        Some(Region::WhiteHole) => two_m * (log(-u) - log(-v)),
        None => NAN,
    };
    (t, r, region)
}

/// Compactified Kruskal (T′, R′) from (U, V), including when (U, V) overflow: uses arctan of the
/// finite values, or [`atan_from_ln`] when a logarithm is given instead.
pub fn kruskal_penrose(u: f64, v: f64) -> [f64; 2] {
    compactify_null(u, v)
}

/// Compactified Kruskal from Schwarzschild (t, r), stable for large |t|.
pub fn schwarzschild_penrose(m: f64, t: f64, r: f64, region: Region) -> [f64; 2] {
    let [su, lu, sv, lv] = schwarzschild_ln_uv(m, t, r, region);
    if !lu.is_finite() {
        return [NAN, NAN];
    }
    let up = atan_from_ln(su, lu);
    let vp = atan_from_ln(sv, lv);
    [0.5 * (vp + up), 0.5 * (vp - up)]
}

/// Inverse of [`kruskal_penrose`].
pub fn penrose_to_kruskal(tp: f64, rp: f64) -> [f64; 2] {
    expand_null(tp, rp)
}

/// r = 0 in Kruskal: T² − X² = 1. `branch` is +1 for the black-hole singularity (T > 0) and −1 for
/// the white-hole singularity (T < 0). X may be any finite value.
pub fn schwarzschild_singularity_tx(x: f64, branch: f64) -> [f64; 2] {
    if !x.is_finite() || !(branch == 1.0 || branch == -1.0) {
        return [NAN, NAN];
    }
    // UV = 1, T² − X² = 1, T = branch √(1 + X²)? UV = (T − X)(T + X) = T² − X² = 1, so T² = 1 + X².
    let t = branch * sqrt(1.0 + x * x);
    [t, x]
}

/// A point of a radial null ray in Kruskal: U or V held fixed, the other running.
/// `outgoing` holds U fixed (V grows to the future).
pub fn kruskal_null(fixed: f64, running: f64, outgoing: bool) -> [f64; 2] {
    if outgoing {
        [fixed, running]
    } else {
        [running, fixed]
    }
}

// ---------------------------------------------------------------------------------------------
// Radial worldlines in Schwarzschild
// ---------------------------------------------------------------------------------------------

/// Hovering observer at r > 2M: proper time τ = t √(1 − 2M/r) from t = 0.
pub fn hover_proper_time(m: f64, r: f64, t: f64) -> f64 {
    if !(m > 0.0 && r > 2.0 * m) {
        return NAN;
    }
    t * sqrt(1.0 - 2.0 * m / r)
}

/// Proper time of radial free fall from rest at `r0` down to `r`. The cycloid of [`Cycloid`]:
/// finite through r = 2M, and zero at the start. (`radial::proper_time` is the time from the
/// singularity; at the turning point its radicand can round below −1.)
pub fn infall_proper_time(m: f64, r0: f64, r: f64) -> f64 {
    if !(m > 0.0 && r0 > 2.0 * m && r > 0.0 && r <= r0) {
        return NAN;
    }
    Cycloid::new(m, r0).at(Cycloid::new(m, r0).angle(r)).tau
}

/// Surface of a collapsing dust star (Oppenheimer–Snyder): the second half of [`Cycloid`], from
/// rest at `r_max` (η = 0) to the singularity (η = π). Returns (τ, r, U, V). Idealised: the
/// interior is homogeneous dust; regions III and IV of the maximal extension are absent.
pub fn collapse_surface(m: f64, r_max: f64, eta: f64) -> [f64; 4] {
    if !(m > 0.0 && r_max > 2.0 * m && (0.0..=PI).contains(&eta)) {
        return [NAN, NAN, NAN, NAN];
    }
    let e = Cycloid::new(m, r_max).at(eta);
    [e.tau, e.r, e.u, e.v]
}

/// η at which the collapsing surface crosses r = 2M: tan(η/2) = √(r_max/2M − 1).
pub fn collapse_horizon_eta(m: f64, r_max: f64) -> f64 {
    if !(m > 0.0 && r_max > 2.0 * m) {
        return NAN;
    }
    2.0 * atan(sqrt(r_max / (2.0 * m) - 1.0))
}

// ---------------------------------------------------------------------------------------------
// Reissner–Nordström
// ---------------------------------------------------------------------------------------------

/// Charge regime of Reissner–Nordström.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Charge {
    /// |Q| < M: two horizons.
    Subextremal,
    /// |Q| = M: one horizon, r = M.
    Extremal,
    /// |Q| > M: no horizon, a naked singularity.
    SuperExtremal,
}

/// Which side of the horizons a radius sits on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RnRegion {
    Exterior,
    Between,
    Interior,
    Naked,
}

pub fn rn_charge(m: f64, q: f64) -> Charge {
    let d = fabs(q) - m;
    if d < 0.0 {
        Charge::Subextremal
    } else if d == 0.0 {
        Charge::Extremal
    } else {
        Charge::SuperExtremal
    }
}

pub fn rn_region(m: f64, q: f64, r: f64) -> Option<RnRegion> {
    if !(m > 0.0 && r > 0.0) {
        return None;
    }
    match rn_charge(m, q) {
        Charge::SuperExtremal => Some(RnRegion::Naked),
        Charge::Extremal => {
            if r > m {
                Some(RnRegion::Exterior)
            } else {
                Some(RnRegion::Interior)
            }
        }
        Charge::Subextremal => {
            let (rp, rm) = ReissnerNordstrom::new(m, q).horizons();
            if r > rp {
                Some(RnRegion::Exterior)
            } else if r > rm {
                Some(RnRegion::Between)
            } else {
                Some(RnRegion::Interior)
            }
        }
    }
}

/// Reissner–Nordström tortoise, ∫ dr / A with A = 1 − 2M/r + Q²/r².
/// Subextremal: r* = r + [r₊²/(r₊−r₋)] ln|r−r₊| − [r₋²/(r₊−r₋)] ln|r−r₋|.
/// Extremal: r* = r + 2M ln|r − M| − M²/(r − M).
/// Super-extremal: r* = r + M ln(r² − 2Mr + Q²) + [(2M² − Q²)/δ] arctan((r − M)/δ), δ = √(Q² − M²).
pub fn tortoise_rn(m: f64, q: f64, r: f64) -> f64 {
    if !(m > 0.0 && r > 0.0) {
        return NAN;
    }
    match rn_charge(m, q) {
        Charge::Subextremal => {
            let (rp, rm) = ReissnerNordstrom::new(m, q).horizons();
            if r == rp {
                return f64::NEG_INFINITY;
            }
            if r == rm {
                return f64::INFINITY;
            }
            let d = rp - rm;
            r + (rp * rp / d) * log(fabs(r - rp)) - (rm * rm / d) * log(fabs(r - rm))
        }
        Charge::Extremal => {
            if r == m {
                return f64::NEG_INFINITY;
            }
            r + 2.0 * m * log(fabs(r - m)) - m * m / (r - m)
        }
        Charge::SuperExtremal => {
            let delta = sqrt(q * q - m * m);
            let disc = (r - m) * (r - m) + delta * delta;
            r + m * log(disc) + ((2.0 * m * m - q * q) / delta) * atan((r - m) / delta)
        }
    }
}

/// Compactified double-null coordinates of one RN (or Schwarzschild) patch: u = t − r*, v = t + r*.
/// Where A > 0, t is timelike and increasing t increases T′. Where A < 0, r is timelike.
/// `white_hole` chooses the radial future where r is timelike: false means decreasing r, true means
/// increasing r. Where t is timelike the flag does nothing: increasing t stays the future. t is not
/// reversed, because that would send the future downward and mirror the patch.
pub fn rn_penrose_patch(m: f64, q: f64, t: f64, r: f64, white_hole: bool) -> [f64; 2] {
    let rs = tortoise_rn(m, q, r);
    if !rs.is_finite() || !t.is_finite() {
        return [NAN, NAN];
    }
    let a = ReissnerNordstrom::new(m, q).a(r);
    orient_patch(compactify_null(t - rs, t + rs), a, !white_hole)
}

/// Turn a compactified patch so that the future points to increasing T′.
/// `future_decreasing_r` is the black-hole interior; otherwise, in a T-region, future is increasing r.
fn orient_patch(p: [f64; 2], a: f64, future_decreasing_r: bool) -> [f64; 2] {
    if a > 0.0 {
        p
    } else if a < 0.0 {
        if future_decreasing_r {
            [p[1], -p[0]]
        } else {
            [-p[1], p[0]]
        }
    } else {
        [NAN, NAN]
    }
}

/// Surface gravity κ = ½ A′(r_h) at a RN horizon. Positive at r₊, negative at r₋.
pub fn rn_surface_gravity(m: f64, q: f64, r_h: f64) -> f64 {
    crate::radial::surface_gravity(&ReissnerNordstrom::new(m, q), r_h)
}

/// Outer-horizon Kruskal-like coordinates of subextremal RN, covering r > r₋:
/// with κ = κ₊, U = ∓ e^{−κ u}, V = e^{κ v} in the exterior, and the usual sign flips in the
/// neighbouring blocks. `block` is 0 for the exterior r > r₊ of this copy. NaN at extremality.
pub fn rn_kruskal_outer(m: f64, q: f64, t: f64, r: f64, block: i32) -> [f64; 2] {
    if rn_charge(m, q) != Charge::Subextremal {
        return [NAN, NAN];
    }
    let (rp, rm) = ReissnerNordstrom::new(m, q).horizons();
    if !(r > rm) {
        return [NAN, NAN];
    }
    let kappa = rn_surface_gravity(m, q, rp);
    let rs = tortoise_rn(m, q, r);
    if !rs.is_finite() {
        return [NAN, NAN];
    }
    let u = t - rs;
    let v = t + rs;
    // Block 0 is this exterior and the region between the horizons: U changes sign at r₊, V does not.
    // Block 1 is the other exterior, where the Killing time runs the other way, so U and V swap
    // the null coordinates. Outside, U and V have opposite signs; between the horizons, the same sign.
    match (r > rp, block.rem_euclid(2)) {
        (true, 0) => [-exp(-kappa * u), exp(kappa * v)],
        (false, 0) => [exp(-kappa * u), exp(kappa * v)],
        (true, 1) => [exp(kappa * v), -exp(-kappa * u)],
        (false, 1) => [-exp(kappa * v), -exp(-kappa * u)],
        _ => [NAN, NAN],
    }
}

// ---------------------------------------------------------------------------------------------
// Kerr / Kerr–Newman, symmetry axis
// ---------------------------------------------------------------------------------------------

/// Horizons of Kerr–Newman. Same as [`KerrNewman::horizons`].
pub fn kn_horizons(m: f64, a: f64, q: f64) -> (f64, f64) {
    KerrNewman::new(m, a, q).horizons()
}

/// Tortoise on the axis of Kerr–Newman: dr*/dr = (r² + a²)/Δ, Δ = r² − 2Mr + a² + Q².
/// With r± the roots of Δ, r* = r + [(2M r₊ − Q²)/(r₊ − r₋)] ln|r − r₊| − [(2M r₋ − Q²)/(r₊ − r₋)] ln|r − r₋|.
/// At a = 0 this is the Reissner–Nordström tortoise. r may be negative: on the axis the metric is
/// regular at r = 0, and the ring singularity is at r = 0, θ = π/2, off this slice.
pub fn tortoise_kn_axis(m: f64, a: f64, q: f64, r: f64) -> f64 {
    if !(m > 0.0) || !r.is_finite() || (r == 0.0 && a == 0.0) {
        return NAN;
    }
    let disc = m * m - a * a - q * q;
    if disc > 0.0 {
        let (rp, rm) = KerrNewman::new(m, a, q).horizons();
        if r == rp {
            return f64::NEG_INFINITY;
        }
        if r == rm {
            return f64::INFINITY;
        }
        let d = rp - rm;
        let cp = (2.0 * m * rp - q * q) / d;
        let cm = (2.0 * m * rm - q * q) / d;
        r + cp * log(fabs(r - rp)) - cm * log(fabs(r - rm))
    } else if disc == 0.0 {
        if r == m {
            return f64::NEG_INFINITY;
        }
        // Δ = (r − M)², (2Mr − Q²)/Δ = 2M/(r − M) + (2M² − Q²)/(r − M)²
        r + 2.0 * m * log(fabs(r - m)) - (2.0 * m * m - q * q) / (r - m)
    } else {
        let delta = sqrt(-disc);
        let dlt = (r - m) * (r - m) + delta * delta;
        r + m * log(dlt) + ((2.0 * m * m - q * q) / delta) * atan((r - m) / delta)
    }
}

/// Compactified axis patch of Kerr–Newman. Same orientation rule as [`rn_penrose_patch`].
pub fn kn_axis_penrose(m: f64, a: f64, q: f64, t: f64, r: f64, white_hole: bool) -> [f64; 2] {
    let rs = tortoise_kn_axis(m, a, q, r);
    if !rs.is_finite() || !t.is_finite() || (r == 0.0 && a == 0.0) {
        return [NAN, NAN];
    }
    let delta = KerrNewman::new(m, a, q).delta(r);
    orient_patch(compactify_null(t - rs, t + rs), delta, !white_hole)
}

/// Outer ergosurface on the axis: it meets the outer horizon, r₊ = M + √(M² − a² − Q²).
pub fn kn_ergo_axis(m: f64, a: f64, q: f64) -> f64 {
    KerrNewman::new(m, a, q).ergosurface(0.0)
}

// ---------------------------------------------------------------------------------------------
// Kottler (Schwarzschild–de Sitter / anti-de Sitter)
// ---------------------------------------------------------------------------------------------

/// Character of null infinity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Scri {
    /// Λ > 0: ℐ is spacelike.
    Spacelike,
    /// Λ = 0: ℐ is null.
    Null,
    /// Λ < 0: ℐ is timelike.
    Timelike,
}

pub fn kottler_scri(lambda: f64) -> Scri {
    if lambda > 0.0 {
        Scri::Spacelike
    } else if lambda < 0.0 {
        Scri::Timelike
    } else {
        Scri::Null
    }
}

/// Positive horizons of Kottler: (event, cosmological). A missing horizon is NaN.
/// Λ = 0: (2M, NaN). Λ < 0: one horizon. 0 < 9ΛM² < 1: both, as [`Kottler::horizons`].
/// 9ΛM² = 1: the Nariai limit, both at 1/√Λ. 9ΛM² > 1: none.
pub fn kottler_horizons(m: f64, lambda: f64) -> (f64, f64) {
    if !(m > 0.0) {
        return (NAN, NAN);
    }
    if lambda == 0.0 {
        return (2.0 * m, NAN);
    }
    if lambda < 0.0 {
        return (kottler_ads_horizon(m, lambda), NAN);
    }
    let nariai = 9.0 * lambda * m * m;
    if nariai > 1.0 {
        return (NAN, NAN);
    }
    if nariai == 1.0 {
        let r = 1.0 / sqrt(lambda);
        return (r, r);
    }
    Kottler::new(m, lambda).horizons()
}

fn kottler_ads_horizon(m: f64, lambda: f64) -> f64 {
    // A = 0: (|Λ|/3) r³ + r − 2M = 0. The slope is positive, and f(2M) = (|Λ|/3)(2M)³ ≥ 0,
    // so the one positive root lies in (0, 2M]. Bisection does not overflow for tiny |Λ|
    // and still resolves a root many orders below 2M.
    let l = -lambda;
    let f = |r: f64| (l / 3.0) * r * r * r + r - 2.0 * m;
    let (mut lo, mut hi) = (0.0, 2.0 * m);
    // Bisect to adjacent floats. A fixed 200 steps leaves an absolute width near M·2⁻²⁰⁰,
    // which misses a horizon many orders below 2M.
    for _ in 0..2100 {
        let mid = 0.5 * (lo + hi);
        if !(mid > lo && mid < hi) {
            break;
        }
        if f(mid) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    // The bracket has collapsed: take the end with the smaller residual.
    let r = if fabs(f(lo)) <= fabs(f(hi)) { lo } else { hi };
    if r > 0.0 && r <= 2.0 * m {
        r
    } else {
        NAN
    }
}

/// The three roots of Λ r³ − 3r + 6M = 0 for 0 < 9ΛM² ≤ 1: cosmological, event, and the negative
/// root −(r_c + r_b). For Λ ≤ 0 only the event horizon is real and positive; the other two are NaN.
pub fn kottler_roots(m: f64, lambda: f64) -> [f64; 3] {
    let (rb, rc) = kottler_horizons(m, lambda);
    if lambda > 0.0 && rb.is_finite() && rc.is_finite() {
        [rc, rb, -(rc + rb)]
    } else {
        [NAN, rb, NAN]
    }
}

/// Kottler tortoise. For Λ > 0 and two horizons, partial fractions on the three roots.
/// For Λ = 0, Schwarzschild. For Λ < 0, one real root and a quadratic factor.
pub fn tortoise_kottler(m: f64, lambda: f64, r: f64) -> f64 {
    if !(m > 0.0 && r > 0.0) {
        return NAN;
    }
    if lambda == 0.0 {
        return tortoise_schwarzschild(m, r);
    }
    if lambda < 0.0 {
        return tortoise_kottler_ads(m, lambda, r);
    }
    let [rc, rb, rn] = kottler_roots(m, lambda);
    if !(rb.is_finite() && rc.is_finite()) {
        return NAN;
    }
    if rc == rb {
        if r == rb {
            // Nariai: the double horizon is a pole, +∞ on one side and −∞ on the other.
            return NAN;
        }
        // Nariai: horizons coincide at 3M, and the third root is −6M.
        // r* = −2M ln|r − 3M| + 9M²/(r − 3M) + 2M ln|r + 6M|
        return -2.0 * m * log(fabs(r - rb)) + 9.0 * m * m / (r - rb) + 2.0 * m * log(fabs(r - rn));
    }
    if r == rb {
        return f64::NEG_INFINITY;
    }
    if r == rc {
        // The cosmological horizon is approached with r* → +∞ from the static side.
        return f64::INFINITY;
    }
    // A = −(Λ/(3r)) (r − rc)(r − rb)(r − rn)
    // 1/A = −(3r/Λ) / [(r − rc)(r − rb)(r − rn)]
    // r / [(r−rc)(r−rb)(r−rn)] = Σ c_i / (r − r_i), c_i = r_i / Π_{j≠i} (r_i − r_j)
    // cc + cb + cn = 0. The two large roots give logs that cancel only if their difference is
    // formed as log1p, not as a ratio that rounds to 1 when Λ is tiny.
    let c = |ri: f64, rj: f64, rk: f64| ri / ((ri - rj) * (ri - rk));
    let (cb, cn) = (c(rb, rc, rn), c(rn, rc, rb));
    let dlog = if r < rc {
        libm::log1p((2.0 * r + rb) / (rc - r))
    } else {
        libm::log1p((rc - rn) / (r - rc))
    };
    let integ = cb * log(fabs(r - rb)) + cn * dlog - cb * log(fabs(r - rc));
    -(3.0 / lambda) * integ
}

fn tortoise_kottler_ads(m: f64, lambda: f64, r: f64) -> f64 {
    let rh = kottler_ads_horizon(m, lambda);
    if r == rh {
        return f64::NEG_INFINITY;
    }
    // Work with |Λ| itself. Forming 3/|Λ|, rh² or |Λ| rh² overflows or underflows while the
    // tortoise stays finite, and a horizon that has rounded to 2M is not a Schwarzschild
    // horizon at large r, where |Λ|r²/3 need not be small.
    let l = -lambda;
    let p = ads_lambda_rh2(m, rh, l);
    // Coefficient of ln|r − rh| after multiplying by 3/|Λ|.
    let aa = if p.is_finite() {
        rh / (1.0 + p)
    } else {
        (1.0 / l) / rh
    };
    // M/(3M − rh) = (|Λ| rh² + 3) / (3(|Λ| rh² + 1)). 3M overflows for large M.
    let cc = if !p.is_finite() {
        1.0 / 3.0
    } else if (3.0 * (p + 1.0)).is_finite() {
        (p + 3.0) / (3.0 * (p + 1.0))
    } else {
        ((p + 3.0) / (p + 1.0)) / 3.0
    };
    // ω = (√3/2) √(rh² + 4/|Λ|), without forming |Λ| rh².
    let omega = 0.5 * sqrt(3.0) * hypot(rh, 2.0 / sqrt(l));
    let log_q = log_ads_quadratic(r, rh, l);
    let logs = aa * log(fabs(r - rh)) - 0.5 * aa * log_q;
    let three_cc = 3.0 / l * cc;
    let at_coef = if three_cc.is_finite() {
        (three_cc + 0.5 * aa * rh) / omega
    } else {
        3.0 * cc / (l * omega) + 0.5 * aa * rh / omega
    };
    logs + at_coef * atan((r + 0.5 * rh) / omega)
}

/// |Λ| rh², from the product when it is finite and from the horizon equation otherwise.
fn ads_lambda_rh2(m: f64, rh: f64, l: f64) -> f64 {
    let p = l * rh * rh;
    if p.is_finite() {
        p
    } else {
        3.0 * (2.0 * m - rh) / rh
    }
}

/// ln(r² + rh r + rh² + 3/|Λ|), including when a square or 3/|Λ| overflows.
fn log_ads_quadratic(r: f64, rh: f64, l: f64) -> f64 {
    let mut parts = [f64::NEG_INFINITY; 4];
    let mut n = 0;
    if r > 0.0 {
        parts[n] = 2.0 * log(r);
        n += 1;
        if rh > 0.0 {
            parts[n] = log(r) + log(rh);
            n += 1;
        }
    }
    if rh > 0.0 {
        parts[n] = 2.0 * log(rh);
        n += 1;
    }
    parts[n] = log(3.0) - log(l);
    n += 1;
    let mut top = parts[0];
    for p in parts.iter().take(n) {
        if *p > top {
            top = *p;
        }
    }
    let mut sum = 0.0;
    for p in parts.iter().take(n) {
        sum += libm::exp(p - top);
    }
    top + log(sum)
}

/// Compactified Kottler patch. Between the horizons t is timelike. Inside the event horizon,
/// decreasing r is the future. Outside a cosmological horizon, increasing r is the future.
pub fn kottler_penrose(m: f64, lambda: f64, t: f64, r: f64) -> [f64; 2] {
    let rs = tortoise_kottler(m, lambda, r);
    if !rs.is_finite() || !t.is_finite() {
        return [NAN, NAN];
    }
    let a = Kottler::new(m, lambda).a(r);
    let rc = kottler_horizons(m, lambda).1;
    let cosmological = rc.is_finite() && r > rc;
    orient_patch(compactify_null(t - rs, t + rs), a, !cosmological)
}

// ---------------------------------------------------------------------------------------------
// Ellis wormhole (speculative)
// ---------------------------------------------------------------------------------------------

/// Ellis: A = 1, so r* = l, the proper radial distance. Compactify (t, l) as Minkowski, with l
/// running over the whole line: two asymptotic regions joined at the throat l = 0.
pub fn ellis_penrose(t: f64, l: f64) -> [f64; 2] {
    if !t.is_finite() || !l.is_finite() {
        return [NAN, NAN];
    }
    compactify_null(t - l, t + l)
}

/// Inverse of [`ellis_penrose`].
pub fn ellis_from_penrose(tp: f64, rp: f64) -> [f64; 2] {
    let [u, v] = expand_null(tp, rp);
    [0.5 * (v + u), 0.5 * (v - u)]
}

// ---------------------------------------------------------------------------------------------
// Light-cone slopes in a compactified chart
// ---------------------------------------------------------------------------------------------

/// Radial light in any of these compactified charts has dT′/dR′ = ±1.
pub fn null_slope(outgoing: bool) -> f64 {
    if outgoing {
        1.0
    } else {
        -1.0
    }
}

/// Slope of a hovering worldline in Schwarzschild (t, r): dt/dr = ∞, so in (t, r) it is vertical.
/// In Kruskal (T, X) at static time t and radius r in region I: dT/dX from the Killing flow.
pub fn hover_slope_kruskal(m: f64, t: f64, r: f64) -> f64 {
    let [u, v] = Kruskal::new(m).from_static(t, r);
    // ξ ∝ (V, −U) in (U, V)? ∂_t = (V ∂_V − U ∂_U)/4M, so dU/dt = −U/4M, dV/dt = V/4M.
    // dT/dt = ½(dV + dU)/dt, dX/dt = ½(dV − dU)/dt.
    let du = -u / (4.0 * m);
    let dv = v / (4.0 * m);
    let dt_ = 0.5 * (dv + du);
    let dx = 0.5 * (dv - du);
    dt_ / dx
}

/// de Sitter static patch of Kottler with M = 0: horizons at r = √(3/Λ). Compactify with the
/// tortoise of pure de Sitter, r* = (1/(2H)) ln|(1 + H r)/(1 − H r)|, H = √(Λ/3).
pub fn desitter_tortoise(lambda: f64, r: f64) -> f64 {
    if !(lambda > 0.0 && r >= 0.0) {
        return NAN;
    }
    let h = sqrt(lambda / 3.0);
    if fabs(h * r - 1.0) == 0.0 {
        return f64::INFINITY;
    }
    (0.5 / h) * log(fabs((1.0 + h * r) / (1.0 - h * r)))
}

pub fn desitter_penrose(lambda: f64, t: f64, r: f64) -> [f64; 2] {
    let rs = desitter_tortoise(lambda, r);
    if !rs.is_finite() || !t.is_finite() || !(lambda > 0.0) {
        return [NAN, NAN];
    }
    let h2 = lambda / 3.0;
    let a = 1.0 - h2 * r * r;
    // Outside the horizon, increasing r is the future.
    orient_patch(compactify_null(t - rs, t + rs), a, false)
}

/// Check that a displacement (dt, dr) of Schwarzschild has the same ds² in Kruskal, for a radial
/// step. Used by the tests: returns (ds²_static, ds²_Kruskal).
pub fn schwarzschild_line_element_pair(m: f64, t: f64, r: f64, dt: f64, dr: f64) -> [f64; 2] {
    if !(r > 2.0 * m) {
        return [NAN, NAN];
    }
    let a = 1.0 - 2.0 * m / r;
    let ds_static = -a * dt * dt + dr * dr / a;
    let [u0, v0] = schwarzschild_to_uv(m, t, r, Region::Exterior);
    let [u1, v1] = schwarzschild_to_uv(m, t + dt, r + dr, Region::Exterior);
    let k = Kruskal::new(m);
    let mid = [0.5 * (u0 + u1), 0.5 * (v0 + v1), HALF_PI, 0.0];
    let f = k.conformal_factor(&mid);
    let du = u1 - u0;
    let dv = v1 - v0;
    let ds_k = -f * du * dv;
    [ds_static, ds_k]
}

/// Place a repeating RN block: block index `n` (…, −1, 0, 1, …) stacks copies of the compactified
/// patch along T′. Even n: an exterior-type block; the caller still passes (t, r) of that copy.
pub fn rn_stacked_penrose(m: f64, q: f64, t: f64, r: f64, n: i32, white_hole: bool) -> [f64; 2] {
    let [tp, rp] = rn_penrose_patch(m, q, t, r, white_hole);
    if !tp.is_finite() {
        return [NAN, NAN];
    }
    // Stack along the diagram time after orientation, so a T-region block stacks the same way.
    [tp + (n as f64) * PI, rp]
}

/// Schwarzschild radius from Kruskal, exposed for the diagram: 2M (1 + W(−UV/e)).
pub fn radius_from_uv(m: f64, u: f64, v: f64) -> f64 {
    2.0 * m * areal_ratio(-(u * v))
}

/// Constant-r curve in Kruskal: UV = −(r/2M − 1) e^{r/2M} = const, a hyperbola T² − X² = UV wait
/// −UV = X² − T². Returns (T, X) at parameter s = T, for |s| large enough that X is real in the
/// chosen region. `right` selects X > 0 (region I / II / IV depending on r and T).
pub fn kruskal_const_r(m: f64, r: f64, t_kruskal: f64, right: bool) -> [f64; 2] {
    if !(m > 0.0 && r > 0.0) {
        return [NAN, NAN];
    }
    let p = (r / (2.0 * m) - 1.0) * exp(r / (2.0 * m)); // −UV = p, X² − T² = p
    let x2 = t_kruskal * t_kruskal + p;
    if !(x2 >= 0.0) {
        return [NAN, NAN];
    }
    let x = sqrt(x2);
    [t_kruskal, if right { x } else { -x }]
}

/// Constant-t curve in region I: X = T / tanh(t/4M) wait. V/U = −e^{t/2M}, and T, X from that.
/// Parametrised by Kruskal T. For t = 0, X > |T| wait: t = 0 is X > 0, T free? At t = 0,
/// V = −U, so T = 0 and X = V. Constant t = 0 is the X-axis.
pub fn kruskal_const_t_region_i(m: f64, t: f64, x: f64) -> [f64; 2] {
    // In region I, T/X = tanh(t / 4M), and X > |T|.
    if !(x > 0.0) {
        return [NAN, NAN];
    }
    let th = tanh(t / (4.0 * m));
    let tt = th * x;
    if !(x > fabs(tt)) {
        return [NAN, NAN];
    }
    [tt, x]
}
