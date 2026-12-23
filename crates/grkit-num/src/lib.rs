//! # grkit-num
//!
//! The numerical pieces GRKit's geodesics are built from, kept apart so each can be tested on its own:
//!
//! * [`carlson_rf`]: Carlson's symmetric elliptic integral of the first kind, `R_F(x, y, z)`. Every incomplete
//!   elliptic integral of the first kind is one `R_F` (DLMF 19.29), which is how the Schwarzschild orbit
//!   equation is solved in closed form.
//! * [`legendre_k`], [`legendre_f`]: Legendre's complete and incomplete integrals of the first kind, through
//!   `R_F`, for checking against formulas written in Legendre form (Darwin 1959).
//! * [`integrate`]: adaptive Gauss-Kronrod (7-15) quadrature on a closed interval, for the integrals that have
//!   no closed form here (coordinate time along a ray).
//! * [`root`]: a root on a bracket without derivatives (Chandrupatla), and [`bisect`], the same by plain bisection.
//!
//! ## Numerical contract
//!
//! `no_std`, no allocation, no `unsafe`. IEEE 754 binary64 arithmetic and pure-Rust `libm` only, so a result
//! does not depend on the platform's maths library. Everything is deterministic: the quadrature always
//! subdivides in the same order, and a root search always takes the same steps.

#![no_std]
#![forbid(unsafe_code)]
// `!(x >= a)` is deliberate throughout: it rejects NaN as well as out-of-range values.
#![allow(clippy::neg_cmp_op_on_partial_ord)]
#![warn(missing_docs)]

use libm::{fabs, sqrt};

/// Carlson's symmetric elliptic integral of the first kind,
/// `R_F(x, y, z) = ½ ∫₀^∞ dt / √((t + x)(t + y)(t + z))`.
///
/// * `x`, `y`, `z`: `≥ 0`, at most one of them zero.
///
/// Duplication (Carlson 1995, Algorithm 1): each step replaces `(x, y, z)` by `((x + λ)/4, ...)` with
/// `λ = √x√y + √y√z + √z√x`, which leaves `R_F` unchanged and pulls the three arguments together by a factor
/// of four; once they agree to about `(3 ε)^{1/6}` the fifth-order Taylor series about their mean is exact to
/// rounding. Homogeneous of degree `−½`: `R_F(λx, λy, λz) = λ^{−½} R_F(x, y, z)`.
///
/// Domain: NaN for a negative or NaN argument, or more than one zero; `+∞` if two arguments are zero is not
/// returned (that is outside the domain). Accuracy: within a few ULP (checked against mpmath in
/// `oracle/oracle_check.py` and in this crate's tests).
///
/// Reference: B. C. Carlson, *Numer. Algorithms* 10 (1995) 13; DLMF §19.36(i).
pub fn carlson_rf(x: f64, y: f64, z: f64) -> f64 {
    if !(x >= 0.0 && y >= 0.0 && z >= 0.0) {
        return f64::NAN;
    }
    let zeros = (x == 0.0) as u8 + (y == 0.0) as u8 + (z == 0.0) as u8;
    if zeros > 1 || x.is_infinite() || y.is_infinite() || z.is_infinite() {
        return f64::NAN;
    }
    let (x0, y0) = (x, y);
    let (mut x, mut y, mut z) = (x, y, z);
    let a0 = (x + y + z) / 3.0;
    // Q = (3r)^{-1/6} max|A0 - x_i| with r = 2^-53: the series below is then exact to rounding.
    let q = 380.0 * fmax3(fabs(a0 - x), fabs(a0 - y), fabs(a0 - z));
    let mut a = a0;
    let mut scale = 1.0;
    for _ in 0..60 {
        if q * scale < fabs(a) {
            break;
        }
        let (sx, sy, sz) = (sqrt(x), sqrt(y), sqrt(z));
        let lam = sx * sy + sy * sz + sz * sx;
        x = 0.25 * (x + lam);
        y = 0.25 * (y + lam);
        z = 0.25 * (z + lam);
        a = 0.25 * (a + lam);
        scale *= 0.25;
    }
    // Carlson's X = (A0 - x0)/(4^n A_n), from the original arguments
    let xx = (a0 - x0) * scale / a;
    let yy = (a0 - y0) * scale / a;
    let zz = -(xx + yy);
    let e2 = xx * yy - zz * zz;
    let e3 = xx * yy * zz;
    (1.0 - e2 / 10.0 + e3 / 14.0 + e2 * e2 / 24.0 - 3.0 * e2 * e3 / 44.0) / sqrt(a)
}

fn fmax3(a: f64, b: f64, c: f64) -> f64 {
    let m = if a > b { a } else { b };
    if m > c {
        m
    } else {
        c
    }
}

/// Legendre's complete elliptic integral of the first kind with parameter `m = k²`:
/// `K(m) = ∫₀^{π/2} dθ / √(1 − m sin²θ) = R_F(0, 1 − m, 1)` (DLMF 19.25.1). `m < 1`. Within a few ULP.
pub fn legendre_k(m: f64) -> f64 {
    carlson_rf(0.0, 1.0 - m, 1.0)
}

/// Legendre's incomplete elliptic integral of the first kind, `F(φ | m) = ∫₀^φ dθ / √(1 − m sin²θ)`, for
/// `0 ≤ φ ≤ π/2`: `sin φ R_F(cos²φ, 1 − m sin²φ, 1)` (DLMF 19.25.5). `m sin²φ ≤ 1`. Within a few ULP.
pub fn legendre_f(phi: f64, m: f64) -> f64 {
    let (s, c) = (libm::sin(phi), libm::cos(phi));
    s * carlson_rf(c * c, 1.0 - m * s * s, 1.0)
}

/// Gauss-Kronrod 7-15 nodes on [−1, 1] (the non-negative half; QUADPACK `qk15`).
const XGK: [f64; 8] = [
    0.991_455_371_120_812_6,
    0.949_107_912_342_758_5,
    0.864_864_423_359_769_1,
    0.741_531_185_599_394_5,
    0.586_087_235_467_691_1,
    0.405_845_151_377_397_2,
    0.207_784_955_007_898_48,
    0.0,
];
/// Kronrod weights for [`XGK`].
const WGK: [f64; 8] = [
    0.022_935_322_010_529_224,
    0.063_092_092_629_978_56,
    0.104_790_010_322_250_19,
    0.140_653_259_715_525_92,
    0.169_004_726_639_267_9,
    0.190_350_578_064_785_42,
    0.204_432_940_075_298_89,
    0.209_482_141_084_727_82,
];
/// Gauss weights for the odd-indexed nodes of [`XGK`] (and the centre).
const WG: [f64; 4] = [
    0.129_484_966_168_869_7,
    0.279_705_391_489_276_64,
    0.381_830_050_505_118_9,
    0.417_959_183_673_469_4,
];

fn gk15<F: FnMut(f64) -> f64>(f: &mut F, a: f64, b: f64) -> (f64, f64) {
    let c = 0.5 * (a + b);
    let h = 0.5 * (b - a);
    let fc = f(c);
    let mut rk = fc * WGK[7];
    let mut rg = fc * WG[3];
    for j in 0..7 {
        let dx = h * XGK[j];
        let s = f(c - dx) + f(c + dx);
        rk += WGK[j] * s;
        if j % 2 == 1 {
            rg += WG[j / 2] * s;
        }
    }
    (rk * h, fabs((rk - rg) * h))
}

/// Capacity of the adaptive quadrature's interval list.
const CAP: usize = 400;

/// `∫ₐᵇ f(x) dx` by adaptive Gauss-Kronrod 7-15 quadrature, and an error estimate.
///
/// The interval with the largest error estimate is halved until the summed estimate is below
/// `rel_tol · |result|` (and below `1e-300`), or 400 intervals are in use. The estimate is the usual
/// `|K15 − G7|`, which overstates the error of a smooth integrand by orders of magnitude; the tests check the
/// result against closed forms. `f` must be finite on `[a, b]` (an integrable singularity at an end should be
/// removed by a change of variable first). With `a > b` it is minus the integral from `b` to `a`. Returns
/// `(result, error_estimate)`; deterministic.
pub fn integrate<F: FnMut(f64) -> f64>(mut f: F, a: f64, b: f64, rel_tol: f64) -> (f64, f64) {
    if a == b {
        return (0.0, 0.0);
    }
    if a > b {
        let (v, e) = integrate(f, b, a, rel_tol);
        return (-v, e);
    }
    let mut lo = [0.0f64; CAP];
    let mut hi = [0.0f64; CAP];
    let mut val = [0.0f64; CAP];
    let mut err = [0.0f64; CAP];
    let (v, e) = gk15(&mut f, a, b);
    lo[0] = a;
    hi[0] = b;
    val[0] = v;
    err[0] = e;
    let mut n = 1;
    loop {
        let mut total = 0.0;
        let mut etotal = 0.0;
        let mut worst = 0;
        for i in 0..n {
            total += val[i];
            etotal += err[i];
            if err[i] > err[worst] {
                worst = i;
            }
        }
        if etotal <= rel_tol * fabs(total) || etotal < 1e-300 || n + 1 >= CAP || !etotal.is_finite()
        {
            return (total, etotal);
        }
        let (a0, b0) = (lo[worst], hi[worst]);
        let mid = 0.5 * (a0 + b0);
        if !(mid > a0 && mid < b0) {
            // the interval cannot be split further in binary64
            return (total, etotal);
        }
        let (v1, e1) = gk15(&mut f, a0, mid);
        let (v2, e2) = gk15(&mut f, mid, b0);
        hi[worst] = mid;
        val[worst] = v1;
        err[worst] = e1;
        lo[n] = mid;
        hi[n] = b0;
        val[n] = v2;
        err[n] = e2;
        n += 1;
    }
}

/// A root of `f` on `[lo, hi]` by bisection, given `f(lo) ≤ 0 ≤ f(hi)` (pass `increasing = false` for
/// `f(lo) ≥ 0 ≥ f(hi)`). Stops when the bracket can no longer be halved in binary64 or after 200 steps.
/// Returns the midpoint of the final bracket. Deterministic.
pub fn bisect<F: FnMut(f64) -> f64>(mut f: F, mut lo: f64, mut hi: f64, increasing: bool) -> f64 {
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if !(mid > lo && mid < hi) {
            break;
        }
        let v = f(mid);
        if (v <= 0.0) == increasing {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The root of `f` on `[lo, hi]`, where `f > 0` holds at one end only (either one), without derivatives.
///
/// Chandrupatla's method (1997, *Adv. Eng. Softw.* 28, 145): the next point comes from the inverse quadratic through
/// the last three when these are monotone enough for it to be trusted, and from the middle of the bracket otherwise.
/// Smooth functions take about ten evaluations where [`bisect`] takes fifty-five, and the bracket is never lost.
///
/// Stops when the bracket is within `4e-16` of the root, relative, or after 200 steps; returns the end where `|f|` is
/// smaller. A value that is not a number counts as not positive, so an end where `f` is undefined may stand for that
/// side. If `f > 0` holds at both ends or at neither, there is nothing to search: the end with the smaller `|f|`.
/// Deterministic.
pub fn root<F: FnMut(f64) -> f64>(mut f: F, lo: f64, hi: f64) -> f64 {
    // [a, b] is the bracket, a the newest point, c the one that left it last
    let (mut a, mut b) = (hi, lo);
    let (mut fa, mut fb) = (f(a), f(b));
    let nearer = |a: f64, fa: f64, b: f64, fb: f64| {
        if fa.abs() < fb.abs() || fb.is_nan() {
            a
        } else {
            b
        }
    };
    if (fa > 0.0) == (fb > 0.0) {
        return nearer(a, fa, b, fb);
    }
    let mut t = 0.5;
    for _ in 0..200 {
        let x = a + t * (b - a);
        let fx = f(x);
        let (c, fc);
        if (fx > 0.0) == (fa > 0.0) {
            (c, fc) = (a, fa);
        } else {
            (c, fc) = (b, fb);
            (b, fb) = (a, fa);
        }
        (a, fa) = (x, fx);
        let least = 4e-16 * nearer(a, fa, b, fb).abs() / (b - a).abs();
        // the negation also catches a bracket of no width
        if !(least <= 0.5) || fa == 0.0 {
            break;
        }
        let xi = (a - b) / (c - b);
        let phi = (fa - fb) / (fc - fb);
        // both false for a NaN
        t = if phi * phi < xi && (1.0 - phi) * (1.0 - phi) < 1.0 - xi {
            fa / (fb - fa) * fc / (fb - fc) + (c - a) / (b - a) * fa / (fc - fa) * fb / (fc - fb)
        } else {
            0.5
        };
        if t.is_nan() {
            t = 0.5;
        }
        t = t.max(least).min(1.0 - least);
    }
    nearer(a, fa, b, fb)
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::PI;

    #[test]
    fn roots_without_derivatives() {
        // (function, bracket, root): rising, falling, flat at the root, a pole beside it, undefined at one end
        type Case = (fn(f64) -> f64, f64, f64, f64);
        let cases: [Case; 6] = [
            (|x| x * x - 2.0, 0.0, 2.0, core::f64::consts::SQRT_2),
            (|x| 2.0 - x * x, 0.0, 2.0, core::f64::consts::SQRT_2),
            (|x| libm::exp(x) - 1e6, 0.0, 700.0, 13.815510557964274),
            (|x| 1.0 / x - 1e3, 1e-9, 1.0, 1e-3),
            (|x| sqrt(x - 1.0) - 0.1, 0.0, 3.0, 1.01),
            (|x| x - 1e-20, 0.0, 1.0, 1e-20),
        ];
        for (k, (f, lo, hi, want)) in cases.into_iter().enumerate() {
            let mut n = 0;
            let r = root(
                |x| {
                    n += 1;
                    f(x)
                },
                lo,
                hi,
            );
            assert!((r / want - 1.0).abs() < 3e-15, "case {k}: {r}");
            assert!(n <= 40, "case {k}: {n} evaluations");
        }
        // no change of sign: the nearer end
        assert_eq!(root(|x| x + 1.0, 0.0, 1.0), 0.0);
        assert_eq!(root(|x| x - 2.0, 0.0, 1.0), 1.0);
    }

    #[test]
    fn rf_special_values() {
        // R_F(x, y, y) = R_C(x, y); R_F(0, 1, 1) = π/2; R_F(1, 2, 2) = arccos(1/√2) = π/4 (DLMF 19.20.1, 19.2.19)
        assert!((carlson_rf(0.0, 1.0, 1.0) - PI / 2.0).abs() < 4e-16);
        assert!((carlson_rf(1.0, 2.0, 2.0) - PI / 4.0).abs() < 4e-16);
        assert!((carlson_rf(1.0, 1.0, 1.0) - 1.0).abs() < 2e-16);
        // DLMF 19.20.1: R_F(0, 1, 2) = Γ(1/4)²/(4√(2π)) = 1.3110287771460599052...
        assert!((carlson_rf(0.0, 1.0, 2.0) - 1.311_028_777_146_059_9).abs() < 4e-16);
        // homogeneity
        let (a, b) = (
            carlson_rf(0.3, 1.7, 4.2),
            carlson_rf(3.0, 17.0, 42.0) * libm::sqrt(10.0),
        );
        assert!((a - b).abs() < 4e-16 * a);
        assert!(carlson_rf(-1.0, 1.0, 1.0).is_nan());
        assert!(carlson_rf(0.0, 0.0, 1.0).is_nan());
    }

    #[test]
    fn legendre_against_known_values() {
        // K(1/2) = 1.8540746773013719184 (DLMF 19.20, Γ(1/4)²/(4√π))
        assert!((legendre_k(0.5) - 1.854_074_677_301_371_9).abs() < 4e-16);
        assert!((legendre_f(PI / 2.0, 0.5) - legendre_k(0.5)).abs() < 4e-16);
        assert!((legendre_f(0.7, 0.0) - 0.7).abs() < 2e-16);
    }

    #[test]
    fn quadrature_smooth_and_peaked() {
        let (v, _) = integrate(libm::sin, 0.0, PI, 1e-14);
        assert!((v - 2.0).abs() < 1e-15);
        // a narrow Cauchy peak: ∫_{-1}^{1} ε/(x² + ε²) dx = 2 atan(1/ε)
        let eps = 1e-6;
        let (v, _) = integrate(|x| eps / (x * x + eps * eps), -1.0, 1.0, 1e-13);
        let exact = 2.0 * libm::atan(1.0 / eps);
        assert!((v - exact).abs() < 1e-12 * exact, "{v} {exact}");
        // the other way round it is minus that, refined just as far
        let (back, e) = integrate(|x| eps / (x * x + eps * eps), 1.0, -1.0, 1e-13);
        assert!(back == -v && e >= 0.0, "{back} {v}");
    }

    #[test]
    fn bisection() {
        let r = bisect(|x| x * x - 2.0, 0.0, 2.0, true);
        assert!((r - core::f64::consts::SQRT_2).abs() < 3e-16);
        let r = bisect(|x| 2.0 - x * x, 0.0, 2.0, false);
        assert!((r - core::f64::consts::SQRT_2).abs() < 3e-16);
    }
}
