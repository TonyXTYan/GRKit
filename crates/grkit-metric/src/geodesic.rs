//! Geodesics by Hamilton's equations ([`crate::metric::geodesic_rhs`]) with
//! the Dormand–Prince integrator, plus the light-deflection set-up used to
//! check each spacetime against its closed forms.
//!
//! What is exact and what is not: E = −p_t and L = p_φ are conserved to the
//! last bit in a stationary, axisymmetric chart, because ∂_t g and ∂_φ g are
//! exactly zero in dual arithmetic. The null or mass-shell constraint
//! g^μν p_μ p_ν and Carter's constant are conserved only to the integrator's
//! tolerance; [`Trace`] reports their worst drift.
//!
//! [`trace`] runs in `f64`; [`trace_high_order`] does too, with a pair of
//! order 8 for long orbits at small tolerances; [`trace_wide`] runs the same equations in any
//! [`Approximate`] scalar by extrapolation. None is certified.
//! For a bound Kerr orbit certified at any time, use the closed form in
//! `grkit-prec` (`kerr_cf`).

use crate::metric::{complete_momentum, geodesic_rhs, norm_covector, Metric};
use crate::ode::{self, Options, Stop};
use crate::real::Approximate;

/// A quantity of (x, p) that should stay constant, e.g. Carter's 𝒬.
pub type Invariant<'a, T = f64> = &'a dyn Fn(&[T; 4], &[T; 4]) -> T;

/// Result of following a geodesic.
#[derive(Clone, Copy, Debug)]
pub struct Trace<T = f64> {
    /// Final state [x⁰..x³, p₀..p₃].
    pub y: [T; 8],
    /// Final affine parameter.
    pub lambda: T,
    pub steps: usize,
    pub stop: Stop,
    /// max |g^μν p_μ p_ν − initial| along the path.
    pub norm_drift: f64,
    /// max |K − initial| for the extra conserved quantity K, if given.
    pub extra_drift: f64,
}

/// Follow the geodesic from `y0` until `lambda_end` or `stop` fires.
/// `extra` is an optional conserved quantity to monitor (e.g. Carter's).
pub fn trace<M: Metric>(
    m: &M,
    y0: [f64; 8],
    lambda_end: f64,
    opts: Options,
    stop: impl FnMut(&[f64; 8]) -> Option<u32>,
    extra: Option<Invariant>,
) -> Trace {
    follow(m, y0, lambda_end, opts, stop, extra, false)
}

/// [`trace`] by [`ode::integrate_high_order`]: for orbits of many periods
/// followed at `rtol` 1e-8 or below, in any metric. For a bound Kerr orbit
/// itself the closed form (`kerr_cf` in `grkit-prec`) needs no steps at all.
pub fn trace_high_order<M: Metric>(
    m: &M,
    y0: [f64; 8],
    lambda_end: f64,
    opts: Options,
    stop: impl FnMut(&[f64; 8]) -> Option<u32>,
    extra: Option<Invariant>,
) -> Trace {
    follow(m, y0, lambda_end, opts, stop, extra, true)
}

fn follow<M: Metric>(
    m: &M,
    y0: [f64; 8],
    lambda_end: f64,
    opts: Options,
    stop: impl FnMut(&[f64; 8]) -> Option<u32>,
    extra: Option<Invariant>,
    high_order: bool,
) -> Trace {
    let split = |y: &[f64; 8]| ([y[0], y[1], y[2], y[3]], [y[4], y[5], y[6], y[7]]);
    let (x0, p0) = split(&y0);
    let n0 = norm_covector(m, &x0, &p0);
    let k0 = extra.map(|f| f(&x0, &p0)).unwrap_or(0.0);
    let mut nd = 0.0f64;
    let mut kd = 0.0f64;
    let rhs = |y: &[f64; 8]| geodesic_rhs(m, y);
    let observe = |_: f64, y: &[f64; 8]| {
        let (x, p) = split(y);
        nd = nd.max((norm_covector(m, &x, &p) - n0).abs());
        if let Some(f) = extra {
            kd = kd.max((f(&x, &p) - k0).abs());
        }
    };
    let out = if high_order {
        ode::integrate_high_order(rhs, y0, lambda_end, opts, stop, observe)
    } else {
        ode::integrate(rhs, y0, lambda_end, opts, stop, observe)
    };
    Trace {
        y: out.y,
        lambda: out.lambda,
        steps: out.steps,
        stop: out.stop,
        norm_drift: nd,
        extra_drift: kd,
    }
}

/// [`trace`] in any [`Approximate`] scalar, by [`ode::extrapolate`]: set
/// `opts.rtol` and `opts.atol` 10 to 15 digits above the type's precision,
/// and `lambda_end` finite. The drifts are measured in `T` and rounded to
/// `f64` last, so they resolve well below 1e-16.
///
/// Not certified. The drifts test only what is conserved, and so miss an
/// error along the orbit; to see the error itself, run again with a
/// smaller `rtol` (truncation) and a wider type (rounding).
pub fn trace_wide<M: Metric, T: Approximate>(
    m: &M,
    y0: [T; 8],
    lambda_end: T,
    opts: Options,
    stop: impl FnMut(&[T; 8]) -> Option<u32>,
    extra: Option<Invariant<T>>,
) -> Trace<T> {
    let split = |y: &[T; 8]| ([y[0], y[1], y[2], y[3]], [y[4], y[5], y[6], y[7]]);
    let invariants = |y: &[T; 8]| {
        let (x, p) = split(y);
        let k = extra.map(|f| f(&x, &p)).unwrap_or(T::cst(0.0));
        (norm_covector(m, &x, &p), k)
    };
    let (n0, k0) = invariants(&y0);
    let (mut nd, mut kd) = (0.0f64, 0.0f64);
    let out = ode::extrapolate(
        |y| geodesic_rhs(m, y),
        y0,
        lambda_end,
        opts,
        stop,
        |_, y| {
            let (n, k) = invariants(y);
            nd = nd.max((n - n0).val().abs());
            kd = kd.max((k - k0).val().abs());
        },
    );
    Trace {
        y: out.y,
        lambda: out.lambda,
        steps: out.steps,
        stop: out.stop,
        norm_drift: nd,
        extra_drift: kd,
    }
}

/// Outcome of an equatorial scattering ray.
#[derive(Clone, Copy, Debug)]
pub struct Deflection {
    /// Deflection angle α = Δφ − π (flat-space part removed at the finite
    /// start and end radii), positive towards the lens. NaN if captured.
    pub alpha: f64,
    pub captured: bool,
    pub trace: Trace,
}

/// Send light with impact parameter `b` = L/E (sign: + co-rotating) in the
/// equatorial plane of a metric in (t, r, θ, φ) coordinates, from radius
/// `r_far` inwards, until it leaves beyond `r_far` again or falls below
/// `r_capture`.
///
/// The ray starts and ends at finite radius. A straight line between radii
/// r₁ and r₂ sweeps π − arcsin(b/r₁) − arcsin(b/r₂), so
/// α = |Δφ| − π + arcsin(|b|/r₁) + arcsin(|b|/r₂). What remains is the
/// bending beyond r_far, O(M|b|/r_far²) [inferred from the weak-field
/// integrand; checked in the tests by varying r_far].
pub fn equatorial_deflection<M: Metric>(
    m: &M,
    b: f64,
    r_far: f64,
    r_capture: f64,
    opts: Options,
) -> Deflection {
    let x = [0.0, r_far, core::f64::consts::FRAC_PI_2, 0.0];
    let p = complete_momentum(m, &x, &[-1.0, 0.0, 0.0, b], 1, 0.0, -1.0);
    let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
    let tr = trace(
        m,
        y0,
        f64::INFINITY,
        opts,
        |y| {
            if y[1] < r_capture {
                Some(1)
            } else if y[1] > r_far && y[5] > 0.0 {
                Some(2)
            } else {
                None
            }
        },
        None,
    );
    let captured = tr.stop == Stop::Event(1);
    let bb = b.abs();
    let alpha = if tr.stop == Stop::Event(2) {
        tr.y[3].abs() - core::f64::consts::PI + libm::asin(bb / r_far) + libm::asin(bb / tr.y[1])
    } else {
        f64::NAN
    };
    Deflection {
        alpha,
        captured,
        trace: tr,
    }
}
