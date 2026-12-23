//! Three deterministic adaptive integrators. Pure arithmetic, so the same steps
//! are taken on every platform.
//!
//! - [`integrate`]: Dormand–Prince 5(4) in `f64` (Dormand & Prince 1980, the
//!   tableau used by MATLAB's ode45).
//! - [`integrate_high_order`]: DOP853 8(5,3) in `f64` (Hairer, Nørsett &
//!   Wanner II.10). For orbits of many periods at small tolerances: over 200
//!   periods it takes 3 to 6 times fewer evaluations than [`integrate`] for
//!   an error of 1e-6, and 5 to 8 for 1e-8. Light that passes once gains
//!   nothing at 1e-6 (`bench/numerics/PICKS.md`).
//! - [`extrapolate`]: Gragg–Bulirsch–Stoer in any [`Approximate`] scalar. At
//!   fixed order p the step shrinks as tol^(1/p), so 1e-50 at order 5 would
//!   need ~10^10 steps; extrapolation raises the order (up to 48) instead.
//!
//! None is certified: the truncation error is estimated, not bounded.
//!
//! Used for geodesics where no closed form is wired in yet. Every use is
//! checked in the tests against a closed form or an independent quadrature,
//! and against the conserved quantities of the spacetime.

use crate::dop853::{Row, A as A8, E3, E5, STAGES};
use crate::real::Approximate;

/// Step-control options.
#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Relative tolerance per component.
    pub rtol: f64,
    /// Absolute tolerance per component.
    pub atol: f64,
    /// First trial step.
    pub h0: f64,
    /// Largest step allowed.
    pub h_max: f64,
    /// Give up after this many accepted steps.
    pub max_steps: usize,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            rtol: 1e-12,
            atol: 1e-14,
            h0: 1e-3,
            h_max: f64::INFINITY,
            max_steps: 2_000_000,
        }
    }
}

/// Why integration ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    /// Reached the requested parameter.
    End,
    /// The stop predicate fired, with its code.
    Event(u32),
    /// Ran out of steps.
    MaxSteps,
    /// The step size underflowed or the state went non-finite.
    Failed,
}

/// Result of an integration.
#[derive(Clone, Copy, Debug)]
pub struct Outcome<const N: usize, T = f64> {
    pub lambda: T,
    pub y: [T; N],
    pub steps: usize,
    pub stop: Stop,
}

const C: [f64; 7] = [0.0, 1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0, 1.0];
const A: [[f64; 6]; 7] = [
    [0.0; 6],
    [1.0 / 5.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [3.0 / 40.0, 9.0 / 40.0, 0.0, 0.0, 0.0, 0.0],
    [44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0, 0.0, 0.0, 0.0],
    [
        19372.0 / 6561.0,
        -25360.0 / 2187.0,
        64448.0 / 6561.0,
        -212.0 / 729.0,
        0.0,
        0.0,
    ],
    [
        9017.0 / 3168.0,
        -355.0 / 33.0,
        46732.0 / 5247.0,
        49.0 / 176.0,
        -5103.0 / 18656.0,
        0.0,
    ],
    [
        35.0 / 384.0,
        0.0,
        500.0 / 1113.0,
        125.0 / 192.0,
        -2187.0 / 6784.0,
        11.0 / 84.0,
    ],
];
const B5: [f64; 7] = [
    35.0 / 384.0,
    0.0,
    500.0 / 1113.0,
    125.0 / 192.0,
    -2187.0 / 6784.0,
    11.0 / 84.0,
    0.0,
];
const B4: [f64; 7] = [
    5179.0 / 57600.0,
    0.0,
    7571.0 / 16695.0,
    393.0 / 640.0,
    -92097.0 / 339200.0,
    187.0 / 2100.0,
    1.0 / 40.0,
];

/// Integrate dy/dλ = f(y) from λ = 0 up to `lambda_end` (which may be
/// infinite), calling `stop(y)` after each accepted step; a `Some(code)`
/// ends the run. `observe(λ, y)` sees every accepted state.
pub fn integrate<const N: usize>(
    mut f: impl FnMut(&[f64; N]) -> [f64; N],
    y0: [f64; N],
    lambda_end: f64,
    opts: Options,
    mut stop: impl FnMut(&[f64; N]) -> Option<u32>,
    mut observe: impl FnMut(f64, &[f64; N]),
) -> Outcome<N> {
    let dir = if lambda_end < 0.0 { -1.0 } else { 1.0 };
    let mut lam = 0.0;
    let mut y = y0;
    let mut h = opts.h0.abs().min(opts.h_max) * dir;
    let mut k: [[f64; N]; 7] = [[0.0; N]; 7];
    k[0] = f(&y);
    let mut steps = 0;
    observe(lam, &y);
    loop {
        if steps >= opts.max_steps {
            return Outcome {
                lambda: lam,
                y,
                steps,
                stop: Stop::MaxSteps,
            };
        }
        if (lambda_end - lam) * dir <= 0.0 {
            return Outcome {
                lambda: lam,
                y,
                steps,
                stop: Stop::End,
            };
        }
        if (lam + h - lambda_end) * dir > 0.0 {
            h = lambda_end - lam;
        }
        // stages
        for s in 1..7 {
            let mut ys = y;
            for i in 0..N {
                let mut acc = 0.0;
                for (j, kj) in k.iter().enumerate().take(s) {
                    acc += A[s][j] * kj[i];
                }
                ys[i] += h * acc;
            }
            k[s] = f(&ys);
            let _ = C[s];
        }
        let mut y5 = y;
        let mut err = 0.0f64;
        for i in 0..N {
            let mut s5 = 0.0;
            let mut s4 = 0.0;
            for s in 0..7 {
                s5 += B5[s] * k[s][i];
                s4 += B4[s] * k[s][i];
            }
            y5[i] = y[i] + h * s5;
            let e = h * (s5 - s4);
            let sc = opts.atol + opts.rtol * y[i].abs().max(y5[i].abs());
            let r = e / sc;
            err = err.max(r.abs());
        }
        if !err.is_finite() || !y5.iter().all(|v| v.is_finite()) {
            h *= 0.25;
            if h.abs() < 1e-300 {
                return Outcome {
                    lambda: lam,
                    y,
                    steps,
                    stop: Stop::Failed,
                };
            }
            continue;
        }
        if err <= 1.0 {
            lam += h;
            y = y5;
            k[0] = k[6]; // FSAL: last stage is f(y5)
            steps += 1;
            observe(lam, &y);
            if let Some(code) = stop(&y) {
                return Outcome {
                    lambda: lam,
                    y,
                    steps,
                    stop: Stop::Event(code),
                };
            }
            let fac = if err == 0.0 {
                5.0
            } else {
                (0.9 * libm::pow(err, -0.2)).clamp(0.2, 5.0)
            };
            h = (h * fac).abs().min(opts.h_max) * dir;
        } else {
            let fac = (0.9 * libm::pow(err, -0.2)).clamp(0.1, 0.9);
            h *= fac;
            if h.abs() < 1e-300 {
                return Outcome {
                    lambda: lam,
                    y,
                    steps,
                    stop: Stop::Failed,
                };
            }
        }
    }
}

/// [`integrate`] by DOP853: order 8 instead of 5, 12 evaluations a step
/// instead of 6. Same arguments, same tolerances per component, same stopping
/// rules; the steps are longer, so `stop` and `observe` see fewer states.
/// Set `h_max` where the event must not be stepped over.
///
/// The step is controlled by the order-5 and order-3 estimates combined as in
/// Hairer's code, err = e₅²/√(e₅² + 0.01 e₃²), which scales as h⁸. The result
/// is usually far more accurate than `rtol` asks of one step, but the error of
/// an orbit still grows with its length.
///
/// Keep `rtol` at 1e-14 or above: below that the estimate is rounding noise
/// and the number of steps can run away (as it can for [`integrate`]).
pub fn integrate_high_order<const N: usize>(
    mut f: impl FnMut(&[f64; N]) -> [f64; N],
    y0: [f64; N],
    lambda_end: f64,
    opts: Options,
    mut stop: impl FnMut(&[f64; N]) -> Option<u32>,
    mut observe: impl FnMut(f64, &[f64; N]),
) -> Outcome<N> {
    let dir = if lambda_end < 0.0 { -1.0 } else { 1.0 };
    let mut out = Outcome {
        lambda: 0.0,
        y: y0,
        steps: 0,
        stop: Stop::Failed,
    };
    let mut h = opts.h0.abs().min(opts.h_max) * dir;
    let mut k = [[0.0; N]; STAGES];
    k[0] = f(&y0);
    observe(0.0, &y0);
    let mut rejected = false;
    loop {
        if (lambda_end - out.lambda) * dir <= 0.0 {
            out.stop = Stop::End;
            return out;
        }
        if out.steps >= opts.max_steps {
            out.stop = Stop::MaxSteps;
            return out;
        }
        let last = (out.lambda + h - lambda_end) * dir >= 0.0;
        if last {
            h = lambda_end - out.lambda;
        } else if out.lambda + h == out.lambda || h.is_nan() {
            return out; // Failed: λ no longer advances
        }
        let y = out.y;
        let mut y1 = y;
        for (s, row) in A8.iter().enumerate() {
            let d = combine(row, &k);
            y1 = core::array::from_fn(|i| y[i] + h * d[i]);
            k[s + 1] = f(&y1); // the last stage is the new point itself
        }
        let size = |row: Row| {
            let e = combine(row, &k);
            let mut m = 0.0f64;
            for i in 0..N {
                let sc = opts.atol + opts.rtol * y[i].abs().max(y1[i].abs());
                let r = (h * e[i] / sc).abs();
                m = if r <= m { m } else { r }; // a NaN stays
            }
            m
        };
        let e5 = size(E5);
        let err = if e5 == 0.0 {
            0.0
        } else {
            let e3 = size(E3);
            e5 * (e5 / libm::sqrt(e5 * e5 + 0.01 * e3 * e3))
        };
        if !err.is_finite() || !y1.iter().all(|v| v.is_finite()) {
            h *= 0.25;
            rejected = true;
            continue;
        }
        let fac = 0.9 * libm::pow(err.max(1e-30), -1.0 / 8.0);
        if err > 1.0 {
            h *= fac.clamp(0.1, 0.9);
            rejected = true;
            continue;
        }
        out.lambda = if last { lambda_end } else { out.lambda + h };
        out.y = y1;
        out.steps += 1;
        observe(out.lambda, &y1);
        if let Some(code) = stop(&y1) {
            out.stop = Stop::Event(code);
            return out;
        }
        k[0] = k[STAGES - 1];
        // no growth straight after a rejection
        let most = if rejected { 1.0 } else { 5.0 };
        h = (h * fac.clamp(0.2, most)).abs().min(opts.h_max) * dir;
        rejected = false;
    }
}

/// Σ weight·k\[stage\] over the row.
#[inline]
fn combine<const N: usize>(row: Row, k: &[[f64; N]; STAGES]) -> [f64; N] {
    let mut d = [0.0; N];
    for &(s, w) in row {
        for (d, k) in d.iter_mut().zip(&k[s]) {
            *d += w * k;
        }
    }
    d
}

/// Most columns of the extrapolation table; the last has order 2·24 = 48.
const COLUMNS: usize = 24;

/// Integrate dy/dλ = f(y) from λ = 0 to the finite `lambda_end` by Gragg–Bulirsch–Stoer extrapolation (Gragg
/// 1965; Hairer, Nørsett & Wanner, *Solving ODEs I*, §II.9), in any scalar without an enclosure. `stop` and
/// `observe` are as in [`integrate`].
///
/// One step of size H runs the explicit midpoint rule with n = 2, 4, 6, … substeps. Its error at an even n is a
/// series in (H/n)² (Gragg), so each Aitken–Neville column removes two orders. Columns are added until two
/// neighbours agree to the tolerance, and H is then chosen for the least work per unit λ. The table's weights
/// are ratios of small integers, formed in `T`, so nothing in the method is limited to `f64` precision; step
/// sizes and error estimates are `f64`, since they set the cost and not the value.
///
/// The error is estimated, not bounded. Rounding is amplified by the table's weights (up to about 10^10 at the
/// last column), so leave 10 to 15 digits between `rtol` and the type's precision. `rtol` and `atol` must stay
/// above about 1e-290, the range of `f64`.
pub fn extrapolate<T: Approximate, const N: usize>(
    mut f: impl FnMut(&[T; N]) -> [T; N],
    y0: [T; N],
    lambda_end: T,
    opts: Options,
    mut stop: impl FnMut(&[T; N]) -> Option<u32>,
    mut observe: impl FnMut(T, &[T; N]),
) -> Outcome<N, T> {
    let zero = T::cst(0.0);
    let end = lambda_end.val();
    let dir = if end < 0.0 { -1.0 } else { 1.0 };
    let mut out = Outcome {
        lambda: zero,
        y: y0,
        steps: 0,
        stop: Stop::Failed,
    };
    if !end.is_finite() {
        return out;
    }
    let mut h = opts.h0.abs().min(opts.h_max);
    observe(out.lambda, &out.y);
    let mut f0 = f(&out.y);
    loop {
        let left = lambda_end - out.lambda;
        let left_f = left.val() * dir;
        if left_f <= 0.0 {
            out.stop = Stop::End;
            return out;
        }
        if out.steps >= opts.max_steps {
            out.stop = Stop::MaxSteps;
            return out;
        }
        if !(h >= 1e-300) {
            return out; // Failed
        }
        let last = h >= left_f;
        let hf = if last { left_f } else { h };
        let ht = if last { left } else { T::cst(hf * dir) };
        let y = out.y;
        let mut prev = [[zero; N]; COLUMNS];
        // Best (work per unit λ, next step) over the columns tried.
        let mut best = (f64::INFINITY, 0.25 * hf);
        let mut done = None;
        for j in 0..COLUMNS {
            let row = neville(&midpoint(&mut f, &y, &f0, ht, j), &prev, j);
            prev = row;
            if j == 0 {
                continue;
            }
            let mut err = 0.0f64;
            for i in 0..N {
                let (a, b) = (row[j][i], row[j - 1][i]);
                let sc = opts.atol + opts.rtol * y[i].val().abs().max(a.val().abs());
                let e = ((a - b).val() / sc).abs();
                err = if e <= err { err } else { e }; // keeps NaN
            }
            if !err.is_finite() {
                break;
            }
            let fac = 0.94 * libm::pow(0.65 / err.max(1e-300), 1.0 / (2 * j + 1) as f64);
            let hj = hf * fac.min(4.0); // no floor: it would make a hopeless low column look cheap
            let work = evals(j) / hj;
            if work < best.0 {
                best = (work, hj);
            }
            if err <= 1.0 && j >= 2 {
                if best.1 == hj && j + 1 < COLUMNS {
                    // Still gaining with order: size the next step for one more column.
                    best.1 = hj * (evals(j + 1) / evals(j)).min(2.0);
                }
                done = Some(row[j]);
                break;
            }
        }
        let Some(y1) = done else {
            h = best.1.min(0.7 * hf);
            continue;
        };
        out.y = y1;
        out.lambda = if last { lambda_end } else { out.lambda + ht };
        out.steps += 1;
        // A step cut short to land on the end says nothing about the next one.
        h = best.1.min(opts.h_max);
        observe(out.lambda, &out.y);
        if let Some(code) = stop(&out.y) {
            out.stop = Stop::Event(code);
            return out;
        }
        if !last {
            f0 = f(&out.y);
        }
    }
}

/// Evaluations of f needed for columns 0..=j: Σ (2(i+1) − 1) + 1 shared.
fn evals(j: usize) -> f64 {
    ((j + 1) * (j + 1) + 1) as f64
}

/// Explicit midpoint rule over one step with n = 2(j+1) substeps.
fn midpoint<T: Approximate, const N: usize>(
    f: &mut impl FnMut(&[T; N]) -> [T; N],
    y: &[T; N],
    f0: &[T; N],
    h: T,
    j: usize,
) -> [T; N] {
    let n = 2 * (j + 1);
    let hs = h / T::cst(n as f64);
    let h2 = hs + hs;
    let mut a = *y;
    let mut b: [T; N] = core::array::from_fn(|i| y[i] + hs * f0[i]);
    for _ in 1..n {
        let k = f(&b);
        let c = core::array::from_fn(|i| a[i] + h2 * k[i]);
        a = b;
        b = c;
    }
    b
}

/// Row j of the Aitken–Neville table in (1/n)², from its first entry and row j − 1.
fn neville<T: Approximate, const N: usize>(
    first: &[T; N],
    prev: &[[T; N]; COLUMNS],
    j: usize,
) -> [[T; N]; COLUMNS] {
    let mut row = *prev;
    row[0] = *first;
    for k in 1..=j {
        // 1/((n_j/n_{j−k})² − 1) with n_i ∝ i + 1.
        let (p, q) = ((j + 1) * (j + 1), (j + 1 - k) * (j + 1 - k));
        let w = T::cst(q as f64) / T::cst((p - q) as f64);
        for i in 0..N {
            row[k][i] = row[k - 1][i] + (row[k - 1][i] - prev[k - 1][i]) * w;
        }
    }
    row
}
