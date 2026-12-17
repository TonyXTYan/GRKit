//! A deterministic adaptive Dormand–Prince 5(4) integrator (Dormand & Prince
//! 1980, the tableau used by MATLAB's ode45). Pure arithmetic, so the same
//! steps are taken on every platform.
//!
//! Used for geodesics where no closed form is wired in yet. Every use is
//! checked in the tests against a closed form or an independent quadrature,
//! and against the conserved quantities of the spacetime.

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
pub struct Outcome<const N: usize> {
    pub lambda: f64,
    pub y: [f64; N],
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
