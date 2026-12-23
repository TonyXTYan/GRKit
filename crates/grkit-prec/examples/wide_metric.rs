//! What the wide metric code costs and where it matters.
//!
//! `cargo run --release -p grkit-prec --example wide_metric`

use grkit_metric::geodesic::{trace, trace_wide, Trace};
use grkit_metric::metric::*;
use grkit_metric::ode::{Options, Stop};
use grkit_metric::real::{Approximate, Real};
use grkit_metric::{KerrNewman, KerrSchild};
use grkit_prec::{Ball, BigF, Scalar};
use std::hint::black_box;
use std::time::Instant;

/// Median time of one call, in microseconds.
fn time<R>(mut f: impl FnMut() -> R) -> f64 {
    let t = Instant::now();
    black_box(f());
    let n = (2e-3 / t.elapsed().as_secs_f64().max(1e-9)).clamp(1.0, 1e6) as usize;
    let mut v: Vec<f64> = (0..9)
        .map(|_| {
            let t = Instant::now();
            for _ in 0..n {
                black_box(f());
            }
            t.elapsed().as_secs_f64() * 1e6 / n as f64
        })
        .collect();
    v.sort_by(f64::total_cmp);
    v[4]
}

fn cost<T: Real>(name: &str) {
    let h = KerrNewman::kerr(1.0, 0.9);
    let k = KerrSchild::kerr(1.0, 0.9);
    let x = [0.0, 6.0, 1.1, 0.0].map(T::cst);
    let xk = [0.0, 3.0, 4.0, 2.0].map(T::cst);
    let y = [0.0, 6.0, 1.1, 0.0, -0.95, 0.1, 1.5, 2.5].map(T::cst);
    println!(
        "{name:>8} | {:9.3} | {:9.3} | {:9.3} | {:9.2} | {:9.2} | {:9.2}",
        time(|| black_box(x[2]).sin_cos()),
        time(|| -> M4<T> { h.components(black_box(&x)) }),
        time(|| christoffel(&h, black_box(&x))),
        time(|| geodesic_rhs(&h, black_box(&y))),
        time(|| kretschmann(&h, black_box(&x))),
        time(|| kretschmann(&k, black_box(&xk))),
    );
}

type B = Ball<8>;

/// K at r₊ + 2^e in Boyer–Lindquist: `f64`, the 1024-bit ball's proven bits, and the truth from Henry's closed form.
fn curvature_near_horizon() {
    println!("\nKretschmann scalar of Kerr a = 0.9 at θ = 1, r = r₊ + 2^e, in Boyer–Lindquist coordinates");
    println!("    e | f64: relative error | ball128: proven bits | ball256 | ball512");
    let h = KerrNewman::kerr(1.0, 0.9);
    for e in [-4, -8, -12, -16, -24, -32, -48] {
        let r = h.horizons().0 + 2f64.powi(e);
        // The same (binary) r in every type, so only the arithmetic differs.
        let (rb, one) = (Ball::<16>::from_f64(r), Ball::<16>::from_f64(1.0));
        let a = Ball::<16>::from_f64(0.9);
        let ac = a * Real::cos(one);
        let (r2, c2) = (rb * rb, ac * ac);
        let sig = r2 + c2;
        let truth = Ball::from_f64(48.0) * (r2 - c2) * (sig * sig - Ball::from_f64(16.0) * r2 * c2)
            / Real::powi(sig, 6);
        let k = kretschmann(&h, &[0.0, r, 1.0, 0.0]);
        fn bits<const W: usize>(h: &KerrNewman, r: f64) -> f64 {
            let x = [0.0, r, 1.0, 0.0].map(Ball::<W>::from_f64);
            kretschmann(h, &x).rel_bits().max(0.0)
        }
        println!(
            "  {e:>3} | {:19.1e} | {:20.0} | {:7.0} | {:7.0}",
            (Real::val(Ball::from_f64(k) - truth) / Real::val(truth)).abs(),
            bits::<4>(&h, r),
            bits::<8>(&h, r),
            bits::<16>(&h, r)
        );
    }
}

fn opts(tol: f64) -> Options {
    Options {
        rtol: tol,
        atol: tol,
        h0: 0.1,
        ..Options::default()
    }
}

/// Start of the ingoing principal null ray at r = 4, θ = 1: L = aE sin²θ, p_r = −Σ/Δ.
fn ray<T: Real>(h: &KerrNewman) -> [T; 8] {
    let (z, one, r0, a) = (T::cst(0.0), T::cst(1.0), T::cst(4.0), T::cst(h.a));
    let (s, c) = one.sin_cos();
    let pr = -((r0 * r0 + a * a * c * c) / h.delta(r0));
    [z, r0, one, z, -one, pr, z, a * s * s]
}

fn rays_near_horizon() {
    let h = KerrNewman::kerr(1.0, 1.0 - 2f64.powi(-40));
    println!("\nIngoing principal null ray, a = 1 − 2^−40, from r = 4 to r₊ + 2^e: error of the elapsed t\n(f64: the best of eight tolerances; inf: none reached the end)");
    println!("    e |          t | f64 (Dormand–Prince) | f64 (extrapolation) | bigf256 | seconds, bigf256");
    for e in [-4, -8, -12, -16, -20, -24] {
        let (rp, rm) = h.horizons_in::<B>();
        let d = B::from_dyadic(1, e);
        // t = r + 2(r₊ ln(r − r₊) − r₋ ln(r − r₋))/(r₊ − r₋), certified.
        let f = |x: B| {
            // x = r − r₊
            let l = rp * Scalar::ln(&x) - rm * Scalar::ln(&(x + rp - rm));
            x + B::from_f64(2.0) * l / (rp - rm)
        };
        let r0 = B::from_f64(4.0);
        let truth = f(r0 - rp) - f(d);
        let err = |t: B| Real::val(t - truth).abs();
        // f64 gets the best of several tolerances: too tight a one stalls on the rounding noise of Δ.
        let lam = 4.0 - (h.horizons().0 + 2f64.powi(e));
        let best = |go: &dyn Fn(Options) -> Trace<f64>| {
            [1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6]
                .map(|tol| {
                    let o = go(Options {
                        max_steps: 5000,
                        ..opts(tol)
                    });
                    if o.stop == Stop::End {
                        err(B::from_f64(o.y[0]))
                    } else {
                        f64::INFINITY
                    }
                })
                .into_iter()
                .fold(f64::INFINITY, f64::min)
        };
        let dp = best(&|o| trace(&h, ray(&h), lam, o, |_| None, None));
        let ex = best(&|o| trace_wide(&h, ray(&h), lam, o, |_| None, None));
        let t0 = Instant::now();
        let wide = {
            fn go<T: Approximate>(h: &KerrNewman, lam: T) -> T {
                trace_wide(h, ray(h), lam, opts(1e-40), |_| None, None).y[0]
            }
            go(&h, BigF::<8>((r0 - rp - d).mid_ball()))
        };
        println!(
            "  {e:>3} | {:10.4e} | {:20.1e} | {:19.1e} | {:7.1e} | {:.1}",
            Real::val(truth),
            dp,
            ex,
            err(wide.0),
            t0.elapsed().as_secs_f64()
        );
        assert!(truth.rel_bits() > 100.0);
    }
}

fn main() {
    println!("Kerr a = 0.9, microseconds per call");
    println!("  scalar | sin, cos  | g (BL)    | Γ (BL)    | rhs (BL)  | K (BL)    | K (KS)");
    cost::<f64>("f64");
    cost::<BigF<4>>("bigf128");
    cost::<Ball<4>>("ball128");
    cost::<BigF<8>>("bigf256");
    cost::<Ball<8>>("ball256");
    cost::<Ball<16>>("ball512");
    cost::<Ball<32>>("ball1024");
    curvature_near_horizon();
    rays_near_horizon();
}
