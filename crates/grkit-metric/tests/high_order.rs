//! `ode::integrate_high_order` (DOP853): its order, its stopping rules, and
//! its agreement with `ode::integrate` on geodesics. Orbits against the exact
//! Kerr solution are in `grkit-prec/tests/long_orbits.rs`.

mod common;
use common::tight;
use grkit_metric::geodesic::{trace, trace_high_order};
use grkit_metric::ode::{integrate_high_order, Options, Stop};
use grkit_metric::KerrNewman;
use std::cell::Cell;
use std::f64::consts::FRAC_PI_2;

/// Kepler's problem at eccentricity 0.5 from pericentre, a = GM = 1.
fn kepler(y: &[f64; 4]) -> [f64; 4] {
    let r3 = (y[0] * y[0] + y[1] * y[1]).powf(1.5);
    [y[2], y[3], -y[0] / r3, -y[1] / r3]
}
const PERI: [f64; 4] = [0.5, 0.0, 0.0, 1.732_050_807_568_877_2];
/// Apocentre, after half a period.
const APO: [f64; 4] = [-1.5, 0.0, 0.0, -0.577_350_269_189_625_8];

fn distance(a: &[f64; 4], b: &[f64; 4]) -> f64 {
    a.iter().zip(b).fold(0.0, |m, (x, y)| m.max((x - y).abs()))
}

/// Fixed steps (a tolerance that accepts everything): halving the step divides
/// the error by 2⁸.
#[test]
fn order_eight() {
    let err = |n: f64| {
        let h = std::f64::consts::PI / n;
        let o = Options {
            rtol: 1e6,
            atol: 1e6,
            h0: h,
            h_max: h,
            max_steps: 10_000,
        };
        let out = integrate_high_order(kepler, PERI, std::f64::consts::PI, o, |_| None, |_, _| {});
        assert_eq!(out.stop, Stop::End);
        distance(&out.y, &APO)
    };
    let (e1, e2, e3) = (err(24.0), err(48.0), err(96.0));
    let (p1, p2) = ((e1 / e2).log2(), (e2 / e3).log2());
    println!("{e1:.2e} {e2:.2e} {e3:.2e}: orders {p1:.2} {p2:.2}");
    assert!((7.3..9.7).contains(&p1) && (7.3..9.7).contains(&p2));
}

/// The tolerance controls the error, and 12 evaluations go to each step tried.
#[test]
fn tolerance_and_count() {
    let mut last = f64::INFINITY;
    for rtol in [1e-6, 1e-8, 1e-10, 1e-12] {
        let n = Cell::new(0usize);
        let o = Options {
            rtol,
            atol: 1e-2 * rtol,
            ..Options::default()
        };
        let f = |y: &[f64; 4]| {
            n.set(n.get() + 1);
            kepler(y)
        };
        let out = integrate_high_order(f, PERI, std::f64::consts::PI, o, |_| None, |_, _| {});
        let e = distance(&out.y, &APO);
        println!("{rtol:e}: {e:.2e}, {} evaluations", n.get());
        assert!(e < 20.0 * rtol && e < last);
        assert_eq!((n.get() - 1) % 12, 0);
        assert!(n.get() > 12 * out.steps);
        last = e;
    }
}

#[test]
fn stopping_rules() {
    let pi = std::f64::consts::PI;
    let o = tight();
    // backwards in λ: the mirror image
    let out = integrate_high_order(kepler, PERI, -pi, o, |_| None, |_, _| {});
    assert_eq!((out.stop, out.lambda), (Stop::End, -pi));
    assert!(distance(&out.y, &APO) < 1e-11);
    // an event ends an endless run at the first step that shows it, and
    // `observe` sees every accepted state, the start included
    let (mut seen, mut widest) = (0, 0.0f64);
    let mut before = 0.0;
    let capped = Options { h_max: 0.05, ..o };
    let out = integrate_high_order(
        kepler,
        PERI,
        f64::INFINITY,
        capped,
        |y| (y[1] < 0.0).then_some(7),
        |l, _| {
            seen += 1;
            widest = widest.max(l - before);
            before = l;
        },
    );
    assert_eq!(out.stop, Stop::Event(7));
    assert_eq!(seen, out.steps + 1);
    assert!(out.lambda > pi && out.lambda <= pi + 0.05 + 1e-12);
    assert!(widest <= 0.05 + 1e-12);
    // no length, and too few steps
    let out = integrate_high_order(kepler, PERI, 0.0, o, |_| None, |_, _| {});
    assert_eq!((out.stop, out.steps, out.y), (Stop::End, 0, PERI));
    let few = Options { max_steps: 3, ..o };
    let out = integrate_high_order(kepler, PERI, pi, few, |_| None, |_, _| {});
    assert_eq!((out.stop, out.steps), (Stop::MaxSteps, 3));
    // y' = y², y(0) = 1 blows up at λ = 1: no state past the pole, no NaN
    let out = integrate_high_order(
        |y: &[f64; 1]| [y[0] * y[0]],
        [1.0],
        2.0,
        o,
        |_| None,
        |_, _| {},
    );
    assert_eq!(out.stop, Stop::Failed);
    assert!(out.y[0].is_finite() && (out.lambda - 1.0).abs() < 1e-9);
    // a start where the right-hand side is not a number
    let out = integrate_high_order(
        |_: &[f64; 1]| [f64::NAN],
        [1.0],
        1.0,
        o,
        |_| None,
        |_, _| {},
    );
    assert_eq!((out.stop, out.y), (Stop::Failed, [1.0]));
}

/// Light past a Kerr–Newman hole, where no closed form is wired in: both
/// steppers give the same ray, and the constraints hold.
#[test]
fn agrees_with_the_order_five_stepper() {
    let m = KerrNewman {
        m: 1.0,
        a: 0.6,
        q: 0.5,
    };
    for (b, theta) in [(6.0, FRAC_PI_2), (-9.0, 1.2), (12.0, 0.8)] {
        let x = [0.0, 40.0, theta, 0.0];
        let p = grkit_metric::metric::complete_momentum(&m, &x, &[-1.0, 0.0, 0.3, b], 1, 0.0, -1.0);
        let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
        let carter = |x: &[f64; 4], p: &[f64; 4]| m.carter(x, p);
        let lo = trace(&m, y0, 80.0, tight(), |_| None, Some(&carter));
        let hi = trace_high_order(&m, y0, 80.0, tight(), |_| None, Some(&carter));
        assert_eq!((lo.stop, hi.stop), (Stop::End, Stop::End));
        assert_eq!((hi.y[4], hi.y[7]), (y0[4], y0[7])); // E and L to the last bit
        let gap = (0..8).fold(0.0f64, |g, i| g.max((lo.y[i] - hi.y[i]).abs()));
        println!(
            "b = {b}: gap {gap:.1e}, steps {} and {}, drifts {:.1e} {:.1e}",
            lo.steps, hi.steps, hi.norm_drift, hi.extra_drift
        );
        assert!(gap < 1e-10);
        assert!(hi.norm_drift < 1e-12 && hi.extra_drift < 1e-10);
        assert!(4 * hi.steps < lo.steps);
    }
}
