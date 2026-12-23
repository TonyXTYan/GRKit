//! The high-order stepper (`integrate_mino_high_order`, `trace_high_order`)
//! over 200 radial periods: bound Kerr orbits against the closed form
//! (`kerr_cf` on certified balls), and a bound Kottler orbit, which has none
//! wired in, against `trace_wide`.
//! Energy, angular momentum and Carter's constant come from the turning
//! points by a separate mpmath solve.

use grkit_metric::geodesic::{trace, trace_high_order, trace_wide, Trace};
use grkit_metric::kerr_newman::Constants;
use grkit_metric::metric::complete_momentum;
use grkit_metric::ode::{Options, Stop};
use grkit_metric::{KerrNewman, Kottler};
use grkit_prec::kerr_cf::KerrCf;
use grkit_prec::problems::{KerrOrbit, ORBIT};
use grkit_prec::{Ball, BigF, Scalar};

type B = Ball<4>;
const LAM0: f64 = 0.5;

struct Case {
    kn: KerrNewman,
    c: Constants,
    cf: KerrCf<B>,
}

impl Case {
    fn new(o: KerrOrbit) -> Self {
        Case {
            kn: KerrNewman::kerr(1.0, o.a),
            c: Constants {
                e: o.e,
                l: o.l,
                mu2: 1.0,
                carter: o.q,
            },
            cf: KerrCf::new(&o),
        }
    }
    /// `[r, θ, t, φ]` on the exact orbit.
    fn at(&self, lam: f64) -> [f64; 4] {
        let s = self.cf.at(&B::from_f64(lam));
        [
            s[0].to_f64(),
            libm::acos(s[1].to_f64()),
            s[2].to_f64(),
            s[3].to_f64(),
        ]
    }
    /// Mino state `[t, r, θ, φ, r', θ']` at `LAM0`; signs from the closed form.
    fn start(&self) -> [f64; 6] {
        let (s, n) = (self.at(LAM0), self.at(LAM0 + 1e-6));
        let vr = self.kn.radial_potential(s[0], &self.c).sqrt();
        let vt = self.kn.polar_potential(s[1], &self.c).sqrt();
        [
            s[2],
            s[0],
            s[1],
            s[3],
            vr.copysign(n[0] - s[0]),
            vt.copysign(n[1] - s[1]),
        ]
    }
    fn period(&self) -> f64 {
        self.cf.radial_period().to_f64()
    }
    /// Distance from the exact position over r.
    fn miss(y: [f64; 3], s: &[f64; 4]) -> f64 {
        let (dr, dt) = (y[0] / s[0] - 1.0, y[1] - s[1]);
        let dp = libm::sin(s[1]) * (y[2] - s[3]);
        libm::sqrt(dr * dr + dt * dt + dp * dp)
    }
}

fn options(rtol: f64) -> Options {
    Options {
        rtol,
        atol: 1e-2 * rtol,
        ..Options::default()
    }
}

fn cases() -> [(&'static str, KerrOrbit); 4] {
    let o = |a, r0, e, l, q| KerrOrbit { a, e, l, q, r0 };
    [
        ("r 6 to 10, a = 0.9", ORBIT),
        (
            "r 5 to 45, a = 0.9",
            o(
                0.9,
                5.0,
                0.9804401607463148,
                2.9805097622292958,
                2.9689904085485153,
            ),
        ),
        (
            "r 12 to 18 against the spin, a = 0.6",
            o(
                0.6,
                12.0,
                0.970051418667309,
                -4.225813637037165,
                1.7680380700824037,
            ),
        ),
        (
            "r 3 to 12, a = 0.9",
            o(
                0.9,
                3.0,
                0.9377379872320749,
                2.542869112088002,
                0.6483078365300586,
            ),
        ),
    ]
}

/// In Mino time: the error falls with the tolerance, and at the same tolerance
/// the high-order run is no worse and takes at least 3 times fewer evaluations.
#[test]
fn mino_against_the_closed_form() {
    for (name, o) in cases() {
        let k = Case::new(o);
        let (y0, len) = (k.start(), 200.0 * k.period());
        let end = k.at(LAM0 + len);
        for (rtol, bound) in [(1e-10, 3e-4), (1e-12, 3e-6), (1e-13, 3e-7)] {
            let o = options(rtol);
            let lo = k.kn.integrate_mino(y0, &k.c, len, o, |_| None, |_, _| {});
            let mut drift = 0.0f64;
            let hi = k.kn.integrate_mino_high_order(
                y0,
                &k.c,
                len,
                o,
                |_| None,
                |_, y| {
                    let rr = k.kn.radial_potential(y[1], &k.c);
                    drift = drift.max((y[4] * y[4] - rr).abs() / (y[1] * y[1]));
                },
            );
            assert_eq!((lo.stop, hi.stop), (Stop::End, Stop::End));
            let (el, eh) = (
                Case::miss([lo.y[1], lo.y[2], lo.y[3]], &end),
                Case::miss([hi.y[1], hi.y[2], hi.y[3]], &end),
            );
            println!(
                "{name}, {rtol:e}: {el:.1e} in {} steps, {eh:.1e} in {}, drift {drift:.1e}",
                lo.steps, hi.steps
            );
            assert!(eh < bound, "{name} {rtol:e}: {eh:e}");
            assert!(eh < 1.5 * el);
            // steps rejected are few in both, so 6 against 12 a step
            if rtol < 1e-11 {
                assert!(3 * 12 * hi.steps < 6 * lo.steps);
            }
            assert!(drift < 1e5 * rtol);
        }
    }
}

/// The Hamiltonian form in proper time, compared at the same coordinate time.
#[test]
fn hamiltonian_against_the_closed_form() {
    let k = Case::new(ORBIT);
    let s = k.start();
    let d = k.kn.delta(s[1]);
    let y0 = [s[0], s[1], s[2], s[3], -k.c.e, s[4] / d, s[5], k.c.l];
    let carter = |x: &[f64; 4], p: &[f64; 4]| k.kn.carter(x, p);
    for (rtol, bound) in [(1e-10, 2e-5), (1e-13, 2e-8)] {
        let run = trace_high_order(
            &k.kn,
            y0,
            200.0 * 176.0,
            options(rtol),
            |_| None,
            Some(&carter),
        );
        assert_eq!(run.stop, Stop::End);
        // λ on the exact orbit at the run's coordinate time, by bisection
        // (t rises with λ)
        let guess = LAM0 + (run.y[0] - s[0]) / k.cf.mean_dt_dlambda().to_f64();
        let (mut lo, mut hi) = (guess - k.period(), guess + k.period());
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if k.at(mid)[2] < run.y[0] {
                lo = mid
            } else {
                hi = mid
            }
        }
        let e = Case::miss([run.y[1], run.y[2], run.y[3]], &k.at(lo));
        println!("{rtol:e}: {e:.1e}, {} steps", run.steps);
        assert!(e < bound, "{rtol:e}: {e:e}");
        assert!(run.norm_drift < 1e3 * rtol && run.extra_drift < 1e4 * rtol);
    }
}

/// A bound orbit round a hole with a cosmological constant (r near 10,
/// Λ = 1e-5): no closed form is wired in, so the reference is the same
/// geodesic in 128-bit arithmetic.
#[test]
fn kottler_against_the_wide_types() {
    let m = Kottler::new(1.0, 1e-5);
    let x = [0.0, 10.0, 1.3, 0.0];
    let p = complete_momentum(&m, &x, &[-0.957, 0.0, 0.8, 3.5], 1, 1.0, 1.0);
    let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
    let end = 4000.0;
    let wide = trace_wide::<_, BigF<4>>(
        &m,
        y0.map(<BigF<4> as Scalar>::from_f64),
        <BigF<4> as Scalar>::from_f64(end),
        options(1e-24),
        |_| None,
        None,
    );
    assert_eq!(wide.stop, Stop::End);
    let truth = wide.y.map(|v| v.to_f64());
    let miss = |t: &Trace| {
        Case::miss(
            [t.y[1], t.y[2], t.y[3]],
            &[truth[1], truth[2], truth[0], truth[3]],
        )
    };
    let o = options(1e-13);
    let (lo, hi) = (
        trace(&m, y0, end, o, |_| None, None),
        trace_high_order(&m, y0, end, o, |_| None, None),
    );
    println!(
        "{:.1e} in {} steps, {:.1e} in {}; r = {}",
        miss(&lo),
        lo.steps,
        miss(&hi),
        hi.steps,
        truth[1]
    );
    assert!(miss(&hi) < 1e-10);
    assert!(3 * 12 * hi.steps < 6 * lo.steps);
}
