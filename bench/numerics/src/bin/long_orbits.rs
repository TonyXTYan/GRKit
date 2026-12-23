//! Pick 13 as built: GRKit's order-5 stepper (`ode::integrate`), its order-8 one (`ode::integrate_high_order`, DOP853)
//! and Verner's 9(8) pair (this directory's `adaptive`), on the kit's own right-hand sides. Bound Kerr orbits are
//! measured against the closed form; the Kottler orbit and the light rays against `trace_wide` in 128 bits.
//! Writes `results/long_orbits.csv`, and prints the evaluations and time saved at equal error.
use grkit_metric::geodesic::trace_wide;
use grkit_metric::metric::{complete_momentum, geodesic_rhs, Metric};
use grkit_metric::ode::{integrate, integrate_high_order, Options, Stop};
use grkit_metric::{Constants, KerrNewman, Kottler};
use grkit_prec::kerr_cf::KerrCf;
use grkit_prec::problems::{KerrOrbit, ORBIT};
use grkit_prec::{Ball, BigF, Scalar};
use numerics_bench::ode::{adaptive, Opts};
use numerics_bench::tableaux::VERN9;
use std::cell::Cell;
use std::fmt::Write as _;
use std::time::Instant;

const TOLS: [f64; 12] = [
    1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 1e-13, 1e-14,
];
const METHODS: [&str; 3] = ["Dormand-Prince 5(4)", "DOP853", "Verner 9(8)"];
/// Past this many steps a run counts as stalled.
const MAX: usize = 1_500_000;

#[derive(Clone, Copy)]
struct Point {
    err: f64,
    evals: f64,
    secs: f64,
}

/// All tolerances and methods on one problem; `miss` measures the final state.
fn sweep<const N: usize>(
    case: &str,
    f: impl Fn(&[f64; N]) -> [f64; N],
    y0: [f64; N],
    end: f64,
    miss: impl Fn(&[f64; N]) -> f64,
    csv: &mut String,
) {
    let mut pts: [Vec<Point>; 3] = Default::default();
    for (m, name) in METHODS.iter().enumerate() {
        for rtol in TOLS {
            let n = Cell::new(0u64);
            let run = || {
                n.set(0);
                let g = |y: &[f64; N]| {
                    n.set(n.get() + 1);
                    f(y)
                };
                let o = Options {
                    rtol,
                    atol: 1e-2 * rtol,
                    max_steps: MAX,
                    ..Options::default()
                };
                let t = Instant::now();
                let (y, steps, ok) = match m {
                    0 => {
                        let r = integrate(g, y0, end, o, |_| None, |_, _| {});
                        (r.y, r.steps, r.stop == Stop::End)
                    }
                    1 => {
                        let r = integrate_high_order(g, y0, end, o, |_| None, |_, _| {});
                        (r.y, r.steps, r.stop == Stop::End)
                    }
                    _ => {
                        let o = Opts {
                            max_steps: MAX,
                            ..Opts::tol(rtol)
                        };
                        let r = adaptive(&VERN9, g, y0, end, o, |_| false, |_, _| {});
                        (r.y, r.steps as usize, r.ok)
                    }
                };
                (y, steps, ok, t.elapsed().as_secs_f64())
            };
            let (y, steps, ok, mut secs) = run();
            // best of enough runs to fill about 20 ms, at least three unless stalled
            let reps = if ok {
                ((0.02 / secs) as usize).clamp(2, 400)
            } else {
                0
            };
            for _ in 0..reps {
                secs = secs.min(run().3);
            }
            let err = if ok { miss(&y) } else { f64::NAN };
            writeln!(
                csv,
                "{case},{name},{rtol:e},{},{steps},{err:.3e},{:.4}",
                n.get(),
                secs * 1e3
            )
            .unwrap();
            pts[m].push(Point {
                err,
                evals: n.get() as f64,
                secs,
            });
        }
    }
    // the cost at a given error, interpolated between tolerances in logarithms
    let cost = |v: &[Point], e: f64, by: fn(&Point) -> f64| {
        v.windows(2)
            .find(|w| w[0].err > e && w[1].err <= e)
            .map_or(f64::NAN, |w| {
                let x = (e / w[0].err).ln() / (w[1].err / w[0].err).ln();
                (by(&w[0]).ln() * (1.0 - x) + by(&w[1]).ln() * x).exp()
            })
    };
    println!("{case}");
    for e in [1e-2, 1e-4, 1e-6, 1e-8, 1e-10] {
        let r = |m: usize, by| cost(&pts[0], e, by) / cost(&pts[m], e, by);
        println!(
            "  error {e:.0e}: evaluations {:.1} (DOP853) {:.1} (Verner); time {:.1} {:.1}",
            r(1, |p| p.evals),
            r(2, |p| p.evals),
            r(1, |p| p.secs),
            r(2, |p| p.secs)
        );
    }
    let last = |m: usize| pts[m][TOLS.len() - 1];
    println!(
        "  at rtol 1e-14: {:.0}, {:.0} and {:.0} evaluations; errors {:.0e}, {:.0e} and {:.0e}",
        last(0).evals,
        last(1).evals,
        last(2).evals,
        last(0).err,
        last(1).err,
        last(2).err
    );
}

type B = Ball<4>;
const LAM0: f64 = 0.5;
const PERIODS: f64 = 200.0;

fn miss(r: f64, th: f64, ph: f64, s: &[f64; 4]) -> f64 {
    let (dr, dt, dp) = (r / s[0] - 1.0, th - s[1], libm::sin(s[1]) * (ph - s[3]));
    (dr * dr + dt * dt + dp * dp).sqrt()
}

fn kerr(name: &str, o: KerrOrbit, csv: &mut String) {
    let cf = KerrCf::<B>::new(&o);
    let kn = KerrNewman::kerr(1.0, o.a);
    let c = Constants {
        e: o.e,
        l: o.l,
        mu2: 1.0,
        carter: o.q,
    };
    let at = |l: f64| {
        let s = cf.at(&B::from_f64(l));
        [
            s[0].to_f64(),
            libm::acos(s[1].to_f64()),
            s[2].to_f64(),
            s[3].to_f64(),
        ]
    };
    let (s, n) = (at(LAM0), at(LAM0 + 1e-6));
    let vr = kn.radial_potential(s[0], &c).sqrt().copysign(n[0] - s[0]);
    let vt = kn.polar_potential(s[1], &c).sqrt().copysign(n[1] - s[1]);
    let period = cf.radial_period().to_f64();
    let len = PERIODS * period;
    let end = at(LAM0 + len);
    sweep(
        &format!("Kerr {name}; Mino time"),
        |y| kn.mino_rhs(y, &c),
        [s[2], s[0], s[1], s[3], vr, vt],
        len,
        |y| miss(y[1], y[2], y[3], &end),
        csv,
    );
    let rate = cf.mean_dt_dlambda().to_f64();
    sweep(
        &format!("Kerr {name}; proper time"),
        |y| geodesic_rhs(&kn, y),
        [s[2], s[0], s[1], s[3], -c.e, vr / kn.delta(s[0]), vt, c.l],
        0.9 * len * rate,
        |y| {
            // the exact orbit at the same coordinate time
            let g = LAM0 + (y[0] - s[2]) / rate;
            let (mut lo, mut hi) = (g - period, g + period);
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if at(mid)[2] < y[0] {
                    lo = mid
                } else {
                    hi = mid
                }
            }
            miss(y[1], y[2], y[3], &at(lo))
        },
        csv,
    );
}

fn against_wide<M: Metric>(case: &str, m: &M, y0: [f64; 8], end: f64, csv: &mut String) {
    type W = BigF<4>;
    let o = |rtol| Options {
        rtol,
        atol: 1e-2 * rtol,
        ..Options::default()
    };
    let run = |rtol| {
        trace_wide::<_, W>(
            m,
            y0.map(W::from_f64),
            W::from_f64(end),
            o(rtol),
            |_| None,
            None,
        )
    };
    let (t, u) = (run(1e-24), run(1e-20));
    assert_eq!(t.stop, Stop::End);
    let t: [f64; 8] = t.y.map(|v| v.to_f64());
    let s = [t[1], t[2], t[0], t[3]];
    assert!(miss(u.y[1].to_f64(), u.y[2].to_f64(), u.y[3].to_f64(), &s) < 1e-13);
    sweep(
        case,
        |y| geodesic_rhs(m, y),
        y0,
        end,
        |y| miss(y[1], y[2], y[3], &s),
        csv,
    );
}

fn main() {
    let mut csv = String::from("case,method,rtol,evals,steps,error,ms\n");
    let o = |a, r0, e, l, q| KerrOrbit { a, e, l, q, r0 };
    kerr("r 6 to 10 a 0.9", ORBIT, &mut csv);
    kerr(
        "r 5 to 45 a 0.9",
        o(
            0.9,
            5.0,
            0.9804401607463148,
            2.9805097622292958,
            2.9689904085485153,
        ),
        &mut csv,
    );
    kerr(
        "r 12 to 18 a 0.6 retrograde",
        o(
            0.6,
            12.0,
            0.970051418667309,
            -4.225813637037165,
            1.7680380700824037,
        ),
        &mut csv,
    );
    kerr(
        "r 100 to 102 a 0.5",
        o(
            0.5,
            100.0,
            0.99508308162852,
            9.981552416385293,
            4.151405956650196,
        ),
        &mut csv,
    );
    kerr(
        "r 3 to 12 a 0.9",
        o(
            0.9,
            3.0,
            0.9377379872320749,
            2.542869112088002,
            0.6483078365300586,
        ),
        &mut csv,
    );
    let k = Kottler::new(1.0, 1e-5);
    let x = [0.0, 10.0, 1.3, 0.0];
    let p = complete_momentum(&k, &x, &[-0.957, 0.0, 0.8, 3.5], 1, 1.0, 1.0);
    let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
    against_wide(
        "Kottler bound orbit; proper time 10000",
        &k,
        y0,
        10_000.0,
        &mut csv,
    );
    let m = KerrNewman::kerr(1.0, 0.9);
    for (name, b) in [
        ("Kerr light ray b 10", 10.0),
        ("Kerr light ray b -7 (nearly captured)", -7.0),
    ] {
        let x = [0.0, 50.0, 1.3, 0.0];
        let p = complete_momentum(&m, &x, &[-1.0, 0.0, 0.3, b], 1, 0.0, -1.0);
        let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
        against_wide(name, &m, y0, 100.0, &mut csv);
    }
    std::fs::write("results/long_orbits.csv", csv).unwrap();
}
