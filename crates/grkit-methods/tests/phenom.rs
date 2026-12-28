//! IMRPhenomD against its authors' code, two numerical-relativity runs, the post-Newtonian orbit and its own remnant.

use grkit_methods::method::Method;
use grkit_methods::phenom_d::{PhenomD, Signal, RINGS_FROM};
use grkit_methods::pn::TaylorT4;
use grkit_methods::sxs::{cubic4, data_dir, SxsRun};

/// `y` less the straight line in `x` that fits it best with weights `w`.
fn off_line(x: &[f64], y: &[f64], w: &[f64]) -> Vec<f64> {
    let s = |f: &dyn Fn(usize) -> f64| (0..x.len()).map(|i| w[i] * f(i)).sum::<f64>();
    let (n, a, b) = (s(&|_| 1.0), s(&|i| x[i]), s(&|i| y[i]));
    let (aa, ab) = (s(&|i| x[i] * x[i]), s(&|i| x[i] * y[i]));
    let k = (n * ab - a * b) / (n * aa - a * a);
    let c = (b - k * a) / n;
    (0..x.len()).map(|i| y[i] - c - k * x[i]).collect()
}

/// At `t` from the peak: amplitude, phase and frequency.
fn at(s: &Signal, t: f64) -> [f64; 3] {
    let times: Vec<f64> = (0..s.amp.len())
        .map(|k| s.from + s.step * k as f64)
        .collect();
    [&s.amp, &s.psi, &s.omega].map(|y| cubic4(&times, y, t).0)
}

#[test]
fn the_formulas_are_those_of_the_authors() {
    let csv = include_str!("../../../oracle/phenom_d_reference.csv");
    let rows: Vec<Vec<f64>> = csv
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split(',').map(|v| v.parse().unwrap()).collect())
        .collect();
    let mut cases: Vec<Vec<&Vec<f64>>> = vec![];
    for r in &rows {
        match cases.last_mut() {
            Some(c) if c[0][..3] == r[..3] => c.push(r),
            _ => cases.push(vec![r]),
        }
    }
    assert_eq!(cases.len(), 12);
    let (mut worst_a, mut worst_p) = (0.0f64, 0.0f64);
    for c in cases {
        let m = PhenomD::new(c[0][0], c[0][1], c[0][2]).unwrap();
        let f: Vec<f64> = c.iter().map(|r| r[3]).collect();
        let own: Vec<[f64; 3]> = f.iter().map(|&f| m.spectrum(f)).collect();
        let w: Vec<f64> = own.iter().map(|o| o[0] * o[0]).collect();
        let d: Vec<f64> = c.iter().zip(&own).map(|(r, o)| r[5] - o[1]).collect();
        for (r, o) in c.iter().zip(&own) {
            worst_a = worst_a.max((o[0] / r[4] - 1.0).abs());
        }
        for d in off_line(&f, &d, &w) {
            worst_p = worst_p.max(d.abs());
        }
    }
    println!("against the authors' code: amplitude {worst_a:.1e}, phase {worst_p:.1e} rad");
    // the paper prints its coefficients to six digits
    assert!(worst_a < 2e-3 && worst_p < 0.075);
}

#[test]
fn the_pieces_join_smoothly_and_the_slope_is_the_phase_s() {
    for (q, a, b) in [(1.0, 0.0, 0.0), (3.0, 0.7, -0.2), (10.0, -0.85, 0.85)] {
        let m = PhenomD::new(q, a, b).unwrap();
        let mut last = m.spectrum(0.004);
        for k in 1..8000 {
            let f = 0.004 + 2e-5 * k as f64;
            let now = m.spectrum(f);
            // the slope over a step against the mean of the ones at its ends
            let mean = 0.5 * (now[2] + last[2]);
            assert!(
                ((now[1] - last[1]) / 2e-5 - mean).abs() < 2e-4 * mean.abs() + 0.5,
                "{q} {f}: {} {mean}",
                (now[1] - last[1]) / 2e-5
            );
            assert!((now[0] / last[0] - 1.0).abs() < 0.02, "{q} {f}");
            last = now;
        }
    }
}

/// How far the model is from a run of numerical relativity: mismatch, worst phase and worst relative amplitude, from
/// `from` to `to` around the peak, after the best shift in time and angle. The noise is taken as the same at all frequencies.
fn against(run: &SxsRun, s: &Signal, from: f64, to: f64) -> [f64; 3] {
    let m = run.mode(2, 2).unwrap();
    let peak = m.t[(0..m.t.len()).fold(0, |b, k| if m.amp[k] > m.amp[b] { k } else { b })];
    let ts: Vec<f64> = (0..=((to - from) * 2.0) as usize)
        .map(|k| from + 0.5 * k as f64)
        .collect();
    let nr: Vec<[f64; 2]> = ts
        .iter()
        .map(|t| {
            [
                cubic4(&m.t, &m.amp, peak + t).0,
                -cubic4(&m.t, &m.phase, peak + t).0,
            ]
        })
        .collect();
    let mut best = [f64::INFINITY; 3];
    for k in -150..=150 {
        let shift = 0.02 * k as f64;
        let own: Vec<[f64; 3]> = ts.iter().map(|t| at(s, t + shift)).collect();
        let (mut re, mut im, mut aa, mut bb) = (0.0, 0.0, 0.0, 0.0);
        for (o, n) in own.iter().zip(&nr) {
            let d = o[1] - n[1];
            re += o[0] * n[0] * d.cos();
            im += o[0] * n[0] * d.sin();
            aa += o[0] * o[0];
            bb += n[0] * n[0];
        }
        let miss = 1.0 - re.hypot(im) / (aa * bb).sqrt();
        if miss < best[0] {
            let turn = im.atan2(re);
            let (mut p, mut a) = (0.0f64, 0.0f64);
            for (o, n) in own.iter().zip(&nr) {
                let d = (o[1] - n[1] - turn).rem_euclid(std::f64::consts::TAU);
                p = p.max(d.min(std::f64::consts::TAU - d));
                a = a.max((o[0] / n[0] - 1.0).abs());
            }
            best = [miss, p, a];
        }
    }
    best
}

#[test]
fn it_follows_numerical_relativity() {
    for (id, limit) in [("SXS:BBH:0180", 2.5e-4), ("SXS:BBH:0305", 1.2e-4)] {
        let run = SxsRun::load(&data_dir(), id).unwrap();
        let s = PhenomD::new(run.mass1 / run.mass2, run.chi1_z, run.chi2_z)
            .unwrap()
            .signal(13.0, 80.0);
        let [miss, phase, amp] = against(&run, &s, -1400.0, 40.0);
        println!("{id}: mismatch {miss:.1e}, phase {phase:.3} rad, amplitude {amp:.3}");
        assert!(miss < limit && phase < 0.1 && amp < 0.06, "{id}");
    }
}

#[test]
fn early_on_it_is_the_post_newtonian_orbit() {
    // the same frequency at one moment, and then the frequency and the angle 1000 M later
    let s = PhenomD::new(1.0, 0.0, 0.0).unwrap().signal(20.0, 80.0);
    let pn = TaylorT4 {
        m1: 0.5,
        m2: 0.5,
        chi1: 0.0,
        chi2: 0.0,
        order: 7,
    };
    let t0 = s.from + 50.0;
    let start = at(&s, t0);
    let run = pn.evolve(
        t0,
        (0.5 * start[2]).powf(2.0 / 3.0),
        0.5 * start[1],
        0.16,
        0.0,
    );
    let t1 = t0 + 1000.0;
    let later = at(&s, t1);
    let (phi, w) = cubic4(&run.t, &run.phi, t1);
    println!(
        "post-Newtonian: {:.4} rad, {:.2e}",
        2.0 * phi - later[1],
        2.0 * w / later[2] - 1.0
    );
    assert!((2.0 * phi - later[1]).abs() < 0.1);
    assert!((2.0 * w / later[2] - 1.0).abs() < 2e-3);
}

#[test]
fn the_signal_is_what_it_says_everywhere() {
    for q in [1.0, 1.5, 3.0, 6.0, 10.0, 18.0] {
        for (a, b) in [
            (0.0, 0.0),
            (0.85, 0.85),
            (-0.85, -0.85),
            (0.85, -0.85),
            (-0.85, 0.85),
        ] {
            for orbits in [4.0, 20.0] {
                let m = PhenomD::new(q, a, b).unwrap();
                let s = m.signal(orbits, 100.0);
                let what = format!("{q} {a} {b} {orbits}");
                let n = s.amp.len();
                let zero = (-s.from) as usize;
                assert!(s.from + s.step * (n - 1) as f64 >= 100.0, "{what}");
                let turned = s.psi[zero] - s.psi[0];
                let rounds = turned / (4.0 * std::f64::consts::PI);
                assert!((rounds - orbits - 0.02).abs() < 0.1, "{what}: {rounds}");
                let top = s.amp.iter().cloned().fold(0.0, f64::max);
                assert!((at(&s, 0.0)[0] / top - 1.0).abs() < 1e-3, "{what}");
                for k in 1..n {
                    // no jumps: the angle grows by the frequency
                    let d = s.psi[k] - s.psi[k - 1] - 0.5 * (s.omega[k] + s.omega[k - 1]);
                    assert!(d.abs() < 0.02, "{what}: {} {d}", s.from + k as f64);
                    let t = s.from + k as f64;
                    assert!(
                        s.omega[k] > 0.0 && s.omega[k] < 1.35 * m.mode[0],
                        "{what}: {t} {}",
                        s.omega[k]
                    );
                    if t < -30.0 {
                        assert!(
                            s.omega[k] > 0.995 * s.omega[k - 1]
                                && s.omega[k] < 1.05 * s.omega[k - 1],
                            "{what}: {t}"
                        );
                    }
                }
                let late = at(&s, RINGS_FROM + 40.0);
                assert!((late[2] / m.mode[0] - 1.0).abs() < 1e-3, "{what}");
            }
        }
    }
}

#[test]
fn outside_its_calibration_it_gives_nothing() {
    for (q, a, b) in [
        (0.9, 0.0, 0.0),
        (18.5, 0.0, 0.0),
        (2.0, 0.9, 0.0),
        (2.0, 0.0, f64::NAN),
        (f64::NAN, 0.0, 0.0),
    ] {
        assert!(PhenomD::new(q, a, b).is_none());
        assert!(!PhenomD::validity(q, a, b).is_inside());
    }
    let info = PhenomD::new(2.0, 0.1, 0.2).unwrap().info();
    assert_eq!(info.kind.as_str(), "approximate");
}
