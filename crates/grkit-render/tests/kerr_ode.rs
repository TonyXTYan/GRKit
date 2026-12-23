//! Spot checks against GRKit's own Kerr integrator (`grkit-metric`: Dormand–Prince on the second-order Mino-time
//! equations in Boyer–Lindquist, written independently of this crate). Each back ray is integrated out to
//! `r = 10⁷`, the last `Δτ ≈ 1/r` added to first order, and the final `(θ, φ)` compared with the closed form.

use grkit_metric::kerr_newman::{Constants, KerrNewman};
use grkit_metric::ode::Options;
use grkit_render::kerr::ray::{trace, Fate, Hole, Station};

#[test]
fn closed_form_matches_grkit_metric_integrator() {
    let mut worst = 0f64;
    let mut n = 0;
    let mut seed = 7u64;
    let mut rnd = || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    for &a in &[0.3f64, 0.8, 0.99] {
        for &ro in &[8.0f64, 25.0, 100.0] {
            for _ in 0..6 {
                let th = 0.15 + 2.8 * rnd();
                let v = [rnd() - 0.5, rnd() - 0.5, rnd() - 0.5];
                let nv = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                let d = [v[0] / nv, v[1] / nv, v[2] / nv];
                let hole = Hole::new(a);
                let st = Station::new(&hole, ro, th);
                let (fate, tr) = trace(&hole, &st, d);
                let Fate::Sky { dir, .. } = fate else {
                    continue;
                };
                let kn = KerrNewman::kerr(1.0, a);
                let c = Constants {
                    e: 1.0,
                    l: tr.lambda,
                    carter: tr.eta,
                    mu2: 0.0,
                };
                let rr = kn.radial_potential(ro, &c).max(0.0).sqrt();
                let tt = kn.polar_potential(th, &c).max(0.0).sqrt();
                let y0 = [0.0, ro, th, 0.0, d[0].signum() * rr, d[1].signum() * tt];
                let opts = Options {
                    rtol: 1e-13,
                    atol: 1e-15,
                    h0: 1e-6,
                    h_max: 1.0,
                    max_steps: 2_000_000,
                };
                let out =
                    kn.integrate_mino(y0, &c, 1e9, opts, |y| (y[1] > 1e7).then_some(1), |_, _| {});
                let y = out.y;
                let dt = 1.0 / y[1];
                let th_end = y[2] + y[5] * dt;
                let phi_end = y[3] + tr.lambda / libm::sin(th_end).powi(2) * dt;
                let phi = -phi_end;
                let want = [
                    libm::sin(th_end) * libm::cos(phi),
                    libm::sin(th_end) * libm::sin(phi),
                    libm::cos(th_end),
                ];
                let cr = [
                    dir[1] * want[2] - dir[2] * want[1],
                    dir[2] * want[0] - dir[0] * want[2],
                    dir[0] * want[1] - dir[1] * want[0],
                ];
                let e = libm::atan2(
                    (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt(),
                    dir[0] * want[0] + dir[1] * want[1] + dir[2] * want[2],
                );
                worst = worst.max(e);
                n += 1;
            }
        }
    }
    println!(
        "{n} rays; worst sky-direction difference from grkit-metric's integrator {worst:e} rad"
    );
    assert!(n > 20 && worst < 1e-9);
}

#[test]
fn vortical_edge_cases_match_grkit_metric_integrator() {
    let norm = |v: [f64; 3]| {
        let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        [v[0] / l, v[1] / l, v[2] / l]
    };
    let cases: &[(&str, f64, f64, f64, [f64; 3])] = &[
        ("lam=0 qth=0 north", 0.9, 30.0, 45.0, [1.0, 0.0, 0.0]),
        ("lam=0 qth=0 south", 0.9, 30.0, 135.0, [1.0, 0.0, 0.0]),
        ("lam=0 small qth north", 0.9, 30.0, 45.0, [1.0, 0.01, 0.0]),
        (
            "lam=0 pole-crossing north",
            0.9,
            3.0,
            5.0,
            [0.99, -0.14, 0.0],
        ),
        (
            "lam=0 pole-crossing south",
            0.9,
            3.0,
            175.0,
            [0.99, 0.14, 0.0],
        ),
        ("lower turn qth=0 north", 0.9, 30.0, 45.0, [1.0, 0.0, 0.005]),
        (
            "lower turn qth=1e-12 north",
            0.9,
            30.0,
            45.0,
            [1.0, 1e-12, 0.005],
        ),
        (
            "lower turn qth=1e-7 north",
            0.9,
            30.0,
            45.0,
            [1.0, 1e-7, 0.005],
        ),
        (
            "lower turn qth=0 south",
            0.9,
            30.0,
            135.0,
            [1.0, 0.0, 0.005],
        ),
        ("lower turn neg spin", -0.9, 30.0, 45.0, [1.0, 0.0, -0.005]),
        ("upper turn qth=0 north", 0.9, 30.0, 45.0, [1.0, 0.0, 0.025]),
    ];
    let mut worst = 0f64;
    for &(label, a, ro, th_deg, raw) in cases {
        let th = th_deg.to_radians();
        let d = norm(raw);
        let hole = Hole::new(a);
        let st = Station::new(&hole, ro, th);
        let (fate, tr) = trace(&hole, &st, d);
        assert!(
            tr.eta < 0.0,
            "{label}: expected vortical (eta < 0), got {}",
            tr.eta
        );
        let Fate::Sky { dir, .. } = fate else {
            panic!("{label}: expected escaping ray, got Captured");
        };
        assert!(
            dir.iter().all(|x| x.is_finite()),
            "{label}: non-finite sky direction {dir:?}"
        );
        let kn = KerrNewman::kerr(1.0, a);
        let c = Constants {
            e: 1.0,
            l: tr.lambda,
            carter: tr.eta,
            mu2: 0.0,
        };
        let rr = kn.radial_potential(ro, &c).max(0.0).sqrt();
        let tt = kn.polar_potential(th, &c).max(0.0).sqrt();
        let y0 = [0.0, ro, th, 0.0, d[0].signum() * rr, d[1].signum() * tt];
        let opts = Options {
            rtol: 1e-13,
            atol: 1e-15,
            h0: 1e-6,
            h_max: 0.5,
            max_steps: 2_000_000,
        };
        let out = kn.integrate_mino(y0, &c, 1e9, opts, |y| (y[1] > 1e7).then_some(1), |_, _| {});
        let y = out.y;
        let dt = 1.0 / y[1];
        let th_end = y[2] + y[5] * dt;
        let phi_end = if tr.lambda == 0.0 {
            y[3]
        } else {
            y[3] + tr.lambda / libm::sin(th_end).powi(2) * dt
        };
        let phi = -phi_end;
        let want = [
            libm::sin(th_end) * libm::cos(phi),
            libm::sin(th_end) * libm::sin(phi),
            libm::cos(th_end),
        ];
        let cr = [
            dir[1] * want[2] - dir[2] * want[1],
            dir[2] * want[0] - dir[0] * want[2],
            dir[0] * want[1] - dir[1] * want[0],
        ];
        let e = libm::atan2(
            (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt(),
            dir[0] * want[0] + dir[1] * want[1] + dir[2] * want[2],
        );
        worst = worst.max(e);
        assert!(
            e < 1e-8,
            "{label}: dir {dir:?} vs ODE {want:?}, err {e:e} rad"
        );
    }
    println!("vortical edge cases: worst sky-direction error {worst:e} rad");
}
