//! What the merger lab tells, against published numbers and the shipped runs.

use grkit_methods::coalescence::Coalescence;
use grkit_methods::sxs::{data_dir, SxsRun};
use grkit_web::merger::{eye, laid, look, now, redshift, seen, AFTER, RUNS};
use std::f64::consts::PI;

/// Hertz and seconds: GM/c³ for the Sun.
const SUN: f64 = 4.925_490_947e-6;

#[test]
fn redshift_is_that_of_astropy() {
    // astropy 7: FlatLambdaCDM(H0=67.66, Om0=0.3111, Tcmb0=0), z_at_value of the luminosity distance
    for (mpc, z) in [
        (10.0, 0.002253),
        (100.0, 0.022_194_3),
        (440.0, 0.092_908_5),
        (1000.0, 0.197_817_5),
        (5300.0, 0.817_343_4),
        (10_000.0, 1.368_660_9),
    ] {
        assert!(
            (redshift(mpc) / z - 1.0).abs() < 3e-5,
            "{mpc}: {} {z}",
            redshift(mpc)
        );
    }
    assert_eq!(redshift(0.0), 0.0);
}

#[test]
fn the_strain_is_right_side_on_face_on_and_from_below() {
    let k = (5.0 / (64.0 * PI)).sqrt();
    for psi in [0.3, 1.9, 4.0] {
        // face on both are of one size, a quarter of a turn apart; from below the sense is reversed
        let [p, x] = seen(1.0, psi, 0.0, 0.0);
        assert!((p - 4.0 * k * psi.cos()).abs() < 1e-15 && (x - 4.0 * k * psi.sin()).abs() < 1e-15);
        let [q, y] = seen(1.0, psi, PI, 0.0);
        assert!((q - p).abs() < 1e-15 && (y + x).abs() < 1e-15);
        // side on only one is left, half as large
        let [q, y] = seen(1.0, psi, PI / 2.0, 0.0);
        assert!((q - 0.5 * p).abs() < 1e-15 && y.abs() < 1e-15);
        // walking round by half a turn shows the same, by a quarter the opposite
        assert!((seen(1.0, psi, 0.4, PI)[0] - seen(1.0, psi, 0.4, 0.0)[0]).abs() < 1e-14);
        assert!((seen(1.0, psi, 0.4, PI / 2.0)[0] + seen(1.0, psi, 0.4, 0.0)[0]).abs() < 1e-14);
    }
}

#[test]
fn early_on_the_strain_is_einstein_s_quadrupole_formula() {
    // h₊ = −(4η/r) v² cos 2(Φ − φ) face on, v² = (Mω/2)^{2/3}, to 2PN: Blanchet 2014, eq. 329
    let c = Coalescence::new(1.5, 0.0, 0.0, 20.0, AFTER).unwrap();
    let t = c.start + 20.0;
    let [amp, _, w, ..] = now(&c, t);
    let eta = c.model.m1 * c.model.m2;
    let v2 = (0.5 * w).powf(2.0 / 3.0);
    let h = seen(amp, 0.0, 0.0, 0.0)[0];
    let quad = 4.0
        * eta
        * v2
        * (1.0 - (107.0 - 55.0 * eta) / 42.0 * v2 + 2.0 * PI * v2.powf(1.5)
            - (2173.0 / 1512.0 + 1069.0 / 216.0 * eta - 2047.0 / 1512.0 * eta * eta) * v2 * v2);
    println!("strain against the post-Newtonian one: {:.4}", h / quad);
    assert!((h / quad - 1.0).abs() < 0.01);
}

#[test]
fn a_binary_like_the_first_one_detected_comes_out_as_measured() {
    // GW150914, GWTC-1 (arXiv:1811.12907, table III): 35.6 and 30.6 Suns, 440 Mpc; remnant 63.1 (+3.4 −3.0) Suns and spin 0.69 (+0.05 −0.04),
    // 3.1 (±0.4) Suns radiated, peak power 3.6e56 erg/s (±0.4). The strain peaked at 1.0e-21 and 150 Hz (arXiv:1602.03837).
    let suns = 35.6 + 30.6;
    let c = Coalescence::new(35.6 / 30.6, 0.0, 0.0, 8.0, AFTER).unwrap();
    let z = redshift(440.0);
    assert!((z - 0.09).abs() < 0.005);
    let m = &c.model;
    assert!((m.mass * suns - 63.1).abs() < 1.0 && (m.chi - 0.69).abs() < 0.02);
    assert!(((1.0 - m.mass) * suns - 3.1).abs() < 0.4);
    let top = c.signal.power.iter().cloned().fold(0.0, f64::max);
    println!("peak power {:.2e} erg/s", top * 3.628e59);
    assert!((top * 3.628e59 / 3.6e56 - 1.0).abs() < 0.12);
    let [amp, _, w, ..] = now(&c, 0.0);
    let hz = w / (2.0 * PI * suns * SUN * (1.0 + z));
    let size =
        seen(amp, 0.0, 0.0, 0.0)[0] * suns * 1.476_625 * (1.0 + z) / (440.0 * 3.085_677_6e19);
    println!(
        "at the peak {hz:.0} Hz and {size:.2e}, best placed; ends at {:.0} Hz",
        m.mode[0] / (2.0 * PI * suns * SUN * (1.0 + z))
    );
    assert!(hz > 140.0 && hz < 180.0 && size > 1.0e-21 && size < 2.5e-21);
}

#[test]
fn the_runs_lie_on_the_model() {
    for (run, id) in RUNS.iter().zip(["SXS:BBH:0180", "SXS:BBH:0305"]) {
        let real = SxsRun::load(&data_dir(), id).unwrap();
        assert!(
            (run.ratio - real.mass1 / real.mass2).abs() < 1e-5,
            "{}",
            real.mass1 / real.mass2
        );
        assert!((run.chi[0] - real.chi1_z).abs() < 1e-5 && (run.chi[1] - real.chi2_z).abs() < 1e-5);
        for orbits in [5.0, 9.0] {
            let c = Coalescence::new(run.ratio, run.chi[0], run.chi[1], orbits, AFTER).unwrap();
            let it = laid(&c, run);
            println!(
                "{id}, {orbits} rounds: mismatch {:.1e}, {} samples",
                it.miss,
                it.rows.len()
            );
            assert!(it.miss < 5e-4 && it.miss >= 0.0);
            // sample by sample the strain is never off by more than 7% of its greatest
            for r in it.rows.iter().filter(|r| r[0] < 60.0) {
                let [a, psi, ..] = now(&c, r[0]);
                let d = seen(a, psi, 0.5, 0.1)[0] - seen(r[1], r[2], 0.5, 0.1)[0];
                assert!(
                    d.abs() < 0.07 * seen(0.39, 0.0, 0.5, 0.0)[0],
                    "{id} {}: {d}",
                    r[0]
                );
            }
        }
    }
}

#[test]
fn a_picture_has_the_holes_in_it() {
    let c = Coalescence::new(2.0, 0.0, 0.0, 6.0, AFTER).unwrap();
    let (w, h) = (48, 27);
    let dark = |t: f64| {
        let it = look(&c, &eye(&c, t, 1.2, 0.0, 40.0), w, h, 0.34, 0.25, None);
        it.iter()
            .filter(|r| matches!(r, grkit_methods::coalescence::Came::Hole))
            .count() as f64
    };
    // a hole far away is a disc of radius √27 M; one of 0.96 M takes 25 of these pixels by its size
    let pixel = 2.0 * 0.34 * 40.0 / h as f64;
    let whole = PI * 27.0 * 0.96 * 0.96 / (pixel * pixel);
    println!(
        "dark pixels: {} early, {} at the end, about {whole:.0} expected",
        dark(-500.0),
        dark(80.0)
    );
    assert!((dark(80.0) / whole - 1.0).abs() < 0.25);
    assert!(dark(-500.0) > 5.0 && dark(-500.0) < dark(80.0));
}
