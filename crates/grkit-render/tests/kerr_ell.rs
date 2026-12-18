//! f64 elliptic functions of the Kerr renderer against mpmath (40 digits): `tests/kerr_ell_ref.txt`.

use grkit_render::kerr::cx::C64;
use grkit_render::kerr::ell::{rf, rf_c, rj, Jac};

fn rows(kind: &str) -> Vec<Vec<f64>> {
    include_str!("kerr_ell_ref.txt")
        .lines()
        .filter(|l| l.split(' ').next() == Some(kind))
        .map(|l| l.split(' ').skip(1).map(|t| t.parse().unwrap()).collect())
        .collect()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-300)
}

#[test]
fn carlson_real() {
    let mut w = 0f64;
    for r in rows("rf") {
        w = w.max(rel(rf(r[0], r[1], r[2]), r[3]));
    }
    println!("R_F worst rel {w:e}");
    assert!(w < 4e-15);
    let mut w = 0f64;
    for r in rows("rj") {
        w = w.max(rel(rj(r[0], r[1], r[2], r[3]), r[4]));
    }
    println!("R_J worst rel {w:e}");
    assert!(w < 2e-14);
}

#[test]
fn carlson_complex() {
    let mut w = 0f64;
    for r in rows("rfc") {
        let v = rf_c(
            C64::new(r[0], r[1]),
            C64::new(r[2], r[3]),
            C64::new(r[4], r[5]),
        );
        let e = (v - C64::new(r[6], r[7])).abs() / C64::new(r[6], r[7]).abs();
        w = w.max(e);
    }
    println!("complex R_F worst rel {w:e}");
    assert!(w < 4e-15);
}

#[test]
fn jacobi_and_legendre() {
    let (mut ws, mut wf, mut wp, mut ww) = (0f64, 0f64, 0f64, 0f64);
    for r in rows("jac") {
        let j = Jac::new(r[0], r[1]);
        let (s, c, d) = j.sncndn(r[2]);
        // absolute error relative to the argument's size (sn, cn are periodic in u, so a u-sized argument
        // costs ~|u| ε in phase)
        let sc = r[2].abs().max(1.0);
        ws = ws.max(((s - r[3]).abs().max((c - r[4]).abs()).max((d - r[5]).abs())) / sc);
    }
    for r in rows("F") {
        let j = Jac::new(r[0], r[1]);
        wf = wf.max(rel(j.f(r[2]), r[3]));
    }
    for r in rows("pin") {
        // columns: m mc n nc Pi(n|m) w Pi_w
        let j = Jac::new(r[0], r[1]);
        let pc = j.pi_c(r[2], r[3]);
        wp = wp.max(rel(pc, r[4]));
        let e = rel(j.pi_w(r[2], r[3], r[5], pc), r[6]);
        ww = ww.max(e);
    }
    // Measured: Π(w) is ~1e-15 except for m within ~1e-10 of 1 (rays near the equatorial plane, η → 0), where
    // it degrades to ~1e-12 relative. That is far below a pixel, so it is the stated bound rather than a defect.
    println!(
        "sn cn dn worst {ws:e} (per unit |u|), F rel {wf:e}, Pi complete rel {wp:e}, Pi(w) {ww:e}"
    );
    assert!(ws < 1e-14 && wf < 1e-14 && wp < 4e-15 && ww < 2e-12);
}

/// For some `m` (e.g. 0.9435) the Landen sequence stalls with `a − b` at one ulp, so `c` never drops below
/// `1e-16 a`; `Jac::new` used to leave the last level at its zero default and `sn cn dn` came out NaN for every
/// `u`. References from mpmath 1.3 `ellipfun` at 30 digits.
#[test]
#[allow(clippy::excessive_precision)] // mpmath digits kept as printed
fn jacobi_stalled_landen_is_finite() {
    let refs = [
        (
            0.9435,
            0.3,
            [
                0.29154955724088819,
                0.95655572533577053,
                0.95906278226565428,
            ],
        ),
        (
            0.9435,
            1.7,
            [
                0.94522194900484729,
                0.32642834913572972,
                0.39627652368923820,
            ],
        ),
        (
            0.9478617184237907,
            0.3,
            [
                0.29153126209619964,
                0.95656130133964595,
                0.95887474710215293,
            ],
        ),
        (
            0.9478617184237907,
            1.7,
            [
                0.94449287967837273,
                0.32853188617979677,
                0.39299367708360616,
            ],
        ),
    ];
    for (m, u, want) in refs {
        let (s, c, d) = Jac::new(m, 1.0 - m).sncndn(u);
        for (got, w) in [s, c, d].into_iter().zip(want) {
            assert!((got - w).abs() < 4e-15, "m={m} u={u}: {got} vs {w}");
        }
    }
    let mut bad = 0;
    for i in 1..4000 {
        let m = i as f64 / 4000.0;
        let j = Jac::new(m, 1.0 - m);
        for t in 0..16 {
            let (s, c, d) = j.sncndn((t as f64 / 15.0 - 0.5) * 6.0 * j.k);
            bad += usize::from(!(s.is_finite() && c.is_finite() && d.is_finite()));
        }
    }
    assert_eq!(bad, 0);
}
