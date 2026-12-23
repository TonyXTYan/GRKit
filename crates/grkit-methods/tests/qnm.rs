//! Leaver's solver against an independent implementation (the qnm package's table), the Berti–Cardoso–Will
//! fits, and the classic Schwarzschild values.

use grkit_methods::qnm::KerrQnm;
use grkit_methods::{Kind, Method};

fn reference() -> Vec<[f64; 8]> {
    let csv = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../oracle/qnm_reference.csv"
    ))
    .unwrap();
    csv.lines()
        .filter(|l| !l.starts_with('#') && !l.starts_with('l'))
        .map(|l| {
            let v: Vec<f64> = l.split(',').map(|x| x.parse().unwrap()).collect();
            [v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7]]
        })
        .collect()
}

/// 8 modes × 14 spins up to a = 0.99: Mω and A agree with the qnm package to 1e-11 up to a = 0.95 and to 5e-9 at
/// 0.99 (where the qnm package's own tolerance is the larger; our depth-doubling change stays below 1e-14).
#[test]
fn agrees_with_qnm_package() {
    for r in reference() {
        let (l, m, n, a) = (r[0] as i32, r[1] as i32, r[2] as usize, r[3]);
        let q = KerrQnm { l, m, n }
            .at(a)
            .unwrap_or_else(|| panic!("({l},{m},{n}) a {a} failed"));
        let e = (q.omega[0] - r[4]).hypot(q.omega[1] - r[5]) / r[4].hypot(r[5]);
        let ea = (q.sep[0] - r[6]).hypot(q.sep[1] - r[7]) / r[6].hypot(r[7]).max(1.0);
        let tol = if a > 0.98 { 5e-9 } else { 1e-11 };
        assert!(e < tol && ea < tol, "({l},{m},{n}) a {a}: {e:e} {ea:e}");
        assert!(
            q.depth_change < 1e-14,
            "({l},{m},{n}) a {a}: depth {}",
            q.depth_change
        );
        if m != 0 && a > 0.0 {
            assert!(q.omega[0] > 0.0);
        }
    }
}

/// Berti, Cardoso & Will 2006 (gr-qc/0512160, tables VIII and IX): Mω = f₁ + f₂(1 − j)^f₃, Q = ω_R/(2|ω_I|) =
/// q₁ + q₂(1 − j)^q₃, within their stated maximum percentage errors over j ∈ [0, 0.99], plus 0.2 percentage
/// points: the (3,3,0) quality factor at j = 0.99 is 0.59% off the fit against a stated 0.42% (our value there
/// agrees with the qnm package to 4e-13, so the excess is the fit's).
#[test]
fn within_berti_cardoso_will_fits() {
    // (l, m, n, f1, f2, f3, f%, q1, q2, q3, q%)
    let fits: [(i32, i32, usize, [f64; 8]); 6] = [
        (
            2,
            2,
            0,
            [1.5251, -1.1568, 0.1292, 1.85, 0.7000, 1.4187, -0.4990, 0.88],
        ),
        (
            2,
            2,
            1,
            [1.3673, -1.0260, 0.1628, 1.56, 0.1000, 0.5436, -0.4731, 1.69],
        ),
        (
            2,
            1,
            0,
            [
                0.6000, -0.2339, 0.4175, 2.03, -0.3000, 2.3561, -0.2277, 3.65,
            ],
        ),
        (
            2,
            -2,
            0,
            [0.2938, 0.0782, 1.3546, 0.63, 1.6700, 0.4192, 1.4700, 0.71],
        ),
        (
            3,
            3,
            0,
            [1.8956, -1.3043, 0.1818, 1.36, 0.9000, 2.3430, -0.4810, 0.42],
        ),
        (
            3,
            2,
            0,
            [1.1481, -0.5552, 0.3002, 1.09, 0.8313, 2.3773, -0.3655, 1.28],
        ),
    ];
    for (l, m, n, c) in fits {
        for j in [0.0, 0.3, 0.6, 0.8, 0.9, 0.95, 0.99] {
            let q = KerrQnm { l, m, n }.at(j).unwrap();
            let f = c[0] + c[1] * (1.0 - j).powf(c[2]);
            let qq = c[4] + c[5] * (1.0 - j).powf(c[6]);
            let ef = 100.0 * (q.omega[0] / f - 1.0).abs();
            let eq = 100.0 * (q.omega[0] / (2.0 * q.omega[1].abs()) / qq - 1.0).abs();
            assert!(
                ef <= c[3] + 0.2 && eq <= c[7] + 0.2,
                "({l},{m},{n}) j {j}: {ef:.2}% {eq:.2}%"
            );
        }
    }
}

/// Schwarzschild, Leaver 1985 (units 2M = 1): ω = 0.747343 − 0.177925i (l = 2), 1.198887 − 0.185406i (l = 3).
#[test]
fn schwarzschild_literature_values() {
    let q = KerrQnm { l: 2, m: 2, n: 0 }.at(0.0).unwrap();
    assert!(
        (2.0 * q.omega[0] - 0.747343).abs() < 1e-6 && (2.0 * q.omega[1] + 0.177925).abs() < 1e-6
    );
    let q = KerrQnm { l: 3, m: 1, n: 0 }.at(0.0).unwrap();
    assert!(
        (2.0 * q.omega[0] - 1.198887).abs() < 1e-6 && (2.0 * q.omega[1] + 0.185406).abs() < 1e-6
    );
    assert_eq!(KerrQnm { l: 2, m: 2, n: 0 }.info().kind, Kind::Exact);
}
