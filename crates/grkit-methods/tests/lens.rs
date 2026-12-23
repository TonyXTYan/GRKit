//! Each approximate lens method measured against the exact one inside its claimed domain, and its predicted
//! error checked against the measured one.

use grkit_methods::lens::*;
use grkit_methods::{Kind, Method, Validity};
use grkit_metric::KerrNewman;
use grkit_schwarzschild::Schwarzschild;

const TOL: f64 = 0.01;

fn predicted(v: Validity) -> f64 {
    match v {
        Validity::Inside { predicted_error } => predicted_error,
        Validity::Outside { reason } => panic!("outside: {reason}"),
    }
}

/// Born 4M/b against exact Kerr (integrated rays), both senses, four spins: inside the domain the measured
/// error is within the tolerance and matches the series prediction; just below the edge it is outside.
#[test]
fn born_within_tolerance_inside_its_domain() {
    for a in [0.0, 0.5, 0.9, 0.998] {
        let born = Born {
            m: 1.0,
            a,
            tol: TOL,
        };
        let kerr = KerrNewman::kerr(1.0, a);
        for pro in [true, false] {
            let s = if pro { 1.0 } else { -1.0 };
            let edge = born.b_min(pro);
            assert!(!Deflection::validity(&born, s * 0.9 * edge).is_inside());
            for f in [1.0, 1.5, 3.0, 10.0] {
                let b = s * edge * f;
                let pred = predicted(Deflection::validity(&born, b));
                let exact = kerr.deflection(b);
                let meas = born.deflection(b) / exact - 1.0;
                let x = 1.0 / b.abs();
                assert!(meas.abs() <= TOL, "a {a} b {b}: {meas}");
                assert!(
                    (meas - pred).abs() <= 0.2 * x * pred.abs() + 1e-9,
                    "a {a} b {b}: measured {meas} predicted {pred}"
                );
            }
        }
    }
}

/// SRKit's gravity patch against exact Schwarzschild (closed forms on both sides).
#[test]
fn sr_patch_within_tolerance_inside_its_domain() {
    let p = SrPatch { m: 1.0, tol: TOL };
    let s = Schwarzschild::new(1.0);
    let edge = p.b_min();
    assert!(!Deflection::validity(&p, 0.9 * edge).is_inside());
    for f in [1.0, 1.5, 3.0, 10.0, 100.0] {
        let b = edge * f;
        let pred = predicted(Deflection::validity(&p, b));
        let meas = p.deflection(b) / Deflection::deflection(&s, b) - 1.0;
        assert!(meas.abs() <= TOL, "b {b}: {meas}");
        assert!(
            (meas - pred).abs() <= 0.2 * pred.abs() / b + 1e-12,
            "b {b}: {meas} vs {pred}"
        );
    }
}

/// Thin-lens ring against the exact Schwarzschild ring: the leading prediction −(15π/64)√(M/ρ) holds with a
/// next term of about +1.19 M/ρ, so the measured error is within the prediction (and the tolerance).
#[test]
fn thin_lens_ring_within_tolerance_inside_its_domain() {
    let t = ThinLensRing { m: 1.0, tol: TOL };
    let e = SchwarzschildRing { m: 1.0 };
    let edge = t.rho_min();
    assert!((edge - (THIN_RING_C / TOL).powi(2)).abs() < 1e-9 * edge);
    assert!(!EinsteinRing::validity(&t, 0.5 * edge).is_inside());
    for f in [1.0, 2.0, 10.0, 100.0] {
        let rho = edge * f;
        let pred = predicted(EinsteinRing::validity(&t, rho));
        let meas = t.ring(rho) / e.ring(rho) - 1.0;
        assert!(
            meas.abs() <= TOL && meas.abs() <= pred.abs(),
            "rho {rho}: {meas} vs {pred}"
        );
        let next = (meas - pred) * rho;
        assert!((1.1..1.25).contains(&next), "rho {rho}: next term {next}");
    }
}

/// The exact methods: Kerr at a = 0 is Schwarzschild; capture is outside the domain and gives NaN.
#[test]
fn exact_methods_agree_and_refuse_capture() {
    let s = Schwarzschild::new(1.0);
    let k = KerrNewman::kerr(1.0, 0.0);
    for b in [6.0, 10.0, 50.0, -50.0, 1000.0] {
        let (a1, a2) = (Deflection::deflection(&s, b), k.deflection(b));
        assert!((a1 - a2).abs() < 2e-11 * a1.max(0.1), "b {b}: {a1} vs {a2}");
    }
    assert!(!Deflection::validity(&s, 5.0).is_inside());
    let fast = KerrNewman::kerr(1.0, 0.9);
    // Prograde capture threshold for a = 0.9 is about 2.86 M, retrograde about 6.85 M.
    assert!(Deflection::validity(&fast, 4.0).is_inside());
    assert!(!Deflection::validity(&fast, -4.0).is_inside());
    assert!(fast.deflection(-4.0).is_nan());
    assert!(!Deflection::validity(&KerrNewman::new(1.0, 0.5, 0.3), 20.0).is_inside());
}

/// Tags: kinds, and the JSON written into renderer metadata.
#[test]
fn tags_and_json() {
    assert_eq!(Schwarzschild::new(1.0).info().kind, Kind::Exact);
    assert_eq!(KerrNewman::kerr(1.0, 0.5).info().kind, Kind::Exact);
    let born = Born {
        m: 1.0,
        a: 0.0,
        tol: TOL,
    }
    .info();
    assert_eq!(born.kind, Kind::Approximate);
    let patch = SrPatch { m: 1.0, tol: TOL }.info();
    assert!(patch.name.contains("not general relativity"));
    let j = born.to_json();
    assert!(j.starts_with("{\"id\":\"born\",") && j.contains("\"kind\":\"approximate\""));
    assert!(j.contains("\"params\":{\"m\":1.0,\"a\":0.0,\"tol\":0.01,"));
    let mut odd = born.clone();
    odd.params = vec![("x", f64::NAN)];
    odd.name = "a \"quoted\"\nname";
    let j = odd.to_json();
    assert!(j.contains("\"x\":null") && j.contains("a \\\"quoted\\\"\\nname"));
}
