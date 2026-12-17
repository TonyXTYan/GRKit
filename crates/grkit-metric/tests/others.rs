//! Reissner–Nordström, Kerr–Newman, Kottler (Schwarzschild–de Sitter) and
//! the Ellis wormhole: horizons or throat, photon spheres, ISCOs, light
//! deflection and conservation laws.

#![allow(clippy::needless_range_loop)]

mod common;
use common::*;
use grkit_metric::circular::{isco, photon_orbit, static_photon_sphere};
use grkit_metric::geodesic::{equatorial_deflection, trace};
use grkit_metric::metric::{complete_momentum, Metric};
use grkit_metric::ode::Stop;
use grkit_metric::spherical::StaticSpherical;
use grkit_metric::*;

const HALF_PI: f64 = core::f64::consts::FRAC_PI_2;

fn lapse<M: Metric>(m: &M, r: f64) -> f64 {
    let g: [[f64; 4]; 4] = m.components(&[0.0, r, HALF_PI, 0.0]);
    -g[0][0]
}

// ---------------------------------------------------------------- Reissner–Nordström

#[test]
fn rn_horizons_photon_sphere_isco() {
    for q in [0.0, 0.3, 0.5, 0.9, 0.99] {
        let h = ReissnerNordstrom::new(1.0, q);
        let (rp, rm) = h.horizons();
        assert!(
            lapse(&h, rp).abs() < 1e-15 && (q == 0.0 || lapse(&h, rm).abs() < 1e-14),
            "q={q}"
        );
        let ps = h.photon_sphere();
        assert!(
            rel(static_photon_sphere(&h, rp * 1.0001, 10.0), ps) < 1e-14,
            "q={q}"
        );
        assert!(
            rel(photon_orbit(&h, true, rp * 1.0001, 10.0), ps) < 1e-14,
            "q={q}"
        );
        let ri = isco(&h, true, ps * 1.001, 20.0);
        // the closed-form quartic vanishes at the ISCO found from dE/dr = 0
        assert!(
            h.isco_residual(ri).abs() < 1e-11 * ri.powi(3),
            "q={q}: residual {}",
            h.isco_residual(ri)
        );
    }
    let (p, v) = oracle("GRM-I03");
    let h = ReissnerNordstrom::new(1.0, param(&p, "q"));
    assert!(rel(isco(&h, true, 4.0, 20.0), v) < 1e-13);
    // q → 0: Schwarzschild
    let s = ReissnerNordstrom::new(1.0, 0.0);
    assert!(s.photon_sphere() == 3.0 && rel(isco(&s, true, 3.1, 20.0), 6.0) < 1e-14);
    assert!(ReissnerNordstrom::new(1.0, 1.01).horizons().0.is_nan());
}

#[test]
fn rn_and_kn_deflection_match_quadrature() {
    for id in oracle_ids("GRM-D") {
        let (p, v) = oracle(&id);
        let (a, q, b) = (param(&p, "a"), param(&p, "q"), param(&p, "b"));
        if q == 0.0 {
            continue;
        }
        let kn = KerrNewman::new(1.0, a, q);
        let d = equatorial_deflection(&kn, b, 1e8, 1.9, tight());
        assert!(
            (d.alpha - v).abs() < 2e-11 * v.max(0.1),
            "{id} (KN chart): {} vs {v}",
            d.alpha
        );
        assert!(d.trace.norm_drift < 1e-10);
        if a == 0.0 {
            let rn = ReissnerNordstrom::new(1.0, q);
            let d = equatorial_deflection(&rn, b, 1e8, 1.9, tight());
            assert!(
                (d.alpha - v).abs() < 2e-11 * v.max(0.1),
                "{id} (RN): {} vs {v}",
                d.alpha
            );
        }
    }
}

/// α = 4M/b + (3π/4)(5M² − Q²)/b² + (128M³/3 − 16MQ²)/b³ + O(b⁻⁴)
/// (Eiroa, Romero & Torres 2002; Keeton & Petters 2005). At b = 1000 M the
/// third-order term is ~4e-8 and the fourth ~1e-10.
#[test]
fn rn_deflection_weak_field_series() {
    for q in [0.0, 0.5, 0.9] {
        let h = ReissnerNordstrom::new(1.0, q);
        for b in [1000.0, 3000.0] {
            let exact = equatorial_deflection(&h, b, 1e9, 1.9, tight()).alpha;
            let tol = 3e-10 * (1000.0 / b).powi(4);
            assert!(
                (exact - h.deflection_series(b)).abs() < tol,
                "q={q} b={b}: {exact} vs {}",
                h.deflection_series(b)
            );
        }
    }
}

// ---------------------------------------------------------------- Kerr–Newman

#[test]
fn kn_horizons_ergosurface_photon_orbits_isco() {
    for (a, q) in [(0.5, 0.5), (0.3, 0.9), (0.9, 0.3), (0.0, 0.7)] {
        let h = KerrNewman::new(1.0, a, q);
        let (rp, rm) = h.horizons();
        assert!(
            h.delta(rp).abs() < 1e-14 && h.delta(rm).abs() < 1e-14,
            "a={a} q={q}"
        );
        for th in [0.3, 1.0, HALF_PI] {
            let re = h.ergosurface(th);
            let g: [[f64; 4]; 4] = h.components(&[0.0, re, th, 0.0]);
            assert!(g[0][0].abs() < 1e-14);
        }
        for pro in [true, false] {
            let r = photon_orbit(&h, pro, rp * 1.0001, 10.0);
            assert!(
                h.photon_orbit_residual(r, pro).abs() < 1e-12,
                "a={a} q={q} pro={pro}: {}",
                h.photon_orbit_residual(r, pro)
            );
        }
    }
    // q = 0: the residual's root is BPT's photon orbit
    let k = KerrNewman::kerr(1.0, 0.7);
    for pro in [true, false] {
        assert!(k.photon_orbit_residual(k.photon_orbit_kerr(pro), pro).abs() < 1e-13);
    }
    for id in ["GRM-I01", "GRM-I02"] {
        let (p, v) = oracle(id);
        let h = KerrNewman::new(1.0, param(&p, "a"), param(&p, "q"));
        let pro = param(&p, "prograde") == 1.0;
        let r = isco(&h, pro, h.photon_orbit_kerr(pro).max(2.0) * 1.001, 20.0);
        assert!(rel(r, v) < 1e-13, "{id}: {r} vs {v}");
    }
    assert!(KerrNewman::new(1.0, 0.8, 0.7).horizons().0.is_nan());
}

/// Carter's constant and the mass shell along an inclined timelike orbit in
/// Kerr–Newman (uncharged test body).
#[test]
fn kn_timelike_orbit_conserves_carter() {
    let h = KerrNewman::new(1.0, 0.5, 0.5);
    let x = [0.0, 12.0, HALF_PI, 0.0];
    let p = complete_momentum(&h, &x, &[-0.96, 0.0, 5f64.sqrt(), 2.9], 1, 1.0, 1.0);
    let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
    let carter = |x: &[f64; 4], p: &[f64; 4]| h.carter(x, p);
    let mut rmin = f64::INFINITY;
    let tr = trace(
        &h,
        y0,
        2000.0,
        tight(),
        |y| {
            rmin = rmin.min(y[1]);
            None
        },
        Some(&carter),
    );
    assert_eq!(tr.stop, Stop::End);
    assert!(rmin > 3.0, "plunged: {rmin}");
    assert!(
        tr.norm_drift < 1e-11 && tr.extra_drift < 1e-10,
        "{} {}",
        tr.norm_drift,
        tr.extra_drift
    );
    assert!((KerrNewman::energy(&[tr.y[4], tr.y[5], tr.y[6], tr.y[7]]) - 0.96).abs() < 1e-15);
}

// ---------------------------------------------------------------- Kottler (SdS)

#[test]
fn kottler_horizons_photon_sphere_static_radius() {
    for l in [1e-6, 1e-4, 1e-2, 0.1] {
        let h = Kottler::new(1.0, l);
        let (re, rc) = h.horizons();
        assert!(
            lapse(&h, re).abs() < 1e-14 && lapse(&h, rc).abs() < 1e-13,
            "Λ={l}"
        );
        assert!(re < rc && re > 2.0);
        // photon sphere at 3M for every Λ
        assert!(
            rel(static_photon_sphere(&h, re * 1.0001, rc * 0.9999), 3.0) < 1e-14,
            "Λ={l}"
        );
        // static radius: A′ = 0
        let rs = h.static_radius();
        let a: grkit_metric::real::Dual<f64> = h.a(grkit_metric::real::Dual::var(rs));
        assert!(a.d.abs() < 1e-15, "Λ={l}");
    }
    assert!(Kottler::new(1.0, 1.0 / 9.0 + 1e-9).horizons().0.is_nan());
}

#[test]
fn kottler_isco_and_its_disappearance() {
    for (id, l) in [("GRM-I06", 1e-4), ("GRM-I07", 5e-4)] {
        let h = Kottler::new(1.0, l);
        let r = isco(&h, true, 3.1, 7.4);
        let (_, v) = oracle(id);
        assert!(rel(r, v) < 1e-13, "{id}: {r} vs {v}");
        assert!(h.isco_residual(r).abs() < 1e-12 * r.powi(4));
    }
    // ISCO and outermost stable orbit merge at ΛM² = 36/15⁴ ≈ 7.111e-4, r = 15M/2
    let max_res = |l: f64| {
        (0..20000)
            .map(|i| Kottler::new(1.0, l).isco_residual(3.0 + 12.0 * i as f64 / 20000.0))
            .fold(f64::NEG_INFINITY, f64::max)
    };
    let lc = 36.0 / 15f64.powi(4);
    assert!(Kottler::new(1.0, lc).isco_residual(7.5).abs() < 1e-14);
    assert!(max_res(lc * 0.99) > 0.0 && max_res(lc * 1.01) < 0.0);
}

/// Light orbits in Kottler are Schwarzschild's: (dr/dφ)² = r⁴(1/b² + Λ/3)
/// − r² + 2Mr, so Λ only relabels the impact parameter. Two rays from the
/// same turning point sweep the same angle to r = 40M.
#[test]
fn kottler_light_orbits_are_schwarzschilds() {
    let r0 = 10.0;
    let x = [0.0, r0, HALF_PI, 0.0];
    let phi_at_40 = |l: f64| {
        let h = Kottler::new(1.0, l);
        let p = complete_momentum(&h, &x, &[f64::NAN, 0.0, 0.0, 10.0], 0, 0.0, -1.0);
        let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
        let first = trace(
            &h,
            y0,
            f64::INFINITY,
            tight(),
            |y| if y[1] > 40.0 { Some(1) } else { None },
            None,
        );
        hit(&h, y0, 1, 40.0, first.lambda, tight()).1[3]
    };
    let s = phi_at_40(0.0);
    for l in [1e-4, 1e-3] {
        assert!(
            (phi_at_40(l) - s).abs() < 1e-11,
            "Λ={l}: {} vs {s}",
            phi_at_40(l)
        );
    }
}

// ---------------------------------------------------------------- Ellis wormhole

#[test]
fn ellis_deflection_closed_form_quadrature_and_integration() {
    for id in oracle_ids("GRM-W") {
        let (p, v) = oracle(&id);
        let w = EllisWormhole::new(param(&p, "b0"));
        let b = param(&p, "b");
        assert!((w.deflection(b) - v).abs() < 1e-14, "{id} closed form");
        let d = equatorial_deflection(&w, b, 1e7, f64::NEG_INFINITY, tight());
        assert!(
            (d.alpha - v).abs() < 1e-11,
            "{id} integrated: {} vs {v}",
            d.alpha
        );
        assert!(d.trace.norm_drift < 1e-11);
    }
    // weak field: πk²/4 + 9πk⁴/64 + O(k⁶)
    let w = EllisWormhole::new(1.0);
    let pi = core::f64::consts::PI;
    for b in [100.0, 1000.0] {
        let k: f64 = 1.0 / b;
        assert!(
            (w.deflection(b) - (pi * k * k / 4.0 + 9.0 * pi * k.powi(4) / 64.0)).abs()
                < 2.0 * k.powi(6) + 1e-15
        );
    }
}

/// The throat l = 0 is the photon sphere; light with b > b₀ turns at
/// l₀ = √(b² − b₀²) and comes back; light with b < b₀ goes through to the
/// other side (l → −∞).
#[test]
fn ellis_throat_and_traversal() {
    let w = EllisWormhole::new(1.0);
    assert!(static_photon_sphere(&w, -5.0, 5.0).abs() < 1e-12);
    let start = |b: f64| {
        let x = [0.0, 1e3, HALF_PI, 0.0];
        let p = complete_momentum(&w, &x, &[-1.0, 0.0, 0.0, b], 1, 0.0, -1.0);
        [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]]
    };
    let mut lmin = f64::INFINITY;
    let tr = trace(
        &w,
        start(1.5),
        f64::INFINITY,
        tight(),
        |y| {
            lmin = lmin.min(y[1]);
            if y[1] > 1e3 && y[5] > 0.0 {
                Some(2)
            } else {
                None
            }
        },
        None,
    );
    assert_eq!(tr.stop, Stop::Event(2));
    // sampled at the integrator's steps, so within the step's quadratic error
    assert!((lmin - 1.25f64.sqrt()).abs() < 1e-5, "{lmin}");
    let tr = trace(
        &w,
        start(0.5),
        f64::INFINITY,
        tight(),
        |y| if y[1] < -1e3 { Some(1) } else { None },
        None,
    );
    assert_eq!(tr.stop, Stop::Event(1));
    assert!(tr.y[5] < 0.0 && tr.norm_drift < 1e-11);
}
