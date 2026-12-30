//! Kerr (and the a → 0 Schwarzschild limit): horizons, photon orbits, ISCO,
//! light deflection, the shadow edge, conservation of E, L, 𝒬, Mino-time
//! orbits, and horizon crossing in Kerr–Schild coordinates.

#![allow(clippy::needless_range_loop)]

mod common;
use common::*;
use grkit_metric::circular::{energy_momentum, isco, photon_impact, photon_orbit};
use grkit_metric::geodesic::{equatorial_deflection, trace};
use grkit_metric::kerr_schild::bl_to_ks;
use grkit_metric::metric::{complete_momentum, norm_covector, Metric};
use grkit_metric::ode::Stop;
use grkit_metric::*;

const SPINS: [f64; 5] = [0.0, 0.3, 0.7, 0.9, 0.998];

#[test]
fn horizons_and_ergosurface() {
    for a in SPINS {
        let h = KerrNewman::kerr(1.0, a);
        let (rp, rm) = h.horizons();
        assert!(h.delta(rp).abs() < 1e-14 && h.delta(rm).abs() < 1e-14);
        // g_tt = 0 on the ergosurface; it touches the horizon at the poles
        for th in [0.0, 0.4, 1.1, core::f64::consts::FRAC_PI_2] {
            let re = h.ergosurface(th);
            let g: [[f64; 4]; 4] = h.components(&[0.0, re, th, 0.0]);
            assert!(g[0][0].abs() < 1e-14, "a={a} th={th}");
        }
        assert!((h.ergosurface(0.0) - rp).abs() < 1e-15);
        assert!((h.ergosurface(core::f64::consts::FRAC_PI_2) - 2.0).abs() < 1e-15);
    }
    assert!(KerrNewman::kerr(1.0, 1.01).horizons().0.is_nan());
}

/// The circular-orbit finder works from the metric alone (duals); the
/// closed forms are Bardeen, Press & Teukolsky (1972).
#[test]
fn photon_orbits_and_isco_match_bpt() {
    for a in SPINS {
        let h = KerrNewman::kerr(1.0, a);
        let rp = h.horizons().0;
        for pro in [true, false] {
            let rph = photon_orbit(&h, pro, rp * 1.0001, 10.0);
            assert!(
                rel(rph, h.photon_orbit_kerr(pro)) < 1e-14,
                "a={a} pro={pro}: {rph} vs {}",
                h.photon_orbit_kerr(pro)
            );
            let ri = isco(&h, pro, rph * 1.001, 20.0);
            assert!(
                rel(ri, h.isco_kerr(pro)) < 1e-12,
                "a={a} pro={pro}: {ri} vs {}",
                h.isco_kerr(pro)
            );
            // At a = 0.998 the prograde ISCO is so near the photon orbit that rounding in E alone reaches 3.3e-14 over
            // the 400 floats round it, so there the check cannot ask for 1e-14 whichever of them the search returns.
            let tol = if pro && a > 0.99 { 5e-14 } else { 1e-14 };
            for r in [ri, 1.3 * ri, 10.0 * ri] {
                assert!(
                    rel(
                        energy_momentum(&h, r, pro).0,
                        h.circular_energy_kerr(r, pro)
                    ) < tol
                );
            }
        }
    }
    // A hole that spins in −φ: `prograde` still means an orbit in +φ, in every closed form as in `circular`, so the two
    // sides are those of the mirrored hole, swapped.
    for a in SPINS {
        let (h, mirror) = (KerrNewman::kerr(1.0, -a), KerrNewman::kerr(1.0, a));
        for pro in [true, false] {
            let ri = isco(&h, pro, h.photon_orbit_kerr(pro) * 1.001, 20.0);
            assert!(
                rel(h.isco_kerr(pro), ri) < 1e-12,
                "a={} pro={pro}: {} vs {ri}",
                -a,
                h.isco_kerr(pro)
            );
            assert_eq!(h.isco_kerr(pro), mirror.isco_kerr(!pro));
            assert_eq!(h.photon_orbit_kerr(pro), mirror.photon_orbit_kerr(!pro));
        }
    }
    // a → 0: Schwarzschild's 3M, 6M and 3√3 M
    let s = KerrNewman::kerr(1.0, 0.0);
    assert!(rel(photon_orbit(&s, true, 2.1, 10.0), 3.0) < 1e-15);
    assert!(rel(isco(&s, true, 3.1, 20.0), 6.0) < 1e-14);
    assert!(rel(photon_impact(&s, 3.0, true), 27f64.sqrt()) < 1e-15);
    // extremal limit, prograde ISCO → M
    assert!(KerrNewman::kerr(1.0, 1.0).isco_kerr(true) == 1.0);
    for id in ["GRM-I04", "GRM-I05"] {
        let (p, v) = oracle(id);
        let h = KerrNewman::kerr(1.0, param(&p, "a"));
        assert!(
            rel(h.isco_kerr(param(&p, "prograde") == 1.0), v) < 1e-14,
            "{id}"
        );
    }
}

/// Exact equatorial deflection, integrated, against 40-digit quadrature of
/// the orbit integral (oracle rows GRM-D01..D21; a = 0 is Schwarzschild).
#[test]
fn equatorial_deflection_matches_quadrature() {
    for id in oracle_ids("GRM-D") {
        let (p, v) = oracle(&id);
        if param(&p, "q") != 0.0 {
            continue;
        }
        let h = KerrNewman::kerr(1.0, param(&p, "a"));
        let d = equatorial_deflection(&h, param(&p, "b"), 1e8, 1.5, tight());
        assert!(!d.captured);
        assert!(
            (d.alpha - v).abs() < 2e-11 * v.max(0.1),
            "{id}: {} vs {v} (diff {:e})",
            d.alpha,
            d.alpha - v
        );
        assert!(
            d.trace.norm_drift < 1e-10,
            "{id} null drift {}",
            d.trace.norm_drift
        );
    }
}

/// Weak-field series for equatorial Kerr (Sereno & De Luca 2006;
/// Aazami, Keeton & Petters 2011), s = +1 prograde:
/// α = 4M/b + (15π/4 − 4sâ)(M/b)² + (128/3 − 10πsâ + 4â²)(M/b)³ + O(b⁻⁴).
/// At b = 1000 M the third-order term is ~4e-8 and the fourth ~2e-10, so
/// agreement to 1e-9 tests every term through third order.
#[test]
fn deflection_weak_field_series_through_third_order() {
    let pi = core::f64::consts::PI;
    for a in [0.0, 0.5, 0.99] {
        let h = KerrNewman::kerr(1.0, a);
        for s in [1.0, -1.0] {
            let b = 1000.0;
            let exact = equatorial_deflection(&h, s * b, 1e9, 1.5, tight()).alpha;
            let x = 1.0 / b;
            let series = 4.0 * x
                + (15.0 * pi / 4.0 - 4.0 * s * a) * x * x
                + (128.0 / 3.0 - 10.0 * pi * s * a + 4.0 * a * a) * x * x * x;
            assert!(
                (exact - series).abs() < 1e-9,
                "a={a} s={s}: exact {exact} series {series} diff {:e}",
                exact - series
            );
        }
    }
}

/// Light just inside the critical impact parameter of the equatorial photon
/// orbit is captured; just outside, it escapes.
#[test]
fn capture_threshold_is_the_photon_orbit() {
    for a in [0.0, 0.9] {
        let h = KerrNewman::kerr(1.0, a);
        for pro in [true, false] {
            let bc = photon_impact(&h, h.photon_orbit_kerr(pro), pro);
            assert!(if pro { bc > 0.0 } else { bc < 0.0 });
            let rp = h.horizons().0;
            let inside = equatorial_deflection(&h, bc * (1.0 - 1e-6), 1e3, rp * 1.01, tight());
            let outside = equatorial_deflection(&h, bc * (1.0 + 1e-6), 1e3, rp * 1.01, tight());
            assert!(inside.captured, "a={a} pro={pro}");
            assert!(
                !outside.captured && outside.alpha > 2.0 * core::f64::consts::PI,
                "a={a} pro={pro}: {}",
                outside.alpha
            );
        }
    }
    assert!(
        rel(
            photon_impact(&KerrNewman::kerr(1.0, 0.0), 3.0, true),
            27f64.sqrt()
        ) < 1e-15
    );
}

/// Bardeen's shadow edge (spherical photon orbits): rays a hair inside the
/// curve fall in, a hair outside escape. Traced from a far observer with
/// the constants ξ = −α sinθ_o, η = β² + (α² − a²) cos²θ_o.
#[test]
fn shadow_edge_separates_capture_from_escape() {
    let a = 0.9;
    let h = KerrNewman::kerr(1.0, a);
    let rp = h.horizons().0;
    let (r_pro, r_ret) = (h.photon_orbit_kerr(true), h.photon_orbit_kerr(false));
    // Bardeen's explicit Kerr formulae agree with the general double-root ones
    for r in [r_pro, 2.5, 3.0, r_ret] {
        let (xi, eta) = h.spherical_photon_constants(r);
        let xb = (r * r * (3.0 - r) - a * a * (r + 1.0)) / (a * (r - 1.0));
        let eb = r.powi(3) * (4.0 * a * a - r * (r - 3.0).powi(2)) / (a * a * (r - 1.0).powi(2));
        assert!(
            (xi - xb).abs() < 1e-12 * xb.abs().max(1.0)
                && (eta - eb).abs() < 1e-11 * eb.abs().max(1.0)
        );
    }
    for th_o in [core::f64::consts::FRAC_PI_2, 1.0] {
        let s = th_o.sin();
        let pts: Vec<(f64, f64)> = (0..=40)
            .map(|i| h.shadow_point(r_pro + (r_ret - r_pro) * i as f64 / 40.0, th_o))
            .filter(|p| p.1.is_finite())
            .collect();
        assert!(pts.len() > 20);
        let ac = pts.iter().map(|p| p.0).fold(f64::NAN, f64::min) * 0.5
            + pts.iter().map(|p| p.0).fold(f64::NAN, f64::max) * 0.5;
        for &(al, be) in pts.iter().step_by(4) {
            for (scale, want_capture) in [(1.0 - 2e-3, true), (1.0 + 2e-3, false)] {
                let (al2, be2) = (ac + scale * (al - ac), scale * be);
                let xi = -al2 * s;
                let ro = 2e3;
                let x = [0.0, ro, th_o, 0.0];
                let pth = be2; // Θ(θ_o) = β² by construction of η
                let p = complete_momentum(&h, &x, &[-1.0, 0.0, pth, xi], 1, 0.0, -1.0);
                let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
                let tr = trace(
                    &h,
                    y0,
                    f64::INFINITY,
                    tight(),
                    |y| {
                        if y[1] < rp * 1.01 {
                            Some(1)
                        } else if y[1] > ro && y[5] > 0.0 {
                            Some(2)
                        } else {
                            None
                        }
                    },
                    None,
                );
                assert_eq!(
                    tr.stop,
                    Stop::Event(if want_capture { 1 } else { 2 }),
                    "θo={th_o} α={al} β={be} scale={scale}"
                );
            }
        }
    }
    // a → 0: a circle of radius 3√3 M (to O(a), the centre's shift)
    let a0 = 1e-6;
    let s0 = KerrNewman::kerr(1.0, a0);
    for r in [3.0 - 5e-7, 3.0, 3.0 + 5e-7] {
        let (al, be) = s0.shadow_point(r, core::f64::consts::FRAC_PI_2);
        assert!(
            ((al * al + be * be).sqrt() - 27f64.sqrt()).abs() < 5.0 * a0,
            "{al} {be}"
        );
    }
}

fn inclined_orbit(h: &KerrNewman) -> ([f64; 8], Constants) {
    let c = Constants {
        e: 0.96,
        l: 2.9,
        carter: 5.0,
        mu2: 1.0,
    };
    let x = [0.0, 12.0, core::f64::consts::FRAC_PI_2, 0.0];
    let p = complete_momentum(h, &x, &[-c.e, 0.0, c.carter.sqrt(), c.l], 1, 1.0, 1.0);
    ([x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]], c)
}

/// A bound, inclined, eccentric timelike orbit (a = 0.9, E = 0.96, L = 2.9,
/// 𝒬 = 5) integrated by Hamilton's equations for ~25 radial periods:
/// Carter's constant and the mass shell hold, and the turning points are
/// the roots of R(r) (oracle GRM-M02/M03).
#[test]
fn timelike_orbit_conserves_carter_and_turns_at_roots() {
    let h = KerrNewman::kerr(1.0, 0.9);
    let (y0, _) = inclined_orbit(&h);
    assert!(
        (h.carter(&[y0[0], y0[1], y0[2], y0[3]], &[y0[4], y0[5], y0[6], y0[7]]) - 5.0).abs()
            < 1e-13
    );
    let (mut rmin, mut rmax, mut thmin) = (f64::INFINITY, 0.0f64, 10.0f64);
    let carter = |x: &[f64; 4], p: &[f64; 4]| h.carter(x, p);
    let tr = trace(
        &h,
        y0,
        3000.0,
        tight(),
        |y| {
            rmin = rmin.min(y[1]);
            rmax = rmax.max(y[1]);
            thmin = thmin.min(y[2]);
            None
        },
        Some(&carter),
    );
    assert_eq!(tr.stop, Stop::End);
    assert!(tr.norm_drift < 1e-11, "mass shell drift {}", tr.norm_drift);
    assert!(tr.extra_drift < 1e-10, "Carter drift {}", tr.extra_drift);
    let (_, r1) = oracle("GRM-M02");
    let (_, r2) = oracle("GRM-M03");
    // sampled extrema sit within the step's quadratic error of the roots
    assert!(
        rel(rmax, r1) < 1e-6 && rel(rmin, r2) < 1e-6,
        "{rmax} {r1} {rmin} {r2}"
    );
    // polar turning point: Θ = 0 ⇔ 𝒬(1 − z) − a²(μ² − E²) z(1 − z) − L² z = 0, z = cos²θ
    let (a2b, l2): (f64, f64) = (0.81 * (1.0 - 0.96 * 0.96), 2.9 * 2.9);
    // a2b z² − (𝒬 + a2b + L²) z + 𝒬 = 0
    let bq: f64 = 5.0 + a2b + l2;
    let z: f64 = 2.0 * 5.0 / (bq + (bq * bq - 4.0 * a2b * 5.0).sqrt());
    assert!(
        rel(thmin, z.sqrt().acos()) < 1e-6,
        "{thmin} vs {}",
        z.sqrt().acos()
    );
}

/// Mino-time integration (E, L, 𝒬 built in) reproduces the radial Mino
/// period from quadrature (GRM-M01); and over one radial period the
/// Hamiltonian integration, run independently in proper time, lands on the
/// same t, r and φ.
#[test]
fn mino_period_and_hamiltonian_agree() {
    let h = KerrNewman::kerr(1.0, 0.9);
    let c = Constants {
        e: 0.96,
        l: 2.9,
        carter: 5.0,
        mu2: 1.0,
    };
    let (_, per) = oracle("GRM-M01");
    let (_, r1) = oracle("GRM-M02");
    let th0 = core::f64::consts::FRAC_PI_2;
    let y0 = [0.0, r1, th0, 0.0, 0.0, h.polar_potential(th0, &c).sqrt()];
    let mut drift = 0.0f64;
    let out = h.integrate_mino(
        y0,
        &c,
        per,
        tight(),
        |_| None,
        |_, y| {
            drift = drift.max((y[4] * y[4] - h.radial_potential(y[1], &c)).abs());
            drift = drift.max((y[5] * y[5] - h.polar_potential(y[2], &c)).abs());
        },
    );
    assert!(drift < 1e-9, "Mino constraint drift {drift}");
    // after exactly one period r is back at the apoapsis: dr/dλ ≈ R'(r1)/2 · δλ
    let rp: f64 = h.radial_potential(grkit_metric::real::Dual::var(r1), &c).d;
    let dlam = out.y[4] / (0.5 * rp);
    assert!(dlam.abs() < 1e-9 * per, "period mismatch {dlam:e}");
    assert!((out.y[1] - r1).abs() < 1e-10);
    // Hamiltonian, from the same point (p_r = 0, p_θ = +√Θ), to the same t
    let x = [0.0, r1, th0, 0.0];
    let p = complete_momentum(&h, &x, &[-c.e, 0.0, f64::NAN, c.l], 2, 1.0, 1.0);
    let p = [p[0], 0.0, p[2], p[3]];
    assert!(rel(p[2], y0[5]) < 1e-9, "p_θ {} vs √Θ {}", p[2], y0[5]);
    let yh = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
    let t_end = out.y[0];
    let (_, yf) = hit(&h, yh, 0, t_end, t_end / 1.1, tight());
    assert!((yf[1] - r1).abs() < 1e-7, "r: {} vs {r1}", yf[1]);
    assert!(
        (yf[3] - out.y[3]).abs() < 1e-8,
        "φ: {} vs {}",
        yf[3],
        out.y[3]
    );
    assert!(
        (yf[2] - out.y[2]).abs() < 1e-8,
        "θ: {} vs {}",
        yf[2],
        out.y[2]
    );
}

/// A body falls from r = 8 through the event horizon in (ingoing)
/// Kerr–Schild coordinates and on to halfway to the inner horizon.
/// (Further in, a body like this one crosses r₋ and turns just inside. On
/// its way back out its covariant momentum diverges at r₋, since ingoing
/// coordinates do not cover that branch. The test stops short of all this;
/// `grkit-bridges/tests/inner.rs` follows it.) The mass shell and L_z hold all the way in, and the proper
/// time to reach r = 3 equals the Boyer–Lindquist value (proper time is
/// coordinate-free, so this checks the chart and the map).
#[test]
fn kerr_schild_carries_a_body_through_the_horizon() {
    let (m, a) = (1.0, 0.9);
    let bl = KerrNewman::kerr(m, a);
    let ks = KerrSchild::kerr(m, a);
    let (rp, rm) = bl.horizons();
    let xb = [0.0, 8.0, 1.1, 0.3];
    let pb = complete_momentum(&bl, &xb, &[-0.97, 0.0, 0.4, 1.2], 1, 1.0, -1.0);
    let (xk, j) = bl_to_ks(&bl, &xb);
    // p_BL = Jᵀ p_KS  ⇒  solve for p_KS
    let jt = [
        [j[0][0], j[1][0], j[2][0], j[3][0]],
        [j[0][1], j[1][1], j[2][1], j[3][1]],
        [j[0][2], j[1][2], j[2][2], j[3][2]],
        [j[0][3], j[1][3], j[2][3], j[3][3]],
    ];
    let inv = grkit_metric::metric::inverse(&jt);
    let mut pk = [0.0; 4];
    for i in 0..4 {
        for k in 0..4 {
            pk[i] += inv[i][k] * pb[k];
        }
    }
    assert!((norm_covector(&ks, &xk, &pk) + 1.0).abs() < 1e-12);
    assert!((KerrSchild::lz(&xk, &pk) - pb[3]).abs() < 1e-12 && (pk[0] - pb[0]).abs() < 1e-13);
    let yb = [xb[0], xb[1], xb[2], xb[3], pb[0], pb[1], pb[2], pb[3]];
    let yk = [xk[0], xk[1], xk[2], xk[3], pk[0], pk[1], pk[2], pk[3]];
    // proper time to r = 3 in each chart
    let (tau_b, _) = hit(&bl, yb, 1, 3.0, 5.0, tight());
    let ks_r = |y: &[f64; 8]| ks.radius(&[y[0], y[1], y[2], y[3]]);
    let mut lo = 0.0;
    let mut hi = tau_b * 1.5;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if ks_r(&state_at(&ks, yk, mid, tight())) > 3.0 {
            lo = mid
        } else {
            hi = mid
        }
    }
    assert!(
        rel(0.5 * (lo + hi), tau_b) < 1e-9,
        "τ BL {tau_b} vs KS {}",
        0.5 * (lo + hi)
    );
    // and on through the event horizon
    let lz0 = KerrSchild::lz(&xk, &pk);
    let mut lz_drift = 0.0f64;
    let mut rmin = f64::INFINITY;
    let tr = trace(
        &ks,
        yk,
        f64::INFINITY,
        tight(),
        |y| {
            let r = ks_r(y);
            rmin = rmin.min(r);
            lz_drift = lz_drift.max(
                (KerrSchild::lz(&[y[0], y[1], y[2], y[3]], &[y[4], y[5], y[6], y[7]]) - lz0).abs(),
            );
            if r < 0.5 * (rp + rm) {
                Some(1)
            } else {
                None
            }
        },
        None,
    );
    assert_eq!(tr.stop, Stop::Event(1), "{:?}", tr.stop);
    assert!(rmin < rp);
    assert!(tr.norm_drift < 1e-9, "norm drift {}", tr.norm_drift);
    assert!(lz_drift < 1e-9, "Lz drift {lz_drift}");
}

/// Cross-check with the Schwarzschild lensing crate's own oracle
/// (`oracle/oracle.csv` at the workspace root, made independently): Kerr at
/// a = 0 must give its exact deflections, down to b = 5.3 M, just outside
/// the critical 3√3 M.
#[test]
fn a_zero_matches_the_schwarzschild_lensing_oracle() {
    let table = include_str!("../../../oracle/oracle.csv");
    let h = KerrNewman::kerr(1.0, 0.0);
    let mut n = 0;
    for line in table.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.split(',').collect();
        if f.len() < 7 || f[1] != "deflection" || !f[2].starts_with("b=") || f[2].contains('(') {
            continue;
        }
        let (b, v): (f64, f64) = (f[3].parse().unwrap(), f[6].parse().unwrap());
        let d = equatorial_deflection(&h, b, 1e8, 1.5, tight());
        // absolute floor: φ is integrated to ~1e-13 relative and α = Δφ − π + …
        assert!(
            (d.alpha - v).abs() < 1e-10 * v + 3e-12,
            "b={b}: {} vs {v}",
            d.alpha
        );
        n += 1;
    }
    assert!(n >= 5, "only {n} rows");
}

// The x coefficient of the inverse metric vanishes at the regular
// Schwarzschild horizon in Cartesian Kerr–Schild coordinates.
#[test]
fn complete_momentum_linear_at_kerr_schild_horizon() {
    let m = KerrSchild::kerr(1.0, 0.0);
    let x = [0.0, 2.0, 0.0, 0.0];
    assert_eq!(m.inverse_components(&x)[1][1], 0.0);
    for sign in [-1.0, 1.0] {
        let p = complete_momentum(&m, &x, &[-1.0, 0.0, 0.0, 0.0], 1, 1.0, sign);
        assert_eq!(p[1], -0.5);
        assert!((norm_covector(&m, &x, &p) + 1.0).abs() < 1e-14);
        let none = complete_momentum(&m, &x, &[0.0; 4], 1, 1.0, sign);
        let any = complete_momentum(&m, &x, &[0.0; 4], 1, 0.0, sign);
        assert!(none[1].is_nan() && any[1].is_nan());
    }
    // On either side the quadratic has two roots; pick the finite branch.
    for (r, sign) in [(2.0 - 1e-6, 1.0), (2.0 + 1e-6, -1.0)] {
        let x = [0.0, r, 0.0, 0.0];
        let p = complete_momentum(&m, &x, &[-1.0, 0.0, 0.0, 0.0], 1, 1.0, sign);
        assert!((p[1] + 0.5).abs() < 1e-6);
        assert!((norm_covector(&m, &x, &p) + 1.0).abs() < 1e-14);
    }
}
