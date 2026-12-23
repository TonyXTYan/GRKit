//! TaylorT4: the Newtonian limit, the SXS runs (matched early, compared late), and the binary metric fed by it.

use grkit_methods::binary::{vacuum_residual, SuperposedKerrSchild};
use grkit_methods::pn::TaylorT4;
use grkit_methods::pn_match::{match_to_sxs, sxs_psi};
use grkit_methods::sxs::SxsRun;
use grkit_methods::{Kind, Method};

/// At k = 0, x(t) = x₀ (1 − (256/5) ν x₀⁴ t/M)^{−1/4}: the integrator against the closed form.
#[test]
fn newtonian_limit_is_the_closed_form() {
    let m = TaylorT4 {
        m1: 0.6,
        m2: 0.4,
        chi1: 0.0,
        chi2: 0.0,
        order: 0,
    };
    let x0 = 0.05;
    let o = m.evolve(0.0, x0, 0.0, 0.15, 1e7);
    let nu = 0.24;
    for k in (0..o.t.len()).step_by(97) {
        let exact = x0 * (1.0 - 256.0 / 5.0 * nu * x0.powi(4) * o.t[k]).powf(-0.25);
        assert!(
            (o.x[k] / exact - 1.0).abs() < 1e-9,
            "t {}: {} vs {exact}",
            o.t[k],
            o.x[k]
        );
    }
    // Kepler at leading order: r → M/x.
    assert!((m.separation(1e-6) * 1e-6 - 1.0).abs() < 1e-5);
    assert_eq!(m.info().kind, Kind::Approximate);
}

fn dephasing_at(run: &SxsRun, order: u32, w: f64) -> f64 {
    let t0 = run.reference_time + 100.0;
    let m = TaylorT4 {
        m1: run.mass1,
        m2: run.mass2,
        chi1: run.chi1_z,
        chi2: run.chi2_z,
        order,
    };
    let mt = match_to_sxs(&m, run, t0, t0 + 1500.0);
    let md = run.mode(2, 2).unwrap();
    let t =
        md.t.iter()
            .copied()
            .find(|&t| t > t0 + 1500.0 && sxs_psi(run, t).1 >= w)
            .unwrap();
    assert!(t < mt.t_end());
    mt.dephasing(run, t)
}

/// Equal masses without spin (SXS:BBH:0180), matched over 1500 M early on: 3.5PN TaylorT4 stays within 0.03 rad
/// of the (2,2) phase up to Mω₂₂ = 0.12, as Boyle et al. 2008 found (< 0.05 rad over 30 cycles); 3PN and 2.5PN
/// are off by radians, also as known.
#[test]
fn t4_at_3_5pn_tracks_equal_mass_run() {
    let r = SxsRun::shipped("SXS:BBH:0180").unwrap();
    for w in [0.06, 0.08, 0.1, 0.12] {
        let d = dephasing_at(&r, 7, w);
        assert!(d.abs() < 0.03, "Mω {w}: {d}");
    }
    assert!(dephasing_at(&r, 6, 0.1).abs() > 1.0);
    assert!(dephasing_at(&r, 5, 0.1).abs() > 1.0);
}

/// SXS:BBH:0305 (q = 1.22, aligned spins): 3.5PN with spins to 2.5PN stays within 0.1 rad up to Mω₂₂ = 0.12.
#[test]
fn t4_tracks_spinning_run() {
    let r = SxsRun::shipped("SXS:BBH:0305").unwrap();
    for w in [0.06, 0.08, 0.1, 0.12] {
        let d = dephasing_at(&r, 7, w);
        assert!(d.abs() < 0.1, "Mω {w}: {d}");
    }
}

/// The binary metric fed by the PN orbit: centre of mass fixed, velocities equal to the derivative of position,
/// and the vacuum residual near a hole of the same size (within a factor 2) as for Kepler's circle at the same
/// separation (measured 0.016 against 0.023).
#[test]
fn pn_orbit_drives_the_binary_metric() {
    let model = TaylorT4 {
        m1: 0.55,
        m2: 0.45,
        chi1: 0.3,
        chi2: -0.4,
        order: 7,
    };
    let orbit = model.evolve(0.0, 0.04, 0.0, 1.0 / 6.0, 1e7);
    let bin = SuperposedKerrSchild::pn_pair(&model, &orbit, 100.0);
    let t = 100.0 + 0.5 * orbit.t.last().unwrap();
    let (z1, v1) = bin.holes[0].path.state(t);
    let (z2, _) = bin.holes[1].path.state(t);
    for i in 0..3 {
        assert!((0.55 * z1[i] + 0.45 * z2[i]).abs() < 1e-12);
    }
    let h = 1e-3;
    let (zp, _) = bin.holes[0].path.state(t + h);
    let (zm, _) = bin.holes[0].path.state(t - h);
    for i in 0..2 {
        assert!(((zp[i] - zm[i]) / (2.0 * h) - v1[i]).abs() < 1e-6);
    }
    let d = bin.separation(t);
    let kp = SuperposedKerrSchild::kepler_pair(0.55, 0.165, 0.45, -0.18, d, 0.0);
    let near = |b: &SuperposedKerrSchild, tt: f64| {
        let (z, _) = b.holes[0].path.state(tt);
        vacuum_residual(b, &[tt, z[0] + 3.0, z[1] + 2.0, 3.4641016151377544])
    };
    let (e_pn, e_k) = (near(&bin, t), near(&kp, 0.0));
    assert!((0.5..2.0).contains(&(e_pn / e_k)), "{e_pn} vs {e_k}");
    assert!(bin.holes[0].path.state(-1.0).0[0].is_nan());
}

/// a₄ against the binding energy and the flux it comes from (Bohé et al. 2015, eqs. 3.33 and 4.14, for black holes),
/// re-expanded: with E ∝ 1 + e₂x + e₃x^{3/2} + e₄x² and F ∝ 1 + f₂x + f₃x^{3/2} + f₄x², balance gives
/// a₄ = f₄ − 3e₄ − 2e₂(f₂ − 2e₂). The self-spin term (1/16) Σ (mᵢ/M)²χᵢ² is part of it.
#[test]
fn a4_holds_the_whole_leading_spin_spin_term() {
    for (m1, m2, chi1, chi2) in [
        (0.5f64, 0.5, 1.0, 1.0),
        (0.5, 0.5, 0.9, -0.9),
        (0.55, 0.45, 0.33, -0.44),
        (3.0, 0.4, 0.7, 0.2),
        (1.0, 2.0, 0.0, 0.0),
    ] {
        let t = m1 + m2;
        let (x1, x2) = (m1 / t, m2 / t);
        let (nu, d) = (x1 * x2, x1 - x2);
        let s = x1 * x1 * chi1 + x2 * x2 * chi2;
        let z = x2 * chi2 - x1 * chi1;
        let e2 = -0.75 - nu / 12.0;
        let e4 = -27.0 / 8.0 + 19.0 / 8.0 * nu - nu * nu / 24.0 - (2.0 * s + d * z).powi(2);
        let f2 = -1247.0 / 336.0 - 35.0 / 12.0 * nu;
        let f4 = -44711.0 / 9072.0
            + 9271.0 / 504.0 * nu
            + 65.0 / 18.0 * nu * nu
            + 8.0 * s * s
            + 8.0 * d * s * z
            + (33.0 / 16.0 - 8.0 * nu) * z * z;
        let want = f4 - 3.0 * e4 - 2.0 * e2 * (f2 - 2.0 * e2);
        let a = TaylorT4 {
            m1,
            m2,
            chi1,
            chi2,
            order: 7,
        }
        .coefficients(0.1);
        assert!((a[4] - want).abs() < 1e-13, "{} against {want}", a[4]);
    }
}
