//! The SXS runs shipped as data: provenance, and the physics checks recomputed from the shipped files.

use grkit_methods::qnm::KerrQnm;
use grkit_methods::sxs::{husa_2016, SxsRun, RUNS};
use grkit_methods::{Kind, Method};

fn runs() -> Vec<SxsRun> {
    RUNS.iter().map(|id| SxsRun::shipped(id).unwrap()).collect()
}

fn rel(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]) / b[0].hypot(b[1])
}

/// Tagged as data, with the run's DOI and licence.
#[test]
fn tagged_as_data_with_provenance() {
    for r in runs() {
        let i = r.info();
        assert_eq!(i.kind, Kind::Data);
        let s = i.source.as_ref().unwrap();
        assert_eq!(s.dataset, r.id);
        assert!(s.doi.starts_with("10.5281/zenodo."));
        assert_eq!(s.licence, "CC-BY-4.0");
        assert!(i.to_json().contains(&format!("\"dataset\":\"{}\"", r.id)));
    }
}

/// Remnant spin against Husa et al. 2016 (RMS 6.8e-3): 2e-6 off for equal masses without spin, 4.6e-3 for
/// SXS:BBH:0305; the two resolutions agree to 2e-5.
#[test]
fn remnant_spin_against_published_fit() {
    for r in runs() {
        let (a, _) = husa_2016(r.mass1, r.mass2, r.chi1_z, r.chi2_z);
        assert!(
            (a - r.checks.husa_final_spin).abs() < 1e-12,
            "{}: Rust and Python fits differ",
            r.id
        );
        assert!(
            (r.remnant_chi - a).abs() < 6.8e-3,
            "{}: {} vs fit {a}",
            r.id,
            r.remnant_chi
        );
        assert!((r.remnant_chi - r.checks.remnant_chi_lower).abs() < 5e-5);
        assert!((r.remnant_mass - r.checks.remnant_mass_lower).abs() < 5e-5);
    }
    let equal = SxsRun::shipped("SXS:BBH:0180").unwrap();
    let (a, _) = husa_2016(equal.mass1, equal.mass2, 0.0, 0.0);
    assert!((equal.remnant_chi - a).abs() < 1e-5);
}

/// Energy from infinite separation, 1 − M_f (initial mass 1), against Husa et al. 2016 (RMS 4e-4).
#[test]
fn radiated_energy_against_published_fit() {
    for r in runs() {
        let (_, e) = husa_2016(r.mass1, r.mass2, r.chi1_z, r.chi2_z);
        let lost = r.mass1 + r.mass2 - r.remnant_mass;
        assert!((lost - e).abs() < 4e-4, "{}: {lost} vs fit {e}", r.id);
    }
}

/// Energy in the shipped waveform modes, recomputed from the downsampled files, against the import's value
/// from the full-resolution modes (to 0.1%); the shipped modes carry over 99.9% of the waveform's energy; and
/// the waveform's energy is below ADM energy − M_f by about 0.5–0.8%, the energy of the junk radiation and of
/// the inspiral before the reference time (expected sign; the size is not checked independently).
#[test]
fn radiated_energy_from_the_waveform() {
    for r in runs() {
        let e = r.energy_radiated();
        let c = &r.checks;
        assert!(
            (e / c.e_rad_kept_modes - 1.0).abs() < 1e-3,
            "{}: {e} vs {}",
            r.id,
            c.e_rad_kept_modes
        );
        assert!(c.e_rad_kept_modes / c.e_rad_waveform > 0.999);
        let short = 1.0 - c.e_rad_waveform / c.adm_minus_remnant;
        assert!((0.0..0.01).contains(&short), "{}: {short}", r.id);
        assert!((c.e_rad_waveform - c.e_rad_waveform_lower).abs() / c.e_rad_waveform < 3e-3);
    }
}

/// The (2,2) ringdown, fitted from the shipped samples, tends to the remnant's Kerr (2,2,0) quasi-normal mode
/// (GRKit's own Leaver solver; the import's qnm-package value agrees to 1e-12) as the fit starts later
/// (overtones die off): within 1.2e-3 from 25 M after the peak, closer than from 15 M.
#[test]
fn ringdown_is_the_remnants_kerr_mode() {
    for r in runs() {
        let k = KerrQnm { l: 2, m: 2, n: 0 }.at(r.remnant_chi).unwrap();
        let q = [k.omega[0] / r.remnant_mass, k.omega[1] / r.remnant_mass];
        assert!(
            rel(q, r.checks.qnm_220) < 1e-12,
            "{}: GRKit vs qnm package",
            r.id
        );
        let e15 = rel(r.ringdown_fit(15.0, 70.0), q);
        let e25 = rel(r.ringdown_fit(25.0, 70.0), q);
        assert!(e25 < 1.2e-3 && e25 < 0.5 * e15, "{}: {e15} {e25}", r.id);
        let py = r
            .checks
            .ringdown_fits
            .iter()
            .find(|(t, _)| *t == 25.0)
            .unwrap()
            .1;
        assert!(
            rel(r.ringdown_fit(25.0, 70.0), py) < 2e-4,
            "{}: shipped vs full-resolution fit",
            r.id
        );
    }
}

/// The kick: SXS:BBH:0305's remnant velocity from the waveform's momentum flux matches the metadata's in size
/// (to 1e-3) and direction (within 3°); the equal-mass run has none (below 1e-7).
#[test]
fn kick_from_the_waveform() {
    let r = SxsRun::shipped("SXS:BBH:0305").unwrap();
    let (k, v) = (r.checks.kick_from_waveform, r.remnant_velocity);
    let n = |a: [f64; 3]| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    assert!((n(k) / n(v) - 1.0).abs() < 1e-3);
    let cos = (k[0] * v[0] + k[1] * v[1] + k[2] * v[2]) / (n(k) * n(v));
    assert!(
        cos > (3.0f64).to_radians().cos(),
        "angle {}",
        cos.acos().to_degrees()
    );
    let e = SxsRun::shipped("SXS:BBH:0180").unwrap();
    assert!(n(e.remnant_velocity) < 1e-7 && n(e.checks.kick_from_waveform) < 1e-7);
}

/// Modes: samples reproduced exactly, symmetry for negative m, downsampling error small for the main modes.
#[test]
fn modes_and_horizons() {
    for r in runs() {
        let m22 = r.mode(2, 2).unwrap();
        let k = m22.t.len() / 2;
        let h = r.strain(2, 2, m22.t[k]).unwrap();
        assert!((h[0].hypot(h[1]) - m22.amp[k]).abs() < 1e-15);
        let hm = r.strain(2, -2, m22.t[k]).unwrap();
        assert_eq!(hm, [h[0], -h[1]]);
        for (name, e) in &r.checks.interpolation_error {
            if name == "22" {
                assert!(*e < 1e-4, "{}: {e}", r.id);
            }
        }
        // Horizons: masses at the start, merger, remnant mass on the common horizon.
        let a = &r.horizons[0];
        let c = r.horizons.iter().find(|h| h.name == "AhC").unwrap();
        assert!((a.mass[0] - r.mass1).abs() < 1e-6 && a.t[0] >= r.reference_time - 1e-9);
        assert!((c.t[0] - r.common_horizon_time).abs() < 1.0);
        // The metadata quote the remnant at a relaxed time before the end of the run; it drifts by about 2e-6.
        assert!((c.mass.last().unwrap() - r.remnant_mass).abs() < 1e-5);
        assert!((c.chi_z.last().unwrap() - r.remnant_chi).abs() < 1e-5);
        let b = r.horizons.iter().find(|h| h.name == "AhB").unwrap();
        let d0 = {
            let (p, q) = (a.centre(a.t[0]), b.centre(b.t[0]));
            ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2)).sqrt()
        };
        let te = *a.t.last().unwrap();
        let d1 = {
            let (p, q) = (a.centre(te), b.centre(te));
            ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2)).sqrt()
        };
        assert!(d0 > 10.0 && d1 < 3.0 && d1 < d0, "{}: {d0} {d1}", r.id);
    }
}
