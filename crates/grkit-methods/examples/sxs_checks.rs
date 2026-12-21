//! Prints the checks on the shipped SXS runs (docs/methods.md, section 6).
//! `cargo run --release -p grkit-methods --example sxs_checks`
use grkit_methods::sxs::{husa_2016, SxsRun, RUNS};

fn main() {
    for id in RUNS {
        let r = SxsRun::shipped(id).unwrap();
        let c = &r.checks;
        let (a, e) = husa_2016(r.mass1, r.mass2, r.chi1_z, r.chi2_z);
        println!(
            "\n## {} ({} vs {}, {}): q = {:.4}, χ1 = {:.3}, χ2 = {:.3}, {:.1} orbits",
            r.id,
            r.level,
            r.comparison_level,
            r.doi,
            r.mass1 / r.mass2,
            r.chi1_z,
            r.chi2_z,
            r.orbits
        );
        println!(
            "remnant χ {:.6} (lower {:.6}); Husa fit {:.6}; diff {:.1e}",
            r.remnant_chi,
            c.remnant_chi_lower,
            a,
            r.remnant_chi - a
        );
        println!(
            "1 − M_f {:.6}; Husa E_rad {:.6}; diff {:.1e}",
            r.mass1 + r.mass2 - r.remnant_mass,
            e,
            r.mass1 + r.mass2 - r.remnant_mass - e
        );
        println!("E_rad waveform (ℓ ≤ 8) {:.6} (lower {:.6}); shipped modes {:.6} (Rust {:.6}); ADM − M_f {:.6}", c.e_rad_waveform, c.e_rad_waveform_lower, c.e_rad_kept_modes, r.energy_radiated(), c.adm_minus_remnant);
        println!(
            "kick: waveform {:?}, metadata {:?}",
            c.kick_from_waveform, r.remnant_velocity
        );
        let q = c.qnm_220;
        println!("QNM 220 Mω = {:.6} {:+.6}i", q[0], q[1]);
        for t0 in [10.0, 15.0, 20.0, 25.0, 30.0] {
            let f = r.ringdown_fit(t0, 70.0);
            println!(
                "  fit from t_peak + {t0}: {:.6} {:+.6}i, rel diff {:.2e}",
                f[0],
                f[1],
                (f[0] - q[0]).hypot(f[1] - q[1]) / q[0].hypot(q[1])
            );
        }
        println!(
            "downsampling error (rel. to mode peak): {:?}",
            c.interpolation_error
        );
    }
}
