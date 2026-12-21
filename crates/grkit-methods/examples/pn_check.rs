//! TaylorT4 against the SXS runs (docs/methods.md, section 7).
//! `cargo run --release -p grkit-methods --example pn_check`
use grkit_methods::pn::TaylorT4;
use grkit_methods::pn_match::{match_to_sxs, sxs_psi};
use grkit_methods::sxs::{SxsRun, RUNS};

fn main() {
    for id in RUNS {
        let r = SxsRun::shipped(id).unwrap();
        let t0 = r.reference_time + 100.0;
        let t1 = t0 + 1500.0;
        println!(
            "\n## {id}: window [{t0:.0}, {t1:.0}], ω22 there {:.4}–{:.4}",
            sxs_psi(&r, t0).1,
            sxs_psi(&r, t1).1
        );
        for order in [4, 5, 6, 7] {
            let m = TaylorT4 {
                m1: r.mass1,
                m2: r.mass2,
                chi1: r.chi1_z,
                chi2: r.chi2_z,
                order,
            };
            let mt = match_to_sxs(&m, &r, t0, t1);
            let mut line = format!("k={order}: window rms {:.1e}; Δψ at Mω22 =", mt.window_rms);
            for w in [0.06, 0.08, 0.1, 0.12, 0.15] {
                // first SXS time at which ω22 reaches w
                let md = r.mode(2, 2).unwrap();
                let t =
                    md.t.iter()
                        .copied()
                        .find(|&t| t > t1 && sxs_psi(&r, t).1 >= w);
                match t {
                    Some(t) if t < mt.t_end() => {
                        line += &format!(" {w}: {:+.3}", mt.dephasing(&r, t))
                    }
                    _ => line += &format!(" {w}: past PN end"),
                }
            }
            line += &format!("; PN ends at t − t_peak = {:.0}", mt.t_end() - r.t_peak);
            println!("{line}");
        }
    }
}
