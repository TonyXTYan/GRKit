//! The comparison tables and plot data for docs/lensing-vs-patch.md: exact Schwarzschild light against SRKit's
//! gravity patch (index `1 + 2m/ρ`) and the demo's first-order (Born) bend. `m = 1`; lengths in units of `m`.
//!
//!     cargo run --release -p grkit-match --example compare -- docs/lensing-vs-patch
//!
//! writes `tables.md` (the tables in the write-up) and `deflection.csv`, `ring.csv` (dense, for the plot).

use grkit_match::{born_bend, dark_disc, delay_row, einstein_ring, Patch};
use grkit_num::bisect;
use grkit_schwarzschild::Schwarzschild;
use std::fmt::Write as _;
use std::fs;

fn pct(a: f64, exact: f64) -> String {
    if a.is_nan() || exact.is_nan() {
        return "n/a".into();
    }
    format!("{:+.3}%", 100.0 * (a - exact) / exact)
}

fn main() {
    let dir = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "docs/lensing-vs-patch".into());
    fs::create_dir_all(&dir).unwrap();
    let s = Schwarzschild::new(1.0);
    let p = Patch::new(1.0);
    let mut md = String::new();

    // A: bend from infinity to infinity at equal b
    writeln!(
        md,
        "### A. Bend of a ray from infinity, at equal impact parameter b\n"
    )
    .unwrap();
    writeln!(
        md,
        "| b/m | GR exact (rad) | patch exact (rad) | patch error | Born 4m/b error |"
    )
    .unwrap();
    writeln!(md, "|---:|---:|---:|---:|---:|").unwrap();
    for b in [
        3.0, 4.0, 5.0, 5.3, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0, 30.0, 50.0, 100.0, 300.0, 1e3, 1e4,
        1e5,
    ] {
        let g = s.deflection(b);
        let q = p.deflection(b);
        let gs = if g.is_nan() {
            "captured".to_string()
        } else {
            format!("{g:.6e}")
        };
        writeln!(
            md,
            "| {b} | {gs} | {q:.6e} | {} | {} |",
            pct(q, g),
            pct(4.0 / b, g)
        )
        .unwrap();
    }
    let err_p = |b: f64| (p.deflection(b) - s.deflection(b)) / s.deflection(b);
    let err_b = |b: f64| (4.0 / b - s.deflection(b)) / s.deflection(b);
    let b1p = bisect(|b| err_p(b) + 0.01, 6.0, 1e4, true);
    let b1b = bisect(|b| err_b(b) + 0.01, 6.0, 1e4, true);
    let b10p = bisect(|b| err_p(b) + 0.10, 5.3, 1e4, true);
    let b10b = bisect(|b| err_b(b) + 0.10, 5.3, 1e4, true);
    writeln!(md, "\nWithin 1% for b > {b1p:.1} m (patch) and b > {b1b:.1} m (Born); within 10% for b > {b10p:.2} m and b > {b10b:.2} m.\n").unwrap();

    // B: capture threshold
    writeln!(
        md,
        "### B. Capture threshold from far away, at equal isotropic surface radius\n"
    )
    .unwrap();
    writeln!(md, "| body | areal R/m | isotropic ρ_R/m | GR b_cap/m | patch ρ_R + 2m | patch error | error if the patch takes areal R |").unwrap();
    writeln!(md, "|---|---:|---:|---:|---:|---:|---:|").unwrap();
    let bodies: [(&str, f64); 11] = [
        ("hole", 2.0),
        ("", 2.5),
        ("demo star C", 2.667),
        ("", 3.0),
        ("", 4.0),
        ("", 5.0),
        ("demo star B", 10.0),
        ("demo star A", 24.0),
        ("", 100.0),
        ("", 1e3),
        ("Sun", 4.71e5),
    ];
    for (name, r) in bodies {
        let rho = if r > 2.0 { s.isotropic_radius(r) } else { 0.5 };
        let gr = if r > 3.0 {
            r / s.static_rate(r)
        } else {
            s.critical_impact_parameter()
        };
        let pc = p.capture_impact_parameter(rho);
        let label = name;
        let areal = if r > 2.0 {
            pct(r + 2.0, gr)
        } else {
            pct(2.0 + 2.0, gr)
        };
        writeln!(
            md,
            "| {label} | {r} | {rho:.4} | {gr:.4} | {pc:.4} | {} | {areal} |",
            pct(pc, gr)
        )
        .unwrap();
    }
    writeln!(md).unwrap();

    // C: delay between fixed endpoints on either side
    writeln!(md, "### C. Excess light time between two points at isotropic radius ρ on either side, the GR ray passing at b\n").unwrap();
    writeln!(md, "Excess = c t − Euclidean (isotropic) chord R. Chord formula = 4m artanh(R/(ρ_e + ρ_r)) (SRKit `shapiro_delay_between`, the demo's `shapiroLen`), on the straight chord, whose impact parameter is b_s. Rows where the GR ray bends round past the far side (swept azimuth ≥ π) are left out.\n").unwrap();
    writeln!(md, "| b/m | ρ/m | GR excess (m) | patch traced | patch error | chord formula | chord error | 4mR/b_s² |").unwrap();
    writeln!(md, "|---:|---:|---:|---:|---:|---:|---:|---:|").unwrap();
    for b in [10.0, 30.0, 100.0, 1e3] {
        for rho in [15.0, 30.0, 100.0, 300.0, 1e3, 3e3, 1e4, 1e5] {
            if b > 0.7 * rho {
                continue;
            }
            let (dphi, exact, patch, first) = delay_row(1.0, rho, b);
            // past dphi = π the ray has bent round so far that its chord passes the other side of the body:
            // a strong-lensing geometry, not a Shapiro delay; left out
            if dphi >= std::f64::consts::PI {
                continue;
            }
            let bs = rho * (0.5 * dphi).cos();
            let chord = 2.0 * rho * (0.5 * dphi).sin();
            writeln!(
                md,
                "| {b} | {rho} | {exact:.5} | {patch:.5} | {} | {first:.5} | {} | {:.3} |",
                pct(patch, exact),
                pct(first, exact),
                4.0 * chord / (bs * bs)
            )
            .unwrap();
        }
    }
    writeln!(md).unwrap();

    // D: what an observer near the body sees
    writeln!(
        md,
        "### D. Near field: an observer at isotropic radius ρ_o\n"
    )
    .unwrap();
    writeln!(md, "Einstein ring of a source at infinity straight behind the body (θ_E, the viewing angle from the body's centre), and the edge of the dark disc (a hole, and a body of areal radius 10m like the demo's star B).\n").unwrap();
    writeln!(md, "| ρ_o/m | GR θ_E (rad) | patch error | Born error | hole disc GR (rad) | patch error | R=10m disc GR | patch error |").unwrap();
    writeln!(md, "|---:|---:|---:|---:|---:|---:|---:|---:|").unwrap();
    for rho in [12.0, 20.0, 50.0, 100.0, 300.0, 1e3, 1e4, 1e6] {
        let (gr, patch, born) = einstein_ring(1.0, rho);
        let (hg, hp) = dark_disc(1.0, rho, 0.0);
        let (sg, sp) = dark_disc(1.0, rho, 10.0);
        let gs = if gr.is_nan() {
            "none".to_string()
        } else {
            format!("{gr:.5e}")
        };
        writeln!(
            md,
            "| {rho} | {gs} | {} | {} | {hg:.5} | {} | {sg:.5} | {} |",
            pct(patch, gr),
            pct(born, gr),
            pct(hp, hg),
            pct(sp, sg)
        )
        .unwrap();
    }
    let rerr = |rho: f64, k: usize| {
        let (g, pp, bb) = einstein_ring(1.0, rho);
        ((if k == 0 { pp } else { bb }) - g) / g
    };
    let r1p = bisect(
        |r: f64| rerr(libm::exp(r), 0) + 0.01,
        libm::log(30.0),
        libm::log(1e8),
        true,
    );
    let r1b = bisect(
        |r: f64| rerr(libm::exp(r), 1) + 0.01,
        libm::log(30.0),
        libm::log(1e8),
        true,
    );
    writeln!(
        md,
        "\nEinstein ring within 1% for ρ_o > {:.0} m (patch) and ρ_o > {:.0} m (Born).",
        libm::exp(r1p),
        libm::exp(r1b)
    )
    .unwrap();
    fs::write(format!("{dir}/tables.md"), &md).unwrap();
    print!("{md}");

    // dense data for the plot
    let mut csv = String::from("b_over_m,gr,patch,born\n");
    let mut b = 5.25f64;
    while b < 1e5 {
        writeln!(
            csv,
            "{b},{},{},{}",
            s.deflection(b),
            p.deflection(b),
            4.0 / b
        )
        .unwrap();
        b *= 1.03;
    }
    fs::write(format!("{dir}/deflection.csv"), csv).unwrap();
    let mut csv = String::from("rho_o_over_m,gr,patch,born,born_check\n");
    let mut rho = 10.0f64;
    while rho < 1e7 {
        let (g, pp, bb) = einstein_ring(1.0, rho);
        writeln!(csv, "{rho},{g},{pp},{bb},{}", born_bend(1.0, rho, bb) - bb).unwrap();
        rho *= 1.05;
    }
    fs::write(format!("{dir}/ring.csv"), csv).unwrap();
}
