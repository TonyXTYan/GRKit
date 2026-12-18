//! The patch's closed forms, and the patch against exact Schwarzschild in the limits where both are known.

use grkit_match::{born_bend, dark_disc, delay_row, einstein_ring, patch_turning_sweep, Patch};
use grkit_schwarzschild::Schwarzschild;
use std::f64::consts::PI;

fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

#[test]
fn closed_forms_match_quadrature() {
    let p = Patch::new(1.0);
    for b in [2.5, 3.0, 6.0, 30.0, 1e3] {
        let t = p.turning_radius(b);
        for f in [1.0 + 1e-9, 1.01, 2.0, 50.0, 1e6] {
            let rho = t * f;
            let a = p.sweep_from_turning(b, rho);
            let q = p.sweep_from_turning_by_quadrature(b, rho);
            assert!(
                (a - q).abs() < 4e-15 * (1.0 + a),
                "b {b} ρ {rho}: {a} vs {q}"
            );
            // time: d(ct)/dρ = n dl/dρ = (ρ+2m)²/(ρ √((ρ+2m)² − b²)), integrated from the turning point with
            // ρ = ρ_t + w² (removes the end singularity)
            let qt = grkit_num::integrate(
                |w| {
                    let r = t + w * w;
                    let x = r + 2.0;
                    // X − b = ρ − ρ_t = w², so 2w X²/(ρ √((X − b)(X + b))) = 2X²/(ρ √(X + b))
                    2.0 * x * x / (r * (x + b).sqrt())
                },
                0.0,
                (rho - t).sqrt(),
                1e-14,
            )
            .0;
            let ct = p.time_from_turning(b, rho);
            assert!(rel(ct, qt) < 1e-13, "time b {b} ρ {rho}: {ct} vs {qt}");
        }
    }
    // deflection: both forms, and the series 4ε + 2πε² + (32/3)·0 … checked against the closed form
    for b in [2.1, 3.0, 10.0, 100.0] {
        let naive = 2.0 * b / (b * b - 4.0f64).sqrt() * (0.5 * PI + (2.0 / b).asin()) - PI;
        assert!(rel(p.deflection(b), naive) < 1e-14 * b);
        assert!(
            rel(
                p.deflection(b),
                2.0 * p.sweep_from_turning(b, f64::INFINITY) - PI
            ) < 1e-14 * b
        );
    }
    for b in [1e3, 1e4, 1e6] {
        let e: f64 = 1.0 / b;
        // b/√a = 1 + 2ε² + …, asin(2ε) = 2ε + (4/3)ε³ + …, so α_p = π(2ε²) + 2(1 + 2ε²)(2ε + (4/3)ε³) + …
        // = 4ε + 2πε² + (8 + 8/3)ε³ = 4ε + 2πε² + (32/3)ε³
        let series = 4.0 * e + 2.0 * PI * e * e + 32.0 / 3.0 * e.powi(3);
        assert!(
            (p.deflection(b) - series).abs() < 100.0 * e.powi(4) + 1e-16 * series,
            "b {b}"
        );
    }
}

/// Patch and GR agree to first order in `m/b` and differ at second: GR's `15π/4` against the patch's `2π`.
#[test]
fn patch_is_gr_at_first_order() {
    let p = Patch::new(1.0);
    let s = Schwarzschild::new(1.0);
    for b in [1e3, 1e4, 1e5] {
        let e = 1.0 / b;
        let d = s.deflection(b) - p.deflection(b);
        assert!(rel(d, 7.0 * PI / 4.0 * e * e) < 40.0 * e, "b {b}: {d:e}");
    }
    // the isotropic index of Schwarzschild, (1 + h)³/(1 − h) with h = m/2ρ, is 1 + 4h + 7h² + O(h³): it and
    // the patch's differ at second order by (7/4)m²/ρ²
    for rho in [10.0, 1e3] {
        let n = s.isotropic_index(rho);
        assert!(
            rel(n - p.index(rho), 1.75 / (rho * rho)) < 2.0 / rho,
            "ρ {rho}"
        );
    }
}

/// The demo's closest-approach rule `r_min = b_s(1 + 2m/D) − 2m` (eye at `D`, straight-line `b_s = D sin θ`) is
/// the patch's conserved `(ρ + 2m) sin ψ`, and its capture `b < R + 2m` is the patch's.
#[test]
fn demo_rules_are_the_patch() {
    let p = Patch::new(1.0);
    for (d, theta) in [(50.0, 0.3), (1e3, 0.01)] {
        let bs: f64 = d * libm::sin(theta);
        let b = p.impact_parameter(d, libm::sin(theta));
        assert!(rel(p.turning_radius(b), bs * (1.0 + 2.0 / d) - 2.0) < 1e-15);
    }
    assert_eq!(p.capture_impact_parameter(10.0), 12.0);
}

/// Einstein rings: all three tend to `√(4m/ρ_o)`; the patch and GR differ at relative `O(√(m/ρ_o))`.
#[test]
fn rings() {
    for rho in [1e4f64, 1e6, 1e8] {
        let (gr, patch, born) = einstein_ring(1.0, rho);
        let lead = (4.0 / rho).sqrt();
        assert!(
            rel(gr, lead) < 3.0 * lead
                && rel(patch, lead) < 3.0 * lead
                && rel(born, lead) < 3.0 * lead
        );
        assert!(
            gr > patch,
            "GR bends more, so its ring is wider: {gr} {patch}"
        );
    }
}

/// Delays between fixed endpoints. The patch's traced ray tracks GR to second order; the first-order chord
/// formula misses the second-order term at fixed endpoints (Teyssandier & Le Poncin-Lafitte 2008, β = γ = 1)
/// `(m²R/(ρ_e ρ_r))[(15/4)θ/sin θ − 4/(1 + cos θ)]`, whose second part, `≈ −2m²R/b_s²` (chord `R`, chord impact
/// parameter `b_s`), is not small once `4mR/b_s² ~ 1`: once the bend moves the ray by its own distance from the
/// body over the path. Checked: chord formula plus that term matches GR to third order.
/// Also the bisection premise (turning-branch sweep falls as `b` grows).
#[test]
fn delays() {
    for (rho, b) in [(1e4, 1e3), (1e6, 1e4), (1e5, 1e3), (1e7, 1e4)] {
        let (dphi, exact, patch, first) = delay_row(1.0, rho, b);
        assert!(rel(patch, exact) < 1e-3, "patch {patch} exact {exact}");
        let chord = 2.0 * rho * (0.5 * dphi).sin();
        let bs = rho * (0.5 * dphi).cos();
        let half = (0.5 * dphi).cos();
        let second = chord / (rho * rho) * (3.75 * dphi / dphi.sin() - 2.0 / (half * half));
        let left = first + second - exact;
        println!(
            "ρ {rho} b {b}: exact {exact} first {first} second {second} left {left:e} 4mR/b_s² {}",
            4.0 * chord / (bs * bs)
        );
        // the expansion in 4mR/b_s² only converges while that is small; past it, only the traced rays hold
        if 4.0 * chord / (bs * bs) < 0.2 {
            assert!(
                left.abs() < 0.1 * (first - exact).abs(),
                "{exact} {first} {second}"
            );
        } else {
            assert!(
                rel(first, exact) > 1e-2,
                "the chord formula is off by more than 1% here"
            );
        }
    }
    let p = Patch::new(1.0);
    let mut last = f64::INFINITY;
    for i in 1..=200 {
        let b = 2.0 + 98.0 * i as f64 / 200.0;
        let f = patch_turning_sweep(&p, b, 100.0, 300.0);
        assert!(f < last);
        last = f;
    }
    let _ = born_bend;
}

/// The patch's form with the exact index is exact GR: with `n(ρ) = (1 + m/2ρ)³/(1 − m/2ρ)` (Schwarzschild's
/// isotropic index), Fermat rays in flat isotropic space and their optical time `∫ n dl` are Schwarzschild's
/// light rays and coordinate time, photon sphere and all. Derivation: `n ρ = r/√(1 − 2m/r)` and
/// `dρ/ρ = dr/(r√(1 − 2m/r))`, so `b dρ/(ρ√(n²ρ² − b²)) = b dr/(r²√(1 − b²(1 − 2m/r)/r²))`. Checked here by
/// tracing the isotropic Fermat integrals numerically against the exact sweep and time.
#[test]
fn exact_index_reproduces_gr() {
    let s = Schwarzschild::new(1.0);
    for (b, r) in [(5.3, 40.0), (6.0, 100.0), (10.0, 20.0), (100.0, 1e4)] {
        let rho_p = s.isotropic_radius(s.periapsis(b));
        let rho = s.isotropic_radius(r);
        let sweep = grkit_num::integrate(
            |w| {
                let x = rho_p + w * w;
                let nr = s.isotropic_index(x) * x;
                2.0 * w * b / (x * ((nr - b) * (nr + b)).sqrt())
            },
            0.0,
            (rho - rho_p).sqrt(),
            1e-13,
        )
        .0;
        let time = grkit_num::integrate(
            |w| {
                let x = rho_p + w * w;
                let n = s.isotropic_index(x);
                let nr = n * x;
                2.0 * w * n * nr / ((nr - b) * (nr + b)).sqrt()
            },
            0.0,
            (rho - rho_p).sqrt(),
            1e-13,
        )
        .0;
        assert!(
            rel(sweep, s.sweep_from_periapsis(b, r)) < 1e-8,
            "b {b}: sweep {sweep}"
        );
        assert!(
            rel(time, s.time_from_periapsis(b, r)) < 1e-8,
            "b {b}: time {time}"
        );
    }
}

#[test]
fn dark_disc_inside_photon_sphere_and_domain() {
    let s = Schwarzschild::new(1.0);
    let bc = s.critical_impact_parameter();
    // Inside the photon sphere (2m < r_o < 3m) the black hole shadow covers > π/2 of the sky: π − asin(...)
    for &r_o in &[2.01f64, 2.5, 2.999] {
        let rho_o = s.isotropic_radius(r_o);
        let (gr, patch) = dark_disc(1.0, rho_o, 0.0);
        let want = PI - (bc * s.static_rate(r_o) / r_o).asin();
        assert!(gr > 0.5 * PI && gr < PI, "r_o={r_o}: gr={gr}");
        assert!((gr - want).abs() < 1e-14, "r_o={r_o}: {gr} vs {want}");
        assert!(patch.is_finite() && patch > 0.0);
    }
    // Continuous across the photon sphere r_o = 3m (shadow fills half the sky, π/2)
    let rho_3 = s.isotropic_radius(3.0);
    let (gr_3, _) = dark_disc(1.0, rho_3, 0.0);
    assert!((gr_3 - 0.5 * PI).abs() < 1e-7, "r_o=3: {gr_3}");
    // Out of domain (at or inside horizon or surface): NaN
    assert!(dark_disc(1.0, 0.5, 0.0).0.is_nan());
    assert!(dark_disc(1.0, 0.5, 0.0).1.is_nan());
    let rho_4 = s.isotropic_radius(4.0);
    assert!(dark_disc(1.0, rho_4, 5.0).0.is_nan());
    assert!(dark_disc(1.0, rho_4, 5.0).1.is_nan());
}
