//! GRKit's Schwarzschild rays against closed forms and limits that are derived independently of the code.
//! `m = 1` unless stated; lengths in units of `m`, times as `c·t`.

use grkit_num::{integrate, legendre_f, legendre_k};
use grkit_schwarzschild::{Fate, Schwarzschild};
use std::f64::consts::PI;

fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

/// Darwin (1959): with periapsis `P`, `Q = √((P − 2m)(P + 6m))`, `k² = (Q − P + 6m)/(2Q)`,
/// `sin²ζ = (Q − P + 2m)/(Q − P + 6m)`, `α = 4√(P/Q) [K(k) − F(ζ, k)] − π`. A different reduction of the same
/// integral (to Legendre form, not Carlson's), so agreement tests the root finding and the reduction.
#[test]
fn deflection_matches_darwin() {
    let s = Schwarzschild::new(1.0);
    for b in [5.25, 5.5, 6.0, 7.0, 10.0, 15.0, 19.0, 21.0, 50.0] {
        let p = s.periapsis(b);
        let q = ((p - 2.0) * (p + 6.0)).sqrt();
        let k2 = (q - p + 6.0) / (2.0 * q);
        let zeta = ((q - p + 2.0) / (q - p + 6.0)).sqrt().asin();
        let darwin = 4.0 * (p / q).sqrt() * (legendre_k(k2) - legendre_f(zeta, k2)) - PI;
        // Darwin's form subtracts π too, so it carries the same b/(4m) ULP of cancellation
        let tol = 4e-16 * (1.0 + b / 4.0) * 4.0;
        assert!(
            rel(s.deflection(b), darwin) < tol,
            "b {b}: {} vs {darwin}",
            s.deflection(b)
        );
    }
}

/// Weak field, `ε = m/b`: `α = 4ε + (15π/4)ε² + (128/3)ε³ + (3465π/64)ε⁴ + (3584/5)ε⁵ + (255255π/256)ε⁶ + O(ε⁷)`
/// (coefficients from the expansion of the integral, checked to 50 digits in mpmath; the next is ≈ 1.4e4).
#[test]
fn deflection_matches_weak_field_series() {
    let s = Schwarzschild::new(1.0);
    for b in [300.0, 1e3, 1e4, 1e5, 1e7, 1e10] {
        let e: f64 = 1.0 / b;
        let series = 4.0 * e
            + 15.0 * PI / 4.0 * e * e
            + 128.0 / 3.0 * e.powi(3)
            + 3465.0 * PI / 64.0 * e.powi(4)
            + 3584.0 / 5.0 * e.powi(5)
            + 255255.0 * PI / 256.0 * e.powi(6);
        let a = s.deflection(b);
        assert!(
            (a - series).abs() <= 2e4 * e.powi(7) + 4e-16 * a,
            "b {b}: {a:e} vs {series:e}"
        );
    }
}

/// Strong deflection (Bozza 2002): `α = −ln(b/b_c − 1) + ln[216(7 − 4√3)] − π + O(δ ln δ)`.
#[test]
fn deflection_diverges_logarithmically_at_the_photon_sphere() {
    let s = Schwarzschild::new(1.0);
    let bc = s.critical_impact_parameter();
    assert!(rel(bc, 27f64.sqrt()) < 1e-16);
    let bbar = (216.0 * (7.0 - 4.0 * 3f64.sqrt())).ln() - PI;
    for d in [1e-3f64, 1e-4, 1e-5, 1e-6, 1e-8] {
        let a = s.deflection(bc * (1.0 + d));
        let res = a - (-d.ln() + bbar);
        // the remainder is O(δ ln δ); the f64 rounding of b adds ~1e-16/δ
        assert!(
            res.abs() < 2.0 * d * (1.0 - d.ln()) + 4e-16 / d,
            "δ {d}: α {a}, remainder {res:e}"
        );
    }
    assert!(s.deflection(bc).is_nan() && s.deflection(bc * (1.0 - 1e-12)).is_nan());
}

/// The periapsis solves `G(r) = r³ − b²r + 2mb² = 0`, and its height above the photon sphere is computed
/// without cancellation. Near `b_c`: `G`, `∂G/∂r = 3r² − b²` both vanish at `(3m, 27m²)`, `∂²G/∂r² = 18m`,
/// `∂G/∂(b²) = −1`, so `9m h² = Δ(b²) = 54m² δ` and `h = r_p − 3m ≈ m √(6δ)`, `δ = b/b_c − 1`.
#[test]
fn periapsis() {
    let s = Schwarzschild::new(1.0);
    for b in [5.3, 6.0, 10.0, 1e3, 1e8] {
        let p = s.periapsis(b);
        let g = p * p * p - b * b * p + 2.0 * b * b;
        assert!(g.abs() < 8e-16 * b * b * p, "b {b}: residual {g:e}");
        assert!(rel(s.periapsis_above_photon_sphere(b), p - 3.0) < 1e-13);
    }
    let bc = s.critical_impact_parameter();
    for d in [1e-8, 1e-10, 1e-12] {
        let h = s.periapsis_above_photon_sphere(bc * (1.0 + d));
        // next order is relative O(√δ); the rounding of b to f64 adds ~1e-16/δ relative to h²
        assert!(
            rel(h, (6.0 * d).sqrt()) < 2.0 * d.sqrt() + 1e-16 / d,
            "δ {d}: {h:e}"
        );
    }
}

/// The closed-form sweep (Carlson `R_F`) against direct quadrature of `dφ/dr`, over a grid.
#[test]
fn sweep_closed_form_matches_quadrature() {
    let s = Schwarzschild::new(1.0);
    for b in [5.2, 5.3, 6.0, 10.0, 30.0, 300.0] {
        let p = s.periapsis(b);
        for f in [1.000001, 1.01, 1.5, 3.0, 100.0, 1e6] {
            let r = p * f;
            let a = s.sweep_from_periapsis(b, r);
            let q = s.sweep_from_periapsis_by_quadrature(b, r);
            assert!((a - q).abs() < 4e-15 * (1.0 + a), "b {b} r {r}: {a} vs {q}");
        }
    }
}

/// Weinberg (1972, §8.7) to first order in `m`, from periapsis `r₀` to `r`:
/// `c t = √(r² − r₀²) + 2m ln[(r + √(r² − r₀²))/r₀] + m √((r − r₀)/(r + r₀))`.
/// The remainder must be second order: shrinking `m` tenfold shrinks it a hundredfold.
#[test]
fn time_is_weinberg_at_first_order() {
    let r0 = 1.0;
    let r = 100.0;
    let remainder = |m: f64| {
        let s = Schwarzschild::new(m);
        let b = r0 / (1.0 - 2.0 * m / r0).sqrt();
        let w = (r * r - r0 * r0).sqrt();
        let first = w + 2.0 * m * ((r + w) / r0).ln() + m * ((r - r0) / (r + r0)).sqrt();
        s.time_from_periapsis(b, r) - first
    };
    let (a, b) = (remainder(1e-3), remainder(1e-4));
    assert!((a / b - 100.0).abs() < 2.0, "remainders {a:e}, {b:e}");
}

/// The coordinate time of a radial ray is closed: `c t = Δr + 2m ln((r₂ − 2m)/(r₁ − 2m))`.
#[test]
fn radial_time_and_sweep() {
    let s = Schwarzschild::new(1.0);
    for (r1, r2) in [(2.5, 3.0), (3.0, 100.0), (10.0, 1e6)] {
        let t = s.time_between(0.0, r1, r2);
        let closed = (r2 - r1) + 2.0 * ((r2 - 2.0) / (r1 - 2.0)).ln();
        assert!(rel(t, closed) < 2e-15, "{r1}..{r2}: {t} vs {closed}");
        assert_eq!(s.sweep_between(0.0, r1, r2), 0.0);
    }
    assert!(s.time_between(0.0, 2.0, 3.0).is_infinite());
}

/// Capture: from far away a ray is absorbed iff `b < max(b_c, R/√(1 − 2m/R))` (`R` the surface radius; a
/// hole's horizon counts as `R ≤ 3m`, where the photon sphere decides).
#[test]
fn capture_threshold() {
    let s = Schwarzschild::new(1.0);
    let r0: f64 = 1e8;
    for surface in [0.0f64, 2.0, 2.5, 3.0, 3.5, 4.0, 10.0, 1e3] {
        let bc = s.critical_impact_parameter();
        let edge = if surface > 3.0 {
            surface / (1.0 - 2.0 / surface).sqrt()
        } else {
            bc
        };
        for (k, absorbed) in [(1.0 - 1e-9, true), (1.0 + 1e-9, false)] {
            let b = edge * k;
            let sin_psi = b * (1.0 - 2.0 / r0).sqrt() / r0;
            let fate = s.launch(r0, sin_psi, -(1.0 - sin_psi * sin_psi).sqrt(), surface);
            assert_eq!(
                matches!(fate, Fate::Absorbed { .. }),
                absorbed,
                "R {surface} b {b}: {fate:?}"
            );
        }
    }
    // an outgoing ray always escapes, and an absorbed one sweeps what the quadrature says
    let s = Schwarzschild::new(1.0);
    assert!(matches!(
        s.launch(10.0, 0.5, 0.5, 0.0),
        Fate::Escapes { .. }
    ));
    if let Fate::Absorbed {
        b, radius, sweep, ..
    } = s.launch(10.0, 0.3, -(0.91f64).sqrt(), 0.0)
    {
        let q = integrate(
            |r| b / (r * r * (1.0 - b * b * (1.0 - 2.0 / r) / (r * r)).sqrt()),
            radius,
            10.0,
            1e-14,
        )
        .0;
        assert!(rel(sweep, q) < 1e-13);
    } else {
        panic!("should be absorbed")
    }
}

/// From inside the photon sphere: the fate, its sweep and its turning point against the orbit equation
/// `u'' = 3m u² − u` stepped by RK4 from the launch, which knows nothing of `b_c` or the roots.
#[test]
fn launches_from_inside_the_photon_sphere() {
    let s = Schwarzschild::new(1.0);
    let bc = s.critical_impact_parameter();
    let (mut out, mut back, mut down) = (0, 0, 0);
    for r0 in [2.01, 2.2, 2.5, 2.8, 2.99, 3.0] {
        for k in 1..60 {
            let psi = PI * k as f64 / 60.0;
            let (sin_psi, cos_psi) = psi.sin_cos();
            let b = s.impact_parameter(r0, sin_psi);
            if (b / bc - 1.0).abs() < 1e-3 {
                continue;
            }
            // (u, du/dφ) at launch: tan ψ = r √(1 − 2m/r) dφ/dr, and u = 1/r
            let mut y = [1.0 / r0, -cos_psi / sin_psi * (1.0 - 2.0 / r0).sqrt() / r0];
            let (mut phi, h) = (0.0, 1e-4);
            let slope = |y: [f64; 2]| [y[1], 3.0 * y[0] * y[0] - y[0]];
            let along = |y: [f64; 2], k: [f64; 2], h: f64| [y[0] + h * k[0], y[1] + h * k[1]];
            // to u = 0 (infinity) or u = 1/2 (the horizon); the last step is shortened by its overshoot
            while y[0] > 0.0 && y[0] < 0.5 {
                let k1 = slope(y);
                let k2 = slope(along(y, k1, 0.5 * h));
                let k3 = slope(along(y, k2, 0.5 * h));
                let k4 = slope(along(y, k3, h));
                for i in 0..2 {
                    y[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
                }
                phi += h;
            }
            let escapes = y[0] <= 0.0;
            phi -= (y[0] - if escapes { 0.0 } else { 0.5 }) / y[1];
            let got = match s.launch(r0, sin_psi, cos_psi, 0.0) {
                Fate::Escapes {
                    sweep, periapsis, ..
                } => {
                    out += 1;
                    assert!(escapes && periapsis.is_nan(), "r0 {r0} psi {psi}");
                    sweep
                }
                Fate::Absorbed {
                    sweep,
                    radius,
                    time,
                    ..
                } => {
                    if cos_psi > 0.0 {
                        back += 1;
                    } else {
                        down += 1;
                    }
                    assert!(!escapes && radius == 2.0 && time == f64::INFINITY);
                    sweep
                }
            };
            assert!(
                (got - phi).abs() < 1e-7 * (1.0 + phi),
                "r0 {r0} psi {psi}: {got} vs {phi}"
            );
        }
    }
    assert!(out > 60 && back > 50 && down > 150, "{out} {back} {down}");
}

/// Edges of the launches from inside the photon sphere: straight out and in, the critical ray, a surface, input
/// outside the domain, and continuity across `r0 = 3m`.
#[test]
fn launches_from_inside_the_photon_sphere_at_the_edges() {
    let s = Schwarzschild::new(1.0);
    let bc = s.critical_impact_parameter();
    // straight out it escapes, sweeping nothing
    let Fate::Escapes { b, sweep, .. } = s.launch(2.5, 0.0, 1.0, 0.0) else {
        panic!("the outward radial ray escapes from any r > 2m")
    };
    assert_eq!((b, sweep), (0.0, 0.0));
    // straight in it lands on a surface after r + 2m ln(r − 2m) between the two
    let Fate::Absorbed { radius, time, .. } = s.launch(2.5, 0.0, -1.0, 2.25) else {
        panic!("absorbed")
    };
    assert_eq!(radius, 2.25);
    assert!(rel(time, 0.25 + 2.0 * 2.0f64.ln()) < 1e-14, "{time}");
    // either side of the edge of the cone of escape, π − asin(b_c √(1 − 2m/r)/r) from the inward radial
    let edge = (bc * 0.2f64.sqrt() / 2.5).asin();
    for (d, escapes) in [(-1e-12, true), (1e-12, false)] {
        let (sin_psi, cos_psi) = (edge + d).sin_cos();
        let fate = s.launch(2.5, sin_psi, cos_psi, 0.0);
        assert_eq!(matches!(fate, Fate::Escapes { .. }), escapes, "{fate:?}");
        let (Fate::Escapes { sweep, .. } | Fate::Absorbed { sweep, .. }) = fate;
        assert!(sweep > 20.0 && sweep < 40.0, "{sweep}");
    }
    // on the critical ray itself, out of the photon sphere's own circle: for ever
    let circle = s.launch(3.0, bc * (1.0f64 / 3.0).sqrt() / 3.0, 0.0, 0.0);
    let (Fate::Escapes { sweep, .. } | Fate::Absorbed { sweep, .. }) = circle;
    assert!(sweep > 15.0, "{circle:?}");
    // from a hair either side of 3m the same ray does the same
    for (sin_psi, cos_psi) in [(0.6, 0.8), (0.6, -0.8)] {
        let sweep = |r0| {
            let (Fate::Escapes { sweep, .. } | Fate::Absorbed { sweep, .. }) =
                s.launch(r0, sin_psi, cos_psi, 0.0);
            sweep
        };
        let (below, at, above) = (sweep(3.0 - 1e-9), sweep(3.0), sweep(3.0 + 1e-9));
        assert!((below - at).abs() < 1e-9 && (above - at).abs() < 1e-9);
    }
    // at or below the horizon or the surface nothing is launched
    for (r0, surface) in [
        (2.0, 0.0),
        (1.5, 0.0),
        (2.5, 2.5),
        (2.5, 2.8),
        (f64::NAN, 0.0),
    ] {
        assert!(matches!(
            s.launch(r0, 0.5, 0.75f64.sqrt(), surface),
            Fate::Absorbed { b, radius, .. } if b.is_nan() && radius.is_nan()
        ));
    }
}

/// Images: the swept azimuth is monotone in `b` on each branch (the premise of the bisection), the ray found
/// sweeps the target, and the observed direction is the local one, `sin θ = b √(1 − 2m/r)/r`.
#[test]
fn images() {
    let s = Schwarzschild::new(1.0);
    let bc = s.critical_impact_parameter();
    for (re, ro) in [(4.0, 1e4), (30.0, 30.0), (1e3, 10.0), (3.2, 3.3)] {
        let near = if re < ro { re } else { ro };
        let far = if re < ro { ro } else { re };
        let edge = s.impact_parameter(near, 1.0);
        // with both ends at one radius the monotone branch sweeps nothing
        let mut last = if re == ro { 0.0 } else { -1.0 };
        for i in 0..=400 {
            if re == ro {
                break;
            }
            let phi = s.sweep_between(edge * i as f64 / 400.0, near, far);
            assert!(phi > last, "monotone branch, {re} {ro} step {i}");
            last = phi;
        }
        for i in 1..=400 {
            let t = i as f64 / 401.0;
            let b = edge - (edge - bc) * t * t;
            let phi = s.sweep_from_periapsis(b, re) + s.sweep_from_periapsis(b, ro);
            assert!(phi >= last, "turning branch, {re} {ro} step {i}");
            last = phi;
        }
        for order in 0..4 {
            for dphi in [0.0, 0.3, 1.0, 3.0, PI] {
                let im = s.image(re, ro, dphi, order);
                let target =
                    2.0 * PI * ((order + 1) / 2) as f64 + if order % 2 == 0 { dphi } else { -dphi };
                // near b_c, dΦ/db ~ 1/(b − b_c), so one ULP of b moves Φ by about ε b/(b − b_c)
                let tol = 1e-12 * (1.0 + target) + 8e-16 * im.b / (im.b - bc).abs();
                assert!(
                    (im.sweep - target).abs() < tol,
                    "{re} {ro} {dphi} {order}: {im:?}"
                );
                let so = im.b * (1.0 - 2.0 / ro).sqrt() / ro;
                assert!((im.sin_obs - so.min(1.0)).abs() < 1e-15);
                assert!(
                    im.time >= far - near && im.time.is_finite(),
                    "{re} {ro} {dphi} {order}: {im:?}"
                );
            }
        }
    }
}

/// GRKit's exact rays against SRKit's weak-field formulae (srkit-gr), for the Sun in SI units: they must agree
/// to first order in `m/b`, with the difference the known second-order term.
#[test]
fn agrees_with_srkit_weak_field_for_the_sun() {
    use srkit_core::units::{AU, C, M_SUN, R_SUN};
    use srkit_gr::weak_field::{deflection_angle, shapiro_delay_between};
    let m = srkit_gr::gravitational_radius(M_SUN); // metres
    let s = Schwarzschild::new(m);
    // deflection at the limb: exact = 4ε (1 + (15π/16) ε + …)
    for b in [R_SUN, 10.0 * R_SUN, AU] {
        let e = m / b;
        let ratio = s.deflection(b) / deflection_angle(M_SUN, b);
        assert!(
            (ratio - 1.0 - 15.0 * PI / 16.0 * e).abs() < 20.0 * e * e + 1e-14,
            "b {b}: {ratio}"
        );
    }
    // Shapiro: the Earth to a point 1 AU from the Sun on the far side, the ray passing `limb` solar radii out.
    // SRKit's first-order delay `(4GM/c³) artanh(R/(r_e + r_r))` over the Euclidean chord `R` is, in isotropic
    // coordinates, exactly `∫(n − 1) dl` along the chord for `n = 1 + 2m/ρ`. The second-order term at fixed
    // endpoints is (Teyssandier & Le Poncin-Lafitte 2008, for β = γ = 1)
    //     c Δt₂ = (m² R/(r_e r_r)) [ (15/4) θ/sin θ − 4/(1 + cos θ) ],   θ the angle between the endpoints,
    // whose second part, ≈ −2m²R/b², is the "enhanced" term that dominates on a long grazing path (0.66 m here,
    // against 0.02 m for the first). The exact remainder after both must be third order.
    for limb in [2.0, 5.0, 30.0] {
        let dphi = PI - 2.0 * (limb * R_SUN / AU).asin();
        let im = s.image(AU, AU, dphi, 0);
        let rho = s.isotropic_radius(AU);
        let chord = 2.0 * rho * (0.5 * dphi).sin();
        let exact = im.time - chord; // metres of c·t
        let first = shapiro_delay_between(M_SUN, rho, rho, chord) * C;
        let half = (0.5 * dphi).cos();
        let second =
            m * m * chord / (rho * rho) * (15.0 / 4.0 * dphi / dphi.sin() - 2.0 / (half * half));
        let third = (m / im.b).powi(3) * chord; // the scale of the enhanced third-order term
        let left = exact - first - second;
        println!("limb {limb}: exact − SRKit {:.4e} m, second order {second:.4e} m, remainder {left:.2e} m", exact - first);
        assert!(
            left.abs() < 10.0 * third + 1e-15 * im.time,
            "limb {limb}: remainder {left:e} m"
        );
        assert!(
            (exact - first).abs() < 1e-4 * exact,
            "SRKit within 1e-4 of the exact delay"
        );
    }
}

/// Rays that wind round the photon sphere up to twenty times, where `b` equals `b_c` to the last bit and only
/// `excess` tells them apart. The numbers are mpmath's: the swept azimuth and the time by quadrature of the orbit
/// equation, the root in `ln(b/b_c − 1)` by the secant method, at 50 to 100 digits.
#[test]
fn high_order_images_keep_their_digits() {
    let s = Schwarzschild::new(1.0);
    // (r_e, r_o, dphi, order, b/b_c − 1, c Δt)
    let rows = [
        (6.0, 30.0, 1.0, 1, 0.025403946527067844, 58.16345144617378),
        (6.0, 30.0, 1.0, 4, 6.302899330057309e-6, 101.33514852512297),
        (
            10.0,
            1e3,
            0.5,
            7,
            1.7994987284233757e-10,
            1139.9338758257386,
        ),
        (6.0, 30.0, 1.0, 12, 7.665158319340692e-17, 231.9287355005095),
        (
            20.0,
            20.0,
            3.0,
            20,
            2.355409887529914e-28,
            377.5677760809563,
        ),
        (
            4.0,
            100.0,
            2.0,
            40,
            9.010811068789975e-56,
            764.4538767801405,
        ),
    ];
    for (re, ro, dphi, order, excess, time) in rows {
        let im = s.image(re, ro, dphi, order);
        // one rounding of the sweep is worth that much, relative, in the excess
        let tol = 4.0 * f64::EPSILON * (3.0 + im.sweep);
        assert!((im.excess / excess - 1.0).abs() < tol, "{order}: {im:?}");
        assert!((im.time / time - 1.0).abs() < 1e-14, "{order}: {im:?}");
    }
    // past what binary64 can hold there is no answer, and flat space has one ray only
    assert!(s.image(6.0, 30.0, 1.0, 240).b.is_nan());
    assert!(s.image(6.0, 30.0, 1.0, 200).excess > 0.0);
    let flat = Schwarzschild::new(0.0);
    assert!(flat.image(5.0, 5.0, 1.0, 1).b.is_nan());
    assert!((flat.image(5.0, 5.0, 0.1, 0).b / (5.0 * 0.05_f64.cos()) - 1.0).abs() < 1e-14);
}

/// Captured legs past the photon sphere, `b` down to a part in 10¹² below `b_c`, against mpmath quadrature at 40
/// digits.
#[test]
fn captured_legs_close_to_the_shadow_edge() {
    let s = Schwarzschild::new(1.0);
    let bc = s.critical_impact_parameter();
    // (b, r₁, r₂, sweep, c Δt)
    let rows = [
        (
            5.190956270283926,
            2.5,
            30.0,
            7.327196814000738,
            66.83157222836064,
        ),
        (
            5.196152370745107,
            2.2,
            30.0,
            19.39012677580001,
            130.67538165778883,
        ),
        (
            5.196152422701436,
            3.5,
            1e3,
            2.3660997946549874,
            1017.249602169006,
        ),
        (
            5.196152422701436,
            2.1,
            8.0,
            28.227359583215607,
            153.9604937222338,
        ),
        (
            2.598076211353316,
            2.5,
            1e6,
            1.1278596375165346,
            1000028.0433162438,
        ),
    ];
    for (b, r1, r2, sweep, time) in rows {
        // one rounding of b moves b_c − b by this much, and the logarithm by the same
        let tol = 1e-14 * sweep + 4.0 * f64::EPSILON * b / (bc - b);
        let got = s.sweep_between(b, r1, r2);
        assert!((got - sweep).abs() < tol, "{b}: {got}");
        let got = s.time_between(b, r1, r2);
        assert!((got - time).abs() < 1e-14 * time + bc * tol, "{b}: {got}");
    }
}

/// Short legs, far out and near the photon sphere, keep their digits: nothing is subtracted. References: quadrature of
/// `du/√(1/b² − u² + 2u³)` at 50 digits (mpmath), at the exact binary values of the arguments.
#[test]
fn short_legs_keep_their_digits() {
    let s = Schwarzschild::new(1.0);
    let rows = [
        (10.0, 1e12, 1e12 + 2.0, 1.999999999996e-23),
        (10.0, 50.0, 50.0000001, 4.079_085_121_590_938e-10),
        (1000.0, 1001.0, 1001.5, 0.007_456_607_274_965_899),
        (6.0, 1e6, 1e9, 5.994_000_000_036e-6),
        (6.0, 20.0, 21.0, 0.014_872_953_706_726_22),
        (5.2, 3.2, 3.2000001, 5.138_699_671_841_655e-7),
        (5.1962, 3.05, 3.06, 0.181_895_473_335_715_03),
        (5.1962, 3.05, f64::INFINITY, 4.586_113_159_821_998),
        (1e6, 2e6, 2e6 + 1.0, 2.886_749_180_886_503_8e-7),
    ];
    for (b, r1, r2, sweep) in rows {
        let got = s.sweep_between(b, r1, r2);
        // the rounding of b counts against b − b_c, and that of the periapsis against the distance from it
        let (p, bc) = (s.periapsis(b), s.critical_impact_parameter());
        let tol = f64::EPSILON * (4.0 + b / (b - bc) + p / (r1 - p));
        assert!(
            rel(got, sweep) < tol,
            "{b} {r1} {r2}: {got:e}, {:e}",
            rel(got, sweep)
        );
        assert_eq!(s.sweep_between(b, r2, r1), got);
    }
    // from the periapsis itself it is the other closed form
    for b in [5.2, 6.0, 50.0, 1e4] {
        let p = s.periapsis(b);
        for r in [1.5 * p, 1e3 * p, f64::INFINITY] {
            assert!(rel(s.sweep_between(b, p, r), s.sweep_from_periapsis(b, r)) < 1e-15);
        }
    }
}

/// The same for captured rays, `b ≤ b_c`, on both sides of the photon sphere and across it. References as above.
#[test]
fn short_captured_legs_keep_their_digits() {
    let s = Schwarzschild::new(1.0);
    let bc = s.critical_impact_parameter();
    let rows = [
        (3.0, 8.0, 8.000000000008, 3.965_264_085_676_791_6e-13),
        (5.0, 1e6, 1000000.001, 5.000_000_232_549_756e-15),
        (1.0, 50.0, 50.0000001, 4.000_768_260_005_128_4e-11),
        (4.0, 2.1, 2.1000000001, 9.972_582_751_370_309e-11),
        (5.196, 2.9, 2.90000001, 1.014_669_163_617_375_2e-7),
        (5.1, 2.999999, 3.000001, 5.918_640_303_313_03e-6),
        (5.196152, 3.1, 3.1000001, 9.782_921_095_296_28e-7),
        (1e-3, 1e9, 1e9 + 2.0, 1.999_999_996e-21),
        (5.0, 2.0, 2.0000000000009095, 1.136_868_377_216_451_1e-12),
        (5.0, 1e12, f64::INFINITY, 5e-12),
        (4.0, 10.0, 11.0, 0.038_720_413_535_079_3),
        // on the shadow's edge itself, clear of the photon sphere
        (bc, 3.5, 3.5000001, 1.802_254_026_767_387_4e-7),
        (bc, 2.5, 2.5000001, 2.254_407_640_483_109_3e-7),
        (2.0, 3.0, 1e5, 0.693_610_758_043_179_2),
    ];
    for (b, r1, r2, sweep) in rows {
        let got = s.sweep_between(b, r1, r2);
        assert!(
            rel(got, sweep) < 1e-14,
            "{b} {r1} {r2}: {got:e}, {:e}",
            rel(got, sweep)
        );
        assert_eq!(s.sweep_between(b, r2, r1), got);
        assert_eq!(s.sweep_between(b, r1, r1), 0.0);
    }
}
