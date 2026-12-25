//! The lens against a source at a finite distance found by the kit's own search, the textbook's limits and a quadrature.
use grkit_schwarzschild::Schwarzschild;
use grkit_web::lens::*;
use std::f64::consts::PI;

/// What `beta` says and what the search for images from a source far away finds are the same.
#[test]
fn images_are_the_kits() {
    let hole = Schwarzschild::new(1.0);
    for r in [8.0, 30.0, 100.0] {
        let e = Eye::new(r).unwrap();
        for beta in [0.02, 0.3, 1.0, 2.5] {
            for order in 0..3usize {
                let theta = e.image(beta, order);
                // the angle between eye and source about the hole is π − β
                let far = 1e9;
                let i = hole.image(far, r, PI - beta, order as u32);
                let known = libm::atan2(i.sin_obs, -i.cos_obs);
                let known = if i.cos_obs > 0.0 {
                    libm::atan2(i.sin_obs, i.cos_obs)
                } else {
                    PI + 0.0 * known - libm::atan2(i.sin_obs, -i.cos_obs)
                };
                assert!(
                    (theta - known).abs() < 1e-7,
                    "{r} {beta} {order}: {theta} {known} {i:?}"
                );
            }
        }
    }
}

/// Far away it is Einstein's ring, `√(4M/D)`, and the thin lens's two images and their brightness.
#[test]
fn the_textbook_far_away() {
    let r = 1e6;
    let e = Eye::new(r).unwrap();
    let ring = e.image(0.0, 0);
    assert!((ring / thin_ring(r) - 1.0).abs() < 2e-3, "{ring}");
    let u = 0.5;
    let beta = u * ring;
    let (one, two) = (e.image(beta, 0), e.image(beta, 1));
    let root = (u * u + 4.0f64).sqrt();
    assert!((one / ring - (root + u) / 2.0).abs() < 3e-3);
    assert!((two / ring - (root - u) / 2.0).abs() < 3e-3);
    let light = (e.spread(one) + e.spread(two)) / beta.sin();
    let known = (u * u + 2.0) / (u * root);
    assert!((light / known - 1.0).abs() < 5e-3, "{light} {known}");
}

/// The shadow's edge: the ray there has the critical impact parameter, and beyond it `β` falls without end.
#[test]
fn the_shadow() {
    let e = Eye::new(20.0).unwrap();
    let edge = e.edge();
    assert!((20.0 * edge.sin() / (1.0f64 - 0.1).sqrt() - 27f64.sqrt()).abs() < 1e-12);
    assert!(e.beta(edge * 0.999).is_nan());
    assert!(e.beta(edge * (1.0 + 1e-9)) < -PI);
    let t = e.table(512);
    assert!(t.windows(2).all(|w| w[0] < w[1]), "in order");
    assert!(
        (e.beta(3.0) - 3.0).abs() < 0.01,
        "behind the eye hardly anything is bent"
    );
}

/// A picture takes `β` from 1024 rows, straight between them.
#[test]
fn the_table_is_fine_enough() {
    for r in [6.0, 30.0, 100.0] {
        let e = Eye::new(r).unwrap();
        let n = 1024;
        let t = e.table(n);
        let mut worst = 0.0f64;
        for k in 0..20_000 {
            let theta =
                e.edge() * (1.0 + 1e-6) + (PI - e.edge() - 1e-6) * (k as f64 / 20_000.0).powi(3);
            let s = ((theta - e.edge()) / (PI - e.edge())).ln();
            let u = (1.0 - s / DEEP) * (n - 1) as f64;
            let i = (u as usize).min(n - 2);
            let f = u - i as f64;
            let b = t[i] + (t[i + 1] - t[i]) * f;
            worst = worst.max((b - e.beta(theta)).abs());
        }
        println!("r = {r}: worst {worst:.2e} rad");
        assert!(worst < 1.2e-4, "{r}: {worst}");
    }
}

/// The path ends in the direction that `β` names, bends where the kit's quadrature has it, and stops at the horizon in the shadow.
#[test]
fn paths() {
    let hole = Schwarzschild::new(1.0);
    let e = Eye::new(30.0).unwrap();
    let theta = 0.3;
    let p = e.path(theta, 1e7, 40);
    assert_eq!(p[0], [-30.0, 0.0]);
    let end = p.last().unwrap();
    assert!((end[1].atan2(end[0]) - e.beta(theta)).abs() < 1e-5);
    let b = hole.impact_parameter(30.0, theta.sin());
    let low = p.iter().map(|q| q[0].hypot(q[1])).fold(f64::MAX, f64::min);
    assert!((low / hole.periapsis(b) - 1.0).abs() < 1e-12);
    let q = &p[60];
    let r = q[0].hypot(q[1]);
    let phi = PI - q[1].atan2(q[0]);
    let known = hole.sweep_from_periapsis_by_quadrature(b, 30.0)
        + hole.sweep_from_periapsis_by_quadrature(b, r);
    assert!((phi - known).abs() < 1e-9, "{phi} {known}");
    let fall = e.path(0.1, 100.0, 40);
    let end = fall.last().unwrap();
    assert!((end[0].hypot(end[1]) - 2.0).abs() < 1e-9);
}
