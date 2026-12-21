//! The superposed Kerr–Schild binary: its limits (one hole exact), its field-equation error against
//! separation, and its ray bends against exact Kerr far from either hole.

use grkit_methods::binary::*;
use grkit_methods::rays::scatter;
use grkit_methods::{Kind, Method, Validity};
use grkit_metric::metric::{christoffel, Metric, M4, T3};
use grkit_metric::ode::Options;
use grkit_metric::KerrSchild;
use grkit_schwarzschild::Schwarzschild;

fn opts() -> Options {
    Options {
        rtol: 1e-13,
        atol: 1e-15,
        ..Options::default()
    }
}

const POINTS: [[f64; 4]; 4] = [
    [0.3, 4.0, -2.5, 1.7],
    [-7.0, 0.5, 0.25, -3.0],
    [100.0, -30.0, 12.0, 8.0],
    [2.0, 1.0, 1.5, 0.0],
];

/// With the second mass zero, the metric and its Christoffel symbols are bit-for-bit exact Kerr in
/// Kerr–Schild coordinates, and so is a traced ray.
#[test]
fn second_mass_zero_is_exact_kerr_bit_for_bit() {
    let single = KerrSchild::kerr(1.0, 0.6);
    let pair = SuperposedKerrSchild::new(vec![
        Hole::at_rest(1.0, 0.6, [0.0; 3]),
        Hole::at_rest(0.0, 0.0, [30.0, -4.0, 2.0]),
    ]);
    for x in POINTS {
        let (a, b): (M4<f64>, M4<f64>) = (single.components(&x), pair.components(&x));
        assert_eq!(a, b);
        let (ca, cb): (T3<f64>, T3<f64>) = (christoffel(&single, &x), christoffel(&pair, &x));
        assert_eq!(ca, cb);
    }
    let r1 = scatter(&single, 10.0, 300.0, opts(), |_| false);
    let r2 = scatter(&pair, 10.0, 300.0, opts(), |_| false);
    assert_eq!(r1.in_plane.to_bits(), r2.in_plane.to_bits());
    assert_eq!(r1.steps, r2.steps);
}

/// One hole moving with constant velocity (boosted Kerr–Schild) is an exact solution: Ricci-flat to rounding.
#[test]
fn boosted_hole_is_ricci_flat() {
    let h = SuperposedKerrSchild::new(vec![Hole {
        m: 1.0,
        a: 0.7,
        path: Worldline::Inertial {
            z0: [1.0, -2.0, 0.5],
            v: [0.3, -0.4, 0.2],
        },
    }]);
    for x in POINTS {
        let e = vacuum_residual(&h, &x);
        assert!(e < 1e-12, "{x:?}: {e}");
    }
}

/// The cross terms the superposition drops: the vacuum residual √|R_μν R^μν|/√K falls as M/d, at the midpoint
/// of a static pair and near one hole of a static or a Keplerian pair (equal masses, a = 0.25 each), and stays
/// below the domain's predicted bound RESIDUAL_C·M/d.
#[test]
fn residual_scales_as_m_over_d() {
    let z = 3.4641016151377544; // the near point sits at distance 5 M from hole 1
    let mut last = [0.0f64; 3];
    for d in [10.0, 20.0, 40.0, 80.0, 160.0, 320.0] {
        let st = SuperposedKerrSchild::static_pair(0.5, 0.25, 0.5, 0.25, d);
        let kp = SuperposedKerrSchild::kepler_pair(0.5, 0.25, 0.5, 0.25, d, 0.0);
        let (zk, _) = kp.holes[0].path.state(0.0f64);
        let e = [
            vacuum_residual(&st, &[0.0; 4]),
            vacuum_residual(&st, &[0.0, -d / 2.0 + 3.0, 2.0, z]),
            vacuum_residual(&kp, &[0.0, zk[0] + 3.0, zk[1] + 2.0, z]),
        ];
        let bound = match st.validity(0.0) {
            Validity::Inside { predicted_error } => predicted_error,
            Validity::Outside { .. } => panic!("d = {d} should be inside"),
        };
        for (k, v) in e.iter().enumerate() {
            assert!(*v <= bound, "d {d} point {k}: {v} > {bound}");
            if d >= 160.0 {
                let ratio = last[k] / v;
                assert!(
                    (1.8..2.3).contains(&ratio),
                    "d {d} point {k}: ratio {ratio}"
                );
            }
        }
        last = e;
    }
}

/// The ray routine itself: a single Kerr–Schild hole reproduces the exact Schwarzschild bend.
#[test]
fn ray_routine_reproduces_closed_form() {
    for b in [10.0, 40.0] {
        let r = scatter(&KerrSchild::kerr(1.0, 0.0), b, 1e6, opts(), |_| false);
        let cf = Schwarzschild::new(1.0).deflection(b);
        assert!(
            (r.in_plane - cf).abs() < 1e-12,
            "b {b}: {} vs {cf}",
            r.in_plane
        );
        assert!(r.norm_drift < 1e-11);
    }
}

/// Far from both holes, a ray past a static pair (20 M apart, 0.5 M each, along the line of sight) bends as
/// exact Schwarzschild of the total mass, with a difference falling as B⁻⁴ (measured Δα·B⁴ ≈ 620–690 M⁴).
#[test]
fn far_ray_converges_to_total_mass_as_b_to_the_minus_four() {
    let pair = SuperposedKerrSchild::static_pair(0.5, 0.0, 0.5, 0.0, 20.0);
    let one = KerrSchild::kerr(1.0, 0.0);
    for bb in [200.0, 400.0, 800.0] {
        let a = scatter(&pair, bb, 1e7, opts(), |x| pair.inside_a_hole(x));
        let e = scatter(&one, bb, 1e7, opts(), |_| false);
        let k = (a.in_plane - e.in_plane) * bb.powi(4);
        assert!((550.0..750.0).contains(&k), "B {bb}: Δα·B⁴ = {k}");
    }
}

/// Near hole 1 (a = 0.5, b = 10 M, ray from x = −200 M to +200 M) with hole 2 (1 M) at distance d: the bend
/// tends to exact Kerr's, the relative difference falling as about 2.4 m₂/d (measured).
#[test]
fn near_ray_converges_to_exact_kerr_as_one_over_d() {
    let e = scatter(&KerrSchild::kerr(1.0, 0.5), 10.0, 200.0, opts(), |_| false);
    let mut last = f64::INFINITY;
    for d in [1000.0, 2000.0, 4000.0, 8000.0] {
        let bin = SuperposedKerrSchild::new(vec![
            Hole::at_rest(1.0, 0.5, [0.0; 3]),
            Hole::at_rest(1.0, 0.0, [0.0, 0.0, d]),
        ]);
        let a = scatter(&bin, 10.0, 200.0, opts(), |x| bin.inside_a_hole(x));
        let rel = (a.in_plane - e.in_plane).hypot(a.out_of_plane - e.out_of_plane) / e.in_plane;
        assert!(rel * d < 6.0 && rel < last, "d {d}: {rel}");
        last = rel;
    }
}

/// Kepler worldlines: centre of mass at the origin, constant separation, Ω = √(M/d³), speed rΩ.
#[test]
fn kepler_pair_worldlines() {
    let (m1, m2, d) = (0.7, 0.3, 25.0);
    let kp = SuperposedKerrSchild::kepler_pair(m1, 0.0, m2, 0.0, d, 0.4);
    let om = (1.0f64 / d.powi(3)).sqrt();
    for t in [0.0, 13.0, 517.0] {
        let (z1, v1) = kp.holes[0].path.state(t);
        let (z2, v2) = kp.holes[1].path.state(t);
        for i in 0..3 {
            assert!((m1 * z1[i] + m2 * z2[i]).abs() < 1e-12);
        }
        assert!((kp.separation(t) - d).abs() < 1e-12);
        assert!((v1[0].hypot(v1[1]) - d * m2 / (m1 + m2) * om).abs() < 1e-15);
        assert!((v2[0].hypot(v2[1]) - d * m1 / (m1 + m2) * om).abs() < 1e-15);
    }
}

/// The tag and the domain: approximate, outside below the minimum separation.
#[test]
fn tag_and_domain() {
    let close = SuperposedKerrSchild::static_pair(0.5, 0.0, 0.5, 0.0, 5.0);
    assert!(!close.validity(0.0).is_inside());
    let far = SuperposedKerrSchild::static_pair(0.5, 0.0, 0.5, 0.0, 20.0);
    assert_eq!(
        far.validity(0.0),
        Validity::Inside {
            predicted_error: RESIDUAL_C / 20.0
        }
    );
    let info = far.info();
    assert_eq!(info.kind, Kind::Approximate);
    assert!(info.to_json().contains("\"separation_t0\":20.0"));
}
