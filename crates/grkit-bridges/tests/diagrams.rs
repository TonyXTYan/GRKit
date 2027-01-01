//! Chart maps for the Penrose and Kruskal diagrams: round trips, the line element, horizons,
//! 45° light, and the conformal boundary.

#![allow(clippy::neg_cmp_op_on_partial_ord)]

use grkit_bridges::diagrams::*;
use grkit_bridges::{Kruskal, Region};
use grkit_metric::{Kottler, ReissnerNordstrom, StaticSpherical};

const HALF_PI: f64 = std::f64::consts::FRAC_PI_2;

fn close(got: f64, want: f64, tol: f64, what: &str) {
    let e = (got - want).abs();
    assert!(e <= tol, "{what}: {got} for {want}, off by {e:.2e}");
}

fn finite(x: f64) -> bool {
    x.is_finite()
}

#[test]
fn minkowski_round_trip_and_the_diamond() {
    for (t, r) in [
        (0.0, 0.0),
        (1.0, 0.5),
        (-3.0, 2.0),
        (10.0, 10.0),
        (0.0, 4.0),
    ] {
        let [tp, rp] = minkowski_penrose(t, r);
        assert!(rp >= 0.0 && tp.abs() + rp < HALF_PI + 1e-15, "{t} {r}");
        let [t2, r2] = minkowski_from_penrose(tp, rp);
        close(t2, t, 1e-12, "t");
        close(r2, r, 1e-12, "r");
    }
    let [tp, rp] = minkowski_boundary("i+", 0.0);
    close(tp, HALF_PI, 0.0, "i+");
    close(rp, 0.0, 0.0, "i+ r");
    close(minkowski_boundary("i0", 0.0)[1], HALF_PI, 0.0, "i0");
    // radial light: t = r, so u = 0, U′ = 0, T′ = R′
    let [tp, rp] = minkowski_penrose(2.0, 2.0);
    close(tp, rp, 1e-15, "outgoing 45°");
    let [tp, rp] = minkowski_penrose(2.0, 0.0);
    close(rp, 0.0, 1e-15, "r = 0");
    assert!(tp > 0.0);
}

#[test]
fn schwarzschild_uv_matches_from_static_and_inverts_in_every_region() {
    let m = 1.3;
    let k = Kruskal::new(m);
    for (t, r) in [
        (0.0, 2.5 * m),
        (7.0, 3.0 * m),
        (-11.0, 9.0 * m),
        (30.0, 40.0 * m),
    ] {
        let [u, v] = schwarzschild_to_uv(m, t, r, Region::Exterior);
        let [u0, v0] = k.from_static(t, r);
        close(u, u0, 1e-12 * (1.0 + u.abs()), "U");
        close(v, v0, 1e-12 * (1.0 + v.abs()), "V");
        let (t2, r2, reg) = kruskal_to_schwarzschild(m, u, v);
        close(t2, t, 1e-10 * (1.0 + t.abs()), "t back");
        close(r2, r, 1e-12 * r, "r back");
        assert_eq!(reg, Some(Region::Exterior));
    }
    // |t| large enough that V/−U overflows, while U and V are still finite
    for t in [1500.0, -1500.0] {
        let [u, v] = schwarzschild_to_uv(1.0, t, 4.0, Region::Exterior);
        assert!(u.is_finite() && v.is_finite() && u != 0.0 && v != 0.0);
        let (t2, r2, reg) = kruskal_to_schwarzschild(1.0, u, v);
        close(t2, t, 1e-9 * t.abs(), "large t");
        close(r2, 4.0, 1e-12, "large t radius");
        assert_eq!(reg, Some(Region::Exterior));
    }
    let cases = [
        (Region::Exterior, 4.0, 1.0),
        (Region::BlackHole, 0.6 * m, 0.4),
        (Region::OtherExterior, 5.0 * m, -2.0),
        (Region::WhiteHole, 0.4 * m, 1.5),
    ];
    for (region, r, t) in cases {
        let [u, v] = schwarzschild_to_uv(m, t, r, region);
        close(k.radius(&[u, v, 0.0, 0.0]), r, 1e-12 * r, "radius");
        assert_eq!(k.region(&[u, v, 0.0, 0.0]), Some(region));
        let (t2, r2, reg) = kruskal_to_schwarzschild(m, u, v);
        close(t2, t, 1e-10 * (1.0 + t.abs()), "t");
        close(r2, r, 1e-12 * r, "r");
        assert_eq!(reg, Some(region));
        let [tt, xx] = uv_to_tx(u, v);
        let [u2, v2] = tx_to_uv(tt, xx);
        close(u2, u, 1e-14 * (1.0 + u.abs()), "U from TX");
        close(v2, v, 1e-14 * (1.0 + v.abs()), "V from TX");
    }
}

#[test]
fn line_element_is_kept_and_horizons_are_regular_in_kruskal() {
    let m = 1.0;
    for (t, r, dt, dr) in [
        (0.0, 6.0, 1e-4, 1e-4),
        (3.0, 3.0, 1e-5, -2e-5),
        (-8.0, 20.0, 2e-4, 1e-4),
    ] {
        let [a, b] = schwarzschild_line_element_pair(m, t, r, dt, dr);
        close(b / a, 1.0, 2e-4, "ds²");
    }
    // approaching the horizon from outside, U → 0, r → 2M
    let m = 1.0;
    let [u, v] = schwarzschild_to_uv(m, 0.0, 2.0 * m + 1e-10, Region::Exterior);
    assert!(u.abs() < 1e-4 && v > 0.0);
    close(
        Kruskal::new(m).radius(&[0.0, 1.2, 0.0, 0.0]),
        2.0 * m,
        1e-14,
        "horizon r",
    );
    let (t, r, _) = kruskal_to_schwarzschild(m, 0.0, 1.2);
    assert!(t.is_infinite() && t > 0.0);
    close(r, 2.0 * m, 1e-14, "horizon inverse");
    // singularity UV = 1
    let [tt, xx] = schwarzschild_singularity_tx(0.3, 1.0);
    let [u, v] = tx_to_uv(tt, xx);
    close(u * v, 1.0, 1e-14, "UV=1");
    assert!(Kruskal::new(m).radius(&[u, v, 0.0, 0.0]) < 1e-12);
}

#[test]
fn penrose_null_rays_are_at_45_degrees_and_large_t_stays_finite() {
    let m = 1.0;
    // outgoing: U fixed
    let u = -0.4;
    let p0 = kruskal_penrose(u, 0.2);
    let p1 = kruskal_penrose(u, 1.5);
    close(
        (p1[0] - p0[0]) / (p1[1] - p0[1]),
        1.0,
        1e-12,
        "outgoing slope",
    );
    // ingoing: V fixed
    let v = 0.7;
    let p0 = kruskal_penrose(-1.2, v);
    let p1 = kruskal_penrose(0.3, v);
    close(
        (p1[0] - p0[0]) / (p1[1] - p0[1]),
        -1.0,
        1e-12,
        "ingoing slope",
    );
    close(null_slope(true), 1.0, 0.0, "null");

    // |t| large: (U, V) overflow, Penrose stays inside the diamond of the compactified plane
    let [tp, rp] = schwarzschild_penrose(m, 4000.0, 10.0, Region::Exterior);
    assert!(finite(tp) && finite(rp), "{tp} {rp}");
    assert!(tp.abs() < HALF_PI && rp.abs() < HALF_PI);
    let [u, v] = schwarzschild_to_uv(m, 4000.0, 10.0, Region::Exterior);
    assert!(u.is_infinite() || v.is_infinite());

    // scri: r → ∞ at fixed t sends |U| and V to infinity
    let [tp, rp] = schwarzschild_penrose(m, 0.0, 1e6, Region::Exterior);
    assert!(rp > 1.4 && tp.abs() < 0.1, "near i0: {tp} {rp}");
}

#[test]
fn tortoise_derivatives_match_one_over_a() {
    let h = 1e-6;
    let m = 1.0;
    for r in [2.5, 3.0, 10.0, 0.5, 1.5] {
        let num = (tortoise_schwarzschild(m, r + h) - tortoise_schwarzschild(m, r - h)) / (2.0 * h);
        let a = 1.0 - 2.0 * m / r;
        close(num, 1.0 / a, 1e-6, "Schw tortoise");
    }
    let rn = ReissnerNordstrom::new(1.0, 0.6);
    for r in [3.0, 1.7, 0.3, 0.05] {
        if (r - rn.horizons().0).abs() < 1e-3 || (r - rn.horizons().1).abs() < 1e-3 {
            continue;
        }
        let num = (tortoise_rn(1.0, 0.6, r + h) - tortoise_rn(1.0, 0.6, r - h)) / (2.0 * h);
        close(num, 1.0 / rn.a(r), 1e-5, &format!("RN tortoise r={r}"));
    }
    // extremal and super-extremal
    for r in [0.4, 1.5, 4.0] {
        let num = (tortoise_rn(1.0, 1.0, r + h) - tortoise_rn(1.0, 1.0, r - h)) / (2.0 * h);
        let a = ReissnerNordstrom::new(1.0, 1.0).a(r);
        close(num, 1.0 / a, 1e-5, "extremal");
        let num = (tortoise_rn(1.0, 1.4, r + h) - tortoise_rn(1.0, 1.4, r - h)) / (2.0 * h);
        let a = ReissnerNordstrom::new(1.0, 1.4).a(r);
        close(num, 1.0 / a, 1e-5, "super");
    }
    // Kottler SdS, between the horizons and outside
    let lambda = 0.01;
    let k = Kottler::new(1.0, lambda);
    let (rb, rc) = k.horizons();
    for r in [rb + 0.3, 0.5 * (rb + rc), rc + 2.0, 1.2] {
        if r <= 0.0 || (r - rb).abs() < 0.05 || (r - rc).abs() < 0.05 {
            continue;
        }
        let num = (tortoise_kottler(1.0, lambda, r + h) - tortoise_kottler(1.0, lambda, r - h))
            / (2.0 * h);
        close(num, 1.0 / k.a(r), 2e-5, &format!("Kottler r={r}"));
    }
    // AdS
    let lambda = -0.03;
    let rh = kottler_horizons(1.0, lambda).0;
    let k = Kottler::new(1.0, lambda);
    close(k.a(rh), 0.0, 1e-12, "AdS horizon root");
    for r in [rh + 0.4, rh + 3.0, 0.5 * rh] {
        if (r - rh).abs() < 0.05 {
            continue;
        }
        let num = (tortoise_kottler(1.0, lambda, r + h) - tortoise_kottler(1.0, lambda, r - h))
            / (2.0 * h);
        close(num, 1.0 / k.a(r), 2e-5, &format!("AdS r={r}"));
    }
}

#[test]
fn charge_regimes_horizons_and_scri() {
    assert_eq!(rn_charge(1.0, 0.5), Charge::Subextremal);
    assert_eq!(rn_charge(1.0, 1.0), Charge::Extremal);
    assert_eq!(rn_charge(1.0, 1.2), Charge::SuperExtremal);
    assert_eq!(rn_region(1.0, 0.5, 3.0), Some(RnRegion::Exterior));
    let (rp, rm) = ReissnerNordstrom::new(1.0, 0.5).horizons();
    assert_eq!(
        rn_region(1.0, 0.5, 0.5 * (rp + rm)),
        Some(RnRegion::Between)
    );
    assert_eq!(rn_region(1.0, 0.5, 0.5 * rm), Some(RnRegion::Interior));
    assert_eq!(kottler_scri(0.1), Scri::Spacelike);
    assert_eq!(kottler_scri(0.0), Scri::Null);
    assert_eq!(kottler_scri(-0.1), Scri::Timelike);
    let (rb, rc) = kottler_horizons(1.0, 0.01);
    assert!(rb > 2.0 && rc > rb);
    let (rh, none) = kottler_horizons(1.0, -0.03);
    assert!(rh > 0.0 && rh < 2.0 && none.is_nan());
    // Kerr axis: r = 0 is regular, tortoise finite; negative r too
    assert!(tortoise_kn_axis(1.0, 0.5, 0.0, 0.0).is_finite());
    assert!(tortoise_kn_axis(1.0, 0.5, 0.0, -1.0).is_finite());
    let (rp, rm) = kn_horizons(1.0, 0.5, 0.0);
    assert!(rp > rm && rm > 0.0);
    close(kn_ergo_axis(1.0, 0.0, 0.0), 2.0, 1e-15, "ergo axis");
    let h = 1e-6;
    let (rp, _) = kn_horizons(1.0, 0.5, 0.0);
    close(kn_ergo_axis(1.0, 0.5, 0.0), rp, 1e-14, "ergo meets horizon");
    // axis tortoise: dr*/dr = (r² + a²)/Δ
    let hole = grkit_metric::KerrNewman::kerr(1.0, 0.5);
    let rr = 3.0;
    let num = (tortoise_kn_axis(1.0, 0.5, 0.0, rr + h) - tortoise_kn_axis(1.0, 0.5, 0.0, rr - h))
        / (2.0 * h);
    let delta = hole.delta(rr);
    close(num, (rr * rr + 0.25) / delta, 1e-5, "Kerr axis tortoise");
    // Nariai tortoise stays finite away from the horizon
    let nariai = 1.0 / 9.0;
    let num = (tortoise_kottler(1.0, nariai, 4.0 + h) - tortoise_kottler(1.0, nariai, 4.0 - h))
        / (2.0 * h);
    close(
        num,
        1.0 / Kottler::new(1.0, nariai).a(4.0),
        2e-5,
        "Nariai tortoise",
    );
    // singularity continues past |X| = 1
    let [tt, xx] = schwarzschild_singularity_tx(1.5, 1.0);
    close(tt * tt - xx * xx, 1.0, 1e-14, "singularity");
    // RN Kruskal: exterior has opposite signs, the region between the horizons the same sign
    let (u0, v0) = {
        let p = rn_kruskal_outer(1.0, 0.5, 0.0, 3.0, 0);
        (p[0], p[1])
    };
    assert!(u0 < 0.0 && v0 > 0.0);
    let mid = 0.5
        * (ReissnerNordstrom::new(1.0, 0.5).horizons().0
            + ReissnerNordstrom::new(1.0, 0.5).horizons().1);
    let p = rn_kruskal_outer(1.0, 0.5, 0.0, mid, 0);
    assert!(p[0] > 0.0 && p[1] > 0.0);
    let p = rn_kruskal_outer(1.0, 0.5, 0.0, 3.0, 1);
    assert!(p[0] > 0.0 && p[1] < 0.0);
    // Between the horizons, constant t is timelike, so the patch puts it upright.
    let a = rn_penrose_patch(1.0, 0.5, 0.0, 1.0, false);
    let b = rn_penrose_patch(1.0, 0.5, 0.0, 0.8, false);
    assert!(b[0] > a[0], "decreasing r is the future");
    close(a[1], b[1], 1e-12, "constant t is vertical");
    // White hole: increasing r is the future. Reversing t alone would not do this.
    let w0 = rn_penrose_patch(1.0, 0.5, 0.4, 0.8, true);
    let w1 = rn_penrose_patch(1.0, 0.5, 0.4, 1.0, true);
    assert!(w1[0] > w0[0], "white hole future increases r");
    // The flag does not reverse t where t is timelike.
    let e0 = rn_penrose_patch(1.0, 0.5, 0.0, 4.0, true);
    let e1 = rn_penrose_patch(1.0, 0.5, 1.0, 4.0, true);
    assert!(e1[0] > e0[0], "exterior future still increases t");
    // Outside, increasing t is the future and constant r is upright.
    let c = rn_penrose_patch(1.0, 0.5, 0.0, 4.0, false);
    let d = rn_penrose_patch(1.0, 0.5, 1.0, 4.0, false);
    assert!(d[0] > c[0], "increasing t is the future");
    let (rp, rm) = ReissnerNordstrom::new(1.0, 0.5).horizons();
    assert!(tortoise_rn(1.0, 0.5, rp).is_infinite() && tortoise_rn(1.0, 0.5, rp) < 0.0);
    assert!(tortoise_rn(1.0, 0.5, rm).is_infinite() && tortoise_rn(1.0, 0.5, rm) > 0.0);
    assert!(tortoise_kn_axis(1.0, 0.0, 0.0, 0.0).is_nan());
    let (_, rc) = kottler_horizons(1.0, 0.01);
    assert!(tortoise_kottler(1.0, 0.01, rc) > 0.0);
    // Tiny Λ: the tortoise difference must stay the Schwarzschild one.
    let d = tortoise_kottler(1.0, 1e-30, 5.0) - tortoise_kottler(1.0, 1e-30, 4.0);
    let want = tortoise_schwarzschild(1.0, 5.0) - tortoise_schwarzschild(1.0, 4.0);
    close(d, want, 1e-9, "Kottler to Schwarzschild");
    // Large |Λ|: the AdS horizon is the root, not an unconverged Newton step.
    let rh = kottler_horizons(1.0, -1e24).0;
    close(
        Kottler::new(1.0, -1e24).a(rh),
        0.0,
        1e-6,
        "AdS large lambda",
    );
    let tiny = kottler_horizons(1.0, -1e-300).0;
    close(tiny, 2.0, 1e-15, "AdS tiny lambda");
    let small = kottler_horizons(1.0, -1e80).0;
    assert!(small > 0.0 && small < 1e-20, "AdS very large lambda");
    let tinier = kottler_horizons(1.0, -1e200).0;
    assert!(
        tinier > 0.0 && tinier < 1e-60,
        "AdS horizon below the old bisection floor"
    );
    // Tiny |Λ|: 3/|Λ| overflows, but the tortoise difference stays the Schwarzschild one.
    let d = tortoise_kottler(1.0, -1e-308, 5.0) - tortoise_kottler(1.0, -1e-308, 4.0);
    let want = tortoise_schwarzschild(1.0, 5.0) - tortoise_schwarzschild(1.0, 4.0);
    close(d, want, 1e-12, "AdS to Schwarzschild");
    let [tp, rp] = kottler_penrose(1.0, -1e-308, 1.0, 4.0);
    assert!(tp.is_finite() && rp.is_finite(), "AdS Penrose finite");
    let h = 1e-6;
    let num = (tortoise_kottler(1.0, -1e-308, 4.0 + h) - tortoise_kottler(1.0, -1e-308, 4.0 - h))
        / (2.0 * h);
    close(
        num,
        1.0 / Kottler::new(1.0, -1e-308).a(4.0),
        1e-6,
        "AdS tortoise at tiny lambda",
    );
    // |Λ|M² is tiny, but |Λ|r²/3 is not, once r is about 10^153. A point slope is below
    // the spacing of r* there, so the check is the increment across a wide interval.
    let k = Kottler::new(1.0, -1e-308);
    let (r0, r1) = (1e153, 1.01e153);
    let n = 2000;
    let mut quad = 0.0;
    let dr = (r1 - r0) / n as f64;
    for i in 0..n {
        let r = r0 + (i as f64 + 0.5) * dr;
        quad += dr / k.a(r);
    }
    let got = tortoise_kottler(1.0, -1e-308, r1) - tortoise_kottler(1.0, -1e-308, r0);
    close(got, quad, 1e-6 * quad, "AdS tortoise at large r");
    assert!(
        (got - (r1 - r0)).abs() > 1e-4 * (r1 - r0),
        "large-r AdS increment left the Schwarzschild one"
    );
    for (m, lam, r) in [(1e100, -1e-10, 3e100), (1e-100, -1e-10, 3e-100)] {
        let v = tortoise_kottler(m, lam, r);
        assert!(v.is_finite(), "AdS tortoise finite at M={m}, got {v}");
    }
    // |Λ| rh² overflows, but r* is a finite subnormal.
    let big = tortoise_kottler(8e307, -1e308, 10.0);
    close(
        big,
        1.312511712824626e-308,
        1e-320,
        "AdS tortoise large |Λ| rh²",
    );
    let [tp, rp] = kottler_penrose(8e307, -1e308, 1.0, 10.0);
    assert!(
        tp.is_finite() && rp.is_finite(),
        "AdS Penrose finite at large |Λ| rh²"
    );
    // rh² overflows while |Λ| rh² does not.
    let m = 2e154;
    let lam = -3e-308;
    let rh = kottler_horizons(m, lam).0;
    assert!(rh > 1e154, "horizon square overflows, rh={rh}");
    let r = 1.5 * rh;
    let h = 1e150;
    let num = (tortoise_kottler(m, lam, r + h) - tortoise_kottler(m, lam, r - h)) / (2.0 * h);
    close(
        num,
        1.0 / Kottler::new(m, lam).a(r),
        1e-6,
        "AdS tortoise when rh² overflows",
    );
    let far = tortoise_kottler(1.0, -1e-20, 1e12);
    assert!(
        far.is_finite() && far < 1e11,
        "AdS tortoise saturates, got {far}"
    );
}

#[test]
fn collapse_crosses_the_horizon_in_finite_proper_time() {
    let m = 1.0;
    let r_max = 10.0;
    let eta_h = collapse_horizon_eta(m, r_max);
    let [tau_h, r_h, u, v] = collapse_surface(m, r_max, eta_h);
    close(r_h, 2.0 * m, 1e-12, "horizon r");
    assert!(u.abs() < 1e-12 && v > 0.0, "on the future horizon");
    assert!(tau_h > 0.0 && tau_h.is_finite());
    let [_, r0, _, _] = collapse_surface(m, r_max, 0.0);
    close(r0, r_max, 1e-14, "start");
    let tau = infall_proper_time(m, r_max, 2.0 * m);
    assert!(tau > 0.0 && tau.is_finite());
    // hovering: t runs, τ runs slower
    close(
        hover_proper_time(m, 8.0, 10.0),
        10.0 * (1.0 - 2.0 / 8.0_f64).sqrt(),
        1e-15,
        "hover",
    );
    // t → ∞ as the infall approaches the horizon in Schwarzschild time, but Kruskal V stays finite
    let [_, _, _, v] = collapse_surface(m, r_max, eta_h);
    assert!(v.is_finite());
}

#[test]
fn compactification_round_trip_and_constant_curves() {
    let [u, v] = [-0.8, 1.1];
    let [tp, rp] = compactify_null(u, v);
    let [u2, v2] = expand_null(tp, rp);
    close(u2, u, 1e-14, "U");
    close(v2, v, 1e-14, "V");
    let [tp, rp] = kruskal_penrose(u, v);
    let [u2, v2] = penrose_to_kruskal(tp, rp);
    close(u2, u, 1e-14, "U again");
    close(v2, v, 1e-14, "V again");

    let m = 1.0;
    let r = 6.0;
    let [t, x] = kruskal_const_r(m, r, 0.2, true);
    let [u, v] = tx_to_uv(t, x);
    close(radius_from_uv(m, u, v), r, 1e-12, "const r");
    let [t, x] = kruskal_const_t_region_i(m, 0.0, 1.5);
    close(t, 0.0, 1e-15, "t=0 is T=0");
    close(x, 1.5, 0.0, "X");

    // Ellis: throat l = 0 is T′ = arctan t, R′ = 0
    let [tp, rp] = ellis_penrose(1.0, 0.0);
    close(rp, 0.0, 1e-15, "throat");
    let [t2, l2] = ellis_from_penrose(tp, rp);
    close(t2, 1.0, 1e-14, "t");
    close(l2, 0.0, 1e-14, "l");

    // de Sitter tortoise derivative 1/(1 − H² r²)
    let lambda: f64 = 0.12;
    let h = (lambda / 3.0).sqrt();
    let r = 0.4;
    let hh = 1e-6;
    let num = (desitter_tortoise(lambda, r + hh) - desitter_tortoise(lambda, r - hh)) / (2.0 * hh);
    close(num, 1.0 / (1.0 - h * h * r * r), 1e-6, "dS tortoise");
}

#[test]
fn region_is_continuous_across_the_interior_of_each_quadrant() {
    let m = 1.0;
    let k = Kruskal::new(m);
    // a path in region I approaching the future horizon
    for i in 1..12 {
        let r = 2.0 * m + 10f64.powi(-i);
        let [u, v] = schwarzschild_to_uv(m, 1.0, r, Region::Exterior);
        assert_eq!(k.region(&[u, v, 0.0, 0.0]), Some(Region::Exterior));
        close(k.radius(&[u, v, 0.0, 0.0]), r, 1e-9 * r.max(1.0), "r");
    }
    // Penrose of region I stays in U′ < 0, V′ > 0
    let [tp, rp] = schwarzschild_penrose(m, 0.0, 6.0, Region::Exterior);
    let [up, vp] = [tp - rp, tp + rp];
    assert!(up < 0.0 && vp > 0.0);
}
