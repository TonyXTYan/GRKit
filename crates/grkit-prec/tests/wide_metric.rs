//! `grkit-metric` on balls and big floats, against references made without the Rust code
//! (`oracle/wide_metric_ref.py`: symbolic derivatives, mpmath values of 80 to 320 digits).

// Index loops mirror the tensor notation.
#![allow(clippy::needless_range_loop)]

use grkit_metric::circular;
use grkit_metric::geodesic::trace_wide;
use grkit_metric::metric::*;
use grkit_metric::ode::{extrapolate, Options, Stop};
use grkit_metric::real::{Approximate, Real};
use grkit_metric::*;
use grkit_prec::kerr_cf::KerrCf;
use grkit_prec::mag::Mag;
use grkit_prec::problems::ORBIT;
use grkit_prec::{Ball, BigF, Scalar};
use std::collections::HashMap;

const REF: &str = include_str!("wide_metric_ref.txt");
type Ref = Ball<32>;

fn p2(e: i32) -> f64 {
    2f64.powi(e)
}

/// 10^n as a ball.
fn ten(n: i32) -> Ref {
    let t = Real::powi(Ref::from_i64(10), n.abs());
    if n < 0 {
        Ref::from_i64(1) / t
    } else {
        t
    }
}

/// A decimal such as `-1.25e-3`, as a ball that also covers one unit in its last digit.
fn decimal(s: &str) -> Ref {
    let (m, e) = s.split_once('e').unwrap_or((s, "0"));
    let e: i32 = e.parse().unwrap();
    let neg = m.starts_with('-');
    let m = m.trim_start_matches('-');
    let (i, f) = m.split_once('.').unwrap_or((m, ""));
    let mut v = Ref::zero();
    for c in i.bytes().chain(f.bytes()) {
        v = v * Ref::from_i64(10) + Ref::from_i64((c - b'0') as i64);
    }
    let exact = f.trim_end_matches('0').len() < 40; // a short decimal is exact
    let unit = ten(e - f.len() as i32);
    v = v * unit;
    if !exact {
        v = v.inflate_mag(&unit.abs_up_mag());
    }
    if neg {
        -v
    } else {
        v
    }
}

/// The rows of one case, by `kind` and index string.
fn rows(case: &str) -> HashMap<(String, String), Ref> {
    REF.lines()
        .filter(|l| l.split(' ').next() == Some(case))
        .map(|l| {
            let f: Vec<&str> = l.split(' ').collect();
            ((f[1].into(), f[2].into()), decimal(f[3]))
        })
        .collect()
}

/// Do the two enclosures meet? (They must, if both hold the true value.)
fn meets<const W: usize>(b: &Ball<W>, r: &Ref) -> bool {
    let d = b.widen::<32>().sub_b(r);
    !d.nan && d.lower_abs().is_zero()
}

fn b<const W: usize>(x: f64) -> Ball<W> {
    Ball::from_f64(x)
}

/// Radius r₊ + 2^e: closer to the horizon than any `f64`.
fn near<const W: usize>(h: &KerrNewman, e: i32) -> Ball<W> {
    h.horizons_in::<Ball<W>>().0 + Ball::from_dyadic(1, e)
}

/// Check every tensor of one case: listed components meet the reference, unlisted ones hold 0, and every ball is
/// tight to P bits less `lost` (for `g`, `g⁻¹` and `Γ`; Riemann; Kretschmann), relative to its tensor's largest
/// component.
fn check<M: Metric, const W: usize>(case: &str, m: &M, x: [Ball<W>; 4], lost: [f64; 3]) {
    let want = rows(case);
    assert!(!want.is_empty(), "{case}");
    let mut seen = 0;
    let mut tensor = |kind: &str, comps: Vec<(String, Ball<W>)>| {
        let lost = lost[match kind {
            "rie" => 1,
            "K" => 2,
            _ => 0,
        }];
        let top = comps
            .iter()
            .map(|c| c.1.abs_up_mag().log2())
            .fold(f64::NEG_INFINITY, f64::max);
        for (idx, v) in &comps {
            let at = format!("{case} {kind} {idx} at {} bits", 32 * W);
            let zero = Ref::zero();
            match want.get(&(kind.to_string(), idx.clone())) {
                Some(r) => {
                    seen += 1;
                    assert!(
                        meets(v, r),
                        "{at}: {} vs {}",
                        Scalar::to_f64(v),
                        r.mid_f64()
                    );
                }
                None => assert!(meets(v, &zero), "{at} should hold 0"),
            }
            let gone = 32.0 * W as f64 - (top - v.r.log2());
            assert!(gone <= lost, "{at}: lost {gone:.0} bits");
        }
    };
    let two = |g: &M4<Ball<W>>| {
        let mut o = vec![];
        for i in 0..4 {
            for j in i..4 {
                o.push((format!("{i}{j}"), g[i][j]));
            }
        }
        o
    };
    let g: M4<Ball<W>> = m.components(&x);
    let gi: M4<Ball<W>> = m.inverse_components(&x);
    tensor("g", two(&g));
    tensor("gi", two(&gi));
    let gam = christoffel(m, &x);
    let mut o = vec![];
    for (r, a) in gam.iter().enumerate() {
        for i in 0..4 {
            for j in i..4 {
                o.push((format!("{r}{i}{j}"), a[i][j]));
            }
        }
    }
    tensor("gam", o);
    if want.keys().any(|k| k.0 == "rie") {
        let rm = riemann(m, &x);
        let mut o = vec![];
        for (r, a) in rm.iter().enumerate() {
            for (s, c) in a.iter().enumerate() {
                for i in 0..4 {
                    for j in i + 1..4 {
                        o.push((format!("{r}{s}{i}{j}"), c[i][j]));
                    }
                }
            }
        }
        tensor("rie", o);
    }
    tensor("K", vec![("-".into(), kretschmann(m, &x))]);
    assert_eq!(
        seen,
        want.len(),
        "{case}: every reference row must be compared"
    );
    // The generic cofactor inverse is another enclosure of the same matrix.
    for ((_, u), (_, v)) in two(&inverse(&g)).iter().zip(two(&gi).iter()) {
        assert!(meets(u, &v.widen::<32>()));
    }
}

fn kn() -> KerrNewman {
    KerrNewman::new(1.0, 0.6875 + p2(-40), 0.375 + p2(-40))
}
fn spin() -> KerrNewman {
    KerrNewman::kerr(1.0, 1.0 - p2(-50))
}

const EASY: [f64; 3] = [15.0, 18.0, 28.0];

/// Every case at one width.
fn all_cases<const W: usize>() {
    let z = Ball::<W>::zero();
    check("kn", &kn(), [z, b(3.0), b(0.75), b(0.25)], EASY);
    let k = KerrSchild::new(1.0, 0.9375 + p2(-40), 0.25 + p2(-40));
    check("ks", &k, [z, b(0.75), b(0.25), b(0.625)], EASY);
    let m = ReissnerNordstrom::new(1.0, 0.625 + p2(-40));
    check("rn", &m, [z, b(2.5), b(1.0), z], EASY);
    let m = Kottler::new(1.0, p2(-8));
    check("kottler", &m, [z, b(5.0), b(1.0), z], EASY);
    let m = EllisWormhole::new(1.25 + p2(-40));
    check("ellis", &m, [z, b(-1.5), b(1.0), z], EASY);
}

/// At r₊ + 2^−100 (M = 10) and, for a = 1 − 2^−50, at r₊ + 2^−90. Boyer–Lindquist components carry powers of 1/Δ
/// there, so the connection loses log₂(1/Δ) ≈ 110 bits, Riemann twice that, and the scalar K, where the powers
/// cancel, about five times.
fn horizon_cases<const W: usize>() {
    let z = Ball::<W>::zero();
    let h = KerrNewman::kerr(10.0, 9.0);
    let lost = [125.0, 245.0, 600.0];
    check("kerr9", &h, [z, near(&h, -100), b(1.0), z], lost);
    let h = spin();
    check("spin", &h, [z, near(&h, -90), b(1.25), z], lost);
}

#[test]
fn balls_enclose_the_references_at_128_bits() {
    all_cases::<4>();
}
#[test]
fn balls_enclose_the_references_at_256_bits() {
    all_cases::<8>();
    horizon_cases::<8>();
}
#[test]
fn balls_enclose_the_references_at_512_bits() {
    all_cases::<16>();
    horizon_cases::<16>();
}
#[test]
fn balls_enclose_the_references_at_1024_bits() {
    all_cases::<32>();
    horizon_cases::<32>();
}

/// The bits lost at the horizon belong to the chart. In Kerr–Schild coordinates, regular there, 256 bits prove K at
/// the same point to over 200.
#[test]
fn kerr_schild_keeps_the_digits_at_the_horizon() {
    type B = Ball<8>;
    let h = KerrNewman::kerr(10.0, 9.0);
    let (x, _) = kerr_schild::bl_to_ks(&h, &[B::zero(), near(&h, -100), b(1.0), B::zero()]);
    let k = kretschmann(&KerrSchild::kerr(10.0, 9.0), &x);
    assert!(meets(&k, &rows("kerr9")[&("K".into(), "-".into())]));
    assert!(k.rel_bits() > 200.0, "{}", k.rel_bits());
}

/// The field equations, proven at a point: every Ricci ball of a vacuum hole holds 0 with a radius near 2^−P, and
/// Kottler's hold Λg.
#[test]
fn field_equations_hold_inside_the_balls() {
    type B = Ball<8>;
    let x = [B::zero(), b(2.5), b(0.75), B::zero()];
    let ks = [B::zero(), b(0.75), b(0.25), b(0.625)];
    for r in [
        ricci(&KerrNewman::kerr(1.0, 0.9), &x),
        ricci(&KerrSchild::kerr(1.0, 0.9), &ks),
    ] {
        for v in r.iter().flatten() {
            assert!(meets(v, &Ref::zero()) && v.radius_f64() < 1e-65);
        }
    }
    let m = Kottler::new(1.0, 3e-3);
    let (r, g): (_, M4<B>) = (ricci(&m, &x), m.components(&x));
    for i in 0..4 {
        for j in 0..4 {
            let d = r[i][j] - B::from_f64(3e-3) * g[i][j];
            assert!(meets(&d, &Ref::zero()) && d.radius_f64() < 1e-65);
        }
    }
}

/// A wide input ball: Γ over r ∈ [3 − 2^−10, 3 + 2^−10], θ ∈ [¾ ± 2^−12] holds Γ at every sampled point inside, so
/// dual-number derivatives over balls are enclosures over a region and not only at a point.
#[test]
fn derivatives_enclose_over_a_region() {
    type B = Ball<4>;
    let (h, z) = (kn(), B::zero());
    let wide = christoffel(
        &h,
        &[
            z,
            b::<4>(3.0).inflate_mag(&Mag::pow2(-10)),
            b::<4>(0.75).inflate_mag(&Mag::pow2(-12)),
            z,
        ],
    );
    let mut moved = false;
    for i in -4..=4 {
        for j in -4..=4 {
            let x = [
                z,
                b(3.0 + i as f64 * p2(-12)),
                b(0.75 + j as f64 * p2(-14)),
                z,
            ];
            let pt = christoffel(&h, &x);
            for (u, v) in wide
                .iter()
                .flatten()
                .flatten()
                .zip(pt.iter().flatten().flatten())
            {
                // |v − mid u| + rad v ≤ rad u, up to v's own 2^−110.
                let d = (*v - u.mid_ball()).abs_up_mag();
                assert!(d.log2() <= u.r.log2() + 1e-12, "{u:?} {v:?}");
                moved |= d.log2() > -20.0;
            }
        }
    }
    assert!(moved, "the samples must differ from the midpoint");
}

/// The constants that arithmetic builds (a², Λ/3) are enclosed, not rounded through `f64`. The rounded versions
/// are provably different numbers, so using one as if exact would break the certificate.
#[test]
fn constants_are_not_rounded_through_f64() {
    type B = Ball<8>;
    let a = 0.9f64;
    let r = b::<8>(3.0);
    let del = KerrNewman::kerr(1.0, a).delta(r);
    let exact = r * r - b(2.0) * r + b(a) * b(a);
    assert!(meets(&del, &exact.widen()));
    assert!(!meets(&del, &(r * r - b(2.0) * r + b(a * a)).widen()));
    let l = p2(-8);
    let am = Kottler::new(1.0, l).a(r);
    assert!(!meets(
        &am,
        &(b::<8>(1.0) - b(2.0) / r - b::<8>(l / 3.0) * r * r).widen()
    ));
    // π/2 too: on the exact equator cos θ holds 0; at the nearest f64 it does not.
    assert!(meets(&Real::cos(<B as Real>::half_pi()), &Ref::zero()));
    assert!(!meets(&Real::cos(b::<8>(f64::half_pi())), &Ref::zero()));
}

/// Branches answer only what is proven.
#[test]
fn undecided_branches_are_not_guessed() {
    type B = Ball<4>;
    let fuzzy = b::<4>(0.0).inflate_mag(&Mag::pow2(-20));
    assert_eq!(fuzzy.at_least(b(0.0)), None);
    assert_eq!(b::<4>(1.0).at_least(fuzzy), Some(true));
    assert_eq!(fuzzy.at_least(b(1.0)), Some(false));
    assert!(!Real::is_zero(fuzzy) && Real::is_zero(B::zero()));
    assert_eq!(B::nan().at_least(b(0.0)), None);

    let h = KerrNewman::kerr(1.0, 0.9);
    let x = [B::zero(), b(6.0), B::half_pi(), B::zero()];
    let z = B::zero();
    // The completed momentum is on the mass shell, for both roots and every component.
    for (idx, p) in [
        (1, [b(-0.95), z, b(0.5), b(2.5)]),
        (2, [b(-0.95), z, z, b(2.5)]),
        (0, [z, b(0.1), b(0.5), b(2.5)]),
    ] {
        for sign in [1.0, -1.0] {
            let q = complete_momentum(&h, &x, &p, idx, 1.0, sign);
            let n = norm_covector(&h, &x, &q) + b(1.0);
            assert!(meets(&n, &Ref::zero()) && n.radius_f64() < 1e-32);
            assert_eq!(q[idx].at_least(z), Some(sign > 0.0));
        }
    }
    // No real root, or two roots the ball cannot order: NaN, not a guess.
    let none = complete_momentum(&h, &x, &[b(-0.1), z, z, b(9.0)], 1, 1.0, 1.0);
    assert!(none[1].nan);
    let vague = [fuzzy + b(-0.95), z, z, b(2.5)];
    assert!(!complete_momentum(&h, &x, &vague, 1, 1.0, 1.0)[1].nan);
    // p_θ = 0 exactly at the double root: E from the equatorial potential, one ball wide.
    let e = complete_momentum(&h, &x, &[z, z, z, b(2.5)], 0, 1.0, -1.0)[0];
    assert!(complete_momentum(&h, &x, &[e, z, z, b(2.5)], 1, 1.0, 1.0)[1].nan);
}

/// An exact linear constraint is distinguished from an interval containing zero.
#[test]
fn complete_momentum_linear_in_certified_arithmetic() {
    // Constant regular null-coordinate metric: inverse t–x block [-2,1;1,0].
    struct NullChart;
    impl Metric for NullChart {
        const COORDS: [&'static str; 4] = ["t", "x", "y", "z"];
        const CHART: &'static str = "null-coordinate fixture";
        fn components<T: Real>(&self, _: &[T; 4]) -> M4<T> {
            let z = T::cst(0.0);
            let o = T::cst(1.0);
            [
                [z, o, z, z],
                [o, T::cst(2.0), z, z],
                [z, z, o, z],
                [z, z, z, o],
            ]
        }
        fn inverse_components<T: Real>(&self, _: &[T; 4]) -> M4<T> {
            let z = T::cst(0.0);
            let o = T::cst(1.0);
            [
                [T::cst(-2.0), o, z, z],
                [o, z, z, z],
                [z, z, o, z],
                [z, z, z, o],
            ]
        }
    }
    type B = Ball<4>;
    let x = [B::zero(); 4];
    let z = B::zero();
    for sign in [-1.0, 1.0] {
        let p = complete_momentum(&NullChart, &x, &[b(-1.0), z, z, z], 1, 1.0, sign);
        assert!(Real::is_zero(p[1] - b(-0.5)));
        assert!(Real::is_zero(norm_covector(&NullChart, &x, &p) + b(1.0)));
        let fuzzy = z.inflate_mag(&Mag::pow2(-20));
        let ambiguous = complete_momentum(&NullChart, &x, &[fuzzy, z, z, z], 1, 1.0, sign);
        assert!(ambiguous[1].nan);
    }
}

/// Circular orbits run in balls as well: Kerr's E and L at r = 6, a = 9/10 (M = 10 units) from the closed form.
#[test]
fn circular_orbit_energy_is_enclosed() {
    type B = Ball<8>;
    let h = KerrNewman::kerr(10.0, 9.0);
    let r = b::<8>(60.0);
    let (e, _) = circular::energy_momentum(&h, r, true);
    // Bardeen–Press–Teukolsky with u = √(M/r), χ = 9/10: E = (1 − 2u² + χu³)/√(1 − 3u² + 2χu³).
    let u = Real::sqrt(b::<8>(10.0) / r);
    let chi = b::<8>(9.0) / b(10.0);
    let u2 = u * u;
    let want = (b::<8>(1.0) - b(2.0) * u2 + chi * u2 * u)
        / Real::sqrt(b::<8>(1.0) - b(3.0) * u2 + b(2.0) * chi * u2 * u);
    assert!(meets(&e, &want.widen()) && e.rel_bits() > 225.0);
    let _: B = e;
}

fn opts(tol: f64) -> Options {
    Options {
        rtol: tol,
        atol: tol,
        h0: 0.1,
        max_steps: 100_000,
        ..Options::default()
    }
}

/// |x − reference|, as `f64`.
fn off<const W: usize>(x: &BigF<W>, r: &Ref) -> f64 {
    (x.0.widen::<32>() - *r).mid_f64().abs()
}

/// An ingoing principal null ray from r = 4 to r₊ + 2^e: elapsed t and φ.
fn principal_ray<T: Approximate>(h: &KerrNewman, r1: T, tol: f64) -> (T, T) {
    let (z, one, r0) = (T::cst(0.0), T::cst(1.0), T::cst(4.0));
    let a = T::cst(h.a);
    let s = one.sin();
    // dr/dλ = −E, θ fixed, L = aE sin²θ, so p_r = −Σ/Δ·E.
    let sig = r0 * r0 + a * a * one.cos() * one.cos();
    let y0 = [z, r0, one, z, -one, -(sig / h.delta(r0)), z, a * s * s];
    let tr = trace_wide(h, y0, r0 - r1, opts(tol), |_| None, None);
    assert_eq!(tr.stop, Stop::End);
    (tr.y[0], tr.y[3])
}

/// A stepped ray against the closed form. Near the horizon dt/dr ~ 1/Δ, so an error of 1e-40 in r becomes one of
/// 1e-40/Δ in t: the loss belongs to the coordinate, not to the integrator.
fn ray_matches(case: &str, h: KerrNewman, e: i32, within: f64) {
    type F = BigF<8>;
    let want = rows(case);
    let r1 = h.horizons_in::<F>().0 + F::from_dyadic(1, e);
    let (t, phi) = principal_ray(&h, r1, 1e-40);
    for (v, k) in [(t, "t"), (phi, "phi")] {
        let d = off(&v, &want[&(k.into(), "-".into())]);
        assert!(d < within, "{case} {k}: {d:e}");
    }
}

/// To r₊ + 2^−60, where r itself is no longer an `f64`.
#[test]
fn stepped_ray_reaches_the_horizon() {
    ray_matches("ray9", KerrNewman::kerr(1.0, 0.875), -60, 1e-20);
}

/// At a = 1 − 2^−40, where r₊ − r₋ is 1e-6 and Δ ~ 1e-15.
#[test]
fn stepped_ray_at_nearly_extremal_spin() {
    ray_matches("rayx", KerrNewman::kerr(1.0, 1.0 - p2(-40)), -30, 1e-22);
}

/// A bound Kerr–Newman orbit through apocentre, against quadratures of Carter's equations: the Hamiltonian form
/// at 256 bits, with the invariants held.
#[test]
fn stepped_orbit_matches_the_quadratures() {
    type F = BigF<8>;
    let h = KerrNewman::new(1.0, 0.75, 0.5);
    let want = rows("orbit");
    let lam = BigF(want[&("lambda".into(), "-".into())].widen::<8>().mid_ball());
    let f = <F as Real>::cst;
    let y0 = [0.0, 8.0, 1.25, 0.0, -0.9375, 0.125, 2.0, 2.5].map(f);
    let car = |x: &[F; 4], p: &[F; 4]| h.carter(x, p);
    let tr = trace_wide(&h, y0, lam, opts(1e-45), |_| None, Some(&car));
    assert_eq!(tr.stop, Stop::End);
    for i in 0..8 {
        let d = off(&tr.y[i], &want[&("y".into(), i.to_string())]);
        assert!(d < 1e-38, "y[{i}]: {d:e}");
    }
    assert!(tr.norm_drift < 1e-40 && tr.extra_drift < 1e-40);
    // E and L to the last bit: ∂_t g and ∂_φ g are exact zeros.
    assert_eq!((tr.y[4], tr.y[7]), (y0[4], y0[7]));
}

/// The two routes inside GRKit: Hamilton's equations and the separated Mino equations, both stepped in Mino time,
/// must land in the certified closed-form balls of `kerr_cf`.
#[test]
fn stepped_orbits_land_in_the_certified_closed_form() {
    type F = BigF<8>;
    let o = ORBIT;
    let h = KerrNewman::kerr(1.0, o.a);
    let lam = 4.125;
    let [r, z, t, phi] = KerrCf::<Ball<16>>::new(&o).at(&Ball::from_f64(lam));
    // `kerr_cf` starts at the exact pericentre root, not at the rounded r0.
    let r0 = BigF(KerrCf::<Ball<16>>::new(&o).roots[1].widen::<8>().mid_ball());
    let f = <F as Real>::cst;
    let (n, hp, pth) = (f(0.0), F::half_pi(), -Real::sqrt(f(o.q)));
    let near = |s: [F; 4], what: &str| {
        let c = Real::cos(s[2]);
        for (u, v) in [(s[1], r), (c, z), (s[0], t), (s[3], phi)] {
            let d = off(&u, &v.widen::<32>());
            assert!(d < 1e-36 && v.radius_f64() < 1e-60, "{what}: {d:e}");
        }
    };
    let y0 = [n, r0, hp, n, f(-o.e), n, pth, f(o.l)];
    let ham = extrapolate(
        |y: &[F; 8]| {
            let g: M4<F> = h.components(&[y[0], y[1], y[2], y[3]]);
            geodesic_rhs(&h, y).map(|v| g[2][2] * v) // Σ = g_θθ
        },
        y0,
        f(lam),
        opts(1e-44),
        |_| None,
        |_, _| {},
    );
    near([ham.y[0], ham.y[1], ham.y[2], ham.y[3]], "Hamilton");
    let c = Constants {
        e: f(o.e),
        l: f(o.l),
        carter: f(o.q),
        mu2: f(1.0),
    };
    let mino = extrapolate(
        |y| h.mino_rhs(y, &c),
        [n, r0, hp, n, n, pth],
        f(lam),
        opts(1e-44),
        |_| None,
        |_, _| {},
    );
    near([mino.y[0], mino.y[1], mino.y[2], mino.y[3]], "Mino");
}

/// The integrator converges to what is asked, in `f64` and at 512 bits: y″ = −y over 10 radians.
#[test]
fn extrapolation_reaches_the_tolerance() {
    fn run<T: Approximate>(tol: f64) -> (T, usize) {
        let o = extrapolate(
            |y: &[T; 2]| [y[1], -y[0]],
            [T::cst(0.0), T::cst(1.0)],
            T::cst(10.0),
            opts(tol),
            |_| None,
            |_, _| {},
        );
        (o.y[0] - T::cst(10.0).sin(), o.steps)
    }
    assert!(run::<f64>(1e-13).0.abs() < 2e-12);
    let (e, steps) = run::<BigF<16>>(1e-120);
    assert!(Real::val(e).abs() < 1e-117, "{:e}", Real::val(e));
    assert!(steps < 250, "{steps}");
}

/// π, ln 2, sin and cos at 1024 bits, beyond the 512-bit constants the narrower balls use.
#[test]
fn elementary_functions_at_1024_bits() {
    type B = Ball<32>;
    assert!(B::pi_b().rel_bits() > 1015.0 && B::ln2().rel_bits() > 1015.0);
    let (s, c) = Real::sin_cos(B::pi_b() / b(3.0));
    assert!(meets(&c, &decimal("0.5")) && c.rel_bits() > 1010.0);
    let q = s * s - b(0.75);
    assert!(meets(&q, &Ref::zero()) && q.radius_f64() < 1e-300);
    let e = <B as grkit_prec::real::Real>::exp(&B::ln2()) - b(2.0);
    assert!(meets(&e, &Ref::zero()) && e.radius_f64() < 1e-295);
    let l = <B as Scalar>::ln(&b(2.0)) - B::ln2();
    assert!(meets(&l, &Ref::zero()) && l.radius_f64() < 1e-295);
}
