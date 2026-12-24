//! Measured holes, points and rays; and the sign conventions. Each against a closed form differentiated by hand, a
//! second route through the same physics, or sampling.

use grkit_metric::circular;
use grkit_metric::conventions::{Conventions, Object};
use grkit_metric::geodesic::{equatorial_deflection, trace, trace_wide};
use grkit_metric::measured::MeasuredHole;
use grkit_metric::metric::{
    christoffel, complete_momentum, geodesic_rhs, kretschmann, norm_covector, ricci, riemann, M4,
};
use grkit_metric::ode::{Options, Stop};
use grkit_metric::real::Real;
use grkit_metric::{KerrNewman, KerrSchild, Kottler, Metric, ReissnerNordstrom};
use srkit_core::systems::{Charge, Constants, Dim, UnitSystem};
use srkit_core::units::{GM_SUN_MEASURED, G_NEWTON_MEASURED};
use srkit_uncertain::{through, Uncertain};

fn close(a: f64, b: f64, tol: f64) {
    assert!((a / b - 1.0).abs() <= tol, "{a:e} is not {b:e} to {tol:e}");
}

/// Kerr's horizon by hand: r₊ = M(1 + √(1 − χ²)), so ∂r₊/∂M = r₊/M at fixed χ and ∂r₊/∂χ = −Mχ/√(1 − χ²).
#[test]
fn a_horizon_from_mass_and_spin() {
    let [m, chi] = Uncertain::independent([4.0, 0.8], [0.1, 0.02]);
    let h = MeasuredHole::from_spin(m, chi);
    let rp = h.through(|h| [h.horizons().0]).out[0];
    close(rp.v, 4.0 * 1.6, 1e-15);
    close(rp.d[0], 1.6 * 0.1, 1e-12);
    close(rp.d[1], -4.0 * 0.8 / 0.6 * 0.02, 1e-4); // the steps' own error, at σ_χ = 0.02
                                                   // the same through the formula with exact derivatives
    let exact = h.m + (h.m * h.m - h.a * h.a).sqrt();
    close(exact.d[1], -4.0 * 0.8 / 0.6 * 0.02, 1e-14);
    close(exact.h[1][1], rp.h[1][1], 1e-3);
    // if M and a are wrongly taken as independent, the mass's error counts with the wrong slope
    let [m2, a2] = Uncertain::independent([4.0, 3.2], [0.1, h.a.sigma()]);
    let wrong = MeasuredHole::new(m2, a2, 0.0.into()).through(|h| [h.horizons().0]);
    assert!(wrong.out[0].sigma() > 1.5 * rp.sigma());
}

/// The mass is a scale: any ratio of two lengths of one hole is free of its error, exactly the point of a = χM.
#[test]
fn the_mass_cancels_from_ratios() {
    let [m, chi] = Uncertain::independent([1.0, 0.5], [0.2, 0.03]);
    let h = MeasuredHole::from_spin(m, chi);
    let t = h.through(|h| {
        [
            h.isco_kerr(true),
            h.photon_orbit_kerr(true),
            h.horizons().0,
            h.isco_kerr(true) / h.horizons().0,
        ]
    });
    for r in &t.out[..3] {
        assert!(r.d[0].abs() > 0.1);
        assert!((*r / m).d[0].abs() < 1e-14);
    }
    let ratio = t.out[0] / t.out[2];
    assert!(ratio.d[0].abs() < 1e-14 && t.out[3].d[0].abs() < 1e-14);
    close(ratio.d[1], t.out[3].d[1], 1e-5);
}

/// Near extremal spin r_isco/M = 1 + (4(1 − χ))^⅓ + …, whose slope runs away. The flag, the steps and the sampler must
/// all say so.
#[test]
fn an_isco_near_extremal_spin_is_not_linear() {
    let [m, chi] = Uncertain::independent([1.0, 0.99], [0.0, 0.004]);
    let h = MeasuredHole::from_spin(m, chi);
    let t = h.through(|h| [h.isco_kerr(true)]);
    assert!(!t.is_linear(0), "{:?}", t.higher);
    let mut buf = vec![0.0; 100_000];
    // the closed form goes on past χ = 1, where there is no horizon, so ask for one
    let isco = |h: KerrNewman, []: [f64; 0]| {
        if h.horizons().0.is_nan() {
            f64::NAN
        } else {
            h.isco_kerr(true)
        }
    };
    let mc = h.monte_carlo(&[], isco, 11, &mut buf);
    // P(χ > 1) = P(ξ > 2.5) = 0.62%: no hole at all
    assert!((mc.outside as f64 / 1e5 - 0.0062).abs() < 1e-3, "{mc:?}");
    assert!((mc.median - mc.low) / (mc.high - mc.median) > 1.2, "{mc:?}");
    // at χ = 0.5 ± 0.03 the three routes agree
    let [m, chi] = Uncertain::independent([1.0, 0.5], [0.0, 0.03]);
    let h = MeasuredHole::from_spin(m, chi);
    let t = h.through(|h| [h.isco_kerr(true)]);
    assert!(t.is_linear(0));
    let mc = h.monte_carlo(&[], |h, []| h.isco_kerr(true), 11, &mut buf);
    close(t.out[0].sigma(), mc.sigma, 0.01);
    close(t.out[0].mean(), mc.mean, 2e-4);
}

/// The static clock rate near a horizon: slope M/(r²f) by hand where it is linear, flagged at 3.5σ, NaN within 2σ.
#[test]
fn a_clock_near_a_horizon() {
    let f = |h: KerrNewman, [r]: [f64; 1]| {
        let g: M4<f64> = h.components(&[0.0, r, core::f64::consts::FRAC_PI_2, 0.0]);
        [libm::sqrt(-g[0][0])]
    };
    let at = |r0: f64, s: f64| {
        let [m, r] = Uncertain::independent([1.0, r0], [0.0, s]);
        let h = MeasuredHole::from_spin(m, 0.0.into());
        (h.through_with(&[r], f), h, r)
    };
    let (t, ..) = at(10.0, 0.05);
    let rate = libm::sqrt(0.8);
    close(t.out[0].d[1], 0.05 / (100.0 * rate), 1e-6);
    assert!(t.is_linear(0));
    // f ≈ (r − 2M)/2M there, a square root's edge: q = σ/(√8 (r − 2M))
    assert!(!at(2.003, 0.001).0.is_linear(0));
    assert!(at(2.005, 0.001).0.is_linear(0));
    let (t, h, r) = at(2.0015, 0.001);
    assert!(t.out[0].sigma().is_nan() && !t.is_linear(0));
    let mut buf = vec![0.0; 100_000];
    let mc = h.monte_carlo(&[r], |h, x| f(h, x)[0], 2, &mut buf);
    // P(ξ < −1.5) = 6.7% of the draws are inside
    assert!((mc.outside as f64 / 1e5 - 0.0668).abs() < 3e-3, "{mc:?}");
}

/// Metric, connection, curvature and geodesic equations at an uncertain point: exact derivatives against steps of the
/// `f64` code, and the Kretschmann scalar 48M²/r⁶ by hand.
#[test]
fn curvature_at_an_uncertain_point() {
    type U = Uncertain<2>;
    let h = KerrNewman::kerr(1.0, 0.7);
    let [r, th] = U::correlated([6.0, 1.1], [[1e-6, 4e-7], [4e-7, 1e-6]]).unwrap();
    let x = [U::exact(0.0), r, th, U::exact(0.3)];
    let at = |[r, th]: [f64; 2]| [0.0, r, th, 0.3];
    let g: M4<U> = h.components(&x);
    let gam = christoffel(&h, &x);
    let k: U = kretschmann(&h, &x);
    let steps = through(
        |p| {
            let x = at(p);
            let (g, c) = (h.components(&x), christoffel(&h, &x));
            [
                g[0][3],
                g[1][1],
                c[1][0][0],
                c[2][3][3],
                kretschmann(&h, &x),
            ]
        },
        &[r, th],
    );
    for (exact, by_steps) in [g[0][3], g[1][1], gam[1][0][0], gam[2][3][3], k]
        .iter()
        .zip(steps.out)
    {
        close(exact.v, by_steps.v, 1e-13);
        for k in 0..2 {
            assert!((exact.d[k] - by_steps.d[k]).abs() < 1e-8 * exact.sigma());
        }
    }
    let s = KerrNewman::kerr(1.0, 0.0);
    let k: U = kretschmann(&s, &x);
    close(k.v, 48.0 / 6f64.powi(6), 1e-12);
    close(k.sigma() / k.v, 6.0 * 1e-3 / 6.0, 1e-9);
    // d²(r⁻⁶)/dr² = 42 r⁻⁸
    close(k.h[0][0], 48.0 * 42.0 / 6f64.powi(8) * 1e-6, 1e-9);
    // a momentum completed on the shell stays there, slopes and all
    let p = [U::exact(-0.95), U::exact(0.0), U::exact(1.0), U::exact(2.5)];
    let p = complete_momentum(&h, &x, &p, 1, 1.0, -1.0);
    let n = norm_covector(&h, &x, &p) + 1.0;
    assert!(n.v.abs() < 1e-13 && n.sigma() < 1e-15 && p[1].sigma() > 1e-6);
    let y = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
    let rhs = geodesic_rhs(&h, &y);
    assert!(rhs[4].is_zero() && rhs[7].is_zero()); // E and L: no error can enter
    assert!(rhs[5].sigma() > 0.0);
    // the circular-orbit finder, through nested duals: Kepler, Ω = M^½/(r^{3/2} + aM^½)
    let w = circular::omega(&h, r, true);
    let want = 1.0 / (r.powf(1.5) + 0.7);
    close(w.d[0], want.d[0], 1e-12);
    close(w.h[0][0], want.h[0][0], 1e-11);
}

/// The spread of a starting point carried along an orbit: by the integrator in `Uncertain`, against the same orbit run
/// from displaced points in `f64`.
#[test]
fn a_spread_follows_a_geodesic() {
    type U = Uncertain<2>;
    let h = KerrNewman::kerr(1.0, 0.6);
    let [r, l] = U::independent([10.0, 3.8], [1e-4, 1e-4]);
    let half = core::f64::consts::FRAC_PI_2;
    let opts = Options {
        rtol: 1e-11,
        atol: 1e-13,
        ..Options::default()
    };
    let x = [U::exact(0.0), r, U::exact(half), U::exact(0.0)];
    let p = [U::exact(-0.97), U::exact(0.0), U::exact(0.0), l];
    let p = complete_momentum(&h, &x, &p, 1, 1.0, 1.0);
    let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
    let end = trace_wide(&h, y0, U::exact(150.0), opts, |_| None, None);
    assert_eq!(end.stop, Stop::End);
    let end = end.y;
    let run = |[r, l]: [f64; 2]| {
        let x = [0.0, r, half, 0.0];
        let p = complete_momentum(&h, &x, &[-0.97, 0.0, 0.0, l], 1, 1.0, 1.0);
        let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
        let y = trace(&h, y0, 150.0, opts, |_| None, None).y;
        [y[0], y[1], y[3], y[5]]
    };
    let steps = through(run, &[r, l]).out;
    for (a, b) in [end[0], end[1], end[3], end[5]].iter().zip(steps) {
        assert!((a.v - b.v).abs() < 1e-8);
        for k in 0..2 {
            assert!((a.d[k] - b.d[k]).abs() < 2e-5 * b.sigma(), "{a:?} {b:?}");
        }
    }
    // the shell holds along the way with all its slopes
    let (x, p) = (
        [end[0], end[1], end[2], end[3]],
        [end[4], end[5], end[6], end[7]],
    );
    let n = norm_covector(&h, &x, &p);
    assert!((n.v + 1.0).abs() < 1e-10 && n.sigma() < 1e-9);
}

/// Light with an uncertain impact parameter: far out dα/db = −4M/b² (1 + 15πM/8b + …); near the critical ray, where
/// α ≈ −ln(b/b_c − 1), the linear answer is refused.
#[test]
fn a_ray_with_an_uncertain_impact_parameter() {
    let h = KerrNewman::kerr(1.0, 0.0);
    let bend = |[b]: [f64; 1]| {
        let o = Options {
            rtol: 1e-11,
            atol: 1e-13,
            ..Options::default()
        };
        [equatorial_deflection(&h, b, 1e6, 2.01, o).alpha]
    };
    let far = through(bend, &[Uncertain::<1>::source(1000.0, 5.0, 0)]);
    let slope = -4.0 / 1e6 * (1.0 + 15.0 * core::f64::consts::PI / 8.0 / 1000.0);
    close(far.out[0].d[0], 5.0 * slope, 1e-4);
    assert!(far.is_linear(0));
    let bc = 27f64.sqrt();
    let near = through(bend, &[Uncertain::<1>::source(bc * 1.02, bc * 0.006, 0)]);
    assert!(!near.is_linear(0));
    // α = −ln x + const: d = −σ/x, h = σ²/x², so q = σ/(√2 x)
    close(near.out[0].nonlinearity(), 0.3 / 2f64.sqrt(), 0.1);
}

/// Kilograms or GM in, a shadow's angular size out: 2√27 GM/(c²D). Mass and distance of one fit are correlated.
#[test]
fn from_si_to_an_angle() {
    let metres = UnitSystem::geometrised(1.0, Charge::Gaussian);
    let k = Constants::<4>::measured(0, None);
    let sun = GM_SUN_MEASURED.source::<4>(1);
    let pc = srkit_core::units::PARSEC;
    let (sm, sd, rho) = (0.012e6, 9.0, 0.9);
    let cov = [[sm * sm, rho * sm * sd], [rho * sm * sd, sd * sd]];
    let [m, d] = Uncertain::<2>::correlated([4.297e6, 8277.0], cov).unwrap();
    // place the fit's two sources beside G and the Sun's GM
    let lift = |u: Uncertain<2>| Uncertain::<4> {
        v: u.v,
        d: [0.0, 0.0, u.d[0], u.d[1]],
        h: [[0.0; 4]; 4],
    };
    let (m, d) = (lift(m), lift(d));
    let length = metres.from_si_uncertain(m * sun, Dim::GRAVITATIONAL_PARAMETER, &k);
    let hole = MeasuredHole::from_spin(length, 0.0.into());
    let edge = hole.through_with(&[d * pc], |h, [d]| {
        // the spherical photon orbit of a hole that does not turn: b = √27 M
        [2.0 * 27f64.sqrt() * h.m / d * (180.0 / core::f64::consts::PI) * 3.6e9]
    });
    let e = edge.out[0];
    close(e.v, 53.26, 1e-3);
    // relative variance of M/D: a² + b² − 2ρab
    let (a, b) = (sm / 4.297e6, sd / 8277.0);
    close(
        e.sigma() / e.v,
        libm::sqrt(a * a + b * b - 2.0 * rho * a * b),
        1e-4,
    );
    // no error of G at all, though it is 100 times the Sun's GM's... it never entered
    assert!(e.d[0] == 0.0 && e.d[1] != 0.0);
    // the mass in kg does carry it
    close(
        (m * sun / k.g).d[0] / (m * sun / k.g).v,
        -G_NEWTON_MEASURED.relative(),
        1e-9,
    );
}

/// −g, a metric in the other signature.
struct Flipped<M>(M);
impl<M: Metric> Metric for Flipped<M> {
    const COORDS: [&'static str; 4] = M::COORDS;
    const CHART: &'static str = M::CHART;
    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        self.0.components(x).map(|r| r.map(|c| -c))
    }
}

/// The signature's part of the table, computed: run the whole curvature code on −g and compare.
#[test]
fn flipping_the_signature_does_what_the_table_says() {
    fn check<M: Metric + Copy>(m: M, x: [f64; 4]) {
        let c = Conventions::LANDAU_LIFSHITZ; // (−, +, +): only the metric differs
        let f = Flipped(m);
        let same = |a: f64, b: f64, o: Object, size: f64| {
            assert!(
                (a * c.sign(o) - b).abs() <= 1e-12 * size.max(1e-3),
                "{o:?} {a} {b}"
            );
        };
        let (g, gf): (M4<f64>, M4<f64>) = (m.components(&x), f.components(&x));
        let (gi, gfi) = (m.inverse_components(&x), f.inverse_components(&x));
        let (ga, gaf) = (christoffel(&m, &x), christoffel(&f, &x));
        let (r, rf) = (riemann(&m, &x), riemann(&f, &x));
        let (ri, rif) = (ricci(&m, &x), ricci(&f, &x));
        let (mut s, mut sf) = (0.0, 0.0);
        for a in 0..4 {
            for b in 0..4 {
                same(g[a][b], gf[a][b], Object::Metric, 1.0);
                same(gi[a][b], gfi[a][b], Object::InverseMetric, 1.0);
                same(ri[a][b], rif[a][b], Object::Ricci, 1.0);
                s += gi[a][b] * ri[a][b];
                sf += gfi[a][b] * rif[a][b];
                for p in 0..4 {
                    same(ga[p][a][b], gaf[p][a][b], Object::Christoffel, 10.0);
                    for q in 0..4 {
                        same(r[p][q][a][b], rf[p][q][a][b], Object::Riemann, 10.0);
                        let (low, lowf) = (0..4).fold((0.0, 0.0), |(u, v), e| {
                            (u + g[p][e] * r[e][q][a][b], v + gf[p][e] * rf[e][q][a][b])
                        });
                        same(low, lowf, Object::RiemannLowered, 100.0);
                    }
                }
            }
        }
        same(s, sf, Object::RicciScalar, 1.0);
        for a in 0..4 {
            for b in 0..4 {
                let (e, ef) = (
                    ri[a][b] - 0.5 * s * g[a][b],
                    rif[a][b] - 0.5 * sf * gf[a][b],
                );
                same(e, ef, Object::Einstein, 1.0);
            }
        }
        same(
            kretschmann(&m, &x),
            kretschmann(&f, &x),
            Object::Kretschmann,
            1.0,
        );
        let p = [-0.9, 0.2, 0.7, 2.1];
        let down = p.map(|p| p * c.sign(Object::Covector));
        same(
            norm_covector(&m, &x, &p),
            norm_covector(&f, &x, &down),
            Object::Norm,
            1.0,
        );
        // u^μ = g^μν p_ν comes out the same
        let (u, uf) = (
            grkit_metric::metric::raise(&m, &x, &p),
            grkit_metric::metric::raise(&f, &x, &down),
        );
        for k in 0..4 {
            same(u[k], uf[k], Object::Vector, 1.0);
        }
    }
    let x = [0.0, 5.0, 1.1, 0.4];
    check(KerrNewman::new(1.0, 0.6, 0.3), x);
    check(Kottler::new(1.0, 1e-2), x);
    check(ReissnerNordstrom::new(1.0, 0.8), x);
    check(KerrSchild::kerr(1.0, 0.6), [0.0, 4.0, 1.0, 2.0]);
}

/// Einstein's equation holds in all eight conventions, with the constant S3·8π: checked on the field of a charge,
/// T_μν = (F_μα F_ν^α − ¼ g F²)/4π with F_tr = Q/r². T_tt = E²/8π·f > 0.
#[test]
fn einsteins_equation_in_all_eight() {
    let (m, q, r, th) = (1.0, 0.8, 5.0, 1.1f64);
    let h = ReissnerNordstrom::new(m, q);
    let x = [0.0, r, th, 0.0];
    let (ri, g) = (ricci(&h, &x), h.components(&x));
    let e = q / (r * r);
    let f = 1.0 - 2.0 * m / r + q * q / (r * r);
    let s = e * e / (8.0 * core::f64::consts::PI);
    let t = [f * s, -s / f, r * r * s, (r * th.sin()).powi(2) * s];
    let gi: M4<f64> = h.inverse_components(&x);
    let scalar: f64 = (0..4).map(|k| gi[k][k] * ri[k][k]).sum();
    for n in 0..8 {
        let c = Conventions::from_signs(n & 1 == 0, n & 2 == 0, n & 4 == 0);
        let (s1, s2, s3) = c.signs();
        for k in 0..4 {
            let ricci_c = ri[k][k] * c.sign(Object::Ricci);
            let g_c = g[k][k] * c.sign(Object::Metric);
            let r_c = scalar * c.sign(Object::RicciScalar);
            let einstein = ricci_c - 0.5 * r_c * g_c;
            close(
                einstein,
                s3 as f64 * 8.0 * core::f64::consts::PI * t[k],
                1e-11,
            );
            close(
                einstein,
                (ri[k][k] - 0.5 * scalar * g[k][k]) * c.sign(Object::Einstein),
                1e-11,
            );
        }
        assert_eq!(c.sign(Object::RiemannLowered), (s1 * s2) as f64);
        for d in [
            Conventions::MTW,
            Conventions::WEINBERG,
            Conventions::RINDLER,
        ] {
            for o in [
                Object::Metric,
                Object::Riemann,
                Object::Ricci,
                Object::RicciScalar,
            ] {
                assert_eq!(c.factor(d, o) * d.factor(c, o), 1.0);
                assert_eq!(c.sign(o) * c.factor(d, o), d.sign(o));
            }
        }
    }
    assert_eq!(Conventions::GRKIT.signs(), (1, 1, 1));
}
