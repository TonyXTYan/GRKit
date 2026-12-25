//! Maximal Schwarzschild: the metric, the white hole's outflow, and that no causal curve joins the two exteriors.

// `!(r > x)` deliberately catches NaN.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use grkit_bridges::kruskal::areal_ratio;
use grkit_bridges::radial::proper_time;
use grkit_bridges::{Cycloid, Kruskal, Region, TimeReversed};
use grkit_metric::geodesic::trace;
use grkit_metric::metric::{kretschmann, lower, norm_covector, raise, ricci, Metric};
use grkit_metric::ode::{Options, Stop};
use grkit_metric::real::{Dual, Real};
use grkit_metric::ReissnerNordstrom;

const HALF_PI: f64 = std::f64::consts::FRAC_PI_2;

fn close(got: f64, want: f64, tol: f64, what: &str) {
    let e = (got - want).abs();
    assert!(e <= tol, "{what}: {got} for {want}, off by {e:.2e}");
}

fn split(y: &[f64; 8]) -> ([f64; 4], [f64; 4]) {
    ([y[0], y[1], y[2], y[3]], [y[4], y[5], y[6], y[7]])
}

fn state(k: &Kruskal, x: [f64; 4], u: [f64; 4]) -> [f64; 8] {
    let p = lower(k, &x, &u);
    [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]]
}

/// A small deterministic generator, uniform on [0, 1).
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn within(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }
}

#[test]
fn radius_solves_its_equation_and_has_exact_derivatives() {
    for i in 0..4000 {
        let y = 1e-6 * (700.0f64 / 1e-6).powf(i as f64 / 3999.0);
        // s + 1 = 1 + (y − 1)e^y without cancellation near 0
        let s = if y < 1e-2 {
            y * y * (0.5 + y * (1.0 / 3.0 + y * (0.125 + y * (1.0 / 30.0 + y / 144.0)))) - 1.0
        } else {
            (y - 1.0) * y.exp()
        };
        let slope = (-y).exp() / y; // dy/ds
        let allowed = 1e-15 * y + 2e-16 * (s.abs() + 1.0) * slope;
        close(areal_ratio(s), y, 3.0 * allowed, "areal ratio");
    }
    assert!(areal_ratio(-1.0) == 0.0 && areal_ratio(0.0) == 1.0);
    assert!(areal_ratio(-1.0001).is_nan() && areal_ratio(f64::NAN).is_nan());
    // r²/4M² = g_θθ as a function of X = V = −U, s = X²: derivatives in s from dy/ds = e^{−y}/y
    type D3 = Dual<Dual<Dual<f64>>>;
    let k = Kruskal::new(0.5);
    for x in [0.3, 1.0, 4.0] {
        let one = |v: f64| Dual::constant(v);
        let xs: D3 = Dual {
            v: Dual {
                v: Dual::var(x),
                d: one(1.0),
            },
            d: Dual::constant(one(1.0)),
        };
        let z = D3::cst(0.0);
        let c = k.components(&[-xs, xs, D3::cst(HALF_PI), z])[2][2];
        let y = areal_ratio(x * x);
        let e = (-y).exp();
        // (y²)′ = 4x e^{−y}; then y′ = 2x e^{−y}/y
        let y1 = 2.0 * x * e / y;
        let y2 = 2.0 * e / y - y1 * y1 - y1 * y1 / y;
        close(c.d.v.v, 4.0 * x * e, 1e-15 * y * 10.0, "first");
        close(c.d.d.v, 4.0 * e * (1.0 - x * y1), 1e-14, "second");
        let third = 4.0 * e * (-2.0 * y1 + x * y1 * y1 - x * y2);
        close(c.d.d.d, third, 1e-13, "third");
    }
}

/// Close to r = 0, y − 1 and s e^{−y} nearly cancel. The metric must keep the radius that `areal_ratio` found, and its
/// derivative dy/ds = e^{−y}/y.
#[test]
fn the_radius_survives_near_the_singularity() {
    let k = Kruskal::new(0.5);
    for i in 0..60 {
        let y = 1e-6 * 10f64.powf(i as f64 / 12.0);
        let x = (1.0 - y * y * (0.5 + y / 3.0)).sqrt();
        for sign in [1.0, -1.0] {
            let at = [sign * x, sign * x, HALF_PI, 0.0];
            let r = k.radius(&at);
            assert!(r > 0.0, "{y}");
            close(k.components(&at)[2][2] / (r * r), 1.0, 1e-15, "r squared");
            let u = [Dual::var(at[0]), Dual::constant(at[1])];
            let g = k.components(&[u[0], u[1], Dual::cst(HALF_PI), Dual::cst(0.0)])[2][2];
            // s = −UV
            let slope = -2.0 * at[1] * (-r).exp();
            close(g.d / slope, 1.0, 1e-14, "slope");
        }
    }
}

/// The root is found in `f64` with no error bound, so a certified ball gets no answer. On the horizon U = 0 with M = 1
/// the truth is g_UV = −8/e, which the rounded exponential misses.
#[test]
fn a_certified_ball_gets_no_answer() {
    use grkit_prec::{Ball, BigF, Scalar};
    let k = Kruskal::new(1.0);
    let at = |v: f64| <Ball<4> as Scalar>::from_f64(v);
    let g = k.components(&[at(0.0), at(1.2), at(1.0), at(0.0)]);
    assert!(g[0][1].nan && g[2][2].nan);
    // a wide float claims nothing, and gets the `f64` answer
    let w = |v: f64| <BigF<4> as Scalar>::from_f64(v);
    let g = k.components(&[w(0.0), w(1.2), w(1.0), w(0.0)]);
    close(g[0][1].val(), -8.0 * (-1.0f64).exp(), 1e-15, "g_UV");
}

#[test]
fn vacuum_in_every_region_and_on_the_horizons() {
    let m = 1.3;
    let k = Kruskal::new(m);
    let points = [
        (-1.3, 1.7),
        (0.6, 1.2),
        (1.6, -2.4),
        (-0.8, -1.0),
        (0.7, 0.0),
        (0.0, 1.2),
        (0.0, 0.0),
        (-2.0, 26.0),
    ];
    for (u, v) in points {
        let at = [u, v, 1.1, 0.3];
        let r = k.radius(&at);
        let want = 48.0 * m * m / r.powi(6);
        let scale = want.sqrt() * (1.0 + k.conformal_factor(&at));
        for row in ricci(&k, &at) {
            for v in row {
                close(v / scale / (1.0 + r * r), 0.0, 1e-13, "Ricci");
            }
        }
        close(kretschmann(&k, &at) / want, 1.0, 1e-11, "Kretschmann");
    }
    assert_eq!(k.region(&[-1.3, 1.7, 0.0, 0.0]), Some(Region::Exterior));
    assert_eq!(k.region(&[0.6, 1.2, 0.0, 0.0]), Some(Region::BlackHole));
    assert_eq!(
        k.region(&[1.6, -2.4, 0.0, 0.0]),
        Some(Region::OtherExterior)
    );
    assert_eq!(k.region(&[-0.8, -1.0, 0.0, 0.0]), Some(Region::WhiteHole));
    assert_eq!(k.region(&[1.2, 1.0, 0.0, 0.0]), None);
}

#[test]
fn agrees_with_the_static_chart() {
    let k = Kruskal::new(1.0);
    for (t, r) in [(0.0, 2.5), (7.0, 3.0), (-11.0, 9.0), (30.0, 40.0)] {
        let [u, v] = k.from_static(t, r);
        let at = [u, v, HALF_PI, 0.0];
        close(k.radius(&at) / r, 1.0, 1e-13, "r");
        // ∂_t = (V ∂_V − U ∂_U)/4M has norm −(1 − 2M/r)
        let f = k.conformal_factor(&at);
        let norm = f * u * v / 16.0;
        close(norm, -(1.0 - 2.0 / r), 1e-13, "norm of the Killing vector");
    }
}

/// White-hole outflow: thrown out of IV at r = M/2, a body crosses r = 2M into I, stops at 10 M, and falls into II.
/// The integration through both horizons against the closed form, at the top and at the end.
#[test]
fn a_body_leaves_the_white_hole() {
    let m = 1.0;
    let k = Kruskal::new(m);
    let c = Cycloid::new(m, 10.0 * m);
    let e = c.energy();
    let eta = c.angle(0.5 * m);
    let (start, end) = (c.at(-eta), c.at(eta));
    let x0 = [start.u, start.v, HALF_PI, 0.0];
    assert_eq!(k.region(&x0), Some(Region::WhiteHole));
    close(k.radius(&x0), 0.5, 1e-14, "start");
    // the two closed forms of proper time agree: cycloid, and radial::proper_time (which stops at the top)
    for i in 1..50 {
        let eta = i as f64 * 0.06;
        let ev = c.at(-eta);
        let from_start = proper_time(m, 0.0, e, ev.r);
        let half_life = std::f64::consts::PI * (1000.0f64 / 8.0).sqrt();
        close(ev.tau + half_life, from_start, 1e-12, "cycloid time");
    }

    let v = k.radial_velocity(&x0, e, 1.0, true);
    let y0 = state(&k, x0, [v[0], v[1], 0.0, 0.0]);
    let energy = |x: &[f64; 4], p: &[f64; 4]| k.energy(x, p);
    close(energy(&x0, &split(&y0).1), e, 1e-14, "energy at launch");
    close(
        norm_covector(&k, &x0, &split(&y0).1),
        -1.0,
        1e-14,
        "norm at launch",
    );
    let mut seen = vec![];
    let look = |y: &[f64; 8]| {
        let r = k.region(&split(y).0);
        if seen.last() != Some(&r) {
            seen.push(r);
        }
        None
    };
    // V starts near e^{−11}, so the absolute tolerance has to be far below that
    let opts = Options {
        atol: 1e-20,
        h_max: 0.2,
        ..Options::default()
    };
    let up = trace(&k, y0, -start.tau, opts, look, Some(&energy));
    assert_eq!(up.stop, Stop::End);
    let top = split(&up.y).0;
    close(top[0] + top[1], 0.0, 1e-9, "T at the top");
    close(k.radius(&top), 10.0, 1e-9, "r at the top");
    let down = trace(&k, up.y, end.tau, opts, |_| None, Some(&energy));
    let last = split(&down.y).0;
    close(k.radius(&last), 0.5, 1e-8, "r at the end");
    close(last[0] / end.u, 1.0, 1e-8, "U at the end");
    close(last[1] / end.v, 1.0, 1e-8, "V at the end");
    assert_eq!(k.region(&last), Some(Region::BlackHole));
    assert_eq!(seen, [Some(Region::WhiteHole), Some(Region::Exterior)]);
    assert!(up.norm_drift < 1e-10 && down.norm_drift < 1e-10);
    assert!(up.extra_drift < 1e-10 && down.extra_drift < 1e-10);
    // 2τ from the horizon to the top: √(1000/8)·(η + sin η), cos η = 2·2/10 − 1
    let eh = (-0.6f64).acos();
    close(
        c.time_outside(),
        2.0 * 125f64.sqrt() * (eh + eh.sin()),
        1e-12,
        "outside",
    );
}

/// A body thrown out with E = 1.2 never comes back; one with E = 1 only just.
#[test]
fn free_outflow() {
    let k = Kruskal::new(1.0);
    for e in [1.0, 1.2] {
        // the point of IV with r = 1/2 on V = −1/2: UV = (1 − r/2) e^{r/2}
        let x0 = [-2.0 * 0.75 * 0.25f64.exp(), -0.5, HALF_PI, 0.0];
        assert_eq!(k.region(&x0), Some(Region::WhiteHole));
        let v = k.radial_velocity(&x0, e, 1.0, true);
        let y0 = state(&k, x0, [v[0], v[1], 0.0, 0.0]);
        let tau = proper_time(1.0, 0.0, e, 50.0) - proper_time(1.0, 0.0, e, 0.5);
        let out = trace(&k, y0, tau, Options::default(), |_| None, None);
        let at = split(&out.y).0;
        close(k.radius(&at) / 50.0, 1.0, 1e-9, "r");
        assert_eq!(k.region(&at), Some(Region::Exterior));
    }
    // E = 1 from the singularity to 2M takes 4M/3
    close(proper_time(1.0, 0.0, 1.0, 2.0), 4.0 / 3.0, 1e-15, "4M/3");
}

/// Radial light leaves the white hole along U = const, and r is affine: r = r₀ + Eλ.
#[test]
fn light_leaves_the_white_hole() {
    let k = Kruskal::new(1.0);
    let x0 = [-1.2, -0.8, HALF_PI, 0.0];
    let r0 = k.radius(&x0);
    assert_eq!(k.region(&x0), Some(Region::WhiteHole));
    let v = k.radial_velocity(&x0, 1.0, 0.0, true);
    let y0 = state(&k, x0, [v[0], v[1], 0.0, 0.0]);
    let out = trace(&k, y0, 20.0, Options::default(), |_| None, None);
    let at = split(&out.y).0;
    close(k.radius(&at), r0 + 20.0, 1e-9, "r");
    close(at[0], -1.2, 1e-14, "U");
    assert_eq!(k.region(&at), Some(Region::Exterior));
    // light with angular momentum, b = 3 < 3√3, gets out too; b = 6 is turned back and never leaves r = 3M
    for (b, escapes) in [(3.0, true), (6.0, false)] {
        let r = k.radius(&x0);
        // ṙ² = 1 − (1 − 2/r) b²/r²; split the velocity as light does with μ² → b²/r²
        let u = k.radial_velocity(&x0, 1.0, (b / r) * (b / r), true);
        let y0 = state(&k, x0, [u[0], u[1], 0.0, b / (r * r)]);
        let (x, p) = split(&y0);
        close(norm_covector(&k, &x, &p), 0.0, 1e-12, "null");
        let mut top = 0.0f64;
        let out = trace(
            &k,
            y0,
            200.0,
            Options::default(),
            |y| {
                let r = k.radius(&split(y).0);
                top = top.max(r);
                (!(r > 0.05) || r > 60.0).then_some(1)
            },
            None,
        );
        assert_eq!(out.stop, Stop::Event(1));
        assert_eq!(top > 60.0, escapes, "b = {b}, top {top}");
        assert!(escapes || top < 3.0);
    }
}

/// 1000 random future causal geodesics from all four regions: U and V never fall, so regions come only in the order
/// IV, then I or III, then II. The argument in the module documentation is exact; this checks the code.
#[test]
fn no_causal_curve_joins_the_exteriors() {
    let k = Kruskal::new(1.0);
    let mut rng = Rng(0x2026_1225);
    let mut moves = [[0u32; 4]; 4];
    let index = |r| match r {
        Region::Exterior => 0,
        Region::BlackHole => 1,
        Region::OtherExterior => 2,
        Region::WhiteHole => 3,
    };
    for i in 0..1000 {
        let x0 = loop {
            let x = [rng.within(-3.0, 3.0), rng.within(-3.0, 3.0), HALF_PI, 0.0];
            if k.radius(&x) > 0.3 {
                break x;
            }
        };
        let from = k.region(&x0).unwrap();
        // in the frame at rest in X: dT, dX ∝ 1, w cos a; a third of them light
        let (speed, a) = (
            if i % 3 == 0 { 1.0 } else { rng.next() },
            rng.within(-3.2, 3.2),
        );
        let (f, r) = (k.conformal_factor(&x0).sqrt(), k.radius(&x0));
        let w = speed * a.cos();
        let u = [(1.0 - w) / f, (1.0 + w) / f, 0.0, speed * a.sin() / r];
        let mut last = (x0[0], x0[1]);
        let mut to = from;
        trace(
            &k,
            state(&k, x0, u),
            60.0,
            Options {
                rtol: 1e-8,
                atol: 1e-12,
                h_max: 0.5,
                ..Options::default()
            },
            |y| {
                let x = split(y).0;
                assert!(x[0] >= last.0 - 1e-12 && x[1] >= last.1 - 1e-12);
                last = (x[0], x[1]);
                let r = k.radius(&x);
                if !(r > 0.05) || r > 40.0 {
                    return Some(1);
                }
                to = k.region(&x).unwrap();
                None
            },
            None,
        );
        moves[index(from)][index(to)] += 1;
    }
    let [i, ii, iii, iv] = moves;
    assert!(i[2] == 0 && i[3] == 0 && iii[0] == 0 && iii[3] == 0);
    assert!(ii[0] == 0 && ii[2] == 0 && ii[3] == 0);
    // and the allowed moves do happen
    assert!(
        i[1] > 20 && iii[1] > 20 && iv[0] > 20 && iv[2] > 20,
        "{moves:?}"
    );
}

/// The bridge at X = 0: a clock there lives 2πM, and the throat has r = 2M only at T = 0.
#[test]
fn the_bridge_pinches_off() {
    let m = 0.7;
    let k = Kruskal::new(m);
    close(k.bridge_radius(0.0), 2.0 * m, 1e-15, "widest");
    close(k.bridge_radius(0.999_999_999) / m, 0.0, 2e-4, "pinched");
    let f = |t: f64| k.conformal_factor(&[t, t, 0.0, 0.0]).sqrt();
    // ∫√F dT with T = sin ψ takes the inverse square-root ends away
    let life = grkit_num::integrate(|p: f64| f(p.sin()) * p.cos(), -HALF_PI, HALF_PI, 1e-10).0;
    close(life / m, 2.0 * std::f64::consts::PI, 1e-7, "lifetime");
}

/// The white hole as a time reverse: in the reversed ingoing chart a body goes out through r = 2M, and it is the
/// reverse of a fall. The same wrapper on Kerr–Schild is a rotating white hole, vacuum too.
#[test]
fn a_white_hole_is_a_black_hole_backwards() {
    use grkit_bridges::Eddington;
    use grkit_metric::KerrSchild;
    let wh = TimeReversed(Eddington(ReissnerNordstrom::new(1.0, 0.0)));
    let e = 1.0;
    let r0: f64 = 0.5;
    let rdot = (2.0 / r0).sqrt();
    // u̇ = 1/(E + ṙ)
    let x0 = [0.0, r0, HALF_PI, 0.0];
    let p0 = lower(&wh, &x0, &[1.0 / (e + rdot), rdot, 0.0, 0.0]);
    close(p0[0], -e, 1e-14, "energy");
    let y0 = [x0[0], x0[1], x0[2], x0[3], p0[0], p0[1], p0[2], p0[3]];
    let tau = proper_time(1.0, 0.0, e, 20.0) - proper_time(1.0, 0.0, e, r0);
    let out = trace(&wh, y0, tau, Options::default(), |_| None, None);
    close(out.y[1], 20.0, 1e-9, "r");

    // where the metric depends on x⁰ the argument has to be reversed too: U → −U of Kruskal is still vacuum
    for v in ricci(&TimeReversed(Kruskal::new(1.0)), &[1.3, 1.7, 0.9, 0.0])
        .iter()
        .flatten()
    {
        close(*v, 0.0, 1e-13, "U reversed");
    }

    let kerr = TimeReversed(KerrSchild::kerr(1.0, 0.8));
    let x = [0.4, 1.1, 0.9, 0.7];
    for row in ricci(&kerr, &x) {
        for v in row {
            close(v, 0.0, 1e-12, "Kerr white hole Ricci");
        }
    }
    // out from inside r₊ = 1.6: the ray that is the reverse of a principal infalling one
    let r = kerr.0.radius(&x);
    assert!(r < 1.6);
    let g = KerrSchild::kerr(1.0, 0.8).components(&[-0.4, 1.1, 0.9, 0.7]);
    let f = g[0][0] + 1.0; // f l₀²
    let l = [1.0, g[0][1] / f, g[0][2] / f, g[0][3] / f];
    // the ingoing principal null vector is k^μ = (1, −l_i); reversed it is (1, +l_i)
    let p = lower(&kerr, &x, &l);
    let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
    let out = trace(&kerr, y0, 10.0, Options::default(), |_| None, None);
    let end = split(&out.y).0;
    close(kerr.0.radius(&end), r + 10.0, 1e-9, "Kerr r is affine");
    let u = raise(&kerr, &end, &split(&out.y).1);
    assert!(u[0] > 0.0);
}
