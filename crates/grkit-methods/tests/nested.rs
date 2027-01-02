//! The space round two holes, each in the field of the other: against Einstein's equations, and against its own derivatives taken by rote.

use grkit_methods::binary::vacuum_residual;
use grkit_methods::coalescence::Coalescence;
use grkit_methods::nested::{Held, Pair};
use grkit_metric::metric::{geodesic_rhs, raise, Metric};
use std::f64::consts::TAU;

/// Numbers in [0, 1), the same every time.
fn random(seed: &mut u64) -> f64 {
    *seed = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    (*seed >> 11) as f64 / (1u64 << 53) as f64
}
fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    v[v.len() / 2]
}

#[test]
fn the_flow_is_the_geodesic_equation_of_the_whole_metric() {
    let mut seed = 11;
    let (mut worst, mut shell, mut again) = (0.0f64, 0.0f64, 0.0f64);
    for q in [1.0, 1.22, 4.0] {
        let c = Coalescence::new(q, 0.0, 0.0, 6.0, 80.0).unwrap();
        for pair in [Pair::Falling(&c), Pair::Held(Held::at(&c, c.start))] {
            for _ in 0..400 {
                // up to the merger, beyond which both are at rest in one place
                let t = c.start + (60.0 - c.start) * random(&mut seed);
                let (r, s) = (
                    2.5 + 40.0 * random(&mut seed).powi(3),
                    TAU * random(&mut seed),
                );
                let (x, y) = (r * s.cos(), r * s.sin());
                let space = pair.nested(t);
                if space
                    .0
                    .iter()
                    .any(|h| (x - h.at[0]).hypot(y - h.at[1]) < 1.3 * h.m)
                {
                    continue;
                }
                let p = [0.0; 2].map(|_: f64| 2.0 * random(&mut seed) - 1.0);
                let (d, e) = space.flow(&[x, y, p[0], p[1]]);
                let low = [-e, p[0], p[1], 0.0];
                let u = raise(&pair, &[t, x, y, 0.0], &low);
                shell = shell.max((u[0] * low[0] + u[1] * p[0] + u[2] * p[1] + 1.0).abs());
                let full = geodesic_rhs(&pair, &[t, x, y, 0.0, -e, p[0], p[1], 0.0]);
                for (mine, all) in d.iter().zip([full[1], full[2], full[5], full[6]]) {
                    worst = worst.max((mine - all / full[0]).abs());
                }
                // and a body launched at that velocity has that momentum
                let b = space.launch([x, y], [d[0], d[1]]);
                again = again.max((b[2] - p[0]).abs().max((b[3] - p[1]).abs()));
            }
        }
    }
    println!("against the derivatives of all ten components: {worst:.1e}, mass shell {shell:.1e}, launch {again:.1e}");
    assert!(worst < 1e-11 && shell < 1e-11 && again < 1e-11);
}

#[test]
fn one_hole_that_moves_is_exact() {
    // the other one has no mass
    let held = Held {
        m: [1.0, 0.0],
        apart: 0.0,
        omega: 0.0,
        since: 0.0,
        phase: 0.0,
    };
    let pair = Pair::Held(held);
    let mut space = pair.nested(0.0);
    // moving at 0.3 c: what is at rest in the metric of a hole at rest, by hand
    space.0[0].own = [0.3, 0.0];
    space.0[0].shift = [0.3, 0.0];
    space.0[0].gamma = 1.0 / (1.0 - 0.09);
    let gamma = space.0[0].gamma.sqrt();
    for (x, y) in [(3.0f64, 1.0f64), (-1.0, 2.0), (0.4, 0.8)] {
        let r = (gamma * gamma * x * x + y * y).sqrt();
        let (q, v) = (0.5 / r, 0.3);
        let (n2, p4) = (((1.0 - q) / (1.0 + q)).powi(2), (1.0 + q).powi(4));
        let g = space.at(&[x, y, 0.0]);
        let g2 = gamma * gamma;
        let want = [
            (g[0][0], g2 * (p4 * v * v - n2)),
            (g[0][1], g2 * v * (n2 - p4)),
            (g[1][1], g2 * (p4 - n2 * v * v)),
            (g[2][2], p4),
            (g[3][3], p4),
        ];
        for (have, want) in want {
            assert!((have - want).abs() < 1e-13 * p4, "{have} {want}");
        }
    }
}

#[test]
fn einstein_s_equations_hold_better_than_for_two_fields_added_up() {
    // what is left of the Ricci tensor over the whole curvature, half of the places having less, at 2.5 to 4 times the last stable orbit's half round each hole, in the middle and in the ring
    let mut before: Option<(f64, f64)> = None;
    for (q, rounds) in [(1.0, 60.0), (1.0, 20.0), (1.0, 4.0), (4.0, 20.0)] {
        let c = Coalescence::new(q, 0.0, 0.0, rounds, 0.0).unwrap();
        let pair = Pair::Falling(&c);
        let t = c.start + 5.0;
        let near = |k: usize, r: f64, added: bool| {
            let h = pair.nested(t).0[k];
            let z = if added { c.two(t).at[k] } else { h.at };
            let list = (0..8).map(|i| {
                let (s, o) = (0.3 + TAU * i as f64 / 8.0).sin_cos();
                let p = [t, z[0] + r * h.m * o, z[1] + r * h.m * s, 0.0];
                if added {
                    vacuum_residual(&c, &p)
                } else {
                    vacuum_residual(&pair, &p)
                }
            });
            median(list.collect())
        };
        let s = pair.nested(t);
        let d = (s.0[0].at[0] - s.0[1].at[0]).hypot(s.0[0].at[1] - s.0[1].at[1]);
        let ring = |r: f64| {
            median(
                (0..8)
                    .map(|i| {
                        let (s, o) = (0.3 + TAU * i as f64 / 8.0).sin_cos();
                        vacuum_residual(&pair, &[t, r * d * o, r * d * s, 0.0])
                    })
                    .collect(),
            )
        };
        let all: Vec<[f64; 2]> = [(0, 3.0), (0, 5.0), (0, 8.0), (1, 5.0)]
            .iter()
            .map(|&(k, r)| [near(k, r, false), near(k, r, true)])
            .collect();
        println!("{q} to 1, d = {d:.2}: round the heavier at 3, 5 and 8 m and the lighter at 5 m, here and added up {all:.4?}; ring at 1.5 d {:.4}, 2.5 d {:.4}", ring(1.5), ring(2.5));
        if q == 1.0 && d > 10.0 {
            assert!(all.iter().all(|[new, old]| *new < 0.25 * old));
        }
        if let (1.0, Some((d0, r0))) = (q, before) {
            let power = (all[1][0] / r0).ln() / (d / d0).ln();
            println!("   as d to the power {power:.1}");
            if d > 10.0 {
                assert!(power < -1.5);
            }
        }
        before = (q == 1.0).then_some((d, all[1][0]));
    }
}

#[test]
fn it_ends_as_one_hole_of_the_last_mass() {
    let c = Coalescence::new(2.0, 0.0, 0.0, 6.0, 120.0).unwrap();
    let g = Pair::Falling(&c).components(&[100.0, 20.0, 5.0, 0.0]);
    let q = 0.5 * c.model.mass / 20f64.hypot(5.0);
    let (n, p) = ((1.0 - q) / (1.0 + q), (1.0 + q).powi(4));
    assert!((g[0][0] + n * n).abs() < 1e-9 && (g[1][1] - p).abs() < 1e-9 && g[0][1].abs() < 1e-9);
}

/// Where a ball of times holds both, holes that are apart and the one that they become, nothing is said.
#[test]
fn a_ball_of_times_across_the_end_is_undecided() {
    use grkit_metric::real::Real;
    use grkit_prec::mag::Mag;
    use grkit_prec::Ball;
    type B = Ball<4>;
    let c = Coalescence::new(1.0, 0.0, 0.0, 6.0, 400.0).unwrap();
    let apart = |t: f64| {
        let ([x, y], _) = c.separation(t);
        x * x + y * y
    };
    // when they are a millionth apart
    let (mut a, mut b) = (0.0, 400.0);
    assert!(apart(a) > 1e-12 && apart(b) < 1e-12);
    for _ in 0..60 {
        let m = 0.5 * (a + b);
        if apart(m) > 1e-12 {
            a = m
        } else {
            b = m
        }
    }
    let ball = |t: f64, log2: i64| <B as Real>::cst(t).inflate_mag(&Mag::pow2(log2));
    let pair = Pair::Falling(&c);
    assert!(pair.nested(ball(a, -3)).0[0].at[0].nan, "{a}");
    assert!(!pair.nested(ball(-100.3, -40)).0[0].at[0].nan);
}

/// The products of what a held pair is given by are the ball's own, and not rounded before.
#[test]
fn a_held_pair_has_its_products_in_the_ball() {
    use grkit_metric::real::Real;
    use grkit_prec::Ball;
    type B = Ball<4>;
    let c = Coalescence::new(1.7, 0.0, 0.0, 6.0, 80.0).unwrap();
    let held = Held::at(&c, c.start);
    let b = <B as Real>::cst;
    let it = Pair::Held(held).nested(b(c.start)).0;
    // nothing, or not told from it
    let zero = |v: B| !v.nan && [v, -v].iter().all(|u| u.at_least(b(0.0)) != Some(false));
    // both holes are apart as far as it says, m₁ + m₂ being what the two given numbers add up to
    let (dx, dy) = (it[1].at[0] - it[0].at[0], it[1].at[1] - it[0].at[1]);
    let d = b(held.apart) * (b(held.m[0]) + b(held.m[1]));
    assert!(zero(dx * dx + dy * dy - d * d));
    for h in it {
        assert!(zero(h.turn + b(held.omega) * b(held.omega)));
    }
}

#[test]
fn what_is_drawn_finds_its_way_back_and_its_stretch_is_that_of_a_small_square() {
    let c = Coalescence::new(1.4, 0.0, 0.0, 20.0, 80.0).unwrap();
    let mut seed = 5;
    for t in [c.start, 0.4 * c.start] {
        let two = Pair::Falling(&c).nested(t);
        let mut far = 0;
        for _ in 0..2000 {
            let y = [0, 1].map(|_| 60.0 * random(&mut seed) - 30.0);
            let (x, larger) = two.undrawn(y);
            // from twice the horizon on: nearer to a hole nothing is shown of the gas
            if two.0.iter().any(|h| h.far(x[0], x[1]).0 < 2.0 * h.m) {
                continue;
            }
            far += 1;
            let z = two.drawn(x);
            assert!((z[0] - y[0]).hypot(z[1] - y[1]) < 3e-3, "{z:?} for {y:?}");
            let h = 1e-4;
            let d = |dx: f64, dy: f64| {
                let (a, b) = (
                    two.drawn([x[0] + dx, x[1] + dy]),
                    two.drawn([x[0] - dx, x[1] - dy]),
                );
                [(a[0] - b[0]) / (2.0 * h), (a[1] - b[1]) / (2.0 * h)]
            };
            let (u, v) = (d(h, 0.0), d(0.0, h));
            let square = u[0] * v[1] - u[1] * v[0];
            assert!(
                (larger / square - 1.0).abs() < 1e-7,
                "{larger} and {square} at {x:?}"
            );
        }
        assert!(far > 1800, "{far}");
    }
}
