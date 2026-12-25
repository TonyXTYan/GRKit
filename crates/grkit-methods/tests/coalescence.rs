//! The two terms, their orbit, and light round them, each against something that shares as little as possible with it.

use grkit_methods::coalescence::{flow, Came, Coalescence, Eye, BLEND, FARTHEST, OLDEST, SKY};
use grkit_methods::sxs::{data_dir, SxsRun};
use grkit_metric::metric::{geodesic_rhs, geodesic_rhs_jet, raise, Metric};
use grkit_metric::ode::{integrate, Options, Stop};
use grkit_metric::KerrSchild;

/// Numbers in [0, 1), the same every time.
fn random(seed: &mut u64) -> f64 {
    *seed = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    (*seed >> 11) as f64 / (1u64 << 53) as f64
}
fn length(v: [f64; 3]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

#[test]
fn the_flow_is_the_geodesic_equation_of_the_whole_metric() {
    let mut seed = 5;
    let mut worst = 0.0f64;
    for (q, a, b) in [
        (1.0, 0.0, 0.0),
        (1.22, 0.33, -0.44),
        (4.0, 0.8, -0.6),
        (10.0, -0.85, 0.85),
    ] {
        let c = Coalescence::new(q, a, b, 6.0, 80.0).unwrap();
        for _ in 0..400 {
            let t = c.start + (80.0 - c.start) * random(&mut seed);
            let r = 2.5 + 30.0 * random(&mut seed).powi(3);
            let mut dir = [0.0; 3].map(|_: f64| random(&mut seed) - 0.5);
            let l = length(dir);
            dir = dir.map(|v| v * r / l);
            let two = c.two(t);
            if two
                .at
                .iter()
                .any(|z| length([dir[0] - z[0], dir[1] - z[1], dir[2]]) < 1.0)
            {
                continue;
            }
            let p = [0.0; 3].map(|_: f64| 2.0 * random(&mut seed) - 1.0);
            let (dx, dp, pt) = flow(&two, &dir, &p);
            let y = [t, dir[0], dir[1], dir[2], pt, p[0], p[1], p[2]];
            let full = geodesic_rhs(&c, &y);
            // null, towards the future, and the same rates by coordinate time
            let g = c.components(&[t, dir[0], dir[1], dir[2]]);
            let null: f64 = (0..16)
                .map(|k| g[k / 4][k % 4] * full[k / 4] * full[k % 4])
                .sum();
            assert!(full[0] > 0.0);
            worst = worst.max((null / (full[0] * full[0])).abs());
            for i in 0..3 {
                worst = worst.max((dx[i] - full[1 + i] / full[0]).abs());
                worst = worst.max((dp[i] - full[5 + i] / full[0]).abs());
            }
        }
    }
    println!("flow against the derivatives of all ten components: {worst:.1e}");
    assert!(worst < 2e-11);
}

#[test]
fn what_is_left_is_the_remnant_s_kerr_metric() {
    let c = Coalescence::new(3.0, 0.6, -0.2, 5.0, 80.0).unwrap();
    let m = c.model.mass;
    let kerr = KerrSchild {
        m,
        a: c.model.chi * m,
        q: 0.0,
    };
    for t in [BLEND[1] + 1.0, 45.0, 70.0] {
        for x in [[3.0, 1.0, 0.5], [-8.0, 2.0, -6.0], [0.4, -2.2, 1.0]] {
            let x = [t, x[0], x[1], x[2]];
            let (g, k) = (c.components(&x), kerr.components(&x));
            for i in 0..16 {
                let (a, b): (f64, f64) = (g[i / 4][i % 4], k[i / 4][i % 4]);
                // the two centres draw together exponentially, and are 1e-11 M apart when the blend ends
                assert!((a - b).abs() < 1e-10, "{t} {x:?}: {a} {b}");
            }
        }
    }
}

#[test]
fn the_holes_are_as_far_apart_as_in_two_simulations() {
    for id in ["SXS:BBH:0180", "SXS:BBH:0305"] {
        let run = SxsRun::load(&data_dir(), id).unwrap();
        let c = Coalescence::new(run.mass1 / run.mass2, run.chi1_z, run.chi2_z, 9.0, 80.0).unwrap();
        let track = |name: &str| run.horizons.iter().find(|h| h.name == name).unwrap();
        let (a, b) = (track("AhA"), track("AhB"));
        let mut worst = 0.0f64;
        for k in 0..=1500 {
            let t = -1500.0 + k as f64;
            // horizons are given by the simulation's time and the signal by a retarded one: the first common horizon
            // comes 7 M before the peak of the signal in both
            let t_sim = run.common_horizon_time + (t + 7.4);
            if t_sim > *a.t.last().unwrap() {
                break;
            }
            let (p, q) = (a.centre(t_sim), b.centre(t_sim));
            let nr = length([p[0] - q[0], p[1] - q[1], p[2] - q[2]]);
            let ([x, y], _) = c.separation(t);
            worst = worst.max((x.hypot(y) - nr).abs());
        }
        println!("{id}: separation within {worst:.2} M");
        assert!(worst < 0.6, "{id}: {worst}");
    }
}

/// The same ray by the general machinery: all ten components, their derivatives by automatic differentiation, and an adaptive
/// stepper in an affine parameter. Also how close it came to the nearer hole's edge, against that edge.
fn reference(c: &Coalescence, eye: &Eye, n: &[f64; 3]) -> (Came, f64) {
    let p: [f64; 3] = core::array::from_fn(|i| {
        eye.lower[0][i] - (0..3).map(|k| n[k] * eye.lower[k + 1][i]).sum::<f64>()
    });
    let (_, _, pt) = flow(&c.two(eye.t), &eye.at, &p);
    let y0 = [eye.t, eye.at[0], eye.at[1], eye.at[2], pt, p[0], p[1], p[2]];
    let opts = Options {
        rtol: 1e-9,
        atol: 1e-11,
        h0: 0.5,
        h_max: 10.0,
        max_steps: 40_000,
    };
    let mut close = f64::INFINITY;
    let gap = |y: &[f64; 8]| {
        let (two, edge) = (c.two(y[0]), c.catches(y[0]));
        (0..2)
            .map(|k| length([y[1] - two.at[k][0], y[2] - two.at[k][1], y[3]]) / edge[k])
            .fold(f64::INFINITY, f64::min)
    };
    let out = integrate(
        |y| geodesic_rhs_jet(c, y),
        y0,
        -1e6,
        opts,
        |y| {
            if gap(y) < 1.0 || y[0] < eye.t - 40.0 - OLDEST {
                Some(1)
            } else if length([y[1], y[2], y[3]]) > SKY {
                Some(2)
            } else {
                None
            }
        },
        |_, y| close = close.min(gap(y)),
    );
    if out.stop != Stop::Event(2) {
        return (Came::Hole, close);
    }
    let y = out.y;
    let u = raise(c, &[y[0], y[1], y[2], y[3]], &[y[4], y[5], y[6], y[7]]);
    let l = length([u[1], u[2], u[3]]);
    (Came::Sky([-u[1] / l, -u[2] / l, -u[3] / l]), close)
}

#[test]
fn rays_arrive_where_the_general_integrator_takes_them() {
    let (w, h) = (24, 14);
    for (q, a, b) in [(1.0, 0.0, 0.0), (3.0, 0.7, -0.5)] {
        let c = Coalescence::new(q, a, b, 6.0, 80.0).unwrap();
        for t in [-400.0, -60.0, -8.0, 12.0, 60.0] {
            let eye = c.eye(40.0, 1.2, 0.4, Coalescence::arrives(t, 40.0));
            let (mut off, mut fates, mut n) = (vec![], 0, 0);
            for i in 0..w * h {
                let (x, y) = (
                    ((i % w) as f64 + 0.5) / w as f64 - 0.5,
                    ((i / w) as f64 + 0.5) / h as f64 - 0.5,
                );
                let d: [f64; 3] = core::array::from_fn(|k| {
                    eye.axes[0][k] + 0.7 * x * eye.axes[1][k] + 0.4 * y * eye.axes[2][k]
                });
                let l = length(d);
                let d = d.map(|v| v / l);
                let (truth, _) = reference(&c, &eye, &d);
                match (c.trace(&eye, &d, 0.15), truth) {
                    (Came::Sky(a), Came::Sky(b)) => {
                        off.push(length([a[0] - b[0], a[1] - b[1], a[2] - b[2]]));
                        n += 1;
                    }
                    (Came::Hole, Came::Hole) => {}
                    _ => fates += 1,
                }
            }
            off.sort_by(f64::total_cmp);
            let part = |s: f64| off[((n - 1) as f64 * s) as usize];
            println!("{q} at {t}: {n} rays to the sky, median {:.1e}, 95% {:.1e}, 99% {:.1e}, worst {:.1e} rad; {fates} of {} end elsewhere", part(0.5), part(0.95), part(0.99), part(1.0), w * h);
            assert!(
                part(0.5) < 1e-4 && part(0.95) < 5e-3 && fates <= 2,
                "{q} {t}"
            );
        }
    }
}

#[test]
fn an_eye_s_axes_are_orthonormal_and_its_light_is_null() {
    let c = Coalescence::new(2.0, 0.3, 0.1, 5.0, 80.0).unwrap();
    for tilt in [0.0, 0.7, std::f64::consts::FRAC_PI_2, 3.0] {
        let eye = c.eye(40.0, tilt, 1.0, 0.0);
        for i in 0..3 {
            for j in 0..3 {
                let d: f64 = (0..3).map(|k| eye.axes[i][k] * eye.axes[j][k]).sum();
                assert!((d - f64::from(u8::from(i == j))).abs() < 1e-14);
            }
        }
        // straight down the line to the middle, light comes in along the line, but for the holes' pull
        let p: [f64; 3] = core::array::from_fn(|i| {
            eye.lower[0][i]
                - (0..3)
                    .map(|k| eye.axes[0][k] * eye.lower[k + 1][i])
                    .sum::<f64>()
        });
        let (v, _, pt) = flow(&c.two(0.0), &eye.at, &p);
        assert!(pt < 0.0);
        let along: f64 = (0..3).map(|k| -v[k] * eye.axes[0][k]).sum();
        assert!(along / length(v) > 0.999);
    }
}

#[test]
fn time_starts_early_enough_for_the_light() {
    for (q, a) in [(1.0, 0.0), (10.0, 0.85), (10.0, -0.85)] {
        let c = Coalescence::new(q, a, a, 4.0, 80.0).unwrap();
        assert!(c.signal.from <= c.start - OLDEST - FARTHEST);
        assert!(Coalescence::new(q, 0.9, 0.0, 4.0, 80.0).is_none());
    }
}

/// A ball encloses, or says nothing: never a value that part of its times does not have.
#[test]
fn a_ball_of_times_is_enclosed_or_undecided() {
    use grkit_metric::real::Real;
    use grkit_prec::mag::Mag;
    use grkit_prec::Ball;
    type B = Ball<4>;
    let c = Coalescence::new(3.0, 0.6, -0.2, 5.0, 80.0).unwrap();
    let ball = |mid: f64, log2: i32| <B as Real>::cst(mid).inflate_mag(&Mag::pow2(log2 as i64));
    let undecided = |v: B| v.at_least(<B as Real>::cst(0.0)).is_none() && v.nan;
    // across a seam of the blend, and of the table
    assert!(undecided(c.merged(ball(-0.5, 1))));
    assert!(undecided(c.merged(ball(30.0, -3))));
    assert!(undecided(c.separation(ball(-100.0, 1)).0[0]));
    let x = [0.0, 3.0, 1.0, 0.5];
    // away from the samples of the table
    let between = |t: f64| c.signal.from + (t - c.signal.from).floor() + 0.4;
    for (t, log2) in [(-100.0, -20), (-40.0, -30), (15.0, -20), (60.0, -3)] {
        let t = between(t);
        let within = |ball: B, own: f64| {
            // the f64 value has its own rounding, so the ball gets that much more
            let d = ball.inflate_mag(&Mag::pow2(-44)) - <B as Real>::cst(own);
            assert!(!ball.nan, "{t}");
            assert!(d.at_least(<B as Real>::cst(0.0)).is_none(), "{t}: {own}");
        };
        let wide = [
            ball(t, log2),
            Real::cst(x[1]),
            Real::cst(x[2]),
            Real::cst(x[3]),
        ];
        let (own, all) = (c.components(&[t, x[1], x[2], x[3]]), c.components(&wide));
        for i in 0..16 {
            within(all[i / 4][i % 4], own[i / 4][i % 4]);
        }
        // and so are the ends of the ball
        let end = t + 0.99 * 2f64.powi(log2);
        let own = c.components(&[end, x[1], x[2], x[3]]);
        for i in 0..16 {
            within(all[i / 4][i % 4], own[i / 4][i % 4]);
        }
    }
}

/// Straight above the hole that is left its disc is a circle, by the photon orbit without angular momentum: `r³ − 3Mr² + a²r + a²M = 0` and
/// `b² = a² + r³(4a²M − r(r − 3M)²)/(a²(r − M)²)`. The angle is `r sin θ = b √(1 − 2M/r)` but for terms in `(a/r)²`. An eye far away sees it as large as a
/// near one does: what a ray's age has to do with its capture must not depend on where the eye is.
#[test]
fn the_last_hole_s_disc_is_as_large_from_everywhere() {
    let c = Coalescence::new(2.0, 0.4, 0.2, 6.0, 90.0).unwrap();
    let (m, a) = (c.model.mass, c.model.chi * c.model.mass);
    let (mut low, mut high) = (2.0 * m, 3.0 * m);
    for _ in 0..80 {
        let r = 0.5 * (low + high);
        if r * r * r - 3.0 * m * r * r + a * a * (r + m) < 0.0 {
            low = r;
        } else {
            high = r;
        }
    }
    let r = low;
    let b = (a * a
        + r.powi(3) * (4.0 * a * a * m - r * (r - 3.0 * m).powi(2)) / (a * (r - m)).powi(2))
    .sqrt();
    for far in [20.0, 40.0, 70.0, 100.0, FARTHEST] {
        let eye = c.eye(far, 0.0, 0.0, Coalescence::arrives(85.0, far));
        let (mut low, mut high) = (0.0, 0.5);
        for _ in 0..30 {
            let q: f64 = 0.5 * (low + high);
            let n = core::array::from_fn(|i| q.cos() * eye.axes[0][i] + q.sin() * eye.axes[1][i]);
            if c.trace(&eye, &n, 0.05) == Came::Hole {
                low = q;
            } else {
                high = q;
            }
        }
        let seen = far * low.sin() / (1.0 - 2.0 * m / far).sqrt();
        println!("from {far}: b = {seen:.4}, by the photon orbit {b:.4}");
        assert!((seen / b - 1.0).abs() < 5e-3);
    }
}
