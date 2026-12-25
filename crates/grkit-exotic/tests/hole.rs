//! The white hole's engines against each other, against a wide-float reference, and against other crates.
use grkit_bridges::TimeReversed;
use grkit_exotic::hit::{angle, compare, Difference, Fate, Hit};
use grkit_exotic::hole::{binet, closed, hamilton, reference, tortoise, Inside, WhiteHole};
use grkit_exotic::outburst::{surface, Outburst};
use grkit_metric::geodesic::trace_high_order;
use grkit_metric::ode::{Options, Stop};
use grkit_metric::KerrSchild;
use grkit_render::kerr::ray::{trace, Hole, Station};
use rayon::prelude::*;

/// Directions spread evenly over the disc and around it, out to `m` disc radii.
fn fan(s: &WhiteHole, n: usize, m: f64) -> Vec<[f64; 3]> {
    (0..n)
        .map(|i| {
            let t = (i as f64 + 0.5) / n as f64;
            let psi = (m * s.edge() * t.sqrt()).min(3.0);
            let az = 2.399963229728653 * i as f64;
            [-psi.cos(), psi.sin() * az.cos(), psi.sin() * az.sin()]
        })
        .collect()
}

fn batch(s: &WhiteHole, d: &[[f64; 3]], n: f64) -> (Vec<Hit>, f64) {
    let mut out = vec![Hit::DARK; d.len()];
    let mut worst = 0.0f64;
    for (d, o) in d.chunks(binet::LANES).zip(out.chunks_mut(binet::LANES)) {
        worst = worst.max(binet::batch(s, d, n, o).0);
    }
    (out, worst)
}

fn small(what: &str, d: &Difference, angle: f64, shift: f64) {
    assert!(
        d.fate == 0 && d.angle.max < angle && d.shift.max < shift,
        "{what}: {d:?}"
    );
}

#[test]
fn engines_agree() {
    for s in [
        WhiteHole::neutral(15.0, Inside::Dust(2.0)).unwrap(),
        WhiteHole::neutral(15.0, Inside::Dust(0.2)).unwrap(),
        WhiteHole::neutral(6.0, Inside::Dust(1.0)).unwrap(),
        WhiteHole::neutral(6.0, Inside::Dark).unwrap(),
        WhiteHole::charged(0.8, 15.0).unwrap(),
        WhiteHole::charged(0.99, 9.0).unwrap(),
    ] {
        let d = fan(&s, 400, 3.0);
        let c: Vec<Hit> = d.iter().map(|d| closed::ray(&s, d)).collect();
        let (b, drift) = batch(&s, &d, 200.0);
        small(
            "steps against the closed form",
            &compare(&b, &c),
            1e-9,
            1e-10,
        );
        assert!(drift < 1e-11, "w² + b²u²A = 1 to {drift:e}");
        let h: Vec<_> = d.iter().map(|d| hamilton::ray(&s, d, 1e-12)).collect();
        let hh: Vec<Hit> = h.iter().map(|t| t.hit).collect();
        small(
            "four dimensions against the closed form",
            &compare(&hh, &c),
            5e-9,
            1e-11,
        );
        for t in &h {
            assert!(t.null < 1e-11 && t.spin < 1e-11, "{t:?}");
        }
        let w: Vec<Hit> = d
            .par_iter()
            .step_by(16)
            .map(|d| reference::ray(&s, d))
            .collect();
        let few: Vec<Hit> = c.iter().step_by(16).copied().collect();
        small(
            "the closed form against 256 bits",
            &compare(&few, &w),
            1e-12,
            1e-14,
        );
    }
}

/// The step rule is of fourth order: halving the step divides the error by 16.
/// A small charge still opens the disc: the ray turns at `r ≈ Q²/2` and leaves. Against the wide floats while they can
/// follow it, then against the limit `Q → 0`, `b(∫_{u_eye}^∞ + ∫_0^∞) du/√(1 − b²u² + 2b²u³)`, by mpmath's quadrature.
#[test]
fn a_small_charge() {
    for q in [0.1, 0.01] {
        let s = WhiteHole::charged(q, 15.0).unwrap();
        let d = fan(&s, 24, 1.5);
        let c: Vec<Hit> = d.iter().map(|d| closed::ray(&s, d)).collect();
        assert!(c.iter().any(|h| h.fate == Fate::OtherSky));
        let w: Vec<Hit> = d.par_iter().map(|d| reference::ray(&s, d)).collect();
        small(&format!("Q = {q}"), &compare(&c, &w), 1e-12, 1e-14);
    }
    for q in [1e-7, 1e-8, 1e-12, 1e-30] {
        let s = WhiteHole::charged(q, 15.0).unwrap();
        for (b, phi) in [
            (1.8663513883595767, 6.246688998531974),
            (3.218099457939429, 8.3606000019138),
            (4.135859001026152, 10.212184059289182),
        ] {
            let sin = b * s.a(15.0).sqrt() / 15.0;
            let l = s.launch(&[-(1.0 - sin * sin).sqrt(), sin, 0.0]);
            let (entered, swept) = closed::sweep(&s, &l);
            assert!(entered && (swept - phi).abs() < 1e-13, "Q = {q}, b = {b}");
        }
    }
    assert!(WhiteHole::charged(1e-31, 15.0).is_none());
}

#[test]
fn order_of_the_steps() {
    let s = WhiteHole::neutral(15.0, Inside::Dust(2.0)).unwrap();
    let d = fan(&s, 200, 2.0);
    let c: Vec<Hit> = d.iter().map(|d| closed::ray(&s, d)).collect();
    let e = |n| compare(&batch(&s, &d, n).0, &c).angle.median;
    let ratio = e(12.0) / e(24.0);
    assert!((10.0..24.0).contains(&ratio), "{ratio}");
}

/// Outside the disc a white hole and a black hole look the same: the sky is where the Kerr camera of `grkit-render`
/// puts it at a = 0, by other closed forms, and the disc is the shadow.
#[test]
fn the_outside_is_a_black_hole_s() {
    let r = 15.0;
    let s = WhiteHole::neutral(r, Inside::Dark).unwrap();
    let hole = Hole::new(0.0);
    let st = Station::new(&hole, r, core::f64::consts::FRAC_PI_2);
    for d in fan(&s, 500, 4.0) {
        // its axes are (e_r, e_θ, e_φ), with e_θ = −z on the equator
        let (fate, _) = trace(&hole, &st, [d[0], -d[2], d[1]]);
        let h = closed::ray(&s, &d);
        match fate {
            grkit_render::kerr::ray::Fate::Captured => assert_eq!(h.fate, Fate::Dark),
            grkit_render::kerr::ray::Fate::Sky { dir, .. } => {
                assert_eq!(h.fate, Fate::Sky);
                assert!(angle(&dir, &h.dir) < 1e-10, "{dir:?} {h:?}");
            }
        }
    }
}

/// A ray to the ball, against a geodesic in four dimensions whose clock says when it meets the surface.
#[test]
fn outburst_against_geodesics() {
    let o = Outburst::new(30.0, 10.0).unwrap();
    let m = TimeReversed(KerrSchild::new(1.0, 0.0, 0.0));
    // the surface's radius at u, by bisection on its closed form
    let ball = |u: f64| {
        let (mut lo, mut hi) = (-core::f64::consts::PI, 2.0 * (4.0f64.sqrt()).atan());
        for _ in 0..100 {
            let e = 0.5 * (lo + hi);
            if surface(10.0, e).0 < u {
                lo = e;
            } else {
                hi = e;
            }
        }
        surface(10.0, lo).1
    };
    let mut seen = [0; 3];
    for tau in [-31.0, -30.1, -29.5, -25.0, 0.0, 30.0, 50.0] {
        for (i, d) in fan(&o.hole, 40, 2.5).iter().enumerate() {
            let h = o.ray(tau, d, 200.0);
            let mut y = hamilton::start(&o.hole, d);
            // this chart's time is u + r
            y[0] = o.u_at(tau) + 30.0;
            let gap = |y: &[f64; 8]| {
                let r = (y[1] * y[1] + y[2] * y[2] + y[3] * y[3]).sqrt();
                (r - ball(y[0] - r), r)
            };
            let opts = Options {
                h_max: 0.5,
                ..Options::default()
            };
            let mut before = (y, 0.0);
            let mut last = y;
            let t = trace_high_order(
                &m,
                y,
                f64::NEG_INFINITY,
                opts,
                |y| {
                    let (g, r) = gap(y);
                    if g < 0.0 && r > 0.02 {
                        return Some(1);
                    }
                    before = (*y, r);
                    last = *y;
                    (!(0.02..=200.0).contains(&r)).then_some(2)
                },
                None,
            );
            if t.stop == Stop::Event(1) {
                // land by bisection on the length of the last step
                let (mut lo, mut hi) = (0.0, -1.0);
                let go = |l| trace_high_order(&m, last, l, opts, |_| None, None).y;
                for _ in 0..50 {
                    let l = 0.5 * (lo + hi);
                    if gap(&go(l)).0 > 0.0 {
                        lo = l;
                    } else {
                        hi = l;
                    }
                }
                let e = go(lo);
                let r = gap(&e).1;
                assert_eq!(h.fate, Fate::Surface, "tau {tau}, ray {i}: {e:?}");
                let at = [e[1] / r, e[2] / r, e[3] / r];
                assert!(angle(&at, &h.dir) < 1e-7, "tau {tau} ray {i}: {at:?} {h:?}");
                // and the frequency there, −p·u with the surface's ṙ, u̇ = 1/(E₀ + ṙ) and this chart's time u + r
                let rising = surface(10.0, 0.0).0 > e[0] - r;
                let rdot = (2.0 / r - 0.2).max(0.0).sqrt() * if rising { 1.0 } else { -1.0 };
                let time = 1.0 / (0.8f64.sqrt() + rdot) + rdot;
                let omega = -(e[4] * time + rdot * (at[0] * e[5] + at[1] * e[6] + at[2] * e[7]));
                assert!(
                    (h.g * omega - 1.0).abs() < 1e-6,
                    "{tau} {i}: {h:?} {}",
                    1.0 / omega
                );
                seen[0] += 1;
            } else if gap(&t.y).1 > 100.0 {
                assert_eq!(h.fate, Fate::Sky, "tau {tau}, ray {i}");
                seen[1] += 1;
            } else {
                assert_eq!(h.fate, Fate::Dark, "tau {tau}, ray {i}");
                seen[2] += 1;
            }
        }
    }
    assert!(seen.iter().all(|&n| n > 10), "{seen:?}");
}

/// The middle of the ball: `g = (E₀ + ṙ)/√A(eye)`, for light straight out.
#[test]
fn outburst_middle() {
    let o = Outburst::new(30.0, 10.0).unwrap();
    let u0 = surface(10.0, 0.0).0;
    let a = (1.0f64 - 2.0 / 30.0).sqrt();
    for eta in [-3.0, -2.5, -1.0, 0.5, 1.5, 2.0] {
        let (u, r) = surface(10.0, eta);
        let h = o.ray((u - u0) * a, &[-1.0, 0.0, 0.0], 100.0);
        let rdot = -eta.signum() * (2.0 / r - 0.2f64).sqrt();
        let g = (0.8f64.sqrt() + rdot) / a;
        assert!((h.g / g - 1.0).abs() < 1e-8, "{eta}: {} {g}", h.g);
    }
    assert!(o.ray(o.first_light() - 1e-3, &[-1.0, 0.0, 0.0], 60.0).fate == Fate::Dark);
    assert!(o.ray(o.first_light() + 1e-3, &[-1.0, 0.0, 0.0], 60.0).g > 5.0);
    assert!((o.t_at(0.0) - (u0 + tortoise(30.0))).abs() < 1e-12);
}

/// What the clip uses in place of a traced ray for every pixel.
#[test]
fn table_against_rays() {
    let o = Outburst::new(30.0, 10.0).unwrap();
    for tau in [-29.0, 0.0, 45.0] {
        let t = o.table(tau, 16.0);
        let d = fan(&o.hole, 2000, 3.0);
        let a: Vec<Hit> = d.par_iter().map(|d| t.ray(d)).collect();
        let b: Vec<Hit> = d.par_iter().map(|d| o.ray(tau, d, 60.0)).collect();
        let c = compare(&a, &b);
        assert!(
            c.fate <= 2 && c.angle.p99 < 1e-4 && c.shift.p99 < 1e-4,
            "{tau}: {c:?}"
        );
    }
}

#[test]
fn nonsense_is_refused() {
    assert!(WhiteHole::neutral(2.9, Inside::Dark).is_none());
    assert!(WhiteHole::neutral(15.0, Inside::Dust(2.1)).is_none());
    assert!(WhiteHole::neutral(15.0, Inside::Universe).is_none());
    assert!(WhiteHole::charged(1.0, 15.0).is_none());
    assert!(WhiteHole::charged(0.0, 15.0).is_none());
    assert!(Outburst::new(30.0, 2.0).is_none());
    assert!(Outburst::new(9.0, 10.0).is_none());
}
