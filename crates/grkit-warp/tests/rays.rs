//! Light through a bubble: conserved energy against measured frequency, quadratures, a second set of equations,
//! the thin-wall limit, and for v > 1 the horizon and the Mach cone.

use grkit_metric::geodesic::trace;
use grkit_metric::ode::{integrate, Options};
use grkit_warp::light::{
    axis_lead, axis_time, follow, horizon_radius, horizon_rate, mach_cone, mach_cone_from,
    null_momentum, sight, Fate,
};
use grkit_warp::{Bubble, Comoving, Lab, Shape, Tanh, Wall};

fn wall() -> Wall {
    Wall::new(1.0, 1.5)
}
fn close(a: f64, b: f64, tol: f64, what: &str) {
    assert!((a - b).abs() <= tol, "{what}: {a} against {b}");
}
fn unit(deg: f64) -> [f64; 3] {
    let (s, c) = deg.to_radians().sin_cos();
    // off the z = 0 plane, to use all three dimensions
    [c, 0.6 * s, 0.8 * s]
}
fn both<S: Shape>(v: f64, s: S) -> [Bubble<S>; 2] {
    [Bubble::alcubierre(v, s), Bubble::natario(v, s)]
}

#[test]
fn frequency_shift_is_one_plus_v_cos() {
    for v in [0.0, 0.5, 0.95, 2.0] {
        for b in both(v, wall()) {
            for a in [0.0, 20.0, 60.0, 90.0, 110.0, 130.0] {
                let s = sight(&b, &unit(a), 100.0);
                assert_eq!(s.ray.fate, Fate::Out);
                assert!(s.ray.shell < 1e-9, "shell {}", s.ray.shell);
                close(s.shift, 1.0 + v * s.from[0], 1e-9, "shift");
                assert!(v == 0.0 || s.shift > 0.0);
            }
            // head-on: 1 + v, no γ
            close(
                sight(&b, &[1.0, 0.0, 0.0], 100.0).shift,
                1.0 + v,
                1e-9,
                "ahead",
            );
            if v < 1.0 {
                close(
                    sight(&b, &[-1.0, 0.0, 0.0], 400.0).shift,
                    1.0 - v,
                    1e-9,
                    "behind",
                );
            }
        }
        // Alcubierre's flow leaves light that crosses at right angles alone: p_X = 0 stays 0
        let s = sight(&Bubble::alcubierre(v, wall()), &[0.0, 1.0, 0.0], 100.0);
        assert_eq!(s.from[0], 0.0);
    }
}

#[test]
fn axis_times_equal_the_quadrature() {
    for v in [0.5, 0.9, 3.0] {
        for b in both(v, wall()) {
            // from outside, ahead, to the centre and out behind; the ray ends a little beyond r = 1.5
            let r = follow(&b, &[2.5, 0.0, 0.0], &[-1.0, 0.0, 0.0], 1e3);
            assert_eq!(r.fate, Fate::Out);
            close(r.t, axis_time(&b, 2.5, r.at[0]), 1e-9, "backward");
            if v < 1.0 {
                let r = follow(&b, &[0.0; 3], &[1.0, 0.0, 0.0], 1e3);
                assert_eq!(r.fate, Fate::Out);
                close(r.t, axis_time(&b, 0.0, r.at[0]), 1e-9, "forward");
                // through the bubble and on, against light beside it at 1 − v: the lead
                let r = follow(&b, &[-2.0, 0.0, 0.0], &[1.0, 0.0, 0.0], 1e3);
                let lab = r.at[0] + v * r.t;
                close(lab - (-2.0 + r.t), axis_lead(&b), 1e-9, "lead");
                assert!(axis_lead(&b) > 0.0);
            } else {
                assert!(axis_time(&b, 0.0, 3.0).is_infinite());
                assert!(axis_time(&b, 0.0, 1.0).is_finite());
                assert!(axis_lead(&b).is_nan());
            }
        }
    }
    // v < 0 is the mirror image, inside the flat ball, up to its horizon and beyond it
    for v in [0.5, 1.0, 2.0, 3.0] {
        for (there, back) in both(v, wall()).into_iter().zip(both(-v, wall())) {
            for (x0, x1) in [(0.0, 0.5), (0.0, 1.1), (0.0, 1.4), (0.0, 3.0), (2.5, -2.0)] {
                let (t, m) = (axis_time(&there, x0, x1), axis_time(&back, -x0, -x1));
                let same = t == m || (t / m - 1.0).abs() < 1e-13;
                assert!(same && t > 0.0, "{v}: {x0} to {x1}: {t}, {m}");
            }
        }
    }
    close(
        axis_time(&Bubble::alcubierre(-2.0, wall()), 0.0, -0.5),
        0.5,
        1e-15,
        "flat inside",
    );
    let one = Bubble::alcubierre(1.0, wall());
    assert!(axis_time(&one, 0.0, 1.6).is_infinite() && axis_time(&one, 0.0, 1.2).is_finite());
}

/// The same rays from other equations: Fermat optics in a moving medium, `dX/dt = n + w`, `dp/dt = −∇(w·p)`, in
/// coordinate time, with the wind and its gradient written out by hand; and the lab chart, which depends on time.
#[test]
fn two_other_integrations() {
    let (inner, w) = (1.0, 0.5);
    let f = move |r: f64| {
        let s = ((r - inner) / w).clamp(0.0, 1.0);
        1.0 - s.powi(4) * (35.0 - 84.0 * s + 70.0 * s * s - 20.0 * s.powi(3))
    };
    let df = move |r: f64| {
        let s = ((r - inner) / w).clamp(0.0, 1.0);
        -140.0 * (s * (1.0 - s)).powi(3) / w
    };
    for v in [0.8, 2.0] {
        let b = Bubble::alcubierre(v, wall());
        for (d, n) in [
            ([0.0, 0.0, 0.0], unit(70.0)),
            ([0.3, -0.4, 0.2], unit(140.0)),
            ([2.0, 1.1, 0.3], [-1.0, 0.0, 0.0]),
        ] {
            let r = follow(&b, &d, &n, 1e3);
            assert_eq!(r.fate, Fate::Out);
            let rhs = |y: &[f64; 6]| {
                let r = (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]).sqrt();
                let o = (y[3] * y[3] + y[4] * y[4] + y[5] * y[5]).sqrt();
                let k = if r > 0.0 { -y[3] * v * df(r) / r } else { 0.0 };
                [
                    y[3] / o + v * (f(r) - 1.0),
                    y[4] / o,
                    y[5] / o,
                    k * y[0],
                    k * y[1],
                    k * y[2],
                ]
            };
            let opts = Options {
                h_max: 0.02,
                ..Options::default()
            };
            let y0 = [d[0], d[1], d[2], n[0], n[1], n[2]];
            let q = integrate(rhs, y0, r.t, opts, |_| None, |_, _| {}).y;
            let o = (q[3] * q[3] + q[4] * q[4] + q[5] * q[5]).sqrt();
            for i in 0..3 {
                close(q[i], r.at[i], 1e-8, "optics, place");
                close(q[i + 3] / o, r.dir[i], 1e-8, "optics, direction");
            }
            // lab chart: covariant spatial momenta are the same, p_t gains −v p_x
            let p = null_momentum(&b, &d, &n, 1.0);
            let y0 = [0.0, d[0], d[1], d[2], p[0] - v * p[1], p[1], p[2], p[3]];
            let o = Options {
                h_max: 0.02,
                ..Options::default()
            };
            let e = -p[0]; // λ in `r` is for E = 1
            let y = trace(&Lab(b), y0, r.lambda / e, o, |_| None, None).y;
            close(y[0], r.t, 1e-8, "lab, t");
            close(y[1] - v * y[0], r.at[0], 1e-8, "lab, x");
            close(y[2], r.at[1], 1e-8, "lab, y");
        }
    }
}

/// A thin wall refracts like an interface: the momentum along it and E are kept, `|p′| − v p′_x = |p|`. From a point
/// off the centre, against rays through walls of 1/200 and 1/800, the difference falling as the thickness.
#[test]
fn thin_wall_is_refraction() {
    for v in [0.6, 1.8] {
        for deg in [50.0f64, 100.0, 160.0] {
            let (d, n) = (
                [0.2, 0.5, 0.0],
                [deg.to_radians().cos(), deg.to_radians().sin(), 0.0],
            );
            // where the straight ray meets r = 1
            let dn = d[0] * n[0] + d[1] * n[1];
            let l = -dn + (dn * dn + 1.0 - 0.29).sqrt();
            let h = [d[0] + l * n[0], d[1] + l * n[1]];
            // p′ = p + μ r̂ with |p| = 1: μ²(1 − v²h²) + 2μ(p·h − a v h) + 1 − a² = 0, a = 1 + v p_x
            let (ph, a) = (n[0] * h[0] + n[1] * h[1], 1.0 + v * n[0]);
            let (qa, qb, qc) = (1.0 - (v * h[0]).powi(2), ph - a * v * h[0], 1.0 - a * a);
            let root = (qb * qb - qa * qc).sqrt();
            let out = [(-qb + root) / qa, (-qb - root) / qa]
                .map(|m| [n[0] + m * h[0], n[1] + m * h[1]])
                .into_iter()
                .find(|p| {
                    let o = p[0].hypot(p[1]);
                    let e = o - v * p[0];
                    // the root on the right branch, moving outwards
                    (e - 1.0).abs() < 1e-9 && (p[0] / o - v) * h[0] + p[1] / o * h[1] > 0.0
                });
            let p = out.expect("a way out");
            let o = p[0].hypot(p[1]);
            let miss = |w: f64| {
                let b = Bubble::alcubierre(v, Wall::new(1.0, 1.0 + w));
                let r = follow(&b, &d, &n, 1e3);
                assert_eq!(r.fate, Fate::Out);
                (r.dir[0] - p[0] / o).hypot(r.dir[1] - p[1] / o)
            };
            let (e1, e2) = (miss(0.005), miss(0.00125));
            assert!(e1 < 0.02, "v {v} {deg}: {e1}");
            assert!(e2 < 0.3 * e1 && e2 > 0.2 * e1, "v {v} {deg}: {e1} {e2}");
        }
    }
}

/// A wall ten thousand times thinner than the bubble is not stepped over: E and the direction far away still agree.
#[test]
fn a_very_thin_wall_is_not_missed() {
    let b = Bubble::alcubierre(0.5, Wall::new(1.0, 1.0001));
    for k in 0..8 {
        let n = unit(10.0 + 20.0 * k as f64);
        let r = follow(&b, &[0.13, 0.2, 0.0], &n, 100.0);
        assert_eq!(r.fate, Fate::Out);
        let e = 1.0 / r.omega;
        close(e, 1.0 - 0.5 * r.dir[0], 1e-8, "E");
    }
}

/// Nor is the bubble, by light that has crossed three hundred radii of empty space to reach it.
#[test]
fn light_from_far_away_meets_the_bubble() {
    let b = Bubble::alcubierre(0.5, wall());
    let far = follow(&b, &[300.0, 1.2, 0.0], &[-1.0, 0.0, 0.0], 1e4);
    let near = follow(&b, &[2.0, 1.2, 0.0], &[-1.0, 0.0, 0.0], 1e4);
    assert!(near.dir[1].abs() > 0.1);
    close(far.dir[1], near.dir[1], 1e-9, "bend");
}

#[test]
fn a_slow_bubble_has_no_horizon() {
    for v in [0.0, 0.5, 0.999, 1.0, -3.0, f64::NAN] {
        let b = Bubble::alcubierre(v, wall());
        assert!(horizon_radius(&b).is_nan() && horizon_rate(&b).is_nan());
        assert!(mach_cone(&b).apex.is_nan());
    }
    let b = Bubble::alcubierre(0.999, wall());
    let r = follow(&b, &[0.0; 3], &[1.0, 0.0, 0.0], 1e5);
    assert_eq!(r.fate, Fate::Out);
}

#[test]
fn forward_light_stops_at_the_horizon() {
    // tanh: f = 1/(1 + sinh²σr/cosh²σR) = 1 − 1/v gives sinh σr = cosh σR/√(v − 1)
    for v in [1.2, 2.0, 7.0] {
        let b = Bubble::alcubierre(v, Tanh::new(1.0, 4.0));
        let want = (4.0f64.cosh() / (v - 1.0f64).sqrt()).asinh() / 4.0;
        close(horizon_radius(&b), want, 1e-14, "tanh horizon");
    }
    for b in both(2.0, wall()) {
        let (rh, k) = (horizon_radius(&b), horizon_rate(&b));
        // half way through a symmetric wall, where |f′| = 140/(64 w)
        close(rh, 1.25, 1e-14, "r_H");
        close(k, 2.0 * 140.0 / 64.0 / 0.5, 1e-12, "κ");
        // g_tt = w² − 1 = 0 there
        let w = Comoving(b).wind(&[rh, 0.0, 0.0]);
        close(w[0], -1.0, 1e-14, "wind");
        let at = |t| follow(&b, &[0.0; 3], &[1.0, 0.0, 0.0], t);
        let (p, q) = (at(1.8), at(2.6));
        assert!(p.fate == Fate::Held && q.fate == Fate::Held);
        let rate = ((rh - p.at[0]) / (rh - q.at[0])).ln() / (q.t - p.t);
        close(rate / k, 1.0, 1e-3, "exponent");
        // the frequency there is 1/(1 + w), and grows at the same rate
        let w = Comoving(b).wind(&q.at);
        close(q.omega * (1.0 + w[0]), 1.0, 1e-6, "blueshift");
        close(
            (q.omega / p.omega).ln() / (q.t - p.t) / k,
            1.0,
            1e-3,
            "blueshift rate",
        );
        // yet X = λ: the ray runs out of chart at a finite affine parameter, λ = r_H
        close(p.lambda, p.at[0], 1e-10, "affine");
        close(q.lambda, q.at[0], 1e-10, "affine");
        // backward light leaves unhindered, and light from ahead gets in
        assert_eq!(
            follow(&b, &[0.0; 3], &[-1.0, 0.0, 0.0], 50.0).fate,
            Fate::Out
        );
        assert_eq!(sight(&b, &[1.0, 0.0, 0.0], 50.0).ray.fate, Fate::Out);
        // looking straight behind: held at −r_H, frequency falling to nothing
        let s = sight(&b, &[-1.0, 0.0, 0.0], 2.6);
        assert_eq!(s.ray.fate, Fate::Held);
        close(s.ray.at[0], -rh, 1e-6, "held behind");
        assert!(s.shift < 1e-5 && s.from[0].is_nan());
    }
}

/// Rays from the centre in every direction end up behind the cone, come as close to it as one likes, and leave
/// with n_x < 1/v; the generator leaves with n_x = 1/v.
#[test]
fn the_centre_cannot_signal_beyond_the_mach_cone() {
    for v in [1.3, 2.0, 5.0] {
        for b in both(v, wall()) {
            let m = mach_cone(&b);
            assert_eq!(m.edge.fate, Fate::Out);
            close(m.edge.dir[0], 1.0 / v, 1e-9, "Mach angle");
            close(m.half_angle.sin(), 1.0 / v, 1e-15, "half angle");
            assert!(m.apex > horizon_radius(&b));
            // the starting offset does not matter
            for eps in [1e-2, 1e-3, 1e-5] {
                close(mach_cone_from(&b, eps).apex, m.apex, 1e-9, "offset");
            }
            let e = |eps| (mach_cone_from(&b, eps).apex - m.apex).abs();
            assert!(e(0.2) < 2e-4 && e(0.1) < 0.1 * e(0.2) + 1e-12);
            // apex of the cone through a point out there: X + √(v² − 1) y
            let apex = |r: &grkit_warp::light::Ray| {
                r.at[0] + (v * v - 1.0).sqrt() * r.at[1].hypot(r.at[2])
            };
            let mut best = f64::NEG_INFINITY;
            for k in 0..30 {
                let a = 180.0 * 0.6f64.powi(k);
                let r = follow(&b, &[0.0; 3], &unit(a), 200.0);
                assert_eq!(r.fate, Fate::Out);
                assert!(r.dir[0] < 1.0 / v + 1e-9);
                assert!(apex(&r) < m.apex + 1e-7, "{a}: {} {}", apex(&r), m.apex);
                best = best.max(apex(&r));
            }
            close(best, m.apex, 1e-4, "closest");
        }
    }
}

/// What the centre can see is the mirror image in X of what it can signal to.
#[test]
fn seeing_mirrors_signalling() {
    for b in both(2.0, wall()) {
        let n = unit(35.0);
        let out = follow(&b, &[0.0; 3], &n, 100.0);
        let seen = sight(&b, &[-n[0], n[1], n[2]], 100.0);
        close(seen.ray.at[0], -out.at[0], 1e-12, "X");
        close(seen.ray.at[1], out.at[1], 1e-12, "y");
        close(seen.ray.t, -out.t, 1e-12, "t");
    }
}

#[test]
fn no_answer_where_there_is_none() {
    // forward light outside a fast bubble has E < 0
    let b = Bubble::alcubierre(2.0, wall());
    let r = follow(&b, &[3.0, 0.0, 0.0], &[1.0, 0.0, 0.0], 10.0);
    assert!(r.fate == Fate::Failed && r.omega.is_nan());
    let bad = Bubble::alcubierre(0.5, Wall::new(2.0, 1.0));
    assert_eq!(
        follow(&bad, &[0.0; 3], &[1.0, 0.0, 0.0], 10.0).fate,
        Fate::Failed
    );
}
