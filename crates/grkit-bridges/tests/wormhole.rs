//! Throats: the matter they need, the null-energy integral, tides, travel times, and rays through them.

use grkit_bridges::wormhole::{
    cross_at_speed, cross_freely, ellis_through_angle, light_angle, null_energy, shape,
};
use grkit_bridges::{BlackBounce, CompactThroat};
use grkit_metric::geodesic::trace;
use grkit_metric::metric::{complete_momentum, ricci, riemann, Metric};
use grkit_metric::ode::{Options, Stop};
use grkit_metric::{EllisWormhole, ReissnerNordstrom, StaticSpherical};

const HALF_PI: f64 = std::f64::consts::FRAC_PI_2;
const PI: f64 = std::f64::consts::PI;

fn close(got: f64, want: f64, tol: f64, what: &str) {
    let e = (got - want).abs();
    assert!(e <= tol, "{what}: {got} for {want}, off by {e:.2e}");
}

/// Closed-form stress and tides against the Einstein and Riemann tensors of the metric, in the static frame.
fn against_tensors<S: StaticSpherical>(s: &S, points: &[f64]) {
    for &r in points {
        let x = [0.0, r, 1.1, 0.4];
        let (g, ric, rm) = (s.components(&x), ricci(s, &x), riemann(s, &x));
        let sh = shape(s, r);
        let gi = |i: usize| 1.0 / g[i][i];
        let scalar: f64 = (0..4).map(|i| gi(i) * ric[i][i]).sum();
        let g_hat = |i: usize| gi(i).abs() * (ric[i][i] - 0.5 * scalar * g[i][i]) / (8.0 * PI);
        let m = sh.matter();
        let tol = 1e-13 / (sh.r * sh.r);
        close(m.rho, g_hat(0), tol, "ρ");
        close(m.p_radial, g_hat(1), tol, "p_l");
        close(m.p_tangential, g_hat(2), tol, "p_t");
        close(m.p_tangential, g_hat(3), tol, "p_φ");
        close(
            sh.null_energy(),
            8.0 * PI * (m.rho + m.p_radial),
            10.0 * tol,
            "NEC",
        );
        // R_îĵk̂l̂ of a diagonal metric; tide on a body moving at v along l: −R^i_{0′ i 0′}
        let hat = |a: usize, b: usize| {
            g[a][a] * rm[a][b][a][b] * (gi(a) * gi(b)).abs() // R_{abab} in the static frame
        };
        for v in [0.0, 0.3, 0.9] {
            let t = sh.tide(v);
            let g2 = 1.0 / (1.0 - v * v);
            close(t.radial, -hat(1, 0), 10.0 * tol, "radial tide");
            let want = -g2 * (hat(2, 0) + v * v * hat(2, 1));
            close(t.lateral, want, 10.0 * g2 * tol, "lateral tide");
        }
    }
}

#[test]
fn matter_and_tides_are_the_curvature() {
    against_tensors(&EllisWormhole::new(1.3), &[-4.0, 0.0, 0.2, 2.0]);
    against_tensors(
        &CompactThroat::new(1.0, 0.8),
        &[-3.0, -0.8, -0.79, -0.3, 0.0, 0.5, 0.8, 2.0],
    );
    against_tensors(
        &BlackBounce::new(1.0, 2.5),
        &[-6.0, -1.0, 0.0, 0.4, 3.0, 20.0],
    );
    against_tensors(&BlackBounce::new(1.0, 1.0), &[2.0, 5.0, -3.0]);
    // outside a hole: vacuum plus field; and the textbook tides 2M/r³, −M/r³, the same at any radial speed
    against_tensors(&ReissnerNordstrom::new(1.0, 0.6), &[2.5, 7.0]);
    let t = shape(&ReissnerNordstrom::new(1.0, 0.0), 6.0).tide(0.7);
    close(t.radial, 2.0 / 216.0, 1e-15, "2M/r³");
    close(t.lateral, -1.0 / 216.0, 1e-15, "−M/r³");
}

#[test]
fn every_throat_flares_out_and_breaks_the_null_energy_condition() {
    let e = shape(&EllisWormhole::new(1.5), 0.0);
    let c = shape(&CompactThroat::new(1.5, 0.4), 0.0);
    let b = shape(&BlackBounce::new(1.0, 3.0), 0.0);
    for s in [e, c, b] {
        assert!(s.r_l == 0.0 && s.r_ll > 0.0 && s.null_energy() < 0.0);
        close(s.shape_function(), s.r, 0.0, "b = R at the throat");
    }
    close(e.null_energy(), -2.0 / 2.25, 1e-15, "−2/b₀²");
    close(
        c.null_energy(),
        -15.0 / (4.0 * 1.5 * 0.4),
        1e-14,
        "−15/4ab₀",
    );
    close(
        b.null_energy(),
        -2.0 * (1.0 - 2.0 / 3.0) / 9.0,
        1e-16,
        "−2A/a²",
    );
}

/// The compact throat: nothing at all outside |l| = a, and the closed forms for how much is inside.
#[test]
fn exotic_matter_only_inside() {
    let w = CompactThroat::new(2.0, 0.5);
    for l in [0.5, 0.7, -0.5001, -9.0] {
        let m = shape(&w, l).matter();
        for v in [m.rho, m.p_radial, m.p_tangential] {
            close(v, 0.0, 1e-16, "outside");
        }
        for v in riemann(&w, &[0.0, l, 1.0, 0.0])
            .iter()
            .flatten()
            .flatten()
            .flatten()
        {
            close(*v, 0.0, 1e-13, "flat");
        }
    }
    // R meets |l| + const with three derivatives: the stress is small just inside
    assert!(shape(&w, 0.4999).matter().rho.abs() < 1e-6);
    let energy = |w: CompactThroat| {
        let f = |l: f64| {
            let s = shape(&w, l);
            4.0 * PI * s.r * s.r * s.matter().rho
        };
        grkit_num::integrate(f, -w.a, w.a, 1e-13).0
    };
    for w in [w, CompactThroat::new(1.0, 3.0)] {
        close(energy(w), w.energy(), 1e-12, "∫ρ dV");
    }
}

/// ∫8πT_kk dλ: closed forms, and the identity that makes it negative for every throat.
#[test]
fn averaged_null_energy() {
    let whole = |b: f64, l: f64| -2.0 / b * ((l / b).atan() + b * l / (l * l + b * b));
    for b in [0.5, 2.0] {
        let i = null_energy(&EllisWormhole::new(b), &[-40.0, 40.0]);
        close(i, whole(b, 40.0), 1e-12, "Ellis");
        close(whole(b, 1e9), -PI / b, 1e-8, "−π/b₀");
    }
    // with its edges on the path, matter in a small part of a long way is not stepped over
    let w = CompactThroat::new(1.0, 0.05);
    let i = null_energy(&w, &[-40.0, -0.05, 0.05, 9.0]);
    close(i, null_energy(&w, &[-0.05, 0.05]), 1e-11, "narrow");
    // and the way back costs the same
    close(null_energy(&w, &[0.05, -0.05]), i, 1e-11, "backwards");
    // the same for any mass of the black bounce
    let i = null_energy(&BlackBounce::new(1.0, 2.2), &[-40.0, 40.0]);
    close(i, whole(2.2, 40.0), 1e-12, "black bounce");
    // ∮ = −2∫(R_l/R)²dl/√A − 2[R_l/(R√A)]
    fn by_parts<S: StaticSpherical>(s: &S, l: f64) -> f64 {
        let end = |r: f64| {
            let h = shape(s, r);
            h.r_l / (h.r * s.a(r).sqrt())
        };
        let f = |r: f64| {
            let h = shape(s, r);
            (h.r_l / h.r).powi(2) * (s.b(r) / s.a(r)).sqrt()
        };
        -2.0 * (end(l) - end(-l)) - 2.0 * grkit_num::integrate(f, -l, l, 1e-13).0
    }
    let b = BlackBounce::new(1.0, 2.2);
    close(
        by_parts(&b, 9.0),
        null_energy(&b, &[-9.0, 9.0]),
        1e-12,
        "bounce",
    );
    let mut last = 0.0;
    for a in [4.0, 1.0, 0.1, 0.001] {
        let w = CompactThroat::new(1.0, a);
        let i = null_energy(&w, &[-a, a]);
        close(by_parts(&w, a), i, 1e-11, "compact");
        assert!(i < last && i > -4.0, "{i}");
        last = i;
    }
    close(last, -4.0, 2e-3, "thin throat: −4/b₀");
}

/// Bodies and light go through, both ways, and take the time they should.
#[test]
fn crossing() {
    // free flight through the black bounce wormhole from rest far away: integration against quadrature
    let s = BlackBounce::new(1.0, 2.2);
    let (t, tau) = cross_freely(&s, &[12.0, 0.0, -12.0], 1.0);
    for sign in [1.0, -1.0] {
        let x = [0.0, 12.0 * sign, HALF_PI, 0.0];
        let p = complete_momentum(&s, &x, &[-1.0, 0.0, 0.0, 0.0], 1, 1.0, -sign);
        let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
        let out = trace(&s, y0, tau, Options::default(), |_| None, None);
        assert_eq!(out.stop, Stop::End);
        close(out.y[1], -12.0 * sign, 1e-8, "far side");
        close(out.y[0], t, 1e-8, "static time");
    }
    // where A = 1 the clocks are flat ones
    let w = CompactThroat::new(1.0, 0.5);
    let (t, tau) = cross_at_speed(&w, &[-3.0, 0.0, 5.0], 0.6);
    close(t, 8.0 / 0.6, 1e-13, "t = L/v");
    close(tau, 8.0 / 0.6 * 0.8, 1e-13, "τ = L/γv");
    let (t2, tau2) = cross_freely(&w, &[-3.0, 0.0, 5.0], 1.25); // γ = 1.25 is v = 0.6
    close(t, t2, 1e-13, "same trip");
    close(tau, tau2, 1e-13, "same trip");
    // proper distance through the bounce is ∫dr/√A, so a slow ship's clock and the static ones differ
    let (t, tau) = cross_at_speed(&s, &[-12.0, 12.0], 0.1);
    assert!(tau < t * 0.99);
    // light with b below the throat's critical value goes through; above it, it turns back
    let e = EllisWormhole::new(1.0);
    for (b, through) in [(0.6, true), (0.999, true), (1.001, false)] {
        let x = [0.0, 1e4, HALF_PI, 0.0];
        let p = complete_momentum(&e, &x, &[-1.0, 0.0, 0.0, b], 1, 0.0, -1.0);
        let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
        let end = |y: &[f64; 8]| (y[1].abs() > 1e4 + 1.0).then_some(1);
        let out = trace(&e, y0, f64::INFINITY, Options::default(), end, None);
        assert_eq!(out.y[1] < 0.0, through, "b = {b}");
        if through {
            let tails = b / 1e4 + b / out.y[1].abs();
            close(out.y[3] + tails, ellis_through_angle(1.0, b), 1e-8, "angle");
        }
    }
    close(
        light_angle(&e, &[-1e3, 0.0, 1e3], 0.6) + 2.0 * 0.6 / 1e3,
        ellis_through_angle(1.0, 0.6),
        1e-9,
        "quadrature",
    );
    // the compact throat's critical impact parameter is its radius too (A = 1, so C/A is least there)
    for (b, through) in [(0.99, true), (1.01, false)] {
        let x = [0.0, 20.0, HALF_PI, 0.0];
        let p = complete_momentum(&w, &x, &[-1.0, 0.0, 0.0, b], 1, 0.0, -1.0);
        let y0 = [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]];
        let opts = Options {
            h_max: 0.1,
            ..Options::default()
        };
        let end = |y: &[f64; 8]| (y[1].abs() > 20.5).then_some(1);
        let out = trace(&w, y0, f64::INFINITY, opts, end, None);
        assert_eq!(out.y[1] < 0.0, through, "b = {b}");
        if through {
            let want = light_angle(&w, &[out.y[1], 0.0, 20.0], b);
            close(out.y[3], want, 1e-9, "swept angle");
        }
    }
}

/// The two new static metrics keep `grkit-metric`'s rules for certified types: at 256 bits their curvature encloses the closed
/// form, tightly; and a ball that straddles the edge of the compact throat gives no answer instead of a wrong one.
#[test]
fn enclosures_in_certified_balls() {
    use grkit_prec::{mag::Mag, Ball, Scalar};
    type B = Ball<8>;
    let b = |x: f64| B::from_f64(x);
    // a tight ball of zero, and the bits it proves
    let zero = |d: B, what: &str| {
        assert!(!d.nan && d.lower_abs().is_zero(), "{what}: excludes 0");
        assert!(d.radius_f64() < 1e-60, "{what}: {:.1e}", d.radius_f64());
    };
    let bounce = BlackBounce::new(1.1, 2.9);
    let r = b(0.7);
    let ric = ricci(&bounce, &[b(0.0), r, b(1.0), b(0.0)]);
    // R_rr + R_tt/A² = −2a²/(r² + a²)², from the sum over a null vector
    let a = bounce.a(r);
    let c = r * r + b(2.9) * b(2.9);
    let want = -(b(2.0) * b(2.9) * b(2.9)) / (c * c);
    zero(ric[1][1] + ric[0][0] / (a * a) - want, "bounce");
    let w = CompactThroat::new(1.3, 0.7);
    let l = b(0.3);
    let ric = ricci(&w, &[b(0.0), l, b(1.0), b(0.0)]);
    let x = l / b(0.7);
    let u = b(1.0) - x * x;
    let r2 = b(15.0) / (b(8.0) * b(0.7)) * u * u;
    let rr = w.c(l).sqrt_b();
    zero(ric[1][1] + b(2.0) * r2 / rr, "compact throat");
    let edge = b(0.7).inflate_mag(&Mag::from_f64_up(1e-9));
    assert!(w.c(edge).nan && !w.c(b(0.7)).nan);
}
