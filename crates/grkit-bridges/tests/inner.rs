//! The bounce through a charged hole, and the blueshift at its inner horizon.

use grkit_bridges::radial::{
    bounce_period, light_shift, proper_time, surface_gravity, turning_radius,
};
use grkit_bridges::{BlackBounce, Eddington, TimeReversed};
use grkit_metric::geodesic::trace;
use grkit_metric::metric::{lower, norm_covector, raise, ricci};
use grkit_metric::ode::{Options, Stop};
use grkit_metric::{KerrSchild, Metric, ReissnerNordstrom, StaticSpherical};

const HALF_PI: f64 = std::f64::consts::FRAC_PI_2;

fn close(got: f64, want: f64, tol: f64, what: &str) {
    let e = (got - want).abs();
    assert!(e <= tol, "{what}: {got} for {want}, off by {e:.2e}");
}

fn state<M: Metric>(m: &M, x: [f64; 4], u: [f64; 4]) -> [f64; 8] {
    let p = lower(m, &x, &u);
    [x[0], x[1], x[2], x[3], p[0], p[1], p[2], p[3]]
}

#[test]
fn proper_time_against_quadrature_and_its_special_cases() {
    for (q, e) in [
        (0.0, 0.6),
        (0.0, 1.0),
        (0.8, 0.9),
        (0.8, 1.0),
        (0.8, 1.0 + 1e-9),
        (0.5, 1.7),
        (0.99, 0.999_999),
    ] {
        let m = 1.0;
        let lo = turning_radius(m, q, e);
        let k = (e - 1.0) * (e + 1.0);
        let top = if k < 0.0 {
            ((m * m + k * q * q).sqrt() + m) / -k
        } else {
            50.0
        };
        for part in [0.03, 0.4, 0.97] {
            let r = lo + part * (top.min(50.0) - lo);
            // dτ = dr/|ṙ|, r = lo + x²
            let c = 2.0 * m + 2.0 * k * lo;
            let f = |x: f64| 2.0 * (lo + x * x) / (c + k * x * x).sqrt();
            let want = grkit_num::integrate(f, 0.0, (r - lo).sqrt(), 1e-14).0;
            close(proper_time(m, q, e, r) / want, 1.0, 3e-14, "τ");
        }
        // and ṙ² = E² − A at the radius it says it turns
        if q > 0.0 {
            let a = ReissnerNordstrom::new(m, q).a(lo);
            close(a, e * e, 1e-13 * a.max(1.0), "turn");
            assert!(lo < ReissnerNordstrom::new(m, q).horizons().1);
        }
        if k < 0.0 {
            // the last digits of the top cost √ε there
            close(
                2.0 * proper_time(m, q, e, top * (1.0 - 1e-14)) / bounce_period(m, e),
                1.0,
                1e-6,
                "period",
            );
        }
    }
    let (m, q, r) = (1.0, 0.8, 7.0f64);
    let marginal = (m * r + q * q) * (2.0 * m * r - q * q).sqrt() / (3.0 * m * m);
    close(proper_time(m, q, 1.0, r), marginal, 1e-14, "E = 1");
    assert!(proper_time(m, q, 1.0, 0.3).is_nan());
}

/// In through r₊ and r₋, turn, and out through r₋ and r₊ into another exterior: ingoing chart on the way in, its time
/// reverse on the way out. The two charts agree at the turn, where ṙ = 0 makes both time components ṫ = E/A.
#[test]
fn the_bounce_through_a_charged_hole() {
    let (m, q, e) = (1.0, 0.8, 1.0);
    let rn = ReissnerNordstrom::new(m, q);
    let (rp, rm) = rn.horizons();
    close(rp, 1.6, 1e-15, "r+");
    close(rm, 0.4, 1e-15, "r-");
    let (black, white) = (Eddington(rn), TimeReversed(Eddington(rn)));
    let r_start = 10.0;
    let rdot = -(e * e - rn.a(r_start)).sqrt();
    let y0 = state(
        &black,
        [0.0, r_start, HALF_PI, 0.0],
        [1.0 / (e - rdot), rdot, 0.0, 0.0],
    );
    let half = proper_time(m, q, e, r_start);
    let inward = trace(&black, y0, half, Options::default(), |_| None, None);
    assert_eq!(inward.stop, Stop::End);
    let lo = turning_radius(m, q, e);
    close(lo, 0.32, 1e-15, "r_min");
    close(inward.y[1], lo, 1e-9, "turn");
    close(inward.y[4], -e, 1e-13, "E");
    assert!(inward.norm_drift < 1e-10);
    // hand over
    let at = [0.0, inward.y[1], HALF_PI, 0.0];
    let y1 = state(&white, at, [e / rn.a(at[1]), 0.0, 0.0, 0.0]);
    close(
        norm_covector(&white, &at, &[y1[4], y1[5], y1[6], y1[7]]),
        -1.0,
        1e-9,
        "norm at the turn",
    );
    let outward = trace(&white, y1, half, Options::default(), |_| None, None);
    close(outward.y[1], r_start, 1e-7, "out again");
    let u = raise(
        &white,
        &[outward.y[0], outward.y[1], outward.y[2], outward.y[3]],
        &[outward.y[4], outward.y[5], outward.y[6], outward.y[7]],
    );
    assert!(u[0] > 0.0 && u[1] > 0.0);
    // horizon to horizon, r₊ in to r₊ out: 2(Mr₊ + Q²)√(2Mr₊ − Q²)/3M²
    let between = 2.0 * proper_time(m, q, e, rp);
    close(between, 2.0 * 2.24 * 2.56f64.sqrt() / 3.0, 1e-14, "2.3893");
}

/// Kerr–Schild coordinates are ingoing Eddington–Finkelstein ones too, so for E > 0 they do not stop at r₋: only a
/// body with E < 0 between the horizons (P = E(r² + a²) − aL in Kerr) runs into v → ∞ there.
#[test]
fn kerr_schild_reaches_inside_the_inner_horizon() {
    let ks = KerrSchild::new(1.0, 0.0, 0.8);
    let rn = ReissnerNordstrom::new(1.0, 0.8);
    let r = 6.0;
    let rdot = -(1.0 - rn.a(r)).sqrt();
    // t_K = v − r
    let y0 = state(
        &ks,
        [0.0, r, 0.0, 0.0],
        [1.0 / (1.0 - rdot) - rdot, rdot, 0.0, 0.0],
    );
    let out = trace(
        &ks,
        y0,
        proper_time(1.0, 0.8, 1.0, r),
        Options::default(),
        |_| None,
        None,
    );
    close(out.y[1], 0.32, 1e-9, "turn inside r- = 0.4");
    // Kerr, a = 0.8: along the axis from rest far away, r₋ = 0.4; ṙ² = 2Mr/(r² + a²)
    let kerr = KerrSchild::kerr(1.0, 0.8);
    let z = 5.0;
    let g: [[f64; 4]; 4] = kerr.components(&[0.0, 0.0, 0.0, z]);
    let f = g[0][0] + 1.0;
    let rdot = -f.sqrt();
    let y0 = state(
        &kerr,
        [0.0, 0.0, 0.0, z],
        [1.0 / (1.0 - rdot) - rdot, 0.0, 0.0, rdot],
    );
    let out = trace(
        &kerr,
        y0,
        50.0,
        Options::default(),
        |y| (y[3] < 0.2).then_some(1),
        None,
    );
    assert_eq!(out.stop, Stop::Event(1));
    assert!(out.norm_drift < 1e-9 && out.y[0].abs() < 100.0);
}

/// Light met near r₋: shift · κ₋ · Δτ → 1, and the shift e-folds with advanced time at the rate κ₋.
#[test]
fn blueshift_at_the_inner_horizon() {
    let (m, q) = (1.0, 0.8);
    let rn = ReissnerNordstrom::new(m, q);
    let (rp, rm) = rn.horizons();
    let kappa = surface_gravity(&rn, rm);
    close(kappa, -(rp - rm) / (2.0 * rm * rm), 1e-14, "κ₋ = −3.75/M");
    close(
        surface_gravity(&rn, rp),
        (rp - rm) / (2.0 * rp * rp),
        1e-15,
        "κ₊",
    );
    // the light that diverges is the ingoing kind for E < 0 and the outgoing kind for E > 0
    for e in [-1.0, 1.0] {
        let mut last = f64::INFINITY;
        for i in 3..9 {
            let r = rm + 10f64.powi(-i);
            let rdot = -(e * e - rn.a(r)).sqrt();
            let (inn, out) = light_shift(rn.a(r), e, rdot);
            let (big, small) = if e < 0.0 { (inn, out) } else { (out, inn) };
            let left = proper_time(m, q, e, r) - proper_time(m, q, e, rm);
            let gap = (big.abs() * -kappa * left - 1.0).abs();
            assert!(gap < last.max(1e-7), "{gap} after {last}");
            last = gap;
            assert!(small.abs() < 1.0);
        }
        assert!(last < 1e-7, "{last}");
    }
    // by integration in the ingoing chart, E = −1: v runs away while τ stays finite
    let chart = Eddington(rn);
    let r = 1.0;
    let rdot = -(1.0 - rn.a(r)).sqrt();
    let y0 = state(
        &chart,
        [0.0, r, HALF_PI, 0.0],
        [(-1.0 + rdot) / rn.a(r), rdot, 0.0, 0.0],
    );
    let mut points = vec![];
    let mut v = 2.0;
    let mut y = y0;
    let mut tau = 0.0;
    while v < 6.0 {
        let out = trace(
            &chart,
            y,
            1.0,
            Options::default(),
            |y| (y[0] > v).then_some(1),
            None,
        );
        assert_eq!(out.stop, Stop::Event(1));
        (y, tau) = (out.y, tau + out.lambda);
        let u = raise(&chart, &[y[0], y[1], y[2], y[3]], &[y[4], y[5], y[6], y[7]]);
        points.push((y[0], u[0].ln()));
        v += 0.5;
    }
    let (a, b) = (points[points.len() - 2], points[points.len() - 1]);
    close((b.1 - a.1) / (b.0 - a.0), 3.75, 1e-4, "d ln ω / dv");
    let cross = proper_time(m, q, 1.0, r) - proper_time(m, q, 1.0, rm);
    assert!(tau < cross && cross - tau < 1e-6);
    // at r₊ the same law, for the light that piles up on a white hole's horizon: ingoing light met by a body going out
    let r = rp + 1e-8;
    let (inn, _) = light_shift(rn.a(r), 1.0, (1.0 - rn.a(r)).sqrt());
    let since = proper_time(m, q, 1.0, r) - proper_time(m, q, 1.0, rp);
    close(
        inn * surface_gravity(&rn, rp) * since,
        1.0,
        1e-6,
        "past horizon",
    );
    // and the harmless direction: from rest far away, light from behind is halved in frequency at r₊
    let (inn, _) = light_shift(rn.a(rp), 1.0, -1.0);
    close(inn, 0.5, 1e-15, "redshift ½");
}

/// The black bounce with a < 2M: in at r = +h, through r = 0, out at r = −h, all in the ingoing chart.
#[test]
fn through_a_black_bounce() {
    let s = BlackBounce::new(1.0, 1.2);
    let h = s.horizon();
    close(h, 1.6, 1e-15, "horizon");
    let chart = Eddington(s);
    let rdot = -(1.0 - s.a(8.0)).sqrt();
    let y0 = state(
        &chart,
        [0.0, 8.0, HALF_PI, 0.0],
        [1.0 / (1.0 - rdot), rdot, 0.0, 0.0],
    );
    // τ = ∫ (r² + a²)^{1/4}/√(2M) dr from −8 to 8
    let tau = grkit_num::integrate(
        |r: f64| (r * r + 1.44).powf(0.25) / 2f64.sqrt(),
        -8.0,
        8.0,
        1e-13,
    )
    .0;
    let out = trace(&chart, y0, tau, Options::default(), |_| None, None);
    close(out.y[1], -8.0, 1e-9, "far side");
    assert!(out.norm_drift < 1e-10);
    // no singularity on the way, but not vacuum either: R_rr = −2a²/(r² + a²)² for every r, horizons included
    for r in [3.0, h, 0.7, 0.0, -h, -4.0] {
        let ric = ricci(&chart, &[0.0, r, 1.2, 0.0]);
        let c = r * r + 1.44;
        close(ric[1][1], -2.0 * 1.44 / (c * c), 1e-13, "R_kk");
    }
    // the second horizon has surface gravity −κ, so the inner horizon's blueshift
    let k = surface_gravity(&s, h);
    close(surface_gravity(&s, -h), -k, 1e-15, "κ");
}

/// Kerr off the axis: a falling body crosses r₋ in ingoing Kerr–Schild coordinates if P = E(r² + a²) − aL is positive there.
/// Then it turns just inside, at a root of the radial potential, and the chart ends for it only on the way out, when it comes
/// back to r₋. If P < 0 it runs into v → ∞ at r₋ on the way in.
#[test]
fn which_bodies_cross_the_inner_horizon_of_kerr() {
    use grkit_metric::kerr_schild::bl_to_ks;
    use grkit_metric::metric::complete_momentum;
    use grkit_metric::{Constants, KerrNewman};
    let (m, a, e) = (1.0, 0.9, 1.0);
    let (bl, ks) = (KerrNewman::kerr(m, a), KerrSchild::kerr(m, a));
    let rm = bl.horizons().1;
    for (l, crosses) in [(1.0, true), (1.2, true), (1.3, false), (2.0, false)] {
        assert_eq!(2.0 * m * rm * e - a * l > 0.0, crosses); // P at r₋
        let xb = [0.0, 8.0, 1.2, 0.0];
        let pb = complete_momentum(&bl, &xb, &[-e, 0.0, 0.0, l], 1, 1.0, -1.0);
        let ub = raise(&bl, &xb, &pb);
        let (xk, j) = bl_to_ks(&bl, &xb);
        let uk = j.map(|row| (0..4).map(|k| row[k] * ub[k]).sum());
        let mut least = f64::INFINITY;
        let look = |y: &[f64; 8]| {
            let r = ks.radius(&[y[0], y[1], y[2], y[3]]);
            least = least.min(r);
            (y[0] > 40.0 || r > least + 1e-4).then_some(1)
        };
        let opts = Options {
            h_max: 1e-2,
            ..Options::default()
        };
        let out = trace(&ks, state(&ks, xk, uk), 60.0, opts, look, None);
        assert_eq!(out.stop, Stop::Event(1));
        let c = Constants {
            e,
            l,
            carter: bl.carter(&xb, &pb),
            mu2: 1.0,
        };
        // the potential is positive from outside down to its root inside r₋
        let turn = grkit_num::bisect(|r| bl.radial_potential(r, &c), 0.3, rm, true);
        if crosses {
            assert!(turn < rm);
            close(least, turn, 1e-5, "turn inside r-");
        } else {
            assert!(least > rm - 1e-9, "L = {l}: {least}");
            assert!(out.y[0] > 40.0);
        }
    }
}
