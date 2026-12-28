//! The falls against what is known without the integrator: closed forms, Newton far out, and what is conserved.
use grkit_web::orbits::*;
use srkit_gr::kerr;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn throw(a: f64, r: f64, speed: f64, degrees: f64) -> Throw {
    Throw {
        a,
        r,
        speed,
        heading: degrees * PI / 180.0,
    }
}
/// Closest approaches: `[τ, t, azimuth]` where the radius stops falling, by a parabola through three rows.
fn closest(rows: &[Row]) -> Vec<[f64; 3]> {
    rows.windows(3)
        .filter(|w| w[0].r > w[1].r && w[1].r <= w[2].r)
        .map(|w| {
            // Lagrange in φ, which is even about a closest approach to the order that matters
            let (x0, x1, x2) = (w[0].far - w[1].far, 0.0, w[2].far - w[1].far);
            let (y0, y1, y2) = (w[0].r, w[1].r, w[2].r);
            let d0 = (y1 - y0) / (x1 - x0);
            let d1 = (y2 - y1) / (x2 - x1);
            let c = (d1 - d0) / (x2 - x0);
            let b = d0 + c * (x1 - x0);
            let x = -b / (2.0 * c);
            let along = |f: fn(&Row) -> f64| {
                let (f0, f1, f2) = (f(&w[0]), f(&w[1]), f(&w[2]));
                f0 * (x - x1) * (x - x2) / ((x0 - x1) * (x0 - x2))
                    + f1 * (x - x0) * (x - x2) / ((x1 - x0) * (x1 - x2))
                    + f2 * (x - x0) * (x - x1) / ((x2 - x0) * (x2 - x1))
            };
            [along(|r| r.tau), along(|r| r.t), w[1].far + x]
        })
        .collect()
}

/// The advance and the period of the steps are those of the closed form, with and against the spin.
#[test]
fn rounds_as_the_closed_form_has_them() {
    for (a, r, v, deg) in [
        (0.0, 20.0, 0.2, 90.0),
        (0.0, 12.0, 0.3, 90.0),
        (0.0, 30.0, 0.16, 70.0),
        (0.5, 12.0, 0.29, 90.0),
        (0.9, 8.0, 0.35, 90.0),
        (0.9, 20.0, 0.24, -90.0),
        (0.98, 6.0, 0.42, 80.0),
    ] {
        let s = throw(a, r, v, deg);
        let f = s.facts().unwrap();
        let (rows, end) = s.follow(6, 200.0, 20_000).unwrap();
        assert_eq!(end, End::Round, "{s:?}");
        let c = closest(&rows);
        assert!(c.len() >= 5, "{s:?}: {}", c.len());
        for w in c.windows(2) {
            let (dt, dphi) = (w[1][1] - w[0][1], (w[1][2] - w[0][2]).abs() - TAU);
            assert!(
                (dphi - f.advance).abs() < 2e-4 * (1.0 + f.advance),
                "{s:?} {dphi} {f:?}"
            );
            assert!((dt / f.period - 1.0).abs() < 1e-4, "{s:?} {dt} {f:?}");
        }
        let (low, high) = rows
            .iter()
            .fold((f64::MAX, 0.0f64), |(l, h), w| (l.min(w.r), h.max(w.r)));
        assert!(
            low >= f.near * (1.0 - 1e-8) && low < f.near * (1.0 + 2e-3),
            "{low} {f:?}"
        );
        assert!(
            high <= f.far * (1.0 + 1e-8) && high > f.far * (1.0 - 2e-3),
            "{high} {f:?}"
        );
    }
}

/// Far out it is Einstein's 6π/p.
#[test]
fn slow_and_wide() {
    let s = throw(0.0, 4000.0, 0.9 / 4000f64.sqrt(), 90.0);
    let f = s.facts().unwrap();
    let e = slow_advance(f.near, f.far);
    assert!((f.advance / e - 1.0).abs() < 5e-3, "{} {e}", f.advance);
}

/// The speed of a circular orbit gives one, and it is Bardeen's; the innermost stable one is SRKit's.
#[test]
fn circles() {
    // SRKit counts in kilograms and metres: the mass whose GM/c² is a metre
    let unit = 2.0 / kerr::outer_horizon_radius(1.0, 0.0);
    for a in [0.0, 0.3, 0.9] {
        let p = places(a);
        for (with, isco, o) in [
            (true, p[4], kerr::Orbit::Prograde),
            (false, p[5], kerr::Orbit::Retrograde),
        ] {
            assert!(
                (isco / kerr::isco_radius(unit, a, o) - 1.0).abs() < 1e-12,
                "{a} {with} {isco} {}",
                kerr::isco_radius(unit, a, o)
            );
            let r = 1.3 * isco;
            let v = circular_speed(a, r, with);
            let s = throw(a, r, v, if with { 90.0 } else { -90.0 });
            let e = s.facts().unwrap().energy;
            let known = kerr::circular_orbit_specific_energy(unit, a, o, r);
            assert!((e / known - 1.0).abs() < 1e-12, "{e} {known}");
            let (rows, end) = s.follow(3, 100.0, 1500).unwrap();
            assert_ne!(end, End::Swallowed);
            assert!(rows.iter().all(|w| (w.r / r - 1.0).abs() < 1e-6));
        }
    }
    // half the speed of light at 6 M
    assert!((circular_speed(0.0, 6.0, true) - 0.5).abs() < 1e-14);
    assert!(circular_speed(0.0, 3.0, true).is_nan());
}

/// The same tap inwards: outside 6 M an orbit takes it, inside it does not.
#[test]
fn the_last_stable_orbit() {
    let end = |r: f64| {
        let v = circular_speed(0.0, r, true) * 0.995;
        throw(0.0, r, v, 90.0).follow(5, 100.0, 5000).unwrap().1
    };
    assert_eq!(end(7.0), End::Round);
    assert_eq!(end(5.8), End::Swallowed);
}

/// Dropped from rest: the closed form is a cycloid, `r = R(1 + cos η)/2`, `τ = √(R³/8)(η + sin η)`.
#[test]
fn dropped() {
    let big = 10.0f64;
    let (rows, end) = throw(0.0, big, 0.0, 0.0).follow(1, 100.0, 5000).unwrap();
    assert_eq!(end, End::Swallowed);
    for w in &rows {
        let eta = (2.0 * w.r / big - 1.0).clamp(-1.0, 1.0).acos();
        let tau = (big.powi(3) / 8.0).sqrt() * (eta + eta.sin());
        assert!((w.tau - tau).abs() < 1e-6, "{w:?} {tau}");
    }
    // through the horizon by its own clock, never by one far away
    assert!(rows.last().unwrap().r < 0.1);
    let late = rows.iter().rfind(|w| w.r > 2.0).unwrap();
    assert!(late.t.is_finite() && late.t > late.tau + 1.0);
    assert!(rows.iter().filter(|w| w.r < 2.0).all(|w| w.t.is_infinite()));
    // t − t_K of the closed form of Droste for this fall, at one place: mpmath's quadrature of dt/dr
    // dt/dr = −√(1 − 2/R)/((1 − 2/r)√(2/r − 2/R))
    let w = rows
        .iter()
        .min_by(|a, b| (a.r - 5.0).abs().total_cmp(&(b.r - 5.0).abs()))
        .unwrap();
    let n = 200_000;
    // r = R − x², which takes the root out
    let x1 = (big - w.r).sqrt();
    let t: f64 = (0..n)
        .map(|i| {
            let x = x1 * (i as f64 + 0.5) / n as f64;
            let r = big - x * x;
            // 2/r − 2/R = 2x²/(rR)
            (0.8f64).sqrt() / (1.0 - 2.0 / r) * 2.0 * (r * big / 2.0).sqrt() * x1 / n as f64
        })
        .sum();
    assert!((t - w.t).abs() < 1e-6, "{t} {w:?}");
}

/// A spinning hole drags what falls in round with it, whichever way it was thrown.
#[test]
fn dragged() {
    let (rows, end) = throw(0.95, 8.0, 0.3, -90.0).follow(1, 100.0, 9000).unwrap();
    assert_eq!(end, End::Swallowed);
    let least = rows.iter().map(|w| w.far).fold(0.0, f64::min);
    assert!(least < -0.2, "it starts against the spin");
    let late = rows
        .iter()
        .rfind(|w| w.r > places(0.95)[0] * 1.000_01)
        .unwrap();
    assert!(late.far > least + 1.0, "and ends with it: {least} {late:?}");
    // it is seen to go round with the horizon in the end
    let w: Vec<&Row> = rows.iter().filter(|w| w.t.is_finite()).collect();
    let (p, q) = (w[w.len() - 3], w[w.len() - 1]);
    let rate = (q.far - p.far) / (q.t - p.t);
    let hole = 0.95 / (2.0 * places(0.95)[0]);
    assert!((rate / hole - 1.0).abs() < 1e-3, "{rate} {hole}");
}

/// Newton's cone starts where the throw does, as fast; the barrier is the energy at a turning point.
#[test]
fn newton_and_the_barrier() {
    let s = throw(0.0, 20.0, 0.2, 60.0);
    let [p, e, turn] = s.newton();
    assert!((p / (1.0 + e * turn.cos()) - 20.0).abs() < 1e-12);
    // it leaves the way it is thrown: outwards, whichever way round
    for degrees in [60.0, -60.0f64] {
        let [p, e, turn] = throw(0.0, 20.0, 0.2, degrees).newton();
        let step = 1e-5 * degrees.signum();
        let r = p / (1.0 + e * (step - turn).cos());
        let known = 20.0 * (1.0 + step / degrees.to_radians().tan());
        assert!((r - known).abs() < 1e-7, "{r} {known}");
    }
    // e² − 1 = 2(v²/2 − 1/r)p
    assert!((e * e - 1.0 - 2.0 * (0.02 - 0.05) * p).abs() < 1e-12);
    for a in [0.0, 0.7] {
        let s = throw(a, 12.0, 0.31, 100.0);
        let f = s.facts().unwrap();
        for r in [f.near, f.far] {
            assert!(
                (barrier(a, f.momentum, r) - f.energy).abs() < 1e-12,
                "{f:?} {}",
                barrier(a, f.momentum, r)
            );
        }
    }
    // with no spin (1 − 2/r)(1 + L²/r²) = E²
    let want = ((1.0f64 - 2.0 / 7.0) * (1.0 + 16.0 / 49.0)).sqrt();
    assert!((barrier(0.0, 4.0, 7.0) - want).abs() < 1e-14);
}

/// The points of Newton's orbit are on its cone, reach its ends, and make a line for a throw straight out.
#[test]
fn newton_drawn() {
    for (speed, degrees) in [
        (0.2, 90.0),
        (0.25, 40.0),
        (0.25, -130.0),
        (0.1f64.sqrt(), 75.0),
        (0.6, 110.0),
    ] {
        let s = throw(0.0, 20.0, speed, degrees);
        let [p, e, turn] = s.newton();
        let line = s.newton_path(60.0, 101);
        for [x, y] in &line {
            let r = x.hypot(*y);
            assert!(r <= 60.0 * (1.0 + 1e-12));
            let known = r + e * (x * turn.cos() + y * turn.sin());
            assert!(
                (known - p).abs() < 1e-11 * (1.0 + r),
                "{speed} {degrees}: {known} {p}"
            );
        }
        let r = line.iter().map(|[x, y]| x.hypot(*y));
        let far = if e < 1.0 {
            (p / (1.0 - e)).min(60.0)
        } else {
            60.0
        };
        assert!((r.fold(0.0, f64::max) - far).abs() < 1e-9 * far);
    }
    for degrees in [0.0, 180.0] {
        let line = throw(0.0, 20.0, 0.2, degrees).newton_path(60.0, 101);
        let far = 1.0 / (0.05 - 0.02);
        assert!(line
            .iter()
            .all(|[x, y]| y.abs() < 1e-6 && (-1e-9..=far + 1e-9).contains(x)));
        assert!((line[0][0] - far).abs() < 1e-9 && line[50][0].abs() < 1e-9);
    }
}

#[test]
fn nonsense_is_refused() {
    for s in [
        throw(1.0, 10.0, 0.1, 0.0),
        throw(0.0, 2.0, 0.1, 0.0),
        throw(0.0, 10.0, 1.0, 0.0),
        throw(0.0, f64::NAN, 0.1, 0.0),
    ] {
        assert!(s.momentum().is_none() && s.follow(1, 50.0, 10).is_none());
    }
    assert!(throw(0.0, 10.0, 0.9, 0.0).facts().unwrap().near.is_nan());
    assert_eq!(FRAC_PI_2, throw(0.0, 1.0, 0.0, 90.0).heading);
}
