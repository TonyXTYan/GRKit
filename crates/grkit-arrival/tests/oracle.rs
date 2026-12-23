//! The certified enclosures against independent 40-digit values (mpmath, `oracle/oracle_check.py`, m = 1),
//! and the arrival decision against SRKit's own exact flat-space check.

#![allow(clippy::excessive_precision)] // references kept at the digits the oracle printed

use grkit_arrival::{arrival, decide, image, Arrival, Interval, Verdict};
use grkit_schwarzschild::Schwarzschild;
use srkit_core::causal::Resolution;
use srkit_core::time::{Time1024, Time384, Timestamp};

/// Whether `x` (a 30-digit reference, rounded once to f64) is inside the enclosure, allowing the half-ULP the
/// rounding of the reference may have moved it.
fn holds(i: Interval, x: f64) -> bool {
    let slack = x.abs() * f64::EPSILON;
    i.lo() <= x + slack && x - slack <= i.hi()
}

/// GR-06 images (r_e, r_o, dphi, order) with the oracle's b and with c·t computed by the same script's
/// quadrature (`from_periapsis(b, r, "t")`, `between(b, r1, r2, "t")`) at 40 digits.
/// The last row is not in the CSV: a fourth-order image near the photon sphere, from the same functions.
const IMAGES: [(f64, f64, f64, u32, f64, f64); 6] = [
    (
        30.0,
        30.0,
        3.0,
        0,
        10.338309256909328047068914007,
        68.3060875289232602939997062429,
    ),
    (
        30.0,
        30.0,
        3.0,
        1,
        8.74621707458399021851122884809,
        70.9959289981721768855355571278,
    ),
    (
        10.0,
        1000.0,
        0.5,
        0,
        4.86901669030014608277084997135,
        1000.89244498869167623751900582,
    ),
    (
        1000.0,
        10.0,
        0.5,
        1,
        5.34637734815645786320020939125,
        1041.84156612554419986668235487,
    ),
    (
        8.0,
        100.0,
        1.0,
        2,
        5.22266718970397048457852515087,
        143.024653840070897787850913417,
    ),
    (
        4.0,
        4.0,
        1.0,
        3,
        5.196174496274513317524023,
        61.10148532199205186644573,
    ),
];

#[test]
fn enclosures_hold_the_oracle() {
    for (re, ro, dphi, order, b, t) in IMAGES {
        for rel in [1e-6, 1e-10, 1e-14] {
            let ray = image(1.0, re, ro, dphi, order, rel).expect("ray");
            assert!(
                holds(ray.b, b),
                "{re} {ro} {order} rel {rel}: b {:?} v {b}",
                ray.b
            );
            assert!(
                holds(ray.time, t),
                "{re} {ro} {order} rel {rel}: t {:?} v {t}",
                ray.time
            );
            let turns = 2.0 * ((order as f64 + 1.0) / 2.0).floor() * core::f64::consts::PI;
            let target = if order % 2 == 0 {
                turns + dphi
            } else {
                turns - dphi
            };
            assert!(
                holds(ray.sweep, target) || ray.sweep.contains(target),
                "{re} {ro} {order}"
            );
        }
        let ray = image(1.0, re, ro, dphi, order, 1e-14).unwrap();
        let w = ray.time.width() / t;
        assert!(w < 1e-12, "{re} {ro} {order}: relative width {w:e}");
    }
}

#[test]
fn widths_shrink_as_asked() {
    let (re, ro, dphi, order, _, _) = IMAGES[0];
    let mut last = f64::INFINITY;
    for rel in [1e-4, 1e-7, 1e-10, 1e-13] {
        let w = image(1.0, re, ro, dphi, order, rel).unwrap().time.width();
        assert!(w < last, "{rel}: {w:e}");
        last = w;
    }
}

#[test]
fn agrees_with_the_f64_closed_forms() {
    // The closed forms (Carlson R_F, GK15) in grkit-schwarzschild are accurate near 1e-14 relative, but lose
    // digits near the photon sphere: at (4, 4, 1, order 3) the f64 time is 2e-12 low against the 40-digit
    // value, which the enclosure holds (IMAGES).
    let s = Schwarzschild::new(1.0);
    for (re, ro, dphi, order) in [
        (30.0, 30.0, 3.0, 0),
        (6.0, 50.0, 2.0, 0),
        (20.0, 4.0e4, 0.1, 1),
        (4.0, 4.0, 1.0, 3),
    ] {
        let f = s.image(re, ro, dphi, order);
        let c = image(1.0, re, ro, dphi, order, 1e-13).unwrap();
        for (name, v, i) in [("time", f.time, c.time), ("b", f.b, c.b)] {
            let gap = if i.contains(v) {
                0.0
            } else {
                (v - i.mid()).abs() / v
            };
            let tol = if re < 5.0 { 1e-11 } else { 1e-12 };
            assert!(gap < tol, "{re} {ro} {dphi} {order} {name}: {v} vs {i:?}");
        }
    }
}

#[test]
fn decisions_either_side_of_the_arrival_tick() {
    // Nanosecond ticks; m = 1 metre, so c·t is in metres. The arrival tick is ⌈T f / c⌉.
    let res = Resolution::NANOSECOND_MILLIMETRE;
    let f = res.ticks_per_second() as f64;
    let emitted = Time384::from_ticks(1_000_000);
    for (re, ro, dphi, order, _, t) in IMAGES {
        let ticks = (t * f / 299_792_458.0).ceil() as u64;
        let frac = t * f / 299_792_458.0;
        // keep clear of rows whose arrival falls within 1e-9 of a tick boundary (none here)
        assert!((frac - frac.floor()).min(frac.ceil() - frac) > 1e-6);
        let at = |n: u64| {
            decide(
                1.0,
                1.0,
                re,
                ro,
                dphi,
                order,
                emitted,
                Time384::from_ticks(1_000_000 + n),
                res,
            )
        };
        assert_eq!(at(ticks - 1), Verdict::NotYet, "{re} {ro} {order}");
        assert_eq!(at(ticks), Verdict::Arrived, "{re} {ro} {order}");
        assert_eq!(at(0), Verdict::NotYet);
    }
}

#[test]
fn blocked_by_a_large_body() {
    // order 1 of (30, 30, 3) turns at r_p ≈ 7.49: a body of radius 8 hides it, one of radius 7 does not.
    let res = Resolution::NANOSECOND_MILLIMETRE;
    let e = Time384::ZERO;
    let late = Time384::from_ticks(10_000);
    assert_eq!(
        decide(1.0, 8.0, 30.0, 30.0, 3.0, 1, e, late, res),
        Verdict::Blocked
    );
    assert_eq!(
        decide(1.0, 7.0, 30.0, 30.0, 3.0, 1, e, late, res),
        Verdict::Arrived
    );
    assert_eq!(
        decide(1.0, 1.0, 2.5, 30.0, 3.0, 1, e, late, res),
        Verdict::OutOfRange
    );
}

#[test]
fn flat_space_matches_srkit_exactly() {
    // m = 0: points (25e6, 0) and (7e6, 24e6) on a circle of 25,000 km are 30,000 km apart, an integer
    // distance, so SRKit's own integer check decides it: 100.069... ms, arriving on tick 101.
    let dphi = libm_atan2(24.0, 7.0);
    let ray = image(0.0, 25.0e6, 25.0e6, dphi, 0, 1e-13).unwrap();
    // dphi is a rounded angle, so the chord is 30e6 m only to about 1e-16 relative
    assert!((ray.time.mid() - 30.0e6).abs() < 1e-6, "{:?}", ray.time);
    let res = Resolution::MILLISECOND_METRE;
    let e = Time384::from_ticks(5);
    for n in [99_u64, 100, 101, 102] {
        let now = Time384::from_ticks(5 + n);
        let ours = arrival(ray.time, e, now, res) == Arrival::Arrived;
        let srkit = now
            .stationary_signal_arrived(e, bnum::BUint::from_digit(30_000_000))
            .unwrap();
        assert_eq!(ours, srkit, "tick {n}");
    }
}

#[test]
fn wide_clocks_and_overflow() {
    let res = Resolution::NANOSECOND_MILLIMETRE;
    let ray = image(1.0, 30.0, 30.0, 3.0, 0, 1e-12).unwrap();
    let huge = Time1024::MAX;
    assert_eq!(
        arrival(ray.time, Time1024::ZERO, huge, res),
        Arrival::Arrived
    );
    assert_eq!(
        arrival(ray.time, huge, Time1024::ZERO, res),
        Arrival::NotYet
    );
    let wide: Timestamp<16> = Time1024::from_ticks(7);
    assert_eq!(arrival(ray.time, wide, wide, res), Arrival::NotYet);
    assert_eq!(
        arrival(Interval::ENTIRE, wide, wide, res),
        Arrival::Undecided
    );
}

fn libm_atan2(y: f64, x: f64) -> f64 {
    y.atan2(x)
}

/// Rays whose `3m` is not a float: `(m, r_e, r_o, dphi, order)` and the periapsis as `hi + lo`, good to 25 digits
/// (mpmath: Gauss-Legendre quadrature of the sweep with `3m` exact, and a root on the periapsis).
const PERIAPSES: [(f64, f64, f64, f64, u32, f64, f64); 6] = [
    (
        3.1554720482000507,
        19.794846446911336,
        46.61611402377695,
        0.16891243114380486,
        6,
        9.46760572806689,
        -6.426924802085225e-16,
    ),
    (
        2.92617098000317,
        40.43655687917091,
        62.94574707445034,
        0.25953907637597456,
        6,
        8.779974632944157,
        4.9285687880001285e-16,
    ),
    (
        3.9973603684453733,
        16.754287478194925,
        103.85739428832566,
        0.8085807209462392,
        6,
        11.992912301927833,
        4.513372324797033e-16,
    ),
    (
        2.092378204430965,
        20.569557394757204,
        38.82254748177396,
        2.609143077209603,
        6,
        6.277425627951342,
        -2.2982653395323075e-16,
    ),
    (
        3.6685195093228176,
        85.93250844023521,
        37.994096358238046,
        2.95775465149808,
        4,
        11.015947051823563,
        -3.847295526932692e-16,
    ),
    (
        5.170043481969805,
        52.02757497030896,
        167.79715654473546,
        1.38897448059096,
        6,
        15.511547576136246,
        4.571650686487781e-16,
    ),
];

/// `3m` is enclosed, not rounded: with it rounded, each of these enclosures missed the periapsis by a fraction of
/// a ULP.
#[test]
fn the_periapsis_is_enclosed_where_3m_is_not_a_float() {
    for (m, r_e, r_o, dphi, order, hi, lo) in PERIAPSES {
        let rp = image(m, r_e, r_o, dphi, order, 1e-14)
            .unwrap()
            .periapsis
            .unwrap();
        // the ends are within a few ULP of `hi`, so these differences are exact
        assert!(
            rp.lo() - hi <= lo && lo <= rp.hi() - hi,
            "m {m}: {rp:?} misses {hi} + {lo:e}"
        );
        assert!(rp.width() < 1e-13 * hi, "m {m}: {rp:?}");
    }
}
