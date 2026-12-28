//! The wave lab's part of the module: the scene of a real merger against what was published of it, a drawing, and the picture of the Earth against the numbers behind it.

use grkit_waves::detector::delay;
use grkit_waves::earth::{direction, RADIUS};
use grkit_waves::locate::Known;
use grkit_waves::noise::Dice;
use grkit_waves::{dot, length, sub, C, V3};
use grkit_web::waves::{land, Ground, Scene, View, LISA};
use std::f64::consts::PI;

/// Abbott et al., PRL 119, 141101 (2017), table I; the tilt is assumed.
fn gw170814() -> Scene {
    let to = direction((-72.97f64).to_radians(), (-44.95f64).to_radians());
    Scene::merger(
        30.5,
        25.3,
        0.06,
        540.0,
        150f64.to_radians(),
        0.0,
        to,
        0.0,
        0.18,
    )
    .unwrap()
}

#[test]
fn gw170814_is_heard_as_published() {
    let s = gw170814();
    assert_eq!(s.known, Known::Binary);
    // Livingston first, then Hanford after 8 ms and Virgo after 14 ms
    let [h, l, v] = [0, 1, 2].map(|k| s.detectors[k]);
    assert!((1e3 * delay(&s.wave.frame.n, &l, &h) - 8.0).abs() < 0.5);
    assert!((1e3 * delay(&s.wave.frame.n, &l, &v) - 14.0).abs() < 0.5);
    // detectors two to five times noisier than their final plans heard it at 9.7, 14.8 and 4.8
    for (k, worse, want) in [(0, 2.88, 9.7), (1, 1.93, 14.8), (2, 4.61, 4.8)] {
        let ear = s.hear(k, worse, None);
        assert!((ear.ratio / want - 1.0).abs() < 0.02, "{k}: {}", ear.ratio);
    }
    // the wave at its peak: 1500 km from crest to crest, and 4 fm for the ground
    let (mut last, mut t) = (vec![], -0.02);
    while t < 0.004 {
        let (a, b) = (s.wave.train.at(t)[0], s.wave.train.at(t + 1e-5)[0]);
        if a <= 0.0 && b > 0.0 {
            last.push(t - 1e-5 * a / (b - a));
        }
        t += 1e-5;
    }
    let at_peak = last
        .windows(2)
        .find(|w| w[0] <= 0.0 && w[1] > 0.0)
        .map(|w| C * (w[1] - w[0]))
        .unwrap();
    assert!((1.2e6..1.8e6).contains(&at_peak), "{at_peak}");
    let most = 0.5 * s.peak * RADIUS;
    assert!((3e-15..5e-15).contains(&most), "{most}");
}

/// How many waves lie over the Earth at once: never the ten or so that its width and the shortest wave alone would suggest while the wave is strong.
#[test]
fn three_or_four_waves_span_the_earth_at_the_peak() {
    let s = gw170814();
    let count = |t: f64| {
        let half = RADIUS / C;
        let n = 4000;
        let when = |k: i32| t - half + 2.0 * half * f64::from(k) / f64::from(n);
        let at = |k: i32| s.wave.train.at(when(k))[0];
        // a wave counts while it is a tenth as strong as the peak
        let strong = |t: f64| {
            let [a, b, ..] = s.wave.train.at(t);
            libm::hypot(a, b) > 0.1 * s.peak
        };
        (0..n)
            .filter(|&k| at(k) <= 0.0 && at(k + 1) > 0.0 && strong(when(k)))
            .count()
    };
    // when the peak leaves the Earth all that is over it is inspiral
    assert!(
        (2..=4).contains(&count(-RADIUS / C)),
        "{}",
        count(-RADIUS / C)
    );
    assert!((3..=6).contains(&count(0.0)), "{}", count(0.0));
}

#[test]
fn the_place_is_found_again() {
    let s = gw170814();
    let ears: Vec<_> = [(0, 2.88), (1, 1.93), (2, 4.61)]
        .iter()
        .map(|&(k, w)| (k, s.hear(k, w, None)))
        .collect();
    let used: Vec<_> = ears.iter().map(|(k, e)| (*k, e)).collect();
    let (rings, sky) = s.locate(&used, 64);
    let sky = sky.unwrap();
    assert_eq!(rings.len(), 3);
    for r in &rings {
        assert!((dot(&r.axis, &s.wave.frame.n) - r.cos).abs() < 1e-9);
    }
    assert!(sky.before(&s.wave.frame.n) < 0.3);
    // published: 60 square degrees with the masses and the detectors' calibration to be found as well. Two detectors leave far more.
    assert!((10.0..60.0).contains(&sky.area(0.9)), "{}", sky.area(0.9));
    let (_, two) = s.locate(&used[..2], 64);
    assert!(two.unwrap().area(0.9) > 8.0 * sky.area(0.9));
    // with noise the place moves, by about as much as is said
    let mut dice = Dice::new(5);
    let mut inside = 0;
    for _ in 0..20 {
        let seed = (4e9 * dice.even()) as u32;
        let ears: Vec<_> = [(0, 2.88), (1, 1.93), (2, 4.61)]
            .iter()
            .map(|&(k, w)| (k, s.hear(k, w, Some(Dice::new(seed ^ k as u32)))))
            .collect();
        let used: Vec<_> = ears.iter().map(|(k, e)| (*k, e)).collect();
        let sky = s.locate(&used, 64).1.unwrap();
        inside += usize::from(sky.before(&s.wave.frame.n) < 0.9);
    }
    assert!(inside >= 14, "{inside} of 20");
}

fn shake(lasts: f64) -> Scene {
    let points: Vec<[f64; 3]> = (0..=300)
        .map(|k| {
            let s = f64::from(k) / 300.0;
            [
                s,
                libm::sin(PI * s).powi(2) * libm::sin(2.0 * PI * 6.0 * s),
                0.3,
            ]
        })
        .collect();
    let to = direction(0.4, -0.7);
    Scene::drawn(&points, 0.01, lasts, 0.1, 1.4, 1e6, to, 0.0)
        .unwrap()
        .0
}
#[test]
fn one_drawing_is_for_ligo_or_for_lisa() {
    let (fast, slow) = (shake(0.15), shake(4000.0));
    // the same strength, because the top speed is the same
    assert!((fast.peak / slow.peak - 1.0).abs() < 1e-9);
    assert!(fast.hear(0, 1.0, None).ratio > 20.0 && fast.hear(LISA, 1.0, None).ratio == 0.0);
    assert!(slow.hear(0, 1.0, None).ratio < 1e-6 && slow.hear(LISA, 1.0, None).ratio > 3.0);
    let top = |s: &Scene| {
        s.spectrum(200)
            .iter()
            .fold([0.0; 2], |a, b| if b[1] > a[1] { *b } else { a })[0]
    };
    assert!((top(&fast) * 0.15 / (top(&slow) * 4000.0) - 1.0).abs() < 1e-9);
}

/// The edge of the Earth in the picture against [`Scene::stretch`], and the land against places.
#[test]
fn the_picture_is_drawn_where_the_numbers_say() {
    let map = land();
    let there = |lon: f64, lat: f64| {
        map[(((90.0 - lat) / 180.0 * 1024.0) as usize) * 2048
            + ((lon + 180.0) / 360.0 * 2048.0) as usize]
    };
    for (lon, lat) in [
        (149.1, -35.3),
        (-100.0, 45.0),
        (10.5, 43.7),
        (0.0, -85.0),
        (137.3, 36.4),
    ] {
        assert!(there(lon, lat) > 200, "land at {lon} {lat}");
    }
    for (lon, lat) in [
        (-30.0, 30.0),
        (160.0, 0.0),
        (80.0, -30.0),
        (18.0, 35.0),
        (-88.0, 60.0),
    ] {
        assert!(there(lon, lat) < 50, "sea at {lon} {lat}");
    }
    let s = gw170814();
    let larger = 0.1 / s.peak;
    let view = View {
        axes: grkit_waves::earth::axes(0.7, -1.0),
        size: 200.0,
        at: [260.0, 260.0],
        ground: Ground::Ripples,
        larger,
        tint: [0.0, 0.0],
        light: false,
        rim: 0.0,
    };
    let mut px = vec![];
    for t in [-0.01, 0.0, 0.006] {
        s.picture(t, &view, &map, 520, 520, &mut px);
        assert_eq!(px.len(), 4 * 520 * 520);
        for k in 0..90 {
            let (y, x) = libm::sincos(2.0 * PI * f64::from(k) / 90.0);
            // the farthest that anything near the rim reaches on this line, from its height all round
            let mut want: f64 = 0.0;
            for tip in -40..=40 {
                let (up, flat) = libm::sincos(0.012 * f64::from(tip));
                for turn in [-0.01, 0.0, 0.01] {
                    let (sy, sx) = libm::sincos(2.0 * PI * f64::from(k) / 90.0 + turn);
                    let u: V3 = core::array::from_fn(|i| {
                        flat * (sx * view.axes[0][i] + sy * view.axes[1][i]) + up * view.axes[2][i]
                    });
                    want = want.max(flat * s.stretch(t, &u, Ground::Ripples, larger));
                }
            }
            let mut got = 0.0;
            for r in (150..255).rev() {
                let (i, j) = (
                    (260.0 + f64::from(r) * x) as usize,
                    (260.0 - f64::from(r) * y) as usize,
                );
                if px[4 * (j * 520 + i) + 2] > 6 {
                    got = f64::from(r) / 200.0;
                    break;
                }
            }
            assert!(
                (got - want).abs() < 0.02,
                "t {t}, {k}: {got} against {want}"
            );
        }
    }
    let still = s.stretch(0.0, &[0.0, 0.0, 1.0], Ground::Still, larger);
    assert!(still == 1.0 && length(&sub(&view.axes[0], &view.axes[1])) > 1.0);
}
