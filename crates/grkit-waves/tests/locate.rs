//! Where a wave came from: circles, crossings, equal pieces, and whether the areas mean what they say.

use grkit_waves::detector::{delay, Detector, SITES};
use grkit_waves::earth::direction;
use grkit_waves::locate::{area, crossings, piece, search, Known, Record, Ring};
use grkit_waves::noise::{Curve, Dice, Heard};
use grkit_waves::wave::{Frame, Train, Wave};
use grkit_waves::{dot, length, sub, V3};
use std::f64::consts::PI;

fn network() -> Vec<Detector> {
    SITES[..3].iter().map(|s| s.detector()).collect()
}
fn anywhere(d: &mut Dice) -> V3 {
    direction(2.0 * PI * d.even(), libm::asin(2.0 * d.even() - 1.0))
}

const N: usize = 512;
const STEP: f64 = 1.0 / 2048.0;
/// A chirp and its other quadrature, about as long and as high as the end of a heavy merger, or two shapes that have nothing to do with each other.
fn shapes(known: Known) -> [Vec<f64>; 2] {
    let at = |k: usize| (k as f64 - 1400.0) / 8192.0;
    let size = |t: f64| {
        if t < 0.0 {
            libm::exp(-t * t / (2.0 * 0.03 * 0.03))
        } else {
            libm::exp(-t / 0.004)
        }
    };
    let phase = |t: f64| 2.0 * PI * (170.0 * t + 900.0 * t * t);
    let make = |f: &dyn Fn(f64) -> f64| (0..2048).map(|k| f(at(k))).collect();
    match known {
        Known::Binary => [
            make(&|t| size(t) * libm::cos(phase(t))),
            make(&|t| size(t) * libm::sin(phase(t))),
        ],
        Known::Shape => [
            make(&|t| size(t) * libm::cos(phase(t))),
            make(&|t| 0.7 * libm::exp(-t * t / 2e-4) * libm::sin(2.0 * PI * 60.0 * t)),
        ],
    }
}
fn train(p: &[f64], q: &[f64], [a, b, c, d]: [f64; 4]) -> Train {
    let h = p
        .iter()
        .zip(q)
        .map(|(p, q)| [a * p + b * q, c * p + d * q])
        .collect();
    Train::new(-1400.0 / 8192.0, 1.0 / 8192.0, h).unwrap()
}
const CURVES: [Curve; 3] = [Curve::Ligo, Curve::Ligo, Curve::Virgo];
fn heard(d: &[Detector], w: &Wave) -> Vec<Heard> {
    d.iter()
        .zip(CURVES)
        .map(|(d, c)| {
            let h: Vec<f64> = (0..N)
                .map(|i| d.reads(w, -0.19 + STEP * i as f64))
                .collect();
            Heard::new(&h, STEP, c, 1.0)
        })
        .collect()
}

/// How many of `count` sources lie inside the areas that are said to hold 50, 90 and 99% of the probability. Sources spread evenly in space, turned at random, with noise.
fn inside(known: Known, used: usize, count: usize) -> ([usize; 3], f64) {
    let d = network();
    let mut dice = Dice::new(17 + used as u32);
    let [p, q] = shapes(known);
    let alone = |h: &[f64], c| {
        let t = train(h, h, [1.0, 0.0, 0.0, 0.0]);
        let h: Vec<f64> = (0..N).map(|i| t.at(-0.19 + STEP * i as f64)[0]).collect();
        Heard::new(&h, STEP, c, 1.0)
    };
    let templates = CURVES.map(|c| [alone(&p, c), alone(&q, c)]);
    let (mut found, mut inside, mut size) = (0, [0; 3], 0.0);
    while found < count {
        let far = libm::cbrt(dice.even());
        let tilt = 2.0 * dice.even() - 1.0;
        let by = 1.2e-22 / far;
        let (s, c) = libm::sincos(2.0 * PI * dice.even());
        let (a, b) = (0.5 * (1.0 + tilt * tilt), tilt);
        let mix = match known {
            Known::Binary => [a * c, -a * s, b * s, b * c],
            Known::Shape => [1.0, 0.0, 0.0, 1.0],
        };
        let w = Wave {
            frame: Frame::new(anywhere(&mut dice), PI * dice.even()),
            train: train(&p, &q, mix.map(|v| v * by)),
        };
        let clean = heard(&d[..used], &w);
        let loud = libm::sqrt(clean.iter().map(|h| h.ratio().powi(2)).sum::<f64>());
        if loud < 12.0 {
            continue;
        }
        found += 1;
        let phase = known == Known::Shape;
        let noisy: Vec<Heard> = clean.iter().map(|h| h.with_noise(&mut dice)).collect();
        let records: Vec<Record> = (0..used)
            .map(|k| Record {
                at: &d[k],
                heard: &noisy[k],
                shapes: [&templates[k][0], &templates[k][1]],
                zero: 0.0,
                when: noisy[k].later_than(&clean[k], 0.005, phase) - w.early(&d[k].at),
                sigma: clean[k].timing(phase),
                ratio: clean[k].ratio(),
            })
            .collect();
        let Some(sky) = search(&records, known, 128) else {
            continue;
        };
        let before = sky.before(&w.frame.n);
        for (k, p) in [0.5, 0.9, 0.99].iter().enumerate() {
            inside[k] += usize::from(before < *p);
        }
        size += sky.area(0.9) / count as f64;
    }
    println!("{known:?}, {used} detectors: inside the 50, 90, 99% areas {inside:?} of {found}; mean 90% area {size:.0} square degrees");
    (inside, size)
}
/// 90% of all sources have to lie inside the area that is said to hold 90%. Of 100, chance alone leaves out 3 more or fewer than 10; the bounds here are three times that, because the sum is an approximation.
/// Over 200 for each of the four cases it was 87 to 89%, and 44 to 51% for the area that should hold half.
fn holds(known: Known, used: usize, largest: f64) {
    let ([half, most, _], size) = inside(known, used, 100);
    assert!((30..=65).contains(&half) && most >= 78, "{half} {most}");
    assert!(size < largest, "{size}");
}
#[test]
fn areas_of_two_detectors_hold_a_binary() {
    holds(Known::Binary, 2, 1200.0);
}
#[test]
fn areas_of_three_detectors_hold_a_binary() {
    holds(Known::Binary, 3, 90.0);
}
#[test]
fn areas_of_two_detectors_hold_a_known_shape() {
    holds(Known::Shape, 2, 600.0);
}
#[test]
fn areas_of_three_detectors_hold_a_known_shape() {
    holds(Known::Shape, 3, 70.0);
}

#[test]
fn circles_and_their_crossings() {
    let d = network();
    let mut dice = Dice::new(9);
    for _ in 0..200 {
        let n = anywhere(&mut dice);
        let gaps = [delay(&n, &d[0], &d[1]), delay(&n, &d[0], &d[2])];
        let ring = Ring::new(&d[0], &d[1], gaps[0], 1e-4);
        assert!((dot(&ring.axis, &n) - ring.cos).abs() < 1e-12);
        for p in ring.points(ring.cos, 12) {
            assert!((delay(&p, &d[0], &d[1]) - gaps[0]).abs() < 1e-15);
        }
        let [low, high] = ring.band(1.0);
        assert!(low <= ring.cos && ring.cos <= high && high - low <= 2.0 * ring.sigma + 1e-15);
        let two = crossings([&d[0], &d[1], &d[2]], gaps).expect("it came from somewhere");
        let near = two.iter().map(|v| length(&sub(v, &n))).fold(9.0, f64::min);
        assert!(near < 1e-6, "{near}");
        for v in two {
            assert!(
                (delay(&v, &d[0], &d[2]) - gaps[1]).abs() < 1e-14
                    && (length(&v) - 1.0).abs() < 1e-12
            );
        }
    }
    // a gap longer than light takes
    assert!(crossings([&d[0], &d[1], &d[2]], [0.011, 0.0]).is_none());
}

/// Against the reference implementation (healpy 1.18, `pix2vec(side, p, nest=True)`).
#[test]
fn pieces_are_those_of_healpix() {
    let known: [(u32, u32, V3); 10] = [
        (
            1,
            0,
            [0.5270462766947299, 0.5270462766947298, 0.6666666666666666],
        ),
        (1, 5, [6.123233995736766e-17, 1.0, 0.0]),
        (
            1,
            11,
            [0.5270462766947298, -0.52704627669473, -0.6666666666666666],
        ),
        (4, 7, [0.15088145873935632, 0.5630972699353851, 0.8125]),
        (
            4,
            100,
            [
                -0.9109575040515916,
                -0.37733095292371227,
                -0.16666666666666666,
            ],
        ),
        (
            4,
            191,
            [
                0.6972166887783962,
                -0.6972166887783965,
                -0.16666666666666666,
            ],
        ),
        (64, 12345, [0.69289870405881, -0.7101171635115021, 0.125]),
        (
            64,
            49151,
            [
                0.7070684171477167,
                -0.7070684171477171,
                -0.010416666666666666,
            ],
        ),
        (
            64,
            30000,
            [
                0.5540913255249393,
                -0.8292562708235844,
                -0.07291666666666666,
            ],
        ),
        (
            512,
            3000000,
            [0.7586784126271465, -0.29265455786129596, -0.58203125],
        ),
    ];
    for (side, p, v) in known {
        assert!(length(&sub(&piece(side, p), &v)) < 1e-12, "{side} {p}");
    }
    // the four parts of a piece lie round it, and all of them even out
    for p in 0..12 * 64 {
        let mean = (0..4)
            .map(|k| piece(16, 4 * p + k))
            .fold([0.0; 3], |a, b| core::array::from_fn(|i| a[i] + b[i] / 4.0));
        assert!(length(&sub(&mean, &piece(8, p))) < 0.02);
    }
    assert!((12.0 * 16.0 * area(4) - 41_252.96).abs() < 0.01);
}

/// Two detectors that heard next to nothing do not tell where it came from, and matches too faint to mean anything do not outweigh good ones.
#[test]
fn faint_signals_are_not_placed() {
    let d = network();
    let [p, q] = shapes(Known::Binary);
    let alone = |h: &[f64], c| {
        let t = train(h, h, [1.0, 0.0, 0.0, 0.0]);
        let h: Vec<f64> = (0..N).map(|i| t.at(-0.19 + STEP * i as f64)[0]).collect();
        Heard::new(&h, STEP, c, 1.0)
    };
    let templates = CURVES.map(|c| [alone(&p, c), alone(&q, c)]);
    let place = |loud: f64| {
        let w = |by: f64| Wave {
            frame: Frame::new(grkit_waves::earth::direction(-1.27, -0.78), 0.4),
            train: train(&p, &q, [by, 0.0, 0.0, by]),
        };
        let whole = |h: &[Heard]| libm::sqrt(h.iter().map(|h| h.ratio().powi(2)).sum::<f64>());
        let w = w(1e-22 * loud / whole(&heard(&d, &w(1e-22))));
        let clean = heard(&d, &w);
        assert!((whole(&clean) / loud - 1.0).abs() < 1e-9);
        let records: Vec<Record> = (0..3)
            .map(|k| Record {
                at: &d[k],
                heard: &clean[k],
                shapes: [&templates[k][0], &templates[k][1]],
                zero: 0.0,
                when: -w.early(&d[k].at),
                sigma: clean[k].timing(false),
                ratio: clean[k].ratio(),
            })
            .collect();
        search(&records, Known::Binary, 64).map(|sky| (sky.before(&w.frame.n), sky.area(0.9)))
    };
    assert_eq!(place(3.0), None);
    assert_eq!(place(5.5), None);
    let (faint, loud) = (place(7.0).unwrap(), place(20.0).unwrap());
    assert!(faint.0 < 0.9 && loud.0 < 0.9, "{faint:?} {loud:?}");
    assert!(faint.1 > 3.0 * loud.1, "{faint:?} {loud:?}");
}
