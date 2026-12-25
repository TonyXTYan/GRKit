//! Free masses and the ground in a passing wave, and the hypothetical source, against second calculations.

use grkit_waves::drawn::{Path, Twins};
use grkit_waves::earth::{direction, lag, RADIUS};
use grkit_waves::noise::Dice;
use grkit_waves::wave::{share, Frame, Train, Wave};
use grkit_waves::{cross, dot, length, sub, unit, C, V3};
use srkit_core::units::{GM_SUN, PARSEC};
use std::f64::consts::PI;

fn wave(f: f64, n: V3) -> Wave {
    let step = 1.0 / f / 200.0;
    let h = (0..6000)
        .map(|k| {
            let (s, c) = libm::sincos(2.0 * PI * f * step * (k as f64 - 3000.0));
            [1e-3 * c, 0.4e-3 * s]
        })
        .collect();
    Wave {
        frame: Frame::new(n, 0.7),
        train: Train::new(-3000.0 * step, step, h).unwrap(),
    }
}
fn point(d: &mut Dice) -> V3 {
    direction(2.0 * PI * d.even(), libm::asin(2.0 * d.even() - 1.0))
}

#[test]
fn the_frame_is_right_handed_along_the_way_of_the_wave() {
    let mut d = Dice::new(2);
    for _ in 0..50 {
        let f = Frame::new(point(&mut d), 6.0 * d.even());
        let way = cross(&f.x, &f.y);
        assert!((dot(&way, &f.n) + 1.0).abs() < 1e-14);
        assert!(dot(&f.x, &f.n).abs() < 1e-14 && (length(&f.x) - 1.0).abs() < 1e-14);
    }
}

/// The distance is the length of the straight line in the metric itself, `∫√((δᵢⱼ + hᵢⱼ)uⁱuʲ) ds`, added up in small steps with the metric written out.
#[test]
fn distances_are_lengths_in_the_metric() {
    let mut d = Dice::new(4);
    for f in [5.0, 60.0, 197.0, 700.0] {
        let w = wave(f, point(&mut d));
        for _ in 0..6 {
            let (a, b) = (
                point(&mut d).map(|v| 3e6 * v),
                point(&mut d).map(|v| RADIUS * v),
            );
            let t = 0.01 / f;
            let v = sub(&b, &a);
            let (l, u) = (length(&v), unit(&v));
            let n = 4000;
            let mut sum = 0.0;
            for k in 0..n {
                let s = l * (f64::from(k) + 0.5) / f64::from(n);
                let x: V3 = core::array::from_fn(|i| a[i] + s * u[i]);
                let [p, c] = w.train.at(t + dot(&w.frame.n, &x) / C);
                let mut g = 0.0;
                for i in 0..3 {
                    for j in 0..3 {
                        let (x, y) = (&w.frame.x, &w.frame.y);
                        let h = p * (x[i] * x[j] - y[i] * y[j]) + c * (x[i] * y[j] + y[i] * x[j]);
                        g += (f64::from(u8::from(i == j)) + h) * u[i] * u[j];
                    }
                }
                sum += (libm::sqrt(g) - 1.0) * l / f64::from(n);
            }
            // the difference is of second order in h = 10⁻³
            let got = w.between(t, &a, &b);
            assert!((got - sum).abs() < 1e-3 * 1e-3 * l, "{got} {sum}");
            let near = w.moves(t, &a, &u.map(|v| 100.0 * v));
            let close: V3 = core::array::from_fn(|i| a[i] + 100.0 * u[i]);
            assert!(
                (dot(&near, &u) - w.between(t, &a, &close)).abs()
                    < 1e-3 * 1e-3 * 100.0 * (1.0 + 2.0 * PI * f * 100.0 / C * 1e3)
            );
        }
    }
}

#[test]
fn long_waves_make_an_ellipsoid_and_short_ones_do_not() {
    let mut d = Dice::new(6);
    let n = point(&mut d);
    // a wave of a thousand Earths: the usual picture
    let long = wave(C / (1000.0 * 2.0 * RADIUS), n);
    let most = 0.5 * RADIUS * 1e-3;
    for _ in 0..40 {
        let x = point(&mut d).map(|v| RADIUS * v);
        for t in [0.0, 5.0, 11.0] {
            assert!((long.from_middle(t, &x) - long.from_middle_long(t, &x)).abs() < 2e-3 * most);
        }
    }
    // 1500 km: across the wave it is still true, along it nearly nothing is left
    let f = C / 1.5e6;
    let short = wave(f, n);
    let side: V3 = short.frame.x.map(|v| RADIUS * v);
    assert!((short.from_middle(0.0, &side) / most - 1.0).abs() < 1e-4);
    for cos in [0.2, 0.5, 0.9] {
        let s = libm::sqrt(1.0 - cos * cos);
        let x: V3 = core::array::from_fn(|i| RADIUS * (cos * n[i] + s * short.frame.x[i]));
        let top = (0..400)
            .map(|k| short.from_middle(f64::from(k) / 400.0 / f, &x).abs())
            .fold(0.0, f64::max);
        let want = most * s * s * share(f, RADIUS, cos);
        assert!((top / want - 1.0).abs() < 2e-3, "{cos}: {top} {want}");
    }
    assert!(share(f, RADIUS, 0.5) < 0.16 && share(f, RADIUS, 0.0) == 1.0);
}

/// The ground in one dimension, by finite differences: shear waves in a half space under a free surface, driven by `h` through the boundary alone. Its lag is `v/2πf`, and it goes no deeper than the shear wave does.
#[test]
fn rock_moves_as_free_masses_do_but_for_a_thin_skin() {
    let (v, f) = (3200.0, 100.0);
    let (dz, n) = (0.1, 4000);
    let dt = 0.5 * dz / v;
    let (mut old, mut now) = (vec![0.0; n], vec![0.0; n]);
    let mut top: f64 = 0.0;
    let mut deep: f64 = 0.0;
    let steps = (0.1 / dt) as usize; // ten cycles: 320 m, not yet at the far end
    for k in 0..steps {
        let t = dt * k as f64;
        // stress-free surface: ∂u/∂z + h = 0, with h faded in
        let h = libm::sin(2.0 * PI * f * t) * (1.0 - libm::exp(-(t * f / 1.5).powi(2)));
        let r2 = 0.25;
        let mut next = vec![0.0; n];
        next[0] = 2.0 * now[0] - old[0] + r2 * 2.0 * (now[1] - now[0] + dz * h);
        for i in 1..n - 1 {
            next[i] = 2.0 * now[i] - old[i] + r2 * (now[i + 1] - 2.0 * now[i] + now[i - 1]);
        }
        (old, now) = (now, next);
        if t > 0.08 {
            top = top.max(now[0].abs());
            deep = deep.max(now[3300].abs());
        }
    }
    assert!((top / lag(f, v) - 1.0).abs() < 0.04, "{top} {}", lag(f, v));
    assert!(deep < 1e-3 * top); // 330 m down nothing has been heard yet
                                // against what free masses do at the Earth's radius
    assert!(lag(f, v) / (0.5 * RADIUS) < 2e-6);
}

#[test]
fn the_train_and_its_integral_belong_together() {
    let t = Train::new(
        -1.0,
        0.01,
        (0..300)
            .map(|k| {
                [
                    libm::sin(0.1 * f64::from(k)),
                    libm::cos(0.05 * f64::from(k)),
                ]
            })
            .collect(),
    )
    .unwrap();
    let mut sum = [0.0; 2];
    let n = 200_000;
    let (a, b) = (-0.7, 1.234);
    for k in 0..n {
        let h = t.at(a + (b - a) * (f64::from(k) + 0.5) / f64::from(n));
        sum = [sum[0] + h[0] / f64::from(n), sum[1] + h[1] / f64::from(n)];
    }
    let m = t.mean(a, b);
    assert!((m[0] - sum[0]).abs() < 1e-9 && (m[1] - sum[1]).abs() < 1e-9);
    let (short, at) = (t.mean(0.5, 0.5 + 1e-6), t.at(0.5 + 5e-7));
    assert!((short[0] - at[0]).abs() < 1e-11);
    assert_eq!(t.at(5.0), [0.0; 2]);
    assert!(Train::new(0.0, 0.0, vec![[0.0; 2]; 5]).is_none());
}

// --- the drawn source --------------------------------------------------------------------------------------------------------------

fn round(turns: f64, points: usize) -> Vec<[f64; 3]> {
    (0..=points)
        .map(|k| {
            let s = k as f64 / points as f64;
            let (y, x) = libm::sincos(2.0 * PI * turns * s);
            [s, x, y]
        })
        .collect()
}
/// Two equal masses that go round each other: the textbook's `h = 4Gμω²a²/c⁴D`, and its power.
#[test]
fn a_circle_gives_the_waves_of_a_binary() {
    let (turns, size, pace) = (10.0, 2e5, 0.5);
    let it = Twins {
        path: Path::new(&round(turns, 4000), 1e-3).unwrap(),
        size,
        pace,
        suns: 1.4,
        distance: 8e3 * PARSEC,
    };
    let w = 2.0 * PI * turns / pace;
    // both at `size` from the middle: separation a = 2·size, reduced mass m/2, so μa² = 2m·size²
    let want = 4.0 * 1.4 * GM_SUN * 2.0 * size * size * w * w / (C.powi(4) * it.distance);
    let t = 0.21;
    let [p, c] = it.strain(t);
    assert!(
        (libm::hypot(p, c) / want - 1.0).abs() < 5e-3,
        "{} {want}",
        libm::hypot(p, c)
    );
    // twice round for each turn, with h₊ = −4…cos 2ωt
    assert!(
        (p / want + libm::cos(2.0 * w * t)).abs() < 0.01
            && (c / want + libm::sin(2.0 * w * t)).abs() < 0.01
    );
    // P = (32/5)(G/c⁵) μ²a⁴ω⁶ in mc² of Suns a second
    let gm = 1.4 * GM_SUN;
    let power = 32.0 / 5.0 * gm * 1.4 * (2.0 * size * size).powi(2) * w.powi(6) / C.powi(7);
    assert!(
        (it.power(t) / power - 1.0).abs() < 1e-2,
        "{} {power}",
        it.power(t)
    );
    assert!((it.fastest(2000) * C / (w * size) - 1.0).abs() < 1e-2);
}

/// The closed form against the average taken by brute force, and its derivatives against differences.
#[test]
fn smoothing_is_the_gaussian_average_of_the_line() {
    let points = [
        [0.0, 0.0, 0.0],
        [0.2, 1.0, 0.5],
        [0.25, 0.4, 0.6],
        [0.25, 9.0, 9.0],
        [0.7, -1.0, 0.0],
        [1.0, 0.3, -0.8],
    ];
    let s = 0.03;
    let path = Path::new(&points, s).unwrap();
    let line = |t: f64| {
        let kept = [points[0], points[1], points[2], points[4], points[5]];
        if t <= 0.0 {
            return [0.0, 0.0];
        }
        for w in kept.windows(2) {
            if t <= w[1][0] {
                let u = (t - w[0][0]) / (w[1][0] - w[0][0]);
                return [
                    w[0][1] + u * (w[1][1] - w[0][1]),
                    w[0][2] + u * (w[1][2] - w[0][2]),
                ];
            }
        }
        [0.3, -0.8]
    };
    for t in [-0.1, 0.0, 0.19, 0.24, 0.5, 0.98, 1.1] {
        let m = path.at(t);
        let (mut sum, n) = ([0.0; 2], 20_000);
        for k in 0..n {
            let u = 8.0 * (2.0 * (f64::from(k) + 0.5) / f64::from(n) - 1.0);
            let g = libm::exp(-0.5 * u * u) / libm::sqrt(2.0 * PI) * 16.0 / f64::from(n);
            let q = line(t - s * u);
            sum = [sum[0] + g * q[0], sum[1] + g * q[1]];
        }
        assert!(
            (m[0][0] - sum[0]).abs() < 1e-7 && (m[0][1] - sum[1]).abs() < 1e-7,
            "{t}: {m:?} {sum:?}"
        );
        let e = 1e-5;
        let (a, b) = (path.at(t - e), path.at(t + e));
        for d in 0..3 {
            for i in 0..2 {
                let slope = (b[d][i] - a[d][i]) / (2.0 * e);
                assert!(
                    (slope - m[d + 1][i]).abs() < 1e-4 * (1.0 + m[d + 1][i].abs()),
                    "{t} {d}"
                );
            }
        }
    }
    let [a, b] = path.span();
    assert!(path.at(a)[2]
        .iter()
        .chain(&path.at(b)[1])
        .all(|v| v.abs() < 1e-5));
    assert!(Path::new(&points[..1], s).is_none() && Path::new(&points, 0.0).is_none());
}

/// Neither the twin that stands for the drawing nor a drawing turned by half a circle can be told apart, and a source at rest or that only moves evenly in one line sends no more than its start and stop.
#[test]
fn what_a_wave_cannot_tell() {
    let base = round(1.7, 60);
    let turned: Vec<[f64; 3]> = base.iter().map(|p| [p[0], -p[1], -p[2]]).collect();
    let make = |p: &[[f64; 3]]| Twins {
        path: Path::new(p, 0.02).unwrap(),
        size: 1e5,
        pace: 0.2,
        suns: 1.0,
        distance: 1e20,
    };
    let (one, two) = (make(&base), make(&turned));
    for k in 0..20 {
        let t = 0.01 * f64::from(k);
        let (a, b) = (one.strain(t), two.strain(t));
        assert!(
            (a[0] - b[0]).abs() < 1e-12 * a[0].abs().max(1e-30) + 1e-34
                && (a[1] - b[1]).abs() < 1e-34 + 1e-12 * a[1].abs()
        );
    }
    assert!(one.strain(-1.0)[0].abs() < 1e-40);
}

/// The drawing can be read back from the wave: `h₊ + ih×` is the second derivative of `(x + iy)²`, so two integrals and a root give the path, but for a half turn and for where it began.
#[test]
fn the_drawing_can_be_read_back() {
    let points: Vec<[f64; 3]> = (0..=80)
        .map(|k| {
            let s = f64::from(k) / 80.0;
            [
                s,
                1.0 + 0.6 * libm::sin(9.0 * s) * s,
                0.4 + s * libm::cos(7.0 * s),
            ]
        })
        .collect();
    let it = Twins {
        path: Path::new(&points, 0.02).unwrap(),
        size: 1e5,
        pace: 0.2,
        suns: 1.0,
        distance: 1e20,
    };
    let [a, b] = it.span();
    let n = 20_000;
    let dt = (b - a) / f64::from(n);
    let k = 2.0 * GM_SUN / (C.powi(4) * it.distance);
    let (mut v, mut z2) = ([0.0; 2], {
        let q = it.motion(a)[0];
        [q[0] * q[0] - q[1] * q[1], 2.0 * q[0] * q[1]]
    });
    let mut last = it.motion(a)[0];
    for i in 0..n {
        let h = it.strain(a + dt * (f64::from(i) + 0.5));
        // a step of the double integral, second order
        for j in 0..2 {
            z2[j] += dt * (v[j] + 0.5 * dt * h[j] / k);
            v[j] += dt * h[j] / k;
        }
        let r = libm::sqrt(libm::hypot(z2[0], z2[1]));
        let turn = 0.5 * libm::atan2(z2[1], z2[0]);
        let mut q = [r * libm::cos(turn), r * libm::sin(turn)];
        if q[0] * last[0] + q[1] * last[1] < 0.0 {
            q = [-q[0], -q[1]];
        }
        last = q;
        let want = it.motion(a + dt * f64::from(i + 1))[0];
        assert!(
            libm::hypot(q[0] - want[0], q[1] - want[1]) < 1e-3 * it.size,
            "{i}"
        );
    }
}

/// Over less than a step the mean is still that of the curve when a sample, the beginning or the end lies in between.
#[test]
fn short_means_across_a_sample_or_an_end() {
    let flat = Train::new(0.0, 1.0, vec![[1.0, 0.0], [1.0, 0.0]]).unwrap();
    for (a, b, want) in [
        (-0.49, 0.01, 0.02),
        (0.01, -0.49, 0.02),
        (0.9, 1.3, 0.25),
        (0.2, 0.7, 1.0),
        (-0.6, -0.1, 0.0),
    ] {
        assert!((flat.mean(a, b)[0] - want).abs() < 1e-14, "{a} {b}");
    }
    let t = Train::new(
        0.3,
        0.5,
        (0..9)
            .map(|k| [f64::from(k * k % 7), f64::from(k * 5 % 4)])
            .collect(),
    )
    .unwrap();
    for k in 0..60 {
        let (a, b) = (
            0.05 + 0.08 * f64::from(k),
            0.05 + 0.08 * f64::from(k) + 0.43,
        );
        let n = 20000;
        let sum = (0..n)
            .map(|i| t.at(a + (b - a) * (f64::from(i) + 0.5) / f64::from(n))[0])
            .sum::<f64>()
            / f64::from(n);
        assert!(
            (t.mean(a, b)[0] - sum).abs() < 2e-4
                && (t.mean(b, a)[0] - t.mean(a, b)[0]).abs() < 1e-13,
            "{a}: {} {sum}",
            t.mean(a, b)[0]
        );
    }
}
