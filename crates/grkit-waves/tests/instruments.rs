//! Places, patterns, delays and noise, against the detectors' own software and against things that are known.

use grkit_waves::detector::{apart, delay, lisa, lisa_round_the_sun, Detector, LISA_ARM, SITES};
use grkit_waves::earth::{angles, direction, place, sidereal, turned, RADIUS};
use grkit_waves::noise::{fourier, Curve, Dice, Heard};
use grkit_waves::wave::{Frame, Train, Wave};
use grkit_waves::{dot, length, sub, unit, C, V3};
use std::f64::consts::PI;

/// Rows of oracle/waves_reference.csv (LALSuite, by oracle/waves_reference.py).
fn rows(kind: &str) -> Vec<(String, Vec<f64>)> {
    include_str!("../../../oracle/waves_reference.csv")
        .lines()
        .filter_map(|l| {
            let mut cells = l.split(',');
            (cells.next()? == kind).then(|| {
                let name = cells.next().unwrap().to_string();
                (name, cells.map(|c| c.parse().unwrap()).collect())
            })
        })
        .collect()
}
fn site(name: &str) -> Detector {
    SITES.iter().find(|s| s.name == name).unwrap().detector()
}

#[test]
fn detectors_stand_where_the_surveys_put_them() {
    let all = rows("place");
    assert_eq!(all.len(), 4);
    for (name, v) in all {
        let d = site(&name);
        for i in 0..3 {
            assert!(
                (d.at[i] - v[i]).abs() < 0.05,
                "{name}: {} m",
                d.at[i] - v[i]
            );
            assert!((d.arms[0][i] - v[3 + i]).abs() < 1e-6, "{name}");
            assert!((d.arms[1][i] - v[6 + i]).abs() < 1e-6, "{name}");
        }
        // the arms are at a right angle, KAGRA's and LIGO's as built
        assert!(dot(&d.arms[0], &d.arms[1]).abs() < 1e-4, "{name}");
    }
}

#[test]
fn patterns_delays_and_sidereal_time_are_those_of_the_detectors_own_software() {
    for (_, v) in rows("gmst") {
        let day = v[1].floor();
        let off = sidereal(day, v[1] - day) - v[2];
        let off = off - 2.0 * PI * (off / (2.0 * PI)).round();
        assert!(off.abs() < 1e-4, "{off}"); // a Julian date in one number is good to 4e-5 s; LAL adds leap seconds to UT1 as we do
    }
    let all = rows("response");
    assert_eq!(all.len(), 48);
    for (name, v) in all {
        let (d, n) = (site(&name), turned(&direction(v[0], v[1]), v[3]));
        let [p, c] = d.pattern(&Frame::new(n, v[2]));
        assert!(
            (p - v[4]).abs() < 2e-6 && (c - v[5]).abs() < 2e-6,
            "{name}: {p} {c} against {} {}",
            v[4],
            v[5]
        );
        assert!((dot(&n, &d.at) / C + v[6]).abs() < 1e-9, "{name}: delay");
    }
}

#[test]
fn a_right_angled_detector_has_the_textbook_pattern() {
    // F₊ = ½(1 + cos²θ)cos 2φ cos 2ψ − cos θ sin 2φ sin 2ψ (up to the zero of ψ), whose size does not depend on ψ
    let d = Detector {
        at: [0.0; 3],
        arms: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        length: 4e3,
    };
    let mut mean = 0.0;
    let mut dice = Dice::new(1);
    for _ in 0..20_000 {
        let (phi, z) = (2.0 * PI * dice.even(), 2.0 * dice.even() - 1.0);
        let [p, c] = d.pattern(&Frame::new(direction(phi, z.asin()), PI * dice.even()));
        let size =
            (0.5 * (1.0 + z * z) * (2.0 * phi).cos()).powi(2) + (z * (2.0 * phi).sin()).powi(2);
        assert!((p * p + c * c - size).abs() < 1e-12);
        mean += p * p / 20_000.0;
    }
    assert!((mean - 0.2).abs() < 0.004, "{mean}"); // 1/5 over the sky
    let up = d.pattern(&Frame::new([0.0, 0.0, 1.0], 0.0));
    assert!((libm::hypot(up[0], up[1]) - 1.0).abs() < 1e-15);
    let blind = d.pattern(&Frame::new(unit(&[1.0, 1.0, 0.0]), 0.3));
    assert!(libm::hypot(blind[0], blind[1]) < 1e-15);
}

/// GW170814 as published (Abbott et al., PRL 119, 141101 (2017)): Livingston first, Hanford about 8 ms later, Virgo about 14 ms later; most likely place 03h 11m, −44° 57′, at 10:30:43 UTC.
#[test]
fn the_published_place_of_gw170814_gives_the_published_delays() {
    let gmst = sidereal(2_457_979.5, (10.0 * 3600.0 + 30.0 * 60.0 + 43.5) / 86_400.0);
    let n = turned(
        &direction((3.0 + 11.0 / 60.0) * PI / 12.0, -(44.95f64).to_radians()),
        gmst,
    );
    let [h, l, v] = ["Hanford", "Livingston", "Virgo"].map(site);
    let (one, two) = (1e3 * delay(&n, &l, &h), 1e3 * delay(&n, &l, &v));
    assert!(
        (one - 8.0).abs() < 0.5 && (two - 14.0).abs() < 0.5,
        "{one} {two}"
    );
    // and light needs 10 ms from one of LIGO's to the other, 27 to Virgo
    assert!((1e3 * apart(&h, &l) - 10.0).abs() < 0.1 && (1e3 * apart(&h, &v) - 27.3).abs() < 0.1);
}

fn hum(f: f64, step: f64, span: f64) -> Train {
    let n = (span / step) as usize;
    Train::new(
        -0.5 * span,
        step,
        (0..=n)
            .map(|k| {
                let (s, c) = libm::sincos(2.0 * PI * f * (-0.5 * span + step * k as f64));
                [c, 0.6 * s]
            })
            .collect(),
    )
    .unwrap()
}
/// The transfer function of an arm of finite length, as it stands in the literature on LISA: Cornish and Larson 2001, eq. 9 to 11.
#[test]
fn long_arms_read_what_the_transfer_function_says() {
    let mut dice = Dice::new(3);
    for (d, f) in [
        (lisa(1.0, 0.4, 2.0), 1e-3),
        (lisa(1.0, 0.4, 2.0), 0.02),
        (lisa(4.0, 2.4, 0.3), 0.07),
        (site("Hanford"), 900.0),
    ] {
        for _ in 0..5 {
            let n = direction(2.0 * PI * dice.even(), libm::asin(2.0 * dice.even() - 1.0));
            // steps short against the arm too, or the cubic between samples is what is tested
            let step = f64::min(1.0 / f / 400.0, 4.0);
            let w = Wave {
                frame: Frame::new(n, 1.0),
                train: hum(f, step, 4000.0 * step + 6.0 * length(&d.at) / C),
            };
            let x = PI * f * d.length / C; // f/2f*
            let sinc = |v: f64| if v == 0.0 { 1.0 } else { libm::sin(v) / v };
            for t in [0.0, 0.3 / f, 0.71 / f] {
                let mut want = 0.0;
                for (u, sign) in d.arms.iter().zip([1.0, -1.0]) {
                    let [p, c] = w.frame.pair(u, u);
                    let k = -dot(&n, u); // along the way of the wave
                                         // ½[sinc(x(1−k)) e^{−ix(3+k)} + sinc(x(1+k)) e^{−ix(1+k)}] on e^{2πif(t + n·r)}
                    for (size, lag) in [
                        (0.5 * sinc(x * (1.0 - k)), x * (3.0 + k)),
                        (0.5 * sinc(x * (1.0 + k)), x * (1.0 + k)),
                    ] {
                        let (s, q) = libm::sincos(2.0 * PI * f * (t + w.early(&d.at)) - lag);
                        want += 0.5 * sign * size * (p * q + c * 0.6 * s);
                    }
                }
                let got = d.reads(&w, t);
                assert!(
                    (got - want).abs() < 2e-5,
                    "f {f} t {t}: {got} against {want}"
                );
                if d.length < 1e4 {
                    // short arms: the same but for L/c, less than a tenth of a radian at 900 Hz
                    assert!((got - d.reads_short(&w, t)).abs() < 2.0 * PI * f * 2.0 * d.length / C);
                }
            }
        }
    }
}

#[test]
fn lisa_keeps_its_shape_and_leans_by_sixty_degrees() {
    for k in 0..24 {
        let alpha = 0.27 * f64::from(k);
        let craft = lisa_round_the_sun(alpha, 0.7);
        for (a, b) in [(0, 1), (1, 2), (2, 0)] {
            let l = length(&sub(&craft[a], &craft[b]));
            assert!((l / LISA_ARM - 1.0).abs() < 1e-9, "{l}"); // to first order in e the triangle is rigid
        }
        let (p, q) = (sub(&craft[1], &craft[0]), sub(&craft[2], &craft[0]));
        let n = unit(&grkit_waves::cross(&p, &q));
        assert!((n[2].abs() - 0.5).abs() < 1e-9, "{}", n[2]);
        let middle: V3 = core::array::from_fn(|i| (craft[0][i] + craft[1][i] + craft[2][i]) / 3.0);
        assert!((length(&middle) / srkit_core::units::AU - 1.0).abs() < 1e-4);
    }
    // 20° behind on the same circle is 52 million km away, three light-minutes
    let far = length(&lisa(2.0, 0.0, 1.0).at);
    assert!((far / 5.2e10 - 1.0).abs() < 0.03, "{far}");
}

#[test]
fn noise_curves_are_the_published_ones() {
    for (name, v) in rows("noise") {
        let c = match name.as_str() {
            "Ligo" => Curve::Ligo,
            "Virgo" => Curve::Virgo,
            _ => Curve::Kagra,
        };
        let off = c.amplitude(v[0]) / v[1] - 1.0;
        let allowed = match (c, v[0] < 20.0 || v[0] > 1000.0) {
            (Curve::Ligo, false) => 0.1, // a fit to the design's own table
            (Curve::Ligo, true) => 0.25,
            _ => 2e-3, // the same formulas
        };
        assert!(off.abs() < allowed, "{name} at {} Hz: {off}", v[0]);
    }
    // LISA: steep below 1 mHz, flat above 10, where only the ranging noise counts
    let l = |f: f64| Curve::Lisa.amplitude(f);
    assert!(
        l(1e-4) > 1e3 * l(4e-3) && l(4e-3) < 0.2 * l(1e-3) && l(4e-3) > 4e-21 && l(4e-3) < 1e-20,
        "{}",
        l(4e-3)
    );
    assert!((l(1.0) * LISA_ARM / 1.5e-11 - 1.0).abs() < 0.01);
    assert!(Curve::Ligo.amplitude(9.9).is_infinite());
}

#[test]
fn a_recording_keeps_the_power_and_the_noise_has_spread_one() {
    let mut z: Vec<[f64; 2]> = (0..64)
        .map(|k| [(k as f64).sin(), 0.1 * k as f64])
        .collect();
    let before = z.clone();
    fourier(&mut z, -1.0);
    fourier(&mut z, 1.0);
    for (a, b) in z.iter().zip(&before) {
        assert!((a[0] / 64.0 - b[0]).abs() < 1e-13 && (a[1] / 64.0 - b[1]).abs() < 1e-13);
    }
    // a burst of one frequency in even noise: ρ² = 2∫h²dt/S
    let (n, step, f) = (4096, 1.0 / 8192.0, 200.0);
    let h: Vec<f64> = (0..n)
        .map(|k| {
            let t = (k as f64 - 2048.0) * step;
            1e-22 * libm::exp(-t * t / (2.0 * 0.03f64.powi(2))) * libm::cos(2.0 * PI * f * t)
        })
        .collect();
    let it = Heard::new(&h, step, Curve::Ligo, 1.0);
    let power: f64 = h.iter().map(|v| v * v * step).sum();
    let want = libm::sqrt(2.0 * power) / Curve::Ligo.amplitude(f);
    assert!(
        (it.ratio() / want - 1.0).abs() < 2e-3,
        "{} {want}",
        it.ratio()
    );
    let [mean, spread] = it.band();
    assert!(
        (mean - f).abs() < 0.5 && (spread - 1.0 / (2.0 * PI * 0.03 * 2f64.sqrt())).abs() < 0.1,
        "{mean} {spread}"
    );
    // noise alone, whitened, over all the frequencies that are heard
    let mut dice = Dice::new(8);
    let quiet = Heard::new(&vec![0.0; n], step, Curve::Ligo, 1.0).with_noise(&mut dice);
    let w = quiet.over_time(0.0, 1e9);
    let var = w.iter().map(|v| v * v).sum::<f64>() / n as f64;
    assert!((var - 1.0).abs() < 0.05, "{var}");
    // the best match finds a shift, and noise moves it by as much as is said
    let late: Vec<f64> = (0..n)
        .map(|k| if k >= 9 { h[k - 9] } else { 0.0 })
        .collect();
    let late = Heard::new(&late, step, Curve::Ligo, 1.0);
    assert!((late.later_than(&it, 0.004, true) / (9.0 * step) - 1.0).abs() < 1e-3);
    for phase in [true, false] {
        let off: Vec<f64> = (0..300)
            .map(|_| {
                it.with_noise(&mut dice)
                    .later_than(&it, if phase { 0.002 } else { 0.03 }, phase)
            })
            .collect();
        let got = libm::sqrt(off.iter().map(|v| v * v).sum::<f64>() / 300.0);
        assert!(
            (got / it.timing(phase) - 1.0).abs() < 0.15,
            "{phase} {got} {}",
            it.timing(phase)
        );
    }
}

#[test]
fn directions_and_places() {
    for (lon, lat) in [(0.3, 0.2), (-3.0, 1.2), (2.0, -1.5)] {
        let [a, b] = angles(&direction(lon, lat));
        assert!((a - lon).abs() < 1e-12 && (b - lat).abs() < 1e-12);
    }
    assert!((length(&place(0.0, 1.0, 0.0)) - 6_378_137.0).abs() < 1e-6);
    assert!((length(&place(PI / 2.0, 0.0, 0.0)) - 6_356_752.314).abs() < 1e-3);
    assert!((RADIUS - (2.0 * 6_378_137.0 + 6_356_752.314) / 3.0).abs() < 0.1);
    // Greenwich looks at the right ascension that equals its sidereal time
    let up = turned(&direction(1.1, 0.0), 1.1);
    assert!((up[0] - 1.0).abs() < 1e-15);
}
