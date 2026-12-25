//! `waves.*`: `grkit-waves`.

use grkit_waves::detector::Detector;
use grkit_waves::drawn::{Path, Twins};
use grkit_waves::earth::lag;
use grkit_waves::locate::crossings;
use grkit_waves::wave::{Frame, Train, Wave};
use grkit_waves::{dot, sub, C, V3};

fn three(a: &[f64]) -> V3 {
    [a[0], a[1], a[2]]
}
pub fn call(name: &str, a: &[f64]) -> Vec<f64> {
    match name {
        // direction to the source, two places, width of the burst, time | change of the distance, for h₊ = exp(−t²/2w²)
        "between" => {
            let w = a[9];
            let step = w / 400.0;
            let h = (0..=8000)
                .map(|k| {
                    let t = step * (f64::from(k) - 4000.0);
                    [(-t * t / (2.0 * w * w)).exp(), 0.0]
                })
                .collect();
            let it = Wave {
                frame: Frame::new(three(a), 0.0),
                train: Train::new(-10.0 * w, step, h).expect("a train"),
            };
            vec![it.between(a[10], &three(&a[3..]), &three(&a[6..]))]
        }
        "lag" => vec![lag(a[0], a[1])],
        // smoothing, time, size, pace, masses, distance, points | h₊, h×, power
        "drawn" => {
            let points: Vec<[f64; 3]> = a[6..].chunks_exact(3).map(three).collect();
            let it = Twins {
                path: Path::new(&points, a[0]).expect("a path"),
                size: a[2],
                pace: a[3],
                suns: a[4],
                distance: a[5],
            };
            let [p, c] = it.strain(a[1]);
            vec![p, c, it.power(a[1])]
        }
        // three places, a direction | both directions with its gaps
        "crossings" => {
            let d = [0, 3, 6].map(|k| Detector {
                at: three(&a[k..]),
                arms: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
                length: 1.0,
            });
            let n = three(&a[9..]);
            let gap = |k: usize| dot(&n, &sub(&d[0].at, &d[k].at)) / C;
            crossings([&d[0], &d[1], &d[2]], [gap(1), gap(2)])
                .expect("two directions")
                .concat()
        }
        _ => panic!("no such call: waves.{name}"),
    }
}
