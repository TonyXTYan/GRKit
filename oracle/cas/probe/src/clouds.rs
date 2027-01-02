//! `grkit-methods`, `ball.rs` and `clouds.rs`.

use grkit_methods::ball::{last, Ball, Star};
use grkit_methods::clouds::{waves, Meeting};

pub fn call(name: &str, a: &[f64]) -> Vec<f64> {
    match name {
        "ball" => {
            let b = Ball::new(a[0]);
            let [rho, p] = b.at(a[1], a[2], a[3]);
            vec![b.end, b.slope, rho, p, b.within(a[3] / a[2]), b.deepest()]
        }
        "star" => {
            let s = Star::new(a[0], a[1]);
            vec![s.mass, s.radius]
        }
        "last" => {
            let s = last(a[0]);
            vec![s.compact(), s.warm]
        }
        "waves" => waves(
            &core::array::from_fn(|k| a[2 + k]),
            &core::array::from_fn(|k| a[8 + k]),
            a[1] as usize,
            a[0],
        )
        .to_vec(),
        "starts" => {
            let m = Meeting {
                m: [a[0], a[1]],
                r: [a[2], a[3]],
                gamma: 5.0 / 3.0,
                near: a[4],
                fast: a[5],
                apart: a[6],
            };
            m.starts()
                .into_iter()
                .flat_map(|(x, v)| x.into_iter().chain(v))
                .collect()
        }
        _ => vec![f64::NAN],
    }
}
