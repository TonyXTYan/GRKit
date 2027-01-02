//! `grkit-methods`, `nested.rs` and `falling.rs`: every call starts with two holes that are held, by their masses, their distance, their rate and the angle at the time 0.

use grkit_methods::falling::{isotropic, jacobi};
use grkit_methods::nested::{Held, Pair};

pub fn call(name: &str, a: &[f64]) -> Vec<f64> {
    if name == "isotropic" {
        return vec![isotropic(a[0], a[1])];
    }
    let pair = Pair::Held(Held {
        m: [a[0], a[1]],
        apart: a[2],
        omega: a[3],
        since: 0.0,
        phase: a[4],
    });
    let space = pair.nested(0.0);
    let a = &a[5..];
    match name {
        "metric" => space.at(&[a[0], a[1], a[2]]).concat(),
        "flow" => {
            let b = [a[0], a[1], a[2], a[3]];
            let (d, e) = space.flow(&b);
            vec![d[0], d[1], d[2], d[3], e, jacobi(&space, a[4], &b)]
        }
        _ => vec![f64::NAN],
    }
}
