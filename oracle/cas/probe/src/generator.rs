//! `generator.*`: energy out of a spinning hole, of `grkit-web`.

use grkit_web::generator::{best, brink, dragged, Capsule, Flash, Hole};

pub fn call(name: &str, a: &[f64]) -> Vec<f64> {
    match name {
        // spin, angular momentum, radius, on its way out | energy and angular momentum of both flashes
        "split" => {
            let it = Capsule {
                a: a[0],
                l: a[1],
                r: a[2],
                out: a[3] != 0.0,
            };
            let [one, two] = it.split().expect("a capsule");
            vec![one.energy, one.momentum, two.energy, two.momentum]
        }
        // spin, energy, angular momentum, dr/dλ, radius | whether it gets away
        "escapes" => {
            let it = Flash {
                energy: a[1],
                momentum: a[2],
                out: a[3],
            };
            vec![it.escapes(a[0], a[4]) as u8 as f64]
        }
        // spin | the brink, where it is, the best that comes back, from where
        "best" => {
            let ((l, at), (back, from)) = (brink(a[0]), best(a[0]));
            vec![l, at, back, from]
        }
        "dragged" => vec![dragged(a[0], a[1])],
        // mass, spin, share, energy, angular momentum | mass, spin, locked
        "after" => {
            let it = Hole {
                mass: a[0],
                spin: a[1],
            }
            .after(a[2], a[3], a[4]);
            vec![it.mass, it.spin, it.locked()]
        }
        _ => panic!("generator.{name}"),
    }
}
