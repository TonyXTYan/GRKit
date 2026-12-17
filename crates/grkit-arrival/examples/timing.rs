//! Wall time per certified image, for the record: `cargo run --release -p grkit-arrival --example timing`.

use grkit_arrival::image;
use std::time::Instant;

fn main() {
    let cases = [
        (30.0, 30.0, 3.0, 0),
        (30.0, 30.0, 3.0, 1),
        (10.0, 1000.0, 0.5, 0),
        (1000.0, 10.0, 0.5, 1),
        (8.0, 100.0, 1.0, 2),
        (4.0, 4.0, 1.0, 3),
    ];
    for rel in [1e-6, 1e-10, 1e-14] {
        for (re, ro, dphi, order) in cases {
            let t0 = Instant::now();
            let ray = image(1.0, re, ro, dphi, order, rel).unwrap();
            let ms = t0.elapsed().as_secs_f64() * 1e3;
            println!(
                "rel {rel:e}  r_e {re:>6} r_o {ro:>6} dphi {dphi} order {order}:  {ms:8.2} ms, c t in [{:.15}, {:.15}], width/t {:.1e}",
                ray.time.lo(),
                ray.time.hi(),
                ray.time.width() / ray.time.mid()
            );
        }
    }
}
