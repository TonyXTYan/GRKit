//! Cost of one Kerr pixel ray against its image order: rays stepped towards the shadow edge.
use grkit_render::kerr::ray::{trace, Fate, Hole, Station};
use std::time::Instant;

fn main() {
    let hole = Hole::new(0.9);
    let st = Station::new(&hole, 30.0, 80f64.to_radians());
    let dir = |t: f64, p: f64| {
        [
            -libm::cos(t),
            libm::sin(t) * libm::cos(p),
            libm::sin(t) * libm::sin(p),
        ]
    };
    for &p in &[0.0f64, 1.5, 3.0] {
        let esc = |t: f64| matches!(trace(&hole, &st, dir(t, p)).0, Fate::Sky { .. });
        let (mut lo, mut hi) = (0.01, 1.0);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if esc(m) {
                hi = m
            } else {
                lo = m
            }
        }
        println!("screen azimuth {p}: edge at {hi:.6} rad");
        for k in [0.5, 1e-1, 1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12] {
            let t = hi + k;
            let (fate, tr) = trace(&hole, &st, dir(t, p));
            let n = 20000;
            let t0 = Instant::now();
            for i in 0..n {
                std::hint::black_box(trace(&hole, &st, dir(t + 1e-15 * i as f64, p)));
            }
            let us = t0.elapsed().as_secs_f64() / n as f64 * 1e6;
            let order = if let Fate::Sky { order, .. } = fate {
                order as i32
            } else {
                -1
            };
            println!(
                "  edge + {k:e}: order {order}, {} quadrature evaluations, {us:.2} µs",
                tr.evals
            );
        }
    }
}
