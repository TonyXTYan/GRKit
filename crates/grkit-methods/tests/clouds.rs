//! Gas that holds itself together, against what has a closed form.

use grkit_methods::ball::{last, Ball};
use grkit_methods::clouds::{Edge, Gas};

const PI: f64 = core::f64::consts::PI;
fn norm(x: [f64; 3]) -> f64 {
    (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()
}
fn ball(n: usize, half: f64, gamma: f64, m: f64, r: f64, v: [f64; 3]) -> Gas {
    let it = Ball::new(gamma);
    let mut gas = Gas::new(n, half, gamma, [1e-7 * m, 1e-10 * m * m], |x| {
        let [rho, p] = it.at(m, r, norm(x));
        [rho, v[0], v[1], v[2], p, 1.0]
    });
    gas.settle(12);
    gas
}

#[test]
fn lane_and_emdens_numbers() {
    // Chandrasekhar 1939, table 4: ξ₁ and the middle's density over the mean
    for (n, end, dense) in [
        (1.0, PI, 3.28987),
        (1.5, 3.65375, 5.99071),
        (2.0, 4.35287, 11.40254),
        (3.0, 6.89685, 54.1825),
    ] {
        let b = Ball::new(1.0 + 1.0 / n);
        assert!(
            (b.end - end).abs() < 1e-5 && (b.dense() / dense - 1.0).abs() < 1e-5,
            "{n}: {} {}",
            b.end,
            b.dense()
        );
    }
    println!("{}", Ball::new(5.0 / 3.0).deepest());
}
#[test]
fn the_last_stable_ball() {
    for g in [1.36, 1.4, 1.5, 1.6, 5.0 / 3.0, 2.0] {
        let t = std::time::Instant::now();
        let s = last(g);
        println!("{g:.3} {s:?} {} {:?}", 1.0 / s.compact(), t.elapsed());
    }
}
#[test]
fn a_ball_keeps_still() {
    for n in [32, 48, 64] {
        let mut g = ball(n, 2.0, 5.0 / 3.0, 1.0, 1.0, [0.0; 3]);
        println!("unsettled {:.1e}", g.unsettled());
        let a = g.sums();
        let w = g.prim((n / 2 * n + n / 2) * n + n / 2)[0];
        let t = std::time::Instant::now();
        for k in 1..=3 {
            let steps = g.go(2.0 * k as f64);
            let b = g.sums();
            println!("{n} t {} steps {steps} middle {:.4} energy {:.5} {:.5} unsettled {:.1e} mass {:.1e} push {:?} {:?}", g.t, g.prim((n / 2 * n + n / 2) * n + n / 2)[0] / w, a.inner + a.bound + a.moving, b.inner + b.bound + b.moving, g.unsettled(), b.mass + g.out - a.mass, b.push, t.elapsed());
        }
    }
}
#[test]
fn a_ball_without_pressure_falls_in() {
    let n = 64;
    let rho = 3.0 / (4.0 * PI);
    let mut g = Gas::new(n, 1.5, 5.0 / 3.0, [1e-6, 1e-12], |x| {
        [
            if norm(x) < 1.0 { rho } else { 0.0 },
            0.0,
            0.0,
            0.0,
            1e-9,
            1.0,
        ]
    });
    g.settle(12);
    // cos²β R, β + ½ sin 2β = t √(2M/R³)
    for b in [0.3, 0.5, 0.7, 0.8] {
        let b: f64 = b;
        g.go((b + 0.5 * (2.0 * b).sin()) / 2f64.sqrt());
        let r = b.cos().powi(2);
        let mid = (n / 2 * n + n / 2) * n + n / 2;
        // the radius that holds half of it: 2^(-1/3) r
        let mut all: Vec<(f64, f64)> = (0..n * n * n)
            .map(|k| (norm(g.place(k)), g.cells[k][0]))
            .collect();
        all.sort_by(|a, b| a.0.total_cmp(&b.0));
        let m: f64 = all.iter().map(|a| a.1).sum();
        let (mut s, mut half) = (0.0, 0.0);
        for (r, w) in all {
            s += w;
            if s > 0.5 * m {
                half = r;
                break;
            }
        }
        println!(
            "t {:.3} r {r:.4} half at {:.4} should {:.4}; density {:.4} should {:.4}",
            g.t,
            half,
            0.5f64.powf(1.0 / 3.0) * r,
            g.prim(mid)[0],
            rho / r.powi(3)
        );
    }
}
#[test]
fn sods_tube() {
    let n = 64;
    let mut g = Gas::new(n, 0.5, 1.4, [1e-9, 1e-12], |x| {
        if x[0] < 0.0 {
            [1.0, 0.0, 0.0, 0.0, 1.0, 1.0]
        } else {
            [0.125, 0.0, 0.0, 0.0, 0.1, 0.0]
        }
    });
    g.edge = Edge::Same;
    g.pulls = false;
    let steps = g.go(0.2);
    let (c, l): (Vec<f64>, Vec<f64>) = (0..n)
        .map(|i| {
            let w = g.prim((n / 2 * n + n / 2) * n + i);
            (w[0], w[5])
        })
        .unzip();
    println!("{steps} {c:.3?} {l:.2?}");
}
