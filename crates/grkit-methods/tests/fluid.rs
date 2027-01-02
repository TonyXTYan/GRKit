//! Gas with pressure and viscosity, against what is known in closed form.

use grkit_methods::fluid::{ring_heat, Drag, Fluid, Ground, Rules, LEAST};
use grkit_methods::nested::{Held, Pair};

const STILL: Rules = Rules {
    thick: 0.0,
    sound: 1.0,
    drag: Drag::Even(0.0),
    drain: 0.0,
    sink: 0.0,
};
const EMPTY: Ground = Ground::Newton {
    points: [[0.0; 3]; 2],
    soft: 1.0,
};

/// Gas ten times as dense on one side, both at rest, the same warmth: a wave that thins it runs one way and a shock the other. In between `−ln D = (D − δ)/√(Dδ)`. The gas goes fast, so
/// light's speed is put far away: everything in units of a thousandth of it.
#[test]
fn a_shock_tube_is_riemann_s_solution() {
    let eps = 1e-3;
    let rules = Rules {
        sound: eps,
        ..STILL
    };
    let (mut lo, mut hi) = (0.1f64, 1.0f64);
    for _ in 0..80 {
        let m = 0.5 * (lo + hi);
        if -m.ln() > (m - 0.1) / (0.1 * m).sqrt() {
            lo = m;
        } else {
            hi = m;
        }
    }
    let (between, speed, shock) = (lo, -lo.ln(), (lo / 0.1).sqrt());
    let mut last = f64::INFINITY;
    for n in [64usize, 128, 256] {
        for up in [false, true] {
            let mut f = Fluid::new(
                n,
                1.0,
                if n == 128 { 1.0 } else { f64::INFINITY },
                |x, y| {
                    [
                        if (if up { y } else { x }) < 0.0 {
                            1.0
                        } else {
                            0.1
                        },
                        0.0,
                        0.0,
                    ]
                },
            );
            let steps = (0.4 / (0.15 * f.least())).ceil() as usize;
            for _ in 0..steps {
                f.step(&rules, [&EMPTY; 2], 0.4 / steps as f64 / eps);
            }
            let mut off = 0.0;
            for i in 0..n {
                let s = f.place(i, 0)[0] / 0.4;
                let want = match s {
                    s if s < -1.0 => 1.0,
                    s if s < speed - 1.0 => (-(s + 1.0)).exp(),
                    s if s < shock => between,
                    _ => 0.1,
                };
                let got = if up {
                    f.cells[i * n + n / 2][0]
                } else {
                    f.cells[n / 2 * n + i][0]
                };
                off += (got - want).abs() / n as f64;
            }
            println!("{n} cells: {off:.5}");
            assert!(off < 0.5 / n as f64);
            if up {
                assert!(off < 0.6 * last, "it gets better with more cells");
                last = off;
            }
        }
    }
}

/// `e^{−z} I_{1/4}(z)`, by its series or far out by the other one.
fn bessel(z: f64) -> f64 {
    if z > 30.0 {
        let (mut sum, mut term) = (1.0, 1.0);
        for k in 1..12 {
            let odd = (2 * k - 1) as f64;
            term *= -(0.25 - odd * odd) / (8.0 * z * k as f64);
            sum += term;
        }
        return sum / (2.0 * std::f64::consts::PI * z).sqrt();
    }
    let mut term = (0.5 * z).powf(0.25) / 0.906_402_477_055_477; // Γ(5/4)
    let mut sum = term;
    for k in 1..120 {
        term *= 0.25 * z * z / (k as f64 * (k as f64 + 0.25));
        sum += term;
    }
    sum * (-z).exp()
}

/// How much gas there is.
fn all(f: &Fluid) -> f64 {
    (0..f.n * f.n)
        .map(|k| f.cells[k][0] * f.area(k % f.n, k / f.n))
        .sum()
}

/// Lynden-Bell and Pringle 1974: a thin ring on circles round a point mass spreads by viscosity.
#[test]
fn a_ring_spreads_as_lynden_bell_and_pringle_say() {
    let (nu, eps) = (1e-3, 1e-3); // ν in units of the circle of radius 1 and its speed; light is 1000 times as fast
    let ring = |r: f64, tau: f64| {
        (bessel(2.0 * r / tau) * (-(1.0 - r) * (1.0 - r) / tau).exp()
            / (std::f64::consts::PI * tau * r.powf(0.25)))
        .max(1e-4)
    };
    let drift = |r: f64, tau: f64| {
        let h = 1e-4;
        -3.0 * nu
            * ((ring(r + h, tau) * (r + h).sqrt()).ln() - (ring(r - h, tau) * (r - h).sqrt()).ln())
            / (2.0 * h)
    };
    let rules = Rules {
        sound: 0.02 * eps,
        drag: Drag::Even(nu * eps),
        ..STILL
    };
    let ground = Ground::Newton {
        points: [[eps * eps, 0.0, 0.0], [0.0; 3]],
        soft: 0.1,
    };
    let (from, to) = (0.03, 0.07);
    let mut last = f64::INFINITY;
    for n in [128usize, 256] {
        let mut f = Fluid::new(n, 2.0, 2.0, |x, y| {
            let r = x.hypot(y);
            let u = eps * r / (r * r + 0.01).powf(0.75);
            let w = if (0.5..1.6).contains(&r) {
                eps * drift(r, from)
            } else {
                0.0
            };
            [ring(r, from), (w * x - u * y) / r, (w * y + u * x) / r]
        });
        let long = (to - from) / (12.0 * nu) / eps;
        let steps = (long * eps * 1.5 / (0.35 * f.least())).ceil() as usize;
        let mass = all(&f);
        for _ in 0..steps {
            f.step(&rules, [&ground; 2], long / steps as f64);
        }
        let now = all(&f);
        assert!(
            (now / mass - 1.0).abs() < 1e-3,
            "only the thin gas outside comes and goes: {}",
            now / mass - 1.0
        );
        // round averages over rings a twentieth wide
        let mut rings = [[0.0; 3]; 40];
        for k in 0..n * n {
            let [x, y] = f.place(k % n, k / n);
            let r = x.hypot(y);
            if r < 2.0 {
                let b = &mut rings[(r * 20.0) as usize];
                *b = [
                    b[0] + f.cells[k][0],
                    b[1] + ring(r, to),
                    b[2] + ring(r, from),
                ];
            }
        }
        let sum = |g: &dyn Fn(&[f64; 3]) -> f64| rings[10..32].iter().map(g).sum::<f64>();
        let (off, moved) = (
            sum(&|b| (b[0] - b[1]).abs()) / sum(&|b| b[1]),
            sum(&|b| (b[2] - b[1]).abs()) / sum(&|b| b[1]),
        );
        println!(
            "{n} cells, {steps} steps: off by {off:.4}, and the ring itself changed by {moved:.4}"
        );
        assert!(off < 0.12 * moved * (256 / n * 256 / n) as f64 && off < last);
        last = off;
    }
}

/// Without pressure a fluid's streamlines are the ways of the bodies, and a disc round one lonely hole that moves stays what it is.
#[test]
fn a_disc_round_one_moving_hole_stays() {
    // the other hole is next to nothing and far away; the first then goes at a constant small speed
    let held = Held {
        m: [1.0, 1e-9],
        apart: 400.0,
        omega: 0.0,
        since: 0.0,
        phase: 0.0,
    };
    let pair = Pair::Held(held);
    let rules = Rules {
        thick: 0.05,
        sound: 0.0,
        drag: Drag::Even(0.0),
        drain: 0.0,
        sink: 0.0,
    };
    let space = pair.nested(0.0);
    let ground = Ground::Holes(&space);
    let hole = space.0[0].at;
    let disc = |x: f64, y: f64| {
        let e = [x - hole[0], y - hole[1]];
        let r = e[0].hypot(e[1]);
        let rho = r * (1.0 + 0.5 / r).powi(2);
        let d = (-((rho - 12.0) / 4.0).powi(2)).exp().max(1e-5);
        if rho < 4.0 {
            return [LEAST, 0.0, 0.0];
        }
        let w = rho.powf(-1.5)
            * (1.0 - 0.0025 * (1.0 + 2.0 * (rho - 12.0) * rho / 16.0))
                .max(0.5)
                .sqrt();
        let b = space.launch([x, y], [-w * e[1], w * e[0]]);
        [d, b[2], b[3]]
    };
    let mut last = f64::INFINITY;
    for n in [100usize, 200] {
        let mut f = Fluid::new(n, 25.0, 20.0, disc);
        let first: Vec<f64> = f.cells.iter().map(|c| c[0]).collect();
        let long = 2.0 * std::f64::consts::TAU * 12f64.powf(1.5);
        let steps = (long / (0.4 * f.least())).ceil() as usize;
        for _ in 0..steps {
            f.step(&rules, [&ground; 2], long / steps as f64);
        }
        let off = f
            .cells
            .iter()
            .zip(&first)
            .map(|(c, d)| (c[0] - d).abs())
            .sum::<f64>()
            / first.iter().sum::<f64>();
        println!("{n} cells: after two rounds {off:.3} of the disc is elsewhere");
        assert!(off < 0.5 * last);
        last = off;
    }
    assert!(last < 0.1);
}

/// Gas that goes round across the edge of the grid leaves there for good, and what is left and what has left are all that there was. Were it as at the edge beyond it, as much would come in again.
#[test]
fn nothing_comes_in_over_the_edge() {
    let held = Held {
        m: [1.0, 1e-9],
        apart: 4000.0,
        omega: 0.0,
        since: 0.0,
        phase: 0.0,
    };
    let space = Pair::Held(held).nested(0.0);
    let ground = Ground::Holes(&space);
    let hole = space.0[0].at;
    let rules = Rules {
        thick: 0.1,
        sound: 0.0,
        drag: Drag::Alpha(0.1),
        drain: 0.0,
        sink: 0.0,
    };
    let mut f = Fluid::new(64, 25.0, f64::INFINITY, |x, y| {
        let e = [x - hole[0], y - hole[1]];
        let r = e[0].hypot(e[1]);
        if !(14.0..25.0).contains(&r) {
            return [LEAST, 0.0, 0.0];
        }
        let w = r.powf(-1.5);
        let b = space.launch([x, y], [-w * e[1], w * e[0]]);
        [1.0, b[2], b[3]]
    });
    let all = |f: &Fluid| -> f64 {
        (0..f.n * f.n)
            .map(|k| f.cells[k][0] * f.area(k % f.n, k / f.n))
            .sum()
    };
    let first = all(&f);
    let mut last = first;
    for _ in 0..10 {
        for _ in 0..30 {
            f.step(&rules, [&ground; 2], 0.4 * f.least());
        }
        let now = all(&f);
        assert!(now < last + 1e-5 * first, "gas has come in");
        assert!(
            (now + f.out - first).abs() < 1e-4 * first,
            "{} and {} of {first}",
            now,
            f.out
        );
        last = now;
    }
    println!("{:.3} of it has left", f.out / first);
    assert!(f.out > 0.02 * first);
}

/// The set-up on which Duffell et al. 2024 (arXiv:2402.13039) ran eleven codes: two equal point masses on a circle, a ring with a gap, `H/r = 0.1`, the same viscosity everywhere. Gives after each round how the
/// gas has turned the pair during it, all of it and what is outside of the separation at its end, in units of the gas's first density, both masses and the separation. By Newton, so light is a thousand times as fast here.
fn pair_in_a_ring(n: usize, rounds: usize) -> Vec<[f64; 2]> {
    use std::f64::consts::TAU;
    let eps = 1e-3;
    let soft = 0.05;
    let rules = Rules {
        thick: 0.1,
        sound: 0.0,
        drag: Drag::Even(1e-3 * eps),
        drain: 10.0 * eps,
        sink: 0.05,
    };
    let points = |t: f64| {
        let (s, c) = t.sin_cos();
        [
            [0.5 * eps * eps, 0.5 * c, 0.5 * s],
            [0.5 * eps * eps, -0.5 * c, -0.5 * s],
        ]
    };
    let mut f = Fluid::new(n, 14.0, 3.0, |x: f64, y: f64| {
        let r = x.hypot(y);
        let gap = (1.0 - 1e-5) * (-(2.5 / r).powi(12)).exp() + 1e-5;
        let d = gap * (1.0 - 1.0 / (1.0 + (-2.0 * (r - 10.0)).exp()));
        let w = ((0.99 / r.powi(3)).powi(-2) + 1.0).powf(-0.25);
        let out = 1e-4 * y * (-(r / 3.5).powi(6)).exp();
        [d, eps * (-w * y + out * x / r), eps * (w * x + out * y / r)]
    });
    let steps = (TAU / (0.1 * f.least())).ceil() as usize;
    let dt = TAU / steps as f64;
    let torque = |f: &Fluid, t: f64| {
        let (mut all, mut outside) = (0.0, 0.0);
        for k in 0..n * n {
            let [x, y] = f.place(k % n, k / n);
            for [_, a, b] in points(t) {
                let by = 0.5
                    * f.cells[k][0]
                    * f.area(k % n, k / n)
                    * ((x - a).powi(2) + (y - b).powi(2) + soft * soft).powf(-1.5);
                all += by * (a * (y - b) - b * (x - a));
                if x.hypot(y) > 1.0 {
                    outside += by * (a * (y - b) - b * (x - a));
                }
            }
        }
        [all, outside]
    };
    (0..rounds)
        .map(|_| {
            let mut mean = 0.0;
            for k in 0..steps {
                let [a, b] = [0, 1].map(|i| Ground::Newton {
                    points: points((k + i) as f64 * dt),
                    soft,
                });
                f.step(&rules, [&a, &b], dt / eps);
                if k % 8 == 0 {
                    mean += torque(&f, (k + 1) as f64 * dt)[0] / steps.div_ceil(8) as f64;
                }
            }
            [mean, torque(&f, TAU)[1]]
        })
        .collect()
}
/// After one round all codes have −7.2e-3, give or take 1e-4, by the gas outside of the separation.
#[test]
fn a_pair_s_gas_pulls_back_at_it_as_in_eleven_other_codes() {
    let [few, more] = [96, 192].map(|n| pair_in_a_ring(n, 1)[0][1]);
    println!("96 cells: {few:.5}, 192 cells: {more:.5}");
    assert!((few + 7.2e-3).abs() < 5e-4 && (more + 7.2e-3).abs() < 3e-4);
}
/// And on the average from the eighth to the tenth −4.6e-3, give or take 1e-4. Takes some minutes: `cargo test --release -p grkit-methods --test fluid -- --ignored --nocapture`.
#[test]
#[ignore = "takes minutes"]
fn and_ten_rounds_later() {
    for n in [128, 192] {
        let all = pair_in_a_ring(n, 10);
        println!(
            "{n} cells: {:?}",
            all.iter()
                .map(|t| (t[0] * 1e5).round() / 1e5)
                .collect::<Vec<_>>()
        );
        let mean = 0.5 * (all[8][0] + all[9][0]);
        assert!((mean + 4.6e-3).abs() < 4e-4, "{mean}");
    }
}

/// What friction takes from the motion is what it heats by: for a disc round one mass `9/4 ν ω²`, and for a patch of any flow the work of the force that it puts on the gas.
#[test]
fn friction_heats_by_what_it_takes() {
    let rules = Rules {
        thick: 0.1,
        sound: 0.0,
        drag: Drag::Alpha(0.1),
        drain: 0.0,
        sink: 0.0,
    };
    let ground = Ground::Newton {
        points: [[1.0, 0.0, 0.0], [0.0; 3]],
        soft: 0.0,
    };
    let mut worst = [0.0f64; 2];
    for (k, n) in [100, 200].into_iter().enumerate() {
        let it = Fluid::new(n, 40.0, f64::INFINITY, |x, y| {
            let r = libm::hypot(x, y);
            let w = 1.0 / libm::sqrt(r * r * r);
            [if r > 8.0 { 1.0 } else { LEAST }, -w * y, w * x]
        });
        let heat = it.heat(&rules, &ground);
        for (c, q) in heat.iter().enumerate() {
            let [x, y] = it.place(c % n, c / n);
            let r = libm::hypot(x, y);
            if r < 8.0 {
                assert_eq!(*q, 0.0);
            } else if r > 10.0 && x.abs().max(y.abs()) < 39.0 {
                let off = (q / ring_heat(&rules, 1.0, r) - 1.0).abs();
                worst[k] = worst[k].max(off);
            }
        }
    }
    // of second order in the width of the cells
    assert!(worst[0] < 0.06 && worst[1] < 0.3 * worst[0], "{worst:?}");

    // a flow that is nothing at the edge: all the heat is the work of the force of friction, −∫ p·∂(ν D σ), with ν and D the same everywhere
    let even = Rules {
        drag: Drag::Even(0.3),
        ..rules
    };
    let n = 200;
    let it = Fluid::new(n, 5.0, f64::INFINITY, |x, y| {
        let g = libm::exp(-x * x - y * y);
        [1.0, g * (1.0 + x - 2.0 * y * y), g * (x * y - 0.5)]
    });
    let area = it.area(0, 0);
    let all: f64 = it.heat(&even, &ground).iter().sum::<f64>() * area;
    let h = 10.0 / n as f64;
    let p = |i: usize, j: usize| [it.cells[j * n + i][1], it.cells[j * n + i][2]];
    // in two dimensions ∂ᵢσᵢⱼ is the Laplacian of pⱼ
    let mut work = 0.0;
    for j in 1..n - 1 {
        for i in 1..n - 1 {
            for c in 0..2 {
                let around = p(i + 1, j)[c] + p(i - 1, j)[c] + p(i, j + 1)[c] + p(i, j - 1)[c];
                work -= 0.3 * p(i, j)[c] * (around - 4.0 * p(i, j)[c]) / (h * h) * area;
            }
        }
    }
    assert!((all / work - 1.0).abs() < 5e-3, "{all} {work}");
}
