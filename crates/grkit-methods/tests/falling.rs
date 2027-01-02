//! Bodies that fall round two holes, each claim against something that shares as little as possible with it.

use grkit_methods::coalescence::Coalescence;
use grkit_methods::falling::{isotropic, jacobi, Block, Start, BLOCK};
use grkit_methods::nested::{Body, Held, Pair};
use grkit_prec::kerr_cf::KerrCf;
use grkit_prec::problems::KerrOrbit;
use std::f64::consts::{PI, TAU};

/// Numbers in [0, 1), the same every time.
fn random(seed: &mut u64) -> f64 {
    *seed = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    (*seed >> 11) as f64 / (1u64 << 53) as f64
}
/// Two holes `apart` from each other that go round as Newton has it, or one with the other one's mass gone.
fn held(m: [f64; 2], apart: f64) -> Held {
    Held {
        m,
        apart,
        omega: if m[1] > 0.0 { apart.powf(-1.5) } else { 0.0 },
        since: 0.0,
        phase: 0.0,
    }
}
/// E and L of the orbit between two radii round a hole of mass 1 without spin.
fn bound(near: f64, far: f64) -> [f64; 2] {
    let (u, v) = (1.0 / near, 1.0 / far);
    let l2 = 1.0 / (0.5 * (u + v) - (u * u + u * v + v * v));
    [((1.0 - 2.0 * u) * (1.0 + l2 * u * u)).sqrt(), l2.sqrt()]
}

#[test]
fn round_one_hole_an_orbit_is_the_closed_form_s() {
    let (mut turn, mut back) = (0.0f64, 0.0f64);
    for (near, far) in [(8.0, 20.0), (30.0, 45.0), (5.0, 12.0)] {
        let [e, l] = bound(near, far);
        let cf = KerrCf::<f64>::new(&KerrOrbit {
            a: 0.0,
            e,
            l,
            q: 0.0,
            r0: near,
        });
        let y = cf.at(&cf.radial_period());
        let (advance, period) = (y[3].abs(), y[2]);
        let pair = Pair::Held(held([1.0, 0.0], 1e4));
        let r0 = isotropic(1.0, near);
        let mut b: Body = [r0, 0.0, 0.0, l / r0];
        let (_, energy) = pair.nested(0.0).flow(&b);
        assert!((energy - e).abs() < 1e-12, "{energy} {e}");
        // a whole radial period, which ends at the closest point again
        let n = (period / BLOCK).ceil();
        let block = Block::new(&pair, 0.0, period / n);
        let (mut turned, mut before) = (0.0, 0.0);
        for _ in 0..n as usize {
            assert_eq!(block.carry(&mut b), None);
            let now = b[1].atan2(b[0]);
            turned += (now - before + PI).rem_euclid(TAU) - PI;
            before = now;
        }
        let r = b[0].hypot(b[1]);
        println!(
            "{near} to {far}: it turns by {advance:.6}, off by {:.1e}, and is back but for {:.1e}",
            turned - advance,
            r - r0
        );
        turn = turn.max((turned - advance).abs());
        back = back.max((r - r0).abs());
    }
    assert!(turn < 1e-3 && back < 1e-4, "{turn:.1e} {back:.1e}");
}

#[test]
fn jacobi_s_constant_stays_round_two_that_are_held() {
    let mut seed = 3;
    for q in [1.0, 3.0] {
        let c = Coalescence::new(q, 0.0, 0.0, 14.0, 0.0).unwrap();
        let held = Held::at(&c, c.start);
        let pair = Pair::Held(held);
        let start = Start::new(&pair, c.start, [0.5; 2], [0.4, 3.0], false);
        let (long, mut off) = (2000.0, Vec::new());
        for _ in 0..200 {
            let r = start.ring[0] + (start.ring[1] - start.ring[0]) * random(&mut seed);
            let mut b = start.circling(2, r, TAU * random(&mut seed));
            let space = pair.nested(c.start);
            if !b[2].is_finite() || space.within(b[0], b[1]).is_some() {
                continue;
            }
            let first = jacobi(&space, held.omega, &b);
            let mut t = c.start;
            while t < c.start + long && Block::new(&pair, t, BLOCK).carry(&mut b).is_none() {
                t += BLOCK;
            }
            if t >= c.start + long {
                off.push((jacobi(&pair.nested(t), held.omega, &b) - first).abs());
            }
        }
        off.sort_by(f64::total_cmp);
        let n = off.len();
        println!(
            "{q} to 1, {:.1} M apart: {n} bodies kept for {long} M, Jacobi's constant within {:.1e} for half, {:.1e} for 90%, {:.1e} for all",
            held.apart,
            off[n / 2],
            off[n * 9 / 10],
            off[n - 1]
        );
        assert!(n > 100 && off[n / 2] < 1e-7 && off[n * 9 / 10] < 1e-5);
    }
}

/// Whether bodies that start on a circle at eight places stay for so many rounds: round the hole 0 within 0.8 of the separation, or round both beyond one.
fn stays(m: [f64; 2], outer: bool, r: f64, rounds: usize) -> bool {
    let d = 1000.0;
    let pair = Pair::Held(held(m, d));
    let (cut, period) = (64, TAU * d * d.sqrt());
    let long = period / cut as f64;
    let blocks: Vec<Block> = (0..cut)
        .map(|i| Block::new(&pair, long * i as f64, long))
        .collect();
    let space = pair.nested(0.0);
    (0..8).all(|k| {
        let (s, c) = (TAU * k as f64 / 8.0).sin_cos();
        let (z, v, pull) = if outer {
            ([0.0; 2], [0.0; 2], 1.0)
        } else {
            (space.0[0].at, space.0[0].v, m[0])
        };
        let w = (pull / (r * d)).sqrt();
        let mut b = space.launch(
            [z[0] + r * d * c, z[1] + r * d * s],
            [v[0] - w * s, v[1] + w * c],
        );
        (0..rounds * cut).all(|n| {
            let gone = blocks[n % cut].carry(&mut b).is_some();
            let z = blocks[n % cut].moments().last().unwrap().0[0].at;
            let own = (b[0] - z[0]).hypot(b[1] - z[1]) / d;
            let middle = b[0].hypot(b[1]) / d;
            !gone
                && if outer {
                    middle > 1.0 && middle < 8.0
                } else {
                    own < 0.8
                }
        })
    })
}
#[test]
fn far_from_light_s_speed_the_stable_circles_are_those_of_holman_and_wiegert() {
    // 1999, AJ 117, 621: round one of two on a circle up to 0.464 − 0.380 μ separations, μ being the other's share of the mass, and round both from
    // 1.60 + 4.12 μ − 5.09 μ² on. Their fits are good to some per cent, and stepped by 0.1 for the outer ones.
    std::thread::scope(|scope| {
        for (mu, outer) in [
            (0.5, false),
            (0.2, false),
            (0.8, false),
            (0.5, true),
            (0.2, true),
        ] {
            scope.spawn(move || {
                let fit = if outer {
                    1.60 + 4.12 * mu - 5.09 * mu * mu
                } else {
                    0.464 - 0.380 * mu
                };
                let m = [1.0 - mu, mu];
                let all: Vec<bool> = (0..=8)
                    .map(|i| stays(m, outer, fit * (0.8 + 0.05 * i as f64), 100))
                    .collect();
                println!(
                    "mu {mu}, {}: fit {fit:.3}, stays from 0.8 to 1.2 of it: {all:?}",
                    if outer { "round both" } else { "round one" }
                );
                // the change comes within a tenth of the fit
                let (stable, lost) = if outer { (6, 2) } else { (2, 6) };
                assert!(all[stable] && !all[lost]);
            });
        }
    });
}

#[test]
fn small_discs_last_while_there_is_room_between_the_last_stable_orbit_and_the_tides() {
    // gas that only falls keeps a small disc out to about 0.27 separations, and from the last stable orbit at 3 M on: at 21 M there is room, and at 11 M none
    let kept = |rounds: f64| {
        let c = Coalescence::new(1.0, 0.0, 0.0, rounds, 0.0).unwrap();
        let held = Held::at(&c, c.start);
        let pair = Pair::Held(held);
        let start = Start::new(&pair, c.start, [0.34; 2], [2.0, 3.0], false);
        let long = 10.0 * TAU / held.omega;
        let mut all: Vec<Body> = (0..400).filter_map(|i| start.body(4 * i)).collect();
        let (n, mut t) = (all.len(), c.start);
        while t < c.start + long {
            let block = Block::new(&pair, t, BLOCK);
            t += BLOCK;
            let z = pair.nested(t).0[0].at;
            all.retain_mut(|b| {
                block.carry(b).is_none() && (b[0] - z[0]).hypot(b[1] - z[1]) < 0.5 * held.apart
            });
        }
        println!(
            "{:.1} M apart: {} of {n} are left after ten rounds",
            held.apart + 1.0,
            all.len()
        );
        all.len() as f64 / n as f64
    };
    let (wide, close) = (kept(35.0), kept(6.0));
    assert!(wide > 0.5 && close < 0.05);
}
