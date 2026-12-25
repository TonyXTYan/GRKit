//! The energy generator against conservation laws, the textbook's limits and its own paths.
use grkit_metric::metric::norm_covector;
use grkit_metric::KerrNewman;
use grkit_web::generator::*;
use grkit_web::orbits::End;
use srkit_gr::kerr;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, SQRT_2};

const SPINS: [f64; 9] = [0.0, 0.3, 0.6, 0.72, 0.8, 0.9, 0.95, 0.99, 0.998];

/// Capsules all over, as long as they can have come from far away: on ways that fall in, that come back, against the spin, before and
/// after the closest point.
fn capsules(a: f64) -> Vec<Capsule> {
    let rp = KerrNewman::kerr(1.0, a).horizons().0;
    // against the spin the brink is that of the spin −a
    let (l, back) = (brink(a).0, 2.0 * (1.0 + (1.0 + a).sqrt()));
    let mut all = vec![];
    for i in -60..=60 {
        for j in 1..70 {
            for out in [false, true] {
                let it = Capsule {
                    a,
                    l: 0.1 * i as f64,
                    r: rp + 0.0005 * 1.17f64.powi(j),
                    out,
                };
                let falls = it.l < l && it.l > -back;
                // R/r = 2r² − L²r + 2(L − a)² has its wall on both sides of L²/4
                let came = if falls {
                    !out
                } else {
                    it.r > 0.25 * it.l * it.l
                };
                if came && it.momentum().is_some() {
                    all.push(it);
                }
            }
        }
    }
    all
}

/// Two flashes of light, nothing lost between them, and the first one worth `(1 + √(2/r))/2` wherever and however the capsule moves.
#[test]
fn a_split_keeps_energy_and_momentum() {
    let mut n = 0;
    for a in SPINS {
        let k = KerrNewman::kerr(1.0, a);
        for c in capsules(a) {
            let x = [0.0, c.r, FRAC_PI_2, 0.0];
            let (u, [one, two]) = (c.momentum().unwrap(), c.flashes().unwrap());
            // rounding is on the scale of the terms that cancel in a norm
            let g = k_scale(&k, &x);
            for p in [one, two] {
                assert!(norm_covector(&k, &x, &p).abs() < 1e-12 * g, "{c:?}");
            }
            for i in 0..4 {
                assert!((one[i] + two[i] - u[i]).abs() <= 1e-13 * (1.0 + u[i].abs()));
            }
            assert!(
                (-one[0] - 0.5 * (1.0 + (2.0 / c.r).sqrt())).abs() < 1e-13,
                "{c:?}"
            );
            // in the capsule's own frame each is half of it, and they go opposite ways
            let inner = |p: &[f64; 4], q: &[f64; 4]| {
                let up = grkit_metric::metric::raise(&k, &x, q);
                (0..4).map(|i| p[i] * up[i]).sum::<f64>()
            };
            assert!((inner(&one, &u) + 0.5).abs() < 1e-12 * g);
            assert!((inner(&one, &two) + 0.5).abs() < 1e-12 * g);
            n += 1;
        }
    }
    assert!(n > 20_000, "{n}");
}
fn k_scale(k: &KerrNewman, x: &[f64; 4]) -> f64 {
    use grkit_metric::metric::Metric;
    1.0 + k.inverse_components(x)[0][0].abs()
}

/// No other direction brings more: tried all round, in the plane and out of it.
#[test]
fn no_other_direction_brings_more() {
    use grkit_metric::metric::{lower, Metric};
    for a in SPINS {
        let k = KerrNewman::kerr(1.0, a);
        for c in capsules(a).into_iter().step_by(97) {
            let x = [0.0, c.r, FRAC_PI_2, 0.0];
            let u = grkit_metric::metric::raise(&k, &x, &c.momentum().unwrap());
            let g = k.components(&x);
            let dot = |p: &[f64; 4], q: &[f64; 4]| {
                (0..4)
                    .flat_map(|i| (0..4).map(move |j| (i, j)))
                    .map(|(i, j)| g[i][j] * p[i] * q[j])
                    .sum::<f64>()
            };
            // three unit vectors across u, by Gram and Schmidt
            let mut frame: Vec<[f64; 4]> = vec![];
            for i in 1..4 {
                let mut v = [0.0; 4];
                v[i] = 1.0;
                let along = dot(&v, &u);
                (0..4).for_each(|m| v[m] += along * u[m]);
                for e in &frame {
                    let along = dot(&v, e);
                    (0..4).for_each(|m| v[m] -= along * e[m]);
                }
                let long = dot(&v, &v).sqrt();
                frame.push(v.map(|w| w / long));
            }
            let most = c.split().unwrap()[0].energy;
            let mut found = f64::MIN;
            for i in 0..=36 {
                for j in 0..72 {
                    let (t, f) = (
                        i as f64 / 36.0 * std::f64::consts::PI,
                        j as f64 * 5f64.to_radians(),
                    );
                    let n = [t.sin() * f.cos(), t.cos(), t.sin() * f.sin()];
                    let v: [f64; 4] = std::array::from_fn(|m| {
                        0.5 * (u[m] + (0..3).map(|e| n[e] * frame[e][m]).sum::<f64>())
                    });
                    found = found.max(-lower(&k, &x, &v)[0]);
                }
            }
            assert!(found <= most + 1e-9, "{c:?} {found} {most}");
            assert!(found > most - 2e-3, "{c:?} {found} {most}");
        }
    }
}

/// Whether a flash gets away by the cubic is what becomes of it when its way is followed.
#[test]
fn it_gets_away_as_the_path_does() {
    let of = |a: f64| {
        let (mut kept, mut lost) = (0, 0);
        for c in capsules(a).into_iter().step_by(7) {
            let flashes = c.split().unwrap();
            for (i, f) in flashes.iter().enumerate() {
                if f.energy <= 0.0 {
                    continue; // it cannot be out there at all
                }
                // too close to the wall either way, a path in steps goes round for longer than it is followed
                let near = [1.0 - 1e-6, 1.0 + 1e-6].map(|s| {
                    Flash {
                        momentum: f.momentum * s,
                        ..*f
                    }
                    .escapes(a, c.r)
                });
                if near[0] != near[1] {
                    continue;
                }
                let (rows, end) = c.light(i, 30.0, 60_000).unwrap();
                let gone = f.escapes(a, c.r);
                assert_eq!(
                    end,
                    if gone { End::Away } else { End::Swallowed },
                    "{c:?} {i} {} rows",
                    rows.len()
                );
                if gone {
                    kept += 1;
                } else {
                    lost += 1;
                }
            }
        }
        (kept, lost)
    };
    // thousands of ways, so each spin has a thread to itself
    let (kept, lost) = std::thread::scope(|s| {
        SPINS
            .map(|a| s.spawn(move || of(a)))
            .map(|it| it.join().unwrap())
            .iter()
            .fold((0, 0), |(k, l), it| (k + it.0, l + it.1))
    });
    assert!(kept > 1000 && lost > 1000, "{kept} {lost}");
}
/// What is worth less than nothing never comes out.
#[test]
fn the_debt_falls_in() {
    let mut n = 0;
    for a in SPINS {
        for c in capsules(a).into_iter().step_by(11) {
            let [_, two] = c.split().unwrap();
            if two.energy >= -1e-6 {
                continue;
            }
            assert!(c.r < 2.0);
            assert_eq!(c.light(1, 30.0, 60_000).unwrap().1, End::Swallowed, "{c:?}");
            n += 1;
        }
    }
    assert!(n > 200, "{n}");
}

/// A little less angular momentum than on the brink and it falls in, a little more and it comes back.
#[test]
fn the_brink_is_where_it_should_be() {
    for a in SPINS {
        let (l, at) = brink(a);
        let way = |l: f64| {
            let c = Capsule {
                a,
                l,
                r: 9.0,
                out: false,
            };
            c.path(9.0, 20_000).unwrap()
        };
        assert_eq!(way(l * 0.9995).1, End::Swallowed, "{a}");
        let (rows, end) = way(l * 1.0005);
        assert_eq!(end, End::Away, "{a}");
        let least = rows.iter().map(|w| w.r).fold(f64::MAX, f64::min);
        assert!(least > at && least < at * 1.06, "{a} {least} {at}");
        // on the way it goes round there for longer the closer it is
        assert!(
            way(l * 0.99999).0.last().unwrap().near > way(l * 0.999).0.last().unwrap().near + 1.0
        );
    }
}

/// The best that a hole can give back: more with more spin, nothing gained below a spin of 0.7667, and (1 + √2)/2 at the most.
#[test]
fn the_best_of_each_hole() {
    let mut before = 0.0;
    for i in 0..=998 {
        let a = 0.001 * i as f64;
        let (back, r) = best(a);
        assert!(
            back > before && back < 0.5 * (1.0 + SQRT_2),
            "{a} {back} {before} {r}"
        );
        // light can turn back outwards only outside its own circular orbit
        let round = KerrNewman::kerr(1.0, a).photon_orbit_kerr(true);
        assert!(
            r > round * (1.0 - 1e-9) && r <= brink(a).1,
            "{a} {r} {round}"
        );
        assert_eq!(back > 1.0, r < 2.0);
        before = back;
    }
    assert!(best(0.7666).0 < 1.0 && best(0.7667).0 > 1.0);
    assert!((best(0.9).0 - 1.05516).abs() < 1e-5 && (best(0.998).0 - 1.18031).abs() < 1e-5);
    assert!((best(1.0 - 1e-12).0 - 0.5 * (1.0 + SQRT_2)).abs() < 1e-5);
    // and it is the best: no capsule of those above does better
    for a in SPINS {
        // split far out, both flashes can miss the hole, and all of it comes back
        let most = best(a).0.max(1.0);
        assert!(
            capsules(a)
                .iter()
                .all(|c| c.outcome().unwrap()[0] <= most + 1e-9),
            "{a}"
        );
    }
}

/// The horizon never shrinks: not in one flash, by the first law, nor for a whole throw of the game at once.
#[test]
fn the_horizon_never_shrinks() {
    let (mut least, mut n) = (f64::MAX, 0);
    for i in 0..100 {
        let a = if i == 99 { 0.998 } else { 0.01 * i as f64 };
        let hole = Hole { mass: 1.0, spin: a };
        let turns = kerr::irreducible_mass(1.0, a);
        assert!((hole.locked() - turns).abs() < 1e-14);
        for c in capsules(a) {
            let flashes = c.split().unwrap();
            for f in flashes.iter().filter(|f| !f.escapes(a, c.r)) {
                // δM ≥ Ω δJ for whatever falls in
                assert!(f.energy >= horizon(a) * f.momentum - 1e-12, "{c:?} {f:?}");
            }
            for share in [0.01, 0.05, 0.08] {
                let [back, e, l] = c.outcome().unwrap();
                assert!((back + e - 1.0).abs() < 1e-12, "{c:?}");
                let grown = hole.after(share, e, l).locked() / hole.locked() - 1.0;
                if e == 0.0 && l == 0.0 {
                    assert!(grown.abs() < 1e-14); // both went by
                    continue;
                }
                least = least.min(grown / share);
                assert!(grown > 0.0, "{c:?} {share}: {grown}");
                n += 1;
            }
        }
    }
    println!("{n} throws, the least growth a share {least}");
}
fn horizon(a: f64) -> f64 {
    a / (2.0 * KerrNewman::kerr(1.0, a).horizons().0)
}

/// Light aimed just so that it winds up on the circle where light goes round never gets away, from outside or from inside. With
/// a = 9/16 that circle is at r = 9/4 and b = 63/16, all of them exact in binary.
#[test]
fn light_that_goes_round_for_ever_does_not_get_away() {
    let a = 0.5625;
    let flash = |by: f64, out: f64| Flash {
        energy: 1.0,
        momentum: 3.9375 * by,
        out,
    };
    assert!((KerrNewman::kerr(1.0, a).photon_orbit_kerr(true) - 2.25).abs() < 1e-14);
    assert!(!flash(1.0, -1.0).escapes(a, 4.0) && !flash(1.0, 1.0).escapes(a, 2.0));
    assert!(flash(1.0 + 1e-12, -1.0).escapes(a, 4.0) && !flash(1.0 - 1e-12, -1.0).escapes(a, 4.0));
    assert!(!flash(1.0 + 1e-12, 1.0).escapes(a, 2.0) && flash(1.0 - 1e-12, 1.0).escapes(a, 2.0));
}

/// The limit: from the most spin there can be 1 − 1/√2 comes out, and a player who makes no mistake stays well under it.
#[test]
fn the_limit_of_all_of_it() {
    assert!((1.0 - irreducible(1.0) - (1.0 - FRAC_1_SQRT_2)).abs() < 1e-15);
    let first = Hole {
        mass: 1.0,
        spin: 0.998,
    };
    let limit = 1.0 - first.locked();
    assert!((limit - 0.271).abs() < 1e-3, "{limit}");
    let (mut hole, mut throws) = (first, 0);
    loop {
        let (back, r) = best(hole.spin);
        if back <= 1.0 {
            break;
        }
        let c = Capsule {
            a: hole.spin,
            l: brink(hole.spin).0,
            r: r * (1.0 + 1e-9),
            out: false,
        };
        let [one, two] = c.split().unwrap();
        assert!(one.escapes(c.a, c.r));
        hole = hole.after(0.05, two.energy, two.momentum);
        throws += 1;
    }
    let drawn = 1.0 - hole.mass;
    println!("{throws} throws, {drawn} of its mass, spin {}", hole.spin);
    assert!((0.08..0.09).contains(&drawn) && drawn < limit, "{drawn}");
}

#[test]
fn space_goes_round_with_the_horizon() {
    for a in SPINS {
        let rp = KerrNewman::kerr(1.0, a).horizons().0;
        assert!((dragged(a, rp) - horizon(a)).abs() < 1e-9, "{a}");
        // far out it is Lense and Thirring's 2J/r³
        assert!((dragged(a, 1e4) * 1e12 - 2.0 * a).abs() < 1e-3);
    }
}
