//! The gas of two labs, its place, its shift and its light, against GRKit's closed form for discs (`grkit-render`) and its general integrator.

use grkit_methods::coalescence::{flow, Came, Coalescence, Eye, MARGIN};
use grkit_methods::gas::{roche, Gas, Lit, GAP, SIGMAS, WIDE};
use grkit_metric::metric::{geodesic_rhs_jet, Metric};
use grkit_metric::ode::{integrate, Options, Stop};
use grkit_render::kerr::disc::Path;
use grkit_render::kerr::ray::{Hole, Station};
use grkit_render::shift::{g_stationary, isco, keplerian, Camera, Frame, KerrPoint, Stationary};
use grkit_schwarzschild::Schwarzschild;
use grkit_web::gas::{
    between, clumped, clumps, round_one, Chosen, Painted, BASE, CLUMPY, DEPTH, SMOOTH,
};
use grkit_web::lens::{self, DEEP_WAY, ROUND};
use grkit_web::merger;
use std::f64::consts::PI;

fn random(seed: &mut u64) -> f64 {
    *seed = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    (*seed >> 11) as f64 / (1u64 << 53) as f64
}
const ROWS: usize = 512;
const COLUMNS: usize = 768;

/// `1/r` out of the table, as the shader has it.
fn read(e: &lens::Eye, table: &[f64], theta: f64, phi: f64) -> f64 {
    let edge = e.edge();
    let last = (ROWS - 1) as f64;
    let row = if theta < edge {
        libm::log((edge - theta) / edge) / DEEP_WAY * last
    } else {
        ROWS as f64 + (1.0 - libm::log((theta - edge) / (PI - edge)) / DEEP_WAY) * last
    };
    let top = if theta < edge { ROWS - 2 } else { 2 * ROWS - 2 };
    let i = (row.max(if theta < edge { 0.0 } else { ROWS as f64 }) as usize).min(top);
    let s = (row - i as f64).clamp(0.0, 1.0);
    let v = phi / ROUND * (COLUMNS - 1) as f64;
    let j = (v as usize).min(COLUMNS - 2);
    let t = v - j as f64;
    let at = |i: usize, j: usize| table[i * COLUMNS + j];
    let w = (at(i, j) * (1.0 - t) + at(i, j + 1) * t) * (1.0 - s)
        + (at(i + 1, j) * (1.0 - t) + at(i + 1, j + 1) * t) * s;
    w / libm::sin(theta)
}

/// The rows themselves, by the closed form for the azimuth between two radii.
#[test]
fn the_ways_are_those_of_the_closed_form() {
    let hole = Schwarzschild::new(1.0);
    let mut worst = 0.0f64;
    for r in [8.0, 40.0, 120.0] {
        let e = lens::Eye::new(r).unwrap();
        let table = e.ways(64, COLUMNS);
        for i in 1..127 {
            let theta = e.theta_way(i, 64);
            if (theta - PI / 2.0).abs() < 1e-6 {
                continue;
            }
            let b = hole.impact_parameter(r, theta.sin());
            let turns = theta > e.edge() && theta < PI / 2.0;
            let half = if turns {
                hole.sweep_from_periapsis(b, r)
            } else {
                0.0
            };
            for j in (1..COLUMNS).step_by(7) {
                let phi = ROUND * j as f64 / (COLUMNS - 1) as f64;
                let u = table[i * COLUMNS + j] / theta.sin();
                if !(1.0 / 200.0..0.45).contains(&u) {
                    continue;
                }
                // after the way has left for the sky, and after the horizon, the table is not a way any more
                let gone = if theta > e.edge() {
                    PI - e.beta(theta)
                } else {
                    hole.sweep_between(b, 2.0, r)
                };
                if phi >= gone {
                    continue;
                }
                let known = if turns {
                    let leg = hole.sweep_from_periapsis(b, 1.0 / u);
                    if phi < half {
                        half - leg
                    } else {
                        half + leg
                    }
                } else {
                    hole.sweep_between(b, 1.0 / u, r)
                };
                if known.is_nan() {
                    continue; // at the turning point itself, by rounding
                }
                // as an error of 1/r, which at a turning point does not change with φ
                let slope = (1.0 / (b * b) - u * u * (1.0 - 2.0 * u)).max(0.0).sqrt();
                let near = 10.0 * (1.0 / libm::sqrt(27.0) - 1.0 / b).abs().max(1e-4);
                worst = worst.max((phi - known).abs() * slope * near.min(1.0));
            }
        }
    }
    println!("ways against the closed form: {worst:.1e} in 1/r, less close to the shadow's edge");
    assert!(worst < 1e-10);
}

/// What the shader reads, against GRKit's closed form for the disc of a spinning hole without spin: every crossing of a ray with a disc, and its shift.
#[test]
fn the_lens_s_disc_is_the_kit_s() {
    let hole = Hole::new(0.0);
    let (to, n) = (14.0, 128);
    let mut seed = 3;
    for far in [8.0, 15.0, 40.0, 120.0] {
        let e = lens::Eye::new(far).unwrap();
        let table = e.ways(ROWS, COLUMNS);
        let rows = round_one(far, 6.0, to, n);
        let (mut off, mut shift, mut orders) = (vec![], 0.0f64, [0; 3]);
        while off.len() < 4000 {
            // an eye above the disc, `tilt` from its axis; `across` is where the ray goes past the hole
            let tilt = 0.02 + 1.55 * random(&mut seed);
            let turn = 2.0 * PI * random(&mut seed);
            let theta = if random(&mut seed) < 0.3 {
                e.edge() * (1.0 + (random(&mut seed) - 0.5) * 0.02)
            } else {
                (22.0 / far).min(2.0) * random(&mut seed)
            };
            let st = Station::new(&hole, far, tilt);
            // in the eye's frame r, θ, φ: inwards, and across
            let d = [
                -theta.cos(),
                theta.sin() * turn.cos(),
                theta.sin() * turn.sin(),
            ];
            let Some(path) = Path::new(&hole, &st, d) else {
                continue;
            };
            // the axis seen along the way to the hole and along `across`
            let (up, side) = (tilt.cos(), -tilt.sin() * turn.cos());
            // P(φ) = r (cos φ e_r + sin φ across): in the plane where its part along the axis is nothing
            let first = (-up).atan2(side).rem_euclid(PI);
            for k in 0..3u32 {
                let phi = first + PI * k as f64;
                let Some(tau) = path.crossing(k) else {
                    continue;
                };
                let known = path.r_at(tau);
                if !(6.0..=to).contains(&known) {
                    continue;
                }
                let seen = 1.0 / read(&e, &table, theta, phi);
                off.push((seen - known).abs());
                orders[k as usize] += 1;
                // the shift, out of the other table
                let q = (6.0 / seen.clamp(6.0, to)).sqrt();
                let low = (6.0 / to).sqrt();
                let u = (q - low) / (1.0 - low) * (n - 1) as f64;
                let i = (u as usize).min(n - 2);
                let of = |m: usize| rows[i][m] + (rows[i + 1][m] - rows[i][m]) * (u - i as f64);
                // light comes the other way: its turning sense about the axis
                let along = -tilt.sin() * turn.sin();
                let g = 1.0 / (of(1) - of(2) * theta.sin() * along);
                let camera =
                    Camera::new(KerrPoint::new(0.0, far, tilt), Frame::Static, [0.0; 3]).unwrap();
                let px = camera.pixel(d);
                let truth = camera.g(&px, path.lambda, &keplerian(0.0, known).unwrap());
                shift = shift.max((g / truth - 1.0).abs());
            }
        }
        off.sort_by(f64::total_cmp);
        let part = |s: f64| off[((off.len() - 1) as f64 * s) as usize];
        println!("eye at {far}: radius within {:.1e} for half, {:.1e} for 99%, {:.1e} at worst, of {orders:?} crossings; shift within {shift:.1e}", part(0.5), part(0.99), part(1.0));
        assert!(part(0.99) < 3e-3 && part(1.0) < 0.05 && shift < 2e-3);
        assert!(orders.iter().all(|&n| n > 20));
    }
}

/// `E`, `L` and `p_θ` of a ray at an eye by a hole of spin `a`, out of its momentum in Cartesian Kerr and Schild coordinates.
fn constants(eye: &Eye, n: &[f64; 3], c: &Coalescence, a: f64) -> ([f64; 3], f64, f64) {
    let p: [f64; 3] = core::array::from_fn(|i| {
        eye.lower[0][i] - (0..3).map(|k| n[k] * eye.lower[k + 1][i]).sum::<f64>()
    });
    let (_, _, pt) = flow(&c.two(eye.t), &eye.at, &p);
    let [x, y, z] = eye.at;
    let e = x * x + y * y + z * z - a * a;
    let r = (0.5 * (e + (e * e + 4.0 * a * a * z * z).sqrt())).sqrt();
    let theta = (z / r).acos();
    let along = (x * p[0] + y * p[1]) / theta.tan() - r * theta.sin() * p[2];
    ([-pt, x * p[1] - y * p[0], along], r, theta)
}

/// After the merger the metric is Kerr's, so a disc that is put round the last hole has to lie where the kit's closed form has it, and be as much shifted. The lab has
/// no such disc: this is for the rays, their crossings and the shift.
#[test]
fn a_disc_round_the_last_hole_is_the_kit_s() {
    let c = Coalescence::new(1.5, 0.7, 0.6, 6.0, 90.0).unwrap();
    let (m, a) = (c.model.mass, c.model.chi * c.model.mass);
    let chi = c.model.chi;
    let none = [1e9, 1e9];
    let gas = Gas {
        inner: none,
        share: [0.0; 2],
        ring: [3.5, 20.0],
        lean: [1.0, 0.0],
    };
    let hole = Hole::new(chi);
    let (mut n, mut wrong, mut orders) = (0, 0, [0; 3]);
    let (mut off, mut shift) = (vec![], vec![]);
    for (far, tilt) in [(40.0, 1.25), (25.0, 0.5), (90.0, 1.5)] {
        let eye = c.eye(far, tilt, 0.3, Coalescence::arrives(85.0, far));
        let (w, h) = (60, 40);
        for i in 0..w * h {
            let (u, v) = (
                ((i % w) as f64 + 0.5) / w as f64 - 0.5,
                ((i / w) as f64 + 0.5) / h as f64 - 0.5,
            );
            let wide = 50.0 / far;
            let d: [f64; 3] = core::array::from_fn(|k| {
                eye.axes[0][k] + wide * u * eye.axes[1][k] + 0.66 * wide * v * eye.axes[2][k]
            });
            let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            let d = d.map(|v| v / l);
            let ([energy, l, q], r, theta) = constants(&eye, &d, &c, a);
            // the same ray for the closed form, whose unit is the hole's mass and whose directions are where one looks
            let st = Station::new(&hole, r / m, theta);
            let (lambda, qth) = (l / energy / m, q / energy / m);
            let e = st.alpha() / (1.0 - st.omega() * lambda);
            let (dp, dt) = (-lambda * e / st.varpi(), -qth * e / st.sig().sqrt());
            let dr = -(1.0 - dp * dp - dt * dt).max(0.0).sqrt();
            let Some(path) = Path::new(&hole, &st, [dr, dt, dp]) else {
                continue;
            };
            let mut known = None;
            for k in 0..3 {
                let Some(tau) = path.crossing(k) else { break };
                let r = path.r_at(tau) * m;
                let flat = (r * r + a * a).sqrt();
                if (gas.ring[0]..=gas.ring[1]).contains(&flat) {
                    known = Some((k, r, flat));
                    break;
                }
            }
            n += 1;
            match (c.trace_gas(&eye, &d, 0.1, &gas), known) {
                (Came::Gas(it), Some((k, r, flat))) => {
                    off.push((it.r - flat).abs());
                    orders[k as usize] += 1;
                    let emit = Stationary::at(
                        &KerrPoint::new(chi, r / m, PI / 2.0),
                        m / (flat * flat.sqrt()),
                    )
                    .unwrap();
                    let obs = Stationary::static_at(&KerrPoint::new(chi, st.r, theta)).unwrap();
                    let g = g_stationary(&obs, &emit, lambda);
                    shift.push((it.g / g - 1.0).abs());
                }
                (Came::Sky(_) | Came::Hole, None) => {}
                _ => wrong += 1,
            }
        }
    }
    off.sort_by(f64::total_cmp);
    shift.sort_by(f64::total_cmp);
    let part = |v: &[f64], s: f64| v[((v.len() - 1) as f64 * s) as usize];
    println!(
        "{} of {n} rays end on it, by order {orders:?}; radius within {:.1e} for half and {:.1e} for 99%, shift {:.1e} and {:.1e}; {wrong} end elsewhere",
        off.len(), part(&off, 0.5), part(&off, 0.99), part(&shift, 0.5), part(&shift, 0.99)
    );
    assert!(part(&off, 0.5) < 2e-4 && part(&off, 0.99) < 2e-2);
    assert!(part(&shift, 0.5) < 2e-5 && part(&shift, 0.99) < 2e-3);
    assert!(wrong <= n / 400 && orders[0] > 1000 && orders[1] > 50);
}

/// Gas round two holes, by the general machinery: all ten components and their derivatives, an adaptive stepper, and the shift from two whole four-velocities.
#[test]
fn gas_round_two_holes_by_the_general_integrator() {
    for (q, one, two, lean) in [
        (1.0, 0.0, 0.0, 0.0),
        (3.0, 0.7, -0.5, 0.0),
        (1.0, 0.0, 0.0, 0.9),
        (1.5, 0.6, 0.3, 2.3),
    ] {
        let c = Coalescence::new(q, one, two, 8.0, 80.0).unwrap();
        let gas = Gas::sized(&c, 1.0, WIDE, lean);
        let (mut off, mut shift, mut which, mut wrong, mut n) = (vec![], vec![], [0; 3], 0, 0);
        for t in [c.start + 30.0, -300.0, -60.0, 20.0] {
            let eye = c.eye(40.0, 1.2, 0.4, Coalescence::arrives(t, 40.0));
            let (w, h) = (22, 16);
            for i in 0..w * h {
                let (u, v) = (
                    ((i % w) as f64 + 0.5) / w as f64 - 0.5,
                    ((i / w) as f64 + 0.5) / h as f64 - 0.5,
                );
                let d: [f64; 3] = core::array::from_fn(|k| {
                    eye.axes[0][k] + 0.7 * u * eye.axes[1][k] - 0.5 * v * eye.axes[2][k]
                });
                let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                let d = d.map(|v| v / l);
                n += 1;
                let mine = c.trace_gas(&eye, &d, 0.15, &gas);
                let truth = reference(&c, &gas, &eye, &d);
                match (mine, truth) {
                    (Came::Gas(it), Some((k, r, g))) if k == it.which => {
                        off.push((it.r - r).abs());
                        shift.push((it.g / g - 1.0).abs());
                        which[k] += 1;
                    }
                    (Came::Sky(_) | Came::Hole, None) => {}
                    _ => wrong += 1,
                }
            }
        }
        off.sort_by(f64::total_cmp);
        shift.sort_by(f64::total_cmp);
        let part = |v: &[f64], s: f64| v[((v.len() - 1) as f64 * s) as usize];
        println!("{q}, inclined by {lean}: {which:?} of {n} rays on the discs and the ring; radius within {:.1e} for half, {:.1e} for 95%; shift {:.1e}, {:.1e}; {wrong} end elsewhere",
            part(&off, 0.5), part(&off, 0.95), part(&shift, 0.5), part(&shift, 0.95));
        assert!(part(&off, 0.5) < 1e-3 && part(&off, 0.95) < 3e-2);
        assert!(part(&shift, 0.5) < 1e-4 && part(&shift, 0.95) < 5e-3);
        assert!(wrong <= n / 100 && which[0] + which[1] > 2 && which[2] > 40);
    }
}
/// Which gas a ray meets first, where and with which shift.
fn reference(c: &Coalescence, gas: &Gas, eye: &Eye, n: &[f64; 3]) -> Option<(usize, f64, f64)> {
    let p: [f64; 3] = core::array::from_fn(|i| {
        eye.lower[0][i] - (0..3).map(|k| n[k] * eye.lower[k + 1][i]).sum::<f64>()
    });
    let (_, _, pt) = flow(&c.two(eye.t), &eye.at, &p);
    let mut y = [eye.t, eye.at[0], eye.at[1], eye.at[2], pt, p[0], p[1], p[2]];
    // heights over the planes of the three, written apart: a boost along the hole's way, and then the axis of the gas
    let heights = |y: &[f64; 8]| -> [f64; 3] {
        let two = c.two(y[0]);
        let axis = [0.0, -gas.lean[1], gas.lean[0]];
        core::array::from_fn(|k| {
            let (at, v) = if k < 2 {
                (two.at[k], two.v[k])
            } else {
                ([0.0; 2], [0.0; 2])
            };
            let d = [y[1] - at[0], y[2] - at[1], y[3]];
            let fast = v[0].hypot(v[1]);
            let along = if fast > 0.0 {
                (d[0] * v[0] + d[1] * v[1]) / fast
            } else {
                0.0
            };
            let longer = along * (1.0 / (1.0 - fast * fast).sqrt() - 1.0);
            let on = |i: usize| if fast > 0.0 { v[i] / fast } else { 0.0 };
            axis[1] * (d[1] + longer * on(1)) + axis[2] * d[2]
        })
    };
    let mut sides = heights(&y).map(f64::signum);
    for _ in 0..12 {
        let before = std::cell::Cell::new(y);
        // first by long steps, then once more from the last point before the plane by short ones
        let way = |from: [f64; 8], h_max: f64| {
            integrate(
                |y| geodesic_rhs_jet(c, y),
                from,
                -1e6,
                Options {
                    rtol: 1e-9,
                    atol: 1e-11,
                    h0: 0.5 * h_max,
                    h_max,
                    max_steps: 40_000,
                },
                |y| {
                    let (two, edge) = (c.two(y[0]), c.catches(y[0]));
                    let near = (0..2).any(|k| {
                        let d = [y[1] - two.at[k][0], y[2] - two.at[k][1], y[3]];
                        d.iter().map(|v| v * v).sum::<f64>().sqrt() < edge[k] / MARGIN * 1.02
                    });
                    let h = heights(y);
                    if (0..3).any(|k| h[k] * sides[k] < 0.0) {
                        Some(1)
                    } else if near || y[0] < eye.t - 300.0 || y[1].hypot(y[2]).hypot(y[3]) > 150.0 {
                        Some(2)
                    } else {
                        None
                    }
                },
                |_, y| {
                    let h = heights(y);
                    if (0..3).all(|k| h[k] * sides[k] > 0.0) {
                        before.set(*y)
                    }
                },
            )
        };
        if way(y, 6.0).stop != Stop::Event(1) {
            return None;
        }
        let out = way(before.get(), 0.02);
        if out.stop != Stop::Event(1) {
            return None;
        }
        // back onto the plane that it went through, along the ray. If there were two, the further one is met again at the next turn
        let h = heights(&out.y);
        let was = heights(&before.get());
        let plane = (0..3)
            .filter(|&k| h[k] * sides[k] < 0.0)
            .max_by(|&a, &b| (h[a] / was[a]).abs().total_cmp(&(h[b] / was[b]).abs()))
            .unwrap();
        let rate = geodesic_rhs_jet(c, &out.y);
        let along = |s: f64| -> [f64; 8] { core::array::from_fn(|i| out.y[i] + s * rate[i]) };
        let mut s = 0.0;
        for _ in 0..4 {
            let (a, b) = (heights(&along(s))[plane], heights(&along(s + 1e-4))[plane]);
            s -= a * 1e-4 / (b - a);
        }
        let on = along(s);
        let two = c.two(on[0]);
        let met = gas.at(&two, [on[1], on[2], on[3]]);
        // in the orbit's plane all three are one, and else near a hole only its own counts
        if let Some((k, r, _, _, v)) = met.filter(|it| gas.lean[1] == 0.0 || it.0 == plane) {
            let g = c.components(&[on[0], on[1], on[2], on[3]]);
            let u = [1.0, v[0], v[1], v[2]];
            let norm: f64 = (0..16).map(|i| g[i / 4][i % 4] * u[i / 4] * u[i % 4]).sum();
            let seen: f64 = (0..4).map(|i| on[4 + i] * u[i]).sum();
            return Some((k, r, -(-norm).sqrt() / seen));
        }
        y = out.y;
        for (k, side) in sides.iter_mut().enumerate() {
            if gas.lean[1] == 0.0 || k == plane {
                *side = -*side;
            }
        }
        // a second plane that lies behind too is met by going back to before it
        if (0..3).any(|k| heights(&y)[k] * sides[k] < 0.0) {
            y = along(s * 0.5);
        }
    }
    None
}

/// Gas with a thickness round two holes, by the general machinery once more: the equation of transfer goes along with the ray through an adaptive stepper, with the
/// frequency that the gas has for the light from two whole four-velocities, and with the density and the warmth written out again.
#[test]
fn gas_with_a_thickness_by_the_general_integrator() {
    for (q, one, two, high, lean) in [
        (1.0, 0.0, 0.0, 0.1, 0.0),
        (3.0, 0.7, -0.5, 0.25, 0.0),
        (1.5, 0.6, 0.3, 0.1, 1.1),
    ] {
        let c = Coalescence::new(q, one, two, 8.0, 80.0).unwrap();
        let usual = Chosen::USUAL;
        let it = Painted::as_chosen(&c, Chosen { lean, ..usual });
        let (mut light, mut through, mut on) = (vec![], vec![], 0);
        for (t, far) in [(c.start + 30.0, 40.0), (-300.0, 90.0), (20.0, 90.0)] {
            let eye = c.eye(far, 1.3, 0.4, Coalescence::arrives(t, far));
            let (w, h) = (12, 8);
            // the steps of the card, and not finer ones
            let all = merger::through(&c, &eye, w, h, 0.34, 0.2, &it, high, true);
            for (i, (end, mine)) in all.iter().enumerate() {
                let by = 2.0 * 0.34 / h as f64;
                let x = by * ((i % w) as f64 + 0.5 - 0.5 * w as f64);
                let y = by * (0.5 * h as f64 - (i / w) as f64 - 0.5);
                let d: [f64; 3] = core::array::from_fn(|k| {
                    eye.axes[0][k] + x * eye.axes[1][k] + y * eye.axes[2][k]
                });
                let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                let [lit, warm, clear] = gathered(&c, &it, high, &eye, &d.map(|v| v / l));
                if clear > 0.999 && mine[2] > 0.999 {
                    continue;
                }
                on += 1;
                light.push((mine[0] - lit).abs());
                light.push((mine[1] - warm).abs());
                // what it ends on is not seen any more once next to nothing is let through
                if !(matches!(end, Came::Hole) && mine[2] < 0.01) {
                    through.push((mine[2] - clear).abs());
                }
            }
        }
        light.sort_by(f64::total_cmp);
        through.sort_by(f64::total_cmp);
        let part = |v: &[f64], s: f64| v[((v.len() - 1) as f64 * s) as usize];
        println!("{q}, inclined by {lean}: {on} rays through gas; light within {:.1e} for half, {:.1e} for 95%; what is let through {:.1e}, {:.1e}", part(&light, 0.5), part(&light, 0.95), part(&through, 0.5), part(&through, 0.95));
        assert!(part(&light, 0.5) < 1e-3 && part(&light, 0.95) < 2e-2);
        assert!(part(&through, 0.5) < 5e-3 && part(&through, 0.95) < 5e-2);
        assert!(on > 100);
    }
}
/// Light, the same times its warmth and what is let through, of all gas in the way of a ray.
fn gathered(c: &Coalescence, it: &Painted, high: f64, eye: &Eye, n: &[f64; 3]) -> [f64; 3] {
    let p: [f64; 3] = core::array::from_fn(|i| {
        eye.lower[0][i] - (0..3).map(|k| n[k] * eye.lower[k + 1][i]).sum::<f64>()
    });
    let (_, _, pt) = flow(&c.two(eye.t), &eye.at, &p);
    // depth on each unit of the ray's parameter, and the temperature that is seen
    let of = |y: &[f64]| {
        let two = c.two(y[0]);
        let x = [y[1], y[2], y[3]];
        let Some((k, r, phi, rise, v)) = it.gas.at(&two, x) else {
            return (0.0, 0.0);
        };
        let z = rise / high;
        if z.abs() > 3.0 {
            return (0.0, 0.0);
        }
        let [from, to] = if k == 2 {
            it.gas.ring
        } else {
            let apart = (two.at[1][0] - two.at[0][0]).hypot(two.at[1][1] - two.at[0][1]);
            [it.gas.inner[k], it.gas.share[k] * apart]
        };
        let soft = |a: f64, b: f64| {
            let u = ((r - a) / (b - a)).clamp(0.0, 1.0);
            u * u * (3.0 - 2.0 * u)
        };
        let dense = clumped(
            &it.clumps[k],
            r * (0.5 * rise).exp(),
            phi + 1.5 * rise,
            y[0],
        );
        let much = soft(from, 1.2 * from) * (1.0 - soft(0.6 * to, to)) * dense.powf(1.5);
        let g = c.components(&[y[0], x[0], x[1], x[2]]);
        let u = [1.0, v[0], v[1], v[2]];
        let norm: f64 = (0..16).map(|i| g[i / 4][i % 4] * u[i / 4] * u[i % 4]).sum();
        let pitch = -(0..4).map(|i| y[4 + i] * u[i]).sum::<f64>() / (-norm).sqrt();
        let fall = (-0.5 * z * z).exp() - (-4.5f64).exp();
        let warm = it.warmth(k, r).sqrt() / pitch;
        // 2.4332… is what the fall sums up to over all z
        (
            much * fall / (2.433_206_910_253_640_7 * high * r) * pitch,
            warm,
        )
    };
    let mut y = [0.0; 11];
    y[..8].copy_from_slice(&[eye.t, eye.at[0], eye.at[1], eye.at[2], pt, p[0], p[1], p[2]]);
    let out = integrate(
        |y| {
            let ray: [f64; 8] = core::array::from_fn(|i| y[i]);
            let way = geodesic_rhs_jet(c, &ray);
            let (depth, warm) = of(y);
            let near = (0..3).map(|i| (y[1 + i] - eye.at[i]).powi(2)).sum::<f64>() < 0.01;
            let depth = if near { 0.0 } else { depth };
            let given = (-y[10]).exp() * depth * warm.powi(4);
            core::array::from_fn(|i| match i {
                0..=7 => way[i],
                // the ray is followed backwards
                8 => -given,
                9 => -given * warm,
                _ => -depth,
            })
        },
        y,
        -1e6,
        Options {
            rtol: 1e-6,
            atol: 1e-7,
            h0: 0.05,
            h_max: 0.5,
            max_steps: 40_000,
        },
        |y| {
            let (two, edge) = (c.two(y[0]), c.catches(y[0]));
            let near = (0..2).any(|k| {
                let d = [y[1] - two.at[k][0], y[2] - two.at[k][1], y[3]];
                d.iter().map(|v| v * v).sum::<f64>().sqrt() < edge[k] / MARGIN * 1.02
            });
            let away = y[1].hypot(y[2]).hypot(y[3]);
            (near || y[0] < eye.t - 400.0 || away > 200.0).then_some(1)
        },
        |_, _| {},
    );
    [out.y[8], out.y[9], (-out.y[10]).exp()]
}

/// Off the plane too the gas has the radius and the height of Boyer and Lindquist, about which a hole that spins has its orbits.
#[test]
fn gas_above_the_plane_has_the_metric_s_radius() {
    let c = Coalescence::new(1.0, 0.85, -0.6, 8.0, 80.0).unwrap();
    let gas = Gas::new(&c);
    let mut two = c.two(c.start);
    two.v = [[0.0; 2]; 2];
    let apart = (two.at[1][0] - two.at[0][0]).hypot(two.at[1][1] - two.at[0][1]);
    for k in 0..2 {
        let a = two.a[k];
        for rise in [0.0, 0.3, 0.7] {
            for r in [1.01 * gas.inner[k], 0.99 * gas.share[k] * apart] {
                let (flat, phi) = (((r * r + a * a) * (1.0 - rise * rise)).sqrt(), 2.0f64);
                let x = [
                    two.at[k][0] + flat * phi.cos(),
                    two.at[k][1] + flat * phi.sin(),
                    r * rise,
                ];
                let (which, seen, turn, height, v) = gas.at(&two, x).unwrap();
                assert_eq!(which, k);
                assert!((seen / r - 1.0).abs() < 1e-12 && (height - rise).abs() < 1e-12);
                assert!((turn - phi).abs() < 1e-12);
                let root = two.m[k].sqrt();
                let omega = root / (r * r.sqrt() + a * root);
                assert!((v[0].hypot(v[1]) / (omega * flat) - 1.0).abs() < 1e-12 && v[2] == 0.0);
            }
        }
    }
}

/// Straight through the layer, from above to below, the depth is the one that was asked for.
#[test]
fn the_layer_is_as_deep_as_it_says() {
    let c = Coalescence::new(1.0, 0.0, 0.0, 8.0, 80.0).unwrap();
    let mut it = Painted::new(&c);
    it.clumps = [vec![], vec![], vec![]];
    let [from, to] = it.gas.ring;
    let r = 1.2 * from;
    assert!(r < 0.6 * to + 1e-9, "where nothing is thinned out");
    for high in [0.05, 0.2] {
        let mut sum = [0.0, 0.0, 1.0];
        let n = 1000;
        for i in 0..n {
            let rise = SIGMAS * high * (2.0 * (i as f64 + 0.5) / n as f64 - 1.0);
            let lit = Lit {
                which: 2,
                r,
                phi: 0.0,
                rise,
                outer: to,
                t: 0.0,
                g: 1.0,
            };
            it.gather(
                &lit,
                2.0 * SIGMAS * high * r / n as f64,
                high,
                true,
                &mut sum,
            );
        }
        // without clumps there is the least of them everywhere
        let depth = -libm::log(sum[2]);
        assert!(
            (depth / (DEPTH * BASE.powf(CLUMPY)) - 1.0).abs() < 1e-4,
            "{depth}"
        );
        // all of the gas is as warm here, so what is swallowed of a light is given out of the gas's own
        let warm = it.warmth(2, r).powi(2);
        assert!((sum[0] / (warm * (1.0 - sum[2])) - 1.0).abs() < 1e-12);
    }
}

#[test]
fn where_there_is_gas() {
    // Eggleton's own table: the lobe over the separation for mass ratios of 1, 10 and 0.1
    for (q, known) in [(1.0, 0.3799), (10.0, 0.5803), (0.1, 0.2054)] {
        assert!((roche(q) / known - 1.0).abs() < 0.015, "{q}: {}", roche(q));
    }
    let c = Coalescence::new(1.0, 0.0, 0.0, 8.0, 80.0).unwrap();
    let gas = Gas::new(&c);
    assert!(
        (gas.inner[0] - 3.0).abs() < 1e-12,
        "six times half the mass"
    );
    println!(
        "small discs of equal holes are gone at {:.2} M",
        gas.gone(0)
    );
    assert!((gas.gone(0) / 8.7 - 1.0).abs() < 0.03, "as in simulations");
    let ([x, y], _) = c.separation(c.start);
    assert!((gas.ring[0] - GAP * x.hypot(y)).abs() < 1e-12);
    // with the orbit's sense the discs live longer, against it shorter
    let spun = |chi: f64| Gas::new(&Coalescence::new(1.0, chi, chi, 8.0, 80.0).unwrap()).gone(0);
    assert!(spun(0.8) < 5.0 && spun(-0.8) > 12.0);
    assert!(
        (Gas::new(&Coalescence::new(1.0, -0.8, 0.0, 8.0, 80.0).unwrap()).inner[0]
            - 0.5 * isco(-0.8))
        .abs()
            < 1e-9
    );
    // none is left round the holes once they have drawn together, and the ring is still there
    let two = c.two(-10.0);
    for k in 0..400 {
        let (r, f) = (0.05 * k as f64, 0.1 * k as f64);
        assert!(gas.at(&two, [r * f.cos(), r * f.sin(), 0.0]).is_none());
    }
    assert_eq!(gas.at(&two, [0.0, 1.5 * gas.ring[0], 0.0]).unwrap().0, 2);
}

#[test]
fn how_it_glows() {
    let c = Coalescence::new(2.0, 0.5, 0.0, 8.0, 80.0).unwrap();
    let it = Painted::new(&c);
    let all: Vec<f64> = (0..3).flat_map(|k| it.table(k, 400)).collect();
    let top = all.iter().cloned().fold(0.0, f64::max);
    assert!((top - 1.0).abs() < 2e-3 && all.iter().all(|v| *v >= 0.0));
    assert!(
        it.table(0, 400)[399] < 1e-6,
        "dark at the last stable orbit"
    );
    // far out a disc's flux is 3GMṀ/8πr³ whatever its hole does, so the two laws meet
    let r = 4e6;
    let big = 3.0 / (8.0 * PI * r * r * r);
    let small = grkit_render::shift::page_thorne(0.5, r);
    assert!((small / big - 1.0).abs() < 0.005);
    // the clumps: as bright again after one round, and the light never goes out
    let round = |r: f64| 1.0 / (r * r.sqrt());
    let some = clumps(5, 6.0, 14.0, round);
    let [l, phi, omega, bright] = some[9];
    let once = clumped(&some[9..10], l.exp(), phi, 0.0);
    assert!((once - BASE - bright).abs() < 1e-12);
    assert!((clumped(&some[9..10], l.exp(), phi, 2.0 * PI / omega) - once).abs() < 1e-9);
    assert!((omega * l.exp().powf(1.5) - 1.0).abs() < 1e-12);
}

/// What the labs let one choose of the gas, and that it is the usual gas as long as nobody does.
#[test]
fn gas_as_it_is_chosen() {
    // a disc that begins further out is the same one with its inner part gone, lit against the hottest gas that is left
    let (far, to) = (40.0, 30.0);
    let (all, cut) = (round_one(far, 6.0, to, 400), round_one(far, 12.0, to, 400));
    let at = |rows: &[[f64; 4]], from: f64, r: f64| {
        let low = libm::sqrt(from / to);
        let u = (libm::sqrt(from / r) - low) / (1.0 - low) * 399.0;
        let i = (u as usize).min(398);
        [0, 1, 2, 3].map(|k| rows[i][k] + (rows[i + 1][k] - rows[i][k]) * (u - i as f64))
    };
    let top = at(&all, 6.0, 12.0)[0];
    for r in [12.5, 15.0, 20.0, 29.0] {
        let (one, other) = (at(&all, 6.0, r), at(&cut, 12.0, r));
        assert!((one[0] / top / other[0] - 1.0).abs() < 1e-4);
        assert!((1..4).all(|k| (one[k] / other[k] - 1.0).abs() < 1e-3));
    }
    assert!(
        (cut[399][0] - 1.0).abs() < 1e-9,
        "the hottest gas is at its inner edge"
    );

    let c = Coalescence::new(2.0, 0.3, 0.0, 8.0, 80.0).unwrap();
    let usual = Painted::new(&c);
    let same = Painted::as_chosen(&c, Chosen::USUAL);
    assert_eq!((usual.gas, usual.low), (same.gas, same.low));
    assert_eq!(usual.clumps, same.clumps);
    assert!((between(1.0) - BASE).abs() < 1e-15 && between(0.0) == SMOOTH);
    // half of the room, a wider ring, and never more room than the tides leave
    let other = Painted::as_chosen(
        &c,
        Chosen {
            room: 0.5,
            wide: 3.0,
            ..Chosen::USUAL
        },
    );
    for k in 0..2 {
        assert!((other.gas.share[k] / usual.gas.share[k] - 0.5).abs() < 1e-12);
        assert_eq!(other.gas.inner[k], usual.gas.inner[k]);
    }
    assert_eq!(other.gas.ring[0], usual.gas.ring[0]);
    assert!((other.gas.ring[1] / other.gas.ring[0] - 3.0).abs() < 1e-12);
    // only the ring: nothing near the holes, and the ring is the hottest gas there is
    let two = c.two(c.start);
    let beside = [two.at[0][0] + 1.3 * usual.gas.inner[0], two.at[0][1], 0.0];
    let out = [0.0, 1.5 * usual.gas.ring[0], 0.0];
    let ring = Painted::as_chosen(
        &c,
        Chosen {
            there: [false, true],
            ..Chosen::USUAL
        },
    );
    let small = Painted::as_chosen(
        &c,
        Chosen {
            there: [true, false],
            ..Chosen::USUAL
        },
    );
    let met = |it: &Painted, x| it.gas.at(&two, x).map(|g| g.0);
    assert_eq!((met(&usual, beside), met(&usual, out)), (Some(0), Some(2)));
    assert_eq!((met(&ring, beside), met(&ring, out)), (None, Some(2)));
    assert_eq!((met(&small, beside), met(&small, out)), (Some(0), None));
    assert!((ring.warmth(2, ring.gas.ring[0]) - 1.0).abs() < 1e-12);
    assert_eq!(
        small.warmth(0, 3.0 * small.gas.inner[0]),
        usual.warmth(0, 3.0 * small.gas.inner[0])
    );
    // smooth gas is as bright everywhere, and gas twice as dense swallows twice as much
    let smooth = Painted::as_chosen(
        &c,
        Chosen {
            clumpy: 0.0,
            ..Chosen::USUAL
        },
    );
    let dense = Painted::as_chosen(
        &c,
        Chosen {
            clumpy: 0.0,
            depth: 2.0 * DEPTH,
            ..Chosen::USUAL
        },
    );
    let r = 1.3 * usual.gas.ring[0];
    let passes = |it: &Painted, phi: f64| {
        let lit = Lit {
            which: 2,
            r,
            phi,
            rise: 0.02,
            outer: it.gas.ring[1],
            t: 0.0,
            g: 0.9,
        };
        let mut sum = [0.0, 0.0, 1.0];
        it.gather(&lit, 0.3, 0.1, true, &mut sum);
        -libm::log(sum[2])
    };
    assert!((passes(&smooth, 0.3) / passes(&smooth, 2.0) - 1.0).abs() < 1e-12);
    assert!((passes(&dense, 0.3) / passes(&smooth, 0.3) - 2.0).abs() < 1e-12);
}

/// Gas that is inclined goes round in its own plane, as somebody at rest beside its hole sees it, and its last orbit lies between those with the spin and against it.
#[test]
fn inclined_gas_goes_round_in_its_own_plane() {
    let c = Coalescence::new(1.0, 0.7, -0.5, 8.0, 80.0).unwrap();
    let lean = 0.8f64;
    let axis = [0.0, -lean.sin(), lean.cos()];
    let gas = Gas::sized(&c, 1.0, WIDE, lean);
    let mut two = c.two(c.start);
    two.v = [[0.0; 2]; 2];
    let apart = (two.at[1][0] - two.at[0][0]).hypot(two.at[1][1] - two.at[0][1]);
    for k in 0..3 {
        let (at, r) = if k < 2 {
            (two.at[k], 0.5 * (gas.inner[k] + gas.share[k] * apart))
        } else {
            ([0.0; 2], 1.3 * gas.ring[0])
        };
        for phi in [0.0, 1.0, 2.5, 4.0f64] {
            // along the line in which both planes meet, and up the slope
            let (x, y) = (r * phi.cos(), r * phi.sin());
            let d = [x, y * lean.cos(), y * lean.sin()];
            let (which, seen, turn, rise, v) =
                gas.at(&two, [at[0] + d[0], at[1] + d[1], d[2]]).unwrap();
            assert_eq!(which, k);
            assert!(rise.abs() < 1e-12 && (seen / r - 1.0).abs() < 0.03);
            assert!((turn.rem_euclid(2.0 * PI) - phi).abs() < 1e-12);
            // v is at right angles to the axis and to the way from the hole, and turns with the right hand about the axis
            let dot = |a: &[f64; 3], b: &[f64; 3]| (0..3).map(|i| a[i] * b[i]).sum::<f64>();
            assert!(dot(&v, &axis).abs() < 1e-12 && dot(&v, &d).abs() < 1e-12);
            let turns = [
                axis[1] * d[2] - axis[2] * d[1],
                axis[2] * d[0] - axis[0] * d[2],
                axis[0] * d[1] - axis[1] * d[0],
            ];
            let omega = dot(&v, &turns) / (r * r);
            let (m, a) = if k < 2 {
                (two.m[k], two.a[k] * lean.cos())
            } else {
                (1.0, 0.0)
            };
            let known = m.sqrt() / (seen * seen.sqrt() + a * m.sqrt());
            assert!((omega / known - 1.0).abs() < 1e-9);
        }
    }
    let inner = |lean: f64| Gas::sized(&c, 1.0, WIDE, lean).inner;
    let (with, across, against) = (inner(0.0), inner(0.5 * PI), inner(PI));
    assert!(with[0] < across[0] && across[0] < against[0]);
    assert!((across[0] - 3.0).abs() < 1e-9, "six times its mass");
    assert!(
        (against[0] - 0.5 * isco(-0.7)).abs() < 1e-9 && (with[0] - 0.5 * isco(0.7)).abs() < 1e-9
    );
}
