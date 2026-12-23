//! Times the jobs of `PICKS.md` that belong to SRKit. Built against one checkout at a time by `run.py`.

#[path = "common.rs"]
mod common;
use common::*;
use srkit_core::{
    kepler,
    segment::{Segment, Steered},
    trip::Trip,
    Event, Vec3,
};
fn main() {
    let mut g = Rng(1);
    let mut rides = vec![];
    for _ in 0..2000 {
        let d = libm::exp(g.r(0.0, 10.0));
        let cap = if g.u() < 0.5 {
            f64::INFINITY
        } else {
            1.0 + libm::exp(g.r(-3.0, 4.0))
        };
        let t = Trip::new(d, g.r(0.2, 3.0), cap, (g.u() * 3.0) as u32, g.u() < 0.5).unwrap();
        let e = (
            t.t_end * g.r(-0.3, 1.5),
            d * g.r(-0.4, 1.4),
            d * libm::exp(g.r(-8.0, 0.3)),
            g.u() < 0.5,
        );
        rides.push((t, e));
    }
    bench("light delay, ride", &rides, |(t, e)| {
        t.light_cone_tau(e.0, e.1, e.2, e.3).unwrap()
    });
    let mut st = vec![];
    while st.len() < 1000 {
        let (b, a) = (g.r(0.0, 0.99), g.r(0.0, 3.1));
        let s = Segment::Steered(
            Steered::new(
                0.0,
                1e3,
                Vec3::ZERO,
                Vec3::new(b, 0.0, 0.0),
                Vec3::new(libm::cos(a), libm::sin(a), 0.0),
                g.r(0.2, 2.0),
            )
            .unwrap(),
        );
        let e = Event::new(
            g.r(1.0, 50.0),
            Vec3::new(g.r(-20.0, 20.0), g.r(-20.0, 20.0), g.r(-5.0, 5.0)),
        );
        if s.recv(e, 0.0, 1e3).is_some() {
            st.push((s, e));
        }
    }
    bench("light delay, steered", &st, |(s, e)| s.recv(*e, 0.0, 1e3));
    let k: Vec<_> = (0..4000)
        .map(|_| (g.r(-3.14, 3.14), g.r(0.0, 0.95)))
        .collect();
    bench("Kepler, e < 0.95", &k, |c| {
        kepler::eccentric_anomaly(c.0, c.1)
    });
    let k: Vec<_> = (0..4000)
        .map(|_| {
            let m = 10f64.powf(g.r(-8.0, -1.0));
            (m.powf(1.5) * g.r(0.1, 10.0), 1.0 - m)
        })
        .collect();
    bench("Kepler, near periapsis, 1-e 1e-8..0.1", &k, |c| {
        kepler::eccentric_anomaly(c.0, c.1)
    });
    #[cfg(feature = "new")]
    nbody();
}
#[cfg(feature = "new")]
fn nbody() {
    use core::f64::consts::TAU;
    use srkit_gravity::nbody::{Body, Params, Scheme, System};
    use std::time::Instant;
    let pair = |p: Params, m1: f64, e: f64| {
        let (m2, r) = (1.0 - m1, 1.0 - e);
        let x = Vec3::new(r, 0.0, 0.0);
        let v = Vec3::new(0.0, ((1.0 + e) / r).sqrt(), 0.0);
        System::new(
            p,
            vec![
                Body::new(m1, x * m2, v * m2),
                Body::new(m2, x * -m1, v * -m1),
            ],
        )
    };
    let run = |name: &str,
               p: Params,
               m1: f64,
               e: f64,
               orbits: f64,
               want: Vec3,
               steps: &[usize],
               tols: &[f64]| {
        for &n in steps {
            let mut best = f64::INFINITY;
            let mut off = 0.0;
            for _ in 0..3 {
                let mut s = pair(p, m1, e);
                let k = (n as f64 * orbits) as usize;
                let t = Instant::now();
                s.run(TAU * orbits / k as f64, k, Scheme::Yoshida4);
                best = best.min(t.elapsed().as_secs_f64());
                off = (s.bodies[0].x - want).norm();
            }
            println!(
                "{name}, fixed step, {n} steps an orbit: off {off:.1e}\t{:.1}",
                best / orbits * 1e9
            );
        }
        for &tol in tols {
            let mut best = f64::INFINITY;
            let mut off = 0.0;
            for _ in 0..3 {
                let mut s = pair(p, m1, e);
                let t = Instant::now();
                s.advance(TAU * orbits, tol, u64::MAX).unwrap();
                best = best.min(t.elapsed().as_secs_f64());
                off = (s.bodies[0].x - want).norm();
            }
            println!(
                "{name}, adaptive, tol {tol:e}: off {off:.1e}\t{:.1}",
                best / orbits * 1e9
            );
        }
    };
    for (e, steps) in [(0.2, &[100usize, 1000][..]), (0.9, &[1000, 3000, 30000])] {
        let p = Params::newtonian(1.0, 1e3);
        let s = pair(p, 0.5, e);
        let (x, v) = (s.bodies[0].x - s.bodies[1].x, s.bodies[0].v - s.bodies[1].v);
        let want = srkit_gravity::kepler::propagate(1.0, x, v, TAU * 10.3).x * 0.5;
        run(
            &format!("Newtonian pair e={e}"),
            p,
            0.5,
            e,
            10.3,
            want,
            steps,
            &[1e-6, 1e-9, 1e-12],
        );
    }
    let p = Params::newtonian(1.0, f64::sqrt(250.0)).with_1pn();
    run(
        "1PN pair e=0.6, 100 orbits",
        p,
        0.7,
        0.6,
        100.3,
        Vec3::new(0.42494893772122866, -0.46243378460966833, 0.0),
        &[1000, 10000],
        &[1e-6, 1e-9, 1e-12],
    );
}
