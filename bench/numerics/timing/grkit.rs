//! Times the jobs of `PICKS.md` that belong to GRKit. Built against one checkout at a time by `run.py`.

#[path = "common.rs"]
mod common;
use common::*;
use grkit_metric::{circular, KerrNewman};
use grkit_prec::{ell::Ell, Ball, Scalar};
use grkit_render::{
    fan::Sky,
    kerr::{
        disc::Path,
        ray::{trace, Fate, Hole, Station},
        render::KerrCam,
    },
};
use grkit_schwarzschild::Schwarzschild;
fn wide<const W: usize>(g: &mut Rng) {
    let c: Vec<_> = (0..6)
        .map(|_| <Ball<W> as Scalar>::from_f64(g.r(0.01, 0.99)))
        .collect();
    bench(&format!("wide elliptic set-up, {} bits", 32 * W), &c, |m| {
        Ell::new(m)
    });
}
fn main() {
    let mut g = Rng(2);
    let hole = Hole::new(0.9);
    let st = Station::new(&hole, 30.0, 80f64.to_radians());
    let (mut sky, mut cap, mut disc) = (vec![], vec![], vec![]);
    while sky.len() < 1000 || cap.len() < 1000 || disc.len() < 1000 {
        let (t, p) = (g.r(0.01, 0.9), g.r(0.0, 6.28));
        let d = [
            -libm::cos(t),
            libm::sin(t) * libm::cos(p),
            libm::sin(t) * libm::sin(p),
        ];
        if matches!(trace(&hole, &st, d).0, Fate::Sky { .. }) {
            sky.push(d)
        } else {
            cap.push(d)
        }
        if let Some(q) = Path::new(&hole, &st, d) {
            if q.disc_hit(2.5, 25.0, 2).is_some() {
                disc.push(q)
            }
        }
    }
    bench("Kerr ray to the sky", &sky, |d| trace(&hole, &st, *d));
    bench("Kerr disc crossing", &disc, |q| q.disc_hit(2.5, 25.0, 2));
    let s = Schwarzschild::new(1.0);
    let bc = s.critical_impact_parameter();
    for n in [0u32, 1, 4] {
        let im: Vec<_> = (0..200)
            .map(|_| (g.r(6.0, 50.0), g.r(20.0, 1000.0), g.r(0.3, 2.9)))
            .collect();
        bench(&format!("lensed image, order {n}"), &im, |c| {
            s.image(c.0, c.1, c.2, n)
        });
    }
    let k: Vec<_> = (0..20)
        .map(|_| KerrNewman::kerr(1.0, g.r(0.0, 0.95)))
        .collect();
    bench("ISCO, Kerr by the general search", &k, |m| {
        let p = circular::photon_orbit(m, true, m.horizons().0 * 1.0001, 10.0);
        circular::isco(m, true, p * 1.001, 20.0)
    });
    let near = |g: &mut Rng, s: f64| {
        (0..200)
            .map(|_| {
                (
                    bc * (1.0 + s * 10f64.powf(g.r(-12.0, -3.0))),
                    g.r(4.0, 50.0),
                )
            })
            .collect::<Vec<_>>()
    };
    let c = near(&mut g, 1.0);
    bench("light time near the photon sphere, turning", &c, |c| {
        s.time_from_periapsis(c.0, c.1)
    });
    let c = near(&mut g, -1.0);
    bench("light time near the photon sphere, captured", &c, |c| {
        s.time_between(c.0, 2.2, c.1)
    });
    let c: Vec<_> = (0..200).map(|_| (g.r(6.0, 60.0), 0.0)).collect();
    bench("light time, ordinary rays", &c, |c| {
        s.time_from_periapsis(c.0, 100.0)
    });
    wide::<8>(&mut g);
    wide::<16>(&mut g);
    wide::<32>(&mut g);
    let sky = Sky::new();
    let cam = KerrCam {
        a: 0.9,
        r: 30.0,
        theta: 80f64.to_radians(),
        w: 480,
        h: 270,
        fov_deg: 40.0,
        yaw: 0.0,
        pitch: 0.0,
        beta: [0.0; 3],
        ss: 1,
        max_order: 8,
    };
    let mut best = f64::INFINITY;
    for _ in 0..8 {
        best = best.min(cam.render(&sky).seconds)
    }
    println!("Kerr frame 480x270, 1 thread\t{:.1}", best * 1e9);
}
