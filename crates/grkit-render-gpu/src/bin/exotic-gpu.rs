//! `exotic-gpu [W H]`: the exotic scenes on the GPU against the `f64` engines, ray by ray, with timings.
//! `--ppm=DIR` also writes both pictures of each scene.
use grkit_exotic::bubble::{optics, Eye, Flight};
use grkit_exotic::camera::{Camera, Lens};
use grkit_exotic::hit::compare;
use grkit_exotic::hole::{closed, Inside, WhiteHole};
use grkit_exotic::paint::{ppm, Palette};
use grkit_exotic::Hit;
use grkit_render_gpu::exotic::{Gpu, Scene};
use grkit_warp::Flow;
use rayon::prelude::*;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let size: Vec<usize> = args.iter().filter_map(|a| a.parse().ok()).collect();
    let dir = args.iter().find_map(|a| a.strip_prefix("--ppm="));
    let (w, h) = match size[..] {
        [w, h, ..] => (w, h),
        _ => (640, 360),
    };
    let gpu = Gpu::new().expect("no GPU adapter");
    println!(
        "adapter: {}; CPU threads: {}",
        gpu.adapter,
        rayon::current_num_threads()
    );
    let hole = |i| Scene::Hole(WhiteHole::neutral(15.0, i).unwrap());
    let fly = |v, flow, eye| Scene::Bubble(Flight::new(v, flow, 1.0, 1.5, 0.4, eye).unwrap());
    let side = Eye::Outside([-8.0, -4.0, 0.0]);
    let list = [
        ("dust-at-2", hole(Inside::Dust(2.0)), [-1.0, 0.0, 0.0], 80.0),
        (
            "dust-at-0.2",
            hole(Inside::Dust(0.2)),
            [-1.0, 0.0, 0.0],
            80.0,
        ),
        (
            "charged-0.8",
            Scene::Hole(WhiteHole::charged(0.8, 15.0).unwrap()),
            [-1.0, 0.0, 0.0],
            80.0,
        ),
        (
            "passenger-0.5",
            fly(0.5, Flow::Alcubierre, Eye::Centre),
            [1.0, 0.0, 0.0],
            100.0,
        ),
        (
            "passenger-2",
            fly(2.0, Flow::Alcubierre, Eye::Centre),
            [1.0, 0.0, 0.0],
            100.0,
        ),
        (
            "natario-0.5",
            fly(0.5, Flow::Natario, Eye::Outside([-0.6, -4.0, 0.0])),
            [0.0, 1.0, 0.0],
            90.0,
        ),
        (
            "outside-2",
            fly(2.0, Flow::Alcubierre, side),
            [0.0, 1.0, 0.0],
            110.0,
        ),
        (
            "outside-2-natario",
            fly(2.0, Flow::Natario, side),
            [0.0, 1.0, 0.0],
            110.0,
        ),
    ];
    let pal = Palette::default();
    for (name, scene, look, fov) in list {
        let cam = Camera {
            w,
            h,
            ss: 1,
            lens: Lens::Flat(fov),
            look,
            up: [0.0, 0.0, 1.0],
        };
        let d = cam.directions();
        let _ = gpu.rays(&scene, &d[..64], 24.0); // compile
        let t0 = Instant::now();
        let cpu: Vec<Hit> = match &scene {
            Scene::Hole(s) => d.par_iter().map(|d| closed::ray(s, d)).collect(),
            Scene::Bubble(f) => {
                let mut o = vec![Hit::DARK; d.len()];
                d.par_chunks(8)
                    .zip(o.par_chunks_mut(8))
                    .with_min_len(64)
                    .for_each(|(d, o)| {
                        optics::batch(f, d, 100.0, o);
                    });
                o
            }
        };
        let tc = t0.elapsed().as_secs_f64();
        for fine in [12.0, 24.0, 48.0] {
            let (g, t) = gpu.rays(&scene, &d, fine);
            let c = compare(&g, &cpu);
            println!(
                "{name:18} n={fine:2}: {t:.3} s (f64 reference {tc:.3} s) | {} of {} rays end elsewhere | angle median {:.1e} p99 {:.1e} max {:.1e} | shift median {:.1e} p99 {:.1e}",
                c.fate, c.rays, c.angle.median, c.angle.p99, c.angle.max, c.shift.median, c.shift.p99
            );
            if let (Some(dir), true) = (dir, fine == 24.0) {
                let ship = name.starts_with("outside");
                for (k, x) in [("gpu", &g), ("cpu", &cpu)] {
                    std::fs::write(
                        format!("{dir}/{name}-{k}.ppm"),
                        ppm(w, h, &pal.picture(&cam, x, ship)),
                    )
                    .unwrap();
                }
                let (a, b) = (pal.picture(&cam, &g, ship), pal.picture(&cam, &cpu, ship));
                let off = |k: u8| {
                    a.chunks(3)
                        .zip(b.chunks(3))
                        .filter(|(p, q)| p.iter().zip(*q).any(|(x, y)| x.abs_diff(*y) >= k))
                        .count()
                };
                println!(
                    "{:18} pixels off by 1 level or more: {} of {}; by 8 or more: {}",
                    "",
                    off(1),
                    w * h,
                    off(8)
                );
            }
        }
    }
}
