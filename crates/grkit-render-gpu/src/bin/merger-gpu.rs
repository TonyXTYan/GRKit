//! Render merger frames on the GPU (f32) and check them against the f64 CPU renderer.
//!
//! `merger-gpu W H FRAMES [--rtol=1e-6] [--h-max=20] [--out=DIR] [--no-cpu]`
//!
//! FRAMES is a comma-separated list of the movie's frame indices (as `merger_movie` numbers them). For each frame
//! it prints the GPU and CPU times, how many rays end differently (captured or sky), the angle between the GPU and
//! CPU sky directions, and how many 8-bit preview pixels differ. `--out` writes `gNNNN.ppm` (GPU) and `cNNNN.ppm`.
use grkit_methods::sxs::SxsRun;
use grkit_render::fan::Sky;
use grkit_render::merger::*;
use grkit_render_gpu::merger::{colour_rays, compare_frames, GpuOptions, MergerGpu};
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let pos: Vec<&String> = args.iter().filter(|a| !a.starts_with("--")).collect();
    let opt = |k: &str| {
        args.iter()
            .find_map(|a| a.strip_prefix(&format!("--{k}=")).map(|s| s.to_string()))
    };
    let (w, h): (usize, usize) = (pos[0].parse().unwrap(), pos[1].parse().unwrap());
    let run = SxsRun::shipped("SXS:BBH:0305").unwrap();
    let scene = Scene::build(run, 10.0, 30.0, 1800.0, 400.0);
    let r_cam = 40.0;
    let incl = 20f64.to_radians();
    let cam = Camera {
        pos: [0.0, -r_cam * incl.cos(), r_cam * incl.sin()],
        fov_deg: 55.0,
        w,
        h,
    };
    let sky = Sky::new();
    let times = frame_times(&scene, r_cam, 1800.0);
    let mut o = GpuOptions::default();
    if let Some(v) = opt("rtol") {
        o.rtol = v.parse().unwrap();
    }
    if let Some(v) = opt("h-max") {
        o.h_max = v.parse().unwrap();
    }
    let out = opt("out").map(std::path::PathBuf::from);
    if let Some(d) = &out {
        std::fs::create_dir_all(d).unwrap();
    }
    let gpu = MergerGpu::new().expect("no GPU adapter");
    eprintln!(
        "adapter: {}  rtol {} h_max {}",
        gpu.adapter, o.rtol, o.h_max
    );
    let warm = Camera { w: 8, h: 8, ..cam };
    let _ = gpu.rays(&scene, &warm, times[0], 150.0, o);
    for k in pos[2].split(',').map(|s| s.parse::<usize>().unwrap()) {
        let tc = times[k];
        let (rays, steps, tg) = gpu.rays(&scene, &cam, tc, 150.0, o);
        let rgb = colour_rays(&rays, &sky);
        let un: Vec<_> = rays
            .iter()
            .zip(&steps)
            .filter(|(r, _)| r[3] == 0.0)
            .take(5)
            .collect();
        if !un.is_empty() {
            println!("  unfinished (t − t_cam, r, last h; steps): {un:?}");
        }
        let gsteps = steps.iter().map(|&s| s as f64).sum::<f64>() / steps.len() as f64;
        if args.iter().any(|a| a == "--no-cpu") {
            println!("frame {k} t {tc:.1}: GPU {tg:.2} s, {gsteps:.0} steps/ray");
            continue;
        }
        let t0 = Instant::now();
        let f = render(&scene, &cam, tc, &sky, 150.0);
        let tcpu = t0.elapsed().as_secs_f64();
        let ag = compare_frames(&rays, &rgb, &f);
        let mp = 1e6 / ag.pixels as f64;
        println!(
            "frame {k} t {tc:.1} regime {}: GPU {tg:.2} s, CPU f64 {tcpu:.2} s; fate differs {} ({:.0}/Mpx); \
             angle median {:.1e} p99 {:.1e} p99.9 {:.1e} max {:.1e} rad; pixels ≥1 level {:.2}%, ≥8 levels {} \
             ({:.0}/Mpx), max {}; steps/ray GPU {gsteps:.0}",
            scene.regime(tc - r_cam),
            ag.fate_differs,
            ag.fate_differs as f64 * mp,
            ag.angle[0],
            ag.angle[1],
            ag.angle[2],
            ag.angle[3],
            100.0 * ag.level_ge1 as f64 / ag.pixels as f64,
            ag.level_ge8,
            ag.level_ge8 as f64 * mp,
            ag.level_max
        );
        println!(
            "  fates [cpu][gpu] (0 unfinished, 1 captured, 2 sky): {:?}",
            ag.fates
        );
        if let Some(d) = &out {
            let gf = Frame {
                rgb,
                t_min: 0.0,
                captured: 0,
                steps: vec![],
                fate: vec![],
                dir: vec![],
            };
            std::fs::write(d.join(format!("g{k:04}.ppm")), ppm(&gf, w, h, 1.0)).unwrap();
            std::fs::write(d.join(format!("c{k:04}.ppm")), ppm(&f, w, h, 1.0)).unwrap();
        }
    }
}
