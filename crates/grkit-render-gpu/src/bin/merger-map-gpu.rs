//! Sky maps of the merger scene on the GPU (`f32`, the real-time preview's settings) against the `f64` CPU maps.
//!
//! `merger-map-gpu RES FRAMES [--reference]`
//!
//! For each of the movie's frames (comma-separated indices) it traces the `6 RES²` sky map at the movie camera's
//! position, for the normal observer, on the GPU with the preview's settings (`GpuOptions::preview`, or the
//! reference tolerances with `--reference`), and on the CPU with `Tracing::REFERENCE` and `Tracing::PREVIEW`. It
//! prints timings, steps per ray and how far each map is from the `f64` reference: rays ending differently, the
//! angle between sky directions (median, p99, p99.9, max) and the largest relative error of `g`.
use grkit_methods::sxs::SxsRun;
use grkit_render::merger::*;
use grkit_render::merger_map::*;
use grkit_render_gpu::merger::{GpuOptions, MergerGpu};
use std::time::Instant;

fn line(name: &str, secs: f64, ends: &[RayEnd], reference: &[RayEnd]) {
    let n = ends.len() as f64;
    let st: f64 = ends.iter().map(|r| r.steps as f64).sum::<f64>() / n;
    let mx = ends.iter().map(|r| r.steps).max().unwrap_or(0);
    let c = compare_maps(reference, ends);
    println!(
        "  {name:<14} {secs:7.3} s  {:8.0} rays/s  {st:5.1} steps/ray (max {mx:4})  fate differs {:5} ({:.3} %)  \
         angle {:.1e} / {:.1e} / {:.1e} / {:.1e} rad  g max rel {:.1e}",
        n / secs,
        c.fate_differs,
        100.0 * c.fate_differs as f64 / n,
        c.angle[0],
        c.angle[1],
        c.angle[2],
        c.angle[3],
        c.g_max_rel
    );
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let pos: Vec<&String> = args.iter().filter(|a| !a.starts_with("--")).collect();
    let res: usize = pos[0].parse().unwrap();
    let reference_tol = args.iter().any(|a| a == "--reference");
    let run = SxsRun::shipped("SXS:BBH:0305").unwrap();
    let scene = Scene::build(run, 10.0, 30.0, 1800.0, 400.0);
    let r_cam = 40.0;
    let incl = 20f64.to_radians();
    let cam = [0.0, -r_cam * incl.cos(), r_cam * incl.sin()];
    let times = frame_times(&scene, r_cam, 1800.0);
    let gpu = MergerGpu::new().expect("no GPU adapter");
    let o = if reference_tol {
        GpuOptions::default()
    } else {
        GpuOptions::preview()
    };
    println!("adapter: {}  GPU options {o:?}  res {res}", gpu.adapter);
    // Warm-up (shader compilation).
    let ev0 = [times[0], cam[0], cam[1], cam[2]];
    let _ = gpu.trace(
        &scene,
        times[0],
        cam,
        &map_momenta(&scene, ev0, 2),
        150.0,
        o,
    );
    for k in pos[1].split(',').map(|s| s.parse::<usize>().unwrap()) {
        let ev = [times[k], cam[0], cam[1], cam[2]];
        println!(
            "frame {k} t {:.1} regime {}",
            times[k],
            scene.regime(times[k] - r_cam)
        );
        let t0 = Instant::now();
        let r = sky_map(&scene, ev, res, 150.0, &Tracing::REFERENCE);
        line(
            "CPU reference",
            t0.elapsed().as_secs_f64(),
            &r.rays,
            &r.rays,
        );
        let t1 = Instant::now();
        let p = sky_map(&scene, ev, res, 150.0, &Tracing::PREVIEW);
        line("CPU preview", t1.elapsed().as_secs_f64(), &p.rays, &r.rays);
        let p0 = map_momenta(&scene, ev, res);
        let (d, s, g, secs) = gpu.trace(&scene, times[k], cam, &p0, 150.0, o);
        let ends: Vec<RayEnd> = d
            .iter()
            .zip(&s)
            .zip(&g)
            .map(|((d, &s), &g)| RayEnd {
                fate: d[3] as u8,
                dir: if d[3] == 2.0 {
                    [d[0] as f64, d[1] as f64, d[2] as f64]
                } else {
                    [0.0; 3]
                },
                g: g as f64,
                steps: s,
            })
            .collect();
        line("GPU f32", secs, &ends, &r.rays);
    }
}
