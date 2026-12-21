//! Sky maps of the merger demo for real-time flight (`grkit_render::merger_map`).
//!
//! ```sh
//! cargo run --release -p grkit-render --example merger_maps -- scene <out.bin>
//! cargo run --release -p grkit-render --example merger_maps -- rails <out.bin> <cube res> <inset res> <inset half-angle°> <every>
//! cargo run --release -p grkit-render --example merger_maps -- compare <res> <frames>
//! cargo run --release -p grkit-render --example merger_maps -- probe <out.json>
//! ```
//!
//! `scene` writes the orbit tables for the browser. `rails` traces reference (`f64`, movie tolerances) maps at the
//! movie camera's position for every `every`-th movie frame and writes them (format below). `compare` traces the
//! same maps with the reference and the preview settings at the given movie frames (comma-separated) and prints
//! timings, steps per ray and their agreement. `probe` writes the metric, normal tetrad and initial momenta at a few
//! events as JSON, for the browser's port of the metric to check itself against.
//!
//! Rails format (little-endian): magic `b"GRKRAIL2"`, `cube_res`, `inset_res`, `count`, 0 (u32 each), `r_sky`, the
//! inset's `c`, `a`, `b` (3 × 3) and `tan_half` (f64 each); then per event `t, x, y, z` (f64), `6 cube_res²` cube
//! texels and `inset_res²` inset texels, each three u16: the sky direction octahedrally encoded (`ox`, `oy`), and
//! `gq`, which is 0 when the ray was captured or unfinished and otherwise `round((log₂ g + 8) · 4096)` clamped to
//! 1..65535. The inset looks from the camera towards the origin.
use grkit_methods::sxs::SxsRun;
use grkit_render::merger::*;
use grkit_render::merger_map::*;
use std::time::Instant;

const R_CAM: f64 = 40.0;
const R_SKY: f64 = 150.0;

fn setup() -> (Scene, [f64; 3], Vec<f64>) {
    let run = SxsRun::shipped("SXS:BBH:0305").unwrap();
    let t_start = 1800.0;
    let scene = Scene::build(run, 10.0, 30.0, t_start, 400.0);
    let incl = 20f64.to_radians();
    let pos = [0.0, -R_CAM * incl.cos(), R_CAM * incl.sin()];
    let times = frame_times(&scene, R_CAM, t_start);
    (scene, pos, times)
}

/// Octahedral encoding of a unit vector to two u16.
fn oct(d: [f64; 3]) -> [u16; 2] {
    let s = d[0].abs() + d[1].abs() + d[2].abs();
    let (mut x, mut y) = (d[0] / s, d[1] / s);
    if d[2] < 0.0 {
        let (ox, oy) = (x, y);
        x = (1.0 - oy.abs()) * ox.signum();
        y = (1.0 - ox.abs()) * oy.signum();
    }
    let q = |v: f64| ((v.clamp(-1.0, 1.0) * 0.5 + 0.5) * 65535.0).round() as u16;
    [q(x), q(y)]
}

fn gq(r: &RayEnd) -> u16 {
    if r.fate != 2 || r.g.is_nan() || r.g <= 0.0 {
        return 0;
    }
    ((r.g.log2() + 8.0) * 4096.0).round().clamp(1.0, 65535.0) as u16
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (scene, pos, times) = setup();
    match a[1].as_str() {
        "scene" => {
            std::fs::write(&a[2], scene_binary(&scene)).unwrap();
            eprintln!(
                "scene: t_c {:.3}, blend {}, t_h {:.3}; {} movie frames from t {:.1} to {:.1}",
                scene.t_c,
                scene.blend,
                scene.t_h,
                times.len(),
                times[0],
                times[times.len() - 1]
            );
        }
        "rails" => {
            let res: usize = a[3].parse().unwrap();
            let ires: usize = a[4].parse().unwrap();
            let half: f64 = a[5].parse().unwrap();
            let every: usize = a[6].parse().unwrap();
            let inset = Inset::towards([-pos[0], -pos[1], -pos[2]], half, ires);
            let mut dirs = cube_dirs(res);
            dirs.extend(inset.dirs());
            let picks: Vec<usize> = (0..times.len()).step_by(every).collect();
            let mut out = b"GRKRAIL2".to_vec();
            for v in [res as u32, ires as u32, picks.len() as u32, 0] {
                out.extend_from_slice(&v.to_le_bytes());
            }
            for v in [R_SKY]
                .into_iter()
                .chain(inset.c)
                .chain(inset.a)
                .chain(inset.b)
                .chain([inset.tan_half])
            {
                out.extend_from_slice(&v.to_le_bytes());
            }
            let t0 = Instant::now();
            let mut steps = 0u64;
            for (n, &k) in picks.iter().enumerate() {
                let ev = [times[k], pos[0], pos[1], pos[2]];
                let rays = trace_dirs(&scene, ev, &dirs, R_SKY, &Tracing::REFERENCE);
                for v in ev {
                    out.extend_from_slice(&v.to_le_bytes());
                }
                for r in &rays {
                    let [ox, oy] = if r.fate == 2 { oct(r.dir) } else { [0, 0] };
                    for v in [ox, oy, gq(r)] {
                        out.extend_from_slice(&v.to_le_bytes());
                    }
                    steps += r.steps as u64;
                }
                if n % 10 == 0 {
                    eprintln!(
                        "event {n}/{} (frame {k}, t {:.1}) {:.0} s",
                        picks.len(),
                        times[k],
                        t0.elapsed().as_secs_f64()
                    );
                }
            }
            std::fs::write(&a[2], &out).unwrap();
            let rays = (picks.len() * dirs.len()) as f64;
            eprintln!(
                "rails: {} events, cube {res}, inset {ires} over ±{half}°, {:.0} s, {:.0} rays/s, {:.1} steps/ray, {} bytes",
                picks.len(),
                t0.elapsed().as_secs_f64(),
                rays / t0.elapsed().as_secs_f64(),
                steps as f64 / rays,
                out.len()
            );
        }
        "compare" => {
            let res: usize = a[2].parse().unwrap();
            for k in a[3].split(',').map(|s| s.parse::<usize>().unwrap()) {
                let ev = [times[k], pos[0], pos[1], pos[2]];
                let t0 = Instant::now();
                let r = sky_map(&scene, ev, res, R_SKY, &Tracing::REFERENCE);
                let tr = t0.elapsed().as_secs_f64();
                let t1 = Instant::now();
                let p = sky_map(&scene, ev, res, R_SKY, &Tracing::PREVIEW);
                let tp = t1.elapsed().as_secs_f64();
                let n = r.rays.len() as f64;
                let st = |m: &SkyMap| m.rays.iter().map(|x| x.steps as f64).sum::<f64>() / n;
                let mx = |m: &SkyMap| m.rays.iter().map(|x| x.steps).max().unwrap_or(0);
                let c = compare_maps(&r.rays, &p.rays);
                println!(
                    "frame {k} t {:.1}: reference {tr:.2} s {:.1} steps/ray (max {}); preview {tp:.2} s {:.1} steps/ray (max {}); \
                     fate differs {} of {} ({:.2} %); angle median {:.1e} p99 {:.1e} p99.9 {:.1e} max {:.1e} rad; g max rel {:.1e}",
                    times[k],
                    st(&r),
                    mx(&r),
                    st(&p),
                    mx(&p),
                    c.fate_differs,
                    c.texels,
                    100.0 * c.fate_differs as f64 / n,
                    c.angle[0],
                    c.angle[1],
                    c.angle[2],
                    c.angle[3],
                    c.g_max_rel
                );
            }
        }
        "probe" => {
            // Events in each regime and one close to a hole; three directions each.
            let st = Spacetime(&scene);
            let mut js = String::from("[");
            for (n, &(k, p)) in [
                (0usize, pos),
                (180, pos),
                (237, pos),
                (150, [6.0, -3.0, 1.5]),
                (200, [-2.5, 4.0, -0.8]),
            ]
            .iter()
            .enumerate()
            {
                let ev = [times[k], p[0], p[1], p[2]];
                let g: grkit_metric::metric::M4<f64> =
                    grkit_metric::metric::Metric::components(&st, &ev);
                let e = normal_tetrad(&st, &ev);
                let dirs = [[0.6, 0.0, 0.8], [-0.36, 0.48, -0.8], [0.0, -1.0, 0.0]];
                let p0 = momenta(&scene, ev, &dirs);
                let f = |v: &[f64]| {
                    v.iter()
                        .map(|x| format!("{x:e}"))
                        .collect::<Vec<_>>()
                        .join(",")
                };
                js += &format!(
                    "{}{{\"event\":[{}],\"g\":[{}],\"e\":[{}],\"dirs\":[{}],\"p\":[{}]}}",
                    if n > 0 { "," } else { "" },
                    f(&ev),
                    f(&g.concat()),
                    f(&e.concat()),
                    f(&dirs.concat()),
                    f(&p0.concat())
                );
            }
            js += "]";
            std::fs::write(&a[2], js).unwrap();
        }
        _ => panic!("scene | rails | compare | probe"),
    }
}
