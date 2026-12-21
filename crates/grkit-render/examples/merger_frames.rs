//! Render chosen frames of the merger demo, for timing and for checking a faster path against the reference.
//!
//! `cargo run --release -p grkit-render --example merger_frames -- <out_dir> <width> <height> <frames> [path]`
//!
//! `frames` is a comma-separated list of frame indices of the movie (as `merger_movie` numbers them), or `all`.
//! `path` is `fast` (default) or `reference`. Writes `fNNNN.ppm` and `fNNNN.rgb` (the frame's linear RGB as
//! little-endian `f32`, for bit-for-bit comparison) and prints the time and ray statistics of each frame.
use grkit_methods::sxs::SxsRun;
use grkit_render::fan::Sky;
use grkit_render::merger::*;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let out = std::path::PathBuf::from(&a[1]);
    let w: usize = a[2].parse().unwrap();
    let h: usize = a[3].parse().unwrap();
    std::fs::create_dir_all(&out).unwrap();
    let run = SxsRun::shipped("SXS:BBH:0305").unwrap();
    let t_start = 1800.0;
    let scene = Scene::build(run, 10.0, 30.0, t_start, 400.0);
    let r_cam = 40.0;
    let incl = 20f64.to_radians();
    let cam = Camera {
        pos: [0.0, -r_cam * incl.cos(), r_cam * incl.sin()],
        fov_deg: 55.0,
        w,
        h,
    };
    let sky = Sky::new();
    let times = frame_times(&scene, r_cam, t_start);
    let idx: Vec<usize> = if a[4] == "all" {
        (0..times.len()).collect()
    } else {
        a[4].split(',').map(|s| s.parse().unwrap()).collect()
    };
    let path = a.get(5).map(String::as_str).unwrap_or("fast");
    for k in idx {
        let tc = times[k];
        let t0 = std::time::Instant::now();
        let f = render_path(&scene, &cam, tc, &sky, 150.0, path == "reference");
        let dt = t0.elapsed().as_secs_f64();
        std::fs::write(out.join(format!("f{k:04}.ppm")), ppm(&f, w, h, 1.0)).unwrap();
        let mut raw = Vec::with_capacity(12 * w * h);
        for p in &f.rgb {
            for c in p {
                raw.extend_from_slice(&c.to_le_bytes());
            }
        }
        std::fs::write(out.join(format!("f{k:04}.rgb")), raw).unwrap();
        eprintln!(
            "frame {k} t {tc:.1} regime {} {dt:.2} s captured {} {}",
            scene.regime(tc - r_cam),
            f.captured,
            stats(&f)
        );
    }
}
