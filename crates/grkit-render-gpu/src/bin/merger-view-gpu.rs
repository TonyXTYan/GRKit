//! End-to-end check of the real-time path: GPU sky maps (preview settings, `f32`) → `merger_view.wgsl` → picture,
//! against the `f64` direct reference (one reference ray per pixel, same colouring).
//!
//! `merger-view-gpu W H FRAMES [--cube=48] [--inset=192] [--focus=14] [--rtol=1e-4] [--beta=x,y,z] [--fov=60] [--out=DIR]
//!   [--ss=1,2,4 --refss=4 --cache=DIR]`
//!
//! With `--ss`, antialiasing is measured: the reference is traced at `refss`² rays per pixel and box-filtered to
//! W×H (the pixel's true colour), and the view is drawn at each `ss`² samples per pixel and box-filtered the same
//! way; both are compared with it (8-bit colours averaged).
//!
//! The observer sits at the movie camera's position at each movie frame (comma-separated indices) and looks at the
//! origin, moving with `beta` relative to the normal observer (default at rest). The inset is centred on the
//! direction of the origin (the binary's centre of mass) and covers `focus` M around it (`--focus=0`: centred on the
//! view instead, covering it).
//! Prints the GPU map time, the view time, rays per second, and the share of pixels whose 8-bit colour differs
//! from the reference by at least 1, 8 and 32 levels. `--out` writes `vNNNN.ppm` (view) and `rNNNN.ppm`
//! (reference).
use grkit_methods::sxs::SxsRun;
use grkit_render::merger::*;
use grkit_render::merger_map::*;
use grkit_render_gpu::merger::{GpuOptions, MergerGpu};
use grkit_render_gpu::merger_view::*;

fn ppm(img: &[[u8; 3]], w: usize, h: usize) -> Vec<u8> {
    let mut out = format!("P6\n{w} {h}\n255\n").into_bytes();
    for p in img {
        out.extend_from_slice(p);
    }
    out
}

fn downsample(img: &[[u8; 3]], w: usize, h: usize, s: usize) -> Vec<[u8; 3]> {
    let mut out = vec![[0u8; 3]; w * h];
    for y in 0..h {
        for x in 0..w {
            let mut acc = [0u32; 3];
            for j in 0..s {
                for i in 0..s {
                    let p = img[(y * s + j) * w * s + x * s + i];
                    for c in 0..3 {
                        acc[c] += p[c] as u32;
                    }
                }
            }
            let n = (s * s) as u32;
            out[y * w + x] = [0, 1, 2].map(|c| ((acc[c] + n / 2) / n) as u8);
        }
    }
    out
}

fn shares(a: &[[u8; 3]], b: &[[u8; 3]]) -> [f64; 3] {
    let mut l = [0usize; 3];
    for (p, q) in a.iter().zip(b) {
        let m = (0..3)
            .map(|c| (p[c] as i32 - q[c] as i32).abs())
            .max()
            .unwrap();
        for (k, t) in [1, 8, 32].iter().enumerate() {
            l[k] += (m >= *t) as usize;
        }
    }
    l.map(|x| 100.0 * x as f64 / a.len() as f64)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let pos: Vec<&String> = args.iter().filter(|a| !a.starts_with("--")).collect();
    let opt = |k: &str| {
        args.iter()
            .find_map(|a| a.strip_prefix(&format!("--{k}=")).map(|s| s.to_string()))
    };
    let (w, h): (usize, usize) = (pos[0].parse().unwrap(), pos[1].parse().unwrap());
    let cres: usize = opt("cube").map(|v| v.parse().unwrap()).unwrap_or(48);
    let ires: usize = opt("inset").map(|v| v.parse().unwrap()).unwrap_or(192);
    let fov: f64 = opt("fov").map(|v| v.parse().unwrap()).unwrap_or(60.0);
    let beta: [f64; 3] = opt("beta")
        .map(|v| {
            let x: Vec<f64> = v.split(',').map(|s| s.parse().unwrap()).collect();
            [x[0], x[1], x[2]]
        })
        .unwrap_or([0.0; 3]);
    let out = opt("out").map(std::path::PathBuf::from);
    if let Some(d) = &out {
        std::fs::create_dir_all(d).unwrap();
    }
    let run = SxsRun::shipped("SXS:BBH:0305").unwrap();
    let scene = Scene::build(run, 10.0, 30.0, 1800.0, 400.0);
    let r_cam = 40.0;
    let incl = 20f64.to_radians();
    let cam = [0.0, -r_cam * incl.cos(), r_cam * incl.sin()];
    let times = frame_times(&scene, r_cam, 1800.0);
    let gpu = MergerGpu::new().expect("no GPU adapter");
    let sky = Panorama::grkit(2048, 1024);
    let gain = 1.0;
    let obs = Observer::looking([-cam[0], -cam[1], -cam[2]], beta, w, h, fov);
    let focus: f64 = opt("focus").map(|v| v.parse().unwrap()).unwrap_or(14.0);
    let inset = if focus > 0.0 {
        focus_inset(cam, focus, ires)
    } else {
        obs.inset(ires, 1.08, 80.0)
    };
    println!(
        "adapter: {}  view {w}×{h}, fov {fov}°, β {beta:?}; cube {cres}², inset {ires}² over ±{:.1}°",
        gpu.adapter,
        inset.tan_half.atan().to_degrees()
    );
    let mut o = GpuOptions::preview();
    if let Some(v) = opt("rtol") {
        o.rtol = v.parse().unwrap();
        o.atol = o.rtol / 100.0;
    }
    let mut dirs = cube_dirs(cres);
    let nc = dirs.len();
    dirs.extend(inset.dirs());
    // Warm-up (shader compilation).
    let ev0 = [times[0], cam[0], cam[1], cam[2]];
    let _ = gpu.trace(
        &scene,
        times[0],
        cam,
        &momenta(&scene, ev0, &dirs[..8]),
        150.0,
        o,
    );
    for k in pos[2].split(',').map(|s| s.parse::<usize>().unwrap()) {
        let ev = [times[k], cam[0], cam[1], cam[2]];
        let p0 = momenta(&scene, ev, &dirs);
        let (d, s, g, tm) = gpu.trace(&scene, times[k], cam, &p0, 150.0, o);
        let steps = s.iter().map(|&x| x as f64).sum::<f64>() / s.len() as f64;
        let mb = MapBuffers {
            cube: &d[..nc],
            cube_g: &g[..nc],
            inset: &d[nc..],
            inset_g: &g[nc..],
        };
        if let Some(list) = opt("ss") {
            let rs: usize = opt("refss").map(|v| v.parse().unwrap()).unwrap_or(4);
            let ro = Observer::looking([-cam[0], -cam[1], -cam[2]], beta, w * rs, h * rs, fov);
            // `--cache=DIR` keeps the antialiased reference between runs (it is the slow part).
            let cached = opt("cache").map(|d| {
                std::path::PathBuf::from(d)
                    .join(format!("truth-{k}-{w}x{h}-{rs}-{fov}-{beta:?}.bin"))
            });
            let (truth, tr) = match cached.as_ref().and_then(|f| std::fs::read(f).ok()) {
                Some(b) => (
                    b.chunks(3).map(|c| [c[0], c[1], c[2]]).collect::<Vec<_>>(),
                    0.0,
                ),
                None => {
                    let (rhi, tr) =
                        direct_reference(&scene, ev, &ro, &sky, gain, &Tracing::REFERENCE);
                    let t = downsample(&rhi, w, h, rs);
                    if let Some(f) = &cached {
                        std::fs::create_dir_all(f.parent().unwrap()).unwrap();
                        std::fs::write(f, t.iter().flatten().copied().collect::<Vec<u8>>())
                            .unwrap();
                    }
                    (t, tr)
                }
            };
            println!(
                "frame {k} t {:.1}: map {} rays {tm:.3} s; f64 reference {rs}×{rs} per pixel {tr:.1} s",
                times[k],
                dirs.len()
            );
            let (r1, _) = direct_reference(&scene, ev, &obs, &sky, gain, &Tracing::REFERENCE);
            let e = shares(&r1, &truth);
            println!(
                "  f64 reference 1 ray per pixel vs antialiased f64: pixels ≥1 {:.1} %, ≥8 {:.2} %, ≥32 {:.2} %",
                e[0], e[1], e[2]
            );
            for s_ in list.split(',').map(|v| v.parse::<usize>().unwrap()) {
                let so = Observer::looking([-cam[0], -cam[1], -cam[2]], beta, w * s_, h * s_, fov);
                let (img, tv) = gpu.view(params(&so, Some(&inset), cres, gain), &mb, None, &sky);
                let v: Vec<[u8; 3]> = img.iter().map(|p| [p[0], p[1], p[2]]).collect();
                let v = downsample(&v, w, h, s_);
                let e = shares(&v, &truth);
                println!(
                    "  view {s_}×{s_} per pixel ({}×{}) {tv:.3} s: vs antialiased f64 pixels ≥1 {:.1} %, ≥8 {:.2} %, ≥32 {:.2} %",
                    w * s_,
                    h * s_,
                    e[0],
                    e[1],
                    e[2]
                );
            }
            continue;
        }
        let (img, tv) = gpu.view(params(&obs, Some(&inset), cres, gain), &mb, None, &sky);
        let (r, tr) = direct_reference(&scene, ev, &obs, &sky, gain, &Tracing::REFERENCE);
        let (mut l1, mut l8, mut l32) = (0, 0, 0);
        for (a, b) in img.iter().zip(&r) {
            let m = (0..3)
                .map(|c| (a[c] as i32 - b[c] as i32).abs())
                .max()
                .unwrap();
            l1 += (m >= 1) as usize;
            l8 += (m >= 8) as usize;
            l32 += (m >= 32) as usize;
        }
        let n = (w * h) as f64;
        println!(
            "frame {k} t {:.1}: GPU map {} rays {tm:.3} s ({:.0} rays/s, {steps:.1} steps/ray); view {tv:.3} s; \
             f64 direct {tr:.1} s; pixels ≥1 {:.1} %, ≥8 {:.2} %, ≥32 {:.2} %",
            times[k],
            dirs.len(),
            dirs.len() as f64 / tm,
            100.0 * l1 as f64 / n,
            100.0 * l8 as f64 / n,
            100.0 * l32 as f64 / n
        );
        if let Some(dir) = &out {
            let v: Vec<[u8; 3]> = img.iter().map(|p| [p[0], p[1], p[2]]).collect();
            std::fs::write(dir.join(format!("v{k:04}.ppm")), ppm(&v, w, h)).unwrap();
            std::fs::write(dir.join(format!("r{k:04}.ppm")), ppm(&r, w, h)).unwrap();
        }
    }
}
