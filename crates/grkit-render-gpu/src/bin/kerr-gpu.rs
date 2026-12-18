//! Render a Kerr frame on the GPU and check it ray by ray against the f64 CPU renderer.
//!
//! `kerr-gpu A R THETA_DEG W H [--fov=DEG] [--ss=N] [--max-order=N] [--ppm=gpu.ppm] [--ppm-cpu=cpu.ppm]`
use grkit_render::fan::Sky;
use grkit_render::kerr::render::{ppm, KerrCam, KerrFrame, NF};
use grkit_render_gpu::{colour, compare, rays_cpu, Gpu};
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let pos: Vec<&String> = args.iter().filter(|a| !a.starts_with("--")).collect();
    let opt = |k: &str| {
        args.iter()
            .find_map(|a| a.strip_prefix(&format!("--{k}=")).map(|s| s.to_string()))
    };
    let cam = KerrCam {
        a: pos[0].parse().unwrap(),
        r: pos[1].parse().unwrap(),
        theta: pos[2].parse::<f64>().unwrap().to_radians(),
        w: pos[3].parse().unwrap(),
        h: pos[4].parse().unwrap(),
        fov_deg: opt("fov").map(|s| s.parse().unwrap()).unwrap_or(40.0),
        yaw: 0.0,
        pitch: 0.0,
        beta: [0.0; 3],
        ss: opt("ss").map(|s| s.parse().unwrap()).unwrap_or(1),
        max_order: opt("max-order").map(|s| s.parse().unwrap()).unwrap_or(8),
    };
    let gpu = Gpu::new().expect("no GPU adapter");
    eprintln!("adapter: {}", gpu.adapter);
    let _ = gpu.rays(&KerrCam { w: 8, h: 8, ..cam }); // warm-up (pipeline compile)
    let (g, tg) = gpu.rays(&cam);
    let t0 = Instant::now();
    let c = rays_cpu(&cam);
    let tc = t0.elapsed().as_secs_f64();
    let ag = compare(&g, &c);
    println!(
        "kerr a={} r={} theta={} {}x{} ss={}: GPU {:.3} s, CPU f64 {:.3} s ({} threads)",
        cam.a,
        cam.r,
        pos[2],
        cam.w,
        cam.h,
        cam.ss,
        tg,
        tc,
        rayon::current_num_threads()
    );
    println!("{ag:#?}");
    // whole frames through the same colouring
    let sky = Sky::new();
    let fg = colour(&cam, &g, &sky);
    let fc = colour(&cam, &c, &sky);
    let tone = |x: f32| ((1.0 - libm::exp(-2.0 * x.max(0.0) as f64)) * 255.0 + 0.5) as i32;
    let (mut maxd, mut n1, mut n8) = (0i32, 0usize, 0usize);
    for p in 0..cam.w * cam.h {
        let d = (0..3)
            .map(|k| (tone(fg[p * NF + k]) - tone(fc[p * NF + k])).abs())
            .max()
            .unwrap();
        maxd = maxd.max(d);
        n1 += (d >= 1) as usize;
        n8 += (d >= 8) as usize;
    }
    println!(
        "8-bit preview: {} of {} pixels differ by >= 1 level, {} by >= 8, max {} levels",
        n1,
        cam.w * cam.h,
        n8,
        maxd
    );
    for (k, f) in [("ppm", &fg), ("ppm-cpu", &fc)] {
        if let Some(p) = opt(k) {
            let fr = KerrFrame {
                data: f.clone(),
                seconds: 0.0,
                evals: 0,
            };
            std::fs::write(p, ppm(&fr, cam.w, cam.h)).unwrap();
        }
    }
}
