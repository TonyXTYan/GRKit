//! Render the merger demo: SXS:BBH:0305 seen from 40 M, light traced through the scene's time-dependent metric.
//!
//! `cargo run --release -p grkit-render --example merger_movie -- <out_dir> [width] [height] [max_frames]`
//!
//! Writes `<out_dir>/frames/fNNNN.ppm` and `<out_dir>/merger.json` (per-frame times, regime, separation, and the
//! (2,2) strain for the page's chart). Make the video with ffmpeg afterwards (see `site/merger/README.md`).
use grkit_methods::pn_match::sxs_psi;
use grkit_methods::sxs::{cubic4, SxsRun};
use grkit_render::fan::Sky;
use grkit_render::merger::*;
use std::fmt::Write as _;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let out = std::path::PathBuf::from(args.get(1).map(String::as_str).unwrap_or("/tmp/merger"));
    let w: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(224);
    let h: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(126);
    let max_frames: usize = args
        .get(4)
        .and_then(|s| s.parse().ok())
        .unwrap_or(usize::MAX);
    std::fs::create_dir_all(out.join("frames")).unwrap();

    let run = SxsRun::shipped("SXS:BBH:0305").unwrap();
    let wave_to_sim = run.common_horizon_time - run.t_peak;
    let (t_peak, id, doi, licence) = (
        run.t_peak,
        run.id.clone(),
        run.doi.clone(),
        run.licence.clone(),
    );
    let h22 = run.mode(2, 2).unwrap();
    let (wt, wamp, wph) = (h22.t.clone(), h22.amp.clone(), h22.phase.clone());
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

    // Frame times: spacing follows the orbital frequency so each orbit gets ~18 frames; static remnant gets fewer.
    let t_stop = scene.t_c + r_cam + 120.0;
    let mut times = vec![];
    let mut t = t_start;
    while t <= t_stop && times.len() < max_frames {
        times.push(t);
        let t_wave = t - r_cam - wave_to_sim;
        let w_orb = 0.5 * sxs_psi(&scene.run, t_wave.min(t_peak)).1.abs();
        let dt = if t - r_cam > scene.t_c + scene.blend + 40.0 {
            6.0
        } else {
            (0.35 / w_orb).clamp(2.0, 12.0)
        };
        t += dt;
    }
    eprintln!(
        "{} frames, {w}x{h}, t {t_start:.0}..{t_stop:.0}; t_h {:.1} t_c {:.1}",
        times.len(),
        scene.t_h,
        scene.t_c
    );

    let mut js = String::new();
    write!(
        js,
        "{{\"run\":\"{id}\",\"doi\":\"{doi}\",\"licence\":\"{licence}\","
    )
    .unwrap();
    write!(
        js,
        "\"r_cam\":{r_cam},\"inclination_deg\":20,\"fov_deg\":55,\"width\":{w},\"height\":{h},\"t_h\":{:.3},\"t_c\":{:.3},\"blend\":{},\"wave_to_sim\":{:.3},\"t_peak\":{:.3},",
        scene.t_h, scene.t_c, scene.blend, wave_to_sim, t_peak
    )
    .unwrap();
    write!(
        js,
        "\"capture_margin\":{CAPTURE_MARGIN},\"max_age\":{MAX_AGE},\"remnant_mass\":{:.6},\"remnant_chi\":{:.6},",
        scene.run.remnant_mass, scene.run.remnant_chi
    )
    .unwrap();
    js.push_str("\"frames\":[");
    let t0 = std::time::Instant::now();
    for (k, &tc) in times.iter().enumerate() {
        // Frames already on disk (an interrupted run) are kept, so a rerun resumes.
        let path = out.join(format!("frames/f{k:04}.ppm"));
        if !path.exists() {
            let f = render(&scene, &cam, tc, &sky, 150.0);
            std::fs::write(&path, ppm(&f, w, h, 1.0)).unwrap();
        }
        // The shadows on screen show the holes at the retarded time t − r_cam (light from the holes to the camera).
        let t_ret = tc - r_cam;
        let sep = if t_ret < scene.t_c {
            let z: Vec<[f64; 3]> = scene
                .pair
                .holes
                .iter()
                .map(|hh| hh.path.state(t_ret).0)
                .collect();
            ((z[0][0] - z[1][0]).powi(2)
                + (z[0][1] - z[1][1]).powi(2)
                + (z[0][2] - z[1][2]).powi(2))
            .sqrt()
        } else {
            0.0
        };
        if k > 0 {
            js.push(',');
        }
        write!(
            js,
            "{{\"t\":{tc:.3},\"t_ret\":{t_ret:.3},\"t_wave\":{:.3},\"regime\":{},\"separation\":{sep:.4}}}",
            t_ret - wave_to_sim,
            scene.regime(t_ret)
        )
        .unwrap();
        eprintln!(
            "frame {k}/{} t {tc:.1} regime {} ({:.0} s)",
            times.len(),
            scene.regime(t_ret),
            t0.elapsed().as_secs_f64()
        );
    }
    js.push_str("],\"strain\":[");
    // (2,2) strain r h/M, every 1 M over the shown span.
    let (ws, we) = (
        t_start - r_cam - wave_to_sim - 50.0,
        t_stop - r_cam - wave_to_sim + 20.0,
    );
    let mut first = true;
    let mut tw = ws.max(wt[2]);
    while tw <= we.min(wt[wt.len() - 3]) {
        let a = cubic4(&wt, &wamp, tw).0;
        let p = cubic4(&wt, &wph, tw).0;
        if !first {
            js.push(',');
        }
        first = false;
        write!(js, "[{tw:.1},{:.6},{a:.6}]", a * p.cos()).unwrap();
        tw += 1.0;
    }
    js.push_str("]}");
    std::fs::write(out.join("merger.json"), js).unwrap();
}
