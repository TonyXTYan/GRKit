//! Frame renderer CLI, a port of the first-person demo's `tools/lens*-render.mjs`.
//!
//! ```text
//! grkit-render fan   patch|gr W H out.bin                [--sky=exact|pixel]
//! grkit-render orbit patch|gr W H out.bin y0 y1          [--sky=exact|pixel]
//! grkit-render sling patch|gr|patch-local W H outdir f0 f1 [--sky=exact|pixel]
//! grkit-render check [rows]
//! ```
//!
//! With no `--sky` the output is byte-for-byte the Node renderers' (RK4 far directions); `exact` takes each row's
//! far direction from the closed forms, `pixel` takes every pixel's from a 4096-interval sweep table.
use grkit_render::json::{fixed, J};
use grkit_render::optics::{Model, PathEnd};
use grkit_render::table::Far;
use std::io::Write;

fn write_f32(path: &str, data: &[f32]) {
    let mut bytes = Vec::with_capacity(data.len() * 4);
    for x in data {
        bytes.extend_from_slice(&x.to_le_bytes());
    }
    std::fs::File::create(path)
        .and_then(|mut f| f.write_all(&bytes))
        .unwrap_or_else(|e| panic!("{path}: {e}"));
}

/// A `grkit-methods` tag as a JSON value for the meta files.
fn method_json(info: grkit_methods::MethodInfo) -> J {
    J::Raw(info.to_json())
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let sky = if args.iter().any(|a| a == "--sky=exact") {
        Far::Exact
    } else if args.iter().any(|a| a == "--sky=pixel") {
        Far::Pixel
    } else {
        Far::Rk4
    };
    let pos: Vec<&String> = args.iter().filter(|a| !a.starts_with("--")).collect();
    match pos.first().map(|s| s.as_str()) {
        Some("fan") => {
            let model = Model::parse(pos[1]);
            let (w, h) = (pos[2].parse().unwrap(), pos[3].parse().unwrap());
            let fr = grkit_render::fan::render(model, w, h, sky);
            write_f32(pos[4], &fr.data);
            let jp = pos[4].strip_suffix(".bin").unwrap_or(pos[4]).to_string() + ".json";
            let meta = J::O(vec![
                ("model", J::S(pos[1].to_string())),
                (
                    "method",
                    method_json(grkit_render::method::lens(model, sky)),
                ),
            ]);
            std::fs::write(&jp, meta.render()).unwrap();
            eprintln!(
                "{} edge {:.3} deg; beams end {:?}; beams {:.3} s rows {:.3} s pixels {:.3} s",
                pos[1],
                fr.edge.to_degrees(),
                fr.ends,
                fr.timing[0],
                fr.timing[1],
                fr.timing[2]
            );
        }
        Some("orbit") => {
            let model = Model::parse(pos[1]);
            let (w, h): (usize, usize) = (pos[2].parse().unwrap(), pos[3].parse().unwrap());
            let y0 = pos.get(5).map(|s| s.parse().unwrap()).unwrap_or(0);
            let y1 = pos.get(6).map(|s| s.parse().unwrap()).unwrap_or(h);
            let fr = grkit_render::orbit::render(model, w, h, y0, y1, sky);
            write_f32(pos[4], &fr.data);
            if y0 == 0 {
                let beams = fr
                    .beams
                    .iter()
                    .map(|b| {
                        J::O(vec![
                            ("aim", J::A(vec![J::N(b.aim[0]), J::N(b.aim[1])])),
                            ("ef", J::N(b.ef)),
                            ("end", J::S(end_name(b.end).into())),
                            ("turn", J::N(b.turn)),
                            (
                                "path",
                                J::A(
                                    b.path
                                        .iter()
                                        .flat_map(|q| q.iter().map(|&x| J::N(fixed(x, 3))))
                                        .collect(),
                                ),
                            ),
                        ])
                    })
                    .collect();
                let meta = J::O(vec![
                    ("model", J::S(pos[1].to_string())),
                    (
                        "method",
                        method_json(grkit_render::method::lens(model, sky)),
                    ),
                    ("aimBehind", J::N(fr.aim_behind)),
                    ("v", J::N(fr.v)),
                    ("gamma", J::N(fr.gamma)),
                    ("omega", J::N(fr.omega)),
                    ("rS", J::N(fr.r_s)),
                    ("edge", J::N(fr.edge)),
                    ("D", J::N(fr.d)),
                    ("gSurf", J::N(fr.g_surf)),
                    ("gSky", J::N(fr.g_sky)),
                    ("clock", J::N(fr.clock)),
                    ("beams", J::A(beams)),
                ]);
                let jp = pos[4].strip_suffix(".bin").unwrap_or(pos[4]).to_string() + ".json";
                std::fs::write(&jp, meta.render()).unwrap();
            }
            eprintln!(
                "{} v/c {:.4} edge {:.3} deg; beams {:.3} s rows {:.3} s pixels {:.3} s",
                pos[1],
                fr.v,
                fr.edge.to_degrees(),
                fr.timing[0],
                fr.timing[1],
                fr.timing[2]
            );
        }
        Some("sling") => {
            let name = pos[1].as_str();
            let (w, h): (usize, usize) = (pos[2].parse().unwrap(), pos[3].parse().unwrap());
            let dir = pos[4].as_str();
            let f0: usize = pos.get(5).map(|s| s.parse().unwrap()).unwrap_or(0);
            let f1: usize = pos
                .get(6)
                .map(|s| s.parse().unwrap())
                .unwrap_or(grkit_render::sling::FRAMES);
            std::fs::create_dir_all(dir).unwrap();
            let sc = grkit_render::sling::Scene::build(name);
            eprintln!("{name} setup {:.3} s", sc.setup_s);
            let mut frames = Vec::new();
            for fr in f0..f1 {
                let f = sc.frame(fr, w, h, sky);
                write_f32(&format!("{dir}/{name}_{fr:04}.bin"), &f.data);
                write_f32(&format!("{dir}/{name}_{fr:04}.map"), &f.map);
                let m = &f.meta;
                eprintln!(
                    "{name} frame {fr} t {} D {:.2} v {:.3} lit f {} rows {:.3} s pixels {:.3} s",
                    m.t,
                    m.d,
                    m.v,
                    m.f_lit
                        .map(|(a, b)| format!("{a:.3}-{b:.3}"))
                        .unwrap_or("-".into()),
                    f.timing[0],
                    f.timing[1]
                );
                frames.push(J::O(vec![
                    ("fr", J::N(fr as f64)),
                    ("t", J::N(m.t)),
                    ("tau", J::N(m.tau)),
                    ("D", J::N(m.d)),
                    ("v", J::N(m.v)),
                    ("gSurf", J::N(m.g_surf)),
                    ("gSky", J::N(m.g_sky)),
                    ("edge", J::N(m.edge)),
                    ("aimBehind", J::N(m.aim_behind)),
                    (
                        "fLit",
                        m.f_lit
                            .map(|(a, b)| J::A(vec![J::N(a), J::N(b)]))
                            .unwrap_or(J::Null),
                    ),
                ]));
            }
            let p = &sc.path;
            let tail = p.t.len() - 1;
            let defl = libm::atan2(p.vx[tail], -p.vz[tail]) * 180.0 / std::f64::consts::PI;
            let phys = if name == "gr" {
                Model::Gr
            } else {
                Model::Patch
            };
            let meta = J::O(vec![
                ("model", J::S(name.into())),
                ("method", method_json(grkit_render::method::lens(phys, sky))),
                ("B", J::N(34.0)),
                ("Z0", J::N(160.0)),
                ("V0", J::N(0.4)),
                ("FIRE", J::N(4.0)),
                ("PULSE", J::N(2.0)),
                ("NFR", J::N(150.0)),
                ("DT_FR", J::N(6.0)),
                (
                    "periapsis",
                    J::O(vec![
                        ("r", J::N(sc.periapsis.0)),
                        ("t", J::N(sc.periapsis.1)),
                    ]),
                ),
                ("frames", J::A(frames)),
                (
                    "exit",
                    J::O(vec![
                        ("defl", J::N(defl)),
                        ("v", J::N(grkit_render::js::hypot2(p.vx[tail], p.vz[tail]))),
                    ]),
                ),
                (
                    "path",
                    J::A(
                        (0..p.t.len())
                            .step_by(8)
                            .map(|i| {
                                J::A(vec![
                                    J::N(p.t[i]),
                                    J::N(fixed(p.x[i], 3)),
                                    J::N(fixed(p.z[i], 3)),
                                    J::N(fixed(p.tau[i], 3)),
                                ])
                            })
                            .collect(),
                    ),
                ),
                (
                    "beams",
                    J::A(
                        sc.beams
                            .iter()
                            .map(|b| {
                                J::O(vec![
                                    ("te", J::N(b.te)),
                                    ("aim", J::A(vec![J::N(b.aim[0]), J::N(b.aim[1])])),
                                    ("ef", J::N(fixed(b.ef, 5))),
                                    ("end", J::S(end_name(b.end).into())),
                                    ("turn", J::N(fixed(b.turn, 2))),
                                ])
                            })
                            .collect(),
                    ),
                ),
            ]);
            std::fs::write(format!("{dir}/{name}_meta_{f0}.json"), meta.render()).unwrap();
            eprintln!(
                "{name} periapsis {:.3} at t {:.1} exit deflection deg {:.2} beams {} hit star {}",
                sc.periapsis.0,
                sc.periapsis.1,
                defl,
                sc.beams.len(),
                sc.beams.iter().filter(|b| b.end == PathEnd::Star).count()
            );
        }
        Some("check") => {
            use grkit_render::check::{run, Case};
            use grkit_render::optics::Index;
            let rows: usize = pos.get(1).map(|s| s.parse().unwrap()).unwrap_or(200);
            let pi = std::f64::consts::PI;
            let mut cases = Vec::new();
            for model in [Model::Gr, Model::Patch] {
                let ix1 = Index::new(model, 1.0);
                let ix3 = Index::new(model, 3.0);
                let tag = if model == Model::Gr { "gr" } else { "patch" };
                let fan_d = grkit_render::js::hypot3(0.0, -15.0, -40.0);
                cases.push((
                    tag,
                    Case {
                        name: "fan",
                        ix: ix1,
                        d: fan_d,
                        radius: 10.0,
                        step: 0.1,
                        far: 140.0,
                        frac: 0.05,
                        thmax: 1.45,
                    },
                ));
                cases.push((
                    tag,
                    Case {
                        name: "orbit",
                        ix: ix3,
                        d: 40.0,
                        radius: 8.0,
                        step: 0.1,
                        far: 170.0,
                        frac: 0.02,
                        thmax: 2.7,
                    },
                ));
                cases.push((
                    tag,
                    Case {
                        name: "sling D=14.33",
                        ix: ix3,
                        d: 14.33,
                        radius: 8.0,
                        step: 0.25,
                        far: 280.0,
                        frac: 0.02,
                        thmax: pi - 1e-3,
                    },
                ));
                cases.push((
                    tag,
                    Case {
                        name: "sling D=60",
                        ix: ix3,
                        d: 60.0,
                        radius: 8.0,
                        step: 0.25,
                        far: 280.0,
                        frac: 0.02,
                        thmax: pi - 1e-3,
                    },
                ));
            }
            println!("| scene | model | edge RK4 - exact (rad) | far dir max / median (rad) | node angle max / median (rad) | node light time max / median (m) | nodes | sweep table error (rad) |");
            println!("|---|---|---|---|---|---|---|---|");
            for (tag, c) in cases {
                let r = run(&c, rows);
                println!(
                    "| {} | {} | {:.1e} | {:.1e} / {:.1e} | {:.1e} / {:.1e} | {:.1e} / {:.1e} | {} | {:.1e} |",
                    c.name, tag, r.edge_err, r.far_max, r.far_median, r.node_theta_max, r.node_theta_median, r.node_time_max, r.node_time_median, r.nodes, r.table_err
                );
            }
            println!();
            println!("| sweep table | edge | 256 | 1024 | 4096 intervals (max error, rad; holes from θ − θc = 1e-6) |");
            println!("|---|---|---|---|---|");
            use grkit_render::exact::{Exact, SweepTable};
            for (label, model, m, d, r) in [
                ("fan star", Model::Gr, 1.0, 42.720018726587654, 10.0),
                ("fan star", Model::Patch, 1.0, 42.720018726587654, 10.0),
                ("sling periapsis", Model::Gr, 3.0, 14.33, 8.0),
                ("hole D=20m", Model::Gr, 1.0, 20.0, 0.6),
                ("hole D=5m", Model::Gr, 1.0, 5.0, 0.6),
            ] {
                let ex = Exact::new(Index::new(model, m), d, r);
                let e: Vec<f64> = [256, 1024, 4096]
                    .iter()
                    .map(|&n| SweepTable::new(ex, pi, n).max_error(5, 1e-6))
                    .collect();
                let (edge, kind) = ex.edge();
                println!(
                    "| {label} ({model:?}) | {:.4} deg, {kind:?} | {:.1e} | {:.1e} | {:.1e} |",
                    edge.to_degrees(),
                    e[0],
                    e[1],
                    e[2]
                );
            }
        }
        Some("kerr") => {
            // kerr A R THETA_DEG W H out.bin [--fov=DEG] [--ss=N] [--max-order=N] [--beta=br,bth,bph]
            //   [--yaw=DEG] [--pitch=DEG] [--ppm=preview.ppm]
            let opt = |k: &str| -> Option<String> {
                args.iter()
                    .find_map(|a| a.strip_prefix(&format!("--{k}=")).map(|s| s.to_string()))
            };
            let num = |k: &str, d: f64| opt(k).map(|s| s.parse::<f64>().unwrap()).unwrap_or(d);
            let beta = opt("beta")
                .map(|s| {
                    let v: Vec<f64> = s.split(',').map(|x| x.parse().unwrap()).collect();
                    [v[0], v[1], v[2]]
                })
                .unwrap_or([0.0; 3]);
            let cam = grkit_render::kerr::render::KerrCam {
                a: pos[1].parse().unwrap(),
                r: pos[2].parse().unwrap(),
                theta: pos[3].parse::<f64>().unwrap().to_radians(),
                w: pos[4].parse().unwrap(),
                h: pos[5].parse().unwrap(),
                fov_deg: num("fov", 60.0),
                yaw: num("yaw", 0.0).to_radians(),
                pitch: num("pitch", 0.0).to_radians(),
                beta,
                ss: num("ss", 1.0) as usize,
                max_order: num("max-order", 8.0) as u32,
            };
            let jp = pos[6].strip_suffix(".bin").unwrap_or(pos[6]).to_string() + ".json";
            let meta = J::O(vec![
                ("model", J::S("kerr".into())),
                (
                    "method",
                    method_json(grkit_render::method::kerr_camera(cam.a)),
                ),
                ("a", J::N(cam.a)),
                ("r", J::N(cam.r)),
                ("theta", J::N(cam.theta)),
                ("w", J::N(cam.w as f64)),
                ("h", J::N(cam.h as f64)),
            ]);
            std::fs::write(&jp, meta.render()).unwrap();
            let sky = grkit_render::fan::Sky::new();
            let shaded = ["shade", "frame", "disc", "exposure", "gppm"]
                .iter()
                .any(|k| opt(k).is_some());
            if shaded {
                use grkit_render::shift::{isco, BlackbodyTable, Disc, Frame, Shade};
                let shade = match opt("shade").as_deref().unwrap_or("blackbody") {
                    "none" => Shade::None,
                    "bolometric" => Shade::Bolometric,
                    "blackbody" => Shade::Blackbody,
                    s => panic!("--shade={s}: none, bolometric or blackbody"),
                };
                let frame = match opt("frame").as_deref().unwrap_or("zamo") {
                    "zamo" => Frame::Zamo,
                    "static" => Frame::Static,
                    s => panic!("--frame={s}: zamo or static"),
                };
                let disc = opt("disc").map(|s| {
                    let v: Vec<&str> = s.split(',').collect();
                    let r_in = if v[0] == "isco" {
                        isco(cam.a)
                    } else {
                        v[0].parse().unwrap()
                    };
                    let r_out: f64 = v[1].parse().unwrap();
                    let t: f64 = v.get(2).map(|x| x.parse().unwrap()).unwrap_or(10_000.0);
                    Disc::new(cam.a, r_in, r_out, t)
                });
                let sh = grkit_render::kerr::shade::Shading {
                    frame,
                    shade,
                    disc,
                    exposure: num("exposure", 1.0),
                };
                let bb = BlackbodyTable::new();
                let sc = grkit_render::kerr::shade::Shaded::new(cam, sh, &sky, &bb)
                    .expect("the static frame exists only outside the ergosurface, and |beta| < 1");
                let fr = sc.render();
                write_f32(pos[6], &fr.data);
                if let Some(p) = opt("ppm") {
                    std::fs::write(p, grkit_render::kerr::shade::ppm(&fr, cam.w, cam.h)).unwrap();
                }
                if let Some(p) = opt("gppm") {
                    let span = num("gspan", 1.0);
                    std::fs::write(p, grkit_render::kerr::shade::g_ppm(&fr, cam.w, cam.h, span))
                        .unwrap();
                }
                eprintln!(
                    "kerr shaded a={} r={} theta={} deg {}x{} ss={} cap={} {:?} {:?}: {:.3} s ({} threads)",
                    cam.a,
                    cam.r,
                    pos[3],
                    cam.w,
                    cam.h,
                    cam.ss,
                    cam.max_order,
                    frame,
                    shade,
                    fr.seconds,
                    rayon::current_num_threads()
                );
                return;
            }
            let fr = cam.render(&sky);
            write_f32(pos[6], &fr.data);
            if let Some(p) = opt("ppm") {
                std::fs::write(p, grkit_render::kerr::render::ppm(&fr, cam.w, cam.h)).unwrap();
            }
            eprintln!(
                "kerr a={} r={} theta={} deg {}x{} ss={} cap={}: {:.3} s, {} quadrature evaluations ({} threads)",
                cam.a,
                cam.r,
                pos[3],
                cam.w,
                cam.h,
                cam.ss,
                cam.max_order,
                fr.seconds,
                fr.evals,
                rayon::current_num_threads()
            );
        }
        _ => {
            eprintln!("usage: grkit-render fan|orbit|sling patch|gr|patch-local W H out.bin|outdir [y0 y1|f0 f1] [--sky=exact|pixel]\n       grkit-render kerr A R THETA_DEG W H out.bin [--fov=DEG] [--ss=N] [--max-order=N] [--beta=br,bth,bph] [--yaw=DEG] [--pitch=DEG] [--ppm=preview.ppm]\n         shift and brightness: [--shade=none|bolometric|blackbody] [--frame=zamo|static] [--disc=RIN|isco,ROUT[,TPEAK_K]] [--exposure=X] [--gppm=g.ppm] [--gspan=OCTAVES]");
            std::process::exit(2);
        }
    }
}

fn end_name(e: PathEnd) -> &'static str {
    match e {
        PathEnd::Star => "star",
        PathEnd::Time => "time",
    }
}
