//! Replay inputs that a browser page built (uniforms, tables, momenta, map texels) through the same WGSL on wgpu,
//! and check the result against the `f64` reference. This tests a page's JavaScript packing without a browser.
//!
//! `merger-replay-gpu trace DIR`: `DIR/params.bin` (176 bytes), `table.f32`, `p0.f32` (vec4 per ray) and
//! `rays.json` (`{"event": [t, x, y, z], "dirs": [[x, y, z], ...]}`: each ray's tetrad direction). Traces on the GPU
//! and compares with `f64` reference rays from the same event and directions.
//!
//! `merger-replay-gpu view DIR`: `DIR/view.bin` (208 bytes), `cube.f32`, `cube_g.f32`, `inset.f32`, `inset_g.f32`
//! (texels as the page uploads them, map A then map B) and `view.json` (`{"event": [...], "fov": deg}`), plus the
//! panorama as GRKit's procedural sky (the page's own panorama is not read). Renders the view, writes
//! `DIR/view.ppm`, and compares it with the `f64` direct reference of the same observer at the event (map A's event
//! for one map), written to `DIR/reference.ppm`.
use grkit_methods::sxs::SxsRun;
use grkit_render::merger::*;
use grkit_render::merger_map::*;
use grkit_render_gpu::merger::MergerGpu;
use grkit_render_gpu::merger_view::*;
use std::path::Path;

fn f32s(p: &Path) -> Vec<f32> {
    bytemuck::cast_slice::<u8, f32>(&std::fs::read(p).unwrap()).to_vec()
}
fn vec4s(p: &Path) -> Vec<[f32; 4]> {
    bytemuck::cast_slice::<u8, [f32; 4]>(&std::fs::read(p).unwrap()).to_vec()
}
fn nums(s: &str, key: &str) -> Vec<f64> {
    // Minimal reader for the flat number arrays these JSON files hold.
    let i = s.find(&format!("\"{key}\"")).unwrap();
    let rest = &s[i..];
    let (a, b) = (rest.find('[').unwrap(), rest.find(']').unwrap());
    rest[a + 1..b]
        .split(',')
        .filter(|x| !x.trim().is_empty())
        .map(|x| x.trim().parse().unwrap())
        .collect()
}
fn num(s: &str, key: &str) -> f64 {
    let i = s.find(&format!("\"{key}\"")).unwrap();
    let rest = &s[i + key.len() + 3..];
    let end = rest.find([',', '}']).unwrap();
    rest[..end].trim().parse().unwrap()
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let dir = Path::new(&a[2]);
    let run = SxsRun::shipped("SXS:BBH:0305").unwrap();
    let scene = Scene::build(run, 10.0, 30.0, 1800.0, 400.0);
    let gpu = MergerGpu::new().expect("no GPU adapter");
    println!("adapter: {}", gpu.adapter);
    match a[1].as_str() {
        "trace" => {
            let params = std::fs::read(dir.join("params.bin")).unwrap();
            let tbl = f32s(&dir.join("table.f32"));
            let p0 = vec4s(&dir.join("p0.f32"));
            let js = std::fs::read_to_string(dir.join("rays.json")).unwrap();
            let ev = nums(&js, "event");
            let flat: Vec<f64> = {
                let i = js.find("\"dirs\"").unwrap();
                js[i + 7..]
                    .split(|c: char| {
                        !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E')
                    })
                    .filter(|x| !x.is_empty())
                    .map(|x| x.parse().unwrap())
                    .collect()
            };
            let dirs: Vec<[f64; 3]> = flat.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
            let event = [ev[0], ev[1], ev[2], ev[3]];
            let (d, s, g, secs) = gpu.trace_raw(&params, &tbl, &p0);
            let n = dirs.len();
            let ends: Vec<RayEnd> = (0..n)
                .map(|k| RayEnd {
                    fate: d[k][3] as u8,
                    dir: if d[k][3] == 2.0 {
                        [d[k][0] as f64, d[k][1] as f64, d[k][2] as f64]
                    } else {
                        [0.0; 3]
                    },
                    g: g[k] as f64,
                    steps: s[k],
                })
                .collect();
            // The page's momenta against the Rust ones for the same directions.
            let mine = momenta(&scene, event, &dirs);
            let mut pmax: f64 = 0.0;
            for (p, q) in p0.iter().zip(&mine) {
                for i in 0..4 {
                    pmax = pmax.max((p[i] as f64 - q[i]).abs());
                }
            }
            // The same rays packed by Rust (GpuOptions::preview), to separate packing from tolerance.
            let (d2, _, g2, _) = gpu.trace(
                &scene,
                event[0],
                [event[1], event[2], event[3]],
                &mine,
                150.0,
                grkit_render_gpu::merger::GpuOptions::preview(),
            );
            let same = (0..n)
                .filter(|&k| d2[k] == d[k] && g2[k].to_bits() == g[k].to_bits())
                .count();
            println!("  page-packed vs Rust-packed GPU rays: {same} of {n} identical");
            let r = trace_dirs(&scene, event, &dirs, 150.0, &Tracing::REFERENCE);
            let rp = trace_dirs(&scene, event, &dirs, 150.0, &Tracing::PREVIEW);
            let cp = compare_maps(&r, &rp);
            println!(
                "  f64 preview vs f64 reference (tolerance alone): fate differs {}, angle {:.1e} / {:.1e} / {:.1e} / {:.1e} rad",
                cp.fate_differs, cp.angle[0], cp.angle[1], cp.angle[2], cp.angle[3]
            );
            let c = compare_maps(&r, &ends);
            println!(
                "page trace at t {:.1}: {n} rays in {secs:.3} s; momenta differ from Rust by ≤ {pmax:.1e}; vs f64 \
                 reference: fate differs {} ({:.3} %), angle {:.1e} / {:.1e} / {:.1e} / {:.1e} rad, g max rel {:.1e}",
                event[0],
                c.fate_differs,
                100.0 * c.fate_differs as f64 / n as f64,
                c.angle[0],
                c.angle[1],
                c.angle[2],
                c.angle[3],
                c.g_max_rel
            );
        }
        "view" => {
            let vb = std::fs::read(dir.join("view.bin")).unwrap();
            let p: ViewParams = *bytemuck::from_bytes(&vb);
            let js = std::fs::read_to_string(dir.join("view.json")).unwrap();
            let ev = nums(&js, "event");
            let fov = num(&js, "fov");
            let cube = vec4s(&dir.join("cube.f32"));
            let cube_g = f32s(&dir.join("cube_g.f32"));
            let inset = vec4s(&dir.join("inset.f32"));
            let inset_g = f32s(&dir.join("inset_g.f32"));
            let mb = MapBuffers {
                cube: &cube,
                cube_g: &cube_g,
                inset: &inset,
                inset_g: &inset_g,
            };
            let sky = Panorama::grkit(2048, 1024);
            // GRKit's sky in its own orientation: identity rotation, no longitude offset.
            let q = ViewParams {
                sky0: [1.0, 0.0, 0.0, 0.0],
                sky1: [0.0, 1.0, 0.0, 0.0],
                sky2: [0.0, 0.0, 1.0, 0.0],
                lon0: 0.0,
                maps: 1,
                ..p
            };
            let (img, secs) = gpu.view(q, &mb, None, &sky);
            let v3 = |x: [f32; 4]| [x[0] as f64, x[1] as f64, x[2] as f64];
            let obs = Observer {
                right: v3(p.right),
                up: v3(p.up),
                fwd: v3(p.fwd),
                beta: v3(p.beta),
                w: p.width as usize,
                h: p.height as usize,
                fov_deg: fov,
            };
            let event = [ev[0], ev[1], ev[2], ev[3]];
            let (r, tr) = direct_reference(
                &scene,
                event,
                &obs,
                &sky,
                p.gain as f64,
                &Tracing::REFERENCE,
            );
            let (mut l8, mut l32) = (0, 0);
            for (x, y) in img.iter().zip(&r) {
                let m = (0..3)
                    .map(|c| (x[c] as i32 - y[c] as i32).abs())
                    .max()
                    .unwrap();
                l8 += (m >= 8) as usize;
                l32 += (m >= 32) as usize;
            }
            let n = (obs.w * obs.h) as f64;
            println!(
                "page view {}×{} at t {:.1}: rendered in {secs:.3} s; f64 direct {tr:.1} s; pixels ≥8 {:.2} %, ≥32 {:.2} %",
                obs.w,
                obs.h,
                event[0],
                100.0 * l8 as f64 / n,
                100.0 * l32 as f64 / n
            );
            let ppm = |px: Vec<[u8; 3]>| {
                let mut o = format!("P6\n{} {}\n255\n", obs.w, obs.h).into_bytes();
                for c in px {
                    o.extend_from_slice(&c);
                }
                o
            };
            std::fs::write(
                dir.join("view.ppm"),
                ppm(img.iter().map(|x| [x[0], x[1], x[2]]).collect()),
            )
            .unwrap();
            std::fs::write(dir.join("reference.ppm"), ppm(r)).unwrap();
        }
        _ => panic!("trace | view"),
    }
}
