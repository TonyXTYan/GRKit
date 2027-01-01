//! `grkit-exotic SCENE OUT.ppm [--key=value …]` — see `usage`.
use grkit_exotic::bubble::{hamilton as warp_hamilton, meridian, optics, Eye, Flight};
use grkit_exotic::camera::{cross, unit, Camera, Lens};
use grkit_exotic::hit::{Fate, Hit};
use grkit_exotic::hole::{binet, closed, hamilton, Inside, WhiteHole};
use grkit_exotic::outburst::Outburst;
use grkit_exotic::paint::{ppm, Palette};
use grkit_exotic::voyage::{self, Seen, Voyage, What, World};
use grkit_warp::Flow;
use rayon::prelude::*;
use std::time::Instant;

const USAGE: &str = "grkit-exotic SCENE OUT.ppm [--w=960 --h=540 --ss=2 --fov=60 --exposure=1 --grid=1]
  hole      --r=15 --inside=dark|RADIUS (dust shining at that radius) or --q=0.8 (the sky of another universe)
            --engine=closed|binet|hamilton
  outburst  --r=30 --rmax=10 --tau=T          one moment
            --from=T --to=T --frames=N        a clip: OUT is a folder
  passenger --v=2 --flow=alcubierre|natario --look=ahead|astern|side --dome=180
  outside   --v=2 --flow=… --x=-3 --d=4 --ship=0.4   the eye at (x, d) from the bubble, looking across its path
            --from=T --to=T --frames=N        a clip: t is 0 at the closest approach
  voyage    --v=2 --length=16 --ramp=2 --who=origin|destination|traveller --look=ahead|astern --t=T
            --from=T --to=T --frames=N        a clip; what is seen of each body, and from when, goes to standard output
  Bubble walls: --inner=1 --outer=1.5. Engines there: --engine=optics|hamilton";

struct Args(Vec<String>);
impl Args {
    fn text(&self, k: &str) -> Option<&str> {
        self.0
            .iter()
            .find_map(|a| a.strip_prefix("--")?.strip_prefix(k)?.strip_prefix('='))
    }
    fn num(&self, k: &str, or: f64) -> f64 {
        self.text(k)
            .map(|v| {
                v.parse()
                    .unwrap_or_else(|_| fail(&format!("--{k} needs a number")))
            })
            .unwrap_or(or)
    }
}
fn fail(why: &str) -> ! {
    eprintln!("{why}\n{USAGE}");
    std::process::exit(2)
}

fn lanes(d: &[[f64; 3]], f: impl Fn(&[[f64; 3]], &mut [Hit]) + Sync) -> Vec<Hit> {
    let mut out = vec![Hit::DARK; d.len()];
    d.par_chunks(8)
        .zip(out.par_chunks_mut(8))
        .with_min_len(64)
        .for_each(|(d, o)| f(d, o));
    out
}

fn main() {
    let a = Args(std::env::args().skip(1).collect());
    let pos: Vec<&String> = a.0.iter().filter(|s| !s.starts_with("--")).collect();
    if pos.len() != 2 {
        fail("a scene and a file, please");
    }
    let (scene, out) = (pos[0].as_str(), pos[1].as_str());
    let mut cam = Camera {
        w: a.num("w", 960.0) as usize,
        h: a.num("h", 540.0) as usize,
        ss: (a.num("ss", 2.0) as usize).max(1),
        lens: Lens::Flat(a.num("fov", 60.0)),
        look: [-1.0, 0.0, 0.0],
        up: [0.0, 0.0, 1.0],
    };
    let mut pal = Palette::default();
    pal.exposure = a.num("exposure", 1.0);
    pal.grid = a.num("grid", 1.0) != 0.0;
    let frames = a.num("frames", 0.0) as usize;
    let span = (a.num("from", 0.0), a.num("to", 0.0));
    let time = |i: usize| span.0 + (span.1 - span.0) * i as f64 / (frames.max(2) - 1) as f64;
    let save = |path: &str, cam: &Camera, hits: &[Hit], ship: bool| {
        std::fs::write(path, ppm(cam.w, cam.h, &pal.picture(cam, hits, ship)))
            .unwrap_or_else(|e| fail(&format!("{path}: {e}")));
    };
    let clip = |cam: &Camera, i: usize, h: &[Hit], base: &[Hit], old: Option<&[u8]>, ship: bool| {
        let px = pal.repaint(cam, h, ship, old.map(|o| (base, o)));
        let path = format!("{out}/{i:04}.ppm");
        std::fs::write(&path, ppm(cam.w, cam.h, &px))
            .unwrap_or_else(|e| fail(&format!("{path}: {e}")));
    };
    let flow = match a.text("flow").unwrap_or("alcubierre") {
        "alcubierre" => Flow::Alcubierre,
        "natario" => Flow::Natario,
        _ => fail("no such flow"),
    };
    let flight = |eye: Eye| {
        Flight::new(
            a.num("v", 2.0),
            flow,
            a.num("inner", 1.0),
            a.num("outer", 1.5),
            a.num("ship", 0.4),
            eye,
        )
        .unwrap_or_else(|| fail("no such bubble"))
    };
    let fine = a.num("fine", 24.0);
    let fly = |f: &Flight, d: &[[f64; 3]]| match a.text("engine").unwrap_or("optics") {
        "optics" => lanes(d, |d, o| {
            optics::batch(f, d, fine, o);
        }),
        "hamilton" => d
            .par_iter()
            .map(|d| warp_hamilton::ray(f, d, 1e-9).hit)
            .collect(),
        _ => fail("no such engine"),
    };
    let t0 = Instant::now();
    match scene {
        "hole" => {
            let (r, q) = (a.num("r", 15.0), a.num("q", 0.0));
            let s = if q > 0.0 {
                WhiteHole::charged(q, r)
            } else if a.text("inside") == Some("dark") {
                WhiteHole::neutral(r, Inside::Dark)
            } else {
                WhiteHole::neutral(r, Inside::Dust(a.num("inside", 2.0)))
            }
            .unwrap_or_else(|| fail("no such white hole"));
            let d = cam.directions();
            let hits: Vec<Hit> = match a.text("engine").unwrap_or("closed") {
                "closed" => d.par_iter().map(|d| closed::ray(&s, d)).collect(),
                "binet" => lanes(&d, |d, o| {
                    binet::batch(&s, d, fine, o);
                }),
                "hamilton" => d
                    .par_iter()
                    .map(|d| hamilton::ray(&s, d, 1e-9).hit)
                    .collect(),
                _ => fail("no such engine"),
            };
            save(out, &cam, &hits, false);
        }
        "outburst" => {
            let s = Outburst::new(a.num("r", 30.0), a.num("rmax", 10.0))
                .unwrap_or_else(|| fail("no such ball"));
            eprintln!("first light at {:.3} M", s.first_light());
            let d = cam.directions();
            if frames == 0 {
                let tau = a.num("tau", 0.0);
                let t = s.table(tau, 40.0);
                let h: Vec<Hit> = match a.text("engine") {
                    Some("rays") => d.par_iter().map(|d| s.ray(tau, d, 40.0)).collect(),
                    _ => d.par_iter().map(|d| t.ray(d)).collect(),
                };
                save(out, &cam, &h, false);
            }
            // what the ball never covers is painted once
            let base: Vec<Hit> = d.par_iter().map(|d| closed::ray(&s.hole, d)).collect();
            let old = (frames > 0).then(|| pal.picture(&cam, &base, false));
            for i in 0..frames {
                let t = s.table(time(i), 16.0);
                let h: Vec<Hit> = d.par_iter().map(|d| t.ray(d)).collect();
                clip(&cam, i, &h, &base, old.as_deref(), false);
            }
        }
        "passenger" => {
            let f = flight(Eye::Centre);
            cam.look = match a.text("look").unwrap_or("ahead") {
                "ahead" => [1.0, 0.0, 0.0],
                "astern" => [-1.0, 0.0, 0.0],
                "side" => [0.0, 1.0, 0.0],
                _ => fail("look ahead, astern or side"),
            };
            if let Some(d) = a.text("dome") {
                cam.lens = Lens::Dome(d.parse().unwrap_or(180.0));
            }
            let d = cam.directions();
            let h = if a.text("engine").is_some() {
                fly(&f, &d)
            } else {
                let t = meridian::Table::new(&f, 4096, fine);
                d.par_iter().map(|d| t.ray(d)).collect()
            };
            save(out, &cam, &h, false);
        }
        "outside" => {
            let d = a.num("d", 4.0);
            // the eye beside the path; the bubble flies towards +x, to the right of a picture looking at the path
            cam.look = unit([a.num("aim", 0.0), 1.0, 0.0]);
            cam.up = [0.0, 0.0, 1.0];
            debug_assert!(cross(&cam.look, &cam.up)[0] > 0.0);
            let dirs = cam.directions();
            let v = a.num("v", 2.0);
            if frames == 0 {
                let f = flight(Eye::Outside([a.num("x", -3.0), -d, 0.0]));
                save(out, &cam, &fly(&f, &dirs), true);
            }
            let base: Vec<Hit> = dirs
                .par_iter()
                .map(|d| Hit {
                    fate: Fate::Sky,
                    dir: *d,
                    g: 1.0,
                })
                .collect();
            let old = (frames > 0).then(|| pal.picture(&cam, &base, true));
            for i in 0..frames {
                let f = flight(Eye::Outside([-v * time(i), -d, 0.0]));
                clip(&cam, i, &fly(&f, &dirs), &base, old.as_deref(), true);
            }
        }
        "voyage" => {
            let length = a.num("length", 16.0);
            let world = |x: f64| World {
                at: [x, 3.3, -0.6],
                radius: 1.5,
            };
            let s = Voyage {
                v: a.num("v", 2.0),
                flow,
                inner: a.num("inner", 1.0),
                outer: a.num("outer", 1.5),
                ship: a.num("ship", 0.4),
                hull: Default::default(),
                length,
                ramp: a.num("ramp", 2.0),
                worlds: [world(0.0), world(length)],
            }
            .new()
            .unwrap_or_else(|| fail("no such trip"));
            let (off, side, up) = (a.num("off", 5.0), a.num("side", 2.5), a.num("above", 0.5));
            let aim = a.num("aim", 0.42);
            let astern = a.text("look") == Some("astern");
            let (eye, look) = match a.text("who").unwrap_or("traveller") {
                "origin" => (voyage::Eye::At([-off, -side, up]), [1.0, aim, -0.08]),
                "destination" => (
                    voyage::Eye::At([length + off, -side, up]),
                    [-1.0, aim, -0.08],
                ),
                "traveller" => (
                    voyage::Eye::Traveller,
                    [if astern { -1.0 } else { 1.0 }, 0.0, 0.0],
                ),
                _ => fail("who looks: origin, destination or traveller"),
            };
            cam.look = unit(look);
            cam.up = unit(cross(&cross(&cam.look, &[0.0, 0.0, 1.0]), &cam.look));
            let held = a.num("held", 1e9);
            let d = cam.directions();
            let see = |t: f64| -> Vec<Seen> {
                d.par_iter()
                    .map(|d| match a.text("engine").unwrap_or("optics") {
                        "optics" => s.optics_until(t, eye, d, fine, held),
                        "hamilton" => s.hamilton(t, eye, d, 1e-9).0,
                        _ => fail("no such engine"),
                    })
                    .collect()
            };
            // one line a frame: the time, then body, share of the rays, when the light left (first, median, last), median g
            let tell = |t: f64, h: &[Seen]| {
                let mut line = format!("{t:.4}");
                for (w, name) in [
                    (What::Ship, "ship"),
                    (What::Origin, "origin"),
                    (What::Destination, "destination"),
                    (What::Dark, "dark"),
                ] {
                    let mut l: Vec<(f64, f64)> = h
                        .iter()
                        .filter(|h| h.what == w)
                        .map(|h| (h.left, h.g))
                        .collect();
                    if l.is_empty() {
                        continue;
                    }
                    l.sort_by(|a, b| a.0.total_cmp(&b.0));
                    let (n, share) = (l.len(), l.len() as f64 / h.len() as f64);
                    let mut g: Vec<f64> = l.iter().map(|x| x.1).collect();
                    g.sort_by(f64::total_cmp);
                    line += &format!(
                        " {name} {share:.3e} {:.3} {:.3} {:.3} {:.4e}",
                        l[0].0,
                        l[n / 2].0,
                        l[n - 1].0,
                        g[n / 2]
                    );
                }
                println!("{line}");
            };
            let write = |path: &str, px: &[u8]| {
                std::fs::write(path, ppm(cam.w, cam.h, px))
                    .unwrap_or_else(|e| fail(&format!("{path}: {e}")));
            };
            if frames == 0 {
                let t = a.num("t", 0.0);
                let h = see(t);
                tell(t, &h);
                write(out, &pal.develop(&cam, &h, |h| pal.trip(h), None));
            }
            // pixels whose rays end as in the frame before are copied
            let mut old: Option<(Vec<Seen>, Vec<u8>)> = None;
            for i in 0..frames {
                let h = see(time(i));
                tell(time(i), &h);
                let px = pal.develop(
                    &cam,
                    &h,
                    |h| pal.trip(h),
                    old.as_ref().map(|o| (&o.0[..], &o.1[..])),
                );
                write(&format!("{out}/{i:04}.ppm"), &px);
                old = Some((h, px));
            }
        }
        _ => fail("no such scene"),
    }
    eprintln!("{:.2} s", t0.elapsed().as_secs_f64());
}
