//! Error against time for every CPU engine, on the rays of a picture: `cargo run --release --example view_bench [W H]`.
//! One thread and all threads. Rough: the best of three runs on whatever machine this is.
use grkit_exotic::bubble::{hamilton as warp, meridian, optics, Eye, Flight};
use grkit_exotic::camera::{Camera, Lens};
use grkit_exotic::hit::compare;
use grkit_exotic::hole::{binet, closed, hamilton, Inside, WhiteHole};
use grkit_exotic::Hit;
use grkit_warp::Flow;
use rayon::prelude::*;
use std::time::Instant;

type Run<'a> = Box<dyn Fn(&[[f64; 3]], &mut [Hit]) + Sync + 'a>;

fn timed(d: &[[f64; 3]], f: &Run) -> (Vec<Hit>, f64) {
    let mut out = vec![Hit::DARK; d.len()];
    let mut best = f64::INFINITY;
    for _ in 0..3 {
        let t = Instant::now();
        d.par_chunks(64)
            .zip(out.par_chunks_mut(64))
            .for_each(|(d, o)| f(d, o));
        best = best.min(t.elapsed().as_secs_f64());
    }
    (out, best)
}
fn one<'a>(f: impl Fn(&[f64; 3]) -> Hit + Sync + 'a) -> Run<'a> {
    Box::new(move |d, o| {
        for (d, o) in d.iter().zip(o) {
            *o = f(d);
        }
    })
}
fn eights<'a>(f: impl Fn(&[[f64; 3]], &mut [Hit]) + Sync + 'a) -> Run<'a> {
    Box::new(move |d, o| {
        for (d, o) in d.chunks(8).zip(o.chunks_mut(8)) {
            f(d, o);
        }
    })
}

fn report(scene: &str, d: &[[f64; 3]], best: &[Hit], runs: &[(String, Run)]) {
    let single = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    for (name, f) in runs {
        let few = &d[..d.len() / 4];
        let t1 = single.install(|| timed(few, f)).1 / few.len() as f64 * 1e6;
        let (h, t) = timed(d, f);
        let c = compare(&h, best);
        println!(
            "{scene}\t{name}\t{t1:.3}\t{:.3}\t{:.1e}\t{:.1e}\t{:.1e}\t{}",
            t / d.len() as f64 * 1e6,
            c.angle.median,
            c.angle.p99,
            c.angle.max,
            c.fate
        );
    }
}

fn main() {
    let a: Vec<usize> = std::env::args()
        .skip(1)
        .filter_map(|s| s.parse().ok())
        .collect();
    let (w, h) = if a.len() == 2 {
        (a[0], a[1])
    } else {
        (256, 144)
    };
    let cam = |fov, look| Camera {
        w,
        h,
        ss: 1,
        lens: Lens::Flat(fov),
        look,
        up: [0.0, 0.0, 1.0],
    };
    println!("{w}x{h}, {} threads", rayon::current_num_threads());
    println!("scene\tengine\tus/ray, 1 thread\tus/ray, all\tangle median\tp99\tmax\tfates differ");
    for (name, s) in [
        (
            "white hole, dust at 2",
            WhiteHole::neutral(15.0, Inside::Dust(2.0)).unwrap(),
        ),
        ("charged hole, 0.8", WhiteHole::charged(0.8, 15.0).unwrap()),
    ] {
        let d = cam(80.0, [-1.0, 0.0, 0.0]).directions();
        let best: Vec<Hit> = d.par_iter().map(|d| closed::ray(&s, d)).collect();
        let s = &s;
        let mut runs: Vec<(String, Run)> =
            vec![("closed form".into(), one(move |d| closed::ray(s, d)))];
        for n in [6.0, 12.0, 24.0, 48.0, 96.0] {
            runs.push((
                format!("steps, n = {n}"),
                eights(move |d, o| {
                    binet::batch(s, d, n, o);
                }),
            ));
        }
        for tol in [1e-6, 1e-9, 1e-12] {
            runs.push((
                format!("four dimensions, {tol:e}"),
                one(move |d| hamilton::ray(s, d, tol).hit),
            ));
        }
        report(name, &d, &best, &runs);
    }
    for (name, v, flow, eye, look, fov) in [
        (
            "passenger, v = 2",
            2.0,
            Flow::Alcubierre,
            Eye::Centre,
            [1.0, 0.0, 0.0],
            100.0,
        ),
        (
            "outside, v = 2",
            2.0,
            Flow::Alcubierre,
            Eye::Outside([-8.0, -4.0, 0.0]),
            [0.0, 1.0, 0.0],
            110.0,
        ),
        (
            "outside, v = 2, Natario",
            2.0,
            Flow::Natario,
            Eye::Outside([-8.0, -4.0, 0.0]),
            [0.0, 1.0, 0.0],
            110.0,
        ),
    ] {
        let f = Flight::new(v, flow, 1.0, 1.5, 0.4, eye).unwrap();
        // only rays that meet the bubble: the others cost nothing and have no error
        let d: Vec<_> = cam(fov, look)
            .directions()
            .into_iter()
            .filter(|d| eye == Eye::Centre || f.entry(&f.at(), &d.map(|c| -c)).is_some())
            .collect();
        let best: Vec<Hit> = d.par_iter().map(|d| warp::ray(&f, d, 1e-13).hit).collect();
        let f = &f;
        let table = (eye == Eye::Centre).then(|| meridian::Table::new(f, 4096, 48.0));
        let mut runs: Vec<(String, Run)> = Vec::new();
        if let Some(t) = &table {
            runs.push(("table of 4096".into(), one(move |d| t.ray(d))));
        }
        for n in [6.0, 12.0, 24.0, 48.0, 96.0] {
            runs.push((
                format!("optics, n = {n}"),
                eights(move |d, o| {
                    optics::batch(f, d, n, o);
                }),
            ));
        }
        for tol in [1e-6, 1e-9, 1e-12] {
            runs.push((
                format!("four dimensions, {tol:e}"),
                one(move |d| warp::ray(f, d, tol).hit),
            ));
        }
        report(name, &d, &best, &runs);
    }
}
