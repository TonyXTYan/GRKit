//! The numbers of `docs/exotic-views.md`.
use grkit_exotic::bubble::{optics, Eye, Flight};
use grkit_exotic::camera::{Camera, Lens};
use grkit_exotic::hole::{disc_shifts, Inside, WhiteHole};
use grkit_exotic::outburst::Outburst;
use grkit_exotic::voyage;
use grkit_exotic::{Fate, Hit};
use grkit_warp::Flow;
use rayon::prelude::*;

fn main() {
    println!("white hole, eye at r = 15: disc and shifts of dust");
    for r in [2.0, 1.0, 0.5, 0.2, 0.05] {
        let s = WhiteHole::neutral(15.0, Inside::Dust(r)).unwrap();
        let (m, e) = disc_shifts(&s, r);
        println!(
            "  dust at {r}: middle {m:.4}, edge {e:.4}; disc {:.3} deg across",
            2.0 * s.edge().to_degrees()
        );
    }
    for q in [0.8, 0.99] {
        let s = WhiteHole::charged(q, 15.0).unwrap();
        println!(
            "  Q = {q}: disc {:.3} deg across, b_c = {:.6}",
            2.0 * s.edge().to_degrees(),
            s.b_edge()
        );
    }
    let o = Outburst::new(30.0, 10.0).unwrap();
    println!(
        "ball to r = 10 seen from 30: first light at {:.3}",
        o.first_light()
    );
    for t in [
        -30.1, -30.0, -29.0, -27.0, -20.0, 0.0, 20.0, 40.0, 50.0, 60.0,
    ] {
        let h = o.ray(t, &[-1.0, 0.0, 0.0], 60.0);
        println!("  tau {t}: middle {:?} g = {:.4}", h.fate, h.g);
    }
    println!("a bubble going by at distance 4, eye outside: what the pixels end on");
    let cam = Camera {
        w: 320,
        h: 180,
        ss: 1,
        lens: Lens::Flat(110.0),
        look: [0.0, 1.0, 0.0],
        up: [0.0, 0.0, 1.0],
    };
    let d = cam.directions();
    for flow in [Flow::Alcubierre, Flow::Natario] {
        for (v, t) in [
            (0.5, 2.0),
            (1.5, 3.2),
            (2.0, 2.13),
            (2.0, 2.3),
            (2.0, 3.0),
            (2.0, 4.0),
            (2.0, 5.0),
        ] {
            let f = Flight::new(v, flow, 1.0, 1.5, 0.4, Eye::Outside([-v * t, -4.0, 0.0])).unwrap();
            let mut o = vec![Hit::DARK; d.len()];
            d.par_chunks(8).zip(o.par_chunks_mut(8)).for_each(|(d, o)| {
                optics::batch(&f, d, 48.0, o);
            });
            let e = |i: usize| f.energy(&d[i].map(|c| -c));
            let n = |k: &dyn Fn(usize) -> bool| (0..d.len()).filter(|&i| k(i)).count();
            let meets = |i: usize| f.entry(&f.at(), &d[i].map(|c| -c)).is_some();
            let gs: Vec<f64> = (0..d.len())
                .filter(|&i| o[i].fate == Fate::Surface)
                .map(|i| o[i].g)
                .collect();
            println!("  {flow:?} v={v} t={t}: {} rays meet the bubble; E<0: {}; ship: {} (of them E<0: {}), g {:.3}..{:.3}; dark: {}; sky with g<1e-2: {}, of them E<0: {}",
                n(&meets), n(&|i| meets(i) && e(i) < 0.0), gs.len(), n(&|i| o[i].fate == Fate::Surface && e(i) < 0.0),
                gs.iter().copied().fold(f64::INFINITY, f64::min), gs.iter().copied().fold(0.0, f64::max),
                n(&|i| o[i].fate == Fate::Dark), n(&|i| o[i].fate == Fate::Sky && o[i].g < 1e-2), n(&|i| o[i].fate == Fate::Sky && o[i].g < 1e-2 && e(i) < 0.0));
        }
    }
    println!("fastest flow against the bubble, |beta - v x| inside the wall, over v x: Natario's wall 1 to outer");
    for outer in [1.5, 2.0, 3.0, 4.0] {
        let f = Flight::new(1.0, Flow::Natario, 1.0, outer, 0.0, Eye::Centre).unwrap();
        let b = f.bubble();
        let m = (1..2000)
            .map(|i| 1.0 + (outer - 1.0) * i as f64 / 2000.0)
            .map(|r| (b.beta(&[0.0, r, 0.0])[0] - 1.0).abs())
            .fold(0.0, f64::max);
        println!(
            "  outer {outer}: {m:.4} v, so faster than light for v > {:.4}",
            1.0 / m
        );
    }

    println!("\nA trip, v = 2, distance 16, ramps 2: the ship's clock as seen on the axis");
    let w = voyage::World {
        at: [0.0, 9.0, 0.0],
        radius: 0.0,
    };
    let s = voyage::Voyage {
        v: 2.0,
        flow: Flow::Alcubierre,
        inner: 1.0,
        outer: 1.5,
        ship: 0.4,
        hull: Default::default(),
        length: 16.0,
        ramp: 2.0,
        worlds: [w; 2],
    }
    .new()
    .unwrap();
    for (name, x, d) in [
        ("origin, 5 behind", -5.0, 1.0),
        ("destination, 5 ahead", 21.0, -1.0),
    ] {
        // when a reading of the clock is seen: the readings come in order
        let look = |t: f64| s.optics(t, voyage::Eye::At([x, 0.0, 0.0]), &[d, 0.0, 0.0], 96.0);
        let when = |left: f64| {
            let (mut a, mut b) = (0.0, 60.0);
            for _ in 0..60 {
                let m = 0.5 * (a + b);
                if look(m).left < left {
                    a = m;
                } else {
                    b = m;
                }
            }
            b
        };
        for left in [-5.0, -1.0, 0.0, 1.0, 5.0, 8.0, 9.0, 9.5, 10.0] {
            let t = when(left);
            println!("  {name}: {left:5} seen at {t:.9}, g = {:.4e}", look(t).g);
        }
    }
}
