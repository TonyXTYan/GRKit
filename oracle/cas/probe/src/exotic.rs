//! `exotic.*`: the views of `grkit-exotic`.

use grkit_exotic::bubble::{hamilton, optics, Eye, Flight};
use grkit_exotic::hole::{closed, Inside, WhiteHole};
use grkit_exotic::outburst::{surface, Outburst};
use grkit_exotic::Hit;
use grkit_warp::Flow;

pub fn call(name: &str, a: &[f64]) -> Vec<f64> {
    match name {
        // charge, eye, where the dust shines, direction | went in, angle, shift
        "sweep" => {
            let s = if a[0] > 0.0 {
                WhiteHole::charged(a[0], a[1])
            } else {
                WhiteHole::neutral(a[1], Inside::Dust(a[2]))
            }
            .expect("a scene");
            let d = [a[3], a[4], a[5]];
            let (inside, phi) = closed::sweep(&s, &s.launch(&d));
            vec![inside as u8 as f64, phi, closed::ray(&s, &d).g]
        }
        "surface" => {
            let (u, r) = surface(a[0], a[1]);
            vec![u, r]
        }
        // eye, largest radius, clock, direction | first light, what is met, shift
        "burst" => {
            let o = Outburst::new(a[0], a[1]).expect("a scene");
            let h = o.ray(a[2], &[a[3], a[4], a[5]], 100.0);
            vec![o.first_light(), h.fate as u8 as f64, h.g]
        }
        // flow, v, direction | direction and shift by both engines
        "passenger" => {
            let flow = if a[0] == 0.0 {
                Flow::Alcubierre
            } else {
                Flow::Natario
            };
            let f = Flight::new(a[1], flow, 1.0, 1.5, 0.0, Eye::Centre).expect("a scene");
            let d = [a[2], a[3], a[4]];
            let mut o = [Hit::DARK];
            optics::batch(&f, &[d], 200.0, &mut o);
            let h = hamilton::ray(&f, &d, 1e-12).hit;
            let v = |h: Hit| [h.dir[0], h.dir[1], h.dir[2], h.g];
            [v(o[0]), v(h)].concat()
        }
        _ => panic!("exotic.{name}"),
    }
}
