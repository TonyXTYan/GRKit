//! `exotic.*`: the views of `grkit-exotic`.

use grkit_exotic::bubble::{hamilton, optics, Eye, Flight};
use grkit_exotic::hole::{closed, Inside, WhiteHole};
use grkit_exotic::outburst::{surface, Outburst};
use grkit_exotic::voyage::{self, Voyage, World};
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
        // v, distance, ramp, the eye on the axis and which way it looks, time | when the light left the ship, shift, both
        // engines; the stop; place and speed at the time
        "trip" => {
            let w = World {
                at: [0.0, 9.0, 0.0],
                radius: 0.0,
            };
            let s = Voyage {
                v: a[0],
                flow: Flow::Alcubierre,
                inner: 1.0,
                outer: 1.5,
                ship: 0.4,
                hull: Default::default(),
                length: a[1],
                ramp: a[2],
                worlds: [w; 2],
            }
            .new()
            .expect("a trip");
            let (eye, d) = (voyage::Eye::At([a[3], 0.0, 0.0]), [a[4], 0.0, 0.0]);
            let (p, q) = (
                s.optics(a[5], eye, &d, 400.0),
                s.hamilton(a[5], eye, &d, 1e-12).0,
            );
            vec![p.left, p.g, q.left, q.g, s.stop(), s.place(a[5]), s.speed(a[5])]
        }
        _ => panic!("exotic.{name}"),
    }
}
