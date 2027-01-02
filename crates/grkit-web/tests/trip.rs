//! What the labs' numbers of the trip are worth: the same rays by the engine that knows only the metric.
use grkit_exotic::voyage::{Seen, What};
use grkit_warp::Flow;
use grkit_web::trip::*;

/// Clocks and colours that the views are told to show, against Hamilton's equations for the metric itself.
#[test]
fn told_by_another_engine() {
    for (v, length) in [(0.8, 16.0), (2.0, 16.0), (3.0, 24.0)] {
        let s = trip(v, length, Flow::Alcubierre).unwrap();
        for view in View::ALL {
            let cam = camera(&s, view, 90.0, 96, 54, 1);
            for t in [0.5, 4.0, 9.0, 14.0, 22.0] {
                let a = look(&s, view, t, &cam, 12.0);
                let b: Vec<Seen> = (0..cam.rays())
                    .map(|i| {
                        // only what meets a body: that is what the numbers are about
                        if matches!(a[i].what, What::Sky | What::Dark) {
                            a[i]
                        } else {
                            let d = cam.ray(i).unwrap();
                            // the light that passes the path at t gets to the eye later
                            let late = if view == View::Now {
                                aside(&s, view) / d[1]
                            } else {
                                0.0
                            };
                            s.hamilton(t + late, eye(&s, view), &d, 1e-9).0
                        }
                    })
                    .collect();
                for what in [What::Ship, What::Origin, What::Destination] {
                    let (x, y) = (told(&a, what), told(&b, what));
                    assert!(
                        (x.share - y.share).abs() <= 3.0 / cam.rays() as f64,
                        "{v} {view:?} {t} {what:?} {x:?} {y:?}"
                    );
                    if x.share * cam.rays() as f64 > 8.0 {
                        assert!(
                            (x.left[1] - y.left[1]).abs() < 0.02,
                            "{v} {view:?} {t} {what:?} {x:?} {y:?}"
                        );
                        assert!(
                            (x.g / y.g - 1.0).abs() < 0.01,
                            "{v} {view:?} {t} {what:?} {x:?} {y:?}"
                        );
                    }
                }
            }
        }
    }
}

/// The cruise as the text beside the lab has it: seen from the origin at 1/(1 + v), and the clock ahead at 1 + v.
#[test]
fn the_cruise() {
    let s = trip(2.0, 40.0, Flow::Alcubierre).unwrap();
    let one = |view, t, what| {
        told(
            &look(&s, view, t, &camera(&s, view, 90.0, 160, 90, 1), 12.0),
            what,
        )
    };
    let ship = one(View::Origin, 40.0, What::Ship);
    assert!((ship.g - 1.0 / 3.0).abs() < 0.02, "{ship:?}");
    let ahead = one(View::Ahead, 8.0, What::Destination);
    assert!((ahead.g - 3.0).abs() < 0.05, "{ahead:?}");
}

/// The side view with the light's time taken off: the ship is seen where it is at that moment all the way, whatever its speed, but for the piece by which the bubble carries its light along, and with
/// the clock of that moment, give or take its own size and the worlds' distance from the path.
#[test]
fn where_it_is_now() {
    for (v, length) in [(0.8, 16.0), (2.0, 16.0), (4.0, 24.0), (4.0, 30.0)] {
        let s = trip(v, length, Flow::Alcubierre).unwrap();
        let (w, h) = (660, 132);
        let cam = camera(&s, View::Now, 30.0, w, h, 1);
        for i in 0..=12 {
            let t = -1.0 + (s.stop() + 3.0) * i as f64 / 12.0;
            let seen = look(&s, View::Now, t, &cam, 8.0);
            // the places on the path that its pixels have
            let mut x: Vec<f64> = (0..w * h)
                .filter(|&i| seen[i].what == What::Ship)
                .map(|i| (length + 6.0) * ((i % w) as f64 + 0.5) / w as f64 - 3.0)
                .collect();
            assert!(x.len() > 40, "{v} {t}: in sight");
            x.sort_by(f64::total_cmp);
            let off = x[x.len() / 2] - s.place(t);
            assert!(off > -0.7 && off < 1.15 * v + 0.1, "{v} {t}: {off}");
            let clock = |what| told(&seen, what).left[1] - t;
            assert!(clock(What::Ship).abs() < 0.35, "{v} {t}");
            // the worlds stand 3.3 behind the path, and a part of one may be seen through the bubble
            for what in [What::Origin, What::Destination] {
                assert!(clock(what) < -1.8 && clock(what) > -5.0, "{v} {t} {what:?}");
            }
        }
    }
}

/// From the side. At cruising speed the bubble is at rest to whoever goes with it, so p (1 − v n) is kept along a ray, with n the part of its direction along the way: light of the
/// ship comes with 1/(1 − v n) times its frequency, and faster than light only at more than acos(1/v) from the way ahead. So the ship is seen waiting, then out on the path, for a
/// moment both at once, and never going back. It comes up blue and goes red, and where it is seen is where straight light allows.
#[test]
fn from_the_side() {
    for (v, length) in [(0.8, 16.0), (2.0, 16.0), (4.0, 24.0)] {
        let s = trip(v, length, Flow::Alcubierre).unwrap();
        let cam = camera(&s, View::Side, 30.0, 330, 66, 1);
        let (from, to) = (s.ramp, s.stop() - s.ramp);
        let (mut last, mut rays, mut colours) = (f64::NEG_INFINITY, 0, Vec::new());
        for i in 0..90 {
            let t = 0.5 * i as f64;
            let seen = look(&s, View::Side, t, &cam, 8.0);
            let ship = told(&seen, What::Ship);
            if ship.share * (cam.rays() as f64) < 8.0 {
                continue;
            }
            assert!(ship.left[1] > last, "{v} {t}: {ship:?} after {last}");
            last = ship.left[1];
            if last > from && last < to {
                // the bubble carries light from amidships along for a moment before it lets it go
                let way = (0.5 * length - s.place(last)).hypot(aside(&s, View::Side));
                assert!((t - last - way).abs() < 2.0, "{v} {t} {last} {way}");
                colours.push(ship.g);
            }
            for (i, q) in seen.iter().enumerate() {
                // out of the bubble before it slows down, if it was not held in the wall
                if q.what == What::Ship
                    && q.left > from
                    && q.left < to - 1.5
                    && t < to + aside(&s, View::Side)
                {
                    let n = -cam.ray(i).unwrap()[0];
                    assert!(
                        (q.g * (1.0 - v * n) - 1.0).abs() < 1e-3,
                        "{v} {t} {q:?} {n}"
                    );
                    rays += 1;
                }
            }
        }
        assert!(rays > 300 && colours[0] > 1.0 && colours[colours.len() - 1] < 1.0);
    }
}

/// Four times faster than light it comes up in the middle of the path, while the old light still shows it waiting.
#[test]
fn twice_from_the_side() {
    let s = trip(4.0, 24.0, Flow::Alcubierre).unwrap();
    let seen = look(
        &s,
        View::Side,
        17.5,
        &camera(&s, View::Side, 90.0, 660, 132, 1),
        8.0,
    );
    let ship: Vec<_> = seen.iter().filter(|q| q.what == What::Ship).collect();
    let (old, new): (Vec<&Seen>, Vec<&Seen>) = ship.iter().partition(|q| q.left < 0.0);
    assert!(
        old.len() > 100 && new.len() > 50,
        "{} {}",
        old.len(),
        new.len()
    );
    assert!(new.iter().all(|q| s.place(q.left) > 4.5));
}

#[test]
fn no_room_for_a_cruise() {
    assert!(trip(4.0, 7.0, Flow::Alcubierre).is_none());
}
