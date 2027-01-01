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
            let cam = camera(view, 90.0, 96, 54, 1);
            for t in [0.5, 4.0, 9.0, 14.0, 22.0] {
                let a = look(&s, view, t, &cam, 12.0);
                let b: Vec<Seen> = (0..cam.rays())
                    .map(|i| {
                        // only what meets a body: that is what the numbers are about
                        if matches!(a[i].what, What::Sky | What::Dark) {
                            a[i]
                        } else {
                            s.hamilton(t, eye(&s, view), &cam.ray(i).unwrap(), 1e-9).0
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
            &look(&s, view, t, &camera(view, 90.0, 160, 90, 1), 12.0),
            what,
        )
    };
    let ship = one(View::Origin, 40.0, What::Ship);
    assert!((ship.g - 1.0 / 3.0).abs() < 0.02, "{ship:?}");
    let ahead = one(View::Ahead, 8.0, What::Destination);
    assert!((ahead.g - 3.0).abs() < 0.05, "{ahead:?}");
}

#[test]
fn no_room_for_a_cruise() {
    assert!(trip(4.0, 7.0, Flow::Alcubierre).is_none());
}
