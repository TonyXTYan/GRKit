//! The warp bubble's engines against each other, against a wide-float reference, and against `grkit-warp`.
use grkit_exotic::bubble::{hamilton, meridian, optics, reference, Eye, Flight};
use grkit_exotic::hit::{angle, compare, Difference, Fate, Hit};
use grkit_warp::light::{mach_cone, sight};
use grkit_warp::Flow;
use rayon::prelude::*;

fn sphere(n: usize) -> Vec<[f64; 3]> {
    (0..n)
        .map(|i| {
            let z = 1.0 - (2.0 * i as f64 + 1.0) / n as f64;
            let a = 2.399963229728653 * i as f64;
            let s = (1.0 - z * z).sqrt();
            [s * a.cos(), s * a.sin(), z]
        })
        .collect()
}
fn batch(f: &Flight, d: &[[f64; 3]], n: f64) -> (Vec<Hit>, f64) {
    let mut out = vec![Hit::DARK; d.len()];
    let mut w = 0.0f64;
    for (d, o) in d.chunks(optics::LANES).zip(out.chunks_mut(optics::LANES)) {
        w = w.max(optics::batch(f, d, n, o).0);
    }
    (out, w)
}
/// Directions from an eye outside that meet the bubble.
fn towards(f: &Flight, p: &[f64; 3], n: usize) -> Vec<[f64; 3]> {
    sphere(n)
        .into_iter()
        .filter(|d| f.entry(p, &d.map(|c| -c)).is_some())
        .collect()
}
fn small(what: &str, d: &Difference, angle: f64, shift: f64) {
    assert!(
        d.fate == 0 && d.angle.p99 < angle && d.shift.p99 < shift,
        "{what}: {d:?}"
    );
}

fn agree(flow: Flow) {
    // Natário's wall bends the flow with f″, so its fixed steps are coarser
    let loose = if flow == Flow::Natario { 300.0 } else { 1.0 };
    for v in [0.5, 0.9, 1.5, 2.0] {
        for eye in [Eye::Centre, Eye::Outside([-3.0, 2.5, 0.0])] {
            let f = Flight::new(v, flow, 1.0, 1.5, 0.4, eye).unwrap();
            let d = match eye {
                Eye::Centre => sphere(240),
                Eye::Outside(p) => towards(&f, &p, 1500),
            };
            let (o, drift) = batch(&f, &d, 100.0);
            let h: Vec<_> = d.par_iter().map(|d| hamilton::ray(&f, d, 1e-12)).collect();
            let hh: Vec<Hit> = h.iter().map(|t| t.hit).collect();
            let c = compare(&o, &hh);
            small(
                "optics against four dimensions",
                &c,
                5e-9 * loose,
                2e-8 * loose,
            );
            assert!(drift < 5e-9 * loose, "E to {drift:e}");
            for t in h.iter().filter(|t| t.hit.fate != Fate::Dark) {
                assert!(t.null < 2e-7, "{t:?}");
            }
            let pick = d.len() / 6;
            let w: Vec<Hit> = d
                .par_iter()
                .step_by(pick)
                .map(|d| reference::ray(&f, d))
                .collect();
            let few: Vec<Hit> = hh.iter().step_by(pick).copied().collect();
            small(
                "four dimensions against 128 bits",
                &compare(&few, &w),
                2e-8,
                5e-8,
            );
            if eye == Eye::Centre {
                let t = meridian::Table::new(&f, 4096, 100.0);
                let m: Vec<Hit> = d.iter().map(|d| t.ray(d)).collect();
                // its shift is 1 − v n_x, good to so much of 1 and not of itself: astern it is nearly nothing. The other one is
                // 1/|p|, as good as the null norm (up to 2e-7 above)
                small("the table", &compare(&m, &hh), 1e-8 * loose, f64::INFINITY);
                for (a, b) in m.iter().zip(&hh) {
                    assert!((a.g - b.g).abs() < 5e-8 * loose, "{a:?} {b:?}");
                }
            }
        }
    }
}
#[test]
fn engines_agree_alcubierre() {
    agree(Flow::Alcubierre);
}
#[test]
fn engines_agree_natario() {
    agree(Flow::Natario);
}

/// The passenger's view is that of `grkit_warp::light::sight`; a cap astern is never seen.
#[test]
fn passenger() {
    for v in [0.5, 2.0] {
        let f = Flight::new(v, Flow::Alcubierre, 1.0, 1.5, 0.0, Eye::Centre).unwrap();
        let d = sphere(300);
        let (o, _) = batch(&f, &d, 100.0);
        for (d, h) in d.iter().zip(&o).step_by(10) {
            let s = sight(&f.bubble(), d, 60.0);
            assert!(angle(&s.from, &h.dir) < 1e-8 && (s.shift / h.g - 1.0).abs() < 1e-7);
        }
        for h in &o {
            // g = 1 + v cos(angle of the source from the direction of flight)
            assert!((h.g - (1.0 + v * h.dir[0])).abs() < 5e-8, "{h:?}");
            assert!(v <= 1.0 || h.dir[0] > -1.0 / v - 1e-9, "{h:?}");
        }
        assert_eq!(f.unseen(), if v > 1.0 { 0.25 } else { 0.0 });
    }
}

/// Light from the ship has E > 0, so for v > 1 it is seen only within the Mach angle of the direction of flight: no
/// ray with E < 0 ends on the ship, in either flow.
#[test]
fn no_image_runs_backwards() {
    for flow in [Flow::Alcubierre, Flow::Natario] {
        let (mut lit, mut behind) = (0, 0);
        for x in [-4.6, -6.0, -8.0, -10.0] {
            let p = [x, -4.0, 0.0];
            let f = Flight::new(2.0, flow, 1.0, 1.5, 0.4, Eye::Outside(p)).unwrap();
            let d = towards(&f, &p, 6000);
            for (d, h) in d.iter().zip(&batch(&f, &d, 50.0).0) {
                let e = f.energy(&d.map(|c| -c));
                behind += (e < 0.0) as usize;
                if h.fate == Fate::Surface {
                    lit += 1;
                    assert!(e > 0.0 && d[0] > -0.5, "{d:?} {h:?}");
                    assert!((h.g * e - 1.0).abs() < 1e-12);
                }
            }
        }
        assert!(lit > 50 && behind > 50, "{lit} {behind}");
    }
}

/// The ship appears when the Mach cone of `grkit_warp::light::mach_cone` sweeps over the eye, and not before; its first
/// light is raised most.
#[test]
fn it_appears_with_the_cone() {
    let v = 2.0;
    let f = |t: f64| {
        Flight::new(
            v,
            Flow::Alcubierre,
            1.0,
            1.5,
            0.4,
            Eye::Outside([-v * t, -4.0, 0.0]),
        )
        .unwrap()
    };
    let c = mach_cone(&f(3.0).bubble());
    let when = (4.0 / c.half_angle.tan() - c.apex) / v;
    let ship = |t: f64| {
        let f = f(t);
        // rays in the plane of flight, close to the Mach angle
        let d: Vec<_> = (0..40_000)
            .map(|i| {
                let a = 1.2 + 1.2 * i as f64 / 40_000.0;
                [a.cos(), a.sin(), 0.0]
            })
            .collect();
        batch(&f, &d, 50.0)
            .0
            .iter()
            .filter(|h| h.fate == Fate::Surface)
            .map(|h| h.g)
            .fold(0.0, f64::max)
    };
    assert_eq!(ship(when - 1e-3), 0.0);
    let (soon, later) = (ship(when + 3e-3), ship(when + 0.3));
    assert!(soon > 20.0 && later < 3.0, "{when}: {soon} {later}");
}

/// With no wall in the way the view is that of flat space.
#[test]
fn at_rest_nothing_happens() {
    let f = Flight::new(
        0.0,
        Flow::Natario,
        1.0,
        1.5,
        0.4,
        Eye::Outside([2.0, 1.0, 3.0]),
    )
    .unwrap();
    for (d, h) in sphere(500).iter().zip(&batch(&f, &sphere(500), 20.0).0) {
        assert!((h.g - 1.0).abs() < 1e-12);
        if h.fate == Fate::Sky {
            assert!(angle(d, &h.dir) < 1e-12);
        }
    }
}

/// Light with `E = 0` that never meets the bubble is left as it was: `g` is 1, not 0/0.
#[test]
fn no_energy_no_meeting() {
    for flow in [Flow::Alcubierre, Flow::Natario] {
        let f = Flight::new(2.0, flow, 1.0, 1.5, 0.4, Eye::Outside([3.0, 4.0, 0.0])).unwrap();
        let d = [-0.5, 0.75f64.sqrt(), 0.0];
        assert_eq!(f.energy(&d.map(|c| -c)), 0.0);
        let hits = [
            batch(&f, &[d], 20.0).0[0],
            hamilton::ray(&f, &d, 1e-9).hit,
            reference::ray(&f, &d),
        ];
        for h in hits {
            assert!(h.fate == Fate::Sky && (h.g - 1.0).abs() < 1e-15, "{h:?}");
        }
    }
}

/// A bubble flying the other way shows the mirror image, in the passenger's table too, straight astern included; and
/// the table agrees there with the engine it is made from.
#[test]
fn backwards_is_the_mirror_image() {
    for flow in [Flow::Alcubierre, Flow::Natario] {
        for v in [0.5, 1.0, 2.0, 4.0] {
            let [a, b] = [v, -v].map(|v| {
                let f = Flight::new(v, flow, 1.0, 1.5, 0.0, Eye::Centre).unwrap();
                (f, meridian::Table::new(&f, 4096, 100.0))
            });
            for i in 0..=1000 {
                let t = core::f64::consts::PI * i as f64 / 1000.0;
                let (x, y) = (t.cos(), t.sin());
                let (p, q) = (a.1.ray(&[x, y, 0.0]), b.1.ray(&[-x, y, 0.0]));
                assert_eq!((p.fate, p.g), (q.fate, q.g));
                assert_eq!(p.dir, [-q.dir[0], q.dir[1], q.dir[2]]);
            }
            let d: Vec<_> = sphere(400).into_iter().filter(|d| d[0] < 0.99).collect();
            for (d, h) in d.iter().zip(batch(&b.0, &d, 100.0).0) {
                assert!(angle(&b.1.ray(d).dir, &h.dir) < 1e-5, "{flow:?} {v} {d:?}");
            }
        }
    }
}
