//! A trip from rest to rest: two engines, the eternal bubble, and what must hold on the axis.
use grkit_exotic::bubble::{optics, Flight};
use grkit_exotic::hit::{compare, Fate, Hit};
use grkit_exotic::voyage::{Eye, Seen, To, Voyage, What, World};
use grkit_warp::Flow;
use rayon::prelude::*;

fn trip(v: f64, flow: Flow) -> Voyage {
    let w = |x: f64| World {
        at: [x, 0.0, -3.3],
        radius: 1.5,
    };
    Voyage {
        v,
        flow,
        inner: 1.0,
        outer: 1.5,
        ship: 0.4,
        hull: Default::default(),
        length: 20.0,
        ramp: 2.0,
        worlds: [w(0.0), w(20.0)],
    }
    .new()
    .unwrap()
}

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
/// Directions from `e` towards the tube that the bubble sweeps, 40 along it and 25 across.
fn tube(e: [f64; 3]) -> Vec<[f64; 3]> {
    (0..1000)
        .map(|i| {
            let (a, b) = ((i % 40) as f64 / 39.0, (i / 40) as f64 / 24.0);
            let d = [-1.0 + 22.0 * a - e[0], -e[1], 1.5 * (2.0 * b - 1.0) - e[2]];
            let n = d.iter().map(|c| c * c).sum::<f64>().sqrt();
            d.map(|c| c / n)
        })
        .collect()
}
const ORIGIN: [f64; 3] = [-5.0, -2.5, 0.5];
const DESTINATION: [f64; 3] = [25.0, -2.5, 0.5];

fn agree(flow: Flow, loose: f64) {
    for v in [0.8, 2.0] {
        let s = trip(v, flow);
        for (eye, d) in [
            (Eye::Traveller, sphere(200)),
            (Eye::At(ORIGIN), tube(ORIGIN)),
            (Eye::At(DESTINATION), tube(DESTINATION)),
        ] {
            let mut bent = 0;
            for k in 0..8 {
                // from the start until the light of the stop has reached both ends
                let t = 1.0 + (s.stop() + 24.0) * k as f64 / 7.0;
                let a: Vec<Seen> = d.par_iter().map(|d| s.optics(t, eye, d, 96.0)).collect();
                let b: Vec<_> = d.par_iter().map(|d| s.hamilton(t, eye, d, 1e-11)).collect();
                let hits = |a: &[Seen]| -> Vec<Hit> { a.iter().map(Seen::hit).collect() };
                let c: Vec<Seen> = b.iter().map(|b| b.0).collect();
                let q = compare(&hits(&a), &hits(&c));
                // a ray at the rim of a ball may fall on either side
                assert!(q.fate <= 1, "{flow:?} {v} {eye:?} {t}: {q:?}");
                assert!(
                    q.angle.p99 < 1e-7 * loose && q.shift.p99 < 1e-7 * loose,
                    "{flow:?} {v} {eye:?} {t}: {q:?}"
                );
                for (a, c) in a.iter().zip(&c) {
                    if a.what == c.what && a.what != What::Sky && a.what != What::Dark {
                        assert!((a.left - c.left).abs() < 1e-5 * loose, "{a:?} {c:?}");
                    }
                }
                assert!(b.iter().all(|b| b.1 < 1e-6));
                bent += b.iter().filter(|b| b.1 > 0.0).count();
            }
            assert!(bent > 100, "{bent} rays met the wall");
        }
    }
}
#[test]
fn engines_agree_alcubierre() {
    agree(Flow::Alcubierre, 1.0);
}
#[test]
fn engines_agree_natario() {
    agree(Flow::Natario, 100.0);
}

/// Far into a long cruise the traveller's view ahead is that of the eternal bubble.
#[test]
fn a_long_cruise_is_an_eternal_bubble() {
    let mut s = trip(1.5, Flow::Alcubierre);
    s.length = 90.0;
    let s = s.new().unwrap();
    let f = Flight::new(
        1.5,
        s.flow,
        1.0,
        1.5,
        0.0,
        grkit_exotic::bubble::Eye::Centre,
    )
    .unwrap();
    let mut n = 0;
    for d in sphere(400).iter().filter(|d| d[0] > -0.3) {
        let a = s.optics(30.0, Eye::Traveller, d, 48.0);
        let mut b = [Hit::DARK];
        optics::batch(&f, &[*d], 48.0, &mut b);
        if a.what == What::Sky {
            assert!(b[0].fate == Fate::Sky);
            assert!((a.g / b[0].g - 1.0).abs() < 1e-7, "{a:?} {b:?}");
            assert!((0..3).all(|i| (a.dir[i] - b[0].dir[i]).abs() < 1e-7));
            n += 1;
        }
    }
    assert!(n > 200);
}

/// On the axis: what is seen of the ship is seen in order, and the rate at which its clock is seen to run is `g`.
#[test]
fn clocks_on_the_axis() {
    let s = trip(2.0, Flow::Alcubierre);
    let look = |x: f64, d: f64, t: f64| {
        let h = s.optics(t, Eye::At([x, 0.0, 0.0]), &[d, 0.0, 0.0], 192.0);
        assert!(h.what == What::Ship);
        h
    };
    for (x, d, from, to) in [(-5.0, 1.0, 3.0, 40.0), (25.0, -1.0, 10.0, 18.0)] {
        let mut last = f64::NEG_INFINITY;
        for i in 0..400 {
            let t = from + (to - from) * i as f64 / 399.0;
            let e = 1e-4;
            let (a, h, b) = (look(x, d, t - e), look(x, d, t), look(x, d, t + e));
            assert!(h.left > last, "in order");
            last = h.left;
            let rate = (b.left - a.left) / (2.0 * e);
            // where g changes fast the difference quotient is the coarse one
            if (a.g / b.g - 1.0).abs() < 1e-3 {
                assert!((rate / h.g - 1.0).abs() < 1e-4, "{t}: {rate} {h:?}");
            }
        }
    }
    // the cruise seen from the origin: v/(1 + v) and 1/(1 + v); the stop seen at T + distance
    assert!((look(-5.0, 1.0, 15.0).g - 1.0 / 3.0).abs() < 1e-6);
    let after = s.stop() + 25.0 - 0.4 + 0.5;
    assert!((look(-5.0, 1.0, after).left - (s.stop() + 0.5)).abs() < 1e-9);
}

/// Beside the axis at the destination the ship is there while it is still seen waiting at the origin.
#[test]
fn seen_at_both_ends() {
    let s = trip(2.0, Flow::Alcubierre);
    let seen = |t: f64| {
        let l: Vec<f64> = tube(DESTINATION)
            .iter()
            .map(|d| s.optics(t, Eye::At(DESTINATION), d, 24.0))
            .filter(|h| h.what == What::Ship)
            .map(|h| h.left)
            .collect();
        (l.iter().any(|&t| t < 0.0), l.iter().any(|&t| t > s.stop()))
    };
    assert_eq!(seen(10.0), (true, false));
    assert_eq!(seen(18.5), (true, true));
    assert_eq!(seen(30.0), (false, true));
}

#[test]
fn nonsense_is_refused() {
    let s = trip(2.0, Flow::Natario);
    assert!(Voyage { length: 3.0, ..s }.new().is_none());
    assert!(Voyage { ship: 1.0, ..s }.new().is_none());
    let near = World {
        at: [0.0, 2.0, 0.0],
        radius: 1.0,
    };
    assert!(Voyage {
        worlds: [near; 2],
        ..s
    }
    .new()
    .is_none());
}

/// The table for the views from aboard gives what the rays themselves do.
#[test]
fn the_table_from_aboard() {
    for (v, flow) in [
        (0.8, Flow::Alcubierre),
        (2.0, Flow::Alcubierre),
        (2.0, Flow::Natario),
    ] {
        let s = trip(v, flow);
        for k in 0..12 {
            let t = 0.3 + (s.stop() + 10.0) * k as f64 / 11.0;
            let table = s.aboard(t, 24.0, 1e9, 721);
            let d = sphere(3000);
            let a: Vec<Seen> = d
                .par_iter()
                .map(|d| s.optics_until(t, Eye::Traveller, d, 24.0, 1e9))
                .collect();
            let b: Vec<Seen> = d.par_iter().map(|d| table.seen(d)).collect();
            let hits = |a: &[Seen]| -> Vec<Hit> { a.iter().map(Seen::hit).collect() };
            let q = compare(&hits(&a), &hits(&b));
            // at a rim a ray may fall on either side
            assert!(q.fate <= 3, "{flow:?} {v} {t}: {q:?}");
            assert!(
                q.angle.p99 < 1e-3 && q.shift.p99 < 1e-3,
                "{flow:?} {v} {t}: {q:?}"
            );
        }
    }
}

/// Light on the axis followed forwards arrives when the ray followed back from there says that it left, and as often as its frequency says.
#[test]
fn beams_are_the_rays_on_the_axis() {
    for v in [0.8, 2.0, 3.0] {
        for flow in [Flow::Alcubierre, Flow::Natario] {
            let s = trip(v, flow);
            for (x, ahead) in [(-5.0, false), (25.0, true)] {
                let way = if ahead { -1.0 } else { 1.0 };
                let arrives = |sent: f64, n: f64| {
                    let (way, there) = s.beam(sent, s.place(sent), ahead, To::Place(x), 200.0, n);
                    assert!(there);
                    let [t, at] = way[way.len() - 1];
                    assert!((at - x).abs() < 1e-9);
                    t
                };
                let mut held = 0;
                for k in 0..60 {
                    let sent = -3.0 + (s.stop() + 6.0) * k as f64 / 59.0;
                    let t = arrives(sent, 48.0);
                    assert!((t - arrives(sent, 96.0)).abs() < 2e-6, "{v} {sent}");
                    let h = s.optics(t, Eye::At([x, 0.0, 0.0]), &[way, 0.0, 0.0], 192.0);
                    assert!(h.what == What::Ship);
                    // it left the hull, 0.4 from the middle, 0.4 later. Light that was held comes out in a heap, and there only its time of arrival can be told
                    if h.g < 1e4 {
                        assert!((h.left - 0.4 - sent).abs() < 2e-4, "{v} {sent} {h:?}");
                        let e = 1e-3;
                        let rate = 2.0 * e / (arrives(sent + e, 96.0) - arrives(sent - e, 96.0));
                        assert!((rate / h.g - 1.0).abs() < 1e-2, "{v} {sent}: {rate} {h:?}");
                    } else {
                        held += 1;
                    }
                }
                assert_eq!(held > 10, ahead && v > 1.0, "{v} {ahead} {held}");
            }
        }
    }
}

/// To places that it passes while it is still in the bubble, in the flat inside and in the wall, and also where the bubble carries it the other way: against a sum in small steps.
#[test]
fn beams_stop_where_they_are_told_to() {
    let mut met = 0;
    for v in [0.8, 2.0, 3.0] {
        let s = trip(v, Flow::Alcubierre);
        for sent in [0.0, 0.7, 3.0] {
            for way in [-1.0, 1.0] {
                let start = s.place(sent);
                for p in [-1.2, -0.4, 0.1, 0.9, 1.3, 2.5, 6.0].map(|x| start + x) {
                    let until = sent + 2.5;
                    let (ray, there) = s.beam(sent, start, way > 0.0, To::Place(p), until, 48.0);
                    // dx/dt = ±1 + v f, by the middle of each step
                    let rate = |t: f64, x: f64| {
                        let q = ((1.5 - (x - s.place(t)).abs()) / 0.5).clamp(0.0, 1.0);
                        let f = q.powi(4) * (35.0 - 84.0 * q + 70.0 * q * q - 20.0 * q.powi(3));
                        way + s.speed(t) * f
                    };
                    let (mut t, mut x, dt) = (sent, start, 2e-4);
                    let mut walk = None;
                    while t < until && walk.is_none() {
                        let next = x + dt * rate(t + 0.5 * dt, x + 0.5 * dt * rate(t, x));
                        if (next - p) * (x - p) <= 0.0 {
                            walk = Some(t);
                        }
                        (t, x) = (t + dt, next);
                    }
                    let [t, at] = ray[ray.len() - 1];
                    assert_eq!(there, walk.is_some(), "{v} {sent} {way} {p}: {t} {walk:?}");
                    if let Some(w) = walk {
                        assert!(
                            (t - w).abs() < 1e-3 && (at - p).abs() < 1e-12,
                            "{v} {sent} {way} {p}: {t} {w}"
                        );
                        met += 1;
                    } else {
                        assert!((at - x).abs() < 2e-3, "{v} {sent} {way} {p}: {at} {x}");
                    }
                }
            }
        }
    }
    assert!(met > 50, "{met}");
}

/// From the ends to the ship, against the ray that the traveller follows back.
#[test]
fn flashes_from_the_ends_reach_the_ship() {
    for v in [0.8, 2.0] {
        let s = trip(v, Flow::Alcubierre);
        for (x, ahead) in [(-5.0, true), (25.0, false)] {
            for k in 0..40 {
                let sent = -10.0 + 30.0 * k as f64 / 39.0;
                let (way, there) = s.beam(sent, x, ahead, To::Ship, 300.0, 96.0);
                assert!(there);
                let [t, at] = way[way.len() - 1];
                assert!((at - s.place(t)).abs() < 1e-9);
                let d = if ahead { -1.0 } else { 1.0 };
                // a world as small as a point, where the flash was
                let mut lamp = s;
                lamp.worlds[0] = World {
                    at: [x, 0.0, 0.0],
                    radius: 1e-3,
                };
                let h = lamp.optics(t, Eye::Traveller, &[d, 0.0, 0.0], 192.0);
                if h.what == What::Origin {
                    assert!((h.left - sent).abs() < 2e-3, "{v} {sent} {h:?}");
                } else {
                    // from behind, faster than light: it came only after the stop, and was let through then
                    assert!(h.what == What::Dark || h.g < 1e-9, "{v} {sent} {h:?}");
                }
            }
        }
    }
}

/// Faster than light no ping sent on the way comes back before the bubble slows down again.
#[test]
fn no_echo_under_way() {
    let echo = |s: &Voyage, sent: f64, ahead: bool| {
        let x = if ahead { s.length + 5.0 } else { -5.0 };
        let out = s.beam(sent, s.place(sent), ahead, To::Place(x), 1e3, 48.0);
        assert!(out.1);
        let back = s.beam(out.0[out.0.len() - 1][0], x, !ahead, To::Ship, 1e3, 48.0);
        assert!(back.1);
        back.0[back.0.len() - 1][0]
    };
    for v in [1.5, 2.0, 4.0] {
        let s = trip(v, Flow::Alcubierre);
        // when the speed is that of light, on the way up, and mirrored on the way down
        let (mut a, mut b) = (0.0, s.ramp);
        for _ in 0..60 {
            let m = 0.5 * (a + b);
            if s.speed(m) < 1.0 {
                a = m
            } else {
                b = m
            }
        }
        for ahead in [true, false] {
            for k in 0..50 {
                let sent = a + (s.stop() - 2.0 * a) * k as f64 / 49.0;
                assert!(echo(&s, sent, ahead) > s.stop() - a, "{v} {sent} {ahead}");
            }
        }
        // but one sent ahead before the start does, and its echoes come 1 + v times as often
        let (one, two) = (echo(&s, -40.0, true), echo(&s, -39.9, true));
        assert!(two < s.stop() && one > s.ramp, "{one} {two}");
        assert!((0.1 / (two - one) - 1.0 - v).abs() < 1e-2);
    }
    let mut slow = trip(0.8, Flow::Alcubierre);
    slow.length = 80.0;
    assert!(echo(&slow, 10.0, true) < slow.stop() - slow.ramp);
}

/// The angles at which the sky is seen from aboard: what the lab marks. In the middle of a cruise, straight ahead by 1 + v.
#[test]
fn the_sky_all_round() {
    for flow in [Flow::Alcubierre, Flow::Natario] {
        let s = trip(2.0, flow);
        let h = s.sky(6.0, 0.0, 48.0, 1e9);
        assert!((h.g - 3.0).abs() < 1e-6, "{h:?}");
        let turned = s.sky(6.0, 0.7, 48.0, 1e9).dir[0].acos();
        let by_metric = s
            .hamilton(
                6.0,
                Eye::Traveller,
                &[0.7f64.cos(), 0.0, 0.7f64.sin()],
                1e-11,
            )
            .0;
        assert!((turned - by_metric.dir[0].acos()).abs() < 1e-6);
    }
}
