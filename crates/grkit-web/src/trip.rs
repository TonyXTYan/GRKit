//! One trip by warp bubble and what its three witnesses see, from `grkit-exotic`'s [`voyage`](grkit_exotic::voyage).
//!
//! The scene is the one of the film on the site: a bubble of radius 1 inside and 1.5 outside, a ship of radius 0.4, a world
//! beside each end of the path, and at each end an eye 5 beyond it, 2.5 to the side and 0.5 above.

use grkit_exotic::camera::{cross, unit, Camera, Lens};
use grkit_exotic::voyage::{Eye, Seen, Voyage, What, World};
use grkit_warp::Flow;

/// Who looks, and which way.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum View {
    Origin,
    Destination,
    Ahead,
    Astern,
}
impl View {
    pub const ALL: [View; 4] = [View::Origin, View::Destination, View::Ahead, View::Astern];
}

/// How far beyond an end of the path its eye stands, how far to the side and above.
pub const OFF: [f64; 3] = [5.0, 2.5, 0.5];

/// The trip at cruising speed `v` over `length`, `None` if the cruise would have no room.
pub fn trip(v: f64, length: f64, flow: Flow) -> Option<Voyage> {
    let world = |x: f64| World {
        at: [x, 3.3, -0.6],
        radius: 1.5,
    };
    Voyage {
        v,
        flow,
        inner: 1.0,
        outer: 1.5,
        ship: 0.4,
        length,
        ramp: 2.0,
        worlds: [world(0.0), world(length)],
    }
    .new()
}

pub fn eye(s: &Voyage, view: View) -> Eye {
    match view {
        View::Origin => Eye::At([-OFF[0], -OFF[1], OFF[2]]),
        View::Destination => Eye::At([s.length + OFF[0], -OFF[1], OFF[2]]),
        _ => Eye::Traveller,
    }
}
/// Its camera, `w` by `h` pixels with `ss²` rays each.
pub fn camera(view: View, w: usize, h: usize, ss: usize) -> Camera {
    let (look, fov) = match view {
        View::Origin => ([1.0, 0.42, -0.08], 75.0),
        View::Destination => ([-1.0, 0.42, -0.08], 75.0),
        View::Ahead => ([1.0, 0.0, 0.0], 100.0),
        View::Astern => ([-1.0, 0.0, 0.0], 100.0),
    };
    let look = unit(look);
    Camera {
        w,
        h,
        ss,
        lens: Lens::Flat(fov),
        look,
        up: unit(cross(&cross(&look, &[0.0, 0.0, 1.0]), &look)),
    }
}

/// Light lowered below this is black.
pub const UNSEEN: f64 = 1e-9;

/// Angles in the table of the views from aboard.
const ROWS: usize = 721;

/// What each ray of the camera meets at time `t`, by ray optics with steps `1/fine` of the wall.
pub fn look(s: &Voyage, view: View, t: f64, cam: &Camera, fine: f64) -> Vec<Seen> {
    let eye = eye(s, view);
    if eye == Eye::Traveller {
        let table = s.aboard(t, fine, 1.0 / UNSEEN, ROWS);
        return (0..cam.rays())
            .map(|i| cam.ray(i).map_or(Seen::DARK, |d| table.seen(&d)))
            .collect();
    }
    (0..cam.rays())
        .map(|i| {
            cam.ray(i).map_or(Seen::DARK, |d| {
                s.optics_until(t, eye, &d, fine, 1.0 / UNSEEN)
            })
        })
        .collect()
}

/// What a view shows of one body: its share of the rays, the times at which its light left (the earliest, the middle one and
/// the latest), and the middle frequency ratio.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Told {
    pub share: f64,
    pub left: [f64; 3],
    pub g: f64,
}
/// Of the ship, the origin's world and the destination's. All zeros and not-a-numbers for one that is not seen.
pub fn told(seen: &[Seen], what: What) -> Told {
    let mut l: Vec<(f64, f64)> = seen
        .iter()
        .filter(|h| h.what == what)
        .map(|h| (h.left, h.g))
        .collect();
    if l.is_empty() {
        return Told {
            share: 0.0,
            left: [f64::NAN; 3],
            g: f64::NAN,
        };
    }
    l.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n = l.len();
    let left = [l[0].0, l[n / 2].0, l[n - 1].0];
    let mut g: Vec<f64> = l.iter().map(|x| x.1).collect();
    g.sort_by(f64::total_cmp);
    Told {
        share: n as f64 / seen.len() as f64,
        left,
        g: g[n / 2],
    }
}
