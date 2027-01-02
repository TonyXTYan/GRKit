//! One trip by warp bubble and what its three witnesses see, from `grkit-exotic`'s [`voyage`](grkit_exotic::voyage).
//!
//! The scene is the one of the film on the site: a bubble of radius 1 inside and 1.5 outside, a ship in it, a world
//! beside each end of the path, and at each end an eye 5 beyond it, 2.5 to the side and 0.5 above. The ship is not the film's ball of radius 0.4
//! but has a bow and a stern ([`Hull::Rocket`]), and is more than twice as long. From the side two more have the whole path in view: one that looks 90° wide, and one
//! farther off whose picture is made of the light that passes the path at one moment, so that the time which the light takes to it drops out.

use grkit_exotic::camera::{cross, unit, Camera, Lens};
use grkit_exotic::hull::Hull;
use grkit_exotic::voyage::{Eye, Seen, To, Voyage, What, World};
use grkit_warp::Flow;

/// Who looks, and which way.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum View {
    Origin,
    Destination,
    Ahead,
    Astern,
    /// An eye beside the middle of the path.
    Side,
    /// One farther off, which sees in each direction the light that is at the path at that moment: [`ray`].
    Now,
}
impl View {
    pub const ALL: [View; 6] = [
        View::Origin,
        View::Destination,
        View::Ahead,
        View::Astern,
        View::Side,
        View::Now,
    ];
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
        ship: 0.9,
        hull: Hull::Rocket,
        length,
        ramp: 2.0,
        worlds: [world(0.0), world(length)],
    }
    .new()
}

/// How much of the path's line the views from the side show beyond each end.
const SPARE: f64 = 3.0;
/// How far above the path they are centred: below it, where the worlds reach further.
const LOW: f64 = -0.25;
/// How much of the light's frequency 1/(1 − v cos θ) the eye that takes the light's time off is let in for: it stands so far off that v cos θ stays below this for a ship on the path. Above 1
/// no light of the ship would get out of the bubble towards it.
const STEEP: f64 = 0.7;
/// How far from the path an eye at its side stands. One that looks 90° wide has as much of the path in view each way.
pub fn aside(s: &Voyage, view: View) -> f64 {
    let (half, ship) = (0.5 * s.length + SPARE, 0.5 * s.length);
    if view == View::Now {
        let cos = STEEP / s.v;
        let near = if cos < 1.0 {
            ship * libm::sqrt(1.0 - cos * cos) / cos
        } else {
            0.0
        };
        near.max(half)
    } else {
        half
    }
}

pub fn eye(s: &Voyage, view: View) -> Eye {
    match view {
        View::Origin => Eye::At([-OFF[0], -OFF[1], OFF[2]]),
        View::Destination => Eye::At([s.length + OFF[0], -OFF[1], OFF[2]]),
        View::Side | View::Now => Eye::At([0.5 * s.length, -aside(s, view), LOW]),
        View::Ahead | View::Astern => Eye::Traveller,
    }
}
/// Its camera, `w` by `h` pixels with `ss²` rays each, and `wide` degrees from side to side. The two outside look at the whole scene. Narrower
/// than 75° they turn towards the ship's path, which then is all that fits. The views from the side are always as wide as the whole path needs.
pub fn camera(s: &Voyage, view: View, wide: f64, w: usize, h: usize, ss: usize) -> Camera {
    let side = 0.30 + 0.12 * ((wide - 40.0) / 35.0).clamp(0.0, 1.0);
    let look = match view {
        View::Origin => [1.0, side, -0.08],
        View::Destination => [-1.0, side, -0.08],
        View::Ahead => [1.0, 0.0, 0.0],
        View::Astern => [-1.0, 0.0, 0.0],
        View::Side | View::Now => [0.0, 1.0, 0.0],
    };
    let wide = match view {
        View::Side | View::Now => {
            2.0 * libm::atan((0.5 * s.length + SPARE) / aside(s, view)).to_degrees()
        }
        _ => wide,
    };
    let look = unit(look);
    Camera {
        w,
        h,
        ss,
        lens: Lens::Flat(wide),
        look,
        up: unit(cross(&cross(&look, &[0.0, 0.0, 1.0]), &look)),
    }
}

/// Light lowered below this is black.
pub const UNSEEN: f64 = 1e-9;

/// Angles in the table of the views from aboard.
const ROWS: usize = 721;

/// What one ray of a view's camera, in the direction `d`, meets at time `t`. For [`View::Now`] that is the time at which the ray's light passes the path, if nothing bends it: it gets to
/// the eye later, by as much as the way takes.
pub fn ray(s: &Voyage, view: View, t: f64, d: &[f64; 3], fine: f64) -> Seen {
    let late = if view == View::Now {
        aside(s, view) / d[1]
    } else {
        0.0
    };
    s.optics_until(t + late, eye(s, view), d, fine, 1.0 / UNSEEN)
}
/// What each ray of the camera meets at time `t`, by ray optics with steps `1/fine` of the wall.
pub fn look(s: &Voyage, view: View, t: f64, cam: &Camera, fine: f64) -> Vec<Seen> {
    if eye(s, view) == Eye::Traveller {
        let table = s.aboard(t, fine, 1.0 / UNSEEN, ROWS);
        return (0..cam.rays())
            .map(|i| cam.ray(i).map_or(Seen::DARK, |d| table.seen(&d)))
            .collect();
    }
    (0..cam.rays())
        .map(|i| cam.ray(i).map_or(Seen::DARK, |d| ray(s, view, t, &d, fine)))
        .collect()
}

/// The rays from an eye outside to where the ship stands before the trip and after it, as far as the camera has them in view. From far away the ship is slimmer than a pixel of a small
/// picture, and would be missed between two rays though it is in sight.
pub fn aimed(s: &Voyage, view: View, t: f64, cam: &Camera, fine: f64) -> Vec<Seen> {
    let (Eye::At(p), Lens::Flat(wide)) = (eye(s, view), cam.lens) else {
        return Vec::new();
    };
    let half = libm::tan(0.5 * wide.to_radians());
    let right = cross(&cam.look, &cam.up);
    [0.0, s.length]
        .iter()
        .map(|x| unit([x - p[0], -p[1], -p[2]]))
        .filter(|d| {
            let on = |a: &[f64; 3]| (0..3).map(|i| a[i] * d[i]).sum::<f64>();
            let ahead = on(&cam.look);
            ahead > 0.0
                && on(&right).abs() <= half * ahead
                && on(&cam.up).abs() <= half * ahead * cam.h as f64 / cam.w as f64
        })
        .map(|d| ray(s, view, t, &d, fine))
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

/// Where the sky is that the traveller sees at each of `n` angles from the way ahead, evenly from 0 to π: its own angle from there, and the frequency ratio.
/// Not a number where no light comes from. The worlds beside the path are left out.
pub fn around(s: &Voyage, t: f64, n: usize, fine: f64) -> Vec<[f64; 2]> {
    (0..n)
        .map(|i| {
            let a = std::f64::consts::PI * i as f64 / (n.max(2) - 1) as f64;
            let q = s.sky(t, a, fine, 1.0 / UNSEEN);
            if q.what == What::Sky {
                [libm::acos(q.dir[0].clamp(-1.0, 1.0)), q.g]
            } else {
                [f64::NAN; 2]
            }
        })
        .collect()
}

/// A flash of light on the axis that a mirror at one of the two eyes' places sends back, or one from there to the ship.
#[derive(Clone, Debug, PartialEq)]
pub struct Ping {
    /// When it was sent, when it met the mirror, or the ship if it came from an end, and when its echo was back aboard. Not a number for what has not
    /// happened by then.
    pub sent: f64,
    pub met: f64,
    pub back: f64,
    /// Its way there and back, time and place, as [`Voyage::beam`] gives it.
    pub out: Vec<[f64; 2]>,
    pub echo: Vec<[f64; 2]>,
}
impl Ping {
    /// Where the ship's radar puts the mirror: half way in time between the ping and its echo, and half that time away, ahead counted up. The ship's clock reads `t`, and light goes at 1 past it.
    pub fn radar(&self, ahead: bool) -> [f64; 2] {
        let far = 0.5 * (self.back - self.sent);
        [
            0.5 * (self.sent + self.back),
            if ahead { far } else { -far },
        ]
    }
}
/// Steps of a beam in the wall, as `fine` is for [`look`].
const BEAM: f64 = 24.0;
/// The places on the axis of the two eyes, and of the mirrors there.
pub fn ends(s: &Voyage) -> [f64; 2] {
    [-OFF[0], s.length + OFF[0]]
}
/// From the ship at `sent`, towards the destination or the origin, and back.
pub fn ping(s: &Voyage, sent: f64, ahead: bool, until: f64) -> Ping {
    let mirror = ends(s)[ahead as usize];
    let (out, met) = s.beam(sent, s.place(sent), ahead, To::Place(mirror), until, BEAM);
    let last = |way: &[[f64; 2]], there: bool| {
        if there {
            way[way.len() - 1][0]
        } else {
            f64::NAN
        }
    };
    let met = last(&out, met);
    let (echo, back) = if met.is_nan() {
        (Vec::new(), false)
    } else {
        s.beam(met, mirror, !ahead, To::Ship, until, BEAM)
    };
    let back = last(&echo, back);
    Ping {
        sent,
        met,
        back,
        out,
        echo,
    }
}
/// From the destination or the origin at `sent`, to the ship.
pub fn flash(s: &Voyage, sent: f64, destination: bool, until: f64) -> Ping {
    let from = ends(s)[destination as usize];
    let (out, met) = s.beam(sent, from, !destination, To::Ship, until, BEAM);
    Ping {
        sent,
        met: if met { out[out.len() - 1][0] } else { f64::NAN },
        back: f64::NAN,
        out,
        echo: Vec::new(),
    }
}
