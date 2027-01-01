//! One trip by warp bubble, from rest to rest, as seen by the traveller, from the origin and from the destination.
//!
//! The metric is prescribed, as in [`bubble`](crate::bubble), but the speed is now a function of time:
//!
//! `ds² = −dt² + |dx − β dt|²`,  `β = v(t) × (Alcubierre's or Natário's flow round x_s(t))`,  `x_s′ = v`.
//!
//! At `v = 0` there is no flow, so before the start and after the stop space is exactly flat and there is no bubble at all.
//! Whatever `v(t)` is, the inside is flat and the ship falls freely: with `β = v(t) x̂` uniform, `X = x − x_s(t)` gives
//! `ds² = −dt² + |dX|²`. So the ship's clock, the clocks at both ends and `t` all agree throughout. The matter needed has
//! negative energy density `∝ v(t)²`, and for `v > 1` nobody aboard can start, steer or stop the bubble, since no signal of
//! theirs reaches its front: the trip must have been laid out beforehand.
//!
//! # What to expect on the axis
//!
//! Light sent back towards the origin does `dX/dt = −1 − v(1 − f)` and is never held up. During the cruise a second at the
//! ship is seen to take `1 + v`: the origin sees it go at `v/(1 + v)`, below the speed of light, lowered to `1/(1 + v)`. It
//! sees the ship at rest again one light travel time after the stop.
//!
//! Light sent ahead is held at `f = 1 − 1/v` in the front wall while `v > 1`, and let go when the bubble slows down. Two
//! rays on a line cannot pass each other, so the destination, on the axis, gets the whole trip *in order*, just before
//! the ship itself, raised by many powers of ten. Off the axis the same light is swept aside, and the ship is there while it
//! is still seen waiting at the origin.
//!
//! For `v > 1` a ray that the bubble ran over is lowered to nothing. After the stop such rays make a dark ball that
//! runs back along the path, for the traveller and for the destination alike.

use crate::bubble::{drag, first, Flight};
use crate::camera::dot;
use crate::hit::{Fate, Hit};
use crate::hull::Hull;
use grkit_metric::metric::{geodesic_rhs_jet, Metric, M4};
use grkit_metric::ode::{integrate_high_order, Options, Stop};
use grkit_metric::real::Real;
use grkit_warp::{Bubble, Comoving, Flow, Wall};
use libm::{atan2, cos, exp, fabs, log, sin, sqrt};

/// Something at rest beside the path: a ball.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct World {
    pub at: [f64; 3],
    pub radius: f64,
}

/// The trip: from `x = 0` at `t = 0`, along +x.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Voyage {
    /// Cruising speed, any `v > 0`.
    pub v: f64,
    pub flow: Flow,
    pub inner: f64,
    pub outer: f64,
    /// The radius of the ball that the ship fits into, and what it looks like.
    pub ship: f64,
    pub hull: Hull,
    /// Distance.
    pub length: f64,
    /// Time over which the speed rises, and falls again.
    pub ramp: f64,
    /// At the origin and at the destination.
    pub worlds: [World; 2],
}

/// Who looks, at rest.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Eye {
    /// The traveller, at the ship's centre, who does not see the ship around them.
    Traveller,
    /// At a place that the bubble never touches.
    At([f64; 3]),
}

/// What a ray meets.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum What {
    Dark,
    Sky,
    Ship,
    Origin,
    Destination,
}

/// The end of a ray: what, where on it, the frequency ratio, and when the light left. For the sky the time is −∞. Where on the ship is the point of its
/// hull, in units of its ball's radius.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Seen {
    pub what: What,
    pub dir: [f64; 3],
    pub g: f64,
    pub left: f64,
}

impl Seen {
    pub const DARK: Seen = Seen {
        what: What::Dark,
        dir: [0.0; 3],
        g: 0.0,
        left: f64::NEG_INFINITY,
    };
    /// Without the time and which body it was, to compare engines.
    pub fn hit(&self) -> Hit {
        let fate = match self.what {
            What::Dark => Fate::Dark,
            What::Sky => Fate::Sky,
            _ => Fate::Surface,
        };
        Hit {
            fate,
            dir: self.dir,
            g: self.g,
        }
    }
}

/// Where a [`beam`](Voyage::beam) ends: at a place on the axis, or at the ship.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum To {
    Place(f64),
    Ship,
}

/// A light ray at one moment: time, place from the ship, momentum. The eye measures frequency 1.
#[derive(Clone, Copy, Debug)]
pub struct State {
    pub t: f64,
    pub x: [f64; 3],
    pub p: [f64; 3],
}

/// Closeness to the wall's outside at which a ray is on it: the flow there is of order `ε⁴`.
const TOUCH: f64 = 1e-10;
/// As in [`bubble`](crate::bubble): light whose frequency has grown this much, followed back, is given up as dark.
pub const HELD: f64 = 1e100;

impl Voyage {
    /// `None` unless the bubble has a cruise, the ship fits, and both worlds stand clear of the bubble's tube.
    pub fn new(self) -> Option<Self> {
        let clear = self.worlds.iter().all(|w| {
            let d = sqrt(w.at[1] * w.at[1] + w.at[2] * w.at[2]);
            w.radius >= 0.0 && d > w.radius + self.outer
        });
        (self.v > 0.0
            && self.v.is_finite()
            && self.inner > 0.0
            && self.outer > self.inner
            && self.ship > 0.0
            && self.ship < self.inner
            && self.ramp > 0.0
            && self.length > self.v * self.ramp
            && clear)
            .then_some(self)
    }
    /// When it stops: `L/v` and one ramp.
    pub fn stop(&self) -> f64 {
        self.length / self.v + self.ramp
    }
    /// The speed: `v(10s³ − 15s⁴ + 6s⁵)`, `s = t/ramp`, up and, mirrored, down.
    pub fn speed<T: Real>(&self, t: T) -> T {
        let up = |t: T| {
            let s = t / T::cst(self.ramp);
            T::cst(self.v) * s * s * s * (T::cst(10.0) - s * (T::cst(15.0) - T::cst(6.0) * s))
        };
        let (now, end) = (t.val(), self.stop());
        if !(now > 0.0 && now < end) {
            T::cst(0.0)
        } else if now < self.ramp {
            up(t)
        } else if now > end - self.ramp {
            up(T::cst(end) - t)
        } else {
            T::cst(self.v)
        }
    }
    /// Where the ship is.
    pub fn place(&self, t: f64) -> f64 {
        let up = |t: f64| {
            let s = t / self.ramp;
            self.v * self.ramp * s * s * s * s * (2.5 - s * (3.0 - s))
        };
        let end = self.stop();
        if t <= 0.0 {
            0.0
        } else if t < self.ramp {
            up(t)
        } else if t <= end - self.ramp {
            self.v * (t - 0.5 * self.ramp)
        } else if t < end {
            self.length - up(end - t)
        } else {
            self.length
        }
    }
    fn bubble(&self, v: f64) -> Flight {
        Flight {
            v,
            flow: self.flow,
            inner: self.inner,
            outer: self.outer,
            ship: self.ship,
            eye: crate::bubble::Eye::Centre,
        }
    }

    /// The first world met within `span` by a ray that goes straight back from the place `x`.
    fn world(&self, t: f64, x: &[f64; 3], n: &[f64; 3], size: f64, span: f64) -> Option<Seen> {
        let c = n.map(|a| -a);
        let mut best: Option<(f64, Seen)> = None;
        for (w, what) in self.worlds.iter().zip([What::Origin, What::Destination]) {
            let y = core::array::from_fn(|i| x[i] - w.at[i]);
            if let Some(s) = first(&y, &c, w.radius) {
                if s <= span && best.is_none_or(|b| s < b.0) {
                    let dir = core::array::from_fn(|i| (y[i] + c[i] * s) / w.radius);
                    let left = t - s;
                    best = Some((
                        s,
                        Seen {
                            what,
                            dir,
                            g: 1.0 / size,
                            left,
                        },
                    ));
                }
            }
        }
        best.map(|b| b.1)
    }
    fn ship_at(&self, t: f64, x: &[f64; 3], n: &[f64; 3], size: f64) -> Option<(f64, Seen)> {
        if dot(x, x) <= self.ship * self.ship {
            return None;
        }
        let c = n.map(|a| -a);
        let (s, dir) = self.hull.meet(&x.map(|a| a / self.ship), &c)?;
        let s = s * self.ship;
        Some((
            s,
            Seen {
                what: What::Ship,
                dir,
                g: 1.0 / size,
                left: t - s,
            },
        ))
    }

    /// How long a ray outside the bubble flies back before it touches it, `None` if never. `x` is from the ship.
    fn approach(&self, t0: f64, x: &[f64; 3], n: &[f64; 3]) -> Option<f64> {
        // the whole trip stays in a tube round the axis: most rays miss it
        let (c2, xc) = (n[1] * n[1] + n[2] * n[2], x[1] * n[1] + x[2] * n[2]);
        let away = x[1] * n[2] - x[2] * n[1];
        let gap2 = x[1] * x[1] + x[2] * x[2] - self.outer * self.outer;
        if gap2 > 0.0 && (xc <= 0.0 || away * away > c2 * self.outer * self.outer * (1.0 + 1e-9)) {
            return None;
        }
        let end = self.stop();
        let start = self.place(t0);
        let at = |s: f64| {
            let mut y: [f64; 3] = core::array::from_fn(|i| x[i] - n[i] * s);
            y[0] += start - self.place(t0 - s);
            y
        };
        // no bubble yet, while the ship stands at the end
        let mut s = (t0 - end).max(0.0);
        loop {
            let t = t0 - s;
            if t <= 0.0 {
                return None;
            }
            let y = at(s);
            let v = self.speed(t);
            let rate = [v - n[0], -n[1], -n[2]];
            let cruise = t > self.ramp && t <= end - self.ramp;
            if cruise {
                match first(&y, &rate, self.outer) {
                    Some(h) if t - h >= self.ramp => return Some(s + h),
                    // on into the ramp, a hair past its end
                    _ => s = t0 - self.ramp + 1e-12,
                }
                continue;
            }
            let gap = sqrt(dot(&y, &y)) - self.outer;
            if gap <= TOUCH {
                if dot(&y, &rate) < 0.0 {
                    return Some(s);
                }
                s += 1e-6;
                continue;
            }
            // nothing closes faster than 1 + v
            let mut h = gap.max(TOUCH) / (1.0 + self.v);
            if t > end - self.ramp {
                h = h.min(t - (end - self.ramp) + 1e-12);
            }
            s += h;
        }
    }

    /// Follow a ray back from `eye` at time `t`, looking along the unit vector `d`; `wall` carries it through the wall.
    fn follow(
        &self,
        t: f64,
        eye: Eye,
        d: &[f64; 3],
        mut wall: impl FnMut(State) -> Option<State>,
    ) -> Seen {
        let mut q = State {
            t,
            x: match eye {
                Eye::Traveller => [0.0; 3],
                Eye::At(p) => [p[0] - self.place(t), p[1], p[2]],
            },
            p: d.map(|c| -c),
        };
        for _ in 0..10_000 {
            let size = sqrt(dot(&q.p, &q.p));
            if !(size < HELD) {
                return Seen::DARK;
            }
            let n = q.p.map(|c| c / size);
            let r2 = dot(&q.x, &q.x);
            let (a, b) = (self.inner, self.outer);
            let here = self.place(q.t);
            let xc = dot(&q.x, &n);
            if q.t > 0.0 && r2 <= a * a {
                // flat inside, whatever the speed: the ship, or straight across to the wall
                if let Some((_, h)) = self.ship_at(q.t, &q.x, &n, size) {
                    return h;
                }
                let s = xc + sqrt((xc * xc + a * a - r2).max(0.0));
                q.t -= s;
                for i in 0..3 {
                    q.x[i] -= n[i] * s;
                }
                // on the wall's side of the edge
                let k = (1.0 + 4e-15) * a / sqrt(dot(&q.x, &q.x));
                q.x = q.x.map(|c| c * k);
                continue;
            }
            if q.t > 0.0 && q.t <= self.stop() && r2 < b * b * (1.0 - 1e-15) {
                match wall(q) {
                    Some(o) => q = o,
                    None => return Seen::DARK,
                }
                continue;
            }
            let place = [here + q.x[0], q.x[1], q.x[2]];
            if q.t <= 0.0 {
                // before the start: everything at rest
                let ship = self.ship_at(q.t, &q.x, &n, size);
                let span = ship.map_or(f64::INFINITY, |s| s.0);
                let sky = Seen {
                    what: What::Sky,
                    dir: n.map(|c| -c),
                    g: 1.0 / size,
                    left: f64::NEG_INFINITY,
                };
                return self
                    .world(q.t, &place, &n, size, span)
                    .or(ship.map(|s| s.1))
                    .unwrap_or(sky);
            }
            // after the stop the ship stands bare at the end
            if q.t > self.stop() {
                if let Some((s, h)) = self.ship_at(q.t, &q.x, &n, size) {
                    if q.t - s >= self.stop() {
                        return self.world(q.t, &place, &n, size, s).unwrap_or(h);
                    }
                }
                let span = q.t - self.stop();
                let y: [f64; 3] = core::array::from_fn(|i| q.x[i] - n[i] * span);
                if dot(&y, &y) < b * b {
                    // the bubble goes while the ray is where it was
                    if let Some(h) = self.world(q.t, &place, &n, size, span) {
                        return h;
                    }
                    q.t = self.stop();
                    q.x = y;
                    continue;
                }
            }
            let touch = self.approach(q.t, &q.x, &n);
            let span = touch.unwrap_or(q.t);
            if let Some(h) = self.world(q.t, &place, &n, size, span) {
                return h;
            }
            let t1 = q.t - span;
            q.x = core::array::from_fn(|i| q.x[i] - n[i] * span);
            q.x[0] += here - self.place(t1);
            q.t = if touch.is_some() { t1 } else { 0.0 };
            if touch.is_some() {
                match wall(q) {
                    Some(o) => q = o,
                    None => return Seen::DARK,
                }
            }
        }
        Seen::DARK
    }

    /// What stands on the straight line from `x` along the unit vector `c` at the moment `t`, whatever light is under way: a plan of the scene and nothing that an eye sees.
    /// Space at one moment is flat, in the bubble's wall too ([`Flow`]), so such a plan is true to scale. Everything in it reads the clock `t`, its frequency is that at rest, and
    /// where there is nothing it is dark.
    pub fn now(&self, t: f64, x: &[f64; 3], c: &[f64; 3]) -> Seen {
        let n = c.map(|a| -a);
        let y = [x[0] - self.place(t), x[1], x[2]];
        let ship = self.ship_at(t, &y, &n, 1.0);
        let span = ship.map_or(f64::INFINITY, |s| s.0);
        let found = self
            .world(t, x, &n, 1.0, span)
            .or(ship.map(|s| s.1))
            .unwrap_or(Seen::DARK);
        Seen {
            left: if found.what == What::Dark {
                found.left
            } else {
                t
            },
            ..found
        }
    }

    /// The sky alone, as the traveller sees it at time `t` at the angle `a` from the way ahead: [`optics_until`](Voyage::optics_until) with nothing beside
    /// the path. All round the axis it is the same, so this angle says all.
    pub fn sky(&self, t: f64, a: f64, n: f64, held: f64) -> Seen {
        let bare = Voyage {
            worlds: self.worlds.map(|w| World { radius: 0.0, ..w }),
            ..*self
        };
        bare.optics_until(t, Eye::Traveller, &[cos(a), sin(a), 0.0], n, held)
    }

    /// Light on the axis, forwards in time: a flash at the place `x` at time `t` that goes ahead or back, `dx/dt = β ± 1` with `β` the flow there, until it gets `to` somewhere or the time
    /// is `until`. Gives time and place where it turns a corner and, in the wall, every 0.05, and whether it got there. Steps in the wall are `1/n` of the time in which the
    /// fastest light crosses it. Outside the wall it goes straight. Both flows are the same on the axis.
    pub fn beam(
        &self,
        t: f64,
        x: f64,
        ahead: bool,
        to: To,
        until: f64,
        n: f64,
    ) -> (Vec<[f64; 2]>, bool) {
        let way = if ahead { 1.0 } else { -1.0 };
        let wall = self.outer - self.inner;
        let h0 = wall / (n * (1.0 + self.v));
        let flow = |t: f64, r: f64| {
            drag(
                &self.bubble(self.speed(t)),
                &[r, 0.0, 0.0],
                &[1.0, 0.0, 0.0],
            )
            .1[0]
        };
        let (mut t, mut x) = (t, x);
        let mut out = vec![[t, x]];
        // how long light that goes straight, at `rate` from what is at the distance `gap`, takes to it
        let reach = |gap: f64, rate: f64| (gap * rate > 0.0).then(|| gap / rate);
        // where a step of length h from (t, r) in the bubble ends: at 1 in its inside, and by fourth order in the wall
        let inside = |t: f64, r: f64, h: f64| self.place(t + h) + r + way * h;
        let through = |t: f64, r: f64, h: f64| {
            let rate = |t: f64, r: f64| way + flow(t, r) - self.speed(t);
            let k1 = rate(t, r);
            let k2 = rate(t + 0.5 * h, r + 0.5 * h * k1);
            let k3 = rate(t + 0.5 * h, r + 0.5 * h * k2);
            let k4 = rate(t + h, r + h * k3);
            self.place(t + h) + r + h / 6.0 * (k1 + 2.0 * (k2 + k3) + k4)
        };
        // the part of a step from x at which it is at the place that it goes to, if that is on its way. The bubble can carry light there that was sent the other way
        let passes = |x: f64, h: f64, at: &dyn Fn(f64) -> f64| {
            let To::Place(p) = to else {
                return None;
            };
            if !((p - x) * (p - at(h)) <= 0.0 && p != x) {
                return None;
            }
            let (mut a, mut b) = (0.0, h);
            for _ in 0..60 {
                let m = 0.5 * (a + b);
                if (p - x) * (p - at(m)) > 0.0 {
                    a = m;
                } else {
                    b = m;
                }
            }
            Some((b, p))
        };
        while t < until {
            let here = self.place(t);
            let r = x - here;
            let moves = t >= 0.0 && t < self.stop();
            let left = until - t;
            if !moves || fabs(r) >= self.outer {
                // straight at 1, to the mirror, to the start, or as far as it cannot have met the wall
                let mut h = if t < 0.0 {
                    left.min(-t)
                } else if moves {
                    let close = (fabs(r) - self.outer) / (1.0 + self.v);
                    left.min(close.max(h0)).min(self.stop() - t)
                } else {
                    left
                };
                let goal = match to {
                    To::Place(p) => reach(p - x, way),
                    To::Ship if !moves => reach(-r, way),
                    To::Ship => None,
                };
                if let Some(s) = goal.filter(|&s| s <= h) {
                    h = s;
                }
                t = if t < 0.0 && h == -t { 0.0 } else { t + h };
                x += way * h;
                out.push([t, x]);
                if goal == Some(h) {
                    return (out, true);
                }
                continue;
            }
            if fabs(r) <= self.inner {
                // at 1 past the ship, which rides along
                let goal = (to == To::Ship).then(|| reach(-r, way)).flatten();
                let edge = self.inner * (1.0 + 4e-15) - way * r;
                let mut h = goal.unwrap_or(edge).min(left).min(self.stop() - t);
                if matches!(to, To::Place(p) if fabs(p - x) <= (1.0 + self.v) * h) {
                    h = h.min(h0); // it may turn round on the way
                }
                let at = |h: f64| inside(t, r, h);
                if let Some((h, p)) = passes(x, h, &at) {
                    out.push([t + h, p]);
                    return (out, true);
                }
                x = at(h);
                t += h;
                out.push([t, x]);
                if goal == Some(h) {
                    return (out, true);
                }
                continue;
            }
            let h = h0.min(left).min(self.stop() - t);
            let at = |h: f64| through(t, r, h);
            if let Some((h, p)) = passes(x, h, &at) {
                out.push([t + h, p]);
                return (out, true);
            }
            x = at(h);
            t += h;
            let after = fabs(x - self.place(t));
            if t - out[out.len() - 1][0] >= 0.05 || after <= self.inner || after >= self.outer {
                out.push([t, x]);
            }
        }
        if out[out.len() - 1][0] < t {
            out.push([t, x]);
        }
        (out, false)
    }

    /// Has a ray in the wall left it, going back? Outwards past the outer edge, inwards past the inner one, or the bubble
    /// is not yet there.
    fn out(&self, q: &State) -> bool {
        let r2 = dot(&q.x, &q.x);
        if q.t <= 0.0 || r2 <= self.inner * self.inner {
            return true;
        }
        if r2 < self.outer * self.outer {
            return false;
        }
        let k = 1.0 / sqrt(dot(&q.p, &q.p));
        let v = self.speed(q.t);
        q.x[0] * (v - q.p[0] * k) - (q.x[1] * q.p[1] + q.x[2] * q.p[2]) * k > 0.0
    }

    /// Engine 1: ray optics in the moving medium, in coordinate time, by a fixed fourth-order rule with steps `1/n` of the
    /// time in which the fastest light crosses the wall. The flat parts are straight.
    pub fn optics(&self, t: f64, eye: Eye, d: &[f64; 3], n: f64) -> Seen {
        self.optics_until(t, eye, d, n, HELD)
    }
    /// [`optics`](Voyage::optics) with another limit than [`HELD`]. For pictures 1e9 will do: nothing is seen at `g < 1e-9`.
    pub fn optics_until(&self, t: f64, eye: Eye, d: &[f64; 3], n: f64, held: f64) -> Seen {
        self.follow(t, eye, d, |q| self.cross(q, n, held))
    }
    /// Back through the wall from `q`, by the fixed rule of [`optics`](Voyage::optics). `None` if the frequency grows past `held`.
    fn cross(&self, mut q: State, n: f64, held: f64) -> Option<State> {
        let h0 = (self.outer - self.inner) / (n * (1.0 + self.v));
        let rate = |t: f64, x: &[f64; 3], p: &[f64; 3]| {
            let v = self.speed(t);
            let (g, b) = drag(&self.bubble(v), x, p);
            let k = 1.0 / sqrt(dot(p, p));
            ([v - b[0] - p[0] * k, -b[1] - p[1] * k, -b[2] - p[2] * k], g)
        };
        let go = |a: &[f64; 3], c: f64, k: &[f64; 3]| -> [f64; 3] {
            core::array::from_fn(|i| a[i] + c * k[i])
        };
        loop {
            // a step ends where the bubble starts
            let h = h0.min(q.t);
            let k1 = rate(q.t, &q.x, &q.p);
            let m = q.t - 0.5 * h;
            let k2 = rate(m, &go(&q.x, 0.5 * h, &k1.0), &go(&q.p, 0.5 * h, &k1.1));
            let k3 = rate(m, &go(&q.x, 0.5 * h, &k2.0), &go(&q.p, 0.5 * h, &k2.1));
            let k4 = rate(q.t - h, &go(&q.x, h, &k3.0), &go(&q.p, h, &k3.1));
            for i in 0..3 {
                q.x[i] += h / 6.0 * (k1.0[i] + 2.0 * (k2.0[i] + k3.0[i]) + k4.0[i]);
                q.p[i] += h / 6.0 * (k1.1[i] + 2.0 * (k2.1[i] + k3.1[i]) + k4.1[i]);
            }
            q.t -= h;
            if !(dot(&q.p, &q.p) < held * held) {
                return None;
            }
            if self.out(&q) {
                return Some(q);
            }
        }
    }

    /// Engine 3, for a picture from aboard: the way out through the wall from a [`Aboard`] table.
    pub fn aboard(&self, t: f64, n: f64, held: f64, rows: usize) -> Aboard {
        let rows = rows.max(3);
        let rows = (0..rows)
            .map(|i| {
                let a = core::f64::consts::PI * i as f64 / (rows - 1) as f64;
                let mut gone = None;
                // the first crossing alone: what comes after it is not looked at
                self.follow(t, Eye::Traveller, &[cos(a), sin(a), 0.0], |q| {
                    gone = self.cross(q, n, held);
                    None
                });
                gone
            })
            .collect();
        Aboard {
            trip: *self,
            t,
            n,
            held,
            rows,
        }
    }

    /// Engine 2: the wall by Hamilton's equations in four dimensions, for the metric itself with its derivatives by
    /// forward-mode duals, order 8, adaptive. `p_t` is integrated, not conserved, since the speed changes.
    /// Also returns the worst `|g^μν p_μ p_ν|/|p|²`.
    pub fn hamilton(&self, t: f64, eye: Eye, d: &[f64; 3], rtol: f64) -> (Seen, f64) {
        let mut null = 0.0f64;
        let seen = self.follow(t, eye, d, |q| {
            let m = Trip(*self);
            let size = sqrt(dot(&q.p, &q.p));
            let b = Comoving(m.now(q.t)).wind(&q.x);
            let mut y = [
                q.t,
                q.x[0],
                q.x[1],
                q.x[2],
                -1.0 - dot(&b, &q.p) / size,
                q.p[0] / size,
                q.p[1] / size,
                q.p[2] / size,
            ];
            let mut scale = size;
            let wall = self.outer - self.inner;
            let large = |y: &[f64; 8]| sqrt(dot(&[y[5], y[6], y[7]], &[y[5], y[6], y[7]]));
            let state = |y: &[f64; 8], k: f64| State {
                t: y[0],
                x: [y[1], y[2], y[3]],
                p: [k * y[5], k * y[6], k * y[7]],
            };
            loop {
                let o = integrate_high_order(
                    |y: &[f64; 8]| {
                        let v = geodesic_rhs_jet(&m, y);
                        v.map(|c| -c / v[0])
                    },
                    y,
                    y[0],
                    Options {
                        rtol,
                        atol: rtol,
                        h0: 1e-3 * wall,
                        h_max: wall / (4.0 * (1.0 + self.v)),
                        max_steps: 100_000,
                    },
                    |y| {
                        if self.out(&state(y, 1.0)) {
                            Some(1)
                        } else {
                            // light keeps its path when its frequency is scaled, and p_t its figures
                            (!(1e-2..1e2).contains(&large(y))).then_some(2)
                        }
                    },
                    |_, y| {
                        let g = grkit_metric::metric::norm_covector(
                            &m,
                            &[y[0], y[1], y[2], y[3]],
                            &[y[4], y[5], y[6], y[7]],
                        );
                        let l = large(y);
                        null = null.max((g / (l * l)).abs());
                    },
                );
                y = o.y;
                match o.stop {
                    Stop::Event(2) if scale * large(&y) < HELD => {
                        let k = large(&y);
                        scale *= k;
                        for c in &mut y[4..] {
                            *c /= k;
                        }
                    }
                    Stop::Event(1) => return Some(state(&y, scale)),
                    Stop::End => {
                        y[0] = 0.0;
                        return Some(state(&y, scale));
                    }
                    _ => return None,
                }
            }
        });
        (seen, null)
    }
}

/// The rays from aboard at one moment, by a table. The bubble is the same all round its axis and the traveller is on it, so where
/// a ray leaves the wall, going back, depends on one angle only: that from the way ahead. A picture then costs a few hundred
/// crossings of the wall, and not one for each of its pixels. Between two rows that differ too much for a straight line, as they do where light has
/// lingered at a horizon, the wall is crossed after all.
#[derive(Clone, Debug)]
pub struct Aboard {
    trip: Voyage,
    t: f64,
    n: f64,
    held: f64,
    /// Where the ray of each angle, evenly from 0 to π and in the plane of x and y, leaves the wall for the first time.
    rows: Vec<Option<State>>,
}

impl Aboard {
    /// Like [`Voyage::optics_until`] for the traveller.
    pub fn seen(&self, d: &[f64; 3]) -> Seen {
        let mut first = true;
        self.trip.follow(self.t, Eye::Traveller, d, |q| {
            if core::mem::take(&mut first) {
                if let Some(o) = self.between(d) {
                    return o;
                }
            }
            self.trip.cross(q, self.n, self.held)
        })
    }
    /// `None` where the rows cannot tell, and `Some(None)` for a ray that is held in the wall.
    fn between(&self, d: &[f64; 3]) -> Option<Option<State>> {
        let side = sqrt(d[1] * d[1] + d[2] * d[2]);
        let last = self.rows.len() - 1;
        let u = atan2(side, d[0]) / core::f64::consts::PI * last as f64;
        let i = (u as usize).min(last - 1);
        let s = u - i as f64;
        let (a, b) = match (self.rows[i], self.rows[i + 1]) {
            (None, None) => return Some(None),
            (a, b) => (a?, b?),
        };
        let size = |q: &State| sqrt(dot(&q.p, &q.p));
        let (pa, pb) = (size(&a), size(&b));
        let turn = 1.0 - dot(&a.p, &b.p) / (pa * pb);
        // by a thirteenth of a radian, half an e-fold of frequency or 0.4 in time
        if turn > 3e-3 || fabs(log(pa / pb)) > 0.5 || fabs(a.t - b.t) > 0.4 {
            return None;
        }
        let mix = |a: f64, b: f64| a + (b - a) * s;
        let n: [f64; 3] = core::array::from_fn(|k| mix(a.p[k] / pa, b.p[k] / pb));
        let k = exp(mix(log(pa), log(pb))) / sqrt(dot(&n, &n));
        let (x, r) = (mix(a.x[0], b.x[0]), mix(a.x[1], b.x[1]));
        let (c, e) = if side > 0.0 {
            (d[1] / side, d[2] / side)
        } else {
            (1.0, 0.0)
        };
        Some(Some(State {
            t: mix(a.t, b.t),
            x: [x, r * c, r * e],
            p: [k * n[0], k * n[1] * c, k * n[1] * e],
        }))
    }
}

/// The metric of a [`Voyage`] in the ship's chart `(t, X, y, z)`, `X = x − x_s(t)`: [`Comoving`] with the speed of the
/// moment. It branches on the value of `t`, so it is no use in certified types.
#[derive(Clone, Copy, Debug)]
pub struct Trip(pub Voyage);

impl Trip {
    fn now(&self, t: f64) -> Bubble<Wall> {
        Bubble {
            v: self.0.speed(t),
            shape: Wall::new(self.0.inner, self.0.outer),
            flow: self.0.flow,
        }
    }
    fn wind<T: Real>(&self, x: &[T; 4]) -> [T; 3] {
        let one = Bubble {
            v: 1.0,
            shape: Wall::new(self.0.inner, self.0.outer),
            flow: self.0.flow,
        };
        let v = self.0.speed(x[0]);
        Comoving(one).wind(&[x[1], x[2], x[3]]).map(|b| v * b)
    }
}

impl Metric for Trip {
    const COORDS: [&'static str; 4] = ["t", "X", "y", "z"];
    const CHART: &'static str = "warp bubble from rest to rest, the ship's chart";
    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        let b = self.wind(x);
        let (o, l) = (T::cst(0.0), T::cst(1.0));
        let b2 = b[0] * b[0] + b[1] * b[1] + b[2] * b[2];
        [
            [b2 - l, -b[0], -b[1], -b[2]],
            [-b[0], l, o, o],
            [-b[1], o, l, o],
            [-b[2], o, o, l],
        ]
    }
}
