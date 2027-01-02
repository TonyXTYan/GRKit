//! Two clouds of gas that hold themselves together and collide, for the lab about them: `clouds.rs` and `ball.rs` of `grkit-methods`, and light through the gas.

use grkit_methods::ball::{last, Ball, Star, STEPS};
use grkit_methods::clouds::{Gas, Meeting};

/// How far apart the clouds are at the beginning, over the sum of their radii.
pub const APART: f64 = 1.3;

/// A collision, as it is asked for, and what GRKit itself has worked out of it.
pub struct Run {
    /// What was asked for.
    pub meeting: Meeting,
    /// The shape of both clouds.
    pub ball: Ball,
    /// The gas by GRKit itself, if it was asked for.
    pub gas: Option<Gas>,
    /// Steps since the beginning.
    pub steps: usize,
}
impl Run {
    pub fn new(m: [f64; 2], r: [f64; 2], gamma: f64, near: f64, fast: f64) -> Option<Run> {
        let good = |x: f64| x > 0.0 && x.is_finite();
        if !(m.iter().chain(&r).all(|&x| good(x)) && gamma > 1.3 && gamma < 3.0 && near >= 0.0) {
            return None;
        }
        Some(Run {
            meeting: Meeting {
                m,
                r,
                gamma,
                near,
                fast,
                apart: APART,
            },
            ball: Ball::new(gamma),
            gas: None,
            steps: 0,
        })
    }
    /// What a graphics card needs for the same start: half of the grid's side, the least density and its pressure, the index `n`, and for each cloud its middle, its velocity, and the density and the pressure in its middle.
    pub fn facts(&self) -> Vec<f64> {
        let m = &self.meeting;
        let mut out = vec![m.half()];
        out.extend(m.least());
        out.push(self.ball.index);
        for (k, (at, goes)) in m.starts().into_iter().enumerate() {
            out.extend(at);
            out.extend(goes);
            out.extend(self.ball.at(m.m[k], m.r[k], 0.0));
        }
        out
    }
    /// The gas on `n`³ cells at the beginning.
    pub fn begin(&mut self, n: usize) {
        self.gas = Some(self.meeting.gas(n));
        self.steps = 0;
    }
}
/// The limits of a ball with that `Γ`: [`last`], and [`Ball::deepest`].
pub fn limit(gamma: f64) -> (Star, f64) {
    (last(gamma), Ball::new(gamma).deepest())
}
/// Rows of [`Ball::shape`].
pub const ROWS: usize = STEPS + 1;

/// From where the gas is seen: the angle from straight above and the one round that, how far from the middle of the grid, and `tan` of half of what the lesser side of the picture shows.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Eye {
    pub tilt: f64,
    pub turn: f64,
    pub far: f64,
    pub half: f64,
}
/// How it is looked at: how much light is held back along a length of 1 where the gas is `dense`, the pressure over the density that counts as `warm`, and by which power of that it shines.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Look {
    pub deep: f64,
    pub dense: f64,
    pub warm: f64,
    pub power: f64,
}
/// How much gas there is at a place, how warm it is, both over `over`, and how much of it is the first cloud's: evenly between the eight nearest cells.
fn between(gas: &Gas, over: [f64; 2], x: [f64; 3]) -> [f64; 3] {
    let (n, cell) = (gas.n, gas.wide());
    let least = 2.0 * gas.least[0];
    let point = |p: [usize; 3]| -> [f64; 3] {
        let w = gas.prim((p[2] * n + p[1]) * n + p[0]);
        [
            (w[0] - least).max(0.0) / over[0],
            w[4] / w[0] / over[1],
            w[5],
        ]
    };
    let u = x.map(|x| ((x + gas.half) / cell - 0.5).clamp(0.0, (n - 1) as f64));
    let i = u.map(|u| (u as usize).min(n - 2));
    let mut out = [0.0; 3];
    for c in 0..8 {
        let mut by = 1.0;
        let mut p = i;
        for k in 0..3 {
            let s = u[k] - i[k] as f64;
            if (c >> k) & 1 == 1 {
                by *= s;
                p[k] += 1;
            } else {
                by *= 1.0 - s;
            }
        }
        if by > 0.0 {
            let v = point(p);
            for k in 0..3 {
                out[k] += by * v[k];
            }
        }
    }
    out
}
/// A cut through the plane that the clouds go round in, `half` up and down from its middle, by rows of `w` points from the top: what [`see`] goes by at each.
pub fn cut(gas: &Gas, half: f64, over: [f64; 2], w: usize, h: usize) -> Vec<[f64; 3]> {
    let wide = 2.0 * half / w.min(h) as f64;
    (0..w * h)
        .map(|k| {
            let x = wide * ((k % w) as f64 + 0.5 - 0.5 * w as f64);
            let y = wide * (0.5 * h as f64 - 0.5 - (k / w) as f64);
            if x.abs().max(y.abs()) < gas.half {
                between(gas, over, [x, y, 0.0])
            } else {
                [0.0; 3]
            }
        })
        .collect()
}
/// What each pixel of a picture of `w` by `h` gathers, row by row from the top: light, light times how warm it is, light times the first cloud's share, and what is let through from behind. `RAYS` in `labs/parts/clouds-view.js` is
/// the same on a graphics card.
pub fn see(
    gas: &Gas,
    eye: &Eye,
    look: &Look,
    w: usize,
    h: usize,
    rows: core::ops::Range<usize>,
) -> Vec<[f64; 4]> {
    let (st, ct) = (libm::sin(eye.tilt), libm::cos(eye.tilt));
    let (sp, cp) = (libm::sin(eye.turn), libm::cos(eye.turn));
    let back = [st * cp, st * sp, ct]; // from the middle to the eye
    let right = [-sp, cp, 0.0];
    let up = [-ct * cp, -ct * sp, st];
    let cell = gas.wide();
    let at = |x: [f64; 3]| between(gas, [look.dense, look.warm], x);
    let wide = eye.half * 2.0 / w.min(h) as f64;
    (rows.start * w..rows.end * w)
        .map(|k| {
            let (a, b) = (
                wide * ((k % w) as f64 + 0.5 - 0.5 * w as f64),
                wide * (0.5 * h as f64 - 0.5 - (k / w) as f64),
            );
            let d: [f64; 3] = core::array::from_fn(|i| a * right[i] + b * up[i] - back[i]);
            let long = libm::sqrt(d.iter().map(|d| d * d).sum::<f64>());
            let d = d.map(|d| d / long);
            let from = back.map(|b| b * eye.far);
            // where the ray is in the box
            let (mut first, mut end) = (0.0_f64, f64::INFINITY);
            for i in 0..3 {
                let one = (-gas.half - from[i]) / d[i];
                let other = (gas.half - from[i]) / d[i];
                first = first.max(one.min(other));
                end = end.min(one.max(other));
            }
            let mut out = [0.0, 0.0, 0.0, 1.0];
            let step = STRIDE * cell;
            let mut s = first + 0.5 * step;
            while s < end && out[3] > OPAQUE {
                let it = at(core::array::from_fn(|i| from[i] + s * d[i]));
                let pass = libm::exp(-look.deep * it[0] * step);
                let given = out[3] * (1.0 - pass) * libm::pow(it[1], look.power);
                out = [
                    out[0] + given,
                    out[1] + given * it[1],
                    out[2] + given * it[2],
                    out[3] * pass,
                ];
                s += step;
            }
            out
        })
        .collect()
}
/// How far a ray goes at once, over the width of a cell.
pub const STRIDE: f64 = 0.75;
/// A ray ends where less than this is let through.
pub const OPAQUE: f64 = 0.005;
