//! A hypothetical source: any path that is drawn, and the wave that a mass on it would send out.
//!
//! **The model.** A mass `m` follows the path `q(t)` in a plane, and an equal one its mirror image, `−q(t)`. Their middle stays where it is and the momentum
//! adds up to nothing, as it must: a single mass cannot be waved about, because what pushes it recoils. Nothing is said about what moves them. The far field is Einstein's quadrupole formula,
//!
//! ```text
//!     hᵢⱼ = (2G/c⁴D) d²/dt² Qᵢⱼ  (transverse, traceless),    Qᵢⱼ = 2m qᵢqⱼ,
//! ```
//!
//! at the retarded time, for a source whose plane is seen face on: `h₊ = (2Gm/c⁴D)(x² − y²)¨` and `h× = (4Gm/c⁴D)(xy)¨`. The first axis is the frame's `X`, the second its `Y`.
//!
//! **What it leaves out.** Terms of relative order `v/c` and higher. Whatever holds the masses on their way: its stress adds up to at least `2m|(qᵢqⱼ)¨|/2`, some `mv²` (the virial of the forces), so if it is made of anything that has no
//! more stress than energy, it weighs at least `(v/c)²` of the masses, and what that weight radiates is smaller than `h` by the same factor or more. That is an estimate and not a proof. And the pull of
//! the masses on each other, which would matter only near `2Gm/c²`.
//!
//! **Smoothing.** `h` takes two derivatives, and a drawn line has corners. The path is therefore taken to be the average of the drawn one with a Gaussian weight of standard deviation `smooth` in time. For a line of straight pieces at even speed, whose
//! velocity jumps by `Δuₖ` at `tₖ`, that average and all its derivatives have closed forms:
//!
//! ```text
//!     q¨ = Σ Δuₖ g(t − tₖ),   q˙ = Σ Δuₖ Φ(t − tₖ),   q = q₀ + Σ Δuₖ [(t − tₖ)Φ + smooth² g],
//! ```
//!
//! with `g` the Gaussian and `Φ` its integral. Before the first point and after the last the masses are at rest.

use crate::C;
use srkit_core::units::GM_SUN;
use std::f64::consts::PI;

/// A drawn path, smoothed.
#[derive(Clone, Debug, PartialEq)]
pub struct Path {
    first: [f64; 2],
    /// When the velocity changes, and by how much.
    bends: Vec<(f64, [f64; 2])>,
    smooth: f64,
    end: f64,
}
/// Place, velocity, acceleration and its rate.
pub type Motion = [[f64; 2]; 4];

impl Path {
    /// From points `[t, x, y]` with times that grow, in any units, and the standard deviation of the smoothing in the unit of time.
    /// Points at the same time as the one before are left out. `None` for fewer than two points or no smoothing.
    pub fn new(points: &[[f64; 3]], smooth: f64) -> Option<Path> {
        if !(smooth > 0.0) || points.iter().flatten().any(|v| !v.is_finite()) {
            return None;
        }
        let mut kept: Vec<[f64; 3]> = vec![*points.first()?];
        for p in &points[1..] {
            if p[0] > kept[kept.len() - 1][0] {
                kept.push(*p);
            }
        }
        if kept.len() < 2 {
            return None;
        }
        let mut speed = [0.0; 2];
        let mut bends = Vec::with_capacity(kept.len());
        for k in 0..kept.len() {
            let next = match kept.get(k + 1) {
                Some(b) => {
                    let dt = b[0] - kept[k][0];
                    [(b[1] - kept[k][1]) / dt, (b[2] - kept[k][2]) / dt]
                }
                None => [0.0; 2],
            };
            bends.push((kept[k][0], [next[0] - speed[0], next[1] - speed[1]]));
            speed = next;
        }
        Some(Path {
            first: [kept[0][1], kept[0][2]],
            bends,
            smooth,
            end: kept[kept.len() - 1][0],
        })
    }
    /// When it begins and ends to move, to one part in 10⁸ of its jumps: six standard deviations before the first point and after the last.
    pub fn span(&self) -> [f64; 2] {
        [
            self.bends[0].0 - 6.0 * self.smooth,
            self.end + 6.0 * self.smooth,
        ]
    }
    pub fn at(&self, t: f64) -> Motion {
        let s = self.smooth;
        let mut out = [self.first, [0.0; 2], [0.0; 2], [0.0; 2]];
        for (tk, du) in &self.bends {
            let u = (t - tk) / s;
            if u < -8.0 {
                break; // they are in order, and the rest is still to come
            }
            let g = libm::exp(-0.5 * u * u) / (libm::sqrt(2.0 * PI) * s);
            let phi = 0.5 * libm::erfc(-u / core::f64::consts::SQRT_2);
            let by = [(t - tk) * phi + s * s * g, phi, g, -g * u / s];
            for (row, by) in out.iter_mut().zip(by) {
                for (v, d) in row.iter_mut().zip(du) {
                    *v += d * by;
                }
            }
        }
        out
    }
}

/// The two masses on a path: a drawing whose lengths are multiplied by `size` metres and whose times by `pace` seconds.
#[derive(Clone, Debug, PartialEq)]
pub struct Twins {
    pub path: Path,
    pub size: f64,
    pub pace: f64,
    /// Each of the two, in masses of the Sun.
    pub suns: f64,
    /// Distance from the Earth, m.
    pub distance: f64,
}
impl Twins {
    /// The motion of the first mass at the time `t` in seconds, in metres and seconds.
    pub fn motion(&self, t: f64) -> Motion {
        let m = self.path.at(t / self.pace);
        let mut by = self.size;
        m.map(|v| {
            let out = v.map(|v| v * by);
            by /= self.pace;
            out
        })
    }
    pub fn span(&self) -> [f64; 2] {
        self.path.span().map(|t| t * self.pace)
    }
    /// `[h₊, h×]` on the Earth, in the frame whose `X` and `Y` are the drawing's axes.
    pub fn strain(&self, t: f64) -> [f64; 2] {
        let [q, u, a, _] = self.motion(t);
        let k = 2.0 * self.suns * GM_SUN / (C * C * C * C * self.distance);
        let second = |i: usize, j: usize| q[i] * a[j] + 2.0 * u[i] * u[j] + a[i] * q[j];
        [k * (second(0, 0) - second(1, 1)), 2.0 * k * second(0, 1)]
    }
    /// The power sent out in gravitational waves in all directions, as mc² of Suns for each second: `(G/5c⁵) Q⃛ᵢⱼQ⃛ᵢⱼ` with the trace taken off.
    pub fn power(&self, t: f64) -> f64 {
        let [q, u, a, b] = self.motion(t);
        let third = |i: usize, j: usize| {
            2.0 * (q[i] * b[j] + 3.0 * u[i] * a[j] + 3.0 * a[i] * u[j] + b[i] * q[j])
        };
        let (xx, yy, xy) = (third(0, 0), third(1, 1), third(0, 1));
        let trace = (xx + yy) / 3.0;
        let square = (xx - trace) * (xx - trace)
            + (yy - trace) * (yy - trace)
            + trace * trace
            + 2.0 * xy * xy;
        let gm = self.suns * GM_SUN;
        gm / libm::pow(C, 7.0) * self.suns * square / 5.0
    }
    /// The greatest speed over the path, in units of `c`, at `n` moments.
    pub fn fastest(&self, n: usize) -> f64 {
        let [a, b] = self.span();
        (0..n)
            .map(|k| {
                let u = self.motion(a + (b - a) * k as f64 / (n - 1) as f64)[1];
                libm::hypot(u[0], u[1]) / C
            })
            .fold(0.0, f64::max)
    }
}
