//! A black hole in front of a sky, for an eye at rest at Schwarzschild radius `r`, `G = c = M = 1`.
//!
//! A ray that the eye sees at the angle `θ` from the middle of the hole left the far sky at the angle
//!
//! `β(θ) = π − sweep(θ)`
//!
//! from the direction of the hole, where `sweep` is the azimuth that the ray turns through about the hole on its way out,
//! by the closed form of `grkit-schwarzschild`. Negative `β` is the other side of the hole, and below `−π` the ray has been
//! round it. Everything else here is that one function, put in tables: a picture needs `β` for each of its pixels.

use grkit_num::root;
use grkit_schwarzschild::{Fate, Schwarzschild};
use libm::{asin, cos, exp, sin, sqrt};
use std::f64::consts::PI;

/// An eye at rest.
#[derive(Clone, Copy, Debug)]
pub struct Eye {
    hole: Schwarzschild,
    pub r: f64,
}

/// `ln` of the smallest angle from the shadow's edge in a [table](Eye::table), as a share of the whole.
pub const DEEP: f64 = -18.0;

impl Eye {
    /// `None` at the photon sphere or inside it, where the hole fills half of the sky or more.
    pub fn new(r: f64) -> Option<Self> {
        (r > 3.0 && r.is_finite()).then(|| Eye {
            hole: Schwarzschild::new(1.0),
            r,
        })
    }
    /// The radius of the shadow, an angle.
    pub fn edge(&self) -> f64 {
        asin(self.hole.critical_impact_parameter() * self.hole.static_rate(self.r) / self.r)
    }
    /// How much light from far away is raised in frequency here.
    pub fn raised(&self) -> f64 {
        1.0 / self.hole.static_rate(self.r)
    }
    /// Where the light seen at `theta` came from, `β`. Not a number in the shadow.
    pub fn beta(&self, theta: f64) -> f64 {
        match self.hole.launch(self.r, sin(theta), -cos(theta), 0.0) {
            Fate::Escapes { sweep, .. } => PI - sweep,
            _ => f64::NAN,
        }
    }
    /// `θ` of row `i` of `n`: from the edge to straight behind, evenly in the logarithm of the distance from the edge.
    pub fn theta(&self, i: usize, n: usize) -> f64 {
        let edge = self.edge();
        let s = DEEP * (1.0 - i as f64 / (n - 1) as f64);
        edge + (PI - edge) * exp(s)
    }
    /// `β` at the [`theta`](Eye::theta) of `n` rows.
    pub fn table(&self, n: usize) -> Vec<f64> {
        (0..n)
            .map(|i| {
                if i + 1 == n {
                    PI
                } else {
                    self.beta(self.theta(i, n))
                }
            })
            .collect()
    }

    /// Where the eye sees a point of the sky at `beta` from the hole, `0 ≤ β ≤ π`: on its own side (`order` 0), on the
    /// other side (1), on its own again after a turn round the hole (2), and so on.
    pub fn image(&self, beta: f64, order: usize) -> f64 {
        let turns = 2.0 * PI * order.div_ceil(2) as f64;
        // β as beta(θ) has it: β, −β, β − 2π, −β − 2π …
        let want = if order % 2 == 0 {
            beta - turns
        } else {
            2.0 * PI - beta - turns
        };
        let want = if order == 1 { -beta } else { want };
        let edge = self.edge();
        // in the logarithm of the distance from the edge the function is close to a line
        let s = root(
            |s| {
                let b = self.beta(edge + (PI - edge) * exp(s));
                // so near the edge that rounding puts the ray inside: as if it had gone round for ever
                (if b.is_nan() { f64::NEG_INFINITY } else { b }) - want
            },
            -34.0,
            0.0,
        );
        edge + (PI - edge) * exp(s)
    }
    /// How much more light than without the hole comes from a small source seen at `theta`: `sin θ dθ/(sin β dβ)`, without
    /// the common factor from [`raised`](Eye::raised). It has no bound at `β = 0`, so this is `sin θ dθ/dβ`, to be divided by `sin β`.
    pub fn spread(&self, theta: f64) -> f64 {
        let h = 1e-4 * (theta - self.edge()).min(PI - theta).min(1.0);
        if !(h > 0.0) {
            return 0.0;
        }
        let slope = (self.beta(theta + h) - self.beta(theta - h)) / (2.0 * h);
        (sin(theta) / slope).abs()
    }

    /// The path of the light seen at `theta`, from the eye outwards: points `[along, across]` from the hole, the eye being at
    /// `[−r, 0]`, to the distance `far` or to the horizon.
    pub fn path(&self, theta: f64, far: f64, n: usize) -> Vec<[f64; 2]> {
        let b = self.hole.impact_parameter(self.r, sin(theta));
        let inwards = cos(theta) > 0.0;
        let turns = inwards && theta > self.edge();
        let low = if turns { self.hole.periapsis(b) } else { 2.0 };
        let at = |r: f64, phi: f64| [-r * cos(phi), r * sin(phi)];
        // evenly in the square root of the distance from the turning point, where r hardly changes
        let leg = |from: f64, to: f64, i: usize| {
            let s = i as f64 / n as f64;
            from + (to - from) * s * s
        };
        let mut out = vec![at(self.r, 0.0)];
        if inwards {
            for i in (0..n).rev() {
                let r = leg(low, self.r, i);
                out.push(at(r, self.hole.sweep_between(b, r, self.r)));
            }
        }
        if !inwards {
            for i in 1..=n {
                let r = leg(self.r, far, i);
                out.push(at(r, self.hole.sweep_between(b, self.r, r)));
            }
        } else if turns {
            let half = self.hole.sweep_from_periapsis(b, self.r);
            for i in 1..=n {
                let r = leg(low, far, i);
                out.push(at(r, half + self.hole.sweep_from_periapsis(b, r)));
            }
        }
        out
    }
    /// The angle that light seen at `theta` was bent by. Not a number in the shadow.
    pub fn bend(&self, theta: f64) -> f64 {
        theta - self.beta(theta)
    }
}

/// `ln` of the smallest angle from the shadow's edge in [`Eye::ways`], on either side of it, as a share of the whole.
pub const DEEP_WAY: f64 = -12.0;
/// How far round the hole [`Eye::ways`] goes: a disc's plane is crossed every half turn, so three times at most.
pub const ROUND: f64 = 3.0 * PI;
/// `1/r` beyond which a way is not followed: deep inside the horizon.
const INSIDE: f64 = 64.0;

impl Eye {
    /// `θ` of row `i` of the `2n` of [`ways`](Eye::ways): `n` from the middle of the hole to the shadow's edge, then `n` from the edge to straight
    /// behind, both evenly in the logarithm of the distance from the edge.
    pub fn theta_way(&self, i: usize, n: usize) -> f64 {
        let edge = self.edge();
        let s = |i: usize| exp(DEEP_WAY * i as f64 / (n - 1) as f64);
        if i < n {
            edge * (1.0 - s(i))
        } else {
            edge + (PI - edge) * s(2 * n - 1 - i)
        }
    }
    /// For the rays of the same rows, how far each has turned about the hole where it comes within the radius `to`, where within `from`, where it comes closest, and where it is out of
    /// `to` again, in the closed form. An eye within `to` begins at 0. A ray that stays out of a radius has the closest for it, and one that ends in the hole has where it comes within `from` for the last two.
    pub fn stops(&self, n: usize, from: f64, to: f64) -> Vec<[f64; 4]> {
        (0..2 * n)
            .map(|i| {
                let theta = self.theta_way(i, n);
                let b = self.hole.impact_parameter(self.r, sin(theta));
                let way = |r: f64| self.hole.sweep_between(b, r.min(self.r), self.r);
                if i == 0 || i + 1 == 2 * n {
                    return [0.0; 4];
                }
                if theta < self.edge() {
                    let last = way(from);
                    return [way(to), last, last, last];
                }
                if cos(theta) <= 0.0 {
                    let away = if to > self.r {
                        self.hole.sweep_between(b, self.r, to)
                    } else {
                        0.0
                    };
                    return [0.0, 0.0, 0.0, away];
                }
                let low = self.hole.periapsis(b);
                let turned = self.hole.sweep_from_periapsis(b, self.r);
                let leg = |r: f64| {
                    if r > low {
                        self.hole.sweep_from_periapsis(b, r)
                    } else {
                        0.0
                    }
                };
                [
                    turned - leg(to.min(self.r)),
                    turned - leg(from),
                    turned,
                    turned + leg(to),
                ]
            })
            .collect()
    }
    /// The ways of all rays: `sin θ / r` for each [`theta_way`](Eye::theta_way) (rows) at `m` azimuths about the hole, from 0, where the eye is, evenly to
    /// [`ROUND`]. The ray seen at `θ` is at the radius `r` when it has turned through `φ`, and there lies what it shows.
    ///
    /// With `u = 1/r` a ray obeys `u″ = 3u² − u`, from `u = 1/r₀` and `u′ = cot θ √(1 − 2/r₀)/r₀` on. Each step is the Taylor series of that in `φ`. `sin θ/r` and not
    /// `1/r`, because that stays smooth down to `θ = 0`: if light went straight it were `sin(θ + φ)/r₀`. Past the horizon a way stays at [`INSIDE`]. Where the ray has left
    /// for the sky the equation goes on below zero, so that a value between two rows is right up to there.
    pub fn ways(&self, n: usize, m: usize) -> Vec<f64> {
        const ORDER: usize = 9;
        let h = ROUND / (m - 1) as f64;
        let k = self.hole.static_rate(self.r) / self.r;
        let mut out = Vec::with_capacity(2 * n * m);
        for i in 0..2 * n {
            let theta = self.theta_way(i, n);
            let (s, c) = (sin(theta), cos(theta));
            if i == 0 || i + 1 == 2 * n {
                // straight in or out: what is left of it when θ → 0 or π
                out.extend((0..m).map(|j| k * c.signum() * sin(h * j as f64)));
                continue;
            }
            let (mut u, mut v) = (1.0 / self.r, k * c / s);
            for _ in 0..m {
                out.push(s * u);
                if u >= INSIDE {
                    (u, v) = (INSIDE, 0.0);
                    continue;
                }
                let mut a = [0.0; ORDER + 1];
                (a[0], a[1]) = (u, v);
                for q in 0..ORDER - 1 {
                    let square: f64 = (0..=q).map(|j| a[j] * a[q - j]).sum();
                    a[q + 2] = (3.0 * square - a[q]) / ((q + 1) * (q + 2)) as f64;
                }
                (u, v) = (0..=ORDER).rev().fold((0.0, 0.0), |(u, v), q| {
                    (
                        u * h + a[q],
                        if q > 0 { v * h + q as f64 * a[q] } else { v },
                    )
                });
                if !(u < INSIDE) || u < -INSIDE {
                    (u, v) = (INSIDE, 0.0);
                }
            }
        }
        out
    }
}

/// The radius of the ring by the textbook formula for a thin lens and a source far behind it, `√(4M/D)`.
pub fn thin_ring(r: f64) -> f64 {
    sqrt(4.0 / r)
}
