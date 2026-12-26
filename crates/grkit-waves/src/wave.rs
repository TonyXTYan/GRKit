//! A plane gravitational wave, and free masses in it.
//!
//! In transverse traceless (TT) coordinates the metric is
//!
//! ```text
//!     ds² = −c²dt² + (δᵢⱼ + hᵢⱼ) dxⁱdxʲ,    hᵢⱼ(t, x) = h₊(t′)(XᵢXⱼ − YᵢYⱼ) + h×(t′)(XᵢYⱼ + YᵢXⱼ),    t′ = t + n·x/c,
//! ```
//!
//! with `n` pointing *to* the source, `X`, `Y` across it, and the middle of the Earth at `x = 0`: a place nearer to the source has everything earlier.
//!
//! **What moves.** Free masses that were at rest before the wave keep their coordinates `x`, and `t` is the time on the clock of each. What changes
//! is how far they are apart, and that is what this module gives, in two forms that do not depend on the coordinates:
//!
//! - close neighbours, much nearer than a wavelength: a mass at `v` from another moves by `½ hᵢⱼ vʲ` against it ([`Wave::moves`]). A ring of masses becomes an ellipse;
//! - the proper distance from the middle of the Earth, along the straight line and at one moment `t`, to a mass at `x` ([`Wave::from_middle`]):
//!
//! ```text
//!     δL = ½ |x| uⁱuʲ ∫₀¹ hᵢⱼ(t + s n·x/c) ds,    u = x/|x|.
//! ```
//!
//! For a wave much longer than the Earth the integral is `hᵢⱼ(t)` and the whole ball becomes an ellipsoid ([`Wave::from_middle_long`]): that is the picture
//! that is usually drawn. For a shorter wave stretches and squeezes along the line cancel, and only near the great circle `n·x = 0`, where the whole line lies in one
//! wavefront, does the full `½|x|h` remain.

use crate::{cross, dot, unit, C, V3};
use std::f64::consts::PI;

/// `h₊` and `h×` over time, evenly sampled, and nothing before and after. Between the samples it is the cubic with central
/// differences as slopes, and its integral is that cubic's, exactly.
#[derive(Clone, Debug, PartialEq)]
pub struct Train {
    pub from: f64,
    pub step: f64,
    h: Vec<[f64; 2]>,
    slope: Vec<[f64; 2]>,
    sum: Vec<[f64; 2]>,
}

impl Train {
    /// `None` for fewer than two samples or a step that is not positive.
    pub fn new(from: f64, step: f64, h: Vec<[f64; 2]>) -> Option<Train> {
        let n = h.len();
        if n < 2 || !(step > 0.0) || !from.is_finite() {
            return None;
        }
        let slope: Vec<[f64; 2]> = (0..n)
            .map(|k| {
                let (a, b) = (k.saturating_sub(1), (k + 1).min(n - 1));
                core::array::from_fn(|i| (h[b][i] - h[a][i]) / (b - a) as f64)
            })
            .collect();
        let mut sum = vec![[0.0; 2]; n];
        for k in 1..n {
            sum[k] = core::array::from_fn(|i| {
                sum[k - 1][i]
                    + step
                        * (0.5 * (h[k - 1][i] + h[k][i]) + (slope[k - 1][i] - slope[k][i]) / 12.0)
            });
        }
        Some(Train {
            from,
            step,
            h,
            slope,
            sum,
        })
    }
    pub fn to(&self) -> f64 {
        self.from + self.step * (self.h.len() - 1) as f64
    }
    pub fn samples(&self) -> &[[f64; 2]] {
        &self.h
    }
    fn cell(&self, t: f64) -> Option<(usize, f64)> {
        let u = (t - self.from) / self.step;
        let last = self.h.len() - 1;
        if !(u >= 0.0 && u <= last as f64) {
            return None;
        }
        let k = (u as usize).min(last - 1);
        Some((k, u - k as f64))
    }
    /// `[h₊, h×]` at the time `t`.
    pub fn at(&self, t: f64) -> [f64; 2] {
        let Some((k, v)) = self.cell(t) else {
            return [0.0; 2];
        };
        core::array::from_fn(|i| {
            let (a, d) = (self.h[k][i], self.h[k + 1][i] - self.h[k][i]);
            let (p, q) = (self.slope[k][i], self.slope[k + 1][i]);
            a + v * (p + v * (3.0 * d - 2.0 * p - q + v * (p + q - 2.0 * d)))
        })
    }
    /// The integral of [`Train::at`] from the beginning to `t`.
    pub fn total(&self, t: f64) -> [f64; 2] {
        if t <= self.from {
            return [0.0; 2];
        }
        let Some((k, v)) = self.cell(t) else {
            return self.sum[self.h.len() - 1];
        };
        core::array::from_fn(|i| {
            let (a, d) = (self.h[k][i], self.h[k + 1][i] - self.h[k][i]);
            let (p, q) = (self.slope[k][i], self.slope[k + 1][i]);
            let (c2, c3) = (3.0 * d - 2.0 * p - q, p + q - 2.0 * d);
            self.sum[k][i] + self.step * v * (a + v * (p / 2.0 + v * (c2 / 3.0 + v * c3 / 4.0)))
        })
    }
    /// The mean of `[h₊, h×]` between two times, in either order. Over less than a step it is Gauss's rule of three points, exact for a
    /// cubic, on either side of the sample or the end that may lie between them, because there the difference of two integrals would lose digits.
    pub fn mean(&self, t0: f64, t1: f64) -> [f64; 2] {
        let d = t1 - t0;
        if libm::fabs(d) < self.step {
            let gauss = |t0: f64, t1: f64| -> [f64; 2] {
                let (mid, off) = (0.5 * (t0 + t1), 0.5 * (t1 - t0) * libm::sqrt(0.6));
                let (a, b, c) = (self.at(mid - off), self.at(mid), self.at(mid + off));
                core::array::from_fn(|i| (5.0 * a[i] + 8.0 * b[i] + 5.0 * c[i]) / 18.0)
            };
            let (low, high) = (t0.min(t1), t0.max(t1));
            let knot = self.from + self.step * libm::floor((high - self.from) / self.step);
            if !(low < knot && knot < high) {
                return gauss(t0, t1);
            }
            let share = (knot - low) / (high - low);
            let (a, b) = (gauss(low, knot), gauss(knot, high));
            return core::array::from_fn(|i| share * a[i] + (1.0 - share) * b[i]);
        }
        let (a, b) = (self.total(t0), self.total(t1));
        core::array::from_fn(|i| (b[i] - a[i]) / d)
    }
}

/// The frame of a wave: `n` to the source, and the two axes across, along which `h₊` stretches and squeezes. `X × Y` points away from the source, the way the wave goes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    pub n: V3,
    pub x: V3,
    pub y: V3,
}
impl Frame {
    /// For a source in the direction `n` and the polarisation angle `psi` in radians: at 0, `Y` points north and `X` west. That is the convention of the LIGO
    /// Scientific Collaboration's software (Anderson, Brady, Creighton and Flanagan, PRD 63, 042003 (2001), appendix B). Straight over a pole "north" is the meridian opposite to Greenwich's.
    pub fn new(n: V3, psi: f64) -> Frame {
        let n = unit(&n);
        let flat = libm::hypot(n[0], n[1]);
        let east = if flat > 1e-12 {
            [-n[1] / flat, n[0] / flat, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let north = cross(&n, &east);
        let (s, c) = libm::sincos(psi);
        Frame {
            n,
            x: core::array::from_fn(|i| -c * east[i] + s * north[i]),
            y: core::array::from_fn(|i| s * east[i] + c * north[i]),
        }
    }
    /// `[u₊, u×]` with `uⁱvʲhᵢⱼ = u₊h₊ + u×h×`.
    pub fn pair(&self, u: &V3, v: &V3) -> [f64; 2] {
        let (a, b, c, d) = (
            dot(u, &self.x),
            dot(u, &self.y),
            dot(v, &self.x),
            dot(v, &self.y),
        );
        [a * c - b * d, a * d + b * c]
    }
}

/// A plane wave: where it comes from, and what it brings to the middle of the Earth.
#[derive(Clone, Debug, PartialEq)]
pub struct Wave {
    pub frame: Frame,
    pub train: Train,
}
fn times(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
impl Wave {
    /// How much earlier than at the middle of the Earth everything happens at `x`: `n·x/c`, seconds.
    pub fn early(&self, x: &V3) -> f64 {
        dot(&self.frame.n, x) / C
    }
    /// `[h₊, h×]` at the place `x` and the time `t`.
    pub fn at(&self, t: f64, x: &V3) -> [f64; 2] {
        self.train.at(t + self.early(x))
    }
    /// How a free mass at `v` from another at `x` moves against it, `½ hᵢⱼvʲ`, for `v` much shorter than a wavelength.
    pub fn moves(&self, t: f64, x: &V3, v: &V3) -> V3 {
        let [p, c] = self.at(t, x);
        let (a, b) = (dot(v, &self.frame.x), dot(v, &self.frame.y));
        crate::mix(
            0.5 * (p * a + c * b),
            &self.frame.x,
            0.5 * (c * a - p * b),
            &self.frame.y,
        )
    }
    /// By how much the proper distance from the middle of the Earth to a free mass at `x` has changed, metres.
    pub fn from_middle(&self, t: f64, x: &V3) -> f64 {
        self.between(t, &[0.0; 3], x)
    }
    /// The same between any two free masses, at one moment `t` of their clocks.
    pub fn between(&self, t: f64, a: &V3, b: &V3) -> f64 {
        let v = crate::sub(b, a);
        let l = crate::length(&v);
        if l == 0.0 {
            return 0.0;
        }
        let m = self.train.mean(t + self.early(a), t + self.early(b));
        0.5 / l * times(self.frame.pair(&v, &v), m)
    }
    /// [`Wave::from_middle`] as it would be if the wave were much longer than the Earth: the picture that is usually drawn.
    pub fn from_middle_long(&self, t: f64, x: &V3) -> f64 {
        let l = crate::length(x);
        if l == 0.0 {
            return 0.0;
        }
        0.5 / l * times(self.frame.pair(x, x), self.train.at(t))
    }
}

/// What is left of the usual picture for a steady wave of frequency `f`: the greatest `δL` over a cycle for a mass at the distance `r` from the middle, divided by the one of [`Wave::from_middle_long`], where
/// `cos` is the cosine of the angle between the mass and the source: `|sinc(π f r cos/c)|`.
pub fn share(f: f64, r: f64, cos: f64) -> f64 {
    let x = PI * f * r * cos / C;
    if x == 0.0 {
        1.0
    } else {
        libm::fabs(libm::sin(x) / x)
    }
}
