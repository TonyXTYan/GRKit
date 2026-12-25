//! Viewing directions, the same for every engine. The eye's axes are its local orthonormal frame.

use libm::{cos, sin, sqrt, tan};

/// How the picture plane maps to directions.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Lens {
    /// Straight lines stay straight; the horizontal field of view in degrees, below 180.
    Flat(f64),
    /// Azimuthal equidistant: the angle from the middle is proportional to the distance from it, and the short side
    /// of the picture spans this many degrees. Beyond half of it there is nothing (`None`).
    Dome(f64),
}

/// A camera.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Camera {
    pub w: usize,
    pub h: usize,
    /// Rays per pixel along each side.
    pub ss: usize,
    pub lens: Lens,
    /// Unit vector to the middle of the picture.
    pub look: [f64; 3],
    /// Unit vector, across `look`.
    pub up: [f64; 3],
}

/// `a × b`
pub fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
/// `a · b`
pub fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
/// `a/|a|`
pub fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = sqrt(dot(&a, &a));
    a.map(|x| x / n)
}

impl Camera {
    /// The direction of ray `i`: pixels in rows from the top left, the `ss²` rays of a pixel together.
    pub fn ray(&self, i: usize) -> Option<[f64; 3]> {
        let s2 = self.ss * self.ss;
        let (p, s) = (i / s2, i % s2);
        let at = |k: usize, sub: usize| k as f64 + (sub as f64 + 0.5) / self.ss as f64;
        let half = 0.5 * self.w.min(self.h) as f64;
        let x = at(p % self.w, s % self.ss) - 0.5 * self.w as f64;
        let y = 0.5 * self.h as f64 - at(p / self.w, s / self.ss);
        let right = cross(&self.look, &self.up);
        let mix = |a: f64, b: f64, c: f64| {
            core::array::from_fn(|k| a * self.look[k] + b * right[k] + c * self.up[k])
        };
        match self.lens {
            Lens::Flat(fov) => {
                let f = 0.5 * self.w as f64 / tan(0.5 * fov.to_radians());
                Some(unit(mix(f, x, y)))
            }
            Lens::Dome(span) => {
                let r = sqrt(x * x + y * y) / half;
                if r > 1.0 {
                    return None;
                }
                let a = 0.5 * span.to_radians() * r;
                let k = if r > 0.0 { sin(a) / (r * half) } else { 0.0 };
                Some(unit(mix(cos(a), k * x, k * y)))
            }
        }
    }
    /// How many rays.
    pub fn rays(&self) -> usize {
        self.w * self.h * self.ss * self.ss
    }
    /// All of them; `look` stands in for the corners of a dome, which are painted over.
    pub fn directions(&self) -> Vec<[f64; 3]> {
        (0..self.rays())
            .map(|i| self.ray(i).unwrap_or(self.look))
            .collect()
    }
}
