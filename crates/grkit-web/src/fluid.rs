//! The same gas as in [`crate::falling`] with pressure and viscosity, on the grid of `grkit-methods`, and seen from above.

use crate::falling::{Run, Sight, REACH, RINGS, TONE};
use grkit_methods::falling::isotropic;
use grkit_methods::fluid::{ring_heat, Drag, Fluid, Ground, Rules};

/// The grid reaches so many times the separation at the start to either side: three quarters farther than the ring, which friction spreads.
pub const HALF: f64 = 7.0;
/// And its cells begin to get wider outside of so many.
pub const FINE: f64 = 0.7;

/// The fluid, and how far it has come.
pub struct Flow {
    pub fluid: Fluid,
    rules: Rules,
    /// M since the beginning.
    pub t: f64,
    /// How much gas there was.
    pub first: f64,
}
/// What there is to see of it.
pub struct Look {
    /// How bright each point of a map is, in the upper 12 bits as in [`crate::falling::Now::packed`].
    pub map: Vec<u32>,
    /// The gas beside either hole, and all else that there still is, over what there was at first.
    pub near: [f64; 3],
    /// What has left over the edge of the grid, over what there was at first.
    pub out: f64,
    /// How much there is in each ring round the middle.
    pub rings: [f64; RINGS],
}
impl Flow {
    /// `n` cells to a side, `thick` times as high as the radius, with Shakura and Sunyaev's `alpha`.
    pub fn new(run: &Run, n: usize, thick: f64, alpha: f64) -> Flow {
        let d = run.apart(0.0);
        let fluid = Fluid::new(n, HALF * d, FINE * d, |x, y| run.start.gas(x, y, thick));
        let rules = Rules {
            thick,
            sound: 0.0,
            drag: Drag::Alpha(alpha),
            drain: 0.0,
            sink: 0.0,
        };
        let first = all(&fluid);
        Flow {
            fluid,
            rules,
            t: 0.0,
            first,
        }
    }
    /// What friction heats gas by at the last stable orbit of the heavier hole, for a unit of mass and of time: what the light of all gas is measured by.
    pub fn hottest(&self, run: &Run) -> f64 {
        let m = run.space(0.0).0[0].m;
        ring_heat(&self.rules, m, isotropic(m, 6.0 * m))
    }
    /// The same for each cell as it is now.
    pub fn heat(&self, run: &Run) -> Vec<f64> {
        self.fluid
            .heat(&self.rules, &Ground::Holes(&run.space(self.t)))
    }
    /// Where each cell begins and its middle, from two cells before the edge to two after.
    pub fn places(&self) -> impl Iterator<Item = f64> + '_ {
        let (f, n) = (&self.fluid.faces, self.fluid.n as isize);
        (-2..n + 3).flat_map(move |i| {
            let face = |i: isize| {
                let c = i.clamp(0, n);
                let edge = if c == 0 {
                    f[1] - f[0]
                } else {
                    f[n as usize] - f[n as usize - 1]
                };
                f[c as usize] + (i - c) as f64 * edge
            };
            [face(i), 0.5 * (face(i) + face(i + 1))]
        })
    }
    /// `steps` steps of `dt`. Gives the time then.
    pub fn go(&mut self, run: &Run, dt: f64, steps: usize) -> f64 {
        let mut now = run.space(self.t);
        for _ in 0..steps {
            let then = run.space(self.t + dt);
            self.fluid.step(
                &self.rules,
                [&Ground::Holes(&now), &Ground::Holes(&then)],
                dt,
            );
            self.t += dt;
            now = then;
        }
        self.t
    }
    /// From above.
    pub fn look(&self, run: &Run, sight: &Sight) -> Look {
        let (f, n) = (&self.fluid, self.fluid.n);
        let space = run.space(self.t);
        let holes = [0, 1].map(|k: usize| space.drawn(space.0[k].at));
        let beside = run.beside().map(|b| b * run.apart(self.t));
        let (mut near, mut rings) = ([0.0; 3], [0.0; RINGS]);
        let by = RINGS as f64 / libm::log(REACH[1] / REACH[0]);
        for k in 0..n * n {
            let p = space.drawn(f.place(k % n, k / n));
            let gas = f.cells[k][0] * f.area(k % n, k / n);
            let k =
                (0..2).find(|&k| libm::hypot(p[0] - holes[k][0], p[1] - holes[k][1]) < beside[k]);
            near[k.unwrap_or(2)] += gas / self.first;
            let ring = by * libm::log(libm::hypot(p[0], p[1]) / REACH[0]);
            if ring >= 0.0 && ring < RINGS as f64 {
                rings[ring as usize] += gas;
            }
        }
        let wide = libm::pow(REACH[1] / REACH[0], 1.0 / RINGS as f64);
        let mut r = REACH[0];
        for v in &mut rings {
            *v /= core::f64::consts::PI * r * r * (wide * wide - 1.0);
            r *= wide;
        }
        let [w, h] = sight.size;
        let (middle, turn) = sight.frame(&space);
        let step = 2.0 * sight.half / h as f64;
        let gain = 1.0 / libm::log(1.0 + TONE[1] / TONE[0]);
        // the cell in whose middle a place is or has passed, and how far it is on to the next one
        let cell = |x: f64| {
            let i = f.faces.partition_point(|&g| g <= x);
            if i == 0 || i > n {
                return None;
            }
            let m = |i: usize| f.place(i, 0)[0];
            let i = i - 1;
            let i = if x < m(i) {
                i.saturating_sub(1)
            } else {
                i.min(n - 2)
            };
            Some((i, ((x - m(i)) / (m(i + 1) - m(i))).clamp(0.0, 1.0)))
        };
        let map = (0..w * h)
            .map(|k| {
                let u = step * ((k % w) as f64 + 0.5 - 0.5 * w as f64);
                let v = step * (0.5 * h as f64 - 0.5 - (k / w) as f64);
                let (x, larger) = space.undrawn([
                    middle[0] + u * turn[0] - v * turn[1],
                    middle[1] + u * turn[1] + v * turn[0],
                ]);
                let (Some((i, a)), Some((j, b))) = (cell(x[0]), cell(x[1])) else {
                    return 0;
                };
                let g = |i: usize, j: usize| f.cells[j * n + i][0];
                let gas = (1.0 - b) * ((1.0 - a) * g(i, j) + a * g(i + 1, j))
                    + b * ((1.0 - a) * g(i, j + 1) + a * g(i + 1, j + 1));
                let bright = (gain * libm::log(1.0 + gas / larger / TONE[0])).clamp(0.0, 1.0);
                (libm::floor(4095.0 * bright + 0.5) as u32) << 20
            })
            .collect();
        Look {
            map,
            near,
            out: f.out / self.first,
            rings,
        }
    }
}
fn all(f: &Fluid) -> f64 {
    (0..f.n * f.n)
        .map(|k| f.cells[k][0] * f.area(k % f.n, k / f.n))
        .sum()
}
