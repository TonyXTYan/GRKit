//! Gas with pressure and viscosity in the plane of two black holes' orbit, on an even grid and averaged over its height. Approximate.
//!
//! [`crate::falling`] has gas that only falls. Here its neighbours push and drag it as well. What is followed is how much gas there is to an area of the coordinates, `D`, and its momentum,
//! `D p`, `p` being that of a body of mass 1 in the same place. With `H(x, p)`, the Hamiltonian of such a body ([`Nested::flow`]),
//!
//! ```text
//!     ∂D/∂t + ∂ᵢ(D vⁱ) = 0,      ∂(D pⱼ)/∂t + ∂ᵢ(D pⱼ vⁱ) + ∂ⱼ(D c²) = −D ∂H/∂xʲ + ∂ᵢ(ν D σᵢⱼ),      v = ∂H/∂p,
//!     σᵢⱼ = ∂ᵢpⱼ + ∂ⱼpᵢ − δᵢⱼ ∂ₖpₖ.
//! ```
//!
//! So without pressure and viscosity it is the gas that only falls, and far from light's speed it is the usual thin disc. Pressure and viscosity are as in such a disc, by Newton: the corrections to them are
//! of the order of the potential, a fifth at the last stable orbit, to forces that are themselves a hundredth of the pull.
//!
//! **The temperature is given** and not computed: `c² = h² Σ m/r`, so that the disc round each hole, and round both, is `h` times as high as wide. Heat from shocks is thought to leave at once. **Viscosity** is `ν = α c H`
//! (Shakura and Sunyaev 1973), with the height `H = c/ω` and `ω² = Σ m/r³`.
//!
//! **Heat.** What friction takes from the motion it leaves as heat: for a unit of mass and of time `½ ν σᵢⱼσᵢⱼ`, [`Fluid::heat`]. For a thin disc round one mass that is the usual `9/4 ν ω²`. Since heat is thought to leave at once,
//! it is also the light that the gas gives out.
//!
//! **Method.** Finite volumes: what leaves a cell enters the next one, so mass is kept to rounding. Round two holes there is nothing beyond the grid: gas may leave over its edge, which is counted in
//! [`Fluid::out`], and none comes in. States at the faces by limited slopes, waves between them by the two outer ones (Harten, Lax and
//! van Leer), the momentum along a face carried by the gas that goes through it, and Heun's rule of second order in time.

use crate::nested::{Nested, LOST};

/// What pulls at the gas.
#[derive(Clone, Copy, Debug)]
pub enum Ground<'a> {
    /// The space round two holes.
    Holes(&'a Nested),
    /// Newton's pull of point masses, each `[m, x, y]`, softened within `soft`. For comparison with what others have computed.
    Newton {
        /// Mass and place.
        points: [[f64; 3]; 2],
        /// `1/r` becomes `1/√(r² + soft²)`.
        soft: f64,
    },
}
impl Ground<'_> {
    /// What pulls at gas with the momentum `p` there, for a unit of its mass, and what share of it goes in a unit of time. `None` inside a hole, or within `wide`,
    /// the width of a cell, of one: a hole takes up one cell at least. Two that are close swallow as one of both masses does: there is no gas where `Σ m/r` is more than `2/LOST`, which for a lonely hole
    /// is within `LOST m/2` of it.
    fn pulls(
        &self,
        rules: &Rules,
        [x, y]: [f64; 2],
        wide: f64,
        p: [f64; 2],
    ) -> Option<([f64; 2], f64)> {
        match self {
            Ground::Holes(space) => {
                let mut deep = 0.0;
                for h in &space.0 {
                    let (r, m) = h.far(x, y);
                    if !(r > wide) {
                        return None;
                    }
                    deep += m / r;
                }
                if !(deep < 2.0 / LOST) {
                    return None;
                }
                let ([_, _, a, b], _) = space.flow(&[x, y, p[0], p[1]]);
                Some(([a, b], 0.0))
            }
            Ground::Newton { points, soft } => {
                let (mut pull, mut gone) = ([0.0; 2], 0.0);
                for [m, a, b] in points {
                    let e = [x - a, y - b];
                    let r2 = e[0] * e[0] + e[1] * e[1];
                    let over = 1.0 / libm::sqrt(r2 + soft * soft);
                    let by = m * over * over * over;
                    pull = [pull[0] - by * e[0], pull[1] - by * e[1]];
                    if r2 < rules.sink * rules.sink {
                        gone = rules.drain;
                    }
                }
                Some((pull, gone))
            }
        }
    }
}
/// Viscosity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Drag {
    /// Shakura and Sunyaev's `α`.
    Alpha(f64),
    /// `ν` itself, the same everywhere.
    Even(f64),
}
/// How warm the gas is and how it rubs.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rules {
    /// `H/r`.
    pub thick: f64,
    /// A speed of sound that there is besides, `c² = sound² + thick² Σ m/r`.
    pub sound: f64,
    /// Viscosity.
    pub drag: Drag,
    /// How fast gas goes within `sink` of a point mass, as a share of what is there in a unit of time. Holes need none: what is inside [`crate::nested::LOST`] is gone.
    pub drain: f64,
    /// See [`drain`](Rules::drain).
    pub sink: f64,
}
/// The least gas that there is in a cell.
pub const LEAST: f64 = 1e-6;

/// How a place turns momentum into speed, and how warm gas is there.
#[derive(Clone, Copy, Debug)]
struct Place {
    lapse: f64,
    shift: [f64; 2],
    up: [f64; 3],
    c2: f64,
    nu: f64,
}
impl Place {
    fn new(ground: &Ground, rules: &Rules, x: f64, y: f64) -> Place {
        let (mut pot, mut w2) = (0.0, 0.0);
        let mut add = |m: f64, r2: f64| {
            let over = 1.0 / libm::sqrt(r2);
            pot += m * over;
            w2 += m * over * over * over;
        };
        let (lapse, shift, up) = match ground {
            Ground::Newton { points, soft } => {
                for [m, a, b] in points {
                    add(*m, (x - a) * (x - a) + (y - b) * (y - b) + soft * soft);
                }
                (1.0, [0.0; 2], [1.0, 0.0, 1.0])
            }
            Ground::Holes(space) => {
                for h in &space.0 {
                    let (r, m) = h.far(x, y);
                    add(m, r * r);
                }
                space.turns(x, y)
            }
        };
        let c2 = rules.sound * rules.sound + rules.thick * rules.thick * pot;
        let nu = match rules.drag {
            Drag::Even(nu) => nu,
            Drag::Alpha(a) => a * c2 / libm::sqrt(w2),
        };
        Place {
            lapse,
            shift,
            up,
            c2,
            nu,
        }
    }
    /// The speed of gas with the momentum `p`, and that of its sound through the coordinates, along x.
    fn speed(&self, p: [f64; 2]) -> (f64, f64) {
        let u = self.up[0] * p[0] + self.up[1] * p[1];
        let w = self.up[1] * p[0] + self.up[2] * p[1];
        let by = self.lapse / libm::sqrt(1.0 + u * p[0] + w * p[1]);
        (
            by * u - self.shift[0],
            libm::sqrt(self.c2 * by * self.up[0]),
        )
    }
    /// The same place with x and y exchanged.
    fn across(self) -> Place {
        Place {
            shift: [self.shift[1], self.shift[0]],
            up: [self.up[2], self.up[1], self.up[0]],
            ..self
        }
    }
}

/// What friction heats a unit of mass by, in a unit of time, where it goes round a lonely hole of mass `m` at the distance `r` in isotropic coordinates: `9/4 ν ω²`, by Newton.
pub fn ring_heat(rules: &Rules, m: f64, r: f64) -> f64 {
    let alone = Ground::Newton {
        points: [[m, 0.0, 0.0], [0.0; 3]],
        soft: 0.0,
    };
    2.25 * Place::new(&alone, rules, r, 0.0).nu * m / (r * r * r)
}

/// The smallest in size of `1.5 a`, `1.5 b` and their mean, or nothing if the two go different ways.
fn limited(a: f64, b: f64) -> f64 {
    if a * b <= 0.0 {
        return 0.0;
    }
    let least = (1.5 * a.abs()).min(1.5 * b.abs()).min(0.5 * (a + b).abs());
    if a > 0.0 {
        least
    } else {
        -least
    }
}
/// What is in a cell, by its amount and its momentum for a unit of mass: `[D, pₓ, p_y]`.
type State = [f64; 3];

/// What goes through the face between `b` and `c` of four cells in a row along x. `side` is how fast both momenta change along the face, and `dx` is how far the middles of `b` and `c` are apart.
fn through(row: [State; 4], place: &Place, side: [f64; 2], dx: f64) -> State {
    let [a, b, c, d] = row;
    let l: State = core::array::from_fn(|i| b[i] + 0.5 * limited(b[i] - a[i], c[i] - b[i]));
    let r: State = core::array::from_fn(|i| c[i] - 0.5 * limited(c[i] - b[i], d[i] - c[i]));
    let (vl, al) = place.speed([l[1], l[2]]);
    let (vr, ar) = place.speed([r[1], r[2]]);
    let (sl, sr) = ((vl - al).min(vr - ar), (vl + al).max(vr + ar));
    let (fl, fr) = (
        [l[0] * vl, l[0] * (l[1] * vl + place.c2)],
        [r[0] * vr, r[0] * (r[1] * vr + place.c2)],
    );
    let [mass, along] = if sl >= 0.0 {
        fl
    } else if sr <= 0.0 {
        fr
    } else {
        let over = 1.0 / (sr - sl);
        let (ul, ur) = ([l[0], l[0] * l[1]], [r[0], r[0] * r[1]]);
        core::array::from_fn(|i| over * (sr * fl[i] - sl * fr[i] + sl * sr * (ur[i] - ul[i])))
    };
    let rub = place.nu * 0.5 * (b[0] + c[0]);
    [
        mass,
        along - rub * ((c[1] - b[1]) / dx - side[1]),
        mass * if mass > 0.0 { l[2] } else { r[2] } - rub * ((c[2] - b[2]) / dx + side[0]),
    ]
}
fn turned([d, p, q]: State) -> State {
    [d, q, p]
}

/// Gas on a grid of `n` by `n` cells. Beyond its edge there is none round two holes, and for [`Ground::Newton`], where others have gas without an end, everything is as at the edge.
#[derive(Clone, Debug)]
pub struct Fluid {
    /// Cells to a side.
    pub n: usize,
    /// Where one cell ends and the next begins, M, the same both ways: `n + 1` places from `−half` to `half`.
    pub faces: Vec<f64>,
    /// `[D, D pₓ, D p_y]`, by rows from below.
    pub cells: Vec<State>,
    /// How much gas has left over the edge.
    pub out: f64,
    next: Vec<State>,
}
impl Fluid {
    /// From `−half` to `half` both ways, filled with what `start` gives for a place: `[D, pₓ, p_y]`. The cells are narrowest in the middle and get wider outside of about `fine`, as `fine·sinh` of even steps.
    /// An infinite `fine` makes all of them alike.
    pub fn new(n: usize, half: f64, fine: f64, start: impl Fn(f64, f64) -> State) -> Fluid {
        let faces: Vec<f64> = (0..=n)
            .map(|i| {
                let u = 2.0 * i as f64 / n as f64 - 1.0;
                if fine.is_finite() {
                    fine * libm::sinh(u * libm::asinh(half / fine))
                } else {
                    u * half
                }
            })
            .collect();
        let mut it = Fluid {
            n,
            faces,
            cells: Vec::with_capacity(n * n),
            out: 0.0,
            next: vec![[0.0; 3]; n * n],
        };
        for k in 0..n * n {
            let [x, y] = it.place(k % n, k / n);
            let [d, p, q] = start(x, y);
            it.cells.push([d, d * p, d * q]);
        }
        it
    }
    /// The middle of a cell.
    pub fn place(&self, i: usize, j: usize) -> [f64; 2] {
        [i, j].map(|i| 0.5 * (self.faces[i] + self.faces[i + 1]))
    }
    /// The area of a cell, M².
    pub fn area(&self, i: usize, j: usize) -> f64 {
        (self.faces[i + 1] - self.faces[i]) * (self.faces[j + 1] - self.faces[j])
    }
    /// The width of the narrowest cell, M. A step may be at most about 0.4 of the time in which the fastest gas or sound crosses it.
    pub fn least(&self) -> f64 {
        let m = self.n / 2;
        self.faces[m + 1] - self.faces[m]
    }
    /// What friction heats the gas by in each cell, for a unit of its mass and of time: `½ ν σᵢⱼσᵢⱼ`, which is `ν (σ₁₁² + σ₁₂²)`. Row by row, as [`cells`](Fluid::cells). Nothing where there is no gas, and
    /// a cell without any is left out of its neighbours' slopes.
    pub fn heat(&self, rules: &Rules, ground: &Ground) -> Vec<f64> {
        let n = self.n as isize;
        let gas = |i: isize, j: isize| -> Option<[f64; 2]> {
            let [d, p, q] = self.cells[(j.clamp(0, n - 1) * n + i.clamp(0, n - 1)) as usize];
            (d > 2.0 * LEAST).then(|| [p / d, q / d])
        };
        (0..n * n)
            .map(|k| {
                let (i, j) = (k % n, k / n);
                let Some(own) = gas(i, j) else { return 0.0 };
                let place = |i: isize, j: isize| {
                    self.place(i.clamp(0, n - 1) as usize, j.clamp(0, n - 1) as usize)
                };
                let here = place(i, j);
                // how both momenta change along one of the axes
                let slope = |[di, dj]: [isize; 2], axis: usize| -> [f64; 2] {
                    let end = |s: isize| match gas(i + s * di, j + s * dj) {
                        Some(p) => (p, place(i + s * di, j + s * dj)[axis]),
                        None => (own, here[axis]),
                    };
                    let ((a, x), (b, y)) = (end(-1), end(1));
                    let wide = y - x;
                    [0, 1].map(|c| {
                        if wide > 0.0 {
                            (b[c] - a[c]) / wide
                        } else {
                            0.0
                        }
                    })
                };
                let (x, y) = (slope([1, 0], 0), slope([0, 1], 1));
                let (pull, shear) = (x[0] - y[1], x[1] + y[0]);
                Place::new(ground, rules, here[0], here[1]).nu * (pull * pull + shear * shear)
            })
            .collect()
    }
    /// One step of `dt`, with the ground as it is at its beginning and at its end.
    pub fn step(&mut self, rules: &Rules, ground: [&Ground; 2], dt: f64) {
        self.stage(rules, ground[0], dt, 0.0);
        core::mem::swap(&mut self.cells, &mut self.next);
        self.stage(rules, ground[1], dt, 0.5);
        core::mem::swap(&mut self.cells, &mut self.next);
    }
    /// `next = keep·next + (1 − keep)·(cells + dt·their change)`
    fn stage(&mut self, rules: &Rules, ground: &Ground, dt: f64, keep: f64) {
        let n = self.n;
        let (cells, faces) = (&self.cells, &self.faces);
        // the middle of a cell, which goes on beyond the edge as evenly as at it
        let middle = |i: isize| {
            let c = i.clamp(0, n as isize - 1);
            let c = c as usize;
            0.5 * (faces[c] + faces[c + 1]) + (i - c as isize) as f64 * (faces[c + 1] - faces[c])
        };
        let middles: Vec<f64> = (-2..n as isize + 2).map(middle).collect();
        let mid = |i: isize| middles[(i + 2) as usize];
        #[cfg(not(target_arch = "wasm32"))]
        let parts = std::thread::available_parallelism()
            .map_or(1, |p| p.get())
            .min(n / 32)
            .max(1);
        #[cfg(target_arch = "wasm32")]
        let parts = 1;
        let rows = n.div_ceil(parts);
        let empty = matches!(ground, Ground::Holes(_));
        // gives what leaves over the edge in a unit of time
        let work = |first: usize, out: &mut [State]| -> f64 {
            let at = |i: isize, j: isize| -> State {
                let c = |i: isize| i.clamp(0, n as isize - 1) as usize;
                let [d, p, q] = cells[c(j) * n + c(i)];
                let beyond = empty && (c(i) as isize != i || c(j) as isize != j);
                [if beyond { LEAST } else { d }, p / d, q / d]
            };
            let mut lost = 0.0;
            // through the upper face of each cell of a row
            let above = |j: isize| -> Vec<State> {
                let y = faces[(j + 1) as usize];
                (0..n as isize)
                    .map(|i| {
                        let row = core::array::from_fn(|k| turned(at(i, j - 1 + k as isize)));
                        let over = 0.5 / (mid(i + 1) - mid(i - 1));
                        let (e, w) = (
                            [at(i + 1, j), at(i + 1, j + 1)],
                            [at(i - 1, j), at(i - 1, j + 1)],
                        );
                        let side = |c: usize| over * (e[0][c] + e[1][c] - w[0][c] - w[1][c]);
                        let place = Place::new(ground, rules, mid(i), y).across();
                        turned(through(
                            row,
                            &place,
                            [side(2), side(1)],
                            mid(j + 1) - mid(j),
                        ))
                    })
                    .collect()
            };
            let mut below = above(first as isize - 1);
            for (r, row) in out.chunks_mut(n).enumerate() {
                let j = (first + r) as isize;
                let y = mid(j);
                let high = faces[j as usize + 1] - faces[j as usize];
                let over = above(j);
                let right = |i: isize| {
                    let line = core::array::from_fn(|k| at(i - 1 + k as isize, j));
                    let by = 0.5 / (mid(j + 1) - mid(j - 1));
                    let (u, d) = (
                        [at(i, j + 1), at(i + 1, j + 1)],
                        [at(i, j - 1), at(i + 1, j - 1)],
                    );
                    let side = |c: usize| by * (u[0][c] + u[1][c] - d[0][c] - d[1][c]);
                    let place = Place::new(ground, rules, faces[(i + 1) as usize], y);
                    through(line, &place, [side(1), side(2)], mid(i + 1) - mid(i))
                };
                let mut left = right(-1);
                lost -= left[0] * high;
                for (i, out) in row.iter_mut().enumerate() {
                    let next = right(i as isize);
                    if i + 1 == n {
                        lost += next[0] * high;
                    }
                    if j == 0 {
                        lost -= below[i][0] * (faces[i + 1] - faces[i]);
                    }
                    if j + 1 == n as isize {
                        lost += over[i][0] * (faces[i + 1] - faces[i]);
                    }
                    let u = cells[j as usize * n + i];
                    let x = mid(i as isize);
                    let p = [u[1] / u[0], u[2] / u[0]];
                    let wide = faces[i + 1] - faces[i];
                    let Some((pull, gone)) = ground.pulls(rules, [x, y], wide.max(high), p) else {
                        *out = [LEAST, 0.0, 0.0];
                        left = next;
                        continue;
                    };
                    let force = [0.0, u[0] * pull[0], u[0] * pull[1]];
                    let new: State = core::array::from_fn(|c| {
                        let change = (left[c] - next[c]) / wide
                            + (below[i][c] - over[i][c]) / high
                            + force[c]
                            - gone * u[c];
                        keep * out[c] + (1.0 - keep) * (u[c] + dt * change)
                    });
                    *out = if new[0] < LEAST {
                        [LEAST, LEAST * p[0], LEAST * p[1]]
                    } else {
                        new
                    };
                    left = next;
                }
                below = over;
            }
            lost
        };
        #[cfg(not(target_arch = "wasm32"))]
        let lost: f64 = std::thread::scope(|s| {
            let parts: Vec<_> = self
                .next
                .chunks_mut(rows * n)
                .enumerate()
                .map(|(k, out)| s.spawn(move || work(k * rows, out)))
                .collect();
            parts
                .into_iter()
                .map(|p| p.join().unwrap_or(f64::NAN))
                .sum()
        });
        #[cfg(target_arch = "wasm32")]
        let lost = work(0, &mut self.next[..rows * n]);
        self.out += 0.5 * dt * lost; // half from either stage, as for the cells
    }
}
