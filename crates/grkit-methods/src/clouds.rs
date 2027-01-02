//! Gas in three dimensions that is held together by its own gravity: clouds that keep still, collide and fly apart. Newton's gravity. Approximate.
//!
//! ```text
//!     ∂ρ/∂t + ∇·(ρv) = 0,      ∂(ρv)/∂t + ∇·(ρvv) + ∇P = −ρ∇φ,      ∂E/∂t + ∇·((E + P)v) = −ρv·∇φ,      ∇²φ = 4πρ,
//!     E = ½ρv² + P/(Γ − 1),      G = c = 1.
//! ```
//!
//! Shocks heat the gas and nothing cools it. Gravity is Newton's: for a cloud of mass `m` and radius `R` it is off by about `2m/R`.
//!
//! **Method.** Finite volumes on an even cube of cells: what leaves a cell enters the next one, so mass is kept to rounding. States at the faces by limited slopes, waves between them by Harten, Lax and van Leer's
//! rule with the contact restored (Toro, Spruce and Speares 1994), and Heun's rule of second order in time.
//!
//! - **A cloud in balance stays so.** The pressure is taken to a face along the slope that gravity gives it, and only what is left over is limited (Käppeli and Mishra 2016). Where
//!   `Pᵢ₊₁ − Pᵢ = −½(ρᵢ + ρᵢ₊₁)(φᵢ₊₁ − φᵢ)` nothing moves, to rounding.
//! - **The gas can't pull itself along.** The pull on a cell is `−ρᵢ(φᵢ₊₁ − φᵢ₋₁)/2h`, with `φ` from Poisson's equation on the same cells, and its sum over all gas is nothing but for what comes in over the edge.
//! - **Energy.** What gravity does for a cell goes by the gas that really went through its faces, `−½Σ F (φᵢ₊₁ − φᵢ)/h`, so that kinetic, inner and gravity's energy add up to the same as time goes on, to the error of the steps in time.
//! - **Gravity** by multigrid, from the last step's answer on: [`ROUNDS`] rounds of it for each stage of a step. At the edge of the grid the potential is that of [`BLOCKS`]³ blocks of gas, each as if all of it were at its centre of mass.
//!
//! `labs/parts/clouds-gpu.js` is the same in single precision on a graphics card.

/// Blocks to a side, whose masses give the potential at the edge of the grid.
pub const BLOCKS: usize = 8;
/// The share of the longest stable step that is taken.
pub const PACE: f64 = 0.8;
/// And a step is never longer than [`PACE`] over so many times `√(4πρ)`, the rate at which gas that dense falls together. Only cold gas at rest comes near that.
pub const HASTE: f64 = 4.0;
/// Rounds of multigrid for each stage of a step. One would do for the gas, but with two the energy is kept ten times better.
pub const ROUNDS: usize = 2;
/// Rounds of smoothing before going to a coarser grid, and after coming back from it.
pub const SMOOTH: [usize; 2] = [1, 1];
/// The coarsest grid has at most so many cells to a side, and is solved by so many rounds that go too far each time (successive over-relaxation), by the factor that suits its size.
pub const LAST: [usize; 2] = [10, 10];
/// A pressure at a face is at least this share of that in the middle of its cell.
const THIN: f64 = 0.05;

/// Numbers of a cell: `ρ`, `ρv`, `E`, and how much of `ρ` is the first cloud's.
pub type Cell = [f64; 6];
/// The same as `ρ`, `v`, `P`, and the first cloud's share.
pub type Prim = [f64; 6];

/// What is beyond the edge of the grid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Edge {
    /// Nothing: gas may leave, which is counted in [`Gas::out`], and none comes in.
    Empty,
    /// The same as at the edge, for tests without an end.
    Same,
}

/// Gas on `n`³ cells, from `−half` to `half` each way.
#[derive(Clone, Debug)]
pub struct Gas {
    /// Cells to a side: a multiple of [`BLOCKS`].
    pub n: usize,
    /// Half of the cube's side.
    pub half: f64,
    /// `Γ`.
    pub gamma: f64,
    /// The cells, x running fastest and z slowest.
    pub cells: Vec<Cell>,
    /// The potential in the middle of each cell.
    pub phi: Vec<f64>,
    /// The least density that there is, and the pressure that goes with it.
    pub least: [f64; 2],
    /// Time since the beginning.
    pub t: f64,
    /// How much gas has left over the edge.
    pub out: f64,
    /// What is beyond the edge.
    pub edge: Edge,
    /// Whether it has any gravity.
    pub pulls: bool,
    next: Vec<Cell>,
    poisson: Poisson,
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
/// The state at the face that cell `b` has towards `c`, out of three in a row. `up` is how much higher the potential is at `a` and at `c` than at `b`.
fn face([a, b, c]: [&Prim; 3], up: [f64; 2]) -> Prim {
    let mut out: Prim = core::array::from_fn(|i| b[i] + 0.5 * limited(b[i] - a[i], c[i] - b[i]));
    // what the pressure is more than balance has it beside this cell
    let before = a[4] - b[4] + 0.5 * (a[0] + b[0]) * up[0];
    let after = c[4] - b[4] + 0.5 * (b[0] + c[0]) * up[1];
    out[4] = (b[4] - 0.5 * b[0] * up[1] + 0.5 * limited(-before, after)).max(THIN * b[4]);
    out
}
/// What goes through a face across the axis `k` in a unit of time, from the states on either side of it: of each number of a cell.
pub fn waves(l: &Prim, r: &Prim, k: usize, gamma: f64) -> Cell {
    let (vl, vr) = (l[1 + k], r[1 + k]);
    let (cl, cr) = ((gamma * l[4] / l[0]).sqrt(), (gamma * r[4] / r[0]).sqrt());
    let (sl, sr) = ((vl - cl).min(vr - cr), (vl + cl).max(vr + cr));
    let (ml, mr) = (l[0] * (sl - vl), r[0] * (sr - vr)); // the gas that each outer wave meets
    let star = (r[4] - l[4] + ml * vl - mr * vr) / (ml - mr);
    // from the side that the contact comes from
    let (w, s, m, v) = if star >= 0.0 {
        (l, sl, ml, vl)
    } else {
        (r, sr, mr, vr)
    };
    let e = w[4] / (gamma - 1.0) + 0.5 * w[0] * (w[1] * w[1] + w[2] * w[2] + w[3] * w[3]);
    let outside = if star >= 0.0 { sl >= 0.0 } else { sr <= 0.0 };
    let (rho, normal, p, all) = if outside {
        (w[0], v, w[4], e)
    } else {
        let rho = m / (s - star);
        let p = w[4] + m * (star - v);
        (
            rho,
            star,
            p,
            ((s - v) * e - w[4] * v + p * star) / (s - star),
        )
    };
    let mass = rho * normal;
    let mut out = [
        mass,
        mass * w[1],
        mass * w[2],
        mass * w[3],
        (all + p) * normal,
        mass * w[5],
    ];
    out[1 + k] = mass * normal + p;
    out
}

/// Does `work` for each of a few parts of `out`, which are `size` long or the last one shorter, on all cores. It is told which part it has.
fn share<T: Send, R: Send>(
    out: &mut [T],
    size: usize,
    work: impl Fn(usize, &mut [T]) -> R + Sync,
) -> Vec<R> {
    #[cfg(not(target_arch = "wasm32"))]
    if out.len() > 30_000 {
        let work = &work;
        return std::thread::scope(|s| {
            let parts: Vec<_> = out
                .chunks_mut(size)
                .enumerate()
                .map(|(k, part)| s.spawn(move || work(k, part)))
                .collect();
            parts
                .into_iter()
                .map(|p| p.join().unwrap_or_else(|e| std::panic::resume_unwind(e)))
                .collect()
        });
    }
    out.chunks_mut(size)
        .enumerate()
        .map(|(k, part)| work(k, part))
        .collect()
}
/// Layers of a cube of `n` that one core takes.
fn layers(n: usize) -> usize {
    #[cfg(not(target_arch = "wasm32"))]
    let cores = std::thread::available_parallelism().map_or(1, |p| p.get());
    #[cfg(target_arch = "wasm32")]
    let cores = 1;
    n.div_ceil(cores)
}

impl Gas {
    /// Filled with what `start` gives for the middle of each cell. `least` is the density of what counts as empty, and its pressure.
    pub fn new(
        n: usize,
        half: f64,
        gamma: f64,
        least: [f64; 2],
        start: impl Fn([f64; 3]) -> Prim,
    ) -> Gas {
        let h = 2.0 * half / n as f64;
        let at = |i: usize| -half + (i as f64 + 0.5) * h;
        let cells: Vec<Cell> = (0..n * n * n)
            .map(|k| {
                let w = start([at(k % n), at(k / n % n), at(k / n / n)]);
                whole(
                    &[
                        w[0].max(least[0]),
                        w[1],
                        w[2],
                        w[3],
                        w[4].max(least[1]),
                        w[5],
                    ],
                    gamma,
                )
            })
            .collect();
        Gas {
            n,
            half,
            gamma,
            next: cells.clone(),
            phi: vec![0.0; cells.len()],
            cells,
            least,
            t: 0.0,
            out: 0.0,
            edge: Edge::Empty,
            pulls: true,
            poisson: Poisson::new(n),
        }
    }
    /// The width of a cell.
    pub fn wide(&self) -> f64 {
        2.0 * self.half / self.n as f64
    }
    /// The middle of a cell.
    pub fn place(&self, k: usize) -> [f64; 3] {
        let h = self.wide();
        [k % self.n, k / self.n % self.n, k / self.n / self.n]
            .map(|i| -self.half + (i as f64 + 0.5) * h)
    }
    /// `ρ`, `v`, `P` and the first cloud's share in a cell.
    pub fn prim(&self, k: usize) -> Prim {
        prim(&self.cells[k], self.gamma, self.least)
    }
    /// Poisson's equation, by `rounds` of multigrid from the potential that there is.
    pub fn settle(&mut self, rounds: usize) {
        if !self.pulls {
            return;
        }
        let h = self.wide();
        self.poisson.fill(&self.cells);
        self.poisson.rim(&self.cells, h, self.half);
        for _ in 0..rounds {
            self.poisson.round(&mut self.phi, h);
        }
    }
    /// How far the potential is from Poisson's equation: the largest `∇²φ − 4πρ` over the largest `4πρ`.
    pub fn unsettled(&self) -> f64 {
        self.poisson.left(&self.phi, self.wide())
    }
    /// The longest step that is taken: [`PACE`] of the time in which the fastest wave crosses a cell, the three axes added up, or what [`HASTE`] leaves.
    pub fn pace(&self) -> f64 {
        let h = self.wide();
        let most = self
            .cells
            .iter()
            .map(|u| {
                let w = prim(u, self.gamma, self.least);
                let sound = (self.gamma * w[4] / w[0]).sqrt();
                let falls = h * HASTE * (4.0 * core::f64::consts::PI * w[0]).sqrt();
                let waves = w[1].abs() + w[2].abs() + w[3].abs() + 3.0 * sound;
                waves.max(if self.pulls { falls } else { 0.0 })
            })
            .fold(0.0, f64::max);
        PACE * h / most
    }
    /// One step of `dt`. Before the first one the potential has to be [settled](Gas::settle).
    pub fn step(&mut self, dt: f64) {
        for keep in [0.0, 0.5] {
            let lost = self.stage(dt, keep);
            self.out += 0.5 * dt * lost; // half from either stage, as for the cells
            core::mem::swap(&mut self.cells, &mut self.next);
            if self.pulls {
                let h = self.wide();
                self.poisson.fill(&self.cells);
                if keep > 0.0 {
                    self.poisson.rim(&self.cells, h, self.half); // it hardly changes in a step
                }
                for _ in 0..ROUNDS {
                    self.poisson.round(&mut self.phi, h);
                }
            }
        }
        self.t += dt;
    }
    /// Goes on to the time `t`, by steps as long as [`pace`](Gas::pace) lets them be. Gives how many they were.
    pub fn go(&mut self, t: f64) -> usize {
        let mut steps = 0;
        while self.t < t {
            let dt = self.pace();
            if !(dt > 0.0) {
                break;
            }
            self.step(dt.min(t - self.t));
            steps += 1;
            if t - self.t < 1e-12 * t.abs() {
                self.t = t;
            }
        }
        steps
    }
    /// `next = keep·next + (1 − keep)·(cells + dt·their change)`. Gives how much gas leaves over the edge in a unit of time.
    fn stage(&mut self, dt: f64, keep: f64) -> f64 {
        let (n, h, gamma, least) = (self.n, self.wide(), self.gamma, self.least);
        let (cells, phi) = (&self.cells, &self.phi);
        let size = layers(n) * n * n;
        let mut prims = vec![[0.0; 6]; cells.len()];
        share(&mut prims, size, |part, out| {
            for (k, w) in out.iter_mut().enumerate() {
                *w = prim(&cells[part * size + k], gamma, least);
            }
        });
        let (prims, edge, pulls, poisson) = (&prims, self.edge, self.pulls, &self.poisson);
        let index = |p: [isize; 3]| (p[2] as usize * n + p[1] as usize) * n + p[0] as usize;
        let inside = |p: &[isize; 3]| p.iter().all(|&i| i >= 0 && i < n as isize);
        let gas = |p: [isize; 3]| -> Prim {
            if inside(&p) {
                return prims[index(p)];
            }
            let w = prims[index(p.map(|i| i.clamp(0, n as isize - 1)))];
            match edge {
                Edge::Same => w,
                Edge::Empty => [least[0], w[1], w[2], w[3], least[1], w[5]],
            }
        };
        let pot = |p: [isize; 3]| -> f64 {
            if !pulls {
                0.0
            } else if inside(&p) {
                phi[index(p)]
            } else {
                poisson.beyond(phi, p)
            }
        };
        // through the face that a cell has on its upper side along the axis k
        let through = |p: [isize; 3], k: usize| -> Cell {
            let on = |s: isize| {
                let mut q = p;
                q[k] += s;
                q
            };
            let strides = [1, n, n * n];
            if p[k] > 0 && inside(&p) && p[k] + 2 < n as isize {
                // well inside, where nothing has to be asked
                let (i, s) = (index(p), strides[k]);
                let w = [&prims[i - s], &prims[i], &prims[i + s], &prims[i + 2 * s]];
                let f = if pulls {
                    [phi[i - s], phi[i], phi[i + s], phi[i + 2 * s]]
                } else {
                    [0.0; 4]
                };
                let l = face([w[0], w[1], w[2]], [f[0] - f[1], f[2] - f[1]]);
                let r = face([w[3], w[2], w[1]], [f[3] - f[2], f[1] - f[2]]);
                return waves(&l, &r, k, gamma);
            }
            let w = [-1, 0, 1, 2].map(|s| gas(on(s)));
            let f = [-1, 0, 1, 2].map(|s| {
                // two cells beyond the edge nothing is known, and nothing is there
                let q = on(s);
                let far = (-1..=n as isize).contains(&q[k]);
                pot(if far { q } else { on(s - s.signum()) })
            });
            let l = face([&w[0], &w[1], &w[2]], [f[0] - f[1], f[2] - f[1]]);
            let r = face([&w[3], &w[2], &w[1]], [f[3] - f[2], f[1] - f[2]]);
            waves(&l, &r, k, gamma)
        };
        let lost = share(&mut self.next, size, |part, out| {
            let first = part * layers(n);
            let mut lost = 0.0;
            let mut below: Vec<Cell> = (0..n * n)
                .map(|k| through([(k % n) as isize, (k / n) as isize, first as isize - 1], 2))
                .collect();
            let mut front = vec![[0.0; 6]; n];
            let mut left = [0.0; 6];
            for (k, out) in out.iter_mut().enumerate() {
                let at = [k % n, k / n % n, first + k / n / n];
                let p = at.map(|i| i as isize);
                if at[0] == 0 {
                    left = through([-1, p[1], p[2]], 0);
                }
                if at[1] == 0 {
                    front[at[0]] = through([p[0], -1, p[2]], 1);
                }
                let low = [left, front[at[0]], below[k % (n * n)]];
                let high = [0, 1, 2].map(|k| through(p, k));
                let here = index(p);
                let u = &cells[here];
                let mut change = [0.0; 6];
                for c in 0..3 {
                    for (i, d) in change.iter_mut().enumerate() {
                        *d += (low[c][i] - high[c][i]) / h;
                    }
                    if pulls {
                        let on = |s: isize| {
                            let mut q = p;
                            q[c] += s;
                            pot(q)
                        };
                        let (before, own, after) = (on(-1), phi[here], on(1));
                        change[1 + c] -= u[0] * (after - before) / (2.0 * h);
                        change[4] -=
                            0.5 * (low[c][0] * (own - before) + high[c][0] * (after - own)) / h;
                    }
                    if at[c] == 0 {
                        lost -= low[c][0] * h * h;
                    }
                    if at[c] + 1 == n {
                        lost += high[c][0] * h * h;
                    }
                }
                let new: Cell = core::array::from_fn(|i| {
                    keep * out[i] + (1.0 - keep) * (u[i] + dt * change[i])
                });
                *out = held(new, gamma, least);
                left = high[0];
                front[at[0]] = high[1];
                below[k % (n * n)] = high[2];
            }
            lost
        });
        lost.into_iter().sum()
    }
    /// What there is of it: mass, momentum, kinetic and inner energy, gravity's energy `½Σmφ`, and the first cloud's mass.
    pub fn sums(&self) -> Sums {
        let h = self.wide();
        let mut s = Sums::default();
        for (k, u) in self.cells.iter().enumerate() {
            let m = u[0] * h * h * h;
            s.mass += m;
            s.first += u[5] * h * h * h;
            for c in 0..3 {
                s.push[c] += u[1 + c] * h * h * h;
            }
            let moving = 0.5 * (u[1] * u[1] + u[2] * u[2] + u[3] * u[3]) / u[0] * h * h * h;
            s.moving += moving;
            s.inner += u[4] * h * h * h - moving;
            s.bound += 0.5 * m * self.phi[k];
        }
        s
    }
    /// Changes how much there is of each cloud's gas, by the factors `by`, everywhere at once. What is added goes along with what was there, and is warmer as the whole is heavier, so that a cloud by itself stays in balance and as
    /// wide as it was. The potential follows with the next step.
    pub fn weigh(&mut self, by: [f64; 2]) {
        for u in &mut self.cells {
            let own = [u[5], u[0] - u[5]];
            let new = own[0] * by[0] + own[1] * by[1];
            let f = new / u[0];
            let moving = 0.5 * (u[1] * u[1] + u[2] * u[2] + u[3] * u[3]) / u[0];
            let inner = u[4] - moving;
            *u = held(
                [
                    new,
                    f * u[1],
                    f * u[2],
                    f * u[3],
                    f * moving + f * f * inner,
                    own[0] * by[0],
                ],
                self.gamma,
                self.least,
            );
        }
    }
}
/// See [`Gas::sums`].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Sums {
    /// All gas.
    pub mass: f64,
    /// That of the first cloud.
    pub first: f64,
    /// Momentum.
    pub push: [f64; 3],
    /// Kinetic energy.
    pub moving: f64,
    /// Inner energy, the heat.
    pub inner: f64,
    /// Gravity's energy.
    pub bound: f64,
}
/// The numbers of a cell from `ρ`, `v`, `P` and the first cloud's share.
pub fn whole(w: &Prim, gamma: f64) -> Cell {
    [
        w[0],
        w[0] * w[1],
        w[0] * w[2],
        w[0] * w[3],
        w[4] / (gamma - 1.0) + 0.5 * w[0] * (w[1] * w[1] + w[2] * w[2] + w[3] * w[3]),
        w[0] * w[5],
    ]
}
/// And back.
pub fn prim(u: &Cell, gamma: f64, least: [f64; 2]) -> Prim {
    let v = [u[1] / u[0], u[2] / u[0], u[3] / u[0]];
    let inner = u[4] - 0.5 * (u[1] * v[0] + u[2] * v[1] + u[3] * v[2]);
    [
        u[0],
        v[0],
        v[1],
        v[2],
        ((gamma - 1.0) * inner).max(least[1]),
        u[5] / u[0],
    ]
}
/// A cell that has hardly any gas left is empty, and none is colder than that.
fn held(u: Cell, gamma: f64, least: [f64; 2]) -> Cell {
    if !(u[0] > least[0]) {
        let share = if u[0] > 0.0 {
            (u[5] / u[0]).clamp(0.0, 1.0)
        } else {
            0.5
        };
        return [
            least[0],
            0.0,
            0.0,
            0.0,
            least[1] / (gamma - 1.0),
            share * least[0],
        ];
    }
    let moving = 0.5 * (u[1] * u[1] + u[2] * u[2] + u[3] * u[3]) / u[0];
    [
        u[0],
        u[1],
        u[2],
        u[3],
        u[4].max(moving + least[1] / (gamma - 1.0)),
        u[5].clamp(0.0, u[0]),
    ]
}

/// Poisson's equation on a cube of cells by multigrid. Each coarser grid has half as many cells to a side.
#[derive(Clone, Debug)]
struct Poisson {
    n: usize,
    /// `4πρ`.
    source: Vec<f64>,
    /// The potential on the faces at the edge: for each axis the lower side and the upper one, by the other two axes in turn.
    edge: Vec<f64>,
    /// On the coarser grids: what is to be solved for, and the answer.
    below: Vec<(usize, Vec<f64>, Vec<f64>)>,
}
impl Poisson {
    fn new(n: usize) -> Poisson {
        let mut below = Vec::new();
        let mut m = n;
        while m % 2 == 0 && m > LAST[0] {
            m /= 2;
            below.push((m, vec![0.0; m * m * m], vec![0.0; m * m * m]));
        }
        Poisson {
            n,
            source: vec![0.0; n * n * n],
            edge: vec![0.0; 6 * n * n],
            below,
        }
    }
    /// The source.
    fn fill(&mut self, cells: &[Cell]) {
        for (f, u) in self.source.iter_mut().zip(cells) {
            *f = 4.0 * core::f64::consts::PI * u[0];
        }
    }
    /// The potential at the edge: that of blocks of gas, each at its centre of mass.
    fn rim(&mut self, cells: &[Cell], h: f64, half: f64) {
        let n = self.n;
        let b = n / BLOCKS;
        let at = |i: usize| -half + (i as f64 + 0.5) * h;
        let mut blocks = vec![[0.0; 4]; BLOCKS * BLOCKS * BLOCKS];
        for (k, u) in cells.iter().enumerate() {
            let p = [k % n, k / n % n, k / n / n];
            let it = &mut blocks[(p[2] / b * BLOCKS + p[1] / b) * BLOCKS + p[0] / b];
            let m = u[0] * h * h * h;
            it[3] += m;
            for c in 0..3 {
                it[c] += m * at(p[c]);
            }
        }
        for it in &mut blocks {
            for c in 0..3 {
                it[c] /= it[3];
            }
        }
        share(&mut self.edge, n * n, |side, out| {
            let axis = side / 2;
            for (k, out) in out.iter_mut().enumerate() {
                let mut x = [0.0; 3];
                x[axis] = if side % 2 == 0 { -half } else { half };
                x[(axis + 1) % 3] = at(k % n);
                x[(axis + 2) % 3] = at(k / n);
                *out = -blocks
                    .iter()
                    .map(|b| {
                        let e = [x[0] - b[0], x[1] - b[1], x[2] - b[2]];
                        b[3] / (e[0] * e[0] + e[1] * e[1] + e[2] * e[2]).sqrt()
                    })
                    .sum::<f64>();
            }
        });
    }
    /// The potential in the first cell beyond the edge, so that halfway to it there is what there has to be.
    fn beyond(&self, phi: &[f64], p: [isize; 3]) -> f64 {
        let n = self.n;
        let axis = (0..3)
            .find(|&c| p[c] < 0 || p[c] >= n as isize)
            .unwrap_or(0);
        let q = p.map(|i| i.clamp(0, n as isize - 1) as usize);
        let side = 2 * axis + usize::from(p[axis] >= 0);
        let k = q[(axis + 2) % 3] * n + q[(axis + 1) % 3];
        2.0 * self.edge[side * n * n + k] - phi[(q[2] * n + q[1]) * n + q[0]]
    }
    /// One round: down to the coarsest grid and back.
    fn round(&mut self, phi: &mut [f64], h: f64) {
        let Poisson {
            n,
            source,
            edge,
            below,
        } = self;
        down(*n, phi, source, Some(edge), h, below);
    }
    fn left(&self, phi: &[f64], h: f64) -> f64 {
        let n = self.n;
        let most = self.source.iter().fold(0.0, |a: f64, b| a.max(b.abs()));
        (0..phi.len())
            .map(|k| {
                let (sum, count) = around(n, phi, Some(&self.edge), k);
                ((sum - count * phi[k]) / (h * h) - self.source[k]).abs()
            })
            .fold(0.0, f64::max)
            / most
    }
}
/// The sum of the six neighbours of a cell and by what its own value counts against that. Beyond a face at the edge the value is twice that of the face less its own, where nothing is given for the face it is nothing.
fn around(n: usize, phi: &[f64], edge: Option<&[f64]>, k: usize) -> (f64, f64) {
    let p = [k % n, k / n % n, k / n / n];
    let steps = [1, n, n * n];
    let (mut sum, mut count) = (0.0, 6.0);
    for c in 0..3 {
        for up in [false, true] {
            if p[c] == if up { n - 1 } else { 0 } {
                count += 1.0;
                if let Some(edge) = edge {
                    let side = 2 * c + usize::from(up);
                    sum += 2.0 * edge[(side * n + p[(c + 2) % 3]) * n + p[(c + 1) % 3]];
                }
            } else {
                sum += phi[if up { k + steps[c] } else { k - steps[c] }];
            }
        }
    }
    (sum, count)
}
/// Each cell of one colour, then each of the other, gets what its neighbours want it to be, or goes `far` times as far towards that.
fn smooth(
    n: usize,
    phi: &mut [f64],
    source: &[f64],
    edge: Option<&[f64]>,
    h: f64,
    rounds: usize,
    far: f64,
) {
    for turn in 0..2 * rounds {
        for z in 0..n {
            for y in 0..n {
                let row = (z * n + y) * n;
                let amid = z > 0 && z + 1 < n && y > 0 && y + 1 < n;
                let mut k = row + (z + y + turn) % 2;
                while k < row + n {
                    let (sum, count) = if amid && k > row && k + 1 < row + n {
                        let m = n * n;
                        let sum = phi[k - 1] + phi[k + 1] + phi[k - n] + phi[k + n] + phi[k - m];
                        (sum + phi[k + m], 6.0)
                    } else {
                        around(n, phi, edge, k)
                    };
                    phi[k] += far * ((sum - h * h * source[k]) / count - phi[k]);
                    k += 2;
                }
            }
        }
    }
}
fn down(
    n: usize,
    phi: &mut [f64],
    source: &[f64],
    edge: Option<&[f64]>,
    h: f64,
    below: &mut [(usize, Vec<f64>, Vec<f64>)],
) {
    let Some(((m, their, answer), rest)) = below.split_first_mut() else {
        let far = 2.0 / (1.0 + libm::sin(core::f64::consts::PI / n as f64));
        return smooth(n, phi, source, edge, h, LAST[1], far);
    };
    let m = *m;
    smooth(n, phi, source, edge, h, SMOOTH[0], 1.0);
    // what is left over, averaged over eight cells
    their.fill(0.0);
    for k in 0..phi.len() {
        let (sum, count) = around(n, phi, edge, k);
        let p = [k % n / 2, k / n % n / 2, k / n / n / 2];
        their[(p[2] * m + p[1]) * m + p[0]] +=
            0.125 * (source[k] - (sum - count * phi[k]) / (h * h));
    }
    answer.fill(0.0);
    down(m, answer, their, None, 2.0 * h, rest);
    // and back, evenly between the eight nearest middles. Beyond the edge it is the opposite, so that it is nothing at the edge
    for (k, phi) in phi.iter_mut().enumerate() {
        let p = [k % n, k / n % n, k / n / n];
        let mut add = 0.0;
        for corner in 0..8 {
            let (mut by, mut at) = (1.0, 0);
            for c in (0..3).rev() {
                let near = p[c] / 2;
                let mut i = near;
                if (corner >> c) & 1 == 0 {
                    by *= 0.75;
                } else {
                    by *= 0.25;
                    if p[c] % 2 == 0 {
                        if near == 0 {
                            by = -by;
                        } else {
                            i = near - 1;
                        }
                    } else if near + 1 == m {
                        by = -by;
                    } else {
                        i = near + 1;
                    }
                }
                at = at * m + i;
            }
            add += by * answer[at];
        }
        *phi += add;
    }
    smooth(n, phi, source, edge, h, SMOOTH[1], 1.0);
}

/// Two balls of gas at rest in themselves that come together. The middle of the coordinates is their centre of mass, z is the axis that they go round, and the first one comes from the left.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Meeting {
    /// Their masses.
    pub m: [f64; 2],
    /// Their radii.
    pub r: [f64; 2],
    /// `Γ` of both.
    pub gamma: f64,
    /// How near their middles would come if each were a point, over the sum of the radii: 0 is head on. Slow ones can't pass as far off as one likes from `apart`: [`Meeting::widest`].
    pub near: f64,
    /// How fast they are, over what they would have from falling together from rest far away.
    pub fast: f64,
    /// How far their middles are apart at the beginning, over the sum of the radii.
    pub apart: f64,
}
/// The grid reaches so many times as far as the clouds do at the beginning.
pub const ROOM: f64 = 1.25;
/// What counts as empty: the density over the mean one of the thinner cloud, and the square of its speed of sound over the larger `m/R`.
pub const EMPTY: [f64; 2] = [1e-6, 1e-4];
impl Meeting {
    /// The largest `near` that there can be with that speed from that distance: where they set out across the line between them. A larger one counts as this.
    pub fn widest(&self) -> f64 {
        let f = self.fast * self.fast;
        // that is the nearest place of an orbit on which they are fast enough, and otherwise the farthest
        self.apart * if f < 0.5 { f / (1.0 - f) } else { 1.0 }
    }
    /// Where the middle of each is at the beginning and how fast it goes there.
    pub fn starts(&self) -> [([f64; 3], [f64; 3]); 2] {
        let all = self.m[0] + self.m[1];
        let (wide, d) = (self.r[0] + self.r[1], self.apart * (self.r[0] + self.r[1]));
        let v2 = self.fast * self.fast * 2.0 * all / d;
        let near = self.near.min(self.widest()) * wide;
        // points with that energy that come as near as that have the angular momentum near·v there
        let past = near
            * libm::sqrt(
                (v2 - 2.0 * all / d).max(-2.0 * all / near.max(1e-9)) + 2.0 * all / near.max(1e-9),
            );
        let side = (past / d).min(libm::sqrt(v2));
        let on = libm::sqrt((v2 - side * side).max(0.0));
        [1.0, -1.0].map(|s: f64| {
            let share = s * if s > 0.0 { self.m[1] } else { self.m[0] } / all;
            ([-share * d, 0.0, 0.0], [share * on, -share * side, 0.0])
        })
    }
    /// How far the grid goes.
    pub fn half(&self) -> f64 {
        let at = self.starts();
        ROOM * (at[0].0[0].abs() + self.r[0]).max(at[1].0[0].abs() + self.r[1])
    }
    /// What counts as empty.
    pub fn least(&self) -> [f64; 2] {
        let pi = core::f64::consts::PI;
        let thin =
            [0, 1].map(|k: usize| self.m[k] / (4.0 / 3.0 * pi * self.r[k] * self.r[k] * self.r[k]));
        let deep = [0, 1].map(|k: usize| self.m[k] / self.r[k]);
        let rho = EMPTY[0] * thin[0].min(thin[1]);
        [rho, rho * EMPTY[1] * deep[0].max(deep[1])]
    }
    /// The gas of both on `n`³ cells.
    pub fn gas(&self, n: usize) -> Gas {
        let ball = crate::ball::Ball::new(self.gamma);
        let (at, half) = (self.starts(), self.half());
        let h = 2.0 * half / n as f64;
        // each cell has the mean of eight places in it, and then each cloud as much as it should have
        let mut sums = [0.0; 2];
        let share = |x: [f64; 3]| -> [[f64; 2]; 2] {
            core::array::from_fn(|k| {
                let e = [x[0] - at[k].0[0], x[1] - at[k].0[1], x[2] - at[k].0[2]];
                let r = libm::sqrt(e[0] * e[0] + e[1] * e[1] + e[2] * e[2]);
                if r > self.r[k] + h {
                    return [0.0; 2];
                }
                let mut sum = [0.0; 2];
                for c in 0..8 {
                    let e: [f64; 3] = core::array::from_fn(|i| {
                        e[i] + if (c >> i) & 1 == 0 {
                            -0.25 * h
                        } else {
                            0.25 * h
                        }
                    });
                    let r = libm::sqrt(e[0] * e[0] + e[1] * e[1] + e[2] * e[2]);
                    let w = ball.at(self.m[k], self.r[k], r);
                    sum = [sum[0] + 0.125 * w[0], sum[1] + 0.125 * w[1]];
                }
                sum
            })
        };
        let middle = |i: usize| -half + (i as f64 + 0.5) * h;
        for k in 0..n * n * n {
            let w = share([middle(k % n), middle(k / n % n), middle(k / n / n)]);
            sums = [sums[0] + w[0][0] * h * h * h, sums[1] + w[1][0] * h * h * h];
        }
        let by = [self.m[0] / sums[0], self.m[1] / sums[1]];
        let mut gas = Gas::new(n, half, self.gamma, self.least(), |x| {
            let w = share(x);
            let rho = [by[0] * w[0][0], by[1] * w[1][0]];
            let all = rho[0] + rho[1];
            if !(all > 0.0) {
                return [0.0, 0.0, 0.0, 0.0, 0.0, 0.5];
            }
            let v: [f64; 3] =
                core::array::from_fn(|i| (rho[0] * at[0].1[i] + rho[1] * at[1].1[i]) / all);
            [
                all,
                v[0],
                v[1],
                v[2],
                by[0] * by[0] * w[0][1] + by[1] * by[1] * w[1][1],
                rho[0] / all,
            ]
        });
        gas.settle(12);
        gas
    }
}
