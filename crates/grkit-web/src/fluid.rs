//! The same gas as in [`crate::falling`] with pressure and viscosity, on the grid of `grkit-methods`, and seen from above.

use crate::falling::{Run, Sight, REACH, RINGS, TONE};
use crate::merger;
use grkit_methods::coalescence::{Came, Coalescence, Eye, Patch, Sheet};
use grkit_methods::falling::isotropic;
use grkit_methods::fluid::{ring_heat, Drag, Fluid, Ground, Rules, LEAST};
use grkit_methods::gas::SIGMAS;
use std::borrow::Cow;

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
    /// Steps since the beginning.
    done: usize,
    /// What light is followed through, if anybody asked for it.
    pub film: Option<Film>,
}
/// Pictures of the gas at moments that are evenly apart, in axes that turn with the holes, so that from one to the next little changes but what really does. `SHOT` in `labs/parts/fluid-gpu.js` is the same on a graphics card.
pub struct Film {
    /// Gas farther out than this is left out, M, and from nine tenths of that on it thins out.
    pub reach: f64,
    /// Steps from one picture to the next.
    pub every: usize,
    /// So many of them are kept.
    pub layers: usize,
    /// Later than this after the peak of the signal the axes stand still, because holes that are one say no direction, M.
    pub calm: f64,
    /// Points to a side, which are closest in the middle: the place of one is `fine sinh(wide u)` with `u` from −1 to 1.
    size: usize,
    fine: f64,
    wide: f64,
    /// M between two pictures.
    pub step: f64,
    /// The last ones, the newest at the end: which it is, and for each point how much gas there is, its velocity along both axes, and the fourth root of its heat.
    shots: Vec<(usize, Vec<[f64; 4]>)>,
}
/// Gas that has come this near to the end of the film is shown less, as a share of that.
pub const THINS: f64 = 0.9;
/// A ray ends where less than this is let through: what lies behind can be a thousand times brighter.
const OPAQUE: f64 = 1e-4;
/// M over which places are compared for a speed.
const APART: f64 = 0.25;
impl Film {
    /// From when to when it goes, M.
    pub fn from_to(&self) -> Option<[f64; 2]> {
        let (a, b) = (self.shots.first()?, self.shots.last()?);
        Some([a.0, b.0].map(|k| k as f64 * self.step))
    }
    /// The gas at the time `t` at a place that has the coordinates `own` on the axes that turn: how much, its velocity there, and the fourth root of its heat.
    fn at(&self, t: f64, own: [f64; 2]) -> Option<[f64; 4]> {
        let first = self.shots.first()?.0;
        let last = self.shots.len() - 1;
        let k = (t / self.step - first as f64).clamp(0.0, last as f64);
        let (i, s) = (k as usize, k - libm::floor(k));
        let n = self.size;
        let place = |v: f64| {
            let u = (0.5 + 0.5 / self.wide * libm::asinh(v / self.fine)) * n as f64 - 0.5;
            let u = u.clamp(0.0, (n - 1) as f64);
            let i = (u as usize).min(n - 2);
            (i, u - i as f64)
        };
        let ((x, a), (y, b)) = (place(own[0]), place(own[1]));
        let mut out = [0.0; 4];
        for (shot, by) in [(i, 1.0 - s), ((i + 1).min(last), s)] {
            let of = &self.shots[shot].1;
            for (k, w) in [
                (y * n + x, (1.0 - a) * (1.0 - b)),
                (y * n + x + 1, a * (1.0 - b)),
                ((y + 1) * n + x, (1.0 - a) * b),
                ((y + 1) * n + x + 1, a * b),
            ] {
                for (o, v) in out.iter_mut().zip(of[k]) {
                    *o += by * w * v;
                }
            }
        }
        Some(out)
    }
}
/// Whose space light goes through that sets out at the time of `eye`, the eye itself, and that time on the clock of the signal. Holes that are held stand at its beginning, and go round there.
pub fn stands<'a>(run: &'a Run, eye: &From) -> (Cow<'a, Coalescence>, Eye, f64) {
    let held = run.held();
    let begun = run.from + if held.is_some() { 0.0 } else { eye.t };
    let pair = match held {
        None => Cow::Borrowed(run.pair()),
        Some(held) => {
            let space = run.space(eye.t);
            let [a, b] = [0, 1].map(|k: usize| space.drawn(space.0[k].at));
            let to = [b[0] - a[0], b[1] - a[1]];
            Cow::Owned(run.pair().circling(
                libm::hypot(to[0], to[1]),
                held.omega,
                begun,
                libm::atan2(to[1], to[0]),
                begun - 700.0,
                1000,
            ))
        }
    };
    let from = merger::eye(&pair, begun, eye.tilt, eye.turn, eye.far);
    (pair, from, begun)
}
/// The four weights of a cubic spline through even steps, `t` past the second.
fn spline(t: f64) -> [f64; 4] {
    let u = 1.0 - t;
    [
        u * u * u,
        3.0 * t * t * t - 6.0 * t * t + 4.0,
        3.0 * u * u * u - 6.0 * u * u + 4.0,
        t * t * t,
    ]
    .map(|v| v / 6.0)
}
/// What is chosen of the light: how deep the gas is where there is as much of it as at the start, and whether the shift changes its colour and its brightness, whether the light is bent, and whether it takes its time.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Light {
    pub deep: f64,
    pub colour: bool,
    pub beamed: bool,
    pub bent: bool,
    pub late: bool,
}
/// From where the picture is taken: as [`crate::merger::eye`], and `tan` of half of what its lesser side shows.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct From {
    pub t: f64,
    pub tilt: f64,
    pub turn: f64,
    pub far: f64,
    pub half: f64,
    pub fine: f64,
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
            done: 0,
            film: None,
        }
    }
    /// From now on a film is kept: `size` points to a side out to `reach`, every so many steps of `dt`, and so many pictures.
    pub fn watch(
        &mut self,
        run: &Run,
        size: usize,
        reach: f64,
        every: usize,
        dt: f64,
        layers: usize,
        calm: f64,
    ) {
        let fine = FINE * run.apart(0.0);
        self.film = Some(Film {
            reach,
            every,
            layers,
            calm,
            size,
            fine,
            wide: libm::asinh(1.05 * reach / fine),
            step: every as f64 * dt,
            shots: Vec::new(),
        });
        if self.done % every == 0 {
            self.shoot(run);
        }
    }
    /// Where the axes of the film point at the time `t`: along the holes.
    fn along(run: &Run, t: f64, calm: f64) -> [f64; 2] {
        let t = if run.held().is_some() {
            t
        } else {
            t.min(calm - run.from)
        };
        let space = run.space(t);
        let [a, b] = [0, 1].map(|k: usize| space.drawn(space.0[k].at));
        let d = libm::hypot(b[0] - a[0], b[1] - a[1]);
        [(b[0] - a[0]) / d, (b[1] - a[1]) / d]
    }
    /// One more picture of the film.
    fn shoot(&mut self, run: &Run) {
        let Some(film) = &self.film else { return };
        let (f, n, size) = (&self.fluid, self.fluid.n as isize, film.size);
        let heat = self.heat(run);
        let hot = self.hottest(run);
        let start = (self.t - 0.5 * APART).max(0.0);
        let [before, now, after] = [0.0, 0.5, 1.0].map(|k| run.space(start + k * APART));
        let axis = Flow::along(run, start + 0.5 * APART, film.calm);
        let middle = |i: isize| f.place(i.clamp(0, n - 1) as usize, 0)[0];
        // the cell whose middle a place has passed, and how far it is on to the next one
        let cell = |x: f64| {
            let (mut low, mut high) = (0, n - 1);
            while high - low > 1 {
                let m = (low + high) / 2;
                if middle(m) <= x {
                    low = m;
                } else {
                    high = m;
                }
            }
            let (a, b) = (middle(low), middle(low + 1));
            (low, ((x - a) / (b - a)).clamp(0.0, 1.0))
        };
        let own = |i: usize| {
            film.fine * libm::sinh(film.wide * ((i as f64 + 0.5) / size as f64 * 2.0 - 1.0))
        };
        let edge = f.faces[n as usize];
        let point = |k: usize| -> [f64; 4] {
            let o = [own(k % size), own(k / size)];
            let y = [
                o[0] * axis[0] - o[1] * axis[1],
                o[0] * axis[1] + o[1] * axis[0],
            ];
            let (x, larger) = now.undrawn(y);
            let far = libm::hypot(y[0], y[1]) / film.reach;
            if !(x[0].abs() < edge && x[1].abs() < edge && far < 1.0) {
                return [0.0; 4];
            }
            let ((i, a), (j, b)) = (cell(x[0]), cell(x[1]));
            let (u, v) = (spline(a), spline(b));
            // from 4 by 4 cells by cubic splines, or a stream that runs across the cells would look ribbed. What goes with the gas is that of most of it
            let mut sum = [0.0; 4];
            for (q, v) in v.iter().enumerate() {
                for (p, u) in u.iter().enumerate() {
                    let c = |i: isize, k: usize| (i + k as isize - 1).clamp(0, n - 1);
                    let k = (c(j, q) * n + c(i, p)) as usize;
                    let [d, px, py] = f.cells[k];
                    for (s, w) in sum.iter_mut().zip([d, px, py, d * heat[k]]) {
                        *s += u * v * w;
                    }
                }
            }
            let gas = sum[0];
            if !(gas > 2.0 * LEAST) {
                return [0.0; 4];
            }
            // how fast it goes where it is drawn
            let (go, _) = now.flow(&[x[0], x[1], sum[1] / gas, sum[2] / gas]);
            let on = [0, 1].map(|i: usize| 0.5 * APART * go[i]);
            let (p, q) = (
                before.drawn([x[0] - on[0], x[1] - on[1]]),
                after.drawn([x[0] + on[0], x[1] + on[1]]),
            );
            let v = [0, 1].map(|i: usize| (q[i] - p[i]) / APART);
            // and by the clock that light is followed with, which is one in which time does not end at a horizon: round a lonely hole dt + 2m dr/(r − 2m)
            let mut longer = 1.0;
            for k in 0..2 {
                let at = now.drawn(now.0[k].at);
                let (a, b) = (before.drawn(before.0[k].at), after.drawn(after.0[k].at));
                let e = [y[0] - at[0], y[1] - at[1]];
                let r = libm::hypot(e[0], e[1]).max(1e-3);
                let f = (2.0 * now.0[k].m / r).min(0.9);
                let own = [0, 1].map(|i: usize| v[i] - (b[i] - a[i]) / APART);
                longer += f / (1.0 - f) * (own[0] * e[0] + own[1] * e[1]) / r;
            }
            let by = 1.0 / longer.max(0.1);
            let thin = ((1.0 - far) / (1.0 - THINS)).clamp(0.0, 1.0);
            [
                gas * thin * thin * (3.0 - 2.0 * thin) / larger,
                by * (v[0] * axis[0] + v[1] * axis[1]),
                by * (v[1] * axis[0] - v[0] * axis[1]),
                libm::sqrt(libm::sqrt(sum[3] / gas / hot)),
            ]
        };
        let shot: Vec<_> = (0..size * size).map(point).collect();
        let which = self.done / film.every;
        if let Some(film) = &mut self.film {
            if film.shots.last().is_some_and(|(k, _)| k + 1 != which) {
                film.shots.clear();
            }
            film.shots.push((which, shot));
            if film.shots.len() > film.layers {
                film.shots.remove(0);
            }
        }
    }
    /// What each ray of some rows of a picture `w` by `h` ends on, and what it has gathered on the way: `[light, warm, through]` as [`crate::gas::Painted::gather`] has it. `None` without a film, which has to have all that the
    /// light needs.
    pub fn see(
        &self,
        run: &Run,
        eye: &From,
        light: &Light,
        [w, h]: [usize; 2],
        rows: core::ops::Range<usize>,
    ) -> Option<Vec<(Came, [f64; 3])>> {
        let film = self.film.as_ref()?;
        film.from_to()?;
        let (pair, mut from, begun) = stands(run, eye);
        let held = run.held();
        let zero = begun - eye.t; // the run's own beginning on the clock of the signal, on which light is followed
        if !light.bent {
            from.lower = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        }
        let calm = held.map_or(film.calm, |_| f64::INFINITY);
        let still = Flow::along(run, run.long, film.calm);
        let gas = |t: f64, y: [f64; 2], to: [f64; 2]| {
            let axis = if t > calm {
                still
            } else {
                let d = libm::hypot(to[0], to[1]);
                [to[0] / d, to[1] / d]
            };
            let own = [
                y[0] * axis[0] + y[1] * axis[1],
                y[1] * axis[0] - y[0] * axis[1],
            ];
            let [amount, a, b, warm] = film.at(t - zero, own)?;
            (amount > 1e-5).then_some(Patch {
                amount,
                v: [a * axis[0] - b * axis[1], a * axis[1] + b * axis[0]],
                warm,
            })
        };
        let sheet = Sheet {
            high: self.rules.thick,
            reach: film.reach,
            late: light.late,
            still: begun,
            bent: light.bent,
            gas: &gas,
        };
        let ends = libm::exp(-0.5 * SIGMAS * SIGMAS);
        let column = libm::sqrt(core::f64::consts::TAU)
            * libm::erf(SIGMAS / core::f64::consts::SQRT_2)
            - 2.0 * SIGMAS * ends;
        let part = |v: f64| -libm::expm1(-v); // of the light that does not get through
        let one = |n: [f64; 3]| {
            let mut sum = [0.0, 0.0, 1.0];
            let end = pair.trace_sheet(&from, &n, eye.fine, &sheet, &mut |it| {
                let deep = light.deep * it.patch.amount;
                let across = (libm::exp(-0.5 * it.up * it.up) - ends).max(0.0) / column;
                let depth = deep * across * it.long;
                let hot = it.patch.warm.powi(4) * it.patch.amount / part(deep);
                let bright = if light.beamed { it.g.powi(4) } else { 1.0 };
                let given = sum[2] * part(depth) * hot * bright;
                sum[0] += given;
                sum[1] +=
                    given * libm::sqrt(libm::sqrt(hot)) * if light.colour { it.g } else { 1.0 };
                sum[2] *= libm::exp(-depth);
                sum[2] > OPAQUE
            });
            (end, sum)
        };
        Some(
            merger::rays(&from, w, h, eye.half)
                .skip(rows.start * w)
                .take(rows.len() * w)
                .map(one)
                .collect(),
        )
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
            self.done += 1;
            now = then;
            if self.film.as_ref().is_some_and(|f| self.done % f.every == 0) {
                self.shoot(run);
            }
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
