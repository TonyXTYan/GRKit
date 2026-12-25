//! A body thrown in the equatorial plane of a black hole, `G = c = M = 1`.
//!
//! The path is a geodesic of Kerr's metric in Kerr–Schild coordinates, which are regular at the horizon, followed by
//! `grkit-metric`'s order-8 integrator. Every step gives a [`Row`], in the falling body's own time and in the time of a
//! clock at rest far away:
//!
//! `t = t_K − ∫(2r/Δ)dr`,  `φ = φ_K − ∫(a/Δ)dr`.
//!
//! Outside the horizon only: there `t` runs on for ever while the body's own clock crosses in a finite time.
//!
//! The turning points and the advance of the closest point come from the closed form of bound Kerr orbits in
//! `grkit-prec`, which shares nothing with the integrator but the constants of motion. The tests hold one against the other.

use grkit_metric::circular;
use grkit_metric::kerr_schild::bl_to_ks;
use grkit_metric::metric::{complete_momentum, geodesic_rhs_jet, lower, raise, Metric};
use grkit_metric::ode::{integrate_high_order, Options};
use grkit_metric::{KerrNewman, KerrSchild};
use grkit_prec::kerr_cf::KerrCf;
use grkit_prec::problems::KerrOrbit;
use libm::{atan2, cos, log, sin, sqrt};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// How the body is thrown: from Boyer–Lindquist radius `r`, at `speed` and at `heading` from straight outwards (radians, a
/// quarter turn being along +φ, the way the hole spins for `a > 0`), both as measured by an observer who hovers there and
/// is dragged round with the hole (the zero-angular-momentum observer; at `a = 0`, one at rest).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Throw {
    pub a: f64,
    pub r: f64,
    pub speed: f64,
    pub heading: f64,
}

/// A moment of the fall.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Row {
    /// By the body's own clock.
    pub tau: f64,
    /// By a clock at rest far away. Infinite at the horizon and inside.
    pub t: f64,
    pub r: f64,
    /// Azimuth as it is seen from far away (Boyer–Lindquist), not folded. Not a number inside.
    pub far: f64,
    /// Azimuth in Kerr–Schild coordinates, not folded, regular at the horizon.
    pub near: f64,
}
/// Numbers in a [`Row`].
pub const ROW: usize = 5;

/// How a fall ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum End {
    /// Still going round after as many closest approaches as were asked for, or rows.
    Round = 0,
    /// Past the outer horizon, followed to the inner one, or near the centre where there is none.
    Swallowed = 1,
    /// Beyond the radius asked for, and going out.
    Away = 2,
}

/// The conserved quantities and what follows from them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Facts {
    pub energy: f64,
    pub momentum: f64,
    /// Closest and farthest points of a bound orbit, not numbers for any other.
    pub near: f64,
    pub far: f64,
    /// How far the closest point moves on from one round to the next, radians.
    pub advance: f64,
    /// Time from one closest point to the next, by a clock far away.
    pub period: f64,
}

/// Radius in a step near the centre at which a fall is over, where there is no inner horizon to stop at.
const CENTRE: f64 = 0.02;
/// Longest step, as a share of `r^{3/2}`, which is a radian of a slow circular orbit.
const STEP: f64 = 0.06;
/// Near the horizon the steps shrink with the distance from it, down to this distance: a clock far away takes as long over
/// each halving of it as over the last.
const CLOSE: f64 = 1e-8;

impl Throw {
    pub fn hole(&self) -> KerrNewman {
        KerrNewman::kerr(1.0, self.a)
    }
    /// Energy and angular momentum per unit mass, and the covector `p` at the throw, in Boyer–Lindquist coordinates.
    /// `None` unless `|a| < 1`, the place is outside the horizon and the speed below that of light.
    pub fn momentum(&self) -> Option<[f64; 4]> {
        let k = self.hole();
        if !(self.a.abs() < 1.0
            && self.r > k.horizons().0 * (1.0 + 1e-9)
            && (0.0..1.0).contains(&self.speed)
            && self.heading.is_finite()
            && self.r.is_finite())
        {
            return None;
        }
        let x = [0.0, self.r, FRAC_PI_2, 0.0];
        let (g, up) = (k.components(&x), k.inverse_components(&x));
        let gamma = 1.0 / sqrt(1.0 - self.speed * self.speed);
        let (out, round) = (
            self.speed * cos(self.heading),
            self.speed * sin(self.heading),
        );
        let lapse = 1.0 / sqrt(-up[0][0]);
        let drag = -g[0][3] / g[3][3];
        let l = gamma * round * sqrt(g[3][3]);
        let e = gamma * lapse + drag * l;
        Some([-e, gamma * out * sqrt(g[1][1]), 0.0, l])
    }

    /// Follows it for `rounds` closest approaches, until it is beyond `away` and going out, or until `rows` rows.
    pub fn follow(&self, rounds: usize, away: f64, rows: usize) -> Option<(Vec<Row>, End)> {
        let floor = self.hole().horizons().1.max(CENTRE);
        Some(self.trace(self.momentum()?, rounds, [floor, away], rows))
    }

    /// The same for the covector `p` at the start in place of the throw's own, whose speed and heading then do not count. It can be
    /// that of light too, whose `τ` is an affine parameter. `ends` are the radii where it is over, inside and outside.
    pub(crate) fn trace(
        &self,
        p: [f64; 4],
        rounds: usize,
        [floor, away]: [f64; 2],
        rows: usize,
    ) -> (Vec<Row>, End) {
        let k = self.hole();
        let x = [0.0, self.r, FRAC_PI_2, 0.0];
        let (at, jacobian) = bl_to_ks(&k, &x);
        let u = raise(&k, &x, &p);
        let v = std::array::from_fn(|i| (0..4).map(|j| jacobian[i][j] * u[j]).sum());
        let ks = KerrSchild::kerr(1.0, self.a);
        let q = lower(&ks, &at, &v);
        let (rp, rm) = k.horizons();
        // on the equator x + iy = (r + ia) e^{iφ_K}
        let turn = |x: f64, y: f64, r: f64| atan2(y, x) - atan2(self.a, r);
        // ∫(2r/Δ)dr and ∫(a/Δ)dr, from the throw
        let logs = |r: f64| (log((r - rp) / (self.r - rp)), log((r - rm) / (self.r - rm)));
        let shift = |r: f64| {
            let (o, i) = logs(r);
            let i = if rm > 0.0 { rm * i } else { 0.0 };
            2.0 * (rp * o - i) / (rp - rm)
        };
        let wind = |r: f64| {
            let (o, i) = logs(r);
            self.a * (o - i) / (rp - rm)
        };
        let start = turn(at[1], at[2], self.r);
        let mut out = vec![Row {
            tau: 0.0,
            t: 0.0,
            r: self.r,
            far: 0.0,
            near: 0.0,
        }];
        let (mut raw, mut near) = (start, 0.0);
        let (mut before, mut passed) = (self.r, 0);
        // whether r fell in the last step: a closest approach is where it stops falling
        let mut falling = p[1] < 0.0;
        let mut end = End::Round;
        let y0 = [at[0], at[1], at[2], at[3], q[0], q[1], q[2], q[3], 0.0];
        let radius = |y: &[f64; 9]| ks.radius(&[y[0], y[1], y[2], y[3]]);
        integrate_high_order(
            |y: &[f64; 9]| {
                let r = radius(y);
                let x = (r - rp).abs() + CLOSE;
                let s = r * sqrt(r) * x / (x + 0.5);
                let d = geodesic_rhs_jet(&ks, &std::array::from_fn(|i| y[i]));
                std::array::from_fn(|i| if i < 8 { s * d[i] } else { s })
            },
            y0,
            f64::INFINITY,
            Options {
                rtol: 1e-11,
                atol: 1e-12,
                h0: 1e-3,
                h_max: STEP,
                max_steps: rows,
            },
            |y| {
                let r = radius(y);
                let down = r < before;
                if down != falling {
                    if falling {
                        passed += 1;
                    }
                    falling = down;
                }
                let done = if r <= floor {
                    end = End::Swallowed;
                    true
                } else if r > away && !down {
                    end = End::Away;
                    true
                } else {
                    passed > rounds
                };
                before = r;
                done.then_some(1)
            },
            |_, y| {
                let r = radius(y);
                let now = turn(y[1], y[2], r);
                let step = now - raw;
                near += step - TAU * libm::round(step / TAU);
                raw = now;
                let outside = r > rp;
                out.push(Row {
                    tau: y[8],
                    t: if outside {
                        y[0] - shift(r)
                    } else {
                        f64::INFINITY
                    },
                    r,
                    far: if outside { near - wind(r) } else { f64::NAN },
                    near,
                });
            },
        );
        // the last step ends inside the inner horizon, where this chart has no business
        if end == End::Swallowed {
            out.retain(|w| w.r > floor);
        }
        (out, end)
    }

    /// What is conserved, and for a bound orbit its shape, by the closed form.
    pub fn facts(&self) -> Option<Facts> {
        let p = self.momentum()?;
        let (e, l) = (-p[0], p[3]);
        let mut f = Facts {
            energy: e,
            momentum: l,
            near: f64::NAN,
            far: f64::NAN,
            advance: f64::NAN,
            period: f64::NAN,
        };
        if let Some((near, far)) = self.turns(e, l) {
            (f.near, f.far) = (near, far);
            // the closed form's roots are twice over in a circle, and there the advance has a limit but no two points
            if far - near > 1e-6 * far {
                let c = KerrCf::<f64>::new(&KerrOrbit {
                    a: self.a,
                    e,
                    l,
                    q: 0.0,
                    r0: near,
                });
                let y = c.at(&c.radial_period());
                f.advance = y[3].abs() - TAU;
                f.period = y[2];
            }
        }
        Some(f)
    }

    /// The closest and farthest points between which a bound body moves: the two largest roots of the cubic
    /// `R(r)/r = (E² − 1)r³ + 2r² + (a²(E² − 1) − L²)r + 2(L − aE)²`, if it is thrown between them. A spin of 0
    /// is no special case.
    pub fn turns(&self, e: f64, l: f64) -> Option<(f64, f64)> {
        let b = e * e - 1.0;
        if !(b < 0.0) {
            return None;
        }
        // r³ + c₂r² + c₁r + c₀, with three real roots in Viète's form
        let c2 = 2.0 / b;
        let c1 = self.a * self.a - l * l / b;
        let c0 = 2.0 * (l - self.a * e) * (l - self.a * e) / b;
        let q = (c2 * c2 - 3.0 * c1) / 9.0;
        let s = (2.0 * c2 * c2 * c2 - 9.0 * c2 * c1 + 27.0 * c0) / 54.0;
        if !(q > 0.0) || s * s > q * q * q * (1.0 + 1e-12) {
            return None;
        }
        let w = libm::acos((s / (q * sqrt(q))).clamp(-1.0, 1.0)) / 3.0;
        let mut z = [w, w + TAU / 3.0, w - TAU / 3.0].map(|w| -2.0 * sqrt(q) * cos(w) - c2 / 3.0);
        z.sort_by(f64::total_cmp);
        let (near, far) = (z[1], z[2]);
        (near > self.hole().horizons().0 && self.r >= near * (1.0 - 1e-7))
            .then_some((near.min(self.r), far.max(self.r)))
    }

    /// The same throw under Newton's law: the ellipse, or other cone, `r = p/(1 + e cos(φ − φ₀))`, as `[p, e, φ₀]`.
    pub fn newton(&self) -> [f64; 3] {
        let (out, round) = (
            self.speed * cos(self.heading),
            self.speed * sin(self.heading),
        );
        let p = self.r * self.r * round * round;
        // e cos φ₀ from the place, and e sin φ₀ from dr/dφ = r·out/round, both at φ = 0
        let (c, s) = (p / self.r - 1.0, -self.r * round * out);
        let e = sqrt(c * c + s * s);
        [p, e, if e > 0.0 { atan2(s, c) } else { 0.0 }]
    }

    /// `n` points `[x, y]` of that cone within `reach` of the centre, in order, the throw starting at `(r, 0)`.
    ///
    /// With `q = p/(1 + e)` the closest distance, `α = 2/r − v²` and `s` running from the closest point both ways,
    ///
    /// `x = q − s²C(αs²)`,  `y = √p s S(αs²)`,  `|x, y| = q + e s²C(αs²)`,
    ///
    /// with `S(z) = sin√z/√z` and `C(z) = (1 − cos√z)/z`. It has no exception: `p = 0` is a throw straight out or in, whose
    /// ellipse is a line, and `α ≤ 0` one that is not kept.
    pub fn newton_path(&self, reach: f64, n: usize) -> Vec<[f64; 2]> {
        let [p, e, turn] = self.newton();
        let alpha = 2.0 / self.r - self.speed * self.speed;
        let q = p / (1.0 + e);
        let out = |s: f64| {
            let half = stumpff(0.25 * alpha * s * s);
            0.5 * s * s * half * half // C(z) = S(z/4)²/2
        };
        // once round, or as far as asked for
        let whole = if alpha > 0.0 {
            PI / sqrt(alpha)
        } else {
            f64::INFINITY
        };
        let (mut low, mut high) = (0.0, whole.min(1.0 + 2.0 * reach));
        if q + e * out(high) > reach {
            for _ in 0..80 {
                let s = 0.5 * (low + high);
                if q + e * out(s) > reach {
                    high = s;
                } else {
                    low = s;
                }
            }
            high = low;
        }
        let (c, d) = (cos(turn), sin(turn));
        (0..n)
            .map(|i| {
                let s = high * (2.0 * i as f64 / (n.max(2) - 1) as f64 - 1.0);
                let (x, y) = (q - out(s), sqrt(p) * s * stumpff(alpha * s * s));
                [c * x - d * y, d * x + c * y]
            })
            .collect()
    }
}

/// `sin√z/√z`, which below 0 is `sinh√−z/√−z`.
fn stumpff(z: f64) -> f64 {
    if z.abs() < 1e-3 {
        1.0 - z / 6.0 * (1.0 - z / 20.0 * (1.0 - z / 42.0))
    } else if z > 0.0 {
        sin(sqrt(z)) / sqrt(z)
    } else {
        libm::sinh(sqrt(-z)) / sqrt(-z)
    }
}

/// The energy at which a body of angular momentum `l` would stand still at `r` for a moment: it cannot be where this is
/// above its own energy.
pub fn barrier(a: f64, l: f64, r: f64) -> f64 {
    let k = KerrNewman::kerr(1.0, a);
    if !(r > k.horizons().0) {
        return f64::NAN;
    }
    let x = [0.0, r, FRAC_PI_2, 0.0];
    -complete_momentum(&k, &x, &[0.0, 0.0, 0.0, l], 0, 1.0, -1.0)[0]
}

/// Speed of the circular orbit at `r`, as the observer of a [`Throw`] measures it. Not a number where there is none.
pub fn circular_speed(a: f64, r: f64, with: bool) -> f64 {
    let k = KerrNewman::kerr(1.0, a);
    if !(r > k.photon_orbit_kerr(with)) {
        return f64::NAN;
    }
    let (_, l) = circular::energy_momentum(&k, r, with);
    let x = [0.0, r, FRAC_PI_2, 0.0];
    let w = l.abs() / sqrt(k.components(&x)[3][3]);
    w / sqrt(1.0 + w * w)
}

/// `[horizon, inner horizon, photon orbit with the spin, against it, innermost stable orbit with it, against it, edge of
/// the ergoregion]`, for `a ≥ 0`.
pub fn places(a: f64) -> [f64; 7] {
    let k = KerrNewman::kerr(1.0, a);
    let (rp, rm) = k.horizons();
    [
        rp,
        rm,
        k.photon_orbit_kerr(true),
        k.photon_orbit_kerr(false),
        k.isco_kerr(true),
        k.isco_kerr(false),
        k.ergosurface(FRAC_PI_2),
    ]
}

/// The advance that Einstein found for a slow, wide orbit, `6π/p`, `p` being the harmonic mean of the turning points.
pub fn slow_advance(near: f64, far: f64) -> f64 {
    let p = 2.0 * near * far / (near + far);
    6.0 * PI / p
}
