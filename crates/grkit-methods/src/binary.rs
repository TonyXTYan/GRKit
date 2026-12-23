//! Two (or more) black holes by linear superposition of boosted Kerr–Schild metrics. Approximate.
//!
//! ## The metric
//!
//! One Kerr hole of mass `m` and spin `a` (along its rest frame's z axis), at rest at the origin, is in
//! Cartesian Kerr–Schild form `g = η + f l ⊗ l` with `η = diag(−1, 1, 1, 1)`,
//!
//! ```text
//!     f = 2 m r³/(r⁴ + a² z²),   l_μ = (1, (r x + a y)/(r² + a²), (r y − a x)/(r² + a²), z/r),
//! ```
//!
//! `r` the Kerr–Schild radius (`grkit_metric::KerrSchild`); `l` is null for η and for g. A hole moving with
//! constant velocity `v` is the same metric in a Lorentz-boosted frame: with `γ = 1/√(1 − v²)` and the event's
//! spatial separation from the hole at equal coordinate time, `Δ = x − z(t)`, its rest-frame position is
//! `X' = Δ + γ²/(γ+1) (v·Δ) v` (the rest-frame time does not enter, the metric being stationary), and the
//! covector transforms as `l_μ = Λ^ν_μ l'_ν`:
//!
//! ```text
//!     l_0 = γ (l'_0 − v·l'),   l_j = l'_j + γ²/(γ+1) (v·l') v_j − γ v_j l'_0,
//! ```
//!
//! with `f` evaluated at `X'`. This is an exact Kerr solution for constant `v` (tested: Ricci-flat).
//!
//! The superposition is `g = η + Σᵢ fᵢ lᵢ ⊗ lᵢ`. It is not a solution: Einstein's equations are linear in `f`
//! for one Kerr–Schild term but not for two, and each `lᵢ` is null for η, not for the other holes' metric. The
//! dropped cross terms are of order `(mⱼ/dᵢⱼ) × (hole i's own curvature)` near hole i, so the vacuum residual
//! measured as `ε = √|R_μν R^μν| / √|K|` should scale as `M/d` near either hole (measured in the tests and
//! `docs/methods.md`). For a hole on an accelerated worldline the boost uses the instantaneous velocity at
//! equal coordinate time ("instantaneously boosted"), which adds an error of the order of the acceleration
//! times the distance, `≈ M r/d²` for a Keplerian orbit; inferred, not separated from the rest in the tests.
//!
//! The orbit itself is prescribed, not evolved: [`Worldline::Inertial`] or [`Worldline::Circular`] (Kepler's
//! circle for the pair, `Ω = √(M/d³)`, no radiation reaction). Superposed boosted Kerr–Schild initial data:
//! Matzner, Huq & Shoemaker, Phys. Rev. D 59, 024015 (1999).

use crate::method::{Evaluation, Kind, Method, MethodInfo, Validity};
use grkit_metric::metric::{kretschmann, ricci, Metric, M4};
use grkit_metric::real::Real;

/// A hole's prescribed path, as a function of coordinate time t.
#[derive(Clone, Debug, PartialEq)]
pub enum Worldline {
    /// `z(t) = z0 + v t`.
    Inertial {
        /// Position at t = 0.
        z0: [f64; 3],
        /// Constant coordinate velocity, |v| < 1.
        v: [f64; 3],
    },
    /// A circle in the plane z = `centre[2]`: `z(t) = centre + R (cos(Ωt + φ₀), sin(Ωt + φ₀), 0)`.
    Circular {
        /// Centre of the circle.
        centre: [f64; 3],
        /// Radius R.
        radius: f64,
        /// Angular velocity Ω (coordinate time), anticlockwise seen from +z.
        omega: f64,
        /// Phase φ₀.
        phase: f64,
    },
    /// A tabulated planar orbit about the origin: `z(t) = f · r(t) (cos Φ(t), sin Φ(t), 0)`, e.g. a post-Newtonian
    /// inspiral; between samples, a natural cubic spline (C², so the geodesic integrator's step control sees no
    /// kinks at the samples), NaN outside the table. Build it with [`Worldline::table`].
    Table {
        /// Coordinate time samples.
        t: Vec<f64>,
        /// Separation r(t).
        r: Vec<f64>,
        /// Orbital phase Φ(t).
        phi: Vec<f64>,
        /// Spline second derivatives of r.
        r2: Vec<f64>,
        /// Spline second derivatives of Φ.
        phi2: Vec<f64>,
        /// Signed fraction of the separation: −m₂/M for hole 1, +m₁/M for hole 2.
        f: f64,
    },
}

impl Worldline {
    /// A tabulated orbit (see [`Worldline::Table`]). Samples whose time does not increase are dropped (an
    /// integrator's last step can repeat a time).
    pub fn table(t: Vec<f64>, r: Vec<f64>, phi: Vec<f64>, f: f64) -> Worldline {
        let keep: Vec<usize> = (0..t.len())
            .filter(|&k| k == 0 || t[k] > t[k - 1])
            .collect();
        let pick = |v: &[f64]| keep.iter().map(|&k| v[k]).collect::<Vec<f64>>();
        let (t, r, phi) = (pick(&t), pick(&r), pick(&phi));
        let r2 = spline_second_derivatives(&t, &r);
        let phi2 = spline_second_derivatives(&t, &phi);
        Worldline::Table {
            t,
            r,
            phi,
            r2,
            phi2,
            f,
        }
    }
}

/// Second derivatives of the natural cubic spline through `(x, y)` (tridiagonal solve).
pub fn spline_second_derivatives(x: &[f64], y: &[f64]) -> Vec<f64> {
    let n = x.len();
    let mut m = vec![0.0; n];
    if n < 3 {
        return m;
    }
    let mut c = vec![0.0; n];
    let mut d = vec![0.0; n];
    for i in 1..n - 1 {
        let (h0, h1) = (x[i] - x[i - 1], x[i + 1] - x[i]);
        let a = h0 / 6.0;
        let b = (h0 + h1) / 3.0;
        let cc = h1 / 6.0;
        let rhs = (y[i + 1] - y[i]) / h1 - (y[i] - y[i - 1]) / h0;
        let den = b - a * c[i - 1];
        c[i] = cc / den;
        d[i] = (rhs - a * d[i - 1]) / den;
    }
    for i in (1..n - 1).rev() {
        m[i] = d[i] - c[i] * m[i + 1];
    }
    m
}

/// The natural cubic spline at `x`, generic over the scalar (value and derivative); NaN outside the table.
pub fn spline_eval<T: Real>(xs: &[f64], ys: &[f64], m: &[f64], x: T) -> (T, T) {
    match locate(xs, x.val()) {
        Some(i) => spline_eval_at(xs, ys, m, x, i),
        None => (T::cst(f64::NAN), T::cst(f64::NAN)),
    }
}

/// The interval `i` of `xs` that holds `xv` (`xs[i] ≤ xv`, the last such `i`, at most `n − 2`), or `None` outside
/// the table. Equal to `xs.partition_point(|v| v ≤ xv)` clamped to `1..n` minus one, found from a guess that
/// assumes even spacing and corrected by stepping, so an evenly spaced table needs no binary search; an uneven one
/// falls back to it after a few steps.
pub fn locate(xs: &[f64], xv: f64) -> Option<usize> {
    let n = xs.len();
    if n < 2 || !(xv >= xs[0] && xv <= xs[n - 1]) {
        return None;
    }
    // c = number of samples ≤ xv, in 1..=n.
    let span = xs[n - 1] - xs[0];
    let guess = if span > 0.0 {
        ((xv - xs[0]) / span * (n - 1) as f64) as usize + 1
    } else {
        n
    };
    let mut c = guess.clamp(1, n);
    let mut steps = 0;
    loop {
        if c < n && xs[c] <= xv {
            c += 1;
        } else if xs[c - 1] > xv {
            c -= 1;
        } else {
            break;
        }
        steps += 1;
        if steps > 8 {
            c = xs.partition_point(|&v| v <= xv);
            break;
        }
    }
    Some(c.clamp(1, n - 1) - 1)
}

/// The spline on interval `i` (from [`locate`]).
#[inline]
pub fn spline_eval_at<T: Real>(xs: &[f64], ys: &[f64], m: &[f64], x: T, i: usize) -> (T, T) {
    let h = xs[i + 1] - xs[i];
    let a = (T::cst(xs[i + 1]) - x) * T::cst(1.0 / h);
    let b = T::cst(1.0) - a;
    let h26 = h * h / 6.0;
    let v = a * T::cst(ys[i])
        + b * T::cst(ys[i + 1])
        + (a * a * a - a) * T::cst(m[i] * h26)
        + (b * b * b - b) * T::cst(m[i + 1] * h26);
    let dv = T::cst((ys[i + 1] - ys[i]) / h)
        - (T::cst(3.0) * a * a - T::cst(1.0)) * T::cst(m[i] * h / 6.0)
        + (T::cst(3.0) * b * b - T::cst(1.0)) * T::cst(m[i + 1] * h / 6.0);
    (v, dv)
}

impl Worldline {
    /// Position and coordinate velocity at coordinate time `t`.
    pub fn state<T: Real>(&self, t: T) -> ([T; 3], [T; 3]) {
        match *self {
            Worldline::Table {
                t: ref ts,
                ref r,
                ref phi,
                ref r2,
                ref phi2,
                f,
            } => {
                // r and Φ share the time samples, so the interval is found once.
                let ((rr, dr), (p, dp)) = match locate(ts, t.val()) {
                    Some(i) => (
                        spline_eval_at(ts, r, r2, t, i),
                        spline_eval_at(ts, phi, phi2, t, i),
                    ),
                    None => {
                        let nan = (T::cst(f64::NAN), T::cst(f64::NAN));
                        (nan, nan)
                    }
                };
                let (s, c) = p.sin_cos();
                let ff = T::cst(f);
                (
                    [ff * rr * c, ff * rr * s, T::cst(0.0)],
                    [
                        ff * (dr * c - rr * s * dp),
                        ff * (dr * s + rr * c * dp),
                        T::cst(0.0),
                    ],
                )
            }
            Worldline::Inertial { z0, v } => {
                let p = [
                    T::cst(z0[0]) + T::cst(v[0]) * t,
                    T::cst(z0[1]) + T::cst(v[1]) * t,
                    T::cst(z0[2]) + T::cst(v[2]) * t,
                ];
                (p, [T::cst(v[0]), T::cst(v[1]), T::cst(v[2])])
            }
            Worldline::Circular {
                centre,
                radius,
                omega,
                phase,
            } => {
                let ph = T::cst(omega) * t + T::cst(phase);
                let (c, s) = (ph.cos(), ph.sin());
                let rr = T::cst(radius);
                let w = T::cst(radius * omega);
                (
                    [
                        T::cst(centre[0]) + rr * c,
                        T::cst(centre[1]) + rr * s,
                        T::cst(centre[2]),
                    ],
                    [-(w * s), w * c, T::cst(0.0)],
                )
            }
        }
    }
}

/// One hole: mass, spin (along its rest frame's z axis) and path.
#[derive(Clone, Debug, PartialEq)]
pub struct Hole {
    /// Mass m (a length).
    pub m: f64,
    /// Spin parameter a = J/m, |a| ≤ m, along the rest frame's +z.
    pub a: f64,
    /// Prescribed path.
    pub path: Worldline,
}

impl Hole {
    /// A hole at rest at `z0`.
    pub fn at_rest(m: f64, a: f64, z0: [f64; 3]) -> Self {
        Hole {
            m,
            a,
            path: Worldline::Inertial { z0, v: [0.0; 3] },
        }
    }

    /// The outer horizon's Kerr–Schild radius r₊ = m + √(m² − a²).
    pub fn horizon(&self) -> f64 {
        self.m + libm::sqrt((self.m - self.a) * (self.m + self.a))
    }

    /// This hole's Kerr–Schild term at event `x`: `(f, l_μ)` with `g = η + f l ⊗ l` for this hole alone.
    pub fn term<T: Real>(&self, x: &[T; 4]) -> (T, [T; 4]) {
        let (z, v) = self.path.state(x[0]);
        let d = [x[1] - z[0], x[2] - z[1], x[3] - z[2]];
        let v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        let g = T::cst(1.0) / (T::cst(1.0) - v2).sqrt();
        let k = g * g / (g + T::cst(1.0));
        let vd = v[0] * d[0] + v[1] * d[1] + v[2] * d[2];
        let kv = k * vd;
        let xp = [d[0] + kv * v[0], d[1] + kv * v[1], d[2] + kv * v[2]];
        // Kerr–Schild in the rest frame, in grkit_metric::KerrSchild's operation order.
        let a = T::cst(self.a);
        let a2 = T::cst(self.a * self.a);
        let rho2 = xp[0] * xp[0] + xp[1] * xp[1] + xp[2] * xp[2];
        let dd = rho2 - a2;
        let r2 = T::cst(0.5) * (dd + (dd * dd + T::cst(4.0) * a2 * xp[2] * xp[2]).sqrt());
        let r = r2.sqrt();
        let ra = r * r + a * a;
        let ls = [
            (r * xp[0] + a * xp[1]) / ra,
            (r * xp[1] - a * xp[0]) / ra,
            xp[2] / r,
        ];
        let w = T::cst(2.0 * self.m) * r;
        let f = r * r * w / (r * r * r * r + a * a * xp[2] * xp[2]);
        // Boost the covector (l'_0 = 1).
        let vl = v[0] * ls[0] + v[1] * ls[1] + v[2] * ls[2];
        let kvl = k * vl;
        let l = [
            g * (T::cst(1.0) - vl),
            ls[0] + kvl * v[0] - g * v[0],
            ls[1] + kvl * v[1] - g * v[1],
            ls[2] + kvl * v[2] - g * v[2],
        ];
        (f, l)
    }
}

/// Linear superposition of boosted Kerr–Schild holes in Cartesian coordinates (t, x, y, z). See the module docs.
#[derive(Clone, Debug, PartialEq)]
pub struct SuperposedKerrSchild {
    /// The holes.
    pub holes: Vec<Hole>,
    /// Smallest separation, in units of the total mass, that the domain allows (default 10).
    pub min_separation: f64,
}

/// Bound on the vacuum residual's coefficient: `ε ≤ RESIDUAL_C · M/d` at the tested points, M the total mass
/// (measured largest: about 1.6 at the midpoint of an equal-mass pair; `tests/binary.rs`). Fitted, not derived.
pub const RESIDUAL_C: f64 = 2.0;

impl SuperposedKerrSchild {
    /// The given holes, domain separation ≥ 10 M.
    pub fn new(holes: Vec<Hole>) -> Self {
        SuperposedKerrSchild {
            holes,
            min_separation: 10.0,
        }
    }

    /// Two holes at rest on the x axis, `separation` apart, centre of mass at the origin. Not a physical
    /// configuration over time (they would fall together); a frozen snapshot.
    pub fn static_pair(m1: f64, a1: f64, m2: f64, a2: f64, separation: f64) -> Self {
        let mt = m1 + m2;
        Self::new(vec![
            Hole::at_rest(m1, a1, [-separation * m2 / mt, 0.0, 0.0]),
            Hole::at_rest(m2, a2, [separation * m1 / mt, 0.0, 0.0]),
        ])
    }

    /// Two holes on Kepler's circular orbit in the z = 0 plane, `separation` apart, centre of mass at the origin,
    /// `Ω = √(M/d³)`, spins along +z. Newtonian dynamics: no post-Newtonian corrections, no inspiral.
    pub fn kepler_pair(m1: f64, a1: f64, m2: f64, a2: f64, separation: f64, phase: f64) -> Self {
        let mt = m1 + m2;
        let omega = libm::sqrt(mt / (separation * separation * separation));
        let circ = |radius: f64, phase: f64| Worldline::Circular {
            centre: [0.0; 3],
            radius,
            omega,
            phase,
        };
        Self::new(vec![
            Hole {
                m: m1,
                a: a1,
                path: circ(separation * m2 / mt, phase + core::f64::consts::PI),
            },
            Hole {
                m: m2,
                a: a2,
                path: circ(separation * m1 / mt, phase),
            },
        ])
    }

    /// Two holes on a post-Newtonian inspiral (`crate::pn`): separation `model.separation(x)` (harmonic
    /// coordinates, 2PN) and phase Φ from the integrated orbit, time shifted by `t_shift` (metric time = orbit time +
    /// t_shift); spins along +z. The orbit table ends where the PN integration ended.
    pub fn pn_pair(model: &crate::pn::TaylorT4, orbit: &crate::pn::Inspiral, t_shift: f64) -> Self {
        let mt = model.m1 + model.m2;
        let t: Vec<f64> = orbit.t.iter().map(|v| v + t_shift).collect();
        let r: Vec<f64> = orbit.x.iter().map(|&x| model.separation(x)).collect();
        let table = |f: f64| Worldline::table(t.clone(), r.clone(), orbit.phi.clone(), f);
        Self::new(vec![
            Hole {
                m: model.m1,
                a: model.chi1 * model.m1,
                path: table(-model.m2 / mt),
            },
            Hole {
                m: model.m2,
                a: model.chi2 * model.m2,
                path: table(model.m1 / mt),
            },
        ])
    }

    /// Total mass.
    pub fn total_mass(&self) -> f64 {
        self.holes.iter().map(|h| h.m).sum()
    }

    /// Smallest coordinate distance between two holes at coordinate time `t`.
    pub fn separation(&self, t: f64) -> f64 {
        let mut best = f64::INFINITY;
        for i in 0..self.holes.len() {
            for j in i + 1..self.holes.len() {
                let (zi, _) = self.holes[i].path.state(t);
                let (zj, _) = self.holes[j].path.state(t);
                let d = libm::sqrt(
                    (zi[0] - zj[0]) * (zi[0] - zj[0])
                        + (zi[1] - zj[1]) * (zi[1] - zj[1])
                        + (zi[2] - zj[2]) * (zi[2] - zj[2]),
                );
                best = best.min(d);
            }
        }
        best
    }

    /// Whether the configuration at time `t` is inside the domain, with predicted residual `RESIDUAL_C · M/d`.
    pub fn validity(&self, t: f64) -> Validity {
        let mt = self.total_mass();
        let d = self.separation(t);
        if self.holes.len() < 2 {
            return Validity::Inside {
                predicted_error: 0.0,
            };
        }
        if d >= self.min_separation * mt {
            Validity::Inside {
                predicted_error: RESIDUAL_C * mt / d,
            }
        } else {
            Validity::Outside {
                reason: "holes closer than the minimum separation",
            }
        }
    }

    /// True if `x` is within the outer horizon radius (coordinate distance) of a hole: a ray stopped there is
    /// captured.
    pub fn inside_a_hole(&self, x: &[f64; 4]) -> bool {
        self.holes.iter().any(|h| {
            let (z, _) = h.path.state(x[0]);
            let d2 = (x[1] - z[0]) * (x[1] - z[0])
                + (x[2] - z[1]) * (x[2] - z[1])
                + (x[3] - z[2]) * (x[3] - z[2]);
            d2 < h.horizon() * h.horizon()
        })
    }
}

impl Metric for SuperposedKerrSchild {
    const COORDS: [&'static str; 4] = ["t", "x", "y", "z"];
    const CHART: &'static str = "superposed boosted Kerr-Schild (Cartesian)";

    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        let mut g = [[T::cst(0.0); 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                let eta = if i != j {
                    0.0
                } else if i == 0 {
                    -1.0
                } else {
                    1.0
                };
                g[i][j] = T::cst(eta);
            }
        }
        for h in &self.holes {
            let (f, l) = h.term(x);
            for i in 0..4 {
                for j in 0..4 {
                    g[i][j] = g[i][j] + f * l[i] * l[j];
                }
            }
        }
        g
    }
}

impl Method for SuperposedKerrSchild {
    fn info(&self) -> MethodInfo {
        let mut params = vec![
            ("total_mass", self.total_mass()),
            ("separation_t0", self.separation(0.0)),
            ("min_separation", self.min_separation),
        ];
        for (k, h) in self.holes.iter().enumerate().take(4) {
            let names = [("m1", "a1"), ("m2", "a2"), ("m3", "a3"), ("m4", "a4")];
            params.push((names[k].0, h.m));
            params.push((names[k].1, h.a));
        }
        MethodInfo {
            id: "superposed-kerr-schild",
            name: "Superposed boosted Kerr-Schild holes",
            kind: Kind::Approximate,
            model: "g = η + Σ f_i l_i l_i, each hole exact Kerr in its instantaneous rest frame; orbit prescribed (inertial or Newtonian circle)",
            evaluation: Evaluation::Integration,
            domain: "separation ≥ min_separation × total mass (default 10); illustrative inside that",
            error: "vacuum residual √|R_μν R^μν|/√K ∝ M/d near the holes (measured); ray-bend difference from exact Kerr falls with d (measured, docs/methods.md)",
            reference: "Kerr & Schild 1965; Matzner, Huq & Shoemaker, PRD 59 024015 (1999)",
            params,
            source: None,
        }
    }
}

/// Dimensionless vacuum residual `√|R_μν R^μν| / √|R_αβγδ R^αβγδ|` at `x`: zero for any vacuum solution, so a
/// coordinate-invariant measure of how far a metric is from solving Einstein's vacuum equations there, relative to
/// its own curvature.
pub fn vacuum_residual<M: Metric>(m: &M, x: &[f64; 4]) -> f64 {
    let rc = ricci(m, x);
    let gi: M4<f64> = m.inverse_components(x);
    // R^μν = g^μα g^νβ R_αβ, then R_μν R^μν.
    let mut s = 0.0;
    for mu in 0..4 {
        for nu in 0..4 {
            let mut up = 0.0;
            for a in 0..4 {
                for b in 0..4 {
                    up += gi[mu][a] * gi[nu][b] * rc[a][b];
                }
            }
            s += rc[mu][nu] * up;
        }
    }
    libm::sqrt(s.abs()) / libm::sqrt(kretschmann(m, x).abs())
}
