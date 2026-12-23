//! Where a back-traced pixel ray crosses the equatorial plane, for drawing a thin disc, in closed form.
//!
//! The ray is the one `trace` follows (same constants `λ = L/E`, `η = Q/E²`, same Mino time `τ`). Equatorial
//! crossings are the zeros of `u = cos θ = √u₊ cn(ψ₀ + s κ τ | m)`, i.e. `ψ = (2j + 1) K`, so the crossing times are
//! evenly spaced, `τₙ = τ₀ + 2nK/κ`, with no integration. Vortical rays (`η < 0`) never cross. The radius at a
//! crossing inverts the radial Mino time: on each leg of the path `G(r) = ∫_r^∞ dr/√R` (Carlson's `R_F`, as in
//! `trace`) is monotone, and `G(r) = target` is solved by Newton's method in `x = 1/r` with a bisection bracket
//! (`dG/dx = r²/√R`). Rays that fall into the hole are followed down to the outer horizon, so the disc is drawn in
//! front of the shadow as well.
//!
//! Supported for cameras outside the photon region (`r > 4`, where `trace`'s classification of a ray as escaping,
//! turning or captured is complete); `Path::new` returns `None` otherwise or for a ray in the equatorial plane.
//! Checked against GRKit's independent Kerr integrator (`grkit-metric`) in `tests/kerr_disc.rs`.

use super::ell::Jac;
use super::ray::{Hole, Radial, Station};
use super::roots::roots;

/// How the ray's radius varies along it.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Legs {
    /// straight out from the camera
    Out,
    /// in to the turning point `lo`, reached at Mino time `t_turn`, then out
    Turn { lo: f64, t_turn: f64 },
    /// in to the outer horizon
    Captured,
}

/// One pixel ray's path with its equatorial crossings.
pub struct Path {
    /// `λ = L/E` of the photon arriving at the camera
    pub lambda: f64,
    /// `η = Q/E²`
    pub eta: f64,
    /// Mino time from the camera to infinity (escaping) or to the outer horizon (captured)
    pub total: f64,
    /// whether it reaches infinity
    pub escapes: bool,
    rad: Radial,
    coef: [f64; 3],
    ro: f64,
    rp: f64,
    m_ro: f64,
    legs: Legs,
    // polar: u = √u₊ cn(ψ₀ + s κ τ)
    sq_up: f64,
    psi0: f64,
    s_th: f64,
    kap: f64,
    jac: Option<Jac>,
}

impl Path {
    /// The path of the back ray leaving `st` along `d` (unit, ZAMO components `(d_r, d_θ, d_φ)`).
    pub fn new(hole: &Hole, st: &Station, d: [f64; 3]) -> Option<Path> {
        let a = hole.a;
        if st.r <= 4.0 {
            return None;
        }
        // constants per unit local energy, as in `trace`
        let e = st.alpha - st.omega * st.varpi * d[2];
        if e.is_nan() || e <= 0.0 {
            return None;
        }
        let lam = -st.varpi * d[2] / e;
        let qth = -st.sig.sqrt() * d[1] / e;
        let eta = qth * qth + st.u * st.u * (lam * lam / (st.s * st.s) - a * a);

        // ---- radial ----
        let ca = a * a - eta - lam * lam;
        let cb = 2.0 * (eta + (lam - a) * (lam - a));
        let cc = -a * a * eta;
        let rad = Radial::new(roots(ca, cb, cc));
        let ro = st.r;
        let tol_r = 1e-12 * ro;
        let rmax = rad.rmax();
        let m_ro = rad.mino(ro);
        let (legs, total, escapes) = if d[0] >= 0.0 {
            match rmax {
                Some(x) if x > ro + tol_r => return None,
                _ => (Legs::Out, m_ro, true),
            }
        } else {
            match rmax {
                Some(x) if x > hole.rp && x <= ro + tol_r => {
                    let lo = x.min(ro);
                    let m_lo = rad.mino(lo);
                    (
                        Legs::Turn {
                            lo,
                            t_turn: m_lo - m_ro,
                        },
                        2.0 * m_lo - m_ro,
                        true,
                    )
                }
                Some(x) if x > ro + tol_r => return None,
                _ => (Legs::Captured, rad.mino(hole.rp) - m_ro, false),
            }
        };

        // ---- polar (non-vortical branch of `trace`) ----
        let s_th = if d[1] >= 0.0 { 1.0 } else { -1.0 };
        let uo = st.u;
        let ssum = eta + lam * lam - a * a;
        let disc = (ssum * ssum + 4.0 * a * a * eta).max(0.0);
        let sd = disc.sqrt();
        let vortical = a != 0.0 && (eta < 0.0 || (eta == 0.0 && ssum < 0.0));
        let (sq_up, psi0, kap, jac) = if vortical {
            (0.0, 0.0, 0.0, None)
        } else {
            let (xp, xm) = if ssum >= 0.0 {
                let xm = -0.5 * (ssum + sd);
                (if xm != 0.0 { -a * a * eta / xm } else { 0.0 }, xm)
            } else {
                let xp = 0.5 * (-ssum + sd);
                (xp, -a * a * eta / xp)
            };
            let xm = xm.min(-1e-300);
            let up = (-eta / xm).clamp(0.0, 1.0);
            if up == 0.0 {
                return None; // in the equatorial plane
            }
            let span = xp - xm;
            let (m, mc, kap) = (xp / span, -xm / span, span.sqrt());
            let jac = Jac::new(m, mc);
            let gap = (st.s * st.s * qth * qth / (a * a * uo * uo - xm)).max(0.0);
            let psi0 = jac.f(libm::atan2(gap.sqrt(), uo));
            (up.sqrt(), psi0, kap, Some(jac))
        };
        Some(Path {
            lambda: lam,
            eta,
            total,
            escapes,
            rad,
            coef: [ca, cb, cc],
            ro,
            rp: hole.rp,
            m_ro,
            legs,
            sq_up,
            psi0,
            s_th,
            kap,
            jac,
        })
    }

    /// `cos θ` at Mino time `tau` (for the tests).
    pub fn u_at(&self, tau: f64) -> f64 {
        match &self.jac {
            Some(j) => self.sq_up * j.sncndn(self.psi0 + self.s_th * self.kap * tau).1,
            None => f64::NAN,
        }
    }

    /// Mino time of the `n`-th equatorial crossing (`n = 0` first) if it comes before the path ends.
    pub fn crossing(&self, n: u32) -> Option<f64> {
        let j = self.jac.as_ref()?;
        let k = j.k;
        let q = (self.psi0 - k) / (2.0 * k);
        let t0 = if self.s_th > 0.0 {
            let j0 = libm::floor(q) + 1.0;
            (k * (2.0 * j0 + 1.0) - self.psi0) / self.kap
        } else {
            let j0 = libm::ceil(q) - 1.0;
            (self.psi0 - k * (2.0 * j0 + 1.0)) / self.kap
        };
        let t = t0 + n as f64 * 2.0 * k / self.kap;
        (t < self.total).then_some(t)
    }

    /// BL radius at Mino time `tau` (`0 ≤ tau < total`).
    pub fn r_at(&self, tau: f64) -> f64 {
        match self.legs {
            Legs::Out => self.solve(self.m_ro - tau, self.ro, f64::INFINITY),
            Legs::Captured => self.solve(self.m_ro + tau, self.rp, self.ro),
            Legs::Turn { lo, t_turn } => {
                if tau <= t_turn {
                    self.solve(self.m_ro + tau, lo, self.ro)
                } else {
                    self.solve(self.total - tau, lo, f64::INFINITY)
                }
            }
        }
    }

    fn big_r(&self, r: f64) -> f64 {
        let [ca, cb, cc] = self.coef;
        ((r * r + ca) * r + cb) * r + cc
    }

    /// Solve `G(r) = target` for `r ∈ [rl, rh]` (`G` decreasing): Newton in `x = 1/r`, kept inside a bisection
    /// bracket.
    ///
    /// The slope `dG/dx = r²/√R` peaks where `R` dips (near the photon orbits) and is unbounded at a turning
    /// point, so for a few rays Newton bounces between two points on either side of the root while the bracket
    /// closes on those points and not on the root. After 200 steps the bracket that is left is bisected.
    fn solve(&self, target: f64, rl: f64, rh: f64) -> f64 {
        if target <= 0.0 {
            return rh;
        }
        let (mut xl, mut xh) = (if rh.is_finite() { 1.0 / rh } else { 0.0 }, 1.0 / rl);
        // a first guess from G ≈ 1/r at large r, inside the bracket
        let mut x = target.clamp(xl, xh);
        if x <= xl || x >= xh {
            x = 0.5 * (xl + xh);
        }
        for _ in 0..200 {
            let r = 1.0 / x;
            let f = self.rad.mino(r) - target;
            if f > 0.0 {
                xh = x;
            } else {
                xl = x;
            }
            let br = self.big_r(r);
            let mut xn = if br > 0.0 {
                x - f * br.sqrt() / (r * r)
            } else {
                f64::NAN
            };
            if !(xn > xl && xn < xh) {
                xn = 0.5 * (xl + xh);
            }
            if (xn - x).abs() <= 1e-15 * x || xh - xl <= 1e-15 * xh {
                return 1.0 / xn;
            }
            x = xn;
        }
        // Still bouncing: G - target changes sign across [xl, xh] at every step, so halving closes on the root.
        loop {
            x = 0.5 * (xl + xh);
            // the first two only when xl and xh are neighbouring floats (or not finite), which has no midpoint
            if !(x > xl && x < xh) || xh - xl <= 1e-15 * xh {
                return 1.0 / x;
            }
            if self.rad.mino(1.0 / x) > target {
                xh = x;
            } else {
                xl = x;
            }
        }
    }

    /// The first crossing (at most `max_n + 1` of them) whose radius lies in `[r_in, r_out]`: `(n, r)`.
    pub fn disc_hit(&self, r_in: f64, r_out: f64, max_n: u32) -> Option<(u32, f64)> {
        for n in 0..=max_n {
            let t = self.crossing(n)?;
            let r = self.r_at(t);
            if r >= r_in && r <= r_out {
                return Some((n, r));
            }
        }
        None
    }
}
