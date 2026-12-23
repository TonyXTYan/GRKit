//! Where a back-traced pixel ray crosses the equatorial plane, for drawing a thin disc, in closed form.
//!
//! The ray is the one `trace` follows (same constants `λ = L/E`, `η = Q/E²`, same Mino time `τ`). Equatorial
//! crossings are the zeros of `u = cos θ = √u₊ cn(ψ₀ + s κ τ | m)`, i.e. `ψ = (2j + 1) K`, so the crossing times are
//! evenly spaced, `τₙ = τ₀ + 2nK/κ`, with no integration. Vortical rays (`η < 0`) never cross. The radius at a
//! crossing inverts the radial Mino time: on each leg of the path `G(r) = ∫_r^∞ dr/√R` (Carlson's `R_F`, as in
//! `trace`) is monotone, and inverts in closed form: `r` is a rational function of `sn²` or `cn` (`Radial::radius`).
//! One Newton step in `x = 1/r` (`dG/dx = r²/√R`) takes off the rounding of the elliptic functions. Rays that fall into the hole are followed down to the outer horizon, so the disc is drawn in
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

    /// Solve `G(r) = target` for `r ∈ [rl, rh]` (`G` decreasing): the closed form, then Newton in `x = 1/r`, kept
    /// inside a bisection bracket.
    ///
    /// A step `d` leaves the error `½ |G''/G'| d²`, with `G''/G' = ½ r² R'/R − 2r` in `x`, and in the next order no
    /// more than about `r⁴ d³ Σ 1/|r − rᵢ|²`, which is what is left at a dip of `R`. Once both are below the rounding of
    /// `x` the step is the last. The first one usually is.
    ///
    /// The closed form loses digits where two roots of `R` nearly meet (rays that wind round a photon orbit). `G'`
    /// peaks there, and Newton alone can bounce between two points on either side of the root while the bracket closes
    /// on those points and not on the root: after 60 steps the bracket that is left is bisected.
    fn solve(&self, target: f64, rl: f64, rh: f64) -> f64 {
        if target <= 0.0 {
            return rh;
        }
        let (mut xl, mut xh) = (if rh.is_finite() { 1.0 / rh } else { 0.0 }, 1.0 / rl);
        let mut x = 1.0 / self.rad.radius(target);
        if x.is_nan() {
            // G ≈ 1/r at large r
            x = target;
        }
        if x <= xl || x >= xh {
            // at an end to rounding, or lost
            let end = if x <= xl { xl } else { xh };
            x = if (x - end).abs() <= 1e-9 * end {
                end
            } else {
                0.5 * (xl + xh)
            };
        }
        for _ in 0..60 {
            let r = 1.0 / x;
            let f = self.rad.mino(r) - target;
            if f > 0.0 {
                xh = x;
            } else {
                xl = x;
            }
            let (sq, dln, sum) = self.rad.sqrt_r(r);
            let d = f * sq / (r * r);
            // a turning point has no slope: only a value at rounding counts there
            let real = sq > 0.0 || f.abs() <= 4.0 * f64::EPSILON * target;
            let dr = r * r * d;
            let left = ((0.25 * dln - 1.0 / r).abs() + dr.abs() * sum) * dr * d;
            // before the bracket is looked at: at the root itself the step rounds onto the end of it
            if real && (d.abs() <= 1e-15 * x || left.abs() <= 1e-16 * x) {
                return 1.0 / (x - d).clamp(xl, xh);
            }
            let mut xn = x - d;
            if !(xn > xl && xn < xh) {
                xn = 0.5 * (xl + xh);
            }
            if xh - xl <= 1e-15 * xh {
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

#[cfg(test)]
mod tests {
    use super::super::roots::Roots;
    use super::*;

    /// The radius against plain bisection of the Mino time, for random rays from every kind of root set, half of them
    /// aimed at the edge of the shadow, where the closed form is at its worst.
    #[test]
    fn radius_by_the_closed_form_and_by_bisection() {
        let mut seed = 5u64;
        let mut u = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let (mut n, mut worst, mut alone, mut kinds) = (0, 0.0_f64, 0.0_f64, [0; 3]);
        while n < 20_000 {
            let a = if u() < 0.3 {
                1.0 - libm::pow(10.0, -6.0 * u())
            } else {
                u()
            };
            let hole = Hole::new(a);
            let ro = 4.5 * libm::pow(10.0, 3.0 * u());
            let st = Station::new(&hole, ro, 0.02 + 3.1 * u());
            let sc = 3.0 * libm::pow(10.0, -1.7 * u()) * 2.0 / (0.1 * ro).max(1.0);
            let mut d = [-1.0, sc * (u() - 0.5), sc * (u() - 0.5)];
            if u() < 0.5 {
                // bisect along the screen between a ray that falls in and one that does not
                let (mut l, mut h) = (0.0, 12.0 / ro);
                let (c, s) = (d[1], d[2]);
                let q = (c * c + s * s).sqrt();
                let steps = (50.0 * u()) as u32;
                for _ in 0..steps {
                    let t = 0.5 * (l + h);
                    d = [-1.0, c / q * t, s / q * t];
                    match Path::new(&hole, &st, unit(d)) {
                        Some(p) if p.escapes => h = t,
                        _ => l = t,
                    }
                }
            }
            let Some(p) = Path::new(&hole, &st, unit(d)) else {
                continue;
            };
            let (target, rl, rh) = match p.legs {
                Legs::Turn { lo, t_turn } => (p.m_ro + t_turn * u(), lo, ro),
                _ => (p.m_ro + p.total * u(), p.rp, ro),
            };
            if !target.is_finite() {
                continue;
            }
            let (mut xl, mut xh) = (1.0 / rh, 1.0 / rl);
            for _ in 0..200 {
                let x = 0.5 * (xl + xh);
                if !(x > xl && x < xh) {
                    break;
                }
                if p.rad.mino(1.0 / x) > target {
                    xh = x;
                } else {
                    xl = x;
                }
            }
            let want = 2.0 / (xl + xh);
            // How far the Mino time itself strays from smooth near there: one rounding, or much more just inside a
            // photon orbit, where two roots almost meet. That moves the radius by √R times as much.
            let slope = 1.0 / p.rad.sqrt_r(want).0;
            let mut noise = f64::EPSILON * target;
            for k in -8..=8 {
                let r = want * (1.0 + 4e-15 * k as f64);
                noise = noise.max((p.rad.mino(r) - target + (r - want) * slope).abs());
            }
            let slip = f64::EPSILON + noise / slope / want;
            worst = worst.max((p.solve(target, rl, rh) / want - 1.0).abs() / slip);
            alone = alone.max((p.rad.radius(target) / want - 1.0).abs());
            kinds[match roots_of(&p) {
                Roots::Four(_) => 0,
                Roots::Two(..) => 1,
                Roots::None(..) => 2,
            }] += 1;
            n += 1;
        }
        println!("{kinds:?} rays; {worst:.1} roundings; closed form alone {alone:.1e}");
        assert!(worst < 20.0, "{worst} roundings");
        assert!(kinds.iter().all(|&k| k > 20), "{kinds:?}");
    }

    fn unit(d: [f64; 3]) -> [f64; 3] {
        let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        d.map(|x| x / n)
    }

    fn roots_of(p: &Path) -> Roots {
        // the constants are the ray's own; `a` comes back from the horizon, `r₊(2 − r₊) = a²`
        let a2 = p.rp * (2.0 - p.rp);
        let (lam, eta) = (p.lambda, p.eta);
        let la = lam * lam - 2.0 * lam * a2.sqrt() + a2;
        roots(a2 - eta - lam * lam, 2.0 * (eta + la), -a2 * eta)
    }
}
