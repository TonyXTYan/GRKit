//! Post-Newtonian inspiral of two black holes on quasi-circular orbits: TaylorT4. Approximate.
//!
//! With `x = (MΩ)^{2/3}` (Ω the orbital frequency, M = m₁ + m₂, ν = m₁m₂/M²), energy balance re-expanded to
//! consistent order (TaylorT4) gives
//!
//! ```text
//!     dx/dt = (64/5)(ν/M) x⁵ Σₖ aₖ x^{k/2},     dΦ/dt = x^{3/2}/M,
//! ```
//!
//! with the coefficients of Santamaría et al., PRD 82, 064016 (2010), eq. (A3) (arXiv:1005.3306): non-spinning
//! terms complete through 3.5PN (k = 7; they agree with Buonanno et al., PRD 80, 084043 (2009), eq. 3.6), and
//! aligned spins `χ₁, χ₂` (along the orbital angular momentum) through 2.5PN: leading and next-to-leading
//! spin–orbit (k = 3, 5) and leading spin–spin (k = 4). The spin parts of a₆ and a₇ are incomplete in the theory
//! and are left out here; that is a stated truncation, not an oversight.
//!
//! **One departure from (A3).** a₄ also holds `(1/16) Σᵢ (mᵢ/M)² χᵢ²`, the flux that each spin radiates by
//! itself, at the same 2PN order as the other spin–spin terms: `σ_SS-self` of Mikóczi, Vasúth and Gergely, PRD 71,
//! 124043 (2005), eq. 9c (arXiv:astro-ph/0504538), `(1/96) Σ (Sᵢ/(mᵢ M))² (6 + sin²κᵢ)` with the spins aligned
//! (κᵢ = 0). (A3) leaves it out. SymPy and Wolfram get the same term by re-expanding the binding energy and the flux.
//!
//! The orbit's harmonic-coordinate separation is `r = M/γ` with `γ = x[1 + (1 − ν/3)x + (1 − 65ν/12)x²]`
//! (Blanchet, Living Rev. Relativ. 17, 2 (2014), eq. 376, through 2PN; the 3PN term depends on a gauge constant).
//! The holes sit at `∓(m₂, m₁)/M · r (cos Φ, sin Φ, 0)` about the centre of mass. TaylorT4 is integrated by
//! Dormand–Prince to `x_end` (by default 1/6, the test-mass ISCO, beyond which PN is not trusted).

use crate::method::{Evaluation, Kind, Method, MethodInfo};
use core::f64::consts::PI;
use grkit_metric::ode::{integrate, Options, Stop};

const EULER_GAMMA: f64 = 0.577_215_664_901_532_9;

/// TaylorT4 for aligned spins.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TaylorT4 {
    /// Mass of hole 1.
    pub m1: f64,
    /// Mass of hole 2.
    pub m2: f64,
    /// Dimensionless spin of hole 1 along the orbital angular momentum.
    pub chi1: f64,
    /// See `chi1`.
    pub chi2: f64,
    /// Highest k kept (twice the PN order), 0..=7.
    pub order: u32,
}

/// An integrated inspiral: coordinate time, x and orbital phase.
#[derive(Clone, Debug, PartialEq)]
pub struct Inspiral {
    /// Time (M).
    pub t: Vec<f64>,
    /// x = (MΩ)^{2/3}.
    pub x: Vec<f64>,
    /// Orbital phase Φ.
    pub phi: Vec<f64>,
}

impl TaylorT4 {
    /// The coefficients a₀ … a₇ at `x` (a₆ holds a log of x).
    pub fn coefficients(&self, x: f64) -> [f64; 8] {
        let mt = self.m1 + self.m2;
        let eta = self.m1 * self.m2 / (mt * mt);
        let (c1, c2) = (self.chi1, self.chi2);
        let (x1c1, x2c2) = (c1 * self.m1 / mt, c2 * self.m2 / mt);
        let chi = x1c1 + x2c2;
        let cs = c1 + c2;
        let cc = c1 * c2;
        let (e2, e3) = (eta * eta, eta * eta * eta);
        let pi2 = PI * PI;
        [
            1.0,
            0.0,
            -743.0 / 336.0 - 11.0 * eta / 4.0,
            4.0 * PI - 113.0 / 12.0 * chi + 19.0 * eta / 6.0 * cs,
            34103.0 / 18144.0
                + 5.0 * chi * chi
                + eta * (13661.0 / 2016.0 - cc / 8.0)
                + 59.0 * e2 / 18.0
                + (x1c1 * x1c1 + x2c2 * x2c2) / 16.0,
            -PI * (4159.0 / 672.0 + 189.0 * eta / 8.0)
                - chi * (31571.0 / 1008.0 - 1165.0 * eta / 24.0)
                + cs * (21863.0 * eta / 1008.0 - 79.0 * e2 / 6.0)
                - 0.75 * chi * chi * chi
                + 9.0 * eta / 4.0 * chi * cc,
            16447322263.0 / 139708800.0 - 1712.0 / 105.0 * EULER_GAMMA + 16.0 * pi2 / 3.0
                - 856.0 / 105.0 * libm::log(16.0 * x)
                + eta * (451.0 * pi2 / 48.0 - 56198689.0 / 217728.0)
                + 541.0 * e2 / 896.0
                - 5605.0 * e3 / 2592.0,
            -PI * (4415.0 / 4032.0 - 358675.0 * eta / 6048.0 - 91495.0 * e2 / 1512.0),
        ]
    }

    /// dx/dt.
    pub fn xdot(&self, x: f64) -> f64 {
        let mt = self.m1 + self.m2;
        let eta = self.m1 * self.m2 / (mt * mt);
        let a = self.coefficients(x);
        let sx = libm::sqrt(x);
        let mut s = 0.0;
        let mut p = 1.0;
        for (k, ak) in a.iter().enumerate() {
            if k as u32 <= self.order {
                s += ak * p;
            }
            p *= sx;
        }
        64.0 / 5.0 * eta / mt * x.powi(5) * s
    }

    /// Harmonic-coordinate separation at `x`, through 2PN.
    pub fn separation(&self, x: f64) -> f64 {
        let mt = self.m1 + self.m2;
        let nu = self.m1 * self.m2 / (mt * mt);
        let g = x * (1.0 + (1.0 - nu / 3.0) * x + (1.0 - 65.0 * nu / 12.0) * x * x);
        mt / g
    }

    /// Integrate from `(t0, x0, φ0)` until `x = x_end` (or `t_end`), recording every accepted step.
    pub fn evolve(&self, t0: f64, x0: f64, phi0: f64, x_end: f64, t_end: f64) -> Inspiral {
        let mt = self.m1 + self.m2;
        let mut out = Inspiral {
            t: vec![t0],
            x: vec![x0],
            phi: vec![phi0],
        };
        let opts = Options {
            rtol: 1e-12,
            atol: 1e-14,
            h0: 1.0,
            h_max: 2.0,
            max_steps: 10_000_000,
        };
        // y = [t, x, φ] against τ = t − t0 (the parameter is the time itself).
        let res = integrate(
            |y: &[f64; 3]| [1.0, self.xdot(y[1]), y[1] * libm::sqrt(y[1]) / mt],
            [t0, x0, phi0],
            t_end - t0,
            opts,
            |y| if y[1] >= x_end { Some(1) } else { None },
            |_, y| {
                out.t.push(y[0]);
                out.x.push(y[1]);
                out.phi.push(y[2]);
            },
        );
        debug_assert!(res.stop != Stop::Failed);
        out
    }
}

impl Method for TaylorT4 {
    fn info(&self) -> MethodInfo {
        MethodInfo {
            id: "taylor-t4",
            name: "Post-Newtonian inspiral, TaylorT4",
            kind: Kind::Approximate,
            model: "quasi-circular inspiral by energy balance; non-spinning to 3.5PN, aligned spin-orbit to 2.5PN, spin-spin 2PN; separation in harmonic coordinates to 2PN",
            evaluation: Evaluation::Integration,
            domain: "x = (MΩ)^{2/3} ≤ 1/6 (separation ≳ 6M); quasi-circular, aligned spins",
            error: "measured against SXS runs (docs/methods.md): GW-phase difference growing towards merger",
            reference: "Santamaría et al. 2010 (arXiv:1005.3306) eq. A3, with the self-spin term of Mikóczi et al. 2005 (arXiv:astro-ph/0504538) eq. 9c; Buonanno et al. 2009 (arXiv:0907.0700) eq. 3.6; Blanchet 2014 eq. 376",
            params: vec![
                ("m1", self.m1),
                ("m2", self.m2),
                ("chi1", self.chi1),
                ("chi2", self.chi2),
                ("order_k", self.order as f64),
            ],
            source: None,
        }
    }
}
