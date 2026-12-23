//! # grkit-match
//!
//! SRKit's gravity patch for light set beside exact general relativity, so that where the patch can be trusted
//! is measured rather than assumed.
//!
//! ## The patch
//!
//! The patch (used by the first-person demo's lens and laser paths) keeps space flat and gives light a refractive
//! index `n_p(ρ) = 1 + 2m/ρ` round a body of gravitational radius `m = GM/c²` at rest; light moves at `c/n_p`
//! along Fermat rays, coordinate time is optical path length `∫ n_p dl`. It is a gravity patch to special
//! relativity, not general relativity. Its rays have closed forms, derived here.
//!
//! The index is spherical, so `n_p ρ sin ψ = (ρ + 2m) sin ψ = b` is kept along a ray (`ψ` from the radial), `b`
//! the impact parameter at infinity. With `x = 1/ρ` and `a = b² − 4m²`,
//!
//! ```text
//!     dφ/dx = b / √Q(x),   Q(x) = 1 + 4m x − a x²,
//! ```
//!
//! so a ray with `b > 2m` turns at `x_t = (b + 2m)/a`, i.e. `ρ_t = b − 2m`, and sweeps between `ρ_t` and `ρ`
//!
//! ```text
//!     φ_p(ρ) = (b/√a) arccos((a x − 2m)/b) = (2b/√a) asin √((b + 2m)(ρ − ρ_t)/(2bρ)).
//! ```
//!
//! From infinity back to infinity the bend is `α_p = (2b/√a)(π/2 + asin(2m/b)) − π`, evaluated as
//! `π·4m²/(√a(b + √a)) + (2b/√a) asin(2m/b)` (nothing cancels), with series `4ε + 2πε² + (32/3)ε³ + …`,
//! `ε = m/b` (tests). GR's is `4ε + (15π/4)ε² + (128/3)ε³ + …`: the patch is right at first order and short by
//! `(7π/4)ε²` at the next, which is exactly the `π B/b²` that the `(7/4)m²/ρ²` term of GR's isotropic index
//! (below) adds.
//!
//! Time along the ray: with `X = ρ + 2m`, `c dt/dρ = X²/((X − 2m)√(X² − b²))`, and `X²/(X − 2m) = X + 2m +
//! 4m²/(X − 2m)`, so
//!
//! ```text
//!     c t_p(ρ_t → ρ) = √(X² − b²) + 2m arcosh(X/b) + (4m²/b) φ_p(ρ).
//! ```
//!
//! Capture by a body of (patch) radius `R_p`: `ρ_t < R_p`, i.e. `b < R_p + 2m`. The patch has no photon sphere;
//! its bend diverges only as `b → 2m`, where the turning radius reaches the centre.
//!
//! ## Matching the patch to Schwarzschild
//!
//! The patch's radius `ρ` is matched to the isotropic radius of Schwarzschild, `r = ρ(1 + m/2ρ)²`, and its time
//! to Schwarzschild coordinate time. The reasons, each exact: in isotropic coordinates the Schwarzschild metric
//! is conformally flat in space, so light obeys Fermat's principle with index
//! `n(ρ) = (1 + m/2ρ)³/(1 − m/2ρ) = 1 + 2m/ρ + (7/4)m²/ρ² + …`, whose first order is the patch's; the impact
//! parameter `b = L/E = n ρ sin ψ` is the same conserved quantity in both (it equals `r/√(1 − 2m/r)` times
//! `sin ψ` in Schwarzschild terms); and angles measured by a static observer are the isotropic coordinate angles
//! (conformal flatness). So the comparison is at equal `b` for bends from infinity, at equal isotropic endpoints
//! for delays, at equal isotropic body radius for capture, and at equal isotropic observer radius and viewing
//! angle for what an observer near the body sees. Using areal `r` for the patch's `ρ` instead would shift every
//! radius by about `m`, an error of the patch's own first order.

#![forbid(unsafe_code)]
// `!(x >= a)` is deliberate throughout: it rejects NaN as well as out-of-range values.
#![allow(clippy::neg_cmp_op_on_partial_ord)]
#![warn(missing_docs)]

use core::f64::consts::PI;
use grkit_num::{bisect, integrate};
use grkit_schwarzschild::{Fate, Schwarzschild};
use libm::{asin, asinh, log, sqrt, tan};

const QUAD_TOL: f64 = 1e-14;

/// SRKit's gravity patch for light: flat space with index `n_p = 1 + 2m/ρ`. See the crate docs.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Patch {
    m: f64,
}

/// Where a ray seen by an observer goes when traced back from the eye.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Seen {
    /// It comes from infinity: the azimuth it sweeps from the observer out to infinity (radians, measured at
    /// the body's centre), so the sky direction it shows is at azimuth `sweep` from the observer's position.
    Sky {
        /// azimuth swept from the observer to infinity
        sweep: f64,
    },
    /// It comes from the body's surface or horizon: the observer sees the body (or its shadow) there.
    Body,
}

impl Patch {
    /// The patch round a body of gravitational radius `m ≥ 0`.
    pub const fn new(m: f64) -> Self {
        Patch { m }
    }

    /// `n_p(ρ) = 1 + 2m/ρ`.
    pub fn index(&self, rho: f64) -> f64 {
        1.0 + 2.0 * self.m / rho
    }

    /// The impact parameter of a ray at `ρ` at angle `ψ` from the radial: `b = (ρ + 2m) sin ψ`.
    pub fn impact_parameter(&self, rho: f64, sin_psi: f64) -> f64 {
        (rho + 2.0 * self.m) * sin_psi
    }

    /// Turning radius `ρ_t = b − 2m` of a ray with `b > 2m` (NaN otherwise).
    pub fn turning_radius(&self, b: f64) -> f64 {
        if b > 2.0 * self.m {
            b - 2.0 * self.m
        } else {
            f64::NAN
        }
    }

    /// Azimuth swept between the turning point and `ρ ≥ ρ_t` (`+∞` allowed). Closed form, see crate docs.
    pub fn sweep_from_turning(&self, b: f64, rho: f64) -> f64 {
        let m = self.m;
        if !(b > 2.0 * m) || !(rho >= b - 2.0 * m) {
            return f64::NAN;
        }
        let ra = sqrt((b - 2.0 * m) * (b + 2.0 * m));
        let s2 = if rho.is_infinite() {
            (b + 2.0 * m) / (2.0 * b)
        } else {
            (b + 2.0 * m) * (rho - (b - 2.0 * m)) / (2.0 * b * rho)
        };
        2.0 * b / ra * asin(sqrt(s2.min(1.0)))
    }

    /// The same sweep by quadrature in `x = 1/ρ`, with `x = x_t − w²` (tests).
    pub fn sweep_from_turning_by_quadrature(&self, b: f64, rho: f64) -> f64 {
        let m = self.m;
        if !(b > 2.0 * m) || !(rho >= b - 2.0 * m) {
            return f64::NAN;
        }
        let a = b * b - 4.0 * m * m;
        let rt = b - 2.0 * m;
        // x_t − x = (ρ − ρ_t)/(ρ ρ_t), formed without cancellation
        let y = if rho.is_infinite() {
            1.0 / rt
        } else {
            (rho - rt) / (rho * rt)
        };
        // Q(x_t − w²) = w² (2a x_t − 4m − a w²) = w² (2b − a w²) since a x_t = b + 2m
        integrate(
            |w| 2.0 * b / sqrt(2.0 * b - a * w * w),
            0.0,
            sqrt(y),
            QUAD_TOL,
        )
        .0
    }

    /// Azimuth swept along a leg on which `ρ` is monotone, between `ρ₁` and `ρ₂` (either order, `+∞` allowed).
    /// Difference of closed forms for `b > 2m`; quadrature in `x` for `b ≤ 2m` (no turning point). NaN if a
    /// turning point lies between.
    pub fn sweep_between(&self, b: f64, r1: f64, r2: f64) -> f64 {
        let (lo, hi) = if r1 <= r2 { (r1, r2) } else { (r2, r1) };
        let m = self.m;
        if !(lo > 0.0 && b >= 0.0) {
            return f64::NAN;
        }
        if b > 2.0 * m {
            if lo < b - 2.0 * m {
                return f64::NAN;
            }
            return self.sweep_from_turning(b, hi) - self.sweep_from_turning(b, lo);
        }
        if b == 0.0 {
            return 0.0;
        }
        let q = |x: f64| 1.0 + 4.0 * m * x + (4.0 * m * m - b * b) * x * x;
        let xh = if hi.is_infinite() { 0.0 } else { 1.0 / hi };
        integrate(|x| b / sqrt(q(x)), xh, 1.0 / lo, QUAD_TOL).0
    }

    /// Optical time `c t_p` from the turning point to `ρ` (finite). Closed form, see crate docs.
    pub fn time_from_turning(&self, b: f64, rho: f64) -> f64 {
        let m = self.m;
        let phi = self.sweep_from_turning(b, rho);
        let x = rho + 2.0 * m;
        // √(X² − b²) with X − b = ρ − ρ_t formed exactly, and arcosh(X/b) = arsinh(√(X² − b²)/b), which keeps
        // full accuracy near the turning point where X/b → 1
        let w = sqrt((rho - (b - 2.0 * m)) * (x + b));
        w + 2.0 * m * asinh(w / b) + 4.0 * m * m / b * phi
    }

    /// Optical time `c t_p` along a monotone leg between `ρ₁` and `ρ₂` (finite, either order). NaN if a
    /// turning point lies between.
    pub fn time_between(&self, b: f64, r1: f64, r2: f64) -> f64 {
        let (lo, hi) = if r1 <= r2 { (r1, r2) } else { (r2, r1) };
        let m = self.m;
        if !(lo > 0.0 && hi.is_finite() && b >= 0.0) {
            return f64::NAN;
        }
        if b > 2.0 * m {
            if lo < b - 2.0 * m {
                return f64::NAN;
            }
            return self.time_from_turning(b, hi) - self.time_from_turning(b, lo);
        }
        // antiderivative √(X² − b²) + 2m ln(X + √(X² − b²)) + 4m² ∫ dx/√Q
        let g = |rho: f64| {
            let x = rho + 2.0 * m;
            let s = sqrt((x - b) * (x + b));
            s + 2.0 * m * log(x + s)
        };
        let q = |x: f64| 1.0 + 4.0 * m * x + (4.0 * m * m - b * b) * x * x;
        g(hi) - g(lo)
            + 4.0 * m * m * integrate(|x| 1.0 / sqrt(q(x)), 1.0 / hi, 1.0 / lo, QUAD_TOL).0
    }

    /// The bend of a ray from infinity back to infinity, radians, for `b > 2m`: cancellation-free closed form.
    pub fn deflection(&self, b: f64) -> f64 {
        let m = self.m;
        if !(b > 2.0 * m) {
            return f64::NAN;
        }
        let ra = sqrt((b - 2.0 * m) * (b + 2.0 * m));
        PI * 4.0 * m * m / (ra * (b + ra)) + 2.0 * b / ra * asin(2.0 * m / b)
    }

    /// Capture threshold from far away for a body of patch radius `R_p`: absorbed iff `b < R_p + 2m`.
    pub fn capture_impact_parameter(&self, radius: f64) -> f64 {
        radius + 2.0 * self.m
    }

    /// The primary ray (order 0, sweeping `dphi ∈ [0, π]`) between points at `ρ_e`, `ρ_o`: its impact
    /// parameter, by bisection on the monotone branch then the turning branch (both monotone in `b`, tested).
    /// Returns `(b, c t)`.
    pub fn image(&self, rho_e: f64, rho_o: f64, dphi: f64) -> (f64, f64) {
        let (near, far) = if rho_e <= rho_o {
            (rho_e, rho_o)
        } else {
            (rho_o, rho_e)
        };
        let edge = self.impact_parameter(near, 1.0);
        let phi_edge = self.sweep_from_turning(edge, far);
        if dphi <= phi_edge {
            let b = bisect(|b| self.sweep_between(b, near, far) - dphi, 0.0, edge, true);
            return (b, self.time_between(b, near, far));
        }
        let b = bisect(
            |b| self.sweep_from_turning(b, rho_e) + self.sweep_from_turning(b, rho_o) - dphi,
            2.0 * self.m * (1.0 + 1e-15),
            edge,
            false,
        );
        (
            b,
            self.time_from_turning(b, rho_e) + self.time_from_turning(b, rho_o),
        )
    }

    /// Where a static observer at `ρ_o` looking at angle `θ` from the body's centre sees, past a body of patch
    /// radius `R_p` (≤ 0 for none). `θ < π/2`: the ray traced back passes inside the observer's radius.
    pub fn view(&self, rho_o: f64, theta: f64, radius: f64) -> Seen {
        let b = self.impact_parameter(rho_o, libm::sin(theta));
        if theta >= 0.5 * PI {
            return Seen::Sky {
                sweep: self.sweep_between(b, rho_o, f64::INFINITY),
            };
        }
        if !(b > 2.0 * self.m) || b - 2.0 * self.m <= radius {
            return Seen::Body;
        }
        Seen::Sky {
            sweep: self.sweep_from_turning(b, rho_o) + self.sweep_from_turning(b, f64::INFINITY),
        }
    }
}

/// The demo's first-order (Born) bend for a ray from an eye at distance `d` from the body, at angle `θ` from it,
/// out to infinity: `(2m/b_s)(1 + s_c/d)` with the straight line's `b_s = d sin θ`, `s_c = d cos θ`, i.e.
/// `(2m/d) cot(θ/2)`. Far ahead (`d → ∞` at fixed `b_s`) it is `4m/b_s`.
pub fn born_bend(m: f64, d: f64, theta: f64) -> f64 {
    2.0 * m / (d * tan(0.5 * theta))
}

/// What a static observer at areal radius `r_o` looking at local angle `θ` from the centre sees, exactly, past
/// a body of areal radius `surface` (≤ 2m for a hole).
pub fn gr_view(s: &Schwarzschild, r_o: f64, theta: f64, surface: f64) -> Seen {
    match s.launch(r_o, libm::sin(theta), -libm::cos(theta), surface) {
        Fate::Escapes { sweep, .. } => Seen::Sky { sweep },
        Fate::Absorbed { .. } => Seen::Body,
    }
}

/// The bend seen by an observer: the angle between where a source at infinity appears (`θ` from the body)
/// and where it would be without the body (`π − sweep` from the body), `α = sweep + θ − π`.
pub fn seen_bend(seen: Seen, theta: f64) -> f64 {
    match seen {
        Seen::Sky { sweep } => sweep + theta - PI,
        Seen::Body => f64::NAN,
    }
}

/// The Einstein ring of a source at infinity straight behind the body, seen by an observer at isotropic radius
/// `ρ_o`: the viewing angle `θ_E` at which the ray traced back sweeps exactly `π`. Returns
/// `(exact GR, patch, Born)`, radians. For `ρ_o ≫ m` all tend to `√(4m/ρ_o)`. NaN where no ray does it outside
/// the photon sphere (GR) or `ρ_t > 0` (patch).
pub fn einstein_ring(m: f64, rho_o: f64) -> (f64, f64, f64) {
    let s = Schwarzschild::new(m);
    let p = Patch::new(m);
    let r_o = s.areal_radius(rho_o);
    let bc = s.critical_impact_parameter();
    let edge = s.impact_parameter(r_o, 1.0);
    let f = |b: f64| s.sweep_from_periapsis(b, r_o) + s.sweep_from_periapsis(b, f64::INFINITY) - PI;
    let gr = if r_o > 3.0 * m && f(edge) < 0.0 {
        let b = bisect(f, bc * (1.0 + 1e-15), edge, false);
        asin((b * s.static_rate(r_o) / r_o).min(1.0))
    } else {
        f64::NAN
    };
    let pedge = p.impact_parameter(rho_o, 1.0);
    let g = |b: f64| p.sweep_from_turning(b, rho_o) + p.sweep_from_turning(b, f64::INFINITY) - PI;
    let patch = if g(pedge) < 0.0 {
        let b = bisect(g, 2.0 * m * (1.0 + 1e-15), pedge, false);
        asin((b / (rho_o + 2.0 * m)).min(1.0))
    } else {
        f64::NAN
    };
    let born = bisect(|t| born_bend(m, rho_o, t) - t, 1e-300, 0.5 * PI, false);
    (gr, patch, born)
}

/// The edge of the dark disc an observer at isotropic radius `ρ_o` sees: the largest viewing angle whose ray
/// traced back ends on the body (areal surface radius `surface`, ≤ 2m for a hole). Returns `(GR, patch)`; the
/// patch body has the isotropic radius of the same surface (`ρ_R`, or the horizon's `m/2` for a hole). Inside the
/// photon sphere (`2m < r_o < 3m`, `surface ≤ 3m`) the shadow covers more than half the sky (`π − asin(...)`).
/// NaN where the observer lies at or inside the horizon or surface.
pub fn dark_disc(m: f64, rho_o: f64, surface: f64) -> (f64, f64) {
    let s = Schwarzschild::new(m);
    let p = Patch::new(m);
    let r_o = s.areal_radius(rho_o);
    let edge_b = if surface > 3.0 * m {
        surface / s.static_rate(surface)
    } else {
        s.critical_impact_parameter()
    };
    let gr = if !(r_o > 2.0 * m) || (surface > 2.0 * m && !(r_o > surface)) {
        f64::NAN
    } else {
        let th = asin((edge_b * s.static_rate(r_o) / r_o).min(1.0));
        if !(surface > 3.0 * m) && r_o < 3.0 * m {
            PI - th
        } else {
            th
        }
    };
    let rho_r = if surface > 2.0 * m {
        s.isotropic_radius(surface)
    } else {
        0.5 * m
    };
    let patch = if !(rho_o > rho_r) {
        f64::NAN
    } else {
        asin((p.capture_impact_parameter(rho_r) / (rho_o + 2.0 * m)).min(1.0))
    };
    (gr, patch)
}

/// One row of the delay comparison: two static points at isotropic radius `ρ`, on either side of the body with
/// the exact ray between them passing at impact parameter `b`. Returns `(dphi, exact excess, patch excess,
/// first-order excess)`, the excesses being `c t` minus the Euclidean (isotropic) chord.
pub fn delay_row(m: f64, rho: f64, b: f64) -> (f64, f64, f64, f64) {
    let s = Schwarzschild::new(m);
    let p = Patch::new(m);
    let r = s.areal_radius(rho);
    let dphi = 2.0 * s.sweep_from_periapsis(b, r);
    let exact_t = 2.0 * s.time_from_periapsis(b, r);
    let chord = 2.0 * rho * libm::sin(0.5 * dphi);
    let (_, patch_t) = p.image(rho, rho, dphi);
    // 4m artanh(R/(ρ_e + ρ_r)), SRKit's shapiro_delay_between in length units
    let first = 4.0 * m * libm::atanh(chord / (2.0 * rho));
    (dphi, exact_t - chord, patch_t - chord, first)
}

/// Monotone-branch check helper for tests and tables: the bisection's premise that the patch sweep falls
/// as `b` grows on the turning branch.
pub fn patch_turning_sweep(p: &Patch, b: f64, rho_e: f64, rho_o: f64) -> f64 {
    p.sweep_from_turning(b, rho_e) + p.sweep_from_turning(b, rho_o)
}
