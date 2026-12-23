//! Light bending by one hole, by several methods behind two observables:
//!
//! - [`Deflection`]: the equatorial bend of a ray from infinity back to infinity, `α(b)`, for a signed impact
//!   parameter `b = L/E` (positive for light moving with the hole's rotation, prograde).
//! - [`EinsteinRing`]: the angular radius at which an observer at isotropic radius `ρ_o` sees the ring of a
//!   source at infinity straight behind a Schwarzschild hole.
//!
//! Exact: [`Schwarzschild`] (Carlson closed form), [`KerrNewman`] with `q = 0` (geodesic integration),
//! [`SchwarzschildRing`]. Approximate: [`Born`] (`4M/b`), [`SrPatch`] (SRKit's gravity patch, not general
//! relativity), [`ThinLensRing`] (`√(4M/ρ_o)`). Each approximate method states its predicted error from the
//! weak-field series of the exact bend (derived in `docs/methods.md`, the series checked against exact rays in
//! `grkit-metric`'s tests) and is inside its domain only where that prediction is within its tolerance.

use crate::method::{Evaluation, Kind, Method, MethodInfo, Validity};
use core::f64::consts::PI;
use grkit_match::Patch;
use grkit_metric::circular::photon_impact;
use grkit_metric::geodesic::equatorial_deflection;
use grkit_metric::ode::Options;
use grkit_metric::KerrNewman;
use grkit_schwarzschild::Schwarzschild;

/// The equatorial bend from infinity back to infinity.
pub trait Deflection: Method {
    /// Bend in radians, positive towards the hole, for signed impact parameter `b` (+ prograde). NaN where the
    /// method gives none (capture, or outside what it can evaluate).
    fn deflection(&self, b: f64) -> f64;
    /// Whether `b` lies in the method's domain, with the predicted error there.
    fn validity(&self, b: f64) -> Validity;
}

/// The Einstein ring of a source at infinity behind a Schwarzschild hole.
pub trait EinsteinRing: Method {
    /// Angular radius of the ring, radians, seen by a static observer at isotropic radius `rho_o`.
    fn ring(&self, rho_o: f64) -> f64;
    /// Whether `rho_o` lies in the method's domain, with the predicted error there.
    fn validity(&self, rho_o: f64) -> Validity;
}

/// Kerr's equatorial bend through third order in `x = M/|b|`, for spin `a` and sense `s` (+1 prograde):
/// `α₃ = 4x + (15π/4 − 4sâ)x² + (128/3 − 10πsâ + 4â²)x³`, `â = a/M`. Schwarzschild is `â = 0`. Checked against
/// integrated Kerr rays at `b = 1000 M` to 1e-9 in `grkit-metric`'s tests (`kerr_weak_field_series`).
pub fn kerr_series(x: f64, a_hat: f64, s: f64) -> f64 {
    let sa = s * a_hat;
    4.0 * x
        + (15.0 * PI / 4.0 - 4.0 * sa) * x * x
        + (128.0 / 3.0 - 10.0 * PI * sa + 4.0 * a_hat * a_hat) * x * x * x
}

/// SRKit's patch bend through third order: `4x + 2πx² + (32/3)x³` (derived in `grkit-match`).
pub fn patch_series(x: f64) -> f64 {
    4.0 * x + 2.0 * PI * x * x + 32.0 / 3.0 * x * x * x
}

/// Below this `|b|/M` the third-order series is not used to predict an error: approximate methods are outside.
pub const SERIES_FROM: f64 = 20.0;

/// The smallest `|b|` (≥ [`SERIES_FROM`]·M) at which `|err(x)| ≤ tol`, by bisection in `x = M/|b|`; `err` must
/// grow monotonically with `x` there (true for every predicted error in this module for |a| ≤ M).
fn b_min(m: f64, tol: f64, err: impl Fn(f64) -> f64) -> f64 {
    let x_max = 1.0 / SERIES_FROM;
    if err(x_max).abs() <= tol {
        return SERIES_FROM * m;
    }
    let (mut lo, mut hi) = (0.0f64, x_max);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            break;
        }
        if err(mid).abs() <= tol {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    m / lo
}

fn sense(b: f64) -> f64 {
    if b >= 0.0 {
        1.0
    } else {
        -1.0
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Exact

impl Method for Schwarzschild {
    fn info(&self) -> MethodInfo {
        MethodInfo {
            id: "schwarzschild",
            name: "Schwarzschild, exact null geodesics",
            kind: Kind::Exact,
            model: "Schwarzschild, areal radius",
            evaluation: Evaluation::ClosedForm,
            domain: "b > b_c = 3√3 M (smaller b is captured)",
            error: "rounding, about 1e-15 relative (grkit-schwarzschild tests); quadrature with the π taken out for b ≥ 20 M",
            reference: "Darwin 1959; Chandrasekhar 1983 §20; Carlson R_F (DLMF 19.29.4)",
            params: vec![("m", self.m())],
            source: None,
        }
    }
}

impl Deflection for Schwarzschild {
    fn deflection(&self, b: f64) -> f64 {
        Schwarzschild::deflection(self, b.abs())
    }
    fn validity(&self, b: f64) -> Validity {
        if b.abs() > self.critical_impact_parameter() {
            Validity::Inside {
                predicted_error: 1e-13,
            }
        } else {
            Validity::Outside {
                reason: "captured: |b| ≤ 3√3 M",
            }
        }
    }
}

/// Integrator settings for the exact Kerr bend: the ray starts and ends at `R_FAR` (the residual bend beyond it
/// is O(M|b|/R_FAR²)).
const R_FAR: f64 = 1e8;
const KERR_OPTS: Options = Options {
    rtol: 1e-13,
    atol: 1e-15,
    h0: 1e-3,
    h_max: f64::INFINITY,
    max_steps: 2_000_000,
};

impl Method for KerrNewman {
    fn info(&self) -> MethodInfo {
        MethodInfo {
            id: "kerr",
            name: "Kerr, exact null geodesics",
            kind: Kind::Exact,
            model: "Kerr, Boyer-Lindquist (Kerr-Newman with q = 0)",
            evaluation: Evaluation::Integration,
            domain: "|b| above the equatorial photon orbit's critical impact parameter for its sense; q = 0",
            error: "Dormand-Prince 5(4) at rtol 1e-13 from and to r = 1e8 M: within 2e-11 of 40-digit quadrature (grkit-metric tests)",
            reference: "Bardeen, Press & Teukolsky 1972 (photon orbit); Hamilton's equations for H = ½ g^μν p_μ p_ν",
            params: vec![("m", self.m), ("a", self.a), ("q", self.q)],
            source: None,
        }
    }
}

impl Deflection for KerrNewman {
    fn deflection(&self, b: f64) -> f64 {
        if !self.validity(b).is_inside() {
            return f64::NAN;
        }
        let r_capture = 0.5 * (self.horizons().0 + self.photon_orbit_kerr(b >= 0.0));
        let d = equatorial_deflection(self, b, R_FAR, r_capture, KERR_OPTS);
        if d.captured {
            f64::NAN
        } else {
            d.alpha
        }
    }
    fn validity(&self, b: f64) -> Validity {
        if self.q != 0.0 {
            return Validity::Outside {
                reason: "charged hole: only Kerr (q = 0) is wired here",
            };
        }
        let pro = b >= 0.0;
        let bc = photon_impact(self, self.photon_orbit_kerr(pro), pro).abs();
        if b.abs() > bc {
            Validity::Inside {
                predicted_error: 2e-11,
            }
        } else {
            Validity::Outside {
                reason: "captured: |b| at or below the photon orbit's critical impact parameter",
            }
        }
    }
}

/// Exact Einstein ring of a Schwarzschild hole (`grkit_match::einstein_ring`, the GR column).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SchwarzschildRing {
    /// Mass M (a length).
    pub m: f64,
}

impl Method for SchwarzschildRing {
    fn info(&self) -> MethodInfo {
        MethodInfo {
            id: "schwarzschild-ring",
            name: "Schwarzschild Einstein ring, exact",
            kind: Kind::Exact,
            model: "Schwarzschild; observer static at isotropic radius ρ_o, source at infinity behind the hole",
            evaluation: Evaluation::ClosedForm,
            domain: "observer outside the photon sphere, r_o > 3M",
            error: "bisection on closed-form sweeps to rounding",
            reference: "grkit-match::einstein_ring",
            params: vec![("m", self.m)],
            source: None,
        }
    }
}

impl EinsteinRing for SchwarzschildRing {
    fn ring(&self, rho_o: f64) -> f64 {
        grkit_match::einstein_ring(self.m, rho_o).0
    }
    fn validity(&self, rho_o: f64) -> Validity {
        let r_o = Schwarzschild::new(self.m).areal_radius(rho_o);
        if r_o > 3.0 * self.m {
            Validity::Inside {
                predicted_error: 1e-12,
            }
        } else {
            Validity::Outside {
                reason: "observer at or inside the photon sphere",
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Approximate

/// The first-order (Born, weak-field) bend `α = 4M/|b|`, as an approximation to exact Kerr (Schwarzschild for
/// `a = 0`). Its predicted relative error is `4x/α₃ − 1` with `α₃` from [`kerr_series`]; to leading order
/// `−(15π/16 ∓ â) M/|b|` (upper sign prograde), so a tolerance `tol` needs `|b| ≳ 3M/tol` at `a = 0`. The domain
/// asks `|predicted|·(1 + M/|b|) ≤ tol`: the factor covers the fourth-order term the series leaves out (measured
/// `|measured − predicted| ≈ 0.1 (M/b)|predicted|` near the edge).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Born {
    /// Mass M.
    pub m: f64,
    /// Spin a of the exact hole it stands in for (it does not enter the bend, only the error).
    pub a: f64,
    /// Relative tolerance that defines the domain.
    pub tol: f64,
}

impl Born {
    /// Predicted signed relative error (Born − exact)/exact at signed `b`, from the third-order series.
    pub fn predicted_error(&self, b: f64) -> f64 {
        let x = self.m / b.abs();
        4.0 * x / kerr_series(x, self.a / self.m, sense(b)) - 1.0
    }
    /// Smallest `|b|` of the domain for the sense of `b`'s sign.
    pub fn b_min(&self, prograde: bool) -> f64 {
        let s = if prograde { 1.0 } else { -1.0 };
        let (m, ah) = (self.m, self.a / self.m);
        b_min(m, self.tol, |x| {
            (4.0 * x / kerr_series(x, ah, s) - 1.0) * (1.0 + x)
        })
    }
}

impl Method for Born {
    fn info(&self) -> MethodInfo {
        MethodInfo {
            id: "born",
            name: "Born (first-order weak-field) bend 4M/b",
            kind: Kind::Approximate,
            model: "linearised gravity about flat space, straight-line path; stands in for Kerr",
            evaluation: Evaluation::ClosedForm,
            domain: "|b| ≥ b_min(tol), about 3M/tol for a = 0 (b > M alone is not enough: error ≈ 300% there)",
            error: "(Born − exact)/exact ≈ −(15π/16 ∓ a/M)·M/|b|, from the exact bend's weak-field series",
            reference: "Einstein 1915; series: grkit-metric kerr_weak_field_series test",
            params: vec![
                ("m", self.m),
                ("a", self.a),
                ("tol", self.tol),
                ("b_min_prograde", self.b_min(true)),
                ("b_min_retrograde", self.b_min(false)),
            ],
            source: None,
        }
    }
}

impl Deflection for Born {
    fn deflection(&self, b: f64) -> f64 {
        4.0 * self.m / b.abs()
    }
    fn validity(&self, b: f64) -> Validity {
        if !(b.abs() >= SERIES_FROM * self.m) {
            return Validity::Outside {
                reason: "|b| < 20 M: strong field",
            };
        }
        let e = self.predicted_error(b);
        if e.abs() * (1.0 + self.m / b.abs()) <= self.tol {
            Validity::Inside { predicted_error: e }
        } else {
            Validity::Outside {
                reason: "predicted error above tolerance",
            }
        }
    }
}

/// SRKit's gravity patch (`n = 1 + 2m/ρ` on flat space, `grkit-match`) as an approximation to exact Schwarzschild.
/// A gravity patch to special relativity, not general relativity. Predicted relative error
/// `α_p,3/α₃ − 1 ≈ −(7π/16) M/b` (it misses `(7π/4)(M/b)²` of the bend).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SrPatch {
    /// Mass M.
    pub m: f64,
    /// Relative tolerance that defines the domain.
    pub tol: f64,
}

impl SrPatch {
    /// Predicted signed relative error (patch − exact)/exact at `b`.
    pub fn predicted_error(&self, b: f64) -> f64 {
        let x = self.m / b.abs();
        patch_series(x) / kerr_series(x, 0.0, 1.0) - 1.0
    }
    /// Smallest `|b|` of the domain.
    pub fn b_min(&self) -> f64 {
        b_min(self.m, self.tol, |x| {
            (patch_series(x) / kerr_series(x, 0.0, 1.0) - 1.0) * (1.0 + x)
        })
    }
}

impl Method for SrPatch {
    fn info(&self) -> MethodInfo {
        MethodInfo {
            id: "sr-patch",
            name: "SRKit gravity patch (not general relativity)",
            kind: Kind::Approximate,
            model: "flat space with refractive index n = 1 + 2m/ρ, ρ matched to Schwarzschild's isotropic radius",
            evaluation: Evaluation::ClosedForm,
            domain: "non-rotating hole, |b| ≥ b_min(tol), about 1.4M/tol",
            error: "(patch − exact)/exact ≈ −(7π/16)·M/b",
            reference: "grkit-match crate docs (derivation); SRKit srkit-gravity",
            params: vec![("m", self.m), ("tol", self.tol), ("b_min", self.b_min())],
            source: None,
        }
    }
}

impl Deflection for SrPatch {
    fn deflection(&self, b: f64) -> f64 {
        Patch::new(self.m).deflection(b.abs())
    }
    fn validity(&self, b: f64) -> Validity {
        if !(b.abs() >= SERIES_FROM * self.m) {
            return Validity::Outside {
                reason: "|b| < 20 M: strong field",
            };
        }
        let e = self.predicted_error(b);
        if e.abs() * (1.0 + self.m / b.abs()) <= self.tol {
            Validity::Inside { predicted_error: e }
        } else {
            Validity::Outside {
                reason: "predicted error above tolerance",
            }
        }
    }
}

/// Thin-lens Einstein ring for a distant source: `θ_E = √(4M/ρ_o)`. Predicted relative error
/// `−(15π/64)√(M/ρ_o)` (the bend's second-order term, `docs/methods.md`). The next term, measured, is
/// `+1.19 M/ρ_o` (fitted, not derived): it makes the error smaller than predicted, so the domain needs no margin.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ThinLensRing {
    /// Mass M.
    pub m: f64,
    /// Relative tolerance that defines the domain.
    pub tol: f64,
}

/// Coefficient of the thin-lens ring's leading relative error, `15π/64`.
pub const THIN_RING_C: f64 = 15.0 * PI / 64.0;
/// Safety factor on the thin-lens ring's predicted error when deciding its domain.
pub const THIN_RING_MARGIN: f64 = 1.0;

impl ThinLensRing {
    /// Predicted signed relative error (thin − exact)/exact.
    pub fn predicted_error(&self, rho_o: f64) -> f64 {
        -THIN_RING_C * libm::sqrt(self.m / rho_o)
    }
    /// Smallest isotropic observer radius of the domain.
    pub fn rho_min(&self) -> f64 {
        let s = self.tol / (THIN_RING_MARGIN * THIN_RING_C);
        self.m / (s * s)
    }
}

impl Method for ThinLensRing {
    fn info(&self) -> MethodInfo {
        MethodInfo {
            id: "thin-lens-ring",
            name: "Thin-lens Einstein ring √(4M/ρ_o)",
            kind: Kind::Approximate,
            model: "point-mass thin lens, small angles, Born bend, source at infinity",
            evaluation: Evaluation::ClosedForm,
            domain: "ρ_o ≥ ρ_min(tol) = M ((15π/64)/tol)², about 5400 M for tol = 1%",
            error: "(thin − exact)/exact ≈ −(15π/64)√(M/ρ_o) + 1.19 M/ρ_o (second term fitted)",
            reference: "Schneider, Ehlers & Falco 1992 (thin lens); docs/methods.md",
            params: vec![
                ("m", self.m),
                ("tol", self.tol),
                ("rho_min", self.rho_min()),
            ],
            source: None,
        }
    }
}

impl EinsteinRing for ThinLensRing {
    fn ring(&self, rho_o: f64) -> f64 {
        libm::sqrt(4.0 * self.m / rho_o)
    }
    fn validity(&self, rho_o: f64) -> Validity {
        if rho_o >= self.rho_min() {
            Validity::Inside {
                predicted_error: self.predicted_error(rho_o),
            }
        } else {
            Validity::Outside {
                reason: "observer too close: predicted error above tolerance",
            }
        }
    }
}
