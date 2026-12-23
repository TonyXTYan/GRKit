//! Static, spherically symmetric metrics,
//! ds² = −A(r) dt² + B(r) dr² + C(r) (dθ² + sin²θ dφ²),
//! in coordinates (t, r, θ, φ), where r is the chart's radial coordinate
//! (areal for Reissner–Nordström and Kottler, proper radial distance l for
//! the Ellis wormhole).
//!
//! Light in such a metric (equatorial, E = A ṫ, L = C φ̇, b = L/E):
//! B ṙ² = E²(1/A − b²/C), so dφ/dr = (b/C) √B / √(1/A − b²/C), turning
//! where C/A = b²; the photon sphere is the extremum of C/A.

use crate::metric::{Metric, M4};
use crate::real::Real;

/// A static spherically symmetric metric, given by A, B and C.
pub trait StaticSpherical {
    /// Name of the radial coordinate.
    const RADIAL: &'static str;
    const NAME: &'static str;
    /// −g_tt.
    fn a<T: Real>(&self, r: T) -> T;
    /// g_rr.
    fn b<T: Real>(&self, r: T) -> T;
    /// g_θθ (areal radius squared).
    fn c<T: Real>(&self, r: T) -> T;
}

impl<S: StaticSpherical> Metric for S {
    const COORDS: [&'static str; 4] = ["t", S::RADIAL, "theta", "phi"];
    const CHART: &'static str = S::NAME;
    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        let r = x[1];
        let s = x[2].sin();
        let cc = self.c(r);
        let z = T::cst(0.0);
        [
            [-self.a(r), z, z, z],
            [z, self.b(r), z, z],
            [z, z, cc, z],
            [z, z, z, cc * s * s],
        ]
    }
    fn inverse_components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        let r = x[1];
        let s = x[2].sin();
        let cc = self.c(r);
        let z = T::cst(0.0);
        let one = T::cst(1.0);
        [
            [-(one / self.a(r)), z, z, z],
            [z, one / self.b(r), z, z],
            [z, z, one / cc, z],
            [z, z, z, one / (cc * s * s)],
        ]
    }
}

/// Reissner–Nordström (charged, static): A = 1/B = 1 − 2M/r + Q²/r², C = r².
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ReissnerNordstrom {
    pub m: f64,
    pub q: f64,
}

impl StaticSpherical for ReissnerNordstrom {
    const RADIAL: &'static str = "r";
    const NAME: &'static str = "Reissner-Nordstrom (Schwarzschild-like)";
    fn a<T: Real>(&self, r: T) -> T {
        let q = T::Base::cst(self.q);
        T::cst(1.0) - T::cst(2.0 * self.m) / r + T::lift(q * q) / (r * r)
    }
    fn b<T: Real>(&self, r: T) -> T {
        T::cst(1.0) / self.a(r)
    }
    fn c<T: Real>(&self, r: T) -> T {
        r * r
    }
}

impl ReissnerNordstrom {
    pub fn new(m: f64, q: f64) -> Self {
        ReissnerNordstrom { m, q }
    }
    /// r± = M ± √(M² − Q²) (small root as Q²/r₊). NaN if |Q| > M.
    pub fn horizons(&self) -> (f64, f64) {
        let rp = self.m + libm::sqrt(self.m * self.m - self.q * self.q);
        (rp, self.q * self.q / rp)
    }
    /// Photon sphere, the root of r² − 3Mr + 2Q² = 0 (d(r²/A)/dr = 0):
    /// r = [3M + √(9M² − 8Q²)]/2.
    pub fn photon_sphere(&self) -> f64 {
        0.5 * (3.0 * self.m + libm::sqrt(9.0 * self.m * self.m - 8.0 * self.q * self.q))
    }
    /// ISCO condition for a neutral body: Mr³ − 6M²r² + 9MQ²r − 4Q⁴ = 0
    /// (from dL²/dr = 0 with L² = r²(Mr − Q²)/(r² − 3Mr + 2Q²)). Residual.
    pub fn isco_residual(&self, r: f64) -> f64 {
        let (m, q2) = (self.m, self.q * self.q);
        m * r * r * r - 6.0 * m * m * r * r + 9.0 * m * q2 * r - 4.0 * q2 * q2
    }
    /// Weak-deflection series to third order in 1/b (Eiroa, Romero &
    /// Torres 2002; Keeton & Petters 2005):
    /// α = 4M/b + (3π/4)(5M² − Q²)/b² + (128M³/3 − 16MQ²)/b³ + O(b⁻⁴).
    pub fn deflection_series(&self, b: f64) -> f64 {
        let (m, q2) = (self.m, self.q * self.q);
        let pi = core::f64::consts::PI;
        4.0 * m / b
            + 0.75 * pi * (5.0 * m * m - q2) / (b * b)
            + (128.0 / 3.0 * m * m * m - 16.0 * m * q2) / (b * b * b)
    }
}

/// Kottler (Schwarzschild–de Sitter for Λ > 0, anti-de Sitter for Λ < 0):
/// A = 1/B = 1 − 2M/r − Λr²/3, C = r².
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Kottler {
    pub m: f64,
    pub lambda: f64,
}

impl StaticSpherical for Kottler {
    const RADIAL: &'static str = "r";
    const NAME: &'static str = "Kottler static (Schwarzschild-like)";
    fn a<T: Real>(&self, r: T) -> T {
        let l3 = T::lift(T::Base::cst(self.lambda) / T::Base::cst(3.0));
        T::cst(1.0) - T::cst(2.0 * self.m) / r - l3 * r * r
    }
    fn b<T: Real>(&self, r: T) -> T {
        T::cst(1.0) / self.a(r)
    }
    fn c<T: Real>(&self, r: T) -> T {
        r * r
    }
}

impl Kottler {
    pub fn new(m: f64, lambda: f64) -> Self {
        Kottler { m, lambda }
    }
    /// Event and cosmological horizons for 0 < 9ΛM² < 1: the positive roots
    /// of Λr³ − 3r + 6M = 0, r_k = (2/√Λ) cos[⅓ arccos(−3M√Λ) − 2πk/3],
    /// k = 1 (event, → 2M as Λ → 0) and k = 0 (cosmological, → √(3/Λ)),
    /// each polished by one Newton step on the cubic. NaN otherwise.
    pub fn horizons(&self) -> (f64, f64) {
        let (m, l) = (self.m, self.lambda);
        if !(l > 0.0 && 9.0 * l * m * m < 1.0) {
            return (f64::NAN, f64::NAN);
        }
        let s = libm::sqrt(l);
        let th = libm::acos(-3.0 * m * s) / 3.0;
        let tau = 2.0 * core::f64::consts::PI / 3.0;
        let newton = |r: f64| r - (l * r * r * r - 3.0 * r + 6.0 * m) / (3.0 * l * r * r - 3.0);
        (
            newton(2.0 / s * libm::cos(th - tau)),
            newton(2.0 / s * libm::cos(th)),
        )
    }
    /// Photon sphere: r = 3M, independent of Λ (C/A = r²/(1 − 2M/r) − ... has
    /// d/dr ∝ r − 3M; Λ only adds the constant −Λ/3 to A/C).
    pub fn photon_sphere(&self) -> f64 {
        3.0 * self.m
    }
    /// Static radius where gravity balances Λ (A′ = 0): r = (3M/Λ)^⅓.
    pub fn static_radius(&self) -> f64 {
        libm::cbrt(3.0 * self.m / self.lambda)
    }
    /// ISCO condition. Derivation: A′ = 2M/r² − 2Λr/3 and 2A − rA′ = 2 − 6M/r,
    /// so L² = r³A′/(2A − rA′) = r²(M − Λr³/3)/(r − 3M). dL²/dr = 0 gives
    /// M(r − 6M) + 5ΛM r³ − (4/3)Λ r⁴ = 0. Residual.
    pub fn isco_residual(&self, r: f64) -> f64 {
        let (m, l) = (self.m, self.lambda);
        m * (r - 6.0 * m) + 5.0 * l * m * r * r * r - 4.0 / 3.0 * l * r * r * r * r
    }
}

/// Ellis–Bronnikov wormhole (the massless Morris–Thorne wormhole; Ellis
/// 1973, Morris & Thorne 1988): ds² = −dt² + dl² + (l² + b₀²) dΩ², with
/// l ∈ (−∞, ∞) the proper radial distance and b₀ the throat radius. It
/// needs exotic (phantom) matter: R_μν = −2b₀²/(l² + b₀²)² δ^l_μ δ^l_ν.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EllisWormhole {
    pub b0: f64,
}

impl StaticSpherical for EllisWormhole {
    const RADIAL: &'static str = "l";
    const NAME: &'static str = "Ellis wormhole (proper radial distance)";
    fn a<T: Real>(&self, _r: T) -> T {
        T::cst(1.0)
    }
    fn b<T: Real>(&self, _r: T) -> T {
        T::cst(1.0)
    }
    fn c<T: Real>(&self, l: T) -> T {
        let b0 = T::Base::cst(self.b0);
        l * l + T::lift(b0 * b0)
    }
}

impl EllisWormhole {
    pub fn new(b0: f64) -> Self {
        EllisWormhole { b0 }
    }
    /// Throat and photon sphere: l = 0, areal radius b₀ (C has its minimum
    /// there and A = 1, so C/A is extremal at the throat).
    pub fn throat(&self) -> f64 {
        self.b0
    }
    /// Exact deflection of light passing on one side at impact parameter
    /// b > b₀. Derivation: Δφ = 2∫_{l₀}^∞ (b/C) dl / √(1 − b²/C), C = l² + b₀².
    /// With the areal radius ρ = √C and u = 1/ρ this is
    /// 2∫₀^{1/b} b du / [√(1 − b₀²u²) √(1 − b²u²)], and u = sinψ/b turns it
    /// into 2∫₀^{π/2} dψ/√(1 − k² sin²ψ) = 2K(k), k = b₀/b.
    /// So α = 2K(b₀/b) − π, K the complete elliptic integral of the first
    /// kind with modulus k (computed by the arithmetic–geometric mean).
    /// Weak limit: α ≈ πk²/4 + 9πk⁴/64 (Nakajima & Asada 2012).
    pub fn deflection(&self, b: f64) -> f64 {
        let k = self.b0 / b;
        2.0 * ellip_k(k) - core::f64::consts::PI
    }
}

/// Complete elliptic integral of the first kind K(k), modulus k ∈ [0, 1):
/// K = π / (2 AGM(1, √(1 − k²))).
pub fn ellip_k(k: f64) -> f64 {
    let mut a = 1.0;
    let mut g = libm::sqrt((1.0 - k) * (1.0 + k));
    for _ in 0..64 {
        let an = 0.5 * (a + g);
        let gn = libm::sqrt(a * g);
        if an == a && gn == g {
            break;
        }
        a = an;
        g = gn;
    }
    core::f64::consts::PI / (2.0 * a)
}
