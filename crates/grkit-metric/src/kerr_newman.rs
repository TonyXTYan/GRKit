//! Kerr–Newman spacetime (rotating, charged black hole) in Boyer–Lindquist
//! coordinates (t, r, θ, φ). Kerr is `q = 0`; Reissner–Nordström is `a = 0`
//! (also given separately, by an independent code path, in
//! [`crate::spherical::ReissnerNordstrom`]).
//!
//! Metric (Newman et al. 1965; Misner, Thorne & Wheeler §33.2), with
//! Σ = r² + a² cos²θ, Δ = r² − 2Mr + a² + Q², w = 2Mr − Q²:
//!
//! ds² = −(1 − w/Σ) dt² − (2 a w sin²θ/Σ) dt dφ + (Σ/Δ) dr² + Σ dθ²
//!       + (r² + a² + a² w sin²θ/Σ) sin²θ dφ².
//!
//! Geodesics of a neutral body (rest mass μ, μ² = 1 per unit mass, 0 for
//! light) separate (Carter 1968). Constants: E = −p_t, L = p_φ and Carter's
//! constant 𝒬 = p_θ² + cos²θ [a²(μ² − E²) + L²/sin²θ]. In Mino time λ
//! (dτ = Σ dλ):
//!
//! (dr/dλ)² = R(r) = P² − Δ [μ² r² + (L − aE)² + 𝒬],  P = E(r² + a²) − aL,
//! (dθ/dλ)² = Θ(θ) = 𝒬 − cos²θ [a²(μ² − E²) + L²/sin²θ],
//! dt/dλ = (r² + a²) P/Δ − a(aE sin²θ − L),
//! dφ/dλ = aP/Δ − (aE − L/sin²θ).
//!
//! Charge enters only through Δ (and w), so every formula here is the Kerr
//! one with Δ_Kerr → Δ.

use crate::metric::{Metric, M4};
use crate::ode::{self, Options, Outcome};
use crate::real::{Dual, Real};

/// Kerr–Newman black hole: mass `m`, spin parameter `a = J/M` and charge
/// `q`, all lengths (geometrised units). `a > 0` spins in +φ.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KerrNewman {
    pub m: f64,
    pub a: f64,
    pub q: f64,
}

impl KerrNewman {
    pub fn new(m: f64, a: f64, q: f64) -> Self {
        KerrNewman { m, a, q }
    }
    /// Kerr: uncharged.
    pub fn kerr(m: f64, a: f64) -> Self {
        KerrNewman { m, a, q: 0.0 }
    }

    /// Δ(r) = r² − 2Mr + a² + Q².
    pub fn delta<T: Real>(&self, r: T) -> T {
        let (a, q) = (T::Base::cst(self.a), T::Base::cst(self.q));
        r * r - T::cst(2.0 * self.m) * r + T::lift(a * a + q * q)
    }

    /// Outer and inner horizons r± = M ± √(M² − a² − Q²); NaN for a naked
    /// singularity. The small root is formed as (a² + Q²)/r₊ to avoid
    /// cancellation.
    pub fn horizons(&self) -> (f64, f64) {
        self.horizons_in()
    }
    /// [`KerrNewman::horizons`] in any scalar: near extremality `f64` loses
    /// half the digits of r₊ − r₋, a wide type does not.
    pub fn horizons_in<T: Real>(&self) -> (T, T) {
        let (m, a, q) = (T::cst(self.m), T::cst(self.a), T::cst(self.q));
        let rp = m + (m * m - a * a - q * q).sqrt();
        (rp, (a * a + q * q) / rp)
    }

    /// Outer boundary of the ergoregion at polar angle θ (g_tt = 0):
    /// r_E = M + √(M² − Q² − a² cos²θ).
    pub fn ergosurface(&self, theta: f64) -> f64 {
        let c = libm::cos(theta);
        self.m + libm::sqrt(self.m * self.m - self.q * self.q - self.a * self.a * c * c)
    }

    /// Kerr (q = 0) equatorial circular photon orbit, closed form
    /// (Bardeen, Press & Teukolsky 1972): r = 2M{1 + cos[⅔ arccos(∓a/M)]},
    /// upper sign prograde. Kerr only: NaN if q ≠ 0.
    pub fn photon_orbit_kerr(&self, prograde: bool) -> f64 {
        if self.q != 0.0 {
            return f64::NAN;
        }
        let s = if prograde { -1.0 } else { 1.0 };
        2.0 * self.m * (1.0 + libm::cos(2.0 / 3.0 * libm::acos(s * self.a / self.m)))
    }

    /// Kerr–Newman equatorial photon-orbit condition,
    /// r² − 3Mr + 2Q² ± 2a√(Mr − Q²) = 0 (+ prograde). Returns the residual.
    pub fn photon_orbit_residual(&self, r: f64, prograde: bool) -> f64 {
        let s = if prograde { 1.0 } else { -1.0 };
        r * r - 3.0 * self.m * r
            + 2.0 * self.q * self.q
            + s * 2.0 * self.a * libm::sqrt(self.m * r - self.q * self.q)
    }

    /// Kerr (q = 0) ISCO, closed form (Bardeen, Press & Teukolsky 1972):
    /// Z₁ = 1 + (1 − χ²)^⅓ [(1 + χ)^⅓ + (1 − χ)^⅓], Z₂ = √(3χ² + Z₁²),
    /// r = M [3 + Z₂ ∓ √((3 − Z₁)(3 + Z₁ + 2Z₂))], χ = a/M, upper sign for
    /// an orbit that turns with the hole. `prograde` means an orbit in +φ, as
    /// in the other closed forms here and in [`crate::circular`]: with the
    /// hole for a > 0, against it for a < 0. Z₁ and Z₂ are even in χ, so
    /// the sign has to say it. NaN if q ≠ 0.
    pub fn isco_kerr(&self, prograde: bool) -> f64 {
        if self.q != 0.0 {
            return f64::NAN;
        }
        let x = self.a / self.m;
        let z1 = 1.0 + libm::cbrt(1.0 - x * x) * (libm::cbrt(1.0 + x) + libm::cbrt(1.0 - x));
        let z2 = libm::sqrt(3.0 * x * x + z1 * z1);
        let s = if prograde == (x >= 0.0) { -1.0 } else { 1.0 };
        self.m * (3.0 + z2 + s * libm::sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2)))
    }

    /// Kerr (q = 0) circular-orbit energy, closed form (BPT 1972):
    /// E = (r^{3/2} − 2M r^{1/2} ± a M^{1/2}) / (r^{3/4} √(r^{3/2} − 3M r^{1/2} ± 2a M^{1/2})).
    pub fn circular_energy_kerr(&self, r: f64, prograde: bool) -> f64 {
        let s = if prograde { 1.0 } else { -1.0 };
        let (m, a) = (self.m, self.a);
        let sr = libm::sqrt(r);
        let sm = libm::sqrt(m);
        (r * sr - 2.0 * m * sr + s * a * sm)
            / (libm::pow(r, 0.75) * libm::sqrt(r * sr - 3.0 * m * sr + s * 2.0 * a * sm))
    }

    /// E = −p_t.
    pub fn energy<T: Real>(p: &[T; 4]) -> T {
        -p[0]
    }
    /// L = p_φ.
    pub fn lz<T: Real>(p: &[T; 4]) -> T {
        p[3]
    }
    /// Carter's constant 𝒬 = p_θ² + cos²θ [a²(μ² − E²) + L²/sin²θ], with
    /// μ² = −g^μν p_μ p_ν taken from the state itself.
    pub fn carter<T: Real>(&self, x: &[T; 4], p: &[T; 4]) -> T {
        let mu2 = -crate::metric::norm_covector(self, x, p);
        let (s, c) = x[2].sin_cos();
        let a = T::cst(self.a);
        let (e, l) = (-p[0], p[3]);
        p[2] * p[2] + c * c * (a * a * (mu2 - e * e) + l * l / (s * s))
    }

    /// Radial potential R(r) (see module docs).
    pub fn radial_potential<T: Real>(&self, r: T, c: &Constants<T::Base>) -> T {
        let ab = T::Base::cst(self.a);
        let a = T::cst(self.a);
        let pp = T::lift(c.e) * (r * r + a * a) - T::lift(ab * c.l);
        let lae = c.l - ab * c.e;
        pp * pp - self.delta(r) * (T::lift(c.mu2) * r * r + T::lift(lae * lae + c.carter))
    }

    /// Polar potential Θ(θ) (see module docs).
    pub fn polar_potential<T: Real>(&self, th: T, c: &Constants<T::Base>) -> T {
        let (s, co) = th.sin_cos();
        let a = T::Base::cst(self.a);
        T::lift(c.carter)
            - co * co * (T::lift(a * a * (c.mu2 - c.e * c.e)) + T::lift(c.l * c.l) / (s * s))
    }

    /// Mino-time equations as a first-order system in
    /// y = [t, r, θ, φ, dr/dλ, dθ/dλ], using d²r/dλ² = R′(r)/2 and
    /// d²θ/dλ² = Θ′(θ)/2, which stay smooth through turning points.
    /// E, L and 𝒬 are exact by construction; the checks are the drifts of
    /// (dr/dλ)² − R and (dθ/dλ)² − Θ.
    pub fn mino_rhs<T: Real>(&self, y: &[T; 6], c: &Constants<T::Base>) -> [T; 6] {
        let (r, th) = (y[1], y[2]);
        let (a, e, l) = (T::cst(self.a), T::lift(c.e), T::lift(c.l));
        let s2 = {
            let s = th.sin();
            s * s
        };
        let d = self.delta(r);
        let pp = e * (r * r + a * a) - a * l;
        let dt = (r * r + a * a) * pp / d - a * (a * e * s2 - l);
        let dphi = a * pp / d - (a * e - l / s2);
        let rr = self.radial_potential(Dual::var(r), c).d;
        let tt = self.polar_potential(Dual::var(th), c).d;
        let half = T::cst(0.5);
        [dt, y[4], y[5], dphi, half * rr, half * tt]
    }

    /// Integrate in Mino time from `y0` to `lambda_end`, stopping when
    /// `stop` fires.
    pub fn integrate_mino(
        &self,
        y0: [f64; 6],
        c: &Constants,
        lambda_end: f64,
        opts: Options,
        stop: impl FnMut(&[f64; 6]) -> Option<u32>,
        observe: impl FnMut(f64, &[f64; 6]),
    ) -> Outcome<6> {
        ode::integrate(|y| self.mino_rhs(y, c), y0, lambda_end, opts, stop, observe)
    }

    /// [`Self::integrate_mino`] by [`ode::integrate_high_order`], for long
    /// orbits at small tolerances.
    pub fn integrate_mino_high_order(
        &self,
        y0: [f64; 6],
        c: &Constants,
        lambda_end: f64,
        opts: Options,
        stop: impl FnMut(&[f64; 6]) -> Option<u32>,
        observe: impl FnMut(f64, &[f64; 6]),
    ) -> Outcome<6> {
        ode::integrate_high_order(|y| self.mino_rhs(y, c), y0, lambda_end, opts, stop, observe)
    }

    /// Constants (ξ, η) = (L/E, 𝒬/E²) of the spherical photon orbit at
    /// Boyer–Lindquist radius r: the double root R(r) = R′(r) = 0.
    /// Derivation: with K = η + (ξ − a)², R = (r² + a² − aξ)² − ΔK.
    /// R′ = 0 and R = 0 give r² + a² − aξ = 4rΔ/Δ′ and K = 16r²Δ/Δ′².
    /// For Kerr this is Bardeen's (1973)
    /// ξ = [r²(3M − r) − a²(r + M)]/[a(r − M)],
    /// η = r³[4a²M − r(r − 3M)²]/[a²(r − M)²]. Needs a ≠ 0.
    pub fn spherical_photon_constants(&self, r: f64) -> (f64, f64) {
        let a = self.a;
        let d = self.delta(r);
        let dp = 2.0 * r - 2.0 * self.m;
        let xi = (r * r + a * a - 4.0 * r * d / dp) / a;
        let k = 16.0 * r * r * d / (dp * dp);
        (xi, k - (xi - a) * (xi - a))
    }

    /// Shadow edge seen by a distant observer at inclination θ_o (Bardeen
    /// 1973): celestial coordinates α = −ξ/sin θ_o,
    /// β = ±√(η + a² cos²θ_o − ξ² cot²θ_o), for the spherical photon orbit
    /// at r. Returns (α, β ≥ 0), β NaN where that orbit is not seen.
    pub fn shadow_point(&self, r: f64, theta_o: f64) -> (f64, f64) {
        let (xi, eta) = self.spherical_photon_constants(r);
        let (s, c) = (libm::sin(theta_o), libm::cos(theta_o));
        let alpha = -xi / s;
        let b2 = eta + self.a * self.a * c * c - xi * xi * c * c / (s * s);
        (alpha, libm::sqrt(b2))
    }
}

/// Constants of a Kerr–Newman geodesic: energy, axial angular momentum,
/// Carter's constant, and μ² (1 for a body per unit mass, 0 for light).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Constants<T = f64> {
    pub e: T,
    pub l: T,
    pub carter: T,
    pub mu2: T,
}

impl Metric for KerrNewman {
    const COORDS: [&'static str; 4] = ["t", "r", "theta", "phi"];
    const CHART: &'static str = "Boyer-Lindquist";

    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        let (r, th) = (x[1], x[2]);
        let a = T::cst(self.a);
        let (s, c) = th.sin_cos();
        let s2 = s * s;
        let sig = r * r + a * a * c * c;
        let del = self.delta(r);
        let q = T::Base::cst(self.q);
        let w = T::cst(2.0 * self.m) * r - T::lift(q * q);
        let z = T::cst(0.0);
        let gtt = -(T::cst(1.0) - w / sig);
        let gtp = -(a * w * s2 / sig);
        let gpp = (r * r + a * a + a * a * w * s2 / sig) * s2;
        [
            [gtt, z, z, gtp],
            [z, sig / del, z, z],
            [z, z, sig, z],
            [gtp, z, z, gpp],
        ]
    }

    /// Closed form: g^tt = −[(r² + a²)² − a²Δ sin²θ]/(ΣΔ), g^tφ = −a w/(ΣΔ),
    /// g^φφ = (Δ − a² sin²θ)/(ΣΔ sin²θ), g^rr = Δ/Σ, g^θθ = 1/Σ.
    fn inverse_components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        let (r, th) = (x[1], x[2]);
        let a = T::cst(self.a);
        let (s, c) = th.sin_cos();
        let s2 = s * s;
        let sig = r * r + a * a * c * c;
        let del = self.delta(r);
        let q = T::Base::cst(self.q);
        let w = T::cst(2.0 * self.m) * r - T::lift(q * q);
        let ra = r * r + a * a;
        let sd = sig * del;
        let z = T::cst(0.0);
        let tt = -(ra * ra - a * a * del * s2) / sd;
        let tp = -(a * w) / sd;
        let pp = (del - a * a * s2) / (sd * s2);
        [
            [tt, z, z, tp],
            [z, del / sig, z, z],
            [z, z, T::cst(1.0) / sig, z],
            [tp, z, z, pp],
        ]
    }
}
