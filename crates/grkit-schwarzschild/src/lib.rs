//! # grkit-schwarzschild
//!
//! Light near a Schwarzschild hole or outside any spherical body, exactly: null geodesics of the Schwarzschild
//! metric, not a weak-field approximation. This is general relativity.
//!
//! ## Units and coordinates
//!
//! Geometrised: the mass enters as its gravitational radius `m = GM/c²`, a length, and every length is in the
//! same unit as `m` (pass `m = 1` to work in units of `M`). A time is `c t`, a length too. Radii are the
//! Schwarzschild areal radius `r` (a sphere at `r` has area `4πr²`) unless a function says isotropic.
//! Coordinate time `t` is the time of static clocks far away; a static clock at `r` runs at
//! `dτ/dt = √(1 − 2m/r)` ([`Schwarzschild::static_rate`]).
//!
//! ## The orbit equation, and why it closes in elliptic integrals
//!
//! With `u = 1/r`, the conserved energy `E` and angular momentum `L` of a photon in the plane of its orbit, and
//! the impact parameter `b = L/E`, the null condition gives (e.g. Chandrasekhar 1983, §20)
//!
//! ```text
//!     (du/dφ)² = P(u) = 2m u³ − u² + 1/b²,       dt/dφ = r² / (b (1 − 2m/r)).
//! ```
//!
//! `P` is a cubic. For `b > b_c = 3√3 m` it has three real roots `u₁ < 0 < u₂ < u₃`; a ray from far away
//! turns at `u₂ = 1/r_p`, the periapsis, and the azimuth swept between a radius `r` and the periapsis is
//!
//! ```text
//!     φ(r) = ∫_{1/r}^{u₂} du / √P(u),
//! ```
//!
//! an incomplete elliptic integral of the first kind, which is one Carlson `R_F` (DLMF 19.29.4, with the end
//! `u₂` a root): with `c = 2m (u₃ − u₂)`,
//!
//! ```text
//!     φ(r) = 2 √(u₂ − u) R_F((u − u₁) c, (u₂ − u₁) c, (c + 2m (u₂ − u)) (u₂ − u₁)).
//! ```
//!
//! For `b ≤ b_c` the cubic has one real root and the ray from far away is captured: there is no periapsis, the
//! ray crosses the photon sphere `r = 3m` and falls into the horizon (or onto a surface). Coordinate time has
//! no closed form here: it is integrated by adaptive Gauss-Kronrod quadrature, after a change of variable that
//! removes the square-root singularity at the periapsis, and checked against the first-order closed form and
//! an independent 40-digit integration (`oracle/`).
//!
//! ## Numerical contract
//!
//! `no_std`, no allocation, no `unsafe`; binary64 and pure-Rust `libm` only, deterministic. Functions are total:
//! NaN outside the stated domain. Small differences are written so they are not formed by subtracting nearly
//! equal numbers: the roots of `P` near the critical impact parameter, `r_p − 3m`, and the deflection of a
//! distant ray. Accuracy is stated on each function and tested in `tests/`.
//!
//! References: C. Darwin, *Proc. R. Soc. A* 249 (1959) 180; S. Chandrasekhar, *The Mathematical Theory of Black
//! Holes* (1983); V. Bozza, *Phys. Rev. D* 66 (2002) 103001; C. R. Keeton and A. O. Petters, *Phys. Rev. D*
//! 72 (2005) 104006; B. C. Carlson, *Numer. Algorithms* 10 (1995) 13.

#![no_std]
#![forbid(unsafe_code)]
// `!(x >= a)` is deliberate throughout: it rejects NaN as well as out-of-range values.
#![allow(clippy::neg_cmp_op_on_partial_ord)]
#![warn(missing_docs)]

use core::f64::consts::PI;
use grkit_num::{carlson_rf, integrate, root};
use libm::{asin, asinh, cos, exp, expm1, fabs, log, sin, sqrt};

/// Relative tolerance asked of the quadrature. The Gauss-Kronrod error estimate is pessimistic; measured
/// errors are near `1e-15` relative (tests).
const QUAD_TOL: f64 = 1e-14;

/// Impact parameters at or above this many `m` take the deflection from an integral with the `π` taken out
/// analytically, rather than from `2φ(∞) − π`, which loses about `b/(4m)` ULP to cancellation.
const DIFFERENCE_FROM: f64 = 20.0;

/// `1/lo − 1/hi` for `0 < lo ≤ hi`, from the radii (`hi = +∞` allowed).
fn reciprocal_gap(lo: f64, hi: f64) -> f64 {
    if hi.is_infinite() {
        1.0 / lo
    } else {
        (hi - lo) / hi / lo
    }
}

/// `asinh y − asinh x`, given `gap = y − x` to better than their difference shows it:
/// `sinh(β − α) = y√(1 + x²) − x√(1 + y²)`, which is `(y − x)(y + x)/(y√(1 + x²) + x√(1 + y²))`. Of the two the one that adds
/// terms of one sign.
fn asinh_gap(x: f64, y: f64, gap: f64) -> f64 {
    let (p, q) = (y * sqrt(1.0 + x * x), x * sqrt(1.0 + y * y));
    asinh(if x * y > 0.0 {
        gap * (x + y) / (p + q)
    } else {
        p - q
    })
}

/// `(sinh s, cosh s)` for one exponential, with full relative accuracy at small `s`.
fn sinh_cosh(s: f64) -> (f64, f64) {
    let e = expm1(fabs(s)); // of |s|: 1 + e would lose the digits of exp(s) at large negative s
    let f = e / (1.0 + e); // 1 − exp(−|s|)
    let sh = 0.5 * (e + f);
    (if s < 0.0 { -sh } else { sh }, 1.0 + 0.5 * (e - f))
}

/// A Schwarzschild spacetime: a non-rotating hole, or the outside of any spherical body, of gravitational
/// radius `m = GM/c²`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Schwarzschild {
    m: f64,
}

/// One ray between an emitter and an observer, both static: what [`Schwarzschild::image`] finds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Image {
    /// Impact parameter `b = L/E`.
    pub b: f64,
    /// `b/b_c − 1`, how far outside the shadow's edge the ray passes. A ray that winds round the photon sphere has it
    /// near `e^−sweep`, which `b` itself cannot show beyond a few turns. For a ray that turns it has full digits, and
    /// the sweep, periapsis and time come from it; otherwise it is formed from `b`. Not finite for `m = 0`.
    pub excess: f64,
    /// Azimuth swept by the ray from emitter to observer, radians, `≥ 0`.
    pub sweep: f64,
    /// Periapsis `r_p` if the ray passes one between the ends (it turns), NaN if `r` is monotone along it.
    pub periapsis: f64,
    /// Coordinate time of flight `c Δt`. The observer's own clock counts `static_rate(r_o)` times this.
    pub time: f64,
    /// Where the observer sees the emitter, in the observer's static frame: the angle `χ` between the line of
    /// sight and the direction to the hole's centre, as `(sin χ, cos χ)`. `sin χ = b √(1 − 2m/r_o)/r_o`;
    /// `cos χ > 0` when the light arrives moving outwards.
    pub sin_obs: f64,
    /// See [`Image::sin_obs`].
    pub cos_obs: f64,
    /// The direction the emitter sends the light, in its static frame: angle `ψ` from the outward radial,
    /// as `(sin ψ, cos ψ)`.
    pub sin_emit: f64,
    /// See [`Image::sin_emit`].
    pub cos_emit: f64,
}

/// What becomes of a ray launched from a static observer: see [`Schwarzschild::launch`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Fate {
    /// The ray reaches infinity.
    Escapes {
        /// Impact parameter.
        b: f64,
        /// The periapsis it turned at, NaN if it went straight out.
        periapsis: f64,
        /// Azimuth swept from launch to infinity, radians.
        sweep: f64,
    },
    /// The ray ends on the body's surface, or at the horizon (or, on the critical ray from inside the photon
    /// sphere, never leaves it).
    Absorbed {
        /// Impact parameter.
        b: f64,
        /// Where it ends: the surface radius, or `2m` for the horizon (`3m` for that critical ray).
        radius: f64,
        /// Azimuth swept from launch to the end, radians.
        sweep: f64,
        /// Coordinate time from launch to the end, `c Δt`; `+∞` at the horizon.
        time: f64,
    },
}

/// The roots of `P(u) = 2m u³ − u² + 1/b²` for `b > b_c`, as radii and as the well-conditioned differences the
/// formulas need.
#[derive(Clone, Copy, Debug)]
struct Roots {
    b: f64,
    /// `b/b_c − 1`
    excess: f64,
    /// periapsis `1/u₂`
    rp: f64,
    /// `|u₁|`, with `u₁ = 1/r_neg < 0`
    au1: f64,
    /// `c = 2m (u₃ − u₂)`
    c32: f64,
    /// `r_p − 3m`
    rp_minus_3m: f64,
}

impl Roots {
    /// `r³ − b² r + 2m b² = 0` has roots `(2b/√3) cos(θ/3 − 2πk/3)`, `θ = arccos(−3√3 m/b)`. With
    /// `δ = (b − b_c)/b` and `s = asin √(δ/2)`, `θ/3 = π/3 − 2s/3` exactly, which keeps every root and the gaps
    /// between them well conditioned as `b → b_c` (where `s → 0`). Writing `x = 2s/3`:
    /// `r_p = (2b/√3) cos(π/3 − x)`, `r_neg = −(2b/√3) cos x`, the inner root `r_in = −2m b²/(r_p r_neg)`
    /// (Vieta, not the cosine, which cancels for large `b`), `r_p − r_in = 2b sin x`, and
    /// `r_p − 3m = (b/√3)(√3 sin x − 2 sin²(x/2) + δ)`.
    fn new(m: f64, b: f64) -> Option<Roots> {
        let bc = 3.0 * sqrt(3.0) * m;
        if !(b > bc) || !b.is_finite() {
            return None;
        }
        Some(Roots::of(b, (b - bc) / b, (b - bc) / bc))
    }
    /// The same for `b = b_c (1 + x)`, `x > 0`, which keeps every digit of `x` however close to `b_c` the ray is.
    fn from_excess(m: f64, x: f64) -> Roots {
        Roots::of(3.0 * sqrt(3.0) * m * (1.0 + x), x / (1.0 + x), x)
    }
    /// From `b`, `δ = (b − b_c)/b` and `b/b_c − 1`.
    fn of(b: f64, delta: f64, excess: f64) -> Roots {
        let s = asin(sqrt(0.5 * delta));
        let x = 2.0 * s / 3.0;
        let k = 2.0 * b / sqrt(3.0);
        let rp = k * cos(PI / 3.0 - x);
        let rneg = -k * cos(x);
        let gap = 2.0 * b * sin(x);
        let sh = sin(0.5 * x);
        let rp_minus_3m = (b / sqrt(3.0)) * (sqrt(3.0) * sin(x) - 2.0 * sh * sh + delta);
        // c = 2m (u3 − u2) = 2m gap/(rp r_in), and 2m/r_in = −rp r_neg/b², so c = gap |r_neg| / b².
        let c32 = gap * (-rneg) / (b * b);
        Roots {
            b,
            excess,
            rp,
            au1: -1.0 / rneg,
            c32,
            rp_minus_3m,
        }
    }
    fn u2(&self) -> f64 {
        1.0 / self.rp
    }
    /// A radius within rounding of the periapsis (8 ULP below it, as when `b` was itself computed from that
    /// radius, e.g. the ray that grazes an emitter) is taken to be the periapsis.
    fn snap(&self, r: f64) -> f64 {
        if r < self.rp && r >= self.rp * (1.0 - 8.0 * f64::EPSILON) {
            self.rp
        } else {
            r
        }
    }
}

impl Schwarzschild {
    /// A Schwarzschild spacetime of gravitational radius `m = GM/c² ≥ 0` (`m = 0` is flat space).
    pub const fn new(m: f64) -> Self {
        Schwarzschild { m }
    }

    /// The gravitational radius `m = GM/c²`.
    pub fn m(&self) -> f64 {
        self.m
    }

    /// The horizon, `r = 2m`. Exact.
    pub fn horizon_radius(&self) -> f64 {
        2.0 * self.m
    }

    /// The photon sphere, `r = 3m`: the unstable circular orbit of light. Exact.
    pub fn photon_sphere_radius(&self) -> f64 {
        3.0 * self.m
    }

    /// The critical impact parameter `b_c = 3√3 m`: a ray from far away with `b < b_c` is captured, with
    /// `b > b_c` it escapes (the edge of the shadow). One rounding.
    pub fn critical_impact_parameter(&self) -> f64 {
        3.0 * sqrt(3.0) * self.m
    }

    /// The rate of a static clock at `r` against coordinate time, `dτ/dt = √(1 − 2m/r)`. `r ≥ 2m`.
    pub fn static_rate(&self, r: f64) -> f64 {
        if !(r >= 2.0 * self.m) {
            return f64::NAN;
        }
        sqrt((r - 2.0 * self.m) / r)
    }

    /// The impact parameter of a ray that a static observer at `r` sees at angle `ψ` from the radial direction:
    /// `b = r sin ψ / √(1 − 2m/r)` (the local angle of a static observer, `sin ψ = b √(1 − 2m/r)/r`).
    pub fn impact_parameter(&self, r: f64, sin_psi: f64) -> f64 {
        r * sin_psi / self.static_rate(r)
    }

    /// The isotropic radius `ρ` of the areal radius `r ≥ 2m`: `ρ = (√r + √(r − 2m))²/4`, the inverse of
    /// [`Schwarzschild::areal_radius`]. In isotropic coordinates the metric is
    /// `ds² = −((1 − m/2ρ)/(1 + m/2ρ))² c²dt² + (1 + m/2ρ)⁴ (dx² + dy² + dz²)`: space is conformally flat, so
    /// angles measured by a static observer equal coordinate angles. Within a few ULP.
    pub fn isotropic_radius(&self, r: f64) -> f64 {
        if !(r >= 2.0 * self.m) {
            return f64::NAN;
        }
        let s = sqrt(r) + sqrt(r - 2.0 * self.m);
        0.25 * s * s
    }

    /// The areal radius of the isotropic radius `ρ ≥ m/2`: `r = ρ (1 + m/(2ρ))²`. Within a few ULP.
    pub fn areal_radius(&self, rho: f64) -> f64 {
        if !(rho >= 0.5 * self.m) {
            return f64::NAN;
        }
        let f = 1.0 + self.m / (2.0 * rho);
        rho * f * f
    }

    /// The optical index of Schwarzschild space in isotropic coordinates, `n(ρ) = (1 + m/2ρ)³/(1 − m/2ρ)`: light
    /// moves at coordinate speed `c/n` and its rays obey Fermat's principle with this `n` (static spacetime,
    /// conformally flat space). `n = 1 + 2m/ρ + 2m²/ρ² + O(m³/ρ³)`. `ρ > m/2`. Within a few ULP.
    pub fn isotropic_index(&self, rho: f64) -> f64 {
        if !(rho > 0.5 * self.m) {
            return f64::NAN;
        }
        let h = self.m / (2.0 * rho);
        let p = 1.0 + h;
        p * p * p / (1.0 - h)
    }

    /// The periapsis `r_p` of a ray of impact parameter `b`: the largest root of `r³ − b² r + 2m b² = 0`.
    /// NaN for `b ≤ b_c` (captured, no periapsis). `r_p → 3m` as `b → b_c`, `r_p → b − m` for `b ≫ m`.
    /// Within a few ULP, also near `b_c`.
    pub fn periapsis(&self, b: f64) -> f64 {
        match Roots::new(self.m, b) {
            Some(r) => r.rp,
            None => f64::NAN,
        }
    }

    /// `r_p − 3m` for a ray of impact parameter `b > b_c`, without cancellation: the distance of the periapsis
    /// from the photon sphere. NaN for `b ≤ b_c`.
    pub fn periapsis_above_photon_sphere(&self, b: f64) -> f64 {
        match Roots::new(self.m, b) {
            Some(r) => r.rp_minus_3m,
            None => f64::NAN,
        }
    }

    /// The azimuth swept by a ray of impact parameter `b > b_c` between its periapsis and the radius
    /// `r ≥ r_p` (`r = +∞` allowed), in radians: the closed form in the crate docs, one Carlson `R_F`.
    /// NaN for `b ≤ b_c` or `r < r_p`. Within a few ULP away from `b_c`; as `b → b_c` the result diverges like
    /// `−½ ln(b/b_c − 1)` and keeps about `ε/(b/b_c − 1)` relative accuracy.
    pub fn sweep_from_periapsis(&self, b: f64, r: f64) -> f64 {
        let Some(o) = Roots::new(self.m, b) else {
            return f64::NAN;
        };
        self.sweep_roots(&o, r)
    }

    fn sweep_roots(&self, o: &Roots, r: f64) -> f64 {
        let r = o.snap(r);
        if !(r >= o.rp) {
            return f64::NAN;
        }
        let u = if r.is_infinite() { 0.0 } else { 1.0 / r };
        // u2 − u = (r − rp)/(r rp), exact up to the two roundings of the division
        let y2 = if r.is_infinite() {
            o.u2()
        } else {
            (r - o.rp) / (r * o.rp)
        };
        let u2mu1 = o.u2() + o.au1;
        let a = (u + o.au1) * o.c32;
        let bb = u2mu1 * o.c32;
        let c = (o.c32 + 2.0 * self.m * y2) * u2mu1;
        2.0 * sqrt(y2) * carlson_rf(a, bb, c)
    }

    /// The azimuth between radii `lo ≤ hi` of a ray that turns at `o`, neither below its periapsis. The two sweeps from the
    /// periapsis agree to all their digits on a short leg far out, so nothing is subtracted here: with `s₁ = u − u₁`,
    /// `s₂ = u₂ − u` and `s₃ = c + 2m s₂`, Carlson's form for an integral between two ordinary points (DLMF 19.29.4) gives
    ///
    /// ```text
    /// ∫ du/√(s₁s₂s₃) = 2 R_F(U₁₂², U₁₃², U₂₃²),   U_ij = (√(s_i s_j) √s_k' + √(s_i' s_j') √s_k)/(u_lo − u_hi),
    /// ```
    ///
    /// the primes marking the outer end and `k` the third index.
    fn sweep_leg(&self, o: &Roots, lo: f64, hi: f64) -> f64 {
        let (lo, hi) = (o.snap(lo), o.snap(hi));
        if !(lo >= o.rp) {
            return f64::NAN;
        }
        let du = reciprocal_gap(lo, hi);
        if du == 0.0 {
            return 0.0;
        }
        let roots = |r: f64| {
            let (u, y2) = if r.is_infinite() {
                (0.0, o.u2())
            } else {
                (1.0 / r, (r - o.rp) / (r * o.rp))
            };
            [sqrt(u + o.au1), sqrt(y2), sqrt(o.c32 + 2.0 * self.m * y2)]
        };
        let (x, y) = (roots(lo), roots(hi));
        let pair = |i: usize, j: usize, k: usize| {
            let v = (x[i] * x[j] * y[k] + y[i] * y[j] * x[k]) / du;
            v * v
        };
        2.0 * carlson_rf(pair(0, 1, 2), pair(0, 2, 1), pair(1, 2, 0))
    }

    /// The same azimuth as [`Schwarzschild::sweep_from_periapsis`], by quadrature instead of the closed form: an
    /// independent check (tests), with `u = u₂ − w²` removing the end singularity:
    /// `φ = ∫₀^{√(u₂−u)} 2 dw / √((u − u₁)(c + 2m w²))`. Finite `r` only.
    pub fn sweep_from_periapsis_by_quadrature(&self, b: f64, r: f64) -> f64 {
        let Some(o) = Roots::new(self.m, b) else {
            return f64::NAN;
        };
        if !(r >= o.rp) || r.is_infinite() {
            return f64::NAN;
        }
        let y2 = (r - o.rp) / (r * o.rp);
        let u2 = o.u2();
        let m = self.m;
        integrate(
            |w| {
                let u = u2 - w * w;
                2.0 / sqrt((u + o.au1) * (o.c32 + 2.0 * m * w * w))
            },
            0.0,
            sqrt(y2),
            QUAD_TOL,
        )
        .0
    }

    /// The deflection of a ray from infinity back to infinity, `α = 2φ(∞) − π`, radians, for `b > b_c`
    /// (NaN otherwise). `α → 4m/b` far out and diverges like `−ln(b/b_c − 1)` near `b_c`.
    ///
    /// Below `b = 20m` from the closed form `2φ(∞) − π`. Above, where that subtraction would lose about
    /// `b/(4m)` ULP, from the same integral written without it: `P(u) = (u₂ − u) Q(u)` with
    /// `Q = (u₂ + u) − 2m(u₂² + u₂u + u²)` (using `1/b² = u₂² − 2m u₂³`), and `π/2 = ∫₀^{u₂} du/√(u₂² − u²)`, so
    ///
    /// ```text
    ///     α = 2 ∫₀^{u₂} (1/√Q − 1/√(u₂ + u)) du/√(u₂ − u)
    ///       = 4 ∫₀^{√u₂} 2m(u₂² + u₂u + u²) / (√Q √(u₂+u) (√Q + √(u₂+u))) dw,   u = u₂ − w²,
    /// ```
    ///
    /// a smooth integrand with nothing cancelling, by adaptive quadrature. Relative accuracy about `1e-15`
    /// everywhere (tests: Darwin's closed form in Legendre integrals, a 40-digit oracle, the weak-field series
    /// and the strong-deflection limit).
    pub fn deflection(&self, b: f64) -> f64 {
        let Some(o) = Roots::new(self.m, b) else {
            return f64::NAN;
        };
        if self.m == 0.0 {
            return 0.0;
        }
        if b < DIFFERENCE_FROM * self.m {
            return 2.0 * self.sweep_roots(&o, f64::INFINITY) - PI;
        }
        let u2 = o.u2();
        let m = self.m;
        4.0 * integrate(
            |w| {
                let u = u2 - w * w;
                let d = 2.0 * m * (u2 * u2 + u2 * u + u * u);
                let q2 = u2 + u;
                let q1 = q2 - d;
                let (s1, s2) = (sqrt(q1), sqrt(q2));
                d / (s1 * s2 * (s1 + s2))
            },
            0.0,
            sqrt(u2),
            QUAD_TOL,
        )
        .0
    }

    /// Coordinate time `c Δt` for a ray of impact parameter `b > b_c` between its periapsis and the finite
    /// radius `r ≥ r_p`. NaN otherwise.
    ///
    /// `c dt/du = 1/(b u² (1 − 2mu) √P)`. Near the periapsis (out to `2 r_p`) in `w` with `u = u₂ − w²`:
    /// `2 dw / (b u² (1 − 2mu) √((u − u₁)(c + 2m w²)))`, smooth. Beyond, in `v = ln r`, as the straight part
    /// `r − r_s` (exact) plus the excess `∫ r g dv`, `g = (x/(1 + √(1−x)) + ε√(1−x)) / ((1 − ε)√(1−x))` with
    /// `x = b²(1 − 2m/r)/r²`, `ε = 2m/r`, which has no cancellation. Adaptive Gauss-Kronrod; relative accuracy
    /// about `1e-14` (tests: against the 30-digit oracle and the first-order closed form).
    pub fn time_from_periapsis(&self, b: f64, r: f64) -> f64 {
        let Some(o) = Roots::new(self.m, b) else {
            return f64::NAN;
        };
        self.time_roots(&o, r)
    }

    fn time_roots(&self, o: &Roots, r: f64) -> f64 {
        let r = o.snap(r);
        if !(r >= o.rp) || !r.is_finite() {
            return f64::NAN;
        }
        let m = self.m;
        let b = o.b;
        let rs = if r < 2.0 * o.rp { r } else { 2.0 * o.rp };
        let ys = (rs - o.rp) / (rs * o.rp);
        let u2 = o.u2();
        // The last factor of P is c + 2m w², a peak of width √(c/2m) at w = 0. The variable that flattens it (w ∝ sinh s)
        // needs fewer nodes close to b_c, but each costs an exponential: subdivision in w is twice as fast all the same.
        let near = if m == 0.0 {
            sqrt((r - o.rp) * (r + o.rp)) // a straight line
        } else {
            let f = |w: f64| {
                let u = u2 - w * w;
                let p = (u + o.au1) * (o.c32 + 2.0 * m * w * w);
                2.0 / (b * u * u * (1.0 - 2.0 * m * u) * sqrt(p))
            };
            integrate(f, 0.0, sqrt(ys), QUAD_TOL).0
        };
        if r == rs || m == 0.0 {
            return near;
        }
        near + (r - rs) + self.excess_time_log(b, rs, r)
    }

    /// `∫_{r1}^{r2} (c dt/dr − 1) dr` on a monotone leg, in `v = ln r` (see [`Schwarzschild::time_from_periapsis`]).
    fn excess_time_log(&self, b: f64, r1: f64, r2: f64) -> f64 {
        let m = self.m;
        integrate(
            |v| {
                let r = libm::exp(v);
                let eps = 2.0 * m / r;
                let x = b * b * (1.0 - eps) / (r * r);
                let sq = sqrt(1.0 - x);
                r * (x / (1.0 + sq) + eps * sq) / ((1.0 - eps) * sq)
            },
            log(r1),
            log(r2),
            QUAD_TOL,
        )
        .0
    }

    /// The azimuth (`time = false`) or the excess of the time over `r₂ − r₁` (`true`) on a captured leg, `b ≤ b_c`,
    /// between the radii `lo ≤ hi`. `1/√P` peaks at the photon sphere, with a width that shrinks as `b → b_c`:
    /// `P = A + d² q`, `d = u − 1/3m`, `q = 2m(u + 1/6m)`, `A` constant and `q = 1` at the peak. In `s` with
    /// `d = √A sinh s` the peak is gone: `du/√P = cosh s ds/√(1 + q sinh² s)`. The integral runs over the distance from
    /// the leg's outer end in `s`, whose length is found from `1/lo − 1/hi`, so that a short leg keeps its digits.
    fn captured_leg(&self, b: f64, lo: f64, hi: f64, time: bool) -> f64 {
        let m = self.m;
        let bc = self.critical_impact_parameter();
        let top = 1.0 / (3.0 * m);
        // d at the two ends and the difference between them, from the radii
        let from_top = |r: f64| {
            if r.is_infinite() {
                -top
            } else {
                (3.0 * m - r) / r * top
            }
        };
        let (da, db, du) = (from_top(hi), from_top(lo), reciprocal_gap(lo, hi));
        let root_a = sqrt((bc - b) * (bc + b)) / (b * bc);
        if root_a == 0.0 {
            // b = b_c: finite only on a leg that keeps clear of the photon sphere
            if da * db <= 0.0 {
                return f64::INFINITY;
            }
        }
        let width = root_a.max(1e-9 * top); // at b_c itself any width will do: the leg keeps clear
        let start = asinh(da / width);
        integrate(
            |t| {
                let (sh, ch) = sinh_cosh(start + t);
                // P from d itself: d = u − 1/3m would come back with the rounding of u, far above √A close to b_c
                let d = width * sh;
                let u = top + d;
                let root = sqrt(root_a * root_a + 2.0 * m * d * d * (d + 1.0 / (2.0 * m)));
                let step = width * ch;
                if time {
                    // as in `excess_time_log`, with √(1 − x) = b √P
                    let eps = 2.0 * m * u;
                    let sq = b * root;
                    let x = b * b * u * u * (1.0 - eps);
                    (x / (1.0 + sq) + eps * sq) / ((1.0 - eps) * sq) * step / (u * u)
                } else {
                    step / root
                }
            },
            0.0,
            asinh_gap(da / width, db / width, du / width),
            QUAD_TOL,
        )
        .0
    }

    /// Whether a leg between `r1 ≤ r2` is allowed for impact parameter `b` with `r` monotone along it, outside
    /// the photon sphere or wholly inside it.
    fn leg_allowed(&self, b: f64, r1: f64, r2: f64) -> bool {
        if !(r1 >= 2.0 * self.m && r2 >= r1 && b >= 0.0) {
            return false;
        }
        match Roots::new(self.m, b) {
            Some(o) => o.snap(r1) >= o.rp,
            None => true,
        }
    }

    /// The azimuth swept along a leg of a ray of impact parameter `b` on which `r` is monotone, between radii
    /// `r1` and `r2` (either order; `+∞` allowed). NaN if no such leg exists (a turning point lies between).
    /// For `b > b_c` one closed form; for `b ≤ b_c` by quadrature with the cancellation-free `P`, in a variable that keeps
    /// the photon sphere's peak flat. Both are good to rounding however short the leg is. Legs below the periapsis of a ray
    /// with `b > b_c` (inside the photon sphere) are not supported (NaN).
    pub fn sweep_between(&self, b: f64, r1: f64, r2: f64) -> f64 {
        let (lo, hi) = if r1 <= r2 { (r1, r2) } else { (r2, r1) };
        if !self.leg_allowed(b, lo, hi) {
            return f64::NAN;
        }
        if b == 0.0 {
            return 0.0;
        }
        match Roots::new(self.m, b) {
            Some(o) => self.sweep_leg(&o, lo, hi),
            None => {
                if self.m == 0.0 {
                    return f64::NAN; // b_c = 0, and b > 0 here
                }
                self.captured_leg(b, lo, hi, false)
            }
        }
    }

    /// Coordinate time `c Δt` along a monotone leg between `r1` and `r2` (finite; `+∞` if one end is the
    /// horizon). NaN if no such leg exists. For `b > b_c` the difference of [`Schwarzschild::time_from_periapsis`];
    /// for `b ≤ b_c` the straight part plus the excess in `ln r`.
    pub fn time_between(&self, b: f64, r1: f64, r2: f64) -> f64 {
        let (lo, hi) = if r1 <= r2 { (r1, r2) } else { (r2, r1) };
        if !self.leg_allowed(b, lo, hi) || hi.is_infinite() {
            return f64::NAN;
        }
        if lo <= 2.0 * self.m && self.m > 0.0 {
            return f64::INFINITY;
        }
        match Roots::new(self.m, b) {
            Some(o) => self.time_roots(&o, hi) - self.time_roots(&o, lo),
            None if self.m == 0.0 || b == 0.0 => (hi - lo) + self.excess_time_log(b, lo, hi),
            None => {
                // the photon sphere's part in the variable that resolves it, the rest in ln r
                let split = (6.0 * self.m).clamp(lo, hi);
                let mut excess = 0.0;
                if split > lo {
                    excess += self.captured_leg(b, lo, split, true);
                }
                if hi > split {
                    excess += self.excess_time_log(b, split, hi);
                }
                (hi - lo) + excess
            }
        }
    }

    /// The `order`-th ray from a static emitter at `r_e` to a static observer at `r_o`, whose positions are
    /// `dphi ∈ [0, π]` apart in azimuth as seen from the centre. Order 0 is the primary image (the ray sweeps
    /// `dphi`), order 1 the secondary on the far side of the hole (`2π − dphi`), order 2 sweeps `2π + dphi`, and
    /// so on: the ray sweeps `Φ_k = 2π⌈k/2⌉ + (−1)^k dphi`.
    ///
    /// Both ends must be outside the photon sphere (`r > 3m`, finite); NaN fields otherwise. The swept azimuth
    /// grows monotonically with `b` along the rays on which `r` is monotone (`0 ≤ b ≤ b_e`, `b_e` the impact
    /// parameter that just grazes the nearer end), then keeps growing as `b` falls back from `b_e` towards
    /// `b_c` along the rays that turn at a periapsis; so each order has one ray (monotonicity is checked in the tests,
    /// not proved here), found by a bracketed search without derivatives.
    ///
    /// Close to the photon sphere the sweep grows like `−ln(b/b_c − 1)`, so there the search runs in
    /// `y = ln(b/b_c − 1)`: a nearly straight line, eight or so evaluations, and full digits in [`Image::excess`] for
    /// the high orders, whose `b` agree with `b_c` to more places than binary64 has. NaN fields once the excess
    /// itself is below `e^−700` (order 222 and up). A surface is not considered: a ray whose
    /// periapsis lies below a body's surface is blocked, which the caller checks.
    pub fn image(&self, r_e: f64, r_o: f64, dphi: f64, order: u32) -> Image {
        let nan = Image {
            b: f64::NAN,
            excess: f64::NAN,
            sweep: f64::NAN,
            periapsis: f64::NAN,
            time: f64::NAN,
            sin_obs: f64::NAN,
            cos_obs: f64::NAN,
            sin_emit: f64::NAN,
            cos_emit: f64::NAN,
        };
        let m = self.m;
        if !(r_e > 3.0 * m
            && r_o > 3.0 * m
            && r_e.is_finite()
            && r_o.is_finite()
            && (0.0..=PI).contains(&dphi))
        {
            return nan;
        }
        let target =
            2.0 * PI * libm::ceil(0.5 * order as f64) + if order % 2 == 0 { dphi } else { -dphi };
        let (near, far) = if r_e <= r_o { (r_e, r_o) } else { (r_o, r_e) };
        let b_edge = self.impact_parameter(near, 1.0);
        let phi_edge = self.sweep_from_periapsis(b_edge, far);
        let bc = self.critical_impact_parameter();
        // the turning ray, if it turns
        let turned = if target <= phi_edge {
            None
        } else if m == 0.0 && target >= PI {
            return nan; // flat space: a straight line sweeps less than half a turn
        } else {
            let miss = |o: &Roots| self.sweep_roots(o, r_e) + self.sweep_roots(o, r_o) - target;
            let miss_b = |b: f64| Roots::new(m, b).map_or(f64::INFINITY, |o| miss(&o));
            // far from the photon sphere b is the better variable, near it the logarithm is
            let split = 2.0 * bc;
            let o = if b_edge > split && (m == 0.0 || miss_b(split) >= 0.0) {
                Roots::new(m, root(miss_b, split, b_edge))
            } else {
                let miss_y = |y: f64| miss(&Roots::from_excess(m, exp(y)));
                let top = log((b_edge.min(split) - bc) / bc);
                // two legs each grow by at least about half of what y falls
                let mut low = top - target - 2.0;
                while miss_y(low) < 0.0 && low > -700.0 {
                    low -= 2.0 + 0.5 * target;
                }
                if !(low > -700.0) {
                    return nan;
                }
                Some(Roots::from_excess(m, exp(root(miss_y, low, top))))
            };
            if o.is_none() {
                return nan;
            }
            o
        };
        let turns = turned.is_some();
        let (b, excess, sweep, periapsis, time) = match turned {
            Some(o) => (
                o.b,
                o.excess,
                self.sweep_roots(&o, r_e) + self.sweep_roots(&o, r_o),
                o.rp,
                self.time_roots(&o, r_e) + self.time_roots(&o, r_o),
            ),
            None => {
                let b = if target == 0.0 {
                    0.0
                } else {
                    root(|b| self.sweep_between(b, near, far) - target, 0.0, b_edge)
                };
                (
                    b,
                    (b - bc) / bc,
                    self.sweep_between(b, near, far),
                    f64::NAN,
                    self.time_between(b, near, far),
                )
            }
        };
        let so = (b * self.static_rate(r_o) / r_o).min(1.0);
        let se = (b * self.static_rate(r_e) / r_e).min(1.0);
        let co = sqrt(1.0 - so * so);
        let ce = sqrt(1.0 - se * se);
        // it arrives moving outwards (the observer looks back towards the hole) if it turned or came from below
        let out_at_obs = turns || r_e < r_o;
        let out_at_emit = !turns && r_e < r_o;
        Image {
            b,
            excess,
            sweep,
            periapsis,
            time,
            sin_obs: so,
            cos_obs: if out_at_obs { co } else { -co },
            sin_emit: se,
            cos_emit: if out_at_emit { ce } else { -ce },
        }
    }

    /// The fate of a ray launched by a static observer at `r0` (outside the horizon and the surface) at angle `ψ`
    /// from the outward radial, `(sin ψ ≥ 0, cos ψ)`, past a body of surface radius `surface` (`≤ 2m` for a
    /// black hole: the ray then ends at the horizon). Any other input gives [`Fate::Absorbed`] with every field
    /// NaN.
    ///
    /// `b = r0 sin ψ / √(1 − 2m/r0)`. Outside the photon sphere an outgoing ray escapes, since nothing turns it
    /// back, and an ingoing ray escapes if it turns at a periapsis above the surface (`b > b_c` and `r_p > R`),
    /// and is absorbed otherwise: from far away, capture is `b < max(b_c, R/√(1 − 2m/R))`, the second term
    /// counting only for `R > 3m`.
    ///
    /// At or inside the photon sphere it is the other way about. The barrier `(dr/dφ)² = r⁴ P(1/r) = 0` is met only
    /// for `b > b_c`, from below, at the apoapsis `r_a = 1/u₃ < 3m`. So an ingoing ray is always absorbed, an
    /// outgoing one escapes if `b < b_c`, and one with `b > b_c` climbs to `r_a` and falls back; its `sweep` and
    /// `time` count both legs. The directions that escape are the cone `sin ψ < b_c √(1 − 2m/r0)/r0` about the
    /// outward radial. At exactly `b = b_c` an outgoing ray winds on to the photon sphere for ever: it is given as
    /// absorbed at `radius = 3m`, with infinite `sweep` and `time`. Relative accuracy about `1e-14`, but for the
    /// rounding of `b` itself near `b_c`, which moves the sweep by about `ε/|1 − b/b_c|` (tests: a 40-digit oracle).
    pub fn launch(&self, r0: f64, sin_psi: f64, cos_psi: f64, surface: f64) -> Fate {
        let m = self.m;
        let b = self.impact_parameter(r0, sin_psi);
        let end = if surface > 2.0 * m { surface } else { 2.0 * m };
        if !(r0 > end && b >= 0.0) {
            return Fate::Absorbed {
                b: f64::NAN,
                radius: f64::NAN,
                sweep: f64::NAN,
                time: f64::NAN,
            };
        }
        if !(r0 > 3.0 * m) {
            return self.launch_inside(r0, b, cos_psi >= 0.0, end);
        }
        if cos_psi >= 0.0 {
            return Fate::Escapes {
                b,
                periapsis: f64::NAN,
                sweep: self.sweep_between(b, r0, f64::INFINITY),
            };
        }
        if let Some(o) = Roots::new(m, b) {
            if o.rp > end {
                let sweep = self.sweep_roots(&o, r0) + self.sweep_roots(&o, f64::INFINITY);
                return Fate::Escapes {
                    b,
                    periapsis: o.rp,
                    sweep,
                };
            }
        }
        Fate::Absorbed {
            b,
            radius: end,
            sweep: self.sweep_between(b, end, r0),
            time: self.time_between(b, end, r0),
        }
    }

    /// [`Schwarzschild::launch`] from `end < r0 ≤ 3m`, `end ≥ 2m`.
    fn launch_inside(&self, r0: f64, b: f64, outgoing: bool, end: f64) -> Fate {
        let r_ph = 3.0 * self.m;
        if let Some(o) = Roots::new(self.m, b) {
            let (sweep, time) = self.legs_below_apoapsis(&o, r0, outgoing, end);
            return Fate::Absorbed {
                b,
                radius: end,
                sweep,
                time,
            };
        }
        if b == self.critical_impact_parameter() && (outgoing || r0 == r_ph) {
            return Fate::Absorbed {
                b,
                radius: r_ph,
                sweep: f64::INFINITY,
                time: f64::INFINITY,
            };
        }
        if outgoing {
            // in two parts, so that the peak of 1/√P at the photon sphere, which grows as b → b_c, is at their ends
            return Fate::Escapes {
                b,
                periapsis: f64::NAN,
                sweep: self.sweep_between(b, r0, r_ph) + self.sweep_between(b, r_ph, f64::INFINITY),
            };
        }
        Fate::Absorbed {
            b,
            radius: end,
            sweep: self.sweep_between(b, end, r0),
            time: self.time_inside(b, end, r0),
        }
    }

    /// Azimuth and coordinate time for a ray with `b > b_c` inside the photon sphere, from `r0` (up to the
    /// apoapsis `r_a = 1/u₃` first, if `outgoing`) down to `end`.
    ///
    /// With `u = u₃ + w²`, `P = 2m (u − u₁)(u − u₂)(u − u₃)` gives `dφ = 2 dw/√((u − u₁)(c + 2m w²))`,
    /// `c = 2m (u₃ − u₂)`: smooth through the turning point, with nothing cancelling. `c dt = dφ/(b u² (1 − 2mu))`.
    /// The leg up is `w` from `w(r0)` to 0, the leg down from 0 to `w(end)`.
    fn legs_below_apoapsis(&self, o: &Roots, r0: f64, outgoing: bool, end: f64) -> (f64, f64) {
        let m = self.m;
        // Vieta: u₁ u₂ u₃ = −1/(2m b²)
        let u3 = o.rp / (2.0 * m * o.b * o.b * o.au1);
        // 0 at the apoapsis, and for a radius that rounding put above it
        let w = |r: f64| sqrt((1.0 / r - u3).max(0.0));
        let dphi = |w: f64| {
            let u = u3 + w * w;
            2.0 / sqrt((u + o.au1) * (o.c32 + 2.0 * m * w * w))
        };
        let dt = |w: f64| {
            let u = u3 + w * w;
            dphi(w) / (o.b * u * u * (1.0 - 2.0 * m * u))
        };
        let (w0, w1) = (w(r0), w(end));
        let total = |f: &dyn Fn(f64) -> f64| {
            if outgoing {
                2.0 * integrate(f, 0.0, w0, QUAD_TOL).0 + integrate(f, w0, w1, QUAD_TOL).0
            } else {
                integrate(f, w0, w1, QUAD_TOL).0
            }
        };
        let time = if end > 2.0 * m {
            total(&dt)
        } else {
            f64::INFINITY
        };
        (total(&dphi), time)
    }

    /// Coordinate time `c Δt` for `b ≤ b_c` between `r1 < r2 ≤ 3m`, `+∞` for `r1 = 2m`: `∫ r dv/√(b² P)` in
    /// `v = ln(r − 2m)`, with [`Schwarzschild::p_captured`]'s sum for `b² P = 1 − b²(1 − 2m/r)/r²`.
    fn time_inside(&self, b: f64, r1: f64, r2: f64) -> f64 {
        let m = self.m;
        if r1 <= 2.0 * m {
            return f64::INFINITY;
        }
        let bc = self.critical_impact_parameter();
        integrate(
            |v| {
                let r = 2.0 * m + libm::exp(v);
                let u = 1.0 / r;
                let d = u - 1.0 / (3.0 * m);
                let p = (bc - b) * (bc + b) / (bc * bc)
                    + 2.0 * m * b * b * d * d * (u + 1.0 / (6.0 * m));
                r / sqrt(p)
            },
            log(r1 - 2.0 * m),
            log(r2 - 2.0 * m),
            QUAD_TOL,
        )
        .0
    }
}

#[cfg(test)]
mod tests {
    /// Lost digits at large |s| would keep the quadrature near b_c subdividing down to its limit of 400 intervals.
    #[test]
    fn one_exponential_gives_sinh_and_cosh() {
        for k in -400..=400 {
            let s = f64::from(k) * 0.0625;
            let (sh, ch) = super::sinh_cosh(s);
            assert!(
                (sh - libm::sinh(s)).abs() <= 6e-16 * libm::sinh(s).abs(),
                "{s}"
            );
            assert!((ch - libm::cosh(s)).abs() <= 6e-16 * libm::cosh(s), "{s}");
        }
        assert_eq!(super::sinh_cosh(1e-300).0, 1e-300);
    }
}
