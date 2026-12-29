//! One Kerr null geodesic from a camera to the celestial sphere, in closed form (Boyer–Lindquist, `M = 1`).
//!
//! The back ray leaves the camera along the viewing direction `d` (unit, in the camera's ZAMO frame,
//! components on `(e_r, e_θ, e_φ)`). With `λ = L/E`, `η = Q/E²` and Mino time `τ` (`dτ = dλ_aff/Σ`):
//!
//! * radial: `(dr/dτ)² = R(r) = r⁴ + (a² − η − λ²) r² + 2(η + (λ − a)²) r − a²η`; the Mino time to infinity
//!   `G = ∫ dr/√R` is Carlson's `2 R_F(U₁₂², U₁₃², U₁₄²)` with `U_ij = Y_iY_j + Y_kY_l`, `Y_i = √(y − r_i)`
//!   (Carlson 1988, *Math. Comp.* 51, 267, eq. 2.36 with `x → ∞`; complex roots in conjugate pairs);
//! * polar, `u = cos θ`: `(du/dτ)² = a²(u₊ − u²)(u² − u₋)`, solved by `u = √u₊ cn(ψ | m)` (`η > 0`) or
//!   `u = ±√u₊ dn(ψ | m)` (`η < 0`, vortical), `ψ = ψ₀ ± κ τ`; the final `θ` follows from `ψ₀ ± κ G` (DLMF
//!   22.13, 22.6), with no integration;
//! * azimuthal: `dφ/dτ = a(2r − aλ)/Δ + λ/sin²θ`. The polar part is a Legendre `Π` with positive characteristic
//!   (written in the shifted variable `χ = ψ − K` so nothing cancels near the poles); the radial part is
//!   `f(r_c) G` plus `∫ (f(r) − f(r_c))/√R`, a bounded integrand singular only at the
//!   roots of `R` and the horizons, which are known, so Gauss–Legendre panels sized from them do it with no search.
//!
//! Every closed form is checked against an mpmath ODE oracle and GRKit's independent Kerr integrator in the tests.
//! The ray decides nothing physical; it only draws.

use super::cx::C64;
use super::ell::{rf, rf_c, Jac};
use super::quad::{gauss, gauss_batch, reach, LANES};
use super::roots::{roots, Roots};
use core::f64::consts::PI;

/// A Kerr hole of unit mass and spin `a` (`|a| < 1`).
#[derive(Clone, Copy, Debug)]
pub struct Hole {
    /// spin `a = J/M`
    pub a: f64,
    /// outer horizon `r₊ = 1 + √(1 − a²)`
    pub rp: f64,
}

impl Hole {
    /// `|a| < 1`
    pub fn new(a: f64) -> Self {
        Hole {
            a,
            rp: 1.0 + (1.0 - a * a).max(0.0).sqrt(),
        }
    }
}

/// A camera position `(r, θ)` (BL; `φ = 0`) with its ZAMO frame.
#[derive(Clone, Copy, Debug)]
pub struct Station {
    /// BL radius
    pub r: f64,
    /// `cos θ`
    pub u: f64,
    /// `sin θ` (`> 0`)
    pub s: f64,
    pub(crate) alpha: f64,
    pub(crate) omega: f64,
    pub(crate) varpi: f64,
    pub(crate) sig: f64,
}

impl Station {
    /// ZAMO at `(r, θ)`; `θ` is kept at least `1e-9` from the axis, where the ZAMO frame degenerates.
    pub fn new(hole: &Hole, r: f64, theta: f64) -> Self {
        let th = theta.clamp(1e-9, PI - 1e-9);
        let (s, u) = (libm::sin(th), libm::cos(th));
        let a = hole.a;
        let sig = r * r + a * a * u * u;
        let del = r * r - 2.0 * r + a * a;
        let big = (r * r + a * a) * (r * r + a * a) - a * a * del * s * s;
        Station {
            r,
            u,
            s,
            alpha: (sig * del / big).sqrt(),
            omega: 2.0 * a * r / big,
            varpi: (big / sig).sqrt() * s,
            sig,
        }
    }
}

impl Station {
    /// ZAMO lapse `α = √(ΣΔ/A)`
    pub fn alpha(&self) -> f64 {
        self.alpha
    }
    /// frame-dragging angular velocity `ω = 2ar/A`
    pub fn omega(&self) -> f64 {
        self.omega
    }
    /// cylindrical radius `ϖ = √(A/Σ) sin θ`
    pub fn varpi(&self) -> f64 {
        self.varpi
    }
    /// `Σ = r² + a² cos²θ`
    pub fn sig(&self) -> f64 {
        self.sig
    }
}

/// Where a back-traced pixel ray ends.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Fate {
    /// it falls through the horizon (or starts with `E ≤ 0` in the ergoregion)
    Captured,
    /// it reaches infinity from the sky direction `dir` (unit; spin axis `z`, camera at `φ = 0`)
    Sky {
        /// unit direction of the source on the celestial sphere
        dir: [f64; 3],
        /// polar half-oscillations, `⌊κG/2K⌋` (at `a = 0`, `⌊sweep/π⌋`): 0 direct, 1 first lensed image, 2+ rings
        order: u32,
    },
}

/// Diagnostics of one ray (for tests and the oracle).
#[derive(Clone, Copy, Debug, Default)]
pub struct Trace {
    /// `λ = L/E`
    pub lambda: f64,
    /// `η = Q/E²`
    pub eta: f64,
    /// Mino time from the camera to infinity
    pub g: f64,
    /// `∫ a(2r − aλ)/Δ dτ`
    pub phi_r: f64,
    /// `λ ∫ dτ / sin²θ`
    pub phi_t: f64,
    /// final `cos θ`
    pub u: f64,
    /// final `sin θ`
    pub s: f64,
    /// quadrature evaluations
    pub evals: u32,
}

#[derive(Clone, Copy)]
enum Centre {
    Real(f64),
    Pair(C64),
    Free(f64),
}

pub(crate) struct Radial {
    reals: [f64; 4],
    nr: usize,
    pairs: [C64; 2],
    np: usize,
}

impl Radial {
    pub(crate) fn new(r: Roots) -> Self {
        let z = C64::re(0.0);
        match r {
            Roots::Four(x) => Radial {
                reals: x,
                nr: 4,
                pairs: [z, z],
                np: 0,
            },
            Roots::Two(x, p) => Radial {
                reals: [x[0], x[1], 0.0, 0.0],
                nr: 2,
                pairs: [p, z],
                np: 1,
            },
            Roots::None(p, q) => Radial {
                reals: [0.0; 4],
                nr: 0,
                pairs: [p, q],
                np: 2,
            },
        }
    }

    pub(crate) fn rmax(&self) -> Option<f64> {
        (self.nr > 0).then(|| self.reals[self.nr - 1])
    }

    /// `∫_y^∞ dr/√R` for `y` at or above every real root (Carlson's four-factor `R_F`).
    pub(crate) fn mino(&self, y: f64) -> f64 {
        match self.np {
            0 => {
                let yv: [f64; 4] = core::array::from_fn(|i| (y - self.reals[i]).max(0.0).sqrt());
                let u12 = yv[0] * yv[1] + yv[2] * yv[3];
                let u13 = yv[0] * yv[2] + yv[1] * yv[3];
                let u14 = yv[0] * yv[3] + yv[1] * yv[2];
                2.0 * rf(u12 * u12, u13 * u13, u14 * u14)
            }
            1 => {
                let y1 = (y - self.reals[0]).max(0.0).sqrt();
                let y2 = (y - self.reals[1]).max(0.0).sqrt();
                let yz = (C64::re(y) - self.pairs[0]).sqrt();
                let yzb = C64::new(yz.re, -yz.im);
                let u12 = y1 * y2 + (yz.re * yz.re + yz.im * yz.im);
                let u13 = yz.scale(y1) + yzb.scale(y2);
                let u14 = yzb.scale(y1) + yz.scale(y2);
                2.0 * rf_c(C64::re(u12 * u12), u13 * u13, u14 * u14).re
            }
            _ => {
                let y1 = (C64::re(y) - self.pairs[0]).sqrt();
                let y3 = (C64::re(y) - self.pairs[1]).sqrt();
                let u12 = y1.abs() * y1.abs() + y3.abs() * y3.abs();
                let u13 = 2.0 * (y1 * y3).re;
                let u14 = 2.0 * (y1 * C64::new(y3.re, -y3.im)).re;
                2.0 * rf(u12 * u12, u13 * u13, u14 * u14)
            }
        }
    }

    /// The radius at which [`Radial::mino`] is `g > 0`, on the way in from infinity: the integral inverted in closed
    /// form by Jacobi functions (Gralla & Lupsasca 2020, *Phys. Rev. D* 101, 044032, App. B).
    ///
    /// With real roots the amplitude is measured from the largest of them, `r₄`, so a radius near a turning point is
    /// found as `r₄` plus something small and keeps its digits. A few roundings in general, more when two roots are
    /// close and `m → 1`: `Path::r_at` follows it with a Newton step on `mino` itself.
    pub(crate) fn radius(&self, g: f64) -> f64 {
        match self.np {
            0 => {
                let [r1, r2, r3, r4] = self.reals;
                let (r31, r42, r32) = (r3 - r1, r4 - r2, r3 - r2);
                let (r41, r43, r21) = (r4 - r1, r4 - r3, r2 - r1);
                let den = r31 * r42;
                let j = Jac::new(r32 * r41 / den, r43 * r21 / den);
                let (s, _, _) = j.sncndn(0.5 * den.sqrt() * (self.mino(r4) - g));
                let s2 = s * s;
                r4 + r43 * r41 * s2 / (r31 - r41 * s2)
            }
            1 => {
                let (r1, r2, p) = (self.reals[0], self.reals[1], self.pairs[0]);
                let a = ((p.re - r2) * (p.re - r2) + p.im * p.im).sqrt();
                let b = ((p.re - r1) * (p.re - r1) + p.im * p.im).sqrt();
                let r21 = r2 - r1;
                let den = 4.0 * a * b;
                let m = ((a + b) * (a + b) - r21 * r21) / den;
                let mc = (r21 * r21 - (a - b) * (a - b)) / den;
                let j = Jac::new(m, mc);
                let (s, c, _) = j.sncndn((a * b).sqrt() * (self.mino(r2) - g));
                // 1 − cn without cancellation
                let less = if c > 0.0 { s * s / (1.0 + c) } else { 1.0 - c };
                r2 + a * r21 * less / ((b - a) + (b + a) * c)
            }
            _ => {
                // the pairs are −β ± i a₁ and β ± i a₂ (the quartic has no cubic term); the amplitude is measured from
                // infinity, round the centre of the wider pair
                let (a1, a2, be) = (self.pairs[0].im, self.pairs[1].im, self.pairs[1].re);
                let c1 = ((a1 - a2) * (a1 - a2) + 4.0 * be * be).sqrt();
                let c2 = ((a1 + a2) * (a1 + a2) + 4.0 * be * be).sqrt();
                let sum = c1 + c2;
                let j = Jac::new(
                    4.0 * c1 * c2 / (sum * sum),
                    (c2 - c1) * (c2 - c1) / (sum * sum),
                );
                let (be, w, sign) = if a2 >= a1 {
                    (be, a2, -1.0)
                } else {
                    (-be, a1, 1.0)
                };
                let g0 = sign
                    * ((4.0 * w * w - (c1 - c2) * (c1 - c2)) / (sum * sum - 4.0 * w * w)).sqrt();
                let from = j.f(core::f64::consts::FRAC_PI_2 + libm::atan(g0));
                let (s, c, _) = j.sncndn(from - 0.5 * sum * g);
                be + w * (s - g0 * c) / (c + g0 * s)
            }
        }
    }

    /// `√R(r)`, `d ln R/dr` and `Σ 1/|r − rᵢ|²`, from the roots, without the cancellation of the expanded quartic near
    /// one of them, for `r` above every real root.
    pub(crate) fn sqrt_r(&self, r: f64) -> (f64, f64, f64) {
        let (mut prod, mut dln, mut sum) = (1.0, 0.0, 0.0);
        for x in &self.reals[..self.nr] {
            prod *= r - x;
            dln += 1.0 / (r - x);
            sum += 1.0 / ((r - x) * (r - x));
        }
        for z in &self.pairs[..self.np] {
            let d = r - z.re;
            let m2 = d * d + z.im * z.im;
            prod *= m2;
            dln += 2.0 * d / m2;
            sum += 2.0 / m2;
        }
        (prod.max(0.0).sqrt(), dln, sum)
    }

    /// `(r − r_c)/√R(r)` without cancellation, for `r` above every real root.
    fn q(&self, centre: Centre, r: f64) -> f64 {
        let mut prod = 1.0;
        let mut num = 1.0;
        let mut done_c = false;
        for i in 0..self.nr {
            let d = r - self.reals[i];
            if let Centre::Real(rc) = centre {
                if !done_c && self.reals[i] == rc {
                    num = d.max(0.0).sqrt();
                    done_c = true;
                    continue;
                }
            }
            prod *= d;
        }
        for i in 0..self.np {
            let z = self.pairs[i];
            let m2 = (r - z.re) * (r - z.re) + z.im * z.im;
            if let Centre::Pair(zc) = centre {
                if !done_c && z == zc {
                    num = (r - z.re) / m2.sqrt();
                    done_c = true;
                    continue;
                }
            }
            prod *= m2;
        }
        match centre {
            Centre::Free(rc) => (r - rc) / prod.max(0.0).sqrt(),
            _ => num / prod.max(0.0).sqrt(),
        }
    }
}

/// The radial-φ remainder integrand `g(r) = a q(r) (2Δ_c − k₂(r + r_c − 2)) / (Δ Δ_c)`, `q = (r − r_c)/√R`,
/// in scalar form (the reference) and a panel at a time ([`LANES`] lanes). The batched form computes, in every
/// lane, the very operations of the scalar form in the same order, so the two agree bit for bit.
struct Remainder<'a> {
    a: f64,
    rad: &'a Radial,
    centre: Centre,
    rc: f64,
    delc: f64,
    k2: f64,
    // the factors of √R that are not the centre's, in the scalar loop's order
    reals: [f64; 4],
    nr: usize,
    pairs: [C64; 2],
    np: usize,
    // how the centre's own factor enters the numerator
    num: Num,
}

#[derive(Clone, Copy)]
enum Num {
    One,
    Sqrt(f64),
    Pair(C64),
    Lin(f64),
}

impl<'a> Remainder<'a> {
    fn new(a: f64, rad: &'a Radial, centre: Centre, rc: f64, delc: f64, k2: f64) -> Self {
        let mut reals = [0.0; 4];
        let mut pairs = [C64::re(0.0); 2];
        let (mut nr, mut np) = (0, 0);
        let mut num = match centre {
            Centre::Free(x) => Num::Lin(x),
            _ => Num::One,
        };
        let mut done_c = false;
        for i in 0..rad.nr {
            if let Centre::Real(x) = centre {
                if !done_c && rad.reals[i] == x {
                    num = Num::Sqrt(rad.reals[i]);
                    done_c = true;
                    continue;
                }
            }
            reals[nr] = rad.reals[i];
            nr += 1;
        }
        for i in 0..rad.np {
            if let Centre::Pair(zc) = centre {
                if !done_c && rad.pairs[i] == zc {
                    num = Num::Pair(rad.pairs[i]);
                    done_c = true;
                    continue;
                }
            }
            pairs[np] = rad.pairs[i];
            np += 1;
        }
        Remainder {
            a,
            rad,
            centre,
            rc,
            delc,
            k2,
            reals,
            nr,
            pairs,
            np,
            num,
        }
    }

    /// Scalar reference.
    fn g(&self, r: f64) -> f64 {
        let (a, rc, delc, k2) = (self.a, self.rc, self.delc, self.k2);
        let del = r * r - 2.0 * r + a * a;
        a * self.rad.q(self.centre, r) * (2.0 * delc - k2 * (r + rc - 2.0)) / (del * delc)
    }

    /// `y[j] = g(r[j])`.
    #[inline(always)]
    fn g_batch(&self, r: &[f64; LANES], y: &mut [f64; LANES]) {
        let (a, rc, delc, k2) = (self.a, self.rc, self.delc, self.k2);
        let mut prod = [1.0f64; LANES];
        for &x in &self.reals[..self.nr] {
            for j in 0..LANES {
                prod[j] *= r[j] - x;
            }
        }
        for &z in &self.pairs[..self.np] {
            for j in 0..LANES {
                let d = r[j] - z.re;
                prod[j] *= d * d + z.im * z.im;
            }
        }
        let mut num = [1.0f64; LANES];
        match self.num {
            Num::One => {}
            Num::Sqrt(x) => {
                for j in 0..LANES {
                    num[j] = (r[j] - x).max(0.0).sqrt();
                }
            }
            Num::Pair(z) => {
                for j in 0..LANES {
                    let d = r[j] - z.re;
                    num[j] = d / (d * d + z.im * z.im).sqrt();
                }
            }
            Num::Lin(x) => {
                for j in 0..LANES {
                    num[j] = r[j] - x;
                }
            }
        }
        for j in 0..LANES {
            let q = num[j] / prod[j].max(0.0).sqrt();
            let rj = r[j];
            let del = rj * rj - 2.0 * rj + a * a;
            y[j] = a * q * (2.0 * delc - k2 * (rj + rc - 2.0)) / (del * delc);
        }
    }

    /// `∫ g dr` along the whole path: in from `ro` to `lo` if it `turn`s there, and out to infinity.
    ///
    /// In `w = √(r − lo)`, which removes the square root at a turning point, and from some way out in `s = 1/w`, whose
    /// panel reaches infinity. `g` is singular at the other roots of `R` and at the horizons and nowhere else, so each
    /// panel is as long as they allow ([`reach`]): two or three for most legs, a few more the closer the ray comes to a
    /// photon orbit, and never a search.
    fn along(&self, lo: f64, ro: Option<f64>, hole_poles: [f64; 2], quad: Quad) -> (f64, u32) {
        // the singular points in w, those with Re w >= 0
        let mut at = [C64::re(0.0); 6];
        let mut n = 0;
        let mut push = |z: C64| {
            at[n] = (z - C64::re(lo)).sqrt();
            n += 1;
        };
        for r in hole_poles {
            push(C64::re(r));
        }
        for &x in &self.rad.reals[..self.rad.nr] {
            // at a turning point w takes the root away
            if x != lo {
                push(C64::re(x));
            }
        }
        for &z in &self.rad.pairs[..self.rad.np] {
            push(z);
        }
        let at = &at[..n];
        let shortest = |f: &dyn Fn(C64) -> C64| {
            at.iter()
                .map(|p| reach(f(*p)))
                .fold(f64::INFINITY, |a, b| if b < a { b } else { a })
        };

        let mut evals = 0;
        // w from a to b, or s if `far`
        let mut panel = |a: f64, b: f64, far: bool| -> f64 {
            let parts = if quad == Quad::Fine { 4 } else { 1 };
            let step = (b - a) / parts as f64;
            let mut sum = 0.0;
            for k in 0..parts {
                let (a, b) = (a + step * k as f64, a + step * (k + 1) as f64);
                evals += LANES as u32;
                sum += if quad == Quad::Scalar {
                    gauss(
                        |x| {
                            let w = if far { 1.0 / x } else { x };
                            let g = self.g(lo + w * w) * 2.0 * w;
                            if far {
                                g * (w * w)
                            } else {
                                g
                            }
                        },
                        a,
                        b,
                    )
                } else {
                    gauss_batch(
                        |x: &[f64; LANES], y: &mut [f64; LANES]| {
                            let mut w = *x;
                            if far {
                                for w in &mut w {
                                    *w = 1.0 / *w;
                                }
                            }
                            let mut r = [0.0; LANES];
                            for j in 0..LANES {
                                r[j] = lo + w[j] * w[j];
                            }
                            self.g_batch(&r, y);
                            for j in 0..LANES {
                                y[j] = y[j] * 2.0 * w[j];
                            }
                            if far {
                                for j in 0..LANES {
                                    y[j] *= w[j] * w[j];
                                }
                            }
                        },
                        a,
                        b,
                    )
                };
            }
            sum
        };
        // s from 0 to `s1` is one panel; w runs up to its other end
        let s1 = shortest(&|p| C64::re(1.0) / p);
        let w1 = 1.0 / s1;
        let mut inner = |from: f64, to: f64| {
            inner_panels(
                from,
                to,
                |a| shortest(&|p| p - C64::re(a)),
                |a, b| panel(a, b, false),
            )
        };
        let total = match ro.map(|ro| (ro - lo).max(0.0).sqrt()) {
            Some(wo) if wo > 0.0 && wo < w1 => {
                let near = inner(0.0, wo);
                2.0 * near + inner(wo, w1) + panel(0.0, s1, true)
            }
            Some(wo) if wo > 0.0 => {
                let near = inner(0.0, w1);
                2.0 * (near + panel(1.0 / wo, s1, true)) + panel(0.0, 1.0 / wo, true)
            }
            _ => inner(0.0, w1) + panel(0.0, s1, true),
        };
        (total, evals)
    }
}

// KerrPanels.inner: after 200 advances, the last panel must finish.
// Its width can exceed the proposed reach. The work limit alone gives
// no accuracy guarantee for that panel.
#[inline]
fn inner_panels(
    mut a: f64,
    to: f64,
    mut reach_at: impl FnMut(f64) -> f64,
    mut panel: impl FnMut(f64, f64) -> f64,
) -> f64 {
    let mut sum = 0.0;
    for k in 0..=200 {
        let mut b = a + reach_at(a);
        if b >= to || b.is_nan() || k == 200 {
            b = to;
        }
        sum += panel(a, b);
        if b == to {
            break;
        }
        a = b;
    }
    sum
}

#[test]
fn ordinary_and_forced_panels() {
    // A constant integrand measures the covered length independently.
    for (stop, count, oversized) in [(5.5, 6, 0), (201.0, 201, 0), (202.0, 201, 1)] {
        let (mut panels, mut wide) = (0, 0);
        let length = inner_panels(
            0.0,
            stop,
            |_| 1.0,
            |a, b| {
                panels += 1;
                wide += i32::from(b - a > 1.0);
                b - a
            },
        );
        assert_eq!((length, panels, wide), (stop, count, oversized));
    }
    // A positive reach smaller than a spacing can leave the start
    // unchanged. A non-finite proposed endpoint also needs a guard.
    let a = (1_u64 << 60) as f64;
    for (reach, count) in [(1.0, 201), (f64::NAN, 1)] {
        let mut panels = 0;
        let length = inner_panels(
            a,
            a + 256.0,
            |_| reach,
            |x, y| {
                panels += 1;
                y - x
            },
        );
        assert_eq!((length, panels), (256.0, count));
    }
}

/// How the radial-φ remainder is integrated: [`Quad::Batch`] (the default, SIMD-friendly) or the scalar
/// reference [`Quad::Scalar`]. They agree bit for bit (tested).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Quad {
    /// a Gauss–Legendre panel per call, lanes in SIMD registers where the target has them
    #[default]
    Batch,
    /// one node per call: the reference
    Scalar,
    /// every panel in four: the check on their length
    Fine,
}

/// Trace the back ray that leaves `station` along `d` (unit, ZAMO components `(d_r, d_θ, d_φ)`).
pub fn trace(hole: &Hole, st: &Station, d: [f64; 3]) -> (Fate, Trace) {
    trace_with(hole, st, d, Quad::Batch)
}

/// [`trace`] with a choice of remainder quadrature (for the bit-identity tests and the oracle).
pub fn trace_with(hole: &Hole, st: &Station, d: [f64; 3], quad: Quad) -> (Fate, Trace) {
    let a = hole.a;
    let mut tr = Trace::default();
    // The photon arriving at the camera travels along −d. Constants per unit local energy:
    let e = st.alpha - st.omega * st.varpi * d[2];
    if e.is_nan() || e <= 0.0 {
        return (Fate::Captured, tr);
    }
    let lam = -st.varpi * d[2] / e;
    let qth = -st.sig.sqrt() * d[1] / e; // p_θ / E
    let eta = qth * qth + st.u * st.u * (lam * lam / (st.s * st.s) - a * a);
    tr.lambda = lam;
    tr.eta = eta;

    // ---- radial ----
    let ca = a * a - eta - lam * lam;
    let cb = 2.0 * (eta + (lam - a) * (lam - a));
    let cc = -a * a * eta;
    let rad = Radial::new(roots(ca, cb, cc));
    let ro = st.r;
    let tol_r = 1e-12 * ro;
    let rmax = rad.rmax();
    // `lo`: the lowest radius on the path; `turn`: whether the ray first goes inward to `lo`.
    let (lo, turn) = if d[0] >= 0.0 {
        match rmax {
            Some(x) if x > ro + tol_r => return (Fate::Captured, tr),
            _ => (ro, false),
        }
    } else {
        match rmax {
            Some(x) if x > hole.rp && x <= ro + tol_r => (x.min(ro), true),
            _ => return (Fate::Captured, tr),
        }
    };
    let g_total = if turn {
        2.0 * rad.mino(lo) - rad.mino(ro)
    } else {
        rad.mino(ro)
    };
    tr.g = g_total;

    // radial φ: f(r) = a(2r − aλ)/Δ, split as f(r_c) G + ∫ (f − f(r_c))/√R
    let mut centre = Centre::Free(lo);
    if let Some(x) = rmax {
        if x > hole.rp {
            centre = Centre::Real(x);
        }
    }
    if let Centre::Free(_) = centre {
        let mut best: Option<C64> = None;
        for i in 0..rad.np {
            let z = rad.pairs[i];
            if best.is_none_or(|b| z.re > b.re) {
                best = Some(z);
            }
        }
        if let Some(z) = best {
            if z.re > hole.rp + 0.01 * (1.0 - hole.rp + 1.0) {
                centre = Centre::Pair(z);
            }
        }
    }
    let rc = match centre {
        Centre::Real(x) | Centre::Free(x) => x,
        Centre::Pair(z) => z.re,
    };
    let delc = rc * rc - 2.0 * rc + a * a;
    let k2 = 2.0 * rc - a * lam;
    let fc = a * k2 / delc;
    let remf = Remainder::new(a, &rad, centre, rc, delc, k2);
    let (mut rem, mut evals) = (0.0, 0);
    if a != 0.0 {
        let poles = [hole.rp, a * a / hole.rp];
        (rem, evals) = remf.along(lo, turn.then_some(ro), poles, quad);
    }
    tr.phi_r = if a != 0.0 { fc * g_total + rem } else { 0.0 };
    tr.evals = evals;

    // ---- polar ----
    let s_th = if d[1] >= 0.0 { 1.0 } else { -1.0 };
    let uo = st.u;
    let ssum = eta + lam * lam - a * a;
    let disc = (ssum * ssum + 4.0 * a * a * eta).max(0.0);
    let sd = disc.sqrt();
    let (u_end, s_end, phi_t, order);
    let vortical = a != 0.0 && (eta < 0.0 || (eta == 0.0 && ssum < 0.0));
    if !vortical {
        let (xp, xm) = if ssum >= 0.0 {
            let xm = -0.5 * (ssum + sd);
            (if xm != 0.0 { -a * a * eta / xm } else { 0.0 }, xm)
        } else {
            let xp = 0.5 * (-ssum + sd);
            (xp, -a * a * eta / xp)
        };
        let xm = xm.min(-1e-300);
        let up = (-eta / xm).clamp(0.0, 1.0);
        let t = eta - lam * lam + a * a;
        let upc = if t >= 0.0 {
            2.0 * lam * lam * eta / ((t + sd) * (-xm))
        } else {
            (sd - t) / (2.0 * (-xm))
        }
        .clamp(0.0, 1.0);
        let span = xp - xm;
        let (m, mc, kap) = (xp / span, -xm / span, span.sqrt());
        let jac = Jac::new(m, mc);
        let k = jac.k;
        // ψ₀: cn ψ₀ = u_o/√u₊, ψ₀ ∈ [0, 2K]
        let gap = (st.s * st.s * qth * qth / (a * a * uo * uo - xm)).max(0.0); // u₊ − u_o²
        let psi0 = if up > 0.0 {
            jac.f(libm::atan2(gap.sqrt(), uo))
        } else {
            k
        };
        let psi1 = psi0 + s_th * kap * g_total;
        let (sn1, cn1, _) = jac.sncndn(psi1);
        let sq = up.sqrt();
        u_end = sq * cn1;
        let one_m_abs = upc / (1.0 + sq) + sq * sn1 * sn1 / (1.0 + cn1.abs());
        s_end = (one_m_abs * (1.0 + u_end.abs())).sqrt();
        order = (kap * g_total / (2.0 * k)) as u32;
        let (chi0, chi1) = (psi0 - k, psi1 - k);
        phi_t = if up == 0.0 {
            lam * g_total
        } else {
            let n = m + up * mc;
            let nc = upc * mc;
            if nc > 0.0 && lam != 0.0 {
                let pic = jac.pi_c(n, nc);
                let h = |chi: f64| m / n * chi + up * mc / n * jac.pi_w(n, nc, chi, pic);
                lam * s_th * (h(chi1) - h(chi0)) / kap
            } else {
                // λ = 0: the ray crosses the axis; φ jumps by π at each crossing (χ ≡ K mod 2K)
                let cnt = |chi: f64| libm::floor((chi + k) / (2.0 * k));
                PI * (cnt(chi1) - cnt(chi0)).abs()
            }
        };
    } else {
        let xp = 0.5 * (-ssum + sd);
        let xm = (-a * a * eta / xp).max(1e-300 * xp);
        let up = xp / (a * a);
        let um = xm / (a * a);
        let den = 2.0 * a * a + ssum + sd;
        let upc = if den > 0.0 {
            2.0 * lam * lam / den
        } else {
            1.0 - up
        };
        let (m, mc, kap) = ((xp - xm) / xp, xm / xp, xp.sqrt());
        let jac = Jac::new(m, mc);
        let k = jac.k;
        let sv = if uo >= 0.0 { 1.0 } else { -1.0 };
        let psi0 = if xp <= xm {
            0.0
        } else {
            let x0 = a * a * uo * uo;
            let span = xp - xm;
            let (sn2, cn2) = if x0 >= 0.5 * (xp + xm) {
                let gap = (st.s * st.s * qth * qth / (x0 - xm)).max(0.0);
                (
                    (gap / (up * m)).clamp(0.0, 1.0),
                    ((x0 - xm) / span).clamp(0.0, 1.0),
                )
            } else {
                let low = (st.s * st.s * qth * qth / (xp - x0)).max(0.0);
                (
                    ((xp - x0) / span).clamp(0.0, 1.0),
                    (low / (up * m)).clamp(0.0, 1.0),
                )
            };
            jac.f(libm::atan2(sn2.sqrt(), cn2.sqrt()))
        };
        let psi1 = psi0 + s_th * sv * kap * g_total;
        let (sn1, _, dn1) = jac.sncndn(psi1);
        u_end = sv * up.sqrt() * dn1;
        s_end = (upc + up * m * sn1 * sn1).max(0.0).sqrt();
        order = (kap * g_total / (2.0 * k)) as u32;
        let p = 1.0 - um;
        let n = m / p;
        let nc = um * upc / (up * p);
        phi_t = if nc > 0.0 && lam != 0.0 {
            let pic = jac.pi_c(n, nc);
            let h = |chi: f64| chi + um / p * jac.pi_w(n, nc, chi, pic);
            lam * s_th * sv * (h(psi1 - k) - h(psi0 - k)) / kap
        } else {
            // λ = 0: the ray reaches the axis (u = ±1, dn = 1) at ψ ≡ 0 (mod 2K); φ jumps by π per crossing
            let cnt = |psi: f64| libm::floor(psi / (2.0 * k));
            PI * (cnt(psi1) - cnt(psi0)).abs()
        };
    }
    tr.phi_t = phi_t;
    tr.u = u_end;
    tr.s = s_end;
    let phi = -(tr.phi_r + phi_t);
    let (sp, cp) = (libm::sin(phi), libm::cos(phi));
    let n = (s_end * s_end + u_end * u_end).sqrt();
    (
        Fate::Sky {
            dir: [s_end * cp / n, s_end * sp / n, u_end / n],
            order,
        },
        tr,
    )
}
