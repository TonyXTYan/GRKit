//! Kerr quasi-normal modes of spin weight s = −2 by Leaver's continued fractions. Exact.
//!
//! ## Equations (Leaver 1985, Proc. R. Soc. A 402, 285; units 2M = 1 inside this module)
//!
//! With `h ∝ e^{−iωt + imφ}` and the separation constant `A` (`A = l(l+1) − s(s+1)` at `aω = 0`), the angular
//! function is a series whose coefficients obey a three-term recurrence. With `c = aω`, `k₁ = |m − s|/2`,
//! `k₂ = |m + s|/2`:
//!
//! ```text
//!     α_n = −2(n + 1)(n + 2k₁ + 1)
//!     β_n = n(n − 1) + 2n(k₁ + k₂ + 1 − 2c) − [2c(2k₁ + s + 1) − (k₁ + k₂)(k₁ + k₂ + 1)] − [c² + s(s + 1) + A]
//!     γ_n = 2c(n + k₁ + k₂ + s)
//! ```
//!
//! and the radial function likewise, with `b = √(1 − 4a²)` and
//!
//! ```text
//!     c₀ = 1 − s − iω − (2i/b)(ω/2 − am)
//!     c₁ = −4 + 2iω(2 + b) + (4i/b)(ω/2 − am)
//!     c₂ = s + 3 − 3iω − (2i/b)(ω/2 − am)
//!     c₃ = ω²(4 + 2b − a²) − 2amω − s − 1 + (2 + b)iω − A + ((4ω + 2i)/b)(ω/2 − am)
//!     c₄ = s + 1 − 2ω² − (2s + 3)iω − ((4ω + 2i)/b)(ω/2 − am)
//!     α_n = n² + (c₀ + 1)n + c₀,   β_n = −2n² + (c₁ + 2)n + c₃,   γ_n = n² + (c₂ − 3)n + c₄ − c₂ + 2.
//! ```
//!
//! A mode is a pair (ω, A) at which both minimal-solution conditions hold:
//! `0 = β₀ − α₀γ₁/(β₁ − α₁γ₂/(β₂ − …))` for each recurrence. The radial condition is taken in its n-th inversion
//! for the n-th overtone, as Leaver advises. Both are solved together by Newton's method in (ω, A), continued in
//! the spin from the Schwarzschild values in small steps, so each mode is followed along its own branch.
//!
//! Outside this module the units are M = 1 (`Mω`, `a/M`); inside, `ω_L = 2Mω`, `a_L = a/2M`.

use crate::method::{Evaluation, Kind, Method, MethodInfo};

#[derive(Clone, Copy, Debug, PartialEq)]
struct C {
    re: f64,
    im: f64,
}

impl C {
    const fn new(re: f64, im: f64) -> C {
        C { re, im }
    }
    fn r(x: f64) -> C {
        C::new(x, 0.0)
    }
    fn abs(self) -> f64 {
        libm::hypot(self.re, self.im)
    }
}
impl core::ops::Add for C {
    type Output = C;
    fn add(self, o: C) -> C {
        C::new(self.re + o.re, self.im + o.im)
    }
}
impl core::ops::Sub for C {
    type Output = C;
    fn sub(self, o: C) -> C {
        C::new(self.re - o.re, self.im - o.im)
    }
}
impl core::ops::Mul for C {
    type Output = C;
    fn mul(self, o: C) -> C {
        C::new(
            self.re * o.re - self.im * o.im,
            self.re * o.im + self.im * o.re,
        )
    }
}
impl core::ops::Div for C {
    type Output = C;
    fn div(self, o: C) -> C {
        let d = o.re * o.re + o.im * o.im;
        C::new(
            (self.re * o.re + self.im * o.im) / d,
            (self.im * o.re - self.re * o.im) / d,
        )
    }
}
impl core::ops::Mul<f64> for C {
    type Output = C;
    fn mul(self, o: f64) -> C {
        C::new(self.re * o, self.im * o)
    }
}

const I: C = C::new(0.0, 1.0);

/// Residual of a three-term recurrence's minimal-solution condition in its `k`-th inversion, depth `depth`.
fn cf(
    alpha: impl Fn(f64) -> C,
    beta: impl Fn(f64) -> C,
    gamma: impl Fn(f64) -> C,
    k: usize,
    depth: usize,
) -> C {
    // Tail: α_k γ_{k+1}/(β_{k+1} − α_{k+1} γ_{k+2}/(…)), from the bottom up.
    let mut t = C::r(0.0);
    for n in (k + 1..=depth).rev() {
        let n = n as f64;
        t = alpha(n - 1.0) * gamma(n) / (beta(n) - t);
    }
    // Head: β_k − α_{k−1}γ_k/(β_{k−1} − … α₀γ₁/β₀).
    let mut h = beta(0.0);
    for n in 1..=k {
        let n = n as f64;
        h = beta(n) - alpha(n - 1.0) * gamma(n) / h;
    }
    h - t
}

/// Leaver's angular residual (2M = 1 units).
fn angular(s: i32, l: i32, m: i32, c: C, a_sep: C, depth: usize) -> C {
    // The l-th root is a minimal solution in the (l − l_min)-th inversion, l_min = max(|m|, |s|).
    let k = (l - m.abs().max(s.abs())) as usize;
    let (s, mf) = (s as f64, m as f64);
    let k1 = 0.5 * (mf - s).abs();
    let k2 = 0.5 * (mf + s).abs();
    cf(
        |n| C::r(-2.0 * (n + 1.0) * (n + 2.0 * k1 + 1.0)),
        |n| {
            C::r(n * (n - 1.0) + 2.0 * n * (k1 + k2 + 1.0))
                - c * (4.0 * n)
                - (c * (2.0 * (2.0 * k1 + s + 1.0)) - C::r((k1 + k2) * (k1 + k2 + 1.0)))
                - (c * c + C::r(s * (s + 1.0)) + a_sep)
        },
        |n| c * (2.0 * (n + k1 + k2 + s)),
        k,
        depth,
    )
}

/// Leaver's radial residual (2M = 1 units), in the `k`-th inversion.
fn radial(s: i32, m: i32, a: f64, w: C, a_sep: C, k: usize, depth: usize) -> C {
    let (s, mf) = (s as f64, m as f64);
    let b = libm::sqrt(1.0 - 4.0 * a * a);
    let q = w * 0.5 - C::r(a * mf);
    let c0 = C::r(1.0 - s) - I * w - I * q * (2.0 / b);
    let c1 = C::r(-4.0) + I * w * (2.0 * (2.0 + b)) + I * q * (4.0 / b);
    let c2 = C::r(s + 3.0) - I * w * 3.0 - I * q * (2.0 / b);
    let c3 = w * w * (4.0 + 2.0 * b - a * a) - w * (2.0 * a * mf) - C::r(s + 1.0)
        + I * w * (2.0 + b)
        - a_sep
        + (w * 4.0 + I * 2.0) * q * (1.0 / b);
    let c4 =
        C::r(s + 1.0) - w * w * 2.0 - I * w * (2.0 * s + 3.0) - (w * 4.0 + I * 2.0) * q * (1.0 / b);
    cf(
        |n| C::r(n * n) + (c0 + C::r(1.0)) * n + c0,
        |n| C::r(-2.0 * n * n) + (c1 + C::r(2.0)) * n + c3,
        |n| C::r(n * n) + (c2 - C::r(3.0)) * n + c4 - c2 + C::r(2.0),
        k,
        depth,
    )
}

/// Schwarzschild seeds, Mω (Leaver 1985; Berti, Cardoso & Starinets 2009, table): (l, n) → ω.
fn schwarzschild_seed(l: i32, n: usize) -> Option<C> {
    let v = match (l, n) {
        (2, 0) => (0.373_671_684_418_042, -0.088_962_315_688_935_5),
        (2, 1) => (0.346_710_996_879_163, -0.273_914_875_291_844),
        (2, 2) => (0.301_053_454_612_694, -0.478_276_983_223_384),
        (3, 0) => (0.599_443_288_437_400, -0.092_703_047_944_947_1),
        (3, 1) => (0.582_643_803_033_049, -0.281_298_113_435_498),
        (4, 0) => (0.809_178_419_888_634, -0.094_164_171_206_533_6),
        (4, 1) => (0.796_631_532_591_549, -0.284_334_349_975_017),
        _ => return None,
    };
    Some(C::new(v.0, v.1))
}

/// A Kerr quasi-normal mode: `Mω` (`h ∝ e^{−iωt}`, `Im ω < 0`) and the separation constant `A`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Qnm {
    /// Mω, (Re, Im).
    pub omega: [f64; 2],
    /// Separation constant A (Leaver's), (Re, Im).
    pub sep: [f64; 2],
    /// |change| of Mω when the continued fractions are taken twice as deep: the evaluation's error estimate.
    pub depth_change: f64,
}

/// Leaver's solver for one mode (s = −2, l, m, overtone n), following the branch from a = 0.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KerrQnm {
    /// l ≥ 2.
    pub l: i32,
    /// |m| ≤ l; m > 0 co-rotating for a > 0.
    pub m: i32,
    /// Overtone (0 fundamental); seeds exist for n ≤ 2 (l = 2) and n ≤ 1 (l = 3, 4).
    pub n: usize,
}

const ANG_DEPTH: usize = 150;
const RAD_DEPTH: usize = 1200;

#[allow(clippy::too_many_arguments)]
fn newton(
    s: i32,
    l: i32,
    m: i32,
    a: f64,
    n: usize,
    mut w: C,
    mut sep: C,
    rad_depth: usize,
) -> Option<(C, C)> {
    let f = |w: C, sep: C| {
        (
            radial(s, m, a, w, sep, n, rad_depth),
            angular(s, l, m, w * a, sep, ANG_DEPTH),
        )
    };
    for _ in 0..60 {
        let (r, g) = f(w, sep);
        let hw = 1e-7 * (1.0 + w.abs());
        let hs = 1e-7 * (1.0 + sep.abs());
        let (rw, gw) = f(w + C::r(hw), sep);
        let (rs, gs) = f(w, sep + C::r(hs));
        // Complex derivatives (the residuals are analytic in ω and A).
        let (drw, dgw) = ((rw - r) * (1.0 / hw), (gw - g) * (1.0 / hw));
        let (drs, dgs) = ((rs - r) * (1.0 / hs), (gs - g) * (1.0 / hs));
        let det = drw * dgs - drs * dgw;
        let dw = (r * dgs - drs * g) / det;
        let ds = (drw * g - r * dgw) / det;
        w = w - dw;
        sep = sep - ds;
        if !(w.re.is_finite() && w.im.is_finite()) {
            return None;
        }
        if dw.abs() < 1e-14 * (1.0 + w.abs()) && ds.abs() < 1e-13 * (1.0 + sep.abs()) {
            return Some((w, sep));
        }
    }
    None
}

impl KerrQnm {
    /// The mode at spin `a` (units M = 1, 0 ≤ a < 1). `None` if no seed exists or Newton fails.
    pub fn at(&self, a: f64) -> Option<Qnm> {
        let s = -2;
        let l = self.l;
        let seed = schwarzschild_seed(l, self.n)?;
        // Leaver units: ω_L = 2Mω, a_L = a/2.
        let mut w = seed * 2.0;
        let mut sep = C::r((l * (l + 1) - s * (s + 1)) as f64);
        let al_target = 0.5 * a;
        let steps = ((a / 0.01).ceil() as usize).max(1);
        let (mut prev_w, mut prev_sep) = (w, sep);
        for k in 0..=steps {
            let al = al_target * k as f64 / steps as f64;
            // Linear extrapolation from the last two points along the branch.
            let (gw, gs) = if k >= 2 {
                (w * 2.0 - prev_w, sep * 2.0 - prev_sep)
            } else {
                (w, sep)
            };
            let (nw, ns) = newton(s, l, self.m, al, self.n, gw, gs, RAD_DEPTH)?;
            prev_w = w;
            prev_sep = sep;
            w = nw;
            sep = ns;
        }
        let (w2, _) = newton(s, l, self.m, al_target, self.n, w, sep, 2 * RAD_DEPTH)?;
        Some(Qnm {
            omega: [0.5 * w.re, 0.5 * w.im],
            sep: [sep.re, sep.im],
            depth_change: 0.5 * (w2 - w).abs(),
        })
    }
}

impl Method for KerrQnm {
    fn info(&self) -> MethodInfo {
        MethodInfo {
            id: "kerr-qnm",
            name: "Kerr quasi-normal modes, Leaver's continued fractions",
            kind: Kind::Exact,
            model: "Kerr, Teukolsky equation for s = −2, e^{−iωt + imφ}",
            evaluation: Evaluation::ClosedForm,
            domain: "0 ≤ a/M < 1 (tested to 0.99); seeds for l = 2 (n ≤ 2), l = 3, 4 (n ≤ 1)",
            error: "continued fractions 150 (angular) and 1200 (radial) deep; doubling the radial depth moves Mω by depth_change (reported)",
            reference: "Leaver 1985, Proc. R. Soc. A 402, 285; checked against the qnm package (Stein 2019)",
            params: vec![("l", self.l as f64), ("m", self.m as f64), ("n", self.n as f64)],
            source: None,
        }
    }
}
