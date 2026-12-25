//! Profiles `f(r)`: 1 at the centre of the bubble, 0 far away.
//!
//! A profile is written as a function of `u = r²`, because that is what the metric needs: `r = √(x² + y² + z²)` has
//! no derivative at the centre, and a smooth function of `r²` has them all.

use grkit_metric::real::{Dual, Real};
use grkit_num::integrate;
use libm::sqrt;

/// A bubble's profile.
pub trait Shape: Copy {
    /// `f` as a function of `u = r² ≥ 0`.
    fn f<T: Real>(&self, u: T) -> T;
    /// The radius beyond which the bubble is over: `f = 0` there, or `f < 1e-16` for a profile with a tail.
    fn outer(&self) -> f64;
    /// The radius inside which `f = 1` exactly, 0 if there is none.
    fn inner(&self) -> f64;
    /// A length over which `f` changes, for step sizes.
    fn thickness(&self) -> f64;
    /// Radii `0 ≤ r₁ ≤ r₂ ≤ r₃` that hold the wall between the first and the last: where to split a quadrature, so
    /// that it cannot step over a thin wall.
    fn breaks(&self) -> [f64; 3];

    /// `1 − f` at `r² = inner² + e`, for `e ≥ 0`. The default subtracts, which loses every digit where `f` is close to
    /// 1; the two profiles here have forms that do not.
    fn gap(&self, e: f64) -> f64 {
        1.0 - self.f(self.inner() * self.inner() + e)
    }

    /// `(f, f′, f″)` at radius `r`, derivatives with respect to `r`, by forward-mode duals.
    fn radial(&self, r: f64) -> (f64, f64, f64) {
        let r = Dual {
            v: Dual { v: r, d: 1.0 },
            d: Dual { v: 1.0, d: 0.0 },
        };
        let f = self.f(r * r);
        (f.v.v, f.v.d, f.d.d)
    }

    /// `∫₀^∞ r² f′² dr`, a length: the total energy of Alcubierre's bubble is `−v²/12` times this.
    ///
    /// By adaptive quadrature unless the profile has a closed form.
    fn wall_integral(&self) -> f64 {
        let g = |r: f64| {
            let d = self.radial(r).1;
            r * r * d * d
        };
        over(self.breaks(), g)
    }

    /// `∫₀^∞ r⁴ f″² dr`, a length: Natário's bubble has this too, times `−v²/48`. By adaptive quadrature.
    fn bend_integral(&self) -> f64 {
        let g = |r: f64| {
            let d = self.radial(r).2;
            r * r * r * r * d * d
        };
        over(self.breaks(), g)
    }
}

/// `∫₀` of `g` up to the last break; before the first break `g` is negligible or zero, but counted.
fn over(b: [f64; 3], g: impl Fn(f64) -> f64) -> f64 {
    let part = |lo: f64, hi: f64| integrate(&g, lo, hi, 1e-13).0;
    part(0.0, b[0]) + part(b[0], b[1]) + part(b[1], b[2])
}

/// Alcubierre's profile (1994, eq. 6),
/// `f = [tanh σ(r + R) − tanh σ(r − R)] / (2 tanh σR)`, with a wall of thickness about `2/σ`.
///
/// It is evaluated as `f = 1/(1 + sinh²(σr)/cosh²(σR))`, the same function (`oracle/cas` `WRP-1`): even in `r`, so
/// smooth at the centre, and with no difference of nearly equal numbers. `sinh²` comes from its series in `(σr)²`
/// and the doubling rule `sinh² 2y = 4 sinh² y (1 + sinh² y)`, because `Real` has no exponential.
///
/// **Not certified.** The series is cut off where it stops changing the sum and the rest is not bounded, so in a
/// certified ball the result is good digits and proves nothing. [`Wall`] gives true enclosures.
///
/// The tail falls as `e^{−2σ(r−R)}` and never ends, so space is only nearly flat inside and outside.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tanh {
    /// R, where `f` is nearly ½.
    pub radius: f64,
    /// σ, an inverse length.
    pub sigma: f64,
}

impl Tanh {
    /// Radius `R > 0` and steepness `σ > 0` with `σR ≤ 300`; outside that every value is NaN.
    pub fn new(radius: f64, sigma: f64) -> Self {
        let ok = radius > 0.0 && sigma > 0.0 && radius * sigma <= 300.0;
        let k = if ok { 1.0 } else { f64::NAN };
        Tanh {
            radius: k * radius,
            sigma: k * sigma,
        }
    }
}

/// `sinh² y` for a small argument, or its reciprocal for a large one, which goes quietly to 0 where `sinh²` would
/// overflow.
enum Sinh2<T> {
    Plain(T),
    Inverse(T),
}

/// `sinh² √w`, an entire function of `w ≥ 0`. Relative error a few ulp times `1 + √w`, which is the function's own
/// sensitivity to `w`.
fn sinh2<T: Real>(w: T) -> Sinh2<T> {
    let (one, quarter) = (T::cst(1.0), T::cst(0.25));
    let mut w = w;
    let mut n = 0;
    // √w < 2^600: far beyond where 1/sinh² is zero
    while n < 600 && w.at_least(one) == Some(true) {
        w = w * quarter;
        n += 1;
    }
    // Σ_{k≥1} (4w)^k / (2 (2k)!), each term less than w/3 of the one before
    let (mut term, mut sum) = (w, w);
    for k in 1..200 {
        let k = k as f64;
        term = term * w / T::cst((2.0 * k + 1.0) * (0.5 * k + 0.5));
        let next = sum + term;
        let done = (next - sum).is_zero();
        sum = next;
        if done {
            break;
        }
    }
    if n == 0 {
        return Sinh2::Plain(sum);
    }
    let mut c = one / sum;
    for _ in 0..n {
        c = c * c * quarter / (one + c);
    }
    Sinh2::Inverse(c)
}

impl Shape for Tanh {
    fn f<T: Real>(&self, u: T) -> T {
        let one = T::cst(1.0);
        let (s, r) = (T::Base::cst(self.sigma), T::Base::cst(self.radius));
        let one_b = T::Base::cst(1.0);
        // sech² σR
        let sech2 = T::lift(match sinh2(s * s * r * r) {
            Sinh2::Plain(a) => one_b / (one_b + a),
            Sinh2::Inverse(c) => c / (one_b + c),
        });
        match sinh2(T::lift(s * s) * u) {
            Sinh2::Plain(a) => one / (one + a * sech2),
            Sinh2::Inverse(c) => c / (c + sech2),
        }
    }
    /// `sinh²(σr) / (cosh²(σR) + sinh²(σr))`.
    fn gap(&self, e: f64) -> f64 {
        let (s, r) = (self.sigma, self.radius);
        let sech2 = match sinh2(s * s * r * r) {
            Sinh2::Plain(a) => 1.0 / (1.0 + a),
            Sinh2::Inverse(c) => c / (1.0 + c),
        };
        match sinh2(s * s * e) {
            Sinh2::Plain(a) => a * sech2 / (1.0 + a * sech2),
            Sinh2::Inverse(c) => sech2 / (c + sech2),
        }
    }
    fn outer(&self) -> f64 {
        self.radius + 20.0 / self.sigma
    }
    fn inner(&self) -> f64 {
        0.0
    }
    fn thickness(&self) -> f64 {
        2.0 / self.sigma
    }
    fn breaks(&self) -> [f64; 3] {
        [
            (self.radius - 20.0 / self.sigma).max(0.0),
            self.radius,
            self.outer(),
        ]
    }
}

/// A wall of finite thickness: `f = 1` for `r ≤ inner`, 0 for `r ≥ outer`, and between them, with
/// `q = (outer − r)/(outer − inner)`, the polynomial `f = q⁴ (35 − 84q + 70q² − 20q³)`, for which
/// `f′ = −140 q³(1 − q)³/(outer − inner)`.
///
/// It is C³ at both ends (three derivatives vanish), so curvature, which needs two derivatives of the metric, is
/// continuous for either [`Flow`](crate::Flow), and geodesics have a smooth right-hand side. Inside and outside,
/// space is exactly flat.
///
/// Certified: in a certified type the value encloses the truth, and is NaN where the type cannot tell on which side
/// of an end of the wall the point lies.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Wall {
    inner: f64,
    outer: f64,
}

impl Wall {
    /// Radii with `0 < inner < outer < ∞`; outside that every value is NaN.
    pub fn new(inner: f64, outer: f64) -> Self {
        let ok = inner > 0.0 && outer > inner && outer.is_finite();
        let k = if ok { 1.0 } else { f64::NAN };
        Wall {
            inner: k * inner,
            outer: k * outer,
        }
    }
}

impl Shape for Wall {
    fn f<T: Real>(&self, u: T) -> T {
        let (a, b) = (T::Base::cst(self.inner), T::Base::cst(self.outer));
        match (
            T::lift(a * a).at_least(u),
            u.at_least(T::lift(b * b)),
            self.outer.is_nan(),
        ) {
            (_, _, true) => T::cst(f64::NAN),
            (Some(true), _, _) => T::cst(1.0),
            (_, Some(true), _) => T::cst(0.0),
            (Some(false), Some(false), _) => {
                let q = (T::cst(self.outer) - u.sqrt()) / T::lift(b - a);
                let q2 = q * q;
                q2 * q2
                    * (T::cst(35.0) - T::cst(84.0) * q + T::cst(70.0) * q2 - T::cst(20.0) * q2 * q)
            }
            _ => T::cst(f64::NAN),
        }
    }
    /// The same polynomial in `p = 1 − q = (r − inner)/(outer − inner)`.
    fn gap(&self, e: f64) -> f64 {
        let r = sqrt(self.inner * self.inner + e);
        if r >= self.outer {
            return 1.0;
        }
        let p = e / (r + self.inner) / (self.outer - self.inner);
        let p2 = p * p;
        p2 * p2 * (35.0 - 84.0 * p + 70.0 * p2 - 20.0 * p2 * p)
    }
    fn outer(&self) -> f64 {
        self.outer
    }
    fn inner(&self) -> f64 {
        self.inner
    }
    fn thickness(&self) -> f64 {
        self.outer - self.inner
    }
    fn breaks(&self) -> [f64; 3] {
        [self.inner, 0.5 * (self.inner + self.outer), self.outer]
    }
    /// Closed form: `(140²/w) [a²/12012 + a w/12012 + w²/45045]` with `a` the inner radius and `w` the thickness,
    /// from `∫₀¹ sᵐ(1 − s)ⁿ ds = m! n!/(m + n + 1)!`.
    fn wall_integral(&self) -> f64 {
        let (a, w) = (self.inner, self.outer - self.inner);
        19600.0 / w * ((a * a + a * w) / 12012.0 + w * w / 45045.0)
    }
}

/// `√(x² + y² + z²)`.
pub(crate) fn norm(d: &[f64; 3]) -> f64 {
    sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
}
