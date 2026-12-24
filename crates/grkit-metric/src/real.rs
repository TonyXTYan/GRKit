//! Scalars that a metric can be evaluated in: `f64`, and forward-mode dual
//! numbers [`Dual`] nested to any depth, so first and second derivatives of
//! any metric component come out exact to rounding, with no hand-written
//! derivative and no finite differencing.
//!
//! Wider types plug in by implementing [`Real`]: `grkit-prec` does so for its
//! P-bit float `BigF` and its certified ball `Ball` (a midpoint and a proven
//! radius). For a certified type every result must enclose the true value,
//! which puts three duties on code written over [`Real`]:
//!
//! - a rounded `f64` must not enter as if it were exact, so constants that
//!   need arithmetic (a², Λ/3) are formed in [`Real::Base`] and lifted;
//! - a branch that changes the answer asks [`Real::at_least`] or [`Real::is_zero`],
//!   which answer only what the enclosure proves, never [`Real::val`];
//! - irrational constants come from the type ([`Real::half_pi`]).
//!
//! Derivatives stay enclosures too: a dual number's `d` is built from sums,
//! products and quotients of enclosures of the exact chain-rule factors.

use core::ops::{Add, Div, Mul, Neg, Sub};

/// A real scalar. Every function is total (NaN outside its domain) and
/// deterministic (`f64` uses pure-Rust `libm`), so results are the same on
/// every platform.
pub trait Real:
    Copy
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    /// The type under every [`Dual`] layer: `f64` for `f64`, `Dual<f64>` and
    /// [`Jet4`], the wide type itself for a wide type.
    type Base: Real<Base = Self::Base>;
    /// A constant, exactly `x`. Pass a literal or a stored parameter, not the
    /// rounded result of `f64` arithmetic (scaling by a power of two is
    /// exact): form those in [`Real::Base`] and [`Real::lift`] them.
    fn cst(x: f64) -> Self;
    /// A constant (zero derivatives) computed in the base type.
    fn lift(x: Self::Base) -> Self;
    /// π/2: the nearest `f64`, or the wide type's own value.
    fn half_pi() -> Self;
    /// The primal value rounded to `f64` (a ball's midpoint), for output and
    /// for choices that cannot change the answer, such as a step size. It
    /// says nothing about a ball's radius, so it cannot justify a branch.
    fn val(self) -> f64;
    /// Is the primal value ≥ `o`'s? `None` when the type cannot prove either
    /// answer. `f64` always answers, with IEEE's `false` for NaN.
    fn at_least(self, o: Self) -> Option<bool>;
    /// Exactly zero, with every derivative and every error bound zero.
    fn is_zero(self) -> bool;
    fn sqrt(self) -> Self;
    fn sin(self) -> Self;
    fn cos(self) -> Self;
    /// `(sin x, cos x)`. The default calls [`Real::sin`] and [`Real::cos`]; a type may share the work between
    /// them, but must return the same bits as the two calls.
    #[inline]
    fn sin_cos(self) -> (Self, Self) {
        (self.sin(), self.cos())
    }
    /// xⁿ by repeated multiplication.
    fn powi(self, n: i32) -> Self {
        let mut acc = Self::cst(1.0);
        let base = if n < 0 { Self::cst(1.0) / self } else { self };
        for _ in 0..n.unsigned_abs() {
            acc = acc * base;
        }
        acc
    }
}

/// A scalar with no enclosure to lose: `f64`, or a wide float with no error
/// bound. The step-by-step integrators ask for it, because their truncation
/// error is estimated and not bounded: a certified ball put through them
/// would come out with a radius that covers the rounding alone and need not
/// contain the true geodesic. So a ball type must not implement this.
pub trait Approximate: Real {}

impl Approximate for f64 {}

impl Real for f64 {
    type Base = f64;
    #[inline]
    fn cst(x: f64) -> Self {
        x
    }
    #[inline]
    fn lift(x: f64) -> Self {
        x
    }
    #[inline]
    fn half_pi() -> Self {
        core::f64::consts::FRAC_PI_2
    }
    #[inline]
    fn val(self) -> f64 {
        self
    }
    #[inline]
    fn at_least(self, o: Self) -> Option<bool> {
        Some(self >= o)
    }
    #[inline]
    fn is_zero(self) -> bool {
        self == 0.0
    }
    #[inline]
    fn sqrt(self) -> Self {
        libm::sqrt(self)
    }
    #[inline]
    fn sin(self) -> Self {
        libm::sin(self)
    }
    #[inline]
    fn cos(self) -> Self {
        libm::cos(self)
    }
}

/// Forward-mode dual number `v + d ε`, `ε² = 0`. `Dual<Dual<f64>>` carries
/// second derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dual<T> {
    pub v: T,
    pub d: T,
}

impl<T: Real> Dual<T> {
    #[inline]
    pub fn var(v: T) -> Self {
        Dual { v, d: T::cst(1.0) }
    }
    #[inline]
    pub fn constant(v: T) -> Self {
        Dual { v, d: T::cst(0.0) }
    }
}

impl<T: Real> Add for Dual<T> {
    type Output = Self;
    #[inline]
    fn add(self, o: Self) -> Self {
        Dual {
            v: self.v + o.v,
            d: self.d + o.d,
        }
    }
}
impl<T: Real> Sub for Dual<T> {
    type Output = Self;
    #[inline]
    fn sub(self, o: Self) -> Self {
        Dual {
            v: self.v - o.v,
            d: self.d - o.d,
        }
    }
}
impl<T: Real> Mul for Dual<T> {
    type Output = Self;
    #[inline]
    fn mul(self, o: Self) -> Self {
        Dual {
            v: self.v * o.v,
            d: self.d * o.v + self.v * o.d,
        }
    }
}
impl<T: Real> Div for Dual<T> {
    type Output = Self;
    #[inline]
    fn div(self, o: Self) -> Self {
        let q = self.v / o.v;
        Dual {
            v: q,
            d: (self.d - q * o.d) / o.v,
        }
    }
}
impl<T: Real> Neg for Dual<T> {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Dual {
            v: -self.v,
            d: -self.d,
        }
    }
}

impl<T: Real> Real for Dual<T> {
    type Base = T::Base;
    #[inline]
    fn cst(x: f64) -> Self {
        Dual::constant(T::cst(x))
    }
    #[inline]
    fn lift(x: T::Base) -> Self {
        Dual::constant(T::lift(x))
    }
    #[inline]
    fn half_pi() -> Self {
        Dual::constant(T::half_pi())
    }
    #[inline]
    fn val(self) -> f64 {
        self.v.val()
    }
    #[inline]
    fn at_least(self, o: Self) -> Option<bool> {
        self.v.at_least(o.v)
    }
    #[inline]
    fn is_zero(self) -> bool {
        self.v.is_zero() && self.d.is_zero()
    }
    #[inline]
    fn sqrt(self) -> Self {
        let s = self.v.sqrt();
        Dual {
            v: s,
            d: self.d / (T::cst(2.0) * s),
        }
    }
    #[inline]
    fn sin(self) -> Self {
        Dual {
            v: self.v.sin(),
            d: self.v.cos() * self.d,
        }
    }
    #[inline]
    fn cos(self) -> Self {
        Dual {
            v: self.v.cos(),
            d: -(self.v.sin() * self.d),
        }
    }
    #[inline]
    fn sin_cos(self) -> (Self, Self) {
        let (s, c) = self.v.sin_cos();
        (
            Dual {
                v: s,
                d: c * self.d,
            },
            Dual {
                v: c,
                d: -(s * self.d),
            },
        )
    }
}

/// Lift a point into duals, seeding direction `k` (`None`: no seed).
pub fn seed<T: Real>(x: &[T; 4], k: Option<usize>) -> [Dual<T>; 4] {
    let mut out = [Dual::constant(T::cst(0.0)); 4];
    for i in 0..4 {
        out[i] = if Some(i) == k {
            Dual::var(x[i])
        } else {
            Dual::constant(x[i])
        };
    }
    out
}

/// A value with its four first partial derivatives, `v + Σ_k d_k ε_k`: forward mode along all four coordinates
/// at once. Each lane `d[k]` is computed with exactly the arithmetic of [`Dual<f64>`] seeded along `k` (same
/// operations, same order), and `v` with exactly that of `f64`, so one evaluation in `Jet4` returns, bit for bit,
/// what one `f64` evaluation and four `Dual<f64>` evaluations return (tested in `tests/jet.rs`). Used where the
/// metric and all its first derivatives are wanted at one point, as in the geodesic equations; the four lanes are
/// independent, so they vectorise (SSE2/AVX on x86, NEON on Apple Silicon) without changing a bit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Jet4 {
    pub v: f64,
    pub d: [f64; 4],
}

impl Jet4 {
    /// Coordinate `k` (derivative 1 along lane `k`).
    #[inline]
    pub fn var(v: f64, k: usize) -> Self {
        let mut d = [0.0; 4];
        d[k] = 1.0;
        Jet4 { v, d }
    }
}

macro_rules! lanes {
    (|$k:ident| $e:expr) => {{
        let mut out = [0.0f64; 4];
        for $k in 0..4 {
            out[$k] = $e;
        }
        out
    }};
}

impl Add for Jet4 {
    type Output = Self;
    #[inline]
    fn add(self, o: Self) -> Self {
        Jet4 {
            v: self.v + o.v,
            d: lanes!(|k| self.d[k] + o.d[k]),
        }
    }
}
impl Sub for Jet4 {
    type Output = Self;
    #[inline]
    fn sub(self, o: Self) -> Self {
        Jet4 {
            v: self.v - o.v,
            d: lanes!(|k| self.d[k] - o.d[k]),
        }
    }
}
impl Mul for Jet4 {
    type Output = Self;
    #[inline]
    fn mul(self, o: Self) -> Self {
        Jet4 {
            v: self.v * o.v,
            d: lanes!(|k| self.d[k] * o.v + self.v * o.d[k]),
        }
    }
}
impl Div for Jet4 {
    type Output = Self;
    #[inline]
    fn div(self, o: Self) -> Self {
        let q = self.v / o.v;
        Jet4 {
            v: q,
            d: lanes!(|k| (self.d[k] - q * o.d[k]) / o.v),
        }
    }
}
impl Neg for Jet4 {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Jet4 {
            v: -self.v,
            d: lanes!(|k| -self.d[k]),
        }
    }
}

impl Real for Jet4 {
    type Base = f64;
    #[inline]
    fn cst(x: f64) -> Self {
        Jet4 { v: x, d: [0.0; 4] }
    }
    #[inline]
    fn lift(x: f64) -> Self {
        Self::cst(x)
    }
    #[inline]
    fn half_pi() -> Self {
        Self::cst(f64::half_pi())
    }
    #[inline]
    fn val(self) -> f64 {
        self.v
    }
    #[inline]
    fn at_least(self, o: Self) -> Option<bool> {
        self.v.at_least(o.v)
    }
    #[inline]
    fn is_zero(self) -> bool {
        self == Self::cst(0.0)
    }
    #[inline]
    fn sqrt(self) -> Self {
        let s = libm::sqrt(self.v);
        let two_s = 2.0 * s;
        Jet4 {
            v: s,
            d: lanes!(|k| self.d[k] / two_s),
        }
    }
    #[inline]
    fn sin(self) -> Self {
        let c = libm::cos(self.v);
        Jet4 {
            v: libm::sin(self.v),
            d: lanes!(|k| c * self.d[k]),
        }
    }
    #[inline]
    fn cos(self) -> Self {
        let s = libm::sin(self.v);
        Jet4 {
            v: libm::cos(self.v),
            d: lanes!(|k| -(s * self.d[k])),
        }
    }
    #[inline]
    fn sin_cos(self) -> (Self, Self) {
        // One libm call each, shared by the two results (the separate calls would make four).
        let (s, c) = (libm::sin(self.v), libm::cos(self.v));
        (
            Jet4 {
                v: s,
                d: lanes!(|k| c * self.d[k]),
            },
            Jet4 {
                v: c,
                d: lanes!(|k| -(s * self.d[k])),
            },
        )
    }
}
