//! Scalars that a metric can be evaluated in: `f64`, and forward-mode dual
//! numbers [`Dual`] nested to any depth, so first and second derivatives of
//! any metric component come out exact to rounding, with no hand-written
//! derivative and no finite differencing.

use core::ops::{Add, Div, Mul, Neg, Sub};

/// A real scalar. Every function is total (NaN outside its domain), from
/// pure-Rust `libm`, so results are the same on every platform.
pub trait Real:
    Copy
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    /// A constant.
    fn cst(x: f64) -> Self;
    /// The primal value (for branching and output).
    fn val(self) -> f64;
    fn sqrt(self) -> Self;
    fn sin(self) -> Self;
    fn cos(self) -> Self;
    /// `(sin x, cos x)`. The default calls [`Real::sin`] and [`Real::cos`]; a type may share the work between
    /// them, but must return the same bits as the two calls.
    #[inline]
    fn sin_cos(self) -> (Self, Self) {
        (self.sin(), self.cos())
    }
    fn powi(self, n: i32) -> Self {
        let mut acc = Self::cst(1.0);
        let base = if n < 0 { Self::cst(1.0) / self } else { self };
        for _ in 0..n.unsigned_abs() {
            acc = acc * base;
        }
        acc
    }
}

impl Real for f64 {
    #[inline]
    fn cst(x: f64) -> Self {
        x
    }
    #[inline]
    fn val(self) -> f64 {
        self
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
    pub fn var(v: T) -> Self {
        Dual { v, d: T::cst(1.0) }
    }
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
    #[inline]
    fn cst(x: f64) -> Self {
        Dual {
            v: T::cst(x),
            d: T::cst(0.0),
        }
    }
    #[inline]
    fn val(self) -> f64 {
        self.v.val()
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
    #[inline]
    fn cst(x: f64) -> Self {
        Jet4 { v: x, d: [0.0; 4] }
    }
    #[inline]
    fn val(self) -> f64 {
        self.v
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
