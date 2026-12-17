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
