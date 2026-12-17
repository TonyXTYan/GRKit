//! A minimal complex type for Carlson's `R_F` with complex arguments (conjugate pairs of radial roots).

use core::ops::{Add, Div, Mul, Neg, Sub};

/// `re + i im`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct C64 {
    /// real part
    pub re: f64,
    /// imaginary part
    pub im: f64,
}

impl C64 {
    /// `re + i im`
    pub const fn new(re: f64, im: f64) -> Self {
        C64 { re, im }
    }
    /// a real number
    pub const fn re(x: f64) -> Self {
        C64 { re: x, im: 0.0 }
    }
    /// `|z|`
    pub fn abs(self) -> f64 {
        libm::hypot(self.re, self.im)
    }
    /// principal square root (branch cut on the negative real axis, `Re √z ≥ 0`)
    pub fn sqrt(self) -> Self {
        if self.re == 0.0 && self.im == 0.0 {
            return C64::re(0.0);
        }
        let r = self.abs();
        if self.re >= 0.0 {
            let t = libm::sqrt(0.5 * (r + self.re));
            C64::new(t, self.im / (2.0 * t))
        } else {
            let t = libm::sqrt(0.5 * (r - self.re));
            C64::new(self.im.abs() / (2.0 * t), libm::copysign(t, self.im))
        }
    }
    /// `z / s` for a real `s`
    pub fn scale(self, s: f64) -> Self {
        C64::new(self.re * s, self.im * s)
    }
}

impl Add for C64 {
    type Output = C64;
    fn add(self, o: C64) -> C64 {
        C64::new(self.re + o.re, self.im + o.im)
    }
}
impl Sub for C64 {
    type Output = C64;
    fn sub(self, o: C64) -> C64 {
        C64::new(self.re - o.re, self.im - o.im)
    }
}
impl Mul for C64 {
    type Output = C64;
    fn mul(self, o: C64) -> C64 {
        C64::new(
            self.re * o.re - self.im * o.im,
            self.re * o.im + self.im * o.re,
        )
    }
}
impl Div for C64 {
    type Output = C64;
    fn div(self, o: C64) -> C64 {
        // Smith's algorithm
        if o.re.abs() >= o.im.abs() {
            let r = o.im / o.re;
            let d = o.re + o.im * r;
            C64::new((self.re + self.im * r) / d, (self.im - self.re * r) / d)
        } else {
            let r = o.re / o.im;
            let d = o.re * r + o.im;
            C64::new((self.re * r + self.im) / d, (self.im * r - self.re) / d)
        }
    }
}
impl Neg for C64 {
    type Output = C64;
    fn neg(self) -> C64 {
        C64::new(-self.re, -self.im)
    }
}
