//! Scalars for the integrators: `f64`, a double-double (about 32 digits) for references and for telling truncation from
//! rounding, and an operation counter. All implement GRKit's own `Real`, so the kits' metrics run in them unchanged.
use core::ops::{Add, Div, Mul, Neg, Sub};
pub use grkit_metric::real::Real;
use std::cell::Cell;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dd {
    pub hi: f64,
    pub lo: f64,
}
#[inline(always)]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let v = s - a;
    (s, (a - (s - v)) + (b - v))
}
#[inline(always)]
fn quick(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    (s, b - (s - a))
}
#[inline(always)]
fn split(a: f64) -> (f64, f64) {
    let t = 134217729.0 * a;
    let h = t - (t - a);
    (h, a - h)
}
#[inline(always)]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let (ah, al) = split(a);
    let (bh, bl) = split(b);
    (p, ((ah * bh - p) + ah * bl + al * bh) + al * bl)
}
impl Dd {
    pub fn new(hi: f64, lo: f64) -> Self {
        let (hi, lo) = quick(hi, lo);
        Dd { hi, lo }
    }
    pub fn abs(self) -> Self {
        if self.hi < 0.0 {
            -self
        } else {
            self
        }
    }
    /// π and its double-double tail.
    pub const PI: Dd = Dd {
        hi: 3.141592653589793,
        lo: 1.2246467991473532e-16,
    };
    pub fn from_mp(x: &rug::Float) -> Self {
        let hi = x.to_f64();
        Dd::new(hi, rug::Float::with_val(300, x - hi).to_f64())
    }
    pub fn to_mp(self, p: u32) -> rug::Float {
        rug::Float::with_val(p, self.hi) + self.lo
    }
}
impl Add for Dd {
    type Output = Dd;
    #[inline(always)]
    fn add(self, o: Dd) -> Dd {
        let (s, e) = two_sum(self.hi, o.hi);
        let (t, f) = two_sum(self.lo, o.lo);
        let (s, e) = quick(s, e + t);
        let (hi, lo) = quick(s, e + f);
        Dd { hi, lo }
    }
}
impl Neg for Dd {
    type Output = Dd;
    #[inline(always)]
    fn neg(self) -> Dd {
        Dd {
            hi: -self.hi,
            lo: -self.lo,
        }
    }
}
impl Sub for Dd {
    type Output = Dd;
    #[inline(always)]
    fn sub(self, o: Dd) -> Dd {
        self + (-o)
    }
}
impl Mul for Dd {
    type Output = Dd;
    #[inline(always)]
    fn mul(self, o: Dd) -> Dd {
        let (p, e) = two_prod(self.hi, o.hi);
        let (hi, lo) = quick(p, e + (self.hi * o.lo + self.lo * o.hi));
        Dd { hi, lo }
    }
}
impl Div for Dd {
    type Output = Dd;
    #[inline(always)]
    fn div(self, o: Dd) -> Dd {
        let q1 = self.hi / o.hi;
        let r = self - o * Dd { hi: q1, lo: 0.0 };
        let q2 = r.hi / o.hi;
        let r = r - o * Dd { hi: q2, lo: 0.0 };
        let q3 = r.hi / o.hi;
        let (a, b) = quick(q1, q2);
        Dd { hi: a, lo: b } + Dd { hi: q3, lo: 0.0 }
    }
}
impl Real for Dd {
    type Base = Dd;
    fn cst(x: f64) -> Self {
        Dd { hi: x, lo: 0.0 }
    }
    fn lift(x: Dd) -> Self {
        x
    }
    fn half_pi() -> Self {
        Dd {
            hi: core::f64::consts::FRAC_PI_2,
            lo: 6.123233995736766e-17,
        }
    }
    fn at_least(self, o: Self) -> Option<bool> {
        Some(self.hi > o.hi || (self.hi == o.hi && self.lo >= o.lo))
    }
    fn is_zero(self) -> bool {
        self.hi == 0.0 && self.lo == 0.0
    }
    fn val(self) -> f64 {
        self.hi
    }
    fn sqrt(self) -> Self {
        if !(self.hi > 0.0) {
            return Dd::cst(if self.hi == 0.0 { 0.0 } else { f64::NAN });
        }
        let x = Dd::cst(libm::sqrt(self.hi));
        // two Heron steps from 53 bits
        let x = (x + self / x) * Dd::cst(0.5);
        (x + self / x) * Dd::cst(0.5)
    }
    // sine and cosine go through MPFR: slow, but only the Boyer-Lindquist chart asks for them
    fn sin(self) -> Self {
        Dd::from_mp(&self.to_mp(160).sin())
    }
    fn cos(self) -> Self {
        Dd::from_mp(&self.to_mp(160).cos())
    }
}

thread_local! {
    static OPS: Cell<(u64, u64, u64)> = const { Cell::new((0, 0, 0)) };
}
/// An `f64` that counts: additions and products, divisions and roots, library calls.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cnt(pub f64);
fn tick(a: u64, b: u64, c: u64) {
    OPS.with(|o| {
        let v = o.get();
        o.set((v.0 + a, v.1 + b, v.2 + c));
    });
}
/// Weighted operations since the last call: + − × count 1, ÷ and √ 4, a library function 20 (rough costs of the
/// instructions and of libm; only ratios between methods are read from them).
pub fn ops() -> u64 {
    let v = OPS.with(|o| o.replace((0, 0, 0)));
    v.0 + 4 * v.1 + 20 * v.2
}
macro_rules! bin {
    ($t:ident, $f:ident, $o:tt, $a:expr, $b:expr) => {
        impl $t for Cnt {
            type Output = Cnt;
            #[inline]
            fn $f(self, o: Cnt) -> Cnt {
                tick($a, $b, 0);
                Cnt(self.0 $o o.0)
            }
        }
    };
}
bin!(Add, add, +, 1, 0);
bin!(Sub, sub, -, 1, 0);
bin!(Mul, mul, *, 1, 0);
bin!(Div, div, /, 0, 1);
impl Neg for Cnt {
    type Output = Cnt;
    fn neg(self) -> Cnt {
        Cnt(-self.0)
    }
}
impl Real for Cnt {
    type Base = Cnt;
    fn cst(x: f64) -> Self {
        Cnt(x)
    }
    fn lift(x: Cnt) -> Self {
        x
    }
    fn half_pi() -> Self {
        Cnt(core::f64::consts::FRAC_PI_2)
    }
    fn at_least(self, o: Self) -> Option<bool> {
        Some(self.0 >= o.0)
    }
    fn is_zero(self) -> bool {
        self.0 == 0.0
    }
    fn val(self) -> f64 {
        self.0
    }
    fn sqrt(self) -> Self {
        tick(0, 1, 0);
        Cnt(libm::sqrt(self.0))
    }
    fn sin(self) -> Self {
        tick(0, 0, 1);
        Cnt(libm::sin(self.0))
    }
    fn cos(self) -> Self {
        tick(0, 0, 1);
        Cnt(libm::cos(self.0))
    }
}

/// Lift published constants, `(hi, lo)`.
pub trait Lift: Real {
    fn pair(p: (f64, f64)) -> Self;
}
impl Lift for f64 {
    fn pair(p: (f64, f64)) -> f64 {
        p.0
    }
}
impl Lift for Cnt {
    fn pair(p: (f64, f64)) -> Cnt {
        Cnt(p.0)
    }
}
impl Lift for Dd {
    fn pair(p: (f64, f64)) -> Dd {
        Dd { hi: p.0, lo: p.1 }
    }
}
