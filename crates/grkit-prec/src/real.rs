//! `Real`: the [`Scalar`] operations plus the transcendental functions and enclosure tools that the closed-form
//! Kerr orbit needs (`sin`, `cos`, `exp`, `atan`, `π`, hulls, Lipschitz inflation).
//!
//! Two implementations:
//!
//! - `f64` (the fast path): `libm` for every function, so results are the same on every platform; the
//!   enclosure tools do nothing (`inflate` is the identity, `hull` is the mean).
//! - [`Ball<W>`] (the certified path): every function returns a ball that contains the true value for every
//!   point of the input ball. How each bound is proved is stated on the function.

// See `ball.rs`: the explicit clones date from before `Ball` was `Copy`.
#![allow(clippy::clone_on_copy)]

use crate::mag::Mag;
use crate::{Ball, Scalar};
use core::cmp::Ordering;

/// Operations the closed-form orbit is written in. For a certified type every result encloses the exact value;
/// for `f64` the results are ordinary rounded values.
pub trait Real: Scalar {
    /// Working precision in bits (53 for `f64`, `P` for a ball).
    fn bits() -> u32;
    fn from_i128(n: i128) -> Self {
        Self::from_dyadic(n, 0)
    }
    /// `self · 2^k`, exactly.
    fn mul2(&self, k: i32) -> Self;
    /// `self / k` for a small positive integer `k`.
    fn div_u(&self, k: u64) -> Self;
    /// `(sin x, cos x)`.
    fn sin_cos(&self) -> (Self, Self);
    fn exp(&self) -> Self;
    fn atan(&self) -> Self;
    fn pi() -> Self;
    /// `√max(x, 0)`: for a ball that reaches below zero, the enclosure of `√y` over the part `y ≥ 0`.
    fn sqrt0(&self) -> Self;
    /// A value that encloses both inputs (for `f64`, their mean).
    fn hull(&self, o: &Self) -> Self;
    /// The midpoint as an exact value (for `f64`, itself).
    fn mid(&self) -> Self;
    /// An exact non-negative value `≥ |x|` for every `x` in the enclosure (for `f64`, `|x|`).
    fn abs_up(&self) -> Self;
    /// Widen the enclosure by `sup |e|` (for `f64`, the identity).
    fn inflate(&self, e: &Self) -> Self;
    /// Proven `> 0`.
    fn pos(&self) -> bool;
    /// Proven `< 0`.
    fn negv(&self) -> bool {
        self.neg().pos()
    }
    /// The midpoint rounded to the nearest integer, if it fits.
    fn round_i128(&self) -> Option<i128>;
}

impl Real for f64 {
    fn bits() -> u32 {
        53
    }
    fn mul2(&self, k: i32) -> Self {
        libm::scalbn(*self, k)
    }
    fn div_u(&self, k: u64) -> Self {
        self / k as f64
    }
    fn sin_cos(&self) -> (Self, Self) {
        (libm::sin(*self), libm::cos(*self))
    }
    fn exp(&self) -> Self {
        libm::exp(*self)
    }
    fn atan(&self) -> Self {
        libm::atan(*self)
    }
    fn pi() -> Self {
        core::f64::consts::PI
    }
    fn sqrt0(&self) -> Self {
        libm::sqrt(self.max(0.0))
    }
    fn hull(&self, o: &Self) -> Self {
        0.5 * (self + o)
    }
    fn mid(&self) -> Self {
        *self
    }
    fn abs_up(&self) -> Self {
        self.abs()
    }
    fn inflate(&self, _e: &Self) -> Self {
        *self
    }
    fn pos(&self) -> bool {
        *self > 0.0
    }
    fn round_i128(&self) -> Option<i128> {
        let r = libm::round(*self);
        (r.is_finite() && r.abs() < 1.6e38).then_some(r as i128)
    }
}

impl<const W: usize> Ball<W> {
    /// The non-negative number `m` exactly (its 64-bit mantissa fits any width).
    pub fn from_mag(m: &Mag) -> Self {
        if m.is_zero() {
            Self::zero()
        } else {
            Self::from_dyadic(m.m as i128, m.e as i32)
        }
    }

    /// The midpoint with radius 0.
    pub fn mid_ball(&self) -> Self {
        if self.nan {
            return Self::nan();
        }
        let mut b = self.clone();
        b.r = Mag::ZERO;
        b
    }

    /// An upper bound on `|x|` over the ball.
    pub fn abs_up_mag(&self) -> Mag {
        self.mid_mag_up().add_up(&self.r)
    }

    /// The ball with its radius increased by `e`.
    pub fn inflate_mag(&self, e: &Mag) -> Self {
        let mut b = self.clone();
        b.r = b.r.add_up(e);
        b
    }

    /// Balls around the two endpoints `mid ∓ r` (their radii are only the rounding of the subtraction).
    pub fn endpoints(&self) -> (Self, Self) {
        let c = self.mid_ball();
        let r = Self::from_mag(&self.r);
        (c.sub_b(&r), c.add_b(&r))
    }

    /// The smallest ball (to rounding) around the midpoint of the two midpoints that holds both balls.
    pub fn hull_b(&self, o: &Self) -> Self {
        if self.nan || o.nan {
            return Self::nan();
        }
        let a = self.mid_ball();
        let b = o.mid_ball();
        let s = a.add_b(&b).mul_2exp(-1).mid_ball();
        let da = s.sub_b(&a).abs_up_mag().add_up(&self.r);
        let db = s.sub_b(&b).abs_up_mag().add_up(&o.r);
        let m = if da.cmp_mag(&db) == Ordering::Less {
            db
        } else {
            da
        };
        s.inflate_mag(&m)
    }

    /// Proven `> 0`.
    pub fn is_pos(&self) -> bool {
        !self.nan && !self.neg && !self.m.is_zero() && !self.lower_abs().is_zero()
    }

    /// `exp`. At the midpoint `x`: `x = k ln 2 + y` with `|y| ≤ 0.35`, `y` scaled by `2^−8`, a Taylor series whose
    /// remainder is at most the last term added (the terms fall by more than `2^8` each), then 8 squarings and
    /// `·2^k`. The input radius `r ≤ 1/2` adds `exp(x)·(e^r − 1) ≤ 2r·exp(x)`; a wider ball is the hull of the
    /// values at its endpoints (exp is increasing).
    pub fn exp_b(&self) -> Self {
        if self.nan {
            return Self::nan();
        }
        if self.r.cmp_mag(&Mag::pow2(-1)) == Ordering::Greater {
            let (lo, hi) = self.endpoints();
            return lo.exp_b().hull_b(&hi.exp_b());
        }
        let x = self.mid_ball();
        let xf = x.mid_f64();
        if xf.abs() > 1e12 {
            return Self::nan();
        }
        let k = libm::round(xf / core::f64::consts::LN_2) as i64;
        let y = x.sub_b(&Self::ln2().mul_b(&Self::from_i64(k))).mul_2exp(-8);
        let one = Self::from_i64(1);
        let mut sum = one.clone();
        let mut term = one;
        let stop = -(Self::P as f64) - 12.0;
        for j in 1..400u64 {
            term = term.mul_b(&y).div_u64(j);
            sum = sum.add_b(&term);
            if term.abs_up_mag().log2() < stop {
                break;
            }
        }
        sum = sum.inflate_mag(&term.abs_up_mag());
        for _ in 0..8 {
            sum = sum.mul_b(&sum);
        }
        let mut res = sum.mul_2exp(k);
        if !self.r.is_zero() {
            res = res.inflate_mag(&res.abs_up_mag().mul_up(&self.r).mul_2exp(1));
        }
        res
    }

    /// `(sin, cos)`. At the midpoint: `x = kπ/2 + y`, `|y| ≲ π/4`, Taylor series of `sin y` and `cos y`; both are
    /// alternating with falling terms (`|y| < 1`), so the remainder is at most the last term added. Then the
    /// quadrant. Both functions are 1-Lipschitz, so the input radius is added as is.
    pub fn sin_cos_b(&self) -> (Self, Self) {
        if self.nan {
            return (Self::nan(), Self::nan());
        }
        let x = self.mid_ball();
        let xf = x.mid_f64();
        if xf.abs() > 1e15 {
            return (Self::nan(), Self::nan());
        }
        let k = libm::round(xf / core::f64::consts::FRAC_PI_2) as i64;
        let y = x.sub_b(&Self::pi_b().mul_2exp(-1).mul_b(&Self::from_i64(k)));
        let y2 = y.mul_b(&y);
        let stop = -(Self::P as f64) - 12.0;
        let (mut s, mut ts) = (y.clone(), y.clone());
        for j in 1..400u64 {
            ts = ts.mul_b(&y2).div_u64((2 * j) * (2 * j + 1)).neg_b();
            s = s.add_b(&ts);
            if ts.abs_up_mag().log2() < stop {
                break;
            }
        }
        s = s.inflate_mag(&ts.abs_up_mag());
        let one = Self::from_i64(1);
        let (mut c, mut tc) = (one.clone(), one);
        for j in 1..400u64 {
            tc = tc.mul_b(&y2).div_u64((2 * j - 1) * (2 * j)).neg_b();
            c = c.add_b(&tc);
            if tc.abs_up_mag().log2() < stop {
                break;
            }
        }
        c = c.inflate_mag(&tc.abs_up_mag());
        let (s, c) = match k.rem_euclid(4) {
            0 => (s, c),
            1 => (c, s.neg_b()),
            2 => (s.neg_b(), c.neg_b()),
            _ => (c.neg_b(), s),
        };
        (s.inflate_mag(&self.r), c.inflate_mag(&self.r))
    }

    fn neg_b(&self) -> Self {
        let mut b = self.clone();
        if !b.m.is_zero() {
            b.neg = !b.neg;
        }
        b
    }

    /// `atan`, valid on the whole ball by identities that hold pointwise: odd symmetry, `atan x = π/2 − atan(1/x)`
    /// for `x > 0`, and three halvings `atan x = 2 atan(x / (1 + √(1 + x²)))`, which bring `|y| ≤ tan(π/32)`. The
    /// series is alternating with falling terms, so the remainder is at most `|y|^(2J+1)`, the last power used.
    pub fn atan_b(&self) -> Self {
        if self.nan {
            return Self::nan();
        }
        if self.neg {
            return self.neg_b().atan_b().neg_b();
        }
        if self.mid_f64() > 1.0 {
            let inv = Self::from_i64(1).div_b(self);
            return Self::pi_b().mul_2exp(-1).sub_b(&inv.atan_small());
        }
        self.atan_small()
    }

    fn atan_small(&self) -> Self {
        let one = Self::from_i64(1);
        let mut y = self.clone();
        for _ in 0..3 {
            y = y.div_b(&one.add_b(&one.add_b(&y.mul_b(&y)).sqrt_b()));
        }
        y.atan_series().mul_2exp(3)
    }

    /// `Σ (−1)^j y^(2j+1)/(2j+1)` for `|y| < 1/2`, with the remainder bound.
    fn atan_series(&self) -> Self {
        let y2 = self.mul_b(self);
        let stop = -(Self::P as f64) - 12.0;
        let mut pw = self.clone();
        let mut sum = self.clone();
        for j in 1..2000u64 {
            pw = pw.mul_b(&y2).neg_b();
            sum = sum.add_b(&pw.div_u64(2 * j + 1));
            if pw.abs_up_mag().log2() < stop {
                break;
            }
        }
        sum.inflate_mag(&pw.abs_up_mag())
    }

    /// `π`, computed once at 512 bits (1024 for a wider ball) and narrowed to this width.
    pub fn pi_b() -> Self {
        if W > 16 {
            static WIDE: std::sync::OnceLock<Ball<32>> = std::sync::OnceLock::new();
            return WIDE.get_or_init(Ball::<32>::machin).widen::<W>();
        }
        static PI: std::sync::OnceLock<Ball<16>> = std::sync::OnceLock::new();
        PI.get_or_init(Ball::<16>::machin).widen::<W>()
    }

    /// `π = 16 atan(1/5) − 4 atan(1/239)` (Machin).
    fn machin() -> Self {
        let one = Self::from_i64(1);
        let a = one.div_u64(5).atan_series().mul_2exp(4);
        let b = one.div_u64(239).atan_series().mul_2exp(2);
        a.sub_b(&b)
    }

    /// `√max(x, 0)`.
    pub fn sqrt0_b(&self) -> Self {
        if self.nan {
            return Self::nan();
        }
        if self.is_pos() {
            return self.sqrt_b();
        }
        let (_, hi) = self.endpoints();
        if hi.neg && !hi.lower_abs().is_zero() {
            return Self::nan();
        }
        let top = Self::from_mag(&hi.abs_up_mag().sqrt_up());
        Self::zero().hull_b(&top)
    }

    /// The midpoint rounded to the nearest integer (ties away from zero), if it fits in 126 bits.
    pub fn round_mid(&self) -> Option<i128> {
        if self.nan {
            return None;
        }
        if self.m.is_zero() {
            return Some(0);
        }
        let bits = self.m.bits() as i64;
        let v: u128 = if self.e >= 0 {
            if bits + self.e > 126 {
                return None;
            }
            low(&self.m) << self.e
        } else {
            let sh = -self.e;
            if sh > bits {
                0
            } else {
                let q = self.m >> (sh as u32);
                if bits - sh > 126 {
                    return None;
                }
                let half = sh >= 1 && self.m.bit((sh - 1) as u32);
                low(&q) + half as u128
            }
        };
        Some(if self.neg { -(v as i128) } else { v as i128 })
    }
}

fn low<const W: usize>(v: &bnum::BUint<W>) -> u128 {
    let d = v.digits();
    d[0] as u128 | ((d[1] as u128) << 64)
}

impl<const W: usize> Real for Ball<W> {
    fn bits() -> u32 {
        Self::P
    }
    fn mul2(&self, k: i32) -> Self {
        self.mul_2exp(k as i64)
    }
    fn div_u(&self, k: u64) -> Self {
        self.div_u64(k)
    }
    fn sin_cos(&self) -> (Self, Self) {
        self.sin_cos_b()
    }
    fn exp(&self) -> Self {
        self.exp_b()
    }
    fn atan(&self) -> Self {
        self.atan_b()
    }
    fn pi() -> Self {
        Self::pi_b()
    }
    fn sqrt0(&self) -> Self {
        self.sqrt0_b()
    }
    fn hull(&self, o: &Self) -> Self {
        self.hull_b(o)
    }
    fn mid(&self) -> Self {
        self.mid_ball()
    }
    fn abs_up(&self) -> Self {
        if self.nan {
            return Self::nan();
        }
        Self::from_mag(&self.abs_up_mag())
    }
    fn inflate(&self, e: &Self) -> Self {
        if e.nan {
            return Self::nan();
        }
        self.inflate_mag(&e.abs_up_mag())
    }
    fn pos(&self) -> bool {
        self.is_pos()
    }
    fn round_i128(&self) -> Option<i128> {
        self.round_mid()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type B = Ball<8>;

    fn close(b: &B, x: f64) -> bool {
        (b.mid_f64() - x).abs() <= 4e-16 * x.abs().max(1.0) && b.rel_bits() > 200.0
    }

    #[test]
    fn pi_and_elementary_functions_match_libm() {
        assert!(close(&B::pi_b(), core::f64::consts::PI));
        for &x in &[0.3, -1.7, 2.5, 7.0, -40.0, 1e-5] {
            let b = B::from_f64(x);
            let (s, c) = b.sin_cos_b();
            assert!((s.mid_f64() - libm::sin(x)).abs() < 1e-15, "sin {x}");
            assert!((c.mid_f64() - libm::cos(x)).abs() < 1e-15, "cos {x}");
            assert!(s.rel_bits() > 200.0 || x == 0.0);
            assert!(
                (b.atan_b().mid_f64() - libm::atan(x)).abs() < 1e-15,
                "atan {x}"
            );
            if x.abs() < 50.0 {
                let e = b.exp_b();
                assert!((e.mid_f64() / libm::exp(x) - 1.0).abs() < 1e-15, "exp {x}");
                assert!(e.rel_bits() > 230.0, "exp bits {}", e.rel_bits());
            }
        }
        // sin² + cos² − 1 must contain 0 and be tiny.
        let (s, c) = B::from_f64(1.234).sin_cos_b();
        let z = s.mul_b(&s).add_b(&c.mul_b(&c)).sub_b(&B::from_i64(1));
        assert_eq!(z.le_i64(0), None);
        assert!(z.radius_f64() < 1e-70);
    }

    #[test]
    fn hull_contains_both_and_rounding_works() {
        let a = B::from_f64(1.5);
        let b = B::from_f64(-2.25).inflate_mag(&Mag::pow2(-3));
        let h = a.hull_b(&b);
        for x in [1.5, -2.25 - 0.125, -2.25 + 0.125] {
            let d = h.sub_b(&B::from_f64(x));
            assert_eq!(d.le_i64(0), None, "{x}");
        }
        assert_eq!(B::from_f64(2.5).round_mid(), Some(3));
        assert_eq!(B::from_f64(-2.4).round_mid(), Some(-2));
        assert_eq!(
            B::from_f64(1e30).round_mid(),
            Some(1_000_000_000_000_000_019_884_624_838_656)
        );
        // A ball reaching across zero gives [0, √hi]; a wholly negative one is NaN.
        let s = B::from_f64(-1e-3).inflate_mag(&Mag::pow2(-8)).sqrt0_b();
        assert!(!s.nan && s.mid_f64() > 0.0 && s.mid_f64() < 0.06);
        assert!(B::from_f64(-1e-3).sqrt0_b().nan);
    }
}
