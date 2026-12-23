//! `Ball<W>`: a pure-Rust ball (midpoint-radius) number on `bnum`, the certified type with no C dependency.
//!
//! A ball holds a midpoint `±m · 2^e`, with `m` an integer of exactly `P = 32·W` bits, and a radius `r` (a
//! [`Mag`], always rounded up). The true value lies in `[mid − r, mid + r]`. Every operation computes the new
//! midpoint with truncation and adds an upper bound on the truncation error and on the propagated input radii to
//! the new radius, so the enclosure is never lost. The storage is `BUint<W>` (64·W bits), twice the midpoint
//! precision, so a product of two midpoints is exact before it is truncated.
//!
//! - `Ball<4>`: 128-bit midpoint; `Ball<8>`: 256-bit; `Ball<16>`: 512-bit; `Ball<32>`: 1024-bit, the widest the
//!   stored `ln 2` serves at full precision.
//! - `sqrt` and `ln` need the whole ball positive (otherwise NaN, which makes every decision `None`).
//! - `ln` reduces `f ∈ [1, 2)` by 8 square roots and sums the `atanh` series with a bounded remainder; it loses
//!   about 20 bits of the midpoint's precision (the radius says so honestly).
//! - Deterministic: integer arithmetic only (the only floating-point use is the correctly rounded IEEE square
//!   root inside `Mag::sqrt_down`, which is exact-by-specification on every platform).

// `Ball` is `Copy` so that it can serve as a `grkit-metric` scalar; the code here keeps the explicit clones it was
// written with.
#![allow(clippy::clone_on_copy)]

use crate::mag::Mag;
use crate::{Fnv, Scalar};
use bnum::BUint;
use core::cmp::Ordering;

/// `floor(ln 2 · 2^1150)` in hexadecimal (288 digits), from mpmath at 1200 bits.
const LN2_HEX: &str = include_str!("ln2_hex.txt");

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Ball<const W: usize> {
    pub neg: bool,
    /// 0, or an integer of exactly `P` bits.
    pub m: BUint<W>,
    pub e: i64,
    pub r: Mag,
    pub nan: bool,
}

fn isqrt<const W: usize>(n: BUint<W>) -> BUint<W> {
    if n.is_zero() {
        return n;
    }
    // Start just above √n from a 53-bit estimate, so Newton needs only a few steps. With n = t·2^sh + rest
    // (sh even, t < 2^106), √n ≤ √(t + 1)·2^(sh/2) ≤ (√t + 1)·2^(sh/2); the estimate adds a 2^−40 relative margin
    // for the error of `t as f64` and the f64 square root, then 2, so x0 ≥ ⌊√n⌋ (which the loop needs).
    let bits = n.bits();
    let sh = if bits > 104 { (bits - 104 + 1) & !1 } else { 0 };
    let t = low_u128(&(n >> sh));
    let st = (t as f64).sqrt() * (1.0 + libm::scalbn(1.0, -40)) + 2.0;
    let mut x = from_u128::<W>(st as u128) << (sh / 2);
    loop {
        let y = (x + n / x) >> 1u32;
        if y >= x {
            return x;
        }
        x = y;
    }
}

fn from_u128<const W: usize>(v: u128) -> BUint<W> {
    let mut d = [0u64; W];
    d[0] = v as u64;
    d[1] = (v >> 64) as u64;
    BUint::from_digits(d)
}

/// The low 128 bits.
fn low_u128<const W: usize>(v: &BUint<W>) -> u128 {
    let d = v.digits();
    d[0] as u128 | ((d[1] as u128) << 64)
}

impl<const W: usize> Ball<W> {
    /// Midpoint precision in bits.
    pub const P: u32 = 32 * W as u32;

    pub fn nan() -> Self {
        Ball {
            neg: false,
            m: BUint::ZERO,
            e: 0,
            r: Mag::ZERO,
            nan: true,
        }
    }

    pub fn zero() -> Self {
        Ball {
            neg: false,
            m: BUint::ZERO,
            e: 0,
            r: Mag::ZERO,
            nan: false,
        }
    }

    /// Normalise `±m · 2^e` to exactly `P` bits (truncating), adding the truncation error to `r`.
    fn norm(neg: bool, m: BUint<W>, e: i64, r: Mag) -> Self {
        if m.is_zero() {
            return Ball {
                neg: false,
                m,
                e: 0,
                r,
                nan: false,
            };
        }
        let bits = m.bits();
        let p = Self::P;
        if bits > p {
            let s = bits - p;
            let dropped = m.trailing_zeros() < s;
            let r = if dropped {
                r.add_up(&Mag::pow2(e + s as i64))
            } else {
                r
            };
            Ball {
                neg,
                m: m >> s,
                e: e + s as i64,
                r,
                nan: false,
            }
        } else {
            let s = p - bits;
            Ball {
                neg,
                m: m << s,
                e: e - s as i64,
                r,
                nan: false,
            }
        }
    }

    /// An upper bound on `|mid|`.
    pub fn mid_mag_up(&self) -> Mag {
        if self.m.is_zero() {
            return Mag::ZERO;
        }
        let s = Self::P - 64;
        let top = low_u128(&(self.m >> s));
        let dropped = self.m.trailing_zeros() < s;
        Mag::from_u128(top + dropped as u128, self.e + s as i64, true)
    }

    /// A lower bound on `|mid|`.
    pub fn mid_mag_down(&self) -> Mag {
        if self.m.is_zero() {
            return Mag::ZERO;
        }
        let s = Self::P - 64;
        Mag::from_u128(low_u128(&(self.m >> s)), self.e + s as i64, false)
    }

    /// A lower bound on `min |x|` over the ball (0 if the ball contains 0).
    pub fn lower_abs(&self) -> Mag {
        self.mid_mag_down().sub_down(&self.r)
    }

    pub fn from_i64(n: i64) -> Self {
        Self::from_dyadic_exact(n as i128, 0)
    }

    fn from_dyadic_exact(m: i128, e: i64) -> Self {
        Self::norm(m < 0, from_u128(m.unsigned_abs()), e, Mag::ZERO)
    }

    /// `ln 2`, parsed once at 512 bits (1024 for a wider ball) and narrowed to this width (radius: a few units in
    /// the last place).
    pub fn ln2() -> Self {
        if W > 16 {
            static WIDE: std::sync::OnceLock<Ball<32>> = std::sync::OnceLock::new();
            return WIDE.get_or_init(Ball::<32>::parse_ln2).widen::<W>();
        }
        static LN2: std::sync::OnceLock<Ball<16>> = std::sync::OnceLock::new();
        LN2.get_or_init(Ball::<16>::parse_ln2).widen::<W>()
    }

    fn parse_ln2() -> Self {
        let digits = LN2_HEX.trim();
        let n = (Self::P / 4 + 2) as usize;
        let mut d = BUint::<W>::ZERO;
        for c in digits[..n].chars() {
            let v = c.to_digit(16).expect("hex") as u64;
            d = (d << 4u32) | from_u128::<W>(v as u128);
        }
        let e = 4 * (digits.len() - n) as i64 - 1150;
        Self::norm(false, d, e, Mag::pow2(e))
    }

    /// `self / k` for a small positive integer `k`, using a one-limb division.
    pub fn div_u64(&self, k: u64) -> Self {
        if self.nan || k == 0 {
            return Self::nan();
        }
        let km = Mag::from_u128(k as u128, 0, false);
        let mut r = self.r.div_up(&km).expect("k > 0");
        if self.m.is_zero() {
            return Ball {
                neg: false,
                m: BUint::ZERO,
                e: 0,
                r,
                nan: false,
            };
        }
        let n = self.m << 64u32;
        let kb = from_u128::<W>(k as u128);
        let q = n / kb;
        let e = self.e - 64;
        if !(n % kb).is_zero() {
            r = r.add_up(&Mag::pow2(e));
        }
        Self::norm(self.neg, q, e, r)
    }

    pub fn mul_2exp(&self, k: i64) -> Self {
        let mut b = self.clone();
        if !b.m.is_zero() {
            b.e += k;
        }
        b.r = b.r.mul_2exp(k);
        b
    }

    fn add_signed(a: &Self, b: &Self, negate_b: bool) -> Self {
        if a.nan || b.nan {
            return Self::nan();
        }
        let bneg = b.neg ^ negate_b;
        let r = a.r.add_up(&b.r);
        if b.m.is_zero() {
            return Ball { r, ..a.clone() };
        }
        if a.m.is_zero() {
            return Ball {
                neg: bneg,
                m: b.m,
                e: b.e,
                r,
                nan: false,
            };
        }
        let p = Self::P as i64;
        let (x, xneg, y, yneg) = if a.e >= b.e {
            (a, a.neg, b, bneg)
        } else {
            (b, bneg, a, a.neg)
        };
        let d = x.e - y.e;
        let k = d.min(p - 1);
        let base = x.e - k;
        let xm = x.m << (k as u32);
        let sh = d - k;
        let mut r = r;
        let ym = if sh == 0 {
            y.m
        } else {
            r = r.add_up(&Mag::pow2(base));
            if sh >= 2 * p {
                BUint::ZERO
            } else {
                y.m >> (sh as u32)
            }
        };
        let (neg, m) = if xneg == yneg {
            (xneg, xm + ym)
        } else if xm >= ym {
            (xneg, xm - ym)
        } else {
            (yneg, ym - xm)
        };
        Self::norm(neg, m, base, r)
    }

    pub fn add_b(&self, o: &Self) -> Self {
        Self::add_signed(self, o, false)
    }

    pub fn sub_b(&self, o: &Self) -> Self {
        Self::add_signed(self, o, true)
    }

    pub fn mul_b(&self, o: &Self) -> Self {
        if self.nan || o.nan {
            return Self::nan();
        }
        let am = self.mid_mag_up();
        let bm = o.mid_mag_up();
        let r = am
            .mul_up(&o.r)
            .add_up(&bm.mul_up(&self.r))
            .add_up(&self.r.mul_up(&o.r));
        if self.m.is_zero() || o.m.is_zero() {
            return Ball {
                neg: false,
                m: BUint::ZERO,
                e: 0,
                r,
                nan: false,
            };
        }
        Self::norm(self.neg ^ o.neg, self.m * o.m, self.e + o.e, r)
    }

    pub fn div_b(&self, o: &Self) -> Self {
        if self.nan || o.nan {
            return Self::nan();
        }
        let ylo = o.lower_abs();
        if ylo.is_zero() {
            return Self::nan();
        }
        let ym_lo = o.mid_mag_down();
        let num = self
            .mid_mag_up()
            .mul_up(&o.r)
            .add_up(&o.mid_mag_up().mul_up(&self.r));
        let den = ym_lo.mul_down(&ylo);
        let Some(mut r) = num.div_up(&den) else {
            return Self::nan();
        };
        if self.m.is_zero() {
            return Ball {
                neg: false,
                m: BUint::ZERO,
                e: 0,
                r,
                nan: false,
            };
        }
        let p = Self::P;
        let n = self.m << p;
        let q = n / o.m;
        let e = self.e - p as i64 - o.e;
        if !(n % o.m).is_zero() {
            r = r.add_up(&Mag::pow2(e));
        }
        Self::norm(self.neg ^ o.neg, q, e, r)
    }

    pub fn sqrt_b(&self) -> Self {
        if self.nan || self.neg {
            return Self::nan();
        }
        if self.m.is_zero() {
            return if self.r.is_zero() {
                Self::zero()
            } else {
                Self::nan()
            };
        }
        let lo = self.lower_abs();
        if lo.is_zero() {
            return Self::nan();
        }
        let p = Self::P;
        let s = if (self.e - p as i64).rem_euclid(2) == 0 {
            p
        } else {
            p - 1
        };
        let root = isqrt(self.m << s);
        let e = (self.e - s as i64) / 2;
        let r = Mag::pow2(e).add_up(&self.r.div_up(&lo.sqrt_down().mul_2exp(1)).expect("lo > 0"));
        Self::norm(false, root, e, r)
    }

    pub fn ln_b(&self) -> Self {
        if self.nan || self.neg || self.m.is_zero() {
            return Self::nan();
        }
        let lo = self.lower_abs();
        if lo.is_zero() {
            return Self::nan();
        }
        let p = Self::P as i64;
        // mid = f · 2^k with f = m · 2^(1−P) ∈ [1, 2).
        let k = self.e + p - 1;
        let f = Ball {
            neg: false,
            m: self.m,
            e: 1 - p,
            r: Mag::ZERO,
            nan: false,
        };
        let mut g = f;
        for _ in 0..8 {
            g = g.sqrt_b();
        }
        // ln f = 256 ln g = 512 atanh(s), s = (g − 1)/(g + 1) ∈ [0, 0.00136).
        let one = Self::from_i64(1);
        let s = g.sub_b(&one).div_b(&g.add_b(&one));
        let s2 = s.mul_b(&s);
        let jn = (Self::P as i64 + 10) / 19 + 2;
        let mut term = s.clone();
        let mut sum = s.clone();
        for j in 1..jn {
            term = term.mul_b(&s2);
            sum = sum.add_b(&term.div_u64(2 * j as u64 + 1));
        }
        // Remainder Σ_{j ≥ J} s^(2j+1)/(2j+1) ≤ s^(2J+1)/((2J+1)(1 − s²)) ≤ 2 s^(2J+1) for s < 1/2.
        let su = s.mid_mag_up().add_up(&s.r);
        sum.r = sum.r.add_up(&su.pow_up(2 * jn as u32 + 1).mul_2exp(1));
        let mut res = sum
            .mul_2exp(9)
            .add_b(&Self::ln2().mul_b(&Self::from_i64(k)));
        // The input radius: |ln x − ln mid| ≤ r / min x.
        res.r = res.r.add_up(&self.r.div_up(&lo).expect("lo > 0"));
        res
    }

    /// The same ball at another width (exact when `V ≥ W`; truncated, with the error added to the radius,
    /// otherwise).
    pub fn widen<const V: usize>(&self) -> Ball<V> {
        if self.nan {
            return Ball::nan();
        }
        let mut d = [0u64; V];
        let src = self.m.digits();
        // The midpoint has P = 32·W bits, so it lives in the low W/2 limbs.
        let mut e = self.e;
        let n = W / 2;
        if n <= V {
            d[..n].copy_from_slice(&src[..n]);
        } else {
            // Keep the top V limbs.
            d.copy_from_slice(&src[n - V..n]);
            e += 64 * (n - V) as i64;
        }
        let dropped = n > V && src[..n - V].iter().any(|&x| x != 0);
        let r = if dropped {
            self.r.add_up(&Mag::pow2(e))
        } else {
            self.r
        };
        Ball::<V>::norm(self.neg, BUint::from_digits(d), e, r)
    }

    /// The midpoint as `f64` (correctly rounded).
    pub fn mid_f64(&self) -> f64 {
        if self.nan {
            return f64::NAN;
        }
        if self.m.is_zero() {
            return 0.0;
        }
        let s = Self::P - 120;
        let mut top = low_u128(&(self.m >> s));
        if self.m.trailing_zeros() < s {
            top |= 1;
        }
        let e = (self.e + s as i64).clamp(i32::MIN as i64 / 2, i32::MAX as i64 / 2) as i32;
        let t = top as i128;
        crate::dyadic_to_f64(if self.neg { -t } else { t }, e)
    }

    /// Bits of relative accuracy, `log2(|mid| / r)` (∞ if exact).
    pub fn rel_bits(&self) -> f64 {
        if self.nan {
            return f64::NAN;
        }
        if self.r.is_zero() {
            return f64::INFINITY;
        }
        self.mid_mag_down().log2() - self.r.log2()
    }

    /// Is the value ≤ n? `Some` only when the ball proves it.
    pub fn le_i64(&self, n: i64) -> Option<bool> {
        let d = self.sub_b(&Self::from_i64(n));
        if d.nan {
            return None;
        }
        if d.m.is_zero() {
            return if d.r.is_zero() { Some(true) } else { None };
        }
        let lo = d.mid_mag_down();
        if d.neg {
            (lo.cmp_mag(&d.r) != Ordering::Less).then_some(true)
        } else {
            (lo.cmp_mag(&d.r) == Ordering::Greater).then_some(false)
        }
    }
}

impl<const W: usize> Scalar for Ball<W> {
    fn name() -> String {
        format!("ball{}", Self::P)
    }
    const CERTIFIED: bool = true;
    fn from_f64(x: f64) -> Self {
        if !x.is_finite() {
            return Self::nan();
        }
        if x == 0.0 {
            return Self::zero();
        }
        let b = x.to_bits();
        let exp = ((b >> 52) & 0x7ff) as i64;
        let frac = (b & ((1u64 << 52) - 1)) as i128;
        let (m, e) = if exp == 0 {
            (frac, -1074)
        } else {
            (frac | (1 << 52), exp - 1075)
        };
        Self::from_dyadic_exact(if x < 0.0 { -m } else { m }, e)
    }
    fn from_dyadic(m: i128, e: i32) -> Self {
        Self::from_dyadic_exact(m, e as i64)
    }
    fn add(&self, o: &Self) -> Self {
        self.add_b(o)
    }
    fn sub(&self, o: &Self) -> Self {
        self.sub_b(o)
    }
    fn mul(&self, o: &Self) -> Self {
        self.mul_b(o)
    }
    fn div(&self, o: &Self) -> Self {
        self.div_b(o)
    }
    fn neg(&self) -> Self {
        let mut b = self.clone();
        if !b.m.is_zero() {
            b.neg = !b.neg;
        }
        b
    }
    fn sqrt(&self) -> Self {
        self.sqrt_b()
    }
    fn ln(&self) -> Self {
        self.ln_b()
    }
    fn to_f64(&self) -> f64 {
        self.mid_f64()
    }
    fn le_int(&self, n: i64) -> Option<bool> {
        self.le_i64(n)
    }
    fn radius_f64(&self) -> f64 {
        if self.nan {
            f64::NAN
        } else {
            self.r.to_f64_up()
        }
    }
    fn fingerprint(&self, h: &mut Fnv) {
        h.bytes(&[self.neg as u8, self.nan as u8]);
        h.i64(self.e);
        for d in self.m.digits() {
            h.u64(*d);
        }
        h.u64(self.r.m);
        h.i64(self.r.e);
    }
    fn to_ref(&self) -> Ball<16> {
        self.widen::<16>()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type B = Ball<4>;

    fn contains(b: &B, x: f64) -> bool {
        // f64 checks are only meaningful well above the ball's radius; used with simple values.
        (b.mid_f64() - x).abs() <= b.radius_f64() + 1e-300 + x.abs() * 1e-15
    }

    #[test]
    fn exact_small_arithmetic() {
        let a = B::from_i64(7);
        let b = B::from_i64(-3);
        assert_eq!(a.add_b(&b).mid_f64(), 4.0);
        assert!(a.add_b(&b).r.is_zero());
        assert_eq!(a.mul_b(&b).mid_f64(), -21.0);
        assert!(a.mul_b(&b).r.is_zero());
        assert_eq!(a.sub_b(&a).mid_f64(), 0.0);
        assert_eq!(a.le_i64(7), Some(true));
        assert_eq!(a.le_i64(6), Some(false));
    }

    #[test]
    fn division_and_roots_enclose() {
        let third = B::from_i64(1).div_b(&B::from_i64(3));
        assert!(contains(&third, 1.0 / 3.0));
        assert!(third.rel_bits() > 120.0);
        let r2 = B::from_i64(2).sqrt_b();
        assert!(contains(&r2, core::f64::consts::SQRT_2));
        assert!(r2.rel_bits() > 120.0);
        // (√2)² − 2 must contain 0.
        let z = r2.mul_b(&r2).sub_b(&B::from_i64(2));
        assert_eq!(z.le_i64(0), None);
    }

    #[test]
    fn logarithm_matches_known_values() {
        let l2 = B::from_i64(2).ln_b();
        assert!(contains(&l2, core::f64::consts::LN_2));
        assert!(l2.rel_bits() > 100.0, "{}", l2.rel_bits());
        let l10 = B::from_i64(10).ln_b();
        assert!(contains(&l10, core::f64::consts::LN_10));
        // ln(1/7) = −ln 7.
        let a = B::from_i64(1).div_b(&B::from_i64(7)).ln_b();
        let b = B::from_i64(7).ln_b();
        let s = a.add_b(&b);
        assert_eq!(
            s.le_i64(0),
            None,
            "must contain 0: mid {} r {}",
            s.mid_f64(),
            s.radius_f64()
        );
        assert!(s.radius_f64() < 1e-28);
        // A tiny and a huge argument.
        let t = B::from_dyadic(3, -2000).ln_b();
        assert!(contains(&t, 3f64.ln() - 2000.0 * core::f64::consts::LN_2));
    }

    #[test]
    fn integer_square_root_is_the_floor() {
        for k in [1u32, 2, 3, 63, 64, 65, 105, 106, 107, 200, 255] {
            for d in [0i64, -1, 1] {
                let base = BUint::<8>::power_of_two(k);
                let n = match d.cmp(&0) {
                    Ordering::Less => base - BUint::ONE,
                    Ordering::Greater => base + BUint::ONE,
                    Ordering::Equal => base,
                };
                let r = isqrt(n);
                assert!(
                    r * r <= n && (r + BUint::ONE) * (r + BUint::ONE) > n,
                    "k={k} d={d}"
                );
                let sq = r * r; // a perfect square and its neighbours
                assert_eq!(isqrt(sq), r);
                if !sq.is_zero() {
                    assert_eq!(isqrt(sq - BUint::ONE), r - BUint::ONE);
                }
            }
        }
    }

    #[test]
    fn ln2_constant_agrees_across_widths() {
        let third = B::from_i64(1).div_u64(3);
        assert!(contains(&third, 1.0 / 3.0) && third.rel_bits() > 120.0);
        let a = Ball::<4>::ln2();
        let b = Ball::<16>::ln2();
        assert_eq!(a.mid_f64(), b.mid_f64());
        assert!(b.rel_bits() > 500.0);
    }
}

/// `BigF<W>`: the same `P`-bit arithmetic as [`Ball<W>`] with the radius thrown away after every operation, i.e.
/// a deterministic `P`-bit float (truncating rounding) with no error bound. For long integrations, where ball
/// radii grow far faster than the true error (the dependency or "wrapping" effect), this keeps the precision
/// and gives up the certificate. Fast-path type: decisions come from the midpoint's sign and can be wrong.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BigF<const W: usize>(pub Ball<W>);

impl<const W: usize> BigF<W> {
    fn wrap(mut b: Ball<W>) -> Self {
        b.r = Mag::ZERO;
        BigF(b)
    }
}

impl<const W: usize> Scalar for BigF<W> {
    fn name() -> String {
        format!("bigf{}", Ball::<W>::P)
    }
    const CERTIFIED: bool = false;
    fn from_f64(x: f64) -> Self {
        Self::wrap(Ball::from_f64(x))
    }
    fn from_dyadic(m: i128, e: i32) -> Self {
        Self::wrap(Ball::from_dyadic(m, e))
    }
    fn add(&self, o: &Self) -> Self {
        Self::wrap(self.0.add_b(&o.0))
    }
    fn sub(&self, o: &Self) -> Self {
        Self::wrap(self.0.sub_b(&o.0))
    }
    fn mul(&self, o: &Self) -> Self {
        Self::wrap(self.0.mul_b(&o.0))
    }
    fn div(&self, o: &Self) -> Self {
        Self::wrap(self.0.div_b(&o.0))
    }
    fn neg(&self) -> Self {
        BigF(Scalar::neg(&self.0))
    }
    fn sqrt(&self) -> Self {
        Self::wrap(self.0.sqrt_b())
    }
    fn ln(&self) -> Self {
        Self::wrap(self.0.ln_b())
    }
    fn to_f64(&self) -> f64 {
        self.0.mid_f64()
    }
    fn le_int(&self, n: i64) -> Option<bool> {
        let d = self.0.sub_b(&Ball::from_i64(n));
        if d.nan {
            None
        } else {
            Some(d.neg || d.m.is_zero())
        }
    }
    fn fingerprint(&self, h: &mut Fnv) {
        self.0.fingerprint(h)
    }
    fn to_ref(&self) -> Ball<16> {
        let mut b = self.0.widen::<16>();
        b.r = Mag::ZERO;
        b
    }
}
