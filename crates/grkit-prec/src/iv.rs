//! `Iv`: an `f64` interval `[lo, hi]`. Each operation rounds to nearest and then widens the result by one ulp
//! outward, which covers the at-most-half-ulp error of a correctly rounded IEEE operation without switching the
//! rounding mode (Rust has no portable way to do that). The logarithm is widened by two ulps, trusting
//! `libm::log`'s documented error below one ulp (inferred from its source, a port of FreeBSD's msun; not
//! proven here). Cheapest certified type: about 53 bits, and the first rung of [`crate::decide::escalate`].

use crate::{next_down, next_up, Fnv, Scalar};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Iv {
    pub lo: f64,
    pub hi: f64,
}

impl Iv {
    pub fn point(x: f64) -> Iv {
        Iv { lo: x, hi: x }
    }
    fn nan() -> Iv {
        Iv {
            lo: f64::NAN,
            hi: f64::NAN,
        }
    }
    fn is_nan(&self) -> bool {
        self.lo.is_nan() || self.hi.is_nan()
    }
    fn widen(lo: f64, hi: f64) -> Iv {
        Iv {
            lo: next_down(lo),
            hi: next_up(hi),
        }
    }
}

impl Scalar for Iv {
    fn name() -> String {
        "iv64".into()
    }
    const CERTIFIED: bool = true;
    fn from_f64(x: f64) -> Self {
        Iv::point(x)
    }
    fn from_dyadic(m: i128, e: i32) -> Self {
        let x = crate::dyadic_to_f64(m, e);
        // Exact if m fits in 53 bits after removing trailing zeros and there is no under/overflow. The value itself
        // must be normal, not only the rounded one: (2^53 − 1) · 2^−1075 rounds up to 2^−1022.
        let tz = if m == 0 { 0 } else { m.trailing_zeros() };
        let sig = 128 - (m.unsigned_abs() >> tz).leading_zeros();
        if m == 0 {
            Iv::point(0.0)
        } else if sig <= 53 && x.is_finite() && !crate::below_normal(m.unsigned_abs(), e as i64) {
            Iv::point(x)
        } else {
            Iv::widen(x, x)
        }
    }
    fn add(&self, o: &Self) -> Self {
        Iv::widen(self.lo + o.lo, self.hi + o.hi)
    }
    fn sub(&self, o: &Self) -> Self {
        Iv::widen(self.lo - o.hi, self.hi - o.lo)
    }
    fn mul(&self, o: &Self) -> Self {
        let p = [
            self.lo * o.lo,
            self.lo * o.hi,
            self.hi * o.lo,
            self.hi * o.hi,
        ];
        if p.iter().any(|x| x.is_nan()) {
            return Iv::nan();
        }
        let lo = p.iter().cloned().fold(f64::INFINITY, f64::min);
        let hi = p.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        Iv::widen(lo, hi)
    }
    fn div(&self, o: &Self) -> Self {
        if o.is_nan() || self.is_nan() || (o.lo <= 0.0 && o.hi >= 0.0) {
            return Iv::nan();
        }
        let p = [
            self.lo / o.lo,
            self.lo / o.hi,
            self.hi / o.lo,
            self.hi / o.hi,
        ];
        let lo = p.iter().cloned().fold(f64::INFINITY, f64::min);
        let hi = p.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        Iv::widen(lo, hi)
    }
    fn neg(&self) -> Self {
        Iv {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
    fn sqrt(&self) -> Self {
        if self.is_nan() || self.lo <= 0.0 {
            return Iv::nan();
        }
        Iv::widen(self.lo.sqrt(), self.hi.sqrt())
    }
    fn ln(&self) -> Self {
        if self.is_nan() || self.lo <= 0.0 {
            return Iv::nan();
        }
        Iv {
            lo: next_down(next_down(libm::log(self.lo))),
            hi: next_up(next_up(libm::log(self.hi))),
        }
    }
    fn to_f64(&self) -> f64 {
        0.5 * self.lo + 0.5 * self.hi
    }
    fn le_int(&self, n: i64) -> Option<bool> {
        if self.is_nan() {
            return None;
        }
        // n as f64 may round for |n| > 2^53; compare conservatively.
        let nf = n as f64;
        let n_lo = if (nf as i128) > n as i128 {
            next_down(nf)
        } else {
            nf
        };
        let n_hi = if (nf as i128) < n as i128 {
            next_up(nf)
        } else {
            nf
        };
        if self.hi <= n_lo {
            Some(true)
        } else if self.lo > n_hi {
            Some(false)
        } else {
            None
        }
    }
    fn radius_f64(&self) -> f64 {
        next_up(0.5 * (self.hi - self.lo))
    }
    fn fingerprint(&self, h: &mut Fnv) {
        h.f64(self.lo);
        h.f64(self.hi);
    }
    fn to_ref(&self) -> crate::Ball<16> {
        let b = crate::Ball::<16>::from_f64(self.lo).add_b(&crate::Ball::from_f64(self.hi));
        b.mul_2exp(-1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A value just below the smallest normal number rounds up to it; the interval must still hold the value.
    #[test]
    fn a_value_that_rounds_into_the_normal_range_is_not_a_point() {
        let m = (1i128 << 53) - 1;
        let x = Iv::from_dyadic(m, -1075);
        assert!(x.lo < f64::MIN_POSITIVE && x.hi > f64::MIN_POSITIVE);
        let x = Iv::from_dyadic(-m, -1075);
        assert!(x.lo < -f64::MIN_POSITIVE && x.hi > -f64::MIN_POSITIVE);
        // the neighbours that are exact stay points
        assert_eq!(
            Iv::from_dyadic(m, -1074),
            Iv::point(m as f64 * f64::from_bits(1))
        );
        assert_eq!(Iv::from_dyadic(1, -1022), Iv::point(f64::MIN_POSITIVE));
        assert_eq!(Iv::from_dyadic(0, -1075), Iv::point(0.0));
    }

    #[test]
    fn encloses_and_refuses_to_guess() {
        let t = Iv::point(1.0).div(&Iv::point(3.0));
        assert!(t.lo < 1.0 / 3.0 && t.hi > 1.0 / 3.0);
        let back = t.mul(&Iv::point(3.0));
        assert_eq!(back.le_int(1), None);
        assert_eq!(Iv::point(0.5).le_int(1), Some(true));
        assert_eq!(Iv::point(1.5).le_int(1), Some(false));
        let l = Iv::point(2.0).ln();
        assert!(l.lo < core::f64::consts::LN_2 && l.hi > core::f64::consts::LN_2);
    }
}
