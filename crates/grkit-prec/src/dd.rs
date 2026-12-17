//! Double-double: a value `hi + lo` with `|lo| ≤ ulp(hi)/2`, about 106 bits, from IEEE `f64` operations only
//! (Dekker and Knuth error-free transformations, after the QD library of Hida, Li and Bailey 2001). The split
//! uses Dekker's constant rather than a fused multiply-add, so the result is the same with or without FMA
//! hardware. Fast path: no error bound is kept, and decisions near the boundary can be wrong.

use crate::{Fnv, Scalar};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dd {
    pub hi: f64,
    pub lo: f64,
}

#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}

#[inline]
fn quick_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    (s, b - (s - a))
}

#[inline]
fn split(a: f64) -> (f64, f64) {
    const SPLITTER: f64 = 134_217_729.0; // 2^27 + 1
    let t = SPLITTER * a;
    let hi = t - (t - a);
    (hi, a - hi)
}

#[inline]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let (ah, al) = split(a);
    let (bh, bl) = split(b);
    (p, ((ah * bh - p) + ah * bl + al * bh) + al * bl)
}

fn inv_factorials() -> &'static [Dd; 17] {
    static T: std::sync::OnceLock<[Dd; 17]> = std::sync::OnceLock::new();
    T.get_or_init(|| {
        let mut t = [Dd::new(1.0); 17];
        for n in 1..17 {
            t[n] = t[n - 1].div_dd(Dd::new(n as f64));
        }
        t
    })
}

const LN2: Dd = Dd {
    hi: core::f64::consts::LN_2,
    lo: 2.319_046_813_846_299_6e-17,
};

impl Dd {
    pub const fn new(x: f64) -> Dd {
        Dd { hi: x, lo: 0.0 }
    }

    pub fn add_dd(self, b: Dd) -> Dd {
        let (s, e) = two_sum(self.hi, b.hi);
        let (t, f) = two_sum(self.lo, b.lo);
        let (s, e) = quick_two_sum(s, e + t);
        let (hi, lo) = quick_two_sum(s, e + f);
        Dd { hi, lo }
    }

    pub fn neg_dd(self) -> Dd {
        Dd {
            hi: -self.hi,
            lo: -self.lo,
        }
    }

    pub fn mul_dd(self, b: Dd) -> Dd {
        let (p, e) = two_prod(self.hi, b.hi);
        let (hi, lo) = quick_two_sum(p, e + (self.hi * b.lo + self.lo * b.hi));
        Dd { hi, lo }
    }

    pub fn mul_f64(self, b: f64) -> Dd {
        let (p, e) = two_prod(self.hi, b);
        let (hi, lo) = quick_two_sum(p, e + self.lo * b);
        Dd { hi, lo }
    }

    pub fn div_dd(self, b: Dd) -> Dd {
        let q1 = self.hi / b.hi;
        let r = self.add_dd(b.mul_f64(q1).neg_dd());
        let q2 = r.hi / b.hi;
        let r = r.add_dd(b.mul_f64(q2).neg_dd());
        let q3 = r.hi / b.hi;
        let (hi, lo) = quick_two_sum(q1, q2);
        Dd { hi, lo }.add_dd(Dd::new(q3))
    }

    pub fn sqrt_dd(self) -> Dd {
        if self.hi <= 0.0 {
            return Dd::new(if self.hi == 0.0 { 0.0 } else { f64::NAN });
        }
        let q = self.hi.sqrt();
        let qq = Dd::new(q).mul_dd(Dd::new(q));
        let corr = self.add_dd(qq.neg_dd()).hi * (0.5 / q);
        let (hi, lo) = quick_two_sum(q, corr);
        Dd { hi, lo }
    }

    /// `e^x`: `x = k ln 2 + r`, `e^r = (e^(r/32))^32` with a 16-term Taylor series (squaring 5 times keeps the
    /// relative error growth to a factor of 32).
    pub fn exp_dd(self) -> Dd {
        if self.hi > 709.0 {
            return Dd::new(f64::INFINITY);
        }
        if self.hi < -745.0 {
            return Dd::new(0.0);
        }
        let k = libm::round(self.hi / LN2.hi);
        let r = self.add_dd(LN2.mul_f64(k).neg_dd());
        let r = r.mul_f64(1.0 / 32.0);
        // Horner with 1/n! for n ≤ 16, computed once.
        let inv = inv_factorials();
        let mut sum = inv[16];
        for n in (0..16).rev() {
            sum = sum.mul_dd(r).add_dd(inv[n]);
        }
        for _ in 0..5 {
            sum = sum.mul_dd(sum);
        }
        Dd {
            hi: libm::scalbn(sum.hi, k as i32),
            lo: libm::scalbn(sum.lo, k as i32),
        }
    }

    /// `ln a` by one Newton step from `libm::log`: `x + a·e^(−x) − 1`.
    pub fn ln_dd(self) -> Dd {
        if self.hi <= 0.0 {
            return Dd::new(if self.hi == 0.0 {
                f64::NEG_INFINITY
            } else {
                f64::NAN
            });
        }
        let x = Dd::new(libm::log(self.hi));
        x.add_dd(self.mul_dd(x.neg_dd().exp_dd()))
            .add_dd(Dd::new(-1.0))
    }
}

impl Scalar for Dd {
    fn name() -> String {
        "dd".into()
    }
    const CERTIFIED: bool = false;
    fn from_f64(x: f64) -> Self {
        Dd::new(x)
    }
    fn from_dyadic(m: i128, e: i32) -> Self {
        // Exact when |m| < 2^106: hi takes the top bits rounded, lo the (exact) remainder.
        let hi = crate::dyadic_to_f64(m, 0);
        let rest = m - hi as i128;
        let lo = crate::dyadic_to_f64(rest, 0);
        let (hi, lo) = quick_two_sum(hi, lo);
        Dd {
            hi: libm::scalbn(hi, e),
            lo: libm::scalbn(lo, e),
        }
    }
    fn add(&self, o: &Self) -> Self {
        self.add_dd(*o)
    }
    fn sub(&self, o: &Self) -> Self {
        self.add_dd(o.neg_dd())
    }
    fn mul(&self, o: &Self) -> Self {
        self.mul_dd(*o)
    }
    fn div(&self, o: &Self) -> Self {
        self.div_dd(*o)
    }
    fn neg(&self) -> Self {
        self.neg_dd()
    }
    fn sqrt(&self) -> Self {
        self.sqrt_dd()
    }
    fn ln(&self) -> Self {
        self.ln_dd()
    }
    fn to_f64(&self) -> f64 {
        self.hi + self.lo
    }
    fn le_int(&self, n: i64) -> Option<bool> {
        let d = self.add_dd(Dd::from_dyadic(n as i128, 0).neg_dd());
        Some(d.hi < 0.0 || (d.hi == 0.0 && d.lo <= 0.0))
    }
    fn fingerprint(&self, h: &mut Fnv) {
        h.f64(self.hi);
        h.f64(self.lo);
    }
    fn to_ref(&self) -> crate::Ball<16> {
        crate::Ball::<16>::from_f64(self.hi).add_b(&crate::Ball::from_f64(self.lo))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn third_and_root_two_to_about_106_bits() {
        let t = Dd::new(1.0).div_dd(Dd::new(3.0));
        let back = t.mul_dd(Dd::new(3.0)).add_dd(Dd::new(-1.0));
        assert!(back.hi.abs() < 1e-31);
        let r = Dd::new(2.0).sqrt_dd();
        let back = r.mul_dd(r).add_dd(Dd::new(-2.0));
        assert!(back.hi.abs() < 1e-31);
    }

    #[test]
    fn log_of_two_matches_the_constant() {
        let l = Dd::new(2.0).ln_dd().add_dd(LN2.neg_dd());
        assert!(l.hi.abs() < 1e-31, "{:e}", l.hi);
        let e = Dd::new(1.0).exp_dd();
        // e = 2.718281828459045 + 1.4456468917292502e-16
        let d = e.add_dd(Dd {
            hi: -core::f64::consts::E,
            lo: -1.445_646_891_729_250_2e-16,
        });
        // About 100 bits: the squarings and the Taylor sum cost a few of the 106.
        assert!(d.hi.abs() < 1e-29, "{:e}", d.hi);
    }
}
