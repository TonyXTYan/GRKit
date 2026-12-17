//! `MpIv<P>`: an interval of two MPFR numbers at `P` bits, the lower end rounded down and the upper end rounded
//! up at every step (MPFR's directed rounding is correct by specification, for `ln` and `√` too). Feature
//! `mpfr`, off by default.
//!
//! Licence: MPFR and GMP are LGPL-3.0-or-later (the `rug` and `gmp-mpfr-sys` crates are LGPL too). Linking them
//! into a distributed binary brings the LGPL's conditions (users must be able to relink against a modified
//! library); the default GRKit build stays pure-Rust MIT. They are C libraries, so they do not build for
//! `wasm32-unknown-unknown` (the web demos).

use crate::{Fnv, Scalar};
use rug::float::Round;
use rug::Float;

#[derive(Clone, Debug)]
pub struct MpIv<const P: u32> {
    pub lo: Float,
    pub hi: Float,
}

impl<const P: u32> MpIv<P> {
    fn nan() -> Self {
        MpIv {
            lo: Float::with_val(P, f64::NAN),
            hi: Float::with_val(P, f64::NAN),
        }
    }
    fn is_nan(&self) -> bool {
        self.lo.is_nan() || self.hi.is_nan()
    }
}

macro_rules! down {
    ($e:expr) => {
        Float::with_val_round(P, $e, Round::Down).0
    };
}
macro_rules! up {
    ($e:expr) => {
        Float::with_val_round(P, $e, Round::Up).0
    };
}

impl<const P: u32> Scalar for MpIv<P> {
    fn name() -> String {
        format!("mpfr{P}")
    }
    const CERTIFIED: bool = true;
    fn from_f64(x: f64) -> Self {
        MpIv {
            lo: down!(x),
            hi: up!(x),
        }
    }
    fn from_dyadic(m: i128, e: i32) -> Self {
        let lo: Float = down!(m) << e;
        let hi: Float = up!(m) << e;
        MpIv { lo, hi }
    }
    fn add(&self, o: &Self) -> Self {
        MpIv {
            lo: down!(&self.lo + &o.lo),
            hi: up!(&self.hi + &o.hi),
        }
    }
    fn sub(&self, o: &Self) -> Self {
        MpIv {
            lo: down!(&self.lo - &o.hi),
            hi: up!(&self.hi - &o.lo),
        }
    }
    fn mul(&self, o: &Self) -> Self {
        if self.is_nan() || o.is_nan() {
            return Self::nan();
        }
        let pairs = [
            (&self.lo, &o.lo),
            (&self.lo, &o.hi),
            (&self.hi, &o.lo),
            (&self.hi, &o.hi),
        ];
        let mut lo: Option<Float> = None;
        let mut hi: Option<Float> = None;
        for (a, b) in pairs {
            let d: Float = down!(a * b);
            let u: Float = up!(a * b);
            lo = Some(match lo {
                Some(l) if l <= d => l,
                _ => d,
            });
            hi = Some(match hi {
                Some(h) if h >= u => h,
                _ => u,
            });
        }
        MpIv {
            lo: lo.expect("4 products"),
            hi: hi.expect("4 products"),
        }
    }
    fn div(&self, o: &Self) -> Self {
        if self.is_nan() || o.is_nan() || (o.lo <= 0 && o.hi >= 0) {
            return Self::nan();
        }
        let pairs = [
            (&self.lo, &o.lo),
            (&self.lo, &o.hi),
            (&self.hi, &o.lo),
            (&self.hi, &o.hi),
        ];
        let mut lo: Option<Float> = None;
        let mut hi: Option<Float> = None;
        for (a, b) in pairs {
            let d: Float = down!(a / b);
            let u: Float = up!(a / b);
            lo = Some(match lo {
                Some(l) if l <= d => l,
                _ => d,
            });
            hi = Some(match hi {
                Some(h) if h >= u => h,
                _ => u,
            });
        }
        MpIv {
            lo: lo.expect("4 quotients"),
            hi: hi.expect("4 quotients"),
        }
    }
    fn neg(&self) -> Self {
        MpIv {
            lo: Float::with_val(P, -&self.hi),
            hi: Float::with_val(P, -&self.lo),
        }
    }
    fn sqrt(&self) -> Self {
        if self.is_nan() || self.lo <= 0 {
            return Self::nan();
        }
        MpIv {
            lo: down!(self.lo.sqrt_ref()),
            hi: up!(self.hi.sqrt_ref()),
        }
    }
    fn ln(&self) -> Self {
        if self.is_nan() || self.lo <= 0 {
            return Self::nan();
        }
        MpIv {
            lo: down!(self.lo.ln_ref()),
            hi: up!(self.hi.ln_ref()),
        }
    }
    fn to_f64(&self) -> f64 {
        let mid: Float = Float::with_val(P + 1, &self.lo + &self.hi) / 2u32;
        mid.to_f64()
    }
    fn le_int(&self, n: i64) -> Option<bool> {
        if self.is_nan() {
            None
        } else if self.hi <= n {
            Some(true)
        } else if self.lo > n {
            Some(false)
        } else {
            None
        }
    }
    fn radius_f64(&self) -> f64 {
        let w: Float = up!(&self.hi - &self.lo);
        w.to_f64_round(Round::Up) * 0.5
    }
    fn fingerprint(&self, h: &mut Fnv) {
        h.bytes(self.lo.to_string_radix(16, None).as_bytes());
        h.bytes(self.hi.to_string_radix(16, None).as_bytes());
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mpfr_interval_encloses_ln2() {
        let l = MpIv::<128>::from_f64(2.0).ln();
        assert!(l.lo < core::f64::consts::LN_2 + 1e-16 && l.hi > core::f64::consts::LN_2 - 1e-16);
        assert!(l.radius_f64() < 1e-37);
    }
}
