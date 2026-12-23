//! `Mag`: a non-negative number `m · 2^e` with a 64-bit mantissa, used only for error bounds (ball radii).
//! Every operation rounds in a stated direction (`_up` gives an upper bound, `_down` a lower bound), so a radius
//! built from these operations is never smaller than the true error. Arb's `mag_t` is the same idea with 30 bits.

use core::cmp::Ordering;

/// `m · 2^e`, with `m` either 0 or normalised so bit 63 is set.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Mag {
    pub m: u64,
    pub e: i64,
}

impl Mag {
    pub const ZERO: Mag = Mag { m: 0, e: 0 };

    pub fn is_zero(&self) -> bool {
        self.m == 0
    }

    /// `2^e` exactly.
    pub fn pow2(e: i64) -> Mag {
        Mag {
            m: 1 << 63,
            e: e - 63,
        }
    }

    /// `v · 2^e`, rounded up (`up = true`) or down.
    pub fn from_u128(v: u128, e: i64, up: bool) -> Mag {
        if v == 0 {
            return Mag::ZERO;
        }
        let bits = 128 - v.leading_zeros() as i64;
        if bits > 64 {
            let s = bits - 64;
            let mut m = v >> s;
            let dropped = v & ((1u128 << s) - 1) != 0;
            let mut e = e + s;
            if up && dropped {
                m += 1;
                if m == 1u128 << 64 {
                    m = 1u128 << 63;
                    e += 1;
                }
            }
            Mag { m: m as u64, e }
        } else {
            let s = 64 - bits;
            Mag {
                m: (v << s) as u64,
                e: e - s,
            }
        }
    }

    /// An upper bound on `|x|` (exact: every finite `f64` is `m · 2^e` with a 53-bit `m`).
    pub fn from_f64_up(x: f64) -> Mag {
        let x = x.abs();
        if x == 0.0 {
            return Mag::ZERO;
        }
        let b = x.to_bits();
        let exp = ((b >> 52) & 0x7ff) as i64;
        let frac = b & ((1u64 << 52) - 1);
        let (m, e) = if exp == 0 {
            (frac, -1074)
        } else {
            (frac | (1 << 52), exp - 1075)
        };
        Mag::from_u128(m as u128, e, true)
    }

    /// The value as `f64`, rounded up (`+∞` if it overflows); for reports.
    pub fn to_f64_up(&self) -> f64 {
        if self.m == 0 {
            return 0.0;
        }
        if crate::below_normal(self.m as u128, self.e) {
            return f64::from_bits(crate::subnormal_steps(self.m as u128, self.e, true));
        }
        // Keep 53 bits, rounding up.
        let mut top = self.m >> 11;
        let mut e = self.e + 11;
        if self.m & 0x7ff != 0 {
            top += 1;
            if top == 1 << 53 {
                top >>= 1;
                e += 1;
            }
        }
        if e > 2000 {
            return f64::INFINITY;
        }
        libm::scalbn(top as f64, e as i32)
    }

    /// `log2` of the value, roughly; for reports.
    pub fn log2(&self) -> f64 {
        if self.m == 0 {
            return f64::NEG_INFINITY;
        }
        (self.m as f64).log2() + self.e as f64
    }

    pub fn cmp_mag(&self, o: &Mag) -> Ordering {
        match (self.m == 0, o.m == 0) {
            (true, true) => Ordering::Equal,
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            _ => self.e.cmp(&o.e).then(self.m.cmp(&o.m)),
        }
    }

    /// `self + o`, rounded up.
    pub fn add_up(&self, o: &Mag) -> Mag {
        if self.m == 0 {
            return *o;
        }
        if o.m == 0 {
            return *self;
        }
        let (a, b) = if self.e >= o.e { (self, o) } else { (o, self) };
        // a·2^(a.e) + b·2^(b.e): put a at 2^(a.e − 62) so the sum fits in 128 bits, and round b's shift up.
        let base = a.e - 62;
        let av = (a.m as u128) << 62;
        let s = base - b.e; // ≥ −62
        let bv = if s <= 0 {
            (b.m as u128) << (-s)
        } else if s >= 128 {
            1
        } else {
            let v = (b.m as u128) >> s;
            if (b.m as u128) & ((1u128 << s) - 1) != 0 {
                v + 1
            } else {
                v
            }
        };
        Mag::from_u128(av + bv, base, true)
    }

    /// `max(self − o, 0)`, rounded down.
    pub fn sub_down(&self, o: &Mag) -> Mag {
        if o.m == 0 {
            return *self;
        }
        if self.cmp_mag(o) != Ordering::Greater {
            return Mag::ZERO;
        }
        let base = self.e - 63;
        let av = (self.m as u128) << 63;
        let s = base - o.e; // o < self so o.e ≤ self.e, s ≥ −63
        let bv = if s <= 0 {
            (o.m as u128) << (-s)
        } else if s >= 128 {
            1
        } else {
            let v = (o.m as u128) >> s;
            if (o.m as u128) & ((1u128 << s) - 1) != 0 {
                v + 1
            } else {
                v
            }
        };
        Mag::from_u128(av.saturating_sub(bv), base, false)
    }

    /// `self · o`, rounded up.
    pub fn mul_up(&self, o: &Mag) -> Mag {
        if self.m == 0 || o.m == 0 {
            return Mag::ZERO;
        }
        Mag::from_u128(self.m as u128 * o.m as u128, self.e + o.e, true)
    }

    /// `self · o`, rounded down.
    pub fn mul_down(&self, o: &Mag) -> Mag {
        if self.m == 0 || o.m == 0 {
            return Mag::ZERO;
        }
        Mag::from_u128(self.m as u128 * o.m as u128, self.e + o.e, false)
    }

    /// `self / o`, rounded up; `None` if `o` is 0.
    pub fn div_up(&self, o: &Mag) -> Option<Mag> {
        if o.m == 0 {
            return None;
        }
        if self.m == 0 {
            return Some(Mag::ZERO);
        }
        let n = (self.m as u128) << 64;
        let d = o.m as u128;
        let mut q = n / d;
        if n % d != 0 {
            q += 1;
        }
        Some(Mag::from_u128(q, self.e - 64 - o.e, true))
    }

    /// `self · 2^k`, exact.
    pub fn mul_2exp(&self, k: i64) -> Mag {
        if self.m == 0 {
            *self
        } else {
            Mag {
                m: self.m,
                e: self.e + k,
            }
        }
    }

    /// `√self`, rounded down. Uses the correctly rounded IEEE `f64` square root on a 53-bit lower bound.
    pub fn sqrt_down(&self) -> Mag {
        if self.m == 0 {
            return Mag::ZERO;
        }
        let mut t = self.m >> 11; // 53 bits, rounded down
        let mut e = self.e + 11;
        if e & 1 != 0 {
            t <<= 1;
            e -= 1;
        }
        // t < 2^54, exact in f64.
        let s = crate::next_down((t as f64).sqrt());
        let b = s.to_bits();
        let exp = ((b >> 52) & 0x7ff) as i64;
        let m = (b & ((1u64 << 52) - 1)) | (1 << 52);
        Mag::from_u128(m as u128, exp - 1075 + e / 2, false)
    }

    /// `√self`, rounded up.
    pub fn sqrt_up(&self) -> Mag {
        if self.m == 0 {
            return Mag::ZERO;
        }
        let mut t = self.m >> 11;
        if self.m & 0x7ff != 0 {
            t += 1;
        }
        let mut e = self.e + 11;
        if e & 1 != 0 {
            t <<= 1;
            e -= 1;
        }
        let s = crate::next_up((t as f64).sqrt());
        let b = s.to_bits();
        let exp = ((b >> 52) & 0x7ff) as i64;
        let m = (b & ((1u64 << 52) - 1)) | (1 << 52);
        Mag::from_u128(m as u128, exp - 1075 + e / 2, true)
    }

    /// `self^n`, rounded up.
    pub fn pow_up(&self, n: u32) -> Mag {
        let mut r = Mag::pow2(0);
        for _ in 0..n {
            r = r.mul_up(self);
        }
        r
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(x: &Mag) -> f64 {
        x.m as f64 * 2f64.powi(x.e as i32)
    }

    #[test]
    fn directed_rounding_brackets_the_truth() {
        let a = Mag::from_f64_up(0.3);
        let b = Mag::from_f64_up(1e-9);
        assert!(v(&a.add_up(&b)) >= 0.3 + 1e-9);
        assert!(v(&a.sub_down(&b)) <= 0.3 - 1e-9 + 1e-17);
        assert!(v(&a.mul_up(&b)) >= 0.3 * 1e-9 * (1.0 - 1e-15));
        assert!(v(&a.div_up(&b).unwrap()) >= 0.3e9 * (1.0 - 1e-15));
        let s = Mag::from_f64_up(2.0);
        assert!(v(&s.sqrt_down()) <= core::f64::consts::SQRT_2);
        assert!(v(&s.sqrt_up()) >= core::f64::consts::SQRT_2);
        assert_eq!(Mag::pow2(-3).to_f64_up(), 0.125);
    }
}
