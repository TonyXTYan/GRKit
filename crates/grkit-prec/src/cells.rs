//! Positions over huge ranges: an integer cell plus a small local offset, against plain floats and fixed point.
//!
//! A float's absolute resolution shrinks as the coordinate grows (`ulp(x) ≈ 2^−52 |x|`), so a body far from the
//! origin moves in coarse steps and small displacements are lost. Two integer-backed fixes:
//!
//! - [`CellPos`]: `cell · 2^CELL_LOG2 + off`, with `cell: i128` and `off: f64`, rebased whenever `|off|` passes
//!   half a cell. Resolution is set by the cell size, not by the distance from the origin; the integer part has
//!   127 bits of range. This is the "floating origin" of game engines, made exact at the cell boundary.
//! - [`Fixed`]: a 256-bit two's-complement fixed-point number (`bnum::BInt<4>`) with [`FRAC`] fractional bits.
//!   Additions are exact, so a sum of `N` grid-aligned steps has zero error; it only rounds when a step is not on
//!   the grid. 256 bits covers Planck length to 10¹⁰⁰ light-years with room to spare (about 205 bits needed,
//!   from the research notes).

use bnum::BInt;

pub const CELL_LOG2: i32 = 20;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CellPos {
    pub cell: i128,
    pub off: f64,
}

impl CellPos {
    pub fn new(x: f64) -> CellPos {
        let mut p = CellPos { cell: 0, off: x };
        p.rebase();
        p
    }

    fn rebase(&mut self) {
        let size = libm::scalbn(1.0, CELL_LOG2);
        if self.off.abs() > 0.5 * size {
            let k = libm::round(self.off / size);
            // off − k·size is exact: both are multiples of ulp(off) and the result is smaller than off.
            self.off -= k * size;
            self.cell += k as i128;
        }
    }

    pub fn add(&mut self, dx: f64) {
        self.off += dx;
        self.rebase();
    }

    /// The exact value as a fixed-point number.
    pub fn to_fixed(&self) -> Fixed {
        Fixed::from_i128_pow2(self.cell, CELL_LOG2).add(&Fixed::from_f64(self.off))
    }
}

/// Fractional bits of [`Fixed`].
pub const FRAC: u32 = 128;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fixed(pub BInt<4>);

impl Fixed {
    /// `m · 2^k`: exact when it is a multiple of `2^−128`, with smaller bits truncated toward −∞ (so a tiny
    /// positive value gives 0 and a tiny negative one `−2^−128`).
    ///
    /// # Panics
    ///
    /// If the magnitude is `2^127` or more (`−2^127` itself fits), in every build profile.
    pub fn from_i128_pow2(m: i128, k: i32) -> Fixed {
        let mut d = [0u64; 4];
        let u = m as u128;
        d[0] = u as u64;
        d[1] = (u >> 64) as u64;
        if m < 0 {
            d[2] = u64::MAX;
            d[3] = u64::MAX;
        }
        let v = BInt::<4>::from_bits(bnum::BUint::from_digits(d));
        // bnum shifts by the count modulo 256 in release builds, and never reports bits lost off the top
        let s = FRAC as i64 + k as i64;
        Fixed(if s < 0 {
            v >> (-s).min(255) as u32
        } else if m == 0 {
            v
        } else {
            // bits of m without its sign: 2^n needs n + 1 and −2^n needs n
            let bits = 128 - if m < 0 { !m } else { m }.leading_zeros() as i64;
            assert!(
                bits + s <= 255,
                "{m} · 2^{k} is out of Fixed's range, ±2^127"
            );
            v << s as u32
        })
    }

    /// An `f64`, exactly when it is a multiple of `2^−128` (any `f64` of magnitude at least `2^−75`); smaller
    /// bits are truncated toward −∞.
    ///
    /// # Panics
    ///
    /// If `x` is not finite, or its magnitude is `2^127` (1.7e38) or more (`−2^127` itself fits).
    pub fn from_f64(x: f64) -> Fixed {
        assert!(x.is_finite(), "{x} has no fixed-point value");
        if x == 0.0 {
            return Fixed(BInt::ZERO);
        }
        let b = x.to_bits();
        let exp = ((b >> 52) & 0x7ff) as i32;
        let frac = (b & ((1u64 << 52) - 1)) as i128;
        let (m, e) = if exp == 0 {
            (frac, -1074)
        } else {
            (frac | (1 << 52), exp - 1075)
        };
        Fixed::from_i128_pow2(if x < 0.0 { -m } else { m }, e)
    }

    pub fn add(&self, o: &Fixed) -> Fixed {
        Fixed(self.0 + o.0)
    }

    pub fn sub(&self, o: &Fixed) -> Fixed {
        Fixed(self.0 - o.0)
    }

    /// `self · n` exactly.
    pub fn mul_i64(&self, n: i64) -> Fixed {
        let k = Fixed::from_i128_pow2(n as i128, -(FRAC as i32));
        Fixed(self.0 * k.0)
    }

    /// The value as `f64` (rounded); for reports.
    pub fn to_f64(&self) -> f64 {
        let neg = self.0.is_negative();
        let a = self.0.unsigned_abs();
        let bits = a.bits();
        let (top, e) = if bits > 120 {
            let s = bits - 120;
            let mut t = a >> s;
            if a.trailing_zeros() < s {
                t |= bnum::BUint::ONE;
            }
            (t, s as i32 - FRAC as i32)
        } else {
            (a, -(FRAC as i32))
        };
        let d = top.digits();
        let t = (d[0] as u128 | ((d[1] as u128) << 64)) as i128;
        crate::dyadic_to_f64(if neg { -t } else { t }, e)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cells_keep_small_steps_far_from_the_origin() {
        // Start at 1e20 and add 1e-3 a million times. f64 loses every step (ulp(1e20) = 16384).
        let step = 1e-3;
        let n = 1_000_000;
        let mut f = 1e20f64;
        let mut c = CellPos::new(1e20);
        for _ in 0..n {
            f += step;
            c.add(step);
        }
        let exact = Fixed::from_f64(1e20).add(&Fixed::from_f64(step).mul_i64(n));
        let err_f = f - 1e20; // lost entirely
        assert_eq!(err_f, 0.0);
        let err_c = c.to_fixed().sub(&exact).to_f64().abs();
        assert!(err_c < 1e-6, "cell error {err_c:e}");
    }

    /// Far below the grid the shift passes 256 bits: the value must vanish, not wrap round to 1.2e-23.
    #[test]
    fn values_below_the_grid_are_truncated() {
        for x in [1e-40, 1e-77, 1e-100, 1e-115, 1e-300, f64::from_bits(1)] {
            assert_eq!(Fixed::from_f64(x), Fixed(BInt::ZERO), "{x:e}");
            assert_eq!(Fixed::from_f64(-x), Fixed(-BInt::ONE), "-{x:e}");
        }
        assert_eq!(Fixed::from_i128_pow2(3, i32::MIN), Fixed(BInt::ZERO));
        assert_eq!(Fixed::from_i128_pow2(0, i32::MAX), Fixed(BInt::ZERO));
    }

    /// Up to the ends of the range every value is kept, and past them the conversion refuses.
    #[test]
    fn values_beyond_the_range_are_refused() {
        let top = 2f64.powi(127);
        assert_eq!(Fixed::from_f64(-top).to_f64(), -top);
        assert_eq!(
            Fixed::from_f64(crate::next_down(top)).to_f64(),
            crate::next_down(top)
        );
        for x in [
            top,
            -crate::next_up(top),
            1e39,
            1e40,
            -1e60,
            1e80,
            1e308,
            f64::INFINITY,
            f64::NAN,
        ] {
            assert!(
                std::panic::catch_unwind(|| Fixed::from_f64(x)).is_err(),
                "{x:e}"
            );
        }
        assert!(std::panic::catch_unwind(|| Fixed::from_i128_pow2(1, i32::MAX)).is_err());
    }

    #[test]
    fn fixed_point_round_trips() {
        let x = Fixed::from_f64(-1234.5678);
        assert_eq!(x.to_f64(), -1234.5678);
        let y = Fixed::from_i128_pow2(-3, 200 - 128);
        assert_eq!(y.to_f64(), -3.0 * 2f64.powi(72));
    }
}
