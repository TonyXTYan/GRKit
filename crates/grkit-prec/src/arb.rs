//! `ArbBall<P>`: a ball from Arb (part of FLINT 3), the reference implementation of ball arithmetic
//! (Johansson 2017), through a minimal hand-written FFI. Feature `arb`, off by default; needs `libflint` 3
//! installed (Debian/Ubuntu: `libflint-dev`).
//!
//! Licence: FLINT is LGPL-3.0-or-later, with the same conditions on distributed binaries as MPFR, and it is a C
//! library (no `wasm32-unknown-unknown`). Used here as an independent cross-check of [`crate::Ball`].

use crate::{Fnv, Scalar};
use core::ffi::{c_char, c_int, c_long, c_ulong};

/// `arb_struct` is 48 bytes on 64-bit FLINT 3 (an `arf_struct` of 32 and a `mag_struct` of 16), and FLINT
/// structures may be moved with a bitwise copy.
#[repr(C)]
struct ArbStruct {
    _d: [u64; 6],
}

#[link(name = "flint")]
extern "C" {
    fn arb_init(x: *mut ArbStruct);
    fn arb_clear(x: *mut ArbStruct);
    fn arb_set(y: *mut ArbStruct, x: *const ArbStruct);
    fn arb_set_d(y: *mut ArbStruct, x: f64);
    fn arb_set_si(y: *mut ArbStruct, x: c_long);
    fn arb_add_ui(z: *mut ArbStruct, x: *const ArbStruct, y: c_ulong, prec: c_long);
    fn arb_add(z: *mut ArbStruct, x: *const ArbStruct, y: *const ArbStruct, prec: c_long);
    fn arb_sub(z: *mut ArbStruct, x: *const ArbStruct, y: *const ArbStruct, prec: c_long);
    fn arb_mul(z: *mut ArbStruct, x: *const ArbStruct, y: *const ArbStruct, prec: c_long);
    fn arb_div(z: *mut ArbStruct, x: *const ArbStruct, y: *const ArbStruct, prec: c_long);
    fn arb_sqrt(z: *mut ArbStruct, x: *const ArbStruct, prec: c_long);
    fn arb_log(z: *mut ArbStruct, x: *const ArbStruct, prec: c_long);
    fn arb_neg(z: *mut ArbStruct, x: *const ArbStruct);
    fn arb_mul_2exp_si(z: *mut ArbStruct, x: *const ArbStruct, e: c_long);
    fn arb_sub_si(z: *mut ArbStruct, x: *const ArbStruct, y: c_long, prec: c_long);
    fn arb_is_positive(x: *const ArbStruct) -> c_int;
    fn arb_is_nonpositive(x: *const ArbStruct) -> c_int;
    fn arf_get_d(x: *const ArbStruct, rnd: c_int) -> f64;
    fn mag_get_d(x: *const u64) -> f64;
    fn arb_get_str(x: *const ArbStruct, n: c_long, flags: c_ulong) -> *mut c_char;
    fn flint_free(p: *mut core::ffi::c_void);
}

const ARF_RND_NEAR: c_int = 4;

pub struct ArbBall<const P: i64> {
    x: ArbStruct,
}

impl<const P: i64> ArbBall<P> {
    fn new() -> Self {
        let mut x = ArbStruct { _d: [0; 6] };
        // SAFETY: arb_init writes a valid zero ball into the struct.
        unsafe { arb_init(&mut x) };
        ArbBall { x }
    }
    fn un(&self, f: unsafe extern "C" fn(*mut ArbStruct, *const ArbStruct, c_long)) -> Self {
        let mut z = Self::new();
        // SAFETY: both pointers are initialised balls; z is distinct from self.
        unsafe { f(&mut z.x, &self.x, P) };
        z
    }
    fn bin(
        &self,
        o: &Self,
        f: unsafe extern "C" fn(*mut ArbStruct, *const ArbStruct, *const ArbStruct, c_long),
    ) -> Self {
        let mut z = Self::new();
        // SAFETY: all pointers are initialised balls; z is distinct from the inputs.
        unsafe { f(&mut z.x, &self.x, &o.x, P) };
        z
    }
}

impl<const P: i64> Drop for ArbBall<P> {
    fn drop(&mut self) {
        // SAFETY: the ball was initialised by arb_init and is cleared once.
        unsafe { arb_clear(&mut self.x) }
    }
}

impl<const P: i64> Clone for ArbBall<P> {
    fn clone(&self) -> Self {
        let mut z = Self::new();
        // SAFETY: both are initialised.
        unsafe { arb_set(&mut z.x, &self.x) };
        z
    }
}

impl<const P: i64> core::fmt::Debug for ArbBall<P> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "ArbBall({} ± {:e})", self.to_f64(), self.radius_f64())
    }
}

impl<const P: i64> Scalar for ArbBall<P> {
    fn name() -> String {
        format!("arb{P}")
    }
    const CERTIFIED: bool = true;
    fn from_f64(x: f64) -> Self {
        let mut z = Self::new();
        // SAFETY: z is initialised.
        unsafe { arb_set_d(&mut z.x, x) };
        z
    }
    fn from_dyadic(m: i128, e: i32) -> Self {
        // m = hi · 2^64 + lo with hi signed, lo unsigned; exact at 256 bits.
        let hi = (m >> 64) as i64;
        let lo = m as u64;
        let mut z = Self::new();
        let mut t = Self::new();
        // SAFETY: all balls initialised; in-place calls (z = f(z)) are allowed by Arb.
        unsafe {
            arb_set_si(&mut t.x, hi);
            arb_mul_2exp_si(&mut z.x, &t.x, 64);
            arb_add_ui(&mut t.x, &z.x, lo, 256);
            arb_mul_2exp_si(&mut z.x, &t.x, e as c_long);
        }
        z
    }
    fn add(&self, o: &Self) -> Self {
        self.bin(o, arb_add)
    }
    fn sub(&self, o: &Self) -> Self {
        self.bin(o, arb_sub)
    }
    fn mul(&self, o: &Self) -> Self {
        self.bin(o, arb_mul)
    }
    fn div(&self, o: &Self) -> Self {
        self.bin(o, arb_div)
    }
    fn neg(&self) -> Self {
        let mut z = Self::new();
        // SAFETY: initialised.
        unsafe { arb_neg(&mut z.x, &self.x) };
        z
    }
    fn sqrt(&self) -> Self {
        self.un(arb_sqrt)
    }
    fn ln(&self) -> Self {
        self.un(arb_log)
    }
    fn to_f64(&self) -> f64 {
        // SAFETY: the midpoint arf_struct is the first field of arb_struct.
        unsafe { arf_get_d(&self.x, ARF_RND_NEAR) }
    }
    fn le_int(&self, n: i64) -> Option<bool> {
        let mut d = Self::new();
        // SAFETY: initialised.
        unsafe {
            arb_sub_si(&mut d.x, &self.x, n, P);
            if arb_is_nonpositive(&d.x) != 0 {
                Some(true)
            } else if arb_is_positive(&d.x) != 0 {
                Some(false)
            } else {
                None
            }
        }
    }
    fn radius_f64(&self) -> f64 {
        // SAFETY: the radius mag_struct starts 4 words in.
        unsafe { mag_get_d(self.x._d.as_ptr().add(4)) }
    }
    fn fingerprint(&self, h: &mut Fnv) {
        // SAFETY: arb_get_str returns a NUL-terminated string allocated by FLINT, freed with flint_free.
        unsafe {
            let s = arb_get_str(&self.x, P * 3 / 10 + 5, 0);
            h.bytes(core::ffi::CStr::from_ptr(s).to_bytes());
            flint_free(s as *mut core::ffi::c_void);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arb_agrees_with_the_pure_rust_ball() {
        let a = ArbBall::<256>::from_i64_for_test(7).ln();
        let b = crate::Ball::<8>::from_i64(7).ln_b();
        assert_eq!(a.to_f64(), b.mid_f64());
        assert!(a.radius_f64() < 1e-70);
    }

    impl<const P: i64> ArbBall<P> {
        fn from_i64_for_test(n: i64) -> Self {
            Self::from_dyadic(n as i128, 0)
        }
    }
}
