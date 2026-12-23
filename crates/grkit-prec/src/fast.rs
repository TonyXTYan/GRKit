//! The fast path: plain IEEE `f32` and `f64`, with `libm` for logarithms so results do not depend on the
//! platform's maths library. `+ − × ÷ √` are correctly rounded by IEEE 754 on every platform; `libm::log` is a
//! pure-Rust port with the same code everywhere. Fast types always answer a decision, and may answer wrongly
//! near the boundary.

use crate::{Fnv, Scalar};

impl Scalar for f64 {
    fn name() -> String {
        "f64".into()
    }
    const CERTIFIED: bool = false;
    fn from_f64(x: f64) -> Self {
        x
    }
    fn from_dyadic(m: i128, e: i32) -> Self {
        crate::dyadic_to_f64(m, e)
    }
    fn add(&self, o: &Self) -> Self {
        self + o
    }
    fn sub(&self, o: &Self) -> Self {
        self - o
    }
    fn mul(&self, o: &Self) -> Self {
        self * o
    }
    fn div(&self, o: &Self) -> Self {
        self / o
    }
    fn neg(&self) -> Self {
        -self
    }
    fn sqrt(&self) -> Self {
        f64::sqrt(*self)
    }
    fn ln(&self) -> Self {
        libm::log(*self)
    }
    fn to_f64(&self) -> f64 {
        *self
    }
    fn le_int(&self, n: i64) -> Option<bool> {
        Some(*self <= n as f64)
    }
    fn fingerprint(&self, h: &mut Fnv) {
        h.f64(*self)
    }
}

impl Scalar for f32 {
    fn name() -> String {
        "f32".into()
    }
    const CERTIFIED: bool = false;
    fn from_f64(x: f64) -> Self {
        x as f32
    }
    fn from_dyadic(m: i128, e: i32) -> Self {
        // Double rounding (to f64 then f32) can differ from direct rounding in rare ties; fine for the fast path.
        crate::dyadic_to_f64(m, e) as f32
    }
    fn add(&self, o: &Self) -> Self {
        self + o
    }
    fn sub(&self, o: &Self) -> Self {
        self - o
    }
    fn mul(&self, o: &Self) -> Self {
        self * o
    }
    fn div(&self, o: &Self) -> Self {
        self / o
    }
    fn neg(&self) -> Self {
        -self
    }
    fn sqrt(&self) -> Self {
        f32::sqrt(*self)
    }
    fn ln(&self) -> Self {
        libm::logf(*self)
    }
    fn to_f64(&self) -> f64 {
        *self as f64
    }
    fn le_int(&self, n: i64) -> Option<bool> {
        Some((*self as f64) <= n as f64)
    }
    fn fingerprint(&self, h: &mut Fnv) {
        h.f64(*self as f64)
    }
}
