//! Number types for GRKit behind one interface, so the same physics code runs on a fast path (games,
//! rendering) and on a certified path (science, and every decision that must be the same on every machine).
//!
//! | type | path | what it is | exact? |
//! |---|---|---|---|
//! | `f32` | fast | IEEE single | no |
//! | `f64` | fast | IEEE double | no |
//! | [`Dd`] | fast | double-double, ~106 bits, pure `+ − ×` (no FMA) | no |
//! | [`Iv`] | certified | `f64` interval, widened one ulp per operation | encloses the truth |
//! | [`BigF`] | fast | the ball's P-bit midpoint arithmetic with no radius: a deterministic big float | no |
//! | [`Ball`] | certified | ball on `bnum`: P-bit midpoint (P = 32·W) and an upper-bound radius | encloses the truth |
//! | `MpIv` (feature `mpfr`) | certified | MPFR interval with directed rounding (LGPL) | encloses the truth |
//! | `ArbBall` (feature `arb`) | certified | Arb ball from FLINT 3 (LGPL) | encloses the truth |
//!
//! Positions over huge ranges are not a scalar question: see [`cells`] (integer cell plus local offset).
//!
//! Long-time orbits are not a precision question either: step-by-step integration loses any certificate within a
//! few orbits, whatever the width. [`kerr_cf`] evaluates bound Kerr geodesics in closed form (elliptic integrals
//! and Jacobi `sn`, from [`ell`] over the [`real::Real`] functions), so the ball radius grows only linearly in
//! time: certified after 10^30 orbits.
//!
//! Curved spacetime in these types: [`metric`] plugs [`Ball`] and [`BigF`] into `grkit-metric`, so its metrics,
//! connection, curvature and geodesic equations run at 128 to 1024 bits.
//!
//! Decisions. [`Scalar::le_int`] asks "is this value ≤ n?" for an integer n (a clock tick). A fast type always
//! answers, from its rounded value, and can be wrong near the boundary. A certified type answers only when the
//! enclosure proves it, and otherwise returns `None` so the caller can raise the precision
//! ([`decide::escalate`]). A proven answer is the truth, so two machines that both prove an answer agree, whatever
//! library or rounding produced the enclosure.

pub mod ball;
pub mod cells;
pub mod dd;
pub mod decide;
pub mod ell;
pub mod fast;
pub mod iv;
pub mod kerr_cf;
pub mod mag;
pub mod metric;
pub mod problems;
pub mod real;

#[cfg(feature = "arb")]
pub mod arb;
#[cfg(feature = "mpfr")]
pub mod mpfr;

pub use ball::{Ball, BigF};
pub use dd::Dd;
pub use iv::Iv;

/// A scalar the physics can be written in once. Methods take references so heap types (MPFR, Arb) fit too.
pub trait Scalar: Clone + core::fmt::Debug {
    /// Short name for reports.
    fn name() -> String;
    /// Whether [`Scalar::le_int`] answers only when proven.
    const CERTIFIED: bool;
    /// `x`, exactly where the type can hold it (every type here holds every finite `f64` exactly except `f32`).
    fn from_f64(x: f64) -> Self;
    /// `m · 2^e`, exactly where the type can hold it; otherwise rounded (fast types) or enclosed (certified).
    fn from_dyadic(m: i128, e: i32) -> Self;
    fn add(&self, o: &Self) -> Self;
    fn sub(&self, o: &Self) -> Self;
    fn mul(&self, o: &Self) -> Self;
    fn div(&self, o: &Self) -> Self;
    fn neg(&self) -> Self;
    fn sqrt(&self) -> Self;
    /// Natural logarithm.
    fn ln(&self) -> Self;
    /// The value (the midpoint, for certified types), rounded to `f64`.
    fn to_f64(&self) -> f64;
    /// Is the value ≤ `n`? Fast types always answer. Certified types answer only when the enclosure proves it.
    fn le_int(&self, n: i64) -> Option<bool>;
    /// An upper bound on the radius (half-width) of the enclosure, as `f64`; 0 for fast types.
    fn radius_f64(&self) -> f64 {
        0.0
    }
    /// Feed the exact stored representation to a hash, for checking that two runs are byte-identical.
    fn fingerprint(&self, h: &mut Fnv);
    /// The value (the midpoint, for certified types) as a 512-bit ball, for measuring errors below `f64`
    /// resolution. Exact for every pure-Rust type; the default goes through `f64`.
    fn to_ref(&self) -> Ball<16> {
        Ball::<16>::from_f64(self.to_f64())
    }
}

/// FNV-1a, 64-bit: a tiny, dependency-free, platform-independent hash for determinism checks.
#[derive(Clone, Copy, Debug)]
pub struct Fnv(pub u64);

impl Default for Fnv {
    fn default() -> Self {
        Fnv(0xcbf2_9ce4_8422_2325)
    }
}

impl Fnv {
    pub fn bytes(&mut self, b: &[u8]) {
        for &x in b {
            self.0 ^= x as u64;
            self.0 = self.0.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    pub fn u64(&mut self, x: u64) {
        self.bytes(&x.to_le_bytes());
    }
    pub fn i64(&mut self, x: i64) {
        self.bytes(&x.to_le_bytes());
    }
    pub fn f64(&mut self, x: f64) {
        // Canonical NaN so that NaN payloads (which may differ by platform) do not differ in the hash.
        self.u64(if x.is_nan() {
            0x7ff8_0000_0000_0000
        } else {
            x.to_bits()
        });
    }
}

/// The next `f64` above `x` (toward +∞). `f64::next_up` needs Rust 1.86; GRKit pins 1.85.
pub fn next_up(x: f64) -> f64 {
    if x.is_nan() || x == f64::INFINITY {
        return x;
    }
    if x == 0.0 {
        return f64::from_bits(1);
    }
    let b = x.to_bits();
    f64::from_bits(if x > 0.0 { b + 1 } else { b - 1 })
}

/// The next `f64` below `x` (toward −∞).
pub fn next_down(x: f64) -> f64 {
    -next_up(-x)
}

/// `m · 2^e` rounded to the nearest `f64` (ties to even), correctly rounded for any `i128`, subnormal results
/// included.
pub fn dyadic_to_f64(m: i128, e: i32) -> f64 {
    if m == 0 {
        return 0.0;
    }
    let neg = m < 0;
    let mut a = m.unsigned_abs();
    let mut e = e as i64;
    if below_normal(a, e) {
        let r = f64::from_bits(subnormal_steps(a, e, false));
        return if neg { -r } else { r };
    }
    // Keep 64 significant bits with a sticky bit, then let the u64 -> f64 conversion round once.
    let bits = 128 - a.leading_zeros() as i64;
    if bits > 64 {
        let s = bits - 64;
        let sticky = (a & ((1u128 << s) - 1)) != 0;
        a >>= s;
        if sticky {
            a |= 1;
        }
        e += s;
    }
    // a < 2^64: the conversion rounds to 53 bits correctly; the sticky bit sits below bit 11 so it only breaks ties.
    let v = a as u64 as f64;
    let r = libm::scalbn(v, e.clamp(-2200, 2200) as i32);
    if neg {
        -r
    } else {
        r
    }
}

/// Is `a · 2^e` (`a > 0`) below `2^−1022`, the smallest normal `f64`? There `f64`s sit on the fixed grid of step
/// `2^−1074`, so a value rounded to 53 bits first and scaled afterwards would be rounded twice.
pub(crate) fn below_normal(a: u128, e: i64) -> bool {
    127 - (a.leading_zeros() as i64) + e < -1022
}

/// `a · 2^e` below `2^−1022`, in steps of `2^−1074`, rounded once: up, or to nearest with ties to even. The count
/// is the bit pattern of the `f64` (`2^52` steps are `2^−1022`, whose pattern is also `2^52`).
pub(crate) fn subnormal_steps(a: u128, e: i64, up: bool) -> u64 {
    let s = -1074 - e;
    if s <= 0 {
        return (a << -s) as u64;
    }
    let (q, rest, half) = if s < 128 {
        (a >> s, a & ((1 << s) - 1), 1u128 << (s - 1))
    } else {
        // a < 2^s, so only a's own size against half a step matters
        (0, a, if s == 128 { 1 << 127 } else { u128::MAX })
    };
    let carry = if up {
        rest != 0
    } else {
        rest > half || (rest == half && q & 1 == 1)
    };
    q as u64 + carry as u64
}

#[cfg(test)]
mod rounding_tests {
    use super::*;
    use crate::mag::Mag;

    /// `m · 2^e` with `e ≥ −1300` as an integer count of `2^−1300`, to compare values exactly.
    fn exact(m: u128, e: i64) -> bnum::BUint<8> {
        let d = [m as u64, (m >> 64) as u64, 0, 0, 0, 0, 0, 0];
        bnum::BUint::from_digits(d) << (e + 1300) as u32
    }

    fn cases() -> impl Iterator<Item = (u128, i64)> {
        // SplitMix64; mantissas of 1 to 126 bits, half of them next to a tie on the 2^−1074 grid
        let mut z = 2026u64;
        let mut next = move || {
            z = z.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut x = z;
            x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            x ^ (x >> 31)
        };
        (0..40_000).map(move |i| {
            if i % 2 == 0 {
                let bits = 1 + next() % 126;
                let wide = ((next() as u128) << 64) | next() as u128;
                let m = (wide >> (128 - bits)) | 1;
                (m, -1200 + (next() % 130) as i64)
            } else {
                let k = 1 + next() % 40;
                let tie = (((next() % (1 << 50)) as u128) << k) | (1 << (k - 1));
                let m = (tie << 30) + (next() % 3) as u128 - 1;
                (m.max(1), -1074 - k as i64 - 30)
            }
        })
    }

    /// Below `2^−1022` the result must be the grid point nearest the exact value, ties to even. Rounding to 53 bits
    /// first, then again onto the grid, was up to 0.75 of a step off.
    #[test]
    fn subnormal_results_are_rounded_once() {
        let mut seen = 0;
        for (m, e) in cases().filter(|&(m, e)| below_normal(m, e)) {
            seen += 1;
            let r = dyadic_to_f64(m as i128, e as i32);
            assert_eq!(dyadic_to_f64(-(m as i128), e as i32), -r);
            let (x, step) = (exact(m, e), exact(1, -1074));
            let got = exact(r.to_bits() as u128, -1074);
            let off = if got > x { got - x } else { x - got };
            let twice = off << 1u32;
            assert!(
                twice < step || (twice == step && r.to_bits() % 2 == 0),
                "{m} · 2^{e} -> {r:e}"
            );
        }
        assert!(seen > 20_000);
        assert_eq!(dyadic_to_f64(1, -1075), 0.0); // half a step: a tie, to even
        assert_eq!(dyadic_to_f64(3, -1076), f64::from_bits(1));
        assert_eq!(dyadic_to_f64(i128::MIN, -1202), 0.0); // half a step again, shifted by 128 bits
        assert_eq!(dyadic_to_f64(i128::MAX, -1201), f64::from_bits(1));
        assert_eq!(dyadic_to_f64((1 << 53) - 1, -1075), f64::MIN_POSITIVE);
    }

    /// An upper bound must not come back below the value it bounds, at any size.
    #[test]
    fn subnormal_bounds_are_rounded_up() {
        for (m, e) in cases().filter(|&(m, e)| below_normal(m, e)) {
            let b = Mag::from_u128(m, e, true);
            let r = b.to_f64_up();
            let (x, got) = (exact(b.m as u128, b.e), exact(r.to_bits() as u128, -1074));
            assert!(got >= x && got - x < exact(1, -1074), "{b:?} -> {r:e}");
        }
        assert_eq!(Mag::pow2(-5000).to_f64_up(), f64::from_bits(1));
        assert_eq!(Mag::pow2(-1074).to_f64_up(), f64::from_bits(1));
        assert_eq!(Mag::pow2(-1022).to_f64_up(), f64::MIN_POSITIVE);
    }
}
