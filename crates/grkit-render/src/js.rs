//! JavaScript's (V8's) arithmetic where it differs from Rust's, so the ports reproduce the Node renders closely.
//!
//! * `Math.hypot`: V8 scales by the largest argument and sums the squares with Kahan compensation
//!   (`src/builtins/math.tq`), which is not glibc's or `libm`'s `hypot`; [`hypot2`] and [`hypot3`] are its algorithm.
//! * The elementary functions (`sin`, `cos`, `asin`, `acos`, `atan2`, `exp`, `log`, `pow`, `tan`) are fdlibm in V8;
//!   the `libm` crate is a port of the same code (musl / FreeBSD msun), so the ports call `libm` throughout.
//! * The demo's sky generator is a linear congruential generator computed in doubles, where `seed * 1103515245`
//!   exceeds 2^53 and is rounded before `>>> 0`; [`Lcg`] repeats that rounding.

/// V8's `Math.hypot(a, b)`.
#[inline]
pub fn hypot2(a: f64, b: f64) -> f64 {
    hypot_n(&[a, b])
}

/// V8's `Math.hypot(a, b, c)`.
#[inline]
pub fn hypot3(a: f64, b: f64, c: f64) -> f64 {
    hypot_n(&[a, b, c])
}

#[inline]
fn hypot_n<const N: usize>(v: &[f64; N]) -> f64 {
    let mut max = 0.0f64;
    let mut nan = false;
    let mut abs = [0.0f64; N];
    for i in 0..N {
        if v[i].is_nan() {
            nan = true;
        } else {
            abs[i] = v[i].abs();
            if abs[i] > max {
                max = abs[i];
            }
        }
    }
    if max == f64::INFINITY {
        return f64::INFINITY;
    }
    if nan {
        return f64::NAN;
    }
    if max == 0.0 {
        return 0.0;
    }
    let mut sum = 0.0f64;
    let mut comp = 0.0f64;
    for a in abs {
        let n = a / max;
        let summand = n * n - comp;
        let pre = sum + summand;
        comp = (pre - sum) - summand;
        sum = pre;
    }
    sum.sqrt() * max
}

/// `nrm` of the demo's tools: `a / Math.hypot(...a)`.
#[inline]
pub fn nrm(a: [f64; 3]) -> [f64; 3] {
    let l = hypot3(a[0], a[1], a[2]);
    [a[0] / l, a[1] / l, a[2] / l]
}

/// `a·b` evaluated left to right.
#[inline]
pub fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `a × b`.
#[inline]
pub fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `a - b`.
#[inline]
pub fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `x ** 2` (fdlibm's `pow(x, 2)` is `x * x`).
#[inline]
pub fn sq(x: f64) -> f64 {
    x * x
}

/// The demo's `rnd()`: `seed = (seed * 1103515245 + 12345) >>> 0; seed / 2^32`, in doubles.
pub struct Lcg(pub u32);

impl Lcg {
    /// The next number in [0, 1).
    pub fn rand(&mut self) -> f64 {
        let x = self.0 as f64 * 1103515245.0 + 12345.0;
        // x is an integer-valued double below 2^63; ToUint32 takes it mod 2^32.
        self.0 = (x as u64) as u32;
        self.0 as f64 / 4294967296.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hypot_matches_v8_on_known_values() {
        // Values printed by Node v22 (Math.hypot), compared bit for bit.
        assert_eq!(hypot2(3.0, 4.0), 5.0);
        assert_eq!(
            hypot3(0.0, -15.0, -40.0).to_bits(),
            42.720018726587654_f64.to_bits()
        );
        assert_eq!(hypot2(0.1, 0.2).to_bits(), 0.223606797749979_f64.to_bits());
        assert!(hypot2(f64::NAN, f64::INFINITY).is_infinite());
        assert!(hypot2(f64::NAN, 1.0).is_nan());
        assert_eq!(hypot2(0.0, -0.0), 0.0);
    }

    #[test]
    fn lcg_matches_node() {
        // let seed = 12345; rnd() three times in Node v22.
        let mut g = Lcg(12345);
        let a = [g.rand(), g.rand(), g.rand()];
        assert_eq!(a, [NODE_RND[0], NODE_RND[1], NODE_RND[2]]);
    }

    const NODE_RND: [f64; 3] = [0.8275770242325962, 0.652407169342041, 0.3162417411804199];
}
