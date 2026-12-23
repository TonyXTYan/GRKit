//! Prototype: certified Schwarzschild light-travel times, and exact arrival decisions on SRKit's integer
//! clocks.
//!
//! SRKit decides arrival exactly because the flat light cone is an integer quadric: the sign of
//! `(c g n)² − (f |Δx|)²` in ticks and grid steps. A Schwarzschild arrival time is transcendental (logarithms,
//! elliptic integrals), so no integer test gives it. This crate does the next best thing:
//!
//! 1. it encloses the coordinate time of flight `c Δt` of the ray between two static points in an interval
//!    `[T_lo, T_hi]` that is certain to contain the true value (interval arithmetic, Taylor series with a
//!    Lagrange remainder, and a bracket for the ray that holds a root by the intermediate value theorem);
//! 2. it compares the interval with whole ticks exactly: `Arrived` when `n c ≥ ⌈T_hi f⌉`, `NotYet` when
//!    `n c < ⌈T_lo f⌉`, and `Undecided` only when a tick boundary falls inside the interval, in which case the
//!    caller asks for a narrower one.
//!
//! Ticks count Schwarzschild (Killing) time `t`, the time of static clocks at infinity, in an SRKit
//! [`Timestamp`]; a static observer's own clock runs `√(1 − 2m/r)` times as fast, which is another
//! transcendental factor and is left out here. Lengths are metres, `m = GM/c²`, and the result is `c Δt`
//! in metres.
//!
//! Proved here: every enclosure contains the exact value of its integral, and every bracket contains a ray
//! with the asked-for sweep. Assumed (checked in GRKit's tests, not proved): that ray is the only one of its
//! order, that is, the sweep is monotone in the impact parameter on each branch.
//!
//! The interval type is a private stand-in. GRKit's number types (balls, multiprecision) are being designed
//! separately; this prototype keeps to plain `f64` with outward rounding so that the two do not clash.

#![forbid(unsafe_code)]

pub mod interval;
mod quad;
mod taylor;

pub use interval::Interval;
use interval::{down, up};
use quad::integrate;
use taylor::Tay;

use bnum::BUint;
use srkit_core::causal::Resolution;
use srkit_core::time::Timestamp;

/// The speed of light, m/s (exact by definition of the metre).
pub const C_METRES_PER_SECOND: u64 = 299_792_458;

/// Relative width aimed at on the first try; [`decide`] narrows it if a tick boundary falls inside.
pub const FIRST_REL: f64 = 1e-10;
/// The narrowest relative width [`decide`] asks for.
pub const FINAL_REL: f64 = 1e-14;

/// Relative width used to narrow a bracket before the width asked for.
const COARSE: f64 = 1e-6;

/// One ray between a static emitter and a static observer, every quantity enclosed.
#[derive(Clone, Copy, Debug)]
pub struct Ray {
    /// Impact parameter `b = L/E`.
    pub b: Interval,
    /// The periapsis, if the ray turns at one between the ends.
    pub periapsis: Option<Interval>,
    /// Azimuth swept, radians.
    pub sweep: Interval,
    /// Coordinate time of flight `c Δt`, metres.
    pub time: Interval,
}

/// Why no ray came back.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Failure {
    /// The inputs are outside what is handled: an end at or inside the photon sphere `3m`, `dphi ∉ [0, π]`,
    /// `m < 0`, or a non-finite value.
    OutOfRange,
    /// The enclosures were too wide to tell which branch the ray is on or to bracket it (a ray that just
    /// grazes the nearer end, or one too close to the photon sphere for the precision asked).
    Undecided,
}

fn p(x: f64) -> Interval {
    Interval::point(x)
}

/// `3m`, enclosed: exactly where `3m` is a float, and otherwise between the two floats around it.
///
/// `2m` is exact and `2m ≥ m`, so with `s` the rounded sum `2m + m` the error `m − (s − 2m)` is computed exactly
/// (Dekker's fast two-sum); its sign says on which side of `s` the true value lies.
fn three_m(m: f64) -> Interval {
    let two_m = 2.0 * m;
    let s = two_m + m;
    let err = m - (s - two_m);
    if err > 0.0 {
        Interval::new(s, up(s))
    } else if err < 0.0 {
        Interval::new(down(s), s)
    } else {
        Interval::point(s)
    }
}

/// `Φ(r_p → r)`: azimuth swept from a periapsis `r_p` (an interval) out to `r`.
///
/// With `r = r_p + σ² (r − r_p)`, `σ ∈ [0, 1]`, and `b² = r_p³/(r_p − 2m)`, the cubic `r³ − b² r + 2m b²`
/// factors as `(r − r_p)(r² + r_p r + B)`, `B = r_p² − b²`, and
/// `dφ = 2b √(r_e − r_p) dσ / (√r √W)`, `W = s²(r + 2r_p) + 2r_p²(r_p − 3m)/(r_p − 2m)`, `s² = σ²(r_e − r_p)`:
/// no end singularity, nothing cancels, and `W > 0` for `r_p > 3m`.
fn sweep_from_periapsis(m: f64, rp: Interval, r: f64, rel: f64) -> Interval {
    leg_from_periapsis(m, rp, r, rel, false)
}

/// `c Δt(r_p → r)`, by the same substitution: `c dt = 2 √(r_e − r_p) r^{5/2} dσ / ((r − 2m) √W)`.
fn time_from_periapsis(m: f64, rp: Interval, r: f64, rel: f64) -> Interval {
    leg_from_periapsis(m, rp, r, rel, true)
}

fn leg_from_periapsis(m: f64, rp: Interval, r: f64, rel: f64, time: bool) -> Interval {
    let d = p(r) - rp;
    if d.hi() <= 0.0 {
        return Interval::ZERO;
    }
    let d = Interval::new(d.lo().max(0.0), d.hi());
    let sqd = d.sqrt();
    let two_m = p(2.0 * m);
    let rp_2m = rp - two_m;
    let k0 = p(2.0) * rp * rp * (rp - three_m(m)) / rp_2m;
    let rp2 = rp + rp;
    let w = move |s: Tay| -> (Tay, Tay) {
        let s2d = (s * s).scale(d);
        let r = s2d.shift(rp);
        let w = (s2d * r.shift(rp2)).shift(k0);
        (r, w)
    };
    if time {
        let num = p(2.0) * sqd;
        let g = move |s: Tay| {
            let (r, w) = w(s);
            (r * r * r.sqrt()).scale(num) / (r.shift(-two_m) * w.sqrt())
        };
        integrate(&g, 0.0, 1.0, rel)
    } else {
        let b = (rp * rp * rp / rp_2m).sqrt();
        let num = p(2.0) * b * sqd;
        let g = move |s: Tay| {
            let (r, w) = w(s);
            Tay::constant(num) / (r.sqrt() * w.sqrt())
        };
        integrate(&g, 0.0, 1.0, rel)
    }
}

/// Azimuth swept along a leg `r₁ → r₂` on which `r` is monotone: `dφ/dr = b/√(r Q)`, `Q = r³ − b² r + 2m b²`.
fn sweep_between(m: f64, b: Interval, r1: f64, r2: f64, rel: f64) -> Interval {
    leg_between(m, b, r1, r2, rel, false)
}

/// `c Δt` along a monotone leg: `c dt/dr = r^{5/2}/((r − 2m) √Q)`.
fn time_between(m: f64, b: Interval, r1: f64, r2: f64, rel: f64) -> Interval {
    leg_between(m, b, r1, r2, rel, true)
}

fn leg_between(m: f64, b: Interval, r1: f64, r2: f64, rel: f64, time: bool) -> Interval {
    let b2 = b * b;
    let two_m = p(2.0 * m);
    let c0 = two_m * b2;
    let q = move |r: Tay| (r * r * r - r.scale(b2)).shift(c0);
    if time {
        let g = move |r: Tay| r * r * r.sqrt() / (r.shift(-two_m) * q(r).sqrt());
        integrate(&g, r1, r2, rel)
    } else {
        let g = move |r: Tay| Tay::constant(b) / (r * q(r)).sqrt();
        integrate(&g, r1, r2, rel)
    }
}

/// Narrow `[lo, hi]` round the point where `f` crosses `target`, keeping `f(lo)` and `f(hi)` certainly on
/// opposite sides. `rising`: `f` increases. Stops when the midpoint's enclosure overlaps the target.
fn bracket(
    f: impl Fn(f64) -> Interval,
    mut lo: f64,
    mut hi: f64,
    target: Interval,
    rising: bool,
) -> (f64, f64) {
    for _ in 0..200 {
        let mid = lo + 0.5 * (hi - lo);
        if mid <= lo || mid >= hi {
            break;
        }
        let v = f(mid);
        let below = v.hi() < target.lo();
        let above = v.lo() > target.hi();
        if !(below || above) {
            break;
        }
        if below == rising {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo, hi)
}

/// The ray of the given order from a static emitter at `r_e` to a static observer at `r_o`, `dphi` apart
/// in azimuth (order 0 sweeps `dphi`, order 1 `2π − dphi`, order 2 `2π + dphi`, and so on, as
/// `grkit_schwarzschild::Schwarzschild::image`), with enclosures aiming at relative width `rel`.
///
/// Every float argument is taken as the exact number it represents.
pub fn image(m: f64, r_e: f64, r_o: f64, dphi: f64, order: u32, rel: f64) -> Result<Ray, Failure> {
    let ok = m >= 0.0
        && m.is_finite()
        && r_e > 3.0 * m
        && r_o > 3.0 * m
        && r_e.is_finite()
        && r_o.is_finite()
        && (0.0..=core::f64::consts::PI).contains(&dphi);
    if !ok {
        return Err(Failure::OutOfRange);
    }
    let turns = 2.0 * ((order as f64 + 1.0) / 2.0).floor();
    let base = Interval::pi() * p(turns);
    let target = if order % 2 == 0 {
        base + p(dphi)
    } else {
        base - p(dphi)
    };
    let (near, far) = if r_e <= r_o { (r_e, r_o) } else { (r_o, r_e) };
    if target.hi() <= 0.0 {
        let time = time_between(m, Interval::ZERO, near, far, rel);
        return Ok(Ray {
            b: Interval::ZERO,
            periapsis: None,
            sweep: Interval::ZERO,
            time,
        });
    }
    // The ray that grazes the nearer end: its periapsis is that end.
    let edge = sweep_from_periapsis(m, p(near), far, rel);
    if target.lo() > edge.hi() {
        // Turning ray: the sweep falls as the periapsis rises from 3m to the nearer end.
        let sweep_at = |rp: f64, rel: f64| {
            sweep_from_periapsis(m, p(rp), r_e, rel) + sweep_from_periapsis(m, p(rp), r_o, rel)
        };
        let sweep = |rp: f64| sweep_at(rp, rel);
        let gap = near - 3.0 * m;
        let mut lo = None;
        for k in 1..=60 {
            let rp = 3.0 * m + gap * libm_exp2(-(k as f64));
            if rp <= 3.0 * m {
                break;
            }
            if sweep(rp).lo() > target.hi() {
                lo = Some(rp);
                break;
            }
        }
        let lo = lo.ok_or(Failure::Undecided)?;
        // Narrow cheaply first, then at the width asked for.
        let (lo, hi) = bracket(|rp| sweep_at(rp, COARSE.max(rel)), lo, near, target, false);
        let (lo, hi) = bracket(sweep, lo, hi, target, false);
        let rp = Interval::new(lo, hi);
        let time = time_from_periapsis(m, rp, r_e, rel) + time_from_periapsis(m, rp, r_o, rel);
        let swept = sweep_from_periapsis(m, rp, r_e, rel) + sweep_from_periapsis(m, rp, r_o, rel);
        let b = (rp * rp * rp / (rp - p(2.0 * m))).sqrt();
        if !time.is_bounded() {
            return Err(Failure::Undecided);
        }
        Ok(Ray {
            b,
            periapsis: Some(rp),
            sweep: swept,
            time,
        })
    } else if target.hi() < edge.lo() {
        // Monotone ray: the sweep rises with b from 0 towards the grazing ray's b_e = near/√(1 − 2m/near).
        let b_edge = (p(near) / (p(1.0) - p(2.0 * m) / p(near)).sqrt()).lo();
        let sweep_at = |b: f64, rel: f64| sweep_between(m, p(b), near, far, rel);
        let sweep = |b: f64| sweep_at(b, rel);
        let mut hi = None;
        for k in 2..=50 {
            let b = b_edge * (1.0 - libm_exp2(-(k as f64)));
            if sweep(b).lo() > target.hi() {
                hi = Some(b);
                break;
            }
        }
        let hi = hi.ok_or(Failure::Undecided)?;
        let (lo, hi) = bracket(|b| sweep_at(b, COARSE.max(rel)), 0.0, hi, target, true);
        let (lo, hi) = bracket(sweep, lo, hi, target, true);
        let b = Interval::new(lo, hi);
        let time = time_between(m, b, near, far, rel);
        if !time.is_bounded() {
            return Err(Failure::Undecided);
        }
        Ok(Ray {
            b,
            periapsis: None,
            sweep: sweep_between(m, b, near, far, rel),
            time,
        })
    } else {
        Err(Failure::Undecided)
    }
}

/// `2^x` for integer `x` in range, exactly.
fn libm_exp2(x: f64) -> f64 {
    f64::powi(2.0, x as i32)
}

/// Whether light has arrived, decided against whole ticks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arrival {
    /// The tick is certainly at or after the arrival.
    Arrived,
    /// The tick is certainly before the arrival.
    NotYet,
    /// A tick boundary lies inside the enclosure: narrow it and ask again.
    Undecided,
}

/// `⌈x f⌉` for `x ≥ 0` a float (taken as exact) and `f` a whole number below `2⁴⁰`, in `N` limbs; `None`
/// if it does not fit.
fn ceil_scaled<const N: usize>(x: f64, f: u64) -> Option<BUint<N>> {
    debug_assert!(x >= 0.0 && x.is_finite());
    if x == 0.0 {
        return Some(BUint::ZERO);
    }
    let bits = x.to_bits();
    let biased = ((bits >> 52) & 0x7ff) as i32;
    let frac = bits & ((1_u64 << 52) - 1);
    let (mant, exp) = if biased == 0 {
        (frac, -1074)
    } else {
        (frac | (1_u64 << 52), biased - 1075)
    };
    let prod = mant as u128 * f as u128; // < 2⁵³ · 2⁴⁰
    let value = if exp >= 0 {
        let len = 128 - prod.leading_zeros() + exp as u32;
        if len as usize > 64 * N {
            return None;
        }
        from_u128::<N>(prod)? << exp as u32
    } else {
        let sh = (-exp) as u32;
        let q = if sh >= 128 {
            1
        } else {
            prod.div_ceil(1_u128 << sh)
        };
        from_u128::<N>(q)?
    };
    Some(value)
}

fn from_u128<const N: usize>(v: u128) -> Option<BUint<N>> {
    let lo = BUint::<N>::from_digit(v as u64);
    let hi = (v >> 64) as u64;
    if hi == 0 {
        Some(lo)
    } else if N >= 2 {
        Some(lo | (BUint::<N>::from_digit(hi) << 64_u32))
    } else {
        None
    }
}

/// Has light emitted at `emitted` reached the observer by `now`, given its time of flight `c Δt ∈ time`
/// (metres)? Both stamps count Schwarzschild time `t` in ticks of `res`. Exact: `n c ≥ T f`, with `n` the
/// ticks elapsed and `f` ticks per second, compared as whole numbers against both ends of the enclosure.
pub fn arrival<const N: usize>(
    time: Interval,
    emitted: Timestamp<N>,
    now: Timestamp<N>,
    res: Resolution,
) -> Arrival {
    if !time.is_bounded() || time.lo() < 0.0 {
        return Arrival::Undecided;
    }
    if now < emitted {
        return Arrival::NotYet;
    }
    let f = res.ticks_per_second();
    let ticks = now.signed_duration_since(emitted).magnitude_ticks();
    let lhs = ticks.checked_mul(BUint::from_digit(C_METRES_PER_SECOND));
    let k_hi = ceil_scaled::<N>(time.hi(), f);
    let k_lo = ceil_scaled::<N>(time.lo(), f);
    match (lhs, k_hi, k_lo) {
        // n c overflows the width, so it exceeds any bound that fits
        (None, Some(_), _) => Arrival::Arrived,
        (None, None, _) => Arrival::Undecided,
        (Some(n), Some(k), _) if n >= k => Arrival::Arrived,
        (Some(_), _, None) => Arrival::NotYet,
        (Some(n), _, Some(k)) if n < k => Arrival::NotYet,
        _ => Arrival::Undecided,
    }
}

/// The full decision for a body of gravitational radius `m` and surface radius `surface` (`≤ 2m` for a hole).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    /// The ray has arrived by `now`.
    Arrived,
    /// It has not.
    NotYet,
    /// Its periapsis is below the surface: this image does not exist.
    Blocked,
    /// Undecided at the narrowest width tried.
    Undecided,
    /// See [`Failure::OutOfRange`]; also an end at or below the surface.
    OutOfRange,
}

/// Has the image of the given order of an emission at `emitted` from `r_e` reached the observer at `r_o` by
/// `now`? Tries [`FIRST_REL`], then narrows to [`FINAL_REL`] if a tick boundary is inside the enclosure.
#[allow(clippy::too_many_arguments)]
pub fn decide<const N: usize>(
    m: f64,
    surface: f64,
    r_e: f64,
    r_o: f64,
    dphi: f64,
    order: u32,
    emitted: Timestamp<N>,
    now: Timestamp<N>,
    res: Resolution,
) -> Verdict {
    if !(r_e > surface && r_o > surface) {
        return Verdict::OutOfRange;
    }
    let mut rel = FIRST_REL;
    loop {
        let ray = match image(m, r_e, r_o, dphi, order, rel) {
            Ok(ray) => ray,
            Err(Failure::OutOfRange) => return Verdict::OutOfRange,
            Err(Failure::Undecided) if rel > FINAL_REL => {
                rel = FINAL_REL;
                continue;
            }
            Err(Failure::Undecided) => return Verdict::Undecided,
        };
        if let Some(rp) = ray.periapsis {
            if rp.hi() < surface {
                return Verdict::Blocked;
            }
            if rp.lo() < surface {
                if rel > FINAL_REL {
                    rel = FINAL_REL;
                    continue;
                }
                return Verdict::Undecided;
            }
        }
        match arrival(ray.time, emitted, now, res) {
            Arrival::Arrived => return Verdict::Arrived,
            Arrival::NotYet => return Verdict::NotYet,
            Arrival::Undecided if rel > FINAL_REL => rel = FINAL_REL,
            Arrival::Undecided => return Verdict::Undecided,
        }
    }
}
