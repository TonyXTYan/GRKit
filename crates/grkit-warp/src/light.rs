//! Light through a bubble, in the chart that moves with it.
//!
//! The bubble is stationary there, so `E = −p_t` is conserved, and it ties together what everybody sees. For light
//! of frequency `ω` and direction `n̂` as measured by the Eulerian observer on the spot,
//!
//! `E = ω (1 + w·n̂)`, with `w = β − v x̂` the wind.
//!
//! At the centre `w = 0`, so `E` is the frequency there; far away `w = −v x̂`, so
//!
//! **`ω_centre = ω_far (1 − v n_x)`**,
//!
//! for any bubble and any path, `n_x` being the ray's direction of travel far away. Light met head-on is raised by
//! `1 + v`, light that catches up from behind is lowered by `1 − v`, and for `v > 1` nothing with `n_x ≥ 1/v`
//! arrives. There is no factor γ, because the centre's clock runs at the far clocks' rate.
//!
//! For `v > 1` three surfaces matter, and they differ:
//!
//! - the sphere `f(r) = 1 − 1/v` where `g_tt = 0` ([`horizon_radius`]): inside it a body can hold still. Where it
//!   meets the axis ahead, a forward ray from the centre stops;
//! - the edge of what the centre can signal to, which touches the sphere there only and opens backwards into a Mach
//!   cone of half-angle `asin(1/v)` ([`mach_cone`]);
//! - its mirror image in `X`, the edge of what the centre can see (the metric is unchanged by `t → −t, X → −X`).

use crate::bubble::{Bubble, Comoving, Flow};
use crate::shape::{norm, Shape};
use grkit_metric::geodesic::trace;
use grkit_metric::ode::{Options, Stop};
use grkit_num::{integrate, root};
use libm::{fabs, sqrt};

/// How a traced ray ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fate {
    /// It is out of the bubble and will not meet it again.
    Out,
    /// Still in or near the bubble when the time was up; for `v > 1`, held at the horizon ahead (or, traced back in
    /// time, behind).
    Held,
    /// The integrator gave up, or there was nothing to follow. Light that lingers at a horizon ahead is raised in
    /// frequency as `e^{κt}`, and past `1e150` its square overflows.
    Failed,
}

/// The end of a ray.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ray {
    /// How it ended.
    pub fate: Fate,
    /// Coordinate time, which is Eulerian proper time, since the start. Negative for a ray traced back.
    pub t: f64,
    /// Position `(X, y, z)` from the centre.
    pub at: [f64; 3],
    /// Unit direction of travel for the Eulerian observer there.
    pub dir: [f64; 3],
    /// Frequency for that observer, in units of `E` (so 1 at the centre). For the generator in [`MachCone`], which
    /// has `E = 0`, in units of its frequency at the start.
    pub omega: f64,
    /// Affine parameter, normalised so that `E = 1`.
    pub lambda: f64,
    /// Worst `|g^μν p_μ p_ν|` on the way, over the larger of the first and last `omega²`.
    pub shell: f64,
}

/// Covariant momentum of light with frequency `omega` and direction `n` (a unit vector) for the Eulerian observer
/// at `d`, in the co-moving chart: `p_i = ω n_i`, `p_t = −ω (1 + w·n)`.
pub fn null_momentum<S: Shape>(b: &Bubble<S>, d: &[f64; 3], n: &[f64; 3], omega: f64) -> [f64; 4] {
    let w = Comoving(*b).wind(d);
    let wn = w[0] * n[0] + w[1] * n[1] + w[2] * n[2];
    [
        -omega * (1.0 + wn),
        omega * n[0],
        omega * n[1],
        omega * n[2],
    ]
}

/// Follow light from `d` in direction `n`, forward for `t_max > 0` or back in time for `t_max < 0`, until it is out
/// of the bubble or `|t|` passes `|t_max|`. `n` need not be a unit vector. Tolerance 1e-12 per step.
///
/// By Hamilton's equations (`grkit_metric::geodesic`), in steps no longer than an eighth of the wall while it has
/// its starting frequency, since one long step from far away would pass over
/// the bubble without noticing it. NaN and `Fate::Failed` if
/// `E ≤ 0` at the start, where the normalisation `E = 1` does not exist (light swept back outside a fast bubble).
pub fn follow<S: Shape>(b: &Bubble<S>, d: &[f64; 3], n: &[f64; 3], t_max: f64) -> Ray {
    let l = norm(n);
    let n = [n[0] / l, n[1] / l, n[2] / l];
    let e = -null_momentum(b, d, &n, 1.0)[0];
    let omega = if e > 0.0 { 1.0 / e } else { f64::NAN };
    follow_momentum(b, d, null_momentum(b, d, &n, omega), t_max)
}

fn follow_momentum<S: Shape>(b: &Bubble<S>, d: &[f64; 3], p: [f64; 4], t_max: f64) -> Ray {
    let m = Comoving(*b);
    let out = b.shape.outer();
    let back = if t_max < 0.0 { -1.0 } else { 1.0 };
    let omega0 = norm(&[p[1], p[2], p[3]]);
    let opts = Options {
        h0: 1e-3 * b.shape.thickness() / omega0,
        h_max: b.shape.thickness() / (8.0 * (1.0 + fabs(b.v)) * omega0),
        ..Options::default()
    };
    // Out: beyond the outer radius and moving away from the centre (the wind there is constant, so for good).
    let gone = |y: &[f64; 8]| {
        let x = [y[1], y[2], y[3]];
        let q = [y[5], y[6], y[7]];
        let (r, o) = (norm(&x), norm(&q));
        let vr = x[0] * (q[0] / o - b.v) + (x[1] * q[1] + x[2] * q[2]) / o;
        if r > out && back * vr > 0.0 {
            Some(1)
        } else if fabs(y[0]) > fabs(t_max) {
            Some(2)
        } else {
            None
        }
    };
    let y0 = [0.0, d[0], d[1], d[2], p[0], p[1], p[2], p[3]];
    let finite = y0.iter().all(|v| v.is_finite());
    let tr = trace(
        &m,
        y0,
        if finite { back * f64::INFINITY } else { 0.0 },
        opts,
        gone,
        None,
    );
    let q = [tr.y[5], tr.y[6], tr.y[7]];
    let o = norm(&q);
    Ray {
        fate: match tr.stop {
            Stop::Event(1) => Fate::Out,
            Stop::Event(_) => Fate::Held,
            _ => Fate::Failed,
        },
        t: tr.y[0],
        at: [tr.y[1], tr.y[2], tr.y[3]],
        dir: [q[0] / o, q[1] / o, q[2] / o],
        omega: o,
        lambda: tr.lambda,
        shell: tr.norm_drift / (omega0.max(o) * omega0.max(o)),
    }
}

/// What the centre sees in one direction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sight {
    /// Unit vector to the place on the far sky that the light left. NaN if the ray never leaves the bubble.
    pub from: [f64; 3],
    /// `ω_centre/ω_far`, which is `1 + v from_x`. 0 for the one ray that comes from the horizon behind.
    pub shift: f64,
    /// The ray, traced back in time.
    pub ray: Ray,
}

/// Look from the centre along `look`: which way the light came from far away, and its frequency shift against
/// observers at rest there. `t_max > 0` is how far back to follow it.
pub fn sight<S: Shape>(b: &Bubble<S>, look: &[f64; 3], t_max: f64) -> Sight {
    let ray = follow(b, &[0.0; 3], &look.map(|c| -c), -fabs(t_max));
    let from = match ray.fate {
        Fate::Out => ray.dir.map(|c| -c),
        _ => [f64::NAN; 3],
    };
    Sight {
        from,
        shift: 1.0 / ray.omega,
        ray,
    }
}

/// The radius `r_H` where `f = 1 − 1/v` for `v > 1`; NaN for `v ≤ 1`, where there is none.
///
/// On this sphere `g_tt = 0` for Alcubierre's flow, and for either flow the axis crosses it where the wind equals
/// the speed of light: a forward ray stands still there. Root search on the profile, to rounding.
///
/// At exactly `v = 1` light ahead has no speed anywhere outside the bubble, and a forward ray creeps up on the edge
/// of the wall itself.
pub fn horizon_radius<S: Shape>(b: &Bubble<S>) -> f64 {
    let level = 1.0 - 1.0 / b.v;
    if !(b.v > 1.0) || !b.shape.outer().is_finite() {
        return f64::NAN;
    }
    root(
        |r| b.shape.radial(r).0 - level,
        b.shape.inner(),
        b.shape.outer(),
    )
}

/// `κ = v |f′(r_H)|`, the rate at which a forward ray closes on the point ahead, `r_H − X ∝ e^{−κt}`, and at which
/// its frequency grows. Both flows. NaN for `v ≤ 1`.
pub fn horizon_rate<S: Shape>(b: &Bubble<S>) -> f64 {
    b.v * fabs(b.shape.radial(horizon_radius(b)).1)
}

/// `∫ₐᵇ g dX` along the axis, split where the walls are.
fn along<S: Shape>(s: &S, a: f64, b: f64, mut g: impl FnMut(f64) -> f64) -> f64 {
    let (lo, hi) = if a < b { (a, b) } else { (b, a) };
    let c = s.breaks();
    let (mut sum, mut x) = (0.0, lo);
    for e in [-c[2], -c[1], -c[0], c[0], c[1], c[2], hi] {
        let e = e.min(hi);
        if e > x {
            sum += integrate(&mut g, x, e, 1e-13).0;
            x = e;
        }
    }
    if a < b {
        sum
    } else {
        -sum
    }
}

/// Coordinate time for light along the axis from `X = a` to `X = b`, `∫ dX/(±1 − v(1 − f))` by quadrature. Both
/// flows. Infinite if the light cannot get there: a ray that goes the bubble's way needs `|v| (1 − f) < 1` all along.
pub fn axis_time<S: Shape>(b: &Bubble<S>, from: f64, to: f64) -> f64 {
    let s = if to > from { 1.0 } else { -1.0 };
    let rate = |x: f64| s - b.v * (1.0 - b.shape.radial(fabs(x)).0);
    let far = fabs(from).max(fabs(to));
    // a bubble that goes the other way is the mirror image, with the same horizon
    let along_with = s * b.v;
    let r = horizon_radius(&Bubble {
        v: along_with,
        ..*b
    });
    if along_with >= 1.0 && (far >= r || (along_with == 1.0 && far >= b.shape.outer())) {
        return f64::INFINITY;
    }
    along(&b.shape, from, to, |x| 1.0 / rate(x))
}

/// How far ahead, in the lab, light that crosses the whole bubble along its axis comes out of light that went
/// beside it: `∫ β dt = ∫ v f dX/(1 − v(1 − f))`, for `0 ≤ v < 1`. NaN otherwise. By quadrature.
///
/// It is positive: even a slow bubble beats light in flat space, which positive energy would not allow (Olum 1998).
pub fn axis_lead<S: Shape>(b: &Bubble<S>) -> f64 {
    if !(b.v >= 0.0 && b.v < 1.0) {
        return f64::NAN;
    }
    let o = b.shape.outer();
    along(&b.shape, -o, o, |x| {
        let f = b.shape.radial(fabs(x)).0;
        b.v * f / (1.0 - b.v * (1.0 - f))
    })
}

/// How far a dust grain at rest in the lab, at distance `rho` from the axis, is carried by Alcubierre's bubble going
/// past: `∫ f/(1 − f) dX`, whatever `v > 0` is. By quadrature.
///
/// Infinite for `rho ≤ inner`: such a grain enters the wall from ahead and never gets through to the flat inside,
/// nor out again. NaN for Natário's flow, which also pushes sideways.
pub fn dust_drag<S: Shape>(b: &Bubble<S>, rho: f64) -> f64 {
    if b.flow != Flow::Alcubierre || !(rho >= 0.0) {
        return f64::NAN;
    }
    if rho <= b.shape.inner() {
        return f64::INFINITY;
    }
    let o = b.shape.outer();
    if rho >= o {
        return 0.0;
    }
    // With r² = inner² + e₀ cosh²t, X = √e₀ sinh t, the peak of a close pass is resolved at any distance.
    let i = b.shape.inner();
    let near = sqrt((rho - i) * (rho + i));
    let end = libm::asinh(sqrt((o - rho) * (o + rho)) / near);
    let g = |t: f64| {
        let c = near * libm::cosh(t);
        let gap = b.shape.gap(c * c);
        (1.0 - gap) / gap * c
    };
    2.0 * integrate(g, 0.0, end, 1e-13).0
}

/// The edge of what the centre can ever signal to, for `v > 1`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MachCone {
    /// `asin(1/v)`, the cone's half-angle, in radians.
    pub half_angle: f64,
    /// `X` of the tip of the cone that the edge becomes beyond the bubble (the surface itself is rounded and starts
    /// at `X = r_H`).
    pub apex: f64,
    /// The traced generator where it left the bubble.
    pub edge: Ray,
}

/// The surface that bounds the centre's signals for `v > 1`; NaN for `v ≤ 1`, when there is none.
///
/// It is ruled by rays with `E = 0`, which peel off the stagnation point `(r_H, 0, 0)`. Beyond the bubble `E = 0`
/// reads `n_x = 1/v`, which is Mach's angle. Near the point, with `q = p_y/p_X`, `w_X ≈ −1 − κδ + ½ a y²` and
/// `w_y ≈ b y`, the rays obey `y′ = q + b y`, `q′ = −a y − (b + κ) q`, whose growing solution `∝ e^{λt}` has
/// `λ = ½[−κ + √(κ² + 4b(b + κ) − 4a)]`. The surface there is `X = r_H − ½(λ − b) y²`; this starts at
/// `y = 1e-4 r_H` on it and follows the ray out. `b = 0`, `a = −κ/r_H` for Alcubierre's flow; `b = κ/2`,
/// `a = −2κ/r_H` for Natário's.
///
/// `apex` is good to about 1e-9 of `r_H`: the integrator's tolerance, since the starting offset stops mattering at
/// `y = 1e-2 r_H` (its error falls at least as its fourth power; tested).
pub fn mach_cone<S: Shape>(b: &Bubble<S>) -> MachCone {
    mach_cone_from(b, 1e-4)
}

/// [`mach_cone`] from a chosen offset `y = eps · r_H`, to see its error.
pub fn mach_cone_from<S: Shape>(b: &Bubble<S>, eps: f64) -> MachCone {
    let (d, p) = generator(b, eps);
    let edge = follow_momentum(b, &d, p, f64::INFINITY);
    // beyond the bubble the generator moves along the cone, so n·X = apex/v stays fixed
    let nx = 1.0 / b.v;
    let ny = sqrt((1.0 - nx) * (1.0 + nx));
    MachCone {
        half_angle: libm::asin(nx),
        apex: b.v * (nx * edge.at[0] + ny * edge.at[1]),
        edge,
    }
}

/// Where the generator of [`mach_cone`] starts, and its momentum there with `ω = 1`. `E = −p_t` is zero up to
/// `O(eps⁴)`, which is what the coefficients `a`, `b` and `λ` have to achieve.
fn generator<S: Shape>(b: &Bubble<S>, eps: f64) -> ([f64; 3], [f64; 4]) {
    let (r, k) = (horizon_radius(b), horizon_rate(b));
    let (bb, a) = match b.flow {
        Flow::Alcubierre => (0.0, -k / r),
        Flow::Natario => (0.5 * k, -2.0 * k / r),
    };
    let lam = 0.5 * (sqrt(k * k + 4.0 * bb * (bb + k) - 4.0 * a) - k);
    let y = eps * r;
    let q = (lam - bb) * y;
    let d = [r - 0.5 * q * y, y, 0.0];
    let l = sqrt(1.0 + q * q);
    (d, null_momentum(b, &d, &[1.0 / l, q / l, 0.0], 1.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::shape::Wall;

    #[test]
    fn the_generator_starts_with_no_energy() {
        for v in [1.3, 2.0, 5.0] {
            for b in [
                Bubble::alcubierre(v, Wall::new(1.0, 1.5)),
                Bubble::natario(v, Wall::new(1.0, 1.5)),
            ] {
                let e = |eps| fabs(generator(&b, eps).1[0]);
                let ratio = e(0.004) / e(0.002);
                assert!((12.0..20.0).contains(&ratio), "{v}: {ratio}");
            }
        }
    }
}
