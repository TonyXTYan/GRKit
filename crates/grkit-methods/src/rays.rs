//! A ray sent through any metric in Cartesian coordinates (t, x, y, z): from `(0, −X, b, 0)` with coordinate
//! velocity along +x, until it passes `x = +X` or is captured. Used to compare a binary's bend with a single exact
//! hole's, with the same start, end and read-out, so their finite-distance effects are the same.
//!
//! The ray is launched by its coordinate velocity `u ∝ (u^t, 1, 0, 0)`, not by its covariant momentum. With a
//! second hole's field present, `p_y = p_z = 0` would tilt `u` by about `2m₂/d`, and that tilt, carried over the
//! path length `X`, would move the ray off hole 1 by `2m₂X/d` and add a bend `α₁·2m₂X/(d b)` that is an artefact
//! of the launch (seen and measured before this choice: it grew linearly with `X`).

use grkit_metric::geodesic::trace;
use grkit_metric::metric::{lower, raise, Metric, M4};
use grkit_metric::ode::{Options, Stop};

/// Result of one scattered ray.
#[derive(Clone, Copy, Debug)]
pub struct Scatter {
    /// Bend in the x–y plane towards −y (towards a hole at the origin), radians, read from the final coordinate
    /// velocity's direction. NaN if captured or not finished.
    pub in_plane: f64,
    /// Bend out of the plane towards +z, radians.
    pub out_of_plane: f64,
    /// Captured (stopped inside a hole).
    pub captured: bool,
    /// Worst drift of the null condition g^μν p_μ p_ν along the ray.
    pub norm_drift: f64,
    /// Accepted integrator steps.
    pub steps: usize,
}

/// Send light from `(0, −x_far, b, 0)` along +x through `m`; `captured(x)` stops it inside a hole.
pub fn scatter<M: Metric>(
    m: &M,
    b: f64,
    x_far: f64,
    opts: Options,
    captured: impl Fn(&[f64; 4]) -> bool,
) -> Scatter {
    let x0 = [0.0, -x_far, b, 0.0];
    // Null u = (w, 1, 0, 0): g₀₀w² + 2g₀₁w + g₁₁ = 0, future root (g₀₀ < 0), cancellation-free.
    let g: M4<f64> = m.components(&x0);
    let disc = libm::sqrt(g[0][1] * g[0][1] - g[0][0] * g[1][1]);
    let w = if g[0][1] >= 0.0 {
        (g[0][1] + disc) / -g[0][0]
    } else {
        g[1][1] / (disc - g[0][1])
    };
    let p0 = lower(m, &x0, &[w, 1.0, 0.0, 0.0]);
    let y0 = [x0[0], x0[1], x0[2], x0[3], p0[0], p0[1], p0[2], p0[3]];
    let dir = |y: &[f64; 8]| {
        let u = raise(m, &[y[0], y[1], y[2], y[3]], &[y[4], y[5], y[6], y[7]]);
        (
            libm::atan2(-u[2], u[1]),
            libm::atan2(u[3], libm::hypot(u[1], u[2])),
        )
    };
    let (a0, o0) = dir(&y0);
    let tr = trace(
        m,
        y0,
        f64::INFINITY,
        opts,
        |y| {
            let x = [y[0], y[1], y[2], y[3]];
            if captured(&x) {
                Some(1)
            } else if y[1] > x_far {
                Some(2)
            } else {
                None
            }
        },
        None,
    );
    let done = tr.stop == Stop::Event(2);
    let (a1, o1) = dir(&tr.y);
    Scatter {
        in_plane: if done { a1 - a0 } else { f64::NAN },
        out_of_plane: if done { o1 - o0 } else { f64::NAN },
        captured: tr.stop == Stop::Event(1),
        norm_drift: tr.norm_drift,
        steps: tr.steps,
    }
}
