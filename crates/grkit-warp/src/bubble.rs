//! The metric of a bubble at constant speed.
//!
//! `ds² = −dt² + |dx − β dt|²`: every slice of constant `t` is flat Euclidean space, and clocks that ride with the
//! flow `dx/dt = β` (the slices' normal, "Eulerian", observers) fall freely and read `t`. All the curvature is in
//! how the flow `β` changes from place to place. `det g = −1` everywhere, so no chart here has a singular point.
//!
//! With `X = x − vt` measured from the bubble's centre and `f(r)` the profile:
//!
//! - Alcubierre (1994): `β = v f x̂`. Space contracts ahead and expands behind.
//! - Natário (2002): `β = v [(f + ½ r f′) x̂ − ½ (f′/r) x X]`, the flow of an incompressible fluid with the same
//!   centre and the same outside, `∇·β = 0`: no expansion anywhere. On the axis it is again `v f x̂`.
//!
//! The speed is constant: these bubbles are eternal, neither made nor stopped.

use crate::shape::Shape;
use grkit_metric::metric::{Metric, M4};
use grkit_metric::real::{Dual, Real};

/// Which way the flow turns off at the wall.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Flow {
    /// `β = v f x̂`.
    Alcubierre,
    /// Divergence-free, `∇·β = 0`.
    Natario,
}

/// A bubble moving along +x at constant coordinate speed `v`, its centre at the origin at `t = 0`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bubble<S> {
    /// Coordinate speed of the centre in units of c, any finite value.
    pub v: f64,
    /// Profile.
    pub shape: S,
    /// Flow.
    pub flow: Flow,
}

impl<S: Shape> Bubble<S> {
    /// Alcubierre's bubble.
    pub fn alcubierre(v: f64, shape: S) -> Self {
        Bubble {
            v,
            shape,
            flow: Flow::Alcubierre,
        }
    }
    /// Natário's bubble.
    pub fn natario(v: f64, shape: S) -> Self {
        Bubble {
            v,
            shape,
            flow: Flow::Natario,
        }
    }

    /// The flow `β` at `d = x − vt x̂` from the centre: the coordinate velocity, in the lab chart, of the observers
    /// normal to the slices.
    pub fn beta<T: Real>(&self, d: &[T; 3]) -> [T; 3] {
        let u = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        let v = T::cst(self.v);
        match self.flow {
            Flow::Alcubierre => [v * self.shape.f(u), T::cst(0.0), T::cst(0.0)],
            Flow::Natario => {
                // ½ r f′ = u df/du, ½ f′/r = df/du
                let f = self.shape.f(Dual::var(u));
                let k = -(v * f.d * d[0]);
                [
                    v * (f.v + f.d * (d[1] * d[1] + d[2] * d[2])),
                    k * d[1],
                    k * d[2],
                ]
            }
        }
    }
}

/// `g` and `g⁻¹` of `−dt² + |dx − β dt|²`.
fn covariant<T: Real>(b: &[T; 3]) -> M4<T> {
    let (o, l) = (T::cst(0.0), T::cst(1.0));
    let b2 = b[0] * b[0] + b[1] * b[1] + b[2] * b[2];
    [
        [b2 - l, -b[0], -b[1], -b[2]],
        [-b[0], l, o, o],
        [-b[1], o, l, o],
        [-b[2], o, o, l],
    ]
}
fn contravariant<T: Real>(b: &[T; 3]) -> M4<T> {
    let mut g = [[T::cst(0.0); 4]; 4];
    g[0][0] = T::cst(-1.0);
    for i in 0..3 {
        g[0][i + 1] = -b[i];
        g[i + 1][0] = -b[i];
        for j in 0..3 {
            let d = T::cst(if i == j { 1.0 } else { 0.0 });
            g[i + 1][j + 1] = d - b[i] * b[j];
        }
    }
    g
}

/// The bubble in the lab chart `(t, x, y, z)`: far away this is an inertial frame, and the centre is at `x = vt`.
///
/// The metric depends on `t`. `x − vt` is formed by subtraction, so late times lose digits; [`Comoving`] does not.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Lab<S>(pub Bubble<S>);

/// The bubble in its own chart `(t, X, y, z)`, `X = x − vt`, where nothing depends on `t`.
///
/// `∂_t` is then a symmetry, and `E = −p_t` is conserved along every geodesic. `g_tt = β² − 1` with `β → −v x̂` far
/// away, so for `v ≥ 1` a body cannot be at rest here outside the bubble; the chart is regular all the same.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Comoving<S>(pub Bubble<S>);

impl<S: Shape> Lab<S> {
    fn b<T: Real>(&self, x: &[T; 4]) -> [T; 3] {
        self.0.beta(&[x[1] - T::cst(self.0.v) * x[0], x[2], x[3]])
    }
}

impl<S: Shape> Comoving<S> {
    /// The flow in this chart, `β − v x̂`.
    pub fn wind<T: Real>(&self, d: &[T; 3]) -> [T; 3] {
        let b = self.0.beta(d);
        [b[0] - T::cst(self.0.v), b[1], b[2]]
    }
}

impl<S: Shape> Metric for Lab<S> {
    const COORDS: [&'static str; 4] = ["t", "x", "y", "z"];
    const CHART: &'static str = "warp bubble, lab (Cartesian)";
    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        covariant(&self.b(x))
    }
    fn inverse_components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        contravariant(&self.b(x))
    }
}

impl<S: Shape> Metric for Comoving<S> {
    const COORDS: [&'static str; 4] = ["t", "X", "y", "z"];
    const CHART: &'static str = "warp bubble, co-moving (Cartesian)";
    fn components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        covariant(&self.wind(&[x[1], x[2], x[3]]))
    }
    fn inverse_components<T: Real>(&self, x: &[T; 4]) -> M4<T> {
        contravariant(&self.wind(&[x[1], x[2], x[3]]))
    }
}
