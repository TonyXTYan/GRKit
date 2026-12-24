//! # grkit-metric
//!
//! Exact metrics of stationary spacetimes, their curvature, and their
//! geodesics, with every closed form checked against an independent
//! computation in the tests.
//!
//! - [`metric::Metric`]: the shared interface. A metric writes its
//!   components once, generic over [`real::Real`]; inverse, Christoffels,
//!   Riemann, Ricci, Kretschmann and Hamilton's geodesic equations follow,
//!   with derivatives exact to rounding (forward-mode duals).
//! - [`kerr_newman::KerrNewman`] (Boyer–Lindquist; Kerr is q = 0) with
//!   Carter's separated Mino-time equations, horizons, ergosurface, photon
//!   orbits, ISCO and the shadow edge; [`kerr_schild::KerrSchild`] for
//!   horizon crossing.
//! - [`spherical`]: static spherically symmetric metrics —
//!   Reissner–Nordström, Kottler (Schwarzschild–de Sitter) and the Ellis
//!   (Morris–Thorne) wormhole.
//! - [`circular`]: equatorial circular orbits, photon orbits and ISCOs from
//!   any metric alone, used to check each closed form.
//! - [`geodesic`]: ray and body integration with conserved-quantity checks.
//! - [`measured`]: holes and points known to an error bar, with correlations.
//! - [`conventions`]: the three free signs, and what each tensor becomes in another text's choice.
//!
//! Units: geometrised, G = c = 1. Signature (−, +, +, +), Riemann and Ricci as in Misner, Thorne & Wheeler.

#![no_std]
// Index loops mirror the tensor notation; `!(x > 0)` deliberately catches NaN.
#![allow(clippy::needless_range_loop, clippy::neg_cmp_op_on_partial_ord)]

pub mod circular;
pub mod conventions;
mod dop853;
pub mod geodesic;
pub mod kerr_newman;
pub mod kerr_schild;
pub mod measured;
pub mod metric;
pub mod ode;
pub mod real;
pub mod spherical;

pub use kerr_newman::{Constants, KerrNewman};
pub use kerr_schild::KerrSchild;
pub use metric::Metric;
pub use spherical::{EllisWormhole, Kottler, ReissnerNordstrom, StaticSpherical};
