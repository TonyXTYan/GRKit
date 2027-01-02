//! # grkit-methods
//!
//! One interface for GRKit's methods, exact and approximate, each tagged with what it is and where it holds,
//! so that nothing approximate passes as exact.
//!
//! - [`method`]: the tag ([`MethodInfo`]: [`Kind`] exact / approximate / data, [`Evaluation`], domain, error,
//!   reference, parameters; JSON for renderer metadata) and [`Validity`] at a given input.
//! - [`lens`]: light bending by one hole behind two observables, [`lens::Deflection`] and
//!   [`lens::EinsteinRing`]. Exact: Schwarzschild, Kerr. Approximate: Born `4M/b`, SRKit's gravity patch (not
//!   general relativity), the thin-lens ring. Each approximate method's domain is set by a tolerance on its
//!   predicted error, and the tests measure that error against the exact method inside the domain.
//! - [`binary`]: two or more holes by superposed boosted Kerr–Schild metrics (approximate), with the vacuum
//!   residual as its measured error.
//! - [`rays`]: a ray through any Cartesian metric, for comparing the binary with a single exact hole.
//! - [`pn`]: post-Newtonian (TaylorT4) inspiral for aligned spins (approximate).
//! - [`phenom_d`]: the whole (2, ±2) signal of two holes with aligned spins, IMRPhenomD (approximate: a fit).
//! - [`coalescence`]: a picture that goes with it, two terms that become one, and light round them (approximate).
//! - [`gas`]: where gas could go round two such holes, laid out by published rules.
//! - [`nested`]: two holes, each in the field of the other (approximate), for bodies that go round one of them; and
//!   [`falling`]: such bodies, without pressure and without weight.
//! - [`qnm`]: Kerr quasi-normal modes (s = −2) by Leaver's continued fractions (exact).
//! - [`sxs`]: numerical-relativity runs from the SXS catalogue (data, CC-BY 4.0): strain modes, horizon tracks,
//!   remnant, with the import's checks.
//!
//! Units: geometrised, G = c = 1. Signature (−, +, +, +). The maths is in `docs/methods.md`.

#![forbid(unsafe_code)]
// Index loops mirror the tensor notation; `!(x >= a)` deliberately catches NaN.
#![allow(clippy::needless_range_loop, clippy::neg_cmp_op_on_partial_ord)]
#![warn(missing_docs)]

pub mod ball;
pub mod binary;
pub mod clouds;
pub mod coalescence;
pub mod falling;
pub mod fluid;
pub mod gas;
pub mod json;
pub mod lens;
pub mod method;
pub mod nested;
pub mod phenom_d;
pub mod pn;
pub mod pn_match;
pub mod qnm;
pub mod rays;
pub mod sxs;

pub use method::{Evaluation, Kind, Method, MethodInfo, Source, Validity};
