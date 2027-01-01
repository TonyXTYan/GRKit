//! # grkit-bridges
//!
//! White-hole outflow, and passage between regions, only in spacetimes that have them.
//!
//! An astrophysical black hole forms by collapse. The star's interior replaces the white hole and the second
//! exterior of the maximal extension, so nothing here says that a real hole leads anywhere. What is computed:
//!
//! - [`kruskal`]: maximal Schwarzschild in one regular chart: a body thrown out of the white hole, in closed
//!   form, and why no causal curve joins the two exteriors.
//! - [`diagrams`]: Kruskal (T, X), Penrose compactification, tortoise coordinates and the chart maps a
//!   Penrose–Kruskal lab needs. Maximal extensions stay labelled idealised.
//! - [`charts`]: ingoing Eddington–Finkelstein coordinates for any static metric with A·B = 1, and the time
//!   reverse of any metric. The reverse of a black hole's chart covers the white hole.
//! - [`radial`]: closed-form proper time of radial fall in Schwarzschild and Reissner–Nordström, the turn inside
//!   the inner horizon, and the shift of light that diverges at a horizon as 1/(κΔτ).
//! - [`wormhole`]: throats that can be crossed, the matter they need, the null-energy integral, tides and
//!   travel times.
//! - [`model`]: a label for each: exact but idealised, or speculative.
//!
//! The write-up is `docs/bridges.md`. Units, signature and signs are `grkit-metric`'s: G = c = 1, (−, +, +, +),
//! curvature as in Misner, Thorne & Wheeler.

#![no_std]
// `!(x > 0)` deliberately catches NaN.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

pub mod charts;
pub mod diagrams;
pub mod kruskal;
pub mod model;
pub mod radial;
pub mod wormhole;

pub use charts::{Eddington, Reciprocal, TimeReversed};
pub use diagrams::{Charge, RnRegion, Scri};
pub use kruskal::{Cycloid, Kruskal, Region};
pub use model::{Model, Standing, MODELS};
pub use wormhole::{BlackBounce, CompactThroat};
