//! # grkit-warp
//!
//! Toy warp bubbles: a flat bubble of radius about R carried at a chosen coordinate speed `v` through flat space.
//!
//! **The metric is prescribed and the matter is solved for.** Any metric satisfies Einstein's equation if
//! `T_μν = G_μν/8π` is allowed to be whatever comes out. What comes out here has an energy
//! density that is nowhere positive, and negative in the wall, for every `v ≠ 0`. Nothing in this crate says that such matter exists, that a
//! bubble can be made, or that it would last: it is geometry to compute with, not a propulsion proposal.
//! `docs/warp.md` has the derivations, the checks and the caveats.
//!
//! - [`shape`]: the profile `f(r)`, 1 inside and 0 outside: Alcubierre's `tanh` ([`Tanh`]) and one with a wall of
//!   finite thickness ([`Wall`]).
//! - [`bubble`]: the metric, `ds² = −dt² + |dx − β dt|²`, in the lab chart ([`Lab`]) and in the chart that moves
//!   with the bubble ([`Comoving`]), for Alcubierre's flow and Natário's ([`Flow`]).
//! - [`matter`]: Einstein tensor, energy density, expansion, null energy, total negative energy.
//! - [`light`]: rays sent and received by the centre, frequency shifts, the horizons for `v > 1`, and the edge of
//!   what the centre can signal to.
//!
//! Units: G = c = 1 and one length unit, whatever `R` is given in; times in the same unit, energies too (SRKit's
//! `systems::UnitSystem::geometrised` turns them into kilograms). Signature (−, +, +, +), curvature signs of
//! Misner, Thorne & Wheeler, as in `grkit-metric`.
//!
//! ```
//! use grkit_warp::{light, matter, Bubble, Wall};
//! let ship = Bubble::alcubierre(2.0, Wall::new(1.0, 1.5)); // v = 2, flat inside r = 1, nothing beyond r = 1.5
//! assert!(matter::total_energy(&ship) < 0.0);
//! let r = light::horizon_radius(&ship); // forward signals from the centre never pass this point
//! assert!(r > 1.0 && r < 1.5);
//! assert!(light::horizon_radius(&Bubble::alcubierre(0.9, Wall::new(1.0, 1.5))).is_nan());
//! ```

#![no_std]
#![forbid(unsafe_code)]
#![warn(missing_docs)]
// Index loops mirror the tensor notation; `!(x > 0)` deliberately catches NaN.
#![allow(clippy::needless_range_loop, clippy::neg_cmp_op_on_partial_ord)]

pub mod bubble;
pub mod light;
pub mod matter;
pub mod shape;

pub use bubble::{Bubble, Comoving, Flow, Lab};
pub use shape::{Shape, Tanh, Wall};
