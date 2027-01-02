//! Pictures of a white hole and of a warp bubble: what an observer sees, by several independent engines.
//!
//! The spacetimes are those of `grkit-bridges` and `grkit-warp`, with their labels. The white hole is an **exact
//! solution, idealised**: no collapse makes one. The bubble's metric is **prescribed**, and the matter it would need
//! has negative energy: nothing says that such matter exists. A picture adds three choices that no metric makes: who
//! looks, what lies on the far sky, and what comes out of a past horizon. Each scene names its own.
//!
//! | scene | engines |
//! |---|---|
//! | [`hole`]: a static observer outside a white hole, charged or not | [`hole::closed`], [`hole::binet`], [`hole::hamilton`], [`hole::reference`] |
//! | [`outburst`]: a ball of dust that comes out of a white hole and falls back | table over the viewing angle, checked by `hamilton` |
//! | [`bubble`]: from a bubble's centre, or from outside as it goes by | [`bubble::optics`], [`bubble::hamilton`], [`bubble::meridian`], [`bubble::reference`] |
//! | [`voyage`]: one trip from rest to rest, from both ends and from aboard | [`optics`](voyage::Voyage::optics), [`hamilton`](voyage::Voyage::hamilton) |
//!
//! `grkit-render-gpu` has a sixth, both scenes in WGSL `f32`. Every engine takes the same viewing directions and
//! returns a [`Hit`] per ray, so [`compare`](hit::compare) measures engines against each other before any colour is mixed.
//!
//! Drawing only. Nothing here is certified, and nothing decides an arrival.

// `!(x > 0)` deliberately catches NaN; index loops mirror the components.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::needless_range_loop)]

pub mod bubble;
pub mod camera;
pub mod hit;
pub mod hole;
pub mod hull;
pub mod outburst;
pub mod paint;
pub mod voyage;

pub use hit::{Fate, Hit};
