//! # grkit-render
//!
//! The first-person lensing shots of the demo (`tools/lensfan-render.mjs`, `lensorbit-render.mjs`,
//! `lensslingshot-render.mjs`) rendered on the CPU in Rust, multithreaded with rayon. See the crate README for the
//! method, the checks against the Node renders and the timings.

#![forbid(unsafe_code)]

pub mod check;
pub mod exact;
pub mod fan;
pub mod grid;
pub mod js;
pub mod json;
pub mod kerr;
pub mod merger;
pub mod merger_map;
pub mod method;
pub mod optics;
pub mod orbit;
pub mod shift;
pub mod sling;
pub mod table;
