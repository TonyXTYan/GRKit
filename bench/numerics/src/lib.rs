//! Shared pieces of the numerical-methods comparison. See `README.md`.
#![allow(
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::type_complexity
)]
pub mod ode;
pub mod quad;
pub mod real;
pub mod roots;
pub mod tableaux;
pub mod util;
