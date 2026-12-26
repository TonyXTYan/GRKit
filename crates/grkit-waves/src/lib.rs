//! Weak gravitational waves on their way past the Earth.
//!
//! - [`wave`]: a plane wave with both polarisations, at any place and time, and what it does to free masses.
//! - [`earth`]: places on the Earth, directions in the sky, and how nearly the ground is made of free masses.
//! - [`detector`]: laser interferometers where they stand, with arms of finite length, and LISA on its orbit.
//! - [`noise`]: published noise curves, signal-to-noise ratios, and recordings with noise in them.
//! - [`drawn`]: a hypothetical source: two equal masses, one a mirror image of the other, on any path that is drawn.
//! - [`locate`]: where on the sky a wave came from, by the times at which it arrived and by all that was recorded.
//!
//! Everything is to first order in the strain `h`, some 10⁻²¹ here, so what is left out is of the order of 10⁻⁴².
//!
//! **Units.** Metres and seconds, because the subject is instruments on the Earth. Directions are unit vectors. Unless a function says
//! otherwise they are *Earth-fixed*: the third axis points to the north pole and the first to where the equator meets the meridian of
//! Greenwich.

// `!(x > 0)` deliberately catches NaN.
#![allow(clippy::neg_cmp_op_on_partial_ord)]
#![forbid(unsafe_code)]

pub mod detector;
pub mod drawn;
pub mod earth;
pub mod locate;
pub mod noise;
pub mod wave;

/// The speed of light, m/s.
pub const C: f64 = srkit_core::units::C;
/// Three numbers: a place or a direction.
pub type V3 = [f64; 3];

pub fn dot(a: &V3, b: &V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub fn cross(a: &V3, b: &V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
pub fn sub(a: &V3, b: &V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
/// `a u + b v`.
pub fn mix(a: f64, u: &V3, b: f64, v: &V3) -> V3 {
    core::array::from_fn(|i| a * u[i] + b * v[i])
}
pub fn length(a: &V3) -> f64 {
    libm::sqrt(dot(a, a))
}
/// The direction of `a`; NaN for the zero vector.
pub fn unit(a: &V3) -> V3 {
    let l = length(a);
    a.map(|v| v / l)
}
