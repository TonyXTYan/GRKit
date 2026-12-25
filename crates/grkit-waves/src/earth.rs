//! Places on the Earth, directions in the sky, and the ground.

use crate::V3;
use std::f64::consts::PI;

/// The Earth's mean radius, m (IUGG, `(2a + b)/3` of WGS 84).
pub const RADIUS: f64 = 6_371_008.8;
/// WGS 84: half the equator's width, and the flattening.
pub const WGS84: [f64; 2] = [6_378_137.0, 1.0 / 298.257_223_563];

/// A place by its geodetic latitude and longitude (radians, north and east positive) and height over the ellipsoid of WGS 84 in metres, Earth-fixed, metres.
pub fn place(latitude: f64, longitude: f64, height: f64) -> V3 {
    let [a, f] = WGS84;
    let e2 = f * (2.0 - f);
    let ((s, c), (sl, cl)) = (libm::sincos(latitude), libm::sincos(longitude));
    let n = a / libm::sqrt(1.0 - e2 * s * s);
    [
        (n + height) * c * cl,
        (n + height) * c * sl,
        (n * (1.0 - e2) + height) * s,
    ]
}
/// East, north and up at a geodetic latitude and longitude.
pub fn axes(latitude: f64, longitude: f64) -> [V3; 3] {
    let ((s, c), (sl, cl)) = (libm::sincos(latitude), libm::sincos(longitude));
    [[-sl, cl, 0.0], [-s * cl, -s * sl, c], [c * cl, c * sl, s]]
}
/// The direction of a longitude and latitude on a ball, or of a right ascension and declination in the frame of the stars.
pub fn direction(longitude: f64, latitude: f64) -> V3 {
    let ((s, c), (sl, cl)) = (libm::sincos(latitude), libm::sincos(longitude));
    [c * cl, c * sl, s]
}
/// The reverse of [`direction`]: longitude from −π to π, latitude.
pub fn angles(n: &V3) -> [f64; 2] {
    [
        libm::atan2(n[1], n[0]),
        libm::atan2(n[2], libm::hypot(n[0], n[1])),
    ]
}

/// Greenwich mean sidereal time in radians, 0 to 2π, for a time UT1 as a Julian date in two parts: the right ascension that stands over Greenwich.
///
/// The formula of 1982 (Aoki et al., A&A 105, 359). UTC in place of UT1 is off by less than 0.9 s, 0.004°. A right ascension of J2000 is used with it as it stands, as the
/// detectors' own software does: that leaves out the precession since 2000, 0.2° in 2017, far less than any wave has been located to.
pub fn sidereal(day: f64, part: f64) -> f64 {
    let t = ((day - 2_451_545.0) + part) / 36_525.0;
    // seconds of time; the whole turns of 86 400 s in a century are left out to keep digits
    let turns = 86_400.0 * libm::fmod(libm::fmod(day - 0.5, 1.0) + part, 1.0);
    let s = 24_110.548_41 + 8_640_184.812_866 * t + t * t * (0.093_104 - 6.2e-6 * t) + turns;
    let a = libm::fmod(s * PI / 43_200.0, 2.0 * PI);
    if a < 0.0 {
        a + 2.0 * PI
    } else {
        a
    }
}
/// A direction of the stars' frame (axes to right ascension 0, 6 h and the north pole), seen from the turning Earth, at the sidereal time `gmst`.
pub fn turned(v: &V3, gmst: f64) -> V3 {
    let (s, c) = libm::sincos(gmst);
    [c * v[0] + s * v[1], c * v[1] - s * v[0], v[2]]
}

/// How far the ground lags behind free masses, for each unit of strain: `v/2πf`, metres.
///
/// In TT coordinates an elastic body obeys (Dyson, ApJ 156, 529 (1969))
///
/// ```text
///     ρ ∂²uᵢ/∂t² = ∂ⱼ(σᵢⱼ + μhᵢⱼ),
/// ```
///
/// `u` being how far the matter leaves the place where a free mass would stay. A plane wave is transverse, `∂ⱼhᵢⱼ = 0`, so where the shear modulus `μ` is even there is no force at all, and rock moves as free masses do. A force acts
/// only where `μ` changes. The strongest place is the surface, where the stress `σᵢⱼ + μhᵢⱼ` across it has to vanish. That sends a seismic wave of speed `v = √(μ/ρ)` into the ground, with `∂u/∂z = −h` at the top and so an amplitude of `hv/2πf`.
///
/// Free masses at the Earth's radius `R` move by up to `hR/2`. At 100 Hz the ground, with v = 3.2 km/s, differs from that by 5 m × h, two millionths of it. News of the surface has then gone only 32 m deep. The ground
/// resists as a whole only for waves that last as long as sound takes through the Earth, below some thousandths of a hertz.
pub fn lag(f: f64, v: f64) -> f64 {
    v / (2.0 * PI * f)
}
