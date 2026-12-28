//! Laser interferometers: where they stand, how their arms lie, and what they read when a wave goes by.
//!
//! An interferometer compares how long light takes along two arms and back. Its reading is `δL₁/L − δL₂/L`. For arms much shorter than the wave
//! that is `½(u₁ⁱu₁ʲ − u₂ⁱu₂ʲ)hᵢⱼ` at the place where it stands ([`Detector::reads_short`]). [`Detector::reads`] follows the light there and back through the wave,
//!
//! ```text
//!     δL/L = ½ uⁱuʲ · ½ (mean of hᵢⱼ over the way out + mean over the way back),
//! ```
//!
//! which holds for arms of any length (Estabrook and Wahlquist 1975; for LISA Cornish and Larson, CQG 18, 3473 (2001)). The ends are free masses, as mirrors on pendulums are
//! above a few hertz.

use crate::earth::{axes, place};
use crate::wave::{Frame, Wave};
use crate::{dot, length, sub, unit, C, V3};
use std::f64::consts::PI;

/// One interferometer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Detector {
    /// The corner where the arms meet, metres from the middle of the Earth, Earth-fixed.
    pub at: V3,
    /// The directions of the two arms.
    pub arms: [V3; 2],
    /// Their length, m.
    pub length: f64,
}

/// A detector on the ground, in the numbers that its survey gives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Site {
    pub name: &'static str,
    /// Geodetic latitude and longitude (radians, north and east positive), and the height over the ellipsoid, m.
    pub corner: [f64; 3],
    /// For each arm its direction from north through east, and its tilt upwards, radians.
    pub arms: [[f64; 2]; 2],
    pub length: f64,
}
/// Hanford, Livingston, Virgo and KAGRA. The surveys are those in the detectors' own software (LALSuite, `LALDetectors.h`): LIGO-T980044 (Althouse, Jones and Lazzarini) for
/// the two of LIGO, VIR-NOT-CAS-1400-61 for Virgo, and JGW-T1605295 for KAGRA. KAGRA began to observe in 2020, so it saw neither GW150914 nor GW170814.
pub const SITES: [Site; 4] = [
    Site {
        name: "Hanford",
        corner: [0.810_795_263_83, -2.084_056_769_17, 142.554],
        arms: [[5.654_877_24, -6.195e-4], [4.084_080_92, 1.25e-5]],
        length: 4000.0,
    },
    Site {
        name: "Livingston",
        corner: [0.533_423_135_06, -1.584_309_370_78, -6.574],
        arms: [[4.403_177_72, -3.121e-4], [2.832_381_4, -6.107e-4]],
        length: 4000.0,
    },
    Site {
        name: "Virgo",
        corner: [0.761_511_839_84, 0.183_338_052_13, 51.884],
        arms: [[0.339_162_85, 0.0], [5.051_551_83, 0.0]],
        length: 3000.0,
    },
    Site {
        name: "KAGRA",
        corner: [0.635_506_849_7, 2.396_441_015, 414.181],
        arms: [[1.054_113, 0.003_141_4], [-0.516_679_8, -0.003_627_0]],
        length: 3000.0,
    },
];
impl Site {
    pub fn detector(&self) -> Detector {
        let [latitude, longitude, height] = self.corner;
        let [east, north, up] = axes(latitude, longitude);
        Detector {
            at: place(latitude, longitude, height),
            arms: self.arms.map(|[turn, tilt]| {
                let ((s, c), (st, ct)) = (libm::sincos(turn), libm::sincos(tilt));
                core::array::from_fn(|i| ct * (s * east[i] + c * north[i]) + st * up[i])
            }),
            length: self.length,
        }
    }
}

impl Detector {
    /// The antenna pattern `[F₊, F×]`: the reading of short arms is `F₊h₊ + F×h×`. Neither is above 1 for arms at a right angle.
    pub fn pattern(&self, frame: &Frame) -> [f64; 2] {
        let [a, b] = self.arms.map(|u| frame.pair(&u, &u));
        [0.5 * (a[0] - b[0]), 0.5 * (a[1] - b[1])]
    }
    /// The reading at the time `t` of a clock that agrees with those of the free masses, if the arms are much shorter than the wave.
    pub fn reads_short(&self, wave: &Wave, t: f64) -> f64 {
        let ([p, c], h) = (self.pattern(&wave.frame), wave.at(t, &self.at));
        p * h[0] + c * h[1]
    }
    /// The reading at the time `t` at which the light comes back to the corner, for arms of any length.
    pub fn reads(&self, wave: &Wave, t: f64) -> f64 {
        let back = t + wave.early(&self.at);
        let one = |u: &V3| {
            let l = self.length / C;
            let far = back - l + l * dot(&wave.frame.n, u);
            let (out, home) = (
                wave.train.mean(back - 2.0 * l, far),
                wave.train.mean(far, back),
            );
            let [p, c] = wave.frame.pair(u, u);
            0.25 * (p * (out[0] + home[0]) + c * (out[1] + home[1]))
        };
        one(&self.arms[0]) - one(&self.arms[1])
    }
}

/// How much later things happen at `b` than at `a` for a wave from the direction `n`: `n·(a − b)/c`, seconds.
pub fn delay(n: &V3, a: &Detector, b: &Detector) -> f64 {
    dot(n, &sub(&a.at, &b.at)) / C
}
/// How long light takes from one to the other: no delay can be longer.
pub fn apart(a: &Detector, b: &Detector) -> f64 {
    length(&sub(&a.at, &b.at)) / C
}

// --- LISA ---------------------------------------------------------------------------------------------------------------------------

/// The length of LISA's arms, m (the mission that ESA adopted in 2024; LISA Definition Study Report, arXiv:2402.07571).
pub const LISA_ARM: f64 = 2.5e9;
/// How far LISA goes behind the Earth on its orbit, radians: 20°. The plans have been between 10° and 20° behind or ahead of it.
pub const LISA_BEHIND: f64 = 20.0 * PI / 180.0;
/// The tilt of the Earth's axis at J2000, radians (IAU 2006, 84 381.406″).
pub const OBLIQUITY: f64 = 84_381.406 / 3600.0 * PI / 180.0;

/// The three spacecraft of LISA round the Sun, metres, in the frame of the ecliptic: first axis to the spring point, third to the ecliptic's pole.
///
/// `alpha` is the longitude of their middle as seen from the Sun, and `turn` how far the triangle is turned in its plane. Each is on an orbit of its own with an eccentricity of `L/(2√3 AU)`, to first order in it (Cornish and
/// Rubbo, PRD 67, 022001 (2003), eq. A1): the triangle keeps its shape, leans by 60° against the ecliptic and turns once a year.
pub fn lisa_round_the_sun(alpha: f64, turn: f64) -> [V3; 3] {
    let au = srkit_core::units::AU;
    let e = LISA_ARM / (2.0 * libm::sqrt(3.0) * au);
    core::array::from_fn(|k| {
        let beta = 2.0 * PI * k as f64 / 3.0 + turn;
        let ((s, c), (s2, c2), (sb, cb)) = (
            libm::sincos(alpha),
            libm::sincos(2.0 * alpha - beta),
            libm::sincos(beta),
        );
        [
            au * (c + 0.5 * e * (c2 - 3.0 * cb)),
            au * (s + 0.5 * e * (s2 - 3.0 * sb)),
            -libm::sqrt(3.0) * au * e * libm::cos(alpha - beta),
        ]
    })
}
/// LISA as one interferometer with its corner at the first spacecraft, as seen from the Earth when the Earth's own longitude from the Sun is `earth`
/// and the sidereal time `gmst`. Earth-fixed like all others, so that one wave can be put through all of them. LISA has not been launched. The plan is for the middle of the 2030s.
///
/// Everything is held still while a wave goes by. In an hour LISA moves on by 0.04° and the Earth turns by 15°.
pub fn lisa(earth: f64, turn: f64, gmst: f64) -> Detector {
    let au = srkit_core::units::AU;
    let craft = lisa_round_the_sun(earth - LISA_BEHIND, turn);
    let (se, ce) = libm::sincos(earth);
    let (so, co) = libm::sincos(OBLIQUITY);
    let seen = craft.map(|p| {
        let v = [p[0] - au * ce, p[1] - au * se, p[2]];
        let equator = [v[0], co * v[1] - so * v[2], so * v[1] + co * v[2]];
        crate::earth::turned(&equator, gmst)
    });
    Detector {
        at: seen[0],
        arms: [
            unit(&sub(&seen[1], &seen[0])),
            unit(&sub(&seen[2], &seen[0])),
        ],
        length: LISA_ARM,
    }
}
