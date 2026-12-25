//! The gravitational-wave signal of two black holes that spiral in, merge and ring down: IMRPhenomD. Approximate.
//!
//! IMRPhenomD (Husa et al., PRD 93, 044006 (2016), arXiv:1508.07250; Khan et al., PRD 93, 044007 (2016),
//! arXiv:1508.07253) gives the `(2, ±2)` strain of a quasi-circular binary with spins along the orbital axis, as an
//! amplitude and a phase over frequency, `h̃₂₂(f) = A(f) e^{−iφ(f)}`, in three pieces joined smoothly:
//!
//! - **inspiral** (`Mf < 0.018` in phase, `0.014` in amplitude): the stationary-phase post-Newtonian series
//!   (TaylorF2) to 3.5PN, and four phase and three amplitude terms of higher order that were fitted;
//! - **intermediate** and **merger–ringdown**: short formulas, fitted. The last holds a Lorentzian at the frequency of
//!   the remnant's quasi-normal mode, which here comes from this crate's own [`KerrQnm`] at the remnant's
//!   mass and spin.
//!
//! The fits were made to 19 waveforms: post-Newtonian and effective-one-body inspirals joined to numerical relativity
//! (SXS and BAM), mass ratios to 18, spins to 0.85, and to 0.98 for equal masses. [`COEFFICIENTS`] is the paper's table V,
//! to the six digits printed there. Against the authors' own code that leaves up to 0.07 rad of phase and 0.1% of amplitude
//! (`tests/phenom.rs`), as much as rounding the sixth digit at random does.
//!
//! [`PhenomD::signal`] turns that into time by a Fourier transform. Time is retarded time in units of the binary's
//! mass at infinite separation, and 0 is where `|h₂₂|` is greatest. The remnant's mass and spin are the fits of Husa et
//! al. 2016, eqs. 3.6 and 3.8, as in [`crate::sxs::husa_2016`].
//!
//! Only `(2, ±2)` is modelled: over the last eight rounds it carries 98 to 99% of the energy for equal masses and
//! three quarters for a mass ratio of 10 (`tools/sxs/compare_phenom.py`). Eccentric orbits and spins that make the orbit precess are outside of it.

use crate::method::{Evaluation, Kind, Method, MethodInfo, Validity};
use crate::qnm::KerrQnm;
use crate::sxs::husa_2016;
use core::f64::consts::PI;

const EULER_GAMMA: f64 = 0.577_215_664_901_532_9;

/// Table V of Khan et al. 2016: for each of ρ₁₋₃, v₂, γ₁₋₃, σ₁₋₄, β₁₋₃ and α₁₋₅ the eleven numbers λ₀₀, λ₁₀, λ₀₁, λ₁₁, λ₂₁,
/// λ₀₂, λ₁₂, λ₂₂, λ₀₃, λ₁₃, λ₂₃ of eq. 31.
#[rustfmt::skip]
pub const COEFFICIENTS: [[f64; 11]; 19] = [
    // rho1
    [3931.9, -17_395.8, 3132.38, 343_966.0, -1.216_26e6, -70_698.0, 1.383_91e6, -3.966_28e6, -60_017.5, 803_515.0, -2.091_71e6],
    // rho2
    [-40_105.5, 112_253.0, 23_561.7, -3.476_18e6, 1.137_59e7, 754_313.0, -1.308_48e7, 3.644_46e7, 596_227.0, -7.427_79e6, 1.892_9e7],
    // rho3
    [83_208.4, -191_238.0, -210_916.0, 8.717_98e6, -2.691_49e7, -1.988_98e6, 3.088_8e7, -8.390_87e7, -1.453_5e6, 1.706_35e7, -4.274_87e7],
    // v2
    [0.814_984, 2.574_76, 1.161_02, -2.362_78, 6.771_04, 0.757_078, -2.725_69, 7.114_04, 0.176_693, -0.797_869, 2.116_24],
    // gamma1
    [0.006_927_4, 0.030_204_7, 0.006_308_02, -0.120_741, 0.262_716, 0.003_415_18, -0.107_793, 0.270_99, 0.000_737_419, -0.027_496_2, 0.073_315_1],
    // gamma2
    [1.010_34, 0.000_899_312, 0.283_949, -4.049_75, 13.207_8, 0.103_963, -7.025_06, 24.784_9, 0.030_932, -2.692_4, 9.609_37],
    // gamma3
    [1.308_16, -0.005_537_73, -0.067_829_2, -0.668_983, 3.403_15, -0.052_965_8, -0.992_379, 4.820_68, -0.006_134_14, -0.384_293, 1.756_18],
    // sigma1
    [2096.55, 1463.75, 1312.55, 18_307.3, -43_534.1, -833.289, 32_047.3, -108_609.0, 452.251, 8353.44, -44_531.3],
    // sigma2
    [-10_114.1, -44_631.0, -6541.31, -266_959.0, 686_328.0, 3405.64, -437_508.0, 1.631_82e6, -7462.65, -114_585.0, 674_402.0],
    // sigma3
    [22_933.7, 230_960.0, 14_961.1, 1.194_02e6, -3.104_22e6, -3038.17, 1.872_03e6, -7.309_15e6, 42_738.2, 467_502.0, -3.064_85e6],
    // sigma4
    [-14_621.7, -377_813.0, -9608.68, -1.710_89e6, 4.332_92e6, -22_366.7, -2.501_97e6, 1.027_45e7, -85_360.3, -570_025.0, 4.396_84e6],
    // beta1
    [97.897_5, -42.659_7, 153.484, -1417.06, 2752.86, 138.741, -1433.66, 2857.74, 41.025_1, -423.681, 850.359],
    // beta2
    [-3.282_7, -9.051_38, -12.415_4, 55.471_6, -106.051, -11.953, 76.807, -155.332, -3.412_93, 25.572_4, -54.408],
    // beta3
    [-2.515_64e-5, 1.975_03e-5, -1.837_07e-5, 2.188_63e-5, 8.250_24e-5, 7.157_37e-6, -5.578e-5, 1.914_21e-4, 5.447_17e-6, -3.220_61e-5, 7.974_02e-5],
    // alpha1
    [43.315_1, 638.633, -32.857_7, 2415.89, -5766.88, -61.854_6, 2953.97, -8986.29, -21.571_4, 981.216, -3239.57],
    // alpha2
    [-0.070_202_1, -0.162_698, -0.187_251, 1.138_31, -2.833_42, -0.171_38, 1.719_75, -4.539_72, -0.049_983_4, 0.606_207, -1.682_77],
    // alpha3
    [9.598_81, -397.054, 16.202_1, -1574.83, 3600.34, 27.092_4, -1786.48, 5152.92, 11.175_7, -577.8, 1808.73],
    // alpha4
    [-0.029_894_9, 1.402_21, -0.073_560_5, 0.833_701, 0.224_001, -0.055_202_9, 0.566_719, 0.718_693, -0.015_507_4, 0.157_503, 0.210_768],
    // alpha5
    [0.997_441, -0.007_884_45, -0.059_046_9, 1.395_87, -4.516_63, -0.055_853_4, 1.751_66, -5.990_21, -0.017_945_3, 0.596_51, -2.060_89],
];

/// Phase: from the inspiral to the intermediate piece, `Mf`.
const JOIN_PHASE: f64 = 0.018;
/// Amplitude: the same.
const JOIN_AMPLITUDE: f64 = 0.014;
/// Nothing is left of the signal above this `Mf`.
const TOP: f64 = 0.35;
/// How long after the peak the remnant's lowest mode takes over in [`PhenomD::signal`], in M.
pub const RINGS_FROM: f64 = 40.0;

/// The transform holds at least so many rounds, however few are asked for: a later beginning leaks into the ringdown.
const LEAST: f64 = 20.0;

/// The model for one binary. Its total mass is 1.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PhenomD {
    /// Mass of the heavier hole, 1/2 to 1.
    pub m1: f64,
    /// Mass of the lighter one.
    pub m2: f64,
    /// Dimensionless spin of the heavier hole along the orbital axis.
    pub chi1: f64,
    /// Of the lighter one.
    pub chi2: f64,
    /// Mass of the remnant.
    pub mass: f64,
    /// Dimensionless spin of the remnant along the orbital axis; negative if it turns against the orbit.
    pub chi: f64,
    /// The remnant's (2, 2, 0) quasi-normal frequency in units of 1/M: angular frequency, and rate of decay.
    pub mode: [f64; 2],
    eta: f64,
    c: [f64; 19],
    phi: [f64; 8],
    amp: [f64; 7],
    peak: f64,
    delta: [f64; 5],
    beta: [f64; 2],
    alpha: [f64; 2],
}

/// The signal over time, evenly sampled; see [`PhenomD::signal`].
#[derive(Clone, Debug, PartialEq)]
pub struct Signal {
    /// Time of the first sample, M. The peak of `|h₂₂|` is at 0.
    pub from: f64,
    /// From one sample to the next, M.
    pub step: f64,
    /// `r |h₂₂|/M`.
    pub amp: Vec<f64>,
    /// `ψ = −arg h₂₂`, unwrapped, growing: about twice the orbit's angle.
    pub psi: Vec<f64>,
    /// `Mω₂₂ = ψ̇`.
    pub omega: Vec<f64>,
    /// `dE/dt` in the (2, ±2) modes, `|ḣ₂₂|²/8π` (units c⁵/G).
    pub power: Vec<f64>,
}

impl PhenomD {
    /// `ratio` = m₁/m₂ ≥ 1. `None` where the model does not hold, see [`Method::info`], or for a remnant without a known mode.
    pub fn new(ratio: f64, chi1: f64, chi2: f64) -> Option<PhenomD> {
        if !valid(ratio, chi1, chi2) {
            return None;
        }
        let m2 = 1.0 / (1.0 + ratio);
        let m1 = ratio * m2;
        let eta = m1 * m2;
        let delta = m1 - m2;
        let (cs, ca) = (0.5 * (chi1 + chi2), 0.5 * (chi1 - chi2));
        // eq. 31: polynomials in η and χ_PN − 1
        let x = m1 * chi1 + m2 * chi2 - 38.0 * eta / 113.0 * (chi1 + chi2) - 1.0;
        let c = COEFFICIENTS.map(|l| {
            let q = |k: usize| l[k] + eta * (l[k + 1] + eta * l[k + 2]);
            l[0] + eta * l[1] + x * (q(2) + x * (q(5) + x * q(8)))
        });
        let (chi, radiated) = husa_2016(m1, m2, chi1, chi2);
        let mass = 1.0 - radiated;
        let turns = KerrQnm {
            l: 2,
            m: if chi < 0.0 { -2 } else { 2 },
            n: 0,
        }
        .at(chi.abs())?;
        let mode = [turns.omega[0].abs() / mass, -turns.omega[1] / mass];
        let mut it = PhenomD {
            m1,
            m2,
            chi1,
            chi2,
            mass,
            chi,
            mode,
            eta,
            c,
            phi: phase_series(eta, delta, cs, ca),
            amp: amplitude_series(eta, delta, cs, ca),
            peak: 0.0,
            delta: [0.0; 5],
            beta: [0.0; 2],
            alpha: [0.0; 2],
        };
        it.join();
        Some(it)
    }

    /// Frequency and damping of the remnant's mode as eqs. 12 and 19 use them.
    fn ring(&self) -> (f64, f64) {
        (self.mode[0] / (2.0 * PI), self.mode[1] / (2.0 * PI))
    }

    /// Fixes what continuity asks for: the peak of the amplitude and the quartic up to it, and the constants of the phase.
    fn join(&mut self) {
        let (ring, damp) = self.ring();
        let (g2, w) = (self.c[5], self.c[6] * damp);
        self.peak = if g2 > 1.0 {
            fabs(ring - w / g2)
        } else {
            fabs(ring + w * (libm::sqrt(1.0 - g2 * g2) - 1.0) / g2)
        };
        let (f1, f3) = (JOIN_AMPLITUDE, self.peak);
        let f2 = 0.5 * (f1 + f3);
        let ((v1, d1), (v3, d3)) = (self.amplitude_inspiral(f1), self.amplitude_ringdown(f3));
        let (row, slope) = (
            |f: f64| [1.0, f, f * f, f * f * f, f * f * f * f],
            |f: f64| [0.0, 1.0, 2.0 * f, 3.0 * f * f, 4.0 * f * f * f],
        );
        self.delta = solve(
            [row(f1), row(f2), row(f3), slope(f1), slope(f3)],
            [v1, self.c[3], v3, d1, d3],
        );
        let (p1, p2) = (JOIN_PHASE, 0.5 * ring);
        let ((v, d), (u, e)) = (self.phase_inspiral(p1), self.phase_intermediate(p1));
        self.beta = [v - u - (d - e) * p1, d - e];
        let ((v, d), (u, e)) = (self.phase_intermediate(p2), self.phase_ringdown(p2));
        self.alpha = [v - u - (d - e) * p2, d - e];
    }

    // Each piece with its derivative. Amplitudes are over A₀ = √(2η/3π^{1/3}) f^{−7/6}.
    fn amplitude_inspiral(&self, f: f64) -> (f64, f64) {
        let u = libm::cbrt(PI * f);
        let g = libm::cbrt(f);
        let (mut v, mut d) = (0.0, 0.0);
        for k in (0..7).rev() {
            d = d * u + v;
            v = v * u + self.amp[k];
        }
        d *= u / (3.0 * f);
        for (k, rho) in self.c[..3].iter().enumerate() {
            let p = (7 + k) as f64 / 3.0;
            let term = rho * f * f * g.powi(1 + k as i32);
            v += term;
            d += p * term / f;
        }
        (v, d)
    }
    fn amplitude_ringdown(&self, f: f64) -> (f64, f64) {
        let (ring, damp) = self.ring();
        let [g1, g2, g3] = [self.c[4], self.c[5], self.c[6]];
        let (w, y) = (g3 * damp, f - ring);
        let v = g1 * w / (y * y + w * w) * libm::exp(-g2 * y / w);
        (v, -v * (2.0 * y / (y * y + w * w) + g2 / w))
    }
    fn phase_inspiral(&self, f: f64) -> (f64, f64) {
        let v = libm::cbrt(PI * f);
        let l = libm::log(v);
        let k = 3.0 / (128.0 * self.eta);
        let (mut s, mut d) = (0.0, 0.0);
        for (i, p) in self.phi.iter().enumerate() {
            let n = i as i32 - 5;
            // φ₅ goes with 1 + 3 ln v, and φ₆ has −(6848/21) ln v besides
            let (q, dq) = match i {
                5 => (p * (1.0 + 3.0 * l), 3.0 * p),
                6 => (p - 6848.0 / 21.0 * l, -6848.0 / 21.0),
                _ => (*p, 0.0),
            };
            s += q * v.powi(n);
            d += (n as f64 * q + dq) * v.powi(n);
        }
        let g = libm::cbrt(f);
        let [s1, s2, s3, s4] = [self.c[7], self.c[8], self.c[9], self.c[10]];
        (
            -0.25 * PI
                + k * s
                + f * (s1 + g * (0.75 * s2 + g * (0.6 * s3 + 0.5 * g * s4))) / self.eta,
            k * d / (3.0 * f) + (s1 + g * (s2 + g * (s3 + g * s4))) / self.eta,
        )
    }
    fn phase_intermediate(&self, f: f64) -> (f64, f64) {
        let [b1, b2, b3] = [self.c[11], self.c[12], self.c[13]];
        let f3 = f * f * f;
        (
            (b1 * f + b2 * libm::log(f) - b3 / (3.0 * f3)) / self.eta
                + self.beta[0]
                + self.beta[1] * f,
            (b1 + b2 / f + b3 / (f3 * f)) / self.eta + self.beta[1],
        )
    }
    fn phase_ringdown(&self, f: f64) -> (f64, f64) {
        let (ring, damp) = self.ring();
        let [a1, a2, a3, a4, a5] = [self.c[14], self.c[15], self.c[16], self.c[17], self.c[18]];
        let y = (f - a5 * ring) / damp;
        let root = libm::sqrt(libm::sqrt(f));
        (
            (a1 * f - a2 / f + 4.0 / 3.0 * a3 * root * root * root + a4 * libm::atan(y)) / self.eta
                + self.alpha[0]
                + self.alpha[1] * f,
            (a1 + a2 / (f * f) + a3 / root + a4 / (damp * (1.0 + y * y))) / self.eta
                + self.alpha[1],
        )
    }

    /// `|h̃₂₂|` (units M²/r) and `φ` at the frequency `f` (units 1/M), and `dφ/df`, with `h̃₂₂ = |h̃₂₂| e^{−iφ}`. The phase's
    /// constant and slope are free: they shift the angle and the time. NaN unless `f > 0`.
    pub fn spectrum(&self, f: f64) -> [f64; 3] {
        if !(f > 0.0) {
            return [f64::NAN; 3];
        }
        let v = if f < JOIN_AMPLITUDE {
            self.amplitude_inspiral(f).0
        } else if f < self.peak {
            self.delta.iter().rev().fold(0.0, |s, d| s * f + d)
        } else {
            self.amplitude_ringdown(f).0
        };
        let (p, d) = if f < JOIN_PHASE {
            self.phase_inspiral(f)
        } else if f < 0.5 * self.ring().0 {
            self.phase_intermediate(f)
        } else {
            self.phase_ringdown(f)
        };
        [newtonian(self.eta, f) * v, p, d]
    }

    /// The signal from at least `orbits` rounds before its peak until `after` M after it.
    ///
    /// By the inverse Fourier transform of [`spectrum`](PhenomD::spectrum), one sample every M, faded in below the first
    /// frequency that is asked for by the Planck window of Khan et al., appendix A. From [`RINGS_FROM`] on the
    /// remnant's lowest mode goes on alone, because so late the transform's rounding and window begin to show.
    pub fn signal(&self, orbits: f64, after: f64) -> Signal {
        // to leading order the rounds left at x = (πf)^{2/3} are x^{−5/2}/64πη; the margin covers the higher orders
        let x = libm::pow(
            64.0 * PI * self.eta * (1.35 * orbits.max(LEAST) + 1.5),
            -0.4,
        );
        let low = x * libm::sqrt(x) / PI;
        let (from, to) = (0.7 * low, low);
        let time = |f: f64| self.spectrum(f)[2] / (2.0 * PI);
        let peak = time(self.peak);
        let needs = peak - time(from) + 600.0;
        let n = ((1.5 * needs) as usize).next_power_of_two();
        // Time 0 of the transform is `lead` before the peak.
        let lead = n as f64 - 300.0;
        let (mut h, mut dh) = (vec![[0.0; 2]; n], vec![[0.0; 2]; n]);
        let step = 1.0 / n as f64;
        for k in 1..n {
            let f = k as f64 * step;
            if f <= from {
                continue;
            }
            if f > TOP {
                break;
            }
            let [a, p, _] = self.spectrum(f);
            let fade = if f >= to {
                1.0
            } else {
                let w = to - from;
                1.0 / (libm::exp(w / (f - from) + w / (f - to)) + 1.0)
            };
            // h̃(f) e^{2πift} with h* in place of h, so that ψ = −arg h₂₂ grows with the positive frequencies
            let q = 2.0 * PI * f * (peak - lead) - p;
            let (s, c) = libm::sincos(q);
            let a = a * fade * step;
            h[k] = [a * c, a * s];
            let w = 2.0 * PI * f;
            dh[k] = [-w * a * s, w * a * c];
        }
        fourier(&mut h);
        fourier(&mut dh);

        // where |h| is greatest, between samples by the parabola through three
        let size = |z: &[f64; 2]| libm::hypot(z[0], z[1]);
        let near = lead as usize;
        let window = near.saturating_sub(120)..(near + 120).min(n);
        let top = window.fold(near, |b, k| if size(&h[k]) > size(&h[b]) { k } else { b });
        let (a, b, c) = (size(&h[top - 1]), size(&h[top]), size(&h[top + 1]));
        let zero = top as f64 + 0.5 * (a - c) / (a - 2.0 * b + c);

        let end = ((zero + after).ceil() as usize + 2).max(top + 2);
        let last = ((zero + RINGS_FROM) as usize).min(n - 1);
        let mut out = Signal {
            from: 0.0,
            step: 1.0,
            amp: vec![],
            psi: vec![],
            omega: vec![],
            power: vec![],
        };
        // backwards from the peak until there are enough rounds, then forwards
        let rate = |k: usize| {
            let (z, d) = (h[k], dh[k]);
            (d[1] * z[0] - d[0] * z[1]) / (z[0] * z[0] + z[1] * z[1])
        };
        let mut first = top;
        let mut turned = 0.0;
        while first > 1 && turned < 4.0 * PI * orbits {
            turned += 0.5 * (rate(first) + rate(first - 1));
            first -= 1;
        }
        out.from = first as f64 - zero;
        let mut psi = libm::atan2(h[first][1], h[first][0]);
        for k in first..=last {
            if k > first {
                let guess = psi + 0.5 * (rate(k) + rate(k - 1));
                let p = libm::atan2(h[k][1], h[k][0]);
                psi = p + 2.0 * PI * libm::round((guess - p) / (2.0 * PI));
            }
            out.amp.push(size(&h[k]));
            out.psi.push(psi);
            out.omega.push(rate(k));
            let v = size(&dh[k]);
            out.power.push(v * v / (8.0 * PI));
        }
        let [w, fade] = self.mode;
        let (a, r) = (size(&h[last]), rate(last));
        for k in last + 1..end {
            // the frequency settles over a few M, so that nothing jumps
            let s = (k - last) as f64;
            let settle = libm::exp(-0.2 * s);
            let rate = w + (r - w) * settle;
            let a = a * libm::exp(-fade * s);
            out.amp.push(a);
            out.psi.push(psi + w * s + (r - w) * (1.0 - settle) / 0.2);
            out.omega.push(rate);
            out.power
                .push(a * a * (rate * rate + fade * fade) / (8.0 * PI));
        }
        out
    }
}

fn fabs(x: f64) -> f64 {
    libm::fabs(x)
}

/// `A₀`, eq. 21.
fn newtonian(eta: f64, f: f64) -> f64 {
    libm::sqrt(2.0 * eta / (3.0 * libm::cbrt(PI))) * libm::pow(f, -7.0 / 6.0)
}

/// Largest mass ratio, and spins, that the fits were made for.
pub const RATIO: f64 = 18.0;
/// See [`RATIO`]. For equal masses the fits reach 0.98, which is not used here.
pub const SPIN: f64 = 0.85;

fn valid(ratio: f64, chi1: f64, chi2: f64) -> bool {
    (1.0..=RATIO).contains(&ratio) && chi1.abs() <= SPIN && chi2.abs() <= SPIN
}

impl PhenomD {
    /// Whether the model holds for a binary. The error is the largest mismatch against numerical relativity that its authors
    /// found inside the calibrated region, 1%.
    pub fn validity(ratio: f64, chi1: f64, chi2: f64) -> Validity {
        if valid(ratio, chi1, chi2) {
            Validity::Inside {
                predicted_error: 0.01,
            }
        } else {
            Validity::Outside {
                reason: "outside the mass ratios and spins that IMRPhenomD was fitted to",
            }
        }
    }
}

/// φ₀ … φ₇ of TaylorF2, Khan et al. eq. B6 to B13, without the logarithms of φ₅ and φ₆ (that of 64 is in φ₆).
fn phase_series(eta: f64, delta: f64, cs: f64, ca: f64) -> [f64; 8] {
    let (e2, e3, p2) = (eta * eta, eta * eta * eta, PI * PI);
    [
        1.0,
        0.0,
        3715.0 / 756.0 + 55.0 * eta / 9.0,
        -16.0 * PI + 113.0 * delta * ca / 3.0 + (113.0 - 76.0 * eta) / 3.0 * cs,
        15293365.0 / 508032.0
            + 27145.0 * eta / 504.0
            + 3085.0 * e2 / 72.0
            + (200.0 * eta - 405.0 / 8.0) * ca * ca
            - 405.0 / 4.0 * delta * ca * cs
            + (2.5 * eta - 405.0 / 8.0) * cs * cs,
        38645.0 * PI / 756.0
            - 65.0 * PI * eta / 9.0
            - delta * (732985.0 / 2268.0 + 140.0 * eta / 9.0) * ca
            + (-732985.0 / 2268.0 + 24260.0 * eta / 81.0 + 340.0 * e2 / 9.0) * cs,
        11583231236531.0 / 4694215680.0 - 6848.0 * EULER_GAMMA / 21.0 - 640.0 * p2 / 3.0
            + (-15737765635.0 / 3048192.0 + 2255.0 * p2 / 12.0) * eta
            + 76055.0 * e2 / 1728.0
            - 127825.0 * e3 / 1296.0
            - 6848.0 / 63.0 * libm::log(64.0)
            + 2270.0 / 3.0 * PI * delta * ca
            + PI * (2270.0 / 3.0 - 520.0 * eta) * cs,
        77096675.0 * PI / 254016.0 + 378515.0 * PI * eta / 1512.0 - 74045.0 * PI * e2 / 756.0
            + delta
                * (-25150083775.0 / 3048192.0 + 26804935.0 * eta / 6048.0 - 1985.0 * e2 / 48.0)
                * ca
            + (-25150083775.0 / 3048192.0 + 10566655595.0 * eta / 762048.0
                - 1042165.0 * e2 / 3024.0
                + 5345.0 * e3 / 36.0)
                * cs,
    ]
}

/// 𝒜₀ … 𝒜₆, Khan et al. eq. B14 to B20.
fn amplitude_series(eta: f64, delta: f64, cs: f64, ca: f64) -> [f64; 7] {
    let (e2, e3, p2) = (eta * eta, eta * eta * eta, PI * PI);
    [
        1.0,
        0.0,
        -323.0 / 224.0 + 451.0 * eta / 168.0,
        27.0 * delta * ca / 8.0 + (27.0 / 8.0 - 11.0 * eta / 6.0) * cs,
        -27312085.0 / 8128512.0 - 1975055.0 * eta / 338688.0
            + 105271.0 * e2 / 24192.0
            + (8.0 * eta - 81.0 / 32.0) * ca * ca
            - 81.0 / 16.0 * delta * ca * cs
            + (17.0 * eta / 8.0 - 81.0 / 32.0) * cs * cs,
        -85.0 * PI / 64.0
            + 85.0 * PI * eta / 16.0
            + delta * (285197.0 / 16128.0 - 1579.0 * eta / 4032.0) * ca
            + (285197.0 / 16128.0 - 15317.0 * eta / 672.0 - 2227.0 * e2 / 1008.0) * cs,
        -177520268561.0 / 8583708672.0 + (545384828789.0 / 5007163392.0 - 205.0 * p2 / 48.0) * eta
            - 3248849057.0 * e2 / 178827264.0
            + 34473079.0 * e3 / 6386688.0
            + (1614569.0 / 64512.0 - 1873643.0 * eta / 16128.0 + 2167.0 * e2 / 42.0) * ca * ca
            + PI * (31.0 / 12.0 - 7.0 * eta / 3.0) * cs
            + (1614569.0 / 64512.0 - 61391.0 * eta / 1344.0 + 57451.0 * e2 / 4032.0) * cs * cs
            + delta
                * ca
                * (31.0 * PI / 12.0 + (1614569.0 / 32256.0 - 165961.0 * eta / 2688.0) * cs),
    ]
}

/// Five linear equations by elimination, the largest pivot first.
fn solve(mut a: [[f64; 5]; 5], mut b: [f64; 5]) -> [f64; 5] {
    for i in 0..5 {
        let p = (i..5).fold(i, |p, r| if fabs(a[r][i]) > fabs(a[p][i]) { r } else { p });
        a.swap(i, p);
        b.swap(i, p);
        for r in i + 1..5 {
            let q = a[r][i] / a[i][i];
            for k in i..5 {
                a[r][k] -= q * a[i][k];
            }
            b[r] -= q * b[i];
        }
    }
    for i in (0..5).rev() {
        for k in i + 1..5 {
            b[i] -= a[i][k] * b[k];
        }
        b[i] /= a[i][i];
    }
    b
}

/// `Σ_k z_k e^{+2πijk/n}` in place, for a power of two.
fn fourier(z: &mut [[f64; 2]]) {
    let n = z.len();
    debug_assert!(n.is_power_of_two());
    let mut j = 0;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j |= bit;
        if i < j {
            z.swap(i, j);
        }
    }
    let turns: Vec<[f64; 2]> = (0..n / 2)
        .map(|k| {
            let (s, c) = libm::sincos(2.0 * PI * k as f64 / n as f64);
            [c, s]
        })
        .collect();
    let mut half = 1;
    while half < n {
        let every = n / (2 * half);
        for block in z.chunks_exact_mut(2 * half) {
            let (low, high) = block.split_at_mut(half);
            for (k, (a, b)) in low.iter_mut().zip(high).enumerate() {
                let [c, s] = turns[k * every];
                let t = [b[0] * c - b[1] * s, b[0] * s + b[1] * c];
                *b = [a[0] - t[0], a[1] - t[1]];
                *a = [a[0] + t[0], a[1] + t[1]];
            }
        }
        half *= 2;
    }
}

impl Method for PhenomD {
    fn info(&self) -> MethodInfo {
        MethodInfo {
            id: "imr-phenom-d",
            name: "Inspiral, merger and ringdown signal, IMRPhenomD",
            kind: Kind::Approximate,
            model: "(2, ±2) modes of a quasi-circular binary, spins along the orbital axis; TaylorF2 to 3.5PN and terms fitted to numerical relativity",
            evaluation: Evaluation::ClosedForm,
            domain: "mass ratio 1 to 18, spins −0.85 to 0.85",
            error: "mismatch below 1% inside the domain (Khan et al. 2016); measured against twelve SXS runs in docs/labs.md",
            reference: "Khan et al. 2016 (arXiv:1508.07253); Husa et al. 2016 (arXiv:1508.07250)",
            params: vec![
                ("m1", self.m1),
                ("m2", self.m2),
                ("chi1", self.chi1),
                ("chi2", self.chi2),
            ],
            source: None,
        }
    }
}
