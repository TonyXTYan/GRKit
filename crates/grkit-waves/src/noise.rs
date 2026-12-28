//! What the detectors hear without a wave, and how far a wave stands out of it.
//!
//! The curves are published formulas for the strain noise of each detector as it was *planned* to be at its best. They are `√S(f)` in 1/√Hz, one-sided. On the day of a real event the
//! detectors were two to three times worse, and [`Curve`] takes a factor for that.

use crate::detector::LISA_ARM;
use crate::C;
use std::f64::consts::PI;

/// Below this frequency the ground's own shaking drowns everything, and a detector on the Earth is taken to be deaf. Hz.
pub const DEAF: f64 = 10.0;

/// Whose noise it is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Curve {
    /// Advanced LIGO as planned ("zero-detuned, high power"): the fit of Ajith, PRD 84, 084037 (2011), arXiv:1107.1267. Within 10% of the design from 20 to 1000 Hz, and 24% too quiet at 10 Hz.
    Ligo,
    /// Advanced Virgo as planned: Manzotti and Dietz, arXiv:1202.4031, eq. 6.
    Virgo,
    /// KAGRA as planned: the same, eq. 5.
    Kagra,
    /// LISA, one pair of arms: Robson, Cornish and Liu, CQG 36, 105011 (2019), arXiv:1803.01944, eq. 10 to 12. The hum of the Galaxy's white dwarfs is left out.
    Lisa,
}
impl Curve {
    /// `√S(f)`, 1/√Hz. Infinite below [`DEAF`] for the detectors on the ground.
    pub fn amplitude(self, f: f64) -> f64 {
        if !(f > 0.0) || (self != Curve::Lisa && f < DEAF) {
            return f64::INFINITY;
        }
        let sum = |x: f64, terms: &[[f64; 4]; 4]| {
            terms
                .iter()
                .map(|[a, b, c, d]| a * libm::exp(b + x * (c + x * d)))
                .sum::<f64>()
        };
        match self {
            Curve::Ligo => {
                let x = f / 245.4;
                let q = libm::pow(x, 0.75);
                1e-24
                    * libm::sqrt(
                        0.0152 / (x * x * x * x) + 0.2935 * q * q * q + 2.7951 * q * q - 6.5080 * q
                            + 17.7622,
                    )
            }
            Curve::Virgo => {
                1.259e-24
                    * sum(
                        libm::log(f / 300.0),
                        &[
                            [0.07, -0.142, -1.437, 0.407],
                            [3.10, -0.466, -1.043, -0.548],
                            [0.40, -0.304, 2.896, -0.293],
                            [0.09, 1.466, 3.722, -0.984],
                        ],
                    )
            }
            Curve::Kagra => {
                6.499e-25
                    * sum(
                        libm::log(f / 100.0),
                        &[
                            [9.72e-9, -1.43, -9.88, -0.23],
                            [1.17, 0.14, -3.10, -0.26],
                            [1.70, 0.14, 1.09, -0.013],
                            [1.25, 0.071, 2.83, -4.91],
                        ],
                    )
            }
            Curve::Lisa => {
                let p = |v: f64| v * v;
                let oms = p(1.5e-11) * (1.0 + p(p(2e-3 / f)));
                let acc = p(3e-15) * (1.0 + p(0.4e-3 / f)) * (1.0 + p(p(f / 8e-3)));
                let c = libm::cos(2.0 * PI * f * LISA_ARM / C);
                libm::sqrt(oms + 2.0 * (1.0 + c * c) * acc / p(p(2.0 * PI * f))) / LISA_ARM
            }
        }
    }
}

/// `z_k = Σ_j z_j e^{sign·2πi jk/n}` in place, for a power of two.
pub fn fourier(z: &mut [[f64; 2]], sign: f64) {
    let n = z.len();
    assert!(n.is_power_of_two());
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
            let (s, c) = libm::sincos(sign * 2.0 * PI * k as f64 / n as f64);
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

/// Random numbers that are the same for the same seed on every machine: PCG32 (O'Neill 2014), and from it the normal distribution by Box and Muller's rule.
#[derive(Clone, Debug)]
pub struct Dice(u64);
impl Dice {
    pub fn new(seed: u32) -> Dice {
        let mut d =
            Dice(0x853c_49e6_748f_ea9b ^ (u64::from(seed)).wrapping_mul(0x9e37_79b9_7f4a_7c15));
        d.next();
        d
    }
    fn next(&mut self) -> u32 {
        let s = self.0;
        self.0 = s
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(0xda3e_39cb_94b9_5bdb);
        let x = (((s >> 18) ^ s) >> 27) as u32;
        x.rotate_right((s >> 59) as u32)
    }
    /// Evenly between 0 and 1, both left out.
    pub fn even(&mut self) -> f64 {
        (f64::from(self.next()) + 0.5) / 4_294_967_296.0
    }
    /// Two independent numbers of mean 0 and spread 1.
    pub fn normal(&mut self) -> [f64; 2] {
        let r = libm::sqrt(-2.0 * libm::log(self.even()));
        let (s, c) = libm::sincos(2.0 * PI * self.even());
        [r * c, r * s]
    }
}

/// What a detector's recording holds of a signal, frequency by frequency and in units of the noise.
///
/// The recording is `n` samples (a power of two), `step` seconds apart. Bin `k` is the frequency `k/(n·step)`. With `h̃` the Fourier integral of the
/// signal, `x_k = 2 h̃(f_k) √(Δf/S(f_k))`, so that the noise adds a number of spread 1 to its real and to its imaginary part, and `Σ|x_k|²` is the square of the
/// signal-to-noise ratio of a matched filter, `ρ² = 4 ∫ |h̃|²/S df`.
#[derive(Clone, Debug, PartialEq)]
pub struct Heard {
    pub step: f64,
    /// From bin 0 to the one below the highest frequency that the samples hold.
    pub x: Vec<[f64; 2]>,
    /// `2√(Δf/S)`, by which `h̃` was multiplied: 0 where the detector is deaf.
    pub weight: Vec<f64>,
}
impl Heard {
    /// Takes in a signal. `worse` multiplies the curve: 1 is the plan, 2 twice as noisy.
    pub fn new(h: &[f64], step: f64, curve: Curve, worse: f64) -> Heard {
        let n = h.len();
        let mut z: Vec<[f64; 2]> = h.iter().map(|&v| [v * step, 0.0]).collect();
        fourier(&mut z, -1.0);
        let df = 1.0 / (n as f64 * step);
        let weight: Vec<f64> = (0..n / 2)
            .map(|k| 2.0 * libm::sqrt(df) / (worse * curve.amplitude(k as f64 * df)))
            .collect();
        let x = z
            .iter()
            .zip(&weight)
            .map(|(z, w)| [z[0] * w, z[1] * w])
            .collect();
        Heard { step, x, weight }
    }
    pub fn bin(&self) -> f64 {
        1.0 / (2.0 * self.x.len() as f64 * self.step)
    }
    /// The signal-to-noise ratio of what is in it, if it is a signal alone.
    pub fn ratio(&self) -> f64 {
        libm::sqrt(self.x.iter().map(|x| x[0] * x[0] + x[1] * x[1]).sum())
    }
    /// The mean frequency of the signal and the spread about it, weighted as the detector hears them. Hz.
    pub fn band(&self) -> [f64; 2] {
        let (mut a, mut b, mut c) = (0.0, 0.0, 0.0);
        for (k, x) in self.x.iter().enumerate() {
            let (p, f) = (x[0] * x[0] + x[1] * x[1], k as f64 * self.bin());
            a += p;
            b += p * f;
            c += p * f * f;
        }
        let mean = b / a;
        [mean, libm::sqrt((c / a - mean * mean).max(0.0))]
    }
    /// How well the moment of arrival can be told, seconds, one standard deviation, if the signal's shape is known: `1/(2πρσ_f)` where its phase is not known, with the spread `σ_f` of the frequencies (Fairhurst,
    /// New J. Phys. 11, 123006 (2009), arXiv:0908.2356), and with `√(f̄² + σ_f²)` in its place where it is. Good where `ρ` is well above 1.
    pub fn timing(&self, phase: bool) -> f64 {
        let [mean, spread] = self.band();
        let f = if phase {
            libm::hypot(mean, spread)
        } else {
            spread
        };
        1.0 / (2.0 * PI * self.ratio() * f)
    }
    /// With noise in it. Bins in which the detector is deaf stay empty.
    pub fn with_noise(&self, dice: &mut Dice) -> Heard {
        let mut out = self.clone();
        for (k, x) in out.x.iter_mut().enumerate() {
            let r = dice.normal();
            if k > 0 && self.weight[k] > 0.0 {
                *x = [x[0] + r[0], x[1] + r[1]];
            }
        }
        out
    }
    /// The recording over time in units of its noise ("whitened"), with nothing kept of frequencies outside `low` to `high`, Hz. The noise
    /// of a whole band has spread 1.
    pub fn over_time(&self, low: f64, high: f64) -> Vec<f64> {
        let n = 2 * self.x.len();
        let (df, by) = (self.bin(), 1.0 / libm::sqrt(2.0 * n as f64));
        let mut z = vec![[0.0; 2]; n];
        for (k, x) in self.x.iter().enumerate().skip(1) {
            let f = k as f64 * df;
            if f >= low && f <= high {
                z[k] = [by * x[0], by * x[1]];
                z[n - k] = [by * x[0], -by * x[1]];
            }
        }
        fourier(&mut z, 1.0);
        z.iter().map(|z| z[0]).collect()
    }
    /// How much later than in `known` the signal comes in this recording, by the best match of the two, looked for within `within` seconds. `phase` says whether the signal's phase is known too.
    pub fn later_than(&self, known: &Heard, within: f64, phase: bool) -> f64 {
        let df = self.bin();
        let whole = known.ratio() * known.ratio();
        let pairs: Vec<(f64, [f64; 2])> = self
            .x
            .iter()
            .zip(&known.x)
            .enumerate()
            .filter(|(_, (_, b))| b[0] * b[0] + b[1] * b[1] > 1e-9 * whole)
            .map(|(k, (a, b))| {
                (
                    2.0 * PI * k as f64 * df,
                    [a[0] * b[0] + a[1] * b[1], a[1] * b[0] - a[0] * b[1]],
                )
            })
            .collect();
        let match_at = |t: f64| {
            let (mut re, mut im) = (0.0, 0.0);
            for (w, z) in &pairs {
                let (s, c) = libm::sincos(w * t);
                re += z[0] * c - z[1] * s;
                im += z[0] * s + z[1] * c;
            }
            if phase {
                re
            } else {
                libm::hypot(re, im)
            }
        };
        let (mut best, mut size) = (0.0, match_at(0.0));
        // steps of a twelfth of a cycle of the highest frequency at first, then finer round the best
        let top = pairs.last().map_or(0.0, |p| p.0) / (2.0 * PI);
        let mut count = (12.0 * top * within).ceil().max(12.0) as i32;
        let mut width = within;
        for _ in 0..5 {
            let middle = best;
            let step = width / f64::from(count);
            for k in -count..=count {
                let t = middle + step * f64::from(k);
                let m = match_at(t);
                if m > size {
                    (best, size) = (t, m);
                }
            }
            (width, count) = (1.5 * step, 12);
        }
        best
    }
}
