//! Two black holes that merge, for the lab: `grkit-methods`' [`Coalescence`], what of its signal reaches an observer, and pictures of it.

use crate::gas::Painted;
use grkit_methods::coalescence::{Came, Coalescence, Eye, FARTHEST};
use grkit_methods::gas::{Gas, Layer};

/// At how many points of each step of a ray gas with a thickness is looked up.
pub const PARTS: usize = 4;

use std::f64::consts::PI;

/// From where to where the eye may hover, in units of the total mass from the middle: further in there is no room beside the holes as they begin.
pub const REACH: [f64; 2] = [20.0, FARTHEST];
/// How long after the peak a lab goes on.
pub const AFTER: f64 = 90.0;
/// Steps of a ray, as a share of the distance to the nearer hole.
pub const FINE: f64 = 0.15;

/// `r (h₊, h×)/M` of the (2, ±2) modes for an observer `tilt` from the orbit's axis and turned by `turn` about it, from the amplitude and
/// the phase `ψ` of `h₂₂ = A e^{−iψ}`:
///
/// `h₊ − i h× = h₂₂ ₋₂Y₂₂ + h̄₂₂ ₋₂Y₂₋₂`, with `₋₂Y₂±₂ = √(5/64π) (1 ± cos ι)² e^{±2iφ}`.
pub fn seen(amp: f64, psi: f64, tilt: f64, turn: f64) -> [f64; 2] {
    let c = libm::cos(tilt);
    let k = amp * libm::sqrt(5.0 / (64.0 * PI));
    let (s, q) = libm::sincos(psi - 2.0 * turn);
    [k * 2.0 * (1.0 + c * c) * q, k * 4.0 * c * s]
}

/// The binary at one moment: amplitude, phase, frequency and power of the signal, then how far apart the holes are and how fast they go
/// against each other (both are of coordinates, and mean less and less towards the end).
pub fn now(c: &Coalescence, t: f64) -> [f64; 6] {
    let s = &c.signal;
    let u = ((t - s.from) / s.step).clamp(0.0, (s.amp.len() - 1) as f64);
    let k = (u as usize).min(s.amp.len() - 2);
    let v = u - k as f64;
    let line = |y: &[f64]| y[k] + v * (y[k + 1] - y[k]);
    // the cubic with the frequencies as slopes, because a line is seen to be one where a wave is drawn large
    let (a, b) = (s.psi[k], s.psi[k + 1] - s.psi[k]);
    let (p, q) = (s.step * s.omega[k], s.step * s.omega[k + 1]);
    let psi = a + v * (p + v * (3.0 * b - 2.0 * p - q + v * (p + q - 2.0 * b)));
    let ([x, y], [vx, vy]) = c.separation(t);
    [
        line(&s.amp),
        psi,
        line(&s.omega),
        line(&s.power),
        libm::hypot(x, y),
        libm::hypot(vx, vy),
    ]
}

/// The runs of numerical relativity that are there to compare with: mass ratio, spins, and the (2, 2) mode.
pub struct Run {
    pub ratio: f64,
    pub chi: [f64; 2],
    bytes: &'static [u8],
}
/// SXS:BBH:0180 and SXS:BBH:0305 (CC BY 4.0; `crates/grkit-methods/data/sxs/ATTRIBUTION.md`).
pub const RUNS: [Run; 2] = [
    Run {
        ratio: 1.0,
        chi: [0.0, 0.0],
        bytes: include_bytes!(concat!(env!("OUT_DIR"), "/sxs_0180.bin")),
    },
    Run {
        ratio: 1.221_203,
        chi: [0.329_977, -0.439_948],
        bytes: include_bytes!(concat!(env!("OUT_DIR"), "/sxs_0305.bin")),
    },
];
/// A run laid over the model: rows of time, amplitude and phase, and the mismatch between the two over the stretch that was compared.
pub struct Laid {
    pub rows: Vec<[f64; 3]>,
    pub miss: f64,
}
/// The run, turned and shifted in time to fit the model best from `c.start`, or from the run's beginning if that is later, to 40 M
/// after the peak. The mismatch is one minus the normalised overlap, all frequencies counting the same.
pub fn laid(c: &Coalescence, run: &Run) -> Laid {
    let word = |k: usize| {
        let b: [u8; 4] = core::array::from_fn(|i| run.bytes[4 * k + i]);
        f64::from(f32::from_le_bytes(b))
    };
    let mut rows: Vec<[f64; 3]> = (0..run.bytes.len() / 12)
        .map(|i| core::array::from_fn(|j| word(3 * i + j)))
        .collect();
    let from = rows.partition_point(|r| r[0] < c.start);
    rows.drain(..from.min(rows.len() - 8));
    let used = rows.partition_point(|r| r[0] < 40.0);
    // each sample stands for the time to its neighbours
    let weight = |i: usize| rows[(i + 1).min(used - 1)][0] - rows[i.saturating_sub(1)][0];
    let fit = |shift: f64| {
        let (mut re, mut im, mut aa, mut bb) = (0.0, 0.0, 0.0, 0.0);
        for (i, r) in rows[..used].iter().enumerate() {
            let [a, psi, ..] = now(c, r[0] + shift);
            let w = weight(i);
            let (s, q) = libm::sincos(psi - r[2]);
            re += w * a * r[1] * q;
            im += w * a * r[1] * s;
            aa += w * a * a;
            bb += w * r[1] * r[1];
        }
        (
            1.0 - libm::hypot(re, im) / libm::sqrt(aa * bb),
            libm::atan2(im, re),
        )
    };
    let mut best = (0.0, fit(0.0));
    for width in [0.5, 0.05] {
        let middle = best.0;
        for k in -10..=10 {
            let shift = middle + width * k as f64;
            let it = fit(shift);
            if it.0 < best.1 .0 {
                best = (shift, it);
            }
        }
    }
    let (shift, (miss, turn)) = best;
    for r in &mut rows {
        r[0] += shift;
        r[2] += turn;
    }
    Laid { rows, miss }
}

/// How far a distance is in redshift: `z` at the luminosity distance `mpc`, in millions of parsecs, for a flat universe of matter and a
/// cosmological constant with the values of Planck 2018 (H₀ = 67.66 km/s/Mpc, Ω = 0.3111, arXiv:1807.06209, table 2, last column).
pub fn redshift(mpc: f64) -> f64 {
    const HUBBLE: f64 = 299_792.458 / 67.66; // Mpc
    const MATTER: f64 = 0.3111;
    if !(mpc > 0.0) {
        return 0.0;
    }
    let rate = |z: f64| 1.0 / libm::sqrt(MATTER * (1.0 + z).powi(3) + 1.0 - MATTER);
    // Simpson's rule for the comoving distance
    let far = |z: f64| {
        let (n, h) = (32, z / 32.0);
        let sum: f64 = (1..n)
            .map(|k| rate(h * k as f64) * if k % 2 == 1 { 4.0 } else { 2.0 })
            .sum();
        (1.0 + z) * HUBBLE * h / 3.0 * (rate(0.0) + sum + rate(z))
    };
    let (mut low, mut high) = (0.0, 1.0);
    while far(high) < mpc {
        high *= 2.0;
    }
    for _ in 0..60 {
        let z = 0.5 * (low + high);
        if far(z) < mpc {
            low = z;
        } else {
            high = z;
        }
    }
    0.5 * (low + high)
}

/// The eye for the moment `t` of the signal, hovering `far` from the middle, or as near to that as [`REACH`] has it.
pub fn eye(c: &Coalescence, t: f64, tilt: f64, turn: f64, far: f64) -> Eye {
    let far = far.clamp(REACH[0], REACH[1]);
    c.eye(far, tilt, turn, Coalescence::arrives(t, far))
}
/// The directions of the rays of a picture `w` by `h`, row by row from the top. The lesser side is `2 half` wide at the distance 1.
pub fn rays(eye: &Eye, w: usize, h: usize, half: f64) -> impl Iterator<Item = [f64; 3]> + '_ {
    let by = 2.0 * half / w.min(h) as f64;
    (0..w * h).map(move |i| {
        let x = by * ((i % w) as f64 + 0.5 - 0.5 * w as f64);
        let y = by * (0.5 * h as f64 - (i / w) as f64 - 0.5);
        let d: [f64; 3] =
            core::array::from_fn(|k| eye.axes[0][k] + x * eye.axes[1][k] + y * eye.axes[2][k]);
        let l = libm::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        d.map(|v| v / l)
    })
}
/// What each pixel of a picture `w` by `h` ends on, in the order of [`rays`]. With `gas` that is in the way too.
pub fn look(
    c: &Coalescence,
    eye: &Eye,
    w: usize,
    h: usize,
    half: f64,
    fine: f64,
    gas: Option<&Gas>,
) -> Vec<Came> {
    rays(eye, w, h, half)
        .map(|n| match gas {
            Some(gas) => c.trace_gas(eye, &n, fine, gas),
            None => c.trace(eye, &n, fine),
        })
        .collect()
}
/// The same through gas with a thickness, `high` being its scale height over the radius: and what each ray has [gathered](Painted::gather) before it ends there.
pub fn through(
    c: &Coalescence,
    eye: &Eye,
    w: usize,
    h: usize,
    half: f64,
    fine: f64,
    it: &Painted,
    high: f64,
    shifted: bool,
) -> Vec<(Came, [f64; 3])> {
    let layer = Layer { high, parts: PARTS };
    rays(eye, w, h, half)
        .map(|n| {
            let mut sum = [0.0, 0.0, 1.0];
            let end = c.trace_through(eye, &n, fine, &it.gas, &layer, &mut |lit, long| {
                it.gather(lit, long, high, shifted, &mut sum)
            });
            (end, sum)
        })
        .collect()
}
