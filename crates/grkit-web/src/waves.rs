//! A gravitational wave on its way past the Earth, for the lab: the wave of a merger or of a drawing, what each detector records of it, where it came from,
//! and pictures of the Earth in it. The physics is `grkit-waves`'.

use crate::merger;
use grkit_methods::phenom_d::PhenomD;
use grkit_waves::detector::{lisa, Detector, SITES};
use grkit_waves::drawn::{Path, Twins};
use grkit_waves::earth::{sidereal, RADIUS};
use grkit_waves::locate::{search, Known, Record, Ring, Sky};
use grkit_waves::noise::{fourier, Curve, Dice, Heard};
use grkit_waves::wave::{Frame, Train, Wave};
use grkit_waves::{dot, C, V3};
use srkit_core::units::{GM_SUN, PARSEC};
use std::f64::consts::{FRAC_1_PI, PI};

/// Hanford, Livingston, Virgo, KAGRA, and LISA at the end.
pub const DETECTORS: usize = SITES.len() + 1;
/// Which of them is LISA.
pub const LISA: usize = SITES.len();
/// LISA's data have a few numbers a second, and the mission is made for waves below this frequency, Hz.
pub const LISA_TOP: f64 = 1.0;
/// GW170814: 14 August 2017, 10:30:43.5 UTC. All waves of the lab come at this moment, which fixes how the Earth is turned and where LISA would be.
pub fn moment() -> f64 {
    sidereal(2_457_979.5, (10.0 * 3600.0 + 30.0 * 60.0 + 43.5) / 86_400.0)
}
/// The Earth's longitude as seen from the Sun on that day, radians: 141.6° from the Sun's own, and half a turn (the mean longitude and the equation of the centre, to 0.1°).
const EARTH: f64 = (141.6 + 180.0) * PI / 180.0;

/// A wave, and the two functions of time that it is made of.
pub struct Scene {
    pub wave: Wave,
    pub known: Known,
    /// `p` and `q` as they come to the middle of the Earth, at full strength.
    parts: Train,
    /// The greatest `√(h₊² + h×²)`, and how long the part worth looking at lasts, from and to.
    pub peak: f64,
    pub span: [f64; 2],
    pub detectors: [Detector; DETECTORS],
}
impl Scene {
    fn new(parts: Train, known: Known, frame: Frame, mix: [f64; 2], span: [f64; 2]) -> Scene {
        let h: Vec<[f64; 2]> = parts
            .samples()
            .iter()
            .map(|h| [mix[0] * h[0], mix[1] * h[1]])
            .collect();
        let peak = h
            .iter()
            .map(|h| libm::hypot(h[0], h[1]))
            .fold(0.0, f64::max);
        let train = Train::new(parts.from, parts.step, h).expect("as long as the parts");
        let gmst = moment();
        Scene {
            wave: Wave { frame, train },
            known,
            parts,
            peak,
            span,
            detectors: core::array::from_fn(|k| match SITES.get(k) {
                Some(s) => s.detector(),
                None => lisa(EARTH, 0.0, gmst),
            }),
        }
    }
    /// Two black holes that merge, by [`PhenomD`], from `before` seconds before the peak at the middle of the Earth, which is the time 0. Masses in Suns, the distance in
    /// millions of parsecs, one spin for both. `tilt` and `turn` say how the orbit is seen, `psi` how it lies on the sky.
    #[allow(clippy::too_many_arguments)]
    pub fn merger(
        heavy: f64,
        light: f64,
        spin: f64,
        mpc: f64,
        tilt: f64,
        turn: f64,
        to: V3,
        psi: f64,
        before: f64,
    ) -> Option<Scene> {
        let total = (heavy + light) * (1.0 + merger::redshift(mpc));
        let second = total * GM_SUN / (C * C * C);
        let by = total * GM_SUN / (C * C) / (mpc * 1e6 * PARSEC);
        let model = PhenomD::new(heavy / light, spin, spin)?;
        // so many rounds that it reaches back far enough
        let mut rounds = 8.0;
        let signal = loop {
            let s = model.signal(rounds, 110.0);
            if s.from * second < -before || rounds > 200.0 {
                break s;
            }
            rounds *= 1.5;
        };
        let (from, fade) = (signal.from * second, 0.25 * before);
        let h = signal
            .amp
            .iter()
            .zip(&signal.psi)
            .enumerate()
            .map(|(k, (a, p))| {
                // it had been there for ever: the beginning is faded in
                let u = ((from + second * k as f64 + before) / fade).clamp(0.0, 1.0);
                let w = 0.5 - 0.5 * libm::cos(PI * u);
                merger::seen(*a, *p, 0.0, turn).map(|v| w * by * v)
            })
            .collect();
        let parts = Train::new(from, second, h)?;
        let c = libm::cos(tilt);
        let after = 60.0 * second;
        Some(Scene::new(
            parts,
            Known::Binary,
            Frame::new(to, psi),
            [0.5 * (1.0 + c * c), c],
            [-before, after],
        ))
    }
    /// Two masses of `suns` Suns on the drawn path and its mirror image, seen face on. `points` are time, right and up as drawn, in any units. The drawing lasts `lasts` seconds,
    /// and its size is such that the masses go at `fastest` times the speed of light where they are fastest. `smooth` is a share of the whole time. The time 0 is the drawing's middle.
    /// Gives the masses as well.
    #[allow(clippy::too_many_arguments)]
    pub fn drawn(
        points: &[[f64; 3]],
        smooth: f64,
        lasts: f64,
        fastest: f64,
        suns: f64,
        parsecs: f64,
        to: V3,
        psi: f64,
    ) -> Option<(Scene, Twins)> {
        let (first, last) = (points.first()?[0], points.last()?[0]);
        if !(last > first && lasts > 0.0 && fastest > 0.0) {
            return None;
        }
        let even: Vec<[f64; 3]> = points
            .iter()
            .map(|p| [(p[0] - first) / (last - first) - 0.5, p[1], p[2]])
            .collect();
        let mut twins = Twins {
            path: Path::new(&even, smooth)?,
            size: 1.0,
            pace: lasts,
            suns,
            distance: parsecs * PARSEC,
        };
        let u = twins.fastest(4000);
        if !(u > 0.0) {
            return None;
        }
        twins.size = fastest / u;
        let span = twins.span();
        // ten samples to a standard deviation of the smoothing
        let n = (10.0 * (1.0 + 12.0 * smooth) / smooth).ceil();
        let step = (span[1] - span[0]) / n;
        let h = (0..=n as usize)
            .map(|k| twins.strain(span[0] + step * k as f64))
            .collect();
        let parts = Train::new(span[0], step, h)?;
        // the frame's X is to the west at psi = 0, which is to the right for someone on the Earth who looks up with north at the top
        let scene = Scene::new(parts, Known::Shape, Frame::new(to, psi), [1.0; 2], span);
        Some((scene, twins))
    }

    /// How strong the wave is at each frequency: `f` in Hz and `2f √(|h̃₊|² + |h̃×|²)`, the strain that a cycle or so adds up to, to be held against `√(f S)` of a detector. At most `n` rows, the strongest of each
    /// of as many equal steps of the logarithm of `f`.
    pub fn spectrum(&self, n: usize) -> Vec<[f64; 2]> {
        let lasts = self.span[1] - self.span[0];
        let (from, whole, m) = (self.span[0] - 0.5 * lasts, 2.0 * lasts, 1 << 13);
        let step = whole / m as f64;
        let both = [0, 1].map(|j| {
            let mut z: Vec<[f64; 2]> = (0..m)
                .map(|i| [step * self.wave.train.at(from + step * i as f64)[j], 0.0])
                .collect();
            fourier(&mut z, -1.0);
            z
        });
        let rows: Vec<[f64; 2]> = (1..m / 4)
            // above that there is only what is left of the steps between samples
            .take_while(|k| *k as f64 / whole < 0.25 / self.parts.step)
            .map(|k| {
                let f = k as f64 / whole;
                let p: f64 = both.iter().map(|z| z[k][0].powi(2) + z[k][1].powi(2)).sum();
                [f, 2.0 * f * libm::sqrt(p)]
            })
            .collect();
        let by = n as f64 / libm::log(rows.len() as f64 + 1.0);
        let mut out: Vec<[f64; 2]> = vec![];
        let mut last = usize::MAX;
        for r in &rows {
            let at = (by * libm::log(r[0] * whole)) as usize;
            match out.last_mut() {
                Some(o) if at == last => {
                    if r[1] > o[1] {
                        *o = *r;
                    }
                }
                _ => out.push(*r),
            }
            last = at;
        }
        out
    }

    /// What detector `k` records, with noise from `dice` or without. `worse` multiplies its noise curve.
    pub fn hear(&self, k: usize, worse: f64, mut dice: Option<Dice>) -> Ear {
        let d = &self.detectors[k];
        let early = self.wave.early(&d.at);
        let lasts = self.span[1] - self.span[0];
        // A signal that is over in a third of a second has nothing below 1 Hz that LISA could find, and its echoes from the far ends of LISA's arms, 16 s apart, would
        // take a hundred thousand samples to follow.
        let none = k == LISA && lasts < 0.3 / LISA_TOP;
        let arm = if none { 0.0 } else { 2.0 * d.length / C };
        let from = self.span[0] - early - 0.12 * lasts;
        let whole = 1.24 * lasts + 1.2 * arm;
        let n = ((whole / lasts * 700.0) as usize)
            .next_power_of_two()
            .clamp(1024, 1 << 17);
        let step = whole / n as f64;
        let curve = [
            Curve::Ligo,
            Curve::Ligo,
            Curve::Virgo,
            Curve::Kagra,
            Curve::Lisa,
        ][k];
        let take = |h: &[f64]| {
            let mut it = Heard::new(h, step, curve, worse);
            if k == LISA {
                let top = (LISA_TOP / it.bin()) as usize;
                for j in top.min(it.x.len())..it.x.len() {
                    (it.x[j], it.weight[j]) = ([0.0; 2], 0.0);
                }
            }
            it
        };
        let strain: Vec<f64> = (0..n)
            .map(|i| {
                if none {
                    0.0
                } else {
                    d.reads(&self.wave, from + step * i as f64)
                }
            })
            .collect();
        let clean = take(&strain);
        let shapes = [0, 1].map(|j| {
            let h: Vec<f64> = (0..n)
                .map(|i| self.parts.at(from + early + step * i as f64)[j])
                .collect();
            // moved so that it comes at the time 0 of the recording's own clock
            take(&h)
        });
        let ratio = clean.ratio();
        let phase = self.known == Known::Shape;
        let sigma = if ratio > 0.0 {
            clean.timing(phase)
        } else {
            f64::INFINITY
        };
        let recorded = match &mut dice {
            Some(d) => clean.with_noise(d),
            None => clean.clone(),
        };
        let late = if dice.is_some() && ratio > 3.0 {
            recorded.later_than(&clean, (6.0 * sigma).min(0.2 * lasts), phase)
        } else {
            0.0
        };
        Ear {
            from,
            strain,
            shapes,
            ratio,
            sigma,
            when: late - early,
            shift: -early,
            clean,
            recorded,
            dice,
        }
    }
    /// The circles of the pairs among `ears`, and how likely each piece of the sky is.
    pub fn locate(&self, ears: &[(usize, &Ear)], finest: u32) -> (Vec<Ring>, Option<Sky>) {
        let clear: Vec<&(usize, &Ear)> = ears.iter().filter(|(_, e)| e.ratio > 4.0).collect();
        let mut rings = vec![];
        for (i, (a, one)) in clear.iter().enumerate() {
            for (b, two) in &clear[i + 1..] {
                rings.push(Ring::new(
                    &self.detectors[*a],
                    &self.detectors[*b],
                    two.when - one.when,
                    libm::hypot(one.sigma, two.sigma),
                ));
            }
        }
        // each recording has a clock of its own, on which the shapes come at `shift`
        let records: Vec<Record> = ears
            .iter()
            .map(|(k, e)| Record {
                at: &self.detectors[*k],
                heard: &e.recorded,
                shapes: [&e.shapes[0], &e.shapes[1]],
                zero: e.shift,
                when: e.when,
                sigma: e.sigma,
                ratio: e.ratio,
            })
            .collect();
        (rings, search(&records, self.known, finest))
    }
}
/// A detector's recording.
pub struct Ear {
    pub from: f64,
    /// The strain that it reads, without noise.
    pub strain: Vec<f64>,
    pub clean: Heard,
    pub recorded: Heard,
    shapes: [Heard; 2],
    pub ratio: f64,
    pub sigma: f64,
    /// When the wave came by this recording, and when in truth.
    pub when: f64,
    pub shift: f64,
    dice: Option<Dice>,
}
impl Ear {
    /// The recording over time in units of its noise, kept to the frequencies in which the signal is, first the signal alone and then all. Where the detector is deaf to all of
    /// it, only noise is left.
    pub fn over_time(&mut self) -> [Vec<f64>; 2] {
        let n = 2 * self.clean.x.len();
        if self.ratio < 0.3 {
            let noise = match &mut self.dice {
                Some(d) => (0..n).map(|_| d.normal()[0]).collect(),
                None => vec![0.0; n],
            };
            return [vec![0.0; n], noise];
        }
        let [low, high] = self.edges();
        [&self.clean, &self.recorded].map(|h| h.over_time(low, high))
    }
    /// The frequencies between which all but a two-hundredth of the signal's power is, as this detector hears it, Hz.
    pub fn edges(&self) -> [f64; 2] {
        let p: Vec<f64> = self
            .clean
            .x
            .iter()
            .map(|x| x[0] * x[0] + x[1] * x[1])
            .collect();
        let cut = 0.0025 * p.iter().sum::<f64>();
        let edge = |it: &mut dyn Iterator<Item = (usize, &f64)>| {
            let mut sum = 0.0;
            for (k, v) in it {
                sum += v;
                if sum > cut {
                    return k as f64 * self.clean.bin();
                }
            }
            0.0
        };
        [
            edge(&mut p.iter().enumerate()),
            edge(&mut p.iter().enumerate().rev()),
        ]
    }
}

// --- the picture of the Earth ----------------------------------------------------------------------------------------------------------

const WIDE: usize = 2048;
const HIGH: usize = 1024;
/// Land and sea, evenly in longitude and latitude, north at the top: 255 for land, and in between along the coast (Natural Earth, public domain; `tools/coastlines.py`).
pub fn land() -> Vec<u8> {
    static BYTES: &[u8] = include_bytes!(concat!(env!("OUT_DIR"), "/land.bin"));
    let mut words = BYTES
        .chunks_exact(2)
        .map(|b| f64::from(i16::from_le_bytes([b[0], b[1]])) / 100.0);
    let mut rings: Vec<Vec<[f64; 2]>> = vec![];
    while let Some(n) = words.next() {
        let n = (100.0 * n).round() as usize;
        rings.push(
            (0..n)
                .map(|_| {
                    let x = words.next().expect("a longitude");
                    [x, words.next().expect("a latitude")]
                })
                .collect(),
        );
    }
    // where each row crosses the outlines, and every second stretch between is land
    let mut out = vec![0; WIDE * HIGH];
    let mut cuts = vec![vec![]; HIGH];
    for ring in &rings {
        for (k, a) in ring.iter().enumerate() {
            let b = ring[(k + 1) % ring.len()];
            let row = |lat: f64| (90.0 - lat) / 180.0 * HIGH as f64 - 0.5;
            let (r, s) = (row(a[1]), row(b[1]));
            let (low, high) = (r.min(s), r.max(s));
            let mut j = low.ceil().max(0.0) as usize;
            while (j as f64) < high && j < HIGH {
                let u = (j as f64 - r) / (s - r);
                cuts[j].push(a[0] + u * (b[0] - a[0]));
                j += 1;
            }
        }
    }
    for (j, cuts) in cuts.iter_mut().enumerate() {
        cuts.sort_by(f64::total_cmp);
        for pair in cuts.chunks_exact(2) {
            let [a, b] = [0, 1].map(|i| {
                ((pair[i] + 180.0) / 360.0 * WIDE as f64).clamp(0.0, WIDE as f64) as usize
            });
            out[j * WIDE + a..j * WIDE + b].fill(255);
        }
    }
    // softened by two points either way, so that the coast is a line of even width
    let blur = |from: &[u8], next: &dyn Fn(usize, i64) -> usize| -> Vec<u8> {
        (0..from.len())
            .map(|k| ((-2..=2).map(|d| u32::from(from[next(k, d)])).sum::<u32>() / 5) as u8)
            .collect()
    };
    let across = blur(&out, &|k, d| {
        k / WIDE * WIDE + ((k % WIDE) as i64 + d).rem_euclid(WIDE as i64) as usize
    });
    blur(&across, &|k, d| {
        (k as i64 / WIDE as i64 + d).clamp(0, HIGH as i64 - 1) as usize * WIDE + k % WIDE
    })
}

/// The angle of `(x, y)` in half turns, −1 to 1, to 0.0001 of one: enough for a map, and ten times faster than the exact one.
fn turn_of(y: f64, x: f64) -> f64 {
    let (a, b) = (libm::fabs(x), libm::fabs(y));
    let (low, high) = if a < b { (a, b) } else { (b, a) };
    let u = if high > 0.0 { low / high } else { 0.0 };
    let s = u * u;
    // Abramowitz and Stegun 4.4.49, over π
    let mut v = u
        * (FRAC_1_PI
            + s * (-0.105_998_19 + s * (0.061_867_1 + s * (-0.037_116_7 + s * 0.012_938_5))));
    if a < b {
        v = 0.5 - v;
    }
    if x < 0.0 {
        v = 1.0 - v;
    }
    if y < 0.0 {
        -v
    } else {
        v
    }
}

/// How the ground is drawn.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ground {
    /// A ball, whatever the wave does.
    Still,
    /// Each place as far from the middle as a free mass there is, the change drawn larger.
    Ripples,
    /// The usual picture: all of it at once, as if the wave were much longer than the Earth.
    Usual,
}
/// Where the Earth is looked at from, and how it is drawn.
pub struct View {
    /// To the right, up and towards the eye, Earth-fixed.
    pub axes: [V3; 3],
    /// Pixels to the Earth's radius, and the middle's place.
    pub size: f64,
    pub at: [f64; 2],
    pub ground: Ground,
    /// How many times larger than it is the change is drawn.
    pub larger: f64,
    /// How strongly the wave is coloured, on the Earth and in the space round it, 0 to 1.
    pub tint: [f64; 2],
    /// On white paper.
    pub light: bool,
    /// Over so many pixels from its edges the picture fades into the paper, but for the Earth.
    pub rim: f64,
}
/// The wave over the Earth's width at one moment, in tables over `n·x/R` from −1 to 1, and wider for space.
struct Table {
    /// How strongly to colour: `h₊` over its greatest value, to the power 0.8 so that weak waves show too, from −REACH to REACH.
    colour: Vec<f64>,
    /// `X/2 ×` the mean of `h₊` and `h×` on the way from the middle.
    mean: Vec<[f64; 2]>,
}
const REACH: f64 = 4.0;
const ROWS: usize = 2048;
fn between(t: &[f64], u: f64) -> f64 {
    let v = (u.clamp(0.0, 1.0)) * (t.len() - 1) as f64;
    let k = (v as usize).min(t.len() - 2);
    t[k] + (v - k as f64) * (t[k + 1] - t[k])
}
impl Scene {
    fn table(&self, t: f64, ground: Ground, larger: f64) -> Table {
        let r = RADIUS / C;
        let by = if self.peak > 0.0 {
            1.0 / self.peak
        } else {
            0.0
        };
        Table {
            colour: (0..ROWS)
                .map(|k| {
                    let u = REACH * (2.0 * k as f64 / (ROWS - 1) as f64 - 1.0);
                    let h = by * self.wave.train.at(t + r * u)[0];
                    libm::copysign(libm::pow(libm::fabs(h), 0.8), h)
                })
                .collect(),
            mean: (0..ROWS / 2)
                .map(|k| {
                    let u = 2.0 * k as f64 / (ROWS / 2 - 1) as f64 - 1.0;
                    match ground {
                        Ground::Still => [0.0; 2],
                        Ground::Ripples => self.wave.train.mean(t, t + r * u),
                        Ground::Usual => self.wave.train.at(t),
                    }
                    .map(|h| 0.5 * larger * h)
                })
                .collect(),
        }
    }
    /// By what factor a place in the direction `u` is drawn farther from the middle.
    pub fn stretch(&self, t: f64, u: &V3, ground: Ground, larger: f64) -> f64 {
        let x = u.map(|v| RADIUS * v);
        1.0 + larger / RADIUS
            * match ground {
                Ground::Still => 0.0,
                Ground::Ripples => self.wave.from_middle(t, &x),
                Ground::Usual => self.wave.from_middle_long(t, &x),
            }
    }
    /// The Earth in the wave at the time `t` of its middle: `w × h` pixels, RGBA.
    pub fn picture(&self, t: f64, view: &View, land: &[u8], w: usize, h: usize, out: &mut Vec<u8>) {
        let table = self.table(t, view.ground, view.larger);
        let frame = &self.wave.frame;
        let [right, up, ahead] = &view.axes;
        // the wave's frame in the axes of the view
        let turn = |v: &V3| [dot(v, right), dot(v, up), dot(v, ahead)];
        let (n, x, y) = (turn(&frame.n), turn(&frame.x), turn(&frame.y));
        let (blue, amber) = if view.light {
            ([22.0, 107.0, 155.0], [190.0, 92.0, 30.0])
        } else {
            ([84.0, 178.0, 235.0], [240.0, 150.0, 84.0])
        };
        let (paper, sea, earth, shore, grid) = if view.light {
            (
                [255.0; 3],
                [222.0, 229.0, 236.0],
                [176.0, 184.0, 190.0],
                [92.0, 100.0, 110.0],
                [150.0, 158.0, 168.0],
            )
        } else {
            (
                [0.0; 3],
                [13.0, 19.0, 32.0],
                [44.0, 54.0, 66.0],
                [150.0, 162.0, 178.0],
                [44.0, 56.0, 78.0],
            )
        };
        let mix = |a: [f64; 3], b: [f64; 3], s: f64| -> [f64; 3] {
            core::array::from_fn(|i| a[i] + s * (b[i] - a[i]))
        };
        let coloured = |c: [f64; 3], s: f64, by: f64| {
            mix(
                c,
                if s > 0.0 { blue } else { amber },
                (by * libm::fabs(s)).min(1.0),
            )
        };
        out.clear();
        out.reserve(4 * w * h);
        let radius = |v: &V3| {
            // v on the unit ball, in the view's axes
            let (c, a, b) = (dot(v, &n), dot(v, &x), dot(v, &y));
            let u = 0.5 * (c + 1.0) * (table.mean.len() - 1) as f64;
            let k = (u.max(0.0) as usize).min(table.mean.len() - 2);
            let s = u - k as f64;
            let (p, q) = (&table.mean[k], &table.mean[k + 1]);
            let m = [p[0] + s * (q[0] - p[0]), p[1] + s * (q[1] - p[1])];
            1.0 + m[0] * (a * a - b * b) + m[1] * 2.0 * a * b
        };
        let sun = grkit_waves::unit(&[-0.45, 0.55, 0.7]);
        let pixel = 1.0 / view.size;
        let fades: Vec<f64> = (0..512)
            .map(|k| libm::exp(-0.32 * 16.0 * k as f64 / 511.0))
            .collect();
        // the highest place there can be, so that sight lines begin outside of everything
        let top = 1.0
            + table
                .mean
                .iter()
                .map(|m| libm::hypot(m[0], m[1]))
                .fold(0.0, f64::max);
        let moves = view.ground != Ground::Still;
        let edge = |i: usize, n: usize| {
            if !(view.rim > 0.0) {
                return 1.0;
            }
            let u = ((i.min(n - 1 - i)) as f64 / view.rim).min(1.0);
            u * u * (3.0 - 2.0 * u)
        };
        for j in 0..h {
            let py = (view.at[1] - j as f64 - 0.5) * pixel;
            for i in 0..w {
                let px = (i as f64 + 0.5 - view.at[0]) * pixel;
                let flat = px * px + py * py;
                // space: the wave in the plane through the middle of the Earth, faded out to the sides
                let along = px * n[0] + py * n[1];
                let mut colour = paper;
                if view.tint[1] > 0.0 && flat < 16.0 {
                    let s = between(&table.colour, 0.5 * (along / REACH + 1.0));
                    colour = coloured(
                        colour,
                        s,
                        0.62 * view.tint[1]
                            * between(&fades, flat / 16.0)
                            * edge(i, w)
                            * edge(j, h),
                    );
                }
                if flat < top * top {
                    // the first place that the sight line meets: down from above, by about as much as it still is over the ground
                    let mut z = libm::sqrt(top * top - flat);
                    let mut near = f64::INFINITY; // the least height over the ground on the way
                    let mut v = [0.0; 3];
                    let mut size = 1.0;
                    for _ in 0..60 {
                        let far = libm::sqrt(flat + z * z);
                        v = [px / far, py / far, z / far];
                        size = if moves { radius(&v) } else { 1.0 };
                        let over = far - size;
                        near = near.min(over);
                        if over < 0.3 * pixel || z < -0.3 {
                            break;
                        }
                        // straight down on level ground this is all of it; at the edge the way to the ground is longer than the height
                        z -= (0.55 * over / v[2].max(0.45)).max(0.4 * pixel);
                    }
                    let cover = (0.5 - near / pixel)
                        .clamp(0.0, 1.0)
                        .max(f64::from(u8::from(near < 0.35 * pixel)));
                    if cover > 0.0 {
                        let e: V3 = core::array::from_fn(|k| {
                            v[0] * right[k] + v[1] * up[k] + v[2] * ahead[k]
                        });
                        let round = libm::sqrt(e[0] * e[0] + e[1] * e[1]); // the latitude's cosine
                        let lat = 180.0 * turn_of(e[2], round);
                        let lon = 180.0 * turn_of(e[1], e[0]);
                        let (fx, fy) = (
                            (lon + 180.0) / 360.0 * WIDE as f64 - 0.5,
                            (90.0 - lat) / 180.0 * HIGH as f64 - 0.5,
                        );
                        let (x0, y0) = (libm::floor(fx), libm::floor(fy));
                        let at = |a: f64, b: f64| {
                            let (a, b) = (
                                (a as i64).rem_euclid(WIDE as i64) as usize,
                                (b as i64).clamp(0, HIGH as i64 - 1) as usize,
                            );
                            f64::from(land[b * WIDE + a]) / 255.0
                        };
                        let (u, s) = (fx - x0, fy - y0);
                        let ground = (1.0 - s) * ((1.0 - u) * at(x0, y0) + u * at(x0 + 1.0, y0))
                            + s * ((1.0 - u) * at(x0, y0 + 1.0) + u * at(x0 + 1.0, y0 + 1.0));
                        let mut c = mix(sea, earth, ground);
                        // lines every 30°, as wide as a pixel or two
                        let wide = 0.6 + 60.0 * pixel;
                        let near = |v: f64| libm::fabs(v - 30.0 * libm::round(v / 30.0));
                        let line = (1.0 - near(lat) / wide).max(if libm::fabs(lat) < 80.0 {
                            1.0 - near(lon) * round / wide
                        } else {
                            0.0
                        });
                        c = mix(c, grid, 0.7 * line.clamp(0.0, 1.0));
                        let edge = 2.0 * ground - 1.0;
                        c = mix(c, shore, 0.9 * (1.0 - edge * edge));
                        let lit = 0.55 + 0.6 * dot(&v, &sun).max(0.0);
                        let shade = if view.light { 0.5 + 0.5 * lit } else { lit };
                        c = c.map(|v| v * shade);
                        let s = between(&table.colour, 0.5 * (size * dot(&v, &n) / REACH + 1.0));
                        c = coloured(c, s, 0.8 * view.tint[0] * (0.75 + 0.25 * lit));
                        colour = mix(colour, c, cover);
                    }
                }
                out.extend(colour.map(|v| v.clamp(0.0, 255.0) as u8));
                out.push(255);
            }
        }
    }
}
