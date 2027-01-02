//! Colour. All of it is invented: the skies, the ink on the surfaces, the exposure. What is physics is that a source
//! of temperature `T` seen at frequency ratio `g` is a blackbody of temperature `gT`, in any spacetime, because
//! `I_ν/ν³` is constant along a ray and across frames (Liouville).

use crate::camera::{dot, unit, Camera};
use crate::hit::{Fate, Hit};
use crate::hull::Hull;
use crate::voyage::{Seen, What};
use grkit_render::fan::Sky;
use grkit_render::shift::{BlackbodyTable, Shade};
use libm::{asin, atan2, cos, exp, fabs, floor, log, sin};
use rayon::prelude::*;

/// Linear sRGB.
pub type Rgb = [f64; 3];

/// How long the worlds of a voyage take to turn once. Ink, not matter: nothing on them moves.
pub const TURN: f64 = 12.0;

/// What becomes of the frequency ratio `g` in a picture of a [`voyage`](crate::voyage). Only the first is what an eye would see.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Shift {
    /// Hue and brightness change as for a blackbody.
    #[default]
    Seen,
    /// The hue alone: everything is as bright as at rest, until what it sends has gone into the infrared.
    Hue,
    /// Colour stands for `g`, blue for up and red for down, and its lightness for how bright the thing is at rest. [`Palette::chart`].
    Map,
    /// Left out, as if all light arrived as it left.
    Off,
}
/// How a picture of a [`voyage`](crate::voyage) is painted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Ink {
    pub hull: Hull,
    pub shift: Shift,
    /// The sky's grid: 0 for none, 1 for a line every 15°, 2 for fainter ones every 5° as well. The balls keep their lines, which tell the time.
    pub grid: u8,
    /// Roll the stars and the clouds about the x axis until the band of clouds lies along it, for an eye beside it. The grid stays where it is.
    pub rolled: bool,
}
impl Default for Ink {
    fn default() -> Self {
        Ink {
            hull: Hull::Ball,
            shift: Shift::Seen,
            grid: 1,
            rolled: false,
        }
    }
}
/// What the clouds' band lies round.
const AXIS: [f64; 3] = [0.35, 0.5, 0.8];
/// Cosine and sine of the roll of [`Ink::rolled`]: it takes the y out of [`AXIS`].
pub const ROLL: [f64; 2] = [0.847_998_304_005_087_9, 0.529_998_940_003_179_9];

/// What there is in the sky behind something else that is to be seen.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Behind {
    /// Stars and the band of clouds, as in [`Palette::sky`].
    Clouds,
    /// Stars, and the faint light of those that are too many to be told apart.
    Stars,
    /// Squares of 15°, light and dark by turns, in another colour for each quarter of the way round: so one sees from where light has come.
    Chequers,
    Nothing,
}
/// Degrees to a side of a square of [`Behind::Chequers`].
pub const CHEQUER: f64 = 15.0;
/// Their colours, for azimuths from 0, 90, 180 and 270 degrees on.
pub const QUARTERS: [Rgb; 4] = [
    [0.50, 0.10, 0.06],
    [0.06, 0.34, 0.12],
    [0.07, 0.17, 0.62],
    [0.46, 0.32, 0.05],
];

/// What everything is painted with.
pub struct Palette {
    stars: Sky,
    bb: BlackbodyTable,
    /// Brightness that comes out as middle grey.
    pub exposure: f64,
    /// Temperature of the white hole's dust or of the ball, K.
    pub dust: f64,
    /// Temperature of the ship's hull, K.
    pub hull: f64,
    /// Draw the grids.
    pub grid: bool,
}

impl Default for Palette {
    fn default() -> Self {
        Palette {
            stars: Sky::new(),
            bb: BlackbodyTable::new(),
            exposure: 1.0,
            dust: 5200.0,
            hull: 6000.0,
            grid: true,
        }
    }
}

/// A repeatable random number in [0, 1) for a point of a lattice.
fn hash(i: i64, j: i64, k: i64) -> f64 {
    let mut h = (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
        ^ (j as u64).wrapping_mul(0xC2B2_AE3D_27D4_EB4F)
        ^ (k as u64).wrapping_mul(0x1656_67B1_9E37_79F9);
    h ^= h >> 31;
    h = h.wrapping_mul(0xD6E8_FEB8_6659_FD93);
    h ^= h >> 32;
    (h >> 11) as f64 / (1u64 << 53) as f64
}
/// Smooth noise in [0, 1].
fn noise(p: [f64; 3]) -> f64 {
    let c = p.map(floor);
    let f: [f64; 3] = core::array::from_fn(|i| {
        let t = p[i] - c[i];
        t * t * (3.0 - 2.0 * t)
    });
    let mut s = 0.0;
    for n in 0..8 {
        let o = [n & 1, (n >> 1) & 1, (n >> 2) & 1];
        let w: f64 = (0..3)
            .map(|i| if o[i] == 1 { f[i] } else { 1.0 - f[i] })
            .product();
        s += w * hash(c[0] as i64 + o[0], c[1] as i64 + o[1], c[2] as i64 + o[2]);
    }
    s
}
fn cloud(d: &[f64; 3], scale: f64) -> f64 {
    let (mut s, mut a, mut k) = (0.0, 0.5, scale);
    for _ in 0..5 {
        s += a * noise(d.map(|x| x * k + 17.0));
        a *= 0.5;
        k *= 2.03;
    }
    s
}
/// Closeness to the nearest line of a grid of latitudes and longitudes `step` degrees apart, about the axis z; 1 on it.
fn lines(d: &[f64; 3], step: f64, width: f64) -> f64 {
    let lat = asin(d[2].clamp(-1.0, 1.0)).to_degrees();
    let lon = atan2(d[1], d[0]).to_degrees();
    let off = |x: f64| {
        let q = x / step;
        fabs(q - floor(q + 0.5)) * step
    };
    let c = cos(lat.to_radians());
    let near = |x: f64| exp(-(x / width) * (x / width));
    let mer = if fabs(lat) < 90.0 - 0.5 * step {
        near(off(lon) * c)
    } else {
        0.0
    };
    near(off(lat)).max(mer)
}

/// An OKLCH colour as 8-bit sRGB; the hue in degrees.
fn oklch(light: f64, chroma: f64, hue: f64) -> [u8; 3] {
    let (s, c) = libm::sincos(hue.to_radians());
    let (a, b) = (chroma * c, chroma * s);
    let [l, m, s] = [
        light + 0.3963377774 * a + 0.2158037573 * b,
        light - 0.1055613458 * a - 0.0638541728 * b,
        light - 0.0894841775 * a - 1.291485548 * b,
    ]
    .map(|v| v * v * v);
    [
        4.0767416621 * l - 3.3077115913 * m + 0.2309699292 * s,
        -1.2684380046 * l + 2.6097574011 * m - 0.3413193965 * s,
        -0.0041960863 * l - 0.7034186147 * m + 1.707614701 * s,
    ]
    .map(|v| {
        let v = v.clamp(0.0, 1.0);
        let s = if v <= 0.003_130_8 {
            12.92 * v
        } else {
            1.055 * libm::pow(v, 1.0 / 2.4) - 0.055
        };
        (255.0 * s + 0.5) as u8
    })
}

impl Palette {
    /// Light of temperature `t` and luminance `lum` at rest, seen at `g`.
    fn glow(&self, lum: f64, t: f64, g: f64) -> Rgb {
        let (rest, seen) = (self.bb.rgby(t), self.bb.rgby(g * t));
        let k = if rest[3] > 0.0 { lum / rest[3] } else { 0.0 };
        [k * seen[0], k * seen[1], k * seen[2]]
    }

    /// [`glow`](Palette::glow), or with `even` its [`hue`](BlackbodyTable::hue) at the luminance `lum`.
    fn shone(&self, lum: f64, t: f64, g: f64, even: bool) -> Rgb {
        if !even {
            return self.glow(lum, t, g);
        }
        self.bb.hue(g * t).map(|c| lum * c)
    }

    /// Our sky: the kit's stars, a cloudy band, and a blue grid every 15°.
    pub fn sky(&self, d: &[f64; 3], g: f64) -> Rgb {
        self.heaven(d, d, g, false, 1)
    }
    /// `d` is the direction in the sky, and `net` in its grid.
    fn heaven(&self, d: &[f64; 3], net: &[f64; 3], g: f64, even: bool, grid: u8) -> Rgb {
        let shade = if even { Shade::Hue } else { Shade::Blackbody };
        let s = self.stars.colour_shaded(*d, g, shade, &self.bb);
        let [lum, t] = self.clouds(d);
        let b = self.shone(lum, t, g, even);
        let mut c = [s[0] * 1.6 + b[0], s[1] * 1.6 + b[1], s[2] * 1.6 + b[2]];
        if self.grid && grid > 0 {
            let mut near = lines(net, 15.0, 0.16);
            if grid > 1 {
                near = near.max(0.45 * lines(net, 5.0, 0.11));
            }
            let l = self.shone(0.10 * near, 14000.0, g, even);
            for i in 0..3 {
                c[i] += l[i];
            }
        }
        c
    }

    /// The sky behind something else that is to be seen, without a shift: what there is of it, and a grid whose lines are `step` degrees apart, or none for 0.
    pub fn behind(&self, d: &[f64; 3], what: Behind, step: f64) -> Rgb {
        let mut c = match what {
            Behind::Stars | Behind::Clouds => {
                let s = self
                    .stars
                    .colour_shaded(*d, 1.0, Shade::Blackbody, &self.bb);
                let b = match what {
                    Behind::Clouds => {
                        let [lum, t] = self.clouds(d);
                        self.glow(lum, t, 1.0)
                    }
                    _ => [0.0; 3],
                };
                core::array::from_fn(|i| 1.6 * s[i] + b[i])
            }
            Behind::Chequers => {
                let lat = asin(d[2].clamp(-1.0, 1.0)).to_degrees();
                let lon = atan2(d[1], d[0]).to_degrees();
                let odd = (floor(lat / CHEQUER) + floor(lon / CHEQUER)) as i64 & 1;
                let of = QUARTERS[((floor(lon / 90.0) as i64) & 3) as usize];
                of.map(|v| if odd == 1 { 0.25 * v } else { v })
            }
            Behind::Nothing => [0.0; 3],
        };
        if step > 0.0 {
            let l = self.glow(0.10 * lines(d, step, 0.16), 14000.0, 1.0);
            for i in 0..3 {
                c[i] += l[i];
            }
        }
        c
    }

    /// The clouds of [`sky`](Palette::sky) at rest: luminance and temperature.
    pub fn clouds(&self, d: &[f64; 3]) -> [f64; 2] {
        let axis = unit(AXIS);
        let h = dot(d, &axis);
        let n = cloud(d, 3.0);
        let band = exp(-(h / 0.24) * (h / 0.24)) * n * n * n * 0.62 + 0.002;
        let dark = exp(-(h / 0.09) * (h / 0.09)) * (cloud(d, 7.0) - 0.4).max(0.0) * 4.0;
        let t = 4600.0 + 9000.0 * cloud(&[d[2], d[0], d[1]], 2.0);
        [band * (1.0 - dark.min(0.85)), t]
    }
    /// The stars and the blackbodies, for a renderer of its own.
    pub fn stock(&self) -> (&Sky, &BlackbodyTable) {
        (&self.stars, &self.bb)
    }

    /// The other universe's sky: green-gold clouds and other stars, so that nobody takes it for ours.
    pub fn other_sky(&self, d: &[f64; 3], g: f64) -> Rgb {
        let e = [-d[1], d[2], -d[0]];
        let s = self.stars.colour_shaded(e, g, Shade::Blackbody, &self.bb);
        let n = cloud(&e, 2.0);
        let m = cloud(&[e[1], e[2], e[0]], 3.0);
        let k = (n - 0.40).max(0.0) * 1.5;
        let base = self.glow(1.0, 6500.0, g)[1];
        // from green to violet
        let w = ((m - 0.35) * 4.0).clamp(0.0, 1.0);
        let tint = [0.15 + 0.75 * w, 0.85 - 0.65 * w, 0.55 + 0.4 * w];
        let mut c: Rgb =
            core::array::from_fn(|i| 0.8 * s[i] + (k * k * 1.6 + 0.004) * tint[i] * base);
        if self.grid {
            let l = self.glow(0.12 * lines(d, 15.0, 0.2), 2600.0, g);
            for i in 0..3 {
                c[i] += l[i];
            }
        }
        c
    }

    /// The dust, or the ball: one temperature, mottled, with darker lines every 15° and every 45° a wide one, so that the
    /// far side and its repeats can be told from the near side.
    pub fn surface(&self, d: &[f64; 3], g: f64) -> Rgb {
        self.ball(d, self.dust, g, false)
    }
    /// How bright a ball is at a place on it, before its lines are drawn.
    pub fn mottle(&self, d: &[f64; 3]) -> f64 {
        (0.55 + 0.9 * (cloud(d, 5.0) - 0.45)).clamp(0.1, 1.0)
    }
    fn ball(&self, d: &[f64; 3], t: f64, g: f64, even: bool) -> Rgb {
        let mut k = self.mottle(d);
        if self.grid {
            k *= 1.0 - 0.7 * lines(d, 15.0, 0.55);
            k *= 1.0 - 0.8 * lines(d, 45.0, 1.1);
        }
        self.shone(k, t, g, even)
    }

    /// The ship: a lit ball, banded across its axis of flight, its bow (+x) gold and its stern dark blue.
    pub fn ship(&self, d: &[f64; 3], g: f64) -> Rgb {
        self.hull(Hull::Ball, d, g, false)
    }
    /// The ship of either shape.
    fn hull(&self, hull: Hull, d: &[f64; 3], g: f64, even: bool) -> Rgb {
        if hull == Hull::Rocket {
            let [lum, t] = Hull::ink(d);
            return self.shone(lum, t, g, even);
        }
        let lat = asin(d[0].clamp(-1.0, 1.0)).to_degrees();
        let band = sin(lat.to_radians() * 9.0) > 0.0;
        let t = if lat > 0.0 {
            self.hull * 0.75
        } else {
            self.hull * 1.6
        };
        let k = if lat.abs() > 62.0 {
            1.4
        } else if band {
            0.9
        } else {
            0.22
        };
        self.shone(k, t, g, even)
    }

    /// The colour of a hit; `ship` says whether a [`Fate::Surface`] is a hull.
    pub fn colour(&self, h: &Hit, ship: bool) -> Rgb {
        match h.fate {
            Fate::Dark => [0.0; 3],
            Fate::Sky => self.sky(&h.dir, h.g),
            Fate::OtherSky => self.other_sky(&h.dir, h.g),
            Fate::Surface if ship => self.ship(&h.dir, h.g),
            Fate::Surface => self.surface(&h.dir, h.g),
        }
    }

    /// What a ray of a [`voyage`](crate::voyage) meets. The worlds are the ball again, the origin bluish and the destination
    /// reddish, and the ink on them turns once in [`TURN`]: a clock that is read from afar.
    pub fn trip(&self, h: &Seen) -> Rgb {
        self.scene(h, &Ink::default())
    }
    /// [`trip`](Palette::trip) in another ink. [`Shift::Map`] is not one of light, so here it is as at rest: [`chart`](Palette::chart) makes it.
    pub fn scene(&self, h: &Seen, ink: &Ink) -> Rgb {
        let even = ink.shift == Shift::Hue;
        let g = match ink.shift {
            Shift::Seen | Shift::Hue => h.g,
            Shift::Map | Shift::Off => 1.0,
        };
        let turned = || {
            let a = -core::f64::consts::TAU * h.left / TURN;
            let (s, c) = (sin(a), cos(a));
            [
                c * h.dir[0] - s * h.dir[1],
                s * h.dir[0] + c * h.dir[1],
                h.dir[2],
            ]
        };
        match h.what {
            What::Dark => [0.0; 3],
            // at a thousandth of its frequency the hottest star shines at 30 K
            _ if h.g < 1e-3 => [0.0; 3],
            What::Sky => {
                let [x, y, z] = h.dir;
                let [c, s] = ROLL;
                let d = if ink.rolled {
                    [x, c * y + s * z, c * z - s * y]
                } else {
                    h.dir
                };
                self.heaven(&d, &h.dir, g, even, ink.grid)
            }
            What::Ship => self.hull(ink.hull, &h.dir, g, even),
            What::Origin => self.ball(&turned(), 9500.0, g, even),
            What::Destination => self.ball(&turned(), 3600.0, g, even),
        }
    }
    /// The colour for [`Shift::Map`]: full at a quarter and at four times the frequency, in the hues that the kits' labs use for it. It is a scale and no light,
    /// and what was not seen at all stays black.
    pub fn chart(&self, h: &Seen, ink: &Ink) -> [u8; 3] {
        if h.what == What::Dark || h.g < 1e-3 {
            return [0; 3];
        }
        let c = self.tone(self.scene(h, ink));
        let y = (0.2126 * c[0] as f64 + 0.7152 * c[1] as f64 + 0.0722 * c[2] as f64) / 255.0;
        let x = (0.5 * libm::log2(h.g)).clamp(-1.0, 1.0);
        let light = 0.26 + 0.6 * y;
        let chroma = 0.17 * libm::pow(fabs(x), 0.55) * (4.0 * light * (1.15 - light)).min(1.0);
        oklch(light, chroma, if x > 0.0 { 255.0 } else { 28.0 })
    }

    /// Eight-bit sRGB. The brightness goes through `L → ln(1 + kL)/ln(1 + 60k)`, since a shift by 3 is a factor of a
    /// hundred in brightness; the hue is kept until a channel is full, then runs to white.
    pub fn tone(&self, c: Rgb) -> [u8; 3] {
        let k = 6.0 * self.exposure;
        let y = 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2];
        let y = y.max(1e-9);
        let out = log(1.0 + k * y) / log(1.0 + 60.0 * k);
        let mut q = c.map(|v| (v / y * out).max(0.0));
        let top = q[0].max(q[1]).max(q[2]);
        if top > 1.0 {
            let t = (out.min(1.0) - 1.0) / (out.min(1.0) - top - 1e-12);
            q = q.map(|v| (out.min(1.0) + (v - out.min(1.0)) * t.clamp(0.0, 1.0)).clamp(0.0, 1.0));
        }
        q.map(|v| {
            let s = if v <= 0.003_130_8 {
                12.92 * v
            } else {
                1.055 * libm::pow(v, 1.0 / 2.4) - 0.055
            };
            (s * 255.0 + 0.5) as u8
        })
    }

    /// A picture from the hits of a camera's rays: the mean light of each pixel's, then [`tone`](Palette::tone).
    pub fn picture(&self, cam: &Camera, hits: &[Hit], ship: bool) -> Vec<u8> {
        self.repaint(cam, hits, ship, None)
    }

    /// [`picture`](Palette::picture), but pixels whose rays all end as they did in an earlier picture are copied from it.
    pub fn repaint(
        &self,
        cam: &Camera,
        hits: &[Hit],
        ship: bool,
        old: Option<(&[Hit], &[u8])>,
    ) -> Vec<u8> {
        self.develop(cam, hits, |h| self.colour(h, ship), old)
    }

    /// The same for hits of any kind, given their colour.
    pub fn develop<H: PartialEq + Sync>(
        &self,
        cam: &Camera,
        hits: &[H],
        colour: impl Fn(&H) -> Rgb + Sync,
        old: Option<(&[H], &[u8])>,
    ) -> Vec<u8> {
        let s2 = cam.ss * cam.ss;
        assert_eq!(hits.len(), cam.rays());
        let px: Vec<[u8; 3]> = (0..cam.w * cam.h)
            .into_par_iter()
            .map(|p| {
                if let Some((h, px)) = old {
                    let r = p * s2..(p + 1) * s2;
                    if h[r.clone()] == hits[r] {
                        return [px[3 * p], px[3 * p + 1], px[3 * p + 2]];
                    }
                }
                let mut c = [0.0; 3];
                for s in 0..s2 {
                    if cam.ray(p * s2 + s).is_some() {
                        let q = colour(&hits[p * s2 + s]);
                        for i in 0..3 {
                            c[i] += q[i] / s2 as f64;
                        }
                    }
                }
                self.tone(c)
            })
            .collect();
        px.concat()
    }
}

/// Binary PPM.
pub fn ppm(w: usize, h: usize, px: &[u8]) -> Vec<u8> {
    let mut o = format!("P6\n{w} {h}\n255\n").into_bytes();
    o.extend_from_slice(px);
    o
}
