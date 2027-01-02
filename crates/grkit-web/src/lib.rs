//! GRKit in a browser, for the labs on the site (`labs/`).
//!
//! [`orbits`], [`lens`], [`gas`], [`falling`], [`trip`], [`merger`], [`generator`] and [`waves`] are ordinary Rust and hold what the labs need of the other crates. This file is the way in from
//! JavaScript: a plain C ABI without generated glue, as SRKit's is. Numbers go in as `f64`, and what comes back is the return value or
//! lies in a buffer: numbers at [`gr_out`], pixels at [`gr_pixels`]. Lists go in at [`gr_in`]. All three move when they grow, so their addresses are asked for after
//! each call. The module imports nothing. `labs/kit/gr.js` is the other side.
//!
//! There is no `unsafe` block here: `#[no_mangle]` only fixes the names.

// `!(x > 0)` deliberately catches NaN, and a call from JavaScript has as many arguments as it has numbers.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::too_many_arguments)]

pub mod clouds;
pub mod falling;
pub mod fluid;
pub mod gas;
pub mod generator;
pub mod lens;
pub mod merger;
pub mod orbits;
pub mod trip;
pub mod waves;

use grkit_exotic::camera::{cross, Lens};
use grkit_exotic::hull::{FIN, LAMP, PROFILE};
use grkit_exotic::paint::{Behind, Ink, Palette, Shift, ROLL};
use grkit_exotic::voyage::{Eye, Seen, Voyage, What};
use grkit_methods::coalescence::{Came, Coalescence, BLEND};
use grkit_methods::falling::edges;
use grkit_methods::gas::Lit;
use grkit_render::shift::BlackbodyTable;
use grkit_warp::Flow;
use grkit_waves::earth::{axes, direction, RADIUS};
use grkit_waves::locate::{crossings, piece};
use grkit_waves::noise::Dice;
use std::cell::{Cell, OnceCell, RefCell};

/// Goes up when a call changes its meaning, so that a page never uses an older module.
pub const ABI: u32 = 8;

/// The last picture of a view, whose pixels are taken over where nothing changed.
struct Kept {
    size: (usize, usize),
    ink: Ink,
    seen: Vec<Seen>,
    rgb: Vec<u8>,
}

thread_local! {
    static OUT: RefCell<Vec<f64>> = const { RefCell::new(Vec::new()) };
    static IN: RefCell<Vec<f64>> = const { RefCell::new(Vec::new()) };
    static PIXELS: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
    static PALETTE: OnceCell<Palette> = const { OnceCell::new() };
    static MERGER: RefCell<Option<([f64; 4], Coalescence)>> = const { RefCell::new(None) };
    static FALL: RefCell<Option<falling::Run>> = const { RefCell::new(None) };
    static FLOW: RefCell<Option<fluid::Flow>> = const { RefCell::new(None) };
    static MEETING: RefCell<Option<clouds::Run>> = const { RefCell::new(None) };
    static ASIDE: RefCell<Vec<Aside>> = const { RefCell::new(Vec::new()) };
    static CHOSEN: Cell<gas::Chosen> = const { Cell::new(gas::Chosen::USUAL) };
    static SCENE: RefCell<Option<waves::Scene>> = const { RefCell::new(None) };
    static EARS: RefCell<Vec<Option<waves::Ear>>> = const { RefCell::new(Vec::new()) };
    static LAND: OnceCell<Vec<u8>> = const { OnceCell::new() };
    static KEPT: RefCell<[Option<Kept>; 6]> = const { RefCell::new([const { None }; 6]) };
}

fn give(numbers: impl IntoIterator<Item = f64>) -> usize {
    OUT.with_borrow_mut(|o| {
        o.clear();
        o.extend(numbers);
        o.len()
    })
}

#[no_mangle]
pub extern "C" fn gr_abi() -> u32 {
    ABI
}
#[no_mangle]
pub extern "C" fn gr_out() -> *const f64 {
    OUT.with_borrow(|o| o.as_ptr())
}
#[no_mangle]
pub extern "C" fn gr_pixels() -> *const u8 {
    PIXELS.with_borrow(|p| p.as_ptr())
}

/// Room for `n` numbers that a later call takes in.
#[no_mangle]
pub extern "C" fn gr_in(n: u32) -> *mut f64 {
    IN.with_borrow_mut(|v| {
        v.clear();
        v.resize(n as usize, 0.0);
        v.as_mut_ptr()
    })
}

// --- orbits ---------------------------------------------------------------------------------------------------------------

/// [`orbits::places`]: seven numbers.
#[no_mangle]
pub extern "C" fn gr_places(a: f64) -> usize {
    give(orbits::places(a))
}
/// [`orbits::Throw::follow`]: how it ends, then five numbers a row. 0 numbers if there is no such throw.
#[no_mangle]
pub extern "C" fn gr_orbit(
    a: f64,
    r: f64,
    speed: f64,
    heading: f64,
    rounds: u32,
    away: f64,
    rows: u32,
) -> usize {
    let throw = orbits::Throw {
        a,
        r,
        speed,
        heading,
    };
    match throw.follow(rounds as usize, away, rows as usize) {
        None => give([]),
        Some((rows, end)) => give(
            [end as u32 as f64]
                .into_iter()
                .chain(rows.iter().flat_map(|w| [w.tau, w.t, w.r, w.far, w.near])),
        ),
    }
}
/// [`orbits::Throw::facts`], and the advance by `6π/p`: seven numbers, or none.
#[no_mangle]
pub extern "C" fn gr_facts(a: f64, r: f64, speed: f64, heading: f64) -> usize {
    let throw = orbits::Throw {
        a,
        r,
        speed,
        heading,
    };
    match throw.facts() {
        None => give([]),
        Some(f) => {
            let slow = orbits::slow_advance(f.near, f.far);
            give([
                f.energy, f.momentum, f.near, f.far, f.advance, f.period, slow,
            ])
        }
    }
}
#[no_mangle]
pub extern "C" fn gr_circular_speed(a: f64, r: f64, with: u32) -> f64 {
    orbits::circular_speed(a, r, with != 0)
}
/// [`orbits::Throw::newton_path`]: `n` points, x and y of each.
#[no_mangle]
pub extern "C" fn gr_newton(a: f64, r: f64, speed: f64, heading: f64, reach: f64, n: u32) -> usize {
    let throw = orbits::Throw {
        a,
        r,
        speed,
        heading,
    };
    give(throw.newton_path(reach, n as usize).concat())
}
/// [`orbits::barrier`] at `n` radii, evenly from `from` to `to`.
#[no_mangle]
pub extern "C" fn gr_barrier(a: f64, l: f64, from: f64, to: f64, n: u32) -> usize {
    let step = (to - from) / (n.max(2) - 1) as f64;
    give((0..n).map(|i| orbits::barrier(a, l, from + step * i as f64)))
}

/// GM/c² in kilometres and GM/c³ in seconds, for a hole of that many Suns, by SRKit's constants.
#[no_mangle]
pub extern "C" fn gr_unit(suns: f64) -> usize {
    use srkit_core::units::{C, GM_SUN};
    let seconds = suns * GM_SUN / (C * C * C);
    give([1e-3 * C * seconds, seconds])
}

// --- the lens -------------------------------------------------------------------------------------------------------------

/// The edge of the shadow, the blueshift of the sky, the ring of the textbook's thin lens, then [`lens::Eye::table`] with `n` rows.
#[no_mangle]
pub extern "C" fn gr_lens(r: f64, n: u32) -> usize {
    match lens::Eye::new(r) {
        None => give([]),
        Some(e) => give(
            [e.edge(), e.raised(), lens::thin_ring(r)]
                .into_iter()
                .chain(e.table(n.max(2) as usize)),
        ),
    }
}
/// For `n` values of `β`, evenly from 0 to π: where the first image is, its [spread](lens::Eye::spread), and both for the second.
#[no_mangle]
pub extern "C" fn gr_images(r: f64, n: u32) -> usize {
    let Some(e) = lens::Eye::new(r) else {
        return give([]);
    };
    let step = std::f64::consts::PI / (n.max(2) - 1) as f64;
    give((0..n).flat_map(|i| {
        let beta = step * i as f64;
        let (one, two) = (e.image(beta, 0), e.image(beta, 1));
        [one, e.spread(one), two, e.spread(two)]
    }))
}
/// One image: where, its spread, and the angle that its light was bent by.
#[no_mangle]
pub extern "C" fn gr_image(r: f64, beta: f64, order: u32) -> usize {
    match lens::Eye::new(r) {
        None => give([]),
        Some(e) => {
            let theta = e.image(beta, order as usize);
            give([theta, e.spread(theta), e.bend(theta)])
        }
    }
}
/// `β` for a ray seen at `theta`.
#[no_mangle]
pub extern "C" fn gr_beta(r: f64, theta: f64) -> f64 {
    lens::Eye::new(r).map_or(f64::NAN, |e| e.beta(theta))
}
/// [`lens::Eye::path`]: two numbers a point.
#[no_mangle]
pub extern "C" fn gr_path(r: f64, theta: f64, far: f64, n: u32) -> usize {
    match lens::Eye::new(r) {
        None => give([]),
        Some(e) => give(e.path(theta, far, n as usize).into_iter().flatten()),
    }
}

// --- the trip -------------------------------------------------------------------------------------------------------------

fn voyage(v: f64, length: f64, natario: u32) -> Option<Voyage> {
    let flow = if natario != 0 {
        Flow::Natario
    } else {
        Flow::Alcubierre
    };
    trip::trip(v, length, flow)
}
/// What a shader needs of the scene, for one view that is `wide` degrees from side to side: the eye's place (not a number aboard), the camera's axes, ahead, to the right and up, tan of
/// half of its width, the two worlds with their radii, and the bubble's inside, outside, ship, ramp and stop: 26 numbers.
#[no_mangle]
pub extern "C" fn gr_scene(v: f64, length: f64, view: u32, wide: f64) -> usize {
    let (Some(s), Some(&who)) = (voyage(v, length, 0), trip::View::ALL.get(view as usize)) else {
        return give([]);
    };
    let eye = match trip::eye(&s, who) {
        Eye::At(p) => p,
        Eye::Traveller => [f64::NAN; 3],
    };
    let cam = trip::camera(&s, who, wide, 16, 9, 1);
    let Lens::Flat(fov) = cam.lens else {
        return give([]);
    };
    let worlds = s
        .worlds
        .iter()
        .flat_map(|w| [w.at[0], w.at[1], w.at[2], w.radius]);
    let axes = [cam.look, cross(&cam.look, &cam.up), cam.up].concat();
    give(
        eye.into_iter()
            .chain(axes)
            .chain([libm::tan(0.5 * fov.to_radians())])
            .chain(worlds)
            .chain([s.inner, s.outer, s.ship, s.ramp, s.stop()]),
    )
}
/// What each ray of a view ends on, to hold a shader against: what (0 dark, 1 sky, 2 ship, 3 origin, 4 destination), when its light left, the
/// frequency ratio and the direction, six numbers for each pixel.
#[no_mangle]
pub extern "C" fn gr_hits(
    v: f64,
    length: f64,
    natario: u32,
    view: u32,
    wide: f64,
    t: f64,
    w: u32,
    h: u32,
    fine: f64,
) -> usize {
    let (Some(s), Some(&who)) = (
        voyage(v, length, natario),
        trip::View::ALL.get(view as usize),
    ) else {
        return give([]);
    };
    let cam = trip::camera(&s, who, wide, w as usize, h as usize, 1);
    give((0..cam.rays()).filter_map(|i| cam.ray(i)).flat_map(|d| {
        let q = trip::ray(&s, who, t, &d, fine);
        [
            q.what as u32 as f64,
            q.left,
            q.g,
            q.dir[0],
            q.dir[1],
            q.dir[2],
        ]
    }))
}
/// The clouds of the sky and the ink of the balls as a map, `w` by `h` for all directions, longitude −180° to 180° across and latitude −90° to 90° up:
/// luminance, temperature over 10⁴ K, and the brightness of a ball, for `rows` rows from `row`.
#[no_mangle]
pub extern "C" fn gr_clouds(w: u32, h: u32, row: u32, rows: u32) -> usize {
    use std::f64::consts::PI;
    PALETTE.with(|p| {
        let p = p.get_or_init(Palette::default);
        give((row..(row + rows).min(h)).flat_map(|j| {
            let (s, c) = libm::sincos(PI * ((j as f64 + 0.5) / h as f64 - 0.5));
            (0..w).flat_map(move |i| {
                let (y, x) = libm::sincos(PI * (2.0 * (i as f64 + 0.5) / w as f64 - 1.0));
                let d = [c * x, c * y, s];
                let [lum, t] = p.clouds(&d);
                [lum, 1e-4 * t, p.mottle(&d)]
            })
        }))
    })
}
/// The sky's stars, five numbers each: direction, brightness, temperature. In order of cells of 2° by 2°.
#[no_mangle]
pub extern "C" fn gr_stars() -> usize {
    PALETTE.with(|p| {
        let stars = p.get_or_init(Palette::default).stock().0.stars();
        give(
            stars
                .iter()
                .flat_map(|s| [s.0[0], s.0[1], s.0[2], s.1, s.2]),
        )
    })
}
/// Blackbodies at `n` temperatures from `from` to `to` K, evenly in the logarithm: linear sRGB over its luminance, and ln of that.
#[no_mangle]
pub extern "C" fn gr_blackbody(from: f64, to: f64, n: u32) -> usize {
    PALETTE.with(|p| {
        let bb = p.get_or_init(Palette::default).stock().1;
        let step = libm::log(to / from) / (n.max(2) - 1) as f64;
        give((0..n).flat_map(|i| {
            let [r, g, b, y] = bb.rgby(from * libm::exp(step * i as f64));
            [r / y, g / y, b / y, libm::log(y)]
        }))
    })
}
/// Where the ship is and how fast it goes at `n` times, evenly from `from` to `to`; before them the time of the stop.
#[no_mangle]
pub extern "C" fn gr_trip(v: f64, length: f64, from: f64, to: f64, n: u32) -> usize {
    let Some(s) = voyage(v, length, 0) else {
        return give([]);
    };
    let step = (to - from) / (n.max(2) - 1) as f64;
    give([s.stop()].into_iter().chain((0..n).flat_map(|i| {
        let t = from + step * i as f64;
        [s.place(t), s.speed(t)]
    })))
}
/// What a view shows at time `t`: `w × h` pixels RGBA at [`gr_pixels`], and for the ship, the origin and the destination five numbers
/// each, as [`trip::Told`] has them, the ship's with the rays that are [`trip::aimed`] at it. `view` counts as in [`trip::View::ALL`]. The trip's pictures are painted as the films are, `shift` counting as in
/// [`Shift`], and with the sky's `grid` as [`Ink::grid`] counts it.
#[no_mangle]
pub extern "C" fn gr_look(
    v: f64,
    length: f64,
    natario: u32,
    view: u32,
    wide: f64,
    t: f64,
    w: u32,
    h: u32,
    fine: f64,
    shift: u32,
    grid: u32,
) -> usize {
    let (Some(s), Some(&who)) = (
        voyage(v, length, natario),
        trip::View::ALL.get(view as usize),
    ) else {
        return give([]);
    };
    let size = (w as usize, h as usize);
    let cam = trip::camera(&s, who, wide, size.0, size.1, 1);
    let ink = Ink {
        hull: s.hull,
        shift: [Shift::Seen, Shift::Hue, Shift::Map, Shift::Off][(shift as usize).min(3)],
        grid: grid.min(2) as u8,
        rolled: true,
    };
    let seen = trip::look(&s, who, t, &cam, fine);
    let aimed = trip::aimed(&s, who, t, &cam, fine);
    KEPT.with_borrow_mut(|kept| {
        let slot = &mut kept[view as usize];
        let old = slot
            .as_ref()
            .filter(|k| k.size == size && k.ink == ink)
            .map(|k| (&k.seen[..], &k.rgb[..]));
        let rgb = PALETTE.with(|p| {
            let p = p.get_or_init(Palette::default);
            if ink.shift == Shift::Map {
                return seen.iter().flat_map(|h| p.chart(h, &ink)).collect();
            }
            p.develop(&cam, &seen, |h| p.scene(h, &ink), old)
        });
        PIXELS.with_borrow_mut(|px| {
            px.clear();
            px.extend(rgb.chunks_exact(3).flat_map(|c| [c[0], c[1], c[2], 255]));
        });
        let n = give(
            [What::Ship, What::Origin, What::Destination]
                .iter()
                .flat_map(|&what| {
                    let more = if what == What::Ship { &aimed[..] } else { &[] };
                    let d = trip::told(&[&seen, more].concat(), what);
                    [d.share, d.left[0], d.left[1], d.left[2], d.g]
                }),
        );
        *slot = Some(Kept {
            size,
            ink,
            seen,
            rgb,
        });
        n
    })
}

/// [`lens::Eye::ways`] of `2n` rows of `m` numbers, for the gas round the hole.
#[no_mangle]
pub extern "C" fn gr_lens_ways(r: f64, n: u32, m: u32) -> usize {
    match lens::Eye::new(r) {
        None => give([]),
        Some(e) => give(e.ways(n as usize, m as usize)),
    }
}
/// [`lens::Eye::stops`] of `2n` rows, four numbers each, for gas that reaches from `from` out to `to`.
#[no_mangle]
pub extern "C" fn gr_lens_stops(r: f64, from: f64, to: f64, n: u32) -> usize {
    match lens::Eye::new(r) {
        None => give([]),
        Some(e) => give(e.stops(n as usize, from, to).concat()),
    }
}
/// The gas round the hole of the lens from the radius `from`, or the last stable orbit where that is further out, to the radius `to`: its inner edge, then `n` rows of [`gas::round_one`], four numbers each, then its
/// [clumps](gas::clumps), four numbers each.
#[no_mangle]
pub extern "C" fn gr_lens_gas(r: f64, from: f64, to: f64, n: u32) -> usize {
    let from = from.max(grkit_render::shift::isco(0.0));
    if !(r > 3.0 && to > from) {
        return give([]);
    }
    let round = |r: f64| 1.0 / (r * libm::sqrt(r));
    give(
        [from]
            .into_iter()
            .chain(gas::round_one(r, from, to, n as usize).concat())
            .chain(gas::clumps(5, from, to, round).concat()),
    )
}
/// The ship's outline for a shader: how many corners the body has, two numbers for each from the bow to the stern, the four corners of a fin, and the
/// place of the lamp that it is shaded for, and cosine and sine of the sky's roll about the path.
#[no_mangle]
pub extern "C" fn gr_hull() -> usize {
    give(
        [PROFILE.len() as f64]
            .into_iter()
            .chain(PROFILE.into_iter().flatten())
            .chain(FIN.into_iter().flatten())
            .chain(LAMP)
            .chain(ROLL),
    )
}
/// The sky round the ship, as [`trip::around`] has it: two numbers for each of `n` angles.
#[no_mangle]
pub extern "C" fn gr_around(v: f64, length: f64, natario: u32, t: f64, n: u32, fine: f64) -> usize {
    let Some(s) = voyage(v, length, natario) else {
        return give([]);
    };
    give(trip::around(&s, t, n as usize, fine).into_iter().flatten())
}
/// Flashes of light on the axis, `n` of them, one every `every` from the time `from` on and followed until `until`. `who` sends them: 0 the ship, towards the origin, 1 the
/// ship, towards the destination, 2 the origin and 3 the destination, towards the ship. For each the three times of [`trip::Ping`], how many corners its way and that of its echo have, and
/// those corners, time and place. With `ways` 0 the times, and then only [`trip::Ping::radar`].
#[no_mangle]
pub extern "C" fn gr_pings(
    v: f64,
    length: f64,
    who: u32,
    from: f64,
    every: f64,
    n: u32,
    until: f64,
    ways: u32,
) -> usize {
    let Some(s) = voyage(v, length, 0) else {
        return give([]);
    };
    give((0..n).flat_map(|i| {
        let sent = from + every * i as f64;
        let p = match who {
            0 | 1 => trip::ping(&s, sent, who == 1, until),
            _ => trip::flash(&s, sent, who == 3, until),
        };
        let mut all = vec![p.sent, p.met, p.back];
        if ways != 0 {
            all.extend([p.out.len() as f64, p.echo.len() as f64]);
            all.extend(p.out.into_iter().chain(p.echo).flatten());
        } else {
            all.extend(p.radar(who == 1));
        }
        all
    }))
}

// --- the merger -----------------------------------------------------------------------------------------------------------

/// Works out a binary, and keeps it for the calls below: mass ratio, 1 or more, the spins of the heavier and the lighter hole, and how many
/// rounds before the peak it begins. Gives when it begins and ends, the remnant's mass and spin, the frequency and damping of its mode,
/// the greatest power and when, the energy that the signal carries from the beginning on, the shares of the two masses, and the radius of the remnant's horizon: 12 numbers.
/// None where the model of the signal does not hold.
#[no_mangle]
pub extern "C" fn gr_merger(ratio: f64, chi1: f64, chi2: f64, orbits: f64) -> usize {
    MERGER.with_borrow_mut(|kept| {
        let key = [ratio, chi1, chi2, orbits];
        if kept.as_ref().map(|k| k.0) != Some(key) {
            *kept =
                Coalescence::new(ratio, chi1, chi2, orbits, merger::AFTER + 2.0).map(|c| (key, c));
        }
        let Some((_, c)) = kept else {
            return give([]);
        };
        let (s, m) = (&c.signal, &c.model);
        let top = (0..s.power.len()).fold(0, |b, k| if s.power[k] > s.power[b] { k } else { b });
        let shown = ((c.start - s.from) / s.step) as usize;
        let energy: f64 = s.power[shown..].iter().sum::<f64>() * s.step;
        give([
            c.start,
            merger::AFTER,
            m.mass,
            m.chi,
            m.mode[0],
            m.mode[1],
            s.power[top],
            s.from + s.step * top as f64,
            energy,
            m.m1,
            m.m2,
            m.mass * (1.0 + libm::sqrt(1.0 - m.chi * m.chi)),
        ])
    })
}
fn kept<T: IntoIterator<Item = f64>>(f: impl FnOnce(&Coalescence) -> T) -> usize {
    MERGER.with_borrow(|k| match k {
        Some((_, c)) => give(f(c)),
        None => give([]),
    })
}
/// [`merger::now`] at `n` times, evenly from `from` to `to`, and after each the strain that an observer gets, [`merger::seen`]: eight numbers.
#[no_mangle]
pub extern "C" fn gr_merger_signal(from: f64, to: f64, n: u32, tilt: f64, turn: f64) -> usize {
    let step = (to - from) / (n.max(2) - 1) as f64;
    kept(|c| {
        (0..n)
            .flat_map(|i| {
                let it = merger::now(c, from + step * i as f64);
                let h = merger::seen(it[0], it[1], tilt, turn);
                it.into_iter().chain(h)
            })
            .collect::<Vec<_>>()
    })
}
/// The two holes at the time `t`: for each its place in the plane of the orbit, its mass and the radius of its horizon at rest.
#[no_mangle]
pub extern "C" fn gr_merger_holes(t: f64) -> usize {
    kept(|c| {
        let two = c.two(t);
        (0..2).flat_map(move |k| {
            let (m, a) = (two.m[k], two.a[k]);
            [
                two.at[k][0],
                two.at[k][1],
                m,
                m + libm::sqrt((m * m - a * a).max(0.0)),
            ]
        })
    })
}
/// The way of the separation as a texture: the time of its first row, the step, and then four numbers a row, place and rate.
#[no_mangle]
pub extern "C" fn gr_merger_way() -> usize {
    kept(|c| {
        [c.signal.from, c.signal.step]
            .into_iter()
            .chain(c.way().iter().flatten().copied())
            .collect::<Vec<_>>()
    })
}
/// What a shader needs of an eye: its time and place, its axes, its four lowered axes, then of the binary both masses, both spins
/// over mass, both radii of capture, the same three of the remnant, and when the one turns into the other: 36 numbers. `far` is how
/// far it hovers from the middle.
#[no_mangle]
pub extern "C" fn gr_merger_scene(t: f64, tilt: f64, turn: f64, far: f64) -> usize {
    kept(|c| {
        let (eye, m) = (merger::eye(c, t, tilt, turn, far), &c.model);
        let (one, two) = (c.catches(BLEND[0]), c.catches(BLEND[1]));
        [eye.t]
            .into_iter()
            .chain(eye.at)
            .chain(eye.axes.concat())
            .chain(eye.lower.concat())
            .chain([
                m.m1,
                m.m2,
                m.chi1 * m.m1,
                m.chi2 * m.m2,
                one[0],
                one[1],
                m.mass,
                m.chi * m.mass,
                two[0],
                BLEND[0],
                BLEND[1],
            ])
            .collect::<Vec<_>>()
    })
}
/// Where each ray of a picture came from: a direction, or three zeros for a hole. `half` is tan of half of what the picture's lesser side shows.
#[no_mangle]
pub extern "C" fn gr_merger_rays(
    t: f64,
    tilt: f64,
    turn: f64,
    far: f64,
    half: f64,
    w: u32,
    h: u32,
    fine: f64,
) -> usize {
    kept(|c| {
        let eye = merger::eye(c, t, tilt, turn, far);
        merger::look(c, &eye, w as usize, h as usize, half, fine, None)
            .into_iter()
            .flat_map(|it| match it {
                Came::Sky(d) => d,
                _ => [0.0; 3],
            })
            .collect::<Vec<_>>()
    })
}
/// How the gas of every binary is to be from here on, until this is called again: [`gas::Chosen`], `there` being 1 for small discs, 2 for a ring and 3 for both.
#[no_mangle]
pub extern "C" fn gr_merger_gas_as(
    room: f64,
    wide: f64,
    there: u32,
    depth: f64,
    clumpy: f64,
    lean: f64,
) {
    CHOSEN.set(gas::Chosen {
        room: room.clamp(0.0, 1.0),
        wide: wide.max(1.01),
        there: [there & 1 != 0, there & 2 != 0],
        depth: depth.max(0.0),
        clumpy: clumpy.max(0.0),
        lean,
    });
}
fn painted(c: &Coalescence) -> gas::Painted {
    gas::Painted::as_chosen(c, CHOSEN.get())
}
/// The gas of the binary, for a shader: the inner edges of both small discs, their outer ones as shares of the separation, both edges of the ring, and for all three
/// the [ends of their tables](gas::Painted::low); then those tables, `n` numbers each, and then their clumps, four numbers each, whose azimuths are those at the time 0.
#[no_mangle]
pub extern "C" fn gr_merger_gas(n: u32) -> usize {
    kept(|c| {
        let it = painted(c);
        [it.gas.inner, it.gas.share, it.gas.ring]
            .concat()
            .into_iter()
            .chain(it.low)
            .chain((0..3).flat_map(|k| it.table(k, n as usize)))
            .chain(it.clumps.iter().flatten().flatten().copied())
            .collect::<Vec<_>>()
    })
}
/// As [`gr_merger_rays`] with the gas in the way: four numbers for each ray. The first is 0 for a hole, 1 for the sky and 2, 3 or 4 for gas, and the others are the direction, or for gas the
/// radius, the shift `g`, and how bright its clumps make it.
#[no_mangle]
pub extern "C" fn gr_merger_gas_rays(
    t: f64,
    tilt: f64,
    turn: f64,
    far: f64,
    half: f64,
    w: u32,
    h: u32,
    fine: f64,
) -> usize {
    kept(|c| {
        let (eye, it) = (merger::eye(c, t, tilt, turn, far), painted(c));
        merger::look(c, &eye, w as usize, h as usize, half, fine, Some(&it.gas))
            .into_iter()
            .flat_map(|ray| match ray {
                Came::Sky([x, y, z]) => [1.0, x, y, z],
                Came::Hole => [0.0; 4],
                Came::Gas(l) => [2.0 + l.which as f64, l.r, l.g, it.clumped(&l)],
            })
            .collect::<Vec<_>>()
    })
}
/// As [`gr_merger_rays`] through gas whose scale height is `high` times the radius: seven numbers for each ray. The first is 0 for a hole, or for gas that lets nothing more through, and 1 for the sky, then the direction
/// there, and then what [`gas::Painted::gather`] has gathered on the way.
#[no_mangle]
pub extern "C" fn gr_merger_thick_rays(
    t: f64,
    tilt: f64,
    turn: f64,
    far: f64,
    half: f64,
    w: u32,
    h: u32,
    fine: f64,
    high: f64,
    shifted: u32,
) -> usize {
    kept(|c| {
        let (eye, it) = (merger::eye(c, t, tilt, turn, far), painted(c));
        merger::through(
            c,
            &eye,
            w as usize,
            h as usize,
            half,
            fine,
            &it,
            high,
            shifted != 0,
        )
        .into_iter()
        .flat_map(|(end, [light, warm, through])| {
            let [k, x, y, z] = match end {
                Came::Sky([x, y, z]) => [1.0, x, y, z],
                _ => [0.0; 4],
            };
            [k, x, y, z, light, warm, through]
        })
        .collect::<Vec<_>>()
    })
}
/// The same as a picture: `w × h` pixels RGBA at [`gr_pixels`]. With `high` above 0 the gas has that scale height over the radius, and is flat otherwise. `hot` is the temperature of the hottest gas at the beginning, or 0 for none, `bright` how bright it is shown,
/// as `1 − e^(−bright)`, and with `shifted` its light is shifted. Gives 1, or 0 without a binary.
#[no_mangle]
pub extern "C" fn gr_merger_look(
    t: f64,
    tilt: f64,
    turn: f64,
    far: f64,
    half: f64,
    w: u32,
    h: u32,
    fine: f64,
    hot: f64,
    bright: f64,
    shifted: u32,
    high: f64,
) -> usize {
    MERGER.with_borrow(|k| {
        let Some((_, c)) = k else { return 0 };
        let eye = merger::eye(c, t, tilt, turn, far);
        let it = (hot > 0.0).then(|| painted(c));
        let (w, h) = (w as usize, h as usize);
        let rays: Vec<_> = match &it {
            Some(it) if high > 0.0 => {
                merger::through(c, &eye, w, h, half, fine, it, high, shifted != 0)
            }
            _ => merger::look(c, &eye, w, h, half, fine, it.as_ref().map(|it| &it.gas))
                .into_iter()
                .map(|ray| (ray, [0.0, 0.0, 1.0]))
                .collect(),
        };
        PALETTE.with(|p| {
            let p = p.get_or_init(Palette::default);
            let black = p.stock().1;
            let glow = |it: &gas::Painted, l: &Lit| {
                // the brightness is that of light of all colours, (gT)⁴, and the colour a black body's of gT
                let share =
                    libm::sqrt(it.warmth(l.which, l.r)) * if shifted != 0 { l.g } else { 1.0 };
                if hot * share < 100.0 {
                    return [0; 3];
                }
                let seen = black.rgby(hot * share);
                let k = bright * it.clumped(l) * share.powi(4) / seen[3];
                [0, 1, 2].map(|m| screen(1.0 - libm::exp(-k * seen[m].max(0.0))))
            };
            PIXELS.with_borrow_mut(|px| {
                px.clear();
                px.extend(rays.iter().flat_map(|(ray, sum)| {
                    let c = match (ray, &it) {
                        (Came::Sky(d), _) => p.tone(p.sky(d, 1.0)),
                        (Came::Gas(l), Some(it)) => glow(it, l),
                        _ => [0; 3],
                    };
                    let [r, g, b] = if sum[2] < 1.0 {
                        over(black, hot, bright, *sum, c)
                    } else {
                        c
                    };
                    [r, g, b, 255]
                }));
            });
        });
        1
    })
}
/// The run of numerical relativity with that number in [`merger::RUNS`] beside the binary: its mass ratio and spins, the mismatch, then its time and the
/// strain for an observer, three numbers a sample.
#[no_mangle]
pub extern "C" fn gr_merger_run(which: u32, tilt: f64, turn: f64) -> usize {
    kept(|c| {
        let Some(run) = merger::RUNS.get(which as usize) else {
            return vec![];
        };
        let it = merger::laid(c, run);
        [run.ratio, run.chi[0], run.chi[1], it.miss]
            .into_iter()
            .chain(it.rows.iter().flat_map(|r| {
                let h = merger::seen(r[1], r[2], tilt, turn);
                [r[0], h[0], h[1]]
            }))
            .collect()
    })
}
/// Light gathered in gas, `[light, warm, through]`, over what there is behind it: it has the colour of a black body as warm as it is on the whole.
fn over(
    black: &BlackbodyTable,
    hot: f64,
    bright: f64,
    [light, warm, through]: [f64; 3],
    behind: [u8; 3],
) -> [u8; 3] {
    let seen = black.rgby(hot * warm / light.max(1e-12));
    let k = if seen[3] > 0.0 {
        bright * light / seen[3]
    } else {
        0.0
    };
    [0, 1, 2].map(|m| {
        let v = behind[m] as f64 / 255.0;
        let line = if v < 0.040_45 {
            v / 12.92
        } else {
            libm::pow((v + 0.055) / 1.055, 2.4)
        };
        screen(1.0 - libm::exp(-k * seen[m].max(0.0)) * (1.0 - through * line))
    })
}
/// Linear light from 0 to 1 as a screen takes it, of 255.
fn screen(v: f64) -> u8 {
    let v = if v <= 0.003_130_8 {
        12.92 * v
    } else {
        1.055 * libm::pow(v, 1.0 / 2.4) - 0.055
    };
    (255.0 * v + 0.5) as u8
}
/// The redshift at a luminosity distance in millions of parsecs, and that distance in kilometres.
#[no_mangle]
pub extern "C" fn gr_redshift(mpc: f64) -> usize {
    use srkit_core::units::PARSEC;
    give([merger::redshift(mpc), mpc * 1e6 * PARSEC * 1e-3])
}

// --- gas that falls round two holes ----------------------------------------------------------------------------------------

/// A [`falling::Run`]: when it begins against the peak, how long it goes on, the rate of the orbit at the beginning, the edges of both small discs and of the ring, and the
/// [area](grkit_methods::falling::Start::area) of each gas. The calls below are about this one. No numbers where there is no model of such a pair.
#[no_mangle]
pub extern "C" fn gr_fall(
    ratio: f64,
    rounds: f64,
    held: u32,
    against: u32,
    lobe: f64,
    from: f64,
    to: f64,
) -> usize {
    let run = falling::Run::new(falling::Asked {
        ratio,
        rounds,
        held: held != 0,
        against: against != 0,
        lobe,
        ring: [from, to],
    });
    let n = match &run {
        None => give([]),
        Some(r) => {
            let s = &r.start;
            let omega = libm::sqrt(-r.space(0.0).0[0].turn);
            give(
                [r.from, r.long, omega]
                    .into_iter()
                    .chain(s.discs.into_iter().flatten())
                    .chain(s.ring)
                    .chain((0..3).map(|k| s.area(k)))
                    .chain(r.beside()),
            )
        }
    };
    FALL.with_borrow_mut(|f| *f = run);
    n
}
/// A run that waits while another one goes on, with its fluid, and the number that it was put away under.
type Aside = (u32, falling::Run, Option<fluid::Flow>);
/// How many wait at most.
const WAIT: usize = 3;
/// Puts the run and its fluid away under the number `away`, or drops them if that is 0, and takes up again what lies under `back`. Of those put away the last few are kept. Gives 1 if `back` was there, and with 0 there is no run.
#[no_mangle]
pub extern "C" fn gr_fall_turn(away: u32, back: u32) -> u32 {
    let run = FALL.with_borrow_mut(Option::take);
    let flow = FLOW.with_borrow_mut(Option::take);
    ASIDE.with_borrow_mut(|a| {
        if let (Some(run), 1..) = (run, away) {
            a.push((away, run, flow));
        }
        let Some(k) = a.iter().position(|it| it.0 == back) else {
            let many = a.len();
            a.drain(..many.saturating_sub(WAIT));
            return 0;
        };
        let (_, run, flow) = a.remove(k);
        FALL.with_borrow_mut(|f| *f = Some(run));
        FLOW.with_borrow_mut(|f| *f = flow);
        1
    })
}
fn fall<T>(none: T, ask: impl FnOnce(&mut falling::Run) -> T) -> T {
    FALL.with_borrow_mut(|f| f.as_mut().map_or(none, ask))
}
/// Both holes so long after the beginning: where each is drawn, x and y, and its mass. Then how far apart they are, the rate of their orbit, and [`edges`] of the one, of the other and of both in one.
#[no_mangle]
pub extern "C" fn gr_fall_holes(t: f64) -> usize {
    fall(0, |r| {
        let s = r.space(t);
        let one = |k: usize| {
            let [x, y] = s.drawn(s.0[k].at);
            [x, y, s.0[k].m]
        };
        let omega = libm::sqrt((-s.0[0].turn).max(0.0));
        let [a, b] = [s.0[0].m, s.0[1].m];
        give(
            one(0)
                .into_iter()
                .chain(one(1))
                .chain([r.apart(t), omega])
                .chain([a, b, a + b].into_iter().flat_map(edges)),
        )
    })
}
/// [`falling::Run::add`].
#[no_mangle]
pub extern "C" fn gr_fall_add(n: u32) -> usize {
    fall(0, |r| r.add(n as usize))
}
/// [`falling::Run::go`].
#[no_mangle]
pub extern "C" fn gr_fall_go(batch: u32, t: f64, most: u32) -> usize {
    fall(0, |r| r.go(batch as usize, t, most as usize))
}
fn sight(at: u32, turning: u32, half: f64, w: u32, h: u32) -> falling::Sight {
    falling::Sight {
        at: at as usize,
        turning: turning != 0,
        half,
        size: [w as usize, h as usize],
    }
}
fn now(n: falling::Now) -> usize {
    PIXELS.with_borrow_mut(|p| {
        p.clear();
        p.extend(n.packed().flat_map(u32::to_le_bytes));
    });
    give(
        [n.count as f64]
            .into_iter()
            .chain(n.where_.into_iter().flatten())
            .chain(n.rings.into_iter().flatten()),
    )
}
/// [`falling::Run::look`]: how many bodies, the shares of each gas, six each, and its rings. The [map](falling::Now::packed) lies at [`gr_pixels`], four bytes a point.
#[no_mangle]
pub extern "C" fn gr_fall_look(
    batches: u32,
    t: f64,
    at: u32,
    turning: u32,
    half: f64,
    w: u32,
    h: u32,
) -> usize {
    fall(0, |r| {
        now(r.look(batches as usize, t, &sight(at, turning, half, w, h)))
    })
}
/// The same of counts that lie at [`gr_in`], 18 of the fates and the rings, without a map.
#[no_mangle]
pub extern "C" fn gr_fall_finish() -> usize {
    const N: usize = falling::RINGS;
    let (fates, rings) = IN.with_borrow(|v| {
        let fates: [[f64; 6]; 3] = std::array::from_fn(|k| std::array::from_fn(|i| v[6 * k + i]));
        let rings = std::array::from_fn(|k| std::array::from_fn(|i| v[18 + N * k + i]));
        (fates, rings)
    });
    let count = fates.iter().flatten().sum::<f64>() as usize;
    fall(0, |r| {
        now(r.finish(Vec::new(), fates, rings, count, &sight(2, 0, 1.0, 0, 0)))
    })
}
/// Bodies `first` to `first + n` at the beginning, four numbers each, for a graphics card. NaN for one that is not there.
#[no_mangle]
pub extern "C" fn gr_fall_bodies(first: f64, n: u32) -> usize {
    fall(0, |r| {
        let s = r.start;
        give((0..u64::from(n)).flat_map(|i| s.body(first as u64 + i).unwrap_or([f64::NAN; 4])))
    })
}
fn moment(s: &grkit_methods::nested::Nested) -> [f64; 24] {
    let [a, b] = s.0.map(|h| {
        [
            h.at[0], h.at[1], h.own[0], h.own[1], h.shift[0], h.shift[1], h.gamma, h.half, h.lapse,
            h.turn, h.long, h.m,
        ]
    });
    core::array::from_fn(|i| if i < 12 { a[i] } else { b[i - 12] })
}
/// The moments of the stretch of time of `long` M from `t` on, for the same: for each of them both holes, twelve numbers each.
#[no_mangle]
pub extern "C" fn gr_fall_moments(t: f64, long: f64) -> usize {
    fall(0, |r| {
        let block = r.block(t, long);
        give(block.moments().iter().flat_map(moment))
    })
}
/// The fluid that [`fluid::Flow::new`] makes of the same start. Gives the width of the narrowest cell, how much gas there is, and then for each of the `n + 5` cells from two before the edge on where it begins and its middle.
#[no_mangle]
pub extern "C" fn gr_fluid(n: u32, thick: f64, alpha: f64) -> usize {
    fall(0, |r| {
        let it = fluid::Flow::new(r, n as usize, thick, alpha);
        let n = give(
            [it.fluid.least(), it.first, it.hottest(r)]
                .into_iter()
                .chain(it.places()),
        );
        FLOW.with_borrow_mut(|f| *f = Some(it));
        n
    })
}
/// The fluid's cells, row by row from below: how much gas to an area, and that times its momentum.
#[no_mangle]
pub extern "C" fn gr_fluid_cells() -> usize {
    FLOW.with_borrow(|f| {
        f.as_ref()
            .map_or(0, |f| give(f.fluid.cells.iter().flatten().copied()))
    })
}
/// What friction heats the gas of each cell by, for a unit of its mass and of time.
#[no_mangle]
pub extern "C" fn gr_fluid_heat() -> usize {
    fall(0, |r| {
        FLOW.with_borrow(|f| f.as_ref().map_or(0, |f| give(f.heat(r))))
    })
}
/// From now on a film is kept of the fluid, as [`fluid::Flow::watch`] has it, or none if `size` is 0.
#[no_mangle]
pub extern "C" fn gr_fluid_film(
    size: u32,
    reach: f64,
    every: u32,
    dt: f64,
    layers: u32,
    calm: f64,
) {
    fall((), |r| {
        FLOW.with_borrow_mut(|f| match f {
            Some(f) if size > 0 => {
                f.watch(
                    r,
                    size as usize,
                    reach,
                    every as usize,
                    dt,
                    layers as usize,
                    calm,
                );
            }
            Some(f) => f.film = None,
            None => (),
        })
    })
}
/// From when to when the film goes, or nothing where there is none.
#[no_mangle]
pub extern "C" fn gr_fluid_filmed() -> usize {
    FLOW.with_borrow(|f| {
        let of = f.as_ref().and_then(|f| f.film.as_ref()?.from_to());
        give(of.into_iter().flatten())
    })
}
/// An eye, and light that is chosen by the bits of `how`: bent, shifted in its colour, in its brightness, and with a delay.
fn sees(
    [t, tilt, turn, far, half, fine, deep]: [f64; 7],
    how: u32,
    size: [u32; 2],
    [from, rows]: [u32; 2],
) -> Option<Vec<(Came, [f64; 3])>> {
    let eye = fluid::From {
        t,
        tilt,
        turn,
        far,
        half,
        fine,
    };
    let light = fluid::Light {
        deep,
        bent: how & 1 != 0,
        colour: how & 2 != 0,
        beamed: how & 4 != 0,
        late: how & 8 != 0,
    };
    fall(None, |r| {
        FLOW.with_borrow(|f| {
            f.as_ref()?.see(
                r,
                &eye,
                &light,
                size.map(|v| v as usize),
                from as usize..(from + rows) as usize,
            )
        })
    })
}
/// What an eye takes as its own time and its three axes, lowered: `p_i` of light as in [`grkit_methods::coalescence::Eye::lower`], twelve numbers, where the holes stand as they do `t` after the beginning of the run.
#[no_mangle]
pub extern "C" fn gr_fluid_eye(t: f64, tilt: f64, turn: f64, far: f64) -> usize {
    fall(0, |r| {
        let eye = fluid::From {
            t,
            tilt,
            turn,
            far,
            half: 1.0,
            fine: 1.0,
        };
        give(fluid::stands(r, &eye).1.lower.into_iter().flatten())
    })
}
/// What each ray of `rows` rows from `from` on ends on and has gathered of the fluid's light, seven numbers as [`gr_merger_thick_rays`] has them.
#[no_mangle]
pub extern "C" fn gr_fluid_rays(
    t: f64,
    tilt: f64,
    turn: f64,
    far: f64,
    half: f64,
    fine: f64,
    deep: f64,
    how: u32,
    w: u32,
    h: u32,
    from: u32,
    rows: u32,
) -> usize {
    let rays = sees(
        [t, tilt, turn, far, half, fine, deep],
        how,
        [w, h],
        [from, rows],
    );
    give(
        rays.unwrap_or_default()
            .into_iter()
            .flat_map(|(end, [light, warm, through])| {
                let [k, x, y, z] = match end {
                    Came::Sky([x, y, z]) => [1.0, x, y, z],
                    _ => [0.0; 4],
                };
                [k, x, y, z, light, warm, through]
            }),
    )
}
/// The same as pixels RGBA at [`gr_pixels`]: `hot` is the temperature of gas that is as hot as the light is measured by, `bright` how bright that is shown, `behind` what the sky has (0 clouds and stars, 1 stars, 2 chequers, 3 nothing), and `step`
/// how many degrees its lines are apart, or 0 for none. Gives how many pixels there are.
#[no_mangle]
pub extern "C" fn gr_fluid_see(
    t: f64,
    tilt: f64,
    turn: f64,
    far: f64,
    half: f64,
    fine: f64,
    deep: f64,
    how: u32,
    w: u32,
    h: u32,
    from: u32,
    rows: u32,
    hot: f64,
    bright: f64,
    behind: u32,
    step: f64,
) -> usize {
    let Some(rays) = sees(
        [t, tilt, turn, far, half, fine, deep],
        how,
        [w, h],
        [from, rows],
    ) else {
        return 0;
    };
    let what = match behind {
        0 => Behind::Clouds,
        1 => Behind::Stars,
        2 => Behind::Chequers,
        _ => Behind::Nothing,
    };
    PALETTE.with(|p| {
        let p = p.get_or_init(Palette::default);
        let black = p.stock().1;
        PIXELS.with_borrow_mut(|px| {
            px.clear();
            px.extend(rays.iter().flat_map(|(ray, sum)| {
                let c = match ray {
                    Came::Sky(d) => p.tone(p.behind(d, what, step)),
                    _ => [0; 3],
                };
                let [r, g, b] = if sum[2] < 1.0 {
                    over(black, hot, bright, *sum, c)
                } else {
                    c
                };
                [r, g, b, 255]
            }));
        });
    });
    rays.len()
}
/// Takes the fluid `steps` steps of `dt` on, here. Gives the time at which it is then.
#[no_mangle]
pub extern "C" fn gr_fluid_go(dt: f64, steps: u32) -> f64 {
    fall(f64::NAN, |r| {
        FLOW.with_borrow_mut(|f| f.as_mut().map_or(f64::NAN, |f| f.go(r, dt, steps as usize)))
    })
}
/// Both holes as [`gr_fall_moments`] has them, at `many` times `dt` apart from `t` on.
#[no_mangle]
pub extern "C" fn gr_fluid_holes(t: f64, dt: f64, many: u32) -> usize {
    fall(0, |r| {
        give((0..many).flat_map(|k| moment(&r.space(t + f64::from(k) * dt))))
    })
}
/// [`fluid::Flow::look`]: the gas beside either hole and elsewhere, what has left over the edge, and the rings. The map lies at [`gr_pixels`], as that of [`gr_fall_look`].
#[no_mangle]
pub extern "C" fn gr_fluid_look(at: u32, turning: u32, half: f64, w: u32, h: u32) -> usize {
    fall(0, |r| {
        FLOW.with_borrow(|f| {
            let Some(f) = f else { return 0 };
            let it = f.look(r, &sight(at, turning, half, w, h));
            PIXELS.with_borrow_mut(|p| {
                p.clear();
                p.extend(it.map.iter().flat_map(|v| v.to_le_bytes()));
            });
            give(it.near.into_iter().chain([it.out]).chain(it.rings))
        })
    })
}
/// What a map needs to be drawn elsewhere: the place in its middle, and the cosine and sine by which it is turned.
#[no_mangle]
pub extern "C" fn gr_fall_frame(t: f64, at: u32, turning: u32) -> usize {
    fall(0, |r| {
        let (m, c) = sight(at, turning, 1.0, 1, 1).frame(&r.space(t));
        give([m[0], m[1], c[0], c[1]])
    })
}

// --- the energy generator -------------------------------------------------------------------------------------------------

fn capsule(a: f64, l: f64, r: f64, out: u32) -> generator::Capsule {
    generator::Capsule {
        a,
        l,
        r,
        out: out != 0,
    }
}
fn way(it: Option<(Vec<orbits::Row>, orbits::End)>) -> usize {
    match it {
        None => give([]),
        Some((rows, end)) => give(
            [end as u32 as f64]
                .into_iter()
                .chain(rows.iter().flat_map(|w| [w.t, w.r, w.far])),
        ),
    }
}

// --- clouds of gas that collide ---------------------------------------------------------------------------------------------------

fn met<T: Default>(f: impl FnOnce(&mut clouds::Run) -> T) -> T {
    MEETING.with_borrow_mut(|m| m.as_mut().map(f).unwrap_or_default())
}
/// Two clouds that come together, for the calls below: [`clouds::Run::facts`], and then the shape of a ball, `clouds::ROWS` numbers. Nothing if there are no such clouds.
#[no_mangle]
pub extern "C" fn gr_meeting(
    m1: f64,
    m2: f64,
    r1: f64,
    r2: f64,
    gamma: f64,
    near: f64,
    fast: f64,
) -> usize {
    let run = clouds::Run::new([m1, m2], [r1, r2], gamma, near, fast);
    let n = run.as_ref().map_or(0, |r| {
        give(r.facts().into_iter().chain(r.ball.shape().iter().copied()))
    });
    MEETING.with_borrow_mut(|m| *m = run);
    n
}
/// How compact a ball with that `Γ` can be before it gives way: the `2m/R` of the last stable one, its pressure over its density in the middle, and the most that `(m(r)/r)/(m/R)` comes to inside by Newton.
#[no_mangle]
pub extern "C" fn gr_meeting_limit(gamma: f64) -> usize {
    let (star, deepest) = clouds::limit(gamma);
    give([star.compact(), star.warm, deepest])
}
/// Begins with the gas on `n`³ cells, by GRKit itself.
#[no_mangle]
pub extern "C" fn gr_meeting_begin(n: u32) {
    met(|r| r.begin(n as usize))
}
/// Goes on towards the time `t` by so many steps at most. Gives the time where it is.
#[no_mangle]
pub extern "C" fn gr_meeting_go(t: f64, most: u32) -> f64 {
    met(|r| {
        let Some(gas) = &mut r.gas else { return 0.0 };
        for _ in 0..most {
            let most = gas.pace();
            let dt = most.min(t - gas.t);
            if !(dt > 1e-9 * most) {
                break;
            }
            gas.step(dt);
            r.steps += 1;
        }
        gas.t
    })
}
/// Changes how much there is of each cloud by these factors, where it is now.
#[no_mangle]
pub extern "C" fn gr_meeting_weigh(one: f64, other: f64) {
    met(|r| {
        if let Some(gas) = &mut r.gas {
            gas.weigh([one, other]);
            gas.settle(3);
        }
    })
}
/// The time, the last step that it would take, how many it took, all gas, the first cloud's, kinetic, inner and gravity's energy, and the densest and the warmest cell.
#[no_mangle]
pub extern "C" fn gr_meeting_counts() -> usize {
    met(|r| {
        let Some(gas) = &r.gas else { return 0 };
        let s = gas.sums();
        let (mut dense, mut warm) = (0.0, 0.0);
        for k in 0..gas.cells.len() {
            let w = gas.prim(k);
            dense = f64::max(dense, w[0]);
            warm = f64::max(warm, w[4] / w[0]);
        }
        give([
            gas.t,
            gas.pace(),
            r.steps as f64,
            s.mass,
            s.first,
            s.moving,
            s.inner,
            s.bound,
            dense,
            warm,
        ])
    })
}
/// The cells as they are, six numbers each, and the potential of each after all of them. For checks.
#[no_mangle]
pub extern "C" fn gr_meeting_cells() -> usize {
    met(|r| {
        r.gas.as_ref().map_or(0, |g| {
            give(
                g.cells
                    .iter()
                    .flatten()
                    .copied()
                    .chain(g.phi.iter().copied()),
            )
        })
    })
}
/// A cut through the plane of the orbit, three numbers for each point: [`clouds::cut`].
#[no_mangle]
pub extern "C" fn gr_meeting_cut(half: f64, dense: f64, warm: f64, w: u32, h: u32) -> usize {
    met(|r| {
        r.gas.as_ref().map_or(0, |gas| {
            give(
                clouds::cut(gas, half, [dense, warm], w as usize, h as usize)
                    .into_iter()
                    .flatten(),
            )
        })
    })
}
/// Some rows of a picture, four numbers for each pixel: [`clouds::see`].
#[no_mangle]
pub extern "C" fn gr_meeting_see(
    tilt: f64,
    turn: f64,
    far: f64,
    half: f64,
    deep: f64,
    dense: f64,
    warm: f64,
    power: f64,
    w: u32,
    h: u32,
    from: u32,
    rows: u32,
) -> usize {
    met(|r| {
        r.gas.as_ref().map_or(0, |gas| {
            let eye = clouds::Eye {
                tilt,
                turn,
                far,
                half,
            };
            let look = clouds::Look {
                deep,
                dense,
                warm,
                power,
            };
            let to = (from + rows).min(h);
            give(
                clouds::see(
                    gas,
                    &eye,
                    &look,
                    w as usize,
                    h as usize,
                    from as usize..to as usize,
                )
                .into_iter()
                .flatten(),
            )
        })
    })
}
/// A hole for the station: the angular momentum of a capsule on the [brink](generator::brink) and where it goes round, the
/// [most](generator::best) that can come back and from where, and the share of its mass that is [locked in](generator::irreducible).
#[no_mangle]
pub extern "C" fn gr_station(a: f64) -> usize {
    let ((l, at), (back, from)) = (generator::brink(a), generator::best(a));
    give([l, at, back, from, generator::irreducible(a)])
}
/// [`generator::Capsule::path`]: how it ends, then the faraway time, the radius and the faraway azimuth of each row.
#[no_mangle]
pub extern "C" fn gr_capsule(a: f64, l: f64, r: f64, out: u32, away: f64, rows: u32) -> usize {
    way(capsule(a, l, r, out).path(away, rows as usize))
}
/// [`generator::Capsule::light`], as [`gr_capsule`].
#[no_mangle]
pub extern "C" fn gr_flash(
    a: f64,
    l: f64,
    r: f64,
    out: u32,
    which: u32,
    away: f64,
    rows: u32,
) -> usize {
    way(capsule(a, l, r, out).light(which as usize, away, rows as usize))
}
/// [`generator::Capsule::outcome`]: what comes back, and the energy and angular momentum that the hole gets.
#[no_mangle]
pub extern "C" fn gr_split(a: f64, l: f64, r: f64, out: u32) -> usize {
    give(capsule(a, l, r, out).outcome().into_iter().flatten())
}
/// [`generator::Hole::after`]: its mass and spin, and the [mass locked in it](generator::Hole::locked).
#[no_mangle]
pub extern "C" fn gr_after(mass: f64, spin: f64, share: f64, energy: f64, momentum: f64) -> usize {
    let it = generator::Hole { mass, spin }.after(share, energy, momentum);
    give([it.mass, it.spin, it.locked()])
}
/// [`generator::dragged`] at `n` radii, evenly from `from` to `to`.
#[no_mangle]
pub extern "C" fn gr_dragged(a: f64, from: f64, to: f64, n: u32) -> usize {
    let step = (to - from) / (n.max(2) - 1) as f64;
    give((0..n).map(|i| generator::dragged(a, from + step * i as f64)))
}

// --- a wave past the Earth --------------------------------------------------------------------------------------------------

fn begin(scene: Option<waves::Scene>, more: impl IntoIterator<Item = f64>) -> usize {
    EARS.with_borrow_mut(|e| {
        e.clear();
        e.resize_with(waves::DETECTORS, || None);
    });
    SCENE.with_borrow_mut(|kept| {
        *kept = scene;
        let Some(s) = kept else { return give([]) };
        let f = &s.wave.frame;
        give(
            [s.span[0], s.span[1], s.peak]
                .into_iter()
                .chain(f.n)
                .chain(f.x)
                .chain(f.y)
                .chain(s.detectors.iter().flat_map(|d| {
                    d.at.into_iter()
                        .chain(d.arms[0])
                        .chain(d.arms[1])
                        .chain([d.length, s.wave.early(&d.at)])
                }))
                .chain(more),
        )
    })
}
fn scene<T: IntoIterator<Item = f64>>(f: impl FnOnce(&waves::Scene) -> T) -> usize {
    SCENE.with_borrow(|s| match s {
        Some(s) => give(f(s)),
        None => give([]),
    })
}
/// [`waves::Scene::merger`], kept for the calls below; the source stands over `longitude` and `latitude`. Gives from when to when it is worth a look, the greatest
/// strain, the wave's frame `n`, `X`, `Y`, and for each detector its place (m), both arms' directions, their length and how much earlier than at the middle of the Earth the wave
/// comes there: 12 + 5 × 11 numbers. None where the signal's model does not hold.
#[no_mangle]
pub extern "C" fn gr_wave_merger(
    heavy: f64,
    light: f64,
    spin: f64,
    mpc: f64,
    tilt: f64,
    turn: f64,
    longitude: f64,
    latitude: f64,
    psi: f64,
    before: f64,
) -> usize {
    let to = direction(longitude, latitude);
    begin(
        waves::Scene::merger(heavy, light, spin, mpc, tilt, turn, to, psi, before),
        [],
    )
}
/// [`waves::Scene::drawn`] for the points at [`gr_in`], three numbers each. After the numbers of [`gr_wave_merger`] come: metres to a unit of the drawing, the energy sent out in waves in mc² of Suns,
/// and the smoothed path, `rows` rows of place and speed over that of light, evenly over the whole time.
#[no_mangle]
pub extern "C" fn gr_wave_drawn(
    smooth: f64,
    lasts: f64,
    fastest: f64,
    suns: f64,
    parsecs: f64,
    longitude: f64,
    latitude: f64,
    psi: f64,
    rows: u32,
) -> usize {
    let points: Vec<[f64; 3]> =
        IN.with_borrow(|v| v.chunks_exact(3).map(|p| [p[0], p[1], p[2]]).collect());
    let to = direction(longitude, latitude);
    match waves::Scene::drawn(&points, smooth, lasts, fastest, suns, parsecs, to, psi) {
        None => begin(None, []),
        Some((s, twins)) => {
            let [a, b] = s.span;
            let n = 4000;
            let dt = (b - a) / f64::from(n);
            let energy: f64 = (0..n)
                .map(|k| dt * twins.power(a + dt * (f64::from(k) + 0.5)))
                .sum();
            let step = (b - a) / (rows.max(2) - 1) as f64;
            let path: Vec<f64> = (0..rows)
                .flat_map(|k| {
                    let [q, u, ..] = twins.motion(a + step * k as f64);
                    let c = grkit_waves::C;
                    [
                        q[0] / twins.size,
                        q[1] / twins.size,
                        libm::hypot(u[0], u[1]) / c,
                    ]
                })
                .collect();
            begin(Some(s), [twins.size, energy].into_iter().chain(path))
        }
    }
}
/// `h₊` and `h×` at the middle of the Earth at `n` times, evenly from `from` to `to`.
#[no_mangle]
pub extern "C" fn gr_wave_strain(from: f64, to: f64, n: u32) -> usize {
    let step = (to - from) / (n.max(2) - 1) as f64;
    scene(|s| {
        (0..n)
            .flat_map(|k| s.wave.train.at(from + step * k as f64))
            .collect::<Vec<_>>()
    })
}
/// How free masses move at the time `t`, for pairs at [`gr_in`]: a place in Earth's radii and a short way from it. Gives the way as it is then, its change drawn `larger` times larger.
#[no_mangle]
pub extern "C" fn gr_wave_moves(t: f64, larger: f64) -> usize {
    let pairs: Vec<f64> = IN.with_borrow(|v| v.clone());
    scene(|s| {
        pairs
            .chunks_exact(6)
            .flat_map(|p| {
                let x = [p[0], p[1], p[2]].map(|v| RADIUS * v);
                let v = [p[3], p[4], p[5]];
                let m = s.wave.moves(t, &x, &v);
                [0, 1, 2].map(|i| v[i] + larger * m[i])
            })
            .collect::<Vec<_>>()
    })
}
fn ground(k: u32) -> waves::Ground {
    [
        waves::Ground::Still,
        waves::Ground::Ripples,
        waves::Ground::Usual,
    ][k.min(2) as usize]
}
/// [`waves::Scene::stretch`] for the directions at [`gr_in`].
#[no_mangle]
pub extern "C" fn gr_wave_stretch(t: f64, how: u32, larger: f64) -> usize {
    let all: Vec<f64> = IN.with_borrow(|v| v.clone());
    scene(|s| {
        all.chunks_exact(3)
            .map(|u| s.stretch(t, &[u[0], u[1], u[2]], ground(how), larger))
            .collect::<Vec<_>>()
    })
}
/// [`waves::Scene::picture`]: pixels at [`gr_pixels`]. `yaw` and `pitch` are the longitude and latitude that the eye is over, `size` the pixels to the Earth's radius, with the middle at `(x, y)`, and `rim` the pixels over which the wave fades at the picture's edges.
#[no_mangle]
pub extern "C" fn gr_wave_globe(
    t: f64,
    yaw: f64,
    pitch: f64,
    size: f64,
    x: f64,
    y: f64,
    how: u32,
    larger: f64,
    tint: f64,
    space: f64,
    light: u32,
    rim: f64,
    w: u32,
    h: u32,
) -> usize {
    SCENE.with_borrow(|s| {
        let Some(s) = s else { return 0 };
        let view = waves::View {
            axes: axes(pitch, yaw),
            size,
            at: [x, y],
            ground: ground(how),
            larger,
            tint: [tint, space],
            light: light != 0,
            rim,
        };
        LAND.with(|l| {
            let l = l.get_or_init(waves::land);
            PIXELS.with_borrow_mut(|px| s.picture(t, &view, l, w as usize, h as usize, px));
        });
        1
    })
}
/// What detector `k` records ([`waves::Scene::hear`]), kept for [`gr_wave_where`]. `seed` 0 is without noise. Gives when the recording begins, its step, the signal-to-noise ratio, how well its moment
/// is told, that moment, the edges of the band that is heard, the noise's `√S` in the middle of it, how many samples there are, and then for each the strain that it reads, that in units of the noise, and all that is recorded, in the same units.
#[no_mangle]
pub extern "C" fn gr_wave_hear(k: u32, worse: f64, seed: u32) -> usize {
    let k = k as usize;
    if k >= waves::DETECTORS {
        return give([]);
    }
    let Some(mut ear) = SCENE.with_borrow(|s| {
        s.as_ref().map(|s| {
            let dice = (seed > 0).then(|| Dice::new(8 * seed + k as u32));
            s.hear(k, worse, dice)
        })
    }) else {
        return give([]);
    };
    let [clean, all] = ear.over_time();
    let edges = ear.edges();
    let n = give(
        [
            ear.from,
            ear.clean.step,
            ear.ratio,
            ear.sigma,
            ear.when,
            edges[0],
            edges[1],
            clean.len() as f64,
        ]
        .into_iter()
        .chain((0..clean.len()).flat_map(|i| [ear.strain[i], clean[i], all[i]])),
    );
    EARS.with_borrow_mut(|e| e[k] = Some(ear));
    n
}
/// Where the wave came from, by the recordings that were asked for since the scene was set. `which` has a bit for each detector. Gives how many circles there are, for each its axis, the cosine of its angle and
/// one standard deviation of that; whether there are two crossings, and both; the square degrees that hold 50% and 90%; how many pieces of the sky follow, and each: direction, width in
/// radians, and the share of the probability in all that are denser than it.
#[no_mangle]
pub extern "C" fn gr_wave_where(which: u32, finest: u32) -> usize {
    SCENE.with_borrow(|s| {
        EARS.with_borrow(|ears| {
            let Some(s) = s else { return give([]) };
            let used: Vec<(usize, &waves::Ear)> = ears
                .iter()
                .enumerate()
                .filter(|(k, _)| *k != waves::LISA && (which >> k) & 1 == 1)
                .filter_map(|(k, e)| e.as_ref().map(|e| (k, e)))
                .collect();
            let (rings, sky) = s.locate(&used, finest.next_power_of_two());
            let mut out = vec![rings.len() as f64];
            for r in &rings {
                out.extend(r.axis);
                out.extend([r.cos, r.sigma]);
            }
            let clear: Vec<_> = used.iter().filter(|(_, e)| e.ratio > 4.0).collect();
            let cross = if clear.len() >= 3 {
                crossings(
                    [0, 1, 2].map(|i| &s.detectors[clear[i].0]),
                    [1, 2].map(|i| clear[i].1.when - clear[0].1.when),
                )
            } else {
                None
            };
            out.push(f64::from(u8::from(cross.is_some())));
            out.extend(cross.unwrap_or([[f64::NAN; 3]; 2]).concat());
            match sky {
                None => out.extend([f64::NAN, f64::NAN, 0.0]),
                Some(sky) => {
                    out.extend([sky.area(0.5), sky.area(0.9)]);
                    let mut before = 0.0;
                    let rows: Vec<[f64; 5]> = sky
                        .pieces
                        .iter()
                        .map_while(|&(side, p, share)| {
                            let [x, y, z] = piece(side, p);
                            let row = [x, y, z, 1.023_326_707_946 / f64::from(side), before];
                            before += share;
                            (row[4] < 0.99).then_some(row)
                        })
                        .collect();
                    out.push(rows.len() as f64);
                    out.extend(rows.concat());
                }
            }
            give(out)
        })
    })
}
/// [`waves::Scene::spectrum`]: pairs, at most `n` of them.
#[no_mangle]
pub extern "C" fn gr_wave_spectrum(n: u32) -> usize {
    scene(|s| s.spectrum(n as usize).concat())
}
/// A noise curve, `√S` at `n` frequencies evenly in the logarithm from `from` to `to`, Hz; detectors count as in [`waves::DETECTORS`].
#[no_mangle]
pub extern "C" fn gr_wave_noise(k: u32, from: f64, to: f64, n: u32) -> usize {
    use grkit_waves::noise::Curve;
    let c = [
        Curve::Ligo,
        Curve::Ligo,
        Curve::Virgo,
        Curve::Kagra,
        Curve::Lisa,
    ][k.min(4) as usize];
    let step = libm::log(to / from) / (n.max(2) - 1) as f64;
    give((0..n).map(|i| c.amplitude(from * libm::exp(step * i as f64))))
}
