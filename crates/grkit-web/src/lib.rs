//! GRKit in a browser, for the labs on the site (`labs/`).
//!
//! [`orbits`], [`lens`] and [`trip`] are ordinary Rust and hold what the labs need of the other crates. This file is the way in from
//! JavaScript: a plain C ABI without generated glue, as SRKit's is. Numbers go in as `f64`, and what comes back is the return value or
//! lies in a buffer: numbers at [`gr_out`], pixels at [`gr_pixels`]. Both move when they grow, so their addresses are asked for after
//! each call. The module imports nothing. `labs/kit/gr.js` is the other side.
//!
//! There is no `unsafe` block here: `#[no_mangle]` only fixes the names.

// `!(x > 0)` deliberately catches NaN, and a call from JavaScript has as many arguments as it has numbers.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::too_many_arguments)]

pub mod lens;
pub mod orbits;
pub mod trip;

use grkit_exotic::paint::Palette;
use grkit_exotic::voyage::{Seen, Voyage, What};
use grkit_warp::Flow;
use std::cell::{OnceCell, RefCell};

/// Goes up when a call changes its meaning, so that a page never uses an older module.
pub const ABI: u32 = 1;

/// The last picture of a view, whose pixels are taken over where nothing changed.
struct Kept {
    size: (usize, usize),
    seen: Vec<Seen>,
    rgb: Vec<u8>,
}

thread_local! {
    static OUT: RefCell<Vec<f64>> = const { RefCell::new(Vec::new()) };
    static PIXELS: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
    static PALETTE: OnceCell<Palette> = const { OnceCell::new() };
    static KEPT: RefCell<[Option<Kept>; 4]> = const { RefCell::new([None, None, None, None]) };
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
/// [`orbits::Throw::facts`], then Newton's `[p, e, φ₀]` and the advance by `6π/p`: ten numbers, or none.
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
            let [p, e, turn] = throw.newton();
            let slow = orbits::slow_advance(f.near, f.far);
            give([
                f.energy, f.momentum, f.near, f.far, f.advance, f.period, p, e, turn, slow,
            ])
        }
    }
}
#[no_mangle]
pub extern "C" fn gr_circular_speed(a: f64, r: f64, with: u32) -> f64 {
    orbits::circular_speed(a, r, with != 0)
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
/// each, as [`trip::Told`] has them. `view` counts as in [`trip::View::ALL`]. The trip's pictures are painted as the films are.
#[no_mangle]
pub extern "C" fn gr_look(
    v: f64,
    length: f64,
    natario: u32,
    view: u32,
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
    let size = (w as usize, h as usize);
    let cam = trip::camera(who, size.0, size.1, 1);
    let seen = trip::look(&s, who, t, &cam, fine);
    KEPT.with_borrow_mut(|kept| {
        let slot = &mut kept[view as usize];
        let old = slot
            .as_ref()
            .filter(|k| k.size == size)
            .map(|k| (&k.seen[..], &k.rgb[..]));
        let rgb = PALETTE.with(|p| {
            let p = p.get_or_init(Palette::default);
            p.develop(&cam, &seen, |h| p.trip(h), old)
        });
        PIXELS.with_borrow_mut(|px| {
            px.clear();
            px.extend(rgb.chunks_exact(3).flat_map(|c| [c[0], c[1], c[2], 255]));
        });
        let n = give(
            [What::Ship, What::Origin, What::Destination]
                .iter()
                .flat_map(|&what| {
                    let d = trip::told(&seen, what);
                    [d.share, d.left[0], d.left[1], d.left[2], d.g]
                }),
        );
        *slot = Some(Kept { size, seen, rgb });
        n
    })
}
