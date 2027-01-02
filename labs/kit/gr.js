// GRKit for the labs: the library's own Rust, compiled for a browser (crates/grkit-web). No physics is written down here or in a lab, only
// what to ask for. `await load()` once, before anything else, in a page, a worker or Node alike: open.js gets a lab's file, and that file waits for it.

const ABI = 8;
const VERSION = ""; // of the module: labs/tools/build_site.sh puts its mark here, so that no page uses a kept file of another version
let x = null; // what the module exports

/** Gets the module, once. */
export const load = () => (load.once ??= (async () => {
  const at = new URL(`../grkit.wasm${VERSION}`, import.meta.url);
  let bytes;
  if (at.protocol === "file:") bytes = await (await import("node:fs/promises")).readFile(at);
  else {
    const answer = await fetch(at);
    if (!answer.ok) throw new Error(`GRKit did not come: ${answer.status}`);
    bytes = await answer.arrayBuffer(); // and not instantiateStreaming, which wants a server that knows what a .wasm file is
  }
  const { exports } = (await WebAssembly.instantiate(bytes, {})).instance;
  if (exports.gr_abi() !== ABI) throw new Error(`GRKit's module is of version ${exports.gr_abi()}, and these labs need ${ABI}`);
  x = exports;
})());

/** A copy of the `n` numbers of the last answer. */
const out = (n, from = 0) => new Float64Array(x.memory.buffer, x.gr_out() + 8 * from, n - from).slice();

// --- orbits: crates/grkit-web/src/orbits.rs. Lengths and times in GM/c² and GM/c³, `a` the spin from 0 up to 1 ---------------------
/** Radii of a hole: `{ horizon, inner, photon: [with the spin, against it], isco: [with, against], ergo }`. */
export function places(a) {
  const [horizon, inner, p, q, i, j, ergo] = out(x.gr_places(a));
  return { horizon, inner, photon: [p, q], isco: [i, j], ergo };
}
export const ENDS = ["round", "swallowed", "away"];
/** A body thrown from radius `r` at `speed` and `heading` (radians from outwards), as `{ end, n, tau, t, r, far, near }`, a list of each. */
export function orbit({ a, r, speed, heading }, { rounds = 40, away = 200, rows = 6000 } = {}) {
  const all = out(x.gr_orbit(a, r, speed, heading, rounds, away, rows));
  if (!all.length) return null;
  const n = (all.length - 1) / 5;
  const column = (k) => Float64Array.from({ length: n }, (_, i) => all[1 + 5 * i + k]);
  return { end: ENDS[all[0]], n, tau: column(0), t: column(1), r: column(2), far: column(3), near: column(4) };
}
/** What is conserved, and the shape of a bound orbit by the closed form. */
export function facts({ a, r, speed, heading }) {
  const [energy, momentum, near, far, advance, period, slow] = out(x.gr_facts(a, r, speed, heading));
  return energy === undefined ? null : { energy, momentum, near, far, advance, period, slow };
}
/** The same throw in Newton's gravity: `n` points of its whole orbit within `reach`, as x, y pairs, the throw starting at (r, 0). */
export const newton = ({ a, r, speed, heading }, reach, n) => out(x.gr_newton(a, r, speed, heading, reach, n));
export const circularSpeed = (a, r, withSpin = true) => x.gr_circular_speed(a, r, Number(withSpin));
/** The least energy that a body of angular momentum `l` needs to be at each of `n` radii. */
export const barrier = (a, l, from, to, n) => out(x.gr_barrier(a, l, from, to, n));

/** What GM/c² and GM/c³ come to for a hole of so many Suns. */
export function unit(suns) {
  const [km, seconds] = out(x.gr_unit(suns));
  return { km, seconds };
}

// --- the lens: crates/grkit-web/src/lens.rs. Angles in radians ------------------------------------------------------------------------
/** ln of the smallest distance from the shadow's edge in a table, as a share of the whole. The same as in lens.rs. */
export const DEEP = -18;
/** For an eye at rest at `r`: `{ edge, raised, thin, beta }`, `beta` being where the light of `n` angles came from. See `betaOf`. */
export function lens(r, n = 1024) {
  const count = x.gr_lens(r, n);
  if (!count) return null;
  const [edge, raised, thin] = out(3);
  return { r, edge, raised, thin, beta: out(count, 3) };
}
/** β for a ray seen at `theta` from the middle of the hole, out of the table, as the shader does it. NaN in the shadow. */
export function betaOf({ edge, beta }, theta) {
  if (!(theta > edge)) return NaN;
  const last = beta.length - 1;
  const u = Math.max(1 - Math.log((theta - edge) / (Math.PI - edge)) / DEEP, 0) * last;
  const i = Math.min(Math.floor(u), last - 1);
  return beta[i] + (beta[i + 1] - beta[i]) * (u - i);
}
/** Where a point of the sky at each of `n` β from 0 to π is seen: `[θ₁, spread₁, θ₂, spread₂]` for each, one after the other. */
export const images = (r, n = 721) => out(x.gr_images(r, n));
/** One image by its order: `{ theta, spread, bend }`. The light it brings, against no hole, is spread / sin β. */
export function image(r, beta, order) {
  const [theta, spread, bend] = out(x.gr_image(r, beta, order));
  return { theta, spread, bend };
}
/** β straight from the closed form, without a table. */
export const beta = (r, theta) => x.gr_beta(r, theta);
/** The way of a ray seen at `theta`, from the eye at (−r, 0) out to `far`: x, y pairs. */
export const path = (r, theta, far, n = 60) => out(x.gr_path(r, theta, far, n));

/** How the ways of light and the gas are laid down in tables for a picture, and what the clumps in the gas look like. The same as in lens.rs and gas.rs. */
export const WAYS = { rows: 512, columns: 768, deep: -12, disc: 128 };
export const GAS = { CLUMPS: 48, WIDTH: 0.03, SHORT: 7, LEAN: 6, BASE: 0.35, SMOOTH: 0.65, DEPTH: 1 };
/** What there is of the gas between its clumps when they stand out by `clumpy` times as much as usual, as in gas.rs. */
export const between = (clumpy) => Math.max(GAS.SMOOTH + clumpy * (GAS.BASE - GAS.SMOOTH), 0);
/** sin θ / r of the rays that an eye at rest at `r` sees: twice WAYS.rows rows by θ, inside the shadow's edge and outside of it, of WAYS.columns by the azimuth about the hole, 0 to 3π. */
export function lensWays(r) {
  const n = x.gr_lens_ways(r, WAYS.rows, WAYS.columns);
  return new Float32Array(new Float64Array(x.memory.buffer, x.gr_out(), n));
}
/** For gas from the radius `from` out to `to`, four numbers for each of the rows of lensWays: how far the ray has turned about the hole where it comes among the gas, where it is within its inner edge, where it
 *  comes closest, and where it has left the gas again. */
export const lensStops = (r, from, to) => Float32Array.from(out(x.gr_lens_stops(r, from, to, WAYS.rows)));
/** A thin disc of gas between two radii, for such an eye: its inner edge `from`, which is the last stable orbit if less is asked for, and WAYS.disc rows from the outer edge inwards, evenly in √(from/r), of the temperature over that of the
 *  hottest gas, squared, and of the two parts of the shift of its light and what that is less by above the plane, as round_one in gas.rs has them; and its clumps: ln r, azimuth, angular velocity and strength of each. */
export function lensGas(r, inner, to) {
  const [from, ...all] = out(x.gr_lens_gas(r, inner, to, WAYS.disc));
  return { from, rows: Float32Array.from(all.slice(0, 4 * WAYS.disc)), clumps: all.slice(4 * WAYS.disc) };
}

// --- the trip: crates/grkit-web/src/trip.rs. c = 1, and the bubble's inside has the radius 1 ----------------------------------------------
/** The four windows, then two eyes beside the path that have all of it in view: one, and one farther off that sees the light which passes the path at the moment asked for. Those two have a width of their own. */
export const VIEWS = ["origin", "destination", "ahead", "astern", "side", "now"];
/** `{ stop, place, speed }`: when it is over, and where the ship is and how fast at `n` times from `from` to `to`. Null if there is no such trip. */
export function trip(v, length, from, to, n) {
  const all = out(x.gr_trip(v, length, from, to, n));
  if (!all.length) return null;
  return { stop: all[0], from, to, place: Float64Array.from({ length: n }, (_, i) => all[1 + 2 * i]), speed: Float64Array.from({ length: n }, (_, i) => all[2 + 2 * i]) };
}
/** What becomes of the change in frequency in a picture of the trip: as it is seen, its hue alone, a colour that stands for it, or nothing. */
export const SHIFTS = ["seen", "hue", "map", "off"];
/** The grid on the sky: none, a line every 15°, or fainter ones every 5° as well. */
export const GRIDS = ["off", "on", "fine"];
/** What one of VIEWS shows at `t`, `wide` degrees from side to side: its pixels, and for each body how much of the view it takes, when its light left, and its frequency. */
export function look({ v, length, natario = false, view, wide = 90, t, w, h, fine = 8, shift = "seen", grid = "on" }) {
  const all = out(x.gr_look(v, length, Number(natario), VIEWS.indexOf(view), wide, t, w, h, fine, SHIFTS.indexOf(shift), GRIDS.indexOf(grid)));
  const pixels = new Uint8ClampedArray(x.memory.buffer, x.gr_pixels(), 4 * w * h).slice();
  const body = (k) => (all[5 * k] ? { share: all[5 * k], first: all[5 * k + 1], left: all[5 * k + 2], last: all[5 * k + 3], g: all[5 * k + 4] } : null);
  return { w, h, pixels, ship: body(0), origin: body(1), destination: body(2) };
}
/** The scene of one view for a shader, as numbers and lists of three. `eye` is null aboard. */
export function scene({ v, length, view, wide = 90 }) {
  const n = out(x.gr_scene(v, length, VIEWS.indexOf(view), wide));
  const three = (k) => [n[k], n[k + 1], n[k + 2]];
  const [inner, outer, ship, ramp, stop] = n.slice(21);
  return { eye: Number.isNaN(n[0]) ? null : three(0), look: three(3), right: three(6), up: three(9), wide: n[12], worlds: [[...n.slice(13, 17)], [...n.slice(17, 21)]], inner, outer, ship, ramp, stop };
}
/** The ship's outline for a shader, in units of the ball that it fits into: corners of its body from the bow to the stern, of a fin, and the lamp that it is shaded for; and the cosine and sine of the sky's roll about the path. */
export function hull() {
  const [n, ...all] = out(x.gr_hull());
  const pairs = Array.from({ length: n + 4 }, (_, i) => [all[2 * i], all[2 * i + 1]]);
  return { profile: pairs.slice(0, n), fin: pairs.slice(n), lamp: all.slice(-5, -2), roll: all.slice(-2) };
}
/** Where the sky is that the traveller sees at each of `n` angles from the way ahead, evenly from 0 to π: `from`, its own angle from there, and `g`. NaN where no light comes from. */
export function around({ v, length, natario = false, t, n = 181, fine = 8 }) {
  const all = out(x.gr_around(v, length, Number(natario), t, n, fine));
  return { from: Float64Array.from({ length: n }, (_, i) => all[2 * i]), g: Float64Array.from({ length: n }, (_, i) => all[2 * i + 1]) };
}
/**
 * `n` flashes of light on the axis, one every `every` from the time `from` on, followed until `until`. `who` sends them: "back" the ship to the origin and "ahead" to the destination, where mirrors
 * send them back to it, or "origin" or "destination" to the ship. Each is { sent, met, back, out, echo }: three times, NaN for what has not happened, and its ways, time and place in turn.
 */
export function pings({ v, length, who, from, every, n, until }) {
  const all = out(x.gr_pings(v, length, ["back", "ahead", "origin", "destination"].indexOf(who), from, every, n, until, 1));
  const list = [];
  const way = (at, k) => Float64Array.from(all.slice(at, at + 2 * k));
  for (let i = 0; i < all.length;) {
    const [sent, met, back, a, b] = all.slice(i, i + 5);
    list.push({ sent, met, back, out: way(i + 5, a), echo: way(i + 5 + 2 * a, b) });
    i += 5 + 2 * (a + b);
  }
  return list;
}
/** The same flashes' times alone, and for the ship's own where its radar puts the mirror: `time` and `far`, ahead counted up. A list of each. */
export function echoes({ v, length, who, from, every, n, until }) {
  const all = out(x.gr_pings(v, length, ["back", "ahead", "origin", "destination"].indexOf(who), from, every, n, until, 0));
  const column = (k) => Float64Array.from({ length: n }, (_, i) => all[5 * i + k]);
  return { sent: column(0), met: column(1), back: column(2), time: column(3), far: column(4) };
}
export const WHAT = ["dark", "sky", "ship", "origin", "destination"];
/** What each pixel of a view ends on, for the check of the shader: six numbers for each, see gr_hits in crates/grkit-web/src/lib.rs. */
export const hits = ({ v, length, natario = false, view, wide = 90, t, w, h, fine = 8 }) => out(x.gr_hits(v, length, Number(natario), VIEWS.indexOf(view), wide, t, w, h, fine));
/** What the trip is painted with: rows of a map of clouds, the stars, and the colours of blackbodies. */
export const clouds = (w, h, row, rows) => out(x.gr_clouds(w, h, row, rows));
export const stars = () => out(x.gr_stars());
export const blackbody = (from, to, n) => out(x.gr_blackbody(from, to, n));

// --- the merger: crates/grkit-web/src/merger.rs. G = c = 1 and both masses together, far apart, are 1; the time is 0 at the peak of the signal ----------
let pair = "";
let facts_ = null;
/**
 * Two holes with the mass ratio `ratio`, 1 or more, and spins `chi` of the heavier and the lighter one, from `rounds` rounds before the peak on. The calls
 * below are about the binary of the last call, so make this one first: the same binary costs nothing again. Null where the signal's model does not hold.
 */
export function merger({ ratio, chi: [one, other], rounds }) {
  const key = `${ratio} ${one} ${other} ${rounds}`;
  if (key === pair) return facts_;
  const [start, end, mass, chi, tone, damping, peak, peakAt, energy, m1, m2, horizon] = out(x.gr_merger(ratio, one, other, rounds));
  pair = key;
  return (facts_ = start === undefined ? null : { key, start, end, mass, chi, tone, damping, peak, peakAt, energy, m: [m1, m2], horizon });
}
/** The signal at `n` times from `from` to `to`, and the strain times distance for an observer at `tilt` from the axis, as a list of each. */
export function signal(from, to, n, tilt = 0, turn = 0) {
  const all = out(x.gr_merger_signal(from, to, n, tilt, turn));
  const column = (k) => Float64Array.from({ length: n }, (_, i) => all[8 * i + k]);
  return { from, to, n, amp: column(0), psi: column(1), omega: column(2), power: column(3), apart: column(4), speed: column(5), plus: column(6), cross: column(7) };
}
/** Both holes at a time, the heavier first: `{ x, y, m, r }`, `r` being the radius of the horizon at rest. */
export const holes = (t) => {
  const n = out(x.gr_merger_holes(t));
  return [0, 4].map((k) => ({ x: n[k], y: n[k + 1], m: n[k + 2], r: n[k + 3] }));
};
/** The way from the heavier hole to the lighter: four numbers for each time, place and rate, from `from` on by steps of `step`. */
export function mergerWay() {
  const all = out(x.gr_merger_way());
  return { from: all[0], step: all[1], rows: all.subarray(2) };
}
/** An eye at the moment `t` of the signal, `far` from the middle, and the binary, as a shader needs them. */
export function mergerScene({ t, tilt, turn, far }) {
  const n = out(x.gr_merger_scene(t, tilt, turn, far));
  const three = (k) => [n[k], n[k + 1], n[k + 2]];
  const [m1, m2, a1, a2, edge1, edge2, m, a, edge, from, to] = n.slice(25);
  return { t: n[0], at: three(1), ahead: three(4), right: three(7), up: three(10), lower: [13, 16, 19, 22].map(three), m: [m1, m2], a: [a1, a2], edge: [edge1, edge2], left: [m, a, edge], blend: [from, to] };
}
/** What can be chosen of a merger's gas: how much of the room that the tides leave them the small discs fill, where the ring ends over where it begins, whether there are small discs (1), a ring (2)
 *  or both (3), how deep thick gas is, how much the clumps stand out, and by how many radians all of it is inclined against the orbit. */
export const CHOSEN = { room: 1, wide: 2, there: 3, depth: 1, clumpy: 1, lean: 0 };
/** GRKit's module is told of it before each call that is about gas, and keeps it. */
function choose(gas) {
  const { room, wide, there, depth, clumpy, lean } = { ...CHOSEN, ...gas };
  x.gr_merger_gas_as(room, wide, there, depth, clumpy, lean);
  return [room, wide, there, clumpy, lean].join(" ");
}
/** The picture that such an eye sees, and where each ray of it came from: three numbers each, zeros for a hole. `half` is tan of half of what the lesser
 *  side shows, `gas` is null or `{ hot, bright, shifted, high }` and what there is of CHOSEN, with `high` the scale height of thick gas over the radius, or 0 for flat gas, and `fine` the steps of a ray as a share of the distance to the nearer hole. */
export function mergerLook({ t, tilt, turn, far, half, gas = null }, w, h, fine = 0.15) {
  if (gas) choose(gas);
  x.gr_merger_look(t, tilt, turn, far, half, w, h, fine, gas?.hot ?? 0, gas?.bright ?? 0, Number(gas?.shifted ?? false), gas?.high ?? 0);
  return new Uint8ClampedArray(x.memory.buffer, x.gr_pixels(), 4 * w * h).slice();
}
export const mergerRays = ({ t, tilt, turn, far, half }, w, h, fine) => out(x.gr_merger_rays(t, tilt, turn, far, half, w, h, fine));
/** The same with the gas in the way, four numbers for each ray: 0 for a hole, 1 and the direction, or 2, 3, 4 for the small disc round the heavier hole, that round the lighter one and the ring, and
 *  the radius there, the shift and how bright the clumps make it. */
export const mergerGasRays = ({ t, tilt, turn, far, half, gas }, w, h, fine) => (choose(gas), out(x.gr_merger_gas_rays(t, tilt, turn, far, half, w, h, fine)));
/** Through gas with a thickness, seven numbers: 1 and the direction or zeros, and the light, the same times its warmth, and what is let through, as `over` in parts/haze.js takes them. */
export const mergerThickRays = ({ t, tilt, turn, far, half, gas }, w, h, fine) => (choose(gas), out(x.gr_merger_thick_rays(t, tilt, turn, far, half, w, h, fine, gas.high, Number(gas.shifted))));
/** The gas of the binary with what there is of CHOSEN, the small discs first and the ring last: inner edges of the discs, their outer ones over the separation, both edges of the ring, where the tables begin, those tables
 *  of the squared temperature, and the clumps as in lensGas, their azimuths at the time 0. `key` is another one for other gas. */
let gasOf = { key: null };
export function mergerGas(gas = null) {
  const key = `${pair} ${choose(gas)}`;
  if (gasOf.key === key) return gasOf;
  const all = out(x.gr_merger_gas(WARM));
  const tables = Float32Array.from(all.subarray(9, 9 + 3 * WARM));
  return (gasOf = { key, inner: [...all.slice(0, 2)], share: [...all.slice(2, 4)], ring: [...all.slice(4, 6)], low: [...all.slice(6, 9)], tables, clumps: all.slice(9 + 3 * WARM) });
}
export const WARM = 256; // rows of those tables
/** A run of numerical relativity laid over the signal: what it was made for, the mismatch, and its strain times distance. */
export const RUNS = ["SXS:BBH:0180", "SXS:BBH:0305"];
export function simulated(which, tilt = 0, turn = 0) {
  const [ratio, one, other, miss, ...rows] = out(x.gr_merger_run(which, tilt, turn));
  const column = (k) => Float64Array.from({ length: rows.length / 3 }, (_, i) => rows[3 * i + k]);
  return { name: RUNS[which], ratio, chi: [one, other], miss, t: column(0), plus: column(1), cross: column(2) };
}
/** The redshift at a distance in millions of parsecs, and that distance in km. */
export function redshift(mpc) {
  const [z, km] = out(x.gr_redshift(mpc));
  return { z, km };
}

// --- gas that falls round two holes: crates/grkit-web/src/falling.rs. G = c = 1 and both masses together are 1; the time is 0 at the beginning -----------------------
/** The same as in falling.rs there and in grkit-methods, and in nested.rs: M of time in a block, how often it is halved at most, a step's share of a radian, the gas that is gone for good or in a hole; the rings round the middle, from where to where; how wide the spot of a body is; and what is the faintest and the brightest gas. */
export const FALL = { block: 4, deepest: 6, turn: 0.1, lost: 2.618033988749895, away: 400, rings: 60, reach: [2, 160], spread: 0.7, tone: [0.02, 12] };
let run = "";
let runs = null;
let count = 0;
/**
 * Two holes with the mass ratio `ratio`, 1 or more, from `rounds` rounds before the peak on, and gas round them: small discs out to `lobe` of the Roche lobe of each, and a ring from
 * `ring[0]` to `ring[1]` of them. `held` keeps the holes as far apart as they begin, and `against` sends the gas the other way round. A run begins anew only if something of that changes, or with `anew`. The
 * calls below are about this one. The one before is put aside, and `fallAgain` takes it up as it was.
 */
export function fall({ ratio, rounds, held = false, against = false, lobe, ring }, anew = false) {
  const key = `${[ratio, rounds, held, against, lobe, ring]}`;
  if (key === run && !anew) return runs;
  x.gr_fall_turn(runs?.id ?? 0, 0);
  const n = out(x.gr_fall(ratio, rounds, Number(held), Number(against), lobe, ...ring));
  run = key;
  return (runs = n.length ? { key, id: ++count, from: n[0], long: n[1], omega: n[2], discs: [[n[3], n[4]], [n[5], n[6]]], ring: [n[7], n[8]], area: [...n.slice(9, 12)], beside: [...n.slice(12)] } : null);
}
/** What `fall()` gave for the run that goes on. */
export const fallFacts = () => runs;
/** Takes up the run again that gave `facts`, with all that had become of its bodies and its fluid. Three are kept beside the one that goes on. False if this one is gone: then there is none until the next `fall()`. */
export function fallAgain(facts) {
  if (facts === runs) return true;
  const there = Boolean(x.gr_fall_turn(runs?.id ?? 0, facts.id));
  runs = there ? facts : null;
  run = there ? facts.key : "";
  return there;
}
/** Both holes at a time, where they are drawn: `{ holes: [{ x, y, m, dark, stable }, …], apart, omega, one }`, `dark` and `stable` being the radii of the horizon and of the last stable orbit, and `one` the horizon's once they have become one. */
export function fallHoles(t) {
  const n = out(x.gr_fall_holes(t));
  return { holes: [0, 3].map((k) => ({ x: n[k], y: n[k + 1], m: n[k + 2], dark: n[8 + (2 * k) / 3], stable: n[9 + (2 * k) / 3] })), apart: n[6], omega: n[7], one: n[12] };
}
/** `n` more bodies, which fall for themselves. Gives the number of their batch, and `fallGo` takes that to a time by no more than `most` blocks: it says how many are left. */
export const fallAdd = (n) => x.gr_fall_add(n);
export const fallGo = (batch, t, most = 1e9) => x.gr_fall_go(batch, t, most);
/** What to put in the middle of a picture from above. */
export const MIDDLES = ["heavier", "lighter", "both"];
const looked = (n) => {
  const all = out(n);
  const { rings } = FALL;
  return { count: all[0], where: [0, 1, 2].map((k) => [...all.slice(1 + 6 * k, 7 + 6 * k)]), rings: [0, 1, 2].map((k) => [...all.slice(19 + rings * k, 19 + rings * (k + 1))]) };
};
/** What the first `batches` batches show at the time `t`, seen from above: `half` M up and down from `middle`, on `size` points, the picture turning along if `turning` is true. `where` has for each of the
 *  three gases its shares beside the heavier hole, beside the lighter one, elsewhere, in the one, in the other, and away, and `rings` how much of it there is in rings round the middle, over what there was at first.
 *  `map` has one number for each point, row by row from the top: 12 bits of how much gas there is, evenly in the logarithm as `gasAt` has it, and 10 each of the shares of the first two gases. */
export function fallLook(batches, t, { middle, turning, half, size: [w, h] }) {
  const it = looked(x.gr_fall_look(batches, t, MIDDLES.indexOf(middle), Number(turning), half, w, h));
  const at = x.gr_pixels();
  return { ...it, map: new Uint32Array(x.memory.buffer.slice(at, at + 4 * w * h)), w, h };
}
/** How much gas the brightness of a point of a map stands for, from 0 to 4095. */
export const gasAt = (bright) => FALL.tone[0] * ((1 + FALL.tone[1] / FALL.tone[0]) ** (bright / 4095) - 1);
/** The same without a map, out of counts that a graphics card has made. */
export function fallFinish(counts) {
  take(counts);
  return looked(x.gr_fall_finish());
}
export const fallBodies = (first, n) => out(x.gr_fall_bodies(first, n));
export const fallMoments = (t, long) => out(x.gr_fall_moments(t, long));
export function fallFrame(t, { middle, turning }) {
  const n = out(x.gr_fall_frame(t, MIDDLES.indexOf(middle), Number(turning)));
  return { middle: [n[0], n[1]], turned: [n[2], n[3]] };
}

// --- the same gas with pressure and viscosity: crates/grkit-web/src/fluid.rs, round the holes of the last `fall()` --------------------------------
/** The same as in fluid.rs and nested.rs of grkit-methods: the least gas in a cell, and how often a drawn place is traced back. */
export const FLUID = { least: 1e-6, undraw: 8 };
/** The gas at the beginning on `n` by `n` cells: how high it is over its radius, and Shakura and Sunyaev's α. Gives `{ n, least, first, hot, places }`: the width of the narrowest cell, how much gas there is, what friction heats gas by at the heavier hole's last stable orbit, and where cells begin and have their middles. */
export function fluid(n, thick, alpha) {
  const all = out(x.gr_fluid(n, thick, alpha));
  return { n, least: all[0], first: all[1], hot: all[2], places: all.slice(3) };
}
export const fluidCells = () => out(x.gr_fluid_cells());
/** What friction heats the gas of each of GRKit's own cells by, for a unit of its mass and of time. */
export const fluidHeat = () => out(x.gr_fluid_heat());
/** `steps` steps of `dt` by GRKit itself. Gives the time at which it then is. */
export const fluidGo = (dt, steps) => x.gr_fluid_go(dt, steps);
/** From now on GRKit keeps a film of its own fluid, for light to be followed through: `size` points to a side out to `reach` M, a picture every so many steps of `dt`, so many of them, and axes that stand still `calm` M after the peak. With `size` 0 none. */
export const fluidFilm = ({ size = 0, reach = 0, every = 1, dt = 0, layers = 0, calm = 0 } = {}) => x.gr_fluid_film(size, reach, every, dt, layers, calm);
/** From when to when it goes, or null. */
export const fluidFilmed = () => (([from, to]) => (to === undefined ? null : [from, to]))(out(x.gr_fluid_filmed()));
/** The time and the three axes of an eye at that moment of the run, lowered, as `lower` of mergerScene, with the holes where they are then, also where they are held apart. */
export function fluidEye(t, { tilt, turn, far }) {
  const all = out(x.gr_fluid_eye(t, tilt, turn, far));
  return [0, 3, 6, 9].map((k) => [...all.slice(k, k + 3)]);
}
/** What can be seen behind the gas. */
export const BEHIND = ["clouds", "stars", "chequers", "nothing"];
const sees = (t, { tilt, turn, far, half, fine }, { deep, bent, colour, beamed, late }, w, h, from, rows) => [t, tilt, turn, far, half, fine, deep, Number(bent) + 2 * Number(colour) + 4 * Number(beamed) + 8 * Number(late), w, h, from, rows];
/** Seven numbers for each ray of some rows of a picture that an eye has of that fluid by its own light: 1 and the direction on the sky, or zeros, then the light, the same times its warmth, and what is let through. `half` is as for mergerLook. */
export const fluidRays = (t, eye, look, w, h, from = 0, rows = h) => out(x.gr_fluid_rays(...sees(t, eye, look, w, h, from, rows)));
/** The same as pixels, row by row, or null where the film does not go that far. `look` has `hot`, `bright`, `behind` and `lines` as well. */
export function fluidSee(t, eye, look, w, h, from = 0, rows = h) {
  const n = x.gr_fluid_see(...sees(t, eye, look, w, h, from, rows), look.hot, look.bright, BEHIND.indexOf(look.behind), look.lines);
  return n ? new Uint8ClampedArray(x.memory.buffer, x.gr_pixels(), 4 * n).slice() : null;
}
export const fluidHoles = (t, dt, many) => out(x.gr_fluid_holes(t, dt, many));
/** What that shows: `near` has the gas beside either hole and elsewhere over what there was, `out` what has left over the edge of the grid, and the rest is as `fallLook` has it. */
export function fluidLook({ middle, turning, half, size: [w, h] }) {
  const all = out(x.gr_fluid_look(MIDDLES.indexOf(middle), Number(turning), half, w, h));
  const at = x.gr_pixels();
  return { near: [...all.slice(0, 3)], out: all[3], rings: [[...all.slice(4)]], map: new Uint32Array(x.memory.buffer.slice(at, at + 4 * w * h)), w, h };
}

// --- the energy generator: crates/grkit-web/src/generator.rs. Lengths in GM/c² of the hole now, energies in mc² of the capsule -----------
/** For a hole of spin `a`: `{ brink, round, best, from, locked }`. A capsule of angular momentum `brink` goes round at `round` for ever, `best` is
 *  the most that can come back and `from` where it has to be split for that, and `locked` is the share of the hole's mass that nothing takes out. */
export function station(a) {
  const [brink, round, best, from, locked] = out(x.gr_station(a));
  return { brink, round, best, from, locked };
}
function way(n) {
  const all = out(n);
  if (!all.length) return null;
  const rows = (all.length - 1) / 3;
  const column = (k) => Float64Array.from({ length: rows }, (_, i) => all[1 + 3 * i + k]);
  return { end: ENDS[all[0]], n: rows, t: column(0), r: column(1), phi: column(2) };
}
/** The way of a capsule from rest far away with angular momentum `l`, from `r` on, as `{ end, n, t, r, phi }` by a clock far away. */
export const capsule = (a, l, r, { outwards = false, away = r, rows = 4000 } = {}) => way(x.gr_capsule(a, l, r, Number(outwards), away, rows));
/** The same for its first flash of light if it splits at `r`, or the second. */
export const flash = (a, l, r, { outwards = false, away = 9, which = 0, rows = 1500 } = {}) => way(x.gr_flash(a, l, r, Number(outwards), which, away, rows));
/** What comes of a split at `r`: `back` to the station, and `energy` and `momentum` that fall into the hole. */
export function split(a, l, r, outwards = false) {
  const [back = 0, energy = 1, momentum = l] = out(x.gr_split(a, l, r, Number(outwards)));
  return { back, energy, momentum };
}
/** The hole `{ mass, spin }` after it has taken that in from capsules that weigh `share` of its first mass, with the mass `locked` in it. */
export function after({ mass, spin }, share, { energy, momentum }) {
  const [m, a, locked] = out(x.gr_after(mass, spin, share, energy, momentum));
  return { mass: m, spin: a, locked };
}
/** How fast space is dragged round at each of `n` radii, in radians for each GM/c³. */
export const dragged = (a, from, to, n) => out(x.gr_dragged(a, from, to, n));

// --- a wave past the Earth: crates/grkit-web/src/waves.rs. Metres and seconds, directions Earth-fixed; the time 0 is the middle of the signal at the middle of the Earth ------------
export const EARS = ["Hanford", "Livingston", "Virgo", "KAGRA", "LISA"];
function take(list) {
  const at = x.gr_in(list.length); // first, because the memory may have to grow for it, and then its old buffer is gone
  new Float64Array(x.memory.buffer, at, list.length).set(list);
}
let passing = "";
let passes = null;
function wave(key, ask, more = () => ({})) {
  if (key === passing) return passes;
  const n = out(ask());
  passing = key;
  if (!n.length) return (passes = null);
  const three = (k) => [n[k], n[k + 1], n[k + 2]];
  const detectors = EARS.map((name, i) => {
    const k = 12 + 11 * i;
    return { name, at: three(k), arms: [three(k + 3), three(k + 6)], length: n[k + 9], early: n[k + 10] };
  });
  return (passes = { key, from: n[0], to: n[1], peak: n[2], n: three(3), x: three(6), y: three(9), detectors, ...more(n.subarray(12 + 11 * EARS.length)) });
}
/** The wave of two black holes that merge, over `longitude` and `latitude`. Angles in radians, masses in Suns, `mpc` millions of parsecs. The calls below are about the wave asked for last: the same wave costs nothing again. */
export const mergerWave = ({ heavy, light, spin = 0, mpc, tilt, turn = 0, longitude, latitude, psi = 0, before }) =>
  wave(`m ${[heavy, light, spin, mpc, tilt, turn, longitude, latitude, psi, before]}`, () => x.gr_wave_merger(heavy, light, spin, mpc, tilt, turn, longitude, latitude, psi, before));
/** The wave of two masses on a drawn path, `points` a flat list of time, right, up, and on its mirror image. Gives also `size`, metres to a unit of the drawing, `energy`, and the smoothed `path`: x, y and speed, `rows` times. */
export const drawnWave = ({ points, name, smooth, lasts, fastest, suns, parsecs, longitude, latitude, psi = 0 }, rows = 361) =>
  wave(`d ${[name, smooth, lasts, fastest, suns, parsecs, longitude, latitude, psi]}`, () => {
    take(points);
    return x.gr_wave_drawn(smooth, lasts, fastest, suns, parsecs, longitude, latitude, psi, rows);
  }, (n) => ({ size: n[0], energy: n[1], path: n.slice(2) }));
/** h₊ and h× at the middle of the Earth, in turn, at `n` times. */
export const strainOf = (from, to, n) => out(x.gr_wave_strain(from, to, n));
/** What becomes of short ways between free masses, `pairs` a flat list of places in Earth's radii and ways. */
export function moved(t, larger, pairs) {
  take(pairs);
  return out(x.gr_wave_moves(t, larger));
}
export const GROUND = ["still", "ripples", "usual"];
/** By what factor places in the directions `list` are drawn farther from the middle of the Earth. */
export function stretched(t, ground, larger, list) {
  take(list);
  return out(x.gr_wave_stretch(t, GROUND.indexOf(ground), larger));
}
/** The Earth in the wave, as pixels: an eye over the longitude `yaw` and the latitude `pitch`, `size` pixels to the radius, the middle at `at`. */
export function globe({ t, yaw, pitch, size, at, ground, larger, tint = 1, space = 1, light = false, rim = 0, w, h }) {
  x.gr_wave_globe(t, yaw, pitch, size, ...at, GROUND.indexOf(ground), larger, tint, space, Number(light), rim, w, h);
  return new Uint8ClampedArray(x.memory.buffer, x.gr_pixels(), 4 * w * h);
}
/** What a detector records: when it begins, the `step`, how far the signal stands out (`ratio`), how well and when it is told (`sigma`, `when`), the band, and lists of the strain, the signal and all, these two in units of the noise. */
export function hear(k, { worse = 1, seed = 0 } = {}) {
  const all = out(x.gr_wave_hear(k, worse, seed));
  const [from, step, ratio, sigma, when, low, high, n] = all;
  const column = (j) => Float64Array.from({ length: n }, (_, i) => all[8 + 3 * i + j]);
  return { from, step, ratio, sigma, when, low, high, n, strain: column(0), signal: column(1), all: column(2) };
}
/** Where the recordings of the detectors `which` (numbers) put the source: call `hear` for each first. */
export function whence(which, finest = 64) {
  const n = out(x.gr_wave_where(which.reduce((m, k) => m | (1 << k), 0), finest));
  const three = (k) => [n[k], n[k + 1], n[k + 2]];
  const rings = Array.from({ length: n[0] }, (_, i) => ({ axis: three(1 + 5 * i), cos: n[4 + 5 * i], sigma: n[5 + 5 * i] }));
  let k = 1 + 5 * n[0];
  const crossings = n[k] ? [three(k + 1), three(k + 4)] : null;
  k += 7;
  const pieces = Array.from({ length: n[k + 2] }, (_, i) => ({ n: three(k + 3 + 5 * i), width: n[k + 6 + 5 * i], before: n[k + 7 + 5 * i] }));
  return { rings, crossings, half: n[k], most: n[k + 1], pieces };
}
/** How strong the wave is at each frequency, against `noiseOf(…) × √f`: pairs of both. */
export const spectrumOf = (n = 240) => out(x.gr_wave_spectrum(n));
/** A detector's noise, √S in 1/√Hz, at `n` frequencies evenly in the logarithm. */
export const noiseOf = (k, from, to, n) => out(x.gr_wave_noise(k, from, to, n));

// --- clouds of gas that hold themselves together and collide: crates/grkit-web/src/clouds.rs. G = c = 1, and a length of 1 is whatever a radius of 1 stands for ------------------
/** The same as in clouds.rs and ball.rs of grkit-methods and in clouds.rs of grkit-web: blocks to a side whose masses give the potential at the edge, the share of the longest step that is taken and how long one is at most beside gravity, rounds of multigrid for each stage of a step, rounds of smoothing before and after
 *  a coarser grid, cells and rounds of the coarsest one, the least pressure at a face over that of its cell, rows of a ball's shape, and how far a ray goes at once and where it ends. */
export const CLOUDS = { blocks: 8, pace: 0.8, haste: 4, rounds: 2, smooth: [1, 1], last: [10, 10], thin: 0.05, rows: 2001, stride: 0.75, opaque: 0.005 };
/** Two clouds of the masses `m` and the radii `r` that come together: `near` is how close their middles would come as points, over the sum of the radii, and `fast` their speed over that of falling from rest far away. The calls
 *  below are about the last ones. Null if there are no such clouds. */
export function meeting({ m, r, gamma, near, fast }) {
  const all = out(x.gr_meeting(...m, ...r, gamma, near, fast));
  if (!all.length) return null;
  const clouds = [0, 1].map((k) => {
    const c = all.slice(4 + 8 * k, 12 + 8 * k);
    return { m: m[k], r: r[k], at: [...c.slice(0, 3)], goes: [...c.slice(3, 6)], middle: c[6], press: c[7] };
  });
  return { gamma, half: all[0], least: [all[1], all[2]], index: all[3], clouds, theta: all.slice(20) };
}
/** How compact a ball of such gas can be before it gives way: `{ compact, warm, deepest }`, the first being 2Gm/c² over its radius. */
export function meetingLimit(gamma) {
  const [compact, warm, deepest] = out(x.gr_meeting_limit(gamma));
  return { compact, warm, deepest };
}
/** The same gas by GRKit itself, on `n`³ cells: from the beginning, on towards a time by `most` steps, with its weight changed, and what there is of it. */
export const meetingBegin = (n) => x.gr_meeting_begin(n);
export const meetingGo = (t, most) => x.gr_meeting_go(t, most);
export const meetingWeigh = (by) => x.gr_meeting_weigh(...by);
export function meetingCounts() {
  const [t, step, steps, mass, first, moving, inner, bound, dense, warm] = out(x.gr_meeting_counts());
  return { t, step, steps, mass, first, moving, inner, bound, dense, warm };
}
export const meetingCells = () => out(x.gr_meeting_cells());
/** Some rows of what an eye sees of it, four numbers a pixel: light, the same times how warm the gas is, light times the first cloud's share, and what comes through from behind. */
export const meetingSee = ({ tilt, turn, far, half }, { deep, dense, warm, power }, w, h, from = 0, rows = h) => out(x.gr_meeting_see(tilt, turn, far, half, deep, dense, warm, power, w, h, from, rows));
/** A cut through the plane that they go round in, `half` up and down, three numbers a point: how much gas, how warm, and the first cloud's share. */
export const meetingCut = (half, { dense, warm }, w, h) => out(x.gr_meeting_cut(half, dense, warm, w, h));
