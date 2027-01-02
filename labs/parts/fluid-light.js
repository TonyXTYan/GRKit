// The fluid of fluid-gpu.js as an eye near both holes sees it, by WebGPU. Rays of light are followed back through the space of both holes as in the lab where they merge (merger-gpu.js, whose programs
// these are), and what each gathers on its way is the light of the gas that was there when it came by: from a film that fluid-gpu.js keeps. labs/tools/check_fluid_light.mjs holds it against sums done apart.
//
// The gas gives out as light what friction heats it by, as if at once. A layer of it is grey and as high as the fluid has it, H = c/ω with c² = h² Σ m/r and ω² = Σ m/r³, and through its whole height lets e^(−τ) of
// the light pass, τ being `deep` times how much gas there is. So that a side of it gives out the heat q whatever τ is, the source is S = q/(1 − e^(−τ)), and along a ray dI/dτ = S − I, in the gas's own frame.

import * as gr from "../kit/gr.js";
import { stock } from "./card.js";
import { COLUMN, ENDS, SIGMAS } from "./haze.js";
import { CUBIC, PITCH, SPACE, Tracer, airOf, programs } from "./merger-gpu.js";
import { uniforms, wayFor } from "./merger-view.js";

const MOST = 1500; // steps of a ray
const OPAQUE = 1e-4; // a ray ends where less than this is let through: what lies behind can be a thousand times brighter
const RAYS = `${SPACE}${PITCH}${CUBIC}struct Film {
  first: f32, newest: f32, every: f32, now: f32, // numbers of its pictures, M between them, and the time of the gas that the eye's own time is
  fine: f32, wide: f32, reach: f32, layers: f32,
  high: f32, deep: f32, colour: f32, bright: f32, // and whether the shift in frequency changes the two
  late: f32, bent: f32, calm: f32, back: f32,     // whether light takes its time and is bent, from when on both holes are one, and how long light takes from the middle
  along: vec2f, spare2: vec2f,
}
@group(0) @binding(11) var film: texture_2d_array<f32>;
@group(0) @binding(12) var between: sampler;
@group(0) @binding(13) var<uniform> F: Film;
/* when what a ray meets after the time s, which is less than nothing, sent out its light */
fn then(s: f32) -> f32 { return select(-F.back, s, F.late > .5); }
fn holes(s: f32) -> Two {
  var h = two(then(s));
  if (F.bent < .5) { h.m = vec2f(0.); h.s = vec2f(0.); }
  return h;
}
fn along(h: Two, s: f32) -> vec2f { return select(normalize(h.b - h.a), F.along, then(s) > F.calm); }
/* how much gas there is at y, its speed along both axes that turn with the holes, and how warm it is */
fn gas(y: vec2f, axis: vec2f, s: f32) -> vec4f {
  let own = vec2f(dot(y, axis), dot(y, vec2f(-axis.y, axis.x))) / F.fine;
  let at = .5 + .5 / F.wide * asinh(own);
  let k = clamp((F.now + then(s)) / F.every, F.first, F.newest);
  let i = floor(k);
  let j = min(i + 1., F.newest);
  let n = i32(F.layers);
  return mix(textureSampleLevel(film, between, at, i32(i) % n, 0.), textureSampleLevel(film, between, at, i32(j) % n, 0.), k - i);
}
/* the height of the layer */
fn height(h: Two, y: vec2f) -> f32 {
  let r = max(vec2f(distance(y, h.a), distance(y, h.b)), vec2f(.1));
  let m = U.two.xy / r;
  return F.high * sqrt((m.x + m.y) / dot(m, 1. / (r * r)));
}
/* 1 − e^(−x), also for an x so small that nothing of it would be left in single precision */
fn part(x: f32) -> f32 { return select(1. - exp(-x), x * (1. - .5 * x * (1. - x / 3.)), x < .02); }
var<private> haze: vec4f;
/* what the gas adds to a ray that goes from x to y in the time h, s after the eye's */
fn gather(mid: Two, s: f32, h: f32, large: f32, x: vec3f, y: vec3f, dx: vec3f, dy: vec3f, p: vec3f, q: vec3f, dp: vec3f, dq: vec3f) {
  let out = max(length(x.xy), length(y.xy));
  let top = ${SIGMAS}. * F.high * (out + length(mid.b - mid.a));
  let rise = y.z - x.z;
  if (min(abs(x.z), abs(y.z)) > top && x.z * y.z > 0.) { return; }
  var first = 0.;
  var last = 1.;
  if (abs(rise) > 1e-3) { // only what lies in the layer, and a little more because the way is bent
    let a = (-top - x.z) / rise;
    let b = (top - x.z) / rise;
    first = clamp(min(a, b) - .1, 0., 1.);
    last = clamp(max(a, b) + .1, 0., 1.);
  }
  if (!(last > first)) { return; }
  let half_ = cubic(x, y, dx, dy, .5);
  let n = clamp(ceil((last - first) * distance(x, y) / max(.12 * height(mid, half_.xy), .002)), 3., 64.);
  for (var k = 0.; k < n; k += 1.) {
    let u = first + (k + .5) / n * (last - first);
    let z = cubic(x, y, dx, dy, u);
    var now = mid; // in a part of a step they go straight on
    if (F.late > .5) {
      now.a += (u - .5) * h * mid.va;
      now.b += (u - .5) * h * mid.vb;
    }
    let tall = height(now, z.xy);
    let up = z.z / tall;
    if (abs(up) > ${SIGMAS}. || distance(z, U.at.xyz) < .1) { continue; }
    let axis = along(now, s + u * h);
    let it = gas(z.xy, axis, s + u * h);
    if (!(it.x > 1e-5)) { continue; }
    let light = near(now, z, cubic(p, q, dp, dq, u));
    let nu = pitch(light, vec3f(it.y * axis + it.z * vec2f(-axis.y, axis.x), 0.));
    if (!(nu > 0. && nu < 1e4)) { continue; }
    let deep = F.deep * it.x;
    let depth = deep * ${1 / COLUMN} * (exp(-.5 * up * up) - ${ENDS}) * abs(h) * (last - first) / n * nu / (light.goes * tall);
    let through = exp(-depth);
    let hot = it.w * it.w * it.w * it.w * it.x / part(deep);
    let g = 1. / (large * nu);
    let given = haze.z * part(depth) * hot * select(1., g * g * g * g, F.bright > .5);
    haze = vec4f(haze.xy + given * vec2f(1., sqrt(sqrt(hot)) * select(1., g, F.colour > .5)), haze.z * through, 0.);
  }
}
/* where the light came from that arrives at the pixel, with 1 behind it, or 1.5 if it went through gas, or zeros for out of a hole, with .25 if it did */
fn follow(pixel: vec2f) -> vec4f {
  let screen = ((pixel + .5) / U.size.xy * 2. - 1.) * U.edge.zw * vec2f(1., -1.);
  let d = normalize(U.ahead.xyz + screen.x * U.right.xyz + screen.y * U.up.xyz);
  var x = U.at.xyz;
  var p = U.lower[0].xyz - d.x * U.lower[1].xyz - d.y * U.lower[2].xyz - d.z * U.lower[3].xyz;
  var s = 0.;
  var now = holes(0.);
  let far = length(x);
  let end = max(150., far + 1.);
  var large = 1.;
  haze = vec4f(0., 0., 1., 0.);
  var one = flow(now, x, p);
  for (var i = 0; i < ${MOST}; i++) {
    let da = length(x - vec3f(now.a, 0.));
    let db = length(x - vec3f(now.b, 0.));
    let k = select(1., 2., s < -far - 60.); // what has hung about close to a hole for long does not come away any more
    if (da < k * now.edge.x || db < k * now.edge.y || s < -far - 260.) { break; }
    if (dot(x, x) > end * end && dot(x, one.dx) < 0.) { return vec4f(-normalize(one.dx), select(1., 1.5, haze.z < 1.)); }
    let h = -U.at.w * min(da, db);
    let mid = holes(s + .5 * h);
    let b = flow(mid, x + .5 * h * one.dx, p + .5 * h * one.dp);
    let c = flow(mid, x + .5 * h * b.dx, p + .5 * h * b.dp);
    now = holes(s + h);
    let e = flow(now, x + h * c.dx, p + h * c.dp);
    let y = x + h / 6. * (one.dx + 2. * (b.dx + c.dx) + e.dx);
    let q = p + h / 6. * (one.dp + 2. * (b.dp + c.dp) + e.dp);
    var next = flow(now, y, q);
    if (min(length(x.xy), length(y.xy)) - .5 * distance(x, y) < F.reach) { // where some of it can be
      gather(mid, s, h, large, x, y, h * one.dx, h * next.dx, p, q, h * one.dp, h * next.dp);
      if (haze.z < ${OPAQUE}) { return vec4f(0., 0., 0., .25); }
    }
    x = y;
    let long = length(q);
    large *= long;
    p = q / long;
    next.dp /= long;
    one = next;
    s += h;
    if (!(dot(x, x) < 1e6 && dot(p, p) < 2.)) { break; }
  }
  return vec4f(0., 0., 0., select(0., .25, haze.z < 1.));
}
`;
/** All the programs, for its check as well. */
export const LIGHT = programs(RAYS);
/** When two holes that fall together count as one for the gas's film, M after the peak of their waves: their distance says no direction any more. */
export const CALM = 8;
/** How far out an eye sees the gas, over where the ring ends at first: friction spreads it. */
export const REACH = 1.5;
/** For holes that are held apart, the same as wayFor() gives: round the time `t` of the run, as far back as light can have taken. */
function circling(t, zero) {
  const back = 700;
  const rows = new Float32Array(4 * (back + 2));
  const { apart, omega, holes: [a, b] } = gr.fallHoles(t);
  const turned = Math.atan2(b.y - a.y, b.x - a.x);
  for (let k = 0; k < back + 2; k++) {
    const phi = turned + omega * (k - back);
    rows.set([apart * Math.cos(phi), apart * Math.sin(phi), -omega * apart * Math.sin(phi), omega * apart * Math.cos(phi)], 4 * k);
  }
  return { from: zero - back, step: 1, count: back + 2, data: rows };
}

export class Light {
  /** Programs on the fluid's device, and the sky. */
  static async make(device) {
    device.pushErrorScope("validation");
    const tracer = await Tracer.make(device, LIGHT);
    const wrong = await device.popErrorScope();
    if (wrong) throw new Error(wrong.message);
    tracer.stars(stock());
    const between = device.createSampler({ magFilter: "linear", minFilter: "linear" });
    return Object.assign(new Light(), { device, tracer, between, see: device.createBuffer({ size: 80, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST }) });
  }
  /** What the picture of a moment needs of the gas: from when to when. */
  static needs(t, { tilt, reach, late }) {
    const across = late ? reach * Math.sin(tilt) : 0;
    return [t - across - 30, t + across + 18]; // a little more, because light is slower near the holes
  }
  /** The uniforms of one picture of `fluid` when light had to set out from the middle at `t`. `run` is what gr.fall() was asked for, and `eye` has `{ tilt, turn, far, half, fine }`. */
  given(fluid, run, t, eye, look, w, h) {
    const { film } = fluid;
    const binary = { ratio: run.ratio, chi: [0, 0], rounds: run.rounds };
    const { start } = gr.merger(binary);
    const { from } = gr.fallFacts();
    const { t: time } = gr.mergerScene({ t: run.held ? start : from + t, ...eye }); // when the light is there
    const back = time - (run.held ? start : from + t);
    const way = run.held ? circling(t + back, time) : wayFor(binary);
    if (run.held || this.way !== way.data) this.tracer.lay(way.data);
    this.way = way.data;
    const it = uniforms({ binary, t: run.held ? start : from + t, ...eye }, { w, h }, way);
    if (run.held) it.set.lower = gr.fluidEye(t, eye); // they have gone on round since the beginning, where the signal's stand
    if (!look.bent) it.set.lower = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]];
    const every = film.every * fluid.dt;
    const calm = run.held ? 1e9 : CALM - time;
    this.device.queue.writeBuffer(this.see, 0, new Float32Array([
      film.first, film.newest, every, t + back, film.fine, film.wide, film.reach, film.layers,
      fluid.thick, look.deep, Number(look.colour), Number(look.beamed), Number(look.late), Number(look.bent), calm, back, ...fluid.along(run.held ? t : CALM - from), 0, 0,
    ]));
    it.set.high = fluid.thick; // so that there is room for what the rays gather
    it.air = airOf({ high: fluid.thick, bright: look.bright, hot: look.hot, behind: look.behind, lines: look.lines });
    it.more = { 11: film.texture.createView({ dimension: "2d-array" }), 12: this.between, 13: this.see };
    return it;
  }
  /** As `picture` of the tracer: pixels row by row from the top, and how many rays that took. */
  picture(fluid, run, t, eye, look, w, h, how) {
    return this.tracer.picture(this.given(fluid, run, t, eye, look, w, h), w, h, how);
  }
  destroy() {
    for (const buffer of Object.values(this.tracer.buffers)) buffer.destroy();
    this.tracer.buffers = {};
    this.see.destroy();
  }
}
