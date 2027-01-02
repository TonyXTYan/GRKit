// Gas in three dimensions that is held together by its own gravity, for a graphics card by WebGPU: the same cells, waves, steps and rounds of multigrid as in crates/grkit-methods/src/clouds.rs, in single
// precision. What the clouds are at the beginning comes from GRKit. The card keeps the time and the length of the steps for itself, so that nothing has to wait for an answer.
// labs/tools/check_clouds_gpu.mjs holds both against each other.

import * as gr from "../kit/gr.js";

const float = (v) => (Number.isInteger(v) ? v.toFixed(1) : String(v));
const { blocks: BLOCKS, pace: PACE, haste: HASTE, rounds: ROUNDS, smooth: SMOOTH, last: LAST, thin: THIN } = gr.CLOUDS;
const ALL = BLOCKS ** 3;
const ROW = 12; // numbers of a block
const ASK = `
struct Cloud { at: vec4f, goes: vec4f } // its middle and radius; how fast, and the density in its middle
struct Ask { n: u32, aimed: u32, h: f32, half_: f32, gamma: f32, least: f32, cold: f32, goal: f32, by: vec2f, index: f32, rows: f32, clouds: array<Cloud, 2>, press: vec4f }
struct Now { t: f32, dt: f32, carry: f32, steps: f32, by: vec2f, fastest: f32, spare: f32 }
struct Block { at: vec4f, sums: vec4f, more: vec4f } // centre of mass and mass; fastest wave, the first cloud's mass, kinetic and inner energy; gravity's, and the densest cell
`;
/** What a cell's numbers say: a is the density and the momentum, b the energy and how much is the first cloud's. */
const PRIM = `
struct Prim { w: vec4f, q: vec2f } // density and velocity; pressure, and the first cloud's share
fn prim(a: vec4f, b: vec2f) -> Prim {
  let v = a.yzw / a.x;
  let inner = b.x - .5 * dot(a.yzw, v);
  return Prim(vec4f(a.x, v), vec2f(max((ask.gamma - 1.) * inner, ask.cold), b.y / a.x));
}
`;
const HELD = `
struct Cell { a: vec4f, b: vec2f }
fn held(a: vec4f, b: vec2f) -> Cell { // a cell that has hardly any gas left is empty, and none is colder than that
  let low = ask.cold / (ask.gamma - 1.);
  if (!(a.x > ask.least)) { return Cell(vec4f(ask.least, 0., 0., 0.), vec2f(low, ask.least * select(.5, clamp(b.y / a.x, 0., 1.), a.x > 0.))); }
  return Cell(a, vec2f(max(b.x, .5 * dot(a.yzw, a.yzw) / a.x + low), clamp(b.y, 0., a.x)));
}
`;
/** One stage of a step. */
export const STAGE = `${ASK}
override keep: f32 = 0.;
@group(0) @binding(0) var<storage, read> a: array<vec4f>;
@group(0) @binding(1) var<storage, read> b: array<vec2f>;
@group(0) @binding(2) var<storage, read_write> na: array<vec4f>;
@group(0) @binding(3) var<storage, read_write> nb: array<vec2f>;
@group(0) @binding(4) var<storage, read> phi: array<f32>;
@group(0) @binding(5) var<storage, read> rim: array<f32>;
@group(0) @binding(6) var<storage, read_write> want: array<f32>;
@group(0) @binding(7) var<storage, read> now: Now;
@group(0) @binding(8) var<uniform> ask: Ask;
${PRIM}${HELD}
fn index(p: vec3i) -> u32 { let q = vec3u(p); return (q.z * ask.n + q.y) * ask.n + q.x; }
fn limited(a: vec4f, b: vec4f) -> vec4f {
  let least = min(min(1.5 * abs(a), 1.5 * abs(b)), .5 * abs(a + b));
  return select(vec4f(0.), sign(a) * least, a * b > vec4f(0.));
}
struct Side { w: vec4f, q: vec2f, up: f32 } // a cell, with the velocity across the face first, and its potential
fn gas(p: vec3i, k: u32) -> Side {
  let n = i32(ask.n);
  let c = clamp(p, vec3i(0), vec3i(n - 1));
  let i = index(c);
  var it = prim(a[i], b[i]);
  var up = phi[i];
  if (any(c != p)) { // beyond the edge there is nothing, and the potential goes on so that it is right at the edge
    it.w.x = ask.least;
    it.q.x = ask.cold;
    let side = 2 * k + select(0u, 1u, p[k] > 0);
    let face = rim[(side * ask.n + u32(c[(k + 2) % 3])) * ask.n + u32(c[(k + 1) % 3])];
    if (abs(p[k] - c[k]) == 1) { up = 2. * face - up; }
  }
  if (k == 1) { it.w = it.w.xzwy; } else if (k == 2) { it.w = it.w.xwyz; }
  return Side(it.w, it.q, up);
}
/* the state at the face that b has towards c. Beside balance only what is left over is limited */
fn face(a: Side, b: Side, c: Side) -> Prim {
  let w = b.w + .5 * limited(b.w - a.w, c.w - b.w);
  let before = a.q.x - b.q.x + .5 * (a.w.x + b.w.x) * (a.up - b.up);
  let after = c.q.x - b.q.x + .5 * (b.w.x + c.w.x) * (c.up - b.up);
  let l = limited(vec4f(-before, b.q.y - a.q.y, 0., 0.), vec4f(after, c.q.y - b.q.y, 0., 0.));
  return Prim(w, vec2f(max(b.q.x - .5 * b.w.x * (c.up - b.up) + .5 * l.x, ${float(THIN)} * b.q.x), b.q.y + .5 * l.y));
}
struct Flux { a: vec4f, b: vec2f }
fn waves(l: Prim, r: Prim) -> Flux {
  let cl = sqrt(ask.gamma * l.q.x / l.w.x);
  let cr = sqrt(ask.gamma * r.q.x / r.w.x);
  let sl = min(l.w.y - cl, r.w.y - cr);
  let sr = max(l.w.y + cl, r.w.y + cr);
  let ml = l.w.x * (sl - l.w.y);
  let mr = r.w.x * (sr - r.w.y);
  let star = (r.q.x - l.q.x + ml * l.w.y - mr * r.w.y) / (ml - mr);
  let from_l = star >= 0.;
  let w = select(r.w, l.w, from_l);
  let q = select(r.q, l.q, from_l);
  let s = select(sr, sl, from_l);
  let m = select(mr, ml, from_l);
  let e = q.x / (ask.gamma - 1.) + .5 * w.x * dot(w.yzw, w.yzw);
  var rho = w.x;
  var normal = w.y;
  var p = q.x;
  var all = e;
  if (select(sr > 0., sl < 0., from_l)) {
    rho = m / (s - star);
    normal = star;
    p = q.x + m * (star - w.y);
    all = ((s - w.y) * e - q.x * w.y + p * star) / (s - star);
  }
  let mass = rho * normal;
  return Flux(vec4f(mass, mass * normal + p, mass * w.zw), vec2f((all + p) * normal, mass * q.y));
}
@compute @workgroup_size(4, 4, 4) fn go(@builtin(global_invocation_id) id: vec3u) {
  let p = vec3i(id);
  let i = index(p);
  var da = vec4f(0.);
  var db = vec2f(0.);
  let over = 1. / ask.h;
  for (var k = 0u; k < 3; k++) {
    var on = vec3i(0);
    on[k] = 1;
    let m2 = gas(p - 2 * on, k);
    let m1 = gas(p - on, k);
    let o = gas(p, k);
    let p1 = gas(p + on, k);
    let p2 = gas(p + 2 * on, k);
    let low = waves(face(m2, m1, o), face(p1, o, m1));
    let high = waves(face(m1, o, p1), face(p2, p1, o));
    var ca = over * (low.a - high.a);
    ca.y -= .5 * over * o.w.x * (p1.up - m1.up);
    if (k == 1) { ca = ca.xwyz; } else if (k == 2) { ca = ca.xzwy; }
    da += ca;
    db += over * (low.b - high.b);
    db.x -= .5 * over * (low.a.x * (o.up - m1.up) + high.a.x * (p1.up - o.up));
  }
  let it = held(mix(a[i] + now.dt * da, na[i], keep), mix(b[i] + now.dt * db, nb[i], keep));
  na[i] = it.a;
  nb[i] = it.b;
  want[i] = ${float(4 * Math.PI)} * ask.h * ask.h * it.a.x;
}
`;
/** What there is in each of the blocks, and from that the next step and the potential at the edge. */
const COUNT = `${ASK}
@group(0) @binding(0) var<storage, read> a: array<vec4f>;
@group(0) @binding(1) var<storage, read> b: array<vec2f>;
@group(0) @binding(4) var<storage, read> phi: array<f32>;
@group(0) @binding(6) var<storage, read_write> blocks: array<Block>;
@group(0) @binding(8) var<uniform> ask: Ask;
${PRIM}
var<workgroup> parts: array<Block, 64>;
@compute @workgroup_size(64) fn count(@builtin(workgroup_id) id: vec3u, @builtin(local_invocation_index) own: u32) {
  let wide = ask.n / ${BLOCKS};
  var it = Block(vec4f(0.), vec4f(0.), vec4f(0.));
  let middle = (vec3f(id * wide) + .5 * f32(wide)) * ask.h - ask.half_;
  for (var j = own; j < wide * wide * wide; j += 64) {
    let p = vec3u(j % wide, j / wide % wide, j / wide / wide);
    let q = id * wide + p;
    let i = (q.z * ask.n + q.y) * ask.n + q.x;
    let w = prim(a[i], b[i]);
    let x = (vec3f(p) + .5 - .5 * f32(wide)) * ask.h;
    let v = abs(w.w.yzw);
    let moving = .5 * w.w.x * dot(v, v);
    it.at += w.w.x * vec4f(x, 1.);
    it.sums += vec4f(0., b[i].y, moving, b[i].x - moving);
    it.sums.x = max(it.sums.x, max(v.x + v.y + v.z + 3. * sqrt(ask.gamma * w.q.x / w.w.x), ${float(HASTE * Math.sqrt(4 * Math.PI))} * ask.h * sqrt(w.w.x)));
    it.more.x += .5 * w.w.x * phi[i];
    it.more.y = max(it.more.y, w.w.x);
    it.more.z = max(it.more.z, w.q.x / w.w.x);
  }
  parts[own] = it;
  workgroupBarrier();
  if (own > 0) { return; }
  for (var k = 1; k < 64; k++) {
    let o = parts[k];
    it.at += o.at;
    it.sums = vec4f(max(it.sums.x, o.sums.x), it.sums.yzw + o.sums.yzw);
    it.more = vec4f(it.more.x + o.more.x, max(it.more.yz, o.more.yz), 0.);
  }
  let size = ask.h * ask.h * ask.h;
  blocks[(id.z * ${BLOCKS} + id.y) * ${BLOCKS} + id.x] = Block(vec4f(middle + it.at.xyz / it.at.w, it.at.w * size), vec4f(it.sums.x, it.sums.yzw * size), vec4f(it.more.x * size, it.more.yzw));
}
`;
const CLOCK = `${ASK}
@group(0) @binding(5) var<storage, read> blocks: array<Block>;
@group(0) @binding(6) var<storage, read_write> now: Now;
@group(0) @binding(8) var<uniform> ask: Ask;
@compute @workgroup_size(1) fn tick() {
  var most = 0.;
  for (var k = 0; k < ${ALL}; k++) { most = max(most, blocks[k].sums.x); }
  let left = max((ask.goal - now.t) - now.carry, 0.);
  let dt = min(${float(PACE)} * ask.h / most, left);
  // what the sum loses is carried on
  let add = dt + now.carry;
  let t = now.t + add;
  now.carry = add - (t - now.t);
  now.t = t;
  now.dt = dt;
  now.steps += select(0., 1., dt > 0.);
  now.fastest = most;
}
/* by what each cloud's gas has to be more: for as much as is asked for, or as asked */
@compute @workgroup_size(1) fn gauge() {
  var sums = vec2f(0.);
  for (var k = 0; k < ${ALL}; k++) { sums += vec2f(blocks[k].sums.y, blocks[k].at.w - blocks[k].sums.y); }
  now.by = select(ask.by, ask.by / sums, ask.aimed > 0);
}
`;
const RIM = `${ASK}
@group(0) @binding(5) var<storage, read> blocks: array<Block>;
@group(0) @binding(6) var<storage, read_write> rim: array<f32>;
@group(0) @binding(8) var<uniform> ask: Ask;
@compute @workgroup_size(8, 8) fn edge(@builtin(global_invocation_id) id: vec3u) {
  let axis = id.z / 2;
  var x = vec3f(0.);
  x[axis] = select(-ask.half_, ask.half_, id.z % 2 == 1);
  x[(axis + 1) % 3] = (f32(id.x) + .5) * ask.h - ask.half_;
  x[(axis + 2) % 3] = (f32(id.y) + .5) * ask.h - ask.half_;
  var sum = 0.;
  for (var k = 0; k < ${ALL}; k++) { sum += blocks[k].at.w / distance(x, blocks[k].at.xyz); }
  rim[(id.z * ask.n + id.y) * ask.n + id.x] = -sum;
}
`;
/** The clouds at the beginning, and more or less of their gas. */
const START = `${ASK}
@group(0) @binding(2) var<storage, read_write> a: array<vec4f>;
@group(0) @binding(3) var<storage, read_write> b: array<vec2f>;
@group(0) @binding(4) var<storage, read> theta: array<f32>;
@group(0) @binding(6) var<storage, read_write> want: array<f32>;
@group(0) @binding(7) var<storage, read> now: Now;
@group(0) @binding(8) var<uniform> ask: Ask;
${HELD}
fn cloud(k: u32, x: vec3f) -> vec2f { // density and pressure, the mean of eight places in the cell
  let c = ask.clouds[k];
  let e = x - c.at.xyz;
  if (length(e) > c.at.w + ask.h) { return vec2f(0.); }
  var sum = vec2f(0.);
  for (var j = 0u; j < 8; j++) {
    let u = length(e + .25 * ask.h * (2. * vec3f(f32(j & 1), f32((j >> 1) & 1), f32(j >> 2)) - 1.)) / c.at.w * ask.rows;
    if (u < ask.rows) {
      let i = u32(u);
      let t = mix(theta[i], theta[i + 1], u - f32(i));
      let gas = pow(t, ask.index);
      sum += .125 * gas * vec2f(c.goes.w, ask.press[k] * t);
    }
  }
  return sum;
}
@compute @workgroup_size(4, 4, 4) fn begin(@builtin(global_invocation_id) id: vec3u) {
  let x = (vec3f(id) + .5) * ask.h - ask.half_;
  let one = cloud(0, x);
  let two = cloud(1, x);
  let rho = one.x + two.x;
  let i = (id.z * ask.n + id.y) * ask.n + id.x;
  let m = one.x * ask.clouds[0].goes.xyz + two.x * ask.clouds[1].goes.xyz;
  let it = held(vec4f(rho, m), vec2f((one.y + two.y) / (ask.gamma - 1.) + select(0., .5 * dot(m, m) / rho, rho > 0.), one.x));
  a[i] = it.a;
  b[i] = it.b;
}
@compute @workgroup_size(4, 4, 4) fn weigh(@builtin(global_invocation_id) id: vec3u) {
  let i = (id.z * ask.n + id.y) * ask.n + id.x;
  let u = a[i];
  let own = vec2f(b[i].y, u.x - b[i].y);
  let all = dot(own, now.by);
  let f = all / u.x;
  let moving = .5 * dot(u.yzw, u.yzw) / u.x;
  let it = held(vec4f(all, f * u.yzw), vec2f(f * moving + f * f * (b[i].x - moving), own.x * now.by.x));
  a[i] = it.a;
  b[i] = it.b;
  want[i] = ${float(4 * Math.PI)} * ask.h * ask.h * it.a.x;
}
`;
/** Poisson's equation by multigrid. All grids lie in the same two buffers, and what is wanted is multiplied by the square of a cell's width. */
const GRIDS = `
struct Level { n: u32, at: u32, below: u32, to: u32, edge: u32, turn: u32, far: f32, spare: f32 }
@group(0) @binding(0) var<storage, read_write> phi: array<f32>;
@group(0) @binding(1) var<storage, read_write> want: array<f32>;
@group(0) @binding(2) var<storage, read> rim: array<f32>;
@group(0) @binding(3) var<uniform> level: Level;
fn place(p: vec3u, n: u32) -> u32 { return (p.z * n + p.y) * n + p.x; }
/* the sum of the six neighbours, and by what its own value counts against it */
fn around(p: vec3u) -> vec2f {
  let n = level.n;
  let i = level.at + place(p, n);
  if (all(p > vec3u(0)) && all(p < vec3u(n - 1))) { return vec2f(phi[i - 1] + phi[i + 1] + phi[i - n] + phi[i + n] + phi[i - n * n] + phi[i + n * n], 6.); }
  let step = vec3u(1, n, n * n);
  var out = vec2f(0., 6.);
  for (var k = 0u; k < 3; k++) {
    for (var up = 0u; up < 2; up++) {
      if (p[k] == select(0, n - 1, up == 1)) {
        out.y += 1.;
        if (level.edge == 1) { out.x += 2. * rim[((2 * k + up) * n + p[(k + 2) % 3]) * n + p[(k + 1) % 3]]; }
      } else {
        out.x += phi[select(i - step[k], i + step[k], up == 1)];
      }
    }
  }
  return out;
}
@compute @workgroup_size(4, 4, 4) fn smooth_(@builtin(global_invocation_id) id: vec3u) {
  let p = vec3u(2 * id.x + (id.y + id.z + level.turn) % 2, id.yz);
  if (any(p >= vec3u(level.n))) { return; }
  let i = level.at + place(p, level.n);
  let it = around(p);
  phi[i] = (it.x - want[i]) / it.y;
}
@compute @workgroup_size(4, 4, 4) fn down(@builtin(global_invocation_id) id: vec3u) {
  let m = level.below;
  if (any(id >= vec3u(m))) { return; }
  var sum = 0.;
  for (var c = 0u; c < 8; c++) {
    let p = 2 * id + vec3u(c & 1, (c >> 1) & 1, c >> 2);
    let i = level.at + place(p, level.n);
    let it = around(p);
    sum += want[i] - (it.x - it.y * phi[i]);
  }
  let k = level.to + place(id, m);
  want[k] = .5 * sum; // an eighth, and four times for cells twice as wide
  phi[k] = 0.;
}
@compute @workgroup_size(4, 4, 4) fn up(@builtin(global_invocation_id) id: vec3u) {
  if (any(id >= vec3u(level.n))) { return; }
  let m = level.below;
  let near = id / 2;
  // evenly between the eight nearest middles. Beyond the edge it is the opposite, so that it is nothing at the edge
  let odd = id % 2;
  var other = near;
  var sign_ = vec3f(1.);
  for (var k = 0; k < 3; k++) {
    if (odd[k] == 0) {
      if (near[k] == 0) { sign_[k] = -1.; } else { other[k] = near[k] - 1; }
    } else if (near[k] + 1 == m) { sign_[k] = -1.; } else { other[k] = near[k] + 1; }
  }
  var add = 0.;
  for (var c = 0u; c < 8; c++) {
    let far = vec3<bool>((c & 1) == 1, ((c >> 1) & 1) == 1, c > 3);
    let by = select(vec3f(.75), .25 * sign_, far);
    add += by.x * by.y * by.z * phi[level.to + place(select(near, other, far), m)];
  }
  phi[level.at + place(id, level.n)] += add;
}
var<workgroup> few: array<f32, ${LAST[0] ** 3}>;
@compute @workgroup_size(64) fn last(@builtin(local_invocation_index) own: u32) { // the coarsest, by one workgroup in its own memory
  let n = level.n;
  let all_ = n * n * n;
  for (var i = own; i < all_; i += 64) { few[i] = 0.; }
  workgroupBarrier();
  for (var turn = 0u; turn < ${2 * LAST[1]}; turn++) {
    for (var i = own; i < all_; i += 64) {
      let p = vec3u(i % n, i / n % n, i / n / n);
      if ((p.x + p.y + p.z + turn) % 2 == 1) { continue; }
      var sum = 0.;
      var count = 6.;
      if (p.x > 0) { sum += few[i - 1]; } else { count += 1.; }
      if (p.x < n - 1) { sum += few[i + 1]; } else { count += 1.; }
      if (p.y > 0) { sum += few[i - n]; } else { count += 1.; }
      if (p.y < n - 1) { sum += few[i + n]; } else { count += 1.; }
      if (p.z > 0) { sum += few[i - n * n]; } else { count += 1.; }
      if (p.z < n - 1) { sum += few[i + n * n]; } else { count += 1.; }
      few[i] += level.far * ((sum - want[level.at + i]) / count - few[i]);
    }
    workgroupBarrier();
  }
  for (var i = own; i < all_; i += 64) { phi[level.at + i] = few[i]; }
}
`;
/** The gas as a texture, for rays to go through: density, how warm, and the first cloud's share, over what the densest and the warmest was at first. */
const FILM = `${ASK}
@group(0) @binding(0) var<storage, read> a: array<vec4f>;
@group(0) @binding(1) var<storage, read> b: array<vec2f>;
@group(0) @binding(2) var film: texture_storage_3d<rgba16float, write>;
@group(0) @binding(3) var<uniform> over: vec4f;
@group(0) @binding(8) var<uniform> ask: Ask;
${PRIM}
@compute @workgroup_size(4, 4, 4) fn shoot(@builtin(global_invocation_id) id: vec3u) {
  let i = (id.z * ask.n + id.y) * ask.n + id.x;
  let w = prim(a[i], b[i]);
  let gas = max(w.w.x - 2. * ask.least, 0.) * over.x;
  textureStore(film, id, vec4f(gas, w.q.x / w.w.x * over.y, w.q.y, 0.));
}
`;

const COUNTED = 4 * (8 + ROW * ALL); // bytes of what comes back
/** The gas of `gr.meeting(…)` on a graphics card. */
export class Clouds {
  static async make(device) {
    device.pushErrorScope("validation");
    const visibility = GPUShaderStage.COMPUTE;
    const entry = (binding, type) => ({ binding, visibility, buffer: { type } });
    const [R, W, U] = ["read-only-storage", "storage", "uniform"];
    const layouts = {
      steps: [R, R, W, W, R, R, W, R, U].map((t, k) => entry(k, t)),
      counts: [[0, R], [1, R], [4, R], [6, W], [8, U]].map((e) => entry(...e)),
      sums: [[5, R], [6, W], [8, U]].map((e) => entry(...e)),
      starts: [[2, W], [3, W], [4, R], [6, W], [7, R], [8, U]].map((e) => entry(...e)),
      grids: [entry(0, W), entry(1, W), entry(2, R), { binding: 3, visibility, buffer: { type: U, hasDynamicOffset: true } }],
      films: [entry(0, R), entry(1, R), { binding: 2, visibility, storageTexture: { access: "write-only", format: "rgba16float", viewDimension: "3d" } }, entry(3, U), entry(8, U)],
    };
    const its = Object.fromEntries(Object.entries(layouts).map(([name, entries]) => [name, device.createBindGroupLayout({ entries })]));
    const [stage, count, clock, rim, start, grids, film] = [STAGE, COUNT, CLOCK, RIM, START, GRIDS, FILM].map((code) => device.createShaderModule({ code }));
    const made = (module, entryPoint, layout, constants) => device.createComputePipelineAsync({ layout: device.createPipelineLayout({ bindGroupLayouts: [its[layout]] }), compute: { module, entryPoint, constants } });
    const list = {
      first: made(stage, "go", "steps", { keep: 0 }), second: made(stage, "go", "steps", { keep: 0.5 }), count: made(count, "count", "counts"), tick: made(clock, "tick", "sums"), gauge: made(clock, "gauge", "sums"),
      edge: made(rim, "edge", "sums"), begin: made(start, "begin", "starts"), weigh: made(start, "weigh", "starts"), smooth: made(grids, "smooth_", "grids"), down: made(grids, "down", "grids"), up: made(grids, "up", "grids"),
      last: made(grids, "last", "grids"), shoot: made(film, "shoot", "films"),
    };
    const programs = {};
    await Promise.all(Object.entries(list).map(async ([name, it]) => (programs[name] = await it)));
    const wrong = await device.popErrorScope();
    if (wrong) throw new Error(wrong.message);
    return Object.assign(new Clouds(), { device, layouts: its, programs });
  }
  #buffer(size, usage, data) {
    const it = this.device.createBuffer({ size, usage: usage | GPUBufferUsage.COPY_DST });
    if (data) this.device.queue.writeBuffer(it, 0, data);
    return it;
  }
  #group(layout, list) {
    return this.device.createBindGroup({ layout: this.layouts[layout], entries: Object.entries(list).map(([binding, it]) => ({ binding: Number(binding), resource: it instanceof GPUBuffer ? { buffer: it } : it })) });
  }
  /** Room for `n`³ cells. */
  #room(n) {
    if (this.n === n) return;
    this.clear();
    this.n = n;
    const { STORAGE, UNIFORM, COPY_SRC } = GPUBufferUsage;
    const levels = [];
    let [m, at] = [n, 0];
    for (;;) {
      levels.push({ n: m, at });
      at += m ** 3;
      if (m % 2 || m <= LAST[0]) break;
      m /= 2;
    }
    const own = STORAGE | COPY_SRC;
    const b = (this.buffers = {
      a: this.#buffer(16 * n ** 3, own), b: this.#buffer(8 * n ** 3, own), na: this.#buffer(16 * n ** 3, own), nb: this.#buffer(8 * n ** 3, own),
      phi: this.#buffer(4 * at, own), want: this.#buffer(4 * at, STORAGE), rim: this.#buffer(24 * n * n, STORAGE), now: this.#buffer(32, own), blocks: this.#buffer(4 * ROW * ALL, own),
      ask: this.#buffer(256, UNIFORM), levels: this.#buffer(512 * levels.length, UNIFORM), theta: this.#buffer(4 * gr.CLOUDS.rows, STORAGE), over: this.#buffer(16, UNIFORM),
    });
    const all = new ArrayBuffer(512 * levels.length);
    levels.forEach((it, k) => {
      const next = levels[k + 1] ?? { n: 0, at: 0 };
      for (const turn of [0, 1]) {
        new Uint32Array(all, 512 * k + 256 * turn, 6).set([it.n, it.at, next.n, next.at, Number(k === 0), turn]);
        new Float32Array(all, 512 * k + 256 * turn + 24, 1)[0] = 2 / (1 + Math.sin(Math.PI / it.n));
      }
    });
    this.device.queue.writeBuffer(b.levels, 0, all);
    this.levels = levels;
    const sums = { 5: b.blocks, 8: b.ask };
    const step = { 4: b.phi, 5: b.rim, 6: b.want, 7: b.now, 8: b.ask };
    this.groups = {
      steps: [this.#group("steps", { 0: b.a, 1: b.b, 2: b.na, 3: b.nb, ...step }), this.#group("steps", { 0: b.na, 1: b.nb, 2: b.a, 3: b.b, ...step })],
      count: this.#group("counts", { 0: b.a, 1: b.b, 4: b.phi, 6: b.blocks, 8: b.ask }),
      clock: this.#group("sums", { ...sums, 6: b.now }), rim: this.#group("sums", { ...sums, 6: b.rim }),
      start: this.#group("starts", { 2: b.a, 3: b.b, 4: b.theta, 6: b.want, 7: b.now, 8: b.ask }),
      grids: this.#group("grids", { 0: b.phi, 1: b.want, 2: b.rim, 3: { buffer: b.levels, size: 32 } }),
    };
    this.film = this.device.createTexture({ size: [n, n, n], dimension: "3d", format: "rgba16float", usage: GPUTextureUsage.STORAGE_BINDING | GPUTextureUsage.TEXTURE_BINDING });
    this.groups.film = this.#group("films", { 0: b.a, 1: b.b, 2: this.film.createView(), 3: b.over, 8: b.ask });
  }
  #ask({ goal = Infinity, by = [1, 1], aimed = false } = {}) {
    const { facts, n } = this;
    const all = new ArrayBuffer(128);
    const [whole, real] = [new Uint32Array(all), new Float32Array(all)];
    whole.set([n, Number(aimed)]);
    real.set([(2 * facts.half) / n, facts.half, facts.gamma, ...facts.least, Math.min(goal, 1e30), ...by, facts.index, gr.CLOUDS.rows - 1], 2);
    facts.clouds.forEach((c, k) => real.set([...c.at, c.r, ...c.goes, c.middle], 12 + 8 * k));
    real.set(facts.clouds.map((c) => c.press), 28);
    this.device.queue.writeBuffer(this.buffers.ask, 0, all);
  }
  /** Runs what `work` puts down: `(run) => …` with `run(program, group, x, y, z, offset)`. */
  #do(work) {
    const encoder = this.device.createCommandEncoder();
    const pass = encoder.beginComputePass();
    work((program, group, x, y = x, z = y, offset) => {
      pass.setPipeline(this.programs[program]);
      pass.setBindGroup(0, group, offset === undefined ? [] : [offset]);
      pass.dispatchWorkgroups(x, y, z);
    });
    pass.end();
    this.device.queue.submit([encoder.finish()]);
  }
  /** A round of multigrid. */
  #round(run) {
    const { levels, groups: { grids } } = this;
    const at = (k, turn = 0) => 512 * k + 256 * turn;
    const smooth = (k, rounds) => {
      const m = Math.ceil(levels[k].n / 4);
      for (let i = 0; i < rounds; i++) for (const turn of [0, 1]) run("smooth", grids, Math.ceil(levels[k].n / 8), m, m, at(k, turn));
    };
    const end = levels.length - 1;
    for (let k = 0; k < end; k++) {
      smooth(k, SMOOTH[0]);
      run("down", grids, Math.ceil(levels[k + 1].n / 4), undefined, undefined, at(k));
    }
    run("last", grids, 1, 1, 1, at(end));
    for (let k = end - 1; k >= 0; k--) {
      run("up", grids, Math.ceil(levels[k].n / 4), undefined, undefined, at(k));
      smooth(k, SMOOTH[1]);
    }
  }
  #solve(run, rounds = ROUNDS) {
    for (let k = 0; k < rounds; k++) this.#round(run);
  }
  #counts(run) {
    run("count", this.groups.count, BLOCKS);
  }
  #edge(run) {
    run("edge", this.groups.rim, Math.ceil(this.n / 8), Math.ceil(this.n / 8), 6);
  }
  /** Begins anew with `n` cells to a side and what gr.meeting() gave. */
  begin(n, facts) {
    this.#room(n);
    this.facts = facts;
    const { buffers: b, device: { queue } } = this;
    queue.writeBuffer(b.theta, 0, Float32Array.from(facts.theta));
    queue.writeBuffer(b.now, 0, new Float32Array(8));
    queue.writeBuffer(b.phi, 0, new Float32Array(n ** 3));
    this.#ask({ by: facts.clouds.map((c) => c.m), aimed: true });
    const m = n / 4;
    this.#do((run) => {
      run("begin", this.groups.start, m);
      this.#counts(run);
      run("gauge", this.groups.clock, 1);
    });
    this.#weighed(12);
  }
  /** Gives the gas its new weight, and its potential the time to follow. */
  #weighed(rounds) {
    this.#do((run) => {
      run("weigh", this.groups.start, this.n / 4);
      this.#counts(run);
      this.#edge(run);
      this.#solve(run, rounds);
      this.#counts(run);
    });
  }
  /** Changes how much there is of each cloud, by these factors, where it is now: Gas::weigh. */
  weigh(by) {
    this.#ask({ by });
    this.#do((run) => run("gauge", this.groups.clock, 1));
    this.#weighed(3);
  }
  /** So many steps, which stand still once the time `goal` has come. */
  go(steps, goal = Infinity) {
    this.#ask({ goal });
    const m = this.n / 4;
    const { steps: [one, two], clock } = this.groups;
    for (let left = steps; left > 0; left -= 4) { // a few at a time, so that the card can begin
      this.#do((run) => {
        for (let k = 0; k < Math.min(left, 4); k++) {
          run("tick", clock, 1);
          run("first", one, m);
          this.#solve(run);
          run("second", two, m);
          this.#counts(run);
          this.#edge(run);
          this.#solve(run);
        }
      });
    }
  }
  #copy(pairs) {
    const encoder = this.device.createCommandEncoder();
    for (const [from, at, to, there, size] of pairs) encoder.copyBufferToBuffer(from, at, to, there, size);
    this.device.queue.submit([encoder.finish()]);
  }
  /** What the gas, its potential and the clock are now, as a buffer to go back to. */
  keep() {
    const { a, b, phi, now } = this.buffers;
    const fine = 4 * this.n ** 3;
    const state = this.#buffer(7 * fine + 32 + 4 * ROW * ALL, GPUBufferUsage.COPY_SRC);
    this.#copy([[a, 0, state, 0, 4 * fine], [b, 0, state, 4 * fine, 2 * fine], [phi, 0, state, 6 * fine, fine], [now, 0, state, 7 * fine, 32], [this.buffers.blocks, 0, state, 7 * fine + 32, 4 * ROW * ALL]]);
    return state;
  }
  back(state) {
    const { a, b, phi, now } = this.buffers;
    const fine = 4 * this.n ** 3;
    this.#copy([[state, 0, a, 0, 4 * fine], [state, 4 * fine, b, 0, 2 * fine], [state, 6 * fine, phi, 0, fine], [state, 7 * fine, now, 0, 32], [state, 7 * fine + 32, this.buffers.blocks, 0, 4 * ROW * ALL]]);
    this.#do((run) => this.#edge(run)); // the potential at the edge follows from the blocks
  }
  /** Lays the gas down as a texture. `dense` and `warm` are what 1 stands for there. */
  shoot(dense, warm) {
    this.device.queue.writeBuffer(this.buffers.over, 0, new Float32Array([1 / dense, 1 / warm, 0, 0]));
    this.#do((run) => run("shoot", this.groups.film, this.n / 4));
  }
  /** What there is now: a promise of the time, of the longest step from here and of sums, which comes when the card has got there. */
  async counts() {
    const { device, buffers: b } = this;
    const back = (this.spare ??= []).pop() ?? this.#buffer(COUNTED, GPUBufferUsage.MAP_READ);
    const encoder = device.createCommandEncoder();
    encoder.copyBufferToBuffer(b.now, 0, back, 0, 32);
    encoder.copyBufferToBuffer(b.blocks, 0, back, 32, 4 * ROW * ALL);
    device.queue.submit([encoder.finish()]);
    await back.mapAsync(GPUMapMode.READ);
    const got = new Float32Array(back.getMappedRange().slice(0));
    back.unmap();
    this.spare.push(back);
    const [t, dt, , steps] = got;
    const it = { t, dt, steps, step: 0, mass: 0, first: 0, moving: 0, inner: 0, bound: 0, dense: 0, warm: 0 };
    for (let k = 8; k < got.length; k += ROW) {
      it.step = Math.max(it.step, got[k + 4]); // the fastest wave, for now
      it.mass += got[k + 3];
      it.first += got[k + 5];
      it.moving += got[k + 6];
      it.inner += got[k + 7];
      it.bound += got[k + 8];
      it.dense = Math.max(it.dense, got[k + 9]);
      it.warm = Math.max(it.warm, got[k + 10]);
    }
    it.step = (PACE * 2 * this.facts.half) / this.n / it.step;
    return it;
  }
  clear() {
    for (const it of [...Object.values(this.buffers ?? {}), this.film, ...(this.spare ?? [])]) it?.destroy();
    Object.assign(this, { buffers: null, film: null, spare: [], n: 0 });
  }
  destroy() {
    this.clear();
  }
}
