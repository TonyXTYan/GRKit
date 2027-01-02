// Gas that only falls, for a graphics card by WebGPU: every body steps through the space round both holes as GRKit's do (Nested::flow in crates/grkit-methods/src/nested.rs
// and Block::carry in falling.rs, which these are in single precision), and the card counts where on a map they are. The moments of both holes and the
// bodies at the beginning come from GRKit. labs/tools/check_fall_gpu.mjs holds both against each other.

import * as gr from "../kit/gr.js";

const CUTS = 2 ** gr.FALL.deepest; // shortest steps in a block
const MOMENT = 2 * 12 * 4; // bytes: two holes, twelve numbers each
const SLOT = Math.ceil(((2 * CUTS + 1) * MOMENT) / 256) * 256; // of the moments of one block
const SLOTS = 16; // blocks that go to the card at once
const GROUP = 64;
const UNIFORMS = 64; // bytes
const HEAD = 18 + 3 * gr.FALL.rings; // numbers before the map's points: what became of the bodies, and how many are in each ring
const PART = 256; // a body is shared out among four points of the map in so many parts

const float = (v) => (Number.isInteger(v) ? v.toFixed(1) : String(v));
/** The space round both holes, for any program that has `hole(at, j)`, hole `j` at the moment `at`: how a body moves in it, and how far it is from either. */
export const HOLES = {
  struct: `struct Hole { at: vec2f, own: vec2f, shift: vec2f, gamma: f32, half_: f32, lapse: f32, turn: f32, long: f32, m: f32 }`,
  flow: `/* s of a lonely hole at q = m/2r, and its derivative by ln r */
fn drag(q: f32) -> vec2f {
  let p = 1. / (1. + q);
  let u = 1. - q;
  let p2 = p * p;
  let p6 = p2 * p2 * p2;
  // 1 − u²p⁶, without the difference of two numbers close to 1 far from the hole: u² (1+q)⁻⁶ = 1 − q (8 + 14q + 20q² + 15q³ + 6q⁴ + q⁵) p⁶
  return vec2f(.25 * q * (8. + q * (14. + q * (20. + q * (15. + q * (6. + q))))) * p6, -.5 * q * u * p6 * (1. + 3. * u * p));
}
fn flow(at: i32, b: vec4f) -> vec4f {
  let p = b.zw;
  var psi = 1.; var low = 1.; var slow = 1.; var k = dot(p, p);
  var dpsi = vec2f(0.); var dlow = vec2f(0.); var dslow = vec2f(0.); var dk = vec2f(0.); var ds = vec2f(0.);
  var shift = vec2f(0.); var turn = vec2f(0.);
  for (var j = 0; j < 2; j++) {
    let h = hole(at, j);
    let e = b.xy - h.at;
    let g = h.gamma * dot(h.own, e);
    let over = inverseSqrt(dot(e, e) + g * dot(h.own, e));
    let n = (e + g * h.own) * (over * over);
    let u = h.half_ * over;
    let w = h.lapse * over;
    psi += u;
    low -= w;
    let s = drag(.5 * h.m / h.long * over);
    let v2 = dot(h.own, h.own);
    let q = 1. / (1. + 4. * h.gamma * s.x * v2);
    let c = 4. * h.gamma * s.x * q;
    let c_ = 4. * h.gamma * s.y * q * q;
    let vp = dot(h.own, p);
    let acc = h.turn * dot(h.at, e);
    slow -= c * v2 - s.x * acc;
    k -= c * vp * vp;
    dpsi -= u * n;
    dlow += w * n;
    dslow -= (c_ * v2 - s.y * acc) * n - s.x * h.turn * h.at;
    dk -= c_ * vp * vp * n;
    ds -= c_ * dot(h.shift, p) * n;
    shift -= c * h.shift;
    turn -= c * vp * h.own;
  }
  let one = 1. / psi;
  let i4 = one * one * one * one;
  let energy = sqrt(1. + i4 * k);
  let root = sqrt(slow);
  let lapse = low * one * root;
  let dl = one * root * (dlow - low * one * dpsi) + .5 * low * one * dslow / root;
  return vec4f(lapse * i4 / energy * (p + turn) - shift, -energy * dl - .5 * lapse / energy * i4 * (dk - 4. * k * one * dpsi) + ds);
}`,
  far: `/* how far it is from a hole in the coordinates in which that is at rest */
fn far(at: i32, j: i32, x: vec2f) -> f32 {
  let h = hole(at, j);
  let e = x - h.at;
  let ve = dot(h.own, e);
  return h.long * sqrt(dot(e, e) + h.gamma * ve * ve);
}`,
};
export const WGSL = `
${HOLES.struct}
struct Ask { first: u32, count: u32, long: f32, step_: f32, middle: vec2f, turned: vec2f, size: vec2u, beside: vec2f, away: f32 }
@group(0) @binding(0) var<storage, read_write> bodies: array<vec4f>;
@group(0) @binding(1) var<storage, read_write> rests: array<vec4f>; // what rounding has left out of them
@group(0) @binding(2) var<storage, read_write> fates: array<u32>;
@group(0) @binding(3) var<storage, read> moments: array<Hole, ${2 * (2 * CUTS + 1)}>;
@group(0) @binding(4) var<uniform> ask: Ask;
@group(0) @binding(5) var<storage, read_write> map: array<atomic<u32>>;

fn hole(at: i32, j: i32) -> Hole { return moments[2 * at + j]; }
${HOLES.flow}
${HOLES.far}
struct Gone { body: vec4f, rest: vec4f, fate: u32 }
fn carry(body: vec4f, rest: vec4f) -> Gone {
  var b = body;
  var left = rest;
  let least = ask.long / ${float(CUTS)};
  var i = 0;
  while (i < ${CUTS}) {
    let r0 = far(2 * i, 0, b.xy);
    let r1 = far(2 * i, 1, b.xy);
    let m0 = moments[4 * i].m;
    let m1 = moments[4 * i + 1].m;
    if (!(r0 > ${float(0.5 * gr.FALL.lost)} * m0)) { return Gone(b, left, 1); }
    if (!(r1 > ${float(0.5 * gr.FALL.lost)} * m1)) { return Gone(b, left, 2); }
    let longest = ${float(gr.FALL.turn)} * sqrt(min(r0 * r0 * r0 / m0, r1 * r1 * r1 / m1));
    var n = ${CUTS};
    while (n > 1 && (i % n != 0 || f32(n) * least > longest)) { n /= 2; }
    let h = f32(n) * least;
    let k1 = flow(2 * i, b);
    let k2 = flow(2 * i + n, b + .5 * h * k1);
    let k3 = flow(2 * i + n, b + .5 * h * k2);
    let k4 = flow(2 * (i + n), b + h * k3);
    let by = h / 6. * (k1 + 2. * (k2 + k3) + k4) + left;
    let to = b + by;
    left = by - (to - b);
    b = to;
    i += n;
  }
  if (!(far(${2 * CUTS}, 0, b.xy) > ${float(0.5 * gr.FALL.lost)} * moments[${4 * CUTS}].m)) { return Gone(b, left, 1); }
  if (!(far(${2 * CUTS}, 1, b.xy) > ${float(0.5 * gr.FALL.lost)} * moments[${4 * CUTS + 1}].m)) { return Gone(b, left, 2); }
  return Gone(b, left, select(3u, 0u, dot(b.xy, b.xy) < ask.away * ask.away));
}
@compute @workgroup_size(${GROUP}) fn go(@builtin(global_invocation_id) id: vec3u) {
  let i = id.x;
  if (i >= ask.count || fates[i] != 0) { return; }
  let it = carry(bodies[i], rests[i]);
  bodies[i] = it.body;
  rests[i] = it.rest;
  fates[i] = it.fate;
}
fn drawn(x: vec2f) -> vec2f {
  var out = x;
  for (var j = 0; j < 2; j++) {
    let h = moments[${4 * CUTS} + j];
    let r = far(${2 * CUTS}, j, x);
    out += (h.m + .25 * h.m * h.m / max(r, .5 * h.m)) / max(r, .25 * h.m) * (x - h.at);
  }
  return out;
}
/* the map has first 18 numbers of what became of the bodies and how many are in each ring, and then the points of one gas after the other */
@compute @workgroup_size(${GROUP}) fn look(@builtin(global_invocation_id) id: vec3u) {
  let i = id.x;
  if (i >= ask.count || fates[i] == 4) { return; }
  let which = min((ask.first + i) % 4, 2u);
  var it = Gone(bodies[i], rests[i], fates[i]);
  if (it.fate == 0 && ask.long > 0.) { it = carry(it.body, it.rest); }
  if (it.fate > 0) { atomicAdd(&map[6 * which + 2 + it.fate], 1); return; }
  let p = drawn(it.body.xy);
  let one = distance(p, drawn(moments[${4 * CUTS}].at));
  let other = distance(p, drawn(moments[${4 * CUTS + 1}].at));
  atomicAdd(&map[6 * which + select(select(2u, 1u, other < ask.beside.y), 0u, one < ask.beside.x)], 1);
  let ring = ${float(gr.FALL.rings / Math.log(gr.FALL.reach[1] / gr.FALL.reach[0]))} * log(length(p) / ${float(gr.FALL.reach[0])});
  if (ring >= 0. && ring < ${float(gr.FALL.rings)}) { atomicAdd(&map[18 + which * ${gr.FALL.rings} + u32(ring)], 1); }
  let d = p - ask.middle;
  let x = vec2f(dot(d, ask.turned), d.y * ask.turned.x - d.x * ask.turned.y) / ask.step_;
  let at = vec2f(x.x + .5 * f32(ask.size.x) - .5, .5 * f32(ask.size.y) - .5 - x.y);
  let low = floor(at);
  if (any(low < vec2f(0.)) || any(low >= vec2f(ask.size) - 1.)) { return; }
  let part = at - low;
  let k = ${HEAD} + which * ask.size.x * ask.size.y + u32(low.y) * ask.size.x + u32(low.x);
  let all = vec4u(vec4f((1. - part.x) * (1. - part.y), part.x * (1. - part.y), (1. - part.x) * part.y, part.x * part.y) * ${float(PART)} + .5);
  atomicAdd(&map[k], all.x);
  atomicAdd(&map[k + 1], all.y);
  atomicAdd(&map[k + ask.size.x], all.z);
  atomicAdd(&map[k + ask.size.x + 1], all.w);
}
`;
const WIDEST = 96; // points to each side that a body is spread over at most
/** And then the counts are made into how much gas there is, each body spread as GRKit does it (`finish` there), first along the rows and then across them, and packed like its maps. */
export const PAINT = `
struct Spread { size: vec2u, pad: vec2u, by: vec4f, wide: vec4f }
@group(0) @binding(0) var<storage, read> counts: array<u32>;
@group(0) @binding(1) var<storage, read_write> between: array<vec4f>;
@group(0) @binding(2) var<storage, read_write> packed: array<u32>;
@group(0) @binding(3) var<uniform> ask: Spread;
fn count(x: i32, y: i32, which: u32) -> f32 {
  return f32(counts[${HEAD}u + which * ask.size.x * ask.size.y + u32(y) * ask.size.x + u32(x)]);
}
fn bell(d: i32, wide: f32) -> f32 {
  let u = f32(d) / max(wide, .01);
  return exp(-.5 * u * u);
}
fn reach(wide: f32) -> i32 { return select(min(i32(3. * wide) + 1, ${WIDEST}), 0, wide < .35); }
@compute @workgroup_size(8, 8) fn along(@builtin(global_invocation_id) id: vec3u) {
  if (any(id.xy >= ask.size)) { return; }
  let at = vec2i(id.xy);
  var it = vec4f(0.);
  for (var k = 0u; k < 3u; k++) {
    let n = reach(ask.wide[k]);
    var sum = 0.;
    var all = 0.;
    for (var d = -n; d <= n; d++) {
      let b = bell(d, ask.wide[k]);
      all += b;
      if (at.x + d >= 0 && at.x + d < i32(ask.size.x)) { sum += b * count(at.x + d, at.y, k); }
    }
    it[k] = sum / all * ask.by[k];
  }
  between[id.y * ask.size.x + id.x] = it;
}
@compute @workgroup_size(8, 8) fn across(@builtin(global_invocation_id) id: vec3u) {
  if (any(id.xy >= ask.size)) { return; }
  let y = i32(id.y);
  var it = vec3f(0.);
  for (var k = 0u; k < 3u; k++) {
    let n = reach(ask.wide[k]);
    var sum = 0.;
    var all = 0.;
    for (var d = -n; d <= n; d++) {
      let b = bell(d, ask.wide[k]);
      all += b;
      if (y + d >= 0 && y + d < i32(ask.size.y)) { sum += b * between[u32(y + d) * ask.size.x + id.x][k]; }
    }
    it[k] = sum / all;
  }
  let all = it.x + it.y + it.z;
  var out = 0u;
  if (all > 1e-6) {
    let bright = min(log(1. + all * ${float(1 / gr.FALL.tone[0])}) * ${float(1 / Math.log(1 + gr.FALL.tone[1] / gr.FALL.tone[0]))}, 1.);
    out = (u32(bright * 4095. + .5) << 20) | (u32(it.x / all * 1023. + .5) << 10) | u32(it.y / all * 1023. + .5);
  }
  packed[id.y * ask.size.x + id.x] = out;
}
`;

const BYTES = 36; // that a body takes up
const KEPT = { states: 12, room: 96 }; // of a batch, to go back to: at most so many, and so many megabytes of them

/** The bodies of the run that gr.fall() was asked for last, on a card. `add` more at any time, take them to a time with `go`, and `look`. */
export class Falling {
  static async make(device) {
    device.pushErrorScope("validation");
    const [module, paint] = [WGSL, PAINT].map((code) => device.createShaderModule({ code }));
    const visibility = GPUShaderStage.COMPUTE;
    const storage = (binding, type = "storage", hasDynamicOffset = false) => ({ binding, visibility, buffer: { type, hasDynamicOffset } });
    const layout = device.createBindGroupLayout({ entries: [storage(0), storage(1), storage(2), storage(3, "read-only-storage", true), storage(4, "uniform", true), storage(5)] });
    const spread = device.createBindGroupLayout({ entries: [storage(0, "read-only-storage"), storage(1), storage(2), storage(3, "uniform")] });
    const pipeline = (entryPoint, its = layout, from = module) =>
      device.createComputePipelineAsync({ layout: device.createPipelineLayout({ bindGroupLayouts: [its] }), compute: { module: from, entryPoint } });
    const [go, look, along, across] = await Promise.all([pipeline("go"), pipeline("look"), pipeline("along", spread, paint), pipeline("across", spread, paint)]);
    const wrong = await device.popErrorScope();
    if (wrong) throw new Error(wrong.message);
    return new Falling(device, { layout, spread }, { go, look, along, across });
  }
  batches = [];
  constructor(device, layouts, programs) {
    Object.assign(this, { device, ...layouts, programs });
    const { STORAGE, UNIFORM, COPY_DST } = GPUBufferUsage;
    this.moments = device.createBuffer({ size: SLOT * SLOTS, usage: STORAGE | COPY_DST });
    this.asks = device.createBuffer({ size: 256 * SLOTS, usage: UNIFORM | COPY_DST });
    this.wide = device.createBuffer({ size: 48, usage: UNIFORM | COPY_DST });
    this.size = [0, 0];
  }
  get count() {
    return this.batches.reduce((n, b) => n + b.n, 0);
  }
  #buffer(size, usage) {
    return this.device.createBuffer({ size, usage });
  }
  /** `n` more bodies at the beginning, n a multiple of 64. */
  add(n) {
    const first = this.count;
    const list = new Float32Array(4 * n);
    const fate = new Uint32Array(n);
    const rest = new Float32Array(4 * n);
    for (let i = 0; i < n; i += 16384) {
      const some = gr.fallBodies(first + i, Math.min(16384, n - i));
      list.set(some, 4 * i);
      for (let k = 0; k < some.length; k++) rest[4 * i + k] = some[k] - list[4 * i + k]; // what single precision leaves out from the beginning
      for (let k = 0; k < some.length / 4; k++) if (Number.isNaN(some[4 * k])) fate[i + k] = 4;
    }
    const { STORAGE, COPY_DST, COPY_SRC } = GPUBufferUsage;
    const make = (data) => {
      const it = this.#buffer(data.byteLength, STORAGE | COPY_DST | COPY_SRC);
      this.device.queue.writeBuffer(it, 0, data);
      return it;
    };
    const batch = { first, n, parts: [make(list), make(rest), make(fate)], block: 0, kept: [] };
    this.batches.push(batch);
    this.#keep(batch);
    return batch;
  }
  /** How many blocks there are between states to go back to, of which there are as many as there is room for. */
  #every({ n }) {
    const most = Math.max(Math.min(KEPT.states, Math.floor((KEPT.room * 2 ** 20) / (BYTES * n))), 2);
    return Math.ceil(gr.fallFacts().long / gr.FALL.block / most);
  }
  #keep(batch) {
    const every = this.#every(batch);
    if (batch.block % every || batch.kept.some((k) => k.block === batch.block)) return;
    const encoder = this.device.createCommandEncoder();
    const parts = batch.parts.map((from) => {
      const to = this.#buffer(from.size, GPUBufferUsage.COPY_DST | GPUBufferUsage.COPY_SRC);
      encoder.copyBufferToBuffer(from, 0, to, 0, from.size);
      return to;
    });
    this.device.queue.submit([encoder.finish()]);
    batch.kept.push({ block: batch.block, parts });
  }
  #group(batch) {
    if (batch.group && batch.map === this.map) return batch.group;
    batch.map = this.map;
    const buffers = [...batch.parts, { buffer: this.moments, size: SLOT }, { buffer: this.asks, size: UNIFORMS }, this.map];
    return (batch.group = this.device.createBindGroup({ layout: this.layout, entries: buffers.map((b, binding) => ({ binding, resource: b.buffer ? b : { buffer: b } })) }));
  }
  /** Room for a map of `w` by `h` points. */
  #room(w, h) {
    if (this.size[0] === w && this.size[1] === h) return;
    this.size = [w, h];
    for (const b of [this.map, this.back, this.between, this.packed]) b?.destroy();
    const { STORAGE, COPY_SRC, COPY_DST, MAP_READ } = GPUBufferUsage;
    this.map = this.#buffer(4 * (HEAD + 3 * w * h), STORAGE | COPY_SRC | COPY_DST);
    this.between = this.#buffer(16 * w * h, STORAGE);
    this.packed = this.#buffer(4 * w * h, STORAGE | COPY_SRC);
    this.back = this.#buffer(4 * (HEAD + w * h), COPY_DST | MAP_READ);
    const buffers = [this.map, this.between, this.packed, this.wide];
    this.paints = this.device.createBindGroup({ layout: this.spread, entries: buffers.map((buffer, binding) => ({ binding, resource: { buffer } })) });
  }
  #ask(slot, t, long, { first = 0, n = 0 }, sight = null) {
    const { queue } = this.device;
    queue.writeBuffer(this.moments, slot * SLOT, Float32Array.from(gr.fallMoments(t, long)));
    const data = new ArrayBuffer(UNIFORMS);
    const [whole, real] = [new Uint32Array(data), new Float32Array(data)];
    whole.set([first, n]);
    real[2] = long;
    if (sight) {
      const { middle, turned } = gr.fallFrame(t + long, sight);
      real.set([(2 * sight.half) / sight.size[1], ...middle, ...turned], 3);
      whole.set(sight.size, 8);
      const { apart } = gr.fallHoles(t + long);
      real.set(gr.fallFacts().beside.map((by) => by * apart), 10);
    }
    real[12] = gr.FALL.away;
    queue.writeBuffer(this.asks, 256 * slot, data);
  }
  /** Takes a batch towards the time `t` by no more than `most` blocks, at most SLOTS. Gives how many are still to go. */
  go(batch, t, most = SLOTS) {
    const goal = Math.floor(t / gr.FALL.block);
    if (!this.map) this.#room(16, 16);
    if (batch.block > goal) {
      const from = batch.kept.filter((k) => k.block <= goal).at(-1);
      const encoder = this.device.createCommandEncoder();
      from.parts.forEach((it, k) => encoder.copyBufferToBuffer(it, 0, batch.parts[k], 0, it.size));
      this.device.queue.submit([encoder.finish()]);
      batch.block = from.block;
    }
    const every = this.#every(batch);
    const n = Math.min(most, SLOTS, goal - batch.block, every - (batch.block % every)); // to stop where a state is kept
    if (n > 0) {
      const encoder = this.device.createCommandEncoder();
      const pass = encoder.beginComputePass();
      pass.setPipeline(this.programs.go);
      for (let i = 0; i < n; i++) {
        this.#ask(i, (batch.block + i) * gr.FALL.block, gr.FALL.block, batch);
        pass.setBindGroup(0, this.#group(batch), [i * SLOT, i * 256]);
        pass.dispatchWorkgroups(Math.ceil(batch.n / GROUP));
      }
      pass.end();
      this.device.queue.submit([encoder.finish()]);
      batch.block += n;
      this.#keep(batch);
    }
    return goal - batch.block;
  }
  /** A promise of what the first `many` batches show at the time `t`, to which they have gone: as gr.fallLook gives it. */
  async look(many, t, sight) {
    const [w, h] = sight.size;
    this.#room(w, h);
    const encoder = this.device.createCommandEncoder();
    encoder.clearBuffer(this.map);
    const pass = encoder.beginComputePass();
    pass.setPipeline(this.programs.look);
    this.batches.slice(0, Math.min(many, SLOTS)).forEach((batch, i) => {
      const at = batch.block * gr.FALL.block;
      this.#ask(i, at, Math.max(t - at, 0), batch, sight);
      pass.setBindGroup(0, this.#group(batch), [i * SLOT, i * 256]);
      pass.dispatchWorkgroups(Math.ceil(batch.n / GROUP));
    });
    const n = this.batches.slice(0, many).reduce((sum, batch) => sum + batch.n, 0);
    const step = (2 * sight.half) / h;
    const rooms = gr.fallFacts().area.map((area, k) => area / (n / (k < 2 ? 4 : 2)));
    const data = new ArrayBuffer(48);
    new Uint32Array(data).set([w, h]);
    new Float32Array(data).set([...rooms.map((room) => room / (step * step * PART)), 0, ...rooms.map((room) => (gr.FALL.spread * Math.sqrt(room)) / step)], 4);
    this.device.queue.writeBuffer(this.wide, 0, data);
    pass.setBindGroup(0, this.paints);
    for (const program of ["along", "across"]) {
      pass.setPipeline(this.programs[program]);
      pass.dispatchWorkgroups(Math.ceil(w / 8), Math.ceil(h / 8));
    }
    pass.end();
    encoder.copyBufferToBuffer(this.map, 0, this.back, 0, 4 * HEAD);
    encoder.copyBufferToBuffer(this.packed, 0, this.back, 4 * HEAD, 4 * w * h);
    this.device.queue.submit([encoder.finish()]);
    const { back } = this;
    await back.mapAsync(GPUMapMode.READ);
    this.mine?.(); // another view may have begun a run of its own meanwhile
    const all = back.getMappedRange();
    const it = { ...gr.fallFinish([...new Uint32Array(all, 0, HEAD)]), map: new Uint32Array(all.slice(4 * HEAD)), w, h };
    back.unmap();
    return it;
  }
  destroy() {
    for (const { parts, kept } of this.batches) for (const b of [...parts, ...kept.flatMap((k) => k.parts)]) b.destroy();
    for (const b of [this.moments, this.asks, this.wide, this.map, this.back, this.between, this.packed]) b?.destroy();
    this.batches = [];
  }
}
