// Gas with pressure and viscosity, for a graphics card by WebGPU: the same cells, waves and steps as in crates/grkit-methods/src/fluid.rs, in single precision. The gas at the beginning, the edges
// of the cells and the holes' places come from GRKit. labs/tools/check_fluid_gpu.mjs holds both against each other.

import * as gr from "../kit/gr.js";
import { HOLES } from "./fall-gpu.js";

const SLOT = 256; // bytes of what one stage of a step is told
const float = (v) => (Number.isInteger(v) ? v.toFixed(1) : String(v));
const LEAST = float(gr.FLUID.least);
export const WGSL = `
${HOLES.struct}
struct Ask { holes: array<Hole, 2>, n: u32, keep: f32, dt: f32, thick2: f32, alpha: f32 }
@group(0) @binding(0) var<storage, read> cells: array<vec4f>;
@group(0) @binding(1) var<storage, read_write> next: array<vec4f>;
@group(0) @binding(2) var<storage, read> places: array<vec2f>; // where a cell ends below, and its middle, from two cells before the edge on
@group(0) @binding(3) var<uniform> ask: Ask;
fn hole(at: i32, j: i32) -> Hole { return ask.holes[j]; }
${HOLES.flow}
${HOLES.far}
fn face(i: i32) -> f32 { return places[i + 2].x; }
fn mid(i: i32) -> f32 { return places[i + 2].y; }
struct Place { lapse: f32, shift: vec2f, up: vec3f, c2: f32, nu: f32 }
fn place(x: vec2f) -> Place {
  var psi = 1.; var low = 1.; var slow = 1.;
  var shift = vec2f(0.);
  var up = vec3f(1., 0., 1.);
  var pot = 0.; var w2 = 0.;
  for (var j = 0; j < 2; j++) {
    let h = ask.holes[j];
    let e = x - h.at;
    let ve = dot(h.own, e);
    let over = inverseSqrt(dot(e, e) + h.gamma * ve * ve);
    let near = over / h.long;
    pot += h.m * near;
    w2 += h.m * near * near * near;
    psi += h.half_ * over;
    low -= h.lapse * over;
    let s = drag(.5 * h.m * near).x;
    let v2 = dot(h.own, h.own);
    let c = 4. * h.gamma * s / (1. + 4. * h.gamma * s * v2);
    slow -= c * v2 - s * h.turn * dot(h.at, e);
    shift -= c * h.shift;
    up -= c * vec3f(h.own.x * h.own.x, h.own.x * h.own.y, h.own.y * h.own.y);
  }
  let one = 1. / psi;
  let i4 = one * one * one * one;
  let c2 = ask.thick2 * pot;
  return Place(low * one * sqrt(slow), shift, i4 * up, c2, ask.alpha * c2 / sqrt(w2));
}
fn state(p: vec2i) -> vec3f { // how much, and the momentum of a unit of it
  let q = vec2u(clamp(p, vec2i(0), vec2i(i32(ask.n) - 1)));
  let u = cells[q.y * ask.n + q.x].xyz;
  return vec3f(select(${LEAST}, u.x, all(vec2i(q) == p)), u.yz / u.x); // beyond the edge there is none
}
fn limited(a: vec3f, b: vec3f) -> vec3f {
  let least = min(min(1.5 * abs(a), 1.5 * abs(b)), .5 * abs(a + b));
  return select(vec3f(0.), sign(a) * least, a * b > vec3f(0.));
}
fn speed(g: Place, p: vec2f) -> vec2f { // across the face: the gas's, and that of sound
  let u = vec2f(g.up.x * p.x + g.up.y * p.y, g.up.y * p.x + g.up.z * p.y);
  let by = g.lapse / sqrt(1. + dot(u, p));
  return vec2f(by * u.x - g.shift.x, sqrt(g.c2 * by * g.up.x));
}
fn through(a: vec3f, b: vec3f, c: vec3f, d: vec3f, g: Place, side: vec2f, dx: f32) -> vec3f {
  let l = b + .5 * limited(b - a, c - b);
  let r = c - .5 * limited(c - b, d - c);
  let vl = speed(g, l.yz);
  let vr = speed(g, r.yz);
  let sl = min(vl.x - vl.y, vr.x - vr.y);
  let sr = max(vl.x + vl.y, vr.x + vr.y);
  let fl = l.x * vec2f(vl.x, l.y * vl.x + g.c2);
  let fr = r.x * vec2f(vr.x, r.y * vr.x + g.c2);
  var f = (sr * fl - sl * fr + sl * sr * (r.x * vec2f(1., r.y) - l.x * vec2f(1., l.y))) / (sr - sl);
  f = select(select(f, fr, sr <= 0.), fl, sl >= 0.);
  let rub = g.nu * .5 * (b.x + c.x);
  return vec3f(f.x, f.y - rub * ((c.y - b.y) / dx - side.y), f.x * select(r.z, l.z, f.x > 0.) - rub * ((c.z - b.z) / dx + side.x));
}
fn across(g: Place) -> Place { return Place(g.lapse, g.shift.yx, g.up.zyx, g.c2, g.nu); }
@compute @workgroup_size(8, 8) fn go(@builtin(global_invocation_id) id: vec3u) {
  if (any(id.xy >= vec2u(ask.n))) { return; }
  let p = vec2i(id.xy);
  let k = id.y * ask.n + id.x;
  let x = vec2f(mid(p.x), mid(p.y));
  let wide = max(face(p.x + 1) - face(p.x), face(p.y + 1) - face(p.y)); // a hole takes up one cell at least
  let near = vec2f(far(0, 0, x), far(0, 1, x));
  if (!(min(near.x, near.y) > wide) || !(ask.holes[0].m / near.x + ask.holes[1].m / near.y < ${float(2 / gr.FALL.lost)})) {
    next[k] = vec4f(${LEAST}, 0., 0., 0.);
    return;
  }
  let ex = vec2i(1, 0);
  let ey = vec2i(0, 1);
  let o = state(p);
  let w = state(p - ex); let e = state(p + ex); let s = state(p - ey); let n = state(p + ey);
  let ww = state(p - 2 * ex); let ee = state(p + 2 * ex); let ss = state(p - 2 * ey); let nn = state(p + 2 * ey);
  let sw = state(p - ex - ey); let se = state(p + ex - ey); let nw = state(p - ex + ey); let ne = state(p + ex + ey);
  let up = .5 / (mid(p.y + 1) - mid(p.y - 1)); // how the momenta change along a face
  let on = .5 / (mid(p.x + 1) - mid(p.x - 1));
  let east = through(w, o, e, ee, place(vec2f(face(p.x + 1), x.y)), up * (n.yz + ne.yz - s.yz - se.yz), mid(p.x + 1) - x.x);
  let west = through(ww, w, o, e, place(vec2f(face(p.x), x.y)), up * (nw.yz + n.yz - sw.yz - s.yz), x.x - mid(p.x - 1));
  let north = through(s.xzy, o.xzy, n.xzy, nn.xzy, across(place(vec2f(x.x, face(p.y + 1)))), on * (e.zy + ne.zy - w.zy - nw.zy), mid(p.y + 1) - x.y).xzy;
  let south = through(ss.xzy, s.xzy, o.xzy, n.xzy, across(place(vec2f(x.x, face(p.y)))), on * (se.zy + e.zy - sw.zy - w.zy), x.y - mid(p.y - 1)).xzy;
  let pull = flow(0, vec4f(x, o.yz)).zw;
  let u = vec3f(o.x, o.x * o.yz);
  let change = (west - east) / (face(p.x + 1) - face(p.x)) + (south - north) / (face(p.y + 1) - face(p.y)) + vec3f(0., o.x * pull);
  // what has left over the edge here, in place of a fourth number
  let last = i32(ask.n) - 1;
  let gone = (select(0., east.x, p.x == last) - select(0., west.x, p.x == 0)) / (face(p.x + 1) - face(p.x)) + (select(0., north.x, p.y == last) - select(0., south.x, p.y == 0)) / (face(p.y + 1) - face(p.y));
  let left = mix(cells[k].w + ask.dt * gone, next[k].w, ask.keep);
  var out = mix(u + ask.dt * change, next[k].xyz, ask.keep);
  if (!(out.x >= ${LEAST})) { out = ${LEAST} * vec3f(1., o.yz); }
  next[k] = vec4f(out, left);
}
`;

/** What it shows, as crates/grkit-web/src/fluid.rs has it: how much gas is beside either hole and in each ring, counted in small portions, and a map. */
export const LOOK = `
${HOLES.struct}
struct Ask { holes: array<Hole, 2>, n: u32, portions: f32, size: vec2u, middle: vec2f, turned: vec2f, beside: vec2f, step_: f32 }
@group(0) @binding(0) var<storage, read> cells: array<vec4f>;
@group(0) @binding(1) var<storage, read_write> counts: array<atomic<u32>>;
@group(0) @binding(2) var<storage, read> places: array<vec2f>;
@group(0) @binding(3) var<uniform> ask: Ask;
@group(0) @binding(4) var<storage, read_write> map: array<u32>;
fn hole(at: i32, j: i32) -> Hole { return ask.holes[j]; }
${HOLES.far}
fn moved(x: vec2f) -> vec2f { // from a place to where it is drawn
  var out = vec2f(0.);
  for (var j = 0; j < 2; j++) {
    let h = ask.holes[j];
    let r = far(0, j, x);
    out += (h.m + .25 * h.m * h.m / max(r, .5 * h.m)) / max(r, .25 * h.m) * (x - h.at);
  }
  return out;
}
fn back(y: vec2f) -> vec2f {
  var x = y;
  for (var k = 0; k < ${gr.FLUID.undraw}; k++) { x = y - moved(x); }
  return x;
}
@compute @workgroup_size(8, 8) fn count(@builtin(global_invocation_id) id: vec3u) {
  if (any(id.xy >= vec2u(ask.n))) { return; }
  let low = vec2f(places[id.x + 2].x, places[id.y + 2].x);
  let x = vec2f(places[id.x + 2].y, places[id.y + 2].y);
  let wide = vec2f(places[id.x + 3].x, places[id.y + 3].x) - low;
  let p = x + moved(x);
  let gas = u32(cells[id.y * ask.n + id.x].x * wide.x * wide.y * ask.portions + .5);
  let one = distance(p, ask.holes[0].at + moved(ask.holes[0].at));
  let other = distance(p, ask.holes[1].at + moved(ask.holes[1].at));
  atomicAdd(&counts[select(select(2u, 1u, other < ask.beside.y), 0u, one < ask.beside.x)], gas);
  let ring = ${float(gr.FALL.rings / Math.log(gr.FALL.reach[1] / gr.FALL.reach[0]))} * log(length(p) / ${float(gr.FALL.reach[0])});
  if (ring >= 0. && ring < ${float(gr.FALL.rings)}) { atomicAdd(&counts[3 + u32(ring)], gas); }
  atomicAdd(&counts[${3 + gr.FALL.rings}], u32(cells[id.y * ask.n + id.x].w * wide.x * wide.y * ask.portions + .5));
}
fn cell(x: f32) -> vec2f { // the cell whose middle it has passed, and how far it is on to the next one
  var low = 0;
  var high = i32(ask.n) - 1;
  while (high - low > 1) {
    let m = (low + high) / 2;
    if (places[m + 2].y <= x) { low = m; } else { high = m; }
  }
  return vec2f(f32(low), clamp((x - places[low + 2].y) / (places[low + 3].y - places[low + 2].y), 0., 1.));
}
@compute @workgroup_size(8, 8) fn paint(@builtin(global_invocation_id) id: vec3u) {
  if (any(id.xy >= ask.size)) { return; }
  let u = ask.step_ * (f32(id.x) + .5 - .5 * f32(ask.size.x));
  let v = ask.step_ * (.5 * f32(ask.size.y) - .5 - f32(id.y));
  let y = ask.middle + vec2f(u * ask.turned.x - v * ask.turned.y, u * ask.turned.y + v * ask.turned.x);
  let x = back(y);
  let h = .05;
  let a = back(y + vec2f(h, 0.)) - x;
  let b = back(y + vec2f(0., h)) - x;
  let smaller = max(abs(a.x * b.y - a.y * b.x) / (h * h), 1e-3);
  var out = 0u;
  let edge = places[ask.n + 2].x;
  if (all(abs(x) < vec2f(edge))) {
    let i = cell(x.x);
    let j = cell(x.y);
    let k = u32(j.x) * ask.n + u32(i.x);
    let gas = mix(mix(cells[k].x, cells[k + 1].x, i.y), mix(cells[k + ask.n].x, cells[k + ask.n + 1].x, i.y), j.y) * smaller;
    out = u32(4095. * clamp(log(1. + gas * ${float(1 / gr.FALL.tone[0])}) * ${float(1 / Math.log(1 + gr.FALL.tone[1] / gr.FALL.tone[0]))}, 0., 1.) + .5) << 20;
  }
  map[id.y * ask.size.x + id.x] = out;
}
`;

const STAGES = 128; // that go to the card at once: two to a step
const COUNTS = 4 + gr.FALL.rings; // the last is what has left over the edge
/** The fluid that `gr.fluid(n, …)` gives for the run that gr.fall() was asked for last. */
export class Fluid {
  static async make(device) {
    device.pushErrorScope("validation");
    const [go, look] = [WGSL, LOOK].map((code) => device.createShaderModule({ code }));
    const visibility = GPUShaderStage.COMPUTE;
    const buffer = (binding, type, hasDynamicOffset = false) => ({ binding, visibility, buffer: { type, hasDynamicOffset } });
    const [read, write] = ["read-only-storage", "storage"];
    const steps = device.createBindGroupLayout({ entries: [buffer(0, read), buffer(1, write), buffer(2, read), buffer(3, "uniform", true)] });
    const looks = device.createBindGroupLayout({ entries: [buffer(0, read), buffer(1, write), buffer(2, read), buffer(3, "uniform"), buffer(4, write)] });
    const pipeline = (module, entryPoint, layout) => device.createComputePipelineAsync({ layout: device.createPipelineLayout({ bindGroupLayouts: [layout] }), compute: { module, entryPoint } });
    const programs = await Promise.all([pipeline(go, "go", steps), pipeline(look, "count", looks), pipeline(look, "paint", looks)]);
    const wrong = await device.popErrorScope();
    if (wrong) throw new Error(wrong.message);
    return Object.assign(new Fluid(), { device, steps, looks, go_: programs[0], count_: programs[1], paint_: programs[2] });
  }
  t = 0;
  done = 0; // steps
  size = [0, 0];
  kept = [];
  #buffer(size, usage, data) {
    const it = this.device.createBuffer({ size, usage: usage | GPUBufferUsage.COPY_DST });
    if (data) this.device.queue.writeBuffer(it, 0, data);
    return it;
  }
  #group(layout, buffers) {
    return this.device.createBindGroup({ layout, entries: buffers.map((b, binding) => ({ binding, resource: b.buffer ? b : { buffer: b } })) });
  }
  /** Begins anew with `n` cells to a side. */
  begin(n, thick, alpha) {
    this.mine?.(); // what a card is asked comes from GRKit's run, which has to be that of this gas
    this.clear();
    const { STORAGE, UNIFORM, COPY_SRC } = GPUBufferUsage;
    Object.assign(this, gr.fluid(n, thick, alpha), { thick, alpha, t: 0, done: 0 });
    this.dt = 0.4 * this.least;
    const from = gr.fluidCells();
    const cells = new Float32Array(4 * n * n);
    for (let k = 0; k < n * n; k++) cells.set([from[3 * k], from[3 * k + 1], from[3 * k + 2]], 4 * k);
    this.gas = [cells, null].map((data) => this.#buffer(cells.byteLength, STORAGE | COPY_SRC, data));
    this.grid = this.#buffer(4 * this.places.length, STORAGE, Float32Array.from(this.places));
    this.asks = this.#buffer(SLOT * STAGES, UNIFORM);
    this.see = this.#buffer(SLOT, UNIFORM);
    this.counts = this.#buffer(4 * COUNTS, STORAGE | COPY_SRC);
    const ask = { buffer: this.asks, size: 128 };
    this.groups = [[0, 1], [1, 0]].map(([a, b]) => this.#group(this.steps, [this.gas[a], this.gas[b], this.grid, ask]));
    this.size = [0, 0];
    this.#keep();
  }
  /** At most 64 steps towards the time `t`, and at most `most`. Gives how many are still to go. A time before the one it is at takes it back to a state that was kept. */
  go(t, most = STAGES / 2) {
    this.mine?.();
    const goal = Math.max(Math.round(t / this.dt), 0); // the step nearest to it
    if (goal < this.done) this.#back(goal);
    const left = goal - this.done;
    const some = Math.min(left, STAGES / 2, Math.max(Math.round(most), 1), this.every - (this.done % this.every));
    if (some) {
      const holes = gr.fluidHoles(this.t, this.dt, some + 1);
      const all = new ArrayBuffer(SLOT * 2 * some);
      for (let k = 0; k < 2 * some; k++) {
        const at = (k + 1) >> 1; // the second stage looks at the step's end
        const real = new Float32Array(all, SLOT * k, 32);
        real.set(holes.subarray ? holes.subarray(24 * at, 24 * at + 24) : holes.slice(24 * at, 24 * at + 24));
        real.set([k % 2 ? 0.5 : 0, this.dt, this.thick ** 2, this.alpha], 25);
        new Uint32Array(all, SLOT * k + 96, 1)[0] = this.n;
      }
      this.device.queue.writeBuffer(this.asks, 0, all);
      const encoder = this.device.createCommandEncoder();
      const pass = encoder.beginComputePass();
      pass.setPipeline(this.go_);
      const groups = Math.ceil(this.n / 8);
      for (let k = 0; k < 2 * some; k++) {
        pass.setBindGroup(0, this.groups[k % 2], [SLOT * k]);
        pass.dispatchWorkgroups(groups, groups);
      }
      pass.end();
      this.device.queue.submit([encoder.finish()]);
      this.done += some;
      this.t = this.done * this.dt;
      this.#keep();
    }
    return left - some;
  }
  /** Steps between the states that are kept to go back to: as many as 200 MB have room for, and 24 at most. */
  get every() {
    const most = Math.max(Math.min(24, Math.floor(2e8 / (16 * this.n ** 2))), 2);
    return Math.ceil(gr.fallFacts().long / this.dt / most);
  }
  #copy(from, to) {
    const encoder = this.device.createCommandEncoder();
    encoder.copyBufferToBuffer(from, 0, to, 0, from.size);
    this.device.queue.submit([encoder.finish()]);
  }
  #keep() {
    if (this.done % this.every || this.kept.some((k) => k.done === this.done)) return;
    const gas = this.#buffer(this.gas[0].size, GPUBufferUsage.COPY_SRC);
    this.#copy(this.gas[0], gas);
    this.kept.push({ done: this.done, gas });
  }
  #back(goal) {
    const it = this.kept.findLast((k) => k.done <= goal);
    this.#copy(it.gas, this.gas[0]);
    this.done = it.done;
    this.t = this.done * this.dt;
  }
  /** What there is at the time where it is. */
  async look(sight) {
    this.mine?.();
    const { device, n } = this;
    const [w, h] = sight.size;
    if (this.size[0] !== w || this.size[1] !== h) {
      this.map?.destroy();
      this.back?.destroy();
      this.size = [w, h];
      this.map = this.#buffer(4 * w * h, GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC);
      this.back = this.#buffer(4 * (COUNTS + w * h), GPUBufferUsage.MAP_READ);
      this.seen = this.#group(this.looks, [this.gas[0], this.counts, this.grid, this.see, this.map]);
    }
    const portions = 2 ** 31 / this.first; // the whole gas is half of what one number holds
    const { middle, turned } = gr.fallFrame(this.t, sight);
    const { apart } = gr.fallHoles(this.t);
    const all = new ArrayBuffer(SLOT);
    const [whole, real] = [new Uint32Array(all), new Float32Array(all)];
    real.set(gr.fluidHoles(this.t, 0, 1));
    whole[24] = n;
    real[25] = portions;
    whole.set([w, h], 26);
    real.set([...middle, ...turned, ...gr.fallFacts().beside.map((b) => b * apart), (2 * sight.half) / h], 28);
    device.queue.writeBuffer(this.see, 0, all);
    const encoder = device.createCommandEncoder();
    encoder.clearBuffer(this.counts);
    const pass = encoder.beginComputePass();
    pass.setBindGroup(0, this.seen);
    pass.setPipeline(this.count_);
    pass.dispatchWorkgroups(Math.ceil(n / 8), Math.ceil(n / 8));
    pass.setPipeline(this.paint_);
    pass.dispatchWorkgroups(Math.ceil(w / 8), Math.ceil(h / 8));
    pass.end();
    encoder.copyBufferToBuffer(this.counts, 0, this.back, 0, 4 * COUNTS);
    encoder.copyBufferToBuffer(this.map, 0, this.back, 4 * COUNTS, 4 * w * h);
    device.queue.submit([encoder.finish()]);
    const { back } = this;
    await back.mapAsync(GPUMapMode.READ);
    const got = back.getMappedRange();
    const gas = Array.from(new Uint32Array(got, 0, COUNTS), (v) => v / portions);
    const map = new Uint32Array(got.slice(4 * COUNTS));
    back.unmap();
    const { rings, reach: [low, high] } = gr.FALL;
    const wide = (high / low) ** (1 / rings);
    return { near: gas.slice(0, 3).map((v) => v / this.first), out: gas.at(-1) / this.first, rings: [gas.slice(3, -1).map((v, i) => v / (Math.PI * (low * wide ** i) ** 2 * (wide * wide - 1)))], map, w, h };
  }
  clear() {
    for (const b of [...(this.gas ?? []), this.grid, this.asks, this.see, this.counts, this.map, this.back, ...this.kept.map((k) => k.gas)]) b?.destroy();
    Object.assign(this, { gas: null, map: null, back: null, kept: [] });
  }
  destroy() {
    this.clear();
  }
}
