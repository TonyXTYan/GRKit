// What an eye sees of the gas of clouds-gpu.js, by WebGPU: rays that go straight through it. Each bit of it gives out light by how warm it is, and holds some back of what comes from behind. `see` in
// crates/grkit-web/src/clouds.rs gathers the same in double precision, and `shade` here makes colours of that as the program does: labs/tools/check_clouds_gpu.mjs holds them together.

import * as gr from "../kit/gr.js";
import { HEAT, black, heat, screen } from "./light.js";

const float = (v) => (Number.isInteger(v) ? v.toFixed(1) : String(v));
const { stride: STRIDE, opaque: OPAQUE } = gr.CLOUDS;
/** The two clouds' colours, as a screen has them. */
export const PAIR = ["#69a4ff", "#ff9440"];
/** And as light. */
const linear = (hex) => [1, 3, 5].map((k) => (parseInt(hex.slice(k, k + 2), 16) / 255) ** 2.2);
const TWO = PAIR.map(linear);
/** How many factors of ten of the density a cut through the middle shows. */
export const TENS = 4;
const vec = (v) => `vec3f(${v.map(float).join(", ")})`;

const RAYS = `
struct Ask { back: vec4f, right: vec4f, up: vec4f, size: vec2u, first: u32, cut: u32, wide: f32, half_: f32, cell: f32, deep: f32, power: f32, bright: f32, hot: f32, whose: f32, middle: vec4f }
@group(0) @binding(0) var film: texture_3d<f32>;
@group(0) @binding(1) var even: sampler;
@group(0) @binding(2) var<uniform> ask: Ask;
@group(0) @binding(3) var<storage, read> heat: array<vec4f>;
@group(0) @binding(4) var<storage, read_write> out: array<u32>;
fn black(t: f32) -> vec3f {
  let u = clamp(log(max(t, 1.) / ${float(HEAT.from)}) / ${float(Math.log(HEAT.to / HEAT.from))}, 0., 1.) * ${float(HEAT.n - 1)};
  let i = min(u32(u), ${HEAT.n - 2}u);
  return mix(heat[i].rgb, heat[i + 1].rgb, u - f32(i));
}
fn tone(c: vec3f) -> vec3f {
  let y = max(dot(c, vec3f(.2126, .7152, .0722)), 1e-9);
  let light = log(1. + 6. * y) / log(61.);
  var q = max(c / y * light, vec3f(0.));
  let top = max(q.r, max(q.g, q.b));
  let full = min(light, 1.);
  if (top > 1.) { q = clamp(full + (q - full) * clamp((full - 1.) / (full - top - 1e-6), 0., 1.), vec3f(0.), vec3f(1.)); }
  return select(12.92 * q, 1.055 * pow(max(q, vec3f(1e-9)), vec3f(1. / 2.4)) - .055, q > vec3f(.0031308));
}
fn hue(warm: f32, share: f32) -> vec3f { return select(black(ask.hot * warm), mix(${vec(TWO[1])}, ${vec(TWO[0])}, share), ask.whose > .5); }
@compute @workgroup_size(8, 8) fn see(@builtin(global_invocation_id) id: vec3u) {
  let at = vec2u(id.x, id.y + ask.first);
  if (any(at >= ask.size)) { return; }
  let a = ask.wide * (f32(at.x) + .5 - .5 * f32(ask.size.x));
  let b = ask.wide * (.5 * f32(ask.size.y) - .5 - f32(at.y));
  var c = vec3f(0.);
  if (ask.cut > 0) {
    let x = ask.middle.xyz + vec3f(a, b, 0.);
    if (max(abs(x.x), abs(x.y)) < ask.half_) {
      let it = textureSampleLevel(film, even, .5 + .5 * x / ask.half_, 0.);
      c = clamp(1. + log(max(it.x, 1e-9)) / ${float(Math.LN10 * TENS)}, 0., 1.) * hue(it.y, it.z);
      c = select(c, c * .6, ask.whose < .5);
    }
  } else {
    let d = normalize(a * ask.right.xyz + b * ask.up.xyz - ask.back.xyz);
    let from_ = ask.back.w * ask.back.xyz;
    let one = (-ask.half_ - from_) / d;
    let other = (ask.half_ - from_) / d;
    let low = min(one, other);
    let high = max(one, other);
    let first = max(max(low.x, low.y), max(low.z, 0.));
    let end = min(high.x, min(high.y, high.z));
    let step = ${float(STRIDE)} * ask.cell;
    var sum = vec4f(0., 0., 0., 1.);
    for (var s = first + .5 * step; s < end && sum.w > ${float(OPAQUE)}; s += step) {
      let it = textureSampleLevel(film, even, .5 + .5 * (from_ + s * d) / ask.half_, 0.);
      if (!(it.x > 0.)) { continue; }
      let through = exp(-ask.deep * it.x * step);
      let given = sum.w * (1. - through) * pow(it.y, ask.power);
      sum = vec4f(sum.xyz + given * vec3f(1., it.y, it.z), sum.w * through);
    }
    if (sum.x > 0.) { c = ask.bright * sum.x * hue(sum.y / sum.x, sum.z / sum.x); }
  }
  let q = vec3u(255. * tone(c) + .5);
  out[id.y * ask.size.x + id.x] = q.r | (q.g << 8) | (q.b << 16) | 0xff000000u;
}
`;
const mix = (a, b, s) => a.map((v, k) => v + s * (b[k] - v));
const hue = (warm, share, { hot, whose }) => (whose ? mix(TWO[1], TWO[0], share) : black(Math.max(hot * warm, 1)).slice(0, 3));
/** `tone` of the program. */
function tone(c) {
  const y = Math.max(0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2], 1e-9);
  const light = Math.log(1 + 6 * y) / Math.log(61);
  let q = c.map((v) => Math.max((v / y) * light, 0));
  const top = Math.max(...q);
  const full = Math.min(light, 1);
  if (top > 1) q = q.map((v) => Math.min(Math.max(full + (v - full) * Math.min(Math.max((full - 1) / (full - top - 1e-6), 0), 1), 0), 1));
  return q.map(screen);
}
/** Pixels from what GRKit itself has gathered, four numbers each, or three for a cut: how much gas, how warm and whose. */
export function shade(all, look, cut = false) {
  const n = cut ? 3 : 4;
  const pixels = new Uint8ClampedArray((4 * all.length) / n);
  for (let k = 0, j = 0; k < all.length; k += n, j += 4) {
    let c = [0, 0, 0];
    if (cut) {
      const v = Math.min(Math.max(1 + Math.log10(Math.max(all[k], 1e-9)) / TENS, 0), 1) * (look.whose ? 1 : 0.6);
      c = hue(all[k + 1], all[k + 2], look).map((h) => v * h);
    } else if (all[k] > 0) c = hue(all[k + 1] / all[k], all[k + 2] / all[k], look).map((h) => look.bright * all[k] * h);
    const q = tone(c);
    for (let i = 0; i < 3; i++) pixels[j + i] = 255 * q[i];
    pixels[j + 3] = 255;
  }
  return pixels;
}
/** Where an eye has its axes: from the middle to the eye, to the right and up. */
function axes({ tilt, turn }) {
  const [st, ct, sp, cp] = [Math.sin(tilt), Math.cos(tilt), Math.sin(turn), Math.cos(turn)];
  return { back: [st * cp, st * sp, ct], right: [-sp, cp, 0], up: [-ct * cp, -ct * sp, st] };
}

export class View {
  static async make(device) {
    device.pushErrorScope("validation");
    const module = device.createShaderModule({ code: RAYS });
    const visibility = GPUShaderStage.COMPUTE;
    const layout = device.createBindGroupLayout({ entries: [
      { binding: 0, visibility, texture: { viewDimension: "3d" } }, { binding: 1, visibility, sampler: {} }, { binding: 2, visibility, buffer: { type: "uniform" } },
      { binding: 3, visibility, buffer: { type: "read-only-storage" } }, { binding: 4, visibility, buffer: { type: "storage" } },
    ] });
    const see = await device.createComputePipelineAsync({ layout: device.createPipelineLayout({ bindGroupLayouts: [layout] }), compute: { module, entryPoint: "see" } });
    const wrong = await device.popErrorScope();
    if (wrong) throw new Error(wrong.message);
    const { UNIFORM, STORAGE, COPY_DST } = GPUBufferUsage;
    const ask = device.createBuffer({ size: 128, usage: UNIFORM | COPY_DST });
    const warm = device.createBuffer({ size: heat().byteLength, usage: STORAGE | COPY_DST });
    device.queue.writeBuffer(warm, 0, heat());
    return Object.assign(new View(), { device, layout, see, ask, warm, even: device.createSampler({ magFilter: "linear", minFilter: "linear" }) });
  }
  /** Rows `from` to `from + rows` of a picture of `w` by `h` of the film that `gas` has shot, as pixels. `eye` has `{ tilt, turn, far, half }` and `look` `{ deep, power, bright, hot, whose }`; with `cut` in
   *  the eye it is a cut through the plane of the orbit, `half` up and down. */
  async picture(gas, eye, look, w, h, from = 0, rows = h - from) {
    const { device } = this;
    const all = new ArrayBuffer(128);
    const [whole, real] = [new Uint32Array(all), new Float32Array(all)];
    const { back, right, up } = axes(eye);
    real.set([...back, eye.far ?? 0, ...right, 0, ...up, 0]);
    whole.set([w, h, from, Number(Boolean(eye.cut))], 12);
    real.set([(2 * eye.half) / Math.min(w, h), gas.facts.half, (2 * gas.facts.half) / gas.n, look.deep, look.power, look.bright, look.hot, Number(look.whose)], 16);
    device.queue.writeBuffer(this.ask, 0, all);
    const size = 4 * w * rows;
    if (!(this.out?.size >= size)) {
      this.out?.destroy();
      this.back?.destroy();
      const { STORAGE, COPY_SRC, COPY_DST, MAP_READ } = GPUBufferUsage;
      this.out = device.createBuffer({ size, usage: STORAGE | COPY_SRC });
      this.back = device.createBuffer({ size, usage: COPY_DST | MAP_READ });
    }
    const group = device.createBindGroup({ layout: this.layout, entries: [gas.film.createView(), this.even, { buffer: this.ask }, { buffer: this.warm }, { buffer: this.out }].map((resource, binding) => ({ binding, resource })) });
    const encoder = device.createCommandEncoder();
    const pass = encoder.beginComputePass();
    pass.setPipeline(this.see);
    pass.setBindGroup(0, group);
    pass.dispatchWorkgroups(Math.ceil(w / 8), Math.ceil(rows / 8));
    pass.end();
    encoder.copyBufferToBuffer(this.out, 0, this.back, 0, size);
    device.queue.submit([encoder.finish()]);
    await this.back.mapAsync(GPUMapMode.READ, 0, size);
    const pixels = new Uint8ClampedArray(this.back.getMappedRange(0, size).slice(0));
    this.back.unmap();
    return pixels;
  }
  destroy() {
    for (const it of [this.ask, this.warm, this.out, this.back]) it?.destroy();
  }
}
