// How far gas that holds itself together is on a graphics card, in single precision, from the same in GRKit. The lab's own programs (labs/parts/clouds-gpu.js) run in Node on Dawn, which is what Chromium
// has for WebGPU. Cells are compared one by one, and so are the points of the pictures.
//     labs/tools/build_wasm.sh && WEBGPU_AT=DIR node labs/tools/check_clouds_gpu.mjs
// needs the npm package webgpu in DIR/node_modules, and a driver for Vulkan: Mesa's software renderer will do.

import { createRequire } from "node:module";
import { join, resolve } from "node:path";
import * as gr from "../kit/gr.js";
import { Clouds } from "../parts/clouds-gpu.js";
import { View, shade } from "../parts/clouds-view.js";

const { create, globals } = await import(createRequire(join(resolve(process.env.WEBGPU_AT ?? "."), "x.js")).resolve("webgpu"));
Object.assign(globalThis, globals);
await gr.load();
globalThis.dawn = create([]); // kept, or it is cleared away while its device is still at work
const adapter = await dawn.requestAdapter();
const device = await adapter.requestDevice();
let bad = 0;
const say = (good, text) => { if (!good) bad++; console.log(good ? "ok " : "NOT", text); };
device.addEventListener("uncapturederror", (e) => say(false, e.error.message));
console.error("on", adapter.info.description);
const card = await Clouds.make(device);
const view = await View.make(device);
async function read(from, bytes) {
  const to = device.createBuffer({ size: bytes, usage: GPUBufferUsage.COPY_DST | GPUBufferUsage.MAP_READ });
  const encoder = device.createCommandEncoder();
  encoder.copyBufferToBuffer(from, 0, to, 0, bytes);
  device.queue.submit([encoder.finish()]);
  await to.mapAsync(GPUMapMode.READ);
  const got = new Float32Array(to.getMappedRange().slice(0));
  to.destroy();
  return got;
}
/** How far the card's cells are from GRKit's: density, momentum, energy and potential, each over all of it. */
async function apart(n) {
  const own = gr.meetingCells();
  const [a, b, phi] = [await read(card.buffers.a, 16 * n ** 3), await read(card.buffers.b, 8 * n ** 3), await read(card.buffers.phi, 4 * n ** 3)];
  const off = [0, 0, 0, 0, 0];
  const all = [0, 0, 0, 0, 0];
  for (let k = 0; k < n ** 3; k++) {
    const [rho, x, y, z, e, one] = own.subarray(6 * k, 6 * k + 6);
    const pairs = [[rho, a[4 * k]], [Math.hypot(x, y, z), 0], [e, b[2 * k]], [one, b[2 * k + 1]], [own[6 * n ** 3 + k], phi[k]]];
    pairs.forEach(([u, v], i) => {
      all[i] += Math.abs(u);
      off[i] += i === 1 ? Math.hypot(a[4 * k + 1] - x, a[4 * k + 2] - y, a[4 * k + 3] - z) : Math.abs(u - v);
    });
  }
  return off.map((v, i) => v / all[i]);
}
const few = (v) => v.toExponential(1);
/** The pictures of both, from the side and as a cut: how far apart they are for each point and colour, out of 255. */
async function seen(over) {
  const [w, h] = [96, 64];
  const off = [];
  for (const whose of [false, true]) for (const cut of [false, true]) {
    const eye = { cut, tilt: 0.9, turn: -1.3, far: 9, half: cut ? 2.5 : 0.38 };
    const look = { deep: 20, power: 2, bright: 6, hot: 9000, whose };
    card.shoot(over.dense, over.warm);
    const theirs = await view.picture(card, eye, look, w, h);
    const ours = shade(cut ? gr.meetingCut(eye.half, over, w, h) : gr.meetingSee(eye, { ...look, ...over }, w, h), look, cut);
    let [sum, most] = [0, 0];
    ours.forEach((v, k) => { const d = Math.abs(v - theirs[k]); sum += d; most = Math.max(most, v); });
    off.push(sum / ours.length);
    if (most < 60) say(false, `a picture with nothing in it: no more than ${most} of 255`);
  }
  return off;
}
// The flow is smooth until the clouds meet. Then shocks and the gas's ripples make more of each rounding, in double precision as well, so that later on the two are only as close as that.
for (const [name, asked, n, until] of [
  ["two alike, off centre", { m: [0.03, 0.03], r: [1, 1], gamma: 5 / 3, near: 0.3, fast: 1 }, 48, [[0, 1e-4], [5, 2e-4]]],
  ["a dense one and a thin one", { m: [0.05, 0.01], r: [0.6, 1], gamma: 1.5, near: 0.5, fast: 1.1 }, 32, [[0, 1e-4], [6, 1e-3], [20, 3e-2]]],
]) {
  const facts = gr.meeting(asked);
  const over = { dense: Math.max(...facts.clouds.map((c) => c.middle)), warm: Math.max(...facts.clouds.map((c) => c.press / c.middle)) };
  gr.meetingBegin(n);
  card.begin(n, facts);
  for (const [t, close] of until) {
    let from = performance.now();
    let theirs = await card.counts();
    while (theirs.t < t * (1 - 1e-6)) { // the card holds its own clock, and stops there
      card.go(20, t);
      theirs = await card.counts();
    }
    const took = performance.now() - from;
    from = performance.now();
    gr.meetingGo(t, 1e6);
    const own = performance.now() - from;
    const ours = gr.meetingCounts();
    const off = await apart(n);
    say(Math.max(...off) < close, `${name}, at ${theirs.t.toFixed(2)} after ${theirs.steps} and ${ours.steps} steps: density, momentum, energy, share and potential differ by ${off.map(few).join(", ")}; card ${took.toFixed(0)} ms, GRKit ${own.toFixed(0)} ms`);
    const sums = ["mass", "first", "moving", "inner", "bound"].map((k) => Math.abs(theirs[k] - ours[k]) / Math.abs(ours[["mass", "first"].includes(k) ? "mass" : "bound"]));
    say(Math.max(...sums) < Math.max(close, 1e-4), `  its weight, the first one's share and the energies differ by ${sums.map(few).join(", ")}`);
    const pictures = await seen(over);
    say(Math.max(...pictures) < 1, `  and pictures of it by ${pictures.map((v) => v.toFixed(2)).join(", ")} of 255`);
  }
}
// back to a state that was kept, and on again, after something else had happened: the same steps give the same gas
{
  const gone = await card.counts();
  const state = card.keep();
  const on = async () => { card.go(6); return [await card.counts(), await read(card.buffers.phi, 4 * 32 ** 3)]; };
  const [first, one] = await on();
  card.weigh([2, 2]);
  await on();
  card.back(state);
  say((await card.counts()).t === gone.t, "back at a state that was kept");
  const [again, other] = await on();
  say(again.t === first.t && one.every((v, k) => v === other[k]), `  and on again the same to the last digit, ${first.t} and ${again.t}`);
  state.destroy();
  gr.meetingGo(again.t, 1e6);
}
// a cloud that gets heavier on the way
card.weigh([1.3, 0.8]);
gr.meetingWeigh([1.3, 0.8]);
await card.counts();
const [theirs, ours] = [await card.counts(), gr.meetingCounts()];
say(Math.abs(theirs.mass / ours.mass - 1) < 5e-4 && Math.abs(theirs.bound / ours.bound - 1) < 1e-2, `made heavier and lighter they weigh ${theirs.mass.toPrecision(5)} and ${ours.mass.toPrecision(5)}`);
process.exit(bad ? 1 : 0);
