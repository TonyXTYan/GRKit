// How far gas that holds itself together is on a graphics card, in single precision, from the same in GRKit. The lab's own programs (labs/parts/clouds-gpu.js) run in Node on Dawn, which is what Chromium
// has for WebGPU. Cells are compared one by one.
//     labs/tools/build_wasm.sh && WEBGPU_AT=DIR node labs/tools/check_clouds_gpu.mjs
// needs the npm package webgpu in DIR/node_modules, and a driver for Vulkan: Mesa's software renderer will do.

import { createRequire } from "node:module";
import { join, resolve } from "node:path";
import * as gr from "../kit/gr.js";
import { Clouds } from "../parts/clouds-gpu.js";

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
for (const [name, asked, n, until] of [
  ["two alike, off centre", { m: [0.03, 0.03], r: [1, 1], gamma: 5 / 3, near: 0.3, fast: 1 }, 48, [0, 5, 20]],
  ["a dense one and a thin one", { m: [0.05, 0.01], r: [0.6, 1], gamma: 1.5, near: 0.5, fast: 1.1 }, 32, [0, 20]],
]) {
  const facts = gr.meeting(asked);
  gr.meetingBegin(n);
  card.begin(n, facts);
  for (const t of until) {
    let from = performance.now();
    if (t) {
      card.go(12 * Math.ceil(t), t);
      await device.queue.onSubmittedWorkDone();
    }
    const took = performance.now() - from;
    from = performance.now();
    gr.meetingGo(t, 1e6);
    const own = performance.now() - from;
    const [theirs, ours] = [await card.counts(), gr.meetingCounts()];
    const off = await apart(n);
    say(Math.max(...off) < 1e-3, `${name}, at ${theirs.t.toFixed(2)} after ${theirs.steps} and ${ours.steps} steps: density, momentum, energy, share and potential differ by ${off.map(few).join(", ")}; card ${took.toFixed(0)} ms, GRKit ${own.toFixed(0)} ms`);
    console.log(["mass", "first", "moving", "inner", "bound", "dense", "warm"].map((k) => `${k} ${theirs[k].toPrecision(6)} ${ours[k].toPrecision(6)}`).join("  "));
  }
}
process.exit(bad ? 1 : 0);
