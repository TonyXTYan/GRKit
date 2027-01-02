// How far gas with pressure is on a graphics card, in single precision, from the same in GRKit. The lab's own programs (labs/parts/fluid-gpu.js) run in Node on Dawn, which is what Chromium
// has for WebGPU. Cells are compared one by one, and what is seen of them point by point.
//     labs/tools/build_wasm.sh && WEBGPU_AT=DIR node labs/tools/check_fluid_gpu.mjs
// needs the npm package webgpu in DIR/node_modules, and a driver for Vulkan: Mesa's software renderer will do.

import { createRequire } from "node:module";
import { join, resolve } from "node:path";
import * as gr from "../kit/gr.js";
import { Fluid } from "../parts/fluid-gpu.js";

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
const card = await Fluid.make(device);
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
for (const [name, asked, n, times] of [
  ["1 to 1, falling", { ratio: 1, rounds: 8, lobe: 0.9, ring: [1.2, 4] }, 96, [20, 80]],
  ["4 to 1, gas against the orbit", { ratio: 4, rounds: 8, against: true, lobe: 0.9, ring: [1.2, 4] }, 96, [60]],
]) {
  gr.fall(asked, true);
  card.begin(n, 0.1, 0.1);
  let t = 0;
  for (const to of times) {
    let from = performance.now();
    while (card.go(to));
    await device.queue.onSubmittedWorkDone();
    const took = performance.now() - from;
    from = performance.now();
    t = gr.fluidGo(card.dt, Math.round((card.t - t) / card.dt));
    const own = performance.now() - from;
    // cell by cell, weighted by how much gas there is
    const [cells, its] = [gr.fluidCells(), await read(card.gas[0], 16 * n * n)];
    let [apart, gas_, push, most] = [0, 0, 0, 0];
    for (let k = 0; k < n * n; k++) {
      const [d, p, q] = cells.subarray(3 * k, 3 * k + 3);
      gas_ += d;
      apart += Math.abs(its[4 * k] - d);
      push += Math.hypot(p, q);
      most += Math.hypot(its[4 * k + 1] - p, its[4 * k + 2] - q);
    }
    say(apart / gas_ < 1e-5 && most / push < 1e-5, `${name}, after ${card.t.toFixed(0)} M: cells differ by ${(apart / gas_).toExponential(1)} of the gas and ${(most / push).toExponential(1)} of its momentum`);
    const sight = { middle: "both", turning: true, half: 40, size: [192, 128] };
    const [a, b] = [await card.look(sight), gr.fluidLook(sight)];
    const gas = (v) => gr.gasAt(v >>> 20);
    let [off, all] = [0, 0];
    b.map.forEach((v, k) => { all += gas(v); off += Math.abs(gas(v) - gas(a.map[k])); });
    const near = Math.max(...a.near.map((v, k) => Math.abs(v - b.near[k])));
    const rings = Math.max(...a.rings[0].map((v, k) => Math.abs(v - b.rings[0][k])));
    say(off / all < 0.01 && near < 1e-3 && rings < 0.02, `${name}, after ${card.t.toFixed(0)} M: maps differ by ${((100 * off) / all).toFixed(2)}% of the gas, shares by ${near.toExponential(1)}, rings by ${rings.toExponential(1)}; card ${took.toFixed(0)} ms, GRKit ${own.toFixed(0)} ms`);
    // and close to a hole, where a place has to be told from the inside, which shows nothing
    const beside = { middle: "heavier", turning: true, half: 3, size: [192, 128] };
    const [c, d] = [await card.look(beside), gr.fluidLook(beside)];
    const shades = [...d.map].map((v, k) => Math.abs((v >>> 20) - (c.map[k] >>> 20)) / 4095);
    const dark = [...d.map].filter((v) => v >>> 20 < 10).length;
    const other = shades.filter((v) => v > 0.02).length / shades.length;
    say(dark > 100 && other < 0.005, `beside the heavier hole: ${dark} points are inside it, and ${(100 * other).toFixed(2)}% of all differ by more than 2% of the brightest`);
  }
}
// through the merger and after it: one hole is left, and what comes in goes on falling into it
{
  const { from, long } = gr.fall({ ratio: 1, rounds: 6, lobe: 0.9, ring: [1.2, 4] }, true);
  card.begin(64, 0.1, 0.1);
  while (card.go(long)) await device.queue.onSubmittedWorkDone();
  const its = await read(card.gas[0], 16 * 64 * 64);
  let most = 0;
  for (let k = 0; k < 64 * 64; k++) if (!(its[4 * k] <= 1e-4)) most = Math.max(most, Math.hypot(its[4 * k + 1], its[4 * k + 2]) / its[4 * k] || Infinity);
  say(most < 20, `${(long + from).toFixed(0)} M after the peak no gas has run away: none has more than ${most.toFixed(1)} times its mass of momentum`);
}
// back to a state that was kept, and on again: the same as before
const sight = { middle: "both", turning: false, half: 30, size: [96, 64] };
const before = (await card.look(sight)).map;
const { t } = card;
while (card.go(t / 2));
while (card.go(t));
const after = (await card.look(sight)).map;
say(before.every((v, k) => v === after[k]), "there and back again it is the same");
{
  // a moment that is nearest to the step where it is, if a little before it: nothing to do, and no way back
  const { done, dt } = card;
  const left = card.go((done - 0.4) * dt);
  say(left === 0 && card.done === done, "asked for the moment where it is, it stays there");
}
// two views in one place, as where a page has the lab without workers: each keeps the gas of its own run, and the second asks for as many cells as the first
Object.defineProperty(globalThis, "navigator", { value: { gpu: { requestAdapter: async () => ({ requestDevice: async () => device, info: {} }) } }, configurable: true });
globalThis.WorkerGlobalScope = class {};
const { Run } = await import("../kit/run.js");
const { default: gas } = await import("../gas.js");
(await import("../kit/known.js")).know(gas);
const view = (ratio, cells = "256") => new Run(gas, { gas: "fluid", ratio, cells }, { seed: 1 });
const shown = async (run) => {
  do {
    run.seek(12);
    await run.ready;
  } while (run.frame.more);
  return run.frame;
};
const [alone, other] = [await shown(view(1)), await shown(view(4))];
const both = await Promise.all([view(1), view(4)].map(shown));
const same = [alone, other].map((a, i) => Math.max(...a.near.map((v, k) => Math.abs(v - both[i].near[k]))));
say(alone.by === "webgpu" && Math.max(...same) === 0, `two views that begin together keep their own gas: shares within ${same.map((v) => v.toExponential(1)).join(" and ")} of each alone`);
const cells = [];
for (let i = 0; i < 2; i++) {
  const run = view(1, "auto");
  run.seek(1);
  await run.ready;
  cells.push(run.frame.cells);
}
say(cells[0] === cells[1], `a first and a second view take ${cells.join(" and ")} cells each way`);
process.exit(bad ? 1 : 0);
