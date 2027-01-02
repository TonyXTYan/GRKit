// How far gas that only falls is on a graphics card, in single precision, from the same in GRKit. The lab's own programs (labs/parts/fall-gpu.js) run in Node on Dawn, which is what Chromium
// has for WebGPU. What ends where is counted, the maps are compared, and the holes that are held keep Jacobi's constant.
//     labs/tools/build_wasm.sh && WEBGPU_AT=DIR node labs/tools/check_fall_gpu.mjs
// needs the npm package webgpu in DIR/node_modules, and a driver for Vulkan: Mesa's software renderer will do.

import { createRequire } from "node:module";
import { join, resolve } from "node:path";
import * as gr from "../kit/gr.js";
import { Falling } from "../parts/fall-gpu.js";

const { create, globals } = await import(createRequire(join(resolve(process.env.WEBGPU_AT ?? "."), "x.js")).resolve("webgpu"));
Object.assign(globalThis, globals);
await gr.load();
globalThis.dawn = create([]); // kept, or it is cleared away while its device is still at work
const adapter = await dawn.requestAdapter();
const device = await adapter.requestDevice();
const trouble = [];
device.addEventListener("uncapturederror", (e) => trouble.push(e.error.message));
console.error("on", adapter.info.description);

const N = 4096;
const sight = { middle: "both", turning: false, half: 40, size: [192, 128] };
const runs = [
  ["1 to 1, falling", { ratio: 1, rounds: 8, share: [0.34, 0.34], ring: [1, 4] }, [100, 400, 1500]],
  ["4 to 1, falling", { ratio: 4, rounds: 12, share: [0.45, 0.24], ring: [1, 4] }, [400, 1500]],
  ["1 to 1, held, gas against the orbit", { ratio: 1, rounds: 14, held: true, against: true, share: [0.34, 0.34], ring: [1, 4] }, [400, 1500]],
];
let bad = 0;
const say = (ok, text) => (console.log(`${ok ? "ok " : "BAD"} ${text}`), (bad += !ok));
for (const [name, asked, times] of runs) {
  gr.fall(asked, true);
  const card = await Falling.make(device);
  const batch = card.add(N);
  const own = gr.fallAdd(N);
  for (const t of times) {
    const from = performance.now();
    while (card.go(batch, t));
    const a = await card.look(1, t + 1.7, sight);
    const between = performance.now();
    gr.fallGo(own, t + 1.7);
    const b = gr.fallLook(1, t + 1.7, sight);
    const took = [between - from, performance.now() - between].map((v) => `${v.toFixed(0)} ms`);
    const miss = Math.max(...a.where.flatMap((row, i) => row.map((v, k) => Math.abs(v - b.where[i][k]))));
    const gas = (v) => gr.gasAt(v >>> 20);
    const all = b.map.reduce((sum, v) => sum + gas(v), 0);
    const off = a.map.reduce((sum, v, k) => sum + Math.abs(gas(v) - gas(b.map[k])), 0) / all;
    say(miss < 0.01 && off < 0.05 && a.count === b.count, `${name}, after ${t} M: shares within ${miss.toFixed(4)}, maps differ by ${(100 * off).toFixed(2)}% of the gas; card ${took[0]}, GRKit ${took[1]}`);
  }
  card.destroy();
}
for (const it of trouble) say(false, it);
process.exit(bad ? 1 : 0);
