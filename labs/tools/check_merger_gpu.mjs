// How far the merger's sky by WebGPU is from GRKit. The lab's own programs (labs/parts/merger-gpu.js) run in Node on Dawn, which is what Chromium has for WebGPU,
// and each ray is compared with GRKit's own in double precision and steps three times finer: once with a ray for every pixel, as a picture that stands still has it,
// and once with the net and the pixels read off between, as it is drawn while things move. Other binaries, other places of the eye and other steps than the shader for WebGL 2 is tried with.
//     labs/tools/build_wasm.sh && WEBGPU_AT=DIR node labs/tools/check_merger_gpu.mjs [PICTURES]
// needs the npm package webgpu in DIR/node_modules, and a driver for Vulkan: Mesa's software renderer will do. PICTURES is a directory for what is painted.

import { mkdirSync, writeFileSync } from "node:fs";
import { createRequire } from "node:module";
import { join, resolve } from "node:path";
import * as gr from "../kit/gr.js";
import { stock } from "../parts/card.js";
import { Tracer } from "../parts/merger-gpu.js";
import { STEPS, uniforms, wayFor } from "../parts/merger-view.js";

const { create, globals } = await import(createRequire(join(resolve(process.env.WEBGPU_AT ?? "."), "x.js")).resolve("webgpu"));
Object.assign(globalThis, globals);
await gr.load();
globalThis.dawn = create([]); // kept, or it is cleared away while its device is still at work
const adapter = await dawn.requestAdapter();
const device = await adapter.requestDevice();
const trouble = [];
device.addEventListener("uncapturederror", (e) => trouble.push(e.error.message));
console.error("on", adapter.info.description);
const tracer = await Tracer.make(device, "rgba8unorm");
const all = stock();
tracer.stars(all);

const FEW = [96, 64]; // rays that GRKit follows too
const MANY = 5; // times as many each way in the picture with a net, whose every fifth pixel is one of those
const pairs = [{ ratio: 1, chi: [0, 0], rounds: 8 }, { ratio: 35.6 / 30.6, chi: [0.3, -0.4], rounds: 12 }, { ratio: 2, chi: [0.85, 0.85], rounds: 6 }, { ratio: 5, chi: [-0.6, 0.7], rounds: 8 }, { ratio: 10, chi: [0.85, -0.85], rounds: 8 }];
const eyes = [{ far: 40, half: 0.34 }, { far: 20, half: 0.8 }, { far: 120, half: 0.15 }, { far: 60, half: 0.25 }, { far: 30, half: 0.5 }];
const times = [["start", null], ["20 M before", -20], ["at the peak", 0], ["15 M after", 15], ["60 M after", 60]];
const steps = Object.entries(STEPS);

async function read(name, bytes) {
  const to = device.createBuffer({ size: bytes, usage: GPUBufferUsage.COPY_DST | GPUBufferUsage.MAP_READ });
  const encoder = device.createCommandEncoder();
  encoder.copyBufferToBuffer(tracer.buffers[name], 0, to, 0, bytes);
  device.queue.submit([encoder.finish()]);
  await to.mapAsync(GPUMapMode.READ);
  const got = to.getMappedRange().slice(0);
  to.destroy();
  return got;
}
/** Where the rays of a picture came from, and how many had to be followed. */
async function rays(scene, w, h, how) {
  tracer.lay(wayFor(scene.binary).data);
  const encoder = device.createCommandEncoder();
  tracer.rays(encoder, uniforms(scene, { w, h }, wayFor(scene.binary)), w, h, how);
  device.queue.submit([encoder.finish()]);
  const light = new Float32Array(await read("light", 16 * w * h));
  const own = how.every ? w * h : new Uint32Array(await read("left", 4))[0] + (Math.floor((w - 1) / 4) + 4) * (Math.floor((h - 1) / 4) + 4);
  return { light, share: own / (w * h) };
}
/** The picture of the rays that were followed last. */
async function painted(w, h) {
  const target = device.createTexture({ size: [w, h], format: "rgba8unorm", usage: GPUTextureUsage.RENDER_ATTACHMENT | GPUTextureUsage.COPY_SRC });
  const row = Math.ceil((4 * w) / 256) * 256;
  const to = device.createBuffer({ size: row * h, usage: GPUBufferUsage.COPY_DST | GPUBufferUsage.MAP_READ });
  const encoder = device.createCommandEncoder();
  tracer.paint(encoder, target.createView(), w, h);
  encoder.copyTextureToBuffer({ texture: target }, { buffer: to, bytesPerRow: row }, [w, h]);
  device.queue.submit([encoder.finish()]);
  await to.mapAsync(GPUMapMode.READ);
  const got = new Uint8Array(to.getMappedRange().slice(0));
  const pixels = new Uint8Array(4 * w * h);
  for (let j = 0; j < h; j++) pixels.set(got.subarray(row * j, row * j + 4 * w), 4 * w * j);
  return pixels;
}
const angle = (a, b) => 2 * Math.asin(Math.min(Math.hypot(...a.map((v, k) => v - b[k])) / 2, 1));
const at = (list, s) => (list.length ? list.sort((a, b) => a - b)[Math.min(Math.floor(s * list.length), list.length - 1)] : 0);

/** The rays of GRKit against those of a picture that is `by` times as large. */
function against(own, light, by) {
  const [w, h] = FEW;
  const turns = [];
  let other = 0;
  for (let j = 0; j < h; j++) {
    for (let i = 0; i < w; i++) {
      const a = 3 * (j * w + i);
      const b = 4 * ((by * j + (by - 1) / 2) * w * by + by * i + (by - 1) / 2);
      const [mine, its] = [[0, 1, 2].map((m) => own[a + m]), [0, 1, 2].map((m) => light[b + m])];
      const dark = [Math.hypot(...mine) < 0.5, light[b + 3] < 0.5];
      if (dark[0] !== dark[1]) other++;
      if (!dark[0] && !dark[1]) turns.push(angle(mine, its));
    }
  }
  return { other: other / (w * h), half: at(turns, 0.5), turn: at(turns, 0.99) };
}
const shown = process.argv[2];
if (shown) mkdirSync(shown, { recursive: true });
const LIMITS = { long: [0.002, 2e-4, 2e-3], usual: [0.002, 1e-4, 6e-4], short: [0.002, 4e-5, 2e-4] };
const worst = {};
let bad = 0;
console.log("mass ratio, spins      when         eye, view   steps   every pixel: other end, half, 99%      with the net: the same              rays a pixel");
for (const [n, binary] of pairs.entries()) {
  for (const [k, [when, time]] of times.entries()) {
    const it = gr.merger(binary);
    const eye = eyes[(n + k) % eyes.length];
    const base = { binary, t: time ?? it.start, tilt: [1.2, 0.4, 1.5, 0.9, 1.35][k], turn: 0.7 * k + n, ...eye };
    const own = gr.mergerRays(base, ...FEW, STEPS.usual / 3);
    for (const [name, fine] of k % 2 ? steps : [["usual", STEPS.usual]]) {
      const scene = { ...base, fine };
      const whole = against(own, (await rays(scene, ...FEW, { every: true })).light, 1);
      const [w, h] = FEW.map((v) => MANY * v);
      const { light, share } = await rays(scene, w, h, {});
      const net = against(own, light, MANY);
      if (shown && name === "usual") {
        writeFileSync(join(shown, `${n}-${k}.ppm`), Buffer.concat([Buffer.from(`P6 ${w} ${h} 255\n`), Buffer.from((await painted(w, h)).filter((_, i) => i % 4 < 3))]));
      }
      const most = (worst[name] ??= { every: [0, 0, 0], net: [0, 0, 0], share: [] });
      most.share.push(share);
      for (const [what, row] of Object.entries({ every: whole, net })) {
        const three = [row.other, row.half, row.turn];
        most[what] = most[what].map((v, i) => Math.max(v, three[i]));
        if (three.some((v, i) => v > LIMITS[name][i])) bad++;
      }
      const say = (r) => `${(100 * r.other).toFixed(2)}%  ${r.half.toExponential(1)}  ${r.turn.toExponential(1)}`;
      console.log(`${binary.ratio.toFixed(2).padEnd(6)}${binary.chi.map((v) => v.toFixed(2)).join(" ").padEnd(13)} ${when.padEnd(12)} ${String(eye.far).padEnd(4)} ${eye.half.toFixed(2)}   ${name.padEnd(6)}  ${say(whole).padEnd(36)}  ${say(net).padEnd(36)}  ${share.toFixed(2)}`);
    }
  }
}
for (const [name, { every, net, share }] of Object.entries(worst)) {
  const say = ([a, b, c]) => `${(100 * a).toFixed(2)}% on another end, ${b.toExponential(1)} rad for half of the pixels, ${c.toExponential(1)} rad for 99%`;
  console.log(`worst with ${name} steps: ${say(every)}; with the net ${say(net)}, for ${Math.min(...share).toFixed(2)} to ${Math.max(...share).toFixed(2)} rays a pixel`);
}
if (trouble.length) console.error(trouble.join("\n"));
if (bad || trouble.length) {
  console.error(`${bad} views are off by more than docs/labs.md says`);
  process.exit(1);
}
process.exit(0); // Dawn keeps the process alive otherwise
