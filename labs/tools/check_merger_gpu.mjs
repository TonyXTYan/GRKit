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
import { BRIGHT } from "../parts/gas.js";
import { Card, Tracer, gpu } from "../parts/merger-gpu.js";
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
const tracer = await Tracer.make(device);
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
const angle = (a, b) => 2 * Math.asin(Math.min(Math.hypot(...a.map((v, k) => v - b[k])) / 2, 1));
const pool = { every: [[], [], []], net: [[], [], []] }; // of all views with gas, because in some only a few pixels lie on it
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
const COLOUR = { long: 30, usual: 12, short: 8 }; // of 255, for 99% of the pixels
const worst = {};
let bad = 0;
console.log("mass ratio, spins      when         eye, view   steps   every pixel: other end, half, 99%      with the net: the same              rays a pixel, colour");
for (const [n, binary] of pairs.entries()) {
  for (const [k, [when, time]] of times.entries()) {
    const it = gr.merger(binary);
    const eye = eyes[(n + k) % eyes.length];
    const base = { binary, t: time ?? it.start, tilt: [1.2, 0.4, 1.5, 0.9, 1.35][k], turn: 0.7 * k + n, ...eye };
    const own = Object.assign(gr.mergerRays(base, ...FEW, STEPS.usual / 3), { pixels: gr.mergerLook(base, ...FEW, STEPS.usual / 3) });
    for (const [name, fine] of k % 2 ? steps : [["usual", STEPS.usual]]) {
      const scene = { ...base, fine };
      const whole = against(own, (await rays(scene, ...FEW, { every: true })).light, 1);
      const [w, h] = FEW.map((v) => MANY * v);
      const { light, share } = await rays(scene, w, h, {});
      const net = against(own, light, MANY);
      // the same once more in the way that the lab asks for it, painted, against GRKit's own colours
      const picture = await tracer.picture(uniforms(scene, { w, h }, wayFor(binary)), w, h);
      const paints = [];
      for (let j = 0; j < FEW[1]; j++) {
        for (let i = 0; i < FEW[0]; i++) {
          const q = 4 * (j * FEW[0] + i);
          const b = 4 * ((MANY * j + (MANY - 1) / 2) * w + MANY * i + (MANY - 1) / 2);
          paints.push(Math.max(...[0, 1, 2].map((m) => Math.abs(own.pixels[q + m] - picture.pixels[b + m]))));
        }
      }
      const paint = at(paints, 0.99);
      if (paint > COLOUR[name] || Math.abs(picture.rays / (w * h) - share) > 1e-9) bad++;
      if (shown && name === "usual") {
        writeFileSync(join(shown, `${n}-${k}.ppm`), Buffer.concat([Buffer.from(`P6 ${w} ${h} 255\n`), Buffer.from(picture.pixels.filter((_, i) => i % 4 < 3))]));
      }
      const most = (worst[name] ??= { every: [0, 0, 0], net: [0, 0, 0], share: [] });
      most.share.push(share);
      most.paint = Math.max(most.paint ?? 0, paint);
      for (const [what, row] of Object.entries({ every: whole, net })) {
        const three = [row.other, row.half, row.turn];
        most[what] = most[what].map((v, i) => Math.max(v, three[i]));
        if (three.some((v, i) => v > LIMITS[name][i])) bad++;
      }
      const say = (r) => `${(100 * r.other).toFixed(2)}%  ${r.half.toExponential(1)}  ${r.turn.toExponential(1)}`;
      console.log(`${binary.ratio.toFixed(2).padEnd(6)}${binary.chi.map((v) => v.toFixed(2)).join(" ").padEnd(13)} ${when.padEnd(12)} ${String(eye.far).padEnd(4)} ${eye.half.toFixed(2)}   ${name.padEnd(6)}  ${say(whole).padEnd(36)}  ${say(net).padEnd(36)}  ${share.toFixed(2)}  ${paint}`);
    }
  }
}
for (const [name, { every, net, share, paint }] of Object.entries(worst)) {
  const say = ([a, b, c]) => `${(100 * a).toFixed(2)}% on another end, ${b.toExponential(1)} rad for half of the pixels, ${c.toExponential(1)} rad for 99%`;
  console.log(`worst with ${name} steps: ${say(every)}; with the net ${say(net)}, for ${Math.min(...share).toFixed(2)} to ${Math.max(...share).toFixed(2)} rays a pixel, and ${paint} of 255 in colour for 99%`);
}
// --- with gas round the holes: which of it each ray meets, where, with what shift, and painted
/** What somebody may set of the gas: for all views of a pair where there is how much, and for each how it looks. */
const SET = [{ room: 0.7, wide: 3, clumpy: 1.8, lean: 0.9 }, {}, { there: 2, wide: 1.5, clumpy: 0, lean: 2.2 }];
const LOOKS = [{}, { bright: 3 * BRIGHT, depth: 4 }, { hot: 12000, depth: 0.4 }];
console.log("\nwith gas                                                     every pixel: 99% on gas within               with the net");
console.log("mass ratio, spins      when         eye, view   on gas   other end  radius   shift    clumps     other end  radius   shift      rays a pixel, colour");
{
  const gas = { hot: 5000, shifted: true, bright: BRIGHT };
  const gassy = [{ ratio: 1, chi: [0, 0], rounds: 20 }, { ratio: 1.5, chi: [0.8, 0.5], rounds: 8 }, { ratio: 4, chi: [-0.4, 0.8], rounds: 14 }];
  for (const [n, binary] of gassy.entries()) {
    const it = gr.merger(binary);
    for (const [when, t, eye, tilt] of [["start", it.start + 10, { far: 40, half: 0.34 }, 1.2], ["300 M before", -300, { far: 25, half: 0.5 }, 0.6], ["40 M after", 40, { far: 115, half: 0.36 }, 1.42]]) {
      const scene = { binary, t, tilt, turn: 1.1 * n, ...eye, fine: STEPS.usual, gas: { ...gas, ...SET[n], ...LOOKS[n] } };
      const own = gr.mergerGasRays(scene, ...FEW, STEPS.usual / 3);
      const pixels = gr.mergerLook(scene, ...FEW, STEPS.usual / 3);
      const held = (light, by, all) => {
        const [w, h] = FEW;
        const lists = [[], [], []];
        let other = 0;
        for (let j = 0; j < h; j++) {
          for (let i = 0; i < w; i++) {
            const a = 4 * (j * w + i);
            const b = 4 * ((by * j + (by - 1) / 2) * w * by + by * i + (by - 1) / 2);
            if (own[a] !== Math.floor(light[b + 3])) other++;
            else if (own[a] > 1) [light[b] - own[a + 1], light[b + 1] / own[a + 2] - 1, light[b + 2] - own[a + 3]].forEach((v, k) => lists[k].push(Math.abs(v)));
          }
        }
        lists.forEach((list, k) => all[k].push(...list));
        return { other: other / (w * h), on: lists[0].length / (w * h), off: lists.map((list) => at(list, 0.99)) };
      };
      const whole = held((await rays(scene, ...FEW, { every: true })).light, 1, pool.every);
      const [w, h] = FEW.map((v) => MANY * v);
      const { light, share } = await rays(scene, w, h, {});
      const net = held(light, MANY, pool.net);
      const picture = await tracer.picture(uniforms(scene, { w, h }, wayFor(binary)), w, h);
      const paints = [];
      for (let j = 0; j < FEW[1]; j++) {
        for (let i = 0; i < FEW[0]; i++) {
          const b = 4 * ((MANY * j + (MANY - 1) / 2) * w + MANY * i + (MANY - 1) / 2);
          paints.push(Math.max(...[0, 1, 2].map((m) => Math.abs(pixels[4 * (j * FEW[0] + i) + m] - picture.pixels[b + m]))));
        }
      }
      const paint = at(paints, 0.98); // an edge of gas is sharp, and falls on either side of a pixel's middle
      for (const { other, off } of [whole, net]) if (other > 0.004 || off[1] > 2e-3) bad++;
      if (paint > 12) bad++;
      if (shown) writeFileSync(join(shown, `gas-${n}-${when.replaceAll(" ", "-")}.ppm`), Buffer.concat([Buffer.from(`P6 ${w} ${h} 255\n`), Buffer.from(picture.pixels.filter((_, i) => i % 4 < 3))]));
      const say = ({ other, off }, all) => `${(100 * other).toFixed(2)}%  ${off.slice(0, all ? 3 : 2).map((v) => v.toExponential(1)).join("  ")}`;
      console.log(`${binary.ratio.toFixed(2).padEnd(6)}${binary.chi.map((v) => v.toFixed(2)).join(" ").padEnd(13)} ${when.padEnd(12)} ${String(eye.far).padEnd(4)} ${eye.half.toFixed(2)}   ${(100 * whole.on).toFixed(0).padStart(3)}%     ${say(whole, true).padEnd(38)}  ${say(net).padEnd(30)}  ${share.toFixed(2)}  ${paint}`);
    }
  }
  for (const [name, lists] of Object.entries(pool)) {
    const off = lists.map((list) => at(list, 0.99));
    console.log(`${name === "net" ? "with the net" : "every pixel"}: 99% of ${lists[0].length} pixels on gas within ${off[0].toExponential(1)} GM/c², ${off[1].toExponential(1)} in shift and ${off[2].toExponential(1)} in clumps`);
    if (off[0] > 0.03 || off[1] > 3e-4 || off[2] > 0.02) bad++;
  }
}
// --- with gas that has a thickness: what each ray gathers on its way, and painted
console.log("\nwith gas that has a thickness                       every pixel: 99% on gas within       with the net");
console.log("mass ratio, spins      when         eye, view   height   light     what is let through   light     let through   rays a pixel, colour");
{
  const gassy = [{ ratio: 1, chi: [0, 0], rounds: 20 }, { ratio: 1.5, chi: [0.8, 0.5], rounds: 8 }, { ratio: 4, chi: [-0.4, 0.8], rounds: 14 }];
  for (const [n, binary] of gassy.entries()) {
    const it = gr.merger(binary);
    for (const [k, [when, t, eye, tilt]] of [["start", it.start + 10, { far: 100, half: 0.34 }, 1.2], ["300 M before", -300, { far: 25, half: 0.5 }, 0.6], ["40 M after", 40, { far: 115, half: 0.36 }, 1.42]].entries()) {
      const scene = { binary, t, tilt, turn: 1.1 * n, ...eye, fine: STEPS.usual, gas: { hot: 5000, shifted: true, bright: BRIGHT, high: [0.1, 0.2, 0.05][(n + k) % 3], ...SET[n], ...LOOKS[(n + k) % 3] } };
      const own = gr.mergerThickRays(scene, ...FEW, STEPS.usual / 3);
      const pixels = gr.mergerLook(scene, ...FEW, STEPS.usual / 3);
      const held = async (by, light) => {
        const [w, h] = FEW.map((v) => by * v);
        const hazes = new Float32Array(await read("hazes", 16 * w * h));
        const lists = [[], []];
        for (let j = 0; j < FEW[1]; j++) {
          for (let i = 0; i < FEW[0]; i++) {
            const a = 7 * (j * FEW[0] + i);
            const b = 4 * ((by * j + (by - 1) / 2) * w + by * i + (by - 1) / 2);
            const met = light[b + 3] === 1.5 || light[b + 3] === 0.25 ? hazes.subarray(b, b + 3) : [0, 0, 1];
            if (own[a + 6] < 0.999) [met[0] - own[a + 4], met[2] - own[a + 6]].forEach((v, m) => lists[m].push(Math.abs(v)));
          }
        }
        return lists.map((list) => at(list, 0.99));
      };
      const whole = await held(1, (await rays(scene, ...FEW, { every: true })).light);
      const [w, h] = FEW.map((v) => MANY * v);
      const { light, share } = await rays(scene, w, h, {});
      const net = await held(MANY, light);
      const picture = await tracer.picture(uniforms(scene, { w, h }, wayFor(binary)), w, h);
      const paints = [];
      for (let j = 0; j < FEW[1]; j++) {
        for (let i = 0; i < FEW[0]; i++) {
          const b = 4 * ((MANY * j + (MANY - 1) / 2) * w + MANY * i + (MANY - 1) / 2);
          paints.push(Math.max(...[0, 1, 2].map((m) => Math.abs(pixels[4 * (j * FEW[0] + i) + m] - picture.pixels[b + m]))));
        }
      }
      const paint = at(paints, 0.99);
      for (const [lit, through] of [whole, net]) if (lit > 0.03 || through > 0.09) bad++;
      if (paint > 12) bad++;
      if (shown) writeFileSync(join(shown, `thick-${n}-${when.replaceAll(" ", "-")}.ppm`), Buffer.concat([Buffer.from(`P6 ${w} ${h} 255\n`), Buffer.from(picture.pixels.filter((_, i) => i % 4 < 3))]));
      const say = (v) => v.map((x) => x.toExponential(1)).join("   ").padEnd(30);
      console.log(`${binary.ratio.toFixed(2).padEnd(6)}${binary.chi.map((v) => v.toFixed(2)).join(" ").padEnd(13)} ${when.padEnd(12)} ${String(eye.far).padEnd(4)} ${eye.half.toFixed(2)}   ${scene.gas.high.toFixed(2)}     ${say(whole)}  ${say(net)}  ${share.toFixed(2)}  ${paint}`);
    }
  }
}
// A lab that is taken down while a picture is on its way gives back its buffers, asks for nothing any more, and leaves the others be.
{
  let [asked, other] = [0, 0];
  const [one, two] = [new Card(tracer.twin(), () => asked++), new Card(tracer.twin(), () => other++)];
  const sheet = { windows: [{ x: 0, y: 0, w: 96, h: 64 }], scene: { binary: pairs[0], t: 0, tilt: 1, turn: 0, fine: STEPS.usual, ...eyes[0] }, ratio: 1 };
  globalThis.document = { createElement: () => ({ width: 0, height: 0, getContext: () => ({ putImageData() {} }) }) };
  globalThis.ImageData = class {};
  one.draw(sheet);
  two.draw(sheet);
  one.close();
  for (let i = 0; i < 100 && !other; i++) await new Promise((done) => setTimeout(done, 20));
  const ok = asked === 0 && other === 1 && two.rays > 0 && Object.keys(one.tracer.buffers).length === 0 && gpu.why() === null;
  console.log(`one of two labs taken down halfway: ${ok ? "the other goes on" : "WRONG"}`);
  if (!ok) bad++;
}
if (trouble.length) console.error(trouble.join("\n"));
if (bad || trouble.length) {
  console.error(`${bad} views are off by more than docs/labs.md says`);
  process.exit(1);
}
process.exit(0); // Dawn keeps the process alive otherwise
