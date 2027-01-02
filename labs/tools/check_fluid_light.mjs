// What the light of the gas with pressure comes to on a graphics card, against what is known otherwise. The lab's own programs (labs/parts/fluid-gpu.js and fluid-light.js) run in Node on Dawn, which is what
// Chromium has for WebGPU. The heat of every cell is held against GRKit's own. Then the rays are followed through films that are made up here, of which it is known what is to be seen:
// gas that goes as in the lab where two holes merge, whose shifts GRKit has in double precision, a clock painted on the plane, and gas of all depths that gives out the same heat.
//     labs/tools/build_wasm.sh && WEBGPU_AT=DIR node labs/tools/check_fluid_light.mjs
// needs the npm package webgpu in DIR/node_modules, and a driver for Vulkan: Mesa's software renderer will do.

import { createRequire } from "node:module";
import { join, resolve } from "node:path";
import * as gr from "../kit/gr.js";
import { Fluid } from "../parts/fluid-gpu.js";
import { CALM, Light, REACH } from "../parts/fluid-light.js";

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
const light = await Light.make(device);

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
const sorted = (list) => Float64Array.from(list).sort();
const at = (list, share) => sorted(list)[Math.min(Math.floor(share * list.length), list.length - 1)];

// --- the heat of the real gas, and a film that is rewound -----------------------------------------------------------------------------
const run = { ratio: 2, rounds: 8, lobe: 0.9, ring: [1.2, 4] };
{
  gr.fall(run, true);
  const fluid = await Fluid.make(device);
  fluid.calm = CALM;
  fluid.begin(96, 0.1, 0.1);
  const reach = 1.02 * gr.fallFacts().ring[1];
  fluid.watch(reach);
  while (fluid.go(3 * fluid.film.every * fluid.dt));
  const mine = await read(fluid.gas[1], 16 * 96 ** 2); // as the last picture of the film left it
  gr.fluidGo(fluid.dt, fluid.done);
  const own = gr.fluidHeat();
  const cells = gr.fluidCells();
  let [off, all] = [0, 0];
  own.forEach((q, k) => {
    all += q * cells[3 * k];
    off += Math.abs(q * cells[3 * k] - mine[4 * k + 3] * mine[4 * k]);
  });
  say(off / all < 1e-4, `heat by friction, after ${fluid.t.toFixed(0)} M: card and GRKit differ by ${(off / all).toExponential(1)} of it`);
  const eye = { tilt: 1.1, turn: 0.4, far: 90, half: 0.35, fine: 0.2 };
  const look = { bright: 4, hot: 5000, deep: 5, bent: true, colour: true, beamed: true, late: true };
  const shot = async (t) => {
    const [, to] = Light.needs(t, { ...eye, reach, late: true });
    while (fluid.go(to + fluid.film.every * fluid.dt));
    return (await light.picture(fluid, run, t, eye, look, 96, 64, { every: true })).pixels;
  };
  const before = await shot(260);
  while (fluid.go(700));
  const after = await shot(260);
  say(before.every((v, k) => Math.abs(v - after[k]) <= 1) && before.some((v, k) => k % 4 < 3 && v > 100), "a film that is wound back shows the same once more");
  fluid.destroy();
}

// --- the same light by GRKit itself, ray by ray, in double precision from the gas's first step on ------------------------------------------------
{
  const fluid = await Fluid.make(device);
  const [w, h] = [48, 32];
  for (const [held, ratio, t, more] of [[false, 1, 60, {}], [false, 3, 90, { bent: false, late: false }], [true, 2, 90, {}]]) {
    const asked = { ratio, rounds: 8, held, lobe: 0.9, ring: [1.2, 4] };
    gr.fall(asked, true);
    const reach = REACH * gr.fallFacts().ring[1];
    fluid.calm = held ? Infinity : CALM;
    fluid.begin(64, 0.1, 0.1);
    fluid.watch(reach);
    const { film, dt } = fluid;
    gr.fluidFilm({ size: film.size, reach, every: film.every, dt, layers: film.layers, calm: held ? 1e9 : CALM });
    const eye = { tilt: 1.1, turn: 0.4, far: 90, half: 0.3, fine: 0.2 };
    const look = { bright: 4, hot: 5000, deep: 2, bent: true, colour: true, beamed: true, late: true, behind: "clouds", lines: 15, ...more };
    while (fluid.go(Light.needs(t, { ...eye, reach, late: look.late })[1] + film.every * dt));
    gr.fluidGo(dt, fluid.done);
    const encoder = device.createCommandEncoder();
    light.tracer.rays(encoder, light.given(fluid, asked, t, eye, look, w, h), w, h, { every: true });
    device.queue.submit([encoder.finish()]);
    const [gas, came] = [await read(light.tracer.buffers.hazes, 16 * w * h), await read(light.tracer.buffers.light, 16 * w * h)];
    const own = gr.fluidRays(t, eye, look, w, h);
    const [off, fates] = [[], { same: 0, other: 0 }];
    for (let k = 0; k < w * h; k++) {
      if (own[7 * k + 4] > 1e-4) off.push(Math.abs(gas[4 * k] / own[7 * k + 4] - 1));
      fates[came[4 * k + 3] > 0.5 === own[7 * k] > 0 ? "same" : "other"]++;
    }
    const what = `${ratio} to 1, ${held ? "held apart" : "falling"}${more.bent === false ? ", straight light without delay" : ""}`;
    say(at(off, 0.5) < 0.003 && at(off, 0.99) < 0.005 && fates.other <= 2 && off.length > 500, `${what}: light of ${off.length} rays by the card and by GRKit, half within ${(100 * at(off, 0.5)).toFixed(2)}%, 99 in 100 within ${(100 * at(off, 0.99)).toFixed(2)}%, worst ${(100 * at(off, 1)).toFixed(1)}%; ${fates.other} of ${w * h} end elsewhere`);
    if (held) continue;
    // and as pixels, with each sky
    for (const [behind, lines] of ratio === 1 ? [["clouds", 15], ["stars", 30], ["chequers", 0], ["nothing", 5]] : []) {
      const how = { ...look, deep: 0.3, behind, lines };
      const [a, b] = [(await light.picture(fluid, asked, t, eye, how, w, h, { every: true })).pixels, gr.fluidSee(t, eye, how, w, h)];
      const apart = Array.from(b, (v, k) => Math.abs(v - a[k]));
      say(at(apart, 0.99) <= 3 && b.some((v, k) => k % 4 < 3 && v > 100), `a picture with ${behind} behind and lines every ${lines}°: 99 in 100 shades within ${at(apart, 0.99)} of 255, worst ${at(apart, 1)}`);
    }
  }
  // gas that friction has spread thins out without an edge: no shade is off those above and below it by more than there are between two that are next to each other
  gr.fall({ ratio: 1, rounds: 20, lobe: 0.9, ring: [1.2, 4] }, true);
  fluid.calm = CALM;
  fluid.begin(64, 0.1, 0.1);
  while (fluid.go(2700)) await device.queue.onSubmittedWorkDone();
  fluid.watch(REACH * gr.fallFacts().ring[1]);
  const eye = { tilt: 1.13, turn: 0.35, far: 90, half: 0.384, fine: 0.2 };
  while (fluid.go(3000 + 130));
  const [wide, high] = [300, 200];
  const { pixels } = await light.picture(fluid, { ratio: 1, rounds: 20 }, 3000, eye, { bright: 48, hot: 9600, deep: 0.5, bent: true, colour: true, beamed: true, late: true, behind: "nothing", lines: 0 }, wide, high, { every: true });
  let [step, most] = [0, 0];
  const shade = (x, y) => pixels[4 * (y * wide + x)];
  for (let x = 0; x < wide; x++) for (let y = 2; y < 50; y++) {
    step = Math.max(step, Math.abs(2 * (shade(x, y + 1) - shade(x, y)) - (shade(x, y) - shade(x, y - 1)) - (shade(x, y + 2) - shade(x, y + 1))) / 2);
    most = Math.max(most, shade(x, y));
  }
  say(step <= 3 && most > 60, `where the gas thins out no shade is more than ${step} off its neighbours, up to ${most} of 255`);
  fluid.destroy();
}

// --- films that are made up --------------------------------------------------------------------------------------------------------------
const half = new Float32Array(1);
const bits = new Uint32Array(half.buffer);
/** A number in 16 bits. */
function f16(v) {
  half[0] = v;
  const [sign, e, m] = [(bits[0] >>> 16) & 0x8000, ((bits[0] >>> 23) & 255) - 112, bits[0] & 0x7fffff];
  return e <= 0 ? sign : sign | Math.min((e << 10) + ((m + 0x1000) >> 13), 0x7bff);
}
/** Something with a film in place of a fluid: `paint(x, y, k)` gives how much gas there is at a place in the axes that turn with the holes, both speeds, and the fourth root of its heat. */
function film({ size = 512, layers = 2, every, first = 0, reach, thick, paint, along = () => [1, 0] }) {
  const fine = gr.fallHoles(0).apart * 0.7;
  const wide = Math.asinh((1.05 * reach) / fine);
  const texture = device.createTexture({ size: [size, size, layers], format: "rgba16float", usage: GPUTextureUsage.TEXTURE_BINDING | GPUTextureUsage.COPY_DST });
  const place = Float64Array.from({ length: size }, (_, i) => fine * Math.sinh(wide * ((2 * (i + 0.5)) / size - 1)));
  for (let k = first; k < first + layers; k++) {
    const data = new Uint16Array(4 * size * size);
    for (let j = 0, n = 0; j < size; j++) for (let i = 0; i < size; i++) for (const v of paint(place[i], place[j], k)) data[n++] = f16(v);
    device.queue.writeTexture({ texture, origin: [0, 0, k % layers] }, data, { bytesPerRow: 8 * size }, [size, size]);
  }
  return { thick, dt: every, along, film: { texture, size, layers, every: 1, first, newest: first + layers - 1, fine, wide, reach } };
}
/** What each ray gathered: light, the same times its warmth, and what is let through. */
async function gathered(it, asked, t, eye, look, w, h) {
  const encoder = device.createCommandEncoder();
  light.tracer.rays(encoder, light.given(it, asked, t, eye, { bright: 1, hot: 5000, ...look }, w, h), w, h, { every: true });
  device.queue.submit([encoder.finish()]);
  return read(light.tracer.buffers.hazes, 16 * w * h);
}
const [W, H] = [96, 64];

// gas that goes round as in the lab where two holes merge: every shift there is known to GRKit in double precision
for (const [ratio, tilt, t] of [[1, 1.2, 40], [3, 0.7, 100], [1, 1.4, 150]]) {
  const asked = { ratio, rounds: 8, lobe: 0.9, ring: [1.2, 4] };
  const { from } = gr.fall(asked, true);
  gr.merger({ ratio, chi: [0, 0], rounds: 8 });
  const eye = { tilt, turn: 0.3, far: 60, half: 0.15, fine: 0.1 };
  const gas = gr.mergerGas(null);
  const [m1, m2] = [ratio / (1 + ratio), 1 / (1 + ratio)];
  // the holes come closer meanwhile, which tells in the shifts
  const [every, layers] = [20, 6];
  const first = Math.max(Math.floor(t / every) - 4, 0);
  const moments = Array.from({ length: layers }, (_, k) => {
    const { apart: [apart], omega: [wave] } = gr.signal(from + (first + k) * every, from + (first + k) * every, 1);
    return { apart, omega: wave / 2 };
  });
  const reach = 1.05 * gas.ring[1];
  const go = (more) => (x, y, n) => { // as `among` in merger-gpu.js
    const { apart, omega } = moments[n - first];
    for (const [k, m, c] of [[0, m1, -m2 * apart], [1, m2, m1 * apart]]) {
      const u = omega * c;
      const own = [x - c, y * (1 + (u * u) / 2)];
      const r = Math.hypot(...own);
      if (r > 0.55 * apart * Math.cbrt(m)) continue;
      const turn = Math.sqrt(m / r ** 3);
      const w = [-turn * own[1], turn * own[0]];
      const g = 1 / Math.sqrt(1 - u * u);
      const along = u * w[1];
      const by = 1 / (1 + along);
      return [r > gas.inner[k] - more && r < gas.share[k] * apart + more ? 1 : 0, (by * w[0]) / g, by * (w[1] / g + (1 + (g / (g + 1)) * along) * u), 1];
    }
    const r = Math.hypot(x, y);
    const turn = r ** -1.5;
    return [r > gas.ring[0] - more && r < gas.ring[1] + more ? 1 : 0, -turn * y, turn * x, 1];
  };
  const show = async (thick, more = 0) => gathered(film({ size: 1024, every, first, layers, reach, thick, paint: go(more) }), asked, t, eye, { deep: 40, bent: true, colour: true, beamed: false, late: true }, W, H);
  const g = (got, k) => got[4 * k + 1] / got[4 * k];
  // GRKit's gas is a plane with sharp edges. Here it is a layer, half as high the second time, and its edges are as wide as a point of the film. Which rays touch one is found by moving all edges by 0.15 M
  const [got, thin, less, wider] = [await show(0.001), await show(0.0005), await show(0.001, -0.15), await show(0.001, 0.15)];
  const own = gr.mergerGasRays({ t: from + t, ...eye, gas: null }, W, H, 0.05);
  const [off, half, edges] = [[[], []], [[], []], []];
  for (let k = 0; k < W * H; k++) {
    const [what, r, shift] = own.subarray(4 * k, 4 * k + 3);
    if (what < 2) continue;
    const n = what - 2;
    const [a, b] = n < 2 ? [gas.inner[n], gas.share[n] * moments[3].apart] : gas.ring;
    if (r < a + 0.3 || r > b - 0.3 || !(got[4 * k] > 0.5)) continue;
    const error = Math.abs(g(got, k) / shift - 1);
    if (![less, wider].every((it) => Math.abs(g(it, k) / g(got, k) - 1) < 1e-3)) edges.push(error);
    else {
      off[n < 2 ? 0 : 1].push(error);
      half[n < 2 ? 0 : 1].push(Math.abs(g(thin, k) / shift - 1));
    }
  }
  const spread = (list) => [0.5, 0.9, 0.99, 1].map((s) => at(list, s).toExponential(1)).join(", ");
  say(off.every((l) => l.length > 20 && at(l, 1) < 0.02) && at(half[1], 0.5) < 0.6 * at(off[1], 0.5),
    `shifts of gas that is known, ${ratio} to 1 from ${Math.round((180 * tilt) / Math.PI)}°, off for half, 90%, 99% and the worst of the rays: ${off[0].length} to the small discs ${spread(off[0])}; ${off[1].length} to the ring ${spread(off[1])}; in a layer half as high ${half.map(spread).join("; ")}`);
  console.log(`    ${edges.length} more rays touch an edge of some gas on their way: ${edges.length ? spread(edges) : "-"}`);
}

// a clock on the plane: each picture of the film is as warm as its number says, and light without gravity has come straight from there
{
  const asked = { ratio: 1, rounds: 20, lobe: 0.9, ring: [1.2, 4] };
  gr.fall(asked, true);
  const [layers, every, first] = [16, 12, 20];
  const it = film({ size: 128, layers, every, first, reach: 70, thick: 0.002, paint: (x, y, k) => [1, 0, 0, k - first + 1] });
  const eye = { tilt: 1, turn: 0.3, far: 90, half: 0.35, fine: 0.1 };
  const t = 330;
  gr.merger({ ratio: 1, chi: [0, 0], rounds: 20 });
  const back = gr.mergerScene({ t: 0, ...eye }).t; // how long light takes from the middle
  for (const late of [true, false]) {
    const got = await gathered(it, asked, t, eye, { deep: 200, bent: false, colour: false, beamed: false, late }, W, H);
    const off = [];
    for (let k = 0; k < W * H; k++) {
      const [x, y] = [((2 * ((k % W) + 0.5)) / W - 1) * eye.half * 1.5, (1 - (2 * (Math.floor(k / W) + 0.5)) / H) * eye.half];
      const [s, c] = [Math.sin(eye.tilt), Math.cos(eye.tilt)];
      const down = c - y * s; // of the ray (1 ahead, x to the right, y up), and its foot on the plane
      const way = (eye.far * c) / down;
      const foot = [eye.far * s - way * (s + y * c), way * x];
      if (!(down > 0) || Math.hypot(...foot) > 62 || Math.hypot(...foot) < 14 || !(got[4 * k + 2] < 0.02)) continue;
      const time = late ? t + back - way * Math.hypot(1, x, y) : t;
      off.push(Math.abs((got[4 * k + 1] / got[4 * k] - 1 + first) * every - time));
    }
    say(off.length > 2000 && at(off, 0.99) < 1.5, late ? `light that takes its time: of ${off.length} rays 99% show the gas as it was when theirs set out, to ${at(off, 0.99).toFixed(2)} M` : `and without delay all show one moment, to ${at(off, 0.99).toFixed(2)} M`);
  }
}

// gas of all depths that gives out the same heat is as bright from straight above
{
  const asked = { ratio: 1, rounds: 20, lobe: 0.9, ring: [1.2, 4] };
  gr.fall(asked, true);
  const eye = { tilt: 0, turn: 0, far: 150, half: 0.05, fine: 0.1 };
  const deeps = [];
  for (const [much, deep] of [[1, 0.1], [1, 1], [1, 5], [1, 40], [0.01, 5]]) {
    const it = film({ size: 128, every: 1e6, reach: 70, thick: 0.1, paint: () => [much, 0, 0, 1] });
    const got = await gathered(it, asked, 0, eye, { deep, bent: false, colour: false, beamed: false, late: false }, 24, 16);
    const all = Array.from({ length: 24 * 16 }, (_, k) => got[4 * k] / much).filter((v) => v > 0.1);
    deeps.push(Math.max(...[0.1, 0.9].map((s) => Math.abs(at(all, s) - 1))));
  }
  say(Math.max(...deeps) < 0.03, `brightness is the heat, however deep the gas: to ${deeps.map((v) => v.toExponential(1)).join(", ")}`);
}
// played by the lab itself: the clock goes on all the time and evenly, and never back, on a grid that this card can't take on as fast as the lab would like
{
  Object.defineProperty(globalThis, "navigator", { value: { gpu: { requestAdapter: async () => ({ requestDevice: async () => adapter.requestDevice().catch(() => device), info: {} }) } }, configurable: true });
  globalThis.WorkerGlobalScope = class {};
  const { Run } = await import("../kit/run.js");
  const { default: gas } = await import("../gas.js");
  (await import("../kit/known.js")).know(gas);
  const run = new Run({ ...gas, simulate: (p) => gas.simulate({ ...p, cells: "96" }) }, { seen: "eye" }, { seed: 1 });
  do {
    run.seek(0);
    await run.ready;
  } while (run.frame.more);
  const went = [];
  const start = performance.now();
  for (let last = start, at = 0; last - start < 12e3; ) {
    await new Promise((done) => setTimeout(done, 1));
    const now = performance.now();
    const by = Math.min((now - last) / 1000, 0.1);
    last = now;
    run.advance(run.pace * by);
    await run.ready;
    const to = run.frame.at;
    if (now - start > 4e3) went.push((to - at) / by);
    at = to;
  }
  went.sort((a, b) => a - b);
  const [least, half] = [went[Math.floor(0.05 * went.length)], went[went.length >> 1]];
  say(went[0] >= 0 && least > 0.7 * half, `the clock plays evenly: ${half.toFixed(0)} M a second, and not below ${least.toFixed(0)} in 95% of ${went.length} pictures, ${went[0].toFixed(0)} at least`);
}
process.exit(bad ? 1 : 0);
