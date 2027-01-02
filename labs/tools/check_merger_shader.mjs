// How far the merger's shader is from GRKit. The very shader of the lab, told to give out where each ray came from instead of a colour, is run without a
// browser, and each pixel is compared with GRKit's own ray in double precision and steps three times finer. Then once more with gas round the holes.
//     labs/tools/build_wasm.sh && node labs/tools/check_merger_shader.mjs      needs Python with moderngl and numpy, and EGL: Mesa's software renderer will do

import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import * as gr from "../kit/gr.js";
import { stock } from "../parts/card.js";
import { VERTEX } from "../parts/lens-view.js";
import { BRIGHT } from "../parts/gas.js";
import { MAPS } from "../parts/haze.js";
import { STEPS, fragment, uniforms, wayOf } from "../parts/merger-view.js";

await gr.load();
const [W, H] = [96, 64];
const pairs = [{ ratio: 1, chi: [0, 0], rounds: 8 }, { ratio: 35.6 / 30.6, chi: [0, 0], rounds: 8 }, { ratio: 4, chi: [0.8, -0.5], rounds: 8 }, { ratio: 10, chi: [-0.7, 0.85], rounds: 8 }];
const times = [["start", 0], ["9 M before", -9], ["at the peak", 0], ["15 M after", 15], ["60 M after", 60]];
const cases = pairs.flatMap((binary) => times.map(([when, t], k) => ({ binary, when, t: k ? t : gr.merger(binary).start, tilt: [1.2, 0.4, 1.5, 0.9, 1.35][k], turn: 0.7 * k, far: 40, half: 0.34, fine: STEPS.usual })));
const packed = ({ w, h, parts, data }) => ({ w, h, parts, data: Buffer.from(data.buffer).toString("base64") });
const textures = Object.fromEntries(Object.entries(stock()).map(([name, it]) => [name, packed(it)]));

const angle = (a, b) => 2 * Math.asin(Math.min(Math.hypot(...a.map((v, k) => v - b[k])) / 2, 1));
const share = (list, s) => (list.length ? list.sort((a, b) => a - b)[Math.min(Math.floor(s * list.length), list.length - 1)] : 0);
console.log("mass ratio, spins      when          other end   direction, rad: half of pixels   99%       colour, 99%, of 255");
let bad = 0;
const most = { other: 0, half: 0, turn: 0, paint: 0 };
for (const binary of pairs) {
  gr.merger(binary);
  const way = wayOf();
  const here = cases.filter((c) => c.binary === binary);
  const scenes = here.map((c) => {
    const { half, set } = uniforms(c, { w: W, h: H }, way);
    return { ...set, half_: half, corner: [0, 0], size: [W, H] };
  });
  const said = spawnSync("python3", [fileURLToPath(new URL("shader_trip.py", import.meta.url))], {
    input: JSON.stringify({ vertex: VERTEX, ends: fragment(1), ways: fragment(1), paint: fragment(), size: [W, H], scenes, stock: { ...textures, way: packed({ ...way, parts: 4 }) } }), maxBuffer: 1 << 28,
  });
  if (said.status) throw new Error(said.stderr.toString());
  if (binary === pairs[0]) console.error(said.stderr.toString().trim());
  const all = new Float32Array(said.stdout.buffer.slice(said.stdout.byteOffset, said.stdout.byteOffset + said.stdout.length));
  here.forEach((c, k) => {
    const own = gr.mergerRays(c, W, H, STEPS.usual / 3);
    const pixels = gr.mergerLook(c, W, H, STEPS.usual / 3);
    const [turns, paints] = [[], []];
    let other = 0;
    for (let j = 0; j < H; j++) {
      for (let i = 0; i < W; i++) {
        const a = 3 * (j * W + i);
        const b = 9 * (k * W * H + (H - 1 - j) * W + i); // from the bottom row up
        const [mine, its] = [[0, 1, 2].map((m) => own[a + m]), [0, 1, 2].map((m) => all[b + m])];
        const dark = [mine, its].map((d) => Math.hypot(...d) < 0.5);
        if (dark[0] !== dark[1]) other++;
        if (dark[0] || dark[1]) continue;
        turns.push(angle(mine, its));
        const q = 4 * (j * W + i);
        paints.push(Math.max(...[0, 1, 2].map((m) => Math.abs(255 * all[b + 6 + m] - pixels[q + m]))));
      }
    }
    const row = { other: other / (W * H), half: share(turns, 0.5), turn: share(turns, 0.99), paint: share(paints, 0.99) };
    for (const m of Object.keys(most)) most[m] = Math.max(most[m], row[m]);
    if (row.other > 0.002 || row.half > 1e-4 || row.turn > 1e-3 || row.paint > 12) bad++;
    console.log(`${binary.ratio.toFixed(2).padEnd(5)} ${binary.chi.map((v) => v.toFixed(2)).join(" ").padEnd(14)} ${c.when.padEnd(13)} ${(100 * row.other).toFixed(2)}%      ${row.half.toExponential(1)}    ${row.turn.toExponential(1)}   ${row.paint.toFixed(1)}`);
  });
}
// --- with gas. Some other pairs: a small disc needs room, and lasts longer where the hole's spin is with the orbit
/** What somebody may set of the gas: for all views of a pair where there is how much, and for each how it looks. */
const SET = [{ room: 0.7, wide: 3, clumpy: 1.8, lean: 0.9 }, {}, { there: 2, wide: 1.5, clumpy: 0, lean: 2.2 }];
const LOOKS = [{}, { bright: 3 * BRIGHT, depth: 4 }, { hot: 12000, depth: 0.4 }];
console.log("\nwith gas                                                                                 99% of the pixels on it within");
console.log("mass ratio, spins      when          other end   on gas: discs, ring   radius, GM/c²   shift      clumps     colour, 99% of all pixels, of 255");
const gassy = [{ ratio: 1, chi: [0, 0], rounds: 20 }, { ratio: 35.6 / 30.6, chi: [0.3, 0.3], rounds: 8 }, { ratio: 3, chi: [0.8, -0.3], rounds: 12 }];
const top = { other: 0, radius: 0, shift: 0, clump: 0, paint: 0 };
for (const [n, binary] of gassy.entries()) {
  const { start } = gr.merger(binary);
  const way = wayOf();
  const gas = { hot: 5000, shifted: true, bright: BRIGHT, ...SET[n] };
  const here = [["start", start + 20, 40, 0.34, 1.25], ["500 M before", -500, 40, 0.25, 0.9], ["at the peak", 0, 110, 0.35, 1.45]].map(([when, t, far, half, tilt], k) => ({ binary, when, t, tilt, turn: 0.9 * k, far, half, fine: STEPS.usual, gas: { ...gas, ...LOOKS[k] } }));
  const scenes = here.map((c) => {
    const { half, set } = uniforms(c, { w: W, h: H }, way);
    return { ...set, half_: half, corner: [0, 0], size: [W, H] };
  });
  const warm = { w: gr.WARM, h: 3, parts: 1, data: gr.mergerGas(SET[n]).tables };
  const said = spawnSync("python3", [fileURLToPath(new URL("shader_trip.py", import.meta.url))], {
    input: JSON.stringify({ vertex: VERTEX, ends: fragment(2), ways: fragment(1), paint: fragment(), size: [W, H], scenes, stock: { ...textures, way: packed({ ...way, parts: 4 }), warm: packed(warm) } }), maxBuffer: 1 << 28,
  });
  if (said.status) throw new Error(said.stderr.toString());
  const all = new Float32Array(said.stdout.buffer.slice(said.stdout.byteOffset, said.stdout.byteOffset + said.stdout.length));
  here.forEach((c, k) => {
    const own = gr.mergerGasRays(c, W, H, STEPS.usual / 3);
    const pixels = gr.mergerLook(c, W, H, STEPS.usual / 3);
    const lists = { radius: [], shift: [], clump: [], paint: [] };
    const on = [0, 0];
    let other = 0;
    for (let j = 0; j < H; j++) {
      for (let i = 0; i < W; i++) {
        const a = 4 * (j * W + i);
        const b = 9 * (k * W * H + (H - 1 - j) * W + i); // from the bottom row up
        if (own[a] !== Math.round(all[b])) {
          other++;
          continue;
        }
        if (own[a] > 1) {
          on[Number(own[a] === 4)]++;
          lists.radius.push(Math.abs(own[a + 1] - all[b + 3]));
          lists.shift.push(Math.abs(all[b + 4] / own[a + 2] - 1));
          lists.clump.push(Math.abs(all[b + 5] - own[a + 3]));
        }
        lists.paint.push(Math.max(...[0, 1, 2].map((m) => Math.abs(255 * all[b + 6 + m] - pixels[a + m]))));
      }
    }
    const row = { other: other / (W * H), ...Object.fromEntries(Object.entries(lists).map(([name, list]) => [name, share(list, 0.99)])) };
    for (const m of Object.keys(top)) top[m] = Math.max(top[m], row[m]);
    if (row.other > 0.003 || row.radius > (lists.radius.length > 100 ? 0.05 : 0.5) || // of so few pixels 99% are all but one, and there is one at the very edge of the gas
       row.shift > 2e-3 || row.paint > 12) bad++;
    console.log(`${binary.ratio.toFixed(2).padEnd(5)} ${binary.chi.map((v) => v.toFixed(2)).join(" ").padEnd(14)} ${c.when.padEnd(13)} ${(100 * row.other).toFixed(2)}%       ${on.join(", ").padEnd(19)}   ${row.radius.toExponential(1).padEnd(13)}   ${row.shift.toExponential(1)}    ${row.clump.toExponential(1)}    ${row.paint.toFixed(1)}`);
  });
}
// --- with gas that has a thickness: what each ray gathers on its way, and the colours
console.log("\nwith gas that has a thickness                   of the pixels on it half and 99% within");
console.log("mass ratio, spins      when          height   light             what is let through   colour, 99% of all pixels, of 255");
const haze = { light: 0, through: 0, paint: 0 };
for (const [n, binary] of gassy.entries()) {
  const { start } = gr.merger(binary);
  const way = wayOf();
  const here = [["start", start + 20, 40, 0.34, 1.25], ["500 M before", -500, 40, 0.25, 0.9], ["at the peak", 0, 110, 0.35, 1.45]].map(([when, t, far, half, tilt], k) => ({ binary, when, t, tilt, turn: 0.9 * k, far, half, fine: STEPS.usual, gas: { hot: 5000, shifted: true, bright: BRIGHT, high: [0.1, 0.2, 0.05][(n + k) % 3], ...SET[n], ...LOOKS[(n + k) % 3] } }));
  const scenes = here.map((c) => {
    const { half, set, fields } = uniforms(c, { w: W, h: H }, way);
    return { ...set, half_: half, corner: [0, 0], size: [W, H], more: { fields: packed({ w: MAPS.w, h: 3 * MAPS.h, parts: 1, data: fields.slice() }) } };
  });
  const warm = { w: gr.WARM, h: 3, parts: 1, data: gr.mergerGas(SET[n]).tables };
  const said = spawnSync("python3", [fileURLToPath(new URL("shader_trip.py", import.meta.url))], {
    input: JSON.stringify({ vertex: VERTEX, ends: fragment(2), ways: fragment(3), paint: fragment(), size: [W, H], scenes, stock: { ...textures, way: packed({ ...way, parts: 4 }), warm: packed(warm) } }), maxBuffer: 1 << 28,
  });
  if (said.status) throw new Error(said.stderr.toString());
  const all = new Float32Array(said.stdout.buffer.slice(said.stdout.byteOffset, said.stdout.byteOffset + said.stdout.length));
  here.forEach((c, k) => {
    const own = gr.mergerThickRays(c, W, H, STEPS.usual / 3);
    const pixels = gr.mergerLook(c, W, H, STEPS.usual / 3);
    const lists = { light: [], through: [], paint: [] };
    for (let j = 0; j < H; j++) {
      for (let i = 0; i < W; i++) {
        const q = j * W + i;
        const b = 9 * (k * W * H + (H - 1 - j) * W + i); // from the bottom row up
        if (own[7 * q + 6] < 0.999) {
          lists.light.push(Math.abs(all[b + 3] - own[7 * q + 4]));
          lists.through.push(Math.abs(all[b + 5] - own[7 * q + 6]));
        }
        lists.paint.push(Math.max(...[0, 1, 2].map((m) => Math.abs(255 * all[b + 6 + m] - pixels[4 * q + m]))));
      }
    }
    const row = Object.fromEntries(Object.entries(lists).map(([name, list]) => [name, [share(list, 0.5), share(list, 0.99)]]));
    for (const m of Object.keys(haze)) haze[m] = Math.max(haze[m], row[m][1]);
    if (row.light[1] > 0.03 || row.through[1] > 0.09 || row.paint[1] > 12) bad++;
    const say = (v) => v.map((x) => x.toExponential(1)).join("  ").padEnd(18);
    console.log(`${binary.ratio.toFixed(2).padEnd(5)} ${binary.chi.map((v) => v.toFixed(2)).join(" ").padEnd(14)} ${c.when.padEnd(13)} ${c.gas.high.toFixed(2)}     ${say(row.light)}${say(row.through)}    ${row.paint[1].toFixed(1)}`);
  });
}
console.log(`worst with thick gas, for 99% of the pixels on it: light ${haze.light.toExponential(1)}, what is let through ${haze.through.toExponential(1)}, and ${haze.paint.toFixed(1)} of 255 in colour`);
console.log(`worst with gas: ${(100 * top.other).toFixed(2)}% on another end, radius ${top.radius.toExponential(1)}, shift ${top.shift.toExponential(1)}, clumps ${top.clump.toExponential(1)}, ${top.paint.toFixed(1)} of 255 in colour`);
console.log(`worst without gas: ${(100 * most.other).toFixed(2)}% on another end, ${most.half.toExponential(1)} rad for half of the pixels, ${most.turn.toExponential(1)} rad for 99%, ${most.paint.toFixed(1)} of 255 in colour`);
if (bad) {
  console.error(`${bad} views are off by more than docs/labs.md says`);
  process.exitCode = 1;
}
