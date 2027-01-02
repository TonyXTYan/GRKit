// How far the lens's shader is from GRKit's closed form. A graphics card works in single precision, so its answer is a claim to be measured: the very
// shader of the lab, told to give out the angle β instead of a colour, is run without a browser and each pixel is compared with GRKit in double.
// Told to give out what a ray meets of the gas, it is compared with light that is followed here, step by step, on no table at all.
//     labs/tools/build_wasm.sh && node labs/tools/check_shader.mjs      needs Python with moderngl and numpy, and EGL: Mesa's software renderer will do

import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import * as gr from "../kit/gr.js";
import { clumped, discAt, discOf } from "../parts/gas.js";
import { MAP, gathering, thick } from "../parts/haze.js";
import { HEAT, heat } from "../parts/light.js";
import { VERTEX, fragment } from "../parts/lens-view.js";

await gr.load();
const [W, H] = [1200, 750];
const HALF = [Math.tan((33 * Math.PI) / 180) * (W / H), Math.tan((33 * Math.PI) / 180)]; // as in the lab, 1200 by 750 pixels
const unit = (v) => v.map((c) => c / Math.hypot(...v));
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];

const cases = [8, 40, 120].flatMap((r) => [[0, 0], [0.33, -0.17]].map(([x, y]) => ({ r, hole: unit([x, y, 1]) })));
const scenes = cases.map(({ r, hole }) => {
  const { edge, beta } = gr.lens(r);
  return { edge, beta: [...beta], hole };
});
const said = spawnSync("python3", [fileURLToPath(new URL("shader_beta.py", import.meta.url))], {
  input: JSON.stringify({ vertex: VERTEX, fragment: fragment(true), size: [W, H], half: HALF, scenes }), maxBuffer: 1 << 28,
});
if (said.status) throw new Error(said.stderr.toString());
console.error(said.stderr.toString().trim());
const all = new Float32Array(said.stdout.buffer.slice(said.stdout.byteOffset, said.stdout.byteOffset + said.stdout.length));

const PIXEL = (2 * HALF[1]) / H; // radians in the middle of the picture
let [worst, wrong] = [0, 0];
console.log("distance  worst |Δβ|  where θ − edge   worst shift, pixels   99.9% of pixels within   pixels on the wrong side of the edge");
scenes.forEach(({ edge, hole }, k) => {
  const { r } = cases[k];
  const offs = [];
  let [most, at, shift, side] = [0, 0, 0, 0];
  for (let j = 0; j < H; j++) {
    for (let i = 0; i < W; i++) {
      const seen = all[2 * (k * W * H + j * W + i)];
      const d = unit([((2 * (i + 0.5)) / W - 1) * HALF[0], ((2 * (j + 0.5)) / H - 1) * HALF[1], 1]);
      const theta = Math.atan2(Math.hypot(...cross(hole, d)), hole[0] * d[0] + hole[1] * d[1] + hole[2] * d[2]);
      if (theta > edge !== seen > -99) {
        side++;
        continue;
      }
      if (seen < -99) continue;
      const off = Math.abs(seen - gr.beta(r, theta));
      offs.push(off);
      if (off > most) [most, at] = [off, theta - edge];
      // the same as an error of place: how far off in the picture the right answer would be
      const step = 1e-3 * (theta - edge);
      shift = Math.max(shift, ((off * 2 * step) / Math.abs(gr.beta(r, theta + step) - gr.beta(r, theta - step))) / PIXEL);
    }
  }
  offs.sort((a, b) => a - b);
  console.log(`${String(r).padStart(8)}  ${most.toExponential(1).padStart(10)}  ${at.toExponential(1).padStart(14)}  ${shift.toExponential(1).padStart(20)}  ${offs[Math.floor(0.999 * offs.length)].toExponential(1).padStart(23)}  ${String(side).padStart(6)} of ${W * H}`);
  worst = Math.max(worst, shift);
  wrong = Math.max(wrong, side);
});
// --- the gas: u″ = 3u² − u for u = 1/r by Runge and Kutta's fourth order, and the shift from the two clocks and the light's angular momentum
function crossing(r0, theta, first, gone, [from, to]) {
  const h = Math.PI / 1600;
  let [u, v, phi] = [1 / r0, (Math.cos(theta) * Math.sqrt(1 - 2 / r0)) / (r0 * Math.sin(theta)), 0];
  const force = (w) => 3 * w * w - w;
  const step = (s) => {
    const k1 = [v, force(u)];
    const k2 = [v + (s / 2) * k1[1], force(u + (s / 2) * k1[0])];
    const k3 = [v + (s / 2) * k2[1], force(u + (s / 2) * k2[0])];
    const k4 = [v + s * k3[1], force(u + s * k3[0])];
    return [u + (s / 6) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]), v + (s / 6) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])];
  };
  for (let k = 0; k < 3; k++) {
    const until = first + k * Math.PI;
    if (until >= gone) return null;
    while (phi < until) {
      // short steps where the ray runs straight at the hole
      const s = Math.min(h, until - phi, 0.02 / (Math.abs(v) + 1e-9));
      [u, v] = step(s);
      phi = until - phi - s < 1e-13 ? until : phi + s;
      if (u > 0.5) return null;
    }
    if (u <= 0) return null;
    if (1 / u >= from && 1 / u <= to) return [1 / u, k];
  }
  return null;
}
console.log("\nthe gas: distance, seen from   radius, GM/c², 99% of pixels within   shift, 99% within   pixels on the wrong side of an edge");
let loose = 0;
/** What the shader is told of how the gas looks. */
const look = ({ bright, tint, between }) => ({ bright, tint: tint ?? [-1, 0, 0], between });
for (const [r, tilt, to, inner = 6, roll = 0] of [[10, 1.1, 12], [40, 1.36, 12], [40, 0.4, 20], [110, 1.5, 24], [45, 1.9, 40, 12, 0.6]]) {
  const hole = unit([0.12, -0.05, 1]);
  const lens = gr.lens(r);
  const disc = discAt(discOf(r, inner, to), { tilt, roll, time: 30, hot: 5000, shifted: true });
  const wide = Math.min(1, 34 / r); // of the lab's view, so that the gas fills the picture
  const half = HALF.map((v) => v * wide);
  const [w, h] = [600, 375];
  const text = (it) => Buffer.from(Float32Array.from(it).buffer).toString("base64");
  const clumps = Array.from({ length: disc.clumps.length / 4 }, (_, k) => [...disc.clumps.subarray(4 * k, 4 * k + 4)]);
  const given = {
    edge: lens.edge, beta: [...lens.beta], hole,
    set: { gas: true, shifted: true, axis: disc.axis, zero: disc.zero, from: disc.from, to, far: r, hot: disc.hot, clumps, ...look(disc) },
    more: {
      ways: { w: gr.WAYS.columns, h: 2 * gr.WAYS.rows, parts: 1, data: text(disc.ways) },
      disc: { w: gr.WAYS.disc, h: 1, parts: 4, data: text(disc.rows) },
      heat: { w: HEAT.n, h: 1, parts: 4, data: text(heat()) },
    },
  };
  const said = spawnSync("python3", [fileURLToPath(new URL("shader_beta.py", import.meta.url))], {
    input: JSON.stringify({ vertex: VERTEX, fragment: fragment("gas"), size: [w, h], half, parts: 4, scenes: [given] }), maxBuffer: 1 << 28,
  });
  if (said.status) throw new Error(said.stderr.toString());
  const seen = new Float32Array(said.stdout.buffer.slice(said.stdout.byteOffset, said.stdout.byteOffset + said.stdout.length));
  const [offs, shifts] = [[], []];
  let [side, n] = [0, 0];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  for (let j = 1; j < h; j += 5) {
    for (let i = 1; i < w; i += 5) {
      const d = unit([((2 * (i + 0.5)) / w - 1) * half[0], ((2 * (j + 0.5)) / h - 1) * half[1], 1]);
      const sin = Math.hypot(...cross(hole, d));
      const theta = Math.atan2(sin, dot(hole, d));
      const across = cross(cross(hole, d).map((v) => v / sin), hole);
      let first = Math.atan2(dot(disc.axis, hole), dot(disc.axis, across));
      if (first <= 0) first += Math.PI;
      const known = crossing(r, theta, first, theta > lens.edge ? Math.PI - gr.beta(r, theta) : Infinity, [disc.from, to]);
      const [radius, g, , order] = seen.subarray(4 * (j * w + i), 4 * (j * w + i) + 4);
      n++;
      if (Boolean(known) !== radius > 0 || (known && known[1] !== Math.floor(order / 2))) {
        side++;
        continue;
      }
      if (!known) continue;
      offs.push(Math.abs(radius - known[0]));
      // light comes along −d: its angular momentum about the axis, over its energy
      const l = (r * sin * dot(disc.axis, cross(hole, across))) / Math.sqrt(1 - 2 / r);
      shifts.push(Math.abs((g * Math.sqrt(1 - 2 / r) * (1 - l / known[0] ** 1.5)) / Math.sqrt(1 - 3 / known[0]) - 1));
    }
  }
  const part = (list) => list.sort((a, b) => a - b)[Math.floor(0.99 * list.length)];
  const row = [part(offs), part(shifts), side / n];
  console.log(`${String(r).padStart(4)}, ${((tilt * 180) / Math.PI).toFixed(0).padStart(2)}° from above          ${row[0].toExponential(1)}                               ${row[1].toExponential(1)}             ${side} of ${n}, ${offs.length} on the gas`);
  if (!(row[0] < 6e-3 && row[1] < 1e-3 && row[2] < 2e-3)) loose++;
}
// --- gas with a thickness: the same steps along the ray, and with them the equation of transfer, the gas's own frequency from u·u = −1 above the plane, and every clump for itself and off no map
function gathers(r0, theta, edge, gone, { axis, zero, from, to, rows, clumps, high, depth: deep, between }, hole, across) {
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const third = cross(axis, zero);
  const b = (r0 * Math.sin(theta)) / Math.sqrt(1 - 2 / r0);
  const l = b * dot(axis, cross(hole, across)); // angular momentum of the light about the axis, over its energy
  const low = Math.sqrt(from / to);
  const warmth = (r) => {
    const q = ((Math.sqrt(from / r) - low) / (1 - low)) * (gr.WAYS.disc - 1);
    const i = Math.min(Math.floor(q), gr.WAYS.disc - 2);
    return Math.sqrt(Math.max(rows[4 * i] + (rows[4 * i + 4] - rows[4 * i]) * (q - i), 0));
  };
  const soft = (a, c, r) => ((u) => u * u * (3 - 2 * u))(Math.min(Math.max((r - a) / (c - a), 0), 1));
  const force = (w) => 3 * w * w - w;
  let [u, v, phi, light, warm, through] = [1 / r0, 1 / Math.tan(theta) / r0 * Math.sqrt(1 - 2 / r0), 0, 0, 0, 1];
  const end = Math.min(gone, 3 * Math.PI);
  while (phi < end && u < 0.5 && u > 0) {
    const s = Math.min(Math.PI / 1600, end - phi, 0.004 / (Math.abs(v) / u + 1e-9));
    const [k1, l1] = [v, force(u)];
    const [k2, l2] = [v + (s / 2) * l1, force(u + (s / 2) * k1)];
    const r = 1 / (u + (s / 2) * k2); // in the middle of the step
    if (r > from && r < to) {
      const at = phi + s / 2;
      const p = across.map((c, j) => Math.sin(at) * c - Math.cos(at) * hole[j]);
      const rise = dot(p, axis);
      const z = rise / high;
      if (Math.abs(z) < 3 && Math.hypot(r - r0 * Math.cos(at), r0 * Math.sin(at)) > 0.1) {
        const omega = r ** -1.5;
        const pitch = (1 - omega * l) / Math.sqrt(1 - 2 / r - (1 - rise * rise) * r * r * omega * omega);
        const dense = clumped(clumps, Math.log(r) + 0.5 * rise, Math.atan2(dot(p, third), dot(p, zero)) + 1.5 * rise, between) ** 1.5;
        const wide = to - from; // what is thinned out towards the edges is no more than a share of a narrow disc
        const much = soft(from, from + Math.min(0.35 * from, 0.4 * wide), r) * (1 - soft(to - Math.min(0.7 * to, 1.05 * wide), to, r)) ** 2 * dense * (Math.exp((-z * z) / 2) - Math.exp(-4.5));
        const depth = (((deep * much) / (2.4332069102536407 * high * r) * pitch * r * r) / b) * s;
        const t = warmth(r) / (pitch * Math.sqrt(1 - 2 / r0));
        const given = through * (1 - Math.exp(-depth)) * t ** 4;
        [light, warm, through] = [light + given, warm + given * t, through * Math.exp(-depth)];
      }
    }
    const [k3, l3] = [v + (s / 2) * l2, force(u + (s / 2) * k2)];
    const [k4, l4] = [v + s * l3, force(u + s * k3)];
    [u, v] = [u + (s / 6) * (k1 + 2 * k2 + 2 * k3 + k4), v + (s / 6) * (l1 + 2 * l2 + 2 * l3 + l4)];
    phi += s;
  }
  return [light, warm, through];
}
console.log("\nthe gas with a thickness, of the pixels on it half and 99% within");
console.log("distance, seen from, height    the card: light, through                  the processor, 8 times as many samples: light, through");
// the last three are as somebody may set them: a wide and dense ring that leans, a narrow and smooth one from below, and faint gas with clumps that stand out
for (const [r, tilt, to, high, inner = 6, roll = 0, set = {}] of [[9, 1.45, 18, 0.15], [30, 1.36, 18, 0.15], [30, 0.5, 18, 0.35], [110, 1.5, 24, 0.05], [45, 1.31, 32, 0.08, 10, 0.44, { depth: 5 }], [30, 1.9, 13, 0.2, 10, 0, { clumpy: 0 }], [60, 1.4, 40, 0.25, 6, -2, { depth: 0.2, clumpy: 2 }]]) {
  const hole = unit([0.12, -0.05, 1]);
  const lens = gr.lens(r);
  const disc = thick(discAt(discOf(r, inner, to), { tilt, roll, time: 30, hot: 5000, shifted: true, ...set }), high);
  const half = HALF.map((v) => v * Math.min(1, 34 / r));
  const [w, h] = [300, 188];
  const text = (it) => Buffer.from(Float32Array.from(it).buffer).toString("base64");
  const clumps = Array.from({ length: disc.clumps.length / 4 }, (_, k) => [...disc.clumps.subarray(4 * k, 4 * k + 4)]);
  const given = {
    edge: lens.edge, beta: [...lens.beta], hole,
    set: { gas: true, shifted: true, axis: disc.axis, zero: disc.zero, from: disc.from, to, far: r, hot: disc.hot, clumps, high, deep: disc.depth, ...look(disc) },
    more: {
      ways: { w: gr.WAYS.columns, h: 2 * gr.WAYS.rows, parts: 1, data: text(disc.ways) },
      disc: { w: gr.WAYS.disc, h: 1, parts: 4, data: text(disc.rows) },
      heat: { w: HEAT.n, h: 1, parts: 4, data: text(heat()) },
      fields: { ...MAP, parts: 1, data: text(disc.map), soft: true, round: true },
      stops: { w: 2 * gr.WAYS.rows, h: 1, parts: 4, data: text(disc.stops) },
      along: { w: gr.WAYS.columns, h: 2 * gr.WAYS.rows, parts: 1, data: text(disc.ways), soft: true },
      about: { w: gr.WAYS.disc, h: 1, parts: 4, data: text(disc.rows), soft: true },
    },
  };
  const drawn = (size, half, hole) => {
    const said = spawnSync("python3", [fileURLToPath(new URL("shader_beta.py", import.meta.url))], {
      input: JSON.stringify({ vertex: VERTEX, fragment: fragment("gas"), size, half, parts: 4, scenes: [{ ...given, hole }] }), maxBuffer: 1 << 28,
    });
    if (said.status) throw new Error(said.stderr.toString());
    return new Float32Array(said.stdout.buffer.slice(said.stdout.byteOffset, said.stdout.byteOffset + said.stdout.length));
  };
  const seen = drawn([w, h], half, hole);
  // straight at the hole nothing turns, and the pixel there is as those round it
  const nine = drawn([3, 3], [0.003, 0.003], [0, 0, 1]);
  for (const k of [0, 2]) {
    const round = [1, 3, 5, 7].reduce((sum, q) => sum + nine[4 * q + k] / 4, 0);
    if (!(Math.abs(nine[16 + k] - round) < 0.01)) {
      console.error(`straight at the hole the card has ${nine[16 + k]}, and ${round} round it`);
      loose++;
    }
  }
  const by = gathering(disc, { hole, edge: lens.edge, straight: false }, 8);
  const lists = [[], [], [], []];
  for (let j = 1; j < h; j += 5) {
    for (let i = 1; i < w; i += 5) {
      const d = unit([((2 * (i + 0.5)) / w - 1) * half[0], ((2 * (j + 0.5)) / h - 1) * half[1], 1]);
      const sin = Math.hypot(...cross(hole, d));
      const theta = Math.atan2(sin, hole[0] * d[0] + hole[1] * d[1] + hole[2] * d[2]);
      const across = cross(cross(hole, d).map((v) => v / sin), hole);
      const gone = theta > lens.edge ? Math.PI - gr.beta(r, theta) : 100;
      const known = gathers(r, theta, lens.edge, gone, disc, hole, across);
      if (known[2] > 0.999) continue;
      const mine = by(d, across, theta, gone) ?? [0, 0, 1];
      const card = seen.subarray(4 * (j * w + i), 4 * (j * w + i) + 3);
      [card[0] - known[0], card[2] - known[2], mine[0] - known[0], mine[2] - known[2]].forEach((v, k) => lists[k].push(Math.abs(v)));
    }
  }
  const row = lists.map((list) => [0.5, 0.99].map((s) => list.sort((a, b) => a - b)[Math.floor(s * list.length)]));
  const say = (k) => row[k].map((v) => v.toExponential(1)).join(" ");
  console.log(`${String(r).padStart(4)}, ${((tilt * 180) / Math.PI).toFixed(0).padStart(2)}° from above, ${high.toFixed(2)}   ${say(0)}  ${say(1)}      ${say(2)}  ${say(3)}   of ${lists[0].length}`);
  if (!row.every(([half, most], k) => half < [0.004, 0.002][k >> 1] && most < [0.04, 0.01][k >> 1])) loose++;
}
if (loose) {
  console.error("the gas is off by more than docs/labs.md says");
  process.exitCode = 1;
}
if (!(worst < 0.033 && wrong <= 4)) {
  console.error("the shader is off by more than docs/labs.md says");
  process.exitCode = 1;
}
