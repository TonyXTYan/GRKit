// How far the lens's shader is from GRKit's closed form. A graphics card works in single precision, so its answer is a claim to be measured: the very
// shader of the lab, told to give out the angle β instead of a colour, is run without a browser and each pixel is compared with GRKit in double.
// Told to give out what a ray meets of the gas, it is compared with light that is followed here, step by step, on no table at all.
//     labs/tools/build_wasm.sh && node labs/tools/check_shader.mjs      needs Python with moderngl and numpy, and EGL: Mesa's software renderer will do

import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import * as gr from "../kit/gr.js";
import { discAt, discOf } from "../parts/gas.js";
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
for (const [r, tilt, to] of [[10, 1.1, 12], [40, 1.36, 12], [40, 0.4, 20], [110, 1.5, 24]]) {
  const hole = unit([0.12, -0.05, 1]);
  const lens = gr.lens(r);
  const disc = discAt(discOf(r, to), { tilt, time: 30, hot: 5000, shifted: true, raised: lens.raised });
  const wide = Math.min(1, 34 / r); // of the lab's view, so that the gas fills the picture
  const half = HALF.map((v) => v * wide);
  const [w, h] = [600, 375];
  const text = (it) => Buffer.from(Float32Array.from(it).buffer).toString("base64");
  const clumps = Array.from({ length: disc.clumps.length / 4 }, (_, k) => [...disc.clumps.subarray(4 * k, 4 * k + 4)]);
  const given = {
    edge: lens.edge, beta: [...lens.beta], hole,
    set: { gas: true, shifted: true, axis: disc.axis, zero: disc.zero, from: disc.from, to, far: r, reach: disc.reach, hot: disc.hot, clumps },
    more: {
      ways: { w: gr.WAYS.columns, h: 2 * gr.WAYS.rows, parts: 1, data: text(disc.ways) },
      disc: { w: gr.WAYS.disc, h: 1, parts: 3, data: text(disc.rows) },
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
if (loose) {
  console.error("the gas is off by more than docs/labs.md says");
  process.exitCode = 1;
}
if (!(worst < 0.033 && wrong <= 4)) {
  console.error("the shader is off by more than docs/labs.md says");
  process.exitCode = 1;
}
