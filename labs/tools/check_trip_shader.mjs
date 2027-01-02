// How far the warp trip's shader is from GRKit. The very shader of the lab, told to give out what a ray ends on instead of a colour, is run without a
// browser, and each pixel is compared with GRKit's own ray in double precision and steps four times finer.
//     labs/tools/build_wasm.sh && node labs/tools/check_trip_shader.mjs [1/3]      needs Python with moderngl and numpy, and EGL: Mesa's software renderer will do.
//     1/3 takes the first of three parts, which can run side by side

import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import * as gr from "../kit/gr.js";
import { VERTEX } from "../parts/lens-view.js";
import { stock } from "../parts/card.js";
import { FINE, fragment, uniforms } from "../parts/trip-view.js";

await gr.load();
const [W, H] = [240, 135];
const trips = [{ v: 2, length: 16, natario: false }, { v: 0.8, length: 16, natario: false }, { v: 4, length: 24, natario: false }, { v: 2, length: 16, natario: true }];
const cases = trips.flatMap((trip) => gr.VIEWS.flatMap((view) => [0.4, 0.9, 1.5].map((s) => ({ ...trip, view, t: s * (trip.length / trip.v + 2) }))));
// and other fields of view, with the other ways to paint
for (const [wide, shift, grid] of [[30, "hue", "fine"], [60, "map", "off"], [140, "off", "fine"]]) cases.push(...gr.VIEWS.map((view, k) => ({ ...trips[k === 3 ? 1 : 0], view, t: [12, 11, 5, 9, 15, 6][k], wide, shift, grid })));
const [part, parts] = (process.argv[2] ?? "1/1").split("/").map(Number);
cases.push(...cases.splice(0).filter((_, k) => k % parts === part - 1));
const scenes = cases.map((c) => {
  const { wide, set } = uniforms(c);
  return { ...set, half_: [wide, (wide * H) / W], corner: [0, 0], size: [W, H] };
});
const textures = Object.fromEntries(Object.entries(stock()).map(([name, { w, h, parts, data }]) => [name, { w, h, parts, data: Buffer.from(data.buffer).toString("base64") }]));
const said = spawnSync("python3", [fileURLToPath(new URL("shader_trip.py", import.meta.url))], {
  input: JSON.stringify({ vertex: VERTEX, ends: fragment(1), ways: fragment(2), paint: fragment(), size: [W, H], scenes, stock: textures }), maxBuffer: 1 << 28,
});
if (said.status) throw new Error(said.stderr.toString());
console.error(said.stderr.toString().trim());
const all = new Float32Array(said.stdout.buffer.slice(said.stdout.byteOffset, said.stdout.byteOffset + said.stdout.length));

const share = (list, s) => (list.length ? list.sort((a, b) => a - b)[Math.min(Math.floor(s * list.length), list.length - 1)] : 0);
console.log("v    flow        view         other end   99% of pixels within: direction, rad   time, s   frequency   colour, of 255   field of view");
let bad = 0;
const most = { other: 0, turn: 0, left: 0, g: 0, paint: 0 };
cases.forEach((c, k) => {
  const own = gr.hits({ ...c, w: W, h: H, fine: 4 * FINE });
  const { pixels } = gr.look({ ...c, w: W, h: H, fine: 4 * FINE });
  const [turns, lefts, gs, paints] = [[], [], [], []];
  let other = 0;
  for (let j = 0; j < H; j++) {
    for (let i = 0; i < W; i++) {
      const a = 6 * (j * W + i);
      const b = 9 * (k * W * H + (H - 1 - j) * W + i); // from the bottom row up
      const [what, left, g] = [all[b], all[b + 1], all[b + 2]];
      const dim = (g_, w) => (w === 0 || g_ < 1e-3 ? 0 : w); // the lab paints it black
      const [mine, its] = [dim(own[a + 2], own[a]), dim(g, what)];
      if (mine !== its) {
        other++;
        continue;
      }
      const q = 4 * (j * W + i);
      paints.push(Math.max(...[0, 1, 2].map((m) => Math.abs(255 * all[b + 6 + m] - pixels[q + m]))));
      if (!mine) continue;
      turns.push(Math.hypot(...[3, 4, 5].map((m) => own[a + m] - all[b + m])));
      if (mine > 1) lefts.push(Math.abs(own[a + 1] - left));
      gs.push(Math.abs(g / own[a + 2] - 1));
    }
  }
  const row = { other: other / (W * H), turn: share(turns, 0.99), left: share(lefts, 0.99), g: share(gs, 0.99), paint: share(paints, 0.99) };
  for (const m of Object.keys(most)) most[m] = Math.max(most[m], row[m]);
  if (row.other > 0.004 || row.turn > 0.01 || row.left > 0.02 || row.g > 0.01 || row.paint > 12) bad++;
  console.log(`${String(c.v).padEnd(4)} ${(c.natario ? "natario" : "alcubierre").padEnd(11)} ${c.view.padEnd(11)} t = ${c.t.toFixed(1).padStart(4)}  ${(100 * row.other).toFixed(2)}%   ${row.turn.toExponential(1)}   ${row.left.toExponential(1)}   ${row.g.toExponential(1)}   ${row.paint.toFixed(1)}   ${c.wide ? `${c.wide} ${c.shift}` : 90}`);
});
console.log(`worst: ${(100 * most.other).toFixed(2)}% on another end, ${most.turn.toExponential(1)} rad, ${most.left.toExponential(1)} s, ${most.g.toExponential(1)} in frequency, ${most.paint.toFixed(1)} of 255 in colour`);
if (bad) {
  console.error(`${bad} views are off by more than docs/labs.md says`);
  process.exitCode = 1;
}
