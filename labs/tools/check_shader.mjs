// How far the lens's shader is from GRKit's closed form. A graphics card works in single precision, so its answer is a claim to be measured: the very
// shader of the lab, told to give out the angle β instead of a colour, is run without a browser and each pixel is compared with GRKit in double.
//     labs/tools/build_wasm.sh && node labs/tools/check_shader.mjs      needs Python with moderngl and numpy, and EGL: Mesa's software renderer will do

import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import * as gr from "../kit/gr.js";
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
if (!(worst < 0.033 && wrong <= 4)) {
  console.error("the shader is off by more than docs/labs.md says");
  process.exitCode = 1;
}
