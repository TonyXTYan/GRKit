// The rays of gr.mjs, which has its own quadrature, against GRKit's closed form, as the labs' module has it. The light that an eye at 45 GM/c² sees at the angle θ
// has b = r sin θ/√(1 − 2/r) and passes each radius r at an angle φ from the eye that gr.path() gives. The table of gr.mjs for an emitter at r has to give b back from φ.
// Needs labs/grkit.wasm: labs/tools/build_wasm.sh. Run: node labs/stellar/gr/grkit.test.mjs
import assert from "node:assert/strict";
import * as gr from "../../kit/gr.js";
import { makeRayTable } from "./gr.mjs";

await gr.load();
const EYE = 45;
let worst = 0, direct = 0, round = 0;
for (const b of [1, 3, 4.5, 5.15, 5.25, 5.6, 6.4, 7.5, 9]) {
  const theta = Math.asin(b * Math.sqrt(1 - 2 / EYE) / EYE);
  let before = 0;
  const path = gr.path(EYE, theta, 12, 60);
  for (let i = 0; i < path.length; i += 2) {
    const [along, across] = [path[i], path[i + 1]];
    const r = Math.hypot(along, across);
    let phi = Math.atan2(across, -along); // from the eye, and on over π behind the hole
    while (phi < before - 1e-9) phi += 2 * Math.PI;
    before = phi;
    if (!(r > 6.2 && r < 11) || phi > 2 * Math.PI) continue;
    const it = makeRayTable(r).sample(phi);
    worst = Math.max(worst, Math.abs(it.b - b));
    if (phi > Math.PI / 2) round++; else direct++; // an emitter on the far side of the hole, or on the near one
  }
}
assert.ok(direct > 20 && round > 10, `${direct} places before the hole and ${round} beyond it`);
assert.ok(worst < 1e-3, `b is off by ${worst}`);
console.log({ beforeTheHole: direct, beyondTheHole: round, worstImpactParameter: worst });
