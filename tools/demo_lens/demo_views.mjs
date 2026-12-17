// The first-person demo's own lens code (src/lens.js), run on the grid that crates/grkit-match/examples/
// demo_views.rs solves exactly, so tools/demo_lens/compare.py can set the two side by side.
//
//   node tools/demo_lens/demo_views.mjs <demo checkout> [out dir, default docs/demo-lensing]
//
// The demo eye is at the origin and the star at L = (D, 0, 0); a ray leaves at angle θ from the star's direction.
// What the demo reads for it:
//   born   lensBorn, the closed form the remap and the star sprites use by default (?lensSteps=0)
//   march  lensMarch with 32 and 256 steps (?lensSteps=N; the URL caps N at 256)
//   trace  the demo's RK4 reference through the patch index, which should equal the patch solved exactly
// Bends are signed: positive turns the ray towards the star. Hit (the ray ends on the star) is NaN.
// Near field: the direction in which the demo's near-field march (nearPoint, the remap's lensNear) shows a point
// source at (ρ_s, Δφ) round the star, Δφ measured at the star from the eye; solved for the ray whose bent path passes
// through the source. And the Einstein ring and dark-disc edge the demo draws.

import { writeFileSync, mkdirSync } from 'node:fs';
import { pathToFileURL } from 'node:url';
import { join, resolve } from 'node:path';

const [demoDir, outDir = 'docs/demo-lensing'] = process.argv.slice(2);
if (!demoDir) { console.error('usage: node demo_views.mjs <demo checkout> [out dir]'); process.exit(2); }
const lens = await import(pathToFileURL(resolve(demoDir, 'src/lens.js')).href);
const { LENS_SETS, lensBorn, lensMarch, trace, nearPoint, nearStop, imageAngle, rMin } = lens;
mkdirSync(outDir, { recursive: true });

const fmt = (x) => (Number.isFinite(x) ? x.toExponential(16) : 'NaN');
const viewpoints = (R) => [1.25 * R, 2 * R, 40, 160, 1000, 10000];

// bend from a returned sky direction: the angle from d to dir, positive towards the star (+x side from d)
function signedBend(d, res) {
  if (res.hit) return NaN;
  const cross = d[0] * res.dir[1] - d[1] * res.dir[0];   // z of d × dir; d is on the +y side of the star's line
  const ang = Math.atan2(Math.abs(cross), d[0] * res.dir[0] + d[1] * res.dir[1]);
  return cross < 0 ? ang : -ang;
}

let sky = 'set,D,theta_deg,born,march32,march256,trace\n';
let near = 'set,D,rho_s,dphi_deg,demo_theta\n';
let ring = 'set,D,demo_ring,demo_disc\n';
for (const name of ['A', 'B', 'C']) {
  const { rg, R } = LENS_SETS[name];
  for (const D of viewpoints(R)) {
    const L = [D, 0, 0];
    for (let k = 1; k < 360; k++) {
      const th = (0.5 * k * Math.PI) / 180;
      const d = [Math.cos(th), Math.sin(th), 0];
      const born = signedBend(d, lensBorn(d, L, rg, R));
      const m32 = signedBend(d, lensMarch(d, L, rg, R, 32));
      const m256 = signedBend(d, lensMarch(d, L, rg, R, 256));
      const tr = signedBend(d, trace(d, L, rg, R, { h: 0.004, far: 40 * Math.max(D, 100) }));
      sky += `${name},${D},${0.5 * k},${fmt(born)},${fmt(m32)},${fmt(m256)},${fmt(tr)}\n`;
    }
    // Einstein ring: the image of a source straight behind (beta = 0), k = 2 r_g / D; dark disc: rMin(b) < R
    const ringTheta = imageAngle(0, (2 * rg) / D, 40);
    const disc = Math.asin(Math.min(1, (R + 2 * rg) / (D + 2 * rg)));
    ring += `${name},${D},${fmt(ringTheta)},${fmt(disc)}\n`;

    for (const rhoS of [1.5 * R, 3 * R, 40]) {
      for (const dphiDeg of [60, 120, 150, 165, 175]) {
        // the star at L; the eye seen from the star is along -x, so the source is at angle dphi from -x
        const dp = (dphiDeg * Math.PI) / 180;
        const S = [D - rhoS * Math.cos(dp), rhoS * Math.sin(dp), 0];
        near += `${name},${D},${rhoS},${dphiDeg},${fmt(nearTheta(S, L, rg, R))}\n`;
      }
    }
  }
}
writeFileSync(join(outDir, 'demo_sky.csv'), sky);
writeFileSync(join(outDir, 'demo_near.csv'), near);
writeFileSync(join(outDir, 'demo_ring.csv'), ring);
console.log(`wrote ${outDir}/demo_sky.csv, demo_near.csv, demo_ring.csv`);

// The angle from the star's direction of the ray whose near-field path (nearPoint) passes through S, by Newton on
// (θ, s) from the straight line; NaN if that ray stops on the star first or Newton does not converge.
function nearTheta(S, L, rg, R) {
  let th = Math.atan2(S[1], S[0]), s = Math.hypot(S[0], S[1]);
  const at = (t, ss) => nearPoint([Math.cos(t), Math.sin(t), 0], L, rg, ss);
  for (let i = 0; i < 60; i++) {
    const p = at(th, s), f0 = p[0] - S[0], f1 = p[1] - S[1];
    if (Math.hypot(f0, f1) < 1e-12 * Math.max(1, s)) break;
    const et = 1e-7, es = 1e-7 * Math.max(1, s);
    const pt = at(th + et, s), ps = at(th, s + es);
    const a = (pt[0] - p[0]) / et, b = (ps[0] - p[0]) / es, c = (pt[1] - p[1]) / et, e = (ps[1] - p[1]) / es;
    const det = a * e - b * c;
    th -= (e * f0 - b * f1) / det; s -= (-c * f0 + a * f1) / det;
  }
  const p = at(th, s);
  if (Math.hypot(p[0] - S[0], p[1] - S[1]) > 1e-9 * Math.max(1, s)) return NaN;
  const d = [Math.cos(th), Math.sin(th), 0];
  if (s > nearStop(d, L, rg, R)) return NaN;   // the bent ray meets the star before the source
  return th;
}
void rMin;
