// From the light of a hot body to what a screen shows: GRKit's table of black bodies (gr.blackbody in kit/gr.js), as a texture and as GLSL, and the same for the processor.

import * as gr from "../kit/gr.js";

export const HEAT = { from: 100, to: 1e6, n: 1024 }; // K, for the table of blackbodies
/** GLSL for the table, from a sampler `heat`. */
export const BLACK = `/* linear sRGB over its luminance, and ln of that */
vec4 black(float t) {
  float u = clamp(log(t / ${HEAT.from.toFixed(1)}) / ${Math.log(HEAT.to / HEAT.from)}, 0., 1.) * ${(HEAT.n - 1).toFixed(1)};
  int i = min(int(u), ${HEAT.n - 2});
  return mix(texelFetch(heat, ivec2(i, 0), 0), texelFetch(heat, ivec2(i + 1, 0), 0), u - float(i));
}
`;
/** GLSL from light to what a screen shows. */
export const TONE = `vec3 tone(vec3 c) {
  float y = max(dot(c, vec3(.2126, .7152, .0722)), 1e-9), light = log(1. + 6. * y) / log(361.);
  vec3 q = max(c / y * light, 0.);
  float top = max(q.r, max(q.g, q.b)), full = min(light, 1.);
  if (top > 1.) q = clamp(full + (q - full) * clamp((full - 1.) / (full - top - 1e-6), 0., 1.), 0., 1.);
  return mix(12.92 * q, 1.055 * pow(max(q, 1e-9), vec3(1. / 2.4)) - .055, step(.0031308, q));
}
`;
let table = null;
/** The table itself, four numbers a row. */
export const heat = () => (table ??= Float32Array.from(gr.blackbody(HEAT.from, HEAT.to, HEAT.n)));

/** BLACK for the processor. */
export function black(t) {
  const all = heat();
  const u = Math.min(Math.max(Math.log(t / HEAT.from) / Math.log(HEAT.to / HEAT.from), 0), 1) * (HEAT.n - 1);
  const i = Math.min(Math.floor(u), HEAT.n - 2);
  return [0, 1, 2, 3].map((k) => all[4 * i + k] + (all[4 * i + 4 + k] - all[4 * i + k]) * (u - i));
}
/** A channel from 0 to 1 as a screen takes it. */
export const screen = (v) => (v < 0.0031308 ? 12.92 * v : 1.055 * v ** (1 / 2.4) - 0.055);
