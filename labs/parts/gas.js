// Gas round the holes of two labs, for a graphics card and for the processor. Where it is, how hot, how fast it goes round and how its light is shifted come from
// GRKit: crates/grkit-web/src/gas.rs, lens.rs and, for two holes, crates/grkit-methods/src/gas.rs. In here tables are read and colours are mixed.
// labs/tools/check_shader.mjs and the two checks of the merger hold what the card makes of it against GRKit in double precision.

import * as gr from "../kit/gr.js";
import { BLACK, black, screen } from "./light.js";
import { cross } from "./sky.js";

// The brightness is that of light of all colours together, which goes as (g T)⁴, and the colour that of a black body of g T. By the light that an eye sees alone
// the cooler gas would be left black: a black body half as hot is a sixteenth as bright in all, but less than a hundredth to the eye at 5000 K.
export const BRIGHT = 1.6; // of the hottest gas, unless another one is chosen: what a screen shows of it is 1 − e^(−BRIGHT), as in GRKit's own pictures of discs
export const HOT = [1000, 40000]; // K, from where to where its temperature can be set
export const CLOSE = 0.1; // GM/c²: nearer to the eye gas does not count, for an eye in the very plane of it. The same as in gas.rs of grkit-methods
const { CLUMPS, WIDTH, SHORT, LEAN, BASE, DEPTH } = gr.GAS;
const float = (v) => (Number.isInteger(v) ? v.toFixed(1) : String(v));

/** Colours that the gas can be given instead of that of its temperature: as a screen has them, and as light, linear red, green and blue over what they come to for the eye, as a black body's are in light.js. */
export const COLOURS = { red: "#ff3b24", orange: "#ff8a1f", gold: "#ffc93d", green: "#3ddc6e", teal: "#25d3c8", blue: "#3f8cff", violet: "#a15cff", pink: "#ff5fa8", white: "#ffffff" };
export function tintOf(name) {
  if (!COLOURS[name]) return null;
  const c = [1, 3, 5].map((k) => parseInt(COLOURS[name].slice(k, k + 2), 16) / 255).map((v) => (v < 0.04045 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4));
  const y = 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2];
  return c.map((v) => v / y);
}
/** What can be chosen of how gas looks, for both labs. */
export const LOOK = { bright: BRIGHT, tint: null, depth: DEPTH, clumpy: 1 };
/** GLSL: the colour of gas that is seen as hot as t, over its brightness. It needs BLACK, and tint.r below 0 for a black body's. */
export const SHINES = `uniform float bright;
uniform vec3 tint;
vec3 shines(float t) { return tint.r < 0. ? max(black(t).rgb, 0.) : tint; }
`;
/** The same for the processor. */
export const shines = (t, tint) => tint ?? black(t).slice(0, 3).map((v) => Math.max(v, 0));

/** GLSL: how bright the clumps from number `first` on make the gas at ln r, φ, a time s after that for which their azimuths are given. */
export const CLUMPED = `uniform float between;
float clumped(int first, float l, float phi, float s) {
  float sum = between;
  for (int k = first; k < first + ${CLUMPS}; k++) {
    vec4 c = clumps[k];
    float d = l - c.x;
    if (abs(d) < ${float(3 * WIDTH)}) sum += c.w * exp(${float(SHORT)} * (cos(phi - c.y - c.z * s + ${float(LEAN)} * d) - 1.) - d * d * ${float(1 / WIDTH ** 2)});
  }
  return sum;
}
`;
/** GLSL: the light of gas whose temperature, squared and over that of the hottest, is warm, as a screen shows it. It needs SHINES. */
export const GLOW = `vec3 gasLight(float warm, float g, float clump) {
  float t = hot * sqrt(max(warm, 0.)) * (shifted ? g : 1.);
  if (t < 100.) return vec3(0.);
  float all = shifted ? warm * g * g : warm;
  vec3 c = 1. - exp(-bright * clump * all * all * shines(t));
  return mix(12.92 * c, 1.055 * pow(max(c, 1e-9), vec3(1. / 2.4)) - .055, step(.0031308, c));
}
`;
/** GLOW for the processor. */
export function gasLight(warm, g, clump, { hot, shifted, bright, tint }) {
  const t = hot * Math.sqrt(Math.max(warm, 0)) * (shifted ? g : 1);
  if (t < 100) return [0, 0, 0];
  const seen = shines(t, tint);
  const k = bright * clump * (shifted ? warm * g * g : warm) ** 2;
  return [0, 1, 2].map((m) => screen(1 - Math.exp(-k * seen[m])));
}
/** CLUMPED for the processor, all clumps being those of one disc, with `base` between them. */
export function clumped(all, l, phi, base = BASE) {
  let sum = base;
  for (let k = 0; k < all.length; k += 4) {
    const d = l - all[k];
    if (Math.abs(d) < 3 * WIDTH) sum += all[k + 3] * Math.exp(SHORT * (Math.cos(phi - all[k + 1] + LEAN * d) - 1) - (d / WIDTH) ** 2);
  }
  return sum;
}

// --- the disc of the lens ---------------------------------------------------------------------------------------------------------
const [N, M] = [gr.WAYS.rows, gr.WAYS.columns];
const ROUND = 3 * Math.PI;
/** GLSL for the lens: what a ray shows of the disc. It needs the uniforms of `discUniforms`, and `hole`, `edge`, `straight` of the lens. */
export const DISC = `uniform bool gas, shifted;
uniform vec3 axis, zero;      // the disc's, and from where its azimuths count
uniform float from, to, far, hot; // both edges, and the eye's distance
uniform sampler2D ways, disc, heat;
uniform vec4 clumps[${CLUMPS}];
${BLACK}${SHINES}${GLOW}${CLUMPED}
/* the row of the table for the ray seen at θ, and 1/r on it when it has turned by φ about the hole */
struct Way { int row; float part, s, theta; };
Way wayOf(float theta, float s) {
  bool within = theta < edge;
  float row = within ? log((edge - theta) / edge) * ${float((N - 1) / gr.WAYS.deep)} : ${float(2 * N - 1)} - log((theta - edge) / (PI - edge)) * ${float((N - 1) / gr.WAYS.deep)};
  row = within ? clamp(row, 0., ${float(N - 1)}) : clamp(row, ${float(N)}, ${float(2 * N - 1)});
  int i = min(int(row), within ? ${N - 2} : ${2 * N - 2});
  return Way(i, row - float(i), s, theta);
}
float way(Way w, float phi) {
  if (straight) return sin(phi + w.theta) / (far * w.s);
  float column = phi * ${float((M - 1) / ROUND)};
  int j = min(int(column), ${M - 2});
  vec4 v = vec4(texelFetch(ways, ivec2(j, w.row), 0).r, texelFetch(ways, ivec2(j + 1, w.row), 0).r, texelFetch(ways, ivec2(j, w.row + 1), 0).r, texelFetch(ways, ivec2(j + 1, w.row + 1), 0).r);
  vec2 both = mix(v.xz, v.yw, column - float(j));
  return mix(both.x, both.y, w.part) / w.s;
}
/* radius, shift and azimuth of the gas that a ray shows, and its squared temperature with twice the order on top, or zeros; gone is by how much it turns before it is away */
vec4 meets(vec3 d, vec3 across, float theta, float gone) {
  float s = sin(theta), up = dot(axis, hole), side = dot(axis, across);
  vec3 at = vec3(0.);
  float r = 0., order = 0.;
  if (straight) {
    float t = far * up / dot(axis, d);
    vec3 p = t * d - far * hole;
    r = length(p);
    at = p / r;
    // behind the ball that the horizon would be
    if (!(t > ${float(CLOSE)}) || (theta < edge && t > far * cos(theta) - sqrt(max(4. - far * far * s * s, 0.)))) r = 0.;
  } else {
    float first = atan(up, side);
    if (first <= 0.) first += PI;
    Way w = wayOf(theta, s);
    for (int k = 0; k < 3; k++) {
      float phi = first + float(k) * PI;
      if (phi >= min(gone, ${float(ROUND)})) break;
      float u = way(w, phi);
      if (u <= 0. || u > .45) break;
      if (u * to >= 1. && u * from <= 1. && length(vec2(1. / u - far * cos(phi), far * sin(phi))) > ${float(CLOSE)}) {
        r = 1. / u;
        at = sin(phi) * across - cos(phi) * hole;
        order = float(k);
        break;
      }
    }
  }
  if (r < from || r > to) return vec4(0.);
  float low = sqrt(from / to), q = (sqrt(from / r) - low) / (1. - low) * ${float(gr.WAYS.disc - 1)};
  int i = clamp(int(q), 0, ${gr.WAYS.disc - 2});
  vec3 it = mix(texelFetch(disc, ivec2(i, 0), 0), texelFetch(disc, ivec2(i + 1, 0), 0), q - float(i)).xyz;
  float g = 1. / (it.y - it.z * s * dot(axis, cross(hole, across))); // both parts from GRKit
  return vec4(r, g, atan(dot(at, cross(axis, zero)), dot(at, zero)), it.x + 2. * order);
}
`;
/** What the lens's disc is, for an eye at `r` and a disc from `inner` out to `to`: kept by who asks, because the table takes some milliseconds. */
export const discOf = (r, inner, to, have) => ({
  r, inner, to,
  ways: have?.r === r ? have.ways : gr.lensWays(r),
  ...(have?.r === r && have.inner === inner && have.to === to ? { from: have.from, rows: have.rows, clumps: have.clumps } : gr.lensGas(r, inner, to)),
});
/** The same at a moment, in the lens's picture: `tilt` is the angle between its axis and the way to an eye that looks straight at it, by `roll` it is then turned in the picture, to the left where that is more than 0, and `time` is in GM/c³.
 *  The rest is how it looks, LOOK where nothing is said. */
export function discAt(disc, { tilt, roll = 0, time, hot, shifted, ...look }) {
  const all = { ...LOOK, ...look };
  const clumps = Float32Array.from(disc.clumps, (v, k) => (k % 4 === 1 ? (v + disc.clumps[k + 1] * time) % (2 * Math.PI) : k % 4 === 3 ? v * all.clumpy : v));
  const [s, c] = [Math.sin(roll), Math.cos(roll)];
  return { ...disc, clumps, axis: [s * Math.sin(tilt), -c * Math.sin(tilt), Math.cos(tilt)], zero: [c, s, 0], hot, shifted, ...all, between: gr.between(all.clumpy) };
}
const DEEP = gr.WAYS.deep;
/** For the processor what `wayOf` is for the card: the row of the table for a ray seen at θ, and how far from there to the next. */
export function rowOf(theta, edge) {
  const within = theta < edge;
  const row = within
    ? Math.min(Math.max((Math.log((edge - theta) / edge) * (N - 1)) / DEEP, 0), N - 1)
    : Math.min(Math.max(2 * N - 1 - (Math.log((theta - edge) / (Math.PI - edge)) * (N - 1)) / DEEP, N), 2 * N - 1);
  const i = Math.min(Math.floor(row), within ? N - 2 : 2 * N - 2);
  return [i, row - i];
}
/** Of the ray of row `i` itself, or from there on by `v` to the next, seen at θ: 1/r as a function of how far it has turned about the hole. */
export function wayOfRow(ways, i, v, theta) {
  const s = Math.sin(theta);
  return (phi) => {
    const column = (phi * (M - 1)) / ROUND;
    const j = Math.min(Math.floor(column), M - 2);
    const [u, a] = [column - j, i * M + j];
    const here = ways[a] * (1 - u) + ways[a + 1] * u;
    return (v ? here * (1 - v) + (ways[a + M] * (1 - u) + ways[a + M + 1] * u) * v : here) / s;
  };
}
/** What `way` is for the card, for any θ. */
export const wayIn = ({ ways, r: far }, { edge, straight }) => (theta) =>
  straight ? (phi) => Math.sin(phi + theta) / (far * Math.sin(theta)) : wayOfRow(ways, ...rowOf(theta, edge), theta);
/**
 * For the processor what `meets` is for the card: `(d, across, theta, gone)` to `[r, g, clumps, temperature², order]`, or null. `hole`, `edge` and `straight` are the scene's.
 */
export function meeting(disc, { hole, edge, straight }) {
  const { axis, zero, from, to, r: far, rows, clumps, between } = disc;
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const up = dot(axis, hole);
  const third = cross(axis, zero);
  const way = wayIn(disc, { edge, straight });
  return (d, across, theta, gone) => {
    const s = Math.sin(theta);
    let [r, at, order] = [0, null, 0];
    if (straight) {
      const t = (far * up) / dot(axis, d);
      const p = d.map((v, k) => t * v - far * hole[k]);
      r = Math.hypot(...p);
      at = p;
      if (!(t > CLOSE) || (theta < edge && t > far * Math.cos(theta) - Math.sqrt(Math.max(4 - (far * s) ** 2, 0)))) return null;
    } else {
      const along = way(theta);
      let first = Math.atan2(up, dot(axis, across));
      if (first <= 0) first += Math.PI;
      for (let k = 0; k < 3; k++) {
        const phi = first + k * Math.PI;
        if (phi >= Math.min(gone, ROUND)) break;
        const u = along(phi);
        if (!(u > 0 && u <= 0.45)) break;
        if (u * to >= 1 && u * from <= 1 && Math.hypot(1 / u - far * Math.cos(phi), far * Math.sin(phi)) > CLOSE) {
          r = 1 / u;
          at = across.map((v, m) => Math.sin(phi) * v - Math.cos(phi) * hole[m]);
          order = k;
          break;
        }
      }
    }
    if (!(r >= from && r <= to)) return null;
    const low = Math.sqrt(from / to);
    const q = ((Math.sqrt(from / r) - low) / (1 - low)) * (gr.WAYS.disc - 1);
    const i = Math.min(Math.max(Math.floor(q), 0), gr.WAYS.disc - 2);
    const of = (k) => rows[4 * i + k] + (rows[4 * i + 4 + k] - rows[4 * i + k]) * (q - i);
    const g = 1 / (of(1) - of(2) * s * dot(axis, cross(hole, across))); // both parts from GRKit
    return [r, g, clumped(clumps, Math.log(r), Math.atan2(dot(at, third), dot(at, zero)), between), of(0), order];
  };
}
