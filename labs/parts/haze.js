// Gas with a thickness, which one sees into and through: how it is laid out for both labs, and what a ray gathers of its light in the lens. A graphics card does the same as the
// processor here. Each bit of gas shines as a black body does of the temperature that the thin disc has at that radius, and swallows as much light as it has to for that: the equation
// of radiative transfer, dI/dτ = S − I, for a grey gas in equilibrium, along the bent ray, with the frequencies that the gas has for it. So a layer that is squeezed flat
// and lets nothing through is the thin disc. labs/tools/check_shader.mjs and the checks of the merger hold it against sums that are done apart.

import * as gr from "../kit/gr.js";
import { CLOSE, rowOf, wayIn } from "./gas.js";
import { black, screen } from "./light.js";
import { cross } from "./sky.js";

export const LEANS = 0.5; // by how much the clumps lean with the height, in ln r
export const TWIST = 1.5; // and in azimuth
/** From how much to how much the scale height may be, as a share of the radius. */
export const HIGH = [0.05, 0.35];
/** For the gas of two holes, as gas.rs of grkit-web has it: as SOFT but without its square, because their small discs have little room, at how many points of each step of a ray it is looked up, and how little may be let through before a ray
 *  is not followed any more. */
export const PAIR = { soft: [1.2, 0.6], parts: 4, opaque: 0.01 };
/** The gas is thinned out from its inner edge to so many times that, and from so much of its outer edge on. In a narrow disc both are nearer to their edges: no further than such shares of its width. */
export const SOFT = [1.35, 0.3];
const NARROW = [0.4, 1.05];
const softened = (from, to) => [Math.min(SOFT[0] * from, from + NARROW[0] * (to - from)), Math.max(SOFT[1] * to, to - NARROW[1] * (to - from))];
const ROUND = 3 * Math.PI;
export const SIGMAS = 3; // of the layer's height, beyond which there is none
/** The gas falls off with the height as e^(−z²/2), z being the height over the scale height, less what that is at SIGMAS, so that it ends there without an edge. And what that sums up to over all z. */
export const ENDS = Math.exp(-(SIGMAS ** 2) / 2);
export const COLUMN = 2.4332069; // √(2π) erf(3/√2) − 6 e^(−9/2)
const SHORTEST = 0.1; // radians about the hole
const LEAST = 1e-4; // radians from the hole at which a ray is taken that is aimed closer to it
const [FINE, LONG, FEWEST, PIECES] = [0.04, 0.025, 8, 32]; // samples of each piece of a ray that lies in the layer: one for so many radians about the hole or so much in ln r, and no fewer and no more than so many,
const REACH = 29; // or so many for each unit of ln r that the disc reaches over, if that is more
/** Where in its share of the ray each sample is taken, from 0 to 1: another place for each pixel, so that what so few samples miss does not add up to contour lines. J. Jimenez's interleaved gradient noise, which is nearly even over any 3 by 3 pixels. */
export const apart = (x, y) => part(52.9829189 * part(0.06711056 * x + 0.00583715 * y));
const part = (v) => v - Math.floor(v);
export const CLUMPY = 1.5; // the power to which the clumps are taken, so that they stand out in gas that one sees through
const float = (v) => (Number.isInteger(v) ? v.toFixed(1) : String(v));

// --- the clumps as a map over ln r and the azimuth ---------------------------------------------------------------------------------------
export const MAP = { w: 256, h: 112 };
const { WIDTH, SHORT, LEAN, BASE } = gr.GAS;
export const EDGE = 3 * WIDTH; // by so much more in ln r the map reaches than the gas on either side, where there are no clumps any more: because they lean, gas high up asks for more
const TURNS = 2048;
const falls = Float32Array.from({ length: TURNS }, (_, k) => Math.exp(SHORT * (Math.cos((2 * Math.PI * k) / TURNS) - 1)));
/** What `clumped` of gas.js gives, to the power CLUMPY, at the middle of each field: rows from a little within the inner edge to a little beyond the outer one, evenly in ln r. */
export function mapOf(clumps, from, to, { w, h } = MAP, out = new Float32Array(w * h), base = BASE) {
  out.fill(base);
  const [low, step] = [Math.log(from) - EDGE, (Math.log(to / from) + 2 * EDGE) / h];
  for (let k = 0; k < clumps.length; k += 4) {
    const first = Math.max(Math.ceil((clumps[k] - 3 * WIDTH - low) / step - 0.5), 0);
    const last = Math.min(Math.floor((clumps[k] + 3 * WIDTH - low) / step - 0.5), h - 1);
    for (let j = first; j <= last; j++) {
      const d = low + (j + 0.5) * step - clumps[k];
      const bright = clumps[k + 3] * Math.exp(-((d / WIDTH) ** 2));
      let u = ((0.5 / w + (LEAN * d - clumps[k + 1]) / (2 * Math.PI)) % 1) * TURNS + 2 * TURNS;
      for (let i = 0; i < w; i++, u += TURNS / w) out[j * w + i] += bright * falls[(u | 0) % TURNS];
    }
  }
  for (let i = 0; i < out.length; i++) out[i] **= CLUMPY;
  return out;
}

/** For the gas of two holes three such maps, one under the other, with less in each. */
export const MAPS = { w: 128, h: 64 };
const three = new Float32Array(3 * MAPS.w * MAPS.h);
/** From `gr.mergerGas()`, at the time `t`. Gas at another time is turned on by the rate that belongs to its radius: nearly that of the clump it is in. */
export function mapsAt({ inner, ring, low, clumps }, t, base = BASE) {
  const n = clumps.length / 3;
  for (let k = 0; k < 3; k++) {
    const turned = Float64Array.from(clumps.subarray(k * n, (k + 1) * n));
    for (let i = 0; i < n; i += 4) turned[i + 1] = (turned[i + 1] + turned[i + 2] * t) % (2 * Math.PI);
    const from = k < 2 ? inner[k] : ring[0];
    mapOf(turned, from, from / low[k] ** 2, MAPS, three.subarray(k * MAPS.w * MAPS.h, (k + 1) * MAPS.w * MAPS.h), base);
  }
  return three;
}

let last = {};
/** The disc of `discAt` in gas.js with a layer of the scale height `high` over the radius. */
export function thick(disc, high) {
  const { r, from, to } = disc;
  if (last.r !== r || last.from !== from || last.to !== to) last = { r, from, to, stops: gr.lensStops(r, from, to) };
  return { ...disc, high, stops: last.stops, map: mapOf(disc.clumps, from, to, MAP, undefined, disc.between) };
}

const rise = (a, b, v) => {
  const u = Math.min(Math.max((v - a) / (b - a), 0), 1);
  return u * u * (3 - 2 * u);
};
/** What is left of the gas towards both its edges. */
export function thinned(r, from, to) {
  const [a, b] = softened(from, to);
  return rise(from, a, r) * (1 - rise(b, to, r)) ** 2;
}

/** GLSL of `thinned`. */
export const THINNED = `float thinned(float r, float from, float to) {
  float u = 1. - smoothstep(max(${float(SOFT[1])} * to, to - ${float(NARROW[1])} * (to - from)), to, r);
  return smoothstep(from, min(${float(SOFT[0])} * from, from + ${float(NARROW[0])} * (to - from)), r) * u * u;
}
`;
/** GLSL of `over`: needs GLOW of gas.js, and a uniform `hot`. */
export const OVER = `vec3 over(vec3 it, vec3 behind) {
  vec3 line = mix(behind / 12.92, pow((behind + .055) / 1.055, vec3(2.4)), step(.04045, behind));
  vec3 c = 1. - exp(-bright * it.x * max(black(hot * it.y / max(it.x, 1e-9)).rgb, 0.)) * (1. - it.z * line);
  return mix(12.92 * c, 1.055 * pow(max(c, 1e-9), vec3(1. / 2.4)) - .055, step(.0031308, c));
}
`;
/** GLSL of `gathering`, after DISC of gas.js. `high` is the scale height over the radius, or 0 for the thin disc. */
export const HAZE = `uniform float high, deep; // and its optical depth
uniform sampler2D fields, stops, along, about; // mapOf and gr.lensStops, and the tables of gas.js once more, as the card reads between their rows by itself
${THINNED}${OVER}float dense(float v, float phi) {
  return textureLod(fields, vec2(phi * ${float(1 / (2 * Math.PI))}, v), 0.).r;
}
/* 1/r as way() has it, a little less exact */
float soon(Way w, float phi) {
  return straight ? sin(phi + w.theta) / (far * w.s) : textureLod(along, vec2(phi * ${float((gr.WAYS.columns - 1) / (ROUND * gr.WAYS.columns))} + ${float(0.5 / gr.WAYS.columns)}, (float(w.row) + w.part + .5) * ${float(0.5 / gr.WAYS.rows)}), 0.).r / w.s;
}
vec4 straightStops(float s, float theta, bool lost) {
  vec4 v = asin(min(far * s / vec4(to, from, 1., to), 1.)) - theta;
  return lost ? vec4(max(v.x, 0.), v.yy, v.y) : vec4(far < to ? 0. : v.x, max(v.y, 0.), max(.5 * PI - theta, 0.), PI - 2. * theta - v.w); // away from the hole it is on its way out from the start
}
/* light, the same times temperature, and what is let through */
vec3 gathered(vec3 across, float theta, float gone) {
  theta = max(theta, ${float(LEAST)}); // straight at the hole nothing turns, and its way can't be told by the angle
  float s = sin(theta), up = dot(axis, hole), side = dot(axis, across), turn = dot(axis, cross(hole, across)), most = length(vec2(up, side));
  float first = atan(up, side), bound = min(${float(SIGMAS)} * high, .95);
  if (first <= 0.) first += PI;
  bool all = most <= bound; // a ray that never leaves the layer but at its ends
  float half_w = all ? 20. : asin(bound / most);
  Way w = wayOf(theta, s);
  bool lost = theta < edge;
  // from where to where on its way it is neither too far out nor too far in: on the way in, until it comes closest, and on the way out
  vec4 when = straight ? straightStops(s, theta, lost) : mix(texelFetch(stops, ivec2(w.row, 0), 0), texelFetch(stops, ivec2(w.row + 1, 0), 0), w.part);
  when = min(when, gone);
  vec3 it = vec3(0., 0., 1.);
  if (!(when.w > when.x)) return it;
  bool short_ = lost && !straight && when.y < ${SHORTEST}; // a ray that goes almost straight in: there its 1/r goes evenly with the angle, and between two columns of the table it does not
  float outer = far < to ? 1. / far : 1. / to;
  vec3 third = cross(axis, zero);
  float low = sqrt(from / to), wide = log(to / from) + ${float(2 * EDGE)};
  float most_ = max(${float(PIECES)}, ${float(REACH)} * log(to / from));
  float place = fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(.06711056, .00583715)))); // apart()
  for (int k = -1; k < (all ? 0 : 4); k++) {
    float middle = first + float(k) * PI;
    for (int m = 0; m < (lost ? 1 : 2); m++) {
      float a = max(middle - half_w, m == 1 ? 2. * when.z - when.y : when.x), b = min(middle + half_w, m == 1 ? when.w : when.y);
      if (!(b > a)) continue;
      float ra = short_ ? mix(outer, 1. / from, (a - when.x) / (when.y - when.x)) : soon(w, a), rb = short_ ? mix(outer, 1. / from, (b - when.x) / (when.y - when.x)) : soon(w, b);
      int pieces = int(clamp(ceil(max((b - a) * ${float(1 / FINE)}, abs(log(max(ra, 1e-4) / max(rb, 1e-4))) * ${float(1 / LONG)})), ${float(FEWEST)}, most_));
      float piece = (b - a) / float(pieces);
      for (int n = 0; n < pieces; n++) {
        float phi = a + (float(n) + place) * piece, r = 1. / (short_ ? mix(outer, 1. / from, (phi - when.x) / (when.y - when.x)) : soon(w, phi));
        if (!(r > from && r < to) || length(vec2(r - far * cos(phi), far * sin(phi))) < ${float(CLOSE)}) continue;
        vec3 at = sin(phi) * across - cos(phi) * hole;
        float rises = dot(at, axis), q = (sqrt(from / r) - low) / (1. - low);
        vec4 here = textureLod(about, vec2(q * ${float((gr.WAYS.disc - 1) / gr.WAYS.disc)} + ${float(0.5 / gr.WAYS.disc)}, .5), 0.);
        float slower = (here.y - here.z * s * turn) * inversesqrt(1. + here.w * rises * rises), height = rises / high;
        float much = thinned(r, from, to) * dense((log(r / from) + ${float(EDGE)} + ${float(LEANS)} * rises) / wide, atan(dot(at, third), dot(at, zero)) + ${float(TWIST)} * rises);
        float depth = deep * ${float(1 / COLUMN)} * much * max(exp(-.5 * height * height) - ${float(ENDS)}, 0.) * r * slower * piece / (high * far * s);
        float let_ = exp(-depth), t = sqrt(max(here.x, 0.)) / (shifted ? slower : 1.), given = it.z * (1. - let_) * t * t * t * t;
        it = vec3(it.xy + given * vec2(1., t), it.z * let_);
      }
    }
  }
  return it;
}
`;
/** The light of gas behind which a screen would show `behind`, three channels: `[light, warm, through]` is what a ray gathered, as `gathering` has it. */
export function over([light, warm, through], behind, { hot, bright }) {
  const c = black((hot * warm) / Math.max(light, 1e-12));
  return behind.map((v, k) => {
    const line = v < 0.04045 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4;
    return screen(1 - Math.exp(-bright * light * Math.max(c[k], 0)) * (1 - through * line));
  });
}

/**
 * For the lens: `(d, across, theta, gone)` to what the ray gathers on its way back, `[light, warm, through]`: the light over that of the hottest gas, the same times its temperature over that
 * one's, and how much of what comes from further back is let through; or null for a ray that meets no gas. `finer` times as many samples are for a check, or fewer where only little depends on them.
 */
export function gathering(disc, scene, finer = 1) {
  const { hole, edge, straight } = scene;
  const way = wayIn(disc, scene);
  const { axis, zero, from, to, r: far, rows, map, stops, high, shifted, depth: deep } = disc;
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const up = dot(axis, hole);
  const third = cross(axis, zero);
  const low = Math.sqrt(from / to);
  const wide = Math.log(to / from) + 2 * EDGE;
  const bound = Math.min(SIGMAS * high, 0.95);
  const straightStops = (theta) => {
    const [a, b] = [to, from].map((v) => Math.asin(Math.min((far * Math.sin(theta)) / v, 1)) - theta);
    return theta < edge ? [Math.max(a, 0), b, b, b] : [far < to ? 0 : a, Math.max(b, 0), Math.max(Math.PI / 2 - theta, 0), Math.PI - 2 * theta - a]; // away from the hole it is on its way out from the start
  };
  const stopsAt = (theta) => {
    const [i, v] = rowOf(theta, edge);
    return [0, 1, 2, 3].map((k) => stops[4 * i + k] * (1 - v) + stops[4 * i + 4 + k] * v);
  };
  return (d, across, off, gone, place = 0.5) => {
    const theta = Math.max(off, LEAST);
    const s = Math.sin(theta);
    const side = dot(axis, across);
    const turn = dot(axis, cross(hole, across));
    const u = way(theta);
    const most = Math.hypot(up, side);
    let first = Math.atan2(up, side);
    if (first <= 0) first += Math.PI;
    const all = most <= bound; // a ray that never leaves the layer but at its ends
    const half = all ? 20 : Math.asin(bound / most);
    // the pieces of its way on which it is neither too far out nor too far in: on the way in, and if it comes away again on the way out
    const lost = theta < edge;
    const [enters, leaves, turned, away] = (straight ? straightStops(theta) : stopsAt(theta)).map((v) => Math.min(v, gone));
    if (!(away > enters)) return null;
    const short = lost && !straight && leaves < SHORTEST;
    const outer = 1 / Math.min(far, to);
    const along = (phi) => (short ? outer + ((phi - enters) / (leaves - enters)) * (1 / from - outer) : u(phi)); // 1/r
    let [light, warm, through] = [0, 0, 1];
    for (let k = -1; k < (all ? 0 : 4); k++) {
      const middle = first + k * Math.PI;
      for (let m = 0; m < (lost ? 1 : 2); m++) {
        const a = Math.max(middle - half, m ? 2 * turned - leaves : enters);
        const b = Math.min(middle + half, m ? away : leaves);
        if (!(b > a)) continue;
        const ends = Math.abs(Math.log(Math.max(along(a), 1e-4) / Math.max(along(b), 1e-4)));
        const pieces = Math.max(Math.ceil(finer * Math.min(Math.max(Math.ceil(Math.max((b - a) / FINE, ends / LONG)), FEWEST), Math.max(PIECES, REACH * Math.log(to / from)))), 2);
        for (let n = 0; n < pieces; n++) {
          const phi = a + ((n + place) * (b - a)) / pieces;
          const r = 1 / along(phi);
          if (!(r > from && r < to)) continue;
          const [sin, cos] = [Math.sin(phi), Math.cos(phi)];
          if (Math.hypot(r - far * cos, far * sin) < CLOSE) continue;
          const at = across.map((v, j) => sin * v - cos * hole[j]);
          const rises = dot(at, axis);
          const q = ((Math.sqrt(from / r) - low) / (1 - low)) * (gr.WAYS.disc - 1);
          const i = Math.min(Math.max(Math.floor(q), 0), gr.WAYS.disc - 2);
          const of = (j) => rows[4 * i + j] + (rows[4 * i + 4 + j] - rows[4 * i + j]) * (q - i);
          const slower = (of(1) - of(2) * s * turn) / Math.sqrt(1 + of(3) * rises * rises); // 1/g
          const height = rises / high;
          // how much gas there is: the clumps lean with the height, so that they have a shape from the side too
          const dense = read(map, (Math.log(r / from) + EDGE + LEANS * rises) / wide, Math.atan2(dot(at, third), dot(at, zero)) + TWIST * rises);
          const depth = (deep * thinned(r, from, to) * dense * Math.max(Math.exp(-0.5 * height * height) - ENDS, 0) * r * slower * (b - a)) / (pieces * COLUMN * high * far * s);
          const given = through * (1 - Math.exp(-depth));
          const t = Math.sqrt(Math.max(of(0), 0)) / (shifted ? slower : 1);
          light += given * t ** 4;
          warm += given * t ** 5;
          through *= Math.exp(-depth);
        }
      }
    }
    return through < 1 ? [light, warm, through] : null;
  };
}
/** The map of the clumps, `v` from 0 to 1 over its rows, between its fields. */
function read(map, v, phi) {
  const y = Math.min(Math.max(v * MAP.h - 0.5, 0), MAP.h - 1.001);
  const x = (phi / (2 * Math.PI)) * MAP.w - 0.5;
  const [i, j] = [Math.floor(x), Math.floor(y)];
  const [a, b] = [((i % MAP.w) + MAP.w) % MAP.w, (((i + 1) % MAP.w) + MAP.w) % MAP.w];
  const [p, q] = [x - i, y - j];
  const row = (k) => map[k * MAP.w + a] * (1 - p) + map[k * MAP.w + b] * p;
  return row(j) * (1 - q) + row(j + 1) * q;
}
