// What an eye sees round a black hole, from GRKit's table of where each ray came from (lens() in kit/gr.js). There is no physics in here but how a
// table is read: for a pixel at the angle θ from the hole, the light came from β(θ) in the same plane through the eye and the hole. A graphics
// card does that for each pixel in single precision, and where there is none the same is done here in double.
// The gas round the hole is in gas.js. labs/tools/check_shader.mjs holds the card's answers against GRKit's closed form.

import * as gr from "../kit/gr.js";
import { DISC, gasLight, meeting } from "./gas.js";
import { HAZE, MAP, apart, gathering, over } from "./haze.js";
import { HEAT, heat } from "./light.js";
import { BAND, GALAXIES, PATCH, cross, sky } from "./sky.js";

const RINGS = 8; // rays for a pixel at the edge of the black disc where there is gas round it, on the card only if that has a thickness
const FLOATS = `precision highp float;\nprecision highp int;\nprecision highp sampler2D;\nprecision highp sampler2DArray;\n`;
export const VERTEX = `#version 300 es
void main() { gl_Position = vec4(vec2(gl_VertexID & 1, gl_VertexID >> 1) * 4. - 1., 0., 1.); }`;
/** With `test` the picture is β itself, for the check, and with "gas" it is what a ray shows of the disc. */
export const fragment = (test = false) => `#version 300 es
${FLOATS}
uniform vec2 half_;      // tan of half the view, across and up
uniform vec2 size;       // pixels
uniform vec3 hole, side; // where the hole is, and a direction across that
uniform float edge;      // radius of the black disc
uniform bool straight, grid;
uniform float close_;     // cosine of the angle from the hole within which there is gas
uniform sampler2D table; // beta, a row for each of its values
uniform int rows;
uniform sampler2D band;
uniform sampler2DArray patches;
uniform vec3 at[${GALAXIES.length}], right[${GALAXIES.length}], up[${GALAXIES.length}];
uniform float span[${GALAXIES.length}];
out vec4 colour;
const float PI = 3.14159265358979;

/* theta from the hole, without what acos loses near it */
float beta(float theta) {
  float u = max(1. - log((theta - edge) / (PI - edge)) / ${gr.DEEP.toFixed(1)}, 0.) * float(rows - 1);
  int i = min(int(u), rows - 2);
  float a = texelFetch(table, ivec2(i, 0), 0).r, b = texelFetch(table, ivec2(i + 1, 0), 0).r;
  return a + (b - a) * (u - float(i));
}
vec3 lines(vec3 d) {
  vec2 q = vec2(atan(d.x, d.z), asin(clamp(d.y, -1., 1.))) * 180. / PI;
  vec2 cell = floor(q / 10.);
  vec2 off = abs(fract(q / 10.) - .5);
  float hue = fract((q.x + 180.) / 360.);
  vec3 tint = mix(vec3(.25), vec3(1.), clamp(abs(fract(hue + vec3(0., 2., 1.) / 3.) * 6. - 3.) - 1., 0., 1.));
  float shade = mod(cell.x + cell.y, 2.) < .5 ? .85 : .42;
  float line = max(off.x * cos(q.y * PI / 180.) + .5 - .5 * cos(q.y * PI / 180.), off.y) > .47 ? 1. : 0.;
  return mix(tint * shade * (.55 + .45 * d.z), vec3(.95), line * .75);
}
vec3 light(vec3 d) {
  if (grid) return lines(d);
  vec3 c = textureLod(band, vec2(atan(d.x, d.z) / (2. * PI) + .5, asin(clamp(d.y, -1., 1.)) / PI + .5), 0.).rgb;
  for (int k = 0; k < ${GALAXIES.length}; k++) {
    float z = dot(d, at[k]);
    if (z < .5) continue;
    vec2 p = vec2(dot(d, right[k]), dot(d, up[k])) / (z * span[k]);
    if (max(abs(p.x), abs(p.y)) < 1.) c += textureLod(patches, vec3(p * .5 + .5, float(k)), 0.).rgb;
  }
  return c;
}
${DISC}${HAZE}/* one ray: whether it ends in the hole, which way it came from, and the gas that it met, or if that has a thickness what it gathered there */
bool follow(vec2 at, bool near, out vec3 from, out vec4 met) {
  vec3 d = normalize(vec3((at / size * 2. - 1.) * half_, 1.));
  vec3 n = cross(hole, d);
  float s = length(n), theta = atan(s, dot(hole, d));
  vec3 across = s > 1e-6 ? cross(n / s, hole) : side;
  bool dark = theta <= edge;
  float b = straight || dark ? theta : beta(theta);
  float gone = dark ? 100. : PI - b;
  met = !near ? vec4(0.) : high > 0. ? vec4(gathered(across, theta, gone), 0.) : meets(d, across, theta, gone);
  from = ${test === true ? "vec3(dark ? -100. : b, theta, 0.)" : "cos(b) * hole + sin(b) * across"};
  return dark;
}
void main() {
  vec3 from;
  vec4 met;
  ${test ? `follow(gl_FragCoord.xy, gas, from, met); colour = ${test === true ? "vec4(from, 1.)" : "met"}; return;` : ""}
  vec3 d = normalize(vec3((gl_FragCoord.xy / size * 2. - 1.) * half_, 1.));
  if (!gas || dot(d, hole) <= close_) {
    bool dark = follow(gl_FragCoord.xy, false, from, met);
    colour = vec4(dark ? vec3(0.) : light(from), 1.);
    return;
  }
  if (high > 0.) {
    // at the black disc's edge, where the gas comes again in rings thinner than a pixel, several rays from its near side to its far side
    float pixel = 2. * half_.y / size.y;
    bool thin = !straight && abs(atan(length(cross(hole, d)), dot(hole, d)) - edge) < pixel;
    vec2 out_ = thin ? normalize(gl_FragCoord.xy - (hole.xy / (hole.z * half_) * .5 + .5) * size) : vec2(0.);
    int rays = thin ? ${RINGS} : 1;
    vec3 c = vec3(0.);
    for (int k = 0; k < rays; k++) {
      bool dark = follow(gl_FragCoord.xy + out_ * ((float(k) + .5) / float(rays) - .5), true, from, met);
      c += over(met.xyz, dark ? vec3(0.) : light(from));
    }
    colour = vec4(c / float(rays), 1.);
    return;
  }
  // near the gas, whose edges are sharp, four rays for a pixel; its light and that of the sky are worked out once
  vec2 off[4] = vec2[4](vec2(-.125, -.375), vec2(.375, -.125), vec2(.125, .375), vec2(-.375, .125));
  float open = 0., hit = 0.;
  vec3 sky;
  vec4 it = vec4(0.);
  for (int k = 0; k < 4; k++) {
    bool dark = follow(gl_FragCoord.xy + off[k], true, from, met);
    if (met.x > 0.) {
      hit++;
      it = vec4(met.x, it.y + met.y, met.z, it.w + met.w - 2. * floor(met.w * .5));
    } else if (!dark) {
      open++;
      sky = from;
    }
  }
  vec3 c = vec3(0.);
  if (hit > 0.) c += hit * gasLight(it.w / hit, it.y / hit, clumped(0, log(it.x), it.z, 0.));
  if (open > 0.) c += open * light(sky);
  colour = vec4(.25 * c, 1.);
}`;

export function program(gl, vertex, fragment) {
  const it = gl.createProgram();
  for (const [type, text] of [[gl.VERTEX_SHADER, vertex], [gl.FRAGMENT_SHADER, fragment]]) {
    const s = gl.createShader(type);
    gl.shaderSource(s, text);
    gl.compileShader(s);
    gl.attachShader(it, s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS) && !gl.isContextLost()) throw new Error(gl.getShaderInfoLog(s));
  }
  gl.linkProgram(it);
  if (!gl.getProgramParameter(it, gl.LINK_STATUS) && !gl.isContextLost()) throw new Error(gl.getProgramInfoLog(it));
  return it;
}
/** The table as a texture, on unit 0. */
export function tableOn(gl, texture, beta) {
  gl.activeTexture(gl.TEXTURE0);
  gl.bindTexture(gl.TEXTURE_2D, texture);
  gl.texImage2D(gl.TEXTURE_2D, 0, gl.R32F, beta.length, 1, 0, gl.RED, gl.FLOAT, Float32Array.from(beta));
  for (const k of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, k, gl.NEAREST);
}

const MOVING = 14; // milliseconds that a picture may take on the card: where it takes longer, it gets fewer pixels
const SETTLED = 300; // milliseconds without another picture, after which one with all of its pixels is made
/** The card's part. One for all pictures on a page, because a page may have only a few of these; each picture is copied off it at once. */
class Card {
  static #one;
  /** Null where there is no WebGL 2, or it has just been lost. */
  static get() {
    if (this.#one === undefined) {
      this.#one = null;
      try {
        const canvas = document.createElement("canvas");
        const gl = canvas.getContext("webgl2", { alpha: false, antialias: false, powerPreference: "high-performance", preserveDrawingBuffer: true });
        if (gl) {
          this.#one = new Card(canvas, gl);
          canvas.addEventListener("webglcontextlost", (e) => (e.preventDefault(), (this.#one = null)));
          canvas.addEventListener("webglcontextrestored", () => (this.#one = new Card(canvas, gl)));
        }
      } catch (e) {
        console.error(e); // the processor does it
      }
    }
    return this.#one;
  }
  constructor(canvas, gl) {
    Object.assign(this, { canvas, gl });
    const p = (this.program = program(gl, VERTEX, fragment()));
    gl.useProgram(p);
    this.where = (name) => gl.getUniformLocation(p, name);
    this.table = gl.createTexture();
    const { band, patches } = sky();
    gl.activeTexture(gl.TEXTURE1);
    gl.bindTexture(gl.TEXTURE_2D, gl.createTexture());
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, BAND.width, BAND.height, 0, gl.RGBA, gl.UNSIGNED_BYTE, new Uint8Array(band.buffer));
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    gl.activeTexture(gl.TEXTURE2);
    gl.bindTexture(gl.TEXTURE_2D_ARRAY, gl.createTexture());
    gl.texImage3D(gl.TEXTURE_2D_ARRAY, 0, gl.RGBA8, PATCH, PATCH, GALAXIES.length, 0, gl.RGBA, gl.UNSIGNED_BYTE, new Uint8Array(patches.buffer));
    gl.texParameteri(gl.TEXTURE_2D_ARRAY, gl.TEXTURE_MIN_FILTER, gl.LINEAR);
    for (const wrap of [gl.TEXTURE_WRAP_S, gl.TEXTURE_WRAP_T]) gl.texParameteri(gl.TEXTURE_2D_ARRAY, wrap, gl.CLAMP_TO_EDGE);
    // the tables of the gas: laid down when they are first asked for
    this.more = Object.fromEntries(["ways", "disc", "heat", "fields", "stops", "along", "about"].map((name, k) => [name, { unit: 3 + k, texture: gl.createTexture() }]));
    this.lay("heat", HEAT.n, 1, gl.RGBA32F, gl.RGBA, heat());
    ["table", "band", "patches", "ways", "disc", "heat", "fields", "stops", "along", "about"].forEach((name, k) => gl.uniform1i(this.where(name), k));
    for (const [name, key] of [["at", "at"], ["right", "right"], ["up", "up"]]) gl.uniform3fv(this.where(`${name}[0]`), GALAXIES.flatMap((g) => g[key]));
    gl.uniform1fv(this.where("span[0]"), GALAXIES.map((g) => g.half));
  }
  /** One of those tables, `w` by `h`. The card reads between its numbers by itself where it is `soft`: that is for numbers of 16 bits alone. */
  lay(name, w, h, inside, format, data, soft = false) {
    const { gl } = this;
    const { unit, texture } = this.more[name];
    gl.activeTexture(gl.TEXTURE0 + unit);
    gl.bindTexture(gl.TEXTURE_2D, texture);
    gl.texImage2D(gl.TEXTURE_2D, 0, inside, w, h, 0, format, gl.FLOAT, data);
    for (const k of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, k, soft ? gl.LINEAR : gl.NEAREST);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, name === "fields" ? gl.REPEAT : gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
  }
  /** What the gas needs: `null` for none. */
  #gas(disc) {
    const { gl } = this;
    gl.uniform1i(this.where("gas"), Number(Boolean(disc)));
    if (!disc) return;
    const { ways, rows } = disc;
    if (this.ways !== ways) this.lay("ways", gr.WAYS.columns, 2 * gr.WAYS.rows, gl.R32F, gl.RED, (this.ways = ways));
    if (this.rows !== rows) this.lay("disc", gr.WAYS.disc, 1, gl.RGBA32F, gl.RGBA, (this.rows = rows));
    for (const name of ["axis", "zero"]) gl.uniform3f(this.where(name), ...disc[name]);
    for (const name of ["from", "to", "hot", "bright", "between"]) gl.uniform1f(this.where(name), disc[name]);
    gl.uniform3f(this.where("tint"), ...(disc.tint ?? [-1, 0, 0]));
    gl.uniform1f(this.where("high"), disc.high ?? 0);
    if (disc.high) {
      gl.uniform1f(this.where("deep"), disc.depth);
      this.lay("fields", MAP.w, MAP.h, gl.R16F, gl.RED, disc.map, true);
      if (this.along !== ways) this.lay("along", gr.WAYS.columns, 2 * gr.WAYS.rows, gl.R16F, gl.RED, (this.along = ways), true);
      if (this.about !== rows) this.lay("about", gr.WAYS.disc, 1, gl.RGBA16F, gl.RGBA, (this.about = rows), true);
      if (this.stops !== disc.stops) this.lay("stops", 2 * gr.WAYS.rows, 1, gl.RGBA32F, gl.RGBA, (this.stops = disc.stops));
    }
    gl.uniform1f(this.where("far"), disc.r);
    gl.uniform1f(this.where("close_"), within(disc));
    gl.uniform1i(this.where("shifted"), Number(disc.shifted));
    gl.uniform4fv(this.where("clumps[0]"), disc.clumps);
  }
  share = 1; // of the pixels each way
  #turn = 0;
  #thick = false;
  /** As many pixels as the card manages, or all of them where it is `sharp`. */
  draw(wide, high, scene, sharp = false) {
    const { gl } = this;
    const thick = Boolean(scene.disc?.high);
    if (thick && !this.#thick) [this.share, this.#turn] = [Math.min(this.share, 0.5), 0]; // not known yet how long that takes
    this.#thick = thick;
    const share = sharp ? 1 : this.share;
    const [width, height] = [wide, high].map((v) => Math.max(Math.round(v * share), 1));
    const from = performance.now();
    const picture = this.#draw(width, height, scene);
    // now and then it waits for the card, to see how long it takes
    if (picture && !sharp && this.#turn++ % 12 === 1) {
      gl.readPixels(0, 0, 1, 1, gl.RGBA, gl.UNSIGNED_BYTE, new Uint8Array(4));
      const took = Math.max(performance.now() - from, 0.5);
      this.share = Math.min(Math.max(this.share * Math.min(Math.sqrt(MOVING / took), 1.6), 0.3), 1);
    }
    return picture;
  }
  #draw(width, height, { lens, hole, side, half, edge, straight, grid, disc }) {
    const { gl, canvas } = this;
    if (canvas.width !== width || canvas.height !== height) Object.assign(canvas, { width, height });
    gl.viewport(0, 0, width, height);
    this.#gas(disc);
    if (this.beta !== lens.beta) tableOn(gl, this.table, (this.beta = lens.beta));
    gl.uniform1i(this.where("rows"), lens.beta.length);
    gl.uniform2f(this.where("half_"), ...half);
    gl.uniform2f(this.where("size"), width, height);
    gl.uniform3f(this.where("hole"), ...hole);
    gl.uniform3f(this.where("side"), ...side);
    gl.uniform1f(this.where("edge"), edge);
    gl.uniform1i(this.where("straight"), Number(straight));
    gl.uniform1i(this.where("grid"), Number(grid));
    gl.drawArrays(gl.TRIANGLES, 0, 3);
    return gl.isContextLost() ? null : canvas;
  }
}

/** Cosine of the widest angle from the hole at which its gas is seen. Light bends, so a little more than without that. */
const within = ({ r, to }) => (to + 4 < r ? Math.cos(Math.asin((to + 4) / r)) : -1);
const mod1 = (v) => v - Math.floor(v);
/** The same picture made here, RGBA from the top row down. */
function paint(out, width, height, { lens, hole, side, half, edge, straight, grid, disc, fine = false }) {
  const { band, patches } = sky();
  const scene = { hole, edge, straight };
  const meets = disc && (disc.high ? gathering(disc, scene, fine ? 1 : 0.5) : meeting(disc, scene)); // the processor has no time for more while things move
  const seen = (x, y) => {
    const place = disc?.high ? apart(Math.floor(x) + 0.5, height - Math.floor(y) - 0.5) : 0;
    const [px, py] = [((2 * x) / width - 1) * half[0], (1 - (2 * y) / height) * half[1]];
    const k = 1 / Math.sqrt(px * px + py * py + 1);
    const d = [px * k, py * k, k];
    const n = cross(hole, d);
    const s = Math.hypot(n[0], n[1], n[2]);
    const theta = Math.atan2(s, hole[0] * d[0] + hole[1] * d[1] + hole[2] * d[2]);
    const across = s > 1e-9 ? cross([n[0] / s, n[1] / s, n[2] / s], hole) : side;
    const b = theta <= edge ? -100 : straight ? theta : gr.betaOf(lens, theta);
    const gas = meets && meets(d, across, theta, Math.PI - b, place);
    const thick = disc?.high && gas;
    if (gas && !thick) return gasLight(gas[3], gas[1], gas[2], disc).map((v) => 255 * v);
    const on = (c) => (thick ? over(gas, c.map((v) => Math.min(v / 255, 1)), disc).map((v) => 255 * v) : c);
    if (theta <= edge) return on([0, 0, 0]);
    const [cb, sb] = [Math.cos(b), Math.sin(b)];
    const v = [cb * hole[0] + sb * across[0], cb * hole[1] + sb * across[1], cb * hole[2] + sb * across[2]];
    return on(grid ? lines(v) : light(v, band, patches));
  };
  const from = (px, py) => Math.acos(Math.min((px * hole[0] + py * hole[1] + hole[2]) / Math.sqrt(px * px + py * py + 1), 1));
  // the card takes four rays for a pixel where there is gas, and so does a picture that is made once
  const close = meets && fine && !disc.high ? within(disc) : 2;
  for (let j = 0, q = 0; j < height; j++) {
    for (let i = 0; i < width; i++, q += 4) {
      const [px, py] = [((2 * (i + 0.5)) / width - 1) * half[0], (1 - (2 * (j + 0.5)) / height) * half[1]];
      let c;
      if ((px * hole[0] + py * hole[1] + hole[2]) / Math.sqrt(px * px + py * py + 1) > close) {
        const four = [[0.375, 0.125], [0.875, 0.375], [0.625, 0.875], [0.125, 0.625]].map(([a, b]) => seen(i + a, j + b));
        c = [0, 1, 2].map((m) => (four[0][m] + four[1][m] + four[2][m] + four[3][m]) / 4);
      } else if (disc && !straight && Math.abs(from(px, py) - edge) < (2 * half[1]) / height) {
        // rays from the near side of the pixel to its far side, as on the card
        const [x, y] = [i + 0.5 - (width / 2) * (1 + hole[0] / (hole[2] * half[0])), j + 0.5 - (height / 2) * (1 - hole[1] / (hole[2] * half[1]))];
        const away = Math.hypot(x, y);
        c = [0, 0, 0];
        for (let k = 0; k < RINGS; k++) {
          const off = ((k + 0.5) / RINGS - 0.5) / away;
          seen(i + 0.5 + off * x, j + 0.5 + off * y).forEach((v, m) => (c[m] += v / RINGS));
        }
      } else c = seen(i + 0.5, j + 0.5);
      out[q] = c[0];
      out[q + 1] = c[1];
      out[q + 2] = c[2];
      out[q + 3] = 255;
    }
  }
}
function lines(d) {
  const [x, y] = [(Math.atan2(d[0], d[2]) * 180) / Math.PI, (Math.asin(Math.min(Math.max(d[1], -1), 1)) * 180) / Math.PI];
  const odd = (((Math.floor(x / 10) + Math.floor(y / 10)) % 2) + 2) % 2;
  const cos = Math.cos((y * Math.PI) / 180);
  const [u, v] = [Math.abs(mod1(x / 10) - 0.5), Math.abs(mod1(y / 10) - 0.5)];
  const line = Math.max(u * cos + 0.5 - 0.5 * cos, v) > 0.47;
  const shade = (odd ? 0.42 : 0.85) * (0.55 + 0.45 * d[2]);
  return [0, 2, 1].map((k) => {
    const tint = (0.25 + 0.75 * Math.min(Math.max(Math.abs(mod1(mod1((x + 180) / 360) + k / 3) * 6 - 3) - 1, 0), 1)) * shade;
    return 255 * (line ? tint * 0.25 + 0.95 * 0.75 : tint);
  });
}
/** A texture between its pixels, as a card has it. */
function sample(data, from, w, h, u, v, wrap) {
  const [x, y] = [u * w - 0.5, v * h - 0.5];
  const [i, j] = [Math.floor(x), Math.floor(y)];
  const [s, t] = [x - i, y - j];
  const col = (a) => (wrap ? ((a % w) + w) % w : Math.min(Math.max(a, 0), w - 1));
  const row = (b) => Math.min(Math.max(b, 0), h - 1);
  const [a, b, c, e] = [[i, j], [i + 1, j], [i, j + 1], [i + 1, j + 1]].map(([p, q]) => from + 4 * (row(q) * w + col(p)));
  return [0, 1, 2].map((k) => (data[a + k] * (1 - s) + data[b + k] * s) * (1 - t) + (data[c + k] * (1 - s) + data[e + k] * s) * t);
}
function light(d, band, patches) {
  const c = sample(band, 0, BAND.width, BAND.height, Math.atan2(d[0], d[2]) / (2 * Math.PI) + 0.5, Math.asin(Math.min(Math.max(d[1], -1), 1)) / Math.PI + 0.5, true);
  GALAXIES.forEach((g, k) => {
    const dot = (v) => d[0] * v[0] + d[1] * v[1] + d[2] * v[2];
    const z = dot(g.at);
    if (z < 0.9) return;
    const [u, v] = [dot(g.right) / (z * g.half), dot(g.up) / (z * g.half)];
    if (Math.max(Math.abs(u), Math.abs(v)) >= 1) return;
    const p = sample(patches, 4 * PATCH * PATCH * k, PATCH, PATCH, u / 2 + 0.5, v / 2 + 0.5, false);
    for (let m = 0; m < 3; m++) c[m] += p[m];
  });
  return c;
}

/** Puts the sky round the hole on a 2D context, `w` by `h` points. `pixels` is that of kit/draw.js, and `again` asks for it to be drawn once more: then a card that had fewer pixels while things moved gives all of them. */
export function putSky(c, scene, { w, h, ratio, still, keep, pixels, again, dense = 1.5 }) {
  const card = still || typeof document === "undefined" ? null : Card.get();
  if (card) {
    const k = Math.min(ratio, dense);
    clearTimeout(keep.wait);
    const picture = card.draw(Math.max(Math.round(w * k), 1), Math.max(Math.round(h * k), 1), scene, keep.sharp);
    if (again && !keep.sharp && card.share < 1) keep.wait = setTimeout(() => ((keep.sharp = true), again()), SETTLED);
    keep.sharp = false;
    if (picture) {
      c.drawImage(picture, 0, 0, w, h);
      return "card";
    }
  }
  const k = Math.min(still ? 1.6 : 0.75, Math.sqrt((still ? 6e5 : 9e4) / (w * h)));
  const [width, height] = [Math.round(w * k), Math.round(h * k)];
  pixels(c, { width, height, at: [0, 0, w, h], keep, fill: (data) => paint(data, width, height, { ...scene, fine: still }) });
  return "processor";
}
export { paint };
