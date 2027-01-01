// What draws the windows of a lab on the graphics card: one WebGL 2 context for each kind of window, which gives as many pixels as the card has time for while
// things move and all of them once nothing does, and the sky that GRKit paints (Palette in crates/grkit-exotic/src/paint.rs), as textures and as GLSL. The
// clouds, the stars and the colours of blackbodies come from GRKit (kit/gr.js). trip-view.js and merger-view.js say what a window shows.

import * as gr from "../kit/gr.js";
import { VERTEX, program } from "./lens-view.js";

export const CLOUDS = [1024, 512]; // pixels of the map of the sky
export const SLICE = 32; // rows of it that are worked out at once
export const STARS = 128; // stars in a row of their texture
export const HEAT = { from: 100, to: 1e6, n: 1024 }; // K, for the table of blackbodies
export const MOVING = 14; // milliseconds that a picture may take while things move
export const RESTING = 25; // and a strip of one that stands still
const SETTLED = 150; // milliseconds without a change after which it counts as standing still

/** GLSL for the light of the sky from a direction, its frequency changed by `g`. It needs the four samplers of SAMPLERS. */
export const SAMPLERS = "uniform sampler2D clouds, cells, stars, heat;";
export const SKY = `bool even = false; // where a shift changes the hue alone and not the brightness: BlackbodyTable::hue in shift.rs
/* linear sRGB over its luminance, and ln of that */
vec4 black(float t) {
  float u = clamp(log(t / ${HEAT.from.toFixed(1)}) / ${Math.log(HEAT.to / HEAT.from)}, 0., 1.) * ${(HEAT.n - 1).toFixed(1)};
  int i = min(int(u), ${HEAT.n - 2});
  return mix(texelFetch(heat, ivec2(i, 0), 0), texelFetch(heat, ivec2(i + 1, 0), 0), u - float(i));
}
vec3 glow(float lum, float t, float g) {
  if (even) return lum * smoothstep(350., 1000., g * t) * black(max(g * t, 1000.)).rgb;
  vec4 seen = black(g * t);
  return g * t < ${HEAT.from.toFixed(1)} ? vec3(0.) : lum * exp(seen.w - black(t).w) * seen.rgb;
}
/* closeness to the nearest line of a grid of latitudes and longitudes */
float lines(vec3 d, float step_, float width) {
  float lat = degrees(asin(clamp(d.z, -1., 1.))), lon = degrees(atan(d.y, d.x));
  vec2 off = vec2(lat, lon) / step_;
  off = abs(off - floor(off + .5)) * step_ * vec2(1., cos(radians(lat))) / width;
  float mer = abs(lat) < 90. - .5 * step_ ? exp(-off.y * off.y) : 0.;
  return max(exp(-off.x * off.x), mer);
}
vec4 map(vec3 d) { return textureLod(clouds, vec2(atan(d.y, d.x) / (2. * PI) + .5, asin(clamp(d.z, -1., 1.)) / PI + .5), 0.); }
const float STAR = ${((0.09 * Math.PI) / 180).toFixed(10)};
/* grid is 0 for a sky without its lines */
vec3 sky(vec3 d, float g, float grid) {
  vec4 cloud = map(d);
  vec3 c = glow(cloud.r, 1e4 * cloud.g, g) + glow(.1 * grid * lines(d, 15., .16), 14000., g);
  float bd = asin(min(abs(dot(d, normalize(vec3(.3, .9, .35)))), 1.)) / .14;
  c += 1.6 * glow(.045 * exp(-bd * bd), 5000., g);
  // the stars of the cells of 2 degrees that this one could be lit by
  float lat = degrees(asin(clamp(d.z, -1., 1.))), lon = degrees(atan(d.y, d.x)), wide = min(.25 / max(cos(radians(lat)), 1e-3), 4.);
  ivec2 low = ivec2(floor(vec2(lon - wide, lat - .25) / 2.)) + ivec2(90, 45), high = ivec2(floor(vec2(lon + wide, lat + .25) / 2.)) + ivec2(90, 45);
  for (int j = max(low.y, 0); j <= min(high.y, 89); j++) {
    for (int i = low.x; i <= high.x; i++) {
      vec2 cell = texelFetch(cells, ivec2((i + 180) % 180, j), 0).rg;
      for (int k = int(cell.x), end = k + int(cell.y); k < end; k++) {
        vec4 s = texelFetch(stars, ivec2(k % ${STARS}, k / ${STARS}), 0);
        vec3 off = d - s.xyz;
        float w = exp(-dot(off, off) / (STAR * STAR));
        if (w > 1e-3) c += 1.44 * glow(w * floor(s.w) / 4096., 1e5 * fract(s.w), g);
      }
    }
  }
  return c;
}
vec3 sky(vec3 d, float g) { return sky(d, g, 1.); }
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

/** Whether this thread has a card at all, so that nobody works out pixels that nobody needs. */
export const hasCard = () => (hasCard.is ??= (() => {
  try {
    return Boolean((typeof OffscreenCanvas === "undefined" ? document.createElement("canvas") : new OffscreenCanvas(1, 1)).getContext("webgl2"));
  } catch {
    return false;
  }
})());

/**
 * What a kind of window is: `source`, its fragment shader; `uniforms(scene, window)`, what it is told, as `{ half, set }`, `half` being tan of half of what
 * the window shows each way; and `before(card, scene, unit)` for textures of its own, from the unit `unit` on. The shader has the uniforms `corner`, `size` and `half_`.
 */
/** One for a page and a kind of window, as in lens-view.js. */
class Card {
  static #all = new Map();
  static get(kind) {
    const all = this.#all;
    if (!all.has(kind)) {
      all.set(kind, null);
      try {
        const canvas = document.createElement("canvas");
        const gl = canvas.getContext("webgl2", { alpha: false, antialias: false, powerPreference: "high-performance", preserveDrawingBuffer: true });
        if (gl) {
          all.set(kind, new Card(canvas, gl, kind));
          canvas.addEventListener("webglcontextlost", (e) => (e.preventDefault(), all.set(kind, null)));
          canvas.addEventListener("webglcontextrestored", () => all.set(kind, new Card(canvas, gl, kind)));
        }
      } catch (e) {
        console.error(e); // GRKit's own pixels do
      }
    }
    return all.get(kind);
  }
  #rows = 0; // of the clouds that are there
  #turn = 0;
  share = 1; // of the pixels that the screen has, each way: less where the card is slow
  pace = 1e3; // pixels in a millisecond, as last measured
  constructor(canvas, gl, kind) {
    Object.assign(this, { canvas, gl, kind });
    this.program = program(gl, VERTEX, kind.source);
    gl.useProgram(this.program);
    const seen = new Map();
    this.where = (name) => (seen.has(name) ? seen : seen.set(name, gl.getUniformLocation(this.program, name))).get(name);
    ["clouds", "cells", "stars", "heat"].forEach((name, k) => gl.uniform1i(this.where(name), k));
    const texture = (unit, inside, w, h, format, data, filter) => {
      gl.activeTexture(gl.TEXTURE0 + unit);
      gl.bindTexture(gl.TEXTURE_2D, gl.createTexture());
      gl.texImage2D(gl.TEXTURE_2D, 0, inside, w, h, 0, format, gl.FLOAT, data);
      for (const k of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, k, filter);
      gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    };
    texture(0, gl.RGBA16F, ...CLOUDS, gl.RGBA, null, gl.LINEAR); // half as exact, because not every phone can blend the pixels of finer ones
    const { cells, stars, heat } = stock(0);
    texture(1, gl.RG32F, cells.w, cells.h, gl.RG, cells.data, gl.NEAREST);
    texture(2, gl.RGBA32F, stars.w, stars.h, gl.RGBA, stars.data, gl.NEAREST);
    texture(3, gl.RGBA32F, heat.w, heat.h, gl.RGBA, heat.data, gl.NEAREST);
  }
  /** The next rows of the map of clouds. True once all are there. */
  ready() {
    if (this.#rows >= CLOUDS[1]) return true;
    const { gl } = this;
    const four = clouds(this.#rows, SLICE);
    gl.activeTexture(gl.TEXTURE0);
    gl.texSubImage2D(gl.TEXTURE_2D, 0, 0, this.#rows, CLOUDS[0], SLICE, gl.RGBA, gl.FLOAT, four);
    this.#rows += SLICE;
    return this.#rows >= CLOUDS[1];
  }
  /** One window, `wide` by `high` pixels, of which the part that begins at (x, y) from its lower left corner goes where the viewport is. */
  #window(one, scene, [wide, high], [x, y]) {
    const { gl } = this;
    this.kind.before?.(this, scene, 4);
    const { half, set } = this.kind.uniforms(scene, one);
    gl.uniform2f(this.where("corner"), -x, -y);
    gl.uniform2f(this.where("size"), wide, high);
    gl.uniform2f(this.where("half_"), ...half);
    for (const [name, value] of Object.entries(set)) {
      if (Array.isArray(value?.[0])) gl[`uniform${value[0].length}fv`](this.where(`${name}[0]`), value.flat());
      else if (Array.isArray(value)) gl[`uniform${value.length}f`](this.where(name), ...value);
      else if (typeof value === "boolean") gl.uniform1i(this.where(name), Number(value));
      else gl.uniform1f(this.where(name), value);
    }
    gl.drawArrays(gl.TRIANGLES, 0, 3);
  }
  /** Waits for the card, and gives the milliseconds since `from`. */
  #took(from) {
    this.gl.readPixels(0, 0, 1, 1, this.gl.RGBA, this.gl.UNSIGNED_BYTE, new Uint8Array(4));
    return Math.max(performance.now() - from, 0.5);
  }
  /** Draws `windows`, `{ view, x, y, w, h }` in points of a picture `w` by `h`, at `ratio` pixels a point, or fewer where that takes too long for something that moves. */
  draw({ windows, scene, w, h, ratio }) {
    const { gl, canvas } = this;
    this.whole = this.share === 1;
    const k = ratio * this.share;
    const [width, height] = [w, h].map((v) => Math.max(Math.round(v * k), 1));
    if (canvas.width !== width || canvas.height !== height) Object.assign(canvas, { width, height });
    const from = performance.now();
    let pixels = 0;
    for (const one of windows) {
      const [x, y, wide, high] = [one.x, h - one.y - one.h, one.w, one.h].map((v) => Math.round(v * k));
      gl.viewport(x, y, wide, high);
      this.#window(one, scene, [wide, high], [-x, -y]);
      pixels += wide * high;
    }
    if (gl.isContextLost()) return null;
    // Now and then wait for the card, to see how long it takes, and draw more or fewer pixels from then on.
    if (this.#turn++ % 12 === 0) {
      const took = this.#took(from);
      this.pace = pixels / took;
      this.share = Math.min(Math.max(this.share * Math.min(Math.sqrt(MOVING / took), 1.6), 0.25), 1);
    }
    return canvas;
  }
  /** The next strip of a picture that stands still, with every pixel that the screen has. `sheet.done` once all of it is there. */
  finer(sheet) {
    const { gl, canvas } = this;
    const { windows, scene, w, h, ratio } = sheet;
    if (!sheet.canvas) { // what is there already, until the strips have covered it
      const quick = this.draw(sheet);
      if (!quick) return null;
      const [width, height] = [w, h].map((v) => Math.round(v * ratio));
      sheet.canvas = Object.assign(document.createElement("canvas"), { width, height });
      sheet.canvas.getContext("2d").drawImage(quick, 0, 0, width, height);
      return Object.assign(sheet, { at: 0, rows: 0 }).canvas;
    }
    const one = windows[sheet.at];
    const [x, y, wide, high] = [one.x, one.y, one.w, one.h].map((v) => Math.round(v * ratio));
    const rows = Math.min(Math.max(Math.round((this.pace * RESTING) / wide), 1), high - sheet.rows);
    if (canvas.width < wide || canvas.height < rows) Object.assign(canvas, { width: Math.max(canvas.width, wide), height: Math.max(canvas.height, rows) });
    const from = performance.now();
    gl.viewport(0, 0, wide, rows);
    this.#window(one, scene, [wide, high], [0, high - sheet.rows - rows]);
    if (gl.isContextLost()) return null;
    this.pace = Math.min((wide * rows) / this.#took(from), 2 * this.pace);
    sheet.canvas.getContext("2d").drawImage(canvas, 0, canvas.height - rows, wide, rows, x, y + sheet.rows, wide, rows);
    sheet.rows += rows;
    if (sheet.rows >= high) Object.assign(sheet, { at: sheet.at + 1, rows: 0 });
    sheet.done = sheet.at >= windows.length;
    return sheet.canvas;
  }
}
/** Rows of the map of clouds, four numbers a pixel. */
export function clouds(row, rows) {
  const three = gr.clouds(...CLOUDS, row, rows);
  const four = new Float32Array((4 * three.length) / 3);
  for (let i = 0, j = 0; i < three.length; i += 3, j += 4) four.set([three[i], three[i + 1], three[i + 2], 1], j);
  return four;
}
/** All that the shader paints with, as textures by their names in it: the first `rows` rows of the clouds, the stars in their cells, and the blackbodies. */
export function stock(rows = CLOUDS[1]) {
  const { cells, stars, height } = sorted(gr.stars());
  return {
    clouds: { w: CLOUDS[0], h: rows, parts: 4, data: clouds(0, rows) },
    cells: { w: 180, h: 90, parts: 2, data: cells },
    stars: { w: STARS, h: height, parts: 4, data: stars },
    heat: { w: HEAT.n, h: 1, parts: 4, data: Float32Array.from(gr.blackbody(HEAT.from, HEAT.to, HEAT.n)) },
  };
}
/** The stars for a shader: for each cell of 2° by 2° where its stars begin and how many they are, and the stars, brightness and temperature in one number. */
function sorted(list) {
  const cell = (i) => {
    const [x, y, z] = [list[i], list[i + 1], list[i + 2]];
    return Math.min(Math.floor((Math.asin(z) * 90) / Math.PI) + 45, 89) * 180 + Math.min(Math.floor((Math.atan2(y, x) * 90) / Math.PI) + 90, 179);
  };
  const n = list.length / 5;
  const order = Array.from({ length: n }, (_, k) => [cell(5 * k), 5 * k]).sort((a, b) => a[0] - b[0]);
  const cells = new Float32Array(2 * 180 * 90);
  const height = Math.ceil(n / STARS);
  const stars = new Float32Array(4 * STARS * height);
  order.forEach(([c, i], k) => {
    if (!cells[2 * c + 1]++) cells[2 * c] = k;
    stars.set([list[i], list[i + 1], list[i + 2], Math.round(4096 * list[i + 3]) + Math.min(list[i + 4] / 1e5, 0.999)], 4 * k);
  });
  return { cells, stars, height };
}

/**
 * The windows of a `kind`, `{ x, y, w, h }` in points and whatever else it asks for, of the scene `what`, in the best quality that this device has,
 * as an image for all of the picture. Null where the lab has to use GRKit's own pixels, and undefined where it has to for a moment only.
 * A slow card draws fewer pixels while things move. Once nothing has moved for a moment, it works out every pixel of the screen, a strip at a time:
 * `state.again` asks for the picture to be drawn once more, and `state.keep` holds what is there so far. `other` draws in place of WebGL 2 if it is given,
 * with the same `ready`, `draw`, `finer` and `whole` as a Card.
 */
export function drawn(kind, state, windows, what, other = null) {
  if (state.still || typeof document === "undefined") return null;
  const card = other ?? (hasCard() ? Card.get(kind) : null);
  if (!card) return null;
  const { keep, again, w, h } = state;
  if (!card.ready()) {
    again?.(); // or a picture that stands still would never get the rest of its sky
    return undefined;
  }
  const scene = { windows, scene: what, w, h, ratio: Math.min(state.ratio, 2) };
  const key = `${other ? "other" : ""}${JSON.stringify(scene)}`;
  const same = keep.sheet?.key === key;
  if (same && (keep.sheet.done || performance.now() >= keep.sheet.from)) {
    const image = keep.sheet.done ? keep.sheet.canvas : card.finer(keep.sheet);
    if (!keep.sheet.done) again?.();
    return image;
  }
  const quick = card.draw(scene);
  if (same) return quick;
  clearTimeout(keep.wait);
  keep.sheet = null;
  if (quick && again && !card.whole) {
    keep.sheet = { ...scene, key, from: performance.now() + SETTLED };
    keep.wait = setTimeout(again, SETTLED + 1);
  }
  return quick;
}
