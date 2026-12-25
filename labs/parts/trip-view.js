// The four windows of the warp trip on the graphics card: for each pixel a ray followed back through the bubble's wall, by the same steps as
// Voyage::optics_until in crates/grkit-exotic/src/voyage.rs, in single precision, and painted as Palette::trip in paint.rs does it. The scene, the sky's
// clouds and stars and the colours of blackbodies come from GRKit (kit/gr.js). Without WebGL 2 the lab shows the pixels that GRKit makes itself, coarser.
// labs/tools/check_trip_shader.mjs holds the card's rays against GRKit's in double.

import * as gr from "../kit/gr.js";
import { VERTEX, program } from "./lens-view.js";

const CLOUDS = [1024, 512]; // pixels of the map of the sky
const SLICE = 32; // rows of it that are worked out at once
const STARS = 128; // stars in a row of their texture
const HEAT = { from: 100, to: 1e6, n: 1024 }; // K, for the table of blackbodies
/** Steps for the time in which the fastest light crosses the wall, as `fine` is for gr.look. */
export const FINE = 8;
const MOVING = 14; // milliseconds that a picture may take while things move
const RESTING = 25; // and a strip of one that stands still
const SETTLED = 150; // milliseconds without a change after which it counts as standing still

/** `test`: 1 gives out what a ray ends on, when its light left and its frequency, 2 its direction, instead of a colour. */
export const fragment = (test = 0) => `#version 300 es
precision highp float;
precision highp int;
precision highp sampler2D;
uniform vec2 corner, size, half_;    // the window on the canvas, and tan of half of what it shows
uniform vec3 eye, look, right, up;
uniform bool aboard, natario;
uniform float T, v, len, inner, outer, ship, ramp, stop;
uniform vec4 worlds[2];
uniform sampler2D clouds, cells, stars, heat;
out vec4 colour;
const float PI = 3.14159265358979, HELD = 2e3; // light lowered below a thousandth is black
const int DARK = 0, SKY = 1, SHIP = 2, ORIGIN = 3;
struct Seen { int what; vec3 dir; float g, left; };
const Seen NONE = Seen(DARK, vec3(0.), 0., 0.);

// --- the trip: its speed and the ship's place
float speed(float t) {
  if (!(t > 0. && t < stop)) return 0.;
  float s = t < ramp ? t / ramp : t > stop - ramp ? (stop - t) / ramp : 1.;
  return v * s * s * s * (10. - s * (15. - 6. * s));
}
float begun(float t) {
  float s = t / ramp;
  return v * ramp * s * s * s * s * (2.5 - s * (3. - s));
}
float place(float t) {
  if (t <= 0.) return 0.;
  if (t < ramp) return begun(t);
  if (t <= stop - ramp) return v * (t - .5 * ramp);
  return t < stop ? len - begun(stop - t) : len;
}
/* the flow b of the bubble at x from the ship, and the gradient of b.p: drag() in bubble.rs */
vec3 drag(float t, vec3 x, vec3 p, out vec3 b) {
  float now = speed(t), r = length(x), w = outer - inner;
  float q = clamp((outer - r) / w, 0., 1.), k = q * (1. - q), q2 = q * q, h0 = 1. / r;
  float prof = q2 * q2 * (35. - q * (84. - q * (70. - 20. * q)));
  float d1 = -140. * k * k * k / w, h = .5 * d1 * h0;
  if (!natario) {
    b = vec3(now * prof, 0., 0.);
    return 2. * now * h * p.x * x;
  }
  float hr = .5 * (420. * k * k * (1. - 2. * q) / (w * w) - d1 * h0) * h0 * h0;
  float rho2 = dot(x.yz, x.yz), side = dot(x.yz, p.yz), vh = now * h;
  float both = now * ((2. * h + hr * rho2) * p.x - hr * x.x * side);
  b = vec3(now * (prof + h * rho2), -vh * x.x * x.yz);
  return both * x + vh * vec3(-side, 2. * x.yz * p.x - x.x * p.yz);
}

// --- balls and lines
/* the first s > 0 with |x + c s| = r from outside, or -1 */
float first(vec3 x, vec3 c, float r) {
  float c2 = dot(c, c), xc = dot(x, c);
  if (xc >= 0.) return -1.;
  vec3 m = cross(x, c);
  float d = r * r * c2 - dot(m, m);
  return d < 0. ? -1. : (dot(x, x) - r * r) / (-xc + sqrt(d));
}
bool world(float t, vec3 x, vec3 n, float size, float span, out Seen hit) {
  bool found = false;
  for (int k = 0; k < 2; k++) {
    vec3 y = x - worlds[k].xyz;
    float s = first(y, -n, worlds[k].w);
    if (s >= 0. && s <= span) {
      span = s;
      found = true;
      hit = Seen(ORIGIN + k, (y - n * s) / worlds[k].w, 1. / size, t - s);
    }
  }
  return found;
}
/* how far to the ship, or -1 */
float shipAt(float t, vec3 x, vec3 n, float size, out Seen hit) {
  float s = dot(x, x) <= ship * ship ? -1. : first(x, -n, ship);
  if (s >= 0.) hit = Seen(SHIP, (x - n * s) / ship, 1. / size, t - s);
  return s;
}
/* how long a ray outside the bubble flies back before it touches it, or -1 */
float approach(float t0, vec3 x, vec3 n) {
  float c2 = dot(n.yz, n.yz), xc = dot(x.yz, n.yz), away = x.y * n.z - x.z * n.y;
  if (dot(x.yz, x.yz) > outer * outer && (xc <= 0. || away * away > c2 * outer * outer)) return -1.;
  float start = place(t0), s = max(t0 - stop, 0.);
  for (int i = 0; i < 160; i++) {
    float t = t0 - s;
    if (t <= 0.) return -1.;
    vec3 y = x - n * s;
    y.x += start - place(t);
    vec3 rate = vec3(speed(t), 0., 0.) - n;
    if (t > ramp && t <= stop - ramp) {
      float h = first(y, rate, outer);
      if (h >= 0. && t - h >= ramp) return s + h;
      s = t0 - ramp + 1e-5;
      continue;
    }
    float gap = length(y) - outer;
    if (gap <= 1e-5) {
      if (dot(y, rate) < 0.) return s;
      s += 1e-3;
      continue;
    }
    float h = max(gap, 1e-5) / (1. + v);
    if (t > stop - ramp) h = min(h, t - (stop - ramp) + 1e-5);
    s += max(h, 1e-5);
  }
  return -1.;
}

// --- a ray back through the wall, by steps of fourth order; false if it is held there
bool wall(inout float t, inout vec3 x, inout vec3 p) {
  float h0 = (outer - inner) / (${FINE.toFixed(1)} * (1. + v));
  for (int i = 0; i < 2400; i++) {
    float h = min(h0, t), m = t - .5 * h;
    vec3 b, y, q;
    vec3 g1 = drag(t, x, p, b), k1 = vec3(speed(t), 0., 0.) - b - normalize(p);
    y = x + .5 * h * k1, q = p + .5 * h * g1;
    vec3 g2 = drag(m, y, q, b), k2 = vec3(speed(m), 0., 0.) - b - normalize(q);
    y = x + .5 * h * k2, q = p + .5 * h * g2;
    vec3 g3 = drag(m, y, q, b), k3 = vec3(speed(m), 0., 0.) - b - normalize(q);
    y = x + h * k3, q = p + h * g3;
    vec3 g4 = drag(t - h, y, q, b), k4 = vec3(speed(t - h), 0., 0.) - b - normalize(q);
    x += h / 6. * (k1 + 2. * (k2 + k3) + k4);
    p += h / 6. * (g1 + 2. * (g2 + g3) + g4);
    t = h < h0 ? 0. : t - h;
    if (!(dot(p, p) < HELD * HELD)) return false;
    float r2 = dot(x, x);
    if (t <= 0. || r2 <= inner * inner) return true;
    if (r2 >= outer * outer && dot(x, vec3(speed(t), 0., 0.) - normalize(p)) > 0.) return true;
  }
  return false;
}
Seen follow(vec3 d) {
  float t = T;
  vec3 x = aboard ? vec3(0.) : eye - vec3(place(T), 0., 0.), p = -d;
  Seen hit;
  for (int i = 0; i < 40; i++) {
    float size = length(p);
    if (!(size < HELD)) return NONE;
    vec3 n = p / size;
    float r2 = dot(x, x), here = place(t);
    if (t > 0. && r2 <= inner * inner) {
      // flat inside: the ship, or straight across to the wall
      if (shipAt(t, x, n, size, hit) >= 0.) return hit;
      float xc = dot(x, n), s = xc + sqrt(max(xc * xc + inner * inner - r2, 0.));
      t -= s;
      x -= n * s;
      x *= (1. + 1e-6) * inner / length(x);
      continue;
    }
    if (t > 0. && t <= stop && r2 < outer * outer * (1. - 1e-6)) {
      if (!wall(t, x, p)) return NONE;
      continue;
    }
    vec3 at = x + vec3(here, 0., 0.);
    if (t <= 0.) {
      // before the start: everything at rest
      Seen other;
      float s = shipAt(t, x, n, size, hit);
      if (world(t, at, n, size, s >= 0. ? s : 1e9, other)) return other;
      if (s < 0.) hit = Seen(SKY, -n, 1. / size, -1e9); // WebGL has no ?: between structures
      return hit;
    }
    if (t > stop) {
      Seen other;
      float s = shipAt(t, x, n, size, hit);
      if (s >= 0. && t - s >= stop) {
        if (world(t, at, n, size, s, other)) hit = other;
        return hit;
      }
      float span = t - stop;
      vec3 y = x - n * span;
      if (dot(y, y) < outer * outer) {
        // the bubble goes while the ray is where it was
        if (world(t, at, n, size, span, hit)) return hit;
        t = stop;
        x = y;
        continue;
      }
    }
    float touch = approach(t, x, n), span = touch >= 0. ? touch : t;
    if (world(t, at, n, size, span, hit)) return hit;
    x -= n * span;
    x.x += here - place(t - span);
    t = touch >= 0. ? t - span : 0.;
    if (touch >= 0. && !wall(t, x, p)) return NONE;
  }
  return NONE;
}

// --- paint
/* linear sRGB over its luminance, and ln of that */
vec4 black(float t) {
  float u = clamp(log(t / ${HEAT.from.toFixed(1)}) / ${Math.log(HEAT.to / HEAT.from)}, 0., 1.) * ${(HEAT.n - 1).toFixed(1)};
  int i = min(int(u), ${HEAT.n - 2});
  return mix(texelFetch(heat, ivec2(i, 0), 0), texelFetch(heat, ivec2(i + 1, 0), 0), u - float(i));
}
vec3 glow(float lum, float t, float g) {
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
vec3 sky(vec3 d, float g) {
  vec4 cloud = map(d);
  vec3 c = glow(cloud.r, 1e4 * cloud.g, g) + glow(.1 * lines(d, 15., .16), 14000., g);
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
vec3 ball(vec3 d, float t, float g) {
  float k = map(d).b * (1. - .7 * lines(d, 15., .55)) * (1. - .8 * lines(d, 45., 1.1));
  return glow(k, t, g);
}
vec3 hull(vec3 d, float g) {
  float lat = degrees(asin(clamp(d.x, -1., 1.)));
  return glow(abs(lat) > 62. ? 1.4 : sin(radians(lat) * 9.) > 0. ? .9 : .22, lat > 0. ? 4500. : 9600., g);
}
vec3 paint(Seen h) {
  if (h.what == DARK || h.g < 1e-3) return vec3(0.);
  if (h.what == SKY) return sky(h.dir, h.g);
  if (h.what == SHIP) return hull(h.dir, h.g);
  float a = -2. * PI * h.left / 12.; // the ink turns once in 12 seconds
  vec3 d = vec3(cos(a) * h.dir.x - sin(a) * h.dir.y, sin(a) * h.dir.x + cos(a) * h.dir.y, h.dir.z);
  return ball(d, h.what == ORIGIN ? 9500. : 3600., h.g);
}
vec3 tone(vec3 c) {
  float y = max(dot(c, vec3(.2126, .7152, .0722)), 1e-9), light = log(1. + 6. * y) / log(361.);
  vec3 q = max(c / y * light, 0.);
  float top = max(q.r, max(q.g, q.b)), full = min(light, 1.);
  if (top > 1.) q = clamp(full + (q - full) * clamp((full - 1.) / (full - top - 1e-6), 0., 1.), 0., 1.);
  return mix(12.92 * q, 1.055 * pow(max(q, 1e-9), vec3(1. / 2.4)) - .055, step(.0031308, q));
}
void main() {
  vec2 at = ((gl_FragCoord.xy - corner) / size * 2. - 1.) * half_;
  Seen h = follow(normalize(look + at.x * right + at.y * up));
  ${["colour = vec4(tone(paint(h)), 1.);", "colour = vec4(float(h.what), h.left, h.g, 1.);", "colour = vec4(h.dir, 1.);"][test]}
}`;

/** The uniforms of one view, with `half` as tan of half the view: what the lab and the check both set. */
export function uniforms({ v, length, natario, view, t }) {
  const s = gr.scene({ v, length, view });
  return {
    wide: s.wide,
    set: { eye: s.eye ?? [0, 0, 0], look: s.look, right: s.right, up: s.up, aboard: !s.eye, natario, T: t, v, len: length, inner: s.inner, outer: s.outer, ship: s.ship, ramp: s.ramp, stop: s.stop, worlds: s.worlds },
  };
}

/** Whether this thread has a card at all, so that nobody works out pixels that nobody needs. */
export const hasCard = () => (hasCard.is ??= (() => {
  try {
    return Boolean((typeof OffscreenCanvas === "undefined" ? document.createElement("canvas") : new OffscreenCanvas(1, 1)).getContext("webgl2"));
  } catch {
    return false;
  }
})());

/** One for a page, as in lens-view.js. */
class Card {
  static #one;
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
        console.error(e); // GRKit's own pixels do
      }
    }
    return this.#one;
  }
  #rows = 0; // of the clouds that are there
  #turn = 0;
  share = 1; // of the pixels that the screen has, each way: less where the card is slow
  pace = 1e3; // pixels in a millisecond, as last measured
  constructor(canvas, gl) {
    Object.assign(this, { canvas, gl });
    this.program = program(gl, VERTEX, fragment());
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
  #window(one, trip, [wide, high], [x, y]) {
    const { gl } = this;
    const { wide: half, set } = uniforms({ ...trip, view: one.view });
    gl.uniform2f(this.where("corner"), -x, -y);
    gl.uniform2f(this.where("size"), wide, high);
    // the camera's picture is 16 by 9, and fills the window
    const unit = Math.max(one.w / 16, one.h / 9);
    gl.uniform2f(this.where("half_"), (half * one.w) / (16 * unit), (half * one.h) / (16 * unit));
    for (const [name, value] of Object.entries(set)) {
      if (name === "worlds") gl.uniform4fv(this.where("worlds[0]"), value.flat());
      else if (Array.isArray(value)) gl.uniform3f(this.where(name), ...value);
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
  draw({ windows, trip, w, h, ratio }) {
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
      this.#window(one, trip, [wide, high], [-x, -y]);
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
    const { windows, trip, w, h, ratio } = sheet;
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
    this.#window(one, trip, [wide, high], [0, high - sheet.rows - rows]);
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
function clouds(row, rows) {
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
 * The windows in the best quality that this device has, as an image for all of the picture. Null where the lab has to use GRKit's own
 * pixels, and undefined where it has to for a moment only.
 * A slow card draws fewer pixels while things move. Once nothing has moved for a moment, it works out every pixel of the screen, a strip at a time:
 * `state.again` asks for the picture to be drawn once more, and `state.keep` holds what is there so far.
 */
export function windowsOn(state, windows, trip) {
  if (state.still || typeof document === "undefined" || !hasCard()) return null;
  const card = Card.get();
  if (!card) return null;
  const { keep, again, w, h } = state;
  if (!card.ready()) {
    again?.(); // or a picture that stands still would never get the rest of its sky
    return undefined;
  }
  const scene = { windows, trip, w, h, ratio: Math.min(state.ratio, 2) };
  const key = JSON.stringify(scene);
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
