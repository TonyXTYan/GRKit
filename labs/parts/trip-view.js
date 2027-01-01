// The four windows of the warp trip on the graphics card: for each pixel a ray followed back through the bubble's wall, by the same steps as
// Voyage::optics_until in crates/grkit-exotic/src/voyage.rs, in single precision, and painted as Palette::trip in paint.rs does it. The scene, the sky's
// clouds and stars and the colours of blackbodies come from GRKit (kit/gr.js). Without WebGL 2 the lab shows the pixels that GRKit makes itself, coarser.
// labs/tools/check_trip_shader.mjs holds the card's rays against GRKit's in double.

import * as gr from "../kit/gr.js";
import { SAMPLERS, SKY, TONE, drawn } from "./card.js";

/** Steps for the time in which the fastest light crosses the wall, as `fine` is for gr.look. Natário's wall turns light harder astern, and gets half as many again. */
export const FINE = 8;

/** A number as GLSL has it. */
const F = (x) => (Number.isInteger(x) ? `${x}.` : String(x));
/** The ship of grkit-exotic's hull.rs in GLSL: where a ray first meets it, and its ink. The outline comes from GRKit, in units of the ball that it fits into. */
function shape() {
  const { profile, fin, lamp } = gr.hull();
  const n = profile.length;
  const pairs = (list) => `vec2[${list.length}](${list.map((p) => `vec2(${p.map(F).join(", ")})`).join(", ")})`;
  const size = Math.hypot(...lamp);
  return `const vec2 BODY[${n}] = ${pairs(profile)}, FIN[4] = ${pairs(fin)};
const vec3 LAMP = vec3(${lamp.map((x) => F(x / size)).join(", ")});
const float SEAM = 3e-3, HALF = .70710678;
/* how far along to the hull from a point of the ball round it, or -1 */
float meet(vec3 y, vec3 c) {
  float best = 1e9, a0 = dot(c.yz, c.yz), b0 = dot(y.yz, c.yz), c0 = dot(y.yz, y.yz);
  for (int i = 0; i < ${n - 1}; i++) {
    vec2 p = BODY[i], o = BODY[i + 1];
    float m = (p.y - o.y) / (p.x - o.x), r = o.y + m * (y.x - o.x);
    float a = a0 - m * m * c.x * c.x, b = b0 - m * r * c.x, k = c0 - r * r, d = b * b - a * k;
    if (d < 0.) continue;
    float q = -(b + (b < 0. ? -1. : 1.) * sqrt(d));
    vec2 s = vec2(q / a, k / q), z = y.x + c.x * s;
    if (s.x >= 0. && z.x >= o.x && z.x <= p.x) best = min(best, s.x);
    if (s.y >= 0. && z.y >= o.x && z.y <= p.x) best = min(best, s.y);
  }
  vec2 stern = BODY[${n - 1}];
  float s = (stern.x - y.x) / c.x;
  vec2 on = y.yz + c.yz * s;
  if (s >= 0. && dot(on, on) <= stern.y * stern.y) best = min(best, s);
  for (int i = 0; i < 2; i++) {
    float w = i == 0 ? HALF : -HALF;
    s = -(y.y * HALF - y.z * w) / (c.y * HALF - c.z * w);
    on = y.yz + c.yz * s;
    float z = y.x + c.x * s, h = abs(on.x * w + on.y * HALF);
    float home = FIN[3].x + (h - FIN[3].y) * (FIN[2].x - FIN[3].x) / (FIN[2].y - FIN[3].y);
    float front = h < FIN[0].y ? FIN[0].x : FIN[0].x + (h - FIN[0].y) * (FIN[1].x - FIN[0].x) / (FIN[1].y - FIN[0].y);
    if (s >= 0. && h >= FIN[3].y && h <= FIN[1].y && z <= front && z >= home) best = min(best, s);
  }
  return best < 1e8 ? best : -1.;
}
/* luminance and temperature at a point of it */
vec2 ink(vec3 p) {
  float h = length(p.yz), r = 0., m = 0., stern = BODY[${n - 1}].x + SEAM;
  for (int i = ${n - 2}; i >= 0; i--) if (p.x >= BODY[i + 1].x) {
    m = (BODY[i].y - BODY[i + 1].y) / (BODY[i].x - BODY[i + 1].x);
    r = BODY[i + 1].y + m * (p.x - BODY[i + 1].x);
  }
  if (h > r + SEAM && p.x > stern) return vec2((h > FIN[1].y - .05 ? 1.5 : 1.) * (.25 + .75 * abs(p.z * LAMP.y - p.y * LAMP.z) / h), 11000.);
  if (p.x < stern) return h > .07 && h < .125 ? vec2(1.9, 9000.) : vec2(.06, 6000.);
  float shade = .16 + .84 * max(dot(normalize(vec3(-m, p.yz / max(h, 1e-9))), LAMP), 0.);
  if (p.x > .52) return vec2(1.25 * shade, 3600.);
  if (p.x < -.5) return vec2(.4 * shade, 6400.);
  float turn = atan(p.y, p.z) * 2. / PI, off = abs(turn - floor(turn + .5));
  if (p.x > .38 && p.x < .44 && fract(3. * turn) < .6) return vec2(1.6, 5200.);
  bool dark = fract((p.x + .3 * off) / .24) < .4 && p.x < .32;
  return vec2((dark ? .1 : 1.) * shade, 6400.);
}
`;
}

/** `test`: 1 gives out what a ray ends on, when its light left and its frequency, 2 its direction, instead of a colour. */
export const fragment = (test = 0) => `#version 300 es
precision highp float;
precision highp int;
precision highp sampler2D;
uniform vec2 corner, size, half_;    // the window on the canvas, and tan of half of what it shows
uniform vec3 eye, look, right, up;
uniform bool aboard, natario, grid, plan; // plan: no light under way, but where everything is at T
uniform float shift;                 // as gr.SHIFTS counts them
uniform float T, v, len, inner, outer, ship, ramp, stop;
uniform vec4 worlds[2];
${SAMPLERS}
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
${shape()}/* how far to the ship, or -1 */
float shipAt(float t, vec3 x, vec3 n, float size, out Seen hit) {
  float s = dot(x, x) <= ship * ship ? -1. : first(x, -n, ship);
  if (s < 0.) return s;
  vec3 y = (x - n * s) / ship;
  float more = meet(y, -n);
  if (more < 0.) return more;
  s += ship * more;
  hit = Seen(SHIP, y - n * more, 1. / size, t - s);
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
  float h0 = (outer - inner) / ((natario ? ${F(1.5 * FINE)} : ${F(FINE)}) * (1. + v));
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
/* what stands on a line along the camera's axis at the moment T: Voyage::now, and the plan of trip::ray */
Seen now(vec3 d) {
  vec3 x = eye - eye.y * d / d.y;
  x.y = eye.y;
  Seen hit = NONE, other;
  vec3 y = x - vec3(place(T), 0., 0.);
  float s = shipAt(T, y, -look, 1., hit);
  if (s < 0.) hit = NONE;
  if (world(T, x, -look, 1., s >= 0. ? s : 1e9, other)) hit = other;
  hit.left = T;
  return hit;
}

// --- paint
${SKY}vec3 ball(vec3 d, float t, float g) {
  float k = map(d).b * (1. - .7 * lines(d, 15., .55)) * (1. - .8 * lines(d, 45., 1.1));
  return glow(k, t, g);
}
vec3 paint(Seen h) {
  if (h.what == DARK || h.g < 1e-3) return vec3(0.);
  float g = shift > 1.5 ? 1. : h.g;
  even = shift == 1.;
  if (h.what == SKY) return sky(h.dir, g, grid ? 1. : 0.);
  if (h.what == SHIP) {
    vec2 on = ink(h.dir);
    return glow(on.x, on.y, g);
  }
  float a = -2. * PI * h.left / 12.; // the ink turns once in 12 seconds
  vec3 d = vec3(cos(a) * h.dir.x - sin(a) * h.dir.y, sin(a) * h.dir.x + cos(a) * h.dir.y, h.dir.z);
  return ball(d, h.what == ORIGIN ? 9500. : 3600., g);
}
${TONE}/* a colour for the frequency ratio, as light as the thing is at rest: Palette::chart in paint.rs */
vec3 chart(Seen h, vec3 c) {
  if (h.what == DARK || h.g < 1e-3) return vec3(0.);
  float x = clamp(.5 * log2(h.g), -1., 1.), light = .26 + .6 * dot(c, vec3(.2126, .7152, .0722));
  float hue = radians(x > 0. ? 255. : 28.), chroma = .17 * pow(abs(x), .55) * min(4. * light * (1.15 - light), 1.);
  vec2 ab = chroma * vec2(cos(hue), sin(hue));
  vec3 q = light + vec3(dot(ab, vec2(.3963377774, .2158037573)), dot(ab, vec2(-.1055613458, -.0638541728)), dot(ab, vec2(-.0894841775, -1.291485548)));
  q = q * q * q;
  q = clamp(vec3(dot(q, vec3(4.0767416621, -3.3077115913, .2309699292)), dot(q, vec3(-1.2684380046, 2.6097574011, -.3413193965)), dot(q, vec3(-.0041960863, -.7034186147, 1.707614701))), 0., 1.);
  return mix(12.92 * q, 1.055 * pow(max(q, 1e-9), vec3(1. / 2.4)) - .055, step(.0031308, q));
}
void main() {
  vec2 at = ((gl_FragCoord.xy - corner) / size * 2. - 1.) * half_;
  vec3 d = normalize(look + at.x * right + at.y * up);
  Seen h = NONE;
  if (plan) h = now(d); else h = follow(d);
  ${["vec3 c = tone(paint(h));\n  colour = vec4(shift == 2. ? chart(h, c) : c, 1.);", "colour = vec4(float(h.what), h.left, h.g, 1.);", "colour = vec4(h.dir, 1.);"][test]}
}`;

/** The uniforms of one view, with `half` as tan of half the view: what the lab and the check both set. */
export function uniforms({ v, length, natario, view, t, wide = 90, shift = "seen", grid = true }) {
  const s = gr.scene({ v, length, view, wide });
  return {
    wide: s.wide,
    set: { eye: s.eye ?? [0, 0, 0], look: s.look, right: s.right, up: s.up, aboard: !s.eye, plan: view === "plan", natario, grid, shift: gr.shiftOf(view, shift), T: t, v, len: length, inner: s.inner, outer: s.outer, ship: s.ship, ramp: s.ramp, stop: s.stop, worlds: s.worlds },
  };
}

const TRIP = {
  get source() { return fragment(); }, // once GRKit is there, which has the ship's outline
  uniforms(trip, { view, w, h }) {
    const { wide, set } = uniforms({ ...trip, view });
    const unit = Math.max(w / 16, h / 9); // the camera's picture is 16 by 9, and fills the window
    return { half: [(wide * w) / (16 * unit), (wide * h) / (16 * unit)], set };
  },
};
/** The windows of the trip, `{ view, x, y, w, h }` each, as drawn() in card.js gives them. */
export const windowsOn = (state, windows, trip) => drawn(TRIP, state, windows, trip);
