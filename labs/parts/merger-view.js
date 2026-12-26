// What an eye near two merging black holes sees, on the graphics card: for each pixel a ray followed back through the metric of both holes, by the same steps
// as Coalescence::trace in crates/grkit-methods/src/coalescence.rs, in single precision. The scene and the holes' way come from GRKit (kit/gr.js), and so
// does the sky (card.js). Without WebGL 2 the lab shows the pixels that GRKit makes itself, coarser.
// labs/tools/check_merger_shader.mjs holds the card's rays against GRKit's in double.

import * as gr from "../kit/gr.js";
import { SAMPLERS, SKY, TONE, drawn } from "./card.js";

const ROW = 1024; // samples of the way in a row of its texture
/** Steps of a ray as a share of the way to the nearer hole, as `fine` is for gr.mergerLook. */
export const STEPS = { long: 0.3, usual: 0.2, short: 0.1 };
/** The shape of GRKit's own pictures, which fill a window: the window's lesser side is the view's as long as its shape lies between a square and this. */
export const SHAPE = 1.5;

/** `test`: 1 gives out the direction in which a ray left, or zeros for a hole, instead of a colour. */
export const fragment = (test = 0) => `#version 300 es
precision highp float;
precision highp int;
precision highp sampler2D;
uniform vec2 corner, size, half_;    // the window on the canvas, and tan of half of what it shows
uniform vec3 at, ahead, right, up, lower[4];
uniform vec2 m, a, edge;             // both masses, spins over mass, and radii within which a ray counts as captured
uniform vec3 left;                   // the same of the one that is left
uniform float fine;                  // STEPS
uniform float share, span, base, frac_, step_; // how far they have joined at the eye's time, and where that is in the way
uniform sampler2D way;
${SAMPLERS}
out vec4 colour;
const float PI = 3.14159265358979, SKY = 150., OLDEST = 260., HANGS = 60.;

struct Two { vec2 at[2], v[2]; vec2 m, a, edge; };
/* both holes at the time s after the eye's */
Two two(float s) {
  float u = frac_ + s / step_, whole = floor(u), h = u - whole;
  int k = int(base) + int(whole);
  vec4 p = texelFetch(way, ivec2(k % ${ROW}, k / ${ROW}), 0), q = texelFetch(way, ivec2((k + 1) % ${ROW}, (k + 1) / ${ROW}), 0);
  // the cubic through both places with both rates
  vec2 d = q.xy - p.xy, r0 = step_ * p.zw, r1 = step_ * q.zw, c2 = 3. * d - 2. * r0 - r1, c3 = r0 + r1 - 2. * d;
  vec2 place = p.xy + h * (r0 + h * (c2 + h * c3)), rate = (r0 + h * (2. * c2 + h * 3. * c3)) / step_;
  float w = clamp(share + s / span, 0., 1.);
  w *= w * (3. - 2. * w);
  Two t;
  t.at[0] = -m.y * place;
  t.at[1] = m.x * place;
  t.v[0] = -m.y * rate;
  t.v[1] = m.x * rate;
  t.m = m * (1. + w * (left.x - 1.));
  t.a = mix(a, vec2(left.y), w);
  t.edge = mix(edge, vec2(left.z), w);
  return t;
}
/* one term f l l of the metric, in the frame of the coordinates */
struct Term { vec3 v, l, own; float gamma, kappa, f, l0, m, a, r; };
Term term(vec2 z, vec2 rate, float m_, float a_, vec3 x) {
  Term t;
  t.v = vec3(rate, 0.);
  t.m = m_;
  t.a = a_;
  vec3 d = x - vec3(z, 0.);
  t.gamma = inversesqrt(1. - dot(rate, rate));
  t.kappa = t.gamma * t.gamma / (t.gamma + 1.);
  t.own = d + t.kappa * dot(t.v, d) * t.v;
  float a2 = a_ * a_, e = dot(t.own, t.own) - a2, r2 = .5 * (e + sqrt(e * e + 4. * a2 * t.own.z * t.own.z)), r = sqrt(r2);
  vec3 n = vec3((r * t.own.xy + a_ * vec2(t.own.y, -t.own.x)) / (r2 + a2), t.own.z / r);
  float along = dot(t.v, n);
  t.r = r;
  t.f = 2. * m_ * r2 * r / (r2 * r2 + a2 * t.own.z * t.own.z);
  t.l0 = t.gamma * (1. - along);
  t.l = n + (t.kappa * along - t.gamma) * t.v;
  return t;
}
/* the gradient of f (l.u)^2 / 2 at fixed u */
vec3 pull(Term t, float u0, vec3 u) {
  vec3 x = t.own;
  float a = t.a, r = t.r, along = dot(t.v, u);
  float w0 = t.gamma * (u0 - along);
  vec3 w = u + (t.kappa * along - t.gamma * u0) * t.v;
  float r2 = r * r, a2 = a * a, q = 1. / (r2 + a2), s = 1. / (r2 * r2 + a2 * x.z * x.z);
  float flat_ = dot(x.xy, w.xy), turn = r * flat_ + a * (x.y * w.x - x.x * w.y);
  float lu = w0 + turn * q + x.z * w.z / r;
  float dl = flat_ * q - 2. * r * turn * q * q - x.z * w.z / r2;
  float df = 2. * t.m * r2 * s * (3. - 4. * r2 * r2 * s), dz = -2. * t.f * a2 * x.z * s;
  float by = lu * (.5 * lu * df + t.f * dl), k = t.f * lu, rx = r2 * r * s;
  vec3 g = vec3(k * (r * w.xy + a * vec2(-w.y, w.x)) * q + by * rx * x.xy, k * w.z / r + .5 * lu * lu * dz + by * x.z * r * (r2 + a2) * s);
  return g + t.kappa * dot(t.v, g) * t.v;
}
/* dx/dt and dp/dt of light at x with the momentum p */
void flow(Two h, vec3 x, vec3 p, out vec3 dx, out vec3 dp) {
  Term s = term(h.at[0], h.v[0], h.m.x, h.a.x, x), t = term(h.at[1], h.v[1], h.m.y, h.a.y, x);
  float c = dot(s.l, t.l) - s.l0 * t.l0, ff = s.f * t.f, d = 1. / (1. - c * c * ff);
  float fa = s.f * d, fb = t.f * d, fc = c * ff * d, pa = dot(s.l, p), pb = dot(t.l, p);
  float qa = 1. + fa * s.l0 * s.l0 + fb * t.l0 * t.l0 - 2. * fc * s.l0 * t.l0;
  float qb = fa * pa * s.l0 + fb * pb * t.l0 - fc * (pa * t.l0 + pb * s.l0);
  float qc = fa * pa * pa + fb * pb * pb - 2. * fc * pa * pb - dot(p, p);
  float pt = (qb - sqrt(qb * qb - qa * qc)) / qa;
  float ga = pa - s.l0 * pt, gb = pb - t.l0 * pt, wa = fa * ga - fc * gb, wb = fb * gb - fc * ga;
  float u0 = -pt + wa * s.l0 + wb * t.l0;
  vec3 u = p - wa * s.l - wb * t.l;
  dx = u / u0;
  dp = (pull(s, u0, u) + pull(t, u0, u)) / u0;
}
/* where the light came from that arrives from the direction d of the eye's; false for out of a hole */
bool follow(vec3 d, out vec3 from) {
  vec3 x = at, p = lower[0] - d.x * lower[1] - d.y * lower[2] - d.z * lower[3];
  float s = 0.;
  Two now = two(0.);
  float far = length(at);
  from = vec3(0.);
  for (int i = 0; i < 1500; i++) {
    float da = length(x - vec3(now.at[0], 0.)), db = length(x - vec3(now.at[1], 0.));
    float k = s < -far - HANGS ? 2. : 1.; // what has hung about close to a hole for long does not come away any more
    if (da < k * now.edge.x || db < k * now.edge.y || s < -far - OLDEST) return false;
    vec3 x1, p1, x2, p2, x3, p3, x4, p4;
    flow(now, x, p, x1, p1);
    if (dot(x, x) > SKY * SKY && dot(x, x1) < 0.) {
      from = -normalize(x1);
      return true;
    }
    float h = -fine * min(da, db);
    Two mid = two(s + .5 * h);
    flow(mid, x + .5 * h * x1, p + .5 * h * p1, x2, p2);
    flow(mid, x + .5 * h * x2, p + .5 * h * p2, x3, p3);
    now = two(s + h);
    flow(now, x + h * x3, p + h * p3, x4, p4);
    x += h / 6. * (x1 + 2. * (x2 + x3) + x4);
    p = normalize(p + h / 6. * (p1 + 2. * (p2 + p3) + p4));
    s += h;
    if (!(dot(x, x) < 1e6 && dot(p, p) < 2.)) return false;
  }
  return false;
}
${SKY}${TONE}void main() {
  vec2 q = ((gl_FragCoord.xy - corner) / size * 2. - 1.) * half_;
  vec3 from;
  bool open = follow(normalize(ahead + q.x * right + q.y * up), from);
  ${["colour = vec4(open ? tone(sky(from, 1.)) : vec3(0.), 1.);", "colour = vec4(from, 1.);"][test]}
}`;

/** The holes' way as a texture. */
export function wayOf() {
  const { from, step, rows } = gr.mergerWay();
  const h = Math.ceil(rows.length / 4 / ROW);
  const data = new Float32Array(4 * ROW * h);
  data.set(rows);
  return { from, step, count: rows.length / 4, w: ROW, h, data };
}
/** The uniforms of a view `w` by `h` on `{ binary, t, tilt, turn, far, half, fine }`, `t` being the moment of the binary's signal: what the lab and the check both set. */
export function uniforms({ binary, half, fine, ...eye }, { w, h }, way) {
  gr.merger(binary);
  const s = gr.mergerScene(eye);
  const u = (s.t - way.from) / way.step;
  const base = Math.min(Math.max(Math.floor(u), 0), way.count - 2);
  const span = s.blend[1] - s.blend[0];
  const unit = Math.max(w / SHAPE, h);
  const { at, ahead, right, up, lower, m, a, edge, left } = s;
  return { half: [(half * w) / unit, (half * h) / unit], set: { fine, at, ahead, right, up, lower, m, a, edge, left, share: (s.t - s.blend[0]) / span, span, base, frac_: u - base, step_: way.step } };
}

let last = null;
/** The same of a binary, made once. */
export function wayFor(binary) {
  const { key } = gr.merger(binary);
  return (last = last?.key === key ? last : { ...wayOf(), key });
}

let laid = null; // the way that is on the card
const MERGER = {
  source: fragment(),
  before(card, { binary }, unit) {
    const { key } = gr.merger(binary);
    if (laid?.card === card && laid.key === key) return;
    const { gl } = card;
    const it = wayFor(binary);
    gl.activeTexture(gl.TEXTURE0 + unit);
    if (laid?.card === card) gl.deleteTexture(laid.texture);
    const texture = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, texture);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA32F, it.w, it.h, 0, gl.RGBA, gl.FLOAT, it.data);
    for (const k of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, k, gl.NEAREST);
    gl.uniform1i(card.where("way"), unit);
    laid = { ...it, data: null, card, key, texture };
  },
  uniforms: (scene, window) => uniforms(scene, window, laid),
};
/** One window `{ x, y, w, h }` on such a scene, as drawn() in card.js gives it. `card` is the one of merger-gpu.js, or null for WebGL 2. */
export const windowOn = (state, window, scene, card) => drawn(MERGER, state, [window], scene, card);
