// What an eye near two merging black holes sees, on the graphics card: for each pixel a ray followed back through the metric of both holes, by the same steps
// as Coalescence::trace in crates/grkit-methods/src/coalescence.rs, in single precision. The scene and the holes' way come from GRKit (kit/gr.js), and so
// does the sky (card.js). Without WebGL 2 the lab shows the pixels that GRKit makes itself, coarser.
// labs/tools/check_merger_shader.mjs holds the card's rays against GRKit's in double.

import * as gr from "../kit/gr.js";
import { SAMPLERS, SKY, TONE, drawn } from "./card.js";
import { CLOSE, CLUMPED, GLOW, LOOK } from "./gas.js";
import { COLUMN, EDGE, ENDS, LEANS, MAPS, OVER, PAIR, SIGMAS, TWIST, mapsAt } from "./haze.js";

const ROW = 1024; // samples of the way in a row of its texture
/** Steps of a ray as a share of the way to the nearer hole, as `fine` is for gr.mergerLook. */
export const STEPS = { long: 0.3, usual: 0.2, short: 0.1 };
/** The shape of GRKit's own pictures, which fill a window: the window's lesser side is the view's as long as its shape lies between a square and this. */
export const SHAPE = 1.5;

const { CLUMPS } = gr.GAS;
const float = (v) => (Number.isInteger(v) ? v.toFixed(1) : String(v));
/** `test`: 3 gives out what a ray gathers in gas with a thickness, 1 gives out the direction in which a ray left, or zeros for a hole, or for gas its radius, shift and clumps, instead of a colour, and 2 gives out which of these it was. */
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
uniform bool gas, shifted;           // gas.rs of grkit-methods: small discs round both holes, and a ring round all
uniform vec2 lean;                   // cosine and sine of the angle of all three against the orbit, about the axis x
uniform vec2 inner, outer, ring;     // the discs' inner edges, the outer ones over the separation, and both of the ring's
uniform float high, deep;            // the scale height of the gas over its radius, or 0 for flat gas, and its optical depth
uniform sampler2D fields;            // mapsAt
uniform vec3 low;                    // where the tables of the temperature begin
uniform float hot;
uniform sampler2D warm;
uniform vec4 clumps[${3 * CLUMPS}];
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
${CLUMPED}/* the squared temperature of one of the three at the radius r */
float warmth(int k, float r) {
  float from = k == 2 ? ring.x : inner[k], u = clamp((sqrt(from / r) - low[k]) / (1. - low[k]), 0., 1.) * ${(gr.WARM - 1).toFixed(1)};
  int i = min(int(u), ${gr.WARM - 2});
  return mix(texelFetch(warm, ivec2(i, k), 0).r, texelFetch(warm, ivec2(i + 1, k), 0).r, u - float(i));
}
/* in the axes of the gas: two in its plane and the one that it goes round */
vec3 turned(vec3 x) { return vec3(x.x, lean.x * x.y + lean.y * x.z, lean.x * x.z - lean.y * x.y); }
/* x as the hole k has it, which goes along with it */
vec3 beside(Two h, int k, vec3 x) {
  vec2 u = h.v[k], d = x.xy - h.at[k];
  float gamma = inversesqrt(1. - dot(u, u));
  return turned(vec3(d + gamma * gamma / (gamma + 1.) * dot(u, d) * u, x.z));
}
/* heights over the planes of the three */
vec3 above(Two h, vec3 x) { return vec3(beside(h, 0, x).z, beside(h, 1, x).z, turned(x).z); }
/* the gas at x while the holes are at h: which, or -1, its radius, azimuth, rate of turning and height over the radius, and how fast it goes */
int among(Two h, vec3 x, out vec4 place, out vec3 v) {
  float apart = length(h.at[1] - h.at[0]);
  for (int k = 0; k < 2; k++) {
    vec2 u = h.v[k];
    float gamma = inversesqrt(1. - dot(u, u)), root = sqrt(h.m[k]);
    vec3 own = beside(h, k, x);
    float e = dot(own, own) - h.a[k] * h.a[k], az = h.a[k] * x.z, r = sqrt(.5 * (e + sqrt(e * e + 4. * az * az)));
    if (r < inner[k] || r > outer[k] * apart) continue;
    float omega = root / (r * sqrt(r) + lean.x * h.a[k] * root);
    vec3 w = omega * vec3(-own.y, lean * own.x);
    float along = dot(u, w.xy);
    v = (w / gamma + (1. + gamma / (gamma + 1.) * along) * vec3(u, 0.)) / (1. + along);
    place = vec4(r, atan(own.y, own.x), omega, own.z / r);
    return k;
  }
  float r = length(x);
  if (r < ring.x || r > ring.y) return -1;
  vec3 own = turned(x);
  float omega = 1. / (r * sqrt(r));
  v = omega * vec3(-own.y, lean * own.x);
  place = vec4(r, atan(own.y, own.x), omega, own.z / r);
  return 2;
}
/* the light of the momentum p at x, for whoever is there: both terms of the metric and what they make of p, its p_t, and how fast the time of the coordinates goes along it */
struct Near { vec3 p; float f, g; vec4 s, t; float pt, goes; };
Near near(Two h, vec3 x, vec3 p) {
  Term s = term(h.at[0], h.v[0], h.m.x, h.a.x, x), t = term(h.at[1], h.v[1], h.m.y, h.a.y, x);
  float c = dot(s.l, t.l) - s.l0 * t.l0, ff = s.f * t.f, d = 1. / (1. - c * c * ff);
  float fa = s.f * d, fb = t.f * d, fc = c * ff * d, pa = dot(s.l, p), pb = dot(t.l, p);
  float qa = 1. + fa * s.l0 * s.l0 + fb * t.l0 * t.l0 - 2. * fc * s.l0 * t.l0;
  float qb = fa * pa * s.l0 + fb * pb * t.l0 - fc * (pa * t.l0 + pb * s.l0);
  float qc = fa * pa * pa + fb * pb * pb - 2. * fc * pa * pb - dot(p, p);
  float pt = (qb - sqrt(qb * qb - qa * qc)) / qa, ga = pa - s.l0 * pt, gb = pb - t.l0 * pt;
  return Near(p, s.f, t.f, vec4(s.l, s.l0), vec4(t.l, t.l0), pt, -pt + (fa * ga - fc * gb) * s.l0 + (fb * gb - fc * ga) * t.l0);
}
/* the frequency that something with the velocity v has for that light */
float pitch(Near n, vec3 v) {
  float one = dot(n.s, vec4(v, 1.)), two_ = dot(n.t, vec4(v, 1.));
  return -(n.pt + dot(n.p, v)) / sqrt(1. - dot(v, v) - n.f * one * one - n.g * two_ * two_);
}
/* the cubic through a and b with the rates da and db, at u from 0 to 1 */
vec3 cubic(vec3 a, vec3 b, vec3 da, vec3 db, float u) {
  vec3 d = b - a;
  return a + u * (da + u * (3. * d - 2. * da - db + u * (da + db - 2. * d)));
}
/* where between two ends of a step the ray goes through the plane */
float through(float a, float b, float da, float db) {
  float d = b - a, c2 = 3. * d - 2. * da - db, c3 = da + db - 2. * d, u = -a / d;
  for (int k = 0; k < 4; k++) {
    float next = u - (a + u * (da + u * (c2 + u * c3))) / (da + u * (2. * c2 + u * 3. * c3));
    if (!(next >= 0. && next <= 1.)) break;
    u = next;
  }
  return u;
}
/* what gas with a thickness adds to a ray that goes from x to y in the time h, s after the eye's: light, the same times its warmth, and what is let through, as gather in gas.rs of grkit-web.
   The metric and the momentum are those in the middle of the step, where the holes are at mid */
void gather(inout vec3 it, Two mid, float s, float h, float large, vec3 x, vec3 y, vec3 dx, vec3 dy, vec3 p, vec3 q, vec3 dp, vec3 dq) {
  Near light = near(mid, cubic(x, y, dx, dy, .5), cubic(p, q, dp, dq, .5));
  float back = s + length(at);
  for (int n = 0; n < ${PAIR.parts}; n++) {
    float u = (float(n) + .5) / ${float(PAIR.parts)};
    vec3 z = cubic(x, y, dx, dy, u), v;
    vec4 place;
    Two then = mid; // in a part of a step they go straight on
    then.at[0] += (u - .5) * h * mid.v[0];
    then.at[1] += (u - .5) * h * mid.v[1];
    int k = among(then, z, place, v);
    if (k < 0 || distance(z, at) < ${CLOSE}) continue;
    float r = place.x, rises = place.w, height = rises / high;
    if (abs(height) > ${float(SIGMAS)}) continue;
    float from = k == 2 ? ring.x : inner[k], to = k == 2 ? ring.y : outer[k] * length(mid.at[1] - mid.at[0]);
    float much = smoothstep(from, ${float(PAIR.soft[0])} * from, r) * (1. - smoothstep(${float(PAIR.soft[1])} * to, to, r)), nu = pitch(light, v);
    if (!(much > 0. && nu > 0.)) continue;
    // where that is on its map, which is for the time when light had to set out from the middle
    float row = (log(r / from) + ${float(EDGE)} + ${float(LEANS)} * rises) / (${float(2 * EDGE)} - 2. * log(low[k]));
    float dense = textureLod(fields, vec2((place.y + ${float(TWIST)} * rises - place.z * (back + u * h)) * ${float(1 / (2 * Math.PI))}, (float(k) + clamp(row, ${0.5 / MAPS.h}, ${1 - 0.5 / MAPS.h})) / 3.), 0.).r;
    float depth = deep * ${float(1 / COLUMN / PAIR.parts)} * much * dense * (exp(-.5 * height * height) - ${float(ENDS)}) * abs(h) * nu / (light.goes * high * r);
    float let_ = exp(-depth), t = sqrt(max(warmth(k, r), 0.)) / (shifted ? large * nu : 1.), given = it.z * (1. - let_) * t * t * t * t;
    it = vec3(it.xy + given * vec2(1., t), it.z * let_);
  }
}
/* where the light came from that arrives from the direction d of the eye's: 0 for out of a hole, 1 for the sky, with the direction there, and 2, 3 or 4 for gas, with its radius, shift and clumps */
int follow(vec3 d, out vec3 from, out vec3 haze) {
  float large = 1.;
  vec3 x = at, p = lower[0] - d.x * lower[1] - d.y * lower[2] - d.z * lower[3];
  float s = 0.;
  Two now = two(0.);
  float far = length(at);
  from = vec3(0.);
  haze = vec3(0., 0., 1.);
  bool known = false; // the rates at the beginning of a step, from the end of the last one
  vec3 nx, np, lie = gas ? above(now, x) : vec3(0.); // over the planes of the gas, at the beginning of a step
  for (int i = 0; i < 1500; i++) {
    float da = length(x - vec3(now.at[0], 0.)), db = length(x - vec3(now.at[1], 0.));
    float k = s < -far - HANGS ? 2. : 1.; // what has hung about close to a hole for long does not come away any more
    if (da < k * now.edge.x || db < k * now.edge.y || s < -far - OLDEST) return 0;
    vec3 x1, p1, x2, p2, x3, p3, x4, p4;
    if (known) {
      x1 = nx;
      p1 = np;
    } else flow(now, x, p, x1, p1);
    known = false;
    if (dot(x, x) > SKY * SKY && dot(x, x1) < 0.) {
      from = -normalize(x1);
      return 1;
    }
    float h = -fine * min(da, db);
    Two mid = two(s + .5 * h);
    flow(mid, x + .5 * h * x1, p + .5 * h * p1, x2, p2);
    flow(mid, x + .5 * h * x2, p + .5 * h * p2, x3, p3);
    now = two(s + h);
    flow(now, x + h * x3, p + h * p3, x4, p4);
    vec3 y = x + h / 6. * (x1 + 2. * (x2 + x3) + x4), q = p + h / 6. * (p1 + 2. * (p2 + p3) + p4);
    vec3 lay = lie;
    if (gas) lie = above(now, y);
    bvec3 crosses = lessThan(lay * lie, vec3(0.));
    if (gas && high > 0.) {
      // no gas is further from its hole than from the middle and half of the way between both holes
      vec3 nearest = min(abs(lay), abs(lie));
      float lowest = any(crosses) ? 0. : min(nearest.x, min(nearest.y, nearest.z));
      vec2 out_ = vec2(length(x), length(y));
      float apart = length(now.at[1] - now.at[0]);
      bool round_ = min(out_.x, out_.y) + .5 * h < ring.y && max(out_.x, out_.y) - .5 * h > ring.x; // h is less than nothing
      bool beside = min(da, db) + h < max(outer.x, outer.y) * apart;
      if ((round_ || beside) && lowest < ${float(SIGMAS)} * high * (max(out_.x, out_.y) + apart)) {
        flow(now, y, q, nx, np);
        known = true;
        gather(haze, mid, s, h, large, x, y, h * x1, h * nx, p, q, h * p1, h * np);
        if (haze.z < ${PAIR.opaque}) return 0;
      }
    } else if (gas && lean.y != 0. && any(crosses)) {
      // three planes, one through each hole and one through the middle: the first of them where there is gas of its own
      vec3 dy, dq, v;
      flow(now, y, q, dy, dq);
      float first = 2.;
      int found = -1;
      for (int k = 0; k < 3; k++) {
        if (!crosses[k]) continue;
        // by false position, with the end that stays halved
        float lo = 0., hi = 1., a = lay[k], b = lie[k], u = a / (a - b);
        vec3 z;
        Two then;
        for (int n = 0; n < 5; n++) {
          u = (lo * b - hi * a) / (b - a);
          z = cubic(x, y, h * x1, h * dy, u);
          then = two(s + u * h);
          float c = above(then, z)[k];
          if (c * b < 0.) {
            lo = hi;
            a = b;
          } else a *= .5;
          hi = u;
          b = c;
          if (abs(c) < 1e-6) break;
        }
        if (u >= first || distance(z, at) <= ${CLOSE}) continue;
        vec4 place;
        if (among(then, z, place, v) != k) continue;
        float g = 1. / pitch(near(then, z, large * cubic(p, q, h * p1, h * dq, u)), v);
        if (g > 0.) {
          first = u;
          found = k;
          from = vec3(place.x, g, clumped(${CLUMPS} * k, log(place.x), place.y, s + u * h));
        }
      }
      if (found >= 0) return 2 + found;
    } else if (gas && lean.y == 0. && x.z * y.z < 0.) {
      vec3 dy, dq, v;
      flow(now, y, q, dy, dq);
      float u = through(x.z, y.z, h * x1.z, h * dy.z);
      vec3 z = vec3(cubic(x, y, h * x1, h * dy, u).xy, 0.);
      vec4 place;
      if (distance(z, at) > ${CLOSE}) {
        Two then = two(s + u * h);
        int k = among(then, z, place, v);
        float g = k < 0 ? 0. : 1. / pitch(near(then, z, large * cubic(p, q, h * p1, h * dq, u)), v);
        if (g > 0.) {
          from = vec3(place.x, g, clumped(${CLUMPS} * k, log(place.x), place.y, s + u * h));
          return 2 + k;
        }
      }
    }
    x = y;
    float long_ = length(q);
    large *= long_;
    p = q / long_;
    np /= long_;
    s += h;
    if (!(dot(x, x) < 1e6 && dot(p, p) < 2.)) return 0;
  }
  return 0;
}
${SKY}${TONE}${GLOW}${OVER}void main() {
  vec2 q = ((gl_FragCoord.xy - corner) / size * 2. - 1.) * half_;
  vec3 from, haze;
  int what = follow(normalize(ahead + q.x * right + q.y * up), from, haze);
  ${["colour = vec4(what == 0 ? vec3(0.) : what == 1 ? tone(sky(from, 1.)) : gasLight(warmth(what - 2, from.x), from.y, from.z), 1.);\n  if (haze.z < 1.) colour.rgb = over(haze, colour.rgb);", "colour = vec4(from, 1.);", "colour = vec4(vec3(what), 1.);", "colour = vec4(haze, 1.);"][test]}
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
export function uniforms({ binary, half, fine, gas = null, ...eye }, { w, h }, way) {
  gr.merger(binary);
  const s = gr.mergerScene(eye);
  const u = (s.t - way.from) / way.step;
  const base = Math.min(Math.max(Math.floor(u), 0), way.count - 2);
  const span = s.blend[1] - s.blend[0];
  const unit = Math.max(w / SHAPE, h);
  const { at, ahead, right, up, lower, m, a, edge, left } = s;
  // the maps of thick gas are for the time when light had to set out from the middle
  const fields = gas?.high ? mapsAt(gr.mergerGas(gas), s.t - Math.hypot(...s.at), gr.between(gas.clumpy ?? 1)) : null;
  return { fields, tables: gas && gr.mergerGas(gas).tables, half: [(half * w) / unit, (half * h) / unit], set: { fine, at, ahead, right, up, lower, m, a, edge, left, share: (s.t - s.blend[0]) / span, span, base, frac_: u - base, step_: way.step, ...gasAt(gas, s.t) } };
}

/** What a shader is told of the gas of the binary that is there, `gas` being null or `{ hot, shifted, high }` with what there is of LOOK in gas.js and of CHOSEN in gr.js, when the eye's time is `t`. */
function gasAt(gas, t) {
  if (!gas) return { gas: false };
  const { inner, share, ring, low, clumps } = gr.mergerGas(gas);
  const { bright, depth, clumpy, lean } = { ...LOOK, lean: 0, ...gas };
  const turned = Array.from({ length: clumps.length / 4 }, (_, k) => {
    const [l, turn, round, bright] = clumps.subarray(4 * k, 4 * k + 4);
    return [l, (turn + round * t) % (2 * Math.PI), round, bright];
  });
  return { gas: true, shifted: gas.shifted, hot: gas.hot, high: gas.high ?? 0, deep: depth, bright, lean: [Math.cos(lean), Math.sin(lean)], between: gr.between(clumpy), inner, outer: share, ring, low, clumps: turned };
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
  before(card, { binary, gas }, unit) {
    const { key } = gr.merger(binary);
    const { key: warmth, tables } = gr.mergerGas(gas);
    if (laid?.card === card && laid.key === key) {
      if (laid.warmth === warmth) return;
      const { gl } = card;
      gl.activeTexture(gl.TEXTURE0 + unit + 1);
      gl.bindTexture(gl.TEXTURE_2D, laid.warm);
      gl.texSubImage2D(gl.TEXTURE_2D, 0, 0, 0, gr.WARM, 3, gl.RED, gl.FLOAT, tables);
      laid.warmth = warmth;
      return;
    }
    const { gl } = card;
    const it = wayFor(binary);
    gl.activeTexture(gl.TEXTURE0 + unit);
    if (laid?.card === card) gl.deleteTexture(laid.texture);
    const texture = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, texture);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA32F, it.w, it.h, 0, gl.RGBA, gl.FLOAT, it.data);
    for (const k of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, k, gl.NEAREST);
    gl.uniform1i(card.where("way"), unit);
    gl.activeTexture(gl.TEXTURE0 + unit + 1);
    if (laid?.card === card) gl.deleteTexture(laid.warm);
    const warm = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, warm);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.R32F, gr.WARM, 3, 0, gl.RED, gl.FLOAT, tables);
    for (const k of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, k, gl.NEAREST);
    gl.uniform1i(card.where("warm"), unit + 1);
    gl.activeTexture(gl.TEXTURE0 + unit + 2);
    if (laid?.card === card) gl.deleteTexture(laid.fields);
    const fields = gl.createTexture();
    gl.bindTexture(gl.TEXTURE_2D, fields);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.R16F, MAPS.w, 3 * MAPS.h, 0, gl.RED, gl.FLOAT, null);
    for (const k of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, k, gl.LINEAR);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    gl.uniform1i(card.where("fields"), unit + 2);
    laid = { warm, warmth, fields, unit: unit + 2, ...it, data: null, card, key, texture };
  },
  uniforms(scene, window) {
    const it = uniforms(scene, window, laid);
    if (it.fields) {
      const { gl } = laid.card;
      gl.activeTexture(gl.TEXTURE0 + laid.unit);
      gl.bindTexture(gl.TEXTURE_2D, laid.fields);
      gl.texSubImage2D(gl.TEXTURE_2D, 0, 0, 0, MAPS.w, 3 * MAPS.h, gl.RED, gl.FLOAT, it.fields);
    }
    return it;
  },
};
/** One window `{ x, y, w, h }` on such a scene, as drawn() in card.js gives it. `card` is the one of merger-gpu.js, or null for WebGL 2. */
export const windowOn = (state, window, scene, card) => drawn(MERGER, state, [window], scene, card);
