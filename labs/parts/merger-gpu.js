// The sky of merger-view.js by WebGPU: the same rays by the same steps, in single precision. What it adds is that not every pixel needs a ray of its own
// while things move. A net of rays 4 pixels apart is followed first. Where the light of 16 neighbours of the net goes smoothly over into each other the pixels
// between them are read off by a cubic, and everywhere else, which is round the holes, each pixel gets its own ray. A picture that stands still gets one for every pixel.
// labs/tools/check_merger_gpu.mjs holds both against GRKit in double precision. The pixels come back to the page as numbers, a picture later, and not by way of a
// canvas of WebGPU's own: a browser without a graphics card cannot show such a canvas, and so nobody could try this one without a card.

import * as gr from "../kit/gr.js";
import { CLOUDS, HEAT, MOVING, RESTING, SLICE, STARS, clouds, stock } from "./card.js";
import { BRIGHT, CLOSE } from "./gas.js";
import { COLUMN, EDGE, ENDS, LEANS, MAPS, PAIR, SIGMAS, TWIST } from "./haze.js";
import { uniforms, wayFor } from "./merger-view.js";

const NET = 4; // pixels between rays of the net
const SMOOTH = 1e-3; // radians by which four neighbours of the net may miss a parabola: the cubic misses the ray by far less
const EVEN = 0.03; // and by which what they gather in thick gas may miss one, the light of the hottest gas being 1 and shown as bright as usual
const FIRST = 0.4; // of the screen's pixels each way, until it is known how fast the card is

const NEAR = 1.25; // times the outer edge of some gas: a ray that goes through the plane of the orbit no further out than this is followed for itself
const { CLUMPS, WIDTH, SHORT, LEAN } = gr.GAS;
const ROWS = gr.WARM / 4; // of a table of the temperature, four numbers each

export const HEAD = `struct Told {
  at: vec4f, ahead: vec4f, right: vec4f, up: vec4f, // of the eye, and with them: fine, share, span, base
  lower: array<vec4f, 4>,                           // and with them: frac, step, the pixels of the net each way
  two: vec4f, edge: vec4f, left: vec4f,             // both masses and spins over mass; both radii of capture and tan of half the view; the remnant's three
  size: vec4f,                                      // pixels of the window, and the first row and the rows of the part of it that is asked for
}
@group(0) @binding(0) var<uniform> U: Told;
`;
/** A sky of squares, as Behind::Chequers in paint.rs of grkit-exotic has it: degrees to a side, and a colour for each quarter of the way round. */
const CHEQUERS = { wide: 15, quarters: ["0.5, 0.1, 0.06", "0.06, 0.34, 0.12", "0.07, 0.17, 0.62", "0.46, 0.32, 0.05"] };
const GAS = `struct Gas {
  edges: vec4f, // inner edges of the small discs, and the outer ones over the separation
  ring: vec4f,  // both edges of the ring, the temperature of the hottest gas, and 1 if its light is shifted
  low: vec4f,   // where the tables begin, and 1 if there is any gas, or 2 for an eye close to its plane
  high: vec4f,  // the scale height of the gas over its radius, or 0 for flat gas, its optical depth, what there is between its clumps, and how bright it is shown
  lean: vec4f,  // cosine and sine of the angle of all three against the orbit, about the axis x. Then what is behind it all, as BEHIND in gr.js, and how many degrees the lines of the sky are apart: 0 for 15, and less for none
  clumps: array<vec4f, ${3 * CLUMPS}>,
  warm: array<vec4f, ${3 * ROWS}>,
}
@group(0) @binding(7) var<storage, read> G: Gas;
fn warm(i: i32) -> f32 { return G.warm[i / 4][i % 4]; }
/* the squared temperature of one of the three at the radius r */
fn warmth(k: i32, r: f32) -> f32 {
  let inner = select(G.edges[k], G.ring.x, k == 2);
  let low = G.low[k];
  let u = clamp((sqrt(inner / r) - low) / (1. - low), 0., 1.) * ${gr.WARM - 1}.;
  let i = min(i32(u), ${gr.WARM - 2});
  return max(mix(warm(${gr.WARM} * k + i), warm(${gr.WARM} * k + i + 1), u - f32(i)), 0.);
}
`;
/** Both holes and their space: `two(s)`, where they are, and `flow(h, x, p)`, how light goes there. */
export const SPACE = `@group(0) @binding(1) var<storage, read> way: array<vec4f>;
struct Two { a: vec2f, b: vec2f, va: vec2f, vb: vec2f, m: vec2f, s: vec2f, edge: vec2f }
/* both holes at the time s after the eye's */
fn two(s: f32) -> Two {
  let step = U.lower[1].w;
  let u = U.lower[0].w + s / step;
  let whole = floor(u);
  let h = u - whole;
  let k = clamp(i32(U.up.w) + i32(whole), 0, i32(arrayLength(&way)) - 2);
  let p = way[k];
  let q = way[k + 1];
  // the cubic through both places with both rates
  let d = q.xy - p.xy;
  let r0 = step * p.zw;
  let r1 = step * q.zw;
  let c2 = 3. * d - 2. * r0 - r1;
  let c3 = r0 + r1 - 2. * d;
  let place = p.xy + h * (r0 + h * (c2 + h * c3));
  let rate = (r0 + h * (2. * c2 + h * 3. * c3)) / step;
  var w = clamp(U.ahead.w + s / U.right.w, 0., 1.);
  w *= w * (3. - 2. * w);
  let m = U.two.xy;
  return Two(-m.y * place, m.x * place, -m.y * rate, m.x * rate, m * (1. + w * (U.left.x - 1.)), mix(U.two.zw, vec2f(U.left.y), w), mix(U.edge.xy, vec2f(U.left.z), w));
}
/* one term f l l of the metric, in the frame of the coordinates */
struct Term { v: vec3f, l: vec3f, own: vec3f, gamma: f32, kappa: f32, f: f32, l0: f32, m: f32, a: f32, r: f32 }
fn term(z: vec2f, rate: vec2f, m: f32, a: f32, x: vec3f) -> Term {
  let v = vec3f(rate, 0.);
  let d = x - vec3f(z, 0.);
  let gamma = inverseSqrt(1. - dot(rate, rate));
  let kappa = gamma * gamma / (gamma + 1.);
  let own = d + kappa * dot(v, d) * v;
  let a2 = a * a;
  let e = dot(own, own) - a2;
  let r2 = .5 * (e + sqrt(e * e + 4. * a2 * own.z * own.z));
  let r = sqrt(r2);
  let n = vec3f((r * own.xy + a * vec2f(own.y, -own.x)) / (r2 + a2), own.z / r);
  let along = dot(v, n);
  return Term(v, n + (kappa * along - gamma) * v, own, gamma, kappa, 2. * m * r2 * r / (r2 * r2 + a2 * own.z * own.z), gamma * (1. - along), m, a, r);
}
/* the gradient of f (l.u)^2 / 2 at fixed u */
fn pull(t: Term, u0: f32, u: vec3f) -> vec3f {
  let x = t.own;
  let a = t.a;
  let r = t.r;
  let along = dot(t.v, u);
  let w0 = t.gamma * (u0 - along);
  let w = u + (t.kappa * along - t.gamma * u0) * t.v;
  let r2 = r * r;
  let a2 = a * a;
  let q = 1. / (r2 + a2);
  let s = 1. / (r2 * r2 + a2 * x.z * x.z);
  let flat_ = dot(x.xy, w.xy);
  let turn = r * flat_ + a * (x.y * w.x - x.x * w.y);
  let lu = w0 + turn * q + x.z * w.z / r;
  let dl = flat_ * q - 2. * r * turn * q * q - x.z * w.z / r2;
  let df = 2. * t.m * r2 * s * (3. - 4. * r2 * r2 * s);
  let dz = -2. * t.f * a2 * x.z * s;
  let by = lu * (.5 * lu * df + t.f * dl);
  let k = t.f * lu;
  let rx = r2 * r * s;
  let g = vec3f(k * (r * w.xy + a * vec2f(-w.y, w.x)) * q + by * rx * x.xy, k * w.z / r + .5 * lu * lu * dz + by * x.z * r * (r2 + a2) * s);
  return g + t.kappa * dot(t.v, g) * t.v;
}
struct Flow { dx: vec3f, dp: vec3f }
/* dx/dt and dp/dt of light at x with the momentum p */
fn flow(h: Two, x: vec3f, p: vec3f) -> Flow {
  let s = term(h.a, h.va, h.m.x, h.s.x, x);
  let t = term(h.b, h.vb, h.m.y, h.s.y, x);
  let c = dot(s.l, t.l) - s.l0 * t.l0;
  let ff = s.f * t.f;
  let d = 1. / (1. - c * c * ff);
  let fa = s.f * d;
  let fb = t.f * d;
  let fc = c * ff * d;
  let pa = dot(s.l, p);
  let pb = dot(t.l, p);
  let qa = 1. + fa * s.l0 * s.l0 + fb * t.l0 * t.l0 - 2. * fc * s.l0 * t.l0;
  let qb = fa * pa * s.l0 + fb * pb * t.l0 - fc * (pa * t.l0 + pb * s.l0);
  let qc = fa * pa * pa + fb * pb * pb - 2. * fc * pa * pb - dot(p, p);
  let pt = (qb - sqrt(qb * qb - qa * qc)) / qa;
  let ga = pa - s.l0 * pt;
  let gb = pb - t.l0 * pt;
  let wa = fa * ga - fc * gb;
  let wb = fb * gb - fc * ga;
  let u0 = -pt + wa * s.l0 + wb * t.l0;
  let u = p - wa * s.l - wb * t.l;
  return Flow(u / u0, (pull(s, u0, u) + pull(t, u0, u)) / u0);
}
`;
const PLACES = `struct Lit { k: i32, r: f32, phi: f32, omega: f32, rise: f32, v: vec3f }
/* in the axes of the gas: two in its plane and the one that it goes round */
fn turned(x: vec3f) -> vec3f { return vec3f(x.x, G.lean.x * x.y + G.lean.y * x.z, G.lean.x * x.z - G.lean.y * x.y); }
/* x as the hole k has it, which goes along with it */
fn beside_(h: Two, k: i32, x: vec3f) -> vec3f {
  let u = select(h.vb, h.va, k == 0);
  let d = x.xy - select(h.b, h.a, k == 0);
  let gamma = inverseSqrt(1. - dot(u, u));
  return turned(vec3f(d + gamma * gamma / (gamma + 1.) * dot(u, d) * u, x.z));
}
/* heights over the planes of the three */
fn above(h: Two, x: vec3f) -> vec3f { return vec3f(beside_(h, 0, x).z, beside_(h, 1, x).z, turned(x).z); }
/* the gas at x: which, or -1 for none, and -2 for none but some close by */
fn among(h: Two, at: vec3f) -> Lit {
  let apart = length(h.b - h.a);
  var close = -1;
  for (var k = 0; k < 2; k++) {
    let u = select(h.vb, h.va, k == 0);
    let gamma = inverseSqrt(1. - dot(u, u));
    let root = sqrt(h.m[k]);
    let own = beside_(h, k, at);
    let e = dot(own, own) - h.s[k] * h.s[k];
    let az = h.s[k] * at.z;
    let r = sqrt(.5 * (e + sqrt(e * e + 4. * az * az)));
    let outer = G.edges[2 + k] * apart;
    if (r < ${NEAR} * outer) { close = -2; }
    if (r < G.edges[k] || r > outer) { continue; }
    let omega = root / (r * sqrt(r) + G.lean.x * h.s[k] * root);
    let w = omega * vec3f(-own.y, G.lean.xy * own.x);
    let along = dot(u, w.xy);
    return Lit(k, r, atan2(own.y, own.x), omega, own.z / r, (w / gamma + (1. + gamma / (gamma + 1.) * along) * vec3f(u, 0.)) / (1. + along));
  }
  let r = length(at);
  if (G.low.w > 1.5 || (r > G.ring.x / ${NEAR} && r < G.ring.y * ${NEAR})) { close = -2; }
  if (r < G.ring.x || r > G.ring.y) { return Lit(close, r, 0., 0., 0., vec3f(0.)); }
  let own = turned(at);
  let omega = 1. / (r * sqrt(r));
  return Lit(2, r, atan2(own.y, own.x), omega, own.z / r, omega * vec3f(-own.y, G.lean.xy * own.x));
}
`;
/** What light at a place is for somebody there: `pitch(near(h, x, p), v)`. */
export const PITCH = `/* the light of the momentum p at x, for whoever is there: both terms of the metric and what they make of p, its p_t, and how fast the time of the coordinates goes along it */
struct Near { p: vec3f, f: f32, s: vec4f, t: vec4f, g: f32, pt: f32, goes: f32 }
fn near(h: Two, x: vec3f, p: vec3f) -> Near {
  let s = term(h.a, h.va, h.m.x, h.s.x, x);
  let t = term(h.b, h.vb, h.m.y, h.s.y, x);
  let c = dot(s.l, t.l) - s.l0 * t.l0;
  let ff = s.f * t.f;
  let d = 1. / (1. - c * c * ff);
  let fa = s.f * d;
  let fb = t.f * d;
  let fc = c * ff * d;
  let pa = dot(s.l, p);
  let pb = dot(t.l, p);
  let qa = 1. + fa * s.l0 * s.l0 + fb * t.l0 * t.l0 - 2. * fc * s.l0 * t.l0;
  let qb = fa * pa * s.l0 + fb * pb * t.l0 - fc * (pa * t.l0 + pb * s.l0);
  let qc = fa * pa * pa + fb * pb * pb - 2. * fc * pa * pb - dot(p, p);
  let pt = (qb - sqrt(qb * qb - qa * qc)) / qa;
  let ga = pa - s.l0 * pt;
  let gb = pb - t.l0 * pt;
  return Near(p, s.f, vec4f(s.l, s.l0), vec4f(t.l, t.l0), t.f, pt, -pt + (fa * ga - fc * gb) * s.l0 + (fb * gb - fc * ga) * t.l0);
}
/* the frequency that something with the velocity v has for that light */
fn pitch(n: Near, v: vec3f) -> f32 {
  let one = dot(n.s, vec4f(v, 1.));
  let two_ = dot(n.t, vec4f(v, 1.));
  return -(n.pt + dot(n.p, v)) / sqrt(1. - dot(v, v) - n.f * one * one - n.g * two_ * two_);
}
`;
const CLUMPS_ = `/* how thick the clumps make the gas of the kind k, on its map in haze.js */
fn dense(k: i32, phi: f32, v: f32) -> f32 {
  let y = clamp(v * ${MAPS.h}. - .5, 0., ${MAPS.h - 1.001});
  let x = phi * ${MAPS.w / (2 * Math.PI)} - .5;
  let j = i32(y);
  let i = i32(floor(x)) & ${MAPS.w - 1};
  let b = (i + 1) & ${MAPS.w - 1};
  let row = (k * ${MAPS.h} + j) * ${MAPS.w};
  let u = x - floor(x);
  return mix(mix(fields[row + i], fields[row + b], u), mix(fields[row + ${MAPS.w} + i], fields[row + ${MAPS.w} + b], u), y - f32(j));
}
fn clumped(first: i32, l: f32, phi: f32, s: f32) -> f32 {
  var sum = G.high.z;
  for (var k = first; k < first + ${CLUMPS}; k++) {
    let c = G.clumps[k];
    let d = l - c.x;
    if (abs(d) < ${3 * WIDTH}) { sum += c.w * exp(${SHORT}. * (cos(phi - c.y - c.z * s + ${LEAN}. * d) - 1.) - d * d * ${1 / WIDTH ** 2}); }
  }
  return sum;
}
`;
/** A way through two places with the rates at both. */
export const CUBIC = `/* the cubic through a and b with the rates da and db, at u from 0 to 1 */
fn cubic(a: vec3f, b: vec3f, da: vec3f, db: vec3f, u: f32) -> vec3f {
  let d = b - a;
  return a + u * (da + u * (3. * d - 2. * da - db + u * (da + db - 2. * d)));
}
`;
const FOLLOW = `/* where between two ends of a step the ray goes through the plane */
fn through(a: f32, b: f32, da: f32, db: f32) -> f32 {
  let d = b - a;
  let c2 = 3. * d - 2. * da - db;
  let c3 = da + db - 2. * d;
  var u = -a / d;
  for (var k = 0; k < 4; k++) {
    let next = u - (a + u * (da + u * (c2 + u * c3))) / (da + u * (2. * c2 + u * 3. * c3));
    if (!(next >= 0. && next <= 1.)) { break; }
    u = next;
  }
  return u;
}
/* what the last ray gathered in gas with a thickness: light, the same times its warmth, and what is let through */
var<private> haze: vec4f;
/* what such gas adds to a ray that goes from x to y in the time h, s after the eye's, as gather in gas.rs of grkit-web. The metric and the momentum are those in the middle of the step, where the holes are at mid */
fn gather(mid: Two, s: f32, h: f32, large: f32, x: vec3f, y: vec3f, dx: vec3f, dy: vec3f, p: vec3f, q: vec3f, dp: vec3f, dq: vec3f) {
  let high = G.high.x;
  let light = near(mid, cubic(x, y, dx, dy, .5), cubic(p, q, dp, dq, .5));
  let back = s + length(U.at.xyz);
  for (var n = 0; n < ${PAIR.parts}; n++) {
    let u = (f32(n) + .5) / ${PAIR.parts}.;
    let z = cubic(x, y, dx, dy, u);
    var now = mid; // in a part of a step they go straight on
    now.a += (u - .5) * h * mid.va;
    now.b += (u - .5) * h * mid.vb;
    let it = among(now, z);
    if (it.k < 0 || distance(z, U.at.xyz) < ${CLOSE}) { continue; }
    let k = it.k;
    let r = it.r;
    let rises = it.rise;
    let height = rises / high;
    if (abs(height) > ${SIGMAS}.) { continue; }
    let inner = select(G.edges[k], G.ring.x, k == 2);
    let outer = select(G.edges[2 + k] * length(mid.b - mid.a), G.ring.y, k == 2);
    let much = smoothstep(inner, ${PAIR.soft[0]} * inner, r) * (1. - smoothstep(${PAIR.soft[1]} * outer, outer, r));
    let nu = pitch(light, it.v);
    if (!(much > 0. && nu > 0.)) { continue; }
    // where that is on its map, which is for the time when light had to set out from the middle
    let row = (log(r / inner) + ${EDGE} + ${LEANS} * rises) / (${2 * EDGE} - 2. * log(G.low[k]));
    let clumps = dense(k, it.phi + ${TWIST} * rises - it.omega * (back + u * h), row);
    let depth = G.high.y * ${1 / COLUMN / PAIR.parts} * much * clumps * (exp(-.5 * height * height) - ${ENDS}) * abs(h) * nu / (light.goes * high * r);
    let through_ = exp(-depth);
    let t = sqrt(warmth(k, r)) / select(1., large * nu, G.ring.w > .5);
    let given = haze.z * (1. - through_) * t * t * t * t;
    haze = vec4f(haze.xy + given * vec2f(1., t), haze.z * through_, 0.);
  }
}
/* where the light came from that arrives at the pixel, with 1 behind it, or 1.5 if it went by close to flat gas, or through thick gas; or zeros for out of a hole, with .25 if it went through thick gas; or for flat gas its radius, shift and
   clumps, and 2, 3 or 4 */
fn follow(pixel: vec2f) -> vec4f {
  let screen = ((pixel + .5) / U.size.xy * 2. - 1.) * U.edge.zw * vec2f(1., -1.);
  let d = normalize(U.ahead.xyz + screen.x * U.right.xyz + screen.y * U.up.xyz);
  var x = U.at.xyz;
  var p = U.lower[0].xyz - d.x * U.lower[1].xyz - d.y * U.lower[2].xyz - d.z * U.lower[3].xyz;
  var s = 0.;
  var now = two(0.);
  let far = length(x);
  var large = 1.;
  var sky = 1.;
  haze = vec4f(0., 0., 1., 0.);
  var known = false; // the rates at the beginning of a step, from the end of the last one
  var next: Flow;
  var lie = above(now, x); // over the planes of the gas, at the beginning of a step
  for (var i = 0; i < 1500; i++) {
    let da = length(x - vec3f(now.a, 0.));
    let db = length(x - vec3f(now.b, 0.));
    let k = select(1., 2., s < -far - 60.); // what has hung about close to a hole for long does not come away any more
    if (da < k * now.edge.x || db < k * now.edge.y || s < -far - 260.) { break; }
    var one = next;
    if (!known) { one = flow(now, x, p); }
    known = false;
    if (dot(x, x) > 22500. && dot(x, one.dx) < 0.) { return vec4f(-normalize(one.dx), select(sky, 1.5, haze.z < 1.)); }
    let h = -U.at.w * min(da, db);
    let mid = two(s + .5 * h);
    let b = flow(mid, x + .5 * h * one.dx, p + .5 * h * one.dp);
    let c = flow(mid, x + .5 * h * b.dx, p + .5 * h * b.dp);
    now = two(s + h);
    let e = flow(now, x + h * c.dx, p + h * c.dp);
    let y = x + h / 6. * (one.dx + 2. * (b.dx + c.dx) + e.dx);
    let q = p + h / 6. * (one.dp + 2. * (b.dp + c.dp) + e.dp);
    let lay = lie;
    lie = above(now, y);
    let crosses = lay * lie < vec3f(0.);
    if (G.high.x > 0.) {
      // no gas is further from its hole than from the middle and half of the way between both holes
      let nearest = min(abs(lay), abs(lie));
      let lowest = select(min(nearest.x, min(nearest.y, nearest.z)), 0., any(crosses));
            let out = vec2f(length(x), length(y));
      let apart = length(now.b - now.a);
      let inmost = min(out.x, out.y) + .5 * h; // h is less than nothing
      let round_ = inmost < G.ring.y && max(out.x, out.y) - .5 * h > G.ring.x;
      let beside = min(da, db) + h < max(G.edges.z, G.edges.w) * apart;
      if ((round_ || beside) && lowest < ${SIGMAS}. * G.high.x * (max(out.x, out.y) + apart)) {
        next = flow(now, y, q);
        known = true;
        gather(mid, s, h, large, x, y, h * one.dx, h * next.dx, p, q, h * one.dp, h * next.dp);
        if (haze.z < ${PAIR.opaque}) { return vec4f(0., 0., 0., .25); }
      }
    } else if (G.low.w > .5 && G.lean.y != 0. && any(crosses)) {
      // three planes, one through each hole and one through the middle: the first of them where there is gas of its own
      let end = flow(now, y, q);
      var first = 2.;
      var found = vec4f(0.);
      for (var k = 0; k < 3; k++) {
        if (!crosses[k]) { continue; }
        // by false position, with the end that stays halved
        var lo = 0.;
        var hi = 1.;
        var a = lay[k];
        var b = lie[k];
        var u = 0.;
        var z = x;
        var then = now;
        for (var n = 0; n < 5; n++) {
          u = (lo * b - hi * a) / (b - a);
          z = cubic(x, y, h * one.dx, h * end.dx, u);
          then = two(s + u * h);
          let c = above(then, z)[k];
          if (c * b < 0.) {
            lo = hi;
            a = b;
          } else { a *= .5; }
          hi = u;
          b = c;
          if (abs(c) < 1e-6) { break; }
        }
        if (u >= first || distance(z, U.at.xyz) <= ${CLOSE}) { continue; }
        let it = among(then, z);
        if (it.k != -1) { sky = 1.5; }
        if (it.k != k) { continue; }
        let g = 1. / pitch(near(then, z, large * cubic(p, q, h * one.dp, h * end.dp, u)), it.v);
        if (g > 0.) {
          first = u;
          found = vec4f(it.r, g, clumped(${CLUMPS} * k, log(it.r), it.phi, s + u * h), f32(2 + k));
        }
      }
      if (found.w > 0.) { return found; }
    } else if (G.low.w > .5 && G.lean.y == 0. && x.z * y.z < 0.) {
      let end = flow(now, y, q);
      let u = through(x.z, y.z, h * one.dx.z, h * end.dx.z);
      let z = vec3f(cubic(x, y, h * one.dx, h * end.dx, u).xy, 0.);
      if (distance(z, U.at.xyz) > ${CLOSE}) {
        let then = two(s + u * h);
        let it = among(then, z);
        if (it.k == -2) { sky = 1.5; }
        if (it.k >= 0) {
          let g = 1. / pitch(near(then, z, large * cubic(p, q, h * one.dp, h * end.dp, u)), it.v);
          if (g > 0.) { return vec4f(it.r, g, clumped(${CLUMPS} * it.k, log(it.r), it.phi, s + u * h), f32(2 + it.k)); }
        }
      }
    }
    x = y;
    let long = length(q);
    large *= long;
    p = q / long;
    next.dp /= long;
    s += h;
    if (!(dot(x, x) < 1e6 && dot(p, p) < 2.)) { break; }
  }
  return vec4f(0., 0., 0., select(0., .25, haze.z < 1.));
}
`;
const RAYS = SPACE + PLACES + PITCH + CLUMPS_ + CUBIC + FOLLOW;
const net = (access) => `@group(0) @binding(2) var<storage, ${access}> net: array<vec4f>;\n`;
const LIGHT = "@group(0) @binding(3) var<storage, read_write> light: array<vec4f>;\n";
const HAZE = "@group(0) @binding(8) var<storage, read_write> hazes: array<vec4f>; // for the pixels whose ray went through gas with a thickness\n";
const FIELDS = "@group(0) @binding(9) var<storage, read> fields: array<f32>;\n"; // mapsAt
const airs = (access) => `@group(0) @binding(10) var<storage, ${access}> airs: array<vec4f>;\n`; // what the rays of the net gathered
const LEFT = "struct Left { n: atomic<u32>, at: array<u32> }\n@group(0) @binding(4) var<storage, read_write> left: Left;\n";
/** The programs of the card, in the order in which they run. `rays` has `follow(pixel)`, which leaves what it gathered in `haze`, and all that this needs besides HEAD and GAS. */
export const programs = (rays) => ({
  /** The net. Its first ray lies one step outside the window. */
  net: `${HEAD}${GAS}${rays}${net("read_write")}${airs("read_write")}@compute @workgroup_size(8, 8) fn main(@builtin(global_invocation_id) id: vec3u) {
  let wide = vec2u(vec2f(U.lower[2].w, U.lower[3].w));
  if (any(id.xy >= wide)) { return; }
  let k = id.y * wide.x + id.x;
  net[k] = follow((vec2f(id.xy) - 1.) * ${NET}.);
  if (G.high.x > 0.) { airs[k] = haze; }
}`,
  /** The pixels between, or their numbers where they need rays of their own. */
  fill: `${HEAD}${GAS}${net("read")}${airs("read")}${LIGHT}${HAZE}${LEFT}fn cube(t: f32) -> vec4f { return vec4f(-t * (t - 1.) * (t - 2.) / 6., (t + 1.) * (t - 1.) * (t - 2.) / 2., -(t + 1.) * t * (t - 2.) / 2., (t + 1.) * t * (t - 1.) / 6.); }
fn third(a: vec4f, b: vec4f, c: vec4f, d: vec4f) -> f32 { return length((d - a - 3. * (c - b)).xyz); }
@compute @workgroup_size(8, 8) fn main(@builtin(global_invocation_id) id: vec3u) {
  let size = vec2u(U.size.xy);
  let first = id.xy * ${NET}u;
  if (any(first >= size)) { return; }
  let wide = u32(U.lower[2].w);
  let thick = G.high.x > 0.;
  var at: array<vec4f, 16>;
  var gas: array<vec4f, 16>;
  var open = 1.;
  var dark = 1.;
  for (var j = 0u; j < 4u; j++) {
    for (var i = 0u; i < 4u; i++) {
      at[4u * j + i] = net[(id.y + j) * wide + id.x + i];
      let w = at[4u * j + i].w;
      open *= select(0., 1., w == 1. || (thick && w == 1.5)); // and not where there is flat gas, or some close by
      dark *= select(0., 1., thick && w < .5);
      if (thick) { gas[4u * j + i] = airs[(id.y + j) * wide + id.x + i]; }
    }
  }
  var off = 0.;
  for (var k = 0u; k < 4u; k++) { off = max(off, max(third(at[4u * k], at[4u * k + 1u], at[4u * k + 2u], at[4u * k + 3u]), third(at[k], at[k + 4u], at[k + 8u], at[k + 12u]))); }
  var uneven = 0.;
  if (thick) { for (var k = 0u; k < 4u; k++) { uneven = max(uneven, max(third(gas[4u * k], gas[4u * k + 1u], gas[4u * k + 2u], gas[4u * k + 3u]), third(gas[k], gas[k + 4u], gas[k + 8u], gas[k + 12u]))); } }
  let smooth_ = ((open > .5 && off < ${SMOOTH}) || dark > .5) && uneven * G.high.w < ${EVEN * BRIGHT};
  for (var j = 0u; j < ${NET}u; j++) {
    let y = cube(f32(j) / ${NET}.);
    for (var i = 0u; i < ${NET}u; i++) {
      let here = first + vec2u(i, j);
      if (any(here >= size)) { continue; }
      let k = here.y * size.x + here.x;
      if (i + j == 0u) {
        light[k] = at[5];
        if (thick) { hazes[k] = gas[5]; }
      } else if (smooth_) {
        let x = cube(f32(i) / ${NET}.);
        var sum = vec3f(0.);
        for (var m = 0u; m < 4u; m++) { sum += y[m] * (x[0] * at[4u * m] + x[1] * at[4u * m + 1u] + x[2] * at[4u * m + 2u] + x[3] * at[4u * m + 3u]).xyz; }
        light[k] = select(vec4f(0., 0., 0., .25), vec4f(normalize(sum), 1.5 - .5 * f32(!thick)), open > .5);
        if (thick) {
          var air = vec3f(0.);
          for (var m = 0u; m < 4u; m++) { air += y[m] * (x[0] * gas[4u * m] + x[1] * gas[4u * m + 1u] + x[2] * gas[4u * m + 2u] + x[3] * gas[4u * m + 3u]).xyz; }
          hazes[k] = vec4f(max(air.xy, vec2f(0.)), clamp(air.z, 0., 1.), 0.);
        }
      } else {
        left.at[atomicAdd(&left.n, 1u)] = k;
      }
    }
  }
}`,
  /** How many groups of 64 that comes to. */
  count: `${LEFT}@group(0) @binding(5) var<storage, read_write> groups: array<u32, 3>;
@compute @workgroup_size(1) fn main() { groups = array<u32, 3>((atomicLoad(&left.n) + 63u) / 64u, 1u, 1u); }`,
  rest: `${HEAD}${GAS}${rays}${LIGHT}${HAZE}${LEFT}@compute @workgroup_size(64) fn main(@builtin(global_invocation_id) id: vec3u) {
  if (id.x >= atomicLoad(&left.n)) { return; }
  let k = left.at[id.x];
  let wide = u32(U.size.x);
  light[k] = follow(vec2f(f32(k % wide), f32(k / wide)));
  if (G.high.x > 0.) { hazes[k] = haze; }
}`,
  /** Instead of all that a ray for each pixel of some rows. */
  every: `${HEAD}${GAS}${rays}${LIGHT}${HAZE}@compute @workgroup_size(8, 8) fn main(@builtin(global_invocation_id) id: vec3u) {
  let wide = vec2u(u32(U.size.x), u32(U.size.w));
  if (any(id.xy >= wide)) { return; }
  let k = id.y * wide.x + id.x;
  light[k] = follow(vec2f(id.xy) + vec2f(0., U.size.z));
  if (G.high.x > 0.) { hazes[k] = haze; }
}`,
  /** The sky in the direction of each ray, as SKY and TONE of card.js have it. */
  paint: `${HEAD}${GAS}@group(0) @binding(3) var<storage, read> light: array<vec4f>;
@group(0) @binding(6) var<storage, read_write> pixels: array<u32>;
@group(0) @binding(8) var<storage, read> hazes: array<vec4f>;
@group(1) @binding(0) var clouds: texture_2d<f32>;
@group(1) @binding(1) var cells: texture_2d<f32>;
@group(1) @binding(2) var stars: texture_2d<f32>;
@group(1) @binding(3) var heat: texture_2d<f32>;
const PI = 3.14159265358979;
const STAR = ${((0.09 * Math.PI) / 180).toFixed(10)};
fn black(t: f32) -> vec4f {
  let u = clamp(log(t / ${HEAT.from}.) / ${Math.log(HEAT.to / HEAT.from)}, 0., 1.) * ${HEAT.n - 1}.;
  let i = min(i32(u), ${HEAT.n - 2});
  return mix(textureLoad(heat, vec2i(i, 0), 0), textureLoad(heat, vec2i(i + 1, 0), 0), u - f32(i));
}
fn glow(lum: f32, t: f32) -> vec3f { return lum * black(t).rgb; }
/* closeness to the nearest line of a grid of latitudes and longitudes, in degrees */
fn lines(d: vec3f, place: vec2f, step: f32, width: f32) -> f32 {
  var off = place / step;
  off = abs(off - floor(off + .5)) * step * vec2f(cos(radians(place.y)), 1.) / width;
  return max(exp(-off.y * off.y), select(0., exp(-off.x * off.x), abs(place.y) < 90. - .5 * step));
}
fn cloud(place: vec2f) -> vec2f {
  let size = vec2f(${CLOUDS[0]}., ${CLOUDS[1]}.);
  let u = (place / vec2f(360., 180.) + .5) * size - .5;
  let k = vec2i(floor(u));
  let f = u - floor(u);
  let x = vec2i((k.x + ${CLOUDS[0]}) % ${CLOUDS[0]}, (k.x + 1) % ${CLOUDS[0]});
  let y = clamp(vec2i(k.y, k.y + 1), vec2i(0), vec2i(${CLOUDS[1] - 1}));
  return mix(mix(textureLoad(clouds, vec2i(x.x, y.x), 0), textureLoad(clouds, vec2i(x.y, y.x), 0), f.x), mix(textureLoad(clouds, vec2i(x.x, y.y), 0), textureLoad(clouds, vec2i(x.y, y.y), 0), f.x), f.y).rg;
}
fn sky(d: vec3f) -> vec3f {
  let place = degrees(vec2f(atan2(d.y, d.x), asin(clamp(d.z, -1., 1.))));
  let behind = i32(G.lean.z);
  var c = vec3f(0.);
  if (G.lean.w >= 0.) { c = glow(.1 * lines(d, place, select(15., G.lean.w, G.lean.w > 0.), .16), 14000.); }
  if (behind == 2) { // another colour for each quarter of the way round
    let square = vec2i(floor(place / ${CHEQUERS.wide}.));
    let hue = array<vec3f, 4>(${CHEQUERS.quarters.map((c) => `vec3f(${c})`)})[i32(floor(place.x / 90.)) & 3];
    c += select(hue, .25 * hue, ((square.x + square.y) & 1) == 1);
  }
  if (behind >= 2) { return c; }
  let seen = cloud(place);
  if (behind == 0) { c += glow(seen.r, 1e4 * seen.g); }
  let bd = asin(min(abs(dot(d, normalize(vec3f(.3, .9, .35)))), 1.)) / .14;
  c += 1.6 * glow(.045 * exp(-bd * bd), 5000.);
  // the stars of the cells of 2 degrees that this one could be lit by
  let wide = vec2f(min(.25 / max(cos(radians(place.y)), 1e-3), 4.), .25);
  let low = vec2i(floor((place - wide) / 2.)) + vec2i(90, 45);
  let high = vec2i(floor((place + wide) / 2.)) + vec2i(90, 45);
  for (var j = max(low.y, 0); j <= min(high.y, 89); j++) {
    for (var i = low.x; i <= high.x; i++) {
      let cell = vec2i(textureLoad(cells, vec2i((i + 180) % 180, j), 0).rg);
      for (var k = cell.x; k < cell.x + cell.y; k++) {
        let s = textureLoad(stars, vec2i(k % ${STARS}, k / ${STARS}), 0);
        let off = d - s.xyz;
        let w = exp(-dot(off, off) / (STAR * STAR));
        if (w > 1e-3) { c += 1.44 * glow(w * floor(s.w) / 4096., 1e5 * fract(s.w)); }
      }
    }
  }
  return c;
}
fn tone(c: vec3f) -> vec3f {
  let y = max(dot(c, vec3f(.2126, .7152, .0722)), 1e-9);
  let bright = log(1. + 6. * y) / log(361.);
  var q = max(c / y * bright, vec3f(0.));
  let top = max(q.r, max(q.g, q.b));
  let full = min(bright, 1.);
  if (top > 1.) { q = clamp(full + (q - full) * clamp((full - 1.) / (full - top - 1e-6), 0., 1.), vec3f(0.), vec3f(1.)); }
  return select(12.92 * q, 1.055 * pow(max(q, vec3f(1e-9)), vec3f(1. / 2.4)) - .055, q >= vec3f(.0031308));
}
/* the light of gas of the kind k at the radius r, as GLOW in gas.js has it */
fn gas(k: i32, r: f32, g: f32, clump: f32) -> vec3f {
  let t = G.ring.z * sqrt(warmth(k, r)) * select(1., g, G.ring.w > .5);
  if (t < ${HEAT.from}.) { return vec3f(0.); }
  let all = t / G.ring.z;
  let c = 1. - exp(-G.high.w * clump * pow(all, 4.) * max(black(t).rgb, vec3f(0.)));
  return select(12.92 * c, 1.055 * pow(max(c, vec3f(1e-9)), vec3f(1. / 2.4)) - .055, c >= vec3f(.0031308));
}
/* light gathered in gas over what there is behind it, as OVER in haze.js has it */
fn over(it: vec3f, behind: vec3f) -> vec3f {
  let line = select(behind / 12.92, pow((behind + .055) / 1.055, vec3f(2.4)), behind >= vec3f(.04045));
  let c = 1. - exp(-G.high.w * it.x * max(black(G.ring.z * it.y / max(it.x, 1e-9)).rgb, vec3f(0.))) * (1. - it.z * line);
  return select(12.92 * c, 1.055 * pow(max(c, vec3f(1e-9)), vec3f(1. / 2.4)) - .055, c >= vec3f(.0031308));
}
@compute @workgroup_size(8, 8) fn main(@builtin(global_invocation_id) id: vec3u) {
  let wide = vec2u(u32(U.size.x), u32(U.size.w));
  if (any(id.xy >= wide)) { return; }
  let k = id.y * wide.x + id.x;
  let came = light[k];
  var c = vec3f(0.);
  if (came.w > 1.75) { c = gas(i32(came.w + .5) - 2, came.x, came.y, came.z); } else if (came.w > .5) { c = tone(sky(came.xyz)); }
  if (G.high.x > 0. && (came.w == 1.5 || came.w == .25) && hazes[k].z < 1.) { c = over(hazes[k].xyz, c); }
  pixels[k] = pack4x8unorm(vec4f(c, 1.));
}`,
});
export const CODE = programs(FIELDS + RAYS);
/** What the net comes to for a window of so many pixels. */
const netOf = (w, h) => [w, h].map((n) => Math.floor((n - 1) / NET) + 4);
/** The numbers of Told for a window `w` by `h` pixels and `rows` of its rows from `from` on. */
export function told({ half, set: s }, w, h, from = 0, rows = h) {
  const [i, j] = netOf(w, h);
  return new Float32Array([
    ...s.at, s.fine, ...s.ahead, s.share, ...s.right, s.span, ...s.up, s.base, ...[s.frac_, s.step_, i, j].flatMap((v, k) => [...s.lower[k], v]),
    ...s.m, ...s.a, ...s.edge, ...half, ...s.left, 0, w, h, from, rows,
  ]);
}

/** The numbers of Gas. */
const AIR = 20 + 4 * (3 * CLUMPS + 3 * ROWS);
/** The same for gas of another kind, of which only this counts: how high it is over its radius, and how bright and how hot it is shown. */
export function airOf({ high, bright, hot, behind = "clouds", lines = 15 }) {
  const all = new Float32Array(AIR);
  all.set([0, 0, 0, 0, 0, 0, hot, 1, 0, 0, 0, 1, high, 1, 0, bright, 1, 0, gr.BEHIND.indexOf(behind), lines || -1]);
  return all;
}
function gasOf({ tables, set: s }) {
  const all = new Float32Array(AIR);
  if (!s.gas) return all;
  // an eye so close to the plane sees the gas as a line, which a net of rays would miss
  const flat = !s.high && Math.abs(s.lean[0] * s.at[2] - s.lean[1] * s.at[1]) < 0.12 * Math.hypot(...s.at);
  all.set([...s.inner, ...s.outer, ...s.ring, s.hot, Number(s.shifted), ...s.low, flat ? 2 : 1, s.high, s.deep, s.between, s.bright, ...s.lean, 0, 0, ...s.clumps.flat()]);
  all.set(tables, 20 + 12 * CLUMPS);
  return all;
}

/** Does all of it on a device, for the lab and for its check alike. */
export class Tracer {
  /** Another one with the same programs and the same sky, and with rays and pixels of its own. */
  twin() {
    return Object.assign(new Tracer(), this, { buffers: {} });
  }
  static async make(device, code = CODE) {
    const compute = async ([name, code]) => [name, await device.createComputePipelineAsync({ layout: "auto", compute: { module: device.createShaderModule({ code }), entryPoint: "main" } })];
    return Object.assign(new Tracer(), { device, buffers: {}, does: Object.fromEntries(await Promise.all(Object.entries(code).map(compute))) });
  }
  /** A buffer by its name, made anew where it is too small. */
  buffer(name, size, usage) {
    const have = this.buffers[name];
    if (have?.size >= size) return have;
    have?.destroy();
    return (this.buffers[name] = this.device.createBuffer({ size: Math.ceil(size / 4) * 4, usage: usage | GPUBufferUsage.COPY_DST }));
  }
  /** The holes' way, as wayFor() gives it. */
  lay(data) {
    this.device.queue.writeBuffer(this.buffer("way", data.byteLength, GPUBufferUsage.STORAGE), 0, data);
    this.rows = data.byteLength;
  }
  #group(name, bound, k = 0) {
    const entries = Object.entries(bound).map(([binding, resource]) => ({ binding: +binding, resource }));
    return this.device.createBindGroup({ layout: this.does[name].getBindGroupLayout(k), entries });
  }
  /** One program over so many groups, or as many as a buffer says. */
  #run(encoder, name, bound, groups, more) {
    const pass = encoder.beginComputePass();
    pass.setPipeline(this.does[name]);
    pass.setBindGroup(0, this.#group(name, Object.fromEntries(Object.entries(bound).map(([k, b]) => [k, b instanceof GPUBuffer ? { buffer: b } : b]))));
    if (more) pass.setBindGroup(1, more);
    if (Array.isArray(groups)) pass.dispatchWorkgroups(...groups);
    else pass.dispatchWorkgroupsIndirect(groups, 0);
    pass.end();
  }
  /** Follows the rays of a window, all of them or as many as it needs: into the buffer "light", four numbers a pixel. */
  rays(encoder, given, w, h, { from = 0, rows = h, every = false } = {}) {
    const { STORAGE, UNIFORM, INDIRECT, COPY_SRC } = GPUBufferUsage;
    const numbers = told(given, w, h, from, rows);
    const U = this.buffer("told", numbers.byteLength, UNIFORM);
    this.device.queue.writeBuffer(U, 0, numbers);
    const air = given.air ?? gasOf(given);
    const G = this.buffer("gas", air.byteLength, STORAGE);
    this.device.queue.writeBuffer(G, 0, air);
    const way = { buffer: this.buffers.way, size: this.rows };
    let more = given.more; // what rays of another kind are bound to
    if (!more) {
      const maps = this.buffer("fields", 4 * 3 * MAPS.w * MAPS.h, STORAGE);
      if (given.fields) this.device.queue.writeBuffer(maps, 0, given.fields);
      more = { 9: maps };
    }
    const light = this.buffer("light", 16 * w * rows, STORAGE | COPY_SRC);
    const hazes = this.buffer("hazes", given.set.high ? 16 * w * rows : 16, STORAGE | COPY_SRC);
    const run = (...all) => this.#run(encoder, ...all);
    if (every) return run("every", { 0: U, 1: way, 3: light, 7: G, 8: hazes, ...more }, [w, rows].map((n) => Math.ceil(n / 8)));
    const wide = netOf(w, h);
    const net = this.buffer("net", 16 * wide[0] * wide[1], STORAGE);
    const air_ = this.buffer("airs", given.set.high ? 16 * wide[0] * wide[1] : 16, STORAGE);
    const left = this.buffer("left", 4 + 4 * w * h, STORAGE | COPY_SRC);
    const groups = this.buffer("groups", 12, STORAGE | INDIRECT);
    encoder.clearBuffer(left, 0, 4);
    run("net", { 0: U, 1: way, 2: net, 7: G, 10: air_, ...more }, wide.map((n) => Math.ceil(n / 8)));
    run("fill", { 0: U, 2: net, 3: light, 4: left, 7: G, 8: hazes, 10: air_ }, [w, h].map((n) => Math.ceil(n / NET / 8)));
    run("count", { 4: left, 5: groups }, [1]);
    run("rest", { 0: U, 1: way, 3: light, 4: left, 7: G, 8: hazes, ...more }, groups);
  }
  /** Which textures the sky is painted from, once. */
  stars({ clouds, cells, stars, heat }) {
    const { COPY_DST, TEXTURE_BINDING } = GPUTextureUsage;
    const made = [clouds, cells, stars, heat].map(({ w, h, parts, data, full = h }) => {
      const texture = this.device.createTexture({ size: [w, full], format: { 2: "rg32float", 4: "rgba32float" }[parts], usage: COPY_DST | TEXTURE_BINDING });
      if (h) this.device.queue.writeTexture({ texture }, data, { bytesPerRow: 4 * parts * w }, [w, h]);
      return texture;
    });
    this.clouds = made[0];
    this.painted = this.#group("paint", made.map((t) => t.createView()), 1);
  }
  /** Paints what "light" holds, into the buffer "pixels", four bytes each. */
  paint(encoder, w, rows) {
    const { told, light, gas, hazes } = this.buffers;
    const pixels = this.buffer("pixels", 4 * w * rows, GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC);
    this.#run(encoder, "paint", { 0: told, 3: light, 6: pixels, 7: gas, 8: hazes }, [w, rows].map((n) => Math.ceil(n / 8)), this.painted);
  }
  /** Follows and paints, and gives `{ pixels, rays }`: RGBA row by row from the top, and how many rays that took. */
  async picture(given, w, h, how = {}) {
    const { device } = this;
    const { rows = h, every = false } = how;
    const encoder = device.createCommandEncoder();
    this.rays(encoder, given, w, h, how);
    this.paint(encoder, w, rows);
    const bytes = 4 * w * rows;
    const back = this.buffer("back", bytes + 4, GPUBufferUsage.MAP_READ);
    encoder.copyBufferToBuffer(this.buffers.pixels, 0, back, 0, bytes);
    if (!every) encoder.copyBufferToBuffer(this.buffers.left, 0, back, bytes, 4);
    device.queue.submit([encoder.finish()]);
    await back.mapAsync(GPUMapMode.READ, 0, bytes + 4);
    const all = back.getMappedRange(0, bytes + 4).slice(0);
    back.unmap();
    const [i, j] = netOf(w, h);
    return { pixels: new Uint8ClampedArray(all, 0, bytes), rays: every ? w * rows : i * j + new Uint32Array(all, bytes, 1)[0] };
  }
}

/**
 * A card of drawn() in card.js that does it with WebGPU. One picture is on its way at a time. What it gives is the last one that has come, which holds the
 * window alone and not all of the lab's picture, and it asks for the lab to be drawn once more when the next has.
 */
export class Card {
  closed = false;
  share = FIRST;
  pace = 300; // pixels in a millisecond, as last measured
  rays = null; // that were followed for the last picture
  canvas = null;
  whole = false; // a picture that stands still is worth a ray for every pixel in any case
  #busy = false;
  #way = null;
  #has = null; // what the canvas shows
  constructor(tracer, again) {
    Object.assign(this, { tracer, again });
  }
  /** The next rows of the map of clouds, which all cards share. True once all are there. */
  ready() {
    const { device, clouds: texture } = this.tracer;
    if (rows >= CLOUDS[1]) return true;
    device.queue.writeTexture({ texture, origin: [0, rows] }, clouds(rows, SLICE), { bytesPerRow: 16 * CLOUDS[0] }, [CLOUDS[0], SLICE]);
    rows += SLICE;
    return rows >= CLOUDS[1];
  }
  /** Sends for a picture, and does `then` with it and with the milliseconds that it took. */
  #send(scene, one, w, h, how, then) {
    const way = wayFor(scene.binary);
    if (this.#way?.key !== way.key) this.tracer.lay(way.data);
    this.#way = way;
    this.#busy = true;
    const from = performance.now();
    this.tracer.picture(uniforms(scene, one, way), w, h, how).then(({ pixels, rays }) => {
      if (this.closed) return;
      this.#busy = false;
      then(pixels, rays, Math.max(performance.now() - from, 0.5));
      this.again?.();
    }).catch((e) => this.closed || fail(e.message)); // what was on its way does not arrive any more once its buffers are gone
  }
  /** Gives back what it holds on the device. What all cards share stays. */
  close() {
    this.closed = true;
    for (const buffer of Object.values(this.tracer.buffers)) buffer.destroy();
    this.tracer.buffers = {};
    this.again = this.canvas = null;
  }
  draw({ windows: [one], scene, ratio }) {
    const key = JSON.stringify([one, scene, ratio]);
    if (this.#busy || this.#has === key) return this.canvas;
    const [w, h] = [one.w, one.h].map((v) => Math.max(Math.round(v * ratio * this.share), NET));
    this.#send(scene, one, w, h, {}, (pixels, rays, took) => {
      this.canvas ??= document.createElement("canvas");
      if (this.canvas.width !== w || this.canvas.height !== h) Object.assign(this.canvas, { width: w, height: h });
      this.canvas.getContext("2d").putImageData(new ImageData(pixels, w, h), 0, 0);
      [this.rays, this.#has] = [rays, key];
      this.share = Math.min(Math.max(this.share * Math.min(Math.max(Math.sqrt(MOVING / took), 0.5), 1.25), 0.2), 1);
    });
    return this.canvas;
  }
  /** The next strip of a picture that stands still, as for WebGL 2. */
  finer(sheet) {
    const { windows: [one], scene, ratio } = sheet;
    if (this.#busy) return sheet.canvas ?? this.canvas;
    const [w, h] = [one.w, one.h].map((v) => Math.round(v * ratio));
    if (!sheet.canvas) { // what is there already, until the strips have covered it
      const quick = this.draw(sheet);
      if (!quick || this.#busy) return quick;
      Object.assign(sheet, { canvas: Object.assign(document.createElement("canvas"), { width: w, height: h }), rows: 0 });
      sheet.canvas.getContext("2d").drawImage(quick, 0, 0, w, h);
    }
    const from = sheet.rows;
    const rows = Math.min(Math.max(Math.round((this.pace * RESTING) / w), 1), h - from);
    this.#send(scene, one, w, h, { from, rows, every: true }, (pixels, rays, took) => {
      sheet.canvas.getContext("2d").putImageData(new ImageData(pixels, w, rows), 0, from);
      this.pace = Math.min((w * rows) / took, 2 * this.pace);
      sheet.rows += rows;
      sheet.done = sheet.rows >= h;
      if (sheet.done) this.rays = w * h;
    });
    return sheet.canvas;
  }
}
/** Whether this thread's browser has an adapter for WebGPU, as far as is known yet: it is asked at the first call. For a simulation, which may be in a worker. */
export function hasGpu() {
  if (hasGpu.is === undefined) {
    hasGpu.is = false;
    globalThis.navigator?.gpu?.requestAdapter().then((it) => (hasGpu.is = Boolean(it)), () => {});
  }
  return hasGpu.is;
}
let rows = 0; // of the clouds that are on the device
let first; // the tracer that the cards are made from: undefined until it is known whether there is one, and null if not
let why = null;
const waiting = new Set(); // who wants to draw once more when that is known, or has changed
function known(tracer, what = null) {
  if (first === null) return;
  [first, why] = [tracer, what];
  const all = [...waiting];
  waiting.clear();
  for (const again of all) again();
}
const fail = (what) => known(null, what);
async function ask() {
  const adapter = await navigator.gpu.requestAdapter({ powerPreference: "high-performance" });
  if (!adapter) return fail("no adapter");
  const { maxBufferSize, maxStorageBufferBindingSize } = adapter.limits;
  const device = await adapter.requestDevice({ requiredLimits: { maxBufferSize, maxStorageBufferBindingSize } });
  device.lost.then((it) => fail(`the device was lost: ${it.message}`));
  device.addEventListener("uncapturederror", (e) => fail(e.error.message));
  const tracer = await Tracer.make(device);
  tracer.stars({ ...stock(0), clouds: { w: CLOUDS[0], h: 0, full: CLOUDS[1], parts: 4 } });
  known(tracer);
}
/**
 * The card for drawn() in card.js, one for each picture, whose `keep` holds it. It is null where there is no WebGPU, and while the browser is still being
 * asked, and from the moment on that anything goes wrong: then WebGL 2 draws. `again` asks for the picture to be drawn once more.
 */
export function gpu(keep, again) {
  if (!gpu.asked) {
    gpu.asked = true;
    if (typeof document === "undefined" || !globalThis.navigator?.gpu) first = null;
    else {
      ask().catch((e) => fail(e.message));
      setTimeout(() => first === undefined && fail("it took too long"), 30000);
    }
  }
  if (first !== null && again) waiting.add((keep.again ??= again));
  return first ? (keep.gpu ??= gpu.last = new Card(first.twin(), again)) : null;
}
/** For a picture that is taken down: nothing here knows of it any more. */
export function leave(keep) {
  waiting.delete(keep.again);
  keep.gpu?.close();
  keep.gpu = keep.again = null;
}
/** How it stands, for whoever looks into it: the reason why there is none, if one is known. */
gpu.why = () => why;
