/* apple.js: the drawing of GRKit's intro, as a component of TeXCast (intro.tex, README.md in this folder).
   One parameter, t in seconds, gives the whole picture, so any moment can be drawn by itself.

   The apple is a surface of revolution, drawn as a mesh, and what crawls on it follows that surface:
     - the two ants set off side by side and parallel, and walk the surface's geodesics. The paths are integrated here (walk()),
       not drawn by hand, and check.mjs holds them to Clairaut's relation. The apple's curvature alone makes them meet.
     - the tunnel is as wide as Ellis's wormhole, sqrt(b^2 + (k l)^2) at the distance l from its middle, and shorter than the
       shortest way round the outside (check.mjs).
     - the falling apple falls at one constant acceleration, down and up again.
   The last picture is the first one: the tunnel's far mouth opens on the orchard before the apple fell. */
(function () {
'use strict';
const {sin, cos, PI, hypot, exp, log, sqrt, min, max, abs, floor, atan2} = Math;

// ---------------------------------------------------------------- the times, in seconds
const T = {
  drop: 0.7, bonk: 1.12, slow: 1.5, close: 2.5,            // the apple lets go, lands, slows down at the top of its bounce, fills the picture
  walk: 2.6, meet: 4.15, cut: 4.5, lid: 5.15, jump: 5.25, // the ants set off, bump, cut a disc, lift it, go in
  side: 5.45, dig: 5.95, out: 7.15, turn: 7.85, dive: 8.1, end: 9.4,  // the apple turns, they dig, are out, it turns again, and in we go
};

// ---------------------------------------------------------------- small helpers
const clamp = (x, a = 0, b = 1) => min(b, max(a, x));
const mix = (a, b, u) => a + (b - a) * u;
const mix3 = (a, b, u) => a.map((x, i) => mix(x, b[i], u));
const ramp = (t, a, b) => clamp((t - a) / (b - a));
const smooth = (u) => u * u * u * (u * (6 * u - 15) + 10);
const ease = (t, a, b) => smooth(ramp(t, a, b));
const back = (u) => 1 + 2.7 * (u - 1) ** 3 + 1.7 * (u - 1) ** 2;       // past the end and home again
const n2 = (x) => (Math.round(x * 100) / 100).toString();
const add = (a, b, k = 1) => [a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2]];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const unit = (a) => { const l = hypot(...a) || 1; return a.map((x) => x / l); };
const hex = (c) => '#' + c.map((x) => Math.round(clamp(x, 0, 255)).toString(16).padStart(2, '0')).join('');
const noise = (k) => { const x = sin(k * 127.1 + 311.7) * 43758.5453; return x - floor(x); };
const poly = (pts, attr) => `<path d="M${pts.map((p) => n2(p[0]) + ' ' + n2(p[1])).join('L')}${attr.includes('fill="none"') ? '' : 'Z'}" ${attr}/>`;
const disc = (x, y, r, fill, more = '') => `<circle cx="${n2(x)}" cy="${n2(y)}" r="${n2(r)}" fill="${fill}" ${more}/>`;

// ---------------------------------------------------------------- the apple's surface, in units of its radius
const TALL = 1.02;
/** theta from the stem (0) to the calyx (pi) gives the distance r from the axis and the height z. */
function profile(th) {
  const f = 1 - 0.46 * exp(-((th / 0.46) ** 2)) - 0.17 * exp(-(((PI - th) / 0.36) ** 2));
  return [f * sin(th) * (0.98 + 0.1 * cos(th)), TALL * f * cos(th) * (1 + 0.04 * cos(th))];
}
function slope(th) {
  const h = 1e-4, a = profile(th + h), b = profile(th - h);
  return [(a[0] - b[0]) / 2 / h, (a[1] - b[1]) / 2 / h];
}
const point = (th, ph) => { const [r, z] = profile(th); return [r * sin(ph), -r * cos(ph), z]; };       // ph = 0 looks at us
const along = (th, ph) => { const s = slope(th), l = hypot(...s); return [s[0] / l * sin(ph), -s[0] / l * cos(ph), s[1] / l]; };   // down the meridian
const across = (th, ph) => [cos(ph), sin(ph), 0];                                                          // round the axis
const normal = (th, ph) => cross(along(th, ph), across(th, ph));

// A geodesic: y = [theta, phi, psi], psi the angle from the meridian. Clairaut: r sin(psi) keeps its value.
function rate([th, , psi]) {
  const [r] = profile(th), [dr, dz] = slope(th), e = hypot(dr, dz);
  return [cos(psi) / e, sin(psi) / r, -dr / e / r * sin(psi)];
}
function step(y, ds) {
  const at = (k, h) => y.map((v, i) => v + h * k[i]);
  const a = rate(y), b = rate(at(a, ds / 2)), c = rate(at(b, ds / 2)), d = rate(at(c, ds));
  return y.map((v, i) => v + ds / 6 * (a[i] + 2 * b[i] + 2 * c[i] + d[i]));
}
/** The path of the ant on the right, from its start to the meridian where it meets the other: [theta, phi, psi] at every ds.
    Both start on the geodesic that crosses that meridian squarely at `low`, `apart` to either side, and square to it: parallel. */
function walk(low = 2.02, apart = 0.47, ds = 0.01) {
  let y = [low, 0, PI / 2];
  for (let i = 0; i < 100; i++) y = step(y, apart / 100);
  y = [y[0], y[1], y[2] + PI / 2];
  const path = [y];
  while (y[1] > 0 && path.length < 400) path.push(y = step(y, ds));
  return path;
}
const DS = 0.01, PATH = walk(), MEET = PATH[PATH.length - 1][0];
/** The ant on side +1 or -1 after the length s: where, and which way. */
function geodesic(s, side) {
  const x = clamp(s / DS, 0, PATH.length - 1.001), i = floor(x), u = x - i, y = PATH[i].map((v, k) => mix(v, PATH[i + 1][k], u));
  return {th: y[0], ph: side * y[1], psi: side * y[2]};
}
const heading = ({th, ph, psi}) => add(along(th, ph).map((x) => x * cos(psi)), across(th, ph), sin(psi));

// ---------------------------------------------------------------- from the apple to the picture: x right, y up, z towards us, in mm
function pose(yaw, tilt, roll, size) {
  const [cy, sy, ct, st, cr, sr] = [cos(yaw), sin(yaw), cos(tilt), sin(tilt), cos(roll), sin(roll)];
  const turn = ([x, y, z]) => {
    const a = cy * x - sy * y, b = sy * x + cy * y;        // about the stem
    const up = ct * z + st * b, out = -ct * b + st * z;     // the stem towards us
    return [cr * a - sr * up, sr * a + cr * up, out];
  };
  const eye = [[1, 0, 0], [0, 1, 0], [0, 0, 1]].map((e) => turn(e)[2]);   // towards us, in the apple's own frame
  return {turn, eye, size, put: (p) => turn(p).map((x) => x * size)};
}
/** Whether a point of the surface is seen: it faces us, and no other part of the apple is in front of it. */
function seen(P, p, n) {
  if (dot(n, P.eye) < 0.02) return false;
  for (let k = 1; k <= 14; k++) {
    const q = add(p, P.eye, 0.06 * k), r = hypot(q[0], q[1]), [pr, pz] = profile(atan2(r, q[2] / TALL));
    if (hypot(r, q[2]) < hypot(pr, pz) - 0.012) return false;
  }
  return true;
}

const LIGHT = unit([-0.45, 0.62, 0.64]);
function skin(th, ph, n, gloss) {
  const streak = 0.5 + 0.5 * sin(ph * 9 + 3 * sin(ph * 4 + 1) + th * 1.5), gold = clamp(1.15 * exp(-((th / 0.62) ** 2)) + 0.16 * streak * exp(-(((th - 0.9) / 0.6) ** 2)));
  const base = mix3(mix3([214, 38, 48], [178, 20, 46], ramp(th, 1.2, 2.6)), [232, 190, 84], gold);
  const l = dot(n, LIGHT), lit = 0.46 + 0.64 * max(0, l) + 0.1 * max(0, -l);
  const rim = 0.55 * max(0, 1 - max(0, n[2])) ** 3 * max(0, n[0] * 0.8 - n[1] * 0.3 + 0.3);
  const shine = max(0, 2 * l * n[2] - LIGHT[2]) ** 14;                               // Phong's, with the eye straight ahead
  return add(add(base.map((x) => x * lit), [255, 236, 214], 0.55 * shine * gloss), [120, 120, 235], rim * 0.75);
}
/** The apple with its middle at (cx, cy). `fine`: how fine its mesh is. `grid`: how much its coordinate lines show. */
function apple(P, cx, cy, {fine = 1, grid = 0, gloss = 1} = {}) {
  const [N, M] = fine > 0.6 ? [76, 124] : [34, 52], faces = [];
  const ths = Array.from({length: N + 1}, (_, i) => clamp(PI * (i / N - 0.045 * sin(2 * PI * i / N)), 1e-3, PI - 1e-3));
  const net = ths.map((th) => Array.from({length: M}, (_, j) => P.put(point(th, 2 * PI * j / M))));
  for (let i = 0; i < N; i++) for (let j = 0; j < M; j++) {
    const k = (j + 1) % M, th = (ths[i] + ths[i + 1]) / 2, ph = 2 * PI * (j + 0.5) / M, n = P.turn(normal(th, ph));
    if (n[2] < -0.06) continue;
    const q = [net[i][j], net[i][k], net[i + 1][k], net[i + 1][j]];
    faces.push([q[0][2] + q[2][2], q, hex(skin(th, ph, n, gloss))]);
  }
  faces.sort((a, b) => a[0] - b[0]);
  const at = (p) => n2(cx + p[0]) + ' ' + n2(cy - p[1]);
  let s = `<g stroke-width="${n2(max(0.05, P.size * 0.009))}" stroke-linejoin="round">` + faces.map(([, q, c]) => `<path d="M${q.map(at).join('L')}Z" fill="${c}" stroke="${c}"/>`).join('') + '</g>';
  if (grid > 0.01) {
    let d = '';
    const line = (f, a, b, m) => { let pen = false;
      for (let i = 0; i <= m; i++) { const [th, ph] = f(mix(a, b, i / m)), p = point(th, ph), ok = seen(P, p, normal(th, ph)); if (ok) d += (pen ? 'L' : 'M') + at(P.put(p)); pen = ok; } };
    for (let j = 0; j < 24; j++) line((u) => [u, 2 * PI * (j + 0.5) / 24], 0.12, PI - 0.3, 56);
    for (let i = 1; i < 12; i++) line((u) => [PI * i / 12, u], 0, 2 * PI, 96);
    s += `<path d="${d}" fill="none" stroke="#ffe3b0" stroke-width="${n2(P.size * 0.0075)}" opacity="${n2(0.42 * grid)}"/>`;
  }
  return s;
}
/** The stem and its leaf, from the bottom of the dimple. */
function stem(P, cx, cy) {
  if (P.eye[2] < -0.35) return '';
  const base = profile(1e-3)[1], pts = [], w = P.size * 0.05, X = (p) => { const q = P.put(p); return n2(cx + q[0]) + ' ' + n2(cy - q[1]); };
  for (let i = 0; i <= 10; i++) { const u = i / 10, p = P.put([0.1 * u * u, 0.03 * u, base + 0.62 * u]); pts.push([cx + p[0], cy - p[1]]); }
  const a = X([0.05, 0.02, base + 0.42]), tip = X([0.62, 0.05, base + 0.72]);
  return poly(pts, `fill="none" stroke="#3d2417" stroke-width="${n2(w)}" stroke-linecap="round"`) + poly(pts.map((p) => [p[0] - w * 0.18, p[1]]), `fill="none" stroke="#7a5230" stroke-width="${n2(w * 0.35)}" stroke-linecap="round"`)
    + `<path d="M${a}Q${X([0.22, -0.14, base + 0.78])} ${tip}Q${X([0.36, 0.16, base + 0.38])} ${a}Z" fill="#4f9a4a"/><path d="M${a}Q${X([0.3, 0, base + 0.6])} ${tip}" fill="none" stroke="#a8d67a" stroke-width="${n2(w * 0.2)}"/>`;
}

// ---------------------------------------------------------------- an ant, built of balls in three dimensions, so that it can be seen from any side
/** at: where it stands (mm, about the middle cx, cy). f: forwards, up: away from the ground, both unit. size: its length. stride: how far it has
    walked. hat: [dome, brim]. wide: its eyes. hop: off the ground, in lengths. joy: its front legs in the air. */
function ant({at, f, up, size: S, stride = 0, hat = null, cx, cy, wide = 0, wave = 0, hop = 0, joy = 0}) {
  const side = unit(cross(f, up)), parts = [], DARK = '#2b1522', PALE = '#ffdcc8', edge = 0.42;
  let under = '';   // a pale edge all round, so that it shows on the sky as on the apple
  const world = (a, b, c) => add(add(add(at, f, a * S), side, b * S), up, (c + hop) * S);
  const X = (p) => n2(cx + p[0]) + ' ' + n2(cy - p[1]);
  const ball = (a, b, c, r) => { const p = world(a, b, c); under += disc(cx + p[0], cy - p[1], r * S + edge, PALE); parts.push([p[2] + r * S * 0.2, disc(cx + p[0], cy - p[1], r * S, DARK) + disc(cx + p[0] - r * S * 0.28, cy - p[1] - r * S * 0.34, r * S * 0.42, '#8a5670', 'opacity="0.55"')]); };
  const limb = (p, w) => {
    const line = (c, v) => `<path d="M${p.map(X).join('L')}" fill="none" stroke="${c}" stroke-width="${n2(v)}" stroke-linecap="round" stroke-linejoin="round"/>`;
    under += line(PALE, w * S + 1.3 * edge); parts.push([(p[0][2] + p[1][2] + p[2][2]) / 3 - 0.05 * S, line(DARK, w * S)]);
  };
  for (const b of [-1, 1]) for (let i = 0; i < 3; i++) {
    const a0 = 0.13 - 0.12 * i;
    if (joy && i === 0) { const j = joy * (1 + 0.12 * sin(wave * 14 + b)); limb([world(a0, 0.1 * b, 0.26), world(0.24, 0.3 * b, 0.55 * j + 0.2), world(0.3, 0.36 * b, 0.95 * j + 0.1)], 0.055); continue; }
    const u = (((stride / (0.55 * S) + ((i + (b > 0)) % 2 ? 0 : 0.5)) % 1) + 1) % 1;      // three feet down, three in the air
    const a1 = 0.4 - 0.4 * i + (u < 0.6 ? mix(0.13, -0.13, u / 0.6) : mix(-0.13, 0.13, (u - 0.6) / 0.4)), lift = u < 0.6 ? 0 : 0.12 * sin(PI * (u - 0.6) / 0.4);
    limb([world(a0, 0.1 * b, 0.24), world((a0 + a1) / 2 + 0.03, 0.3 * b, 0.36 + lift), world(a1, 0.46 * b, lift - hop * 0.5)], 0.055);
  }
  ball(-0.62, 0, 0.3, 0.27); ball(-0.4, 0, 0.28, 0.24); ball(-0.04, 0, 0.25, 0.15);
  const h = [0.36, 0.36 + 0.06 * joy];
  ball(h[0], 0, h[1], 0.25);
  for (const b of [-1, 1]) {
    const w = 0.07 * sin(wave * 7 + b);
    limb([world(h[0] + 0.12, 0.1 * b, h[1] + 0.16), world(h[0] + 0.3, 0.2 * b + w, h[1] + 0.42), world(h[0] + 0.52, 0.27 * b + w * 2, h[1] + 0.38)], 0.04);
    const r = 0.125 * (1 + 0.35 * wide), e = world(h[0] + 0.13, 0.135 * b, h[1] + 0.13), d = unit(add(f, up, 0.5));
    parts.push([e[2] + 0.12 * S, disc(cx + e[0], cy - e[1], r * S, '#fffaf0') + disc(cx + e[0] + d[0] * 0.055 * S, cy - e[1] - d[1] * 0.055 * S, 0.062 * S * (1 - 0.25 * wide), '#1a0d16')]);
  }
  if (hat) {   // a hard hat: a dome and its brim, square to `up`
    const c = world(h[0] - 0.05, 0, h[1] + 0.16), ring = (r) => Array.from({length: 20}, (_, i) => { const a = 2 * PI * i / 20, p = add(add(c, f, r * S * cos(a) * (cos(a) > 0 ? 1.18 : 1)), side, r * S * sin(a)); return [cx + p[0], cy - p[1]]; });
    const top = add(c, up, 0.08 * S), z = c[2] + (up[2] > -0.2 ? 0.16 * S : -0.2 * S);
    parts.push([z, poly(ring(0.3), `fill="${hat[1]}"`) + disc(cx + top[0], cy - top[1], 0.215 * S, hat[0]) + disc(cx + top[0] - 0.07 * S, cy - top[1] - 0.08 * S, 0.075 * S, '#ffffff', 'opacity="0.65"')]);
  }
  return `<g opacity="0.6">${under}</g>` + parts.sort((a, b) => a[0] - b[0]).map((p) => p[1]).join('');
}
const HATS = [['#ffd23f', '#e0a010'], ['#5fd6ff', '#2596c8']], TRAILS = ['#ffd23f', '#7fe0ff'];

// ---------------------------------------------------------------- the orchard. Its time runs before 0 too, for the picture at the end
const GROUND = 78, HANG = [66, 24.5], HEAD = [62.5, 50.5], SMALL = 3.3;    // the apple hangs over the head; SMALL is its radius there
const LAND = HEAD[1] - 10.8 - SMALL * 0.8, G = 2 * (LAND - HANG[1]) / (T.bonk - T.drop) ** 2;
const RISE = 10.5, UP = sqrt(2 * G * RISE);
/** The bounce runs slower and slower up to its top: its own time at t. */
const bounce = (t) => { const u = t - T.bonk, s = T.slow - T.bonk, left = UP / G - s; return u < s ? max(0, u) : s + left * (1 - exp(-(u - s) / left)); };
/** Where the small apple is, and how long it has been in the air since the bounce. */
function applePlace(t) {
  if (t < T.drop) return [HANG[0], HANG[1], 0];
  if (t < T.bonk) return [HANG[0], HANG[1] + G * (t - T.drop) ** 2 / 2, 0];
  const s = bounce(t);
  return [HANG[0] + 9 * s / (UP / G), LAND - UP * s + G * s * s / 2, s];
}
const STARS = Array.from({length: 90}, (_, i) => [noise(i) * 200 - 20, noise(i + 100) * 78 - 14, 0.12 + 0.28 * noise(i + 200) ** 3, noise(i + 300)]);
function sky(t, id, z = 1, night = 0, rise = 0) {
  let s = `<rect x="-60" y="-160" width="280" height="310" fill="url(#${id}sky)" transform="translate(0 ${n2(rise)})"/>`;
  if (night > 0) s += `<rect x="-60" y="-60" width="280" height="210" fill="url(#${id}deep)" opacity="${n2(night)}"/>`;
  return s + STARS.map(([x, y, r, p]) => disc(80 + (x - 80) * z, 40 + (y - 40) * z, r * (0.6 + 0.4 * z), '#fff6dd', `opacity="${n2(clamp((1.05 - y / 62) * (0.7 + 0.3 * sin(2.1 * t + 40 * p)) + night))}"`)).join('');
}
const CURLS = [[-7.6, -4.6, 3.5], [-9.3, 0.4, 3.7], [-9.7, 5.6, 3.7], [-8.8, 10.6, 3.5], [-6.6, 14.4, 3], [7.6, -4.6, 3.5], [9.3, 0.4, 3.7], [9.7, 5.6, 3.7], [8.8, 10.6, 3.5], [6.6, 14.4, 3]];
const CROWN = [[-4.6, -8.4, 3.9], [0, -9.7, 4], [4.6, -8.4, 3.9]];
function newton(t) {
  const hit = t - T.bonk, on = hit >= 0, breath = on ? 0 : sin(2 * PI * t / 3.3) * 0.35, jaw = on ? 1 : 0;
  const thud = on ? exp(-hit * 7) * cos(hit * 26) : 0;                                   // the head goes down and springs back
  const hop = on ? 9 * abs(sin(min(PI, hit * 5.2))) * exp(-hit * 1.1) : 0;             // the wig takes off
  const hx = HEAD[0], hy = HEAD[1] + 2.6 * thud + breath * 0.5, nod = on ? 0 : 6 + 2 * breath;
  const face = '#f3c6a5', shade = '#d99a7c', wig = '#eadfca', wigIn = '#c9b69a', coat = '#2c6c86', coatD = '#1e4d66';
  const y = (v) => n2(hy + v);
  // the far leg, along the ground
  let s = `<path d="M62 74 Q78 69.5 92 74.8" fill="none" stroke="#2f2d57" stroke-width="6.4" stroke-linecap="round"/><path d="M88 73.4 L98 75.6" fill="none" stroke="#e9dfcb" stroke-width="4.8" stroke-linecap="round"/>`
    + `<path d="M97 78 L97.4 73 Q101 72.2 102 68.4 Q105 68.2 104.8 72 L103.6 78Z" fill="#231a2e"/><rect x="98.5" y="72" width="2.8" height="2.6" rx="0.5" fill="none" stroke="#f0c65a" stroke-width="0.7"/>`;
  // the body
  s += `<path d="M51.6 ${n2(62.6 + breath)} Q62 ${n2(57 + breath)} 72.4 ${n2(62.6 + breath)} L74.6 77.6 Q61 79.8 48.4 77.6Z" fill="${coat}"/><path d="M58.6 61 L66.8 61 L68.4 78 L57 78Z" fill="#e0a63c"/>`
    + [65.4, 68.6, 71.8, 75].map((v) => disc(62.6, v, 0.55, '#8a5a18')).join('') + `<path d="M58.6 60.4 L56 78 M67 60.6 L70 78" stroke="${coatD}" stroke-width="0.9" fill="none"/>`;
  // the near leg, its knee up
  s += `<path d="M71 75.6 L82.6 66.4" stroke="#3b3970" stroke-width="7" stroke-linecap="round" fill="none"/><path d="M82.8 66.6 L87 75.4" stroke="#f4ead6" stroke-width="5" stroke-linecap="round" fill="none"/><circle cx="82.8" cy="66.8" r="3.6" fill="#3b3970"/>`
    + `<path d="M84.4 78 L84.8 74.4 Q89.2 75.8 93.2 75 Q95.4 75.6 95.2 78Z" fill="#2b2038"/><rect x="86.8" y="74" width="3" height="2.4" rx="0.5" fill="none" stroke="#f0c65a" stroke-width="0.7"/>`;
  // the book: open on the knee, then in the air
  const fly = on ? hit : 0;
  s += `<g transform="translate(${n2(81 + 26 * fly)} ${n2(60 - 62 * fly + 80 * fly * fly)}) rotate(${n2(-8 + 330 * fly)}) scale(1.15)"><path d="M-6.4 -1.6 L0 0.9 L6.4 -1.6 L6.4 2 L0 4.2 L-6.4 2Z" fill="#a03444"/><path d="M-5.8 -2.5 Q-2.6 -2.9 0 -0.4 Q2.6 -2.9 5.8 -2.5 L5.8 1 Q2.6 0.6 0 3.1 Q-2.6 0.6 -5.8 1Z" fill="#fff7e4"/>`
    + `<path d="M0 -0.4V3.1M-4.8 -1.3Q-2.6 -1.5 -1 0M-4.8 -0.1Q-2.6 -0.3 -1 1.2M4.8 -1.3Q2.6 -1.5 1 0M4.8 -0.1Q2.6 -0.3 1 1.2" stroke="#b8a98c" stroke-width="0.35" fill="none"/></g>`;
  // the arms: holding the book, then thrown up
  const a = on ? back(clamp(hit / 0.22)) : 0;
  const arm = (x, v, e, h) => { const d = `M${x} ${v} Q${n2(e[0])} ${n2(e[1])} ${n2(h[0])} ${n2(h[1])}`; return `<path d="${d}" stroke="${coatD}" stroke-width="5.8" stroke-linecap="round" fill="none"/><path d="${d}" stroke="${coat}" stroke-width="4.8" stroke-linecap="round" fill="none"/>` + disc(h[0], h[1], 3, '#f8f0df') + disc(h[0] + mix(1.6, h[0] < 62 ? -0.6 : 0.6, a), h[1] - 1.8 * a - 0.2, 2.2, face); };
  s += arm(70.4, 65, [mix(76, 79, a), mix(68.4, 63, a)], [mix(83.6, 82.6, a), mix(62.6, 51.8, a)]) + arm(54, 65, [mix(56, 46.6, a), mix(74, 63, a)], [mix(74, 43.4, a), mix(63.4, 51.6, a)]);
  // the head: the wig's back, the face, the wig's front
  const curls = (list, dy) => list.map(([x, v, r], i) => { const q = 1 + 0.12 * thud * (i % 2 ? 1 : -1); return disc(hx + x * q, hy + v + dy, r, wig) + `<path d="M${n2(hx + x * q - r * 0.5)} ${n2(hy + v + dy + r * 0.15)}a${n2(r * 0.5)} ${n2(r * 0.5)} 0 1 1 ${n2(r * 0.75)} ${n2(r * 0.4)}" fill="none" stroke="${wigIn}" stroke-width="0.7" stroke-linecap="round"/>`; }).join('');
  s += `<g transform="rotate(${n2(nod)} ${hx} ${y(9)})"><ellipse cx="${hx}" cy="${y(3 - hop * 0.8)}" rx="9.6" ry="11.4" fill="${wigIn}"/>`
    + `<path d="M${hx - 3.4} ${y(8.6)}h6.8l1.6 4.4 -5 3 -5 -3Z" fill="#fffaf0"/><path d="M${hx - 1.6} ${y(11)}l-1.4 6 3 -1.4 3 1.4 -1.4 -6Z" fill="#fffaf0" stroke="#d9cfba" stroke-width="0.4"/>`
    + `<path d="M${hx - 7.2} ${y(-2)} Q${hx - 7.4} ${y(-9)} ${hx} ${y(-9)} Q${hx + 7.4} ${y(-9)} ${hx + 7.2} ${y(-2)} Q${hx + 7} ${y(6 + jaw)} ${hx + 2.4} ${y(9.6 + jaw)} Q${hx} ${y(10.8 + jaw)} ${hx - 2.4} ${y(9.6 + jaw)} Q${hx - 7} ${y(6 + jaw)} ${hx - 7.2} ${y(-2)}Z" fill="${face}"/>`
    + disc(hx - 4.7, hy + 3.7, 1.7, '#ec8f7a', 'opacity="0.5"') + disc(hx + 4.7, hy + 3.7, 1.7, '#ec8f7a', 'opacity="0.5"');
  if (!on) s += `<path d="M${hx - 5} ${y(-0.4)}q1.9 1.7 3.8 0M${hx + 1.2} ${y(-0.4)}q1.9 1.7 3.8 0" fill="none" stroke="#3b2430" stroke-width="0.8" stroke-linecap="round"/><path d="M${hx - 5.2} ${y(-3.6)}q2 -1.1 4 -0.2M${hx + 1.2} ${y(-3.8)}q2 -0.9 4 0.2" fill="none" stroke="#a48b72" stroke-width="1" stroke-linecap="round"/><path d="M${hx - 1.5} ${y(6.6)}q1.5 1 3 0" fill="none" stroke="#a04c48" stroke-width="0.8" stroke-linecap="round"/>`;
  else {
    const [ax, ay] = applePlace(t), d = hypot(ax - hx, ay - hy), lx = (ax - hx) / d * 0.9, ly = (ay - hy) / d * 1.2, pop = 1 + 0.3 * exp(-hit * 5);
    for (const e of [-3.1, 3.1]) s += `<ellipse cx="${n2(hx + e)}" cy="${y(-0.6)}" rx="${n2(2.35 * pop)}" ry="${n2(2.8 * pop)}" fill="#fffdf6" stroke="#d3a48c" stroke-width="0.35"/>` + disc(hx + e + lx, hy - 0.6 + ly, 1.1, '#2a1a26') + disc(hx + e + lx - 0.35, hy - 1 + ly, 0.36, '#ffffff');
    s += `<path d="M${hx - 5.6} ${y(-5.1 - hop * 0.1)}q2.4 -2 4.6 -0.9M${hx + 1} ${y(-6 - hop * 0.1)}q2.2 -1.1 4.6 0.9" fill="none" stroke="#a48b72" stroke-width="1.1" stroke-linecap="round"/><ellipse cx="${hx}" cy="${y(7.1)}" rx="1.9" ry="${n2(1.6 + 0.9 * exp(-hit * 4))}" fill="#7c2633"/><path d="M${hx - 1.1} ${y(8.2)}q1.1 -0.8 2.2 0" fill="#e0707a"/>`;
  }
  s += `<path d="M${hx + 0.2} ${y(0.4)}q2.4 3.6 0.2 4.4q-1.4 0.4 -2 -0.4" fill="${face}" stroke="${shade}" stroke-width="0.8" stroke-linecap="round"/>`;
  s += `<g transform="rotate(${n2(on ? 9 * exp(-hit * 2.2) * sin(hit * 17) : 0)} ${hx} ${y(0)})">` + curls(CURLS, -hop * 0.75) + `<path d="M${hx - 7.8} ${y(-3 - hop)} Q${hx - 6.4} ${y(-8 - hop)} ${hx} ${y(-6.9 - hop)} Q${hx + 6.4} ${y(-8 - hop)} ${hx + 7.8} ${y(-3 - hop)} Q${hx + 7.6} ${y(-12.4 - hop)} ${hx} ${y(-12.4 - hop)} Q${hx - 7.6} ${y(-12.4 - hop)} ${hx - 7.8} ${y(-3 - hop)}Z" fill="${wig}"/>` + curls(CROWN, -hop) + '</g></g>';
  if (on && hit < 0.5) {   // the knock: a burst that opens and thins out
    const u = hit / 0.5, r0 = mix(3.5, 11, 1 - (1 - u) ** 2), r1 = mix(6, 15, 1 - (1 - u) ** 3);
    for (let i = 0; i < 9; i++) { const q = PI * (1.06 + 0.88 * i / 8); s += `<path d="M${n2(hx + 1.6 + r0 * cos(q))} ${n2(hy - 9 + r0 * sin(q))}L${n2(hx + 1.6 + r1 * cos(q))} ${n2(hy - 9 + r1 * sin(q))}" stroke="${i % 2 ? '#ffe38a' : '#fff6dd'}" stroke-width="${n2(1.3 * (1 - u))}" stroke-linecap="round"/>`; }
  }
  return s;
}
const LEAVES = Array.from({length: 74}, (_, i) => { const x = mix(-14, 104, noise(i + 500)), low = 15 - 0.0052 * (x - 38) ** 2 + 5 * noise(i + 700); return [x, mix(-12, low, noise(i + 600) ** 0.7), 5.5 + 4.5 * noise(i + 800), i]; }).sort((a, b) => b[1] - a[1]);
function orchard(t, id) {
  let s = `<path d="M-30 71 Q10 57 52 66 T120 60 T190 66 V110 H-30Z" fill="#3a3466"/><path d="M-30 76 Q30 63 90 71 T190 69 V110 H-30Z" fill="#2b3f5e"/>`
    + `<g transform="translate(128 61.2)"><path d="M-6 0V8H8V0L1 -5Z" fill="#1d2744"/><path d="M4 -4V-7H6V-2Z" fill="#1d2744"/><rect x="-3.4" y="1.6" width="2.4" height="2.6" fill="#ffd77a"/><rect x="2.6" y="1.6" width="2.4" height="2.6" fill="#ffd77a"/></g>`
    + `<path d="M-30 ${GROUND + 3} Q40 ${GROUND - 4} 100 ${GROUND - 1} T190 ${GROUND + 1} V130 H-30Z" fill="url(#${id}grass)"/>`
    + `<g stroke="#4f9a72" stroke-width="0.6" stroke-linecap="round">` + Array.from({length: 46}, (_, i) => { const x = noise(i + 900) * 170 - 5, w = sin(1.7 * t + x * 0.2) * 0.5; return `<path d="M${n2(x)} ${n2(80 + noise(i + 950) * 10)}q${n2(0.2 + w)} -1.4 ${n2(0.7 + w)} -2.6"/>`; }).join('') + '</g>';
  // the tree
  s += `<path d="M36 80 Q41 60 37 40 Q34 24 24 8 L56 4 Q51 24 52 42 Q52.5 62 59 80 Q48 77.4 36 80Z" fill="#4a2f38"/><path d="M41 79 Q45 60 42 40M48.5 78 Q48.6 58 47 38 Q46 26 48 14" stroke="#33202c" stroke-width="1" fill="none"/><path d="M50 26 Q62 13 88 11.4 L89 13.6 Q66 16.4 52 34Z" fill="#4a2f38"/>`;
  const wind = (x) => 0.5 * sin(1.3 * t + x * 0.13);
  s += LEAVES.map(([x, y, r, i]) => disc(x + wind(x), y, r, ['#1f5a4c', '#246852', '#1a4d47'][i % 3])).join('')
    + LEAVES.filter((_, i) => i % 3 === 0).map(([x, y, r]) => `<path d="M${n2(x + wind(x) - r * 0.6)} ${n2(y - r * 0.35)}a${n2(r * 0.7)} ${n2(r * 0.7)} 0 0 1 ${n2(r * 0.9)} ${n2(-r * 0.3)}" stroke="#3f8f6a" stroke-width="0.9" stroke-linecap="round" fill="none"/>`).join('')
    + [[14, 13, 2.8], [31, 4, 2.6], [83, 5.5, 2.5], [4, 3, 2.4]].map(([x, y, r]) => disc(x + wind(x), y, r, '#b9273a') + disc(x + wind(x) - r * 0.3, y - r * 0.35, r * 0.35, '#f08a7c', 'opacity="0.8"')).join('');
  const u = t - T.drop, tip = u < 0 ? HANG[1] - 3 : 17.4 - 1.2 * exp(-u * 6) * sin(u * 30);
  return s + `<path d="M${HANG[0]} 13.4 Q${HANG[0] + 0.7} 17 ${HANG[0]} ${n2(tip)}" stroke="#5b3a2c" stroke-width="0.8" fill="none" stroke-linecap="round"/>` + newton(t);
}
/** The gradients, once for each copy of the orchard: the picture at the end has two. */
const defs = (id) => `<linearGradient id="${id}sky" gradientUnits="userSpaceOnUse" x1="0" y1="-10" x2="0" y2="78"><stop offset="0" stop-color="#0b1034"/><stop offset="0.42" stop-color="#2a2a68"/><stop offset="0.72" stop-color="#874f8c"/><stop offset="0.9" stop-color="#ef8f73"/><stop offset="1" stop-color="#ffc987"/></linearGradient>`
  + `<radialGradient id="${id}deep" gradientUnits="userSpaceOnUse" cx="80" cy="46" r="100"><stop offset="0" stop-color="#3a3a86"/><stop offset="0.55" stop-color="#171b4a"/><stop offset="1" stop-color="#0a0d2a"/></radialGradient>`
  + `<linearGradient id="${id}grass" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#2f7d62"/><stop offset="0.35" stop-color="#1c4f4c"/><stop offset="1" stop-color="#102b36"/></linearGradient>`;
/** The small apple: on its twig, coming down, on the head. */
function smallApple(t) {
  const [x, y, s] = applePlace(t), hit = t - T.bonk, flat = hit > 0 ? 1 - 0.24 * exp(-hit * 16) * cos(hit * 40) : 1;
  const sway = t < T.drop ? 0.05 * sin(1.9 * t) + 0.12 * sin((t - T.drop) * 50) * ramp(t, T.drop - 0.35, T.drop) : 0, P = pose(SPIN * s, 0.25, sway, SMALL);
  return `<g transform="translate(${n2(x)} ${n2(y)}) scale(${n2(1 / sqrt(flat))} ${n2(flat)})">${apple(P, 0, 0, {fine: 0.2})}${stem(P, 0, 0)}</g>`;
}

// ---------------------------------------------------------------- the big apple
const C = [80, 48], R = 34, SPIN = 5.2;           // its middle and radius on the picture, and how fast the bounce turns it
const FAR = 1.8;                                 // the tunnel's far mouth, on the opposite meridian
const HOLE = 0.25, ANT = 9.6;                     // the hole's radius over the apple's; an ant's length in mm
const NEAR = MEET + 0.02;                         // the near mouth, where they met
const FEET = [[-1, 0], [1, 1]];                   // side of the apple, which hat
/** The circle that the ants cut about (th0, ph0): theta and phi at angle a, from the side away from the stem. */
function rim(th0, ph0, r, a) {
  const q = add(add(point(th0, ph0), along(th0, ph0), r * cos(a)), across(th0, ph0), r * sin(a));
  return [atan2(hypot(q[0], q[1]), q[2] / TALL), atan2(q[0], -q[1])];
}
// they step back from where they met onto a circle a little wider than the disc, and each walks its half of it
const LAST = (PATH.length - 1) * DS - 0.19, GO = 1.42 * HOLE, BACK = (() => { for (let l = 0; ; l += 0.005) { const g = geodesic(LAST - l, 1); if (hypot(...add(point(g.th, g.ph), point(NEAR, 0), -1)) >= GO) return l; } })();
const FROM = (() => { const g = geodesic(LAST - BACK, 1), d = add(point(g.th, g.ph), point(NEAR, 0), -1); return atan2(dot(d, across(NEAR, 0)), dot(d, along(NEAR, 0))); })();
const ANGLE = (cut) => mix(FROM, PI - 0.45, cut);
// the tunnel, in the plane of the cut: from the near mouth (upper left) to the far one (right), in units of the radius
const TUNNEL = (() => {
  const [r, z] = profile(NEAR), [q, y] = profile(FAR), k = [[-r, z], [-0.4, 0.17], [0.27, -0.42], [q, y]], m = 240, s = [0];
  const p = Array.from({length: m + 1}, (_, j) => { const u = j / m; return [0, 1].map((i) => (1 - u) ** 3 * k[0][i] + 3 * (1 - u) ** 2 * u * k[1][i] + 3 * (1 - u) * u * u * k[2][i] + u ** 3 * k[3][i]); });
  for (let i = 1; i <= m; i++) s.push(s[i - 1] + hypot(p[i][0] - p[i - 1][0], p[i][1] - p[i - 1][1]));
  return {p, s, length: s[m]};
})();
function tunnelAt(l) {
  const {p, s, length} = TUNNEL, x = clamp(l, 0, length);
  let i = 1; while (i < p.length - 1 && s[i] < x) i++;
  const u = (x - s[i - 1]) / (s[i] - s[i - 1]), d = unit([p[i][0] - p[i - 1][0], p[i][1] - p[i - 1][1], 0]);
  return {at: [mix(p[i - 1][0], p[i][0], u) + d[0] * (l - x), mix(p[i - 1][1], p[i][1], u) + d[1] * (l - x)], f: d, n: [-d[1], d[0], 0]};
}
const THROAT = 0.15, FLARE = 2 * sqrt(HOLE ** 2 - THROAT ** 2) / TUNNEL.length, bore = (l) => sqrt(THROAT ** 2 + (FLARE * (l - TUNNEL.length / 2)) ** 2);   // Ellis: r^2 = b^2 + (k l)^2

/** The cut apple leans back, so that they come out on top. */
const lean = (t) => 0.72 * ease(t, T.side, T.dig) * (1 - ease(t, T.turn - 0.05, T.dive + 0.45));
/** The apple from outside, with the ants on it. */
function outside(t) {
  const near = ease(t, T.slow, T.close), turned = ease(t, T.side, T.dig), round = ease(t, T.turn - 0.05, T.dive + 0.45), [cx, cy] = C;
  const yaw = mix(mix(mix(SPIN * bounce(t), 2 * PI, near), 1.5 * PI, turned), PI, round);
  const nod = mix(0.22, 0.86, ease(t, T.walk - 0.3, T.meet)), P = pose(yaw, mix(mix(nod, 0, turned), -(FAR - PI / 2) * 0.96, round), lean(t), R), at = (p) => { const q = P.put(p); return [cx + q[0], cy - q[1]]; };
  const S = LAST, w = ramp(t, T.walk, T.meet), L = S * mix(w, smooth(w), 0.35), bump = t - T.meet, cut = smooth(ramp(t, T.cut, T.lid)), ants = [];
  let s = apple(P, cx, cy, {grid: ease(t, T.close - 0.25, T.close + 0.3) * (1 - turned) + 0.6 * ease(t, T.turn, T.dive) * (1 - ease(t, T.dive + 0.2, T.dive + 0.8)), gloss: 1 - ease(t, T.turn, T.dive + 0.3)});
  if (t < T.dig && L > 0) {   // the two paths, dotted
    const trail = ([side, i]) => { let d = '', pen = false;
      for (let l = 0; l <= L - 0.2; l += 0.02) { const g = geodesic(l, side), p = point(g.th, g.ph), ok = seen(P, p, normal(g.th, g.ph)); if (ok) d += (pen ? 'L' : 'M') + at(p).map(n2).join(' '); pen = ok; }
      return d && `<path d="${d}" fill="none" stroke="${TRAILS[i]}" stroke-width="2.2" stroke-linecap="round" opacity="0.28"/><path d="${d}" fill="none" stroke="${TRAILS[i]}" stroke-width="0.8" stroke-linecap="round" stroke-dasharray="0.01 1.9"/>`; };
    s += `<g opacity="${n2(1 - turned)}">${FEET.map(trail).join('')}</g>`;
  }
  const circle = (r, a, lift = 0) => Array.from({length: 41}, (_, k) => { const [th, ph] = rim(NEAR, 0, r, a * k / 40); return at(add(point(th, ph), normal(NEAR, 0), lift)); });
  if (t >= T.lid && t < T.dig) s += `<clipPath id="hole">${poly(circle(HOLE, 2 * PI), '')}</clipPath><g clip-path="url(#hole)" opacity="${n2(1 - ramp(turned, 0.35, 0.8))}">` + [['#fff0c9', 1, 0], ['#d9b86c', 0.95, 0.05], ['#6a55c8', 0.92, 0.09], ['#3a2c78', 0.86, 0.17], ['#241a52', 0.74, 0.27]].map(([c, k, d]) => poly(circle(HOLE * k, 2 * PI, -d), `fill="${c}"`)).join('') + '</g>';
  else if (t >= T.cut && t < T.lid) s += FEET.map(([side]) => poly(circle(HOLE, side * (ANGLE(cut) + 0.45 * cut ** 4) * min(1, cut * 12)), 'fill="none" stroke="#fff0c9" stroke-width="1.1" stroke-linecap="round"')).join('');
  if (t < T.jump + 0.4) for (const [side, i] of FEET) {
    const back1 = bump > 0 ? mix(0.1 * back(clamp(bump / 0.16)), BACK, ease(t, T.meet + 0.16, T.cut)) : 0;
    const g = geodesic(max(0, L - back1), side), go = GO, a = side * ANGLE(cut), aim = ease(t, T.meet + 0.16, T.cut + 0.05);
    let th = g.th, ph = g.ph;
    if (t >= T.cut) [th, ph] = rim(NEAR, 0, go, a);
    const p = point(th, ph), n = normal(th, ph); if (!seen(P, p, n)) continue;
    // up the apple; then round the disc, half each; then in, one after the other
    g.psi += t < T.walk ? 0.25 * sin(t * 38) * (1 - ramp(t, T.close - 0.5, T.walk - 0.05)) : 0;     // still dizzy
    const [th2, ph2] = rim(NEAR, 0, go, a + side * 0.05), round = unit(add(point(th2, ph2), point(...rim(NEAR, 0, go, a)), -1)), to = add(point(NEAR, 0), p, -1), j = ramp(t, T.jump + 0.11 * i, T.jump + 0.24 + 0.11 * i);
    if (j >= 1) continue;
    const f = unit(mix3(unit(mix3(heading(g), round, aim)), unit(to), ease(t, T.lid - 0.05, T.lid + 0.12)));
    ants.unshift(ant({at: P.put(add(add(p, to, j), n, 0.2 * sin(PI * j) - 0.12 * j)), f: P.turn(f), up: P.turn(n), size: ANT * (1 - 0.5 * j), hat: HATS[i], cx, cy, stride: (t < T.cut ? L + 0.6 * aim : cut * PI * go) * R, wave: t,
      wide: bump > 0 ? 1 - 0.8 * ease(t, T.meet + 0.3, T.cut) : 0.6 * ramp(t, T.meet - 0.35, T.meet), hop: bump > 0 ? 0.35 * max(0, sin(min(PI, bump * 14))) : 0}));
  }
  s += ants.join('');
  if (bump > 0 && bump < 0.32) { const u = bump / 0.32, [x, y] = at(add(point(MEET, 0), normal(MEET, 0), 0.2)); for (let i = 0; i < 7; i++) { const q = 2 * PI * i / 7 + 0.3; s += `<path d="M${n2(x + (2 + 4 * u) * cos(q))} ${n2(y + (2 + 4 * u) * sin(q))}L${n2(x + (3 + 6 * u) * cos(q))} ${n2(y + (3 + 6 * u) * sin(q))}" stroke="#fff3c4" stroke-width="${n2(1.1 * (1 - u))}" stroke-linecap="round"/>`; } }
  if (t >= T.lid && t < T.lid + 0.6) {   // the disc flies off
    const u = (t - T.lid) / 0.6, [x, y] = at(add(point(NEAR, 0), normal(NEAR, 0), 0.05)), q = HOLE * R * (1 - 0.35 * u);
    s += `<g transform="translate(${n2(x + 62 * u)} ${n2(y - 66 * u + 44 * u * u)}) rotate(${n2(300 * u)}) scale(1 ${n2(0.72 + 0.28 * cos(u * 9))})" opacity="${n2(1 - ramp(u, 0.7, 1))}">${disc(0, q * 0.22, q, '#f6e0ae')}${disc(0, 0, q, '#cf2a3b')}${disc(-q * 0.3, -q * 0.3, q * 0.25, '#f59a8a', 'opacity="0.8"')}</g>`;
  }
  return {s, P, stalk: stem(P, cx, cy)};
}
/** The apple cut in half, with the tunnel as far as it is dug, and the ants in it. */
function inside(t) {
  const on = ease(t, T.side + 0.2, T.dig + 0.05) * (1 - ease(t, T.turn - 0.05, T.turn + 0.18)); if (on <= 0) return '';
  const [cx, cy] = C, X = (p) => n2(cx + p[0] * R) + ' ' + n2(cy - p[1] * R), half = Array.from({length: 91}, (_, i) => profile(clamp(PI * i / 90, 1e-3, PI - 1e-3)));
  const outline = 'M' + half.map(X).join('L') + 'L' + half.map(([r, z]) => X([-r, z])).reverse().join('L') + 'Z';
  let s = `<g opacity="${n2(on)}" transform="rotate(${n2(-lean(t) * 180 / PI)} ${cx} ${cy})"><clipPath id="half"><path d="${outline}"/></clipPath><path d="${outline}" fill="url(#flesh)" stroke="#c4213a" stroke-width="2" stroke-linejoin="round"/>`
    + `<path d="M${X([0, 0.42])}C${X([0.42, 0.5])} ${X([0.36, -0.34])} ${X([0, -0.44])}C${X([-0.36, -0.34])} ${X([-0.42, 0.5])} ${X([0, 0.42])}Z" fill="#f3dc9c" stroke="#dcbf78" stroke-width="0.5"/>`
    + [-1, 1].map((q) => `<path d="M${X([0.07 * q, 0.2])}Q${X([0.26 * q, 0.02])} ${X([0.09 * q, -0.17])}Q${X([0.02 * q, 0])} ${X([0.07 * q, 0.2])}Z" fill="#5a2d1e"/>`).join('');
  const L = TUNNEL.length, go = mix(-0.12, L + 0.2, ramp(t, T.dig, T.out)), dug = clamp(go + 0.24, 0, L);
  if (dug > 0.02) {
    const end = tunnelAt(dug), wall = (k, c) => { const a = [], b = [];
      for (let i = 0; i <= 60; i++) { const l = dug * i / 60, {at, n} = tunnelAt(l), q = bore(l) * k; a.push([at[0] + n[0] * q, at[1] + n[1] * q]); b.push([at[0] - n[0] * q, at[1] - n[1] * q]); }
      return `<path d="M${a.concat(b.reverse()).map(X).join('L')}Z" fill="${c}"/>` + (dug < L - 0.02 ? disc(cx + end.at[0] * R, cy - end.at[1] * R, bore(dug) * R * k, c) : ''); };
    s += `<g clip-path="url(#half)">${wall(1.22, '#d9b86c')}${wall(1, '#4a3aa6')}${wall(0.72, '#6a55c8')}${wall(0.36, '#9a86ee')}`;
    for (let l = 0.05; l < dug - 0.02; l += 0.1) { const {at, n, f} = tunnelAt(l), q = bore(l); s += `<path d="M${X([at[0] + n[0] * q, at[1] + n[1] * q])}Q${X([at[0] + f[0] * 0.09, at[1] + f[1] * 0.09])} ${X([at[0] - n[0] * q, at[1] - n[1] * q])}" fill="none" stroke="#d8ccff" stroke-width="0.4" opacity="0.6"/>`; }
    s += '</g>';
  }
  const crumbs = ramp(t, T.dig, T.out);
  if (crumbs > 0 && crumbs < 1) for (let i = 0; i < 9; i++) { const u = (crumbs * 5 + noise(i)) % 1, e = tunnelAt(clamp(dug - 0.05 - 0.2 * u, 0, L)); s += disc(cx + (e.at[0] + 0.12 * (noise(i + 9) - 0.5)) * R, cy - (e.at[1] + 0.1 * (noise(i + 19) - 0.5)) * R, 0.55 * (1 - u), '#fff0c9'); }
  s += '</g>';
  if (t < T.out) for (const i of [1, 0]) { const a = digger(t, i); if (a) s += ant({...a, size: ANT * 0.92, hat: HATS[i], cx, cy, stride: a.l * R, wave: t, wide: 0.15 + 0.85 * ramp(a.l, L, L + 0.1)}); }
  return s;
}
/** Where ant i is in the tunnel, on its floor, and which way it goes. */
function digger(t, i) {
  const L = TUNNEL.length, l = mix(-0.12, L + 0.2, ramp(t, T.dig, T.out)) - 0.02 - 0.3 * i, e = tunnelAt(l), q = 0.8 * bore(min(l, L)), c = cos(lean(t)), s = sin(lean(t)), tip = (v) => [c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]];
  return l < -0.02 ? null : {l, at: tip([(e.at[0] - e.n[0] * q) * R, (e.at[1] - e.n[1] * q) * R, 6]), f: tip(e.f), up: tip(e.n)};
}
/** The two at the far mouth: out, a leap for joy, and on either side of it as it turns to us. */
function arrived(t, P) {
  if (t < T.out) return '';
  const u = t - T.out, out = T.dive + 0.4;
  return FEET.map(([side, i]) => {
    const [th, ph] = rim(FAR, PI, HOLE * 1.5, side > 0 ? 0 : PI), p = point(th, ph), n = normal(th, ph);
    const leap = 0.75 * max(0, sin(PI * clamp((u - 0.02 * i) / 0.42))) + 0.22 * abs(sin(6.5 * u)) * ramp(u, 0.42, 0.55) * (1 - ramp(t, T.dive, out)), f = unit(add(across(th, ph).map((x) => -0.9 * x), along(th, ph), side > 0 ? -0.35 : 0.35));
    const from = digger(T.out, i), w = back(clamp((u - 0.05 * i) / 0.32)), h = clamp(w);     // on from where the tunnel left it
    return [P.put(p)[2], ant({at: mix3(from.at, P.put(add(p, n, 0.02)), w), f: unit(mix3(from.f, P.turn(f), h)), up: unit(mix3(from.up, P.turn(n), h)), size: ANT, hat: HATS[i], cx: C[0], cy: C[1], wave: t * 1.5, joy: h, hop: leap * 0.9, wide: 0.6})];
  }).sort((a, b) => a[0] - b[0]).map((x) => x[1]).join('');
}

// ---------------------------------------------------------------- the picture at t
function picture(t) {
  t = clamp(t, 0, T.end);
  const k = ease(t, T.slow, T.close), night = ease(t, T.slow + 0.25, T.close - 0.1), stars = sky(t, 'a', 1 + 0.35 * k + 0.02 * max(0, t - T.close), night, 85 * k);
  if (t < T.slow) return stars + orchard(t, 'a') + smallApple(t);
  if (t < T.close) {   // in on the apple as it hangs at the top of its bounce
    const out = outside(t), zoom = exp(log(R / SMALL) * k), [x, y] = applePlace(t), to = `translate(${n2(mix(x, C[0], k))} ${n2(mix(y, C[1], k))}) scale(`;
    return stars + `<g transform="${to}${zoom.toFixed(4)}) translate(${n2(-x)} ${n2(-y)})">${orchard(t, 'a')}</g><g transform="${to}${(zoom * SMALL / R).toFixed(4)}) translate(${-C[0]} ${-C[1]})">${out.s}${out.stalk}</g>`;
  }
  const {s, P, stalk} = outside(t), u = ramp(t, T.dive, T.end), m = P.put(add(point(FAR, PI), normal(FAR, PI), -0.08)), mx = C[0] + m[0], my = C[1] - m[1], grow = exp(log(26) * u * u * (1.6 - 0.6 * u)), pan = smooth(clamp(u * 1.5));
  let body = s + inside(t) + stalk;
  if (t > T.turn && P.turn(normal(FAR, PI))[2] > 0.1) {   // the far mouth, and in it the orchard, growing to fill the picture
    const ring = (r, d) => Array.from({length: 96}, (_, q) => { const [th, ph] = rim(FAR, PI, HOLE * r, 2 * PI * q / 96), p = P.put(add(point(th, ph), normal(FAR, PI), -d)); return [C[0] + p[0], C[1] - p[1]]; });
    const small = mix(0.082, 1 / grow, u ** 3);
    body += [['#fff0c9', 1.08, 0], ['#d9b86c', 0.98, 0], ['#4a3aa6', 0.92, 0.03], ['#7a66dc', 0.85, 0.05], ['#cbbcff', 0.79, 0.07]].map(([c, r, d]) => poly(ring(r, d), `fill="${c}"`)).join('')
      + `<clipPath id="mouth">${poly(ring(0.75, 0.08), '')}</clipPath><g clip-path="url(#mouth)"><g transform="translate(${n2(mx)} ${n2(my)}) scale(${small.toFixed(5)}) translate(-80 -45)">${sky(t - T.end, 'b')}${orchard(t - T.end, 'b')}${smallApple(t - T.end)}</g></g>`;
  }
  body += arrived(t, P);
  return stars + (u > 0 ? `<g transform="translate(${n2(mix(mx, 80, pan))} ${n2(mix(my, 45, pan))}) scale(${grow.toFixed(4)}) translate(${n2(-mx)} ${n2(-my)})">${body}</g>` : body);
}

const intro = {
  svg(p, box) {
    return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 160 90" width="${box.width}mm" height="${box.height}mm"><defs>${defs('a')}${defs('b')}`
      + `<radialGradient id="flesh" gradientUnits="userSpaceOnUse" cx="${C[0]}" cy="${C[1]}" r="${R}"><stop offset="0" stop-color="#fff6d8"/><stop offset="0.85" stop-color="#fbe9b8"/><stop offset="1" stop-color="#f1d391"/></radialGradient></defs>${picture(+p.t || 0)}</svg>`;
  },
};
if (typeof TeXCast !== 'undefined') TeXCast.component('apple', intro);
if (typeof module !== 'undefined') module.exports = {intro, T, G, UP, LAND, HANG, applePlace, profile, slope, step, walk, PATH, DS, MEET, NEAR, FAR, TUNNEL, THROAT, HOLE, bore};
})();
