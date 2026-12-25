/* apple.js: the drawing of GRKit's intro, as a component of TeXCast (intro.tex, README.md in this folder).
   One parameter, t in seconds, gives the whole picture, so any moment can be drawn by itself. The look, thin lines that draw themselves on a
   dark ground and one figure turning into the next, is that of Manim animations. Everything here is drawn afresh, from formulas:
     - the falling apple leaves its outline behind at equal times, so the gaps go as 1 : 3 : 5 : 7;
     - its outline sweeps round its axis and becomes a surface;
     - two ants set off on it side by side and parallel, and walk its geodesics, which are integrated here (walk()), not drawn by hand. The
       surface's curvature alone closes the gap between them. check.mjs holds the paths to Clairaut's relation;
     - then one takes the tunnel and the other a geodesic round the outside, both at one speed. The tunnel is shorter, so the first is out before the
       other is there, goes to meet it, and where they meet follows from the two lengths. The tunnel is as wide as Ellis's wormhole,
       sqrt(b^2 + (k l)^2) at the distance l from its middle.
   The last picture is the first one, from which it fades, so the film can play round and round and rest on it. */
(function () {
'use strict';
const {sin, cos, PI, hypot, exp, log, sqrt, min, max, abs, floor, atan2} = Math;

// ---------------------------------------------------------------- the times, in seconds
const T = {
  clear: 0.45, draw: 0.3, drawn: 1.35, drop: 1.45, bonk: 2.25, slow: 2.4, close: 3.1,   // the last picture goes; lines draw a head and an apple; it falls, lands, and we go in on it
  sweep: 3.0, swept: 4.2, arrows: 4.1, walk: 4.6, meet: 6.8,                         // the outline becomes a surface; the ants set off, and meet
  cut: 7.6, open: 8.4, go: 8.9, again: 13.3,                                            // a pause; a circle, a hole; one goes through and one round, and they meet again
  aside: 13.7, name: 14.5, named: 15.6, end: 16.6,                                      // and the name
};

// ---------------------------------------------------------------- small helpers
const clamp = (x, a = 0, b = 1) => min(b, max(a, x));
const mix = (a, b, u) => a + (b - a) * u;
const ramp = (t, a, b) => clamp((t - a) / (b - a));
const smooth = (u) => u * u * u * (u * (6 * u - 15) + 10);
const ease = (t, a, b) => smooth(ramp(t, a, b));
const n2 = (x) => (Math.round(x * 100) / 100).toString();
const add = (a, b, k = 1) => [a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2]];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const unit = (a) => { const l = hypot(...a) || 1; return a.map((x) => x / l); };
const hex = (c) => '#' + c.map((x) => Math.round(clamp(x, 0, 255)).toString(16).padStart(2, '0')).join('');
const rgb = (h) => [1, 3, 5].map((i) => parseInt(h.slice(i, i + 2), 16));

const GROUND = '#07080c', INK = '#f3ede2', RED = '#fc6255', LEAF = '#83c167', GOLD = '#ffd83d', BLUE = '#58c4dd', SKIN = [rgb('#e8574a'), rgb('#b93a3a')], TUBE = [rgb('#3fb6d6'), rgb('#1f7f9c')];
const HUES = [GOLD, BLUE], ANTS = [[-1, 0], [1, 1]];      // side of the apple, which colour

const at2 = (p) => n2(p[0]) + ' ' + n2(p[1]);
const line = (pts, stroke, width, more = '') => pts.length < 2 ? '' : `<path d="M${pts.map(at2).join('L')}" fill="none" stroke="${stroke}" stroke-width="${n2(width)}" stroke-linecap="round" stroke-linejoin="round" ${more}/>`;
const shape = (pts, fill, more = '') => `<path d="M${pts.map(at2).join('L')}Z" fill="${fill}" ${more}/>`;
const disc = (p, r, fill, more = '') => `<circle cx="${n2(p[0])}" cy="${n2(p[1])}" r="${n2(max(0, r))}" fill="${fill}" ${more}/>`;
const group = (opacity, s) => opacity <= 0.003 || !s ? '' : opacity >= 0.997 ? s : `<g opacity="${opacity.toFixed(3)}">${s}</g>`;
/** The first part u of a line, by its length: a line that draws itself. */
function part(pts, u) {
  if (u >= 1) return pts;
  if (u <= 0) return [];
  const s = [0]; for (let i = 1; i < pts.length; i++) s.push(s[i - 1] + hypot(pts[i][0] - pts[i - 1][0], pts[i][1] - pts[i - 1][1]));
  const l = u * s[s.length - 1]; let i = 1; while (s[i] < l) i++;
  const v = (l - s[i - 1]) / (s[i] - s[i - 1] || 1);
  return [...pts.slice(0, i), [mix(pts[i - 1][0], pts[i][0], v), mix(pts[i - 1][1], pts[i][1], v)]];
}
/** A burst of short lines about a point, u from 0 to 1. */
const flash = (p, u, r, color, n = 12) => u <= 0 || u >= 1 ? '' : Array.from({length: n}, (_, i) => { const a = 2 * PI * i / n, r0 = r * mix(0.35, 1.25, 1 - (1 - u) ** 2), r1 = r * mix(0.45, 1.6, 1 - (1 - u) ** 4); return line([[p[0] + r0 * cos(a), p[1] + r0 * sin(a)], [p[0] + r1 * cos(a), p[1] + r1 * sin(a)]], color, 0.75 * (1 - u) + 0.05); }).join('');
/** An arrow from a to b. */
function arrow(a, b, color, w = 0.9) {
  const l = hypot(b[0] - a[0], b[1] - a[1]); if (l < 0.6) return '';
  const u = [(b[0] - a[0]) / l, (b[1] - a[1]) / l], h = min(2.6, 0.45 * l), c = [b[0] - h * u[0], b[1] - h * u[1]], q = 0.42 * h;
  return line([a, c], color, w) + shape([b, [c[0] - q * u[1], c[1] + q * u[0]], [c[0] + q * u[1], c[1] - q * u[0]]], color);
}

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
function walk(low = 2.02, apart = 0.52, ds = 0.01) {
  let y = [low, 0, PI / 2];
  for (let i = 0; i < 100; i++) y = step(y, apart / 100);
  y = [y[0], y[1], y[2] + PI / 2];
  const path = [y];
  while (y[1] > 0 && path.length < 400) path.push(y = step(y, ds));
  return path;
}
const DS = 0.01, PATH = walk(), LONG = (PATH.length - 1) * DS, MEET = PATH[PATH.length - 1][0];
/** Where a walker is after the length s of a path, and which way it goes. */
function on(path, s, side = 1) {
  const x = clamp(s / DS, 0, path.length - 1.001), i = floor(x), u = x - i, y = path[i].map((v, k) => mix(v, path[i + 1][k], u));
  return {th: y[0], ph: side * y[1], psi: side * y[2]};
}
const heading = ({th, ph, psi}) => add(along(th, ph).map((x) => x * cos(psi)), across(th, ph), sin(psi));

// ---------------------------------------------------------------- the tunnel, in the plane of the meridians 0 and pi
const NEAR = MEET, FAR = 2.36, HOLE = 0.22, THROAT = 0.12;     // where its mouths are, and their radius and the throat's over the apple's
const TUNNEL = (() => {
  const [r, z] = profile(NEAR), [q, y] = profile(FAR), a = normal(NEAR, 0), b = normal(FAR, PI), h = 0.35, k = [[-r, z], [-r - h * a[1], z - h * a[2]], [q - h * b[1], y - h * b[2]], [q, y]], m = 240, s = [0];   // square to the surface at both ends
  const p = Array.from({length: m + 1}, (_, j) => { const u = j / m; return [0, 1].map((i) => (1 - u) ** 3 * k[0][i] + 3 * (1 - u) ** 2 * u * k[1][i] + 3 * (1 - u) * u * u * k[2][i] + u ** 3 * k[3][i]); });
  for (let i = 1; i <= m; i++) s.push(s[i - 1] + hypot(p[i][0] - p[i - 1][0], p[i][1] - p[i - 1][1]));
  return {p, s, length: s[m]};
})();
/** The middle of the tunnel at the length l: the point, forwards, and the normal in the plane. */
function tunnelAt(l) {
  const {p, s, length} = TUNNEL, x = clamp(l, 0, length);
  let i = 1; while (i < p.length - 1 && s[i] < x) i++;
  const u = (x - s[i - 1]) / (s[i] - s[i - 1]), d = unit([p[i][0] - p[i - 1][0], p[i][1] - p[i - 1][1], 0]);
  return {at: [0, mix(p[i - 1][0], p[i][0], u) + d[0] * (l - x), mix(p[i - 1][1], p[i][1], u) + d[1] * (l - x)], f: [0, d[0], d[1]], n: [0, -d[1], d[0]]};
}
const FLARE = 2 * sqrt(HOLE ** 2 - THROAT ** 2) / TUNNEL.length, bore = (l) => sqrt(THROAT ** 2 + (FLARE * (l - TUNNEL.length / 2)) ** 2);   // Ellis: r^2 = b^2 + (k l)^2
const LAST = LONG - 0.24;                         // where the ants stop on their way to each other: at the rim of the hole to come
/** The way round for the ant on the right: the geodesic from where it stands to the middle of the far mouth. Its direction is found by shooting. */
const ROUND = (() => {
  const from = on(PATH, LAST), end = point(FAR, PI), shoot = (psi, keep) => {
    let y = [from.th, from.ph, psi], best = [9, 0]; const path = [y];
    for (let i = 1; i < 330 && y[0] > 0.03 && y[0] < PI - 0.03; i++) { y = step(y, DS); path.push(y); const d = hypot(...add(point(y[0], y[1]), end, -1)); if (d < best[0]) best = [d, i]; }
    return keep ? path.slice(0, best[1] + 1) : best;
  };
  let psi = 1.38;
  for (const w of [0.05, 0.006, 0.0007, 0.0001]) { let best = [9]; for (let i = -10; i <= 10; i++) { const q = psi + w * i / 10, d = shoot(q)[0]; if (d < best[0]) best = [d, q]; } psi = best[1]; }
  return shoot(psi, true);
})();
/** The way through, for the other ant: from where it stands down into the tunnel, along its middle, out of it, and back along the first one's way.
    Points at every ds, with the ground's normal n where there is ground (g = 1) and none in the tunnel (g = 0). */
const THROUGH = (() => {
  const pts = [], a = on(PATH, LAST, -1), R0 = (ROUND.length - 1) * DS, dip = 0.14, bend = (p, f, q, g, i, lift) => { // from p along f to q along g
    const d = 0.55 * hypot(...add(q, p, -1));
    for (let k = 0; k < 20; k++) { const u = k / 20, c = [p, add(p, f, d), add(q, g, -d), q]; pts.push({p: [0, 1, 2].map((x) => (1 - u) ** 3 * c[0][x] + 3 * (1 - u) ** 2 * u * c[1][x] + 3 * (1 - u) * u * u * c[2][x] + u ** 3 * c[3][x]), g: i ? u : 1 - u, n: lift}); }
  };
  const down = tunnelAt(dip), up = tunnelAt(TUNNEL.length - dip), x = HOLE + 0.02, o = on(ROUND, R0 - x), q = point(o.th, o.ph);
  bend(point(a.th, a.ph), unit(add(point(NEAR, 0), point(a.th, a.ph), -1)), down.at, down.f, 0, normal(a.th, a.ph));
  for (let l = dip; l < TUNNEL.length - dip; l += DS) pts.push({p: tunnelAt(l).at, g: 0, n: normal(FAR, PI)});
  bend(up.at, up.f, q, heading(o).map((v) => -v), 1, normal(o.th, o.ph));
  for (let l = R0 - x; l > R0 - 0.9; l -= DS) { const b = on(ROUND, l), n = normal(b.th, b.ph); pts.push({p: point(b.th, b.ph), g: 1, n}); }
  const s = [0]; for (let i = 1; i < pts.length; i++) s.push(s[i - 1] + hypot(...add(pts[i].p, pts[i - 1].p, -1)));
  return {pts, s, length: s[pts.findIndex((v, i) => i > 25 && v.g === 1)] - x};    // to the middle of the far mouth, as the way round is
})();
function through(l) {
  const {pts, s} = THROUGH; let i = 1; while (i < pts.length - 1 && s[i] < l) i++;
  const u = clamp((l - s[i - 1]) / (s[i] - s[i - 1])), a = pts[i - 1], b = pts[i];
  return {p: add(a.p, add(b.p, a.p, -1), u), g: mix(a.g, b.g, u), n: b.n, f: unit(add(b.p, a.p, -1))};
}
const SIZE = 0.27;                                // an ant's length
/** How far each has gone when they stand head to head: together, the two ways less an ant. */
const EACH = (THROUGH.length + (ROUND.length - 1) * DS - SIZE) / 2;

// ---------------------------------------------------------------- from the apple to the picture: x right, y down, in mm, and z towards us
function pose(yaw, tilt, size, cx, cy) {
  const [ca, sa, ct, st] = [cos(yaw), sin(yaw), cos(tilt), sin(tilt)];
  const turn = ([x, y, z]) => { const a = ca * x - sa * y, b = sa * x + ca * y; return [a, ct * z + st * b, -ct * b + st * z]; };
  return {turn, size, put: (p) => { const q = turn(p); return [cx + size * q[0], cy - size * q[1], q[2]]; }, eye: [[1, 0, 0], [0, 1, 0], [0, 0, 1]].map((e) => turn(e)[2])};
}
/** Whether a point of the surface is in front: it faces us, and no other part of the apple is before it. */
function front(P, p, n) {
  if (dot(n, P.eye) < 0) return false;
  for (let k = 1; k <= 10; k++) {
    const q = add(p, P.eye, 0.07 * k), r = hypot(q[0], q[1]), [pr, pz] = profile(atan2(r, q[2] / TALL));
    if (hypot(r, q[2]) < hypot(pr, pz) - 0.015) return false;
  }
  return true;
}
/** Points on the surface as lines, in front and behind: [d, d]. */
function lines(P, pts) {
  const d = ['', '']; let was = -1, last = null;
  for (const [th, ph] of pts) {
    const p = point(th, ph), i = front(P, p, normal(th, ph)) ? 0 : 1, q = at2(P.put(p));
    d[i] += was === i ? 'L' + q : (last ? 'M' + last + 'L' : 'M') + q; was = i; last = q;
  }
  return d;
}
const LIGHT = unit([-0.5, 0.65, 0.6]);
const N = 18, M = 36, FINE = 2;                          // squares of the board, and how many faces a square has each way
/** The surface as a board of two shades: its near side and its far side. `swept`: how far round it is, 0 to 1. */
function surface(P, swept, gloss) {
  const faces = [[], []], n = N * FINE, m = M * FINE;
  for (let j = 0; j < m; j++) {
    if (((j % (m / 2)) + 0.5) / (m / 2) > swept) continue;
    const a = PI / 2 + 2 * PI * j / m, b = a + 2 * PI / m;
    for (let i = 0; i < n; i++) {
      const u = max(1e-3, PI * i / n), v = min(PI - 1e-3, PI * (i + 1) / n), q = [P.put(point(u, a)), P.put(point(u, b)), P.put(point(v, b)), P.put(point(v, a))], w = P.turn(normal((u + v) / 2, (a + b) / 2));
      const l = dot(w, LIGHT) * (w[2] < 0 ? -1 : 1), c = SKIN[(floor(i / FINE) + floor(j / FINE)) % 2].map((x) => x * (0.5 + 0.55 * max(0, l))), shine = gloss * max(0, 2 * l * abs(w[2]) - LIGHT[2]) ** 12;
      faces[w[2] < 0 ? 1 : 0].push([q[0][2] + q[2][2], q, hex(add(c, [255, 240, 225], 0.5 * shine))]);
    }
  }
  return faces.map((f) => `<g stroke-width="0.12">${f.sort((x, y) => x[0] - y[0]).map(([, q, c]) => `<path d="M${q.map(at2).join('L')}Z" fill="${c}" stroke="${c}"/>`).join('')}</g>`);
}
/** The board's lines, in front and behind. */
function grid(P, swept) {
  const d = ['', ''], put = (pts) => lines(P, pts).forEach((x, i) => { d[i] += x; });
  for (let j = 0; j < M / 2; j++) if (j / (M / 2) <= swept) for (const o of [0, PI]) put(Array.from({length: 41}, (_, i) => [mix(0.1, PI - 0.1, i / 40), PI / 2 + o + 2 * PI * j / M]));
  for (let i = 1; i < N; i++) for (const o of [0, PI]) put(Array.from({length: 41}, (_, k) => [PI * i / N, PI / 2 + o + PI * swept * k / 40]));
  return d;
}
/** The stem and a leaf on it, as far as they are drawn. */
function stem(P, u = 1, w = 1.1) {
  const base = profile(1e-3)[1], s = Array.from({length: 13}, (_, i) => { const v = i / 12; return P.put([0.1 * v * v, 0, base + 0.6 * v]); });
  const leaf = Array.from({length: 33}, (_, i) => { const v = i / 32, k = v < 0.5 ? 2 * v : 2 - 2 * v, side = v < 0.5 ? 1 : -1; return P.put([0.05 + 0.5 * k, side * 0.02, base + 0.4 + 0.3 * k + side * 0.13 * sin(PI * k)]); });
  return line(part(s, u * 2), '#a9794f', w) + (u >= 1 ? shape(leaf, LEAF, 'opacity="0.3"') : '') + line(part(leaf, u * 1.4 - 0.4), LEAF, w * 0.7);
}
/** An ant, flat on the ground that f and side span: three beads, six legs that walk, two feelers. */
function ant(put, p, f, side, size, color, stride) {
  const X = (a, b) => put(add(add(p, f, a * size), side, b * size)), oval = (a, ra, rb) => Array.from({length: 18}, (_, i) => X(a + ra * cos(2 * PI * i / 18), rb * sin(2 * PI * i / 18)));
  const w = 0.42, legs = [];
  for (const b of [-1, 1]) for (let i = 0; i < 3; i++) {
    const s = 0.12 * sin(2 * PI * stride / size / 0.7 + ((i + (b > 0)) % 2) * PI), a = 0.08 - 0.1 * i;
    legs.push([X(a, 0), X(a + 0.22 - 0.2 * i + 0.4 * s, 0.26 * b), X(a + 0.34 - 0.32 * i + s, 0.46 * b)]);
  }
  for (const b of [-1, 1]) legs.push([X(0.45, 0.05 * b), X(0.62, 0.18 * b), X(0.82, 0.2 * b)]);
  const beads = [oval(-0.42, 0.3, 0.19), oval(0, 0.15, 0.11), oval(0.33, 0.19, 0.16)];
  return legs.map((l) => line(l, GROUND, w + 0.9)).join('') + beads.map((b) => shape(b, GROUND, `stroke="${GROUND}" stroke-width="1.1"`)).join('') + legs.map((l) => line(l, color, w)).join('') + beads.map((b) => shape(b, color)).join('');
}

// ---------------------------------------------------------------- the head and the falling apple
const HANG = [80, 15], SMALL = 6.2, HEAD = [80, 66], LAND = 46.6 - SMALL * 0.86;
const G = 2 * (LAND - HANG[1]) / (T.bonk - T.drop) ** 2, RISE = 7, UP = sqrt(2 * G * RISE);
/** The bounce runs slower and slower up to its top: its own time at t. */
const bounce = (t) => { const u = t - T.bonk, s = T.slow - T.bonk, left = UP / G - s; return u < s || left <= 0 ? clamp(u, 0, UP / G) : s + left * (1 - exp(-(u - s) / left)); };
/** The height of the small apple's middle, down the picture. */
function applePlace(t) {
  if (t < T.drop) return HANG[1];
  if (t < T.bonk) return HANG[1] + G * (t - T.drop) ** 2 / 2;
  const s = bounce(t); return LAND - UP * s + G * s * s / 2;
}
const HALF = Array.from({length: 61}, (_, i) => profile(clamp(PI * i / 60, 1e-3, PI - 1e-3))), OUTLINE = [...HALF, ...HALF.map(([r, z]) => [-r, z]).reverse()];
const outline = (x, y, r) => OUTLINE.map(([a, b]) => [x + r * a, y - r * b]);
/** Curls: a circle that rolls along an arch, up one side of the head, over the top and down the other. */
const CURLS = (() => { const pts = [], w = 12.2, side = 13, arc = PI * w, whole = 2 * side + arc;
  for (let i = 0; i <= 900; i++) { const l = whole * i / 900, a = 2 * PI * 15 * i / 900 + PI / 2, q = PI - clamp(l - side, 0, arc) / w; pts.push([w * cos(q), -2 - w * sin(q) + max(0, side - l) + max(0, l - side - arc), 2.75 * cos(a), 2.75 * sin(a), sin(PI * l / whole)]); }
  return pts; })();
function head(t) {
  const u = ramp(t, T.draw, T.drawn), hit = t - T.bonk, awake = hit > 0, nudge = awake ? 2.2 * exp(-hit * 7) * cos(hit * 24) : 0, wave = awake ? exp(-hit * 4) * sin(hit * 26) : 0;
  const [x, y] = [HEAD[0], HEAD[1] + nudge], oval = Array.from({length: 61}, (_, i) => { const a = -PI / 2 + 2 * PI * i / 60; return [x + 8.6 * cos(a), y + 10.4 * sin(a) + 0.8]; }), f = smooth(clamp(u * 3 - 2));
  const coat = [[x - 27, 91], ...Array.from({length: 41}, (_, i) => { const v = i / 20 - 1; return [x + 24 * v, 83 + 6 * v ** 4]; }), [x + 27, 91]];
  let s = line(part(coat, smooth(clamp(u * 1.3))), '#8f9bb0', 0.7) + shape(oval, GROUND, `opacity="${n2(clamp(u * 3))}"`) + line(part(oval, smooth(clamp(u * 1.6 - 0.1))), INK, 0.75);
  s += line(part(CURLS.map(([a, b, c, d, k]) => [x + a + c, HEAD[1] - 1 + nudge * 0.6 + b * (1 + 0.28 * wave * k) + d]), smooth(clamp(u * 1.15))), INK, 0.6);
  for (const e of [-3.6, 3.6]) s += awake
    ? `<ellipse cx="${n2(x + e)}" cy="${n2(y - 1)}" rx="${n2(2 + 0.5 * exp(-hit * 5))}" ry="${n2(2.4 + 0.7 * exp(-hit * 5))}" fill="none" stroke="${INK}" stroke-width="0.6"/>` + disc([x + e, y - 2.2], 0.85, INK)
    : line(part(Array.from({length: 9}, (_, i) => [x + e - 2 + i / 2, y - 0.8 + 1.2 * sin(PI * i / 8)]), f), INK, 0.65);
  s += line(part([[x + 0.2, y + 0.6], [x + 1.5, y + 3.6], [x - 0.5, y + 4]], f), INK, 0.55);
  return s + (awake ? `<ellipse cx="${x}" cy="${n2(y + 7.2)}" rx="1.3" ry="${n2(1.5 + 0.6 * exp(-hit * 5))}" fill="none" stroke="${INK}" stroke-width="0.6"/>` : line(part([[x - 1.8, y + 6.8], [x, y + 7.3], [x + 1.8, y + 6.8]], f), INK, 0.6));
}
function fall(t) {
  const y = applePlace(t), u = ramp(t, T.draw + 0.1, T.drawn - 0.05), x = HANG[0], r = SMALL;
  let s = '';
  for (let i = 0; i < 4; i++) { const tau = T.drop + (T.bonk - T.drop) * i / 4; if (t > tau + 0.05) s += line(outline(x, applePlace(tau), r), RED, 0.35, `opacity="${n2(0.55 * (1 - ramp(t, T.bonk + 0.1, T.slow + 0.4)))}"`); }   // where it was, at equal times
  const flat = t > T.bonk ? 1 - 0.2 * exp(-(t - T.bonk) * 18) * cos((t - T.bonk) * 40) : 1;
  s += `<g transform="translate(${x} ${n2(y)}) scale(${n2(1 / sqrt(flat))} ${n2(flat)}) translate(${-x} ${n2(-y)})">${shape(outline(x, y, r), RED, `opacity="${n2(0.18 * ramp(u, 0.7, 1))}"`)}${line(part(outline(x, y, r), smooth(clamp(u * 1.2))), RED, 0.8)}${u > 0.5 ? stem(pose(0, 0, r, x, y), smooth(2 * u - 1), 0.6) : ''}</g>`;
  if (t > T.drop && t < T.bonk) s += arrow([x + r + 3.2, y], [x + r + 3.2, y + 0.16 * G * (t - T.drop)], GOLD);      // its velocity
  return s + flash([x, LAND + r * 0.8], ramp(t, T.bonk, T.bonk + 0.45), 9, GOLD, 14);
}

// ---------------------------------------------------------------- the big apple
const C = [80, 47], R = 34, ASIDE = [45, 47], LESS = 28;            // its middle and radius on the picture, before the name comes and after
function view(t) {
  // side on for the sweep, then up to see the dimple, then half round and down, with the ant that goes that way; and it never stands quite still
  const tilt = mix(0.42 * ease(t, T.sweep, T.swept + 0.2), 0.78, ease(t, T.walk, T.meet)), aside = ease(t, T.aside, T.aside + 1.1);
  const yaw = 0.2 * ease(t, T.sweep, T.walk) - 0.22 * ease(t, T.walk, T.meet) - 1.7 * ease(t, T.open, T.go + 2.4) - 0.75 * ease(t, T.go + 1.4, T.again + 0.6) - 0.15 * ease(t, T.again, T.end);
  return pose(yaw, mix(tilt, 0.1, ease(t, T.go + 1, T.again + 0.2)), mix(R, LESS, aside), mix(C[0], ASIDE[0], aside), C[1]);
}
function closeUp(t) {
  const P = view(t), k0 = P.size / R, swept = ease(t, T.sweep, T.swept), thin = ease(t, T.open + 0.2, T.go + 0.9), cut = ease(t, T.cut, T.open), open = ease(t, T.open, T.open + 0.5);
  const near = [], far = [], holes = [];          // what lies on the surface, in front and behind, and where it is open
  const isNear = (th, ph) => front(P, point(th, ph), normal(th, ph)), faces = (th, ph) => dot(normal(th, ph), P.eye) > 0;
  const drawn = (pts, color, w, more = '', dim = 0.35) => lines(P, pts).forEach((d, i) => { if (d) (i ? far : near).push(`<path d="${d}" fill="none" stroke="${color}" stroke-width="${n2(w)}" stroke-linecap="round" stroke-linejoin="round" opacity="${i ? dim : 1}" ${more}/>`); });
  const walker = (g, i, size, stride) => { const n = normal(g.th, g.ph), f = heading(g), seen = isNear(g.th, g.ph); (seen ? near : far).push(group(seen ? 1 : 0.5, ant(P.put, add(point(g.th, g.ph), n, 0.02), f, cross(f, n), size, HUES[i], stride))); };
  const trail = (path, a, b, side, i) => { if (b - a < 0.02) return; const pts = Array.from({length: 90}, (_, k) => { const g = on(path, mix(a, b, k / 89), side); return [g.th, g.ph]; }); drawn(pts, HUES[i], 2.6 * k0, 'stroke-opacity="0.16"', 0.3); drawn(pts, HUES[i], 0.95 * k0); };
  // side by side and parallel, they walk to the rim of the hole to come
  const w = ramp(t, T.walk, T.meet), L = LAST * mix(w, smooth(w), 0.5), u = ramp(t, T.go, T.again), gone = EACH * mix(u, smooth(u), 0.4);
  if (t > T.arrows) for (const [side, i] of ANTS) {
    trail(PATH, 0, L, side, i);
    if (t < T.walk + 0.7) { const g = on(PATH, 0, side), p = add(point(g.th, g.ph), heading(g), 0.16); near.push(group(1 - ramp(t, T.walk + 0.25, T.walk + 0.7), arrow(P.put(p), P.put(add(p, heading(g), 0.42 * ease(t, T.arrows, T.walk))), HUES[i]))); }
  }
  if (t > T.arrows + 0.1 && t < T.meet) { const g = on(PATH, L, 1), k = ease(t, T.arrows + 0.1, T.walk); drawn(Array.from({length: 25}, (_, i) => [g.th, g.ph * k * (i / 12 - 1)]), INK, 0.55, 'stroke-dasharray="1.3 1.1"'); }   // the gap between them
  const size = SIZE * ease(t, T.arrows - 0.05, T.arrows + 0.3);
  if (t > T.arrows - 0.05 && t <= T.go) walker(on(PATH, L, -1), 0, size, L);
  near.push(flash(P.put(point(MEET, 0)), ramp(t, T.meet - 0.03, T.meet + 0.5), 7, INK));
  // the other goes round the outside
  if (t > T.go) trail(ROUND, 0, gone, 1, 1);
  if (t > T.arrows - 0.05) { const g = t > T.go ? on(ROUND, gone) : on(PATH, L), turn = ease(t, T.open + 0.05, T.go); walker(t > T.go ? g : {...g, psi: mix(g.psi, ROUND[0][2], turn)}, 1, size, L + 0.15 * turn + gone); }
  // the circle that they cut, the disc that lifts off, the hole; and the far mouth, just before the first ant is there
  const ring = (th, ph, r, lift = 0) => Array.from({length: 49}, (_, k) => { const a = 2 * PI * k / 48; return P.put(add(add(add(point(th, ph), along(th, ph), r * cos(a)), across(th, ph), r * sin(a)), normal(th, ph), lift)); });
  let rims = '', inside = '';
  const hole = (th, ph, cut, open) => {
    if (cut <= 0) return;
    if (open > 0) holes.push([faces(th, ph) ? 0 : 1, ring(th, ph, HOLE)]);
    rims += line(part(ring(th, ph, HOLE), cut), INK, 0.8 * k0, faces(th, ph) ? '' : 'opacity="0.45"');
    if (ph === 0 && open > 0 && open < 1) near.push(group(1 - open, shape(ring(th, ph, HOLE * (1 - 0.2 * open), 0.55 * open), RED, `stroke="${INK}" stroke-width="0.6"`)));
  };
  hole(NEAR, 0, cut, open);
  const all = TUNNEL.length, l = gone - THROUGH.length + all;             // the first ant's place along the tunnel
  hole(FAR, PI, ramp(l, all - 0.75, all - 0.4), ramp(l, all - 0.4, all - 0.12));
  // the tunnel, as far as it has grown ahead of the first ant
  const grown = clamp(mix(0.3, l + 0.35, ramp(gone, 0, 0.3)), 0, all - 0.03) * ease(t, T.open, T.go);
  if (grown > 0.01) {
    const K = 20, rows = max(1, Math.round(grown / all * 40)), put = (l, a) => { const {at, n} = tunnelAt(l), r = bore(l); return P.put(add(add(at, n, r * cos(a)), [1, 0, 0], r * sin(a))); }, tiles = [];
    for (let i = 0; i < rows; i++) for (let k = 0; k < K; k++) {
      const l = grown * i / rows, m = grown * (i + 1) / rows, a = 2 * PI * k / K, b = a + 2 * PI / K, {n} = tunnelAt((l + m) / 2), o = P.turn(add(n.map((x) => x * cos((a + b) / 2)), [1, 0, 0], sin((a + b) / 2)));
      tiles.push([o[2], [put(l, a), put(l, b), put(m, b), put(m, a)], hex(TUBE[(floor(i / 2) + floor(k / 2)) % 2].map((x) => x * (0.55 + 0.5 * max(0, dot(o, LIGHT)))))]);
    }
    const half = (keep) => tiles.filter((f) => (f[0] > 0) === keep).sort((a, b) => a[1][0][2] - b[1][0][2]).map(([, q, c]) => `<path d="M${q.map(at2).join('L')}Z" fill="${c}"/>`).join('');
    const hoops = Array.from({length: 21}, (_, i) => (all - 0.03) * i / 20).filter((l) => l <= grown + 1e-9).map((l) => line(Array.from({length: 25}, (_, k) => put(l, 2 * PI * k / 24)), '#c9f2ff', 0.28 * k0)).join('');
    let run = '';
    if (t > T.go) {
      // the first ant and its trail: on the ground at both ends, in the tunnel between
      const pts = Array.from({length: 100}, (_, k) => through(gone * k / 99)), into = pts.filter((q) => q.g < 0.5), out = pts.filter((q, k) => q.g >= 0.5 && k > 40), {p, g, n, f} = through(gone);
      run += line(into.map((q) => P.put(q.p)), GOLD, 0.7 * k0, 'opacity="0.9"');
      const seen = dot(n, P.eye) > 0 && g > 0.35, up = unit(add(P.eye.map((x) => x * (1 - g)), n, g)), a = ant(P.put, add(p, n, 0.02 * g), f, unit(cross(f, up)), size, GOLD, L + gone);
      for (const q of [pts.filter((q, k) => q.g >= 0.5 && k <= 40), out]) if (q.length > 1) (dot(q[0].n, P.eye) > 0 ? near : far).push(line(q.map((v) => P.put(v.p)), GOLD, 0.95 * k0));
      if (seen) near.push(a); else run += a;
    }
    inside = group(0.8, half(false)) + group(0.7, hoops) + run + group(0.28, half(true));
  }
  if (t > T.again - 0.05) { const g = on(ROUND, EACH + SIZE / 2); near.push(flash(P.put(point(g.th, g.ph)), ramp(t, T.again - 0.05, T.again + 0.55), 10 * k0, GOLD, 14)); }
  // put together, from the back to the front
  const [fore, back] = swept > 0 ? surface(P, swept, 1 - 0.6 * thin) : ['', ''], [gf, gb] = swept > 0 ? grid(P, swept) : ['', ''];
  const mask = (i, s) => { const h = holes.filter(([k]) => k === i); return h.length && s ? `<mask id="hole${i}" maskUnits="userSpaceOnUse" x="0" y="0" width="160" height="90"><rect width="160" height="90" fill="#fff"/>${h.map(([, p]) => shape(p, '#000')).join('')}</mask><g mask="url(#hole${i})">${s}</g>` : s; };
  const net = (d, o) => d && `<path d="${d}" fill="none" stroke="#ffe9df" stroke-width="0.26" opacity="${n2(o)}"/>`;
  return mask(1, group(mix(0.5, 0.22, thin), back) + net(gb, 0.22)) + far.join('') + inside + mask(0, group(mix(0.82, 0.2, thin), fore) + net(gf, 0.5))
    + group(1 - ramp(swept, 0.75, 1), line(outline(...C, R), RED, 1.2)) + stem(P, 1, 1.3 * k0) + rims + near.join('');
}

// ---------------------------------------------------------------- the name, in LaTeX's own letters, which draw themselves and fill
// "GRKit" set in Computer Modern 17 by pdflatex, and its outlines taken with pdftocairo -svg: tenths of a point at 24.88 pt, y down.
const LETTERS = [
  'M154 -49C154 -59 154 -60 170 -60L170 -66C164 -66 150 -66 144 -66C137 -66 118 -66 108 -66L108 -60L116 -60C137 -60 137 -57 137 -48L137 -32C137 -5 105 -2 98 -2C72 -2 30 -20 30 -85C30 -149 71 -167 95 -167C123 -167 144 -142 148 -108C149 -105 149 -104 151 -104C154 -104 154 -105 154 -109L154 -168C154 -172 153 -173 152 -173C151 -173 151 -172 149 -170L138 -149C126 -164 111 -173 92 -173C50 -173 11 -136 11 -85C11 -34 49 4 92 4C113 4 132 -3 140 -17C144 -7 151 0 152 0C153 0 154 0 154 -5Z',
  'M277 -84C300 -89 320 -105 320 -125C320 -148 294 -169 259 -169L193 -169L193 -163C210 -163 212 -163 212 -151L212 -18C212 -6 210 -6 193 -6L193 0C200 0 213 0 220 0C228 0 241 0 248 0L248 -6C231 -6 228 -6 228 -18L228 -83L257 -83C271 -83 279 -77 283 -74C293 -64 293 -57 293 -41C293 -24 293 -16 300 -7C309 3 322 4 328 4C346 4 349 -17 349 -21C349 -22 349 -24 346 -24C344 -24 344 -22 344 -22C343 -5 336 0 328 0C314 0 313 -16 312 -31C311 -36 310 -40 310 -45C308 -57 306 -75 277 -84ZM257 -87L228 -87L228 -153C228 -161 229 -163 239 -163L257 -163C277 -163 301 -155 301 -125C301 -93 275 -87 257 -87Z',
  'M440 -104L483 -147C491 -155 501 -162 515 -163L515 -169C510 -169 503 -169 498 -169C492 -169 480 -169 474 -169L474 -163C480 -162 481 -158 481 -156C481 -154 480 -151 479 -150L397 -68L397 -151C397 -163 400 -163 417 -163L417 -169C410 -169 397 -169 389 -169C381 -169 368 -169 361 -169L361 -163C378 -163 381 -163 381 -151L381 -18C381 -6 378 -6 361 -6L361 0C368 0 381 0 389 0C397 0 410 0 417 0L417 -6C400 -6 397 -6 397 -18L397 -61L429 -93L475 -21C477 -19 479 -15 479 -13C479 -6 472 -6 469 -6L469 0C477 0 488 0 496 0C502 0 512 0 518 0L518 -6C506 -6 502 -8 495 -19Z',
  'M565 -152C565 -158 560 -163 555 -163C549 -163 545 -158 545 -152C545 -147 549 -142 555 -142C560 -142 565 -147 565 -152ZM536 -106L536 -99C550 -99 552 -98 552 -86L552 -17C552 -8 551 -6 535 -6L535 0C541 0 551 0 558 0C564 0 574 0 579 0L579 -6C565 -6 564 -8 564 -17L564 -108Z',
  'M626 -100L660 -100L660 -106L626 -106L626 -152L621 -152C621 -127 612 -104 591 -104L591 -100L612 -100L612 -30C612 -26 612 2 641 2C656 2 664 -12 664 -31L664 -45L660 -45L660 -31C660 -14 653 -2 643 -2C636 -2 626 -8 626 -30Z',
].map((d) => d.split('M').slice(1).map((d) => {
  const pts = []; let at = [0, 0];
  for (const [, c, v] of d.matchAll(/([LC]?)([-\d ]+)/g)) {
    const q = v.trim().split(' ').map(Number), xy = q.reduce((a, x, i) => (i % 2 ? a[a.length - 1].push(x) : a.push([x]), a), []);
    if (c === 'C') for (let k = 0; k < xy.length; k += 3) { const b = [at, ...xy.slice(k, k + 3)]; for (let j = 1; j <= 8; j++) { const u = j / 8; pts.push([0, 1].map((i) => (1 - u) ** 3 * b[0][i] + 3 * (1 - u) ** 2 * u * b[1][i] + 3 * (1 - u) * u * u * b[2][i] + u ** 3 * b[3][i])); } at = b[3]; }
    else for (const p of xy) pts.push(at = p);
  }
  return [...pts, pts[0]];
}));
function name(t, x = 84, y = 57, size = 0.1) {
  return LETTERS.map((loops, i) => {
    const u = ramp(t, T.name + 0.13 * i, T.named - 0.13 * (4 - i)), put = loops.map((l) => l.map(([a, b]) => [x + size * a, y + size * b]));
    return (u > 0.5 ? `<path d="${put.map((l) => 'M' + l.map(at2).join('L') + 'Z').join('')}" fill="${INK}" opacity="${n2(ease(u, 0.5, 1))}"/>` : '') + put.map((l) => line(part(l, smooth(clamp(u * 1.6))), INK, 0.35)).join('');
  }).join('');
}

// ---------------------------------------------------------------- the picture at t
function picture(t) {
  t = clamp(t, 0, T.end);
  if (t < T.slow) return (t < T.clear ? group(1 - ease(t, 0, T.clear), closeUp(T.end) + name(T.end)) : '') + (t > T.draw ? head(t) + fall(t) : '');
  if (t >= T.sweep) return closeUp(t) + (t > T.name ? name(t) : '');
  // in on the apple at the top of its bounce
  const k = ease(t, T.slow, T.sweep), zoom = exp(log(R / SMALL) * k), y = applePlace(t), a = [mix(HANG[0], C[0], k), mix(y, C[1], k)], r = SMALL * zoom;
  return group(1 - ramp(k, 0.3, 0.85), `<g transform="translate(${at2(a)}) scale(${zoom.toFixed(4)}) translate(${-HANG[0]} ${n2(-y)})">${head(t)}</g>`)
    + shape(outline(...a, r), RED, `opacity="${n2(0.18 * (1 - k))}"`) + line(outline(...a, r), RED, mix(0.8, 1.2, k)) + stem(pose(0, 0, r, ...a), 1, mix(0.6, 1.3, k));
}

const intro = {
  svg(p, box) {
    return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 160 90" width="${box.width}mm" height="${box.height}mm"><rect width="160" height="90" fill="${GROUND}"/>${picture(+p.t || 0)}</svg>`;
  },
};
if (typeof TeXCast !== 'undefined') TeXCast.component('apple', intro);
if (typeof module !== 'undefined') module.exports = {intro, T, G, UP, LAND, HANG, applePlace, profile, slope, step, point, PATH, DS, MEET, NEAR, FAR, TUNNEL, ROUND, on, THROUGH, through, EACH, SIZE, LAST, THROAT, HOLE, bore};
})();
