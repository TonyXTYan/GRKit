/* apple.js: the drawing of GRKit's intro, as a component of TeXCast (intro.tex, README.md in this folder).
   One parameter, t in seconds, gives the whole picture, so any moment can be drawn by itself. The look, thin lines that draw themselves on a
   dark ground and one figure turning into the next, is that of Manim animations. Everything here is drawn afresh, from formulas:
     - the falling apple leaves its outline behind at equal times, so the gaps go as 1 : 3 : 5 : 7;
     - its outline sweeps round its axis and becomes a surface;
     - two ants set off on it side by side and parallel, and walk its geodesics, which are integrated here (walk()), not drawn by hand. The
       surface's curvature alone closes the gap between them. check.mjs holds the paths to Clairaut's relation;
     - the tunnel is as wide as Ellis's wormhole, sqrt(b^2 + (k l)^2) at the distance l from its middle, and shorter than the shortest way
       round the outside, which a white dot takes at the same speed.
   The last picture is the first one, from which it fades, so the film can play round and round and rest on it. */
(function () {
'use strict';
const {sin, cos, PI, hypot, exp, log, sqrt, min, max, abs, floor, atan2} = Math;

// ---------------------------------------------------------------- the times, in seconds
const T = {
  clear: 0.45, draw: 0.3, drawn: 1.35, drop: 1.45, bonk: 2.25, slow: 2.4, close: 3.1,   // the last picture goes; lines draw a head and an apple; it falls, lands, and we go in on it
  sweep: 3.0, swept: 4.05, arrows: 3.95, walk: 4.35, meet: 6.15,                        // the outline becomes a surface; the ants set off, and meet
  cut: 6.3, open: 6.75, dig: 7.0, out: 8.7, end: 10,                                    // a circle, a hole, a tube through, and out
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
const NEAR = MEET, FAR = 1.8, HOLE = 0.25, THROAT = 0.13;     // where its mouths are, and their radius and the throat's over the apple's
const TUNNEL = (() => {
  const [r, z] = profile(NEAR), [q, y] = profile(FAR), k = [[-r, z], [-0.4, 0.17], [0.27, -0.42], [q, y]], m = 240, s = [0];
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
/** The shortest way round from mouth to mouth, a geodesic too: found by setting off in every direction, then more finely about the best. */
const ROUND = (() => {
  const end = point(FAR, PI), shoot = (psi, keep) => {
    let y = [NEAR, 0, psi], best = [9, 0]; const path = [y];
    for (let i = 1; i < 330 && y[0] > 0.03 && y[0] < PI - 0.03; i++) { y = step(y, DS); path.push(y); const d = hypot(...add(point(y[0], y[1]), end, -1)); if (d < best[0]) best = [d, i]; }
    return keep ? path.slice(0, best[1] + 1) : best;
  };
  const tries = Array.from({length: 121}, (_, i) => { const psi = mix(0.05, PI - 0.05, i / 120); return [psi, ...shoot(psi)]; });
  // every direction that comes nearer than its neighbours leads there; of those, the shortest
  const hits = tries.filter(([, d], i) => i && i < 120 && d <= tries[i - 1][1] && d <= tries[i + 1][1] && d < 0.12).map(([psi]) => {
    let best = [psi, ...shoot(psi)];
    for (const w of [0.02, 0.003, 0.0004]) { const c = best[0]; for (let i = -8; i <= 8; i++) { const q = c + w * i / 8 * 1.2, s = shoot(q); if (s[0] < best[1]) best = [q, ...s]; } }
    return best;
  }).filter(([, d]) => d < 0.02).sort((a, b) => a[2] - b[2]);
  return shoot(hits[0][0], true);
})();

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
const C = [80, 47], R = 34, SIZE = 0.27;            // its middle and radius on the picture; an ant's length over the radius
const LAST = LONG - 0.2;                          // they stop nose to nose
function view(t) {
  // side on for the sweep, then up to see the dimple, then round, to look across the tunnel; and it never stands quite still
  const tilt = mix(mix(0, 0.42, ease(t, T.sweep, T.swept + 0.2)), 0.78, ease(t, T.walk, T.meet)), round = ease(t, T.open - 0.1, T.dig + 0.8);
  return pose(0.2 * ease(t, T.sweep, T.walk) - 0.22 * ease(t, T.walk, T.meet) - 1.18 * round - 1.1 * ease(t, T.dig + 0.5, T.end - 0.1), mix(tilt, 0.42, round), R, ...C);
}
function closeUp(t) {
  const P = view(t), swept = ease(t, T.sweep, T.swept), thin = ease(t, T.open, T.dig + 0.4), cut = ease(t, T.cut, T.open), open = ease(t, T.open, T.open + 0.3);
  const near = [], far = [], holes = [];          // what lies on the surface, in front and behind, and where it is open
  const isNear = (th, ph) => front(P, point(th, ph), normal(th, ph)), faces = (th, ph) => dot(normal(th, ph), P.eye) > 0;
  const drawn = (pts, color, w, more = '', dim = 0.35) => lines(P, pts).forEach((d, i) => { if (d) (i ? far : near).push(`<path d="${d}" fill="none" stroke="${color}" stroke-width="${n2(w)}" stroke-linecap="round" stroke-linejoin="round" opacity="${i ? dim : 1}" ${more}/>`); });
  const walker = (g, i, size, stride) => { const n = normal(g.th, g.ph), f = heading(g); (isNear(g.th, g.ph) ? near : far).push(ant(P.put, add(point(g.th, g.ph), n, 0.02), f, cross(f, n), size, HUES[i], stride)); };
  const w = ramp(t, T.walk, T.meet), L = LAST * mix(w, smooth(w), 0.5);
  if (t > T.arrows) for (const [side, i] of ANTS) {
    if (L > 0.02) { const pts = Array.from({length: 60}, (_, k) => { const g = on(PATH, L * k / 59, side); return [g.th, g.ph]; }); drawn(pts, HUES[i], 2.6, 'stroke-opacity="0.16"', 0.3); drawn(pts, HUES[i], 0.95); }
    if (t < T.walk + 0.7) { const g = on(PATH, 0, side), p = add(point(g.th, g.ph), heading(g), 0.16); near.push(group(1 - ramp(t, T.walk + 0.25, T.walk + 0.7), arrow(P.put(p), P.put(add(p, heading(g), 0.42 * ease(t, T.arrows, T.walk))), HUES[i]))); }
  }
  if (t > T.arrows + 0.1 && t < T.meet) { const g = on(PATH, L, 1), k = ease(t, T.arrows + 0.1, T.walk); drawn(Array.from({length: 25}, (_, i) => [g.th, g.ph * k * (i / 12 - 1)]), INK, 0.55, 'stroke-dasharray="1.3 1.1"'); }   // the gap between them
  if (t > T.arrows - 0.05 && t < T.dig + 0.02) for (const [side, i] of ANTS) {
    const go = ramp(t, T.open + 0.05 + 0.1 * i, T.dig - 0.05 + 0.07 * i);
    if (go < 1) walker(on(PATH, L + 0.18 * go, side), i, SIZE * ease(t, T.arrows - 0.05, T.arrows + 0.3) * (1 - 0.8 * go ** 3), L + go * 0.2);
  }
  near.push(flash(P.put(point(MEET, 0)), ramp(t, T.meet - 0.03, T.meet + 0.45), 7, INK));
  // the circle that they cut, the disc that lifts off, the hole
  const ring = (th, ph, r, lift = 0) => Array.from({length: 49}, (_, k) => { const a = 2 * PI * k / 48; return P.put(add(add(add(point(th, ph), along(th, ph), r * cos(a)), across(th, ph), r * sin(a)), normal(th, ph), lift)); });
  let rims = '', inside = '';
  if (t > T.cut) {
    if (open > 0) holes.push([faces(NEAR, 0) ? 0 : 1, ring(NEAR, 0, HOLE)]);
    rims += line(part(ring(NEAR, 0, HOLE), cut), INK, 0.8, faces(NEAR, 0) ? '' : 'opacity="0.45"');
    if (t > T.open && open < 1) near.push(group(1 - open, shape(ring(NEAR, 0, HOLE * (1 - 0.2 * open), 0.55 * open), RED, `stroke="${INK}" stroke-width="0.6"`)));
  }
  // the tunnel, as far as it has grown, and who runs through it. The white dot keeps the same speed on the shortest way round.
  const all = TUNNEL.length, u = ramp(t, T.dig, T.out), go = (all + 0.36) * mix(u, smooth(u), 0.3), grown = clamp(go + 0.1, 0, all - 0.05);
  if (t > T.dig) {
    const K = 20, rows = max(1, Math.round(grown / all * 40)), put = (l, a) => { const {at, n} = tunnelAt(l), r = bore(l); return P.put(add(add(at, n, r * cos(a)), [1, 0, 0], r * sin(a))); }, tiles = [];
    for (let i = 0; i < rows; i++) for (let k = 0; k < K; k++) {
      const l = grown * i / rows, m = grown * (i + 1) / rows, a = 2 * PI * k / K, b = a + 2 * PI / K, {n} = tunnelAt((l + m) / 2), o = P.turn(add(n.map((x) => x * cos((a + b) / 2)), [1, 0, 0], sin((a + b) / 2)));
      tiles.push([o[2], [put(l, a), put(l, b), put(m, b), put(m, a)], hex(TUBE[(floor(i / 2) + floor(k / 2)) % 2].map((x) => x * (0.55 + 0.5 * max(0, dot(o, LIGHT)))))]);
    }
    const half = (keep) => tiles.filter((f) => (f[0] > 0) === keep).sort((a, b) => a[1][0][2] - b[1][0][2]).map(([, q, c]) => `<path d="M${q.map(at2).join('L')}Z" fill="${c}"/>`).join('');
    const hoops = Array.from({length: 21}, (_, i) => (all - 0.05) * i / 20).filter((l) => l <= grown + 1e-9).map((l) => line(Array.from({length: 25}, (_, k) => put(l, 2 * PI * k / 24)), '#c9f2ff', 0.28)).join('');
    let run = '';
    for (const i of [1, 0]) {
      const l = go - 0.3 * i, {at, f} = tunnelAt(l); if (l < 0.02) continue;
      run += line(Array.from({length: 40}, (_, k) => P.put(tunnelAt(min(l, all) * k / 39).at)), HUES[i], 0.5, 'opacity="0.8"');
      if (l < all) run += ant(P.put, at, f, unit(cross(f, P.eye)), SIZE * 0.92, HUES[i], l);
    }
    inside = group(0.8, half(false)) + group(0.7, hoops) + run + group(0.28, half(true));
    const r = min(go, (ROUND.length - 1) * DS - HOLE), g = on(ROUND, r);          // from rim to rim
    if (r > HOLE) { drawn(Array.from({length: 80}, (_, k) => { const q = on(ROUND, mix(HOLE, r, k / 79)); return [q.th, q.ph]; }), INK, 0.6, 'stroke-dasharray="1.6 1.3"', 0.45); const p = P.put(point(g.th, g.ph)); (isNear(g.th, g.ph) ? near : far).push(disc(p, 2.2, INK, 'opacity="0.2"') + disc(p, 1.05, INK)); }
    if (go > all) {
      const mouth = ring(FAR, PI, HOLE * min(1, 2 * ramp(go, all, all + 0.36)));
      holes.push([faces(FAR, PI) ? 0 : 1, mouth]); rims += line(mouth, INK, 0.8, faces(FAR, PI) ? '' : 'opacity="0.45"');
      near.push(flash(P.put(point(FAR, PI)), ramp(t, T.out - 0.22, T.out + 0.35), 11, GOLD, 14));
      for (const i of [0, 1]) { const k = ease(t, T.out - 0.3 + 0.16 * i, T.out + 0.25 + 0.16 * i); if (k > 0) walker(i ? {th: FAR + 0.36 * k, ph: PI - 0.24 * k, psi: -0.6} : {th: FAR - 0.14 * k, ph: PI - 0.46 * k, psi: -1.9}, i, SIZE * (0.5 + 0.5 * k), 0.4 * k); }
    }
  }
  // put together, from the back to the front
  const [fore, back] = swept > 0 ? surface(P, swept, 1 - 0.6 * thin) : ['', ''], [gf, gb] = swept > 0 ? grid(P, swept) : ['', ''];
  const mask = (i, s) => { const h = holes.filter(([k]) => k === i); return h.length && s ? `<mask id="hole${i}" maskUnits="userSpaceOnUse" x="0" y="0" width="160" height="90"><rect width="160" height="90" fill="#fff"/>${h.map(([, p]) => shape(p, '#000')).join('')}</mask><g mask="url(#hole${i})">${s}</g>` : s; };
  const net = (d, o) => d && `<path d="${d}" fill="none" stroke="#ffe9df" stroke-width="0.26" opacity="${n2(o)}"/>`;
  return mask(1, group(mix(0.5, 0.22, thin), back) + net(gb, 0.22)) + far.join('') + inside + mask(0, group(mix(0.82, 0.2, thin), fore) + net(gf, 0.5))
    + group(1 - ramp(swept, 0.75, 1), line(outline(...C, R), RED, 1.2)) + stem(P, 1, 1.3) + rims + near.join('');
}

// ---------------------------------------------------------------- the picture at t
function picture(t) {
  t = clamp(t, 0, T.end);
  if (t < T.slow) return (t < T.clear ? group(1 - ease(t, 0, T.clear), closeUp(T.end)) : '') + (t > T.draw ? head(t) + fall(t) : '');
  if (t >= T.sweep) return closeUp(t);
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
if (typeof module !== 'undefined') module.exports = {intro, T, G, UP, LAND, HANG, applePlace, profile, slope, step, point, PATH, DS, MEET, NEAR, FAR, TUNNEL, ROUND, THROAT, HOLE, bore};
})();
