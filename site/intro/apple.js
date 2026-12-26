/* apple.js: the drawing of GRKit's intro, as a component of TeXCast (intro.tex, README.md in this folder).
   One parameter, t in seconds, gives the whole picture, so any moment can be drawn by itself. The look, thin lines that draw themselves on a
   dark ground and one figure turning into the next, is that of Manim animations. Everything here is drawn afresh, from formulas:
     - the falling apple leaves its outline behind at equal times, so the gaps go as 1 : 3 : 5 : 7;
     - its outline sweeps round its axis and becomes a surface;
     - two ants set off on it side by side and parallel, and walk its geodesics, which are integrated here (walk()), not drawn by hand. The
       surface's curvature alone closes the gap between them. check.mjs holds the paths to Clairaut's relation;
     - then one takes the tunnel and the other a geodesic round the outside, both at one speed. The tunnel is shorter, so the first is out before the
       other is there, goes to meet it, and where they meet follows from the two lengths. The tunnel is as wide as Ellis's wormhole,
       sqrt(b^2 + (k l)^2) at the distance l from its middle;
     - three formulas, the name and the repository's address write themselves in, in LaTeX's letters (letters.py).
   The last picture is the first one, from which it fades, so the film can play round and round and rest on it. */
(function () {
'use strict';
const {sin, cos, PI, hypot, exp, log, sqrt, min, max, abs, floor, atan2} = Math;

// ---------------------------------------------------------------- the times, in seconds
const T = {                                          // after each beat the picture holds still, so that it can be read
  clear: 0.45, draw: 0.3, drawn: 1.35, drop: 2.2, bonk: 3.2,                            // the last picture goes; lines draw a head and an apple; it falls, bounces and lies still
  slow: 5.5, sweep: 7.3, swept: 9.4,                                                    // we go in on it, still flat; its outline sweeps round into a surface
  side: 10.5, arrows: 11.1, walk: 14.6, meet: 17.6,                                     // it makes room; the ants stand ready, set off, and meet
  cut: 19.3, open: 20.5, go: 26.3, again: 32.3,                                         // a circle, a hole; one goes through and one round, and they meet again
  aside: 33.7, end: 39.6,                                                               // all of it glides into its last place
  g: [1.1, 1.8, 5.7], geodesic: [11.6, 13.4, 19.2], metric: [22.2, 24.3, 34.1], name: [34.9, 36.2], address: [35.9, 37.2],   // each writes itself from, to, and is gone by
};

// The same beats in the shorter cuts. The page's film and its live version (live.js) keep the time of the one of 20 seconds.
const BEATS = [ //  until, in the story; and how long it takes in the cut of 30, 20 and 15 seconds (pace.mjs)
  [2.0, 1.7, 1.3, 1.0], //    a head, an apple, g
  [4.5, 2.25, 1.65, 1.25], // it falls, and bounces: one pace, so that it keeps one acceleration
  [5.5, 0.6, 0.2, 0.1], //    rest
  [6.7, 0.9, 0.6, 0.5], //    in on it
  [7.3, 0.4, 0.2, 0.1], //    rest
  [9.4, 1.6, 1.1, 0.9], //    the surface
  [10.5, 0.7, 0.3, 0.1], //   rest
  [13.4, 2.0, 1.3, 1.0], //   the ants, and the geodesic equation
  [14.6, 0.9, 0.4, 0.2], //   rest
  [17.6, 2.2, 1.6, 1.3], //   they walk, and meet
  [19.3, 1.2, 0.6, 0.4], //   rest
  [21.0, 1.3, 0.8, 0.6], //   the hole
  [24.3, 2.3, 1.5, 1.1], //   the metric
  [25.5, 1.0, 0.5, 0.3], //   rest
  [32.3, 5.0, 3.6, 2.9], //   through and round
  [33.7, 0.9, 0.5, 0.3], //   rest
  [37.2, 2.6, 1.9, 1.5], //   the name and the address
  [39.6, 2.45, 1.95, 1.45], // rest
];

// ---------------------------------------------------------------- small helpers
const clamp = (x, a = 0, b = 1) => min(b, max(a, x));
const mix = (a, b, u) => a + (b - a) * u;
const ramp = (t, a, b) => clamp((t - a) / (b - a));
const smooth = (u) => u * u * u * (u * (6 * u - 15) + 10);
const ease = (t, a, b) => smooth(ramp(t, a, b));
const SHORT = [];                                  // the numbers of a picture as text, kept: writing them takes most of the time
const n2 = (x) => { const k = Math.round(x * 100); return k > 0 && k < 20000 ? SHORT[k] ??= String(k / 100) : String(k / 100); };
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
const FROM = [2.02, 0.52], MAY = [[1.96, 2.32], [0.4, 1.05]];      // the film's pair; and how far others may go, so that the tunnel stays clear of the stem and the ants of each other
function stand([low, apart] = FROM) {
  let y = [low, 0, PI / 2];
  for (let i = 0; i < 100; i++) y = step(y, apart / 100);
  return [y[0], y[1], y[2] + PI / 2];
}
/** Its way from there to the meridian where the two meet. */
function walk(from, ds = 0.01) {
  let y = stand(from); const path = [y];
  while (y[1] > 0 && path.length < 400) path.push(y = step(y, ds));
  return path;
}
const DS = 0.01;
/** Where a walker is after the length s of a path, and which way it goes. */
function on(path, s, side = 1) {
  const x = clamp(s / DS, 0, path.length - 1.001), i = floor(x), u = x - i, y = path[i].map((v, k) => mix(v, path[i + 1][k], u));
  return {th: y[0], ph: side * y[1], psi: side * y[2]};
}
const heading = ({th, ph, psi}) => add(along(th, ph).map((x) => x * cos(psi)), across(th, ph), sin(psi));

// ---------------------------------------------------------------- the tunnel, in the plane of the meridians 0 and pi
const AWAY = 1.3743, HOLE = 0.24, THROAT = 0.14, SIZE = 0.34;     // which way the ant outside sets off, the radius of its mouths and of its throat over the apple's, and an ant's length
// All that follows from where the ants start, which start() below works out.
let PATH, LONG, MEET, NEAR, FAR, TUNNEL, FLARE, LAST, ROUND, THROUGH, EACH, WALKS;
function dig() {
  const [r, z] = profile(NEAR), [q, y] = profile(FAR), a = normal(NEAR, 0), b = normal(FAR, PI), h = 0.7, k = [[-r, z], [-r - h * a[1], z - h * a[2]], [q - h * b[1], y - h * b[2]], [q, y]], m = 240, s = [0];   // square to the surface at both ends
  const p = Array.from({length: m + 1}, (_, j) => { const u = j / m; return [0, 1].map((i) => (1 - u) ** 3 * k[0][i] + 3 * (1 - u) ** 2 * u * k[1][i] + 3 * (1 - u) * u * u * k[2][i] + u ** 3 * k[3][i]); });
  for (let i = 1; i <= m; i++) s.push(s[i - 1] + hypot(p[i][0] - p[i - 1][0], p[i][1] - p[i - 1][1]));
  return {p, s, length: s[m]};
}
/** The middle of the tunnel at the length l: the point, forwards, and the normal in the plane. */
function tunnelAt(l) {
  const {p, s, length} = TUNNEL, x = clamp(l, 0, length);
  let i = 1; while (i < p.length - 1 && s[i] < x) i++;
  const u = (x - s[i - 1]) / (s[i] - s[i - 1]), d = unit([p[i][0] - p[i - 1][0], p[i][1] - p[i - 1][1], 0]);
  return {at: [0, mix(p[i - 1][0], p[i][0], u) + d[0] * (l - x), mix(p[i - 1][1], p[i][1], u) + d[1] * (l - x)], f: [0, d[0], d[1]], n: [0, -d[1], d[0]]};
}
const bore = (l) => sqrt(THROAT ** 2 + (FLARE * (l - TUNNEL.length / 2)) ** 2);   // Ellis: r^2 = b^2 + (k l)^2
/** The way round for the ant on the right: it sets off at the angle AWAY from the meridian, straight on, until it is on the far side. The far mouth is there. */
function goRound() {
  const from = on(PATH, LAST), path = [[from.th, from.ph, AWAY]]; let y = path[0];
  while (y[1] < PI && path.length < 400) path.push(y = step(y, DS));
  const a = path[path.length - 2], u = (PI - a[1]) / (y[1] - a[1]);
  FAR = mix(a[0], y[0], u);
  return u < 0.5 ? path.slice(0, -1) : path;
}
/** The place on the apple nearest to p. */
function onto(p) {
  const r = hypot(p[0], p[1]), ph = atan2(p[0], -p[1]); let th = atan2(r, p[2] / TALL);
  for (let i = 0; i < 4; i++) { const a = profile(th), d = slope(th); th = clamp(th - ((a[0] - r) * d[0] + (a[1] - p[2]) * d[1]) / (d[0] ** 2 + d[1] ** 2), 1e-3, PI - 1e-3); }
  return [th, ph];
}
/** How far p is above the apple. */
const above = (p) => { const [th, ph] = onto(p); return dot(add(p, point(th, ph), -1), normal(th, ph)); };
/** A place on the tunnel's wall: at the length l, at the angle a about its middle; and the way up from there, towards the middle. The wall ends where it
    comes out of the apple, which is a little after the plane of its mouth. */
function wall(l, a) {
  const {at, n} = tunnelAt(l), out = add(n.map((x) => x * cos(a)), [1, 0, 0], sin(a)), p = add(at, out, bore(l));
  return {p: (l < 0.06 || l > TUNNEL.length - 0.06) && above(p) > 0 ? point(...onto(p)) : p, n: out.map((x) => -x)};
}
/** The way through, for the other ant: straight on to the rim, down the tunnel's wall, over the far rim, and back along the first one's way.
    On the wall it takes a geodesic of Ellis's surface dl^2 + r(l)^2 da^2: r^2 da/ds keeps its value h, which is chosen so that the ant comes out facing the
    other one. Points at every ds, with the way up n whether that is on the apple (g = 1) or in the
    tunnel (g = 0), and the length l along the tunnel. */
function goThrough() {
  const pts = [], R0 = (ROUND.length - 1) * DS, all = TUNNEL.length, m = 240, dl = all / m;
  const angle = (g, l) => { const {at, n} = tunnelAt(l), v = add(point(g.th, g.ph), at, -1); return atan2(v[0], dot(v, n)); };      // where on a rim it crosses
  const ground = (path, l, side) => { const g = on(path, l, side); pts.push({p: point(g.th, g.ph), n: normal(g.th, g.ph), g: 1, l: side < 0 ? 0 : all}); return g; };
  for (let l = LAST; l < LONG - HOLE; l += DS) ground(PATH, l, -1);
  const a = angle(ground(PATH, LONG - HOLE, -1), 0), b = angle(on(ROUND, R0 - HOLE), all), turn = b - a - 2 * PI * Math.round((b - a) / 2 / PI);
  const swing = (h, add) => { let q = 0; for (let i = 0; i < m; i++) { const w = bore((i + 0.5) * dl); q += dl * h / w / sqrt(w * w - h * h); if (add) add((i + 1) * dl, q); } return q; };
  let lo = 0, hi = THROAT * (1 - 1e-9);
  for (let i = 0; i < 50; i++) { const h = (lo + hi) / 2; if (swing(h) < abs(turn)) lo = h; else hi = h; }
  swing(lo, (l, q) => { const w = wall(l, a + (turn < 0 ? -q : q)); if (above(w.p) < -1e-9) pts.push({...w, g: 0, l}); });
  const rim = pts.length - 1;
  for (let l = R0 - HOLE; l > R0 - 1.4; l -= DS) ground(ROUND, l, 1);
  const s = [0]; for (let i = 1; i < pts.length; i++) s.push(s[i - 1] + hypot(...add(pts[i].p, pts[i - 1].p, -1)));
  return {pts, s, dip: LONG - HOLE - LAST, rise: s[rim], h: lo, turn, length: s[rim + 1] - HOLE};    // to the rims; and to the middle of the far mouth, as the way round is
}
function through(l) {
  const {pts, s} = THROUGH; let i = 1; while (i < pts.length - 1 && s[i] < l) i++;
  const u = clamp((l - s[i - 1]) / (s[i] - s[i - 1])), a = pts[i - 1], b = pts[i];
  return {p: add(a.p, add(b.p, a.p, -1), u), g: b.g, l: mix(a.l, b.l, u), n: unit(add(a.n, add(b.n, a.n, -1), u)), f: unit(add(b.p, a.p, -1))};
}
/** The whole story for one pair of starting points (walk()): the film's, unless someone who plays with it moves them (live.js). */
function start(from) {
  PATH = walk(from); LONG = (PATH.length - 1) * DS; NEAR = MEET = PATH[PATH.length - 1][0];
  LAST = LONG - HOLE - 0.06;                         // where the ants stop on their way to each other: at the rim of the hole to come
  ROUND = goRound(); TUNNEL = dig(); FLARE = 2 * sqrt(HOLE ** 2 - THROAT ** 2) / TUNNEL.length;
  THROUGH = goThrough();
  EACH = (THROUGH.length + (ROUND.length - 1) * DS - SIZE) / 2;      // how far each has gone when they stand head to head: together, the two ways less an ant
  WALKS = walks(); for (const w of WALKS) w.gait = gait(w.stops);
  return {PATH, MEET, NEAR, FAR, TUNNEL, ROUND, THROUGH, EACH, LAST, WALKS};
}

// ---------------------------------------------------------------- from the apple to the picture: x right, y down, in mm, and z towards us
function pose(yaw, tilt, size, cx, cy) {
  const [ca, sa, ct, st] = [cos(yaw), sin(yaw), cos(tilt), sin(tilt)];
  const turn = ([x, y, z]) => { const a = ca * x - sa * y, b = sa * x + ca * y; return [a, ct * z + st * b, -ct * b + st * z]; };
  return {turn, size, put: (p) => { const q = turn(p); return [cx + size * q[0], cy - size * q[1], q[2]]; }, eye: [[1, 0, 0], [0, 1, 0], [0, 0, 1]].map((e) => turn(e)[2])};
}
// Between the highest and the lowest circle of the apple its outline is convex, and nothing stands before a point there that faces us.
const RIM = [1, -1].map((k) => { let best = 0; for (let th = 0; th < PI; th += 0.002) if (k * profile(th)[1] > k * profile(best)[1]) best = th; return best; });
/** Whether a point of the surface is in front: it faces us, and no other part of the apple is before it. */
function front(P, p, n, th) {
  if (dot(n, P.eye) < 0) return false;
  if (th > RIM[0] && th < RIM[1]) return true;
  for (let k = 1; k <= 10; k++) {
    const q = add(p, P.eye, 0.07 * k), r = hypot(q[0], q[1]), [pr, pz] = profile(atan2(r, q[2] / TALL));
    if (hypot(r, q[2]) < hypot(pr, pz) - 0.015) return false;
  }
  return true;
}
/** Points on the surface as lines, in front and behind: [d, d]. */
function lines(P, pts) {
  const d = ['', '']; let was = -1, last = null;
  for (const [th, ph, p = point(th, ph), n = normal(th, ph)] of pts) {
    const i = front(P, p, n, th) ? 0 : 1, q = at2(P.put(p));
    d[i] += was === i ? 'L' + q : (last ? 'M' + last + 'L' : 'M') + q; was = i; last = q;
  }
  return d;
}
const LIGHT = unit([-0.5, 0.65, 0.6]);
const N = 18, M = 36, FINE = 2;                          // squares of the board, and how many faces a square has each way
const CORNERS = Array.from({length: N * FINE + 1}, (_, i) => Array.from({length: M * FINE + 1}, (_, j) => point(clamp(PI * i / N / FINE, 1e-3, PI - 1e-3), PI / 2 + 2 * PI * j / M / FINE)));
const FACES = Array.from({length: N * FINE}, (_, i) => Array.from({length: M * FINE}, (_, j) => normal(PI * (i + 0.5) / N / FINE, PI / 2 + 2 * PI * (j + 0.5) / M / FINE)));
/** For the one who plays with it (live.js): how far the apple is turned by hand, and a list for the faces of its surface, which are too many to go through a text. */
const hand = {yaw: 0, tilt: 0, faces: null};
/** The surface as a board of two shades: its near side and its far side. `swept`: how far round it is, 0 to 1. */
function surface(P, swept, gloss) {
  const faces = [[], []], m = M * FINE, put = CORNERS.map((c) => c.map(P.put));
  for (let j = 0; j < m; j++) {
    if (((j % (m / 2)) + 0.5) / (m / 2) > swept) continue;
    for (let i = 0; i < N * FINE; i++) {
      const q = [put[i][j], put[i][j + 1], put[i + 1][j + 1], put[i + 1][j]], w = P.turn(FACES[i][j]);
      const l = dot(w, LIGHT) * (w[2] < 0 ? -1 : 1), k = 0.5 + 0.55 * max(0, l), shine = 0.5 * gloss * max(0, 2 * l * abs(w[2]) - LIGHT[2]) ** 12, c = SKIN[(floor(i / FINE) + floor(j / FINE)) % 2];
      faces[w[2] < 0 ? 1 : 0].push([q[0][2] + q[2][2], q, hex([c[0] * k + 255 * shine, c[1] * k + 240 * shine, c[2] * k + 225 * shine])]);
    }
  }
  return faces.map((f) => { f.sort((x, y) => x[0] - y[0]); return hand.faces ? `<faces n="${hand.faces.push(f) - 1}"/>` : `<g stroke-width="0.12">${f.map(([, q, c]) => `<path d="M${q.map(at2).join('L')}Z" fill="${c}" stroke="${c}"/>`).join('')}</g>`; });
}
/** The board's lines, in front and behind. */
let WHOLE = null;                                  // the lines once they are all there, with their points and normals
function grid(P, swept) {
  const d = ['', ''], all = [], put = (pts) => all.push(pts);
  if (swept < 1 || !WHOLE) {
    for (let j = 0; j < M / 2; j++) if (j / (M / 2) <= swept) for (const o of [0, PI]) put(Array.from({length: 41}, (_, i) => [mix(0.1, PI - 0.1, i / 40), PI / 2 + o + 2 * PI * j / M]));
    for (let i = 1; i < N; i++) for (const o of [0, PI]) put(Array.from({length: 41}, (_, k) => [PI * i / N, PI / 2 + o + PI * swept * k / 40]));
    if (swept === 1) WHOLE = all.map((pts) => pts.map(([th, ph]) => [th, ph, point(th, ph), normal(th, ph)]));
  }
  for (const pts of swept < 1 ? all : WHOLE) lines(P, pts).forEach((x, i) => { d[i] += x; });
  return d;
}
/** The stem and a leaf on it, as far as they are drawn. */
function stem(P, u = 1, w = 1.1) {
  const base = profile(1e-3)[1], s = Array.from({length: 13}, (_, i) => { const v = i / 12; return P.put([0.1 * v * v, 0, base + 0.6 * v]); });
  const leaf = Array.from({length: 33}, (_, i) => { const v = i / 32, k = v < 0.5 ? 2 * v : 2 - 2 * v, side = v < 0.5 ? 1 : -1; return P.put([0.05 + 0.5 * k, side * 0.02, base + 0.4 + 0.3 * k + side * 0.13 * sin(PI * k)]); });
  return line(part(s, u * 2), '#a9794f', w) + (u >= 1 ? shape(leaf, LEAF, 'opacity="0.3"') : '') + line(part(leaf, u * 1.4 - 0.4), LEAF, w * 0.7);
}
// ---------------------------------------------------------------- the ants
/** The ground under p, on the apple, but not over a mouth: a foot stops at the rim. */
function footing(p) {
  for (const [th, ph] of [[NEAR, 0], [FAR, PI]]) { const c = point(th, ph), v = add(p, c, -1), l = hypot(...v); if (l < HOLE + 0.012) p = add(c, v, (HOLE + 0.012) / (l || 1)); }
  return point(...onto(p));
}
const PIVOT = 0.15;                               // turning on the spot counts as walking so far
/** What each ant does from its start to its end, by the way q that it has walked: where it is (p), the way up (n) and ahead (f), as `at`, and the place of a foot that
    stands a ahead of it and b to its right, as `foot`. `stops`: where it stands still. [the one through, the one round] */
function walks() {
  const frame = (g) => { const n = normal(g.th, g.ph); return {p: point(g.th, g.ph), n, f: heading(g)}; };
  const beside = ({p, n, f}, a, b) => footing(add(add(p, f, a), cross(f, n), b));
  const way = (q) => q < LAST ? frame(on(PATH, q, -1)) : through(q - LAST);
  const soft = (q) => {                           // over an edge a body tips little by little: it takes the mean of the way just before it and just behind it
    const near = Array.from({length: 13}, (_, i) => way(q + 0.07 * (i / 6 - 1))), mean = (k) => near.reduce((a, b) => add(a, b[k], 1 / 13), [0, 0, 0]), f = unit(add(near[12].p, near[0].p, -1)), n = mean('n');
    return {p: mean('p'), n: unit(add(n, f, -dot(n, f))), f};
  };
  const one = {
    stops: [0, LAST, LAST + EACH],
    at: (q) => q < LAST - 0.1 ? way(q) : soft(q),
    foot: (q, a, b) => {
      if (q <= LAST) return beside(one.at(q), a, b);
      const c = through(max(0, q - LAST + a)), side = cross(c.f, c.n);
      if (c.g) return footing(add(c.p, side, b));
      const l = c.l, {at, n} = tunnelAt(l), v = add(c.p, at, -1), x = atan2(v[0], dot(v, n)), to = add(n.map((k) => -k * sin(x)), [1, 0, 0], cos(x));
      return wall(l, x + b * dot(side, to) / bore(l)).p;                              // on the wall, b along its curve
    },
  };
  const other = {
    stops: [0, LAST, LAST + PIVOT, LAST + PIVOT + EACH],
    at: (q) => { if (q > LAST + PIVOT) return frame(on(ROUND, q - LAST - PIVOT)); const g = on(PATH, min(q, LAST)); return frame({...g, psi: mix(g.psi, ROUND[0][2], clamp((q - LAST) / PIVOT))}); },
    foot: (q, a, b) => beside(other.at(q), a, b),
  };
  return [one, other];
}
const STRIDE = 0.95 * SIZE, DUTY = 0.62;           // how far an ant goes while each leg steps once; and the share of that time for which a foot stands
/** Counts steps along a walk, in cycles of its legs, so that all six feet stand whenever the ant does: `cycle` of the way walked, and back, `way`. */
function gait(stops) {
  const c = [(DUTY - 0.5) / 2]; for (let i = 1; i < stops.length; i++) c.push(c[i - 1] + max(1, Math.round(2 * (stops[i] - stops[i - 1]) / STRIDE)) / 2);
  const go = (x, y) => (v) => { let i = 1; while (i < x.length - 1 && v > x[i]) i++; return mix(y[i - 1], y[i], clamp((v - x[i - 1]) / (x[i] - x[i - 1]))); };
  return {cycle: go(stops, c), way: go(c, stops)};
}
// Where the parts of a body are, in lengths of the ant: ahead, up, and their three half axes, ahead, aside and up.
const BODY = [[-0.47, 0.2, 0.3, 0.2, 0.18], [-0.14, 0.17, 0.08, 0.06, 0.07], [0.05, 0.19, 0.19, 0.105, 0.11], [0.34, 0.2, 0.165, 0.15, 0.12]];
const LEGS = [[0.13, 0.46, 0.36], [0.04, 0, 0.54], [-0.05, -0.46, 0.42]];      // the hip's place, and how far ahead and aside its foot stands
const COATS = [['#7a3f0a', '#b8720f', '#e5a51e', '#ffd83d', '#ffee9c'], ['#123c5c', '#1f6d92', '#3a9dbd', '#58c4dd', '#b9efff']], LIT = [-0.05, 0.35, 0.66, 0.9];    // from the shade to the light; and how squarely the light falls where each begins
const RINGS = LIT.map((c) => { const u = unit(cross(LIGHT, [0, 0, 1])), v = cross(LIGHT, u), k = sqrt(1 - c * c); return Array.from({length: 22}, (_, i) => { const a = 2 * PI * i / 22, w = add(add(LIGHT.map((x) => c * x), u, k * cos(a)), v, k * sin(a)); if (w[2] >= 0) return w; const l = hypot(w[0], w[1]) || 1; return [w[0] / l, w[1] / l, 0]; }); });
const LIMB = Array.from({length: 22}, (_, i) => [cos(2 * PI * i / 22), sin(2 * PI * i / 22), 0]);
/** The six feet after the way q of a walk: the three even legs step together, and the three odd ones. A foot stands where the ant's body will be over it
    halfway through its stand, and then swings to its next place. `up`: whether it swings. */
function feet(walk, q, size) {
  const {cycle, way} = walk.gait, now = cycle(q);
  return LEGS.flatMap(([hip, ahead, aside], k) => [-1, 1].map((b) => {
    const turn = ((k + (b > 0)) % 2) / 2, m = floor(now + turn), u = now + turn - m, stand = (m) => walk.foot(way(m - turn + DUTY / 2), ahead * size, b * aside * size), at = stand(m);
    if (u <= DUTY) return {hip, b, at, up: false};
    const v = smooth((u - DUTY) / (1 - DUTY));
    return {hip, b, at: add(add(at, add(stand(m + 1), at, -1), v), walk.at(q).n, 0.17 * size * sin(PI * v)), up: true};
  }));
}
/** An ant in the round, after the way q of its walk: four rounded parts, lit as the apple is, six legs with a knee each, whose feet stay where they stand
    while the body goes over them, and two feelers. `size`: its length. `t` only stirs the feelers. */
function ant(P, walk, q, size, i, t) {
  const {p, n, f} = walk.at(q), side = cross(f, n), bob = 0.012 * cos(4 * PI * walk.gait.cycle(q)), w = size / SIZE;
  const X = (a, b, h) => add(add(add(p, f, a * size), side, b * size), n, h * size), Q = (x) => P.put(x), [shade, , , bright, light] = COATS[i], parts = [];
  for (const {hip, b, at: foot} of feet(walk, q, size)) {
    const h = X(hip, 0.075 * b, 0.17 + bob), d = add(foot, h, -1), l = min(hypot(...d), 0.84 * size), e = unit(d), up = add(add(n, side, 0.35 * b), e, -dot(add(n, side, 0.35 * b), e)), A = 0.36 * size, B = 0.49 * size;
    const x = (l * l + A * A - B * B) / 2 / l, knee = add(add(h, e, x), unit(up), sqrt(max(0, A * A - x * x)));      // two bones, bent upwards
    parts.push([Q(knee)[2] * 0.6 + Q(foot)[2] * 0.4, [[h, knee, 0.62], [knee, foot, 0.42]].map(([a, b, k]) => [[Q(a), Q(b)], k])]);
  }
  for (const b of [-1, 1]) { const s = 0.05 * sin(5 * t + 2 * b), a = X(0.44, 0.06 * b, 0.27), e = X(0.6, (0.17 + s) * b, 0.4 + s); parts.push([Q(e)[2], [[[Q(a), Q(e)], 0.4], [[Q(e), Q(X(0.86, (0.2 + 1.6 * s) * b, 0.27 - 1.2 * s))], 0.34]]]); }
  // each rounded part: its outline, and the lines on it where the light falls equally, from the normal that they have there
  const F = P.turn(f), S = P.turn(side), U = P.turn(n), k = P.size * size;
  for (const [a, h, x, y, z] of BODY) {
    const c = Q(X(a, 0, h + bob)), M = [F.map((v) => v * x), S.map((v) => v * y), U.map((v) => v * z)], on = (w) => { const g = M.map((m) => dot(m, w)), l = hypot(...g); return [c[0] + k * (M[0][0] * g[0] + M[1][0] * g[1] + M[2][0] * g[2]) / l, c[1] - k * (M[0][1] * g[0] + M[1][1] * g[1] + M[2][1] * g[2]) / l]; };
    const eyes = a > 0.3 ? [-1, 1].map((b) => X(a + 0.08, 0.115 * b, h + bob + 0.045)).filter((e, m) => dot(add(e, X(a, 0, h + bob), -1), P.eye) > 0.02 * size).map((e) => disc(Q(e), 0.036 * k, GROUND)).join('') : '';
    parts.push([c[2] + 0.04 * size, null, LIMB.map(on), RINGS.map((r) => r.map(on)), eyes]);
  }
  parts.sort((a, b) => a[0] - b[0]);
  const shadow = shape(LIMB.map(([x, y]) => Q(X(-0.08 + 0.55 * x, 0.24 * y, 0.01))), GROUND, 'opacity="0.35"');
  return shadow + parts.map(([, bones, rim, rings, eyes]) => bones
    ? line([bones[0][0][0], ...bones.map((b) => b[0][1])], GROUND, 1.05 * w * k / 11) + bones.map(([b, v]) => line(b, bright, v * w * k / 11)).join('')
    : shape(rim, shade, `stroke="${GROUND}" stroke-width="${n2(0.4 * k / 11)}"`) + rings.map((r, m) => shape(r, COATS[i][m + 1])).join('') + eyes).join('');
}

// ---------------------------------------------------------------- the head and the falling apple
const HANG = [80, 15], SMALL = 6.2, HEAD = [80, 66], LAND = 46.6 - SMALL * 0.86;
const G = 2 * (LAND - HANG[1]) / (T.bonk - T.drop) ** 2, RISE = 4, UP = sqrt(2 * G * RISE);
/** The height of the small apple's middle, down the picture. */
function applePlace(t) {
  if (t < T.drop) return HANG[1];
  if (t < T.bonk) return HANG[1] + G * (t - T.drop) ** 2 / 2;
  let s = t - T.bonk, v = UP;                       // each bounce leaves with 0.4 of the speed that it came with, until it lies still
  while (v > 0.02 * UP && s > 2 * v / G) { s -= 2 * v / G; v *= 0.4; }
  return v > 0.02 * UP ? LAND - v * s + G * s * s / 2 : LAND;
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
  for (let i = 0; i < 4; i++) { const tau = T.drop + (T.bonk - T.drop) * i / 4; if (t > tau + 0.05) s += line(outline(x, applePlace(tau), r), RED, 0.35, `opacity="${n2(0.55 * (1 - ramp(t, T.bonk + 1.4, T.slow)))}"`); }   // where it was, at equal times
  const flat = t > T.bonk ? 1 - 0.2 * exp(-(t - T.bonk) * 18) * cos((t - T.bonk) * 40) : 1;
  s += `<g transform="translate(${x} ${n2(y)}) scale(${n2(1 / sqrt(flat))} ${n2(flat)}) translate(${-x} ${n2(-y)})">${shape(outline(x, y, r), RED, `opacity="${n2(0.18 * ramp(u, 0.7, 1))}"`)}${line(part(outline(x, y, r), smooth(clamp(u * 1.2))), RED, 0.8)}${u > 0.5 ? stem(pose(0, 0, r, x, y), smooth(2 * u - 1), 0.6) : ''}</g>`;
  return s + flash([x, LAND + r * 0.8], ramp(t, T.bonk, T.bonk + 0.45), 9, GOLD, 14);
}

// ---------------------------------------------------------------- the big apple
const C = [80, 47], R = 34, SIDE = [80, 57, 30], LAST_PLACE = [42, 47, 27];            // its middle and radius on the picture: alone, under a formula, beside the name
function view(t) {
  // side on for the sweep, then up to see the dimple, then half round and down, with the ant that goes that way; and it never stands quite still
  const tilt = mix(0.42 * ease(t, T.sweep, T.swept), 0.78, ease(t, T.walk, T.meet));
  const yaw = 0.2 * ease(t, T.sweep, T.swept) - 0.22 * ease(t, T.walk, T.meet) - 1.7 * ease(t, T.go - 0.2, T.go + 3.2) - 0.75 * ease(t, T.go + 1.9, T.again) - 0.3 * ease(t, T.aside, T.aside + 1.6);
  const side = ease(t, T.side, T.side + 1), last = ease(t, T.aside, T.aside + 1.4), [x, y, r] = [0, 1, 2].map((i) => mix(mix([...C, R][i], SIDE[i], side), LAST_PLACE[i], last));
  const by = ease(t, T.sweep, T.swept);            // a hand can turn it once it has a shape to turn
  return pose(yaw + by * hand.yaw, clamp(mix(tilt, 0.1, ease(t, T.go + 1.4, T.again)) + by * hand.tilt, -1.5, 1.5), r, x, y);
}
function closeUp(t) {
  const P = view(t), k0 = P.size / R, swept = ease(t, T.sweep, T.swept), thin = ease(t, T.open + 0.3, T.open + 1.3), cut = ease(t, T.cut, T.open), open = ease(t, T.open, T.open + 0.5);
  const near = [], far = [], holes = [];          // what lies on the surface, in front and behind, and where it is open
  const isNear = (th, ph) => front(P, point(th, ph), normal(th, ph), th), faces = (th, ph) => dot(normal(th, ph), P.eye) > 0;
  const drawn = (pts, color, w, more = '', dim = 0.35) => lines(P, pts).forEach((d, i) => { if (d) (i ? far : near).push(`<path d="${d}" fill="none" stroke="${color}" stroke-width="${n2(w)}" stroke-linecap="round" stroke-linejoin="round" opacity="${i ? dim : 1}" ${more}/>`); });
  const walker = (i, q) => { const {p} = WALKS[i].at(q), seen = isNear(...onto(p)); (seen ? near : far).push(group(seen ? 1 : 0.5, ant(P, WALKS[i], q, size, i, t))); };
  const trail = (path, a, b, side, i) => { if (b - a < 0.02) return; const pts = Array.from({length: 90}, (_, k) => { const g = on(path, mix(a, b, k / 89), side); return [g.th, g.ph]; }); drawn(pts, HUES[i], 2.6 * k0, 'stroke-opacity="0.16"', 0.3); drawn(pts, HUES[i], 0.95 * k0); };
  // side by side and parallel, they walk to the rim of the hole to come
  const w = ramp(t, T.walk, T.meet), L = LAST * mix(w, smooth(w), 0.5), u = ramp(t, T.go, T.again), gone = EACH * mix(u, smooth(u), 0.4);
  if (t > T.arrows) for (const [side, i] of ANTS) {
    trail(PATH, 0, L, side, i);
    if (t < T.walk + 0.7) { const g = on(PATH, 0, side), p = add(point(g.th, g.ph), heading(g), 0.16); near.push(group(1 - ramp(t, T.walk + 0.25, T.walk + 0.7), arrow(P.put(p), P.put(add(p, heading(g), 0.42 * ease(t, T.arrows, T.arrows + 0.7))), HUES[i]))); }
  }
  if (t > T.arrows + 0.1 && t < T.meet) { const g = on(PATH, L, 1), k = ease(t, T.arrows + 0.2, T.arrows + 1); drawn(Array.from({length: 25}, (_, i) => [g.th, g.ph * k * (i / 12 - 1)]), INK, 0.55, 'stroke-dasharray="1.3 1.1"'); }   // the gap between them
  const size = SIZE * ease(t, T.arrows - 0.05, T.arrows + 0.3);
  if (t > T.arrows - 0.05 && t <= T.go) walker(0, L);
  near.push(flash(P.put(point(MEET, 0)), ramp(t, T.meet - 0.03, T.meet + 0.5), 7, INK));
  // the other goes round the outside
  if (t > T.go) trail(ROUND, 0, gone, 1, 1);
  if (t > T.arrows - 0.05) walker(1, L + PIVOT * ease(t, T.go - 0.8, T.go) + gone);
  // the circle that they cut, the disc that lifts off, the hole; and the far mouth, just before the first ant is there
  const ring = (th, ph, r, lift = 0) => Array.from({length: 49}, (_, k) => { const a = 2 * PI * k / 48; return P.put(add(point(...onto(add(add(point(th, ph), along(th, ph), r * cos(a)), across(th, ph), r * sin(a)))), normal(th, ph), lift)); });
  let rims = '', inside = '';
  const hole = (th, ph, cut, open) => {
    if (cut <= 0) return;
    if (open > 0) holes.push([faces(th, ph) ? 0 : 1, ring(th, ph, HOLE)]);
    rims += line(part(ring(th, ph, HOLE), cut), INK, 0.8 * k0, faces(th, ph) ? '' : 'opacity="0.45"');
    if (ph === 0 && open > 0 && open < 1) near.push(group(1 - open, shape(ring(th, ph, HOLE * (1 - 0.2 * open), 0.55 * open), RED, `stroke="${INK}" stroke-width="0.6"`)));
  };
  hole(NEAR, 0, cut, open);
  const all = TUNNEL.length, l = gone < THROUGH.dip ? gone - THROUGH.dip : through(gone).l;     // the first ant's place along the tunnel
  hole(FAR, PI, ramp(l, all - 0.75, all - 0.4), ramp(l, all - 0.4, all - 0.12));
  // the tunnel, as far as it has grown ahead of the first ant
  const grown = clamp(mix(0.3, l + 0.35, ramp(gone, 0, 0.3)), 0, all - 0.03) * ease(t, T.open + 0.2, T.open + 1.3);
  if (grown > 0.01) {
    const K = 20, rows = max(1, Math.round(grown / all * 40)), put = (l, a) => P.put(wall(l, a).p), tiles = [];
    const rings = Array.from({length: rows + 1}, (_, i) => Array.from({length: K + 1}, (_, k) => put(grown * i / rows, 2 * PI * k / K)));
    for (let i = 0; i < rows; i++) for (let k = 0; k < K; k++) {
      const l = grown * i / rows, m = grown * (i + 1) / rows, a = 2 * PI * k / K, b = a + 2 * PI / K, {n} = tunnelAt((l + m) / 2), o = P.turn(add(n.map((x) => x * cos((a + b) / 2)), [1, 0, 0], sin((a + b) / 2)));
      tiles.push([o[2], [rings[i][k], rings[i][k + 1], rings[i + 1][k + 1], rings[i + 1][k]], hex(TUBE[(floor(i / 2) + floor(k / 2)) % 2].map((x) => x * (0.55 + 0.5 * max(0, dot(o, LIGHT)))))]);
    }
    const half = (keep) => tiles.filter((f) => (f[0] > 0) === keep).sort((a, b) => a[1][0][2] - b[1][0][2]).map(([, q, c]) => `<path d="M${q.map(at2).join('L')}Z" fill="${c}"/>`).join('');
    const hoops = Array.from({length: 21}, (_, i) => (all - 0.03) * i / 20).filter((l) => l <= grown + 1e-9).map((l) => line(Array.from({length: 25}, (_, k) => put(l, 2 * PI * k / 24)), '#c9f2ff', 0.28 * k0)).join('');
    let run = '';
    if (t > T.go) {
      // the first ant and its trail: on the ground at both ends, on the tunnel's wall between
      const pts = Array.from({length: 120}, (_, k) => through(gone * k / 119)), first = pts.findIndex((q) => !q.g), last = pts.findLastIndex((q) => !q.g);
      if (first >= 0) run += line(pts.slice(max(0, first - 1), last + 2).map((q) => P.put(q.p)), GOLD, 0.7 * k0, 'opacity="0.9"');
      for (const q of [pts.slice(0, first < 0 ? 120 : first + 1), first < 0 ? [] : pts.slice(last)]) if (q.length > 1) (dot(q[q.length >> 1].n, P.eye) > 0 ? near : far).push(line(q.map((v) => P.put(v.p)), GOLD, 0.95 * k0));
      if (gone < THROUGH.dip + 0.05 || gone > THROUGH.rise - 0.05) walker(0, LAST + gone); else run += ant(P, WALKS[0], LAST + gone, size, 0, t);
    }
    inside = group(0.8, half(false)) + group(0.7, hoops) + run + group(0.28, half(true));
  }
  if (t > T.again - 0.05) { const g = on(ROUND, EACH + SIZE / 2); near.push(flash(P.put(point(g.th, g.ph)), ramp(t, T.again - 0.05, T.again + 0.55), 10 * k0, GOLD, 14)); }
  // put together, from the back to the front
  const [fore, back] = swept > 0 ? surface(P, swept, 1 - 0.6 * thin) : ['', ''], [gf, gb] = swept > 0 ? grid(P, swept) : ['', ''];
  const mask = (i, s) => { const h = holes.filter(([k]) => k === i); return h.length && s ? `<mask id="hole${i}" maskUnits="userSpaceOnUse" x="0" y="0" width="160" height="90"><rect width="160" height="90" fill="#fff"/>${h.map(([, p]) => shape(p, '#000')).join('')}</mask><g mask="url(#hole${i})">${s}</g>` : s; };
  const stalk = stem(P, 1, 1.3 * k0), under = P.eye[2] < 0;                  // seen from below, the stem is behind the apple
  const net = (d, o) => d && `<path d="${d}" fill="none" stroke="#ffe9df" stroke-width="0.26" opacity="${n2(o)}"/>`;
  return (swept < 0.5 ? shape(outline(...C, R), RED, `opacity="${n2(0.18 * (1 - 2 * swept))}"`) : '') + mask(1, group(mix(0.5, 0.22, thin), back) + net(gb, 0.22)) + far.join('') + inside + (under ? stalk : '') + mask(0, group(mix(0.82, 0.2, thin), fore) + net(gf, 0.5))
    + group(1 - ramp(swept, 0.75, 1), line(outline(...C, R), RED, 1.2)) + (under ? '' : stalk) + rims + near.join('');
}

// ---------------------------------------------------------------- formulas and the name, in LaTeX's own letters, which draw themselves and fill
// Outlines in thousandths of an em, y down from the first baseline.
// LETTERS, from letters.py
const LETTERS = {
  g: [
    [GOLD, 'M471 -378C472 -383 474 -389 474 -395C474 -412 463 -422 445 -422C436 -422 408 -416 405 -380C386 -416 351 -442 311 -442C198 -442 74 -303 74 -158C74 -60 133 0 205 0C265 0 312 -47 322 -58L323 -56C303 31 290 74 290 75C285 85 253 183 146 183C127 183 94 182 66 173C96 165 107 138 107 121C107 105 96 86 69 86C47 86 16 104 16 144C16 185 52 205 147 205C273 205 345 127 361 67ZM342 -129C336 -102 312 -77 290 -58C270 -41 238 -22 209 -22C158 -22 144 -74 144 -114C144 -162 173 -281 201 -331C227 -380 270 -420 312 -420C378 -420 392 -339 392 -334C392 -329 391 -323 389 -320Z'],
    [INK, 'M1478 -328C1493 -328 1512 -328 1512 -347C1512 -367 1493 -367 1479 -367L880 -367C866 -367 847 -367 847 -347C847 -328 866 -328 880 -328ZM1479 -133C1493 -133 1512 -133 1512 -154C1512 -173 1493 -173 1478 -173L880 -173C866 -173 847 -173 847 -154C847 -133 866 -133 880 -133Z'],
    [INK, 'M2213 -318L2213 -285C2213 -52 2110 -6 2052 -6C2035 -6 1980 -8 1953 -42C1997 -42 2005 -71 2005 -88C2005 -119 1981 -133 1959 -133C1944 -133 1914 -125 1914 -86C1914 -19 1967 22 2052 22C2182 22 2304 -114 2304 -329C2304 -599 2188 -667 2099 -667C2044 -667 1995 -648 1953 -604C1911 -558 1889 -516 1889 -441C1889 -317 1977 -218 2088 -218C2149 -218 2190 -260 2213 -318ZM2090 -242C2074 -242 2027 -242 1997 -304C1978 -342 1978 -391 1978 -441C1978 -494 1978 -541 2000 -579C2027 -629 2064 -641 2099 -641C2146 -641 2179 -607 2196 -563C2207 -530 2212 -467 2212 -422C2212 -339 2177 -242 2090 -242Z'],
    [INK, 'M2538 -53C2538 -82 2514 -107 2486 -107C2456 -107 2432 -82 2432 -53C2432 -24 2456 0 2486 0C2514 0 2538 -24 2538 -53Z'],
    [INK, 'M2787 -458C2742 -488 2737 -521 2737 -538C2737 -599 2803 -641 2873 -641C2946 -641 3010 -590 3010 -518C3010 -460 2971 -412 2911 -378ZM2933 -362C3005 -400 3054 -452 3054 -518C3054 -610 2966 -667 2875 -667C2775 -667 2693 -593 2693 -499C2693 -481 2695 -436 2737 -389C2748 -378 2786 -353 2811 -336C2753 -306 2666 -251 2666 -151C2666 -45 2768 22 2873 22C2986 22 3082 -61 3082 -168C3082 -204 3071 -249 3032 -292C3013 -312 2997 -322 2933 -362ZM2833 -320L2956 -242C2985 -223 3032 -193 3032 -132C3032 -58 2956 -6 2875 -6C2789 -6 2717 -67 2717 -151C2717 -209 2748 -273 2833 -320Z'],
    [INK, 'M3401 -343L3401 -75C3401 -31 3390 -31 3322 -31L3322 0C3358 -2 3409 -3 3437 -3C3462 -3 3514 -2 3548 0L3548 -31C3481 -31 3470 -31 3470 -75L3470 -260C3470 -364 3542 -420 3605 -420C3669 -420 3680 -367 3680 -309L3680 -75C3680 -31 3669 -31 3602 -31L3602 0C3636 -2 3688 -3 3714 -3C3740 -3 3793 -2 3826 0L3826 -31C3760 -31 3749 -31 3749 -75L3749 -260C3749 -364 3820 -420 3884 -420C3947 -420 3958 -367 3958 -309L3958 -75C3958 -31 3947 -31 3879 -31L3879 0C3914 -2 3965 -3 3992 -3C4019 -3 4070 -2 4105 0L4105 -31C4053 -31 4028 -31 4027 -61L4027 -253C4027 -339 4027 -369 3995 -405C3981 -422 3948 -442 3890 -442C3807 -442 3762 -383 3746 -343C3732 -431 3658 -442 3613 -442C3539 -442 3492 -400 3464 -337L3464 -442L3322 -431L3322 -400C3393 -400 3401 -394 3401 -343Z'],
    [INK, 'M4563 -712C4568 -726 4568 -729 4568 -731C4568 -742 4560 -751 4549 -751C4541 -751 4535 -748 4532 -742L4184 212C4179 226 4179 229 4179 231C4179 242 4188 251 4199 251C4212 251 4215 243 4221 226Z'],
    [INK, 'M4833 -194C4855 -190 4936 -174 4936 -102C4936 -52 4902 -11 4823 -11C4738 -11 4702 -67 4684 -154C4680 -166 4680 -169 4669 -169C4657 -169 4657 -163 4657 -146L4657 -13C4657 5 4657 11 4668 11C4673 11 4674 9 4693 -9C4695 -11 4695 -13 4713 -31C4757 9 4803 11 4823 11C4938 11 4985 -56 4985 -129C4985 -180 4955 -212 4942 -223C4909 -256 4870 -263 4828 -271C4771 -282 4706 -295 4706 -353C4706 -389 4731 -430 4817 -430C4927 -430 4933 -339 4935 -309C4935 -300 4944 -300 4945 -300C4960 -300 4960 -304 4960 -323L4960 -425C4960 -441 4960 -449 4949 -449C4944 -449 4941 -449 4928 -436C4925 -433 4916 -423 4911 -420C4873 -449 4833 -449 4817 -449C4695 -449 4657 -381 4657 -325C4657 -290 4673 -262 4699 -240C4732 -215 4760 -209 4833 -194Z'],
    [INK, 'M5371 -490L5348 -490C5346 -474 5338 -434 5329 -427C5324 -423 5271 -423 5260 -423L5131 -423C5205 -487 5230 -507 5271 -540C5323 -581 5371 -625 5371 -691C5371 -775 5298 -827 5208 -827C5122 -827 5062 -766 5062 -702C5062 -667 5092 -663 5100 -663C5116 -663 5136 -675 5136 -700C5136 -713 5131 -738 5095 -738C5117 -786 5164 -802 5197 -802C5268 -802 5304 -747 5304 -691C5304 -630 5260 -583 5238 -557L5070 -390C5062 -383 5062 -382 5062 -363L5351 -363Z'],
  ],
  geodesic: [
    [INK, 'M267 -620C267 -643 247 -670 217 -670C189 -670 167 -648 167 -620C167 -591 189 -569 217 -569C247 -569 267 -596 267 -620ZM460 -620C460 -648 438 -670 410 -670C380 -670 360 -643 360 -620C360 -596 380 -569 410 -569C438 -569 460 -591 460 -620Z'],
    [INK, 'M334 -303C340 -328 364 -420 433 -420C438 -420 463 -420 483 -408C455 -402 436 -378 436 -353C436 -337 447 -318 474 -318C496 -318 527 -336 527 -376C527 -428 469 -442 434 -442C376 -442 342 -389 329 -367C304 -433 251 -442 221 -442C118 -442 60 -314 60 -289C60 -278 71 -278 72 -278C80 -278 83 -281 85 -289C119 -395 185 -420 220 -420C238 -420 273 -411 273 -353C273 -322 256 -256 220 -114C204 -53 168 -11 124 -11C118 -11 96 -11 74 -24C99 -30 121 -50 121 -78C121 -105 99 -113 85 -113C53 -113 30 -88 30 -55C30 -9 78 11 122 11C190 11 226 -60 227 -64C240 -28 276 11 336 11C439 11 496 -118 496 -143C496 -154 488 -154 485 -154C475 -154 474 -149 471 -143C438 -35 370 -11 339 -11C300 -11 284 -42 284 -77C284 -99 289 -121 300 -165Z'],
    [INK, 'M609 -250C606 -241 606 -236 606 -236C606 -220 619 -214 630 -214C656 -214 661 -236 664 -248C666 -252 680 -308 695 -376C717 -361 746 -357 771 -357C830 -357 870 -405 871 -407C885 -358 934 -357 943 -357C968 -357 986 -371 1000 -393C1014 -421 1023 -460 1023 -463C1023 -473 1014 -473 1012 -473C1003 -473 1001 -470 997 -451C989 -416 975 -376 946 -376C928 -376 923 -391 923 -410C923 -421 928 -448 934 -465C939 -484 945 -512 948 -528L965 -590C968 -608 976 -639 976 -642C976 -656 965 -664 954 -664C946 -664 932 -661 924 -648C923 -644 917 -622 913 -608L899 -550L877 -462C873 -445 873 -443 866 -434C844 -402 813 -376 774 -376C716 -376 716 -426 716 -438C716 -455 719 -465 728 -503C735 -534 736 -539 744 -565L753 -604C757 -620 764 -647 764 -648C764 -661 753 -672 739 -672C714 -672 708 -647 706 -639Z'],
    [INK, 'M1739 -231L2018 -231C2033 -231 2051 -231 2051 -251C2051 -270 2033 -270 2018 -270L1739 -270L1739 -550C1739 -565 1739 -583 1719 -583C1699 -583 1699 -565 1699 -550L1699 -270L1419 -270C1405 -270 1386 -270 1386 -251C1386 -231 1405 -231 1419 -231L1699 -231L1699 50C1699 64 1699 83 1719 83C1739 83 1739 64 1739 50Z'],
    [RED, 'M2883 -681L2363 -681L2363 -649L2386 -649C2463 -649 2466 -638 2466 -602L2466 -78C2466 -42 2463 -31 2386 -31L2363 -31L2363 0C2397 -3 2476 -3 2515 -3C2556 -3 2647 -3 2683 0L2683 -31L2650 -31C2556 -31 2556 -44 2556 -78L2556 -610C2556 -643 2557 -649 2604 -649L2708 -649C2850 -649 2871 -590 2887 -455L2912 -455Z'],
    [INK, 'M2993 -368C2990 -358 2990 -354 2990 -354C2990 -338 3002 -332 3013 -332C3040 -332 3044 -354 3048 -366C3049 -369 3063 -426 3079 -493C3101 -479 3129 -474 3154 -474C3214 -474 3253 -523 3255 -525C3269 -476 3317 -474 3327 -474C3352 -474 3369 -488 3383 -510C3397 -539 3407 -578 3407 -581C3407 -590 3397 -590 3396 -590C3386 -590 3385 -587 3380 -568C3372 -534 3358 -493 3330 -493C3311 -493 3306 -509 3306 -528C3306 -539 3311 -565 3317 -583C3322 -601 3328 -630 3331 -645L3349 -708C3352 -725 3360 -757 3360 -760C3360 -774 3349 -782 3338 -782C3330 -782 3316 -779 3308 -766C3306 -761 3300 -739 3297 -725L3283 -667L3261 -579C3256 -562 3256 -561 3250 -551C3228 -520 3197 -493 3157 -493C3099 -493 3099 -543 3099 -556C3099 -573 3102 -583 3112 -620C3118 -652 3120 -656 3128 -683L3137 -722C3140 -738 3148 -764 3148 -766C3148 -779 3137 -790 3123 -790C3098 -790 3091 -764 3090 -757Z'],
    [INK, 'M3338 203C3402 137 3427 43 3427 37C3427 27 3419 27 3416 27C3407 27 3407 29 3402 44C3389 90 3366 134 3336 171C3336 160 3335 113 3333 107C3322 38 3270 -7 3200 -7C3098 -7 2999 88 2999 187C2999 251 3046 308 3126 308C3190 308 3248 280 3288 250C3305 300 3339 308 3361 308C3402 308 3427 275 3427 259C3427 251 3418 251 3415 251C3405 251 3404 255 3402 258C3393 284 3371 289 3363 289C3353 289 3341 289 3338 203ZM3283 226C3214 283 3156 289 3129 289C3082 289 3057 258 3057 211C3057 192 3066 115 3102 66C3135 24 3175 13 3200 13C3255 13 3272 66 3277 110C3281 140 3280 190 3283 226Z'],
    [INK, 'M3917 -94C3917 -156 3864 -191 3803 -191C3707 -191 3636 -83 3619 -12L3509 429C3508 433 3514 438 3519 438C3525 438 3531 437 3533 432L3578 245C3594 278 3627 308 3684 308C3782 308 3892 237 3892 131C3892 88 3873 48 3837 24C3872 2 3917 -37 3917 -94ZM3779 22C3768 26 3764 29 3743 29C3732 29 3715 27 3710 24C3718 21 3737 19 3743 19C3754 19 3770 21 3779 22ZM3872 -106C3872 -70 3853 -15 3811 10C3796 5 3784 1 3745 1C3720 1 3685 2 3685 27C3685 44 3707 48 3742 48C3767 48 3787 43 3809 37C3829 52 3840 80 3840 112C3840 212 3771 289 3687 289C3632 289 3594 256 3594 200C3594 193 3594 186 3596 179L3643 -6C3658 -73 3721 -172 3801 -172C3843 -172 3872 -150 3872 -106Z'],
    [INK, 'M4547 -616C4547 -643 4525 -670 4495 -670C4461 -670 4440 -641 4440 -616C4440 -590 4464 -563 4494 -563C4528 -563 4547 -591 4547 -616Z'],
    [INK, 'M4515 -303C4521 -328 4545 -420 4614 -420C4618 -420 4644 -420 4664 -408C4636 -402 4617 -378 4617 -353C4617 -337 4628 -318 4655 -318C4677 -318 4708 -336 4708 -376C4708 -428 4650 -442 4615 -442C4557 -442 4523 -389 4510 -367C4485 -433 4432 -442 4402 -442C4299 -442 4241 -314 4241 -289C4241 -278 4251 -278 4253 -278C4261 -278 4264 -281 4266 -289C4300 -395 4366 -420 4400 -420C4419 -420 4454 -411 4454 -353C4454 -322 4437 -256 4400 -114C4385 -53 4349 -11 4305 -11C4299 -11 4277 -11 4255 -24C4280 -30 4302 -50 4302 -78C4302 -105 4280 -113 4266 -113C4234 -113 4211 -88 4211 -55C4211 -9 4259 11 4303 11C4371 11 4407 -60 4408 -64C4421 -28 4457 11 4517 11C4620 11 4677 -118 4677 -143C4677 -154 4669 -154 4666 -154C4656 -154 4655 -149 4651 -143C4618 -35 4551 -11 4520 -11C4480 -11 4465 -42 4465 -77C4465 -99 4469 -121 4480 -165Z'],
    [INK, 'M5135 -462C5199 -528 5225 -622 5225 -628C5225 -637 5217 -637 5214 -637C5204 -637 5204 -636 5199 -620C5187 -575 5163 -531 5134 -493C5134 -504 5132 -551 5130 -557C5119 -626 5068 -672 4997 -672C4895 -672 4796 -576 4796 -477C4796 -413 4843 -357 4923 -357C4988 -357 5046 -385 5085 -415C5102 -365 5137 -357 5159 -357C5199 -357 5225 -390 5225 -405C5225 -413 5215 -413 5212 -413C5203 -413 5201 -410 5199 -407C5190 -380 5168 -376 5160 -376C5151 -376 5138 -376 5135 -462ZM5080 -438C5011 -382 4953 -376 4927 -376C4879 -376 4854 -407 4854 -454C4854 -473 4864 -550 4900 -598C4933 -641 4972 -652 4997 -652C5052 -652 5069 -598 5074 -554C5079 -524 5077 -474 5080 -438Z'],
    [INK, 'M5688 -616C5688 -643 5666 -670 5637 -670C5602 -670 5582 -641 5582 -616C5582 -590 5605 -563 5635 -563C5670 -563 5688 -591 5688 -616Z'],
    [INK, 'M5656 -303C5663 -328 5686 -420 5755 -420C5760 -420 5785 -420 5805 -408C5777 -402 5758 -378 5758 -353C5758 -337 5769 -318 5796 -318C5818 -318 5849 -336 5849 -376C5849 -428 5791 -442 5757 -442C5699 -442 5664 -389 5652 -367C5627 -433 5573 -442 5544 -442C5440 -442 5382 -314 5382 -289C5382 -278 5393 -278 5395 -278C5402 -278 5406 -281 5407 -289C5442 -395 5507 -420 5542 -420C5561 -420 5595 -411 5595 -353C5595 -322 5578 -256 5542 -114C5526 -53 5490 -11 5446 -11C5440 -11 5418 -11 5396 -24C5421 -30 5443 -50 5443 -78C5443 -105 5421 -113 5407 -113C5376 -113 5352 -88 5352 -55C5352 -9 5401 11 5445 11C5512 11 5548 -60 5550 -64C5562 -28 5598 11 5658 11C5762 11 5818 -118 5818 -143C5818 -154 5810 -154 5807 -154C5798 -154 5796 -149 5793 -143C5760 -35 5693 -11 5661 -11C5622 -11 5606 -42 5606 -77C5606 -99 5611 -121 5622 -165Z'],
    [INK, 'M6336 -758C6336 -821 6283 -855 6222 -855C6126 -855 6055 -747 6038 -677L5928 -236C5927 -231 5933 -227 5938 -227C5944 -227 5950 -228 5952 -233L5997 -419C6013 -386 6046 -357 6103 -357C6201 -357 6311 -427 6311 -534C6311 -576 6292 -617 6256 -641C6291 -663 6336 -702 6336 -758ZM6198 -642C6187 -639 6182 -636 6162 -636C6151 -636 6134 -637 6129 -641C6137 -644 6156 -645 6162 -645C6173 -645 6189 -644 6198 -642ZM6291 -771C6291 -735 6272 -680 6230 -655C6215 -659 6203 -664 6164 -664C6139 -664 6104 -663 6104 -637C6104 -620 6126 -617 6161 -617C6186 -617 6206 -622 6228 -628C6248 -612 6259 -584 6259 -553C6259 -452 6190 -376 6106 -376C6051 -376 6013 -408 6013 -465C6013 -471 6013 -479 6015 -485L6062 -670C6077 -738 6140 -837 6220 -837C6262 -837 6291 -815 6291 -771Z'],
    [INK, 'M7398 -328C7414 -328 7433 -328 7433 -347C7433 -367 7414 -367 7400 -367L6800 -367C6786 -367 6768 -367 6768 -347C6768 -328 6786 -328 6800 -328ZM7400 -133C7414 -133 7433 -133 7433 -154C7433 -173 7414 -173 7398 -173L6800 -173C6786 -173 6768 -173 6768 -154C6768 -133 6786 -133 6800 -133Z'],
    [INK, 'M8226 -320C8226 -400 8222 -480 8187 -554C8142 -651 8059 -667 8018 -667C7957 -667 7884 -640 7842 -547C7811 -478 7806 -400 7806 -320C7806 -245 7809 -155 7852 -78C7894 2 7968 22 8016 22C8070 22 8146 2 8190 -94C8222 -163 8226 -242 8226 -320ZM8016 0C7977 0 7917 -25 7900 -121C7889 -180 7889 -273 7889 -332C7889 -397 7889 -463 7897 -516C7916 -635 7991 -645 8016 -645C8049 -645 8115 -626 8134 -527C8145 -471 8145 -395 8145 -332C8145 -257 8145 -190 8134 -125C8118 -30 8062 0 8016 0Z'],
  ],
  metric: [
    [INK, 'M516 -684C516 -684 516 -695 503 -695C488 -695 394 -685 376 -684C369 -682 362 -678 362 -665C362 -652 372 -652 386 -652C434 -652 436 -646 436 -635L433 -615L373 -378C354 -416 326 -442 281 -442C165 -442 41 -295 41 -149C41 -55 96 11 173 11C193 11 243 6 303 -64C311 -22 347 11 394 11C430 11 452 -13 469 -44C485 -80 499 -141 499 -143C499 -154 489 -154 486 -154C477 -154 475 -149 472 -135C455 -71 438 -11 397 -11C369 -11 367 -38 367 -56C367 -82 369 -88 372 -105ZM309 -119C303 -100 303 -99 289 -82C245 -27 204 -11 176 -11C125 -11 111 -66 111 -105C111 -155 143 -278 166 -325C198 -383 242 -420 282 -420C347 -420 361 -339 361 -332C361 -326 359 -320 358 -315Z'],
    [INK, 'M911 -375C884 -373 864 -351 864 -329C864 -315 873 -300 895 -300C917 -300 941 -317 941 -356C941 -402 898 -442 822 -442C690 -442 652 -340 652 -296C652 -218 726 -204 756 -198C808 -187 859 -176 859 -121C859 -96 837 -11 717 -11C702 -11 626 -11 602 -64C641 -60 666 -89 666 -118C666 -140 649 -152 629 -152C602 -152 572 -132 572 -86C572 -30 630 11 715 11C878 11 917 -110 917 -155C917 -191 898 -216 886 -227C859 -256 829 -262 786 -270C749 -278 710 -285 710 -331C710 -359 734 -420 822 -420C847 -420 897 -412 911 -375Z'],
    [INK, 'M1342 -490L1319 -490C1317 -474 1309 -434 1300 -427C1295 -423 1242 -423 1231 -423L1102 -423C1176 -487 1201 -507 1242 -540C1294 -581 1342 -625 1342 -691C1342 -775 1268 -827 1179 -827C1093 -827 1033 -766 1033 -702C1033 -667 1063 -663 1071 -663C1087 -663 1107 -675 1107 -700C1107 -713 1102 -738 1066 -738C1088 -786 1135 -802 1168 -802C1239 -802 1275 -747 1275 -691C1275 -630 1231 -583 1209 -557L1041 -390C1033 -383 1033 -382 1033 -363L1322 -363Z'],
    [INK, 'M2403 -328C2418 -328 2437 -328 2437 -347C2437 -367 2418 -367 2404 -367L1805 -367C1791 -367 1772 -367 1772 -347C1772 -328 1791 -328 1805 -328ZM2404 -133C2418 -133 2437 -133 2437 -154C2437 -173 2418 -173 2403 -173L1805 -173C1791 -173 1772 -173 1772 -154C1772 -133 1791 -133 1805 -133Z'],
    [INK, 'M3430 -231C3447 -231 3466 -231 3466 -251C3466 -270 3447 -270 3430 -270L2889 -270C2872 -270 2854 -270 2854 -251C2854 -231 2872 -231 2889 -231Z'],
    [INK, 'M3946 -380C3929 -380 3916 -380 3902 -367C3885 -351 3883 -334 3883 -328C3883 -303 3902 -292 3921 -292C3949 -292 3976 -317 3976 -356C3976 -405 3929 -442 3858 -442C3723 -442 3590 -300 3590 -158C3590 -67 3648 11 3753 11C3896 11 3979 -96 3979 -107C3979 -113 3974 -121 3968 -121C3961 -121 3960 -118 3954 -110C3875 -11 3765 -11 3754 -11C3692 -11 3663 -60 3663 -121C3663 -162 3684 -259 3718 -320C3750 -378 3805 -420 3859 -420C3892 -420 3932 -408 3946 -380Z'],
    [INK, 'M4335 -490L4311 -490C4310 -474 4302 -434 4292 -427C4288 -423 4234 -423 4223 -423L4095 -423C4168 -487 4194 -507 4234 -540C4286 -581 4335 -625 4335 -691C4335 -775 4261 -827 4172 -827C4085 -827 4026 -766 4026 -702C4026 -667 4055 -663 4063 -663C4079 -663 4099 -675 4099 -700C4099 -713 4095 -738 4059 -738C4081 -786 4128 -802 4161 -802C4231 -802 4267 -747 4267 -691C4267 -630 4223 -583 4201 -557L4034 -390C4026 -383 4026 -382 4026 -363L4314 -363Z'],
    [INK, 'M5113 -684C5113 -684 5113 -695 5100 -695C5085 -695 4991 -685 4973 -684C4966 -682 4959 -678 4959 -665C4959 -652 4969 -652 4983 -652C5031 -652 5033 -646 5033 -635L5030 -615L4970 -378C4951 -416 4923 -442 4878 -442C4762 -442 4638 -295 4638 -149C4638 -55 4693 11 4769 11C4790 11 4840 6 4900 -64C4908 -22 4944 11 4991 11C5027 11 5049 -13 5066 -44C5082 -80 5096 -141 5096 -143C5096 -154 5086 -154 5083 -154C5074 -154 5072 -149 5069 -135C5052 -71 5035 -11 4994 -11C4966 -11 4964 -38 4964 -56C4964 -82 4966 -88 4969 -105ZM4906 -119C4900 -100 4900 -99 4886 -82C4842 -27 4801 -11 4773 -11C4722 -11 4708 -66 4708 -105C4708 -155 4740 -278 4763 -325C4795 -383 4839 -420 4879 -420C4944 -420 4958 -339 4958 -332C4958 -326 4956 -320 4955 -315Z'],
    [INK, 'M5323 -400L5417 -400C5437 -400 5448 -400 5448 -420C5448 -431 5437 -431 5420 -431L5332 -431C5368 -574 5373 -593 5373 -599C5373 -616 5361 -626 5343 -626C5340 -626 5312 -626 5304 -590L5265 -431L5171 -431C5150 -431 5141 -431 5141 -412C5141 -400 5149 -400 5169 -400L5257 -400C5185 -116 5180 -99 5180 -82C5180 -27 5218 11 5273 11C5375 11 5431 -135 5431 -143C5431 -154 5423 -154 5420 -154C5411 -154 5409 -151 5404 -140C5362 -35 5309 -11 5274 -11C5254 -11 5243 -24 5243 -56C5243 -82 5246 -88 5249 -105Z'],
    [INK, 'M5831 -490L5808 -490C5806 -474 5799 -434 5789 -427C5784 -423 5731 -423 5720 -423L5591 -423C5665 -487 5690 -507 5731 -540C5783 -581 5831 -625 5831 -691C5831 -775 5758 -827 5668 -827C5582 -827 5522 -766 5522 -702C5522 -667 5552 -663 5560 -663C5576 -663 5596 -675 5596 -700C5596 -713 5591 -738 5555 -738C5577 -786 5624 -802 5657 -802C5728 -802 5764 -747 5764 -691C5764 -630 5720 -583 5698 -557L5530 -390C5522 -383 5522 -382 5522 -363L5811 -363Z'],
    [INK, 'M6559 -231L6838 -231C6852 -231 6871 -231 6871 -251C6871 -270 6852 -270 6838 -270L6559 -270L6559 -550C6559 -565 6559 -583 6538 -583C6518 -583 6518 -565 6518 -550L6518 -270L6239 -270C6225 -270 6206 -270 6206 -251C6206 -231 6225 -231 6239 -231L6518 -231L6518 50C6518 64 6518 83 6538 83C6559 83 6559 64 6559 50Z'],
    [INK, 'M7665 -684C7665 -684 7665 -695 7653 -695C7637 -695 7543 -685 7526 -684C7518 -682 7512 -678 7512 -665C7512 -652 7521 -652 7535 -652C7584 -652 7585 -646 7585 -635L7582 -615L7523 -378C7504 -416 7476 -442 7430 -442C7314 -442 7190 -295 7190 -149C7190 -55 7245 11 7322 11C7342 11 7393 6 7452 -64C7460 -22 7496 11 7543 11C7579 11 7601 -13 7618 -44C7634 -80 7648 -141 7648 -143C7648 -154 7639 -154 7636 -154C7626 -154 7625 -149 7621 -135C7604 -71 7587 -11 7546 -11C7518 -11 7516 -38 7516 -56C7516 -82 7518 -88 7521 -105ZM7458 -119C7452 -100 7452 -99 7438 -82C7394 -27 7353 -11 7325 -11C7275 -11 7261 -66 7261 -105C7261 -155 7292 -278 7316 -325C7347 -383 7391 -420 7432 -420C7496 -420 7510 -339 7510 -332C7510 -326 7509 -320 7507 -315Z'],
    [INK, 'M7686 -99C7684 -96 7681 -93 7681 -89C7681 -85 7687 -75 7693 -75C7698 -75 7701 -78 7730 -107C7737 -114 7758 -133 7766 -141C7775 -63 7803 13 7877 13C7918 13 7952 -11 7973 -27C7987 -36 8034 -75 8034 -85C8034 -88 8031 -97 8023 -97C8020 -97 8018 -96 8009 -88C7944 -25 7908 -9 7878 -9C7835 -9 7817 -63 7817 -140C7817 -146 7820 -191 7824 -198C7825 -201 7825 -202 7846 -223C7926 -303 8068 -472 8068 -627C8068 -645 8068 -706 8009 -706C7926 -706 7852 -541 7842 -518C7794 -408 7762 -292 7762 -173ZM7828 -238C7830 -251 7874 -472 7930 -590C7957 -643 7979 -684 8010 -684C8045 -684 8045 -648 8045 -632C8045 -464 7875 -289 7828 -238Z'],
    [INK, 'M8439 -490L8416 -490C8414 -474 8407 -434 8397 -427C8392 -423 8339 -423 8328 -423L8200 -423C8273 -487 8298 -507 8339 -540C8391 -581 8439 -625 8439 -691C8439 -775 8366 -827 8276 -827C8190 -827 8131 -766 8131 -702C8131 -667 8160 -663 8168 -663C8184 -663 8204 -675 8204 -700C8204 -713 8200 -738 8163 -738C8185 -786 8232 -802 8265 -802C8336 -802 8372 -747 8372 -691C8372 -630 8328 -583 8306 -557L8138 -390C8131 -383 8131 -382 8131 -363L8419 -363Z'],
    [INK, 'M9167 -231L9446 -231C9460 -231 9479 -231 9479 -251C9479 -270 9460 -270 9446 -270L9167 -270L9167 -550C9167 -565 9167 -583 9146 -583C9126 -583 9126 -565 9126 -550L9126 -270L8847 -270C8833 -270 8814 -270 8814 -251C8814 -231 8833 -231 8847 -231L9126 -231L9126 50C9126 64 9126 83 9146 83C9167 83 9167 64 9167 50Z'],
    [BLUE, 'M9845 -60C9842 -44 9836 -20 9836 -16C9836 2 9850 11 9866 11C9878 11 9895 3 9903 -17C9905 -20 9938 -157 9943 -176C9950 -209 9969 -278 9974 -306C9979 -318 10007 -365 10030 -387C10038 -394 10068 -420 10110 -420C10137 -420 10151 -408 10153 -408C10123 -403 10101 -380 10101 -353C10101 -337 10112 -318 10139 -318C10165 -318 10193 -342 10193 -378C10193 -412 10162 -442 10110 -442C10046 -442 10002 -394 9983 -365C9974 -411 9938 -442 9891 -442C9845 -442 9826 -403 9817 -386C9800 -351 9787 -292 9787 -289C9787 -278 9797 -278 9798 -278C9809 -278 9809 -279 9815 -301C9833 -372 9853 -420 9889 -420C9905 -420 9919 -412 9919 -375C9919 -353 9916 -342 9903 -290Z'],
    [BLUE, 'M10567 240C10567 237 10567 235 10550 218C10426 93 10393 -97 10393 -251C10393 -425 10431 -599 10555 -723C10567 -736 10567 -737 10567 -740C10567 -748 10564 -751 10558 -751C10547 -751 10457 -682 10398 -555C10348 -445 10335 -334 10335 -251C10335 -173 10346 -52 10401 63C10462 185 10547 251 10558 251C10564 251 10567 248 10567 240Z'],
    [BLUE, 'M10641 -99C10639 -96 10636 -93 10636 -89C10636 -85 10643 -75 10649 -75C10654 -75 10657 -78 10685 -107C10693 -114 10713 -133 10721 -141C10730 -63 10759 13 10832 13C10873 13 10908 -11 10928 -27C10942 -36 10989 -75 10989 -85C10989 -88 10986 -97 10978 -97C10975 -97 10973 -96 10964 -88C10900 -25 10864 -9 10834 -9C10790 -9 10773 -63 10773 -140C10773 -146 10776 -191 10779 -198C10781 -201 10781 -202 10801 -223C10881 -303 11024 -472 11024 -627C11024 -645 11024 -706 10964 -706C10881 -706 10807 -541 10798 -518C10749 -408 10718 -292 10718 -173ZM10784 -238C10785 -251 10829 -472 10886 -590C10912 -643 10934 -684 10966 -684C11000 -684 11000 -648 11000 -632C11000 -464 10831 -289 10784 -238Z'],
    [BLUE, 'M11331 -251C11331 -328 11320 -449 11265 -563C11205 -685 11119 -751 11109 -751C11103 -751 11098 -747 11098 -740C11098 -737 11098 -736 11117 -717C11216 -618 11273 -460 11273 -251C11273 -78 11236 97 11113 223C11098 235 11098 237 11098 240C11098 246 11103 251 11109 251C11119 251 11210 182 11268 55C11320 -55 11331 -166 11331 -251Z'],
    [INK, 'M11784 -490L11760 -490C11759 -474 11751 -434 11741 -427C11737 -423 11683 -423 11672 -423L11544 -423C11617 -487 11643 -507 11683 -540C11735 -581 11784 -625 11784 -691C11784 -775 11710 -827 11621 -827C11534 -827 11475 -766 11475 -702C11475 -667 11505 -663 11512 -663C11528 -663 11548 -675 11548 -700C11548 -713 11544 -738 11508 -738C11530 -786 11577 -802 11610 -802C11680 -802 11716 -747 11716 -691C11716 -630 11672 -583 11650 -557L11483 -390C11475 -383 11475 -382 11475 -363L11763 -363Z'],
    [INK, 'M12562 -684C12562 -684 12562 -695 12550 -695C12534 -695 12440 -685 12423 -684C12415 -682 12408 -678 12408 -665C12408 -652 12418 -652 12432 -652C12481 -652 12482 -646 12482 -635L12479 -615L12419 -378C12401 -416 12372 -442 12327 -442C12211 -442 12087 -295 12087 -149C12087 -55 12142 11 12219 11C12239 11 12289 6 12349 -64C12357 -22 12393 11 12440 11C12476 11 12498 -13 12515 -44C12531 -80 12545 -141 12545 -143C12545 -154 12535 -154 12532 -154C12523 -154 12521 -149 12518 -135C12501 -71 12484 -11 12443 -11C12415 -11 12413 -38 12413 -56C12413 -82 12415 -88 12418 -105ZM12355 -119C12349 -100 12349 -99 12335 -82C12291 -27 12250 -11 12222 -11C12172 -11 12157 -66 12157 -105C12157 -155 12189 -278 12212 -325C12244 -383 12288 -420 12328 -420C12393 -420 12407 -339 12407 -332C12407 -326 12405 -320 12404 -315Z'],
    [INK, 'M13244 -162L13219 -162C13214 -136 13210 -113 13200 -89C13195 -74 13192 -64 13134 -64L13054 -64C13068 -121 13098 -169 13144 -235C13191 -306 13232 -375 13232 -455C13232 -593 13097 -706 12927 -706C12756 -706 12623 -591 12623 -455C12623 -375 12664 -306 12711 -235C12755 -169 12786 -121 12800 -64L12720 -64C12662 -64 12659 -74 12654 -88C12645 -111 12640 -136 12636 -162L12610 -162L12643 0L12803 0C12825 0 12828 0 12828 -20C12828 -91 12797 -179 12775 -243C12753 -301 12725 -380 12725 -455C12725 -615 12836 -684 12927 -684C13023 -684 13130 -612 13130 -455C13130 -380 13101 -304 13073 -223C13057 -180 13026 -89 13026 -20C13026 0 13029 0 13051 0L13211 0Z'],
    [INK, 'M13642 -490L13618 -490C13617 -474 13609 -434 13599 -427C13595 -423 13541 -423 13530 -423L13402 -423C13475 -487 13500 -507 13541 -540C13593 -581 13642 -625 13642 -691C13642 -775 13568 -827 13479 -827C13392 -827 13333 -766 13333 -702C13333 -667 13362 -663 13370 -663C13386 -663 13406 -675 13406 -700C13406 -713 13402 -738 13366 -738C13388 -786 13435 -802 13468 -802C13538 -802 13574 -747 13574 -691C13574 -630 13530 -583 13508 -557L13341 -390C13333 -383 13333 -382 13333 -363L13621 -363Z'],
  ],
  name: [
    [INK, 'M621 -199C621 -237 624 -242 686 -242L686 -268C662 -266 608 -266 581 -266C553 -266 475 -267 437 -268L437 -242L467 -242C553 -242 555 -231 555 -195L555 -129C555 -19 425 -10 394 -10C291 -10 122 -81 122 -342C122 -603 288 -673 385 -673C498 -673 580 -575 599 -436C601 -424 601 -422 610 -422C621 -422 621 -424 621 -442L621 -679C621 -697 620 -698 614 -698C610 -698 609 -697 602 -685L558 -601C509 -663 449 -699 372 -699C201 -699 46 -548 46 -342C46 -137 198 16 374 16C455 16 534 -13 565 -70C582 -29 610 -1 615 -1C620 -1 621 -2 621 -20Z'],
    [INK, 'M1118 -341C1213 -360 1293 -424 1293 -504C1293 -598 1187 -683 1047 -683L778 -683L778 -657C847 -657 858 -657 858 -612L858 -71C858 -26 847 -26 778 -26L778 0C807 -2 859 -2 890 -2C921 -2 973 -2 1002 0L1002 -26C933 -26 922 -26 922 -71L922 -334L1039 -334C1096 -334 1128 -311 1142 -298C1182 -259 1182 -232 1182 -164C1182 -97 1182 -63 1212 -29C1250 12 1301 16 1323 16C1397 16 1408 -67 1408 -84C1408 -90 1408 -97 1399 -97C1391 -97 1390 -91 1390 -87C1385 -22 1356 0 1325 0C1270 0 1264 -63 1258 -124C1255 -145 1253 -160 1251 -182C1245 -232 1237 -305 1118 -341ZM1036 -350L922 -350L922 -618C922 -652 924 -657 964 -657L1037 -657C1120 -657 1217 -628 1217 -504C1217 -375 1111 -350 1036 -350Z'],
    [INK, 'M1776 -419L1949 -592C1985 -627 2023 -655 2079 -657L2079 -683C2059 -682 2033 -681 2014 -681C1987 -681 1939 -681 1914 -683L1914 -657C1939 -655 1944 -637 1944 -630C1944 -623 1939 -612 1936 -606L1603 -273L1603 -612C1603 -657 1615 -657 1684 -657L1684 -683C1655 -681 1602 -681 1571 -681C1540 -681 1487 -681 1458 -683L1458 -657C1527 -657 1538 -657 1538 -612L1538 -71C1538 -26 1527 -26 1458 -26L1458 0C1487 -2 1540 -2 1571 -2C1602 -2 1655 -2 1684 0L1684 -26C1615 -26 1603 -26 1603 -71L1603 -248L1731 -375L1921 -85C1927 -75 1934 -62 1934 -52C1934 -26 1905 -26 1893 -26L1893 0C1925 -2 1971 -2 2004 -2C2028 -2 2069 -2 2091 0L2091 -26C2043 -26 2028 -32 1999 -78Z'],
    [INK, 'M2281 -616C2281 -638 2263 -657 2240 -657C2218 -657 2199 -639 2199 -616C2199 -594 2217 -575 2240 -575C2262 -575 2281 -593 2281 -616ZM2164 -427L2164 -401C2220 -401 2228 -395 2228 -347L2228 -69C2228 -31 2224 -26 2160 -26L2160 0C2184 -2 2227 -2 2252 -2C2276 -2 2317 -2 2340 0L2340 -26C2281 -26 2279 -32 2279 -68L2279 -438Z'],
    [INK, 'M2526 -404L2667 -404L2667 -430L2526 -430L2526 -615L2509 -615C2507 -512 2472 -422 2387 -420L2387 -404L2474 -404L2474 -123C2474 -104 2474 8 2589 8C2649 8 2683 -50 2683 -124L2683 -181L2665 -181L2665 -125C2665 -56 2638 -10 2596 -10C2567 -10 2526 -30 2526 -121Z'],
  ],
  address: [
    [INK, 'M234 -176C179 -176 136 -223 136 -276C136 -332 180 -378 234 -378C287 -378 329 -331 329 -278C329 -220 285 -176 234 -176ZM143 -141C146 -140 183 -116 234 -116C325 -116 398 -188 398 -278C398 -307 389 -336 372 -364C394 -376 417 -380 430 -381C436 -354 460 -347 469 -347C486 -347 510 -359 510 -389C510 -411 491 -442 436 -442C425 -442 376 -441 331 -408C314 -419 279 -438 234 -438C140 -438 67 -362 67 -278C67 -234 85 -201 100 -182C89 -166 80 -144 80 -114C80 -78 94 -53 104 -42C30 3 30 71 30 82C30 168 133 229 262 229C391 229 496 168 496 82C496 45 477 -5 427 -31C412 -39 372 -61 281 -61L212 -61C204 -61 190 -61 182 -63C168 -63 162 -63 149 -77C138 -91 136 -111 136 -113C136 -118 140 -132 143 -141ZM262 169C162 169 88 125 88 82C88 64 96 31 129 13C154 -5 162 -5 235 -5C325 -5 438 -5 438 82C438 125 362 169 262 169Z'],
    [INK, 'M834 -391C834 -422 828 -431 795 -431L652 -431C636 -431 611 -431 611 -402C611 -370 636 -370 652 -370L765 -370L765 -61L644 -61C629 -61 603 -61 603 -30C603 0 629 0 644 0L939 0C955 0 980 0 980 -30C980 -61 955 -61 939 -61L834 -61ZM834 -563C834 -590 812 -612 784 -612C756 -612 734 -590 734 -563C734 -535 756 -513 784 -513C812 -513 834 -535 834 -563Z'],
    [INK, 'M1273 -370L1436 -370C1451 -370 1477 -370 1477 -400C1477 -431 1451 -431 1436 -431L1273 -431L1273 -513C1273 -532 1273 -554 1238 -554C1204 -554 1204 -533 1204 -513L1204 -431L1116 -431C1100 -431 1075 -431 1075 -400C1075 -370 1100 -370 1114 -370L1204 -370L1204 -125C1204 -30 1271 6 1345 6C1419 6 1499 -38 1499 -125C1499 -144 1499 -165 1464 -165C1431 -165 1430 -144 1430 -127C1430 -64 1372 -55 1350 -55C1273 -55 1273 -107 1273 -132Z'],
    [INK, 'M2002 -293C2002 -394 1951 -438 1871 -438C1806 -438 1760 -403 1741 -384L1741 -571C1741 -601 1735 -612 1700 -612L1628 -612C1613 -612 1588 -612 1588 -580C1588 -550 1613 -550 1627 -550L1672 -550L1672 -61L1628 -61C1613 -61 1588 -61 1588 -30C1588 0 1613 0 1627 0L1787 0C1801 0 1826 0 1826 -30C1826 -61 1801 -61 1785 -61L1741 -61L1741 -238C1741 -339 1815 -376 1867 -376C1918 -376 1933 -348 1933 -289L1933 -61L1895 -61C1878 -61 1853 -61 1853 -30C1853 0 1881 0 1895 0L2047 0C2061 0 2088 0 2088 -30C2088 -61 2063 -61 2046 -61L2002 -61Z'],
    [INK, 'M2458 -31C2459 0 2480 0 2498 0L2570 0C2588 0 2613 0 2613 -31C2613 -61 2586 -61 2572 -61L2527 -61L2527 -391C2527 -422 2522 -431 2487 -431L2414 -431C2398 -431 2373 -431 2373 -400C2373 -370 2400 -370 2414 -370L2458 -370L2458 -157C2458 -67 2378 -55 2345 -55C2266 -55 2266 -88 2266 -121L2266 -391C2266 -422 2260 -431 2225 -431L2153 -431C2138 -431 2113 -431 2113 -400C2113 -370 2138 -370 2152 -370L2197 -370L2197 -114C2197 -17 2266 6 2338 6C2381 6 2422 -5 2458 -31Z'],
    [INK, 'M2791 -389L2791 -571C2791 -601 2785 -612 2750 -612L2678 -612C2663 -612 2638 -612 2638 -580C2638 -550 2663 -550 2677 -550L2722 -550L2722 -41C2722 -20 2722 0 2757 0C2791 0 2791 -20 2791 -45C2832 -3 2876 6 2907 6C3016 6 3113 -89 3113 -216C3113 -339 3025 -438 2918 -438C2870 -438 2826 -419 2791 -389ZM2791 -191L2791 -263C2791 -323 2849 -376 2912 -376C2986 -376 3044 -303 3044 -216C3044 -121 2975 -55 2904 -55C2826 -55 2791 -143 2791 -191Z'],
    [INK, 'M3475 -63C3475 -99 3445 -125 3413 -125C3376 -125 3351 -94 3351 -63C3351 -27 3381 0 3412 0C3450 0 3475 -31 3475 -63Z'],
    [INK, 'M4141 -110C4141 -136 4113 -136 4106 -136C4091 -136 4080 -135 4073 -114C4067 -102 4048 -55 3975 -55C3890 -55 3818 -125 3818 -216C3818 -263 3844 -380 3981 -380C4001 -380 4040 -380 4040 -370C4042 -336 4061 -322 4084 -322C4108 -322 4130 -339 4130 -367C4130 -441 4025 -441 3981 -441C3808 -441 3749 -304 3749 -216C3749 -96 3843 6 3968 6C4108 6 4141 -93 4141 -110Z'],
    [INK, 'M4667 -216C4667 -342 4575 -441 4462 -441C4351 -441 4256 -342 4256 -216C4256 -89 4352 6 4462 6C4572 6 4667 -89 4667 -216ZM4462 -55C4388 -55 4325 -130 4325 -223C4325 -314 4391 -380 4462 -380C4534 -380 4598 -314 4598 -223C4598 -130 4536 -55 4462 -55Z'],
    [INK, 'M4835 -402C4832 -431 4813 -431 4794 -431L4763 -431C4747 -431 4720 -431 4720 -402C4720 -370 4742 -370 4778 -370L4778 -61C4742 -61 4720 -61 4720 -30C4720 0 4749 0 4763 0L4850 0C4865 0 4891 0 4891 -30C4891 -61 4871 -61 4835 -61L4835 -240C4835 -329 4876 -376 4916 -376C4940 -376 4952 -359 4952 -295L4952 -61C4934 -61 4908 -61 4908 -30C4908 0 4937 0 4951 0L5025 0C5040 0 5067 0 5067 -30C5067 -61 5045 -61 5009 -61L5009 -240C5009 -329 5050 -376 5092 -376C5114 -376 5128 -359 5128 -295L5128 -61C5109 -61 5084 -61 5084 -30C5084 0 5111 0 5125 0L5200 0C5216 0 5241 0 5241 -30C5241 -61 5221 -61 5185 -61L5185 -303C5185 -323 5185 -438 5095 -438C5065 -438 5025 -425 4996 -386C4981 -419 4952 -438 4919 -438C4888 -438 4858 -423 4835 -402Z'],
    [INK, 'M5708 -635C5716 -651 5716 -651 5716 -659C5716 -678 5702 -695 5681 -695C5659 -695 5651 -679 5647 -667L5316 24C5310 41 5308 41 5308 49C5308 66 5324 83 5343 83C5364 83 5372 67 5379 55Z'],
    [INK, 'M6071 -550L6205 -550L6205 -497C6205 -478 6205 -456 6238 -456C6274 -456 6274 -477 6274 -497L6274 -571C6274 -601 6267 -612 6233 -612L5842 -612C5809 -612 5802 -604 5802 -571L5802 -497C5802 -478 5802 -456 5835 -456C5871 -456 5871 -477 5871 -497L5871 -550L6002 -550L6002 -61L5951 -61C5937 -61 5911 -61 5911 -31C5911 0 5935 0 5951 0L6125 0C6139 0 6164 0 6164 -30C6164 -61 6140 -61 6125 -61L6071 -61Z'],
    [INK, 'M6767 -216C6767 -342 6675 -441 6562 -441C6451 -441 6356 -342 6356 -216C6356 -89 6452 6 6562 6C6672 6 6767 -89 6767 -216ZM6562 -55C6488 -55 6425 -130 6425 -223C6425 -314 6491 -380 6562 -380C6634 -380 6698 -314 6698 -223C6698 -130 6636 -55 6562 -55Z'],
    [INK, 'M6991 -384C6991 -416 6991 -431 6950 -431L6878 -431C6863 -431 6838 -431 6838 -400C6838 -370 6863 -370 6877 -370L6922 -370L6922 -61L6878 -61C6863 -61 6838 -61 6838 -30C6838 0 6863 0 6877 0L7037 0C7051 0 7076 0 7076 -30C7076 -61 7051 -61 7035 -61L6991 -61L6991 -238C6991 -339 7065 -376 7117 -376C7168 -376 7183 -348 7183 -289L7183 -61L7145 -61C7128 -61 7103 -61 7103 -30C7103 0 7131 0 7145 0L7297 0C7311 0 7338 0 7338 -30C7338 -61 7313 -61 7295 -61L7252 -61L7252 -293C7252 -394 7201 -438 7121 -438C7056 -438 7010 -403 6991 -384Z'],
    [INK, 'M7780 -370L7809 -370C7825 -370 7850 -370 7850 -400C7850 -431 7827 -431 7809 -431L7693 -431C7678 -431 7653 -431 7653 -402C7653 -370 7678 -370 7693 -370L7722 -370L7650 -157C7635 -121 7631 -102 7623 -71C7617 -89 7609 -111 7601 -130L7508 -370L7533 -370C7548 -370 7573 -370 7573 -400C7573 -431 7549 -431 7533 -431L7416 -431C7400 -431 7377 -431 7377 -400C7377 -370 7402 -370 7416 -370L7447 -370L7588 -13C7593 -3 7593 -2 7593 0C7593 2 7568 85 7555 110C7526 165 7490 166 7475 168C7475 166 7480 158 7480 146C7480 121 7461 102 7438 102C7410 102 7392 121 7392 146C7392 188 7427 227 7475 227C7576 227 7621 96 7624 85Z'],
    [INK, 'M8167 -326L8280 -550L8302 -550C8316 -550 8342 -550 8342 -580C8342 -612 8316 -612 8302 -612L8196 -612C8182 -612 8157 -612 8157 -582C8157 -550 8181 -550 8203 -550L8132 -405L8055 -550C8076 -550 8098 -550 8098 -582C8098 -612 8073 -612 8058 -612L7953 -612C7939 -612 7913 -612 7913 -582C7913 -550 7939 -550 7953 -550L7977 -550L8098 -325L7964 -61L7942 -61C7927 -61 7902 -61 7902 -30C7902 0 7927 0 7942 0L8046 0C8062 0 8087 0 8087 -30C8087 -61 8063 -61 8040 -61L8132 -256L8231 -61C8207 -61 8186 -61 8186 -30C8186 0 8211 0 8226 0L8330 0C8345 0 8371 0 8371 -30C8371 -61 8345 -61 8330 -61L8308 -61Z'],
    [INK, 'M8696 -550L8830 -550L8830 -497C8830 -478 8830 -456 8863 -456C8899 -456 8899 -477 8899 -497L8899 -571C8899 -601 8892 -612 8858 -612L8467 -612C8434 -612 8427 -604 8427 -571L8427 -497C8427 -478 8427 -456 8460 -456C8496 -456 8496 -477 8496 -497L8496 -550L8627 -550L8627 -61L8576 -61C8562 -61 8536 -61 8536 -31C8536 0 8560 0 8576 0L8750 0C8764 0 8789 0 8789 -30C8789 -61 8765 -61 8750 -61L8696 -61Z'],
    [INK, 'M9369 -550L9391 -550C9405 -550 9430 -550 9430 -580C9430 -612 9406 -612 9391 -612L9286 -612C9272 -612 9246 -612 9246 -582C9246 -550 9268 -550 9292 -550L9187 -314C9173 -365 9093 -530 9082 -550C9105 -550 9129 -550 9129 -582C9129 -612 9104 -612 9088 -612L8985 -612C8969 -612 8944 -612 8944 -582C8944 -550 8967 -550 8985 -550L9005 -550L9152 -245L9152 -61L9129 -61C9113 -61 9088 -61 9088 -31C9088 0 9112 0 9129 0L9246 0C9262 0 9287 0 9287 -30C9287 -61 9264 -61 9246 -61L9221 -61L9221 -245Z'],
    [INK, 'M9817 -31C9839 -2 9886 0 9924 0C9952 0 9974 0 9974 -31C9974 -61 9949 -61 9935 -61C9892 -61 9883 -66 9875 -69L9875 -285C9875 -356 9820 -441 9676 -441C9633 -441 9532 -441 9532 -367C9532 -337 9552 -322 9575 -322C9591 -322 9619 -331 9619 -367C9619 -375 9621 -376 9641 -378C9655 -380 9668 -380 9677 -380C9753 -380 9804 -348 9804 -278C9629 -274 9505 -224 9505 -129C9505 -60 9568 6 9670 6C9707 6 9770 -2 9817 -31ZM9804 -218L9804 -133C9804 -111 9804 -89 9767 -72C9731 -55 9685 -55 9677 -55C9615 -55 9574 -89 9574 -129C9574 -177 9660 -215 9804 -218Z'],
    [INK, 'M10141 -384C10141 -416 10141 -431 10100 -431L10028 -431C10013 -431 9988 -431 9988 -400C9988 -370 10013 -370 10027 -370L10072 -370L10072 -61L10028 -61C10013 -61 9988 -61 9988 -30C9988 0 10013 0 10027 0L10187 0C10201 0 10226 0 10226 -30C10226 -61 10201 -61 10185 -61L10141 -61L10141 -238C10141 -339 10215 -376 10267 -376C10318 -376 10333 -348 10333 -289L10333 -61L10295 -61C10278 -61 10253 -61 10253 -30C10253 0 10281 0 10295 0L10447 0C10461 0 10488 0 10488 -30C10488 -61 10463 -61 10445 -61L10402 -61L10402 -293C10402 -394 10351 -438 10271 -438C10206 -438 10160 -403 10141 -384Z'],
    [INK, 'M10958 -635C10966 -651 10966 -651 10966 -659C10966 -678 10952 -695 10931 -695C10909 -695 10901 -679 10897 -667L10566 24C10560 41 10558 41 10558 49C10558 66 10574 83 10592 83C10614 83 10622 67 10629 55Z'],
    [INK, 'M11474 -209C11499 -209 11521 -209 11521 -240C11521 -270 11495 -270 11480 -270L11361 -270C11346 -270 11321 -270 11321 -240C11321 -209 11345 -209 11361 -209L11403 -209C11392 -97 11342 -50 11288 -50C11208 -50 11132 -158 11132 -306C11132 -458 11212 -561 11290 -561C11325 -561 11389 -538 11404 -430C11408 -412 11414 -402 11439 -402C11474 -402 11474 -422 11474 -442L11474 -582C11474 -598 11474 -623 11444 -623C11423 -623 11419 -612 11403 -577C11368 -607 11328 -623 11287 -623C11166 -623 11063 -488 11063 -306C11063 -122 11168 11 11287 11C11343 11 11386 -19 11404 -42C11404 -20 11404 0 11441 0C11474 0 11474 -22 11474 -41Z'],
    [INK, 'M11707 -550L11777 -550C11870 -550 11914 -491 11914 -444C11914 -394 11870 -336 11777 -336L11707 -336ZM11898 -304C11964 -342 11983 -402 11983 -444C11983 -530 11908 -612 11788 -612L11613 -612C11595 -612 11572 -612 11572 -580C11572 -550 11597 -550 11613 -550L11638 -550L11638 -61L11613 -61C11595 -61 11572 -61 11572 -30C11572 0 11597 0 11613 0L11730 0C11746 0 11771 0 11771 -30C11771 -61 11748 -61 11730 -61L11707 -61L11707 -274L11784 -274C11802 -274 11834 -274 11865 -248C11887 -226 11887 -204 11887 -162C11887 -97 11887 -67 11906 -35C11923 -5 11951 11 11986 11C12049 11 12072 -55 12072 -93C12072 -125 12049 -125 12038 -125C12027 -125 12005 -125 12003 -96C12003 -88 12002 -50 11984 -50C11956 -50 11956 -96 11956 -149C11956 -212 11956 -220 11947 -243C11936 -273 11912 -293 11898 -304Z'],
    [INK, 'M12351 -358L12503 -550C12539 -550 12560 -550 12560 -582C12560 -612 12533 -612 12519 -612L12431 -612C12417 -612 12390 -612 12390 -580C12390 -550 12417 -550 12431 -550L12221 -284L12221 -550L12243 -550C12257 -550 12284 -550 12284 -580C12284 -612 12258 -612 12243 -612L12142 -612C12127 -612 12102 -612 12102 -582C12102 -550 12127 -550 12142 -550L12164 -550L12164 -61L12142 -61C12127 -61 12102 -61 12102 -31C12102 0 12127 0 12142 0L12243 0C12257 0 12284 0 12284 -30C12284 -61 12258 -61 12243 -61L12221 -61L12221 -194L12313 -311L12453 -61C12439 -61 12414 -61 12414 -31C12414 0 12439 0 12454 0L12530 0C12544 0 12571 0 12571 -30C12571 -61 12547 -61 12519 -61C12516 -64 12513 -71 12511 -74Z'],
    [INK, 'M12909 -391C12909 -422 12903 -431 12870 -431L12727 -431C12711 -431 12686 -431 12686 -402C12686 -370 12711 -370 12727 -370L12840 -370L12840 -61L12719 -61C12703 -61 12678 -61 12678 -30C12678 0 12703 0 12719 0L13014 0C13030 0 13055 0 13055 -30C13055 -61 13030 -61 13014 -61L12909 -61ZM12909 -563C12909 -590 12887 -612 12859 -612C12830 -612 12809 -590 12809 -563C12809 -535 12830 -513 12859 -513C12887 -513 12909 -535 12909 -563Z'],
    [INK, 'M13348 -370L13511 -370C13526 -370 13552 -370 13552 -400C13552 -431 13526 -431 13511 -431L13348 -431L13348 -513C13348 -532 13348 -554 13313 -554C13279 -554 13279 -533 13279 -513L13279 -431L13191 -431C13175 -431 13150 -431 13150 -400C13150 -370 13175 -370 13189 -370L13279 -370L13279 -125C13279 -30 13346 6 13420 6C13494 6 13573 -38 13573 -125C13573 -144 13573 -165 13539 -165C13506 -165 13504 -144 13504 -127C13504 -64 13446 -55 13425 -55C13348 -55 13348 -107 13348 -132Z'],
  ],
};
// LETTERS end
for (const k of Object.keys(LETTERS)) LETTERS[k] = LETTERS[k].map(([color, d]) => [color, d.split('M').slice(1).map((d) => {
  const pts = []; let at = [0, 0];
  for (const [, c, v] of d.matchAll(/([LC]?)([-\d ]+)/g)) {
    const q = v.trim().split(' ').map(Number), xy = q.reduce((a, x, i) => (i % 2 ? a[a.length - 1].push(x) : a.push([x]), a), []);
    if (c === 'C') for (let k = 0; k < xy.length; k += 3) { const b = [at, ...xy.slice(k, k + 3)]; for (let j = 1; j <= 6; j++) { const u = j / 6; pts.push([0, 1].map((i) => (1 - u) ** 3 * b[0][i] + 3 * (1 - u) ** 2 * u * b[1][i] + 3 * (1 - u) * u * u * b[2][i] + u ** 3 * b[3][i])); } at = b[3]; }
    else for (const p of xy) pts.push(at = p);
  }
  return [...pts, pts[0]];
})]);
/** One of them at x, y with an em of so many mm: it writes itself from the time a to b, and is gone by the time c. */
function write(what, t, [x, y, em], [a, b, c = Infinity]) {
  if (t <= a || t >= c) return '';
  const all = LETTERS[what], lag = 0.6 * (b - a) / all.length;
  return group(1 - ease(t, c - 0.4, c), all.map(([color, loops], i) => {
    const u = ramp(t, a + lag * i, b - lag * (all.length - 1 - i)), put = loops.map((l) => l.map(([p, q]) => [x + em * p / 1000, y + em * q / 1000]));
    return (u > 0.5 ? `<path d="${put.map((l) => 'M' + l.map(at2).join('L') + 'Z').join('')}" fill="${color}" opacity="${n2(ease(u, 0.5, 1))}"/>` : '') + put.map((l) => line(part(l, smooth(clamp(u * 1.6))), color, mix(0.3, 0.12, ease(u, 0.6, 1)))).join('');
  }).join(''));
}
/** The acceleration of the fall: an arrow that stays as it is, all the way down. */
const pull = (t) => t <= T.g[0] || t >= T.g[2] ? '' : group(1 - ease(t, T.g[2] - 0.4, T.g[2]), arrow([94, 20], [94, 20 + 19 * ease(t, T.g[0], T.g[1])], GOLD, 1.1));
/** Where one of them starts to stand in the middle. */
const middle = (what, em) => 80 - em / 2000 * max(...LETTERS[what].flatMap(([, loops]) => loops.flatMap((l) => l.map((p) => p[0]))));
const PLACES = {g: [98.5, 32, 9], geodesic: [middle('geodesic', 9.6), 13.5, 9.6], metric: [middle('metric', 9.6), 13.5, 9.6], name: [82, 50, 26], address: [82.6, 62, 5.1]};
const words = (t) => pull(t) + Object.keys(PLACES).map((k) => write(k, t, PLACES[k], T[k])).join('');

// ---------------------------------------------------------------- the picture at t
function picture(t) {
  t = clamp(t, 0, T.end);
  if (t < T.slow) return (t < T.clear ? group(1 - ease(t, 0, T.clear), closeUp(T.end) + words(T.end)) : '') + (t > T.draw ? head(t) + fall(t) + words(t) : '');
  if (t >= T.sweep) return closeUp(t) + words(t);
  // in on the apple at the top of its bounce
  const k = ease(t, T.slow, T.sweep - 0.6), zoom = exp(log(R / SMALL) * k), y = applePlace(t), a = [mix(HANG[0], C[0], k), mix(y, C[1], k)], r = SMALL * zoom;
  return group(1 - ramp(k, 0.3, 0.85), `<g transform="translate(${at2(a)}) scale(${zoom.toFixed(4)}) translate(${-HANG[0]} ${n2(-y)})">${head(t)}</g>`)
    + shape(outline(...a, r), RED, 'opacity="0.18"') + line(outline(...a, r), RED, mix(0.8, 1.2, k)) + stem(pose(0, 0, r, ...a), 1, mix(0.6, 1.3, k)) + words(t);
}

const first = start();
const intro = {
  svg(p, box) {
    return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 160 90" width="${box.width}mm" height="${box.height}mm"><rect width="160" height="90" fill="${GROUND}"/>${picture(+p.t || 0)}</svg>`;
  },
};
const all = {intro, T, BEATS, G, UP, LAND, HANG, applePlace, profile, slope, step, point, DS, on, through, SIZE, THROAT, HOLE, bore, wall, feet, onto, FROM, MAY, stand, start, hand, view, front, normal, ...first};
if (typeof TeXCast !== 'undefined') TeXCast.component('apple', intro);
else if (typeof module !== 'undefined') module.exports = all;
else globalThis.GRKitApple = all;
})();
