// The Earth in a gravitational wave, the detectors on it, and the sky round it, on a 2D context. Used by the lab (../message.js) and by the film
// (../tools/earth_film.mjs). What moves and by how much comes from GRKit; here it is only put on the picture.

import { SANS, disc, pixels, polyline } from "../kit/draw.js";
import * as gr from "../kit/gr.js";

const DEGREE = Math.PI / 180;
export const add = (a, b, s = 1) => a.map((v, i) => v + s * b[i]);
export const inner = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const outer = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
export const unit = (a) => a.map((v) => v / Math.hypot(...a));
/** A direction from its longitude and latitude in radians, and back. */
export const direction = (lon, lat) => [Math.cos(lat) * Math.cos(lon), Math.cos(lat) * Math.sin(lon), Math.sin(lat)];
export const angles = (n) => ({ lon: Math.atan2(n[1], n[0]), lat: Math.atan2(n[2], Math.hypot(n[0], n[1])) });

/** An eye far away over the longitude `yaw` and the latitude `pitch`: `at` is where the middle of the Earth is on the picture, `size` the points to its radius. */
export function camera({ yaw, pitch, at, size }) {
  const right = [-Math.sin(yaw), Math.cos(yaw), 0];
  const up = [-Math.sin(pitch) * Math.cos(yaw), -Math.sin(pitch) * Math.sin(yaw), Math.cos(pitch)];
  const ahead = direction(yaw, pitch);
  return {
    yaw, pitch, at, size, right, up, ahead,
    /** x and y on the picture, and how far towards the eye, for a place in Earth's radii. */
    to: (v) => [at[0] + size * inner(v, right), at[1] - size * inner(v, up), inner(v, ahead)],
    /** The direction from the middle of the Earth to the point (x, y) of a ball of `radius`, on the side of the eye, or null beside it. */
    from(x, y, radius = 1) {
      const [a, b] = [(x - at[0]) / size / radius, (at[1] - y) / size / radius];
      const left = 1 - a * a - b * b;
      return left < 0 ? null : add(add(right.map((v) => a * v), up, b), ahead, Math.sqrt(left));
    },
  };
}
/** Whether a place is behind the Earth, or inside of it. */
const hidden = (v, cam) => inner(v, cam.ahead) < 0 && Math.hypot(inner(v, cam.right), inner(v, cam.up)) < 0.995;

/** The Earth and the wave in the box (x, y, w, h), with `fine` pixels to a point. */
export function drawGlobe(c, cam, { box: [x, y, w, h], fine = 1, rim = 0, keep, ...how }) {
  const [width, height] = [Math.max(Math.round(w * fine), 2), Math.max(Math.round(h * fine), 2)];
  pixels(c, {
    width, height, at: [x, y, w, h], keep,
    fill: (data) => data.set(gr.globe({ ...how, rim: rim * fine, yaw: cam.yaw, pitch: cam.pitch, size: cam.size * fine, at: [(cam.at[0] - x) * fine, (cam.at[1] - y) * fine], w: width, h: height })),
  });
}

export const ARM = 0.13; // of the Earth's radius: how long the arms are drawn
/**
 * The detectors `which`, each as its two arms, which stretch and shrink by `arms` times what they do. `hues` are their colours,
 * `labels` false for none, `short` for their first letters alone.
 */
export function drawDetectors(c, cam, wave, { t, which, ground, larger, arms, hues, ink, edge, text = 14, labels = true, short = false, alpha = 1 }) {
  const out = [];
  for (const k of which) {
    const d = wave.detectors[k];
    const u = unit(d.at);
    if (inner(u, cam.ahead) < 0.06) continue;
    const [high] = gr.stretched(t, ground, larger, u);
    const base = u.map((v) => v * high * 1.004);
    const ways = d.arms.map((a) => a.map((v) => v * ARM));
    const moved = gr.moved(t, arms, ways.flatMap((v) => [...u, ...v]));
    const corner = cam.to(base);
    c.globalAlpha = alpha;
    ways.forEach((way, i) => {
      const still = cam.to(add(base, way));
      const end = cam.to(add(base, [0, 1, 2].map((j) => moved[3 * i + j])));
      polyline(c, [corner, end].map(([a, b]) => [a, b]), edge, 7);
      polyline(c, [corner, end].map(([a, b]) => [a, b]), hues[k], 3.5);
      disc(c, end[0], end[1], 4, hues[k], edge, 1.5);
      // where the end is without a wave
      const across = unit2([still[1] - corner[1], corner[0] - still[0]]);
      polyline(c, [[still[0] - 6 * across[0], still[1] - 6 * across[1]], [still[0] + 6 * across[0], still[1] + 6 * across[1]]], ink, 1.25);
    });
    disc(c, corner[0], corner[1], 3.5, ink, edge, 1.5);
    if (labels) {
      const mid = ways.reduce((s, w) => add(s, w), [0, 0, 0]);
      const [mx, my] = [inner(mid, cam.right), -inner(mid, cam.up)];
      const l = Math.hypot(mx, my) || 1;
      // on the side away from the arms
      const [lx, ly] = [corner[0] - (mx / l) * 12, corner[1] - (my / l) * 16];
      c.font = `600 ${text}px ${SANS}`;
      c.textAlign = mx > 0.25 * l ? "right" : mx < -0.25 * l ? "left" : "center";
      c.textBaseline = "middle";
      halo(c, short ? d.name[0] : d.name, lx, ly, edge, ink);
    }
    out.push({ k, x: corner[0], y: corner[1] });
  }
  c.globalAlpha = 1;
  c.textBaseline = "alphabetic";
  return out;
}
const unit2 = ([x, y]) => { const l = Math.hypot(x, y) || 1; return [x / l, y / l]; };
/** Words that can be read on anything: drawn a few times beside themselves in the colour of the ground first. */
export function halo(c, text, x, y, edge, ink) {
  c.fillStyle = edge;
  for (const [a, b] of [[-1.5, 0], [1.5, 0], [0, -1.5], [0, 1.5], [-1, -1], [1, 1], [-1, 1], [1, -1]]) c.fillText(text, x + a, y + b);
  c.fillStyle = ink;
  c.fillText(text, x, y);
}

/** Points of the circle at `cos` from `axis`. */
function circle(axis, cos, n) {
  const p = unit(outer(axis, Math.abs(axis[2]) < 0.9 ? [0, 0, 1] : [1, 0, 0]));
  const q = outer(axis, p);
  const s = Math.sqrt(Math.max(1 - cos * cos, 0));
  return Array.from({ length: n + 1 }, (_, k) => {
    const a = (2 * Math.PI * k) / n;
    return add(add(axis.map((v) => v * cos), p, s * Math.cos(a)), q, s * Math.sin(a));
  });
}
/** The sky as a ball round the Earth, `radius` Earth's radii wide. */
export function drawSky(c, cam, radius, line, alpha = 1) {
  c.globalAlpha = alpha;
  disc(c, ...cam.at, cam.size * radius, null, line, 1.25);
  c.globalAlpha = 1;
}
/** The band of directions that one pair of detectors leaves, `wide` standard deviations either way: `shown` of the circle, from 0 to 1. */
export function drawRing(c, cam, radius, ring, { hue, wide = 2, shown = 1, alpha = 1 }) {
  const n = 144;
  const cut = (v) => Math.min(Math.max(v, -1), 1);
  const [a, b, m] = [ring.cos - wide * ring.sigma, ring.cos + wide * ring.sigma, ring.cos].map((v) => circle(ring.axis, cut(v), n).map((p) => p.map((q) => q * radius)));
  c.fillStyle = hue;
  for (const front of [false, true]) {
    for (let k = 0; k < Math.round(n * shown); k++) {
      const at = m[k];
      if (inner(at, cam.ahead) >= 0 !== front || hidden(at, cam)) continue;
      const [p, q, r, s] = [a[k], a[k + 1], b[k + 1], b[k]].map(cam.to);
      c.globalAlpha = alpha * (front ? 0.34 : 0.13);
      c.beginPath();
      c.moveTo(p[0], p[1]);
      for (const v of [q, r, s]) c.lineTo(v[0], v[1]);
      c.closePath();
      c.fill();
      c.globalAlpha = alpha * (front ? 1 : 0.35);
      const [u, v] = [cam.to(at), cam.to(m[k + 1])];
      polyline(c, [[u[0], u[1]], [v[0], v[1]]], hue, front ? 2 : 1.25);
    }
  }
  c.globalAlpha = 1;
}
/** Where the source may be: pieces of the sky, the denser the brighter. */
export function drawPieces(c, cam, radius, pieces, { hue, alpha = 1 }) {
  for (const { n, width, before } of pieces) {
    if (before > 0.95) break;
    const at = n.map((v) => v * radius);
    if (hidden(at, cam)) continue;
    const [x, y, z] = cam.to(at);
    // a square across the line of sight, narrower where the ball turns away
    c.globalAlpha = alpha * (z >= 0 ? 1 : 0.4) * (before < 0.5 ? 0.85 : 0.4);
    disc(c, x, y, Math.max(0.62 * width * radius * cam.size, 1), hue);
  }
  c.globalAlpha = 1;
}
/** A mark on the sky, open where it is behind. */
export function drawMark(c, cam, radius, n, { hue, size = 7, text = "", edge, ink, font = 14, alpha = 1, side = 1 }) {
  const at = n.map((v) => v * radius);
  if (hidden(at, cam)) return null;
  const [x, y, z] = cam.to(at);
  c.globalAlpha = alpha * (z >= 0 ? 1 : 0.6);
  polyline(c, [[x - size, y - size], [x + size, y + size]], edge, 5);
  polyline(c, [[x - size, y + size], [x + size, y - size]], edge, 5);
  polyline(c, [[x - size, y - size], [x + size, y + size]], hue, 2.5);
  polyline(c, [[x - size, y + size], [x + size, y - size]], hue, 2.5);
  if (text) {
    c.font = `600 ${font}px ${SANS}`;
    c.textAlign = side > 0 ? "left" : "right";
    c.textBaseline = "middle";
    halo(c, text, x + side * (size + 7), y, edge, ink);
    c.textBaseline = "alphabetic";
  }
  c.globalAlpha = 1;
  return [x, y];
}
export { DEGREE };
