// An invented sky: a band of clouds, a few galaxies and some thousand stars. The same on every visit, and none of it is a photograph.

import { randomFrom } from "../kit/run.js";

const norm = (v) => {
  const n = Math.hypot(...v);
  return v.map((x) => x / n);
};
export const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];

// Directions: x to the right, y up and z ahead of an eye that looks at the middle of the picture.
const at = (right, up) => norm([Math.tan((right * Math.PI) / 180), Math.tan((up * Math.PI) / 180), 1]);

/** The galaxies: where, how wide the patch is that each is painted on (tan of its half), how it leans, and its colours. The first is the one to line up. */
export const GALAXIES = [
  { at: at(0, 0), half: 0.14, lean: 0.55, turn: 0.5, arms: 2, wind: 3.1, core: [255, 232, 190], disc: [150, 186, 255] },
  { at: at(-34, 13), half: 0.075, lean: 0.24, turn: -0.4, arms: 2, wind: 2.6, core: [255, 214, 170], disc: [214, 190, 255] },
  { at: at(27, -17), half: 0.06, lean: 0.9, turn: 1.2, arms: 3, wind: 3.6, core: [255, 240, 214], disc: [160, 226, 235] },
  { at: at(31, 19), half: 0.045, lean: 0.6, turn: 2.2, arms: 0, wind: 0, core: [255, 206, 160], disc: [255, 196, 150] },
].map((g) => {
  const right = norm(cross([0, 1, 0], g.at));
  return { ...g, right, up: cross(g.at, right) };
});
export const PATCH = 256; // pixels a side
const TAU = 2 * Math.PI;

/** Value noise that repeats every `n` cells across. */
function noise(random, n, m = n) {
  const cells = Float32Array.from({ length: n * m }, random);
  return (x, y) => {
    const [i, j] = [Math.floor(x), Math.floor(y)];
    const [u, v] = [x - i, y - j].map((t) => t * t * (3 - 2 * t));
    const c = (a, b) => cells[((((b % m) + m) % m) * n) + (((a % n) + n) % n)];
    return (c(i, j) * (1 - u) + c(i + 1, j) * u) * (1 - v) + (c(i, j + 1) * (1 - u) + c(i + 1, j + 1) * u) * v;
  };
}

/** The patches of all galaxies, one under the other, RGBA with the light in the colours and nothing behind them. */
function patches() {
  const out = new Uint8ClampedArray(4 * PATCH * PATCH * GALAXIES.length);
  GALAXIES.forEach((g, k) => {
    const rough = noise(randomFrom(40 + k), 32);
    const [cos, sin] = [Math.cos(g.turn), Math.sin(g.turn)];
    for (let j = 0, q = 4 * PATCH * PATCH * k; j < PATCH; j++) {
      for (let i = 0; i < PATCH; i++, q += 4) {
        const [u, v] = [(2 * (i + 0.5)) / PATCH - 1, (2 * (j + 0.5)) / PATCH - 1];
        const x = u * cos + v * sin;
        const y = (v * cos - u * sin) / (0.25 + 0.75 * g.lean);
        const r = Math.hypot(x, y);
        const a = Math.atan2(y, x);
        const edge = Math.max(1 - Math.hypot(u, v), 0) ** 0.6;
        const arm = g.arms ? 0.5 + 0.5 * Math.cos(g.arms * (a - g.wind * Math.log(r + 0.04))) : 0.5;
        const grain = 0.55 + 0.9 * rough(16 * x + 16, 16 * y + 16) * rough(8 * x + 9, 8 * y + 7);
        const disc = Math.exp(-r / 0.3) * (0.25 + 1.6 * arm ** 1.6) * grain * edge;
        const core = 1.5 * Math.exp(-((r / 0.085) ** 1.2));
        for (let c = 0; c < 3; c++) out[q + c] = disc * g.disc[c] + core * g.core[c];
        out[q + 3] = 255;
      }
    }
  });
  return out;
}

export const BAND = { width: 1024, height: 512 };
/** Clouds all round the sky, by longitude from −π to π about the axis y and by latitude from below. RGBA. */
function band() {
  const { width, height } = BAND;
  const out = new Uint8ClampedArray(4 * width * height);
  const random = randomFrom(7);
  const all = [14, 28, 56, 112, 224].map((n) => [n, noise(random, n)]);
  const tint = noise(random, 6);
  const pole = norm([0.5, 0.84, 0.12]); // of the band's great circle
  for (let j = 0, q = 0; j < height; j++) {
    const lat = Math.PI * ((j + 0.5) / height - 0.5);
    for (let i = 0; i < width; i++, q += 4) {
      const lon = TAU * ((i + 0.5) / width - 0.5);
      const d = [Math.cos(lat) * Math.sin(lon), Math.sin(lat), Math.cos(lat) * Math.cos(lon)];
      const off = d[0] * pole[0] + d[1] * pole[1] + d[2] * pole[2];
      let [n, amp] = [0, 0.5];
      for (const [cells, f] of all) {
        n += amp * f((i / width) * cells, (j / height) * cells * 0.5);
        amp *= 0.55;
      }
      const light = Math.exp(-((off / 0.26) ** 2)) * Math.max(n - 0.2, 0) ** 1.6 * 330;
      const dark = 1 - 0.75 * Math.exp(-((off / 0.05) ** 2)) * Math.min(Math.max(2.6 * n - 0.9, 0), 1);
      const warm = tint((i / width) * 6, (j / height) * 6);
      out[q] = 3 + light * dark * (0.78 + 0.5 * warm);
      out[q + 1] = 4 + light * dark * 0.8;
      out[q + 2] = 9 + light * dark * (1.25 - 0.45 * warm);
      out[q + 3] = 255;
    }
  }
  return out;
}

/** Stars `{ at, light, colour }`, brightest first. */
function stars(count) {
  const random = randomFrom(1916);
  return Array.from({ length: count }, () => {
    const y = 2 * random() - 1;
    const a = TAU * random();
    const s = Math.sqrt(1 - y * y);
    const warm = random();
    return {
      at: [s * Math.cos(a), y, s * Math.sin(a)],
      light: 0.1 + 0.03 / (0.012 + random()) ** 0.95,
      colour: warm < 0.25 ? [255, 214, 176] : warm < 0.7 ? [255, 250, 240] : [190, 212, 255],
    };
  }).sort((a, b) => b.light - a.light);
}

let made = null;
/** All of it, made the first time that it is asked for. */
export const sky = () => (made ??= { patches: patches(), band: band(), stars: stars(5200) });
