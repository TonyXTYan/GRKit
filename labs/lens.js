// A black hole in front of a sky, to be dragged about. Where each ray came from is GRKit's: crates/grkit-web/src/lens.rs.

import { STORY, choice, define, range } from "./kit/define.js";
import { SERIF, disc, pixels, polyline } from "./kit/draw.js";
import { gentle } from "./kit/gentle.js";
import * as gr from "./kit/gr.js";
import { canvas } from "./kit/pictures.js";
import { photo } from "./kit/style.js";
import { lookOf, looks } from "./parts/gas-settings.js";
import { discAt, discOf, meeting } from "./parts/gas.js";
import { gathering, thick } from "./parts/haze.js";
import { putSky } from "./parts/lens-view.js";
import { GALAXIES, cross, sky } from "./parts/sky.js";
import { HOLE } from "./parts/units.js";

await gr.load();

const DEGREE = Math.PI / 180;
const WIDE = 34; // degrees that the hole can go from the middle
const ROWS = 721; // values of beta that images are kept for
const TARGET = GALAXIES[0].at;
const PACE = 12; // GM/c³ that the gas goes on in a second of the lab's
const LEAST = 2; // GM/c² from the disc's inner edge to its outer one
const LINED = 0.7; // degrees from exactly behind that still look like a ring

const bare = (p) => p.gas === "none";
const toward = (x, y) => {
  const v = [Math.tan(x * DEGREE), Math.tan(y * DEGREE), 1];
  const n = Math.hypot(...v);
  return v.map((c) => c / n);
};
const angle = (a, b) => Math.atan2(Math.hypot(...cross(a, b)), a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
const deg = (v, digits = 1) => `${(v / DEGREE).toFixed(digits)}°`;

/** From how much to how much the frequency of the gas's light is changed, over all that is seen of it: by rays round the hole, closest together along the line on which the
 *  disc lies for somebody near its plane, because there it goes straight at the eye or away from it. */
function shifts({ gas, hole, lens }, straight) {
  const meets = meeting(gas, { hole, edge: straight ? Math.asin(2 / gas.r) : lens.edge, straight });
  const wide = gas.to + 4 < gas.r ? Math.asin((gas.to + 4) / gas.r) : Math.PI / 2;
  const line = cross(gas.axis, hole);
  const u = Math.hypot(...line) > 1e-6 ? line.map((c) => c / Math.hypot(...line)) : [1, 0, 0];
  const w = cross(hole, u);
  let [low, high] = [Infinity, 0];
  for (let k = 0; k < 16; k++) {
    const off = (Math.PI / 2) * ((k + 0.5) / 16) ** 3;
    for (const phi of [off, -off, Math.PI - off, Math.PI + off]) {
      const across = u.map((c, m) => c * Math.cos(phi) + w[m] * Math.sin(phi));
      for (let j = 1; j <= 30; j++) {
        const theta = (wide * j) / 30;
        const d = hole.map((c, m) => c * Math.cos(theta) + across[m] * Math.sin(theta));
        const it = meets(d, across, theta, straight || !(theta > lens.edge) ? 100 : Math.PI - gr.betaOf(lens, theta));
        if (it) [low, high] = [Math.min(low, it[1]), Math.max(high, it[1])];
      }
    }
  }
  return high ? `${low.toFixed(2)} to ${high.toFixed(2)} times its frequency` : null;
}
/** Left to itself the hole goes to and fro along a flat eight, and right across the galaxy in the middle of it. */
const drift = (t) => [26 * Math.sin(0.23 * t - 0.72), 9.5 * Math.sin(0.46 * t - 1.44)];

class Lens {
  t = 0;
  #seen = {};
  #gas = null;
  constructor(p) {
    this.p = p;
  }
  set(p) {
    this.p = p;
    return true;
  }
  advance(by) {
    this.t += by;
  }
  seek(t) {
    this.t = t;
  }
  #disc() {
    const { distance, from, wide } = this.p;
    if (this.#gas?.r !== distance || this.#gas.inner !== from || this.#gas.to !== wide) this.#gas = discOf(distance, from, wide, this.#gas);
    return this.#gas;
  }
  frame() {
    const { p, t } = this;
    if (this.#seen.r !== p.distance) this.#seen = { r: p.distance, lens: gr.lens(p.distance), images: gr.images(p.distance, ROWS) };
    const { lens, images } = this.#seen;
    const [x, y] = p.drift === "on" ? drift(t) : [p.x, p.y];
    const hole = toward(x, y);
    const off = angle(hole, TARGET);
    const [one, two] = [gr.image(p.distance, off, 0), gr.image(p.distance, off, 1)];
    const thin = p.gas === "none" ? null : discAt(this.#disc(), { tilt: p.tilt * DEGREE, roll: p.roll * DEGREE, time: PACE * t, ...lookOf(p) });
    const gas = p.gas === "thick" ? thick(thin, p.high / 100) : thin;
    return { x, y, hole, off, one, two, lens, images, ring: gr.image(p.distance, 0, 0).theta, gas };
  }
}

/** The same picture, which can ask to be drawn once more though nothing has changed: `state.again()`. */
const asking = (picture) => ({
  ...picture,
  live(element, again) {
    const made = picture.live(element);
    let keep = {};
    return { ...made, draw: (state) => made.draw({ ...state, again, keep: (keep = state.keep) }), destroy: () => (clearTimeout(keep.sky?.wait), made.destroy()) };
  },
});
export default define({
  name: "lens",
  title: "A black hole lens",
  tab: "Lens",
  line: "Drag a black hole across the sky, with gas round it or none, and see what is behind it.",
  thumb: { from: 0.5, to: 14.5, seconds: 9 },
  backends: ["js"],
  groups: [["hole", "The hole"], ["gas", "The gas"]],
  params: {
    distance: range("Your distance from the hole", [8, 120, 1], 40, { group: "hole", of: "length", text: (v) => `$${Math.round(v)}\\,GM/c^2$` }),
    light: choice("Light goes", [["bent", "Where gravity bends it"], ["straight", "Straight on"]], "bent", { group: "hole", look: true }),
    gas: choice("Gas round it", [["none", "None"], ["thick", "A thick disc"], ["disc", "A thin disc"]], "none", { group: "gas" }),
    tilt: range("Inclination", [0, 180, 1], 78, { group: "gas", off: bare, text: (v) => `${Math.round(v)}°${v < 3 ? ", face on" : v > 177 ? ", face on from below" : Math.abs(v - 90) < 3 ? ", edge on" : ""}`, note: "The angle between its axis and your line of sight to the hole." }),
    ...looks({ off: bare, thick: (p) => p.gas === "thick", high: 15, place: {
      from: range("It begins at", [6, 16, 0.5], 6, { group: "gas", of: "length", off: bare, text: (v) => `$${v}\\,GM/c^2$`, note: "Closer in than $6\\,GM/c^2$ no circle round a hole without spin is stable, and gas falls in. A disc that begins further out is the same one with its inner part gone." }),
      wide: range("It ends at", [8, 40, 0.5], 18, { group: "gas", of: "length", off: bare, limits: (p) => [Math.max(8, p.from + LEAST), 40], text: (v) => `$${v}\\,GM/c^2$` }),
    } }),
    roll: range("Turned in the picture by", [-180, 180, 1], 0, { group: "gas", off: bare, text: (v) => (Math.round(v) ? `${Math.abs(Math.round(v))}° to the ${v > 0 ? "left" : "right"}` : "nothing"), note: "Turned by 180° and inclined by more than 90° it has its arch on top again, but goes round the other way, with the bright side on the right." }),
    sky: choice("Behind it", [["stars", "Stars and galaxies"], ["grid", "A chequered sky"]], "stars", { group: "hole", look: true }),
    drift: choice("The hole", [["on", "Drifts by itself"], ["off", "Stays where you put it"]], "on", { group: "hole" }),
    x: range("The hole, left to right", [-WIDE, WIDE, 0.1], 0, { advanced: true, off: (p) => p.drift === "on", text: (v) => `${v.toFixed(1)}°` }),
    y: range("The hole, down to up", [-WIDE, WIDE, 0.1], 0, { advanced: true, off: (p) => p.drift === "on", text: (v) => `${v.toFixed(1)}°` }),
    marks: choice("Where the galaxy is", [["on", "Marked"], ["off", "Not marked"]], "on", {
      advanced: true, look: true, note: "The cross is where the galaxy would be seen without the hole. The two circles are where GRKit finds its first two images.",
    }),
  },
  presets: {
    "Line it up": { drift: "off", x: 0, y: 0, light: "bent" },
    "Two images": { drift: "off", x: 7, y: 2.5, light: "bent" },
    "Come close": { distance: 10, light: "bent" },
    "With gas round it": { drift: "off", x: 0, y: 0, light: "bent", gas: "thick", tilt: 78, distance: 30 },
    "A thin disc from its side": { drift: "off", x: 0, y: 0, light: "bent", gas: "disc", tilt: 86, distance: 30 },
    "A wide ring, leaning": { drift: "off", x: 0, y: 0, light: "bent", gas: "thick", from: 10, wide: 32, high: 8, hot: 9000, tilt: 75, roll: 25, distance: 45 },
  },
  units: HOLE,
  clock: { unit: "s", pace: () => 1, step: 0.25, hold: false },
  still: 1.2,
  simulate: (p) => new Lens(p),
  readings: ({ off, one, two, ring, lens, x, y }) => ({
    x, y, off: off / DEGREE, first: one.theta / DEGREE, second: two.theta / DEGREE, ring: ring / DEGREE, shadow: lens.edge / DEGREE, brighter: (one.spread + two.spread) / Math.sin(off),
  }),
  pictures: {
    stage: asking(canvas(draw, {
      hint: "Drag the hole across the sky.",
      label: "The sky with a black hole in front of it: a black disc, and round it the stars and galaxies bent into arcs and rings. With gas, a glowing ring of it lies round the hole, its far side lifted into an arch over the black disc.",
      hand: gentle({ down, move, up, cancel: up, key, cursor: "grab" }, { takes: () => true, near: onHole }), dense: 2,
    })),
    chart: canvas(chart, { label: "From the side: the two ways that the galaxy's light takes round the hole to you." }),
  },
  words: [
    STORY,
    "Drag the hole. Put it right in front of the galaxy, and the galaxy does not vanish: it opens into a ring.",
    "Gas can be put round the hole. It lies about it like the rings of Saturn. The arch over the hole is its far side: light from there is bent over the top to you, and some from its underside comes round below. The side that comes towards you is brighter and bluer.",
    "All of the sky is in this picture at once. Close to the black disc, light from every direction is squeezed into thinner and thinner rings, even from behind you, and the whole sky comes again and again.",
  ],
  tell({ off, one, two, ring, lens, gas, hole }, p) {
    const straight = p.light === "straight";
    const bare = Math.asin(2 / p.distance);
    const near = off < LINED * DEGREE;
    const light = (one.spread + two.spread) / Math.sin(off);
    return {
      story: straight ? `If light went straight on, the hole would be a plain black disc, less than half as wide, and what is behind it would be gone.${gas ? " The gas would be a flat ring, with no arch over the hole." : ""}`
        : near ? "Einstein's ring. The galaxy is exactly behind the hole, and its light comes to you round every side at once."
          : off < 2 * ring ? "You see the galaxy twice: once on its own side, pushed outwards, and once more, small and mirrored, on the far side of the hole."
            : "The hole pushes everything near it outwards. Bring it in front of the bright galaxy.",
      figure: straight ? [deg(2 * bare), "across, if light went straight"] : [deg(2 * ring), "across, the ring that it can make"],
      rows: [
        ["From the hole to the galaxy", deg(off)],
        ["Its images are seen at", straight ? null : near ? `${deg(ring)} all round` : `${deg(one.theta)} and ${deg(two.theta)}`],
        ["Its light was bent by", straight || near ? null : `${deg(one.bend)} and ${deg(two.bend)}`],
        ["Brighter than without the hole", straight ? null : near ? "more than 20 times" : `${light.toFixed(light < 9.95 ? 2 : 0)} times`],
        ["The gas's light comes at", gas?.shifted ? shifts({ gas, hole, lens }, straight) : null],
        ["The black disc is", straight ? null : `${deg(2 * lens.edge)} across`],
        ["and the horizon would be", straight ? null : `${deg(2 * bare)}, were light straight`],
      ],
    };
  },
  leavesOut: "The hole's spin and any motion of your own. Gas that falls in from the inner edge of the disc is not shown. Stars show their first two images alone, without those from light that goes round the hole more often.",
  notes: [
    ["What is computed", "The hole does not spin, and you hover at rest at the distance that is set. Seen from there, a ray depends on one angle only: how far from the middle of the hole you look. GRKit's closed form, one elliptic integral, says where on the sky that ray came from. A table of 1,024 of them makes the picture, and the shader looks each pixel up in it."],
    ["How exact it is", "Between its rows the table is right to 0.0001 radians. The graphics card then works in single precision. Both together move nothing in the picture by more than a thirtieth of a pixel, measured pixel by pixel against the closed form on a software renderer. The documentation has the figures."],
    ["The thin disc", "It lets no light through, and lies round a hole that is fed evenly. Where a ray meets it comes from a table of the ways of light, and the picture shows up to three crossings: the disc itself, its underside, and a thin line at the edge of the black disc. How hot it is at each radius against the hottest follows from the formula of Novikov and Thorne, for a disc that goes in to the last stable orbit at $6\\,GM/c^2$. One that is set to begin further out is that disc with its inner part taken away. It goes round as fast as an orbit there has to, half the speed of light at $6\\,GM/c^2$ for someone hovering beside it, and $c/\\sqrt{r-2}$ at $r\\,GM/c^2$. That and gravity change its frequency by a factor $g$, and a black body of temperature $T$ is then seen as one of $gT$. That gives the colour, and the brightness is that of light of all colours together, which goes as $(gT)^4$. All this is held to GRKit's own disc for spinning holes, set to no spin: radii to 0.003 $GM/c^2$ for 99% of the rays, shifts to 0.1%."],
    ["The thick disc", `The same gas in a layer that one sees into, like that in GRKit's film of a flight through a disc. It thins out with the height as $e^{-z^2/2H^2}$, H being a set share of the radius, and ends at three times H. Towards both its edges it thins out too. Each bit of it sends out the light of a black body as hot as the thin disc is at that radius, and swallows as much as it has to for that: $dI/d\\tau=S-I$ along the bent ray, with the frequency and the lengths that the gas itself has. Straight through the layer the optical depth is ${gr.GAS.DEPTH} unless you change it. In the limit of a flat layer that lets nothing through it is the thin disc. The film's gas was simulated, magnetic fields and all. This one's layer is laid out by hand.`],
    ["What is invented in the gas", "How much of it there is, where it begins and ends, and how hot it is, and with it its colours: real gas this close would shine in the ultraviolet or in X-rays. So are its clumps, which are there so that you can see it go round. Each goes round at the speed for its distance, 12 $GM/c^3$ in a second here, but all are shown where they are at one moment, as if their light took equally long to you."],
    ["What is drawn", "The sky is invented. Stars are points, so the hole changes how bright they are: each is drawn at its first two images, by the brightness that the lens gives it. Galaxies and clouds have an extent and keep the brightness of their surface, but grow and shrink. Colours are as without the hole. At rest at this distance everything would be a few per cent bluer."],
    ["The black disc", "It is neither the gas nor the horizon. Any ray aimed closer than $\\sqrt{27}\\,GM/c^2$ ends in the hole, so far away the disc looks 2.6 times as wide as the horizon would if light went straight."],
  ],
});

// --- the hand ---------------------------------------------------------------------------------------------------------------------
/** tan of half the view across and up. The shorter side has 66 degrees, unless that made the longer one absurd. */
function halves({ w, h }) {
  const least = Math.tan(33 * DEGREE);
  const k = Math.min(least / Math.min(w, h), Math.tan(56 * DEGREE) / Math.max(w, h));
  return [k * w, k * h];
}
const spot = (at, state) => {
  const [a, b] = halves(state);
  return [((2 * at.x) / state.w - 1) * a, (1 - (2 * at.y) / state.h) * b];
};
const bounded = (v) => Math.min(Math.max(v / DEGREE, -WIDE), WIDE);
function onHole(at, state) {
  const [px, py] = spot(at, state);
  const { x, y, ring } = state.frame;
  return Math.hypot(px - Math.tan(x * DEGREE), py - Math.tan(y * DEGREE)) < Math.tan(ring);
}
function down(at, state, view) {
  const [px, py] = spot(at, state);
  const { frame, keep } = state;
  // take hold of the hole where it is touched, and elsewhere bring it to the finger
  const [hx, hy] = [Math.tan(frame.x * DEGREE), Math.tan(frame.y * DEGREE)];
  keep.grip = onHole(at, state) ? [hx - px, hy - py] : [0, 0];
  place([px, py], keep.grip, view);
  return true;
}
const place = ([px, py], [gx, gy], view) => view.set({ drift: "off", x: bounded(Math.atan(px + gx)), y: bounded(Math.atan(py + gy)) });
function move(at, state, view) {
  if (!state.keep.grip) return false;
  place(spot(at, state), state.keep.grip, view);
  return true;
}
function up(at, { keep }) {
  keep.grip = null;
  return true;
}
function key(name, { frame }, view) {
  const by = { ArrowLeft: [-0.5, 0], ArrowRight: [0.5, 0], ArrowUp: [0, 0.5], ArrowDown: [0, -0.5] }[name];
  if (!by) return false;
  const [x, y] = [frame.x + by[0], frame.y + by[1]].map((v) => Math.min(Math.max(v, -WIDE), WIDE));
  view.set({ drift: "off", x, y });
  return true;
}

// --- the picture ------------------------------------------------------------------------------------------------------------------
function draw(c, state) {
  const { frame, params, w, h, keep } = state;
  const theme = photo(state.theme); // a sky is dark on any paper
  const half = halves(state);
  const { hole, lens, images } = frame;
  const straight = params.light === "straight";
  const edge = straight ? Math.asin(2 / params.distance) : lens.edge;
  const side = cross(hole, Math.abs(hole[1]) < 0.9 ? [0, 1, 0] : [1, 0, 0]);
  const long = Math.hypot(...side);
  const across = side.map((v) => v / long);
  const scene = { lens, hole, side: across, half, edge, straight, grid: params.sky === "grid", disc: frame.gas };
  putSky(c, scene, { ...state, keep: (keep.sky ??= {}), pixels });

  /** Where a direction shows, or null. */
  const show = (d) => {
    if (d[2] < 0.05) return null;
    const [x, y] = [d[0] / d[2] / half[0], d[1] / d[2] / half[1]];
    return Math.abs(x) > 1.05 || Math.abs(y) > 1.05 ? null : [((1 + x) * w) / 2, ((1 - y) * h) / 2];
  };
  /** The direction at `theta` from the hole on the side of `d`, or with a negative one on the other side. */
  const beside = (d, theta) => {
    const n = cross(hole, d);
    const s = Math.hypot(...n);
    const u = s > 1e-9 ? cross(n.map((v) => v / s), hole) : across;
    return hole.map((v, k) => Math.cos(theta) * v + Math.sin(theta) * u[k]);
  };

  /** How much the gas lets through of what is seen in the direction `d`, `theta` from the hole, whose light came from `beta`. */
  const meets = frame.gas && (frame.gas.high ? gathering(frame.gas, scene, 0.2) : meeting(frame.gas, scene)); // a star needs no more than about how much of it comes through
  const clear = (d, theta, beta) => {
    if (!meets) return 1;
    const n = cross(hole, d);
    const s = Math.hypot(...n);
    const it = meets(d, s > 1e-9 ? cross(n.map((v) => v / s), hole) : across, theta, Math.PI - beta);
    return !it ? 1 : frame.gas.high ? it[2] : 0;
  };
  if (params.sky === "stars") {
    const small = Math.min(w, h) < 420 ? 0.8 : 1;
    for (const star of sky().stars) {
      const beta = angle(hole, star.at);
      if (straight) {
        if (beta > edge) dot(c, show(star.at), star, 1, small, clear(star.at, beta, beta));
        continue;
      }
      const u = (beta / Math.PI) * (ROWS - 1);
      const i = Math.min(Math.floor(u), ROWS - 2);
      const of = (k) => images[4 * i + k] + (images[4 * i + 4 + k] - images[4 * i + k]) * (u - i);
      const by = 1 / Math.max(Math.sin(beta), 0.004);
      const first = beside(star.at, of(0));
      const at = show(first);
      if (at) dot(c, at, star, of(1) * by, small, clear(first, of(0), beta));
      const second = of(3) * by;
      if (second * star.light > 0.06) {
        const other = beside(star.at, -of(2));
        dot(c, show(other), star, second, small, clear(other, of(2), -beta));
      }
    }
  }

  if (params.marks === "on" && !state.still && params.sky === "stars" && frame.off < 2.6 * frame.ring) {
    const true_ = show(TARGET);
    c.globalAlpha = 0.8;
    if (true_ && frame.off > 0.012) {
      for (const [dx, dy] of [[5, 0], [0, 5]]) polyline(c, [[true_[0] - dx, true_[1] - dy], [true_[0] + dx, true_[1] + dy]], theme.apart[1], 1.5);
      if (!straight) {
        for (const theta of [frame.one.theta, -frame.two.theta]) {
          const it = show(beside(TARGET, theta));
          if (it) disc(c, ...it, 9, null, theme.apart[1], 1.25);
        }
      }
    }
    c.globalAlpha = 1;
  }
}
/** A star: a point of light, larger where there is more of it. `clear` is how much of it comes through the gas. */
function dot(c, at, { light, colour }, times, small, clear) {
  if (!at) return;
  const full = light * times * clear;
  if (full < 0.05) return;
  const r = small * Math.min(0.55 + 0.42 * Math.sqrt(full), 2.6);
  c.globalAlpha = Math.min(0.25 + 0.75 * full, 1);
  c.fillStyle = `rgb(${colour.join(" ")})`;
  if (r < 0.9) return c.fillRect(at[0] - r, at[1] - r, 2 * r, 2 * r);
  c.beginPath();
  c.arc(at[0], at[1], r, 0, 2 * Math.PI);
  c.fill();
  c.globalAlpha = 1;
}

/** From the side, in the plane of the eye, the hole and the galaxy: you at the left, and the light's two ways. */
function chart(c, state) {
  const { frame, params, theme, w, h, keep } = state;
  const { distance } = params;
  const straight = params.light === "straight";
  const name = `${distance} ${frame.off.toFixed(4)} ${straight}`;
  const far = 1.25 * distance;
  if (keep.name !== name) {
    const way = (theta) => gr.path(distance, theta, far, 40);
    Object.assign(keep, { name, ways: straight ? [] : [way(frame.one.theta), way(frame.two.theta)] });
  }
  const size = Math.min((w - 24) / (2.15 * distance), (h - 22) / (0.95 * distance));
  const [x0, y0] = [w / 2 - 0.06 * distance * size, h / 2];
  const at = (x, y) => [x0 + x * size, y0 - y * size];
  const line = (flat, sign) => Array.from({ length: flat.length / 2 }, (_, i) => at(flat[2 * i], sign * flat[2 * i + 1]));
  c.save();
  c.beginPath();
  c.rect(0, 0, w, h);
  c.clip();
  const eye = at(-distance, 0);
  if (straight) polyline(c, [eye, at(far, Math.tan(frame.off) * (far + distance))], theme.strong, 1.5, frame.off < Math.asin(2 / distance) ? [3, 5] : []);
  else {
    // where it seems to come from
    [frame.one.theta, -frame.two.theta].forEach((theta) => polyline(c, [eye, at(-distance + 2.4 * distance * Math.cos(theta), 2.4 * distance * Math.sin(theta))], theme.rule, 1, [2, 4]));
    keep.ways.forEach((way, k) => polyline(c, line(way, k ? -1 : 1), k ? theme.apart[0] : theme.apart[1], 1.75));
  }
  if (frame.gas) {
    // where the disc cuts the plane of this drawing, which holds the eye, the hole and the galaxy
    const n = cross(frame.hole, TARGET);
    const long = Math.hypot(...n);
    const across = long > 1e-9 ? cross(n.map((v) => v / long), frame.hole) : [1, 0, 0];
    const dot = (a, b) => a.reduce((sum, v, k) => sum + v * b[k], 0);
    const turn = Math.atan2(dot(frame.gas.axis, frame.hole), dot(frame.gas.axis, across));
    for (const sign of [1, -1]) polyline(c, [frame.gas.from, frame.gas.to].map((v) => at(-sign * v * Math.cos(turn), sign * v * Math.sin(turn))), theme.apart[2], 3);
  }
  disc(c, ...at(0, 0), Math.max(2 * size, 2.5), "#000000", theme.bar, 1);
  disc(c, ...eye, 4, theme.strong);
  c.restore();
  c.font = `italic 14px ${SERIF}`;
  c.fillStyle = theme.soft;
  c.textAlign = "left";
  c.fillText("you", Math.max(eye[0] - 8, 2), eye[1] + 18);
  c.textAlign = "right";
  c.fillText("to the galaxy", w - 2, h - 4);
}
