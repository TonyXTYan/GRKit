// A black hole in front of a sky, to be dragged about. Where each ray came from is GRKit's: crates/grkit-web/src/lens.rs.

import { STORY, choice, define, range } from "./kit/define.js";
import { SANS, SERIF, disc, pixels, polyline } from "./kit/draw.js";
import { gentle } from "./kit/gentle.js";
import * as gr from "./kit/gr.js";
import { canvas } from "./kit/pictures.js";
import { photo } from "./kit/style.js";
import { putSky } from "./parts/lens-view.js";
import { GALAXIES, cross, sky } from "./parts/sky.js";
import { HOLE } from "./parts/units.js";

await gr.load();

const DEGREE = Math.PI / 180;
const WIDE = 34; // degrees that the hole can go from the middle
const ROWS = 721; // values of beta that images are kept for
const TARGET = GALAXIES[0].at;
const LINED = 0.7; // degrees from exactly behind that still look like a ring
// From the close-up the far image can lie outside the view. Bring both markers back.
const TWO_IMAGES = { drift: "off", x: 7, y: 2.5, distance: 40, light: "bent", sky: "stars", marks: "on", ray: "first" };

const toward = (x, y) => {
  const v = [Math.tan(x * DEGREE), Math.tan(y * DEGREE), 1];
  const n = Math.hypot(...v);
  return v.map((c) => c / n);
};
const angle = (a, b) => Math.atan2(Math.hypot(...cross(a, b)), a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
const deg = (v, digits = 1) => `${(v / DEGREE).toFixed(digits)}°`;

/** Left to itself the hole goes to and fro along a flat eight, and right across the galaxy in the middle of it. */
const drift = (t) => [26 * Math.sin(0.23 * t - 0.72), 9.5 * Math.sin(0.46 * t - 1.44)];

class Lens {
  t = 0;
  #seen = {};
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
  frame() {
    const { p, t } = this;
    if (this.#seen.r !== p.distance) this.#seen = { r: p.distance, lens: gr.lens(p.distance), images: gr.images(p.distance, ROWS) };
    const { lens, images } = this.#seen;
    const [x, y] = p.drift === "on" ? drift(t) : [p.x, p.y];
    const hole = toward(x, y);
    const off = angle(hole, TARGET);
    const [one, two] = [gr.image(p.distance, off, 0), gr.image(p.distance, off, 1)];
    return { x, y, hole, off, one, two, lens, images, ring: gr.image(p.distance, 0, 0).theta };
  }
}

export default define({
  name: "lens",
  title: "A black hole lens",
  tab: "Lens",
  line: "Drag a black hole across the sky and see round it, and what is behind it.",
  thumb: { from: 0.5, to: 14.5, seconds: 9 },
  backends: ["js"],
  linkedChart: true,
  oneRow: true,
  // The first useful comparison is available on the sky, without hunting through the settings.
  buttons: [{ label: "Find two images", main: true, set: () => ({ ...TWO_IMAGES }) }],
  params: {
    distance: range("Your distance from the hole", [8, 120, 1], 40, { of: "length", text: (v) => `$${Math.round(v)}\\,GM/c^2$` }),
    light: choice("Light goes", [["bent", "Where gravity bends it"], ["straight", "Straight on"]], "bent", { look: true }),
    ray: choice("Trace the image", [["first", "Image 1 · near side"], ["second", "Image 2 · far side"]], "first", { look: true, off: (p) => p.light === "straight" }),
    sky: choice("Behind it", [["stars", "Stars and galaxies"], ["grid", "A chequered sky"]], "stars", { look: true }),
    drift: choice("The hole", [["on", "Drifts by itself"], ["off", "Stays where you put it"]], "on"),
    x: range("The hole, left to right", [-WIDE, WIDE, 0.1], 0, { advanced: true, off: (p) => p.drift === "on", text: (v) => `${v.toFixed(1)}°` }),
    y: range("The hole, down to up", [-WIDE, WIDE, 0.1], 0, { advanced: true, off: (p) => p.drift === "on", text: (v) => `${v.toFixed(1)}°` }),
    marks: choice("Where the galaxy is", [["on", "Marked"], ["off", "Not marked"]], "on", {
      advanced: true, look: true, note: "The cross is where the galaxy would be seen without the hole. The two circles are where GRKit finds its first two images.",
    }),
  },
  presets: {
    "Line it up": { drift: "off", x: 0, y: 0, light: "bent" },
    "Two images": TWO_IMAGES,
    "Come close": { distance: 10, light: "bent" },
  },
  units: HOLE,
  clock: { unit: "s", pace: () => 1, step: 0.25, hold: false },
  still: 1.2,
  simulate: (p) => new Lens(p),
  readings: ({ off, one, two, ring, lens, x, y }) => ({
    x, y, off: off / DEGREE, first: one.theta / DEGREE, second: two.theta / DEGREE, ring: ring / DEGREE, shadow: lens.edge / DEGREE, brighter: (one.spread + two.spread) / Math.sin(off),
  }),
  pictures: {
    stage: canvas(draw, {
      hint: "Drag the hole across the sky. Tap a numbered image to follow its ray.",
      label: "The sky with a black hole in front of it: a black disc, and round it the stars and galaxies bent into arcs and rings.",
      hand: gentle({ down, move, up, cancel: up, key, cursor: "grab" }, { takes: () => true, near: onHole }), dense: 2,
    }),
    chart: canvas(chart, { label: "From the side: both computed light paths from you, round the hole and towards the sky. The selected image is shown in colour." }),
  },
  words: [
    STORY,
    "Find two images to compare their paths, or drag the hole yourself. Tap either numbered image (or choose it in Trace the image); its matching path is highlighted in the side view below the sky. Switch to straight light to compare what would be seen without bending. Drag the hole right in front of the galaxy and the two images open into a ring.",
    "All of the sky is in this picture at once. Close to the black disc, light from every direction is squeezed into thinner and thinner rings, even from behind you, and the whole sky comes again and again.",
  ],
  tell({ off, one, two, ring, lens }, p) {
    const straight = p.light === "straight";
    const bare = Math.asin(2 / p.distance);
    const near = off < LINED * DEGREE;
    const light = (one.spread + two.spread) / Math.sin(off);
    const selected = p.ray === "second" ? two : one;
    const selectedName = p.ray === "second" ? "Image 2 · far side" : "Image 1 · near side";
    return {
      story: straight ? "If light went straight on, the hole would be a plain black disc, less than half as wide, and what is behind it would be gone."
        : near ? "Einstein's ring. With the galaxy nearly aligned behind the hole, its images merge visually; at exact alignment its light comes round every side at once."
          : off < 2 * ring ? "You see the galaxy twice: once on its own side, pushed outwards, and once more, small and mirrored, on the far side of the hole."
            : "The hole pushes everything near it outwards. Bring it in front of the bright galaxy.",
      figure: straight ? [deg(2 * bare), "across, if light went straight"] : [deg(2 * ring), "across, the ring that it can make"],
      rows: [
        ["Tracing", straight ? "Choose bent light to follow an image" : near ? "A ray around the ring" : selectedName],
        ["From the hole to the galaxy", deg(off)],
        ["Its images are seen at", straight ? null : near ? `${deg(ring)} all round` : `${deg(one.theta)} and ${deg(two.theta)}`],
        ["Its light was bent by", straight || near ? null : `${deg(one.bend)} and ${deg(two.bend)}`],
        ["Selected ray arrives at", straight || near ? null : deg(selected.theta)],
        ["Selected ray bends by", straight || near ? null : deg(selected.bend)],
        ["Brighter than without the hole", straight ? null : near ? "more than 20 times" : `${light.toFixed(light < 9.95 ? 2 : 0)} times`],
        ["The black disc is", straight ? null : `${deg(2 * lens.edge)} across`],
        ["and the horizon would be", straight ? null : `${deg(2 * bare)}, were light straight`],
      ],
    };
  },
  notes: [
    ["What is computed", "The hole does not spin, and you hover at rest at the distance that is set. Seen from there, a ray depends on one angle only: how far from the middle of the hole you look. GRKit's closed form, one elliptic integral, says where on the sky that ray came from. A table of 1,024 of them makes the picture, and the shader looks each pixel up in it."],
    ["How exact it is", "Between its rows the table is right to 0.0001 radians. The graphics card then works in single precision. Both together move nothing in the picture by more than a thirtieth of a pixel, measured pixel by pixel against the closed form on a software renderer. The documentation has the figures."],
    ["What is drawn", "The sky is invented. Stars are points, so the hole changes how bright they are: each is drawn at its first two images, by the brightness that the lens gives it. Galaxies and clouds have an extent and keep the brightness of their surface, but grow and shrink. Colours are as without the hole. At rest at this distance everything would be a few per cent bluer."],
    ["The black disc", "It is not the horizon. Any ray aimed closer than $\\sqrt{27}\\,GM/c^2$ ends in the hole, so far away the disc looks 2.6 times as wide as the horizon would if light went straight."],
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
// Use the same position for painting and picking, including badges moved in from the edge.
const badge = ([x, y], { w, h }) => [
  Math.max(10, Math.min(w - 10, x + (x > w - 46 ? -16 : 16))),
  Math.max(10, Math.min(h - 10, y - 12)),
];
// Direct hits on numbered badges take precedence over expanded touch targets.
function pickImage(at, state) {
  const { keep, params, frame } = state;
  if (params && (params.light === "straight" || params.marks !== "on" || params.sky !== "stars")) return -1;
  if (frame.off < LINED * DEGREE || state.still) return -1;
  const distance = ([x, y]) => Math.hypot(at.x - x, at.y - y);
  const hits = (keep.images ?? []).flatMap((point, i) => {
    if (!point) return [];
    const centre = distance(point), label = distance(badge(point, state));
    if (label <= 9) return [{ i, score: label, priority: 0 }];
    if (centre <= (at.touch ? 22 : 15) || label <= (at.touch ? 18 : 11)) {
      return [{ i, score: Math.min(centre, label), priority: 1 }];
    }
    return [];
  });
  return hits.sort((a, b) => a.priority - b.priority || a.score - b.score || a.i - b.i)[0]?.i ?? -1;
}
function onHole(at, state) {
  const [px, py] = spot(at, state);
  const { x, y, ring } = state.frame;
  return Math.hypot(px - Math.tan(x * DEGREE), py - Math.tan(y * DEGREE)) < Math.tan(ring);
}
function down(at, state, view) {
  const [px, py] = spot(at, state);
  const { frame, keep } = state;
  // The two labelled images are targets in their own right. Keep the sky and clock where they were.
  const pick = pickImage(at, state);
  if (pick >= 0) {
    keep.grip = null;
    view.pause();
    view.set({ ray: pick ? "second" : "first" });
    return true;
  }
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
  const scene = { lens, hole, side: across, half, edge, straight, grid: params.sky === "grid" };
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

  if (params.sky === "stars") {
    const small = Math.min(w, h) < 420 ? 0.8 : 1;
    for (const star of sky().stars) {
      const beta = angle(hole, star.at);
      if (straight) {
        if (beta > edge) dot(c, show(star.at), star, 1, small);
        continue;
      }
      const u = (beta / Math.PI) * (ROWS - 1);
      const i = Math.min(Math.floor(u), ROWS - 2);
      const of = (k) => images[4 * i + k] + (images[4 * i + 4 + k] - images[4 * i + k]) * (u - i);
      const by = 1 / Math.max(Math.sin(beta), 0.004);
      dot(c, show(beside(star.at, of(0))), star, of(1) * by, small);
      const second = of(3) * by;
      if (second * star.light > 0.06) dot(c, show(beside(star.at, -of(2))), star, second, small);
    }
  }

  keep.images = null;
  if (state.still || params.sky !== "stars" || params.marks !== "on" || frame.off < LINED * DEGREE) return;
  const source = show(TARGET);
  if (!source) return;
  const selected = params.ray === "second" ? 1 : 0;
  // The cross stays behind the moving lens. The two images lie on opposite sides of it.
  for (const [dx, dy] of [[5, 0], [0, 5]]) {
    polyline(c, [[source[0] - dx, source[1] - dy], [source[0] + dx, source[1] + dy]], theme.soft, 1.5);
  }
  if (straight) return; // keep the unlensed source cross in the straight-light comparison
  keep.images = [frame.one.theta, -frame.two.theta].map((theta) => show(beside(TARGET, theta)));
  keep.images.forEach((point, i) => {
    if (!point) return;
    const [x, y] = point, active = i === selected, colour = theme.apart[i ? 0 : 1];
    // A dark keyline keeps the ring readable over the brightest part of an arc.
    disc(c, x, y, active ? 13 : 9, null, theme.paper, active ? 4.5 : 3.25);
    disc(c, x, y, active ? 13 : 9, null, active ? colour : theme.soft, active ? 2.5 : 1.25);
    const [tx, ty] = badge(point, state);
    disc(c, tx, ty, 9, active ? colour : theme.paper, active ? theme.paper : theme.soft, 1.25);
    c.font = `bold 12px ${SANS}`;
    c.textAlign = "center";
    c.fillStyle = active ? theme.paper : theme.ink;
    c.fillText(String(i + 1), tx, ty + 4);
  });
}
/** A star: a point of light, larger where there is more of it. */
function dot(c, at, { light, colour }, times, small) {
  if (!at) return;
  const full = light * times;
  if (full < 0.05) return;
  const r = small * Math.min(0.55 + 0.42 * Math.sqrt(full), 2.6);
  c.globalAlpha = Math.min(0.25 + 0.75 * full, 1);
  c.fillStyle = `rgb(${colour.join(" ")})`;
  if (r < 0.9) c.fillRect(at[0] - r, at[1] - r, 2 * r, 2 * r);
  else {
    c.beginPath();
    c.arc(at[0], at[1], r, 0, 2 * Math.PI);
    c.fill();
  }
  c.globalAlpha = 1;
}

/** From the side, in the plane of the eye, the hole and the galaxy: you at the left, and the light's two ways. */
function chart(c, state) {
  const { frame, params, theme, w, h, keep } = state;
  const { distance } = params;
  const straight = params.light === "straight";
  const selected = params.ray === "second" ? 1 : 0;
  const name = `${distance} ${frame.off.toFixed(7)}`;
  const far = 1.25 * distance;
  const straightEnd = Math.tan(frame.off) * (far + distance);
  if (keep.name !== name) {
    const way = (theta) => gr.path(distance, theta, far, 40);
    const ways = [way(frame.one.theta), way(frame.two.theta)];
    // One aspect-preserving fit for both modes. Include both actual paths, the hole and
    // the unbent comparison so toggling straight light does not change the camera.
    const bounds = [-distance, far, -2, Math.max(2, straightEnd)];
    ways.forEach((path, k) => {
      for (let i = 0; i < path.length; i += 2) {
        const [x, y] = [path[i], k ? -path[i + 1] : path[i + 1]];
        bounds[0] = Math.min(bounds[0], x);
        bounds[1] = Math.max(bounds[1], x);
        bounds[2] = Math.min(bounds[2], y);
        bounds[3] = Math.max(bounds[3], y);
      }
    });
    Object.assign(keep, { name, ways, bounds });
  }
  const [left, right, bottom, top] = keep.bounds;
  const size = Math.min(Math.max(1, w - 28) / (right - left), Math.max(1, h - 57) / (top - bottom));
  const [x0, y0] = [(w - (left + right) * size) / 2, (h + 37 - 20 + (top + bottom) * size) / 2];
  const at = (x, y) => [x0 + x * size, y0 - y * size];
  const line = (flat, sign) => Array.from({ length: flat.length / 2 }, (_, i) => at(flat[2 * i], sign * flat[2 * i + 1]));
  c.save();
  c.beginPath();
  c.rect(0, 0, w, h);
  c.clip();
  const eye = at(-distance, 0);
  if (straight) polyline(c, [eye, at(far, straightEnd)], theme.strong, 1.5, frame.off < Math.asin(2 / distance) ? [3, 5] : []);
  else {
    // where it seems to come from
    [frame.one.theta, -frame.two.theta].forEach((theta) => polyline(c, [eye, at(-distance + 2.4 * distance * Math.cos(theta), 2.4 * distance * Math.sin(theta))], theme.rule, 1, [2, 4]));
    keep.ways.forEach((way, k) => {
      const colour = theme.apart[k ? 0 : 1];
      if (k === selected) {
        c.globalAlpha = 0.28;
        polyline(c, line(way, k ? -1 : 1), colour, 7);
        c.globalAlpha = 1;
      }
      polyline(c, line(way, k ? -1 : 1), colour, k === selected ? 3 : 1.25, k === selected ? [] : [3, 5]);
      const end = way.length - 2;
      if (end >= 0) disc(c, ...at(way[end], (k ? -1 : 1) * way[end + 1]), k === selected ? 4 : 2.5, colour);
    });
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
  if (!straight) {
    const colour = theme.apart[selected ? 0 : 1];
    c.font = `bold 12px ${SANS}`;
    c.textAlign = "left";
    c.fillStyle = colour;
    c.fillText(frame.off < LINED * DEGREE ? "EINSTEIN RING" : `TRACING · IMAGE ${selected + 1}`, 8, 16);
    c.font = `12px ${SANS}`;
    c.fillStyle = theme.soft;
    c.fillText(`${deg(frame.off < LINED * DEGREE ? frame.ring : selected ? frame.two.theta : frame.one.theta)} from the hole`, 8, 32);
    // On small screens the trace and its angle are enough; on wider ones show both keys as well.
    if (frame.off >= LINED * DEGREE && w >= 290) {
      c.textAlign = "right";
      [0, 1].forEach((k) => {
        c.fillStyle = theme.apart[k ? 0 : 1];
        c.font = `${k === selected ? "bold " : ""}12px ${SANS}`;
        c.fillText(k ? "2 · far side" : "1 · near side", w - 8, 16 + 16 * k);
      });
    }
  } else {
    c.textAlign = "left";
    c.font = `bold 12px ${SANS}`;
    c.fillStyle = theme.strong;
    c.fillText("STRAIGHT LIGHT", 8, 16);
  }
}
