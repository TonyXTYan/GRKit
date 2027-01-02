// Gas round two black holes, from above: bodies that only fall, each on its own way through the space round both. All of it comes from GRKit: crates/grkit-web/src/falling.rs, and
// behind it falling.rs and nested.rs of the crate grkit-methods. Where the browser lets a worker have the graphics card, parts/fall-gpu.js does the same there for many more bodies.

import { STORY, choice, define, range } from "./kit/define.js";
import { SANS, disc, pixels, polyline } from "./kit/draw.js";
import { gentle } from "./kit/gentle.js";
import * as gr from "./kit/gr.js";
import { canvas } from "./kit/pictures.js";
import { Falling } from "./parts/fall-gpu.js";
import { HOLE } from "./parts/units.js";

await gr.load();

const LOBE = 0.9; // of its Roche lobe is how far a small disc reaches at first, as in the lab where two holes merge
const TRUST = 8; // GM/c² between the holes, below which their space is an illustration
const SIZES = { js: [270, 180], webgpu: [768, 512] }; // points of a map
/** Bodies that come together, from the first on: what a processor and a card begin with and may come to. */
const BATCHES = { js: [1024, 1024, 2048, 4096, 8192, 16384, 32768], webgpu: [16384, 49152, 65536, 131072, 262144, 524288] };
if (typeof document === "undefined" && typeof WorkerGlobalScope === "undefined") BATCHES.js[0] = 24576; // a picture for print or a film, which nobody waits for
const MANY = { few: 1, some: 3, many: 99 };
const BUSY = { js: 16, webgpu: 12 }; // milliseconds that a picture may take while it plays
const RESTING = 120; // and a stretch of work once it stands still

const LEAP = 40; // GM/c³ that all bodies go at once

const asked = (p) => ({
  ratio: p.ratio, rounds: p.rounds, held: p.orbit === "held", against: p.way === "against",
  lobe: LOBE, ring: [p.gap, Math.max(p.gap + 0.5, 4)],
});
const sightOf = (p, by) => ({ middle: p.middle, turning: p.turning === "on", half: p.half, size: SIZES[by] });

/** The graphics card, asked for once. Null where there is none, or only a program that plays one. */
const device = () => (device.it ??= (async () => {
  try {
    const adapter = await globalThis.navigator?.gpu?.requestAdapter({ powerPreference: "high-performance" });
    if (!adapter || (adapter.isFallbackAdapter ?? adapter.info?.isFallbackAdapter)) return null;
    return await adapter.requestDevice();
  } catch {
    return null;
  }
})());

/** GRKit's own bodies, behind the same calls as the card's. */
class Own {
  by = "js";
  batches = [];
  add(n) {
    const batch = { id: gr.fallAdd(n), n };
    this.batches.push(batch);
    return batch;
  }
  go({ id }, t, most) {
    return gr.fallGo(id, t, most);
  }
  look(many, t, sight) {
    return gr.fallLook(many, t, sight);
  }
  get count() {
    return this.batches.reduce((n, b) => n + b.n, 0);
  }
  destroy() {}
}

class Gas {
  t = 0;
  shown = null; // what there is at `t`, or null while that has to be worked out
  ready_ = 0; // batches that have come to where the others are
  rest = 0; // how often it has been asked for the time where it is
  constructor(p) {
    this.p = p;
    this.asked = asked(p);
    this.facts = gr.fall(this.asked, true);
    this.first = gr.fallHoles(0).apart;
    this.end = this.facts.long;
    if (p.by === "js" || !globalThis.navigator?.gpu) this.#use(new Own());
  }
  #use(on) {
    this.#mine(); // the bodies begin in this run, and another view may have begun its own while the card was asked for
    this.on = on;
    on.mine = () => this.#mine();
    this.sizes = BATCHES[on.by ?? "webgpu"].slice(0, MANY[this.p.many] ?? 99);
    this.on.add(this.sizes[0]);
  }
  async #find() {
    const it = await device();
    let on = new Own();
    if (it) {
      try {
        on = Object.assign(await Falling.make(it), { by: "webgpu" });
      } catch (e) {
        console.warn(`The graphics card does not do this, so GRKit goes on by itself. ${e.message}`);
      }
    }
    this.#use(on);
  }
  /** GRKit has one run at a time. If another picture has begun one meanwhile, this one begins anew. */
  #mine() {
    if (gr.fallFacts() === this.facts) return;
    this.facts = gr.fall(this.asked, true);
    if (this.on?.by !== "js") return; // a card has its bodies for itself
    this.ready_ = 0;
    this.#use(new Own());
  }
  /** How fast it plays: a round of the holes takes about as long wherever they are, but the last ones go by more slowly. */
  get pace() {
    this.#mine();
    const { omega } = gr.fallHoles(this.t);
    return (2 * Math.PI) / Math.max(omega, this.facts.omega) / (1.9 * Math.min(Math.sqrt(Math.max(omega / this.facts.omega, 1)), 3));
  }
  set(p, changed) {
    if (changed.some((k) => !["middle", "turning", "half"].includes(k))) return false;
    this.p = p;
    this.rest = 0;
    this.shown = null;
    return true;
  }
  advance(by) {
    this.t = Math.min(this.t + by, this.end);
    this.rest = 0;
    this.shown = null;
  }
  seek(t) {
    this.rest = t === this.t ? this.rest + 1 : 0;
    this.t = t;
    this.shown = null;
  }
  /** Brings the bodies to `t` and looks at them. Those that are not there yet come nearer meanwhile, for as long as there is time. */
  *#work() {
    this.#mine();
    const { on, t, rest } = this;
    const from = performance.now();
    const spent = () => performance.now() - from;
    // after a leap the first few bodies go ahead, and the others follow
    if (!this.ready_ || t - on.batches[0].t > LEAP || t < on.batches[0].t) this.ready_ = 1;
    for (const batch of on.batches.slice(0, this.ready_)) {
      while (on.go(batch, t));
      batch.t = t;
    }
    const sight = sightOf(this.p, on.by);
    let it = yield on.look(this.ready_, t, sight);
    const most = rest ? RESTING : BUSY[on.by];
    this.took = spent();
    let more = false;
    for (;;) {
      this.#mine();
      // one more batch than takes part, if there is time for it: it has to come from the beginning
      const k = this.ready_;
      if (k >= this.sizes.length) break;
      const worth = rest || this.took * (1 + this.sizes[k] / on.count) < most;
      more = true; // while it stands still there is time for them
      if (!worth) break;
      if (spent() > most) break;
      if (on.batches.length === k) on.add(this.sizes[k]);
      const left = on.go(on.batches[k], t, on.by === "js" ? Math.max(Math.round(20000 / this.sizes[k]), 1) : 16);
      if (on.by === "webgpu") yield on.device.queue.onSubmittedWorkDone();
      this.#mine();
      if (!left) {
        on.batches[k].t = t;
        this.ready_ = k + 1;
        it = yield on.look(this.ready_, t, sight);
      }
    }
    this.shown = { ...it, more, by: on.by };
  }
  /** A promise of the next frame while it is being worked out, or null where nothing has to be waited for. */
  get pending() {
    if (this.shown) return null;
    if (!this.on) return this.#find().then(() => through(this.#work()));
    return through(this.#work());
  }
  frame() {
    if (!this.shown && this.on?.by === "js") through(this.#work());
    this.#mine();
    const { t, facts, p } = this;
    const now = gr.fallHoles(t);
    const sight = sightOf(p, this.shown?.by ?? "js");
    return { t, from: facts.from, first: this.first, ...now, ...this.shown, facts, held: this.asked.held, sight, frame: gr.fallFrame(t, sight), spare: [] };
  }
  destroy() {
    this.on?.destroy();
  }
}
/** Works through a generator that yields what may be a promise. Null if nothing had to be waited for. */
function through(work, value) {
  for (;;) {
    const { done, value: next } = work.next(value);
    if (done) return null;
    if (next?.then) return next.then((v) => through(work, v));
    value = next;
  }
}

// --- words --------------------------------------------------------------------------------------------------------------------------
const GASES = ["the heavier hole's disc", "the lighter hole's disc", "the ring"];
const percent = (v) => (v > 0 && v < 0.0005 ? "under 0.1%" : `${(100 * v).toFixed(v < 0.0995 ? 1 : 0)}%`);
const long = (v, n = v < 9.95 ? 1 : 0) => `$${v.toFixed(n)}\\,GM/c^2$`;
const merged = ({ from, t, held }) => !held && from + t > 0;
/** What is left of each small disc beside its own hole. */
const own = ({ where }) => [where[0][0], where[1][1]];

function story(frame) {
  const { t, where, apart, first, held, facts } = frame;
  if (!where) return "";
  const left = Math.max(...own(frame));
  const rounds = (t * facts.omega) / (2 * Math.PI);
  if (merged(frame)) return "One hole is left, in an empty room. The ring had no time to follow: gas that only falls stays on its orbit.";
  if (rounds < 0.6) return "The gas starts out in even circles. Now both holes begin to pull at it.";
  if (rounds < 3) return "The holes sweep the ring's inner edge clear. Each throws gas out and draws a stream in, and the streams wind up into spirals.";
  if (left < 0.02 && !held) return "No orbit round one hole is safe from the other one's tides any more. The small discs are gone, swallowed or torn off.";
  if (!held && apart < 0.75 * first) return "The holes close in, and the room for a small disc closes with them: from outside by the tides, from inside by the last stable orbit.";
  if (held) return "Held apart, the holes keep a gap about twice as wide as they are far from each other. What is left on either side of it goes round for good.";
  return "A gap has opened. Inside it each hole keeps a small disc, squeezed by the other one's tides, and only few bodies cross from one to the other.";
}

export default define({
  name: "gas",
  title: "Gas round two black holes",
  tab: "Gas",
  line: "Two black holes clear a gap in the gas round them and wear each other's discs down.",
  thumb: { from: 0, to: 2600, seconds: 11, params: { half: 44 } },
  backends: ["js"],
  heavy: true,
  limit: 1000,
  params: {
    ratio: range("One hole weighs", [1, 10, 0.1], 1, { log: true, text: (v) => (v < 1.05 ? "as much as the other" : `${v.toFixed(1)} times the other`) }),
    orbit: choice("The holes", [["falling", "Fall together"], ["held", "Stay apart"]], "falling"),
    way: choice("The gas goes round", [["with", "With them"], ["against", "Against them"]], "with"),
    half: range("How much is shown", [6, 80, 1], 46, { log: true, of: "length", is: (v) => 2 * v, text: (v) => `${Math.round(2 * v)} $GM/c^2$ from top to bottom` }),
    middle: choice("In the middle", [["both", "Both"], ["heavier", "One hole"], ["lighter", "The other"]], "both"),
    turning: choice("The picture", [["off", "Stands still"], ["on", "Turns with them"]], "off"),
    gap: range("The ring begins at", [0.8, 3, 0.1], 1.2, { advanced: true, text: (v) => `${v.toFixed(1)} times their distance`, note: "Closer than about twice the distance no orbit round both lasts, so the holes clear it. Begin it farther out, and they find little to do." }),
    rounds: range("Begins", [6, 40, 1], 20, { advanced: true, text: (v) => `${Math.round(v)} rounds before the peak`, note: "More rounds are a wider start. The holes of the other lab about them begin at 8." }),
    many: choice("Bodies", [["auto", "As many as there is time for"], ["few", "Few"], ["some", "Some"]], "auto", { advanced: true, note: "They come in batches, which need nothing of each other. So it begins at once with few, and more join in as they catch up. While the picture stands still they go on coming." }),
    by: choice("Worked out by", [["auto", "Graphics card, if there is one"], ["js", "GRKit on the processor"]], "auto", { advanced: true, note: "The card does it in single precision for up to a million bodies. Both give the same picture, to about a hundredth of the gas." }),
  },
  presets: {
    "Two alike": { ratio: 1, orbit: "falling", way: "with", half: 46, middle: "both", turning: "off", gap: 1.2 },
    "Beside one of them": { ratio: 1, half: 10, middle: "heavier", turning: "on" },
    "Turning with them": { half: 30, middle: "both", turning: "on" },
    "Four to one": { ratio: 4, half: 46, middle: "both" },
    "Against the orbit": { ratio: 1, way: "against", half: 46, middle: "both" },
    "Kept apart": { ratio: 1, orbit: "held", half: 46, middle: "both" },
  },
  units: HOLE,
  clock: { unit: "$GM/c^3$", real: { unit: "$GM/c^3$", of: "time", per: () => 1 }, pace: (p, run) => run.pace, step: 40, rest: 2 },
  scrub: { step: 2, label: "Time", text: (t) => `$${Math.round(t)}\\,GM/c^3$` },
  still: 620,
  simulate: (p) => new Gas(p),
  readings: ({ t, apart, where, count }) => ({ t, apart, count, where }),
  pictures: {
    stage: canvas(draw, {
      label: "Two black holes from straight above, each with a small disc of gas, and a wide ring of gas round both. The holes clear a gap in it and draw spiral streams.",
      hint: "Drag up or down to come closer.",
      hand: gentle({ down, move, up, cancel: up, key, cursor: "ns-resize" }, { takes: () => true }),
    }),
    chart: canvas(chart, { label: "How much gas there is at each distance from the middle, and how much there was at the start." }),
  },
  words: [
    STORY,
    "Each hole pulls at the other one's gas. The discs themselves hardly notice each other: even a well-fed one weighs less than a hundred-millionth of its hole.",
    "This gas only falls. It has no pressure, so its streams pass through each other where real ones would collide and heat up. Pairs of some tens of Suns, like the ones whose waves have been heard, probably have no gas left at all. Pairs of millions of Suns in the middle of galaxies may.",
  ],
  tell(frame, p, say) {
    const { where, apart, facts, count, by } = frame;
    if (!where) return { story: "" };
    const gone = merged(frame);
    const len = (v) => say(v, "length", long(v));
    const disc = (k) => {
      const [from, to] = facts.discs[k];
      return to > from ? `${percent(where[k][k])} of it` : "no room for one";
    };
    const crossed = where[0][1] + where[1][0];
    return {
      story: story(frame),
      figure: [percent((where[0][3] + where[0][4] + where[1][3] + where[1][4]) / 2), "of the small discs is inside the holes"],
      key: "Colour tells where gas was at the start: blue and orange round the holes, green in the ring. How bright it is goes by the logarithm of how much there is.",
      rows: [
        ["Between the holes", gone ? "nothing: they are one" : len(apart)],
        ["Left round the heavier", gone ? null : disc(0)],
        ["Left round the lighter", gone ? null : disc(1)],
        ["Has changed sides", gone || crossed === 0 ? null : `${percent(crossed / 2)} of both discs`],
        ["From the ring, swallowed", percent(where[2][3] + where[2][4])],
        ["Thrown out for good", percent(where[2][5])],
        ["Last stable orbits at", gone ? null : facts.discs.map(([from]) => len(from)).join(" and ")],
        ["Bodies", `${count.toLocaleString("en-AU")}, by ${by === "webgpu" ? "the graphics card" : "the processor"}`],
      ],
    };
  },
  notes: [
    ["What is computed", "Every body is a test particle on a geodesic of the space round both holes, in the plane of their orbit. Round one hole that is Schwarzschild's exact solution. Each body takes steps of its own by Runge and Kutta's rule of fourth order, a tenth of a radian of the nearest circular orbit at most."],
    ["The space round two holes", "Nobody has a formula for it. Here each hole is put into the field of the other one, where clocks go slower, rulers are longer and space is dragged along. That solves Einstein's equations to about a thousandth of the curvature near the holes at the beginning, twenty times better than if their two fields are just added up, and that difference decides: added up, the small discs would fall apart at once. Nearer than about $8\\,GM/c^2$ to each other it is an illustration. The orbit is that of the lab where two black holes merge, without spin."],
    ["Why the small discs wear down", "A circle round one hole lasts only out to about 0.27 of the distance to an equal one: beyond, the tides pull bodies off it. Inwards it lasts to the last stable orbit, $6\\,Gm/c^2$ round a hole of mass $m$. As the holes close in the two edges meet, for equal holes at about $11\\,GM/c^2$, and nothing can go round any more. In simulations with real gas small discs hold out a little longer, because pressure and the gas that streams in keep filling them."],
    ["Why there is a gap", "Round both holes a circle lasts only from about twice their distance on. Nearer in, each pass of a hole tugs at a body at the same places of its orbit, and it is flung out or falls in. As the holes fall together their gap would shrink, but this gas has nothing that would bring it inwards, so the ring stays where it was."],
    ["How much gas weighs", "A disc holds what is fed to it in the time that it takes to drift through. For a million Suns fed at a tenth of the most that their own light allows, that comes to between $10^{-10}$ and $10^{-8}$ of the hole's mass. So the gas pulls at nothing here, and one run holds for any amount of it."],
    ["What it was checked against", "Orbits round one hole agree with GRKit's closed form to a ten-thousandth of a radian a round. With the holes held apart each body keeps Jacobi's constant to seven digits. Far from light's speed the widest and the narrowest stable circles are those that Holman and Wiegert found in 1999 for planets of double stars, for three ratios of the masses. The graphics card, in single precision, and the processor, in double, agree on the gas of every place to about a hundredth, and most of that is how they blur it."],
    ["What is left out", "Pressure, heat, friction and magnetic fields, and so shocks, and the slow drift by which real gas feeds the holes. The holes' spins. That gas may be tilted against the orbit. And the picture shows where everything is at one moment: light would bring news of the far side later than of the near one."],
  ],
});

// --- the picture ------------------------------------------------------------------------------------------------------------------
/** Where the map lies: its middle, and points to a GM/c². */
function lie({ w, h, room, frame, params }) {
  const tall = h - room;
  const size = tall / (2 * params.half);
  return { x: w / 2, y: tall / 2, size, tall, frame: frame.frame };
}
const at = (f, x, y) => {
  const [dx, dy] = [x - f.frame.middle[0], y - f.frame.middle[1]];
  const [c, s] = f.frame.turned;
  return [f.x + f.size * (dx * c + dy * s), f.y - f.size * (dy * c - dx * s)];
};
function bytes(hex) {
  return [1, 3, 5].map((k) => parseInt(hex.slice(k, k + 2), 16));
}
/** The map in colours: the hue from whose gas it is, and the brightness from how much, evenly in its logarithm. */
function paint(data, { map }, theme) {
  const [[a, b, c], paper] = [theme.apart.map(bytes), bytes(theme.paper)];
  // for each brightness how much of the hue there is, and how much white
  const inks = (paint.inks ??= Float32Array.from({ length: 4096 }, (_, k) => (k / 4095) ** 1.6));
  for (let k = 0, j = 0; k < map.length; k++, j += 4) {
    const v = map[k];
    const ink = inks[v >>> 20];
    const [one, other] = [((v >>> 10) & 1023) / 1023, (v & 1023) / 1023];
    const rest = 1 - one - other;
    const white = theme.light ? 0 : Math.max(ink - 0.55, 0); // towards the brightest line, or what is dense would be lost
    for (let i = 0; i < 3; i++) {
      const hue = one * a[i] + other * b[i] + rest * c[i];
      data[j + i] = paper[i] * (1 - ink) + (hue + (255 - hue) * white) * ink;
    }
    data[j + 3] = 255;
  }
}
const LIMITS = {
  wide: ["Gas that only falls: no pressure, so no shocks.", "Space round two holes is approximate, and an illustration once they are within 8 GM/c²."],
  small: ["It only falls: no pressure, no shocks.", "Space: approximate, below 8 GM/c² an illustration."],
};
function draw(c, state) {
  const { frame, params, theme, w, keep } = state;
  const f = lie(state);
  const small = Math.min(w, f.tall) < 420;
  if (frame.map) {
    const [mw, mh] = [frame.w, frame.h];
    const wide = (f.tall * mw) / mh;
    c.save();
    c.beginPath();
    c.rect(0, 0, w, f.tall);
    c.clip();
    pixels(c, { width: mw, height: mh, at: [f.x - wide / 2, 0, wide, f.tall], keep: (keep.map ??= {}), fill: (data) => paint(data, frame, theme) });
    c.restore();
  }
  const { holes, apart } = frame;
  const gone = merged(frame);
  // where each has been for three quarters of a round
  const ring = (x, y, r, dash, style, width = 1) => {
    c.beginPath();
    c.arc(...at(f, x, y), r * f.size, 0, 2 * Math.PI);
    c.setLineDash(dash);
    c.strokeStyle = style;
    c.lineWidth = width;
    c.stroke();
    c.setLineDash([]);
  };
  if (gone) {
    disc(c, ...at(f, 0, 0), frame.one * f.size, "#000000", theme.ink, 1.25);
  } else {
    for (const [k, it] of holes.entries()) {
      if (it.stable * f.size > 12) ring(it.x, it.y, it.stable, [4, 4], theme.soft);
      disc(c, ...at(f, it.x, it.y), Math.max(it.dark * f.size, 1.5), "#000000", theme.apart[k], 1.5);
    }
  }
  // how long it is, and what it is not
  const nice = [1, 2, 5, 10, 20, 50].findLast((v) => v * f.size < 0.26 * Math.min(w, f.tall)) ?? 1;
  const [x, y] = [small ? 10 : 16, f.tall - (small ? 14 : 18)];
  const line = [[x, y - 4], [x, y], [x + nice * f.size, y], [x + nice * f.size, y - 4]];
  polyline(c, line, theme.light ? theme.ink : "#ffffff", 1.5);
  c.font = `${small ? 11 : 13}px ${SANS}`;
  c.textAlign = "left";
  c.textBaseline = "alphabetic";
  const tag = (text, tx, ty, style) => {
    const wide = c.measureText(text).width;
    c.fillStyle = theme.sheer(0.62);
    c.fillRect(tx - 3, ty - (small ? 11 : 13), wide + 6, small ? 15 : 18);
    c.fillStyle = style;
    c.fillText(text, tx, ty);
  };
  tag(`${nice} GM/c²`, x, y - 9, theme.ink);
  const top = small ? 15 : 22;
  c.font = `${small ? 11 : 12.5}px ${SANS}`;
  LIMITS[small ? "small" : "wide"].forEach((text, k) => tag(text, x, top + (small ? 15 : 18) * k, k && !frame.held && apart < TRUST ? theme.ink : theme.soft));
}
function down(p, state) {
  state.keep.hand = { y: p.y, half: state.params.half };
  return true;
}
function move(p, { keep, h }, view) {
  if (!keep.hand) return false;
  view.set({ half: Math.min(Math.max(keep.hand.half * Math.exp((2 * (p.y - keep.hand.y)) / h), 6), 80) });
  return true;
}
function up(_, { keep }) {
  keep.hand = null;
}
function key(name, { params }, view) {
  const by = { ArrowUp: 1 / 1.08, ArrowDown: 1.08 }[name];
  if (!by) return false;
  view.set({ half: Math.min(Math.max(params.half * by, 6), 80) });
  return true;
}

/** How much gas there is at each distance from the middle. */
function chart(c, { frame, theme, w, h }) {
  const { rings, facts, holes, apart } = frame;
  if (!rings) return;
  const { reach: [near, far], rings: n } = gr.FALL;
  const [left, right, top, bottom] = [2, w - 2, 8, h - 20];
  const x = (r) => left + (Math.log(Math.min(Math.max(r, near), far) / near) / Math.log(far / near)) * (right - left);
  const most = 3;
  const y = (v) => bottom - (Math.min(v, most) / most) * (bottom - top);
  const first = (r) => (r >= facts.ring[0] && r <= facts.ring[1] ? 1 : 0);
  // the gases one on the other
  const sum = new Array(n).fill(0);
  for (let k = 0; k < 3; k++) {
    c.beginPath();
    for (let i = 0; i < n; i++) {
      const [a, b] = [0, 1].map((s) => left + ((i + s) / n) * (right - left));
      const [low, high] = [y(sum[i]), y(sum[i] + rings[k][i])];
      if (low - high > 0.2) c.rect(a, high, b - a + 0.3, low - high);
      sum[i] += rings[k][i];
    }
    c.fillStyle = theme.apart[k];
    c.globalAlpha = 0.8;
    c.fill();
    c.globalAlpha = 1;
  }
  const line = [[x(facts.ring[0]), y(0)], [x(facts.ring[0]), y(first(facts.ring[0]))], [x(facts.ring[1]), y(1)], [x(facts.ring[1]), y(0)]];
  polyline(c, line, theme.soft, 1.25, [4, 4]);
  polyline(c, [[left, bottom], [right, bottom]], theme.rule, 1);
  c.font = `12px ${SANS}`;
  c.fillStyle = theme.soft;
  c.textAlign = "center";
  for (const r of [5, 10, 20, 50, 100]) {
    polyline(c, [[x(r), bottom], [x(r), bottom + 4]], theme.rule, 1);
    c.fillText(r === 100 ? "100 GM/c²" : String(r), x(r) - (r === 100 ? 8 : 0), h - 4);
  }
  if (!merged(frame)) {
    for (const [k, it] of holes.entries()) {
      const r = Math.hypot(it.x, it.y);
      if (r > near) disc(c, x(r), bottom, 4, "#000000", theme.apart[k], 1.5);
    }
    // twice their distance, where orbits round both begin to last
    polyline(c, [[x(2 * apart), top], [x(2 * apart), bottom]], theme.ink, 1, [2, 4]);
    c.fillStyle = theme.ink;
    c.textAlign = x(2 * apart) > w / 2 ? "right" : "left";
    c.fillText("twice their distance", x(2 * apart) + (x(2 * apart) > w / 2 ? -6 : 6), top + 10);
  }
}
