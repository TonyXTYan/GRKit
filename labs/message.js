// A hypothetical source of gravitational waves that follows a drawing, the Earth in its waves, and what each detector would record. Everything after the drawing comes from GRKit:
// crates/grkit-web/src/waves.rs, and behind it the crate grkit-waves. parts/earth-view.js has the picture of the Earth, parts/drawings.js the drawings to begin with.

import { decades } from "./kit/axes.js";
import { STORY, choice, chosen, define, range, several } from "./kit/define.js";
import { SANS, disc, polyline } from "./kit/draw.js";
import * as gr from "./kit/gr.js";
import { gentle, touching } from "./kit/gentle.js";
import { canvas } from "./kit/pictures.js";
import { DRAWINGS, enough, fewer } from "./parts/drawings.js";
import { angles, camera, direction, drawDetectors, drawGlobe, drawMark, drawPieces, drawRing, drawSky, halo, inner } from "./parts/earth-view.js";
import { GW170814 } from "./parts/events.js";

await gr.load();

const DEGREE = Math.PI / 180;
const LIGHT_YEARS = 3.2615638; // to a parsec
const EARTH = 0.021252; // seconds that light takes from the middle of the Earth to its surface
const SKY = 1.72; // Earth's radii to the ball that stands for the sky
const HEARD = 8; // signal-to-noise ratio above which a signal counts as found, as the detectors' searches have it, or nearly
const LISA = 4;
const MOVES = 0.05; // of the Earth's radius: how far the ground is drawn to move at the wave's peak
const ARMS = 0.3; // of their length: how far the arms are
const HANDS = { H: 0, L: 1, V: 2, K: 3, I: LISA };
const own = new Map(); // drawings by hand, by their names: numbers in the order in which they were made
let made = 0;

/** What GRKit is asked for. */
function spec(p, drawing) {
  if (p.source === "GW170814") return { event: true, ...GW170814.wave };
  const { points, smooth } = drawing;
  return {
    points: points.flat(), name: drawing.name, smooth: smooth ?? p.smooth, lasts: p.lasts, fastest: p.fastest, suns: p.suns, parsecs: p.distance / LIGHT_YEARS,
    longitude: p.longitude * DEGREE, latitude: p.latitude * DEGREE, psi: 0,
  };
}
const waveOf = (it) => (it.event ? gr.mergerWave(it) : gr.drawnWave(it));
const which = (p) => chosen(p.detectors).map((k) => HANDS[k]);

class Passing {
  t = 0;
  end = 1;
  constructor(p) {
    this.#take(p);
  }
  #take(p) {
    this.p = p;
    this.drawing = p.source === "own" ? own.get(made) ?? { ...DRAWINGS.spiral, name: "spiral" } : { ...DRAWINGS[p.source], name: p.source };
    this.spec = spec(p, this.drawing);
    this.heard = this.found = null;
    this.quick = true;
  }
  set(p) {
    this.#take(p);
    return true;
  }
  /** A new drawing: it starts from the beginning. */
  draw(points) {
    own.clear(); // one at a time
    own.set(++made, { points, name: `own ${made}` });
    this.t = 0;
    this.#take({ ...this.p, source: "own" });
  }
  advance(by) {
    this.t = Math.min(this.t + by, 1);
  }
  seek(t) {
    if (t === this.t) this.quick = false;
    this.t = t;
  }
  frame() {
    const { p, t } = this;
    const wave = waveOf(this.spec);
    if (!wave) return { t, wave: null, drawing: this.drawing, spec: this.spec };
    const all = which(p);
    if (!this.heard) {
      this.heard = Object.fromEntries(all.map((k) => [k, gr.hear(k, { worse: (this.spec.event && GW170814.worse[k]) || 1, seed: p.noise === "on" ? p.sample : 0 })]));
      // the pitch at which the wave is strongest
      const s = gr.spectrumOf();
      let k = 0;
      for (let i = 2; i < s.length; i += 2) if (s[i + 1] > s[k + 1]) k = i;
      this.pitch = s[k];
      this.fresh = true;
    }
    const [from, to] = [wave.from - EARTH * 1.1, wave.to + EARTH * 1.1];
    const now = from + (to - from) * Math.min(t / PASSED, 1);
    const ground = all.filter((k) => k !== LISA);
    // where it came from takes a moment to work out, so not while a hand is moving something
    if (!this.found && t > PASSED && (!this.quick || !this.fresh)) {
      this.found = gr.whence(ground, 64);
      if (this.found.most < 12) this.found = gr.whence(ground, 512); // a patch of a few pieces only is worth finer ones
    }
    const finer = !this.found && t > PASSED;
    this.fresh = false;
    return { t, now, from, to, wave, drawing: this.drawing, spec: this.spec, all, heard: this.heard, pitch: this.pitch, found: t > PASSED ? this.found : null, finer };
  }
}
const PASSED = 0.8; // of the run: by then the wave is through, and what is left is for the question of where it came from

// --- words --------------------------------------------------------------------------------------------------------------------------
const RAISE = "⁰¹²³⁴⁵⁶⁷⁸⁹";
const raised = (e) => `${e < 0 ? "⁻" : ""}${[...String(Math.abs(e))].map((d) => RAISE[d]).join("")}`;
function power(v, digits = 0) {
  if (!v) return "0";
  let e = Math.floor(Math.log10(Math.abs(v)));
  if (Number((v / 10 ** e).toFixed(digits)) >= 10) e++;
  return `${(v / 10 ** e).toFixed(digits)} × 10${raised(e)}`;
}
const two = (v) => Number(v.toPrecision(2)).toLocaleString("en-AU");
function long(s) {
  const a = Math.abs(s);
  if (a < 0.995) return `${two(1000 * a)} ms`;
  if (a < 99.5) return `${two(a)} s`;
  if (a < 5970) return `${two(a / 60)} minutes`;
  if (a < 172000) return `${two(a / 3600)} hours`;
  return `${two(a / 86400)} days`;
}
const wide = (m) => (m < 9.95e9 ? `${two(m / 1000)} km` : `${two(m / 1e9)} million km`);
const suns = (v) => `${two(v)} ${v === 1 ? "Sun" : "Suns"}`;
const hertz = (f) => (f >= 0.995 ? `${two(f)} Hz` : `${two(1000 * f)} mHz`);
const verdict = (e) => (e.ratio < 0.3 ? "nothing" : e.ratio < 4 ? "lost in the noise" : e.ratio < HEARD ? "a hint" : "heard");

function story({ t, wave, all, heard, pitch, found, finer, spec: it }, p) {
  if (!wave) return "This line is too short to make a wave.";
  const loud = all.filter((k) => heard[k].ratio >= HEARD);
  const names = (list) => list.map((k) => gr.EARS[k]).join(list.length > 2 ? ", " : " and ");
  if (t < 0.02) return it.event ? "A real one: two black holes that merged, heard on 14 August 2017." : "A hypothetical source: two masses that follow your line and its mirror image. Nothing known could move them so.";
  if (t <= PASSED) {
    if (pitch * 4 * EARTH < 1) return "The wave is more than twice as long as the Earth is wide, so all of it is stretched and squeezed at once.";
    return "The wave goes through the Earth at the speed of light. Each detector gets it at a moment of its own.";
  }
  if (!loud.length) {
    if (it.event) return "No detector that is switched on heard it.";
    const slow = p.lasts > 2;
    return slow && !all.includes(LISA) ? "Nobody heard it. It is far too slow for detectors on the ground. LISA might." : "Nobody heard it above the noise. Bring the source closer, or change how fast it goes.";
  }
  if (loud.includes(LISA)) return loud.length > 1 ? `${names(loud)} would hear it.` : "Only LISA would hear it. It is too slow for the ground, where everything shakes.";
  if (finer && !found) return `${names(loud)} heard it.`;
  if (found?.crossings) return "Each gap in time leaves a circle on the sky. Three detectors leave two places where the circles cross, and how strongly each heard it decides between them.";
  if (found?.rings.length === 1) return "Two detectors, one gap in time: the source is somewhere on a circle. How strongly each heard it narrows that down.";
  return `${names(loud)} heard it. One detector alone can hardly tell where a wave comes from.`;
}
const EASE = { log: true };

export default define({
  name: "message",
  title: "Draw a gravitational wave",
  tab: "Draw a wave",
  line: "Draw a line, send it as gravitational waves, and see what LIGO and LISA would record.",
  thumb: { from: 0.12, to: 1, seconds: 9, hold: 1.2, width: 640, params: { noise: "on", sample: 4 } },
  backends: ["js"],
  shape: "tall",
  unlinked: ({ source }) => (source === "own" ? "A drawing by hand can't go in a link" : ""),
  // but it goes in a file: when the hand was where on the pad, whose sides are at -1 and 1
  byHand: {
    act: "draw",
    of: ({ drawing }, { source }) => (source === "own" ? drawing.points.map((p) => p.map((v) => +v.toFixed(5))) : null),
    fits: (points) => Array.isArray(points) && points.length <= 1200
      && points.every((p, i) => Array.isArray(p) && p.length === 3 && p.every(Number.isFinite) && Math.max(Math.abs(p[1]), Math.abs(p[2])) <= 1 && p[0] >= (points[i - 1]?.[0] ?? 0)) && enough(points),
  },
  groups: [["source", "The source"], ["earth", "The Earth"]],
  params: {
    source: choice("The source follows", [...Object.entries(DRAWINGS).map(([k, { says }]) => [k, says]), ["own", "Your drawing"], ["GW170814", "No drawing: a real merger, GW170814"]], "spiral", { group: "source" }),
    lasts: range("The drawing lasts", [0.05, 1e5, 0.001], 0.15, { ...EASE, group: "source", text: long, when: (p) => p.source !== "GW170814" }),
    fastest: range("Fastest that it goes", [0.01, 0.3, 0.001], 0.1, { ...EASE, group: "source", text: (v) => `${two(100 * v)}% of the speed of light`, when: (p) => p.source !== "GW170814" }),
    suns: range("Each of the two masses", [0.1, 1e6, 0.1], 1.4, { ...EASE, group: "source", text: suns, when: (p) => p.source !== "GW170814" }),
    distance: range("Distance", [1000, 1e10, 1], 2.5e7, { ...EASE, group: "source", text: (v) => (v < 1e6 ? `${two(v)} light-years` : `${two(v / 1e6)} million light-years`), when: (p) => p.source !== "GW170814" }),
    detectors: several("Detectors", [["H", "Hanford"], ["L", "Livingston"], ["V", "Virgo"], ["K", "KAGRA"], ["I", "LISA (planned)"]], "H+L+V+I", { group: "earth" }),
    noise: choice("Noise", [["on", "As they would record it"], ["off", "None"]], "on", { group: "earth" }),
    ground: choice("The Earth moves", [["ripples", "As free masses would"], ["usual", "As usually drawn, all at once"], ["still", "Not at all"]], "ripples", { group: "earth", look: true, note: "Drawn far larger than it is. The usual picture is right only for a wave much longer than the Earth." }),
    longitude: range("The source is over: longitude", [-180, 180, 1], -73, { advanced: true, text: (v) => `${Math.abs(Math.round(v))}°${v < 0 ? " W" : v > 0 ? " E" : ""}`, when: (p) => p.source !== "GW170814" }),
    latitude: range("Latitude", [-90, 90, 1], -40, { advanced: true, text: (v) => `${Math.abs(Math.round(v))}°${v < 0 ? " S" : v > 0 ? " N" : ""}`, when: (p) => p.source !== "GW170814" }),
    smooth: range("The line is smoothed over", [0.003, 0.05, 0.001], 0.01, { advanced: true, text: (v) => `${(100 * v).toFixed(1)}% of the time`, when: (p) => p.source !== "GW170814" && p.source !== "sos", note: "The wave goes by how sharply the masses turn. A hand trembles and a line has corners, so the line is averaged over a short time with a bell curve. The solid line is what is left." }),
    sample: range("Which noise", [1, 99, 1], 4, { advanced: true, when: (p) => p.noise === "on", note: "Another number is another day." }),
    yaw: range("Seen from over: longitude", [-180, 180, 1], -58, { advanced: true, look: true, text: (v) => `${Math.round(v)}°` }),
    pitch: range("Seen from over: latitude", [-85, 85, 1], 32, { advanced: true, look: true, text: (v) => `${Math.round(v)}°` }),
  },
  presets: {
    "For LIGO": { source: "spiral", lasts: 0.15, fastest: 0.1, suns: 1.4, distance: 2.5e7, detectors: "H+L+V+I" },
    "The same line, for LISA": { source: "spiral", lasts: 4000, fastest: 0.1, suns: 1.4, distance: 3e6, detectors: "H+L+V+I" },
    "SOS": { source: "sos", lasts: 0.6, fastest: 0.1, suns: 1.4, distance: 2.5e7, detectors: "H+L+V+I" },
    "GW170814": { source: "GW170814", detectors: "H+L+V" },
    "Only LIGO": { source: "GW170814", detectors: "H+L" },
  },
  clock: { unit: "of the run", pace: () => 1 / 14, step: 0.02, rest: 3 },
  scrub: { step: 0.002, label: "Time", text: (t) => (t > PASSED ? "the wave has passed" : `${Math.round((100 * t) / PASSED)}% of the way`) },
  still: () => 0.55,
  simulate: (p) => new Passing(p),
  readings: ({ t, now, heard, wave }) => ({ t, now: now ?? null, peak: wave?.peak ?? null, ...(heard ? Object.fromEntries(Object.entries(heard).map(([k, e]) => [gr.EARS[k], e.ratio])) : {}) }),
  pictures: {
    stage: asking(canvas(draw, {
      hint: "Draw a line for a mass to follow.",
      label: "On the left a line that a mass follows, with its mirror image. On the right the Earth, with gravitational waves passing through it, detectors on it, and the sky as a ball round it. Below, what each detector records over time.",
      hand: gentle({ down, move, up, cancel: up, key, cursor: "crosshair" }, { takes: (at, state) => !holds(at, state) }),
      dense: 2,
    })),
    chart: canvas(chart, { label: "How strong the wave is at each frequency, against the noise of LIGO, Virgo, KAGRA and LISA." }),
  },
  words: [
    "Draw in the left window: press, move and let go. Where your hand goes faster or turns sharply, the wave is stronger. Drag the Earth to turn it, or the cross on the sky to put the source elsewhere.",
    STORY,
    "The source is hypothetical. No known way could move two masses like that. From the waves on, all of it is what general relativity and the detectors' own noise curves say.",
  ],
  tell(frame, p) {
    const { wave, all, heard, found, t, spec: it } = frame;
    if (!wave) return { story: story(frame, p), rows: [] };
    const first = Math.min(...all.filter((k) => k !== LISA).map((k) => -wave.detectors[k].early));
    const rows = all.map((k) => {
      const e = heard[k];
      const gap = -wave.detectors[k].early - first;
      const later = all.length === 1 || !Number.isFinite(first) ? "" : Math.abs(gap) < 1e-7 ? ", first on the ground" : `, ${Math.abs(gap) < 0.1 ? `${(1000 * Math.abs(gap)).toFixed(1)} ms` : long(gap)} ${gap > 0 ? "later" : "earlier"}`;
      return [gr.EARS[k] + (k === LISA ? ", a forecast" : ""), `${verdict(e)}${e.ratio >= 0.3 ? `, ${e.ratio < 9.95 ? e.ratio.toFixed(1) : two(e.ratio)} times the noise` : ""}${e.ratio >= 4 ? later : ""}`];
    });
    const loud = all.map((k) => heard[k]).filter((e) => e.ratio > 1).sort((a, b) => b.ratio - a.ratio)[0];
    return {
      story: story(frame, p),
      figure: [power(wave.peak, 1), "the most that lengths change, as a share of themselves"],
      rows: [
        ...rows,
        ["Mostly heard at", loud ? `${hertz(loud.low)} to ${hertz(loud.high)}` : null],
        ["Where it came from", found ? (Number.isFinite(found.most) ? `within ${two(found.most)} square degrees, 9 times in 10` : "cannot be told") : t > PASSED ? "working it out" : null],
        ["Free masses on the ground move by", `${power(0.5 * wave.peak * 6371008.8, 0)} m at most, drawn ${power((2 * MOVES) / wave.peak)} times larger`],
        ...(it.event ? [] : [
          ["The line is as wide as", wide(wave.size * span(frame.drawing.points))],
          ["Energy sent out in waves", `the $mc^2$ of ${wave.energy > 0.01 ? suns(wave.energy) : `${power(wave.energy)} Suns`}`],
        ]),
      ],
    };
  },
  leavesOut: "The weight of whatever moves the masses, their pull on each other, and every correction that grows with $v/c$. The signal keeps its pitch on the way, as if the universe didn't grow, which is no longer true from about a billion light-years on.",
  notes: [
    ["The source", "It is hypothetical. A mass follows the line, and an equal one its mirror image, so that the middle stays where it is: a mass by itself cannot be moved about, because whatever pushes it recoils. What moves them is left open. It would have to be stiff, and anything stiff enough weighs at least $(v/c)^2$ of the masses, 1% at a tenth of the speed of light. That weight and the pull of the masses on each other are left out, and near the middle the two go through each other."],
    ["From the line to the wave", "The wave is Einstein's quadrupole formula: it goes by the second derivative in time of the products of the coordinates, $x^2 - y^2$ and $2xy$. It misses terms of the order of $v/c$, so at 0.1 it is good to about 10%, and at 0.3 it is only a sketch. The wave cannot tell a line from its mirror image. A mass that goes round once makes two waves."],
    ["The slider for how long it lasts", "The top speed stays the same, so a longer drawing is also a larger one. The strength of the wave then stays the same, and only its pitch goes down. That is why one line can be loud for LIGO and silent for LISA, or the other way round."],
    ["What the detectors would record", "Each reading is the wave at that detector's own place and in the directions of its own arms, and for LISA along the whole way of the light, 2.5 million km out and back. Noise is made up at random with the published noise curves of the finished designs. Lines are in units of that noise, and only the frequencies in which the signal lies are kept. LISA has not been launched. It is planned for the middle of the 2030s, and stands here 20° behind the Earth on its orbit, on the day of GW170814. KAGRA was not observing yet that day."],
    ["The Earth", "What moves is how far free masses are from the middle of the Earth. Rock at these frequencies does nearly the same, because a seismic wave gets only some 30 m far in one swing. For waves of minutes or hours that is no longer so, and the ground resists. Blue is stretched one way across the wave, amber the other. The change is drawn so large that the peak moves the ground by 5% of the radius, and the arms by 30% of their length."],
    ["Where it came from", "The bands are two standard deviations wide, for signals whose shape is known. The bright patch weighs times, strengths and phases together, with every direction and every place in space alike beforehand. In a test with 800 made-up sources and noise, the patches that should hold 90% of them held 87%. LISA finds directions in another way, as it goes round the Sun, and that is not in here."],
    ["GW170814", "The masses, distance and place are the published ones, from Physical Review Letters 119, 141101. The noise is raised so that each detector hears it as well as it did. The tilt of the orbit is assumed. The published area was 60 square degrees. This one is smaller because it takes the masses and spins as known."],
    ["Credits", "Coastlines: Natural Earth, public domain."],
  ],
});
const span = (points) => Math.max(...[1, 2].map((k) => { const v = points.map((p) => p[k]); return Math.max(...v) - Math.min(...v); }));

/** The same picture, which can ask to be drawn once more though nothing has changed. */
function asking(picture) {
  return {
    ...picture,
    live(element, again) {
      const it = picture.live(element);
      return { ...it, draw: (state) => it.draw({ ...state, again }) };
    },
  };
}

// --- the picture ------------------------------------------------------------------------------------------------------------------
function layout({ w, h, room }, rows) {
  const small = w < 620;
  const gap = small ? 6 : 10;
  const each = small ? Math.min(Math.max((0.44 * (h - room)) / rows, 12), 70) : Math.min(Math.max((0.38 * (h - room)) / rows, 34), 64);
  const bottom = h - room - (small ? 16 : 20);
  const lines = { left: small ? 74 : 92, right: w - (small ? 8 : 14), top: bottom - rows * each, bottom, each };
  const tall = lines.top - gap - (small ? 6 : 10);
  const side = small ? Math.min(0.47 * w, tall) : Math.min(0.4 * w, tall);
  const pad = { x: gap, y: gap + (tall - gap - Math.min(side, tall - gap)) / 2, w: side, h: Math.min(side, tall - gap) };
  const globe = { x: pad.x + pad.w + gap, y: 0, w: w - pad.x - pad.w - gap, h: tall + (small ? 2 : 4) };
  const size = Math.min(globe.w, globe.h) / (2 * SKY * 1.04);
  return { small, lines, pad, globe, size, at: [globe.x + globe.w / 2, globe.y + globe.h / 2] };
}
const inside = ({ x, y, w, h }, at) => at.x >= x && at.x <= x + w && at.y >= y && at.y <= y + h;
const eye = (p, { at, size }) => camera({ yaw: p.yaw * DEGREE, pitch: p.pitch * DEGREE, at, size });
const source = (p) => (p.source === "GW170814" ? direction(GW170814.wave.longitude, GW170814.wave.latitude) : direction(p.longitude * DEGREE, p.latitude * DEGREE));
const onPad = (pad, at) => [(2 * (at.x - pad.x)) / pad.w - 1, 1 - (2 * (at.y - pad.y)) / pad.h].map((v) => Math.min(Math.max(v, -1), 1));

/** Whether a finger is on the pad to draw on, or on the source in the sky. */
function holds(at, state) {
  const { params } = state;
  const lay = layout(state, which(params).length);
  if (inside(lay.pad, at)) return true;
  const [x, y] = eye(params, lay).to(source(params).map((v) => v * SKY));
  return params.source !== "GW170814" && inside(lay.globe, at) && touching(at, { x, y });
}
function down(at, state, view) {
  const { params, keep } = state;
  const lay = layout(state, which(params).length);
  if (inside(lay.pad, at)) {
    keep.short = null;
    keep.hand = { kind: "draw", from: performance.now(), points: [[0, ...onPad(lay.pad, at)]] };
    view.hold(true);
    return true;
  }
  if (inside({ x: lay.lines.left - 12, y: lay.lines.top, w: lay.lines.right - lay.lines.left + 24, h: lay.lines.bottom - lay.lines.top + 16 }, at)) {
    keep.hand = { kind: "time" };
    view.hold(true);
    return move(at, state, view);
  }
  if (!inside(lay.globe, at)) return false;
  const cam = eye(params, lay);
  const [x, y] = cam.to(source(params).map((v) => v * SKY));
  if (params.source !== "GW170814" && Math.hypot(at.x - x, at.y - y) < (at.touch ? 26 : 16)) {
    keep.hand = { kind: "source", behind: inner(source(params), cam.ahead) < 0 };
    return true;
  }
  keep.hand = { kind: "turn", from: at, yaw: params.yaw, pitch: params.pitch };
  return true;
}
function move(at, state, view) {
  const { params, keep } = state;
  const { hand } = keep;
  if (!hand) return false;
  const lay = layout(state, which(params).length);
  if (hand.kind === "draw") {
    hand.points.push([(performance.now() - hand.from) / 1000, ...onPad(lay.pad, at)]);
  } else if (hand.kind === "time") {
    view.seek(PASSED * Math.min(Math.max((at.x - lay.lines.left) / (lay.lines.right - lay.lines.left), 0), 1));
  } else if (hand.kind === "source") {
    const n = eye(params, lay).from(at.x, at.y, SKY);
    if (n) {
      const cam = eye(params, lay);
      const it = hand.behind ? n.map((v, i) => v - 2 * inner(n, cam.ahead) * cam.ahead[i]) : n;
      const { lon, lat } = angles(it);
      view.set({ longitude: Math.round(lon / DEGREE), latitude: Math.round(lat / DEGREE) });
    }
  } else {
    view.set({ yaw: ((hand.yaw - 0.35 * (at.x - hand.from.x) + 540) % 360) - 180, pitch: Math.min(Math.max(hand.pitch + 0.35 * (at.y - hand.from.y), -85), 85) });
  }
  return true;
}
function up(at, { keep, params }, view) {
  const { hand } = keep;
  keep.hand = null;
  if (!hand) return;
  if (hand.kind === "draw") {
    view.hold(false);
    if (enough(hand.points)) {
      view.act("draw", fewer(hand.points));
      view.set({ source: "own" });
      view.play();
    } else keep.short = params.source; // said on the pad until the next line, or until something else is the source
  } else if (hand.kind === "time") view.hold(false);
}
function key(name, { params }, view) {
  const by = { ArrowUp: { pitch: Math.min(params.pitch + 4, 85) }, ArrowDown: { pitch: Math.max(params.pitch - 4, -85) }, ArrowLeft: { yaw: ((params.yaw - 5 + 540) % 360) - 180 }, ArrowRight: { yaw: ((params.yaw + 5 + 540) % 360) - 180 } }[name];
  if (!by) return false;
  view.set(by);
  return true;
}

/** A colour for each detector, on either paper. */
const huesOf = (theme) => (theme.light ? { 0: "#b3344c", 1: "#1d7a46", 2: "#6b45b8", 3: "#a35c00", 4: "#0f6f85" } : { 0: "#ff8f8f", 1: "#8fe3a8", 2: "#c9a7ff", 3: "#ffc46b", 4: "#7fd9e8" });

function draw(c, state) {
  const { frame, params, theme, keep, still, again } = state;
  const all = which(params);
  const lay = layout(state, Math.max(all.length, 1));
  const hues = huesOf(theme);
  if (frame.wave) waveOf(frame.spec); // the numbers below are about this one
  if (!still && frame.finer) {
    frame.more = true; // asked for once more when nothing has moved for a moment (kit/mount.js)
    void again;
  }
  if (keep.short !== params.source) keep.short = null; // another source has been picked since
  board(c, lay, frame, params, theme, keep.hand?.kind === "draw" ? keep.hand.points : null, Boolean(keep.short));
  if (frame.wave) earth(c, lay, state, all, hues);
  if (frame.wave) lines(c, lay, frame, params, theme, hues, all);
}

/** The window to draw in: the line as drawn, what is left of it smoothed, its mirror image, and where both masses are. */
function board(c, { pad: { x, y, w, h }, small }, frame, params, theme, live, short) {
  c.fillStyle = theme.well;
  c.fillRect(x, y, w, h);
  c.strokeStyle = theme.rule;
  c.lineWidth = 1;
  c.strokeRect(x + 0.5, y + 0.5, w - 1, h - 1);
  const [mx, my] = [x + w / 2, y + h / 2];
  const put = (a, b) => [mx + (a * w) / 2, my - (b * h) / 2];
  polyline(c, [put(-1, 0), put(1, 0)], theme.line, 1);
  polyline(c, [put(0, -1), put(0, 1)], theme.line, 1);
  const text = small ? 11 : 13;
  const say = (words, at, align = "left", colour = theme.soft, bold = false) => {
    c.font = `${bold ? "600 " : ""}${text}px ${SANS}`;
    c.textAlign = align;
    c.fillStyle = colour;
    c.fillText(words, ...at);
  };
  if (live) {
    polyline(c, live.map(([, a, b]) => put(a, b)), theme.strong, 2.5);
    polyline(c, live.map(([, a, b]) => put(-a, -b)), theme.rule, 1.5);
    const [, a, b] = live.at(-1);
    disc(c, ...put(a, b), 6, "#000000", theme.strong, 2);
    disc(c, ...put(-a, -b), 6, "#000000", theme.rule, 2);
    say("Let go to send it", [x + 7, y + text + 5], "left", theme.ink, true);
    return;
  }
  say(short ? "Too short: draw more" : small ? "Draw here" : "Draw here: the source follows", [x + 7, y + text + 5], "left", theme.ink, true);
  const { wave, drawing, spec: it } = frame;
  if (it.event) {
    say("Now: GW170814,", [mx, my - 6], "center");
    say("a real merger", [mx, my + text + 2], "center");
    return;
  }
  if (!wave) return;
  polyline(c, drawing.points.map(([, a, b]) => put(a, b)), theme.rule, 1, [2, 3]);
  const n = wave.path.length / 3;
  const row = (i) => [wave.path[3 * i], wave.path[3 * i + 1]];
  const all = Array.from({ length: n }, (_, i) => row(i));
  polyline(c, all.map(([a, b]) => put(-a, -b)), theme.line, 1.5);
  polyline(c, all.map(([a, b]) => put(a, b)), theme.bar, 1.5);
  // the source is shown as it was when it sent out what is now in the middle of the Earth
  const s = Math.min(Math.max((frame.now - wave.from) / (wave.to - wave.from), 0), 1) * (n - 1);
  const i = Math.min(Math.floor(s), n - 2);
  const [p, q] = [row(i), row(i + 1)];
  const here = p.map((v, k) => v + (s - i) * (q[k] - v));
  if (i > 0) polyline(c, [...all.slice(0, i + 1), here].map(([a, b]) => put(a, b)), theme.strong, 2.25);
  disc(c, ...put(-here[0], -here[1]), small ? 5 : 7, "#000000", theme.soft, 2);
  disc(c, ...put(...here), small ? 5 : 7, "#000000", theme.strong, 2);
  // a scale: a round length that fits a quarter to a half of the window
  const unit = wave.size / 1000; // km from the middle to the edge
  const ten = 10 ** Math.floor(Math.log10(unit));
  const km = [5, 2, 1].map((v) => v * ten).find((v) => v <= unit);
  const bar = (km / unit) * (w / 2);
  polyline(c, [[x + w - 8 - bar, y + h - 8], [x + w - 8, y + h - 8]], theme.soft, 2);
  say(wide(1000 * km), [x + w - 8, y + h - 14], "right");
  say("hypothetical", [x + 7, y + h - 8]);
}

/** The Earth, the detectors, and the sky round it. */
function earth(c, lay, state, all, hues) {
  const { frame, params, theme, keep, still, ratio } = state;
  const { wave, now, t, found } = frame;
  const cam = eye(params, lay);
  const { globe: box, small } = lay;
  const larger = (2 * MOVES) / wave.peak;
  const after = Math.min(Math.max((t - PASSED) / 0.06, 0), 1);
  // fewer pixels while it moves on a slow device: what the last ones took decides
  const most = still ? 1.6 : Math.min(ratio ?? 1, 2);
  keep.fine = Math.min(keep.fine ?? 1, most);
  const from = still ? 0 : performance.now();
  drawGlobe(c, cam, { box: [box.x, box.y, box.w, box.h], fine: still ? most : keep.fine, rim: small ? 14 : 34, keep: (keep.globe ??= {}), t: now, ground: params.ground, larger, tint: 1 - after, space: 1 - after, light: theme.light });
  if (!still) {
    const took = performance.now() - from;
    if (took > 26) keep.fine = Math.max(keep.fine * 0.85, 0.45);
    else if (took < 12) keep.fine = Math.min(keep.fine * 1.08, most);
  }
  c.save();
  c.beginPath();
  c.rect(box.x, box.y, box.w, box.h);
  c.clip();
  const [ink, edge] = [theme.ink, theme.paper];
  drawSky(c, cam, SKY, theme.rule, 0.9);
  if (found) {
    const three = [theme.apart[0], theme.apart[2], theme.apart[1]];
    found.rings.forEach((r, i) => drawRing(c, cam, SKY, r, { hue: three[i % 3], shown: Math.min(Math.max((t - PASSED) / 0.07, 0), 1), alpha: found.rings.length > 3 ? 0.6 : 0.9 }));
    drawPieces(c, cam, SKY, found.pieces, { hue: theme.light ? "#a87b00" : "#ffe27a", alpha: Math.min(Math.max((t - PASSED - 0.07) / 0.05, 0), 1) });
  }
  drawDetectors(c, cam, wave, { t: now, which: all.filter((k) => k !== LISA), ground: params.ground, larger, arms: (2 * ARMS) / wave.peak, hues, ink, edge, text: small ? 11 : 13, short: small || lay.size < 90 });
  const n = source(params);
  const [x] = cam.to(n.map((v) => v * SKY));
  drawMark(c, cam, SKY, n, { hue: theme.strong, edge, ink, size: small ? 6 : 7, text: "source", font: small ? 11 : 13, side: x > lay.at[0] + 0.5 * lay.size ? -1 : 1 });
  c.restore();
}

/** What every detector records, over one clock, and LISA over its own. */
function lines(c, { lines: { left, right, top, bottom, each }, small }, frame, params, theme, hues, all) {
  const { wave, now, from, to, heard, t } = frame;
  const X = (v) => left + ((v - from) / (to - from)) * (right - left);
  all.forEach((k, row) => {
    const e = heard[k];
    const middle = top + (row + 0.5) * each;
    // LISA is far away, so its line is shown by the time at which the wave gets there
    const shift = k === LISA ? wave.detectors[k].early : 0;
    polyline(c, [[left, middle], [right, middle]], theme.line, 1);
    let most = 0;
    for (const v of e.signal) most = Math.max(most, Math.abs(v));
    let loud = most;
    for (const v of e.all) loud = Math.max(loud, Math.abs(v));
    const high = (0.44 * each) / Math.max(loud, 1e-9);
    const till = t > PASSED ? Infinity : now;
    const skip = Math.max(1, Math.floor(e.n / 4096));
    const line = (list) => {
      const out = [];
      for (let i = 0; i < e.n; i += skip) {
        const v = e.from + i * e.step + shift;
        if (v < from) continue;
        if (v > till || v > to) break;
        out.push([X(v), middle - high * list[i]]);
      }
      return out;
    };
    if (params.noise === "on") {
      const noisy = line(e.all);
      if (noisy.length > 1) polyline(c, noisy, theme.rule, 1);
    }
    const clean = line(e.signal);
    if (clean.length > 1 && most > 0) polyline(c, clean, hues[k], small ? 1.5 : 2);
    c.font = `600 ${small ? 11 : 13}px ${SANS}`;
    c.textAlign = "left";
    c.fillStyle = hues[k];
    const low = each < 24; // no room for a second line of words
    c.fillText(gr.EARS[k], small ? 6 : 12, middle + (low ? 4 : 0));
    c.font = `${small ? 10 : 12}px ${SANS}`;
    c.fillStyle = theme.soft;
    if (!low) c.fillText(t > PASSED ? (e.ratio >= 4 ? `${e.ratio < 9.95 ? e.ratio.toFixed(1) : two(e.ratio)}× noise` : "nothing") : k === LISA ? (small ? "forecast" : `${Math.round(Math.abs(shift))} s ${shift > 0 ? "earlier" : "later"}`) : "", small ? 6 : 12, middle + (small ? 12 : 15));
    // when the middle of the wave came by
    const at = -wave.detectors[k].early + shift;
    if (e.ratio >= 4 && at <= till && k !== LISA && all.length > 1) polyline(c, [[X(at), middle - 0.46 * each], [X(at), middle + 0.46 * each]], hues[k], 1.25, [3, 3]);
  });
  if (t <= PASSED) polyline(c, [[X(now), top], [X(now), bottom]], theme.strong, 1.25);
  // a scale of time
  const whole = to - from;
  const ten = 10 ** Math.floor(Math.log10(whole / 3));
  const step = [5, 2, 1].map((v) => v * ten).find((v) => v <= whole / 3);
  polyline(c, [[right - (step / whole) * (right - left), bottom + 5], [right, bottom + 5]], theme.soft, 2);
  c.font = `${small ? 10 : 12}px ${SANS}`;
  c.textAlign = "right";
  c.fillStyle = theme.soft;
  c.fillText(long(step), right - (step / whole) * (right - left) - 6, bottom + 9);
  c.textAlign = "left";
  c.fillText(small ? "in units of the noise" : "Recordings, each in units of its own noise", left, bottom + 9);
}

/** The wave against the noise, by frequency. */
const curves = new Map();
function chart(c, state) {
  const { frame, params, theme, w, h } = state;
  const hues = huesOf(theme);
  const box = { left: 38, right: w - 6, top: 10, bottom: h - 32 };
  const [low, high] = [1e-5, 1e4];
  const [faint, strong] = [1e-24, 1e-16];
  const X = (f) => box.left + (Math.log10(f / low) / Math.log10(high / low)) * (box.right - box.left);
  const Y = (v) => box.bottom - (Math.log10(v / faint) / Math.log10(strong / faint)) * (box.bottom - box.top);
  c.font = `11px ${SANS}`;
  for (const [f, words] of decades(-5, 4)) {
    polyline(c, [[X(f), box.top], [X(f), box.bottom]], theme.line, 1);
    c.fillStyle = theme.soft;
    c.textAlign = "center";
    if (w > 330 || Math.round(Math.log10(f)) % 2) c.fillText(words, X(f), box.bottom + 13);
  }
  for (const [v, words] of decades(-24, -16)) {
    if (Math.round(Math.log10(v)) % 2) continue;
    polyline(c, [[box.left, Y(v)], [box.right, Y(v)]], theme.line, 1);
    c.fillStyle = theme.soft;
    c.textAlign = "right";
    c.fillText(words, box.left - 4, Y(v) + 4);
  }
  c.textAlign = "center";
  c.fillText("frequency, Hz", (box.left + box.right) / 2, box.bottom + 27);
  c.save();
  c.beginPath();
  c.rect(box.left, box.top, box.right - box.left, box.bottom - box.top);
  c.clip();
  const LIMITS = { [LISA]: [1e-5, 1] };
  for (const k of which(params)) {
    if (k === 1 && which(params).includes(0)) continue; // both of LIGO's have the same
    const [a, b] = LIMITS[k] ?? [10, 5000];
    if (!curves.has(k)) curves.set(k, gr.noiseOf(k, a, b, 160));
    const worse = (params.source === "GW170814" && GW170814.worse[k]) || 1;
    const points = Array.from(curves.get(k), (v, i) => { const f = a * (b / a) ** (i / 159); return [X(f), Y(worse * v * Math.sqrt(f))]; }).filter(([, y]) => Number.isFinite(y));
    polyline(c, points, hues[k], 1.75);
    const at = points[k === LISA ? 95 : k === 2 ? 20 : k === 3 ? 130 : 70];
    c.font = `600 11px ${SANS}`;
    c.textAlign = k === LISA ? "center" : "left";
    if (at) halo(c, k < 2 ? "LIGO" : gr.EARS[k], at[0] + (k === LISA ? 0 : 5), at[1] + (k === LISA ? 16 : k === 2 ? -8 : 14), theme.paper, hues[k]);
  }
  if (frame.wave) {
    waveOf(frame.spec);
    const all = gr.spectrumOf(200);
    const points = [];
    for (let i = 0; i < all.length; i += 2) if (all[i + 1] > 0.02 * faint) points.push([X(all[i]), Y(Math.max(all[i + 1], 0.1 * faint))]);
    polyline(c, points, theme.strong, 2.25);
    let top = points[0];
    for (const p of points) if (p[1] < top[1]) top = p;
    if (top) {
      c.font = `600 12px ${SANS}`;
      c.textAlign = top[0] > 0.7 * w ? "right" : "left";
      halo(c, "the wave", top[0] + (top[0] > 0.7 * w ? -6 : 6), Math.max(top[1] - 6, box.top + 14), theme.paper, theme.ink);
    }
  }
  c.restore();
}
