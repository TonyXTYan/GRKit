// Two black holes that merge: what one would see near them, and the wave that reaches the Earth. All of it comes from GRKit: crates/grkit-web/src/merger.rs,
// and behind it phenom_d.rs and coalescence.rs of the crate grkit-methods.

import { STORY, choice, define, range } from "./kit/define.js";
import { SANS, Recorder, disc, pixels, polyline } from "./kit/draw.js";
import * as gr from "./kit/gr.js";
import { gentle } from "./kit/gentle.js";
import { canvas } from "./kit/pictures.js";
import { ring } from "./kit/sound.js";
import { hasCard } from "./parts/card.js";
import { lookOf, looks } from "./parts/gas-settings.js";
import { gpu, hasGpu, leave } from "./parts/merger-gpu.js";
import { STEPS, windowOn } from "./parts/merger-view.js";

await gr.load();

const DEGREE = Math.PI / 180;
const UNEVEN = 10; // the greatest mass ratio that the sliders give
const EYE = [20, 120]; // GM/c² from the middle, from where to where the eye may hover, as in merger.rs
const WAVE = 0.136; // rate of the wave's phase at a test body's last stable orbit, 2/6^1.5: from here on it is called the merger
const STILL = 29.9; // and when the two holes are one that stands still, a little earlier than in coalescence.rs
const RINGS = 10; // and from so long after the peak the ringdown, GM/c³
const APART = 10; // GM/c² between the holes, below which the picture is an illustration
const RAISED = 4; // times, for ears
/** Pixels of the sky where GRKit draws it itself, from the coarsest up. */
const SIZES = [[36, 24], [48, 32], [72, 48], [108, 72], [162, 108], [240, 160], [360, 240], [540, 360]];
const USUAL = 4;
const LEVELS = { coarse: 2, usual: USUAL, fine: 5, finest: 7 };
const LONGEST = 2500; // milliseconds that a finer picture may take once nothing moves

const asked = (p) => ({ ratio: Math.max(p.heavy / p.light, 1), chi: [p.spin, p.other], rounds: Math.round(p.rounds) });
/** The gas that is drawn, or null. */
const gasOf = (p) => (p.gas === "none" ? null : { ...lookOf(p), high: p.gas === "thick" ? p.high / 100 : 0, room: p.room / 100, wide: p.ring, there: THERE[p.where], lean: p.lean * DEGREE });
const THERE = { all: 3, small: 1, ring: 2 }; // as CHOSEN in kit/gr.js has it
const bare = (p) => p.gas === "none";
/** The eye at the moment `t` of the signal. One that goes round with the holes is another hovering eye at each moment. */
const eyeOf = (p, t) => {
  const [one, other] = p.ride === "round" ? gr.holes(Math.min(t, STILL)) : [];
  const along = one ? Math.atan2(other.y - one.y, other.x - one.x) : 0;
  return { t, tilt: p.tilt * DEGREE, turn: p.turn * DEGREE + along, far: p.near, half: Math.tan((p.wide * DEGREE) / 2), gas: gasOf(p) };
};
/** The binary, and what a unit of it comes to near it and on the Earth, where all times are longer by the redshift. */
function scales(p) {
  const it = gr.merger(asked(p));
  const total = p.heavy + p.light;
  const { km, seconds } = gr.unit(total);
  const { z, km: far } = gr.redshift(p.distance);
  return { ...it, total, km, z, own: seconds, seconds: seconds * (1 + z), strain: (km * (1 + z)) / far };
}
/** Which run of a supercomputer was made for these masses and spins, or nearly these, or null. */
const twin = (p) => {
  const { ratio, chi } = asked(p);
  const near = (a, b, by) => Math.abs(a - b) <= by;
  const k = RUNS.findIndex((r) => near(ratio, r.ratio, 0.03) && near(chi[0], r.chi[0], 0.03) && near(chi[1], r.chi[1], 0.03));
  return k < 0 ? null : k;
};
gr.merger({ ratio: 1, chi: [0, 0], rounds: 4 });
const RUNS = gr.RUNS.map((_, k) => gr.simulated(k));

class Fall {
  t = 0;
  heavy = true;
  constructor(p) {
    this.level = this.last = 1;
    this.#take(p);
  }
  #take(p) {
    this.p = p;
    this.again = 0;
    this.binary = asked(p);
    const it = gr.merger(this.binary);
    this.start = it.start;
    this.end = it.end - it.start;
  }
  /** How fast it plays: the faster they go round, the slower. */
  get pace() {
    if (this.p.play === "real") return 1 / scales(this.p).seconds;
    const usual = 15 * Math.max(this.p.rounds, 10);
    if (this.p.play === "even") return usual;
    gr.merger(this.binary);
    const at = this.start + this.t;
    return usual / (1 + (gr.signal(at, at, 1).omega[0] / 0.12) ** 1.2);
  }
  /** Other holes in the middle of it: the moment stays as far from the peak as it was, and the light and the wave are those of the new ones. */
  set(p) {
    const moment = this.start + this.t;
    this.#take(p);
    this.t = Math.min(Math.max(moment - this.start, 0), this.end);
    return true;
  }
  advance(by) {
    this.t = Math.min(this.t + by, this.end);
    this.again = 0;
  }
  seek(t) {
    this.again = t === this.t ? this.again + 1 : 0;
    this.t = t;
  }
  frame() {
    const { p, again } = this;
    gr.merger(this.binary);
    const t = this.start + this.t;
    const [tilt, turn] = [p.tilt * DEGREE, p.turn * DEGREE];
    const now = Object.fromEntries(Object.entries(gr.signal(t, t, 1, tilt, turn)).filter(([, v]) => v.length).map(([k, [v]]) => [k, v]));
    const frame = { t, start: this.start, now, holes: gr.holes(t), sky: null, finer: false };
    const own = p.detail === "auto" || p.detail === "webgl";
    if (own && hasCard() && !again) return { ...frame, finer: true };
    const top = SIZES.length - 1;
    const finer = (from) => Math.min(Math.max(from + 1, USUAL), top);
    // where WebGPU draws without WebGL 2 beside it, these are only for the moment before it does, or for when it fails
    const soon = p.detail === "auto" && !again && hasGpu();
    const level = (this.last = own ? (again ? finer(this.last) : soon ? 0 : this.level) : LEVELS[p.detail]);
    const [w, h] = SIZES[level];
    const from = performance.now();
    frame.sky = { w, h, pixels: gr.mergerLook(eyeOf(p, t), w, h, STEPS[p.steps]) };
    const took = performance.now() - from;
    if (own && !again && !soon) this.level = Math.min(Math.max(level + (took > 130 ? -1 : took < 35 ? 1 : 0), 0), USUAL - 1);
    const next = SIZES[finer(level)];
    frame.finer = own && level < top && (took * next[0] * next[1]) / (w * h) < LONGEST;
    return frame;
  }
}

// --- words --------------------------------------------------------------------------------------------------------------------------
const signs = (v, digits) => v.toFixed(digits).replace("-", "−");
const round = (v) => (v >= 1e4 ? Math.round(v / 100) * 100 : v >= 1e3 ? Math.round(v / 10) * 10 : Math.round(v)).toLocaleString("en-AU");
const RAISE = "⁰¹²³⁴⁵⁶⁷⁸⁹";
/** A small number as a power of ten. */
function power(v) {
  if (!v) return "0";
  const e = Math.floor(Math.log10(Math.abs(v)));
  return `${signs(v / 10 ** e, 1)} × 10⁻${[...String(-e)].map((d) => RAISE[d]).join("")}`;
}
const short = (v) => power(v).replace(".0 ×", " ×").replaceAll(" ", " ");
/** A stretch of time in seconds or milliseconds. */
const lasting = (s) => (s >= 0.9995 ? `${s.toFixed(2)} s` : `${(1000 * s).toFixed(s < 0.00995 ? 1 : 0)} ms`);
const when = (s) => (Math.abs(s) < 5e-5 ? "at the peak" : `${lasting(Math.abs(s))} ${s < 0 ? "before" : "after"} the peak`);
const spun = (v) => (Math.abs(v) < 0.005 ? "none" : `${Math.round(100 * Math.abs(v))}%, ${v > 0 ? "with" : "against"} the orbit`);
const suns = (v) => `${v.toFixed(v < 9.95 ? 2 : 1)} Suns`;
const stage = ({ t, now }) => (t >= RINGS ? "ringdown" : now.omega >= WAVE ? "merger" : "inspiral");
/** How far the picture of the sky can be trusted. */
const trust = ({ t, now }) => (t >= 30 ? "one hole: Kerr's exact solution" : now.apart >= APART ? "the two holes' fields added up: approximate" : "too close to add up: an illustration");

/** Which holes still have a disc: 1 for the lighter one, 2 for the heavier and 3 for both. */
function gasLeft({ apart }, p) {
  const { inner, share } = gr.mergerGas(gasOf(p));
  return [0, 1].reduce((sum, k) => sum + (share[k] * apart > inner[k] ? 2 - k : 0), 0);
}
/** In words where gas goes round, `left` being what gasLeft() gave. */
function goes(left, p, t) {
  const ring = p.where !== "small";
  if (left) return ["the lighter hole", "the heavier hole", "both holes"][left - 1] + (ring ? "" : ", with no ring");
  if (p.where === "ring" || t > 0) return ring ? "only the wide ring, far outside" : "none any more";
  return `${ring ? "the wide ring only" : "none"}: tides reach inside the last stable orbits`;
}
function story(frame, p) {
  const { t, now } = frame;
  const it = stage(frame);
  if (it === "inspiral") {
    if (now.apart > 0.93 * gr.signal(frame.start, frame.start, 1).apart[0]) return "Two black holes go round each other. The waves that they send out carry energy away, so they draw closer.";
    return "The closer they are, the faster they go round, and the stronger the waves. Pitch and loudness rise together: a chirp.";
  }
  if (it === "merger") return t < -2 ? "Too close for a stable orbit, they plunge. No formula covers this part. It is fitted to simulations on supercomputers." : "They are one hole now, and still far from round. The waves are at their strongest.";
  if (t < 45) return "The hole that is left settles down. It rings at one pitch, which depends only on its mass and spin, and fades.";
  const { total, mass } = scales(p);
  return `One quiet, spinning hole of ${suns(total * mass)}. The rest of the mass has gone out as gravitational waves.`;
}

/** The same picture, which can ask to be drawn once more though nothing has changed: `state.again()`. It gives back what it has on the graphics card. */
function asking(picture) {
  return {
    ...picture,
    live(element, again) {
      const made = picture.live(element);
      let keep = {};
      const draw = (state) => made.draw({ ...state, again, keep: (keep = state.keep) });
      return { ...made, draw, destroy: () => (clearTimeout(keep.wait), leave(keep), made.destroy()) };
    },
  };
}
const mass = (label, [min, max], value, more) => range(label, [min, max, 0.1], value, { group: "holes", log: true, text: suns, ...more });
const spin = (label, value) => range(label, [-0.85, 0.85, 0.01], value, { group: "holes", text: spun });

export default define({
  name: "merger",
  title: "Two black holes merge",
  tab: "Merger",
  line: "Watch two black holes spiral together, and hear the wave that they send out.",
  thumb: { from: (p, end) => end - 520, to: (p, end) => end - 20, seconds: 9, params: { detail: "fine", rounds: 6 } },
  backends: ["js"],
  shape: "tall",
  heavy: true,
  limit: 1000,
  groups: [["holes", "The holes"], ["gas", "The gas"], ["eye", "Your view"], ["run", "Playing"]],
  params: {
    heavy: mass("Heavier hole", [5, 150], 35.6),
    light: mass("Lighter hole", [2.5, 150], 30.6, { limits: (p) => [Math.max(2.5, p.heavy / UNEVEN), p.heavy] }),
    spin: spin("Spin of the heavier", 0),
    other: spin("Spin of the lighter", 0),
    distance: range("Distance from the Earth", [40, 8000, 1], 440, { group: "holes", log: true, text: (v) => `${round(3.2615638 * v)} million light-years` }),
    gas: choice("Gas round them", [["none", "None"], ["thick", "Thick discs"], ["discs", "Thin discs"]], "none", { group: "gas", note: "Laid out by hand, not simulated: every disc keeps its shape. In truth each hole pulls on the other one's disc, which gets spiral arms, and streams of gas fall from the ring to the holes. The lab \"Gas round two black holes\", among the related ones on this page, computes that." }),
    lean: range("Inclination to the orbit", [0, 180, 1], 0, { group: "gas", off: bare, text: (v) => `${Math.round(v)}°${v < 0.5 ? ", in its plane" : v > 179.5 ? ", against its sense" : Math.abs(v - 90) < 0.5 ? ", upright on it" : ""}`, note: "Each small disc is inclined about its own hole, and the ring about the middle. From which side you look at all of it is under Your view." }),
    ...looks({ off: bare, thick: (p) => p.gas === "thick", high: 10, notes: {
      high: "The height over the middle of the disc at which there is 0.61 times as much gas as there. The radius is counted from the disc's own hole.",
      hot: "Of the hottest gas. It sets the colours, from red to blue, and is chosen, not worked out: real gas so close to holes of this size would shine in X-rays.",
    }, place: {
      where: choice("It lies", [["all", "Round each hole, and round both"], ["small", "Round each hole only"], ["ring", "Round both only"]], "all", { group: "gas", off: bare }),
      room: range("The small discs fill", [30, 100, 1], 100, { group: "gas", off: (p) => bare(p) || p.where === "ring", text: (v) => `${Math.round(v)}% of their room`, note: "Each begins at the last stable orbit of its own hole. Its room ends where the other hole's tides would tear gas away, and gets smaller as they draw closer." }),
      ring: range("The wide ring ends at", [1.3, 3, 0.05], 2, { group: "gas", off: (p) => bare(p) || p.where === "small", text: (v) => `${v.toFixed(2)} times where it begins`, note: "It begins at twice the distance between the holes, as in simulations: they keep a gap that wide clear." }),
    } }),
    near: range("How near you hover", [...EYE, 1], 40, { group: "eye", log: true, text: (v, p) => (p ? `${round(v * scales(p).km)} km` : `$${Math.round(v)}\\,GM/c^2$`) }),
    wide: range("Width of your view", [8, 100, 1], 38, { group: "eye", text: (v) => `${Math.round(v)}°` }),
    tilt: range("Seen from", [0, 180, 1], 72, { group: "eye", text: (v) => (v < 3 ? "straight above the orbit" : v > 177 ? "straight below the orbit" : Math.abs(v - 90) < 3 ? "the side, along the orbit" : `${Math.round(v < 90 ? v : 180 - v)}° from straight ${v < 90 ? "above" : "below"}`) }),
    play: choice("It plays", [["eased", "Slower as they speed up"], ["even", "Evenly"], ["real", "As fast as it was"]], "eased", { group: "run" }),
    ride: choice("Your eye", [["hover", "Hovers"], ["round", "Goes round with the holes"]], "hover", { group: "eye" }),
    turn: range("Seen from, round the orbit", [-180, 180, 1], 20, { advanced: true, text: (v) => `${Math.round(v)}°` }),
    rounds: range("Begins", [4, 20, 1], 8, { advanced: true, text: (v) => `${Math.round(v)} rounds before the peak`, note: "The holes had been going round for millions of years. The model of the signal reaches back further than this too." }),
    pitch: choice("Sound", [["raised", "Two octaves up"], ["true", "At its own pitch"]], "raised", { advanced: true, look: true, note: "The wave's own pitch is often too low for a small loudspeaker." }),
    check: choice("Beside it, a supercomputer's run", [["on", "Shown"], ["off", "Hidden"]], "on", { group: "run", look: true, when: (p) => twin(p) !== null }),
    steps: choice("Steps of each ray", [["long", "Long"], ["usual", "Usual"], ["short", "Short"]], "usual", {
      advanced: true, note: "30%, 20% or 10% of the way to the nearer hole. They put 99% of the pixels within 0.0011, 0.0003 and 0.0001 radians of where much finer steps do.",
    }),
    detail: choice("Who draws the sky", [["auto", "Graphics card"], ["webgl", "Graphics card, by WebGL 2"], ["coarse", "GRKit, coarse"], ["usual", "GRKit, usual"], ["fine", "GRKit, fine"], ["finest", "GRKit, finest"]], "auto", {
      advanced: true, note: "Rays of light are followed back past both holes while they move. The graphics card does that in single precision, by WebGPU where the browser has it and by WebGL 2 otherwise. GRKit does it in double precision and with fewer pixels, and also where there is no card to use.",
    }),
  },
  presets: {
    GW150914: { heavy: 35.6, light: 30.6, spin: 0, other: 0, distance: 440 },
    GW151226: { heavy: 13.7, light: 7.7, spin: 0.18, other: 0.18, distance: 450 },
    GW170729: { heavy: 50.2, light: 34, spin: 0.37, other: 0.37, distance: 2840 },
    GW190814: { heavy: 23.2, light: 2.59, spin: 0, other: 0, distance: 241 },
    "Spins with the orbit": { heavy: 30, light: 30, spin: 0.8, other: 0.8, distance: 440 },
    "Spins against it": { heavy: 30, light: 30, spin: -0.8, other: -0.8, distance: 440 },
    "With gas round them": { gas: "thick", lean: 0 },
    "With gas that is inclined": { gas: "thick", lean: 50, near: 90 },
    "Beside a simulation": { heavy: 35.6, light: 29.15, spin: 0.33, other: -0.44, distance: 440, check: "on" },
  },
  clock: { unit: "$GM/c^3$", pace: (p, run) => run.pace, real: { unit: "ms", per: (p) => 1000 * scales(p).seconds }, step: 5, rest: 2 },
  scrub: { step: 0.5, label: "Time", text: (t, p) => { const it = scales(p); return when((it.start + t) * it.seconds); } },
  still: (p) => 0.62 * -scales(p).start,
  simulate: (p) => new Fall(p),
  sound: {
    says: "One tone, whose pitch and loudness are those of the wave as it reaches the Earth. It is played two octaves up unless you choose its own pitch under Advanced. Slowed down as the picture is, it lasts longer than it did, but its pitch is that of the moment shown.",
    hear({ frame: { now }, params }) {
      const f = now.omega / (2 * Math.PI * scales(params).seconds);
      ring([["chirp", f * (params.pitch === "raised" ? RAISED : 1), Math.min(now.amp / 0.4, 1)]], { seconds: 0.2, loud: 0.3 });
      return [];
    },
  },
  readings: ({ t, now }) => ({ t, ...now }),
  pictures: {
    stage: asking(canvas(draw, {
      hint: "Drag the sky to see the two holes from another side.",
      label: "What an eye near two black holes would see: the stars behind them bent round two black discs. With gas, a small ring of it glows round each, and a wide one round both. Beside it the orbit from above, and below it the gravitational wave over time.",
      hand: gentle({ down, move, up, cancel: up, key, cursor: "grab" }, { takes: () => true }),
      fits: true,
    })),
    chart: canvas(chart, { label: "The frequency of the wave on the Earth over time, and the distance between the holes." }),
  },
  words: [
    STORY,
    "What is live and what is not: the bending of the light and the wave are worked out while you watch, for the holes that you set. The space round two holes is only approximate. Nobody has a formula for it, so their two fields are added up, which is worst near the merger. This is not numerical relativity: it does not solve Einstein's equations.",
    "Gas can be put round them, though pairs of this kind are expected to have none. Pairs a million times heavier, in the middle of galaxies, may have it. Each hole keeps a small disc for as long as the other one's tides leave room for a stable orbit, and both together clear a gap in a wide ring. Where there can be gas and how its light comes to you is worked out. How gas flows is not.",
    "Drag along the wave to go to any moment. Drag the sky to look from elsewhere: the wave that is sent your way changes too. You can change the holes at any moment, also while they fall.",
    "It opens with GW150914, the first merger ever detected, in September 2015. At its peak it gave off more power than the light of all the stars in the observable universe. It changed the length of a detector 4 km long by less than a hundredth of a proton.",
  ],
  tell(frame, p) {
    const { t, now } = frame;
    const it = scales(p);
    const per = gr.unit(1).seconds; // a Sun's mass as a time, so that power is in Suns a second
    const k = p.check === "on" ? twin(p) : null;
    const apart = now.apart > frame.holes[0].r + frame.holes[1].r;
    const second = now.power / per;
    return {
      story: story(frame, p),
      figure: [(it.total * (1 - it.mass)).toFixed(it.total * (1 - it.mass) < 0.995 ? 2 : 1), "Suns of mass sent out as gravitational waves"],
      key: "Times and pitch are those on the Earth. The expansion of space makes them longer and lower by the redshift.",
      rows: [
        ["Now", `${stage(frame)}, ${when(t * it.seconds)}`],
        ["Pitch of the wave", `${round(now.omega / (2 * Math.PI * it.seconds))} Hz`],
        ["It stretches space here by", `${power(Math.hypot(now.plus, now.cross) * it.strain)} at most`],
        ["Power in waves", second < 0.05 ? "less than 0.1 Suns a second" : `${second < 9.95 ? second.toFixed(1) : round(second)} Suns a second`],
        ["Between the holes", apart ? `${round(now.apart * it.km)} km` : "nothing: they are one"],
        ["Gas still goes round", bare(p) ? null : goes(t > 0 ? 0 : gasLeft(now, p), p, t)],
        ["Speed against each other", apart ? `$${now.speed.toFixed(2)}\\,c$` : null],
        ["What is left", `${suns(it.total * it.mass)}, spin ${Math.round(100 * Math.abs(it.chi))}% of the most${it.chi < -0.005 ? ", the other way round" : ""}`],
        ["It rings at", `${round(it.tone / (2 * Math.PI * it.seconds))} Hz, and fades to a third in ${lasting(it.seconds / it.damping)}`],
        ["Redshift", it.z.toFixed(it.z < 0.0995 ? 3 : 2)],
        ...(k === null ? [] : [["Against the simulation", `${gr.RUNS[k]}: ${(100 * (1 - simulated(p, k).miss)).toFixed(3)}% alike`]]),
      ],
    };
  },
  notes: [
    ["The wave", "It is worked out by a model called IMRPhenomD. Its early part is Einstein's theory expanded in the speed of the holes, post-Newtonian theory, with a few more terms fitted to simulations. From about the last round to the end no expansion holds, and there it is a formula fitted to simulations of the full equations on supercomputers. The pitch and fading of the ringdown follow from the last hole's mass and spin. Those two are fits to simulations as well."],
    ["The picture of the sky", "Rays of light are followed back past both holes, which move while they do. While the picture moves, a browser with WebGPU follows a net of them first, and then one for each pixel wherever neighbours do not go smoothly over into each other, which is round the holes. Once it stands still every pixel has its own. But nobody has a formula for the spacetime of two holes, so the fields of the two are added up. At ten times $GM/c^2$ apart that misses Einstein's equations by about an eighth of the curvature. Closer than that the picture is an illustration. From $30\\,GM/c^3$ after the peak it is exact again, with one spinning hole. The words in the picture say which it is."],
    ["The gas", "Three discs in the plane of the orbit, or inclined against it if you like. Each hole's own disc begins at its last stable orbit and ends where the other hole's tides would tear gas away, at nine tenths of its Roche lobe. That edge closes in with the orbit. For equal holes without spin it reaches the last stable orbit at $8.8\\,GM/c^2$ apart, and then nothing can go round any more: simulations with gas in full general relativity have those discs go at about 8.7. The ring round both begins at twice the distance between the holes at the start, the gap that simulations find, and its edge stays there. Gas would need tens of thousands of $GM/c^3$ to drift in, and the holes fall together in a few thousand at most. So the last hole is left with no gas near it."],
    ["How the gas is lit", "The thin discs are flat and let no light through. Gas goes round its own hole as if that were alone, and is carried along with it. The shift of its light comes from both speeds and from the gravity of both holes. Each point has the colour of a black body, as hot as an evenly fed disc is there by the formula of Novikov and Thorne, and the brightness of its light of all colours together. The holes are fed by their masses. Left out are the slow precession and the warps of discs that are inclined, the streams from the ring to the holes, gas that falls in, and heat from the tides. Invented are the temperature, and with it the colours, where the ring ends, and the clumps that show how it goes round."],
    ["The thick discs", `The same gas in layers that one sees into, like the disc in GRKit's film of a flight through one. They thin out with the height as $e^{-z^2/2H^2}$, H being a set share of the radius, and end at three times H. Towards both their edges they thin out too. Along each ray every bit of gas sends out the light of a black body as hot as the thin disc is at that radius, and swallows as much as it has to for that: $dI/d\\tau=S-I$, with the frequency and the lengths that the gas itself has in the field of both holes. Straight through a layer the optical depth is ${gr.GAS.DEPTH} unless you change it. The film's gas was simulated, magnetic fields and all. These layers are laid out by hand.`],
    ["What it was checked against", "The wave agrees with the detectors' own software to 0.07 radians in phase over the whole signal. Laid over thirteen simulations of the SXS collaboration it is 99.6% alike or better. For GW150914 it gives the last hole's mass and spin, the energy and the greatest power within the published errors. The graphics card's rays agree with GRKit's in double precision to 0.0003 radians for 99% of the pixels, from every distance and for every pair of holes that was tried. The last hole's disc is as large as the formula for its orbiting light has it, to 0.1%, from 20 to $120\\,GM/c^2$ away."],
    ["What is left out", "The orbit is round, and both spins stand upright on it, with or against it. Only the strongest part of the wave is here, the one with twice the rate of the orbit. For equal masses that is about 98% of the energy, but at ten to one only three quarters, so the power shown there is too low. The model is meant for spins up to 85% of the most and mass ratios up to 18. The sliders stop at 85% and at 10."],
    ["What is invented", "The sky and its colours, which are drawn without a shift in frequency. Its thin lines stand 15 degrees apart, to show how light is bent. The eye hovers, also where you have it go round with the holes: it is then another hovering eye at each moment, because none could fly that fast so far out. At each moment you see the light that passed the holes when they sent out the part of the wave that is marked below. The horizons drawn from above are as large as those of single holes at rest."],
    ["The supercomputer's runs", "Where masses and spins are near those of a run that comes with GRKit, its wave is laid over the model's as a dotted line. They are SXS:BBH:0180 and SXS:BBH:0305 of the Simulating eXtreme Spacetimes collaboration's catalogue, used under CC BY 4.0 and thinned out: doi.org/10.5281/zenodo.13159590 and doi.org/10.5281/zenodo.13182440. The second was made to match GW150914."],
  ],
});

// --- the picture ------------------------------------------------------------------------------------------------------------------
/** Where the sky, the orbit from above and the wave go. */
function layout({ w, h, room, params }) {
  const small = w < 560;
  const height = Math.min(Math.max(0.27 * (h - room), 76), 176);
  const bottom = h - room - (room ? 30 : 22);
  const box = { left: small ? 12 : 72, right: w - (small ? 12 : 18), top: bottom - height + 20, bottom };
  const gap = small ? 4 : 8;
  const foot = box.top - (small ? 10 : 16);
  const tall = foot - gap;
  const side = small ? Math.min(0.32 * w, 0.42 * tall) : Math.min(tall, 0.33 * w);
  const sky = { x: gap, y: gap, w: w - 2 * gap - (small ? 0 : side + gap), h: tall };
  const plan = small ? { x: w - gap - side - 5, y: gap + 23, w: side, h: side } : { x: w - gap - side, y: gap, w: side, h: tall };
  // what is live and what is not goes under the orbit where there is room, and on the sky where there is none
  let note = null;
  if (!small && side >= 200) {
    const need = LINE * wrapped(limits(params), side - 4, LIMITS_FONT).length + 6;
    if (tall - need >= 0.55 * side) [note, plan.h] = [{ x: plan.x + 2, y: gap + tall - need + LINE, w: side - 4 }, tall - need];
  }
  return { small, box, sky, plan, note };
}
/** What the reader has to know of the picture without opening anything: first at length, then where there is little room. The words beside the lab say it too. */
const LIMITS = [
  "Worked out live, for the holes that you set: the bending of the light, and the wave.",
  "Approximate: space round two holes. Nobody has a formula for it, so their two fields are just added up. That is worst near the merger.",
  "This is not numerical relativity: it does not solve Einstein's equations.",
];
/** The same of the gas. */
const LIMITS_GAS = "The gas is added for the picture: pairs like these are expected to have none. Where it can go round is worked out, its flow is not.";
const LIMITS_GAS_SHORT = " The gas is added: pairs like these are expected to have none.";
const limits = (p) => (p.gas === "none" ? LIMITS : [...LIMITS, LIMITS_GAS]);
const LIMITS_SHORT = ["Live: the light and the wave. Approximate: space round two holes, whose fields are just added up, worst near the merger. Not numerical relativity."];
const LINE = 17;
const LIMITS_FONT = `12.5px ${SANS}`;
const SHORT_FONT = `11px ${SANS}`;
/** Lines no wider than `wide`, by paragraphs with an empty one between them. */
function wrapped(paragraphs, wide, font) {
  const key = `${wide} ${font} ${paragraphs.join("|")}`;
  const had = wrapped.had.get(key);
  if (had) return had;
  const c = (wrapped.on ??= typeof OffscreenCanvas !== "undefined" ? new OffscreenCanvas(1, 1).getContext("2d") : typeof document !== "undefined" ? document.createElement("canvas").getContext("2d") : new Recorder("")); // the last for a slide's PDF, which no page draws
  c.font = font;
  const lines = [];
  for (const text of paragraphs) {
    if (lines.length) lines.push("");
    let line = "";
    for (const word of text.split(" ")) {
      const next = line ? `${line} ${word}` : word;
      if (line && c.measureText(next).width > wide) {
        lines.push(line);
        line = word;
      } else line = next;
    }
    lines.push(line);
  }
  wrapped.had.set(key, lines);
  return lines;
}
wrapped.had = new Map();
const inside = ({ x, y, w, h }, at) => at.x >= x && at.x <= x + w && at.y >= y && at.y <= y + h;
function down(at, state, view) {
  const { box, sky } = layout(state);
  if (inside({ x: box.left - 14, y: box.top - 14, w: box.right - box.left + 28, h: box.bottom - box.top + 32 }, at)) {
    state.keep.hand = { box };
    view.hold(true);
    return move(at, state, view);
  }
  if (!inside(sky, at)) return false;
  state.keep.hand = { from: at, tilt: state.params.tilt, turn: state.params.turn };
  return true;
}
function move(at, state, view) {
  const { hand } = state.keep;
  if (!hand) return false;
  if (hand.box) {
    const { left, right } = hand.box;
    const it = gr.merger(asked(state.params));
    view.seek(Math.min(Math.max((at.x - left) / (right - left), 0), 1) * (it.end - it.start));
    return true;
  }
  const turn = hand.turn - 0.4 * (at.x - hand.from.x);
  view.set({ turn: ((((turn + 180) % 360) + 360) % 360) - 180, tilt: Math.min(Math.max(hand.tilt - 0.4 * (at.y - hand.from.y), 0), 180) });
  return true;
}
function up(at, { keep }, view) {
  if (keep.hand?.box) view.hold(false);
  keep.hand = null;
}
function key(name, { params }, view) {
  const by = { ArrowUp: { tilt: params.tilt - 3 }, ArrowDown: { tilt: params.tilt + 3 }, ArrowLeft: { turn: params.turn - 4 }, ArrowRight: { turn: params.turn + 4 } }[name];
  if (!by) return false;
  view.set(by);
  return true;
}

/** The whole signal for the charts, kept for as long as it is the same. */
let waves = null;
function whole(p) {
  const binary = asked(p);
  const it = gr.merger(binary);
  const name = `${it.key} ${p.tilt} ${p.turn}`;
  if (waves?.name !== name) waves = { name, ...gr.signal(it.start, it.end, 2401, p.tilt * DEGREE, p.turn * DEGREE) };
  return waves;
}
let compared = null;
function simulated(p, k) {
  const it = gr.merger(asked(p));
  const name = `${it.key} ${p.tilt} ${p.turn} ${k}`;
  if (compared?.key !== name) compared = { ...gr.simulated(k, p.tilt * DEGREE, p.turn * DEGREE), key: name };
  return compared;
}

const NIGHT = { ink: "#f1eff6", soft: "#b9b6c6", line: "rgb(255 255 255 / 0.28)", blue: "#67c5ed", amber: "#ed9c65" };
function draw(c, state) {
  const { frame, params, theme, h, w, keep } = state;
  const { small, box, sky, plan, note } = layout(state);
  const binary = asked(params);
  gr.merger(binary);
  // the sky, from the graphics card, or in GRKit's own pixels
  const eye = eyeOf(params, frame.t);
  const fine = STEPS[params.steps];
  const by = ["auto", "webgl"].includes(params.detail);
  const scene = { binary, fine, ...eye };
  const best = params.detail === "auto" && !state.still ? gpu(keep, state.again) : null;
  const own = best ? windowOn(state, sky, scene, best) : null; // null until the first has come
  const card = by ? own ?? windowOn(state, sky, scene) : null;
  c.fillStyle = "#000000";
  c.fillRect(sky.x, sky.y, sky.w, sky.h);
  if (own) {
    c.drawImage(own, sky.x, sky.y, sky.w, sky.h);
  } else if (card) {
    const [kx, ky] = [card.width / w, card.height / h];
    c.drawImage(card, sky.x * kx, sky.y * ky, sky.w * kx, sky.h * ky, sky.x, sky.y, sky.w, sky.h);
  } else if (card === null) {
    if (!state.still) frame.more = frame.finer; // the view asks for them once more when nothing has moved for a moment (kit/mount.js)
    const it = frame.sky ?? { w: 24, h: 16, pixels: gr.mergerLook(eye, 24, 16, fine) };
    const size = Math.max(sky.w / it.w, sky.h / it.h);
    const [pw, ph] = [it.w * size, it.h * size];
    c.save();
    c.beginPath();
    c.rect(sky.x, sky.y, sky.w, sky.h);
    c.clip();
    pixels(c, { width: it.w, height: it.h, at: [sky.x + (sky.w - pw) / 2, sky.y + (sky.h - ph) / 2, pw, ph], keep: (keep.sky ??= {}), fill: (data) => data.set(it.pixels) });
    c.restore();
  }
  words(c, sky, frame, params, small, !note, card && { name: own ? "WebGPU" : "WebGL 2", rays: own ? best.rays : (card.width * card.height * sky.w * sky.h) / (w * h) });
  if (note) {
    c.font = LIMITS_FONT;
    c.fillStyle = theme.soft;
    c.textAlign = "left";
    c.textBaseline = "alphabetic";
    wrapped(limits(params), note.w, LIMITS_FONT).forEach((line, k) => c.fillText(line, note.x, note.y + k * LINE));
  }
  above(c, plan, frame, params, eye.turn, small ? { ...NIGHT, card: "rgb(0 0 0 / 0.6)" } : { ink: theme.ink, soft: theme.soft, line: theme.line, blue: theme.apart[0], amber: theme.apart[1], card: null }, small);
  strain(c, box, frame, params, theme, small);
}
/** What the window on the sky says of itself. */
function words(c, { x, y, w, h }, frame, params, small, short, card) {
  const it = scales(params);
  const text = small ? 12 : 14;
  const strip = (top, tall) => {
    c.fillStyle = "rgb(0 0 0 / 0.55)";
    c.fillRect(x, top, w, tall);
  };
  strip(y, text + (small ? 6 : 9));
  const said = short ? wrapped([LIMITS_SHORT[0] + (params.gas === "none" ? "" : LIMITS_GAS_SHORT)], w - 12, SHORT_FONT) : [];
  const foot = (small ? 17 : 20) + (said.length ? 14 * said.length + 2 : 0);
  strip(y + h - foot, foot);
  c.fillStyle = NIGHT.ink;
  c.textAlign = "left";
  c.textBaseline = "top";
  c.font = `600 ${text}px ${SANS}`;
  const from = `${round(params.near * it.km)} km away`;
  c.fillText(small || w < 480 ? `Seen from ${from}` : `What you would see from ${from}`, x + 6, y + (small ? 3 : 4));
  c.textBaseline = "alphabetic";
  c.font = SHORT_FONT;
  c.fillStyle = NIGHT.soft;
  said.forEach((line, k) => c.fillText(line, x + 6, y + h - 6 - 14 * (said.length - 1 - k)));
  c.fillStyle = NIGHT.ink;
  c.font = `${small ? 11 : 13}px ${SANS}`;
  const line = y + h - foot + (small ? 12 : 14);
  c.fillText(trust(frame), x + 6, line);
  if (!small && card?.rays) {
    const drew = `${round(card.rays)} rays, live, by ${card.name}`;
    if (c.measureText(trust(frame)).width + c.measureText(drew).width + 40 < w) {
      c.textAlign = "right";
      c.fillStyle = NIGHT.soft;
      c.fillText(drew, x + w - 6, line);
    }
  }
}
/** The orbit from straight above, horizons to scale, and from where it is being looked at. */
function above(c, { x, y, w, h }, frame, params, turn, look, small) {
  const { t, start, holes, now } = frame;
  c.save();
  c.beginPath();
  c.rect(x, y, w, h);
  c.clip();
  if (look.card) {
    c.fillStyle = look.card;
    c.fillRect(x, y, w, h);
  }
  const reach = 0.62 * gr.signal(start, start, 1).apart[0] * Math.max(...holesShare(params)) * 2 + 1.5;
  const head = small ? 0 : 22;
  const size = Math.min(w, h - head) / (2 * reach);
  const [mx, my] = [x + w / 2, y + head + (h - head) / 2];
  const at = ([px, py]) => [mx + size * px, my - size * py];
  // where each has been for a round and a half
  const back = Math.max(start - 0, t - Math.min((1.5 * 4 * Math.PI) / Math.max(now.omega, 0.02), 420));
  const n = 90;
  const way = Array.from({ length: n + 1 }, (_, i) => gr.holes(back + ((t - back) * i) / n));
  const hues = [look.blue, look.amber];
  for (const k of [1, 0]) {
    for (let i = 0; i < n; i += 5) {
      c.globalAlpha = 0.12 + (0.78 * i) / n;
      polyline(c, way.slice(i, i + 6).map((it) => at([it[k].x, it[k].y])), hues[k], small ? 1.25 : 1.75);
    }
  }
  c.globalAlpha = 1;
  // the way to the eye
  const s = Math.sin(params.tilt * DEGREE);
  if (s > 0.1) {
    const a = turn;
    const [ex, ey] = [Math.cos(a), Math.sin(a)];
    const far = 0.96 * reach;
    const tip = at([far * ex, far * ey]);
    polyline(c, [at([(far - 0.22 * reach * s) * ex, (far - 0.22 * reach * s) * ey]), tip], look.soft, 1.5);
    const d = Math.atan2(-ey, ex);
    polyline(c, [2.6, -2.6].map((o) => [tip[0] + 7 * Math.cos(d + o), tip[1] + 7 * Math.sin(d + o)]).toSpliced(1, 0, tip), look.soft, 1.5);
    if (!small) {
      c.font = `12px ${SANS}`;
      c.fillStyle = look.soft;
      c.textAlign = "center";
      const [lx, ly] = at([(far - 0.11 * reach) * ex, (far - 0.11 * reach) * ey]);
      c.fillText("you", lx + 15 * ey, ly + 15 * Math.abs(ex) + 4);
    }
  }
  if (params.gas !== "none") {
    const { inner, share, ring } = gr.mergerGas();
    const band = (px, py, from, to) => {
      if (!(to > from)) return;
      c.beginPath();
      c.arc(px, py, size * to, 0, 2 * Math.PI);
      c.arc(px, py, size * from, 0, 2 * Math.PI, true);
      c.fill("evenodd");
    };
    c.fillStyle = "rgb(232 158 84 / 0.5)";
    holes.forEach((it, k) => band(...at([it.x, it.y]), inner[k], share[k] * now.apart));
    band(mx, my, ...ring);
  }
  const gone = t >= 0; // one horizon round both from about here on
  if (gone) {
    disc(c, mx, my, size * gr.merger(asked(params)).horizon, "#000000", look.ink, 1.25);
  } else holes.forEach((it, k) => disc(c, ...at([it.x, it.y]), Math.max(size * it.r, 1.5), "#000000", hues[k], 1.5));
  if (!small) {
    c.font = `600 14px ${SANS}`;
    c.fillStyle = look.ink;
    c.textAlign = "left";
    c.textBaseline = "top";
    c.fillText("The orbit from above", x + 6, y + 4);
    c.textBaseline = "alphabetic";
  }
  c.restore();
  c.strokeStyle = look.line;
  c.lineWidth = 1;
  c.strokeRect(x + 0.5, y + 0.5, w - 1, h - 1);
}
const holesShare = (p) => [p.heavy / (p.heavy + p.light), p.light / (p.heavy + p.light)];

const NICE = [1, 2, 5];
/** Steps of 1, 2 or 5 times a power of ten, so that about `n` fit into `span`. */
function nice(span, n) {
  const ten = 10 ** Math.floor(Math.log10(span / n));
  return NICE.concat(10).find((k) => k * ten >= span / n) * ten;
}
/** The greatest such step that is less than `v`. */
function below(v) {
  const ten = 10 ** Math.floor(Math.log10(v));
  return NICE.findLast((k) => k * ten <= v) * ten;
}
/** Marks of time on the Earth, 0 at the peak. */
function times(c, { left, right, top, bottom }, it, theme, small, X) {
  const step = nice((it.end - it.start) * it.seconds, small ? 4 : 7);
  const digits = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
  const ms = step < 0.05;
  c.font = `12px ${SANS}`;
  c.textAlign = "center";
  for (let k = Math.ceil((it.start * it.seconds) / step); k * step <= it.end * it.seconds; k++) {
    const x = X((k * step) / it.seconds);
    if (x < left + 1) continue;
    polyline(c, [[x, top], [x, bottom]], theme.line, 1);
    c.fillStyle = theme.soft;
    const label = k === 0 ? "0" : ms ? signs(1000 * k * step, Math.max(0, digits - 3)) : signs(k * step, digits);
    const text = `${label}${k === 0 ? "" : ms ? " ms" : " s"}`;
    const wide = c.measureText(text).width / 2;
    if (x + wide < right + 10 && x - wide > left - 40) c.fillText(text, x, bottom + 14);
  }
}
/** The wave as it comes to the Earth from this side, all of it, and what has come so far. */
function strain(c, box, frame, params, theme, small) {
  const { left, right, top, bottom } = box;
  const it = scales(params);
  const wave = whole(params);
  const X = (t) => left + ((t - it.start) / (it.end - it.start)) * (right - left);
  const middle = (top + bottom) / 2;
  // the same scale from every side, so that it shows how much weaker the waves are that go out along the orbit
  let most = 0;
  for (const a of wave.amp) most = Math.max(most, a);
  const unit = Math.sqrt(5 / (64 * Math.PI)) * 4 * most; // straight above, at the peak
  const high = (0.5 * (bottom - top)) / unit;
  const Y = (v) => middle - high * v;
  const zone = (from, to, name) => {
    const [a, b] = [X(from), X(to)];
    c.font = `${small ? 11 : 13}px ${SANS}`;
    c.fillStyle = theme.soft;
    c.textAlign = "center";
    const wide = c.measureText(name).width;
    const free = name === "ringdown" ? right + 12 - a : b - a; // the last one may stick out
    if (wide < free) c.fillText(name, Math.max((a + b) / 2, name === "ringdown" ? a + 4 + wide / 2 : 0), top - (small ? 0 : 3));
  };
  let plunge = wave.omega.findIndex((v) => v >= WAVE);
  plunge = it.start + ((it.end - it.start) * plunge) / (wave.n - 1);
  c.fillStyle = theme.veil(0.09);
  c.fillRect(X(plunge), top, X(RINGS) - X(plunge), bottom - top);
  times(c, box, it, theme, small, X);
  polyline(c, [[left, middle], [right, middle]], theme.line, 1);
  if (!small) {
    const tick = below(0.8 * unit * it.strain);
    c.font = `11px ${SANS}`;
    c.fillStyle = theme.soft;
    c.textAlign = "right";
    for (const v of [-tick, 0, tick]) c.fillText(short(v), left - 5, Y(v / it.strain) + 4);
  }
  zone(it.start, plunge, "inspiral");
  zone(plunge, RINGS, "merger");
  zone(RINGS, it.end, "ringdown");
  const line = Array.from(wave.plus, (v, i) => [X(it.start + ((it.end - it.start) * i) / (wave.n - 1)), Y(v)]);
  polyline(c, line, theme.rule, 1.25);
  const to = Math.ceil(((frame.t - it.start) / (it.end - it.start)) * (wave.n - 1));
  if (to > 1) polyline(c, line.slice(0, to + 1), theme.apart[0], small ? 1.5 : 2);
  const k = params.check === "on" ? twin(params) : null;
  if (k !== null) {
    const run = simulated(params, k);
    const own = [];
    run.t.forEach((t, i) => t <= it.end && own.push([X(t), Y(run.plus[i])]));
    polyline(c, own, theme.apart[1], small ? 1.75 : 2.25, [1.5, 5]);
    if (!small) {
      c.font = `12px ${SANS}`;
      c.fillStyle = theme.apart[1];
      c.textAlign = "left";
      c.fillText(`dotted: the simulation ${run.name}`, left + 6, bottom - 5);
    }
  }
  const x = X(frame.t);
  polyline(c, [[x, top - 5], [x, bottom + 3]], theme.strong, 1.5);
  disc(c, x, top - 5, 5, theme.strong);
  disc(c, x, Y(frame.now.plus), 3.5, theme.strong);
}

/** How fast the wave swings and how far apart the holes are, over the same time. */
function chart(c, state) {
  const { frame, params, theme, w, h } = state;
  const it = scales(params);
  const wave = whole(params);
  const box = { left: 2, right: w - 2, top: 18, bottom: h - 20 };
  const X = (t) => box.left + ((t - it.start) / (it.end - it.start)) * (box.right - box.left);
  const place = (list, most) => Array.from(list, (v, i) => [X(it.start + ((it.end - it.start) * i) / (wave.n - 1)), box.bottom - (v / most) * (box.bottom - box.top)]);
  const [fast, far] = [1.15 * it.tone, 1.4 * wave.apart[0]];
  times(c, box, it, theme, true, X);
  const level = box.bottom - (it.tone / fast) * (box.bottom - box.top);
  polyline(c, [[box.left, level], [box.right, level]], theme.rule, 1, [4, 4]);
  polyline(c, place(wave.apart, far), theme.apart[1], 1.75);
  polyline(c, place(wave.omega, fast), theme.apart[0], 2);
  const [u, v] = [frame.now.omega / fast, frame.now.apart / far].map((s) => box.bottom - s * (box.bottom - box.top));
  polyline(c, [[X(frame.t), box.top], [X(frame.t), box.bottom]], theme.strong, 1);
  disc(c, X(frame.t), v, 4, theme.apart[1]);
  disc(c, X(frame.t), u, 4, theme.apart[0]);
  c.font = `12px ${SANS}`;
  c.textAlign = "left";
  c.fillStyle = theme.soft;
  c.fillText(`${round(it.tone / (2 * Math.PI * it.seconds))} Hz, the last hole's own pitch`, box.left + 2, level - 5);
  c.fillStyle = theme.apart[1];
  c.fillText("distance apart", box.left + 2, box.bottom - 0.54 * (box.bottom - box.top));
  c.fillStyle = theme.apart[0];
  c.fillText("pitch", box.left + 2, box.bottom - (wave.omega[0] / fast) * (box.bottom - box.top) - 6);
}
