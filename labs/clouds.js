// Two clouds of gas that hold themselves together by their own gravity and collide. GRKit has it all: crates/grkit-methods/src/clouds.rs and ball.rs, and crates/grkit-web/src/clouds.rs for the labs. Where the browser lends its
// graphics card, parts/clouds-gpu.js does the same there on many more cells, and parts/clouds-view.js lets light through the gas.

import { STORY, choice, define, range } from "./kit/define.js";
import { SANS, pixels, polyline } from "./kit/draw.js";
import { gentle } from "./kit/gentle.js";
import * as gr from "./kit/gr.js";
import { canvas } from "./kit/pictures.js";
import { Clouds } from "./parts/clouds-gpu.js";
import { PAIR, TENS, View, shade } from "./parts/clouds-view.js";
import { HOT } from "./parts/gas.js";

await gr.load();

// A length of 1 is a million km, so G = c = 1 gives the rest: a time of 1 is that over c, and a mass of 1 is what has GM/c² of that
const SUNS = 1e6 / gr.unit(1000).km; // thousand Suns in a mass of 1
const SECONDS = 1e9 / 299792458;
const DEGREE = Math.PI / 180;
const ALONE = typeof document === "undefined" && typeof WorkerGlobalScope === "undefined";
const MOST = 0.9; // of what a cloud can carry before it gives way: no further in this lab yet

const limits = new Map();
/** What a cloud of such gas can carry at most, in thousand Suns for each million km of its radius. */
function limit(gamma) {
  if (!limits.has(gamma)) limits.set(gamma, gr.meetingLimit(gamma));
  return limits.get(gamma);
}
const carries = (gamma, r) => 0.5 * limit(gamma).compact * r * SUNS;
const asked = (p) => ({ m: [p.one / SUNS, p.two / SUNS], r: [p.wide1, p.wide2], gamma: p.gamma, near: p.near, fast: p.fast });
/** How long the larger cloud would take to fall together, more or less. */
const falling = ({ m, r }) => Math.sqrt(Math.max(...r) ** 3 / (m[0] + m[1]));
const WEIGHTS = ["one", "two"];
const SHAPES = ["wide1", "wide2", "gamma", "near", "fast", "cells", "by"];
const eyeOf = (p) => (p.seen === "cut" ? { cut: true, tilt: 0, turn: 0, half: p.half } : { tilt: p.tilt * DEGREE, turn: p.turn * DEGREE, far: p.far, half: Math.tan((p.open * DEGREE) / 2) });
const lookOf = (p) => ({ deep: p.deep, power: 2, bright: p.bright, hot: p.hot, whose: p.colour === "whose" });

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

const LONG = 16; // times `falling` that a run goes on
const PACE = 0.55; // of those in a second
const CELLS = [64, 96, 128, 160, 192]; // to a side
const VIEW = [1200, 800]; // pixels, once nothing moves
const QUICK = 14; // milliseconds that a picture may take while it plays
const SHARE = 7; // and those of them that are for the gas
const RESTING = 120; // and a stretch of work once it stands still
const OWN = { cells: 32, views: [[96, 64], [240, 160], [480, 320]], print: 32 }; // GRKit by itself
const KEPT = { times: 8, bytes: 6e8 }; // states to go back to

/** The run, on a graphics card or by GRKit itself. It has to go through every moment in turn, so the clock waits for it. */
class Meeting {
  t = 0;
  rest = 0;
  shown = null;
  beat = 1000 / 60; // milliseconds from one picture to the next, on the whole
  constructor(p) {
    this.p = p;
    this.#facts(p);
    if (p.by === "js" || !globalThis.navigator?.gpu) this.#alone();
  }
  #facts(p) {
    this.asked = asked(p);
    this.facts = gr.meeting(this.asked);
    this.unit = falling(this.asked);
    this.end = LONG * this.unit;
    this.history = [];
    this.weights = WEIGHTS.map((k) => p[k]);
    this.events = []; // what was done to the weights, and when: going back goes through it again
    this.kept = [];
    const { clouds } = this.facts;
    this.over = { dense: Math.max(...clouds.map((c) => c.middle)), warm: Math.max(...clouds.map((c) => c.press / c.middle)) };
  }
  get pace() {
    const usual = PACE * this.unit;
    // as fast as the card takes the gas on, so that it never has to wait for that
    return this.on && this.now ? Math.min(usual, (0.95 * this.#steps * this.now.step * 1000) / this.beat) : usual;
  }
  /** How many steps of the gas are the share of one picture. */
  get #steps() {
    return Math.max(Math.round((Math.max(SHARE, 0.3 * this.beat) * Meeting.rate) / 1000 / this.on.n ** 3), 1);
  }
  // --- by GRKit itself
  #alone() {
    gr.meeting(this.asked);
    this.size = ALONE ? OWN.print : OWN.cells;
    gr.meetingBegin(this.size);
    this.own = Meeting.mine = this;
    this.first = this.now = gr.meetingCounts();
    this.#note(this.now);
  }
  #note(now) {
    const { history } = this;
    while (history.length && history.at(-1).t >= now.t) history.pop();
    history.push(now);
  }
  /** GRKit has one run at a time, and another view may have begun its own. Then this one begins anew. */
  #mine() {
    if (Meeting.mine === this) return;
    this.#again();
  }
  /** From the beginning, with the weights of then. */
  #again() {
    const { events } = this;
    this.#alone();
    this.events = events.map((e) => ({ ...e, done: false }));
  }
  #goOwn(goal, most) {
    const from = performance.now();
    for (;;) {
      const next = this.events.find((e) => !e.done);
      const to = Math.min(goal, next?.t ?? Infinity);
      const at = gr.meetingGo(to, 1);
      if (next && at >= next.t * (1 - 1e-9)) {
        gr.meetingWeigh(next.by);
        next.done = true;
      }
      this.now = gr.meetingCounts();
      this.#note(this.now);
      if (at >= goal * (1 - 1e-9) || performance.now() - from > most) return at;
    }
  }
  // --- on the card
  async #find() {
    const it = await device();
    const make = async () => Object.assign(this, { on: await Clouds.make(it), view: await View.make(it) });
    if (!it || !(await make().catch((e) => void console.warn(`The graphics card does not do this. ${e.message}`)))) return this.#alone();
    if (!Meeting.rate) { // how many cells it takes on by a step in a second
      const n = 64;
      this.on.begin(n, this.facts);
      this.on.go(2);
      await it.queue.onSubmittedWorkDone();
      let [steps, took] = [0, 0];
      const from = performance.now();
      while (took < 120) {
        this.on.go(4);
        steps += 4;
        await it.queue.onSubmittedWorkDone();
        took = performance.now() - from;
      }
      Meeting.rate = (1000 * steps * n ** 3) / took;
    }
    // n steps a second, more or less, take the collision through in time, and each of them n³ cells
    this.size = Number(this.p.cells) || (CELLS.findLast((n) => n ** 4 * 1.2 * 2 * PACE < 0.06 * SHARE * Meeting.rate) ?? CELLS[0]);
    await this.#begin();
  }
  async #begin() {
    const { on } = this;
    this.#free();
    on.begin(this.size, this.facts);
    await this.#count();
    this.first = this.now;
    this.at = this.t = Math.min(this.t, this.end);
    if (this.now.t < this.t) this.at = this.now.t;
  }
  async #count() {
    const now = await this.on.counts();
    this.now = now;
    this.#note(now);
    const every = this.end / Math.min(KEPT.times, Math.max(Math.floor(KEPT.bytes / (28 * this.size ** 3)), 1));
    if (!this.kept.length || now.t >= this.kept.at(-1).t + every) this.kept.push({ t: now.t, state: this.on.keep(), events: this.events.filter((e) => e.done).length });
    return now;
  }
  #free() {
    for (const { state } of this.kept) state.destroy();
    this.kept = [];
  }
  /** Back to the last state that is kept from before `t`. */
  #back(t) {
    const k = Math.max(this.kept.findLastIndex((it) => it.t <= t), 0);
    const it = this.kept[k];
    this.on.back(it.state);
    this.events.forEach((e, i) => (e.done = i < it.events));
    this.now = { ...this.now, t: it.t };
  }
  /** Towards `goal` by so many steps, and by what was done to the weights on the way. */
  #go(goal, steps) {
    const next = this.events.find((e) => !e.done);
    if (next && next.t <= this.now.t * (1 + 1e-6)) {
      this.on.weigh(next.by);
      next.done = true;
      return this.#go(goal, steps);
    }
    this.on.go(steps, Math.min(goal, next?.t ?? Infinity));
  }
  set(p, changed) {
    if (changed.some((k) => SHAPES.includes(k))) return false;
    const weighed = changed.some((k) => WEIGHTS.includes(k));
    this.p = p;
    this.rest = 0;
    this.shown = null;
    if (!weighed) return true;
    const t = this.now?.t ?? 0;
    if (!this.t) { // nothing has happened yet: other clouds
      const { own } = this;
      this.#free();
      this.#facts(p);
      this.now = null;
      if (own) this.#alone();
      else this.fresh = true;
      return true;
    }
    const had = this.#had;
    const by = WEIGHTS.map((k, i) => p[k] / had[i]);
    // what came later than now has not happened with these weights
    for (const it of this.kept.filter((it) => it.t > t)) it.state.destroy();
    this.kept = this.kept.filter((it) => it.t <= t);
    this.events = this.events.filter((e) => e.done);
    this.history = this.history.filter((e) => e.t <= t);
    const last = this.events.at(-1);
    if (last && last.t === t) last.by = last.by.map((v, k) => v * by[k]);
    else this.events.push({ t, by: [...by], done: true });
    if (this.own) {
      gr.meetingWeigh(by);
      this.now = gr.meetingCounts();
    } else this.weighs = (this.weighs ?? [1, 1]).map((v, k) => v * by[k]);
    return true;
  }
  /** What each cloud weighs now: what it did at first, and what was done to it since. Back at an earlier time that is not what the sliders say. */
  get #had() {
    return this.events.filter((e) => e.done).reduce((all, e) => all.map((v, k) => v * e.by[k]), this.weights);
  }
  advance(by) {
    this.t = Math.min(this.t + by, this.end);
    this.playing = true;
    this.rest = 0;
    this.shown = null;
  }
  seek(t) {
    this.rest = t === this.t ? this.rest + 1 : 0;
    this.t = t;
    this.playing = false;
    this.shown = null;
  }
  async #work() {
    const { on } = this;
    if (this.fresh) {
      this.fresh = false;
      await this.#begin();
    }
    if (this.weighs) {
      on.weigh(this.weighs);
      this.weighs = null;
      await this.#count();
    }
    const from = performance.now();
    if (this.playing && this.began) this.beat += 0.1 * (Math.min(from - this.began, 200) - this.beat);
    this.began = this.playing ? from : null;
    const near = 1e-5 * this.unit;
    if (this.t < this.now.t - near) this.#back(this.t);
    let work = 0;
    if (this.playing) {
      // the same little for each picture, and sent along with it: waiting for the card costs as much time as the work
      if (this.now.t < this.t - near) {
        const steps = Math.min(this.#steps, Math.ceil((this.t - this.now.t) / this.now.step) + 1);
        this.#go(this.t, steps);
        work = (1000 * steps * on.n ** 3) / Meeting.rate;
      }
    } else {
      while (this.now.t < this.t - near && performance.now() - from < RESTING) {
        this.#go(this.t, 4);
        await this.#count();
      }
    }
    const counts = this.#count();
    const key = JSON.stringify([eyeOf(this.p), lookOf(this.p)]);
    const moved = this.seen?.key !== key;
    on.shoot(this.over.dense, this.over.warm);
    await this.#see(work, moved ? key : this.seen.key);
    const now = await counts;
    const left = this.t - now.t > near;
    if (this.playing && left) this.t = now.t; // the clock goes on from where the gas is
    this.shown = { now, sky: this.seen, more: !this.playing && (left || !this.seen.whole), by: "webgpu", cells: on.n, ...(this.playing && { each: this.beat }) };
  }
  /** What the eye sees. While things move in as many pixels as there is time for, and then in all of them, strip by strip. */
  async #see(work, key) {
    const { on, p, view } = this;
    const still = this.rest && !this.playing && this.now.t >= this.t - 1e-5 * this.unit;
    const mark = `${key} ${this.now.t} ${this.now.mass}`;
    const draw = (w, h, ...rows) => view.picture(on, eyeOf(p), lookOf(p), w, h, ...rows);
    if (!still || this.seen?.mark !== mark) {
      const [w, h] = VIEW.map((v) => Math.round((v * (this.share ??= 0.5)) / 8) * 8);
      const from = performance.now();
      const all = await draw(w, h);
      const took = Math.max(performance.now() - from - work, 0.5);
      this.share = Math.min(Math.max(this.share * Math.min(Math.max(Math.sqrt((QUICK - SHARE) / took), 0.7), 1.1), 0.2), 1);
      this.seen = { key, mark, w, h, pixels: all };
      this.sheet = null;
    }
    if (still && !this.seen.whole) {
      const [w, h] = VIEW;
      const sheet = (this.sheet ??= { rows: 0, pixels: new Uint8ClampedArray(4 * w * h) });
      const from = performance.now();
      while (sheet.rows < h && performance.now() - from < RESTING) {
        const rows = Math.min(100, h - sheet.rows);
        sheet.pixels.set(await draw(w, h, sheet.rows, rows), 4 * w * sheet.rows);
        sheet.rows += rows;
      }
      if (sheet.rows >= h) this.seen = { key, mark, w, h, pixels: sheet.pixels, whole: true };
    }
  }
  get pending() {
    if (this.shown || this.own) return null;
    if (!this.on) return (this.finding ??= this.#find()).then(() => (this.own ? null : this.#work()));
    return this.#work();
  }
  /** The same by GRKit itself: in double precision, on few cells and slowly. */
  #alike() {
    this.#mine();
    if (this.t < this.now.t * (1 - 1e-9)) this.#again();
    const still = ALONE && !this.playing; // a program that wants one picture, and nobody who waits
    const at = this.now.t < this.t ? this.#goOwn(this.t, still ? Infinity : this.rest ? RESTING : 40) : this.now.t;
    const left = at < this.t * (1 - 1e-9);
    if (this.playing && left) this.t = at;
    const { p, now } = this;
    const views = still ? OWN.views.slice(-1) : OWN.views;
    const key = JSON.stringify([eyeOf(p), lookOf(p), now.t, now.mass]);
    if (this.seen?.key !== key) this.seen = { key, next: 0 };
    const size = views[this.seen.next];
    if (size && (!this.seen.next || (!left && !this.playing && this.rest))) {
      const [w, h] = size;
      const look = lookOf(p);
      const all = p.seen === "cut" ? gr.meetingCut(p.half, this.over, w, h) : gr.meetingSee(eyeOf(p), { ...look, ...this.over }, w, h);
      this.seen = { key, next: this.seen.next + 1, w, h, pixels: shade(all, look, p.seen === "cut") };
    }
    this.shown = { now, sky: this.seen, more: !this.playing && (left || this.seen.next < views.length), by: "js", cells: this.size };
  }
  frame() {
    if (!this.shown && this.own) this.#alike();
    const { asked: of, facts, first, history, shown, p } = this;
    return { t: shown?.now.t ?? 0, asked: this.t, ...shown, first, history: [...history], half: facts.half, r: of.r, gamma: of.gamma, unit: this.unit, end: this.end, m: this.#had, changed: this.events.length, spare: [] };
  }
  destroy() {
    this.#free();
    this.on?.destroy();
    this.view?.destroy();
  }
}

// --- words --------------------------------------------------------------------------------------------------------------------------
const percent = (v) => (v > 0 && v < 0.0005 ? "under 0.1%" : `${(100 * v).toFixed(v < 0.0995 ? 1 : 0)}%`);
const suns = (v) => `${v < 9.95 ? v.toFixed(1) : Math.round(v)} thousand Suns`;
/** The mean density of a cloud over that of water. */
const density = (m, r) => (m * 1e3 * 1.98841e33) / ((4 / 3) * Math.PI * (r * 1e11) ** 3);
const dense = (v) => (v < 0.0995 ? `${(1000 * v).toPrecision(2)} g for each litre` : `${v < 9.95 ? v.toFixed(1) : Math.round(v).toLocaleString("en-AU")} times water`);
const span = (t) => (t * SECONDS < 99.5 ? `${(t * SECONDS).toFixed(t * SECONDS < 9.95 ? 1 : 0)} s` : `${(t * SECONDS / 60).toFixed(1)} min`);

function story(frame) {
  const { now, first, unit } = frame;
  if (!now || !first) return "";
  const t = now.t / unit;
  const warm = now.warm / first.warm;
  if (t < 0.6) return "Each cloud is in balance: its gravity pulls inwards, and its pressure holds against that. Now they fall towards each other.";
  if (t < 2.2) return "As they come closer each raises tides on the other. They stretch towards each other.";
  if (t < 5 && warm > 1.5) return `They have met faster than sound goes in them. The shock between them has made the hottest gas ${warm.toFixed(0)} times as hot as it was.`;
  if (now.moving + now.inner + now.bound < 0 && t > 9) return "What is left goes on falling back onto itself. Each round stirs the two gases further into each other.";
  return "The hot gas pushes outwards. It cools as it spreads, and its own gravity slows it down again.";
}
function tell(frame, p) {
  const { now, first, m, r, gamma, cells, by, each, half } = frame;
  if (!now) return { story: "" };
  const all = now.moving + now.inner + now.bound;
  const began = first.moving + first.inner + first.bound;
  const share = [0, 1].map((k) => m[k] / carries(gamma, r[k]));
  const gone = 1 - now.mass / ((m[0] + m[1]) / SUNS);
  return {
    story: story(frame),
    figure: [`${(now.warm / first.warm).toFixed(1)}×`, "as hot as the hottest gas was at first"],
    key: p.colour === "whose" ? "Blue is the first cloud's gas, and orange the second one's." : "Colour and brightness tell how hot the gas is.",
    rows: [
      ["The first cloud", `${dense(density(m[0], r[0]))}, ${percent(share[0])} of the most that it can carry`],
      ["The second cloud", `${dense(density(m[1], r[1]))}, ${percent(share[1])}`],
      ["Gone over the grid's edge", gone > 5e-4 ? percent(gone) : null],
      ["Energy, kept to", frame.changed || gone > 5e-4 ? null : percent(Math.abs(all / began - 1) * Math.abs(began / first.bound))],
      ["Newton's gravity is off by about", percent((2 * Math.max(...[0, 1].map((k) => m[k] / SUNS / r[k]))) )],
      ["Cells", `${cells} each way, by ${by === "webgpu" ? "the graphics card" : "the processor"}, each ${Math.round((2000 * half) / cells)} thousand km wide`],
      each ? ["Pictures", `${Math.round(1000 / each)} a second`] : null,
    ].filter((row) => row && row[1] !== null),
  };
}
const weight = (k) => ({
  log: true, group: "clouds", text: (v, p) => (p ? `${suns(v)}, ${percent(v / carries(p.gamma, p[k]))} of its limit` : suns(v)),
  limits: (p) => [1, Math.floor(10 * MOST * carries(p.gamma, p[k])) / 10],
});

export default define({
  name: "clouds",
  title: "Two clouds of gas collide",
  tab: "Clouds",
  line: "Two clouds of gas, each held together by its own gravity, fall into each other.",
  thumb: { from: 0, to: 200, seconds: 11, params: {} },
  backends: ["js"],
  heavy: true,
  limit: 1000,
  groups: [["clouds", "The clouds"], ["way", "How they meet"], ["view", "Your view"], ["light", "Their light"]],
  modes: "seen",
  params: {
    seen: choice("Seen", [["eye", "In 3D"], ["cut", "Cut through the middle"]], "eye", { group: "view", note: "The cut is along the plane that they go round in." }),
    one: range("The first weighs", [1, 400, 0.1], 20, { ...weight("wide1"), note: "While it runs the cloud gets heavier or lighter where it is: each bit of its gas goes on as fast as it went, and gets as much hotter as the cloud gets heavier, so that it stays in balance and as wide as it was." }),
    two: range("The second weighs", [1, 400, 0.1], 20, weight("wide2")),
    wide1: range("The first's radius", [0.4, 2, 0.05], 1, { group: "clouds", text: (v) => `${v.toFixed(2)} million km` }),
    wide2: range("The second's radius", [0.4, 2, 0.05], 1, { group: "clouds", text: (v) => `${v.toFixed(2)} million km` }),
    near: range("They would pass at", [0, 1.2, 0.05], 0.3, { group: "way", text: (v) => (v < 0.025 ? "nothing: head on" : `${v.toFixed(2)} of both radii`), limits: (p) => [0, Math.min(1.2, Math.floor((20 * 1.3 * p.fast ** 2) / Math.max(1 - p.fast ** 2, 0.01)) / 20)], note: "How close their middles would come if each were a point. Below 1 they touch. Slow ones can't pass as far off." }),
    fast: range("Their speed", [0.6, 1.6, 0.05], 0.9, { group: "way", text: (v) => `${v.toFixed(2)} of falling from far away` }),
    tilt: range("Seen from", [0, 90, 1], 55, { group: "view", when: (p) => p.seen === "eye", text: (v) => (v < 3 ? "straight above" : `${Math.round(v)}° from straight above`) }),
    turn: range("Seen from, round them", [-180, 180, 1], -75, { group: "view", when: (p) => p.seen === "eye", text: (v) => `${Math.round(v)}°` }),
    far: range("How near you are", [3, 20, 0.1], 9, { group: "view", log: true, when: (p) => p.seen === "eye", text: (v) => `${v.toFixed(1)} million km` }),
    open: range("Width of your view", [10, 90, 1], 42, { group: "view", when: (p) => p.seen === "eye", text: (v) => `${Math.round(v)}°` }),
    half: range("How much is shown", [0.5, 8, 0.1], 3, { group: "view", log: true, when: (p) => p.seen === "cut", text: (v) => `${(2 * v).toFixed(1)} million km from top to bottom` }),
    colour: choice("Colour tells", [["heat", "How hot it is"], ["whose", "Whose gas it is"]], "heat", { group: "light" }),
    hot: range("Its colour", [...HOT, 100], 9000, { group: "light", log: true, when: (p) => p.colour === "heat", text: (v) => `as at ${Math.round(v / 100) * 100} K`, note: "Of gas as hot as the hotter cloud's middle at first. The number is chosen: real gas that holds up such clouds has billions of degrees and more." }),
    bright: range("How bright it is shown", [0.1, 50, 0.01], 6, { group: "light", log: true, text: (v) => `${v.toFixed(v < 0.995 ? 2 : 1)}×` }),
    deep: range("Its opacity", [0.3, 200, 0.1], 20, { group: "light", log: true, when: (p) => p.seen === "eye", text: (v) => `a million km hold back ${percent(-Math.expm1(-v * 0.1))} at a tenth of the density` }),
    gamma: range("The gas", [1.5, 2, 1 / 60], 5 / 3, { advanced: true, text: (v) => `$\\Gamma=${v.toFixed(2)}$${Math.abs(v - 5 / 3) < 0.01 ? ", gas of atoms" : ""}`, note: "How much its pressure grows when it is pressed together, $P\\propto\\rho^\\Gamma$ without heat. It sets how dense the middle of a cloud is, and how much it can carry." }),
    cells: choice("Cells each way", [["auto", "As many as the card takes on smoothly"], ...CELLS.map((n) => [String(n), String(n)])], "auto", { advanced: true }),
    by: choice("Worked out by", [["auto", "Graphics card, if there is one"], ["js", "GRKit on the processor"]], "auto", { advanced: true, note: "The card works in single precision on many cells, and GRKit's own code in double precision on 32 each way, slowly." }),
  },
  presets: {
    "Off centre": { seen: "eye", one: 20, two: 20, wide1: 1, wide2: 1, near: 0.3, fast: 0.9 },
    "Head on": { seen: "eye", one: 20, two: 20, wide1: 1, wide2: 1, near: 0, fast: 1, tilt: 80 },
    "A dense one through a thin one": { seen: "eye", one: 30, two: 6, wide1: 0.5, wide2: 1.5, near: 0.2, fast: 1 },
    "They graze": { seen: "eye", one: 20, two: 20, wide1: 1, wide2: 1, near: 0.8, fast: 0.8 },
    "Whose gas goes where": { seen: "cut", colour: "whose", half: 3 },
  },
  clock: { unit: "million km/c", hold: false, real: { unit: "s", per: () => SECONDS }, pace: (p, run) => run.pace, step: 5, rest: 2 },
  scrub: { step: 0.1, label: "Time", text: (t) => span(t) },
  still: 10,
  simulate: (p) => new Meeting(p),
  readings: ({ t, now }) => ({ t, ...now }),
  pictures: {
    stage: canvas(draw, {
      label: "Two glowing balls of gas that fall into each other, flash where they meet, and fling gas out.",
      hint: "Drag to look from elsewhere.",
      hand: gentle({ down, move, up, cancel: up, key, cursor: "grab" }, { takes: () => true }),
    }),
    chart: canvas(chart, { label: "How the energy goes from motion to heat and back, and gravity's share of it." }),
  },
  words: [
    STORY,
    "Each cloud is held together by its own weight alone. Change how much either weighs, also while they fall, and it stays as wide as it is but gets denser and hotter.",
  ],
  tell,
  notes: [
    ["What holds a cloud together", "Nothing but its own gravity, and its pressure against that. For gas whose pressure goes as $P=K\\rho^\\Gamma$ that is Lane and Emden's ball of 1870 and 1907, $\\theta''+\\tfrac{2}{\\xi}\\theta'=-\\theta^n$ with $n=1/(\\Gamma-1)$. Both clouds begin as such balls. Gas of atoms has $\\Gamma=5/3$, and the middle of its ball is six times as dense as the whole on average."],
    ["What a slider does to it", "The radius stays, and the density goes as the mass $m$. To balance its own weight the pressure has to go as $m^2$, so the gas gets hotter as $m$. While the lab runs, a change is made to all of that cloud's gas at once, wherever it is by then: each bit goes on as fast as before, and has $m'/m$ times the mass and $m'/m$ times the heat for each unit of it. So a cloud by itself stays in balance. Nature has no such slider: the mass comes from nowhere."],
    ["What is computed", "The gas is a fluid on an even grid in three dimensions. What leaves a cell enters the next one, with its momentum and its energy. Gravity comes from the gas itself, by Poisson's equation $\\nabla^2\\varphi=4\\pi G\\rho$ at every half step. Where gas meets faster than its sound goes a shock forms and heats it. Nothing cools it but that it spreads."],
    ["Newton's gravity, and what a cloud can carry", "Gravity here is Newton's. For a cloud of mass $m$ and radius $R$ it is off by about $2Gm/Rc^2$. By Einstein pressure pulls as well, so that a cloud that is heavy enough for its size can't be held up by any pressure of its gas. For each $\\Gamma$ the lab works out where that happens, from the equation of Tolman, Oppenheimer and Volkoff for a ball at rest: for $\\Gamma=5/3$ at $R=3.72$ times $2Gm/c^2$. The sliders end at nine tenths of that mass, where Newton is off by a quarter."],
    ["How much such clouds weigh", "All of it can be made larger or smaller by one factor: a cloud ten times as wide and ten times as heavy does the same, ten times as slowly. For the sizes here it comes to thousands of Suns in a ball about as wide as the Sun. Nobody has seen such clouds. Gas in them would be as hot as billions of degrees, and light would carry most of its weight, for which $\\Gamma$ is close to $4/3$ and the limit comes far sooner. The lab shows what gas and its gravity do, and not a thing in the sky."],
    ["The picture", "For every point of it a ray goes straight through the gas. Each bit gives out light as the square of how hot it is, and holds back some of what comes from behind. That is a choice, made to show both clouds and the shock at once: a black body shines as the fourth power, and the shock would outshine the clouds by a factor of thousands. Light is not bent here and takes no time."],
    ["What it was checked against", "A single cloud keeps still: in six times $\\sqrt{R^3/Gm}$ its middle stays as dense to 3% on 64 cells each way, and with cells half as wide that error is a quarter. Gas without pressure falls in on time, and shock tubes and blasts go as their formulas say. In a head-on collision like one of the stellar collision lab, which follows the gas by 80,000 bodies and not on a grid, both lose 3.1% of the gas, and motion, heat and gravity rise and fall together in both. The energy of all three stays the same to 0.2% of itself on 96 cells each way while all the gas is on the grid. The limit of each cloud was worked out twice, by two forms of the equation, and agrees to five digits. The graphics card, in single precision, and GRKit's own code, in double, differ by less than a thousandth of the gas up to the crash, and by 1.5% of it after 300 steps."],
    ["What symbols and proofs cover", "SymPy works out from the start Lane and Emden's balls, the limit of a cloud in 20 digits, the flow through a face, free fall, and that the grid's gravity gives no push to the gas as a whole. Lean proves that a cloud that is made heavier stays in balance, that the steps leave balanced gas alone, that the grid's gravity gives no push, and that it takes from the motion what the gas gains. Neither says how close a grid comes to real flow: that is measured. Gravity on the grid and the whole collision have no proof."],
    ["What is left out", "Einstein's gravity, and so the collapse of what gets too heavy. The light inside the gas, which would carry heat and weight. Magnetic fields, turning clouds, and atoms that are torn apart. On the grid the gases mix a little where they only touch, by about a cell or two."],
  ],
});

// --- the picture ------------------------------------------------------------------------------------------------------------------
const LIMITS = [["Newton's gravity, which would have to be Einstein's for much heavier clouds.", "The colours are chosen: real gas as hot as this shines in gamma rays."], ["Newton's gravity. Colours chosen."]];
function draw(c, { frame, params, theme, w, h, room, head = 0, keep }) {
  const tall = h - room;
  const { sky } = frame;
  if (!sky?.pixels) return;
  const size = params.seen === "cut" ? Math.min(w, tall) / Math.min(sky.w, sky.h) : Math.max(w / sky.w, tall / sky.h);
  c.save();
  c.beginPath();
  c.rect(0, 0, w, tall);
  c.clip();
  c.fillStyle = "#000000";
  c.fillRect(0, 0, w, tall);
  pixels(c, { width: sky.w, height: sky.h, at: [(w - size * sky.w) / 2, (tall - size * sky.h) / 2, size * sky.w, size * sky.h], keep: (keep.sky ??= {}), fill: (data) => data.set(sky.pixels) });
  const small = Math.min(w, tall) < 420;
  const text = small ? 11 : 12.5;
  const left = small ? 10 : 16;
  c.font = `${text}px ${SANS}`;
  c.textAlign = "left";
  c.textBaseline = "alphabetic";
  const tag = (line, y) => {
    c.fillStyle = "rgb(0 0 0 / 0.6)";
    c.fillRect(left - 3, y - text, c.measureText(line).width + 6, text + 5);
    c.fillStyle = "#c4c1cf";
    c.fillText(line, left, y);
  };
  LIMITS[small ? 1 : 0].forEach((line, k) => tag(line, head + (head && 6) + (small ? 15 : 22) + (small ? 15 : 18) * k));
  // how long a million km is
  const point = params.seen === "cut" ? Math.min(w, tall) / (2 * params.half) : (size * Math.min(sky.w, sky.h)) / (2 * params.far * Math.tan((params.open * DEGREE) / 2));
  const nice = [0.1, 0.2, 0.5, 1, 2, 5].findLast((v) => v * point < 0.3 * w) ?? 0.1;
  const y = tall - (small ? 12 : 16);
  polyline(c, [[left, y - 4], [left, y], [left + nice * point, y], [left + nice * point, y - 4]], "#ffffff", 1.5);
  polyline(c, [[0, tall - 0.5], [w, tall - 0.5]], theme.rule, 1);
  tag(`${nice} million km${params.seen === "cut" ? `, ${TENS} tens of density from black to full` : ""}`, y - 9);
  c.restore();
}
const round = (turn) => ((((turn + 180) % 360) + 360) % 360) - 180;
const between = (v, [from, to]) => Math.min(Math.max(v, from), to);
function down(p, { keep, params }) {
  keep.hand = { from: p, tilt: params.tilt, turn: params.turn, half: params.half };
  return true;
}
function move(p, { keep: { hand }, h, params }, view) {
  if (!hand) return false;
  if (params.seen === "cut") view.set({ half: between(hand.half * Math.exp((2 * (p.y - hand.from.y)) / h), [0.5, 8]) });
  else view.set({ turn: round(hand.turn - 0.4 * (p.x - hand.from.x)), tilt: between(hand.tilt - 0.4 * (p.y - hand.from.y), [0, 90]) });
  return true;
}
function up(_, { keep }) {
  keep.hand = null;
}
function key(name, { params: { tilt, turn, half, seen } }, view) {
  const by = seen === "cut"
    ? { ArrowUp: { half: between(half / 1.08, [0.5, 8]) }, ArrowDown: { half: between(half * 1.08, [0.5, 8]) } }[name]
    : { ArrowUp: { tilt: between(tilt - 3, [0, 90]) }, ArrowDown: { tilt: between(tilt + 3, [0, 90]) }, ArrowLeft: { turn: round(turn - 4) }, ArrowRight: { turn: round(turn + 4) } }[name];
  if (!by) return false;
  view.set(by);
  return true;
}

/** Where the energy is, as time goes on. */
function chart(c, { frame, theme, w, h }) {
  const { history, first, end, now } = frame;
  if (!first || !now) return;
  const [left, right, top, bottom] = [2, w - 2, 20, h - 20];
  const most = 1.15 * Math.max(...history.flatMap((s) => [s.moving, s.inner, -s.bound]), 1e-12);
  const x = (t) => left + (t / end) * (right - left);
  const y = (v) => top + (0.5 - 0.5 * (v / most)) * (bottom - top);
  polyline(c, [[left, y(0)], [right, y(0)]], theme.rule, 1);
  c.font = `12px ${SANS}`;
  c.textAlign = "left";
  const lines = [["motion", theme.apart[0], (s) => s.moving], ["heat", theme.apart[1], (s) => s.inner], ["gravity", theme.apart[2], (s) => s.bound], ["all", theme.ink, (s) => s.moving + s.inner + s.bound]];
  let at = left;
  for (const [name, style, of] of lines) {
    polyline(c, history.map((s) => [x(s.t), y(of(s))]), style, 1.75);
    c.fillStyle = style;
    c.fillText(name, at, 12);
    at += c.measureText(name).width + 14;
  }
  c.fillStyle = theme.soft;
  c.fillText("0", left, h - 4);
  c.textAlign = "right";
  c.fillText(span(end), right, h - 4);
}
