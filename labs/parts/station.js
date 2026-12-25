// The power station of labs/generator.js: its hole, its capsules and its lamps, with a clock and nothing to look at. Every number of the
// hole's and of light's is GRKit's, crates/grkit-web/src/generator.rs. What is made up here is only how fast it is all shown.

import * as gr from "../kit/gr.js";

export const RING = 9; // GM/c² of the hole at first, from the middle to the station and its lamps
export const SHARE = 0.05; // of the hole's first mass, that a convoy of capsules weighs
export const TOWN = 0.001; // of the hole's first mass, that lights one lamp
export const LAMPS = 100;
export const SPARES = 3; // convoys to lose: the hole has won when it has swallowed them all
const SPIN = 0.998;
const SPENT = 1.03; // a rule of the game and no law: a hole from which the best split brings back no more than this is spent, though it still spins
export const AIMS = [1.9, 3.3]; // the angular momentum that a capsule can be sent off with, in GM/c² of the hole now
const FIRST = 2.3; // where the aim stands at first: wide of the hole, so that it comes back by itself
export const HELP = ["none", "light", "full"]; // on the way down, from the least
export const PACES = { calm: 0.65, usual: 1, quick: 1.4 };
// seconds
const [TELL, FEED, CLOSE] = [1.7, 2.2, 1];
const ROWS = 20000; // of a way: enough for one that goes round fifty times before it makes up its mind
const FLASH = 0.16; // that everything stands still at a split
const FLIGHT = 1.9; // that the light may take to the lamps: longer ways, many times round, go faster

const between = (a, b, s) => a + (b - a) * s;
const share = (v, a, b) => Math.min(Math.max((v - a) / (b - a), 0), 1);
/** GM/c³ that go by in a second, for something at `r`: quick far out, slow where it counts. */
const fallRate = (r) => between(9, 30, share(r, 2.2, 3.4));
const lightRate = (r) => between(13, 34, share(r, 2, 6));

/** The rows of a way with the seconds at which each is reached, lengths and times turned into those of the hole at first. */
function timed(way, mass, rate, from = 0) {
  const at = new Float64Array(way.n);
  const r = way.r.map((v) => v * mass);
  at[0] = from;
  for (let i = 1; i < way.n; i++) at[i] = at[i - 1] + ((way.t[i] - way.t[i - 1]) * mass) / rate(0.5 * (r[i] + r[i - 1]));
  return { n: way.n, at, r, phi: way.phi, end: way.end };
}
/** Where it is at `t`: the row before, r and φ. */
export function where({ n, at, r, phi }, t) {
  let [lo, hi] = [0, n - 1];
  while (hi - lo > 1) {
    const m = (lo + hi) >> 1;
    if (at[m] <= t) lo = m;
    else hi = m;
  }
  const s = hi > lo ? share(t, at[lo], at[hi]) : 0;
  return { row: lo, r: between(r[lo], r[hi], s), phi: between(phi[lo], phi[hi], s) };
}

const KEY = "grkit-generator-best";
const best = {
  kept: {},
  get(name) {
    try {
      return Math.max(this.kept[name] ?? 0, JSON.parse(localStorage.getItem(KEY) ?? "{}")[name] ?? 0);
    } catch {
      return this.kept[name] ?? 0; // no storage here
    }
  },
  put(name, towns) {
    this.kept[name] = towns;
    try {
      localStorage.setItem(KEY, JSON.stringify({ ...JSON.parse(localStorage.getItem(KEY) ?? "{}"), [name]: towns }));
    } catch { /* as above */ }
  },
};

export class Station {
  t = 0;
  playing = false; // nobody has touched it yet, so it shows how it is done
  constructor(params, random = Math.random) {
    this.params = params;
    this.dust = Array.from({ length: 240 }, () => ({ u: random() ** 1.35, phi: 2 * Math.PI * random() }));
    this.#fresh();
  }
  #fresh() {
    this.hole = { mass: 1, spin: SPIN, locked: gr.station(SPIN).locked };
    this.first = this.hole.locked;
    this.eased = this.params.help;
    Object.assign(this, {
      l: this.playing ? FIRST : 2.07, power: 0, fed: 0, throws: 0, marks: [], books: [], lamps: new Array(LAMPS).fill(null), smudges: [], last: null, fall: null, light: null,
      over: null, record: false, was: this.hole, best: best.get(this.#kind),
    });
    this.#book();
    this.#turn("aim");
  }
  /** A game counts as one with the most help that it has had. */
  #ease() {
    if (HELP.indexOf(this.params.help) > HELP.indexOf(this.eased)) this.eased = this.params.help;
  }
  get #kind() { return `${this.eased} ${this.params.pace}`; }
  /** The books after each throw: where the first mass of the hole and what it was fed have gone. */
  #book() {
    const { mass, locked } = this.hole;
    this.books.push({ drawn: 1 + SHARE * this.fed - mass, spin: mass - locked, wasted: locked - this.first, fed: this.fed });
  }
  #turn(phase) {
    this.phase = phase;
    this.since = this.t;
    if (phase === "aim") {
      Object.assign(this, { was: this.hole, fall: null, light: null, can: gr.station(this.hole.spin), way: null });
      if (this.fed >= SPARES) this.#close("full");
      else if (this.can.best < SPENT) this.#close("spent");
    }
  }
  #close(why) {
    this.over = why;
    this.phase = "over";
    if (!this.playing) return;
    const towns = this.towns;
    this.record = towns > this.best;
    if (this.record) best.put(this.#kind, (this.best = towns));
  }
  get towns() { return Math.floor(this.power / TOWN + 1e-9); }
  set(params, changed) {
    this.params = params;
    if (changed.every((k) => k === "help")) {
      this.#ease();
      this.best = best.get(this.#kind);
      return true;
    }
    this.t = 0;
    this.#fresh();
    return true;
  }

  // --- what a hand does ------------------------------------------------------------------------------------------------------------
  /** A new hole, for whoever plays from now on. */
  begin() {
    this.playing = true;
    this.t = 0;
    this.#fresh();
  }
  aim(l) {
    if (this.phase !== "aim") return;
    this.l = Math.min(Math.max(l, AIMS[0]), AIMS[1]);
    this.way = null;
  }
  /** Sends a convoy off. */
  throw() {
    if (this.phase !== "aim") return;
    const { hole: { mass, spin }, l } = this;
    const pace = PACES[this.params.pace];
    const way = timed(gr.capsule(spin, l, RING / mass, { rows: ROWS }), mass, (r) => pace * fallRate(r));
    const low = way.r.indexOf(way.r.reduce((a, b) => Math.min(a, b)));
    const fall = { ...way, spin, mass, l, start: this.t, low: way.at[low], lost: Infinity, last: null };
    if (way.end === "swallowed") {
      // the last moment from which light still gets away
      let [lo, hi] = [0, way.at[way.n - 1]];
      for (let i = 0; i < 50; i++) {
        const m = 0.5 * (lo + hi);
        if (this.#worth(fall, where(way, m).r, false).gets) lo = m;
        else hi = m;
      }
      fall.lost = lo;
      fall.last = where(way, lo).r;
      fall.over = Math.min(lo + 1.1, way.at[way.n - 1]);
    } else {
      const out = way.r.findIndex((r, i) => i > low && r > 5);
      fall.over = way.at[out] ?? way.at[way.n - 1];
    }
    this.throws++;
    this.fall = fall;
    this.#turn("fall");
  }
  /** What a split at `r` would do, `r` in the units of the picture; `gets` is whether the better flash gets away. Far out the other can, where it does not. */
  #worth({ spin, mass, l }, r, outwards) {
    const it = gr.split(spin, l, r / mass, outwards);
    return { ...it, gets: it.back > 0.5 };
  }
  /** Splits the capsules. */
  cut() {
    if (this.phase !== "fall") return;
    const { fall } = this;
    const at = this.t - fall.start;
    const { r, phi } = where(fall, at);
    const outwards = at > fall.low;
    const it = this.#worth(fall, r, outwards);
    const [rate, now] = [(q) => PACES[this.params.pace] * lightRate(q), this.t + FLASH];
    const go = (which) => {
      const way = gr.flash(fall.spin, fall.l, r / fall.mass, { outwards, which, away: RING / fall.mass, rows: ROWS });
      if (!way) return null;
      const it = timed(way, fall.mass, rate, 0);
      const quick = way.end === "away" ? Math.min(FLIGHT / PACES[this.params.pace] / it.at[it.n - 1], 1) : 1;
      it.at = it.at.map((v) => now + v * quick);
      return it;
    };
    // `one` comes back, and `two` falls in, or goes by as well
    const [one, two] = it.back > 0 && !it.gets ? [1, 0] : [0, 1];
    this.light = { r, phi, t: this.t, back: it.back, one: go(one), two: go(two) };
    if (!(it.back > 0)) return this.#swallow();
    this.hole = gr.after(this.hole, SHARE, it);
    const kind = it.back > 1 + 1e-9 ? "gain" : "loss";
    const quality = this.can.best > 1 ? (it.back - 1) / (this.can.best - 1) : 0;
    this.#mark(kind, { back: it.back, quality });
    if (it.energy > 0 && it.back > 1 - 1e-9) this.last.kind = "missed";
    this.#turn("light");
    this.arrives = this.light.one.at[this.light.one.n - 1];
  }
  #mark(kind, more = {}) {
    const before = this.towns;
    if (more.back > 1) this.power += SHARE * (more.back - 1);
    this.last = { kind, l: this.l, wide: this.fall.end !== "swallowed", lit: this.towns - before, ...more };
    this.marks.push({ l: this.l, kind, quality: more.quality ?? 0 });
    this.#book();
  }
  /** All of it goes in. */
  #swallow() {
    this.fed++;
    const { spin } = this.hole;
    this.hole = gr.after(this.hole, SHARE, { energy: 1, momentum: this.l });
    this.#mark("fed", { faster: this.hole.spin > spin });
    this.smudges.push({ phi: -Math.PI / 2 + where(this.fall, this.t - this.fall.start).phi, t: this.t });
    this.#turn("fed");
  }
  /** On to the next throw without waiting for the end of the last. */
  next() {
    if (this.phase === "told" || (this.phase === "fed" && this.t > this.since + 0.6)) this.#turn("aim");
  }

  // --- time ----------------------------------------------------------------------------------------------------------------------------
  /** The show's own hand: how far under the brink it aims and how long before the last moment it splits, throw after throw. */
  get #show() { return [[0.012, 0.3], [0.006, 0.18], [0.02, 0.4], [0.009, 0.25]][this.throws % 4]; }
  #due() {
    const { phase, since, fall } = this;
    switch (phase) {
      case "aim": return this.playing ? Infinity : since + 1.3;
      case "fall": return fall.start + (this.playing ? fall.over : Math.min(fall.over, fall.lost - this.held));
      case "light": return this.arrives;
      case "told": return since + TELL;
      case "fed": return since + FEED;
      default: return this.playing ? Infinity : since + 4;
    }
  }
  #happen() {
    switch (this.phase) {
      case "aim": {
        const [under, early] = this.#show;
        this.l = this.can.brink * (1 - under);
        this.held = early;
        return this.throw();
      }
      case "fall":
        if (!this.playing) return this.cut();
        if (this.fall.end === "swallowed") return this.#swallow();
        this.#mark("by");
        return this.#turn("told");
      case "light":
        this.#land();
        return this.#turn("told");
      case "over": return this.#fresh();
      default: return this.#turn("aim");
    }
  }
  /** Lights as many lamps as the flash has paid for, those nearest to where it comes in first. */
  #land() {
    const { one } = this.light;
    const turn = -Math.PI / 2 + this.light.phi + one.phi[one.n - 1];
    this.landed = turn;
    const near = (i) => Math.abs(Math.atan2(Math.sin((2 * Math.PI * i) / LAMPS - turn), Math.cos((2 * Math.PI * i) / LAMPS - turn)));
    const dark = this.lamps.map((_, i) => i).filter((i) => this.lamps[i] === null).sort((a, b) => near(a) - near(b));
    dark.slice(0, this.last.lit).forEach((i, k) => (this.lamps[i] = this.t + 0.06 * k));
  }
  advance(by) {
    const to = this.t + by;
    for (let i = 0; i < 1000; i++) {
      const at = this.#due();
      if (at > to) break;
      this.t = Math.max(at, this.t);
      this.#happen();
    }
    this.t = to;
    this.#stir(by);
  }
  /** The hole as it is shown: what it takes in changes it while the light is on its way. */
  get shown() {
    const s = { light: share(this.t, this.since + FLASH, this.arrives), fed: share(this.t, this.since, this.since + 0.9) }[this.phase] ?? 1;
    const k = s * s * (3 - 2 * s);
    return { mass: between(this.was.mass, this.hole.mass, k), spin: between(this.was.spin, this.hole.spin, k) };
  }
  /** Dust that hovers and is dragged round with space. */
  #stir(by) {
    const { mass, spin } = this.shown;
    const { horizon } = gr.places(spin);
    const n = 40;
    if (this.drag?.spin !== spin) this.drag = { spin, from: horizon, of: gr.dragged(spin, horizon, 4, n) };
    const r = this.phase === "fall" ? where(this.fall, this.t - this.fall.start).r : 9;
    const span = Math.min(by, 0.1) * PACES[this.params.pace] * Math.min(fallRate(r), 13);
    for (const it of this.dust) {
      it.r = between(horizon * 1.01, 3.9, it.u) * mass;
      const x = share(it.r / mass, horizon, 4) * (n - 1);
      const i = Math.min(Math.floor(x), n - 2);
      it.turning = between(this.drag.of[i], this.drag.of[i + 1], x - i) / mass;
      it.phi = (it.phi + it.turning * span) % (2 * Math.PI);
    }
    const edge = this.drag.of[0] / mass;
    for (const it of this.smudges) it.phi += edge * span;
    this.smudges = this.smudges.filter((it) => this.t - it.t < 20);
  }

  frame() {
    const { phase, t, since, fall, hole, light, last, params } = this;
    const { horizon } = gr.places(this.shown.spin);
    if (!this.dust[0].r) this.#stir(0);
    const it = {
      phase, t, since, playing: this.playing, l: this.l, towns: this.towns - (phase === "light" ? this.last.lit : 0), power: this.power, fed: this.fed, spare: SPARES - this.fed, throws: this.throws, marks: this.marks.slice(-7), books: this.books, lamps: this.lamps,
      hole, shown: this.shown, edge: horizon * this.shown.mass, can: this.can, last, over: this.over, record: this.record, best: this.best, smudges: this.smudges,
      dust: this.dust, landed: this.landed ?? 0, capsule: null, way: null, light: null,
    };
    if (phase === "aim") {
      // the way as far as it can be told beforehand
      this.way ??= gr.capsule(hole.spin, this.l, RING / hole.mass, { rows: 400 });
      it.way = { r: this.way.r.map((v) => v * hole.mass), phi: this.way.phi, n: this.way.n };
    }
    if (fall && phase !== "aim") {
      const at = Math.min((light && phase !== "fall" ? light.t : t) - fall.start, fall.over);
      const now = where(fall, at);
      it.capsule = { ...now, path: fall, lost: phase === "fall" && at > fall.lost, left: fall.lost - at, gone: phase !== "fall" };
      if (phase === "fall" && !it.capsule.lost) {
        const outwards = at > fall.low;
        const worth = this.#worth(fall, now.r, outwards);
        it.capsule.back = worth.back;
        if (worth.gets && now.r < 3.6) {
          // most of a frame's work, so it is done no more than 30 times a second
          if (fall.thread && Math.abs(t - fall.thread.t) < 0.03) it.capsule.thread = fall.thread;
          else {
            const way = gr.flash(fall.spin, fall.l, now.r / fall.mass, { outwards, away: RING / fall.mass, rows: 450 });
            it.capsule.thread = fall.thread = { t, from: now.phi, r: way.r.map((v) => v * fall.mass), phi: way.phi, n: way.n };
          }
        }
      }
      if (light && phase !== "fall") it.light = { ...light, split: light.t };
    }
    it.wait = phase === "over" ? t > since + CLOSE : true;
    it.help = params.help;
    return it;
  }
}
