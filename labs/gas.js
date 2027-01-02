// Gas round two black holes, from above: bodies that only fall, each on its own way through the space round both. All of it comes from GRKit: crates/grkit-web/src/falling.rs, and
// behind it falling.rs and nested.rs of the crate grkit-methods. Where the browser lets a worker have the graphics card, parts/fall-gpu.js does the same there for many more bodies,
// parts/fluid-gpu.js gives the gas pressure, and parts/fluid-light.js shows that as an eye near the holes sees it.

import { STORY, choice, define, range } from "./kit/define.js";
import { SANS, disc, pixels, polyline } from "./kit/draw.js";
import { gentle } from "./kit/gentle.js";
import * as gr from "./kit/gr.js";
import { canvas } from "./kit/pictures.js";
import { Falling } from "./parts/fall-gpu.js";
import { FILM, Fluid } from "./parts/fluid-gpu.js";
import { CALM, Light, REACH } from "./parts/fluid-light.js";
import { BRIGHT, HOT } from "./parts/gas.js";
import { HOLE } from "./parts/units.js";

await gr.load();

const LOBE = 0.9; // of its Roche lobe is how far a small disc reaches at first, as in the lab where two holes merge
const TRUST = 8; // GM/c² between the holes, below which their space is an illustration
const SIZES = { js: [315, 180], webgpu: [896, 512] }; // points of a map, wide enough that the gas ends before it does
/** Bodies that come together, from the first on: what a processor and a card begin with and may come to. */
const BATCHES = { js: [1024, 1024, 2048, 4096, 8192, 16384, 32768], webgpu: [16384, 49152, 65536, 131072, 262144, 524288] };
const ALONE = typeof document === "undefined" && typeof WorkerGlobalScope === "undefined";
if (ALONE) BATCHES.js[0] = 24576; // a picture for print or a film, which nobody waits for
const MANY = { few: 1, some: 3, many: 99 };
const BUSY = { js: 16, webgpu: 12 }; // milliseconds that a picture may take while it plays
const RESTING = 120; // and a stretch of work once it stands still

const LEAP = 40; // GM/c³ that all bodies go at once

const asked = (p) => ({
  ratio: p.ratio, rounds: p.rounds, held: p.orbit === "held", against: p.way === "against",
  lobe: LOBE, ring: [p.gap, Math.max(p.gap + 0.5, 4)],
});
const DEGREE = Math.PI / 180;
/** Whether the gas is a fluid: an eye sees its light, and gas that only falls gives none. */
const flowing = (p) => p.gas === "fluid" || p.seen === "eye";
const EYE = 120; // GM/c² from the middle, as far as the eye may hover in merger.rs
const eyeOf = (p) => ({ tilt: p.tilt * DEGREE, turn: p.turn * DEGREE, far: p.near, half: Math.tan((p.wide * DEGREE) / 2), fine: 0.2 });
const lookOf = (p) => ({ hot: p.hot, bright: BRIGHT * p.bright, deep: p.deep, bent: p.bend === "on", colour: p.colour === "on", beamed: p.beam === "on", late: p.late === "on", behind: p.sky, lines: Number(p.lines) });
/** What a run takes in its stride. */
const LOOKS = ["middle", "turning", "half", "tilt", "turn", "near", "wide", "hot", "bright", "deep", "bend", "colour", "beam", "late", "sky", "lines"];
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
  /** GRKit has one run at a time. Another picture may have begun its own meanwhile, and then this one is taken up again. If it is gone it begins anew. */
  #mine() {
    if (gr.fallAgain(this.facts)) return;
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
    if (changed.some((k) => !LOOKS.includes(k))) return false;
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

// --- gas with pressure: the same start on a grid, in parts/fluid-gpu.js. It has to go through every moment in turn, so the clock waits for it -----
const CELLS = [256, 384, 512, 768, 1024]; // to a side
const VIEW = [1200, 800]; // pixels of what an eye sees, once nothing moves
const QUICK = 14; // milliseconds that a picture may take while it plays
const SHARE = { above: 8, eye: 4 }; // and those of them that are for the gas
const COARSE = 108; // cells for a processor, which would take a quarter of an hour for more
/** The same view by GRKit itself, which follows some thousand rays in a second: first in few points, and in more once nothing moves. */
const OWN = { views: [[48, 32], [120, 80], [300, 200]], again: 1500, print: [300, 200] }; // and milliseconds from one to the next while the gas is still on its way
const LEAST = { middle: "both", turning: false, half: 40, size: [16, 16] }; // a map that nobody sees, where it is only the counts that matter
class Flowing {
  counted = [];
  beat = 1000 / 60; // milliseconds from one picture to the next, on the whole
  t = 0;
  shown = null;
  rest = 0;
  constructor(p) {
    this.p = p;
    this.asked = asked(p);
    this.facts = gr.fall(this.asked, true);
    this.first = gr.fallHoles(0).apart;
    this.end = this.facts.long;
    if (p.by === "js" || !globalThis.navigator?.gpu) this.#alone();
  }
  /** GRKit has one run at a time, and another view may have begun its own. Then this one is taken up again, and if it is gone it begins anew. */
  #mine() {
    if (gr.fallAgain(this.facts)) return;
    this.facts = gr.fall(this.asked, true);
    if (!this.own) return; // a card has its gas for itself
    this.#anew();
    this.shown = null;
  }
  /** GRKit's own gas at the beginning, and a film of it if an eye is to see it. */
  #anew() {
    const { thick, alpha, seen } = this.p;
    this.own = gr.fluid(COARSE, thick, alpha);
    this.dt = 0.4 * this.own.least;
    this.at = 0;
    if (seen !== "eye") return;
    const reach = REACH * this.facts.ring[1];
    const every = Math.round((2 * reach + FILM.hold) / (FILM.layers - 2) / this.dt);
    gr.fluidFilm({ size: COARSE, reach, every, dt: this.dt, layers: FILM.layers, calm: this.asked.held ? 1e9 : CALM });
    this.filmed = { reach, every: every * this.dt };
    this.counted = [];
    this.#note();
  }
  /** Keeps what GRKit counts of its own gas now. */
  #note() {
    const { near, out, rings } = gr.fluidLook(LEAST);
    this.counted.push({ t: this.at, near, out, rings });
  }
  /** GRKit itself goes on, on a coarse grid. */
  #alone() {
    this.#mine();
    this.#anew();
  }
  /** A card that is asked how fast it is, and gets as many cells as it can take through all of it in time. Without one GRKit goes on by itself. */
  async #find() {
    const it = await device();
    const on = it && (await Fluid.make(it).catch((e) => console.warn(`The graphics card does not do this. ${e.message}`)));
    if (!on) return this.#alone();
    on.mine = () => this.#mine();
    on.calm = this.asked.held ? Infinity : CALM;
    const { thick, alpha, cells } = this.p;
    let n = Number(cells);
    if (!n || !Flowing.rate) {
      on.begin(256, thick, alpha); // which says how long a step is
      if (!Flowing.rate) {
        on.go(1e9, 4); // brings the program
        await it.queue.onSubmittedWorkDone();
        let [steps, took] = [0, 0];
        const from = performance.now();
        while (took < 120) {
          for (let k = 0; k < 4; k++, steps += 32) on.go(1e9, 32);
          await it.queue.onSubmittedWorkDone();
          took = performance.now() - from;
        }
        Flowing.rate = (1000 * steps * 256 ** 2) / took;
      }
      // as many as it can take on through each picture in its share of that. A step is as long as the cells are wide: n² cells, and n times the steps
      const each = ((this.#usual / 60 / on.dt) * 256 ** 2) / (Flowing.rate / 1000);
      n ||= CELLS.findLast((n) => each * (n / 256) ** 3 < SHARE.eye) ?? CELLS[0];
    }
    on.begin(n, thick, alpha);
    this.on = on;
    this.begun = (await this.#count(LEAST)).near;
  }
  /** What a card shows at the moment to which its gas has come, and what it counts there is kept. */
  async #count(sight) {
    const { on, counted } = this;
    const { t } = on;
    const it = await on.look(sight);
    const k = counted.findLastIndex((c) => c.t <= t);
    if (!(k >= 0 && counted[k].t === t)) counted.splice(k + 1, 0, { t, near: it.near, out: it.out, rings: it.rings });
    return it;
  }
  /** What was counted at the time `t`, evenly between the two moments beside it. */
  #then(t) {
    const k = this.counted.findLastIndex((c) => c.t <= t);
    const [a, b] = [this.counted[Math.max(k, 0)], this.counted[k + 1] ?? this.counted[k]];
    const s = b.t > a.t ? (t - a.t) / (b.t - a.t) : 0;
    const mix = (u, v) => u.map((x, i) => x + s * (v[i] - x));
    return { near: mix(a.near, b.near), out: a.out + s * (b.out - a.out), rings: a.rings.map((row, i) => mix(row, b.rings[i])) };
  }
  get #usual() {
    this.#mine();
    const { omega } = gr.fallHoles(this.t);
    return (2 * Math.PI) / Math.max(omega, this.facts.omega) / (1.9 * Math.min(Math.sqrt(Math.max(omega / this.facts.omega, 1)), 3));
  }
  /** As fast as gas that only falls, or as fast as the card takes the gas on, so that it never has to wait for that. */
  get pace() {
    const { on } = this;
    return on && Flowing.rate ? Math.min(this.#usual, (0.95 * this.#steps * on.dt * 1000) / this.beat) : this.#usual;
  }
  /** How many steps of the gas are the share of one picture. */
  get #steps() {
    const { on, p } = this;
    return Flowing.rate ? Math.max(Math.round(((p.seen === "eye" ? Math.max(SHARE.eye, 0.15 * this.beat) : Math.max(SHARE.above, 0.3 * this.beat)) * Flowing.rate) / 1000 / on.n ** 2), 1) : 16;
  }
  set(p, changed) {
    if (!flowing(p) || changed.some((k) => !LOOKS.includes(k) && k !== "seen" && k !== "gas")) return false;
    if (this.own && changed.includes("seen")) return false; // an eye needs a film of the gas from the beginning on
    this.p = p;
    this.rest = 0;
    this.shown = null;
    return true;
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
    this.#mine();
    const { on, p } = this;
    const eye = p.seen === "eye";
    if (eye) this.light ??= await Light.make(on.device).catch((e) => void console.warn(`The graphics card does not do this. ${e.message}`));
    if (eye && !this.light) return this.#alone();
    this.#mine();
    on.watch(eye ? REACH * this.facts.ring[1] : 0);
    const device = on.device;
    const most = this.rest ? RESTING : 24;
    const from = performance.now();
    if (this.playing && this.began) this.beat += 0.1 * (Math.min(from - this.began, 200) - this.beat);
    this.began = this.playing ? from : null;
    const some = this.#steps;
    // light comes from gas as it was before and after the moment that the middle is seen at, so the gas has to be ahead of that
    const every = eye ? on.film.every * on.dt : 0;
    const needs = (t) => (eye ? Light.needs(t, { ...eyeOf(p), reach: on.film.reach, late: p.late === "on" }) : [t, t]);
    const ahead = needs(0)[1] + every;
    let left = 0;
    let work = 0; // milliseconds that the gas takes of this picture
    if (this.playing && Flowing.rate) {
      // the same little for each picture, and sent along with it: waiting for the card costs as much time as the work
      const [low, high] = needs(this.t);
      const spare = eye ? Math.min(Math.max(on.film.every * on.dt * (on.film.layers - 2) - (high - low), 0), 25) : 0;
      const goal = this.t + ahead + spare;
      const more = eye && this.t + ahead - on.t > 0.5 * every ? 5 * some : some; // but what it lacks at the start comes as fast as it can
      let steps = 0;
      do {
        const { done } = on;
        left = on.go(goal, more - steps);
        steps += Math.abs(on.done - done);
      } while (left && steps < more);
      work = (1000 * steps * on.n ** 2) / Flowing.rate;
    } else if (!eye || !on.shows(...needs(this.t))) {
      do {
        left = on.go(this.t + ahead, some);
        if (eye) await this.#count(LEAST); // what is counted is for the moment that is seen, to which the gas was some steps ago
        else await device.queue.onSubmittedWorkDone();
      } while (left && performance.now() - from < most);
    }
    const fits = (t) => on.shows(...needs(t));
    let at = on.t;
    if (eye) {
      // while it plays it goes by how far the gas is, which is even, and not by the film's last picture, which comes by leaps. And never back
      const far = Math.max(on.t - ahead, this.playing && this.was <= this.t && fits(this.was) ? this.was : 0);
      at = !this.playing && fits(this.t) ? this.t : Math.min(this.t, far);
      left = at < this.t ? 1 : 0;
    }
    if (this.playing && left) this.t = at; // the clock goes on from where the gas is
    this.was = at;
    const counts = this.#count(eye ? LEAST : sightOf(p, "webgpu"));
    const sky = eye ? this.#see(at, left, work) : null;
    const it = await counts;
    await sky;
    this.shown = { ...(eye ? this.#then(at) : it), more: left > 0 && !this.playing, by: "webgpu", at, cells: on.n, begun: this.begun };
    if (eye) {
      this.shown.sky = this.sky;
      if (!this.sky.whole && !this.playing) this.shown.more = true;
    }
    if (this.playing) this.shown.each = this.beat;
  }
  /** What the eye sees at `t`. While things move in as many pixels as there is time for, and then with a ray for each of all of them, strip by strip. */
  async #see(t, left, work = 0) {
    const { on, p, asked, light } = this;
    const key = JSON.stringify([t, eyeOf(p), lookOf(p), on.film.first, on.film.newest]);
    const draw = (w, h, how) => (this.#mine(), light).picture(on, asked, t, eyeOf(p), lookOf(p), w, h, how);
    const still = this.rest && !left && !this.playing;
    if (!still || this.sky?.key !== key) {
      const [w, h] = VIEW.map((v) => Math.round((v * (this.share ??= 0.5)) / 4) * 4);
      const from = performance.now();
      const { pixels, rays } = await draw(w, h, {});
      const took = Math.max(performance.now() - from - work, 0.5);
      this.share = Math.min(Math.max(this.share * Math.min(Math.max(Math.sqrt((QUICK - SHARE.eye) / took), 0.7), 1.1), 0.2), 1);
      this.sky = { key, w, h, pixels, rays };
      this.sheet = null;
    }
    if (still && !this.sky.whole) {
      const [w, h] = VIEW;
      const sheet = (this.sheet ??= { rows: 0, pixels: new Uint8ClampedArray(4 * w * h) });
      const from = performance.now();
      while (sheet.rows < h && performance.now() - from < RESTING) {
        const rows = Math.min(Math.max(Math.round((this.fast ?? 1e3) * 25 / w), 1), h - sheet.rows);
        const began = performance.now();
        const { pixels } = await draw(w, h, { from: sheet.rows, rows, every: true });
        this.fast = Math.min((w * rows) / Math.max(performance.now() - began, 0.5), 2 * (this.fast ?? 1e3)); // rays in a millisecond
        sheet.pixels.set(pixels.subarray(0, 4 * w * rows), 4 * w * sheet.rows);
        sheet.rows += rows;
      }
      if (sheet.rows >= h) this.sky = { key, w, h, pixels: sheet.pixels, rays: w * h, whole: true };
    }
  }
  get pending() {
    if (this.shown || this.own) return null;
    if (!this.on) return (this.finding ??= this.#find()).then(() => (this.own ? null : this.#work()));
    return this.#work();
  }
  frame() {
    this.#mine();
    const { facts, p } = this;
    if (this.own && !this.shown && p.seen === "eye") this.#own();
    if (this.own && !this.shown) {
      const off = () => Math.round((this.t - this.at) / this.dt);
      if (off() < 0) this.#anew(); // it only goes forward
      const look = () => gr.fluidLook(sightOf(p, "js"));
      this.begun ??= look().near;
      const from = performance.now();
      const most = ALONE ? Infinity : this.rest ? RESTING : 24;
      let left = off();
      while (left > 0 && performance.now() - from < most) {
        const some = Math.min(left, ALONE ? left : 2);
        this.at = gr.fluidGo(this.dt, some);
        left -= some;
      }
      if (this.playing && left > 0) this.t = this.at;
      this.shown = { ...look(), more: left > 0 && !this.playing, by: "js", at: this.at, cells: COARSE, begun: this.begun };
    }
    const t = this.shown?.at ?? 0;
    const sight = sightOf(p, this.shown?.by ?? "js");
    return { t, asked: this.t, fluid: true, from: facts.from, first: this.first, ...gr.fallHoles(t), ...this.shown, facts, held: this.asked.held, sight, frame: gr.fallFrame(t, sight), spare: [] };
  }
  /** What an eye sees, all of it by GRKit: in double precision, and slowly. */
  #own() {
    const { p, filmed, dt } = this;
    const needs = (t) => Light.needs(t, { ...eyeOf(p), reach: filmed.reach, late: p.late === "on" });
    const ahead = needs(0)[1] + filmed.every;
    const has = gr.fluidFilmed();
    if (!has || has[0] > Math.max(needs(this.t)[0], 0)) {
      this.#anew();
      this.sky = null;
    }
    const from = performance.now();
    const goal = this.t + ahead;
    const left = () => Math.round((goal - this.at) / dt);
    while (left() > 0 && (ALONE || performance.now() - from < RESTING)) {
      this.at = gr.fluidGo(dt, Math.min(left(), ALONE ? 32 : 2));
      this.#note();
    }
    if (this.playing) this.t = Math.min(this.t, Math.max(this.at - ahead, 0));
    const at = this.t;
    // while the gas is still on its way to where the light needs it, the last that there is of it stands for the rest
    const late = left() > 0 && !this.playing;
    const key = JSON.stringify([at, eyeOf(p), lookOf(p)]);
    const draw = ([w, h], ...rows) => gr.fluidSee(at, eyeOf(p), lookOf(p), w, h, ...rows);
    const first = ALONE ? OWN.print : OWN.views[0];
    const due = this.sky?.late && (!late || performance.now() - this.sky.made > OWN.again);
    if (this.sky?.key !== key || due) {
      const [w, h] = first;
      this.sky = { key, late, w, h, pixels: draw(first), rays: w * h, made: performance.now(), next: ALONE ? OWN.views.length : 1 };
      this.sheet = null;
    }
    const size = OWN.views[this.sky.next];
    if (size && !late && !this.playing && this.rest) this.#finer(size, draw);
    this.begun ??= this.counted[0].near;
    const more = late || Boolean(OWN.views[this.sky.next] && !this.playing);
    this.shown = { ...this.#then(at), sky: this.sky, more, by: "js", at, to: late ? [this.at, goal] : null, cells: COARSE, begun: this.begun };
  }
  /** Some more rows of the next finer picture, which is shown once it has all of them. */
  #finer([w, h], draw) {
    const sheet = (this.sheet ??= { rows: 0, pixels: new Uint8ClampedArray(4 * w * h) });
    const from = performance.now();
    while (sheet.rows < h && performance.now() - from < RESTING) {
      sheet.pixels.set(draw([w, h], sheet.rows, 1), 4 * w * sheet.rows);
      sheet.rows++;
    }
    if (sheet.rows < h) return;
    this.sky = { ...this.sky, w, h, pixels: sheet.pixels, rays: w * h, next: this.sky.next + 1 };
    this.sheet = null;
  }
  destroy() {
    this.on?.destroy();
    this.light?.destroy();
  }
}

// --- words --------------------------------------------------------------------------------------------------------------------------
const GASES = ["the heavier hole's disc", "the lighter hole's disc", "the ring"];
const percent = (v) => (v > 0 && v < 0.0005 ? "under 0.1%" : `${(100 * v).toFixed(v < 0.0995 ? 1 : 0)}%`);
const long = (v, n = v < 9.95 ? 1 : 0) => `$${v.toFixed(n)}\\,GM/c^2$`;
const merged = ({ from, t, held }) => !held && from + t > 0;
/** What is left of each small disc beside its own hole. */
const own = ({ where }) => [where[0][0], where[1][1]];

/** The same of a fluid. */
function flows(frame) {
  const { t, near, apart, first, held, facts } = frame;
  if (!near) return "";
  const rounds = (t * facts.omega) / (2 * Math.PI);
  if (merged(frame)) return "One hole is left. The gas near it has no second one to be stirred by any more, and begins to fill the gap by its friction.";
  if (rounds < 0.6) return "The gas starts out in even circles. Now both holes begin to pull at it, and it pushes and rubs.";
  if (rounds < 3) return "The tides drive shocks through the small discs, the bright arms, and the gas drains into the holes within a round or two. If it only fell, it would stay.";
  if (!held && apart < 0.6 * first) return "The holes close in faster than friction can bring the ring after them.";
  return "Each hole draws a stream from the ring. It swings round the hole, most of it falls in, and the rest crosses over to the other one. Bright lines are shocks.";
}
function story(frame) {
  if (frame.fluid) return flows(frame);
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

function fluid(frame, say, p) {
  const { near, begun, apart, cells, by, t, asked: to } = frame;
  if (!near) return { story: "" };
  const gone = merged(frame);
  const left = near[0] + near[1] + near[2] + frame.out;
  const disc = (k) => (begun[k] > 1e-4 ? `${percent(near[k] / begun[k])} of what was there` : percent(near[k]));
  return {
    story: flows(frame),
    figure: [percent(Math.max(1 - left, 0)), "of all the gas is inside the holes"],
    key: frame.sky
      ? `How bright it is goes by the heat that friction leaves in it.${by === "js" ? " GRKit does all of this itself here, in double precision. A graphics card shows it finer and much sooner." : ""}`
      : `How bright it is goes by the logarithm of how much gas there is.${by === "js" ? " A graphics card would show it on a finer grid and many times sooner. Gas that only falls keeps up without one: you find it under The gas." : ""}`,
    rows: [
      to - t > 5 ? ["The gas has come to", `$${Math.round(t)}$ of $${Math.round(to)}\\,GM/c^3$`] : null,
      frame.to ? ["The gas is on its way", `to $${Math.round(frame.to[1])}\\,GM/c^3$, which its light needs, and has come to $${Math.round(frame.to[0])}$`] : null,
      ["Between the holes", gone ? "nothing: they are one" : say(apart, "length", long(apart))],
      ["Round the heavier", gone ? null : disc(0)],
      ["Round the lighter", gone ? null : disc(1)],
      ["Gone over the grid's edge", frame.out < 5e-4 ? null : percent(frame.out)],
      ["Cells", `${cells} by ${cells}, by ${by === "webgpu" ? "the graphics card" : "the processor"}`],
      frame.each ? ["Pictures", `${Math.round(1000 / frame.each)} a second`] : null,
      frame.sky ? ["Rays of light", `${frame.sky.rays.toLocaleString("en-AU")} for this picture`] : null,
    ].filter(Boolean),
  };
}

/** What share of the light a layer of that depth holds back. */
function opacity(depth) {
  const back = -100 * Math.expm1(-depth);
  return back > 99.95 ? "nothing comes through" : `${back.toFixed(back < 10 || back > 99 ? 1 : 0)}%`;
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
  groups: [["gas", "The gas"], ["holes", "The holes"], ["view", "Your view"], ["light", "Its light"]],
  modes: "seen",
  // What a link means that doesn't say it: on its first day the lab began with gas that only falls, and links left that out. Every link says it now
  unsaid: { gas: "falls" },
  // 3D has always been of the fluid, also where a link says only that
  former: { seen: { eye: { seen: "eye", gas: "fluid" } } },
  params: {
    seen: choice("Seen", [["above", "From above"], ["eye", "In 3D"]], "above", { group: "view", brings: (v) => (v === "eye" ? { gas: "fluid" } : {}), note: "In 3D is as an eye near the holes sees it: by the gas's own light, on its way past both holes. From above it is the same gas at the same moment. If you have picked gas that only falls, it starts to push and rub here, because without friction it gives no light. Without a graphics card GRKit works it out by itself, slowly." }),
    gas: choice("The gas", [["fluid", "Pushes and rubs"], ["falls", "Only falls"]], "fluid", { group: "gas", when: (p) => p.seen !== "eye", note: "Gas that pushes back has pressure and friction. It has to go through every moment in turn, so the clock waits for it, and without a graphics card the grid is coarse and it goes slowly. Let it only fall, and you see what gravity does by itself." }),
    way: choice("The gas goes round", [["with", "With them"], ["against", "Against them"]], "with", { group: "gas" }),
    hot: range("Its temperature", [...HOT, 100], 5000, { group: "gas", log: true, when: (p) => p.seen === "eye", text: (v) => `${Math.round(v / 100) * 100} K`, note: "Of gas as dense as at the start, at the heavier hole's last stable orbit. How much hotter or cooler the rest is follows from the friction. The number itself is chosen: real gas this close to a hole is far hotter, and shines in the ultraviolet or in X-rays." }),
    bright: range("How bright it is shown", [0.1, 30, 0.01], 2.5, { group: "gas", log: true, when: (p) => p.seen === "eye", text: (v) => `${v.toFixed(v < 0.995 ? 2 : 1)}×`, note: "Like the exposure of a photograph." }),
    deep: range("Its opacity", [0.02, 50, 0.01], 5, { group: "gas", log: true, when: (p) => p.seen === "eye", text: opacity, note: "How much of the light that comes straight through the ring is held back, where there is as much gas as at the start. However opaque it is, it gives out all its heat." }),
    ratio: range("One hole weighs", [1, 10, 0.1], 1, { group: "holes", log: true, text: (v) => (v < 1.05 ? "as much as the other" : `${v.toFixed(1)} times the other`) }),
    orbit: choice("The holes", [["falling", "Fall together"], ["held", "Stay apart"]], "falling", { group: "holes" }),
    tilt: range("Seen from", [0, 89, 1], 65, { group: "view", when: (p) => p.seen === "eye", text: (v) => (v < 3 ? "straight above the orbit" : `${Math.round(v)}° from straight above`) }),
    near: range("How near you hover", [40, EYE, 1], 90, { group: "view", log: true, when: (p) => p.seen === "eye", text: (v) => `$${Math.round(v)}\\,GM/c^2$` }),
    wide: range("Width of your view", [10, 90, 1], 42, { group: "view", when: (p) => p.seen === "eye", text: (v) => `${Math.round(v)}°` }),
    turn: range("Seen from, round the orbit", [-180, 180, 1], 20, { group: "view", when: (p) => p.seen === "eye", text: (v) => `${Math.round(v)}°` }),
    sky: choice("Behind it", [["clouds", "Stars and clouds"], ["stars", "Stars"], ["chequers", "Coloured squares"], ["nothing", "Nothing"]], "clouds", { group: "view", when: (p) => p.seen === "eye", note: "The sky is invented. The squares are 15° wide and have another colour in each quarter of the way round, so you see from where light has come." }),
    lines: choice("Lines across the sky", [["0", "None"], ["30", "30° apart"], ["15", "15° apart"], ["10", "10° apart"], ["5", "5° apart"]], "15", { group: "view", when: (p) => p.seen === "eye", note: "They are meridians and parallels, so how they bend is what the holes do to light." }),
    bend: choice("Its way to you", [["on", "Bent by both holes"], ["off", "Straight"]], "on", { group: "light", when: (p) => p.seen === "eye", note: "If it goes straight, space is flat for it: gravity does not shift it either." }),
    colour: choice("Its colour", [["on", "Shifted"], ["off", "As it was sent out"]], "on", { group: "light", when: (p) => p.seen === "eye", note: "By the speed of the gas, Doppler's effect, and by the gravity of both holes." }),
    beam: choice("Its brightness", [["on", "Changed by that shift"], ["off", "As it was sent out"]], "on", { group: "light", when: (p) => p.seen === "eye", note: "It goes as the fourth power of the shift, so gas that comes towards you outshines the rest." }),
    late: choice("Its delay", [["on", "Each part is seen as it was"], ["off", "All at one moment"]], "on", { group: "light", when: (p) => p.seen === "eye", note: "Light from the far side set out earlier, up to a third of a round before that from the near side." }),
    half: range("How much is shown", [6, 80, 1], 46, { group: "view", when: (p) => p.seen !== "eye", log: true, of: "length", is: (v) => 2 * v, text: (v) => `${Math.round(2 * v)} $GM/c^2$ from top to bottom` }),
    middle: choice("In the middle", [["both", "Both"], ["heavier", "One hole"], ["lighter", "The other"]], "both", { group: "view", when: (p) => p.seen !== "eye" }),
    turning: choice("The picture", [["off", "Stands still"], ["on", "Turns with them"]], "off", { group: "view", when: (p) => p.seen !== "eye" }),
    gap: range("The ring begins at", [0.8, 3, 0.1], 1.2, { advanced: true, text: (v) => `${v.toFixed(1)} times their distance`, note: "Closer than about twice the distance no orbit round both lasts, so the holes clear it. Begin it farther out, and they find little to do." }),
    rounds: range("Begins", [6, 40, 1], 20, { advanced: true, text: (v) => `${Math.round(v)} rounds before the peak`, note: "More rounds are a wider start. The holes of the other lab about them begin at 8." }),
    many: choice("Bodies", [["auto", "As many as there is time for"], ["few", "Few"], ["some", "Some"]], "auto", { advanced: true, off: flowing, note: "They come in batches, which need nothing of each other. So it begins at once with few, and more join in as they catch up. While the picture stands still they go on coming." }),
    thick: range("The gas is as high as", [0.07, 0.2, 0.01], 0.1, { advanced: true, off: (p) => !flowing(p), text: (v) => `${v.toFixed(2)} of its distance from the hole`, note: "Warm gas is high, and its sound is fast. Gas that loses its heat well would be ten times flatter than any grid here can follow." }),
    alpha: range("It rubs by", [0.01, 0.3, 0.01], 0.1, { advanced: true, log: true, off: (p) => !flowing(p), text: (v) => `$\\alpha=${v.toFixed(2)}$`, note: "Real gas rubs by magnetic fields. Shakura and Sunyaev put all of that into one number." }),
    cells: choice("Cells each way", [["auto", "As many as the card takes on smoothly"], ["256", "256"], ["512", "512"], ["768", "768"], ["1024", "1024"]], "auto", { advanced: true, off: (p) => !flowing(p), note: "They are finest round the holes. With few of them the small discs are washed out." }),
    by: choice("Worked out by", [["auto", "Graphics card, if there is one"], ["js", "GRKit on the processor"]], "auto", { advanced: true, note: "The card works in single precision, and GRKit's own code in double. Both show the same: bodies that only fall to about a hundredth of the gas, and the light in 3D to 0.3%. The card does that many times a second. GRKit needs half a minute for the first picture." }),
  },
  presets: {
    "Two alike, from above": { seen: "above", gas: "fluid", ratio: 1, orbit: "falling", way: "with", half: 46, middle: "both", turning: "off", gap: 1.2 },
    "In 3D, by its own light": { seen: "eye", gas: "fluid", ratio: 1, orbit: "falling", way: "with", tilt: 65, near: 90, wide: 42, bend: "on", colour: "on", beam: "on", late: "on" },
    "In 3D, near the edge": { seen: "eye", gas: "fluid", tilt: 82, near: 110, wide: 36 },
    "In 3D, as if light were simple": { seen: "eye", gas: "fluid", bend: "off", colour: "off", beam: "off", late: "off" },
    "Gravity alone: gas that only falls": { seen: "above", gas: "falls", ratio: 1, orbit: "falling", way: "with", half: 46, middle: "both", turning: "off", gap: 1.2 },
    "Beside one of them": { seen: "above", ratio: 1, half: 10, middle: "heavier", turning: "on" },
    "Turning with them": { seen: "above", half: 30, middle: "both", turning: "on" },
    "Four to one": { seen: "above", ratio: 4, half: 46, middle: "both" },
    "Against the orbit": { seen: "above", ratio: 1, way: "against", half: 46, middle: "both" },
    "Kept apart": { seen: "above", ratio: 1, orbit: "held", half: 46, middle: "both" },
  },
  units: HOLE,
  clock: { unit: "$GM/c^3$", real: { unit: "$GM/c^3$", of: "time", per: () => 1 }, pace: (p, run) => run.pace, step: 40, rest: 2 },
  scrub: { step: 2, label: "Time", text: (t) => `$${Math.round(t)}\\,GM/c^3$` },
  still: 250,
  simulate: (p) => (flowing(p) ? new Flowing(p) : new Gas(p)),
  readings: ({ t, apart, where, near, count }) => ({ t, apart, count, where, near }),
  pictures: {
    stage: canvas(draw, {
      label: "Two black holes from straight above, each with a small disc of gas, and a wide ring of gas round both. The holes clear a gap in it and draw spiral streams.",
      hint: "Drag up or down to come closer, or in 3D to look from elsewhere.",
      hand: gentle({ down, move, up, cancel: up, key, cursor: "ns-resize" }, { takes: () => true }),
    }),
    chart: canvas(chart, { label: "How much gas there is at each distance from the middle, and how much there was at the start." }),
  },
  words: [
    STORY,
    "Each hole pulls at the other one's gas. The discs themselves hardly notice each other: even a well-fed one weighs less than a hundred-millionth of its hole.",
    "The gas pushes back and rubs, so its streams collide and heat up. From above and in 3D you see the same gas: once by how much there is of it, and once by its own light. Under The gas you can let it only fall, and see what gravity does by itself. Pairs of some tens of Suns, like the ones whose waves have been heard, probably have no gas left at all. Pairs of millions of Suns in the middle of galaxies may.",
  ],
  tell(frame, p, say) {
    const { where, apart, facts, count, by } = frame;
    if (frame.fluid) return fluid(frame, say, p);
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
    ["What is computed", "The gas is a fluid on a grid whose cells are finest round the holes. What leaves a cell enters the next one. Its momentum changes as that of a falling body does, and by pressure and friction besides. The temperature is not worked out but given: everywhere the gas is as high as you set it, a tenth of its distance from the nearer hole unless you change it, as if all heat from shocks left at once. Friction is Shakura and Sunyaev's. It is a flat picture of something that has a height."],
    ["The space round two holes", "Nobody has a formula for it. Here each hole is put into the field of the other one, where clocks go slower, rulers are longer and space is dragged along. That solves Einstein's equations to about a thousandth of the curvature near the holes at the beginning, twenty times better than if their two fields are just added up, and that difference decides: added up, the small discs would fall apart at once. Nearer than about $8\\,GM/c^2$ to each other it is an illustration. The orbit is that of the lab where two black holes merge, without spin."],
    ["Why the small discs wear down", "A circle round one hole lasts only out to about 0.27 of the distance to an equal one: beyond, the tides pull bodies off it. Inwards it lasts to the last stable orbit, $6\\,Gm/c^2$ round a hole of mass $m$. As the holes close in the two edges meet, for equal holes at about $11\\,GM/c^2$, and nothing can go round any more. In simulations with real gas small discs hold out a little longer, because pressure and the gas that streams in keep filling them."],
    ["Why there is a gap", "Round both holes a circle lasts only from about twice their distance on. Nearer in, each pass of a hole tugs at a body at the same places of its orbit, and it is flung out or falls in. As the holes fall together their gap would shrink, but gas that only falls has nothing that would bring it inwards, so the ring stays where it was. Friction does bring it in, far slower than the holes fall together at the end."],
    ["How much gas weighs", "A disc holds what is fed to it in the time that it takes to drift through. For a million Suns fed at a tenth of the most that their own light allows, that comes to between $10^{-10}$ and $10^{-8}$ of the hole's mass. So the gas pulls at nothing here, and one run holds for any amount of it."],
    ["Gas that only falls", "Every body is a test particle on a geodesic of the space round both holes, in the plane of their orbit. Round one hole that is Schwarzschild's exact solution. Each body takes steps of its own by Runge and Kutta's rule of fourth order, a tenth of a radian of the nearest circular orbit at most."],
    ["What the falling gas was checked against", "Orbits round one hole agree with GRKit's closed form to a ten-thousandth of a radian a round. With the holes held apart each body keeps Jacobi's constant to seven digits. Far from light's speed the widest and the narrowest stable circles are those that Holman and Wiegert found in 1999 for planets of double stars, for three ratios of the masses. The graphics card, in single precision, and the processor, in double, agree on the gas of every place to about a hundredth, and most of that is how they blur it."],
    ["Why the small discs drain", "There is little room for them: inwards the last stable orbit, outwards the tides. In that strip the tides drive spiral shocks, which rob the gas of its angular momentum. Two thirds are gone after 300 $GM/c^3$, two thirds of a round, with 256, 384 and 512 cells alike. After that each hole has what the streams bring. A thinner and cooler disc would last longer."],
    ["What the fluid was checked against", "Riemann's shock tube and Lynden-Bell and Pringle's spreading ring, both in closed form, and a disc round one hole that has to stay as it is. For the pair, eleven codes that were run on one set-up by Duffell and others in 2024: after one round the gas outside turns the pair by $-0.0070$ where they have $-0.0072\\pm0.0001$, and from the eighth round to the tenth by $-0.0047$ where they have $-0.0046\\pm0.0001$."],
    ["The light of the gas", "Friction takes motion from the gas and leaves heat, $\\tfrac12\\nu\\sigma_{ij}\\sigma_{ij}$ for each unit of its mass and of time, which goes out as light at once. So where a stream is sheared it shines, and how hot it is follows from $T^4\\propto$ that heat. Where there is little gas it is hotter than a black body that gives out as much, because it lets light through. Heat that shocks leave besides is not counted."],
    ["The view in 3D", "For every point of the picture a ray of light is followed back past both holes, as in the lab where they merge. The gas lies about their orbit in a layer as high as the fluid has it. Along the ray each bit of it gives out the light of a black body and swallows as much as it has to for that, $dI/d\\tau=S-I$. A film of the gas is kept, so that each part is seen as it was when its light set out: what is near is up to a third of a round further on than what is far. The shift $g$ of the light comes from the speed of the gas and from the gravity of both holes. It makes the gas look $g$ times as hot and $g^4$ times as bright. Each of these effects can be taken away."],
    ["Two spaces", "The gas moves in the space described above. Light is followed through the one of the lab where two holes merge, their two fields added up, because only that is known off the plane as well. Both put the holes in the same places, to $0.02\\,GM/c^2$ at the beginning, and agree round each hole where the other one is far."],
    ["What the view was checked against", "Shifts of gas that goes as in the other lab agree with GRKit's own in double precision to 0.2% for half of the rays, to 0.4% for nine in ten and to 1.2% at worst. Most of that is the height of the layer: in one half as high it is about half. Left out is one ray in sixty, which grazes an edge of some gas: that is sharp there and not in the film, and the worst such ray, from near the edge of the orbit's plane, is off by half. With straight light the delay is that of the way itself to $1\\,GM/c^3$. However deep the gas is, from above it is as bright as the heat says, to 0.3%. And GRKit does all of it once more by itself, in double precision, from the gas's first step to the last ray: of 100 rays 99 bring the same light to 0.3%."],
    ["What symbols and proofs cover", "Lean, a proof checker, has proved that no gas is lost between the cells and that none comes in over the edge, that no cell ever holds less than nothing, that friction never cools, that a layer of gas is as bright as its heat however opaque it is, and that a shifted black body looks like one $g$ times as hot and $g^4$ times as bright. For gas that only falls it has Jacobi's constant, and the space round one hole that moves. SymPy, an algebra program, has derived the space round two holes to the first order after Newton, the usual thin disc as what the fluid is far from light's speed, the heat as what friction takes from the motion, and the shift of light from gas on a circle. That the steps come close to the equations is measured and not proved. Nothing here rests on Wolfram's programs."],
    ["What is left out", "Of gas that only falls: pressure, heat and friction, and so shocks, and the slow drift by which real gas feeds the holes. Of the fluid: what happens in its height, and that its own heat and light push it. Of both: magnetic fields and the holes' spins, and that gas may be tilted against the orbit. The picture from above shows where everything is at one moment, which nobody could see."],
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
/** A fluid's colours from no gas to the densest, like something that glows: on black from red through orange to nearly white, and on paper from sand to umber. */
const GLOW = { dark: ["#000000", "#2b0a05", "#8c2a0c", "#e0701c", "#ffc46b", "#fff6e0"], light: ["#ffffff", "#f6e3c8", "#eab677", "#cf7428", "#8a3410", "#3d1206"] };
function ramp(theme) {
  const stops = GLOW[theme.light ? "light" : "dark"].map(bytes);
  stops[0] = bytes(theme.paper);
  return Uint8ClampedArray.from({ length: 4 * 4096 }, (_, k) => {
    if (k % 4 === 3) return 255;
    const x = (((k >> 2) / 4095) ** 1.25) * (stops.length - 1);
    const i = Math.min(Math.floor(x), stops.length - 2);
    return stops[i][k % 4] + (x - i) * (stops[i + 1][k % 4] - stops[i][k % 4]);
  });
}
const ramps = new Map();
/** The map in colours: the hue from whose gas it is, and the brightness from how much, evenly in its logarithm. */
function paint(data, { map, fluid }, theme) {
  if (fluid) {
    if (!ramps.has(theme.paper)) ramps.set(theme.paper, ramp(theme));
    const of = ramps.get(theme.paper);
    for (let k = 0, j = 0; k < map.length; k++, j += 4) for (let i = 0, v = (map[k] >>> 20) * 4; i < 4; i++) data[j + i] = of[v + i];
    return;
  }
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
  seen: ["The gas and the way of its light are worked out live. Its colours are chosen: real gas would shine in X-rays.", "Space round two holes is approximate, and an illustration once they are within 8 GM/c²."],
  seenless: ["Live gas and light. Colours chosen.", "Space: approximate, below 8 GM/c² an illustration."],
  fluid: ["A flat fluid: no magnetic fields, and a temperature that is given.", "Space round two holes is approximate, and an illustration once they are within 8 GM/c²."],
  less: ["A flat fluid, its temperature given.", "Space: approximate, below 8 GM/c² an illustration."],
  wide: ["Gas that only falls: no pressure, so no shocks.", "Space round two holes is approximate, and an illustration once they are within 8 GM/c²."],
  small: ["It only falls: no pressure, no shocks.", "Space: approximate, below 8 GM/c² an illustration."],
};
const NIGHT = { ink: "#f1eff6", soft: "#c4c1cf" };
/** What an eye sees, as the lab's simulation has it from the graphics card, and what is to be known of it. */
function view(c, { frame, params, w, h, room, head = 0, keep }) {
  const tall = h - room;
  const { sky } = frame;
  const size = Math.max(w / sky.w, tall / sky.h);
  c.save();
  c.beginPath();
  c.rect(0, 0, w, tall);
  c.clip();
  pixels(c, { width: sky.w, height: sky.h, at: [(w - size * sky.w) / 2, (tall - size * sky.h) / 2, size * sky.w, size * sky.h], keep: (keep.sky ??= {}), fill: (data) => data.set(sky.pixels) });
  const small = Math.min(w, tall) < 420;
  const text = small ? 11 : 12.5;
  c.font = `${text}px ${SANS}`;
  c.textAlign = "left";
  c.textBaseline = "alphabetic";
  LIMITS[small ? "seenless" : "seen"].forEach((line, k) => {
    const y = head + (head && 6) + (small ? 15 : 22) + (small ? 15 : 18) * k; // under the buttons that stand on the picture
    c.fillStyle = "rgb(0 0 0 / 0.6)";
    c.fillRect((small ? 10 : 16) - 3, y - text, c.measureText(line).width + 6, text + 5);
    c.fillStyle = k && !frame.held && frame.apart < TRUST ? NIGHT.ink : NIGHT.soft;
    c.fillText(line, small ? 10 : 16, y);
  });
  const off = [["bend", "straight light"], ["colour", "no shift of colour"], ["beam", "no shift of brightness"], ["late", "no delay"]].filter(([k]) => params[k] === "off").map(([, name]) => name);
  if (off.length) {
    const line = `Not as it would look: ${off.join(", ")}.`;
    const y = tall - (small ? 10 : 14);
    c.fillStyle = "rgb(0 0 0 / 0.6)";
    c.fillRect((small ? 10 : 16) - 3, y - text, c.measureText(line).width + 6, text + 5);
    c.fillStyle = NIGHT.ink;
    c.fillText(line, small ? 10 : 16, y);
  }
  c.restore();
}
function draw(c, state) {
  const { frame, params, theme, w, keep } = state;
  if (frame.sky) return view(c, state);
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
  const top = (state.head ? state.head + 6 : 0) + (small ? 15 : 22);
  c.font = `${small ? 11 : 12.5}px ${SANS}`;
  LIMITS[frame.fluid ? (small ? "less" : "fluid") : small ? "small" : "wide"].forEach((text, k) => tag(text, x, top + (small ? 15 : 18) * k, k && !frame.held && apart < TRUST ? theme.ink : theme.soft));
}
function down(p, { keep, params, frame }) {
  keep.hand = frame.sky ? { from: p, tilt: params.tilt, turn: params.turn } : { y: p.y, half: params.half };
  return true;
}
const round = (turn) => ((((turn + 180) % 360) + 360) % 360) - 180;
const between = (v, [from, to]) => Math.min(Math.max(v, from), to);
function move(p, { keep: { hand }, h }, view) {
  if (!hand) return false;
  if (hand.from) view.set({ turn: round(hand.turn - 0.4 * (p.x - hand.from.x)), tilt: between(hand.tilt - 0.4 * (p.y - hand.from.y), [0, 89]) });
  else view.set({ half: between(hand.half * Math.exp((2 * (p.y - hand.y)) / h), [6, 80]) });
  return true;
}
function up(_, { keep }) {
  keep.hand = null;
}
function key(name, { params, frame }, view) {
  const { tilt, turn, half } = params;
  const by = frame.sky
    ? { ArrowUp: { tilt: between(tilt - 3, [0, 89]) }, ArrowDown: { tilt: between(tilt + 3, [0, 89]) }, ArrowLeft: { turn: round(turn - 4) }, ArrowRight: { turn: round(turn + 4) } }[name]
    : { ArrowUp: { half: between(half / 1.08, [6, 80]) }, ArrowDown: { half: between(1.08 * half, [6, 80]) } }[name];
  if (!by) return false;
  view.set(by);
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
  for (let k = 0; k < rings.length; k++) {
    c.beginPath();
    for (let i = 0; i < n; i++) {
      const [a, b] = [0, 1].map((s) => left + ((i + s) / n) * (right - left));
      const [low, high] = [y(sum[i]), y(sum[i] + rings[k][i])];
      if (low - high > 0.2) c.rect(a, high, b - a + 0.3, low - high);
      sum[i] += rings[k][i];
    }
    c.fillStyle = theme.apart[rings.length > 1 ? k : 1];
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
