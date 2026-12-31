// A body thrown round a black hole. The path, its clock and every number come from GRKit: crates/grkit-web/src/orbits.rs.

import { STORY, choice, define, range } from "./kit/define.js";
import { SANS, SERIF, disc, glow, polyline } from "./kit/draw.js";
import { gentle, touching } from "./kit/gentle.js";
import * as gr from "./kit/gr.js";
import { canvas } from "./kit/pictures.js";
import { rated } from "./parts/shades.js";

await gr.load();

const DEGREE = Math.PI / 180;
const FASTEST = 0.95; // of light, that a hand can throw
const ROUNDS = 24;
const FARTHEST = 1000; // GM/c², to which a ship that is bound to come back is followed
const HOLES = { ten: [10, "10 Suns"], sgr: [4.3e6, "4.3 million Suns"], m87: [6.5e9, "6.5 billion Suns"] };

const thrown = (p) => ({ a: p.spin, r: p.distance, speed: p.speed, heading: p.heading * DEGREE });
const length = (v) => `$${v.toFixed(v < 9.95 ? 2 : 1)}\\,GM/c^2$`;
/** A stretch of time in words that fit its size, from seconds. */
function lasting(s) {
  const units = [[31557600, "years"], [86400, "days"], [3600, "hours"], [60, "minutes"], [1, "seconds"], [1e-3, "milliseconds"], [1e-6, "microseconds"]];
  const [size, name] = units.find(([size]) => s >= size) ?? units.at(-1);
  return `${(s / size).toPrecision(s / size >= 99.5 ? 3 : 2)} ${name}`;
}
function direction(v) {
  const to = Math.round(v);
  if (to === 90) return "sideways, with the spin";
  if (to === -90) return "sideways, against the spin";
  if (to === 0) return "straight out";
  if (Math.abs(to) === 180) return "straight in";
  return `${to}° from straight out`;
}

/** A fall as it is played: anywhere at once, because all of it is worked out at the throw. */
class Fall {
  t = 0;
  constructor(p) {
    this.throw = thrown(p);
    this.places = gr.places(p.spin);
    this.facts = gr.facts(this.throw);
    // Less energy than at rest far away, and it has to come back, however far out: only more than that is an escape.
    this.kept = this.facts.energy < 1;
    this.path = gr.orbit(this.throw, { rounds: ROUNDS, away: this.kept ? FARTHEST : Math.max(4 * p.distance, 90) });
    this.far = p.clock === "far";
    const { t, tau, n } = this.path;
    // by a clock far away it never gets in, so its last moment is the last before the horizon
    this.count = this.far ? t.findLastIndex(Number.isFinite) + 1 : n;
    this.time = this.far ? t : tau;
    this.end = this.time[this.count - 1];
    const f = this.facts;
    const round = Number.isFinite(f.period) ? f.period * (this.far ? 1 : 0.8) : null;
    this.pace = this.path.end === "round" && round ? round / 4 : this.end / 8;
    if (this.path.end === "round" && !round) this.pace = (2 * Math.PI * p.distance ** 1.5) / 4; // a circle
  }
  advance(by) {
    this.t = Math.min(this.t + by, this.end);
  }
  seek(t) {
    this.t = t;
  }
  frame() {
    const { path, time, count, t } = this;
    let [lo, hi] = [0, count - 1];
    while (hi - lo > 1) {
      const m = (lo + hi) >> 1;
      if (time[m] <= t) lo = m;
      else hi = m;
    }
    const s = hi > lo ? Math.min(Math.max((t - time[lo]) / (time[hi] - time[lo]), 0), 1) : 0;
    const at = (list) => list[lo] + (list[hi] - list[lo]) * s;
    const phi = this.far ? path.far : path.near;
    const outside = Number.isFinite(path.t[hi]);
    return {
      path, phi, count, at: lo, r: at(path.r), turn: at(phi), tau: at(path.tau), far: outside ? at(path.t) : Infinity,
      rate: outside ? (path.tau[hi] - path.tau[lo]) / (path.t[hi] - path.t[lo]) : 0,
      places: this.places, facts: this.facts, kept: this.kept,
    };
  }
}

const bound = ({ path, facts }) => path.end === "round" && Number.isFinite(facts.advance);
const circle = ({ path, facts }) => path.end === "round" && !Number.isFinite(facts.advance);

function story({ path, facts, r, places, kept }, p) {
  const inside = r <= places.horizon * (1 + 1e-7);
  if (path.end === "swallowed") {
    if (p.clock === "far") return "By a clock far away it never gets in. It slows down as it nears the horizon, reddens, and hangs there for good.";
    if (inside) return "It is through the horizon. By its own clock nothing happened there, but every way on leads further in.";
    return p.speed > 0.02 ? "It goes round too slowly to stay. Inside the innermost stable orbit no sideways push keeps it up for long." : "It falls. Watch its colour: against a clock far away, its own runs slower and slower.";
  }
  if (path.end === "away" && kept) return "Only just kept. It turns back in the end, but farther out than this picture goes.";
  if (path.end === "away") return "Too fast to be kept. It swings past, bent off its course, and does not come back.";
  if (circle({ path, facts })) return "A circular orbit. Tap it a little slower and see whether it holds.";
  const turns = facts.advance / (2 * Math.PI);
  if (turns > 1) return `It whirls round close in before it is flung out again: ${(1 + turns).toFixed(1)} turns from one closest point to the next.`;
  return "The orbit does not close. Each time round, the closest point has moved on, so the path draws a rosette.";
}

export default define({
  name: "orbits",
  title: "Black hole orbits",
  tab: "Orbits",
  line: "Throw a ship round a black hole. Too close, and no orbit will hold it.",
  thumb: { from: 0, to: 700, params: { distance: 20, speed: 0.2 }, seconds: 10 },
  backends: ["js"],
  params: {
    speed: range("Speed", [0, FASTEST, 0.001], 0.2, { text: (v) => `$${v.toFixed(3)}\\,c$` }),
    heading: range("Direction", [-180, 180, 1], 90, { text: direction }),
    distance: range("Distance", [2.2, 60, 0.1], 20, { text: length }),
    spin: range("Spin of the hole", [0, 0.98, 0.01], 0, { text: (v) => (v < 0.005 ? "none" : `${Math.round(100 * v)}% of the most there can be`) }),
    clock: choice("Time goes by", [["own", "The ship's clock"], ["far", "A clock far away"]], "own"),
    newton: choice("The same throw in Newton's gravity", [["on", "Shown"], ["off", "Hidden"]], "on", { look: true }),
    place: range("Where it is thrown from", [-180, 180, 1], 0, { advanced: true, look: true, text: (v) => `${Math.round(v)}°`, note: "Only turns the picture: the hole is the same all round." }),
    hole: choice("The hole weighs", Object.entries(HOLES).map(([k, [, words]]) => [k, words]), "sgr", {
      advanced: true, look: true, note: "Everything here scales with the hole, so this changes only what the times and lengths come to. 4.3 million Suns is the one in the middle of our galaxy.",
    }),
  },
  presets: {
    Rosette: { spin: 0, distance: 20, speed: 0.2, heading: 90 },
    "Zoom and whirl": { spin: 0, distance: 18, speed: 0.2001, heading: 90 },
    "The last stable orbit": { spin: 0, distance: 6, speed: 0.5, heading: 90 },
    "The same, 1% slower": { spin: 0, distance: 6, speed: 0.495, heading: 90 },
    "With a fast spin": { spin: 0.95, distance: 4, speed: 0.5, heading: 90 },
    "Against it": { spin: 0.95, distance: 4, speed: 0.5, heading: -90 },
    Dropped: { distance: 12, speed: 0, heading: 180 },
  },
  clock: { unit: "$GM/c^3$", pace: (p, run) => run.pace, rest: 1.6 },
  still: (p) => (p.speed > 0.05 ? 900 : 60),
  simulate: (p) => new Fall(p),
  readings: ({ r, tau, far, rate, facts, path }) => ({
    r, tau, rate, energy: facts.energy, momentum: facts.momentum, end: path.end,
    // null where there is none: no time outside once it is in, no ends and no turn for a path that is not bound or is a circle
    ...Object.fromEntries(Object.entries({ t: far, near: facts.near, far: facts.far, advance: facts.advance, period: facts.period }).map(([k, v]) => [k, Number.isFinite(v) ? v : null])),
  }),
  pictures: {
    stage: canvas(draw, {
      label: "A black hole from above, with a ship on its orbit. Dashed circles mark the innermost stable orbit and the orbit of light.",
      hand: gentle({ down, move, up, cancel: up, key, cursor: "crosshair" }, { takes: () => true, near: onStar }),
    }),
    chart: canvas(chart, { label: "The least energy that the ship needs at each distance, and the energy that it has." }),
  },
  words: [
    STORY,
    "Press on the picture and drag to throw the ship: where you press is where it starts, and the arrow is how fast it goes.",
    "Newton would let anything orbit at any distance if it only went fast enough. Near a black hole that fails. Closer than the innermost stable orbit, three times the radius of a hole that does not spin, the least tap inwards ends inside.",
  ],
  tell(frame, p) {
    const { facts, path, r, rate, places, tau, far } = frame;
    const [suns] = HOLES[p.hole];
    const { seconds, km } = gr.unit(suns);
    const isco = places.isco[p.heading >= 0 ? 0 : 1];
    const falls = path.end === "swallowed";
    const cross = falls ? path.tau[path.t.findLastIndex(Number.isFinite)] : null;
    return {
      story: story(frame, p),
      figure: falls ? [cross.toFixed(1), "$GM/c^3$ to the horizon, by its own clock"]
        : bound(frame) ? [`${(facts.advance / DEGREE).toFixed(1)}°`, "further on at each closest point"]
          : circle(frame) ? [r.toFixed(2), "$GM/c^2$, all the way round"] : [facts.energy.toFixed(Math.abs(facts.energy - 1) < 0.0005 ? 5 : 3), "of its rest energy: more than 1 escapes"],
      key: "Colour is the rate of the ship's clock against one far away: red is slow. It is not the colour of its light, which its motion shifts too.",
      rows: [
        ["Distance now", length(r)],
        ["Its clock runs at", Number.isFinite(far) ? `${rate < 0.0995 ? rate.toPrecision(1) : rate.toFixed(2)} of a faraway one` : "no rate that shows outside"],
        ["Closest and farthest", bound(frame) ? `${facts.near.toFixed(2)} and ${facts.far.toFixed(2)}` : null],
        ["Einstein's formula for wide orbits", bound(frame) ? `${(facts.slow / DEGREE).toFixed(1)}° a round` : null],
        [`Innermost stable orbit${p.spin > 0.005 ? (p.heading >= 0 ? ", with the spin" : ", against it") : ""}`, length(isco)],
        [`For a hole of ${HOLES[p.hole][1]}`, bound(frame) ? `a round takes ${lasting(facts.period * seconds)}` : falls ? `the fall takes ${lasting(cross * seconds)}` : `$1\\,GM/c^2$ is ${km < 1e6 ? `${Math.round(km).toLocaleString("en-AU")} km` : `${(km / 1e6).toPrecision(2)} million km`}`],
        ["Time so far, its own", `$${tau.toFixed(1)}\\,GM/c^3$`],
      ],
    };
  },
  notes: [
    ["What is computed", "The path is a geodesic of Kerr's exact solution, Schwarzschild's where the hole does not spin, followed by GRKit with steps of order eight. The closest and farthest points, the turn from round to round and the time it takes come from the closed form in elliptic functions. The two agree to a few parts in 100,000, and tests hold them to it."],
    ["What is drawn", "Distance from the middle is the coordinate $r$. Round a hole without spin a circle at $r$ is $2\\pi r$ long. Round a spinning one (Boyer–Lindquist's $r$) it is a little longer: by 4% at $r = 4$ with 95% of the most spin. Nor is $r$ what a ruler would measure from the hole, which is longer. The ship weighs nothing here: it does not move the hole and sends out no gravitational waves."],
    ["Two clocks", "The ship crosses the horizon after a finite time of its own. A clock far away runs on for ever meanwhile. By that clock, near a spinning hole, everything ends up going round with the horizon, whichever way it was thrown. The speed that you set is what someone hovering there would measure."],
    ["Where it stops", "Inside a hole without spin the path is followed almost to the centre. With spin it is followed to the inner horizon. The formulas go on from there, but no real hole is expected to look like them."],
  ],
});

// --- the throw --------------------------------------------------------------------------------------------------------------------
/** How the picture lies: the middle, points to a GM/c², and points of arrow to the speed of light. */
function frame_(state) {
  const { w, h, room, keep, frame, params } = state;
  const usable = h - room;
  const reach = keep.reach && keep.aim ? keep.reach : reachOf(frame, params);
  keep.reach = reach;
  return { x: w / 2, y: usable / 2, size: (0.47 * Math.min(w, usable)) / reach, arrow: 0.42 * Math.min(w, usable) };
}
const REACHES = [6.6, 8, 10, 12.5, 15.5, 19, 22, 27, 34, 43, 53, 65, 80, 100, 125, 160, 200, 250, 320, 400, 500, 640, 800, 1000, 1080];
function reachOf({ path, count, facts }, { distance }) {
  let most = distance;
  if (path.end !== "away" || facts.energy < 1) for (let i = 0; i < count; i++) most = Math.max(most, path.r[i]);
  else most = 1.7 * distance;
  return REACHES.find((r) => r >= 1.08 * most) ?? REACHES.at(-1);
}
const from = (f, r, a) => [f.x + f.size * r * Math.cos(a), f.y - f.size * r * Math.sin(a)];
function tip(f, { distance, place, speed, heading }) {
  const a = place * DEGREE;
  const [x, y] = from(f, distance, a);
  const d = a + heading * DEGREE;
  return [x + f.arrow * speed * Math.cos(d), y - f.arrow * speed * Math.sin(d)];
}
/** Whether a finger is on the star, or on the tip of its arrow. */
function onStar(at, state) {
  const f = frame_(state);
  const { params } = state;
  return [from(f, params.distance, params.place * DEGREE), tip(f, params)].some(([x, y]) => touching(at, { x, y }, 30));
}
function down(at, state, view) {
  const f = frame_(state);
  const { params, keep } = state;
  const near = ([x, y], d) => Math.hypot(at.x - x, at.y - y) < d;
  const [start, end] = [from(f, params.distance, params.place * DEGREE), tip(f, params)];
  const wide = at.touch ? 30 : 16;
  if (near(end, wide) && params.speed > 0.05) keep.aim = { from: start, off: [end[0] - at.x, end[1] - at.y], moved: true };
  else {
    const [dx, dy] = [at.x - f.x, f.y - at.y];
    const r = Math.hypot(dx, dy) / f.size;
    if (r < 1.15 * state.frame.places.horizon) return false;
    const it = near(start, wide) ? start : [at.x, at.y];
    keep.aim = { from: it, off: [0, 0], moved: false };
    if (it !== start) view.set({ distance: Math.min(r, 60), place: Math.atan2(dy, dx) / DEGREE });
  }
  view.hold(true);
  view.seek(0);
  return true;
}
function move(at, state, view) {
  const { aim } = state.keep;
  if (!aim) return false;
  const f = frame_(state);
  const [dx, dy] = [at.x + aim.off[0] - aim.from[0], aim.from[1] - at.y - aim.off[1]];
  const long = Math.hypot(dx, dy);
  if (!aim.moved && long < 6) return false;
  aim.moved = true;
  const turn = (Math.atan2(dy, dx) / DEGREE - state.params.place + 540) % 360 - 180;
  view.set({ speed: Math.min(long / f.arrow, FASTEST), heading: Math.round(turn * 10) / 10 });
  return true;
}
function up(at, { keep }, view) {
  keep.aim = null;
  view.hold(false);
  view.seek(0);
  if (!view.playing && view.probing === null) view.play();
}
function key(name, { params }, view) {
  const by = { ArrowUp: { speed: params.speed + 0.005 }, ArrowDown: { speed: params.speed - 0.005 }, ArrowLeft: { heading: params.heading + 2 }, ArrowRight: { heading: params.heading - 2 } }[name];
  if (!by) return false;
  view.set(by);
  return true;
}

// --- the picture ------------------------------------------------------------------------------------------------------------------
function draw(c, state) {
  const { frame, params, theme, w, h, hands, keep, still } = state;
  const { path, phi, count, at, places, facts } = frame;
  const f = frame_(state);
  const small = Math.min(w, h) < 420;
  const start = params.place * DEGREE;
  const place = (i) => from(f, path.r[i], start + phi[i]);
  const ring = (r, dash, style, width = 1) => {
    c.beginPath();
    c.arc(f.x, f.y, r * f.size, 0, 2 * Math.PI);
    c.setLineDash(dash);
    c.strokeStyle = style;
    c.lineWidth = width;
    c.stroke();
    c.setLineDash([]);
  };
  const way = params.heading >= 0 ? 0 : 1;

  // the same throw in Newton's gravity, as far as the picture goes
  if (params.newton === "on") {
    const reach = (2 * Math.hypot(w, h)) / f.size;
    if (keep.throw !== frame.path || keep.newtonTo !== reach) Object.assign(keep, { throw: frame.path, newtonTo: reach, newton: gr.newton(thrown(params), reach, 241) });
    const [cs, sn] = [Math.cos(start), Math.sin(start)];
    const line = Array.from({ length: keep.newton.length / 2 }, (_, k) => {
      const [x, y] = [keep.newton[2 * k], keep.newton[2 * k + 1]];
      return [f.x + f.size * (cs * x - sn * y), f.y - f.size * (sn * x + cs * y)];
    });
    polyline(c, line, theme.rule, 1.25, [2, 5]);
  }

  // the hole and its landmarks
  const isco = places.isco[way];
  ring(isco, [7, 6], theme.soft);
  ring(places.photon[way], [2, 4], theme.rule);
  if (params.spin > 0.02) {
    c.beginPath();
    c.arc(f.x, f.y, places.ergo * f.size, 0, 2 * Math.PI);
    c.fillStyle = theme.veil(0.1);
    c.fill();
  }
  if (!theme.light) glow(c, f.x, f.y, places.horizon * f.size * 1.9, theme);
  disc(c, f.x, f.y, places.horizon * f.size, "#000000", theme.light ? "#000000" : theme.bar, 1.25);

  // all of the path while a hand aims, and what has been flown
  if (keep.aim) polyline(c, Array.from({ length: count }, (_, i) => place(i)), theme.rule, 1);
  const last = at + 1;
  const now = from(f, frame.r, start + frame.turn);
  const first = Math.max(0, last - 2600);
  const piece = 6;
  for (let i = first; i < last; i += piece) {
    const to = Math.min(i + piece, last);
    const line = [];
    for (let k = i; k <= to; k++) line.push(k < last ? place(k) : now);
    if (line.length < 2) continue;
    const j = Math.min(to, count - 1);
    const rate = Number.isFinite(path.t[j]) ? (path.tau[j] - path.tau[i]) / (path.t[j] - path.t[i]) : 0;
    const age = (last - i) / (last - first + 1);
    c.globalAlpha = still ? 0.9 : 1 - 0.72 * age;
    polyline(c, line, rated(theme, rate), small ? 1.6 : 2);
  }
  c.globalAlpha = 1;

  // the throw
  const [sx, sy] = from(f, params.distance, start);
  if (hands || keep.aim) {
    const [ex, ey] = tip(f, params);
    const style = keep.aim ? theme.strong : theme.soft;
    disc(c, sx, sy, 3.5, null, style, 1.5);
    if (params.speed > 0.01) {
      polyline(c, [[sx, sy], [ex, ey]], style, keep.aim ? 2.5 : 1.5);
      const d = Math.atan2(ey - sy, ex - sx);
      polyline(c, [2.6, -2.6].map((o) => [ex + 9 * Math.cos(d + o), ey + 9 * Math.sin(d + o)]).toSpliced(1, 0, [ex, ey]), style, keep.aim ? 2.5 : 1.5);
    }
    if (keep.aim) {
      c.font = `15px ${SANS}`;
      c.fillStyle = theme.ink;
      c.textAlign = ex > w - 90 ? "right" : "left";
      c.fillText(`${params.speed.toFixed(2)} c`, ex + (ex > w - 90 ? -12 : 12), ey - 8);
    }
  }
  glow(c, ...now, small ? 13 : 17, theme);
  disc(c, ...now, small ? 4 : 5, rated(theme, frame.rate), theme.paper, 1);

  // words at the circles, where there is room for them
  c.font = `italic ${small ? 14 : 16}px ${SERIF}`;
  c.textAlign = "center";
  c.fillStyle = theme.soft;
  const said = (words, r, up) => c.fillText(words, f.x, f.y + (up ? -1 : 1) * r * f.size + (up ? -6 : 16));
  if (isco * f.size > 46) said("innermost stable orbit", isco, true);
  if (places.photon[way] * f.size > 40 && (isco - places.photon[way]) * f.size > 24) said("orbit of light", places.photon[way], false);
  if (places.horizon * f.size > 30) {
    c.fillStyle = "#a9a6b6";
    c.textBaseline = "middle";
    c.fillText("horizon", f.x, f.y);
    c.textBaseline = "alphabetic";
  }
}

/** Energy against distance: the ship can be only where its level lies above the curve. */
function chart(c, state) {
  const { frame, params, theme, w, h } = state;
  const { facts, places } = frame;
  const most = Math.min(Math.max(1.25 * (Number.isFinite(facts.far) ? facts.far : params.distance), 12), 1100);
  const least = places.horizon;
  const kept = `${params.spin} ${facts.momentum} ${most}`;
  if (state.keep.name !== kept) Object.assign(state.keep, { name: kept, curve: gr.barrier(params.spin, facts.momentum, least * 1.0001, most, 320) });
  const { curve } = state.keep;
  const own = facts.energy;
  const outer = curve.slice(curve.length >> 2); // where the well is, if there is one
  const [low, high] = [Math.max(Math.min(own, ...outer) - 0.012, 0), Math.max(1.005, own + 0.02, Math.min(own + 0.12, Math.max(...curve) + 0.01))];
  const [left, right, top, bottom] = [2, w - 2, 6, h - 20];
  const x = (r) => left + ((r - least) / (most - least)) * (right - left);
  const y = (e) => bottom - ((Math.min(Math.max(e, low), high) - low) / (high - low)) * (bottom - top);
  polyline(c, [[left, bottom], [right, bottom]], theme.rule, 1);
  const line = Array.from(curve, (e, i) => [left + (i / (curve.length - 1)) * (right - left), y(e)]);
  c.beginPath();
  c.moveTo(left, bottom);
  for (const [a, b] of line) c.lineTo(a, b);
  c.lineTo(right, bottom);
  c.fillStyle = theme.veil(0.12);
  c.fill();
  polyline(c, line, theme.soft, 1.5);
  polyline(c, [[left, y(own)], [right, y(own)]], theme.apart[1], 1.5, [5, 4]);
  if (frame.r > least) disc(c, x(Math.min(frame.r, most)), y(own), 4.5, theme.strong);
  c.font = `12px ${SANS}`;
  c.fillStyle = theme.soft;
  c.textAlign = "left";
  c.fillText("horizon", left, h - 5);
  c.textAlign = "right";
  c.fillText(`${Math.round(most)} GM/c²`, right, h - 5);
  c.textAlign = "center";
  c.fillText("energy it has, and needs", w / 2, h - 5);
}
