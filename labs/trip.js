// One trip by warp bubble, seen by everyone. Every pixel and every clock is GRKit's: crates/grkit-web/src/trip.rs, and the crate grkit-exotic behind it.

import { STORY, choice, define, range } from "./kit/define.js";
import { SANS, disc, pixels, polyline } from "./kit/draw.js";
import * as gr from "./kit/gr.js";
import { canvas } from "./kit/pictures.js";
import { hasCard } from "./parts/card.js";
import { windowsOn } from "./parts/trip-view.js";
import { SECONDS } from "./parts/units.js";

await gr.load();

const OFF = 5; // how far beyond the ends the two eyes stand
const RAMP = 2; // how long the ship takes to reach its speed
/** Pixels of a window where GRKit draws it itself, from the coarsest up. With a graphics card they only tell what is seen, and when it left. */
const SIZES = [[80, 45], [112, 63], [160, 90], [224, 126], [320, 180], [448, 252], [640, 360]];
const USUAL = 3;
const TOLD = 1;
const LONGEST = 1500; // milliseconds that a finer picture may take once nothing moves
const LEVELS = { coarse: 1, usual: USUAL, fine: 4, finest: 6 };
const SHOWN = { all: gr.VIEWS, origin: ["origin"], destination: ["destination"], aboard: ["ahead", "astern"] };

/** How long it takes until the last light of the trip has reached the origin. */
const lasts = (p) => p.length / p.v + RAMP + p.length + OFF + 3;

class Trip {
  t = 0;
  heavy = true;
  constructor(p) {
    this.p = p;
    this.level = this.last = USUAL; // for one that moves, and of the last picture
    this.again = 0; // how often it has been asked for the time where it is
    this.end = lasts(p);
    this.pace = this.end / 22;
    this.path = gr.trip(p.v, p.length, 0, this.end, 400);
  }
  set(p, changed) {
    if (changed.some((k) => k === "v" || k === "length" || k === "flow")) return false;
    this.p = p;
    this.again = 0;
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
    const { p, path, t, again } = this;
    const own = p.detail === "auto";
    const top = SIZES.length - 1;
    const finer = (from) => Math.min(Math.max(from + 1, USUAL), top);
    const level = (this.last = !own ? LEVELS[p.detail] : again ? finer(this.last) : hasCard() ? TOLD : this.level);
    const [w, h] = SIZES[level];
    const from = performance.now();
    const seen = {};
    for (const view of SHOWN[p.show]) seen[view] = gr.look({ v: p.v, length: p.length, natario: p.flow === "natario", view, t, w, h });
    const took = performance.now() - from;
    // as fine as this device can do thirty times a second or so
    if (own && !again && !hasCard()) this.level = Math.min(Math.max(level + (took > 60 ? -1 : took < 16 ? 1 : 0), 0), top - 1);
    // and whether the next step, for one that stands still, will not take too long
    const next = SIZES[finer(level)];
    const more = own && level < top && (took * next[0] * next[1]) / (w * h) < LONGEST;
    const u = Math.min(Math.max((t - path.from) / (path.to - path.from), 0), 1) * (path.place.length - 1);
    const i = Math.min(Math.floor(u), path.place.length - 2);
    const now = (list) => list[i] + (list[i + 1] - list[i]) * (u - i);
    return { t, seen, finer: more, end: this.end, place: now(path.place), speed: now(path.speed), stop: path.stop, path };
  }
}

const one = (v) => v.toFixed(1).replace("-", "−");
/** What a window is showing, in a few words. */
function caption(view, { t, seen, stop, speed }) {
  const { ship, origin, destination } = seen[view];
  if (view === "origin") {
    if (!ship) return "the ship is not in sight";
    if (ship.left < 0) return "the ship is seen waiting";
    return ship.left > stop ? "the ship is seen at rest, far away" : `the ship's clock is seen at ${one(ship.left)}`;
  }
  if (view === "destination") {
    if (!ship) return "the ship is not in sight";
    if (ship.last < 0) return "seen waiting at the origin";
    if (ship.first < 0 && ship.last > 0) return "here, and still seen waiting";
    return ship.left > stop ? "the ship is here" : `the ship's clock is seen at ${one(ship.left)}`;
  }
  const [it, name] = view === "ahead" ? [destination, "the destination"] : [origin, "the origin"];
  if (t <= 0) return "waiting to go";
  if (it && it.g > 0.15) return `${name}'s clock is seen at ${one(it.left)}`;
  return t < stop ? (view === "ahead" ? "under way" : speed > 1 ? "no light from straight behind" : "under way") : view === "astern" ? "dark where the bubble went" : "nothing ahead now but the sky";
}
function story({ t, seen, stop }, p) {
  const fast = p.v > 1;
  if (t < 0.5) return "All three clocks agree, and the ship is about to leave. The bubble around it has been laid out beforehand.";
  const there = seen.destination?.ship;
  if (there && there.first < 0 && there.last > 0) return "The destination sees the ship twice: here, and still back at the origin, waiting to leave. That old light is only now coming in.";
  if (t < stop) return fast ? "Under way faster than light. The destination sees nothing of it yet. The origin sees a ship slower than light, going red." : "Under way slower than light. Everyone sees it go, reddened from behind and blue from ahead.";
  const back = seen.origin?.ship;
  if (back && back.left < stop) return `The ship is there, and has been for ${one(t - stop)}. The origin still watches it fly.`;
  return "Everyone has seen everything, and all the clocks agree again.";
}

/** The same picture, which can ask to be drawn once more though nothing has changed: `state.again()`. */
function asking(picture) {
  return {
    ...picture,
    live(element, again) {
      const made = picture.live(element);
      return { ...made, draw: (state) => made.draw({ ...state, again }) };
    },
  };
}

export default define({
  name: "trip",
  title: "A warp trip, seen by everyone",
  tab: "Warp trip",
  line: "Faster than light, a ship is there while you can still see it waiting to leave.",
  thumb: { from: 0, to: 19.5, seconds: 9, params: { detail: "fine" } },
  backends: ["js"],
  shape: "tall",
  heavy: true,
  limit: 1000,
  params: {
    v: range("Top speed", [0.5, 4, 0.1], 2, { of: "speed", text: (v) => `${v.toFixed(1)} times light` }),
    length: range("Distance", [10, 30, 1], 16, { limits: (p) => [Math.max(10, Math.ceil(2 * p.v + 3)), 30], of: "length", text: (v) => `${Math.round(v)} light-seconds` }),
    show: choice("Windows", [["all", "All four"], ["origin", "Origin"], ["destination", "Destination"], ["aboard", "Aboard"]], "all"),
    detail: choice("Who draws the windows", [["auto", "Graphics card"], ["coarse", "GRKit, coarse"], ["usual", "GRKit, usual"], ["fine", "GRKit, fine"], ["finest", "GRKit, finest"]], "auto", {
      advanced: true, note: "Every pixel is a ray of light followed back through the bubble. The graphics card does that in single precision, for each pixel of the screen. GRKit does it in double precision and with fewer pixels, and also where there is no card to use.",
    }),
    flow: choice("The bubble", [["alcubierre", "Alcubierre's"], ["natario", "Natário's"]], "alcubierre", {
      advanced: true, note: "Two ways for space to flow round the ship. Alcubierre's squeezes it ahead and stretches it behind. Natário's does neither.",
    }),
  },
  presets: {
    "Twice as fast as light": { v: 2, length: 16 },
    "Slower than light": { v: 0.8, length: 16 },
    "Four times": { v: 4, length: 24 },
  },
  units: SECONDS,
  clock: { unit: "s", pace: (p, run) => run.pace, step: 0.25, rest: 2 },
  scrub: { step: 0.05, label: "Time", text: (t) => `t = ${one(t)}` },
  still: (p) => p.length / p.v + RAMP + 4.4,
  simulate: (p) => new Trip(p),
  readings: ({ t, place, speed, stop, seen }) => ({
    t, place, speed, stop,
    ...Object.fromEntries(Object.entries(seen).flatMap(([view, s]) => ["ship", "origin", "destination"].filter((k) => s[k]).flatMap((k) => [[`${view}_${k}`, s[k].left], [`${view}_${k}_g`, s[k].g]]))),
  }),
  pictures: {
    stage: asking(canvas(draw, {
      numbers: true,
      label: "Four windows on one trip, from the origin, from the destination, and ahead and astern from the ship, over a chart of time and distance.",
      touch: (x, y, state) => {
        const { box } = chartOf(state);
        if (y < box.top - 14 || y > state.h - state.room) return null;
        return Math.min(Math.max((x - box.left) / (box.right - box.left), 0), 1) * state.frame.end;
      },
      cursor: "ew-resize", fits: true,
    })),
  },
  words: [
    STORY,
    "Drag along the chart to go to any moment. Each window shows what one witness sees then, and each ball turns once in 12 seconds, so that its clock can be read from afar.",
    "It is a toy and not a plan. The bubble's shape is written down first, and the matter that it would need is worked out from it. That matter has negative energy, and nobody knows of any.",
  ],
  tell(frame, p, say) {
    const { t, seen, stop, speed } = frame;
    const clock = (it) => (it ? one(it.left) : null);
    const rate = (it) => (it && it.g > 0.005 ? `${one(it.left)}, running at ${it.g.toFixed(2)}` : "not seen");
    const light = p.length;
    return {
      story: story(frame, p),
      figure: [one(stop), `seconds for ${say(light, "length", `${Math.round(light)} light-seconds`)}`],
      key: "All clocks were set together, and read $t$ whenever they are at hand. What differs is when their light arrives.",
      rows: [
        ["Time now, $t$", one(t)],
        ["The ship's speed", say(speed, "speed", `${speed.toFixed(2)} times light`)],
        ["Its clock, seen from the origin", seen.origin ? clock(seen.origin.ship) ?? "not seen" : null],
        ["Its clock, seen from the destination", seen.destination ? clock(seen.destination.ship) ?? "not seen" : null],
        ["The destination's clock, from aboard", seen.ahead ? rate(seen.ahead.destination) : null],
        ["The origin's clock, from aboard", seen.astern ? rate(seen.astern.origin) : null],
      ],
    };
  },
  notes: [
    ["What is computed", "Space inside the bubble and outside it is flat. In the wall between them it flows, and light with it. For each pixel GRKit follows a ray back in time, through the wall as often as it meets it, to whatever sent it: the ship, one of the two worlds, or the sky. It also gives the time at which the light left and how much its frequency has changed. A black disc is where the bubble ran over the light and carried it along, or reddened it to nothing."],
    ["What it was checked against", "A second engine, which knows only the metric and Hamilton's equations, follows the same rays. The clocks and frequencies shown here agree with it to 0.02 seconds and 1%. The graphics card follows them in single precision, for each pixel of the screen. Held against GRKit pixel by pixel, 99% of its rays agree in direction to 0.001 radians and in time to 0.005 seconds."],
    ["Who can steer it", "Nobody aboard. Above the speed of light no signal from the ship reaches the front of the bubble, so the whole trip has to be laid out beforehand, by others. The ship floats freely all the way, and its clock agrees with those at both ends."],
    ["What is invented", "The sky, the balls and their colours. How the colours shift is computed, as if each surface glowed at one temperature. The bubble is 1 light-second in radius inside, with a wall half as thick, and speeds up and slows down in 2 seconds."],
  ],
});

// --- the picture ------------------------------------------------------------------------------------------------------------------
const NAMES = { origin: "From the origin", destination: "From the destination", ahead: "Aboard, ahead", astern: "Aboard, astern" };
/** Where the chart and the windows go. */
function chartOf({ w, h, room }) {
  const small = w < 560;
  const height = Math.min(Math.max(0.3 * (h - room), 84), 190);
  const bottom = h - room - (room ? 30 : 22);
  return { small, box: { left: small ? 18 : 84, right: w - (small ? 12 : 24), top: bottom - height + 20, bottom } };
}
function draw(c, state) {
  const { frame, params, theme, w, keep } = state;
  const views = SHOWN[params.show].filter((view) => frame.seen[view]);
  const { small, box } = chartOf(state);
  const gap = small ? 4 : 8;
  const [top, foot] = [gap, box.top - (small ? 10 : 14)];
  const across = views.length === 4 ? 2 : views.length === 2 && w > 1.3 * (foot - top) ? 2 : 1;
  const down = Math.ceil(views.length / across);
  const [cw, ch] = [(w - gap * (across + 1)) / across, (foot - top - gap * (down - 1)) / down];
  const windows = views.map((view, k) => ({ view, x: gap + (k % across) * (cw + gap), y: top + Math.floor(k / across) * (ch + gap), w: cw, h: ch }));
  const trip = { v: params.v, length: params.length, natario: params.flow === "natario", t: frame.t };
  const card = params.detail === "auto" ? windowsOn(state, windows, trip) : null;
  // Without a card these are GRKit's own pixels. The view asks for them once more when nothing has moved for a moment (kit/mount.js).
  if (card === null && !state.still) frame.more = frame.finer;
  if (card) { // the windows alone: between them and under the chart is the page's own paper
    const [kx, ky] = [card.width / w, card.height / state.h];
    for (const one of windows) c.drawImage(card, one.x * kx, one.y * ky, one.w * kx, one.h * ky, one.x, one.y, one.w, one.h);
  }
  for (const one of windows) window_(c, { ...one, small }, one.view, frame, theme, card ? null : (keep[one.view] ??= {}));
  chart(c, box, frame, params, theme, small);
}
/** One window: its pixels, unless the card has put them there and `keep` is null, and its words. */
function window_(c, { x, y, w, h, small }, view, frame, theme, keep) {
  const seen = frame.seen[view];
  c.save();
  c.beginPath();
  c.rect(x, y, w, h);
  c.clip();
  if (keep) {
    c.fillStyle = "#000000";
    c.fillRect(x, y, w, h);
    // the whole height or the whole width, whichever fills the window
    const size = Math.max(w / seen.w, h / seen.h);
    const [pw, ph] = [seen.w * size, seen.h * size];
    pixels(c, { width: seen.w, height: seen.h, at: [x + (w - pw) / 2, y + (h - ph) / 2, pw, ph], keep, fill: (data) => data.set(seen.pixels) });
  }
  const text = small ? 12 : 14;
  const words = caption(view, frame);
  c.textBaseline = "top";
  c.textAlign = "left";
  c.fillStyle = "rgb(0 0 0 / 0.55)";
  c.fillRect(x, y, w, text + (small ? 6 : 9));
  c.fillStyle = tint(theme, view, true);
  c.font = `600 ${text}px ${SANS}`;
  c.fillText(NAMES[view], x + 6, y + (small ? 3 : 4));
  const title = c.measureText(NAMES[view]).width;
  c.font = `${small ? 11 : 13}px ${SANS}`;
  const under = small || title + c.measureText(words).width + 30 > w; // no room for both on one line
  if (under) {
    c.fillStyle = "rgb(0 0 0 / 0.55)";
    c.fillRect(x, y + h - 17, w, 17);
    c.textBaseline = "alphabetic";
  }
  c.fillStyle = "#e6e4ec";
  if (under) c.fillText(small ? words.replace(" is seen at", ":") : words, x + 6, y + h - 5);
  else {
    c.textAlign = "right";
    c.fillText(words, x + w - 8, y + 5);
  }
  c.restore();
  c.strokeStyle = theme.line;
  c.lineWidth = 1;
  c.strokeRect(x + 0.5, y + 0.5, w - 1, h - 1);
}
/** Blue for the origin, amber for the destination, and the ink for the ship, as everywhere on this page. `night` is on black. */
const tint = (theme, who, night = false) => {
  const [blue, amber] = night ? ["#67c5ed", "#ed9c65"] : theme.apart;
  return { origin: blue, destination: amber }[who] ?? (night ? "#f1eff6" : theme.ink);
};

/** Time across and distance up: the ship's way, the two eyes, and the light that joins each to the ship as it is seen now. */
function chart(c, { left, right, top, bottom }, frame, params, theme, small) {
  const { path, seen, place, end, t: now } = frame;
  const L = params.length;
  const X = (time) => left + (time / end) * (right - left);
  const Y = (x) => bottom - ((x + OFF) / (L + 2 * OFF)) * (bottom - top);
  c.font = `12px ${SANS}`;
  c.textBaseline = "alphabetic";
  const every = end > 45 ? 10 : 5;
  for (let k = 0; k < end; k += every) {
    polyline(c, [[X(k), top], [X(k), bottom]], theme.line, 1);
    c.fillStyle = theme.soft;
    c.textAlign = k ? "center" : "left"; // clear of the names beside the chart
    c.fillText(k ? String(k) : "t = 0", X(k), bottom + 14);
  }
  const eyes = { origin: -OFF, destination: L + OFF };
  c.textAlign = small ? "left" : "right";
  for (const [who, x] of Object.entries(eyes)) {
    polyline(c, [[left, Y(x)], [right, Y(x)]], tint(theme, who), 1.5);
    c.fillStyle = tint(theme, who);
    if (small) c.fillText(who, left + 4, Y(x) + (who === "origin" ? -5 : 13));
    else c.fillText(who, left - 8, Y(x) + 4);
  }
  const n = path.place.length;
  const line = Array.from(path.place, (x, i) => [X(path.from + ((path.to - path.from) * i) / (n - 1)), Y(x)]);
  polyline(c, line, theme.rule, 1.5);
  const past = line.filter(([x]) => x <= X(now));
  if (past.length > 1) polyline(c, past, theme.strong, 2.5);
  if (!small) {
    c.fillStyle = theme.ink;
    c.fillText("ship", left - 8, Y(0) + 4);
  }
  for (const [who, x] of Object.entries(eyes)) {
    const ship = seen[who]?.ship;
    if (!ship) continue;
    const lefts = ship.last - ship.first > 3 ? [ship.first, ship.last] : [ship.left];
    for (const from of lefts) {
      const at = from <= 0 ? 0 : from >= frame.stop ? L : path.place[Math.round(((from - path.from) / (path.to - path.from)) * (n - 1))];
      const a = Math.max(from, 0);
      const s = (a - from) / (now - from || 1);
      const p = [X(a), Y(at + (x - at) * s)];
      polyline(c, [p, [X(now), Y(x)]], tint(theme, who), 1.75);
      if (from >= 0) disc(c, ...p, 3.5, tint(theme, who));
    }
  }
  polyline(c, [[X(now), top - 5], [X(now), bottom + 3]], theme.strong, 1.5);
  disc(c, X(now), top - 5, 5, theme.strong);
  for (const x of [...Object.values(eyes), place]) disc(c, X(now), Y(x), 3.5, theme.strong);
}
