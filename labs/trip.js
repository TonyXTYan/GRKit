// One trip by warp bubble, seen by everyone. Every pixel and every clock is GRKit's: crates/grkit-web/src/trip.rs, and the crate grkit-exotic behind it.

import { STORY, choice, define, range } from "./kit/define.js";
import { SANS, pixels, polyline, themes } from "./kit/draw.js";
import * as gr from "./kit/gr.js";
import { canvas } from "./kit/pictures.js";
import { key, lit } from "./kit/shift.js";
import { hasCard } from "./parts/card.js";
import { FRAMES, OFF, SIDES, chart, chartOf, flashes, hand, radar } from "./parts/trip-chart.js";
import { windowsOn } from "./parts/trip-view.js";
import { SECONDS } from "./parts/units.js";

await gr.load();

const RAMP = 2; // how long the ship takes to reach its speed
/** Pixels of a window where GRKit draws it itself, from the coarsest up. With a graphics card they only tell what is seen, and when it left. */
const SIZES = [[80, 45], [112, 63], [160, 90], [224, 126], [320, 180], [448, 252], [640, 360]];
const USUAL = 3;
const TOLD = 1;
const LONGEST = 1500; // milliseconds that a finer picture may take once nothing moves
const LEVELS = { coarse: 1, usual: USUAL, fine: 4, finest: 6 };
const SHOWN = { all: ["origin", "destination", "ahead", "astern"], origin: ["origin"], destination: ["destination"], aboard: ["ahead", "astern"], chart: [] };
const TOLD_TOO = ["origin", "destination"]; // what is looked at for the chart's sake where no window shows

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
    this.pings = flashes(p.v, p.length, this.path.stop, this.end);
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
    const shown = [...SHOWN[p.show], ...SIDES[p.side]];
    const bare = !shown.length; // no window to draw for
    const level = (this.last = bare ? TOLD : !own ? LEVELS[p.detail] : again ? finer(this.last) : hasCard() ? TOLD : this.level);
    const [w, h] = SIZES[level];
    const from = performance.now();
    const seen = {};
    const natario = p.flow === "natario";
    const look = (view, w, h) => (seen[view] = gr.look({ v: p.v, length: p.length, natario, view, wide: p.fov, t, w, h, shift: p.doppler, grid: p.grid }));
    for (const view of shown) SIDES.both.includes(view) ? look(view, 2 * w, Math.round(0.4 * w)) : look(view, w, h);
    if (p.show === "chart") for (const view of TOLD_TOO) look(view, ...SIZES[TOLD]);
    const around = seen.ahead ? gr.around({ v: p.v, length: p.length, natario, t }) : null;
    const took = performance.now() - from;
    // as fine as this device can do thirty times a second or so
    if (own && !bare && !again && !hasCard()) this.level = Math.min(Math.max(level + (took > 60 ? -1 : took < 16 ? 1 : 0), 0), top - 1);
    // and whether the next step, for one that stands still, will not take too long
    const next = SIZES[finer(level)];
    const more = own && !bare && level < top && (took * next[0] * next[1]) / (w * h) < LONGEST;
    const u = Math.min(Math.max((t - path.from) / (path.to - path.from), 0), 1) * (path.place.length - 1);
    const i = Math.min(Math.floor(u), path.place.length - 2);
    const now = (list) => list[i] + (list[i + 1] - list[i]) * (u - i);
    return { t, seen, finer: more, end: this.end, place: now(path.place), speed: now(path.speed), stop: path.stop, path, around, pings: this.pings, radar: p.frame === "ship" && p.floor === "radar" ? (this.radar ??= radar(p.v, p.length, this.end)) : null };
  }
}

/** From straight ahead or straight behind: the frequency of the light against what it left with, or null where none comes. */
const axis = (around, astern) => {
  const g = around?.g[astern ? around.g.length - 1 : 0];
  return g >= 1e-3 ? g : null;
};
const times = (g) => `×${g >= 0.1 ? g.toFixed(2) : g.toFixed(3)}`;
const one = (v) => v.toFixed(1).replace("-", "−");
/** What a window is showing, in a few words. */
function caption(view, { t, seen, stop, speed }) {
  const { ship, origin, destination } = seen[view];
  if (view === "now") return "the light that passes the way at this moment";
  if (view === "side") {
    if (!ship) return "the ship is not in sight";
    if (ship.first < 0 && ship.last - ship.first > 3) return "seen waiting, and under way as well";
    if (ship.left <= 0) return "the ship is seen waiting";
    return ship.left > stop ? "the ship is seen there" : `the ship's clock is seen at ${one(ship.left)}`;
  }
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
  const aside = p.show === "chart" && p.frame === "ends" ? seen.side : null;
  if (aside && t >= 0.5 && aside.ship) {
    const { first, last, left } = aside.ship;
    if (first < 0 && last - first > 3) return "From the side there are two ships now: one still waits, and the other is already out on the path. Light from the stretch between them never gets here.";
    if (left <= 0) return `${t < stop ? "The ship is on its way" : "The ship is there"}, and the eye at the side still sees it waiting.`;
    if (left < stop) return fast ? "The eye at the side sees the ship on its way now, long after it. The dark place that ran back from it is the bubble too, and nothing aboard can be seen there." : "The eye at the side sees the ship on its way, blue as it comes nearer and then red.";
  }
  if (p.frame === "ship" && t >= 0.5 && t < stop && p.pings === "ends") {
    return fast
      ? "On the way the ship meets the destination's flashes faster than they were sent. Once it outruns light, those from the origin can't catch up with it until the bubble slows down."
      : "On the way the ship meets the destination's flashes faster than they were sent, and the origin's slower.";
  }
  if (p.frame === "ship" && t >= 0.5 && t < stop && p.pings !== "none") {
    return fast
      ? "Faster than light, no ping sent on the way comes back to the ship. Those sent ahead stand still in the bubble's front wall, and the echoes of those sent back can't catch up. Both have to wait until the bubble slows down."
      : "Slower than light, the pings that it sends run on ahead of it, and echoes from behind do catch up with it, though late.";
  }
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
  thumb: { from: 0, to: 19.5, seconds: 9, params: { v: 2, length: 16, grid: "on", detail: "fine", show: "origin", side: "none", fov: 60 } },
  backends: ["js"],
  shape: "tall",
  heavy: true,
  limit: 1000,
  // What a link means that doesn't say these: until January 2027 the lab started so, and links left that out. Every link says them now, so they can't change again
  unsaid: { v: 2, length: 16, flow: "alcubierre" },
  // `look` only where frame() doesn't go by it: the simulation isn't told of a change in those
  params: {
    v: range("Top speed", [0.5, 4, 0.1], 1.2, { of: "speed", text: (v) => `${v.toFixed(1)} times light` }),
    length: range("Distance", [10, 30, 1], 20, { limits: (p) => [Math.max(10, Math.ceil(2 * p.v + 3)), 30], of: "length", text: (v) => `${Math.round(v)} light-seconds` }),
    show: choice("Windows", [["all", "All four"], ["origin", "Origin"], ["destination", "Destination"], ["aboard", "Aboard"], ["chart", "None, the chart alone"]], "all"),
    side: choice("The whole way, from the side", [["none", "Hidden"], ["now", "As it is now"], ["seen", "As it is seen there"], ["both", "Both"]], "now"),
    fov: range("Field of view, in every window", [25, 150, 1], 90, { text: (v) => `${Math.round(v)}°`, when: (p) => p.show !== "chart" }),
    doppler: choice("Doppler shift", [["hue", "In colour"], ["seen", "In colour and brightness"], ["map", "As a colour scale"], ["off", "Left out"]], "hue", { when: (p) => p.show !== "chart" || p.side !== "none" }),
    grid: choice("Grid on the sky", [["on", "Every 15°"], ["fine", "Every 5°"], ["off", "Hidden"]], "fine", { when: (p) => p.show !== "chart" || p.side !== "none" }),
    rings: choice("Rings round the way, aboard", [["on", "Shown"], ["off", "Hidden"]], "on", { look: true, when: (p) => ["all", "aboard"].includes(p.show) }),
    frame: choice("The chart is in", FRAMES, "ends"),
    floor: choice("The ship's frame is made of", [["space", "Its own space"], ["radar", "Its radar"]], "space", { when: (p) => p.frame === "ship" }),
    pings: choice("Light pings in the chart, from", [["ship", "The ship"], ["ends", "Both ends"], ["both", "All three"], ["none", "Nobody"]], "ends", { look: true }),
    detail: choice("Who draws the windows", [["auto", "Graphics card"], ["coarse", "GRKit, coarse"], ["usual", "GRKit, usual"], ["fine", "GRKit, fine"], ["finest", "GRKit, finest"]], "auto", {
      advanced: true, note: "Every pixel is a ray of light followed back through the bubble. The graphics card does that in single precision, for each pixel of the screen. GRKit does it in double precision and with fewer pixels, and also where there is no card to use.",
    }),
    flow: choice("The bubble", [["alcubierre", "Alcubierre's"], ["natario", "Natário's"]], "alcubierre", {
      advanced: true, note: "Two ways for space to flow round the ship. Alcubierre's squeezes it ahead and stretches it behind. Natário's does neither.",
    }),
  },
  presets: {
    "Just faster than light": { v: 1.2, length: 20 },
    "Twice as fast as light": { v: 2, length: 16 },
    "Slower than light": { v: 0.8, length: 16 },
    "Four times": { v: 4, length: 24 },
    "The whole way, from the side": { v: 4, length: 24, show: "chart", side: "both", frame: "ends" },
    "Pings in the ship's frame": { v: 2, length: 16, show: "chart", side: "none", frame: "ship", floor: "space", pings: "ship" },
  },
  units: SECONDS,
  clock: { unit: "s", pace: (p, run) => run.pace, step: 0.25, rest: 2 },
  scrub: { step: 0.05, label: "Time", text: (t) => `t = ${one(t)}` },
  still: (p) => p.length / p.v + RAMP + 4.4,
  simulate: (p) => new Trip(p),
  readings: ({ t, place, speed, stop, seen, around }) => ({
    t, place, speed, stop, ...(around && { ahead_g: axis(around), astern_g: axis(around, true) }),
    ...Object.fromEntries(Object.entries(seen).flatMap(([view, s]) => ["ship", "origin", "destination"].filter((k) => s[k]).flatMap((k) => [[`${view}_${k}`, s[k].left], [`${view}_${k}_g`, s[k].g]]))),
  }),
  pictures: {
    stage: asking(canvas(draw, {
      numbers: true,
      label: "The whole way from the side, with the ship between the origin and the destination, then four windows on the trip, from the origin, from the destination, and ahead and astern from the ship, over a chart of time and distance. Two names over the chart pick whose frame it is in, and so does the key F.",
      hand,
      hint: "Drag along the chart to pick a time.", fits: true,
    })),
  },
  words: [
    STORY,
    "Drag along the chart to go to any moment. Each window shows what one witness sees then, and each ball turns once in 12 seconds, so that its clock can be read from afar. The ship has a gold nose and its fins astern. The strip on top has the whole way from the side, by the light that passes it at that moment, and a mark over it says where the ship is.",
    "Aboard, each ring is a circle of stars. On it stand its angle from the line of flight and how much the frequency of its light has changed. The dotted ring is where it would be without the bubble. Ahead, with Alcubierre's bubble, they hardly differ: this ship isn't moving through the space around it, so it doesn't crowd the stars ahead as a fast ship would.",
    "It is a toy and not a plan. The bubble's shape is written down first, and the matter that it would need is worked out from it. That matter has negative energy, and nobody knows of any.",
  ],
  tell(frame, p, say) {
    const { t, seen, stop, speed } = frame;
    const clock = (it) => (it ? one(it.left) : null);
    const { around } = frame;
    const from = (astern) => (around ? (axis(around, astern) ? `${times(axis(around, astern))} its frequency` : "none arrives") : null);
    const aside = around && around.from[45] === around.from[45] ? `${Math.round((around.from[45] * 180) / Math.PI)}°` : null;
    const sentBack = (list) => [list.filter((it) => it.sent <= t).length, list.filter((it) => it.back <= t).length];
    const counts = ["ahead", "back"].map((k) => sentBack(frame.pings[k]));
    const flashed = (k) => frame.pings[k].filter((it) => it.met >= 0 && it.met <= t).length;
    const pinging = ["ship", "both"].includes(p.pings) && t >= 0;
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
        ["Its clock, seen from the side", seen.side ? clock(seen.side.ship) ?? "not seen" : null],
        ["The destination's clock, from aboard", seen.ahead ? rate(seen.ahead.destination) : null],
        ["The origin's clock, from aboard", seen.astern ? rate(seen.astern.origin) : null],
        ["Light from straight ahead, aboard", from(false)],
        ["Light from straight behind, aboard", from(true)],
        ["What is seen 45° off the way ahead is at", aside],
        ["Flashes met since the start, from the destination", ["ends", "both"].includes(p.pings) && t >= 0 ? String(flashed("destination")) : null],
        ["Flashes met since the start, from the origin", ["ends", "both"].includes(p.pings) && t >= 0 ? String(flashed("origin")) : null],
        ["Pings sent ahead since the start, and back", pinging ? counts[0].join(", ") : null],
        ["Pings sent astern since the start, and back", pinging ? counts[1].join(", ") : null],
      ],
    };
  },
  notes: [
    ["What is computed", "Space inside the bubble and outside it is flat. In the wall between them it flows, and light with it. For each pixel GRKit follows a ray back in time, through the wall as often as it meets it, to whatever sent it: the ship, one of the two worlds, or the sky. It also gives the time at which the light left and how much its frequency has changed. A black disc is where the bubble ran over the light and carried it along, or reddened it to nothing."],
    ["From the side", "Two eyes beside the middle of the way have all of it in view. \"As it is now\" takes off the time that light needs to get there: in each direction it has the light that passes the way at this moment, bent by the bubble like all the rest. So the ship's clock in it is right to a third of a second. Its picture runs ahead of its place, by about as far as the bubble goes in a second, because the bubble carries the light along before it lets it go. \"As it is seen there\" leaves the delay in. Above the speed of light the ship's light gets out of the bubble only at more than an angle $\\theta$ from the way ahead, with $\\cos\\theta=1/v$. So the eye, which looks 90° wide, sees the ship wait, and then come up somewhere out on the path, blue at first. From there the ship goes on, and an empty dark bubble runs back to the origin. The first eye stands farther off for a faster ship, so that this doesn't happen to it."],
    ["The ship", "Its nose is gold and points the way it goes, dark arrowheads on its side point there too, and its drive, four fins and a ring of lamps are astern. Each ray meets this shape itself, in flat space, so the bubble bends and stretches it in the windows as it does the sky, and light from its nose left a little later than light from its tail that arrives with it. From aboard it is left out: the eye is in its middle, and its hull is see-through from there."],
    ["Doppler shift", "Inside the bubble light from straight ahead has $1+v$ times the frequency that it left with, and from straight behind $1-v$ times, or none comes if $v\\ge1$. \"In colour\" gives each thing the hue that its own glow would have, and keeps it as bright as at rest. What has gone into the infrared is black. An eye would see the brightness change too, by a factor of hundreds, so most of the trip would be too dark or too bright to make out. \"As a colour scale\" says how large the shift is, and \"Left out\" shows what nobody would see."],
    ["The angles aboard", "The field of view is the camera's, and is the same in every window. It is measured from side to side of a window 16 wide and 9 high, and a narrower window shows less of it. What changes on the trip is which part of the sky falls into it. An ordinary ship at $0.8\\,c$ sees at 45° from its way what lies at 102°, because it moves through the space around it. This one is at rest in the space around it. Only the wall turns the light, and Alcubierre's pushes it almost along its own way ahead: at 45° is what lies at 45.4°. Astern it turns it by up to some 30°, and Natário's wall turns it ahead too, the other way round from an ordinary ship: at 45° is what lies at 29.5° for $v=2$."],
    ["The ship's frame", "The ship floats in flat space that goes along with it, so its clock agrees with those at the ends, and its own space puts a place at $X=x-x_s(t)$. Along the axis light goes there at $\\mathrm{d}X/\\mathrm{d}t=\\pm1-v\\,(1-f)$, with $f$ from 1 inside the bubble to 0 outside. For $v>1$ light sent ahead stands still where $f=1-1/v$, and is let go when the bubble slows down. Mirrors at the two eyes' distance send the ship's pings back. Flashes that the destination sends meet the ship $1+v$ times as often as they left. By radar an event is half way between a ping and its echo. Light is straight there, but the ends are where nobody could say until the trip is over, and their clocks, written along their lines, seem to stop and to race."],
    ["What it was checked against", "A second engine, which knows only the metric and Hamilton's equations, follows the same rays. The clocks and frequencies shown here agree with it to 0.02 seconds and 1%. The graphics card follows them in single precision, for each pixel of the screen. Held against GRKit pixel by pixel, 99% of its rays agree in direction to 0.001 radians and in time to 0.01 seconds. The flashes in the chart, followed forwards, arrive when the rays followed back say that they left."],
    ["Who can steer it", "Nobody aboard. Above the speed of light no signal from the ship reaches the front of the bubble, so the whole trip has to be laid out beforehand, by others. The ship floats freely all the way, and its clock agrees with those at both ends."],
    ["What is invented", "The sky, the balls, the ship and their colours. How the colours shift is computed, as if each surface glowed at one temperature. The bubble is 1 light-second in radius inside, with a wall half as thick, and speeds up and slows down in 2 seconds. The ship is 1.7 light-seconds long, to be seen at all."],
  ],
});

// --- the picture ------------------------------------------------------------------------------------------------------------------
const NAMES = { origin: "From the origin", destination: "From the destination", ahead: "Aboard, ahead", astern: "Aboard, astern", now: "From the side, now", side: "From the side, as seen" };
function draw(c, state) {
  const { frame, params, theme, w, keep } = state;
  const views = SHOWN[params.show].filter((view) => frame.seen[view]);
  const sides = SIDES[params.side].filter((view) => frame.seen[view]);
  if (!views.length && !sides.length) return chart(c, state, tint);
  const { small, foot, gap, strip, strips } = chartOf(state);
  const top = gap + strips;
  const across = views.length === 4 ? 2 : views.length === 2 && w > 1.3 * (foot - top) ? 2 : 1;
  const down = Math.ceil(views.length / across);
  const [cw, ch] = [(w - gap * (across + 1)) / across, (foot - top - gap * (down - 1)) / down];
  const windows = views.map((view, k) => ({ view, x: gap + (k % across) * (cw + gap), y: top + Math.floor(k / across) * (ch + gap), w: cw, h: ch }));
  windows.unshift(...sides.map((view, k) => ({ view, x: gap, y: gap + k * (strip + gap), w: w - 2 * gap, h: strip })));
  const trip = { v: params.v, length: params.length, natario: params.flow === "natario", t: frame.t, wide: params.fov, shift: params.doppler, grid: params.grid };
  const card = params.detail === "auto" ? windowsOn(state, windows, trip) : null;
  // Without a card these are GRKit's own pixels. The view asks for them once more when nothing has moved for a moment (kit/mount.js).
  if (card === null && !state.still) frame.more = frame.finer;
  if (card) { // the windows alone: between them and under the chart is the page's own paper
    const [kx, ky] = [card.width / w, card.height / state.h];
    for (const one of windows) c.drawImage(card, one.x * kx, one.y * ky, one.w * kx, one.h * ky, one.x, one.y, one.w, one.h);
  }
  for (const one of windows) window_(c, { ...one, small }, one.view, frame, params, theme, card ? null : (keep[one.view] ??= {}));
  chart(c, state, tint);
}
/** One window: its pixels, unless the card has put them there and `keep` is null, and its words. */
function window_(c, { x, y, w, h, small }, view, frame, params, theme, keep) {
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
  if (params.rings === "on" && frame.around && (view === "ahead" || view === "astern")) rings(c, { x, y, w, h, small }, view === "astern", frame.around, params.fov);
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
  if (view === "now") ruler(c, { x, y: y + text + (small ? 6 : 9), w, small }, frame, params);
  marked(c, { x, y: y + h - (under ? 17 : 0), w, small }, params.doppler);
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

/** A ruler along the way for the picture of one moment from the side, in light-seconds from the origin, and a mark where the ship is then. It hangs under the window's title, whose lower edge is at `y`. */
function ruler(c, { x, y, w, small }, { place }, { v, length }) {
  const { eye, wide } = gr.scene({ v, length, view: "now" });
  const unit = w / (-2 * eye[1] * wide); // points for a light-second
  const X = (at) => x + w / 2 + (at - eye[0]) * unit;
  c.font = `${small ? 10 : 11}px ${SANS}`;
  c.textBaseline = "top";
  c.textAlign = "center";
  for (let k = 0; k <= length; k++) {
    const five = k % 5 === 0;
    polyline(c, [[X(k), y], [X(k), y + (five ? 6 : 3)]], "rgb(255 255 255 / 0.5)", 1);
    c.fillStyle = "#b9b5c6";
    if (five && Math.abs(k - place) * unit > 12) c.fillText(k === 5 && !small && Math.abs(k - place) * unit > 50 ? "5 light-seconds" : String(k), X(k), y + 8);
  }
  c.beginPath();
  for (const [dx, dy] of [[0, 11], [-5, 1], [5, 1]]) c.lineTo(X(place) + dx, y + dy);
  c.closePath();
  c.fillStyle = "#f1eff6";
  c.fill();
}
/** What is done with the shift, in the corner of a window whose bottom is at `y`, where it is not what an eye would see. */
function marked(c, { x, y, w, small }, doppler) {
  if (doppler === "seen") return;
  const words = { hue: small ? "colour only" : "colour only, as bright as at rest", map: small ? "scale" : "a scale, not what is seen", off: small ? "no Doppler" : "Doppler left out: not what is seen" }[doppler];
  c.font = `${small ? 10 : 11}px ${SANS}`;
  c.textBaseline = "alphabetic";
  c.textAlign = "left";
  const scale = doppler === "map" && !small;
  const wide = c.measureText(words).width;
  c.fillStyle = "rgb(0 0 0 / 0.5)";
  c.fillRect(x, y - 15, wide + 12, 15);
  c.fillStyle = doppler === "off" ? "#ed9c65" : "#b9b5c6";
  c.fillText(words, x + 6, y - 4);
  if (!scale) return;
  c.fillStyle = "rgb(0 0 0 / 0.5)";
  c.fillRect(x + w - 112, y - 30, 112, 30);
  key(c, themes.dark, [x + w - 104, y - 25, 96], 6);
}
/**
 * Circles of the sky round the way ahead, or round the way back, where the bent light brings them in the window of an eye that looks along it. Each has its own angle and the change of frequency
 * written on it, and its colour is that of the scale for it. Dotted is where it would be with no bubble. Only those are drawn that fit in whole between the window's words. They are marks and no light, so what reddening has taken away leaves them.
 */
function rings(c, { x, y, w, h, small }, astern, { from, g }, fov) {
  const n = from.length;
  const [cx, cy] = [x + w / 2, y + h / 2];
  const unit = (8 * Math.max(w / 16, h / 9)) / Math.tan((fov * Math.PI) / 360); // points for a tangent of 1
  const [sky, rate] = [(k) => (astern ? Math.PI - from[n - 1 - k] : from[k]), (k) => g[astern ? n - 1 - k : k]];
  const widest = Math.min(w / 2, h / 2 - (small ? 18 : 23)) - 3;
  const room = (Math.atan(widest / unit) * 180) / Math.PI; // degrees
  const step = [20, 15, 10, 5, 2].find((it) => room / it >= 2) ?? 1;
  c.font = `${small ? 10 : 12}px ${SANS}`;
  c.textBaseline = "middle";
  const word = (words, px, py, style, align = "left") => {
    c.textAlign = align;
    const wide = c.measureText(words).width;
    c.fillStyle = "rgb(0 0 0 / 0.5)";
    c.fillRect(px - 3 - (align === "right" ? wide : align === "center" ? wide / 2 : 0), py - 8, wide + 6, 16);
    c.fillStyle = style;
    c.fillText(words, px, py);
  };
  const colour = (d) => lit(d, 0.82);
  const placed = [];
  for (let angle = step; angle < 180; angle += step) {
    const a = (angle * Math.PI) / 180;
    if (a < 1.5 && unit * Math.tan(a) <= widest) circle(c, cx, cy, unit * Math.tan(a), "rgb(255 255 255 / 0.45)", 1, [1, 4]);
    // the outermost place where that circle shows
    for (let k = Math.min(Math.round((85 * (n - 1)) / 180), n - 2); k >= 0; k--) {
      const [p, q] = [sky(k) - a, sky(k + 1) - a];
      if (!(p * q <= 0) || p === q) continue;
      const s = p / (p - q);
      const r = unit * Math.tan(((k + s) * Math.PI) / (n - 1));
      if (r > widest || r < 4) break;
      const d = Math.exp(Math.log(rate(k)) * (1 - s) + Math.log(rate(k + 1)) * s);
      circle(c, cx, cy, r, colour(d), 1.5);
      const side = angle % (2 * step) ? 1 : -1; // by turns above and below the middle, clear of the next ring's
      const at = cx + r * Math.cos(0.45);
      const words = small ? `${angle}°` : d >= 1e-3 ? `${angle}° ${times(d)}` : `${angle}°, dark`;
      if (at + c.measureText(words).width < x + w - 4 && placed.every((o) => o.side !== side || Math.abs(o.at - at) > c.measureText(words).width + 8)) {
        word(words, at + 5, cy - side * r * Math.sin(0.45), colour(d));
        placed.push({ at, side });
      }
      break;
    }
  }
  const middle = rate(0) >= 1e-3 ? rate(0) : null;
  polyline(c, [[cx - 5, cy], [cx + 5, cy]], middle ? colour(middle) : "#b9b5c6", 1.5);
  polyline(c, [[cx, cy - 5], [cx, cy + 5]], middle ? colour(middle) : "#b9b5c6", 1.5);
  word(middle ? times(middle) : "no light", cx, cy + 16, middle ? colour(middle) : "#b9b5c6", "center");
}
function circle(c, x, y, r, style, width, dash = []) {
  c.beginPath();
  c.arc(x, y, r, 0, 2 * Math.PI);
  c.setLineDash(dash);
  c.strokeStyle = style;
  c.lineWidth = width;
  c.stroke();
  c.setLineDash([]);
}
