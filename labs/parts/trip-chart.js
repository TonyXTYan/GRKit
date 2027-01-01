// The chart under the windows of the warp trip: time across and the axis of the flight up, in the frame of the two ends or in the ship's. Every place in it and every
// flash of light comes from GRKit (gr.trip, gr.pings and gr.echoes).
//
// In the ship's frame a place is X = x − x_s(t). Space inside the bubble is flat and floats with the ship, so the ship's clock reads the same t as those at the ends, and X is what a ruler
// aboard would measure. Going from one frame to the other only slides each moment of the picture up or down. "By radar" puts an event half way between a ping and its echo instead, with half
// the time between them as the distance.

import { SANS, disc, polyline } from "../kit/draw.js";
import { gentle } from "../kit/gentle.js";
import * as gr from "../kit/gr.js";
import { calm } from "../kit/style.js";

export const OFF = 5; // how far beyond the ends the two eyes stand, and the mirrors
export const FRAMES = [["ends", "The ends' frame"], ["ship", "The ship's frame"]];

/** The flashes that a chart up to `end` shows: one every `every`, of the ship both ways from the start on, and of the two ends, from as long before it as their light is under way. */
export function flashes(v, length, stop, end) {
  const every = stop < 9 ? 1 : 2;
  const list = (who, before) => {
    const n = Math.ceil(before / every);
    return gr.pings({ v, length, who, from: -n * every, every, n: n + Math.floor(end / every) + 1, until: end });
  };
  return { every, back: list("back", 0), ahead: list("ahead", 0), origin: list("origin", OFF), destination: list("destination", length + OFF) };
}
/** Where the ship's radar puts the two ends: for pings that are sent all along, when the echo comes back, and when on the end's own clock it was there. */
export function radar(v, length, end) {
  const n = 700;
  const from = -2 * (length + OFF) - 2;
  const every = (end - from) / (n - 1);
  const one = (who) => gr.echoes({ v, length, who, from, every, n, until: 1e4 });
  const ends = { origin: one("back"), destination: one("ahead") };
  return { from, every, n, ends }; // numbers alone, as it may come from a worker
}
/** One of a radar's lists for a ping that is sent at `u`, between those that it has. */
export function between({ from, every, n }, list, u) {
  const s = Math.min(Math.max((u - from) / every, 0), n - 1.000001);
  return list[Math.floor(s)] + (s % 1) * (list[Math.floor(s) + 1] - list[Math.floor(s)]);
}

/** The views from the side that are on: each a strip over the whole width, five times as wide as high or flatter. */
export const SIDES = { none: [], plan: ["plan"], seen: ["side"], both: ["plan", "side"] };
/** Where the chart goes in a picture, and the names over it to pick a frame from. `alone` for one without windows. */
export function chartOf({ w, h, room, params }) {
  const small = w < 560;
  const alone = params.show === "chart";
  const bottom = h - room - (room ? 30 : 22);
  const gap = small ? 4 : 8;
  const count = SIDES[params.side].length;
  const strip = count && Math.min((w - 2 * gap) / 5, (alone ? (count > 1 ? 0.27 : 0.45) : count > 1 ? 0.15 : 0.19) * (h - room));
  const strips = count * (strip + gap); // all of them, from the top
  const height = alone ? bottom - 8 - strips : Math.min(Math.max(0.36 * (h - room - strips), 104), 236);
  const top = bottom - height + 30;
  const left = small ? 18 : 84;
  const wide = small ? 104 : 124;
  return { small, alone, gap, strip, strips, foot: top - 30, box: { left, right: w - (small ? 12 : 24), top, bottom }, pick: { x: left + wide, y: top - 15, wide, size: small ? 11 : 12 } };
}
/** The two names to pick from, side by side, and a bar under them that goes along with `ride`. As SRKit's twins have it. */
function selector(c, theme, { x, y, wide, size }, ride, near) {
  const [x0, half] = [x - wide, size - 1];
  c.fillStyle = theme.veil(0.07);
  c.fillRect(x0, y - half, 2 * wide, 2 * half);
  c.fillStyle = theme.veil(0.1);
  c.fillRect(x0 + ride * wide, y - half, wide, 2 * half);
  polyline(c, [[x0 + ride * wide, y + half], [x0 + (ride + 1) * wide, y + half]], theme.strong, 2);
  c.font = `${size}px ${SANS}`;
  c.textBaseline = "middle";
  c.textAlign = "center";
  FRAMES.forEach(([, name], i) => {
    c.fillStyle = Math.round(ride) === i || near === i ? theme.ink : theme.soft;
    c.fillText(name, x0 + (i + 0.5) * wide, y);
  });
  c.textBaseline = "alphabetic";
}
const picked = ({ x, y, touch }, state) => {
  const { x: middle, y: at, wide, size } = chartOf(state).pick;
  return Math.abs(y - at) > size + (touch ? 8 : 3) || Math.abs(x - middle) > wide ? null : x < middle ? 0 : 1;
};
const inChart = ({ x, y }, state) => {
  const { box: { left, right, top, bottom } } = chartOf(state);
  return y > top - 2 && y < bottom + 18 && x > left - 24 && x < right + 16;
};
/** What a hand does on the picture: along the chart it picks the time, and on a name over it that one's frame, which the key F does too. The windows are for looking. */
export const hand = gentle({
  cursor: "ew-resize",
  over(p, state) {
    const now = picked(p, state);
    if (now === (state.keep.near ?? null)) return false;
    state.keep.near = now;
  },
  leave(p, state) { state.keep.near = null; },
  down(p, state, view) {
    const now = picked(p, state);
    if (now !== null) return void view.set({ frame: FRAMES[now][0] });
    if (!inChart(p, state)) return false;
    state.keep.drag = true;
    view.hold(true);
    this.move(p, state, view);
  },
  move(p, state, view) {
    if (!state.keep.drag) return;
    const { left, right } = chartOf(state).box;
    view.seek(Math.min(Math.max((p.x - left) / (right - left), 0), 1) * state.frame.end);
  },
  up(p, state, view) {
    if (state.keep.drag) view.hold(false);
    state.keep.drag = false;
  },
  cancel(p, state, view) { this.up(p, state, view); },
  key(name, state, view) {
    if (name !== "f" && name !== "F") return false;
    view.set({ frame: state.params.frame === "ship" ? "ends" : "ship" });
  },
}, { takes: (p, state) => picked(p, state) !== null || inChart(p, state) });
const ease = (s) => s * s * (3 - 2 * s);
/** How far the chart has gone from the ends' frame, 0, to the ship's, 1. It glides in 0.9 seconds, or is there at once for somebody who wants less motion. */
export function rideOf({ params, keep, still, again }) {
  const goal = params.frame === "ship" ? 1 : 0;
  if (still || !again) return goal;
  const now = performance.now() / 1000;
  const on = (keep.ride ??= { at: goal, from: goal, goal, since: -Infinity });
  if (goal !== on.goal) Object.assign(on, { from: on.at, goal, since: calm() ? -Infinity : now });
  const s = Math.min((now - on.since) / 0.9, 1);
  on.at = s === 1 ? goal : on.from + (goal - on.from) * ease(s);
  if (s < 1) again();
  return on.at;
}

/**
 * Time across and the axis up: the two ends, the ship, the bubble's wall, flashes of light with their echoes, and the light that joins each eye to the ship as it is seen now.
 * `tint(theme, who)` is the colour of each.
 */
export function chart(c, state, tint) {
  const { frame, params, theme, keep } = state;
  const { small, box: { left, right, top, bottom }, pick } = chartOf(state);
  const { path, seen, end, t: now, stop, pings, radar: echo } = frame;
  const L = params.length;
  const ride = rideOf(state);
  const byRadar = Boolean(echo) && ride === 1;
  const at = (list, t) => {
    const u = Math.min(Math.max((t - path.from) / (path.to - path.from), 0), 1) * (path.place.length - 1);
    const i = Math.min(Math.floor(u), path.place.length - 2);
    return list[i] + (list[i + 1] - list[i]) * (u - i);
  };
  const ship = (t) => at(path.place, t);
  const [low, high] = [-OFF - ride * L, L + OFF];
  const X = (time) => left + (time / end) * (right - left);
  const Y = (up) => bottom - ((up - low) / (high - low)) * (bottom - top);
  const spot = (t, x) => [X(t), Y(x - ride * ship(t))];
  /** A way through time and place, straight for the ends. In the ship's frame it bends while the ship changes speed. */
  const way = (points) => {
    const out = [];
    points.forEach(([t, x], i) => {
      if (i && ride > 0) {
        const [t0, x0] = points[i - 1];
        const [a, b] = [Math.max(t0, 0), Math.min(t, stop)];
        for (let s = a + 0.2; s < b; s += 0.2) out.push(spot(s, x0 + ((s - t0) / (t - t0)) * (x - x0)));
      }
      out.push(spot(t, x));
    });
    return out;
  };
  const pairs = (flat) => Array.from({ length: flat.length / 2 }, (_, i) => [flat[2 * i], flat[2 * i + 1]]);

  selector(c, theme, pick, ride, state.hands ? keep.near ?? null : null);
  c.font = `12px ${SANS}`;
  const told = { ship: "pings from the ship and their echoes", ends: "flashes from both ends", both: "pings from the ship, their echoes, and flashes from both ends" }[params.pings];
  const words = told && `${told}, every ${pings.every === 1 ? "second" : `${pings.every} seconds`}`;
  if (words && pick.x + pick.wide + c.measureText(words).width + 20 < right) {
    c.textAlign = "right";
    c.fillStyle = theme.soft;
    c.fillText(words, right, pick.y + 4);
  }
  c.textBaseline = "alphabetic";
  for (let k = 0; k <= end; k += 5) {
    polyline(c, [[X(k), top], [X(k), bottom]], theme.line, 1);
    c.fillStyle = theme.soft;
    c.textAlign = k ? "center" : "left"; // clear of the names beside the chart
    c.fillText(k ? String(k) : "t = 0", X(k), bottom + 14);
  }
  c.save();
  c.beginPath();
  c.rect(left, top - 1, right - left, bottom - top + 2);
  c.clip();

  // the bubble: its inside, and its wall
  const steps = Array.from({ length: 61 }, (_, i) => (stop * i) / 60);
  const band = (a, b) => {
    c.beginPath();
    const edge = (off) => steps.map((t) => (byRadar ? [X(t), Y(off)] : spot(t, ship(t) + off)));
    [...edge(a), ...edge(b).reverse()].forEach(([px, py], i) => c[i ? "lineTo" : "moveTo"](px, py));
    c.closePath();
    c.fillStyle = theme.veil(theme.light ? 0.07 : 0.1);
    c.fill();
  };
  band(-1, 1);
  if (!byRadar) band(-1.5, 1.5);

  // the light: first all of it, faint, then what has happened by now
  const who = params.pings;
  const sent = (k) => (pings ? pings[k] : []);
  const mine = ["ship", "both"].includes(who) ? [["back", "origin"], ["ahead", "destination"]] : [];
  const theirs = ["ends", "both"].includes(who) ? ["origin", "destination"] : [];
  const w = (k, u) => between(echo, echo.ends[k].back, u);
  /** The event on an end's line by radar, for a ping sent at `u`. */
  const met = (k, u) => [between(echo, echo.ends[k].time, u), between(echo, echo.ends[k].far, u)];
  const when = (k, t) => { // the ping that was at the end `k` when its clock read `t`
    let [lo, hi] = [echo.from, end];
    for (let i = 0; i < 40; i++) {
      const m = (lo + hi) / 2;
      if (between(echo, echo.ends[k].met, m) < t) lo = m;
      else hi = m;
    }
    return (lo + hi) / 2;
  };
  const line = (points, style, width, dash) => polyline(c, byRadar ? points.map(([t, x]) => [X(t), Y(x)]) : way(points), style, width, dash);
  const light = () => {
    for (const [k, end_] of mine) {
      for (const it of sent(k)) {
        if (byRadar) {
          const turn = met(end_, it.sent);
          line([[it.sent, 0], turn], theme.ink, 1);
          line([turn, [w(end_, it.sent), 0]], tint(theme, end_), 1.25);
        } else {
          line(pairs(it.out), theme.ink, 1);
          if (it.echo.length) line(pairs(it.echo), tint(theme, end_), 1.25);
        }
      }
    }
    for (const k of theirs) {
      for (const it of sent(k)) {
        if (!byRadar) line(pairs(it.out), tint(theme, k), 1, [5, 3]);
        else if (it.met === it.met) line([met(k, when(k, it.sent)), [it.met, 0]], tint(theme, k), 1, [5, 3]);
      }
    }
  };
  const shade = (alpha, draw) => {
    c.globalAlpha = alpha;
    draw();
    c.globalAlpha = 1;
  };
  if (who !== "none" && pings) {
    shade(0.22, light);
    c.save();
    c.beginPath();
    c.rect(left, top - 2, X(now) - left, bottom - top + 4);
    c.clip();
    shade(0.8, light);
    c.restore();
  }

  // the two ends and the ship
  const eyes = { origin: -OFF, destination: L + OFF };
  const lines = {};
  for (const [k, x] of Object.entries(eyes)) {
    lines[k] = byRadar
      ? Array.from({ length: echo.n }, (_, i) => met(k, echo.from + echo.every * i)).map(([T, far]) => [X(T), Y(far)])
      : way([[0, x], [end, x]]);
    polyline(c, lines[k], tint(theme, k), 1.75);
    if (byRadar) { // their own clocks, which keep no step with the ship's here
      c.fillStyle = tint(theme, k);
      c.textAlign = "center";
      let was = -Infinity;
      for (let t = 0; t <= end; t += 5) {
        const [T, far] = met(k, when(k, t));
        disc(c, X(T), Y(far), 2.5, tint(theme, k));
        if (X(T) - was > 22 && T >= 0) c.fillText(String(t), X(T), Y(far) + (k === "origin" ? -6 : 14));
        if (T >= 0) was = X(T);
      }
    }
  }
  const n = path.place.length;
  const own = byRadar ? [[left, Y(0)], [right, Y(0)]] : Array.from(path.place, (x, i) => { const t = path.from + ((path.to - path.from) * i) / (n - 1); return spot(t, x); });
  polyline(c, own, theme.rule, 1.5);
  const past = byRadar ? [[left, Y(0)], [X(now), Y(0)]] : own.filter(([x]) => x <= X(now));
  if (past.length > 1) polyline(c, past, theme.strong, 2.5);
  const here = ship(now);
  // when the flashes come in aboard
  const arrivals = [...mine.flatMap(([k, e]) => sent(k).map((it) => [it.back, e])), ...theirs.flatMap((k) => sent(k).map((it) => [it.met, k]))];
  for (const [t, k] of arrivals) if (t >= 0 && t <= now) disc(c, ...(byRadar ? [X(t), Y(0)] : spot(t, ship(t))), 2.5, tint(theme, k));

  // the light by which each eye sees the ship now
  for (const [k, x] of Object.entries(eyes)) {
    const it = seen[k]?.ship;
    if (!it) continue;
    for (const from of it.last - it.first > 3 ? [it.first, it.last] : [it.left]) {
      const a = Math.max(from, 0);
      if (byRadar) line([[from, 0], met(k, from)], tint(theme, k), 1.75);
      else {
        const begin = from <= 0 ? 0 : from >= stop ? L : ship(from);
        const s = (a - from) / (now - from || 1);
        line([[a, begin + (x - begin) * s], [now, x]], tint(theme, k), 1.75);
      }
      if (from >= 0) disc(c, ...(byRadar ? [X(a), Y(0)] : spot(a, ship(a))), 3.5, tint(theme, k));
    }
  }
  c.restore();

  polyline(c, [[X(now), top - 5], [X(now), bottom + 3]], theme.strong, 1.5);
  disc(c, X(now), top - 5, 5, theme.strong);
  disc(c, X(now), byRadar ? Y(0) : spot(now, here)[1], 3.5, theme.strong);
  if (!byRadar) for (const x of Object.values(eyes)) disc(c, ...spot(now, x), 3.5, theme.strong);

  // their names, beside where the lines come in
  c.textAlign = small ? "left" : "right";
  for (const k of Object.keys(eyes)) {
    const i = Math.max(lines[k].findIndex(([x]) => x > left), 1);
    const [[x0, y0], [x1, y1]] = [lines[k][i - 1], lines[k][i]];
    const y = y0 + ((left - x0) / (x1 - x0 || 1)) * (y1 - y0);
    c.fillStyle = tint(theme, k);
    if (small) c.fillText(k, left + 4, y + (k === "origin" ? -5 : 13));
    else c.fillText(k, left - 8, Math.min(y, bottom) + 4);
  }
  if (!small) {
    c.fillStyle = theme.ink;
    c.fillText("ship", left - 8, Y(0) + 4);
  }
}
