// The pictures of labs/generator.js: the hole with its ring of lamps, seen from above, and the books of its mass.

import { SANS, SERIF, disc, polyline } from "../kit/draw.js";
import { NIGHT, photo } from "../kit/style.js";
import { rated } from "../kit/shift.js";
import { AIMS, LAMPS, RING, SHARE, SPARES, where } from "./station.js";

const DOWN = -Math.PI / 2; // the station is at the bottom, and a capsule leaves it upwards
const FAR = RING * 1.16; // what the picture takes in, from the middle, with nothing under way
const NEAR = 2.35; // and once a capsule is deep down
const FUSE = 2; // seconds before the last chance that the ring round the number begins to close
const share = (v, a, b) => Math.min(Math.max((v - a) / (b - a), 0), 1);
const smooth = (s) => s * s * (3 - 2 * s);
export const percent = (back) => `${(100 * back).toFixed(1)}%`;
/** What is worth more than the capsule was is blue, as light with more energy is. */
const worth = (theme, back) => (back > 1 ? theme.apart[0] : theme.soft);
const lamp = (theme) => theme.apart[1];

/** How far the picture reaches: it goes in with the capsule and out again with the light. */
function reach({ phase, t, since, capsule, light }) {
  const by = (r) => NEAR + (FAR - NEAR) * smooth(share(r, 2.3, 6.5));
  if (phase === "fall") return by(capsule.r);
  const from = capsule ? by(capsule.r) : FAR;
  if (phase === "light") {
    const out = where(light.one, t).r;
    return Math.max(from, by(1.25 * out));
  }
  if (phase === "fed") return from + (FAR - from) * smooth(share(t, since + 0.8, since + 2.1));
  if (phase === "told") return from >= FAR ? FAR : Math.max(from, by(light ? 9 : capsule.r), from + (FAR - from) * smooth(share(t, since, since + 0.7)));
  return FAR;
}
/** Where things are in the picture: the rail for the aim is along the bottom, over the buttons. */
export function layout({ w, h, room, frame }) {
  const under = h - room;
  const high = under - 44;
  const size = (0.5 * Math.min(w, high)) / reach(frame);
  const long = Math.min(380, w - 40);
  return { x: w / 2, y: high / 2 + 4, size, rail: { y: under - 22, from: (w - long) / 2, long } };
}
const at = (f, r, phi) => [f.x + f.size * r * Math.cos(phi), f.y - f.size * r * Math.sin(phi)];
const onRail = ({ rail }, l) => rail.from + rail.long * share(l, ...AIMS);

/** Many equal dots in one go, because a browser takes its time over each. */
function dots(c, points, r, colour) {
  c.beginPath();
  for (const [x, y] of points) {
    c.moveTo(x + r, y);
    c.arc(x, y, r, 0, 2 * Math.PI);
  }
  c.fillStyle = colour;
  c.fill();
}
/** A soft light round points, made of discs. */
function halo(c, points, r, colour) {
  const was = c.globalAlpha;
  for (const [size, alpha] of [[1, 0.1], [0.6, 0.16], [0.34, 0.3]]) {
    c.globalAlpha = was * alpha;
    dots(c, points, r * size, colour);
  }
  c.globalAlpha = was;
}
/** Part of a way as a line that fades towards its beginning: from row `from` to the place now. */
function trail(c, f, way, now, { from, turn = DOWN, colour, width, least = 0 }) {
  const points = [];
  for (let i = from; i <= now.row; i++) points.push(at(f, way.r[i], turn + way.phi[i]));
  points.push(at(f, now.r, turn + now.phi));
  const piece = Math.max(3, Math.ceil(points.length / 28));
  const was = c.globalAlpha;
  for (let i = 0; i < points.length - 1; i += piece) {
    c.globalAlpha = was * Math.max((i + piece) / points.length, least);
    polyline(c, points.slice(i, i + piece + 1), colour, width);
  }
  c.globalAlpha = was;
}
const rowAt = (way, t) => where(way, Math.max(t, way.at[0])).row;

function words(c, text, x, y, { size = 14, colour, align = "center", weight = "", font = SANS } = {}) {
  c.font = `${weight ? `${weight} ` : ""}${size}px ${font}`;
  c.textAlign = align;
  c.fillStyle = colour;
  c.fillText(text, x, y);
}

const PRAISE = [[0.97, "Nerves of steel"], [0.88, "Superb"], [0.7, "Well held"], [0.4, "A fair profit"]];
/** What to say of a throw that paid, from its share of the best that the hole could give; `wide` if it would have come back by itself. */
export const praise = ({ quality, wide }) => PRAISE.find(([least]) => quality >= least)?.[1] ?? (wide ? "Safe, but wide" : "Split early");
const MEALS = ["It has never eaten so well", "The hole says thank you", "The hole is heavier, and no wiser"];
const lamps = (n) => `${n} ${n === 1 ? "lamp" : "lamps"}`;

export function draw(c, state) {
  const { frame, theme, w, h, hands, room } = state;
  const { phase, t, since, capsule, light, shown, edge, last } = frame;
  const f = layout(state);
  const small = Math.min(w, h - room) < 420;
  const { x, y, size } = f;
  const red = rated(theme, 0);

  // a few stars that stand still, so that going in and out can be seen
  const stars = Array.from({ length: 70 }, (_, i) => at(f, 3.6 + 15 * ((i * 0.754877) % 1), 2 * Math.PI * ((i * 0.56984) % 1)))
    .filter(([sx, sy]) => sx > 0 && sx < w && sy > 0 && sy < f.rail.y - 26);
  c.globalAlpha = 0.35;
  dots(c, stars, 0.8, theme.grain);
  c.globalAlpha = 1;

  // where nothing can stand still: dust goes round in it because space does
  const ergo = 2 * shown.mass * size;
  disc(c, x, y, ergo, theme.veil(theme.light ? 0.06 : 0.09));
  for (const [least, most, alpha, colour, width] of [[0, 2, 0.55, theme.grain, 1.1], [2, 2.6, 0.38, theme.bar, 0.9], [2.6, 3.3, 0.24, theme.bar, 0.9], [3.3, 9, 0.1, theme.bar, 0.9]]) {
    c.beginPath();
    for (const { r, phi, turning } of frame.dust) {
      if (r < least * shown.mass || r >= most * shown.mass) continue;
      c.moveTo(x + r * size * Math.cos(phi), y - r * size * Math.sin(phi));
      c.arc(x, y, r * size, -phi, -phi + Math.min(turning * 1.5, 0.8));
    }
    c.globalAlpha = alpha;
    c.strokeStyle = colour;
    c.lineWidth = width;
    c.stroke();
  }
  c.globalAlpha = 1;
  disc(c, x, y, ergo, null, theme.apart[0], 1.4);

  // the hole, and what fell in and is still seen to go round with it
  const swell = phase === "fed" ? 1 + 0.05 * Math.sin(Math.PI * share(t, since, since + 0.5)) : 1;
  if (!theme.light) halo(c, [[x, y]], edge * size * 1.35, theme.veil(0.5));
  disc(c, x, y, edge * size * swell, NIGHT.black, theme.light ? NIGHT.black : theme.bar, 1.4);
  for (const it of frame.smudges) {
    c.globalAlpha = 0.9 * (1 - share(t, it.t, it.t + 20));
    c.beginPath();
    c.arc(x, y, edge * size * 1.02, -it.phi, -it.phi + 0.7);
    c.strokeStyle = red;
    c.lineWidth = 3;
    c.stroke();
  }
  c.globalAlpha = 1;

  // the ring of lamps
  const round = RING * size;
  if (round < 1.5 * Math.hypot(w, h)) {
    disc(c, x, y, round, null, theme.line, 1);
    const big = Math.max(size * 0.13, 1.6);
    const [dark, steady] = [[], []];
    frame.lamps.forEach((lit, i) => {
      const [lx, ly] = at(f, RING, (2 * Math.PI * i) / LAMPS);
      if (lx < -20 || lx > w + 20 || ly < -20 || ly > h + 20) return;
      if (lit === null || t < lit) return dark.push([lx, ly]);
      const fresh = 1 - share(t, lit, lit + 0.7);
      if (!fresh) return steady.push([lx, ly]);
      halo(c, [[lx, ly]], big * (3.4 + 6 * fresh), lamp(theme));
      disc(c, lx, ly, big * (1 + 0.5 * fresh), lamp(theme));
    });
    dots(c, dark, big * 0.62, theme.trough);
    halo(c, steady, big * 3.4, lamp(theme));
    dots(c, steady, big, lamp(theme));
  }
  const [px, py] = at(f, RING, DOWN);
  if (phase === "aim" || phase === "over") {
    disc(c, px, py, small ? 7 : 9, theme.paper, theme.ink, 1.6);
    disc(c, px, py, small ? 2.5 : 3.5, theme.ink);
  }

  if (phase === "aim") aiming(c, state, f, { small });
  if (capsule) falling(c, state, f, { small, red });
  if (light && phase !== "fall") shining(c, state, f, { small, red });

  // what stands over it all: the lamps lit, the convoys that the hole may still have, and what the last throw came to
  words(c, String(frame.towns), 14, small ? 34 : 42, { size: small ? 28 : 36, colour: theme.strong, align: "left", weight: "500" });
  words(c, frame.towns === 1 ? "lamp lit" : "lamps lit", 14, small ? 50 : 60, { size: 13, colour: theme.soft, align: "left" });
  for (let i = 0; i < SPARES; i++) {
    const [ox, oy] = [w - 20 - 18 * i, small ? 24 : 28];
    if (i < frame.spare) disc(c, ox, oy, 5, theme.ink);
    else disc(c, ox, oy, 4.5, null, red, 1.4);
  }
  words(c, "to spare", w - 14, small ? 46 : 52, { size: 13, colour: theme.soft, align: "right" });

  const top = small ? 72 : 58;
  if ((phase === "told" || phase === "fed") && last) {
    const big = small ? 21 : 26;
    const said = {
      gain: [last.lit ? `${percent(last.back)} back: ${lamps(last.lit)}` : `${percent(last.back)} back`, praise(last)],
      loss: [`Only ${percent(last.back)} back`, last.back < 0.5 ? "The better half fell in" : "Split it inside the blue circle"],
      missed: ["Both flashes missed the hole", "All of it back, and nothing won"],
      by: ["It came back by itself", "Aim closer, or split it on the way"],
      fed: [frame.spare ? "Swallowed" : "Swallowed. That was the last", frame.spare ? (last.faster ? "The hole is heavier, and spins faster for it" : MEALS[frame.fed % MEALS.length]) : "You run the most expensive bin there is"],
    }[last.kind];
    if (phase === "fed") c.globalAlpha = share(t, since + 0.25, since + 0.5);
    plate(c, theme, said, x, top, big);
    c.globalAlpha = 1;
  }
  if (phase === "over") {
    const { drawn, wasted } = frame.books.at(-1);
    const lines = [
      frame.towns > LAMPS ? `All ${LAMPS} lamps, and ${frame.towns - LAMPS} over` : `${lamps(frame.towns)} lit`,
      frame.over === "spent" ? "The hole is spent: too little spin for this trick" : "No convoy left: the hole has had them all",
      `${(100 * drawn).toFixed(1)}% of its mass drawn from its spin, ${(100 * wasted).toFixed(1)}% wasted`,
      frame.record ? "Your best so far" : frame.best ? `Your best: ${frame.best}` : "",
    ];
    c.globalAlpha = 0.86;
    c.fillStyle = theme.paper;
    const wide = Math.min(w - 16, 470);
    c.fillRect(x - wide / 2, y - 74, wide, 150);
    c.globalAlpha = 1;
    words(c, lines[0], x, y - 32, { size: small ? 27 : 34, colour: lamp(theme), weight: "500" });
    words(c, lines[1], x, y - 4, { size: small ? 14 : 16, colour: theme.ink });
    words(c, lines[2], x, y + 18, { size: small ? 12.5 : 14, colour: theme.soft });
    words(c, lines[3], x, y + 40, { size: small ? 13 : 14, colour: theme.ink });
    if (hands && frame.wait) words(c, "Press for a new hole", x, y + 64, { size: 14, colour: theme.apart[0] });
  }
  if (!frame.playing && hands) {
    const text = "Press to take over";
    c.globalAlpha = 0.86;
    c.fillStyle = theme.paper;
    c.fillRect(x - 90, f.rail.y - 20, 180, 30);
    c.globalAlpha = 1;
    words(c, text, x, f.rail.y, { size: 17, colour: theme.strong });
  }
}
function plate(c, theme, [first, second], x, y, size) {
  const was = c.globalAlpha;
  c.font = `500 ${size}px ${SANS}`;
  let wide = c.measureText(first).width + 28;
  c.font = `14px ${SANS}`;
  wide = Math.max(wide, c.measureText(second).width + 28);
  c.globalAlpha = 0.72 * was;
  c.fillStyle = theme.paper;
  c.fillRect(x - wide / 2, y - size, wide, size + 32);
  c.globalAlpha = was;
  words(c, first, x, y, { size, colour: theme.strong, weight: "500" });
  if (second) words(c, second, x, y + 21, { size: 14, colour: theme.soft });
}

/** The rail with the marks of earlier throws, and as much of the way as can be told beforehand. */
function aiming(c, { frame, theme, hands, keep }, f, { small }) {
  const { way, l, marks, playing } = frame;
  const { rail } = f;
  const dots = [];
  let [long, before] = [0, null];
  for (let i = 0; i < way.n; i++) {
    const p = at(f, way.r[i], DOWN + way.phi[i]);
    if (before) long += Math.hypot(p[0] - before[0], p[1] - before[1]);
    before = p;
    if (way.r[i] < 2.7) break;
    dots.push([...p, long, way.r[i]]);
  }
  // points along it, evenly, that fade where the hole takes over
  let next = 10;
  for (let i = 1; i < dots.length; i++) {
    const [a, b] = [dots[i - 1], dots[i]];
    while (next < b[2]) {
      const s = (next - a[2]) / Math.max(b[2] - a[2], 1e-9);
      c.globalAlpha = 0.9 * share(b[3], 2.6, 4.6) + 0.1;
      disc(c, a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1]), 1.7, theme.ink);
      next += 9;
    }
  }
  c.globalAlpha = 1;
  if (2 * f.size > 24) words(c, "ergosphere", f.x, f.y - 2 * frame.shown.mass * f.size - 7, { size: small ? 13 : 15, colour: theme.apart[0], font: SERIF, weight: "italic" });
  if (!playing) return;
  polyline(c, [[rail.from, rail.y], [rail.from + rail.long, rail.y]], theme.rule, 2);
  marks.forEach((it, i) => {
    c.globalAlpha = 0.3 + (0.7 * (i + 1)) / marks.length;
    const colour = it.kind === "fed" ? rated(theme, 0) : it.kind === "gain" ? theme.apart[0] : theme.soft;
    const high = it.kind === "gain" ? 5 + 11 * it.quality : 7;
    const mx = onRail(f, it.l);
    polyline(c, [[mx, rail.y - high], [mx, rail.y]], colour, i === marks.length - 1 ? 3 : 2);
  });
  c.globalAlpha = 1;
  if (frame.help === "full") {
    // to the left of it a throw falls in by itself, to the right it comes back
    const mx = onRail(f, frame.can.brink);
    polyline(c, [[mx, rail.y - 20], [mx, rail.y + 6]], rated(theme, 0), 1.6);
    words(c, "brink", mx, rail.y - 25, { size: 12, colour: rated(theme, 0) });
  }
  const mx = onRail(f, l);
  c.beginPath();
  c.moveTo(mx, rail.y + 2);
  c.lineTo(mx - 7, rail.y + 14);
  c.lineTo(mx + 7, rail.y + 14);
  c.closePath();
  c.fillStyle = theme.strong;
  c.fill();
  if (mx > rail.from + 50) words(c, "closer", rail.from, rail.y + 16, { size: 12, colour: theme.soft, align: "left" });
  if (mx < rail.from + rail.long - 46) words(c, "wider", rail.from + rail.long, rail.y + 16, { size: 12, colour: theme.soft, align: "right" });
  if (hands && !keep.aim && frame.throws < 2) ["Drag to aim,", "let go to throw"].forEach((text, i) => words(c, text, f.x - 0.42 * RING * f.size, f.y + 0.5 * RING * f.size + 19 * i, { size: small ? 14 : 16, colour: theme.ink }));
}

function falling(c, { frame, theme, hands }, f, { small, red }) {
  const { capsule, phase, t, playing, throws } = frame;
  const { path } = capsule;
  const now = Math.min(t - path.start, path.over);
  const fade = phase === "fall" ? 1 : 0.45;
  c.globalAlpha = fade;
  trail(c, f, path, capsule, { from: rowAt(path, Math.max(now - 1.7, 0)), colour: capsule.lost || frame.last?.kind === "fed" && phase === "fed" ? red : theme.ink, width: 1.8 });
  c.globalAlpha = 1;
  if (phase !== "fall") {
    if (phase === "fed") {
      c.globalAlpha = 1 - share(t, frame.since, frame.since + 0.8);
      const [x, y] = at(f, capsule.r, DOWN + capsule.phi);
      halo(c, [[x, y]], 16, red);
      disc(c, x, y, 3.5, red);
      c.globalAlpha = 1;
    }
    return;
  }
  const { thread } = capsule;
  if (frame.help === "full" && path.last && !capsule.lost && capsule.r < 6) {
    // the last chance: from inside this circle nothing of this throw gets away
    c.globalAlpha = share(6 - capsule.r, 0, 2.5);
    disc(c, f.x, f.y, path.last * f.size, null, red, 1.8);
    c.globalAlpha = 1;
  }
  const colour = capsule.lost ? red : worth(theme, capsule.back);
  if (thread && frame.help !== "none") {
    // where the light would go, from here and now
    const line = [];
    for (let i = 0; i < thread.n; i++) line.push(at(f, thread.r[i], DOWN + thread.from + thread.phi[i]));
    c.globalAlpha = capsule.back > 1 ? 0.8 : 0.4 * (1 - share(capsule.r, 2.6, 3.6));
    polyline(c, line, colour, 1.3);
    c.globalAlpha = 1;
  }
  const [x, y] = at(f, capsule.r, DOWN + capsule.phi);
  halo(c, [[x, y]], small ? 17 : 22, colour);
  disc(c, x, y, small ? 4.5 : 5.5, capsule.lost ? red : theme.strong);
  const deep = capsule.r < 3.4;
  if (!deep) return;
  // the number stays put in the middle of the hole, where the eye can rest on it
  const big = small ? 25 : 32;
  const said = capsule.lost ? "too late" : `${Math.floor(100 * capsule.back + (capsule.back > 1 ? 0.5 : 0))}%`;
  const on = f.size * frame.edge > 1.1 * big; // the hole is black on any paper
  const ink = on ? photo(theme) : theme;
  if (on && path.last && !capsule.lost && capsule.left < FUSE && frame.help === "full") {
    // a fuse round the number: once it has closed, the light is lost
    const s = 1 - capsule.left / FUSE;
    const wide = 0.8 * f.size * frame.edge;
    disc(c, f.x, f.y, wide, null, ink.line, 2);
    c.beginPath();
    c.arc(f.x, f.y, wide, -Math.PI / 2, -Math.PI / 2 + 2 * Math.PI * s);
    c.strokeStyle = s > 0.75 ? rated(ink, 0) : ink.apart[0];
    c.lineWidth = 4;
    c.stroke();
  }
  words(c, said, f.x, f.y + (capsule.lost ? 6 : 2), { size: capsule.lost ? 0.7 * big : big, colour: capsule.lost ? rated(ink, 0) : capsule.back > 1 ? ink.apart[0] : ink.ink, weight: "500" });
  if (!capsule.lost) words(c, "if split", f.x, f.y + 20, { size: 12, colour: ink.soft });
  if (hands && playing && throws <= 2 && !capsule.lost) words(c, "Press to split it", f.x, f.rail.y, { size: small ? 16 : 18, colour: theme.strong });
}

function shining(c, { frame, theme }, f, { small, red }) {
  const { light, phase, t, last, since } = frame;
  const turn = DOWN + light.phi;
  // the place of the split
  const [x, y] = at(f, light.r, turn);
  const s = share(t, light.t, light.t + 0.55);
  if (s < 1) {
    c.globalAlpha = 1 - s;
    disc(c, x, y, 6 + 70 * smooth(s), null, theme.strong, 3 * (1 - s) + 0.6);
    halo(c, [[x, y]], 46 * (1 - s) + 6, theme.strong);
    c.globalAlpha = 1;
  }
  const { one, two } = light;
  if (two) {
    const now = where(two, t);
    c.globalAlpha = 0.9 * (1 - share(t, light.t + 1.2, light.t + 2.4));
    if (c.globalAlpha > 0.01) {
      trail(c, f, two, now, { from: rowAt(two, t - 0.5), turn, colour: red, width: 2.4 });
      if (now.r > frame.edge * 1.03) disc(c, ...at(f, now.r, turn + now.phi), 3, red);
    }
    c.globalAlpha = 1;
  }
  if (!one || last.kind === "fed") return;
  const colour = worth(theme, light.back);
  const now = where(one, t);
  const gone = phase === "told" ? 1 - share(t, since, since + 0.9) : 1;
  c.globalAlpha = 0.45 * gone;
  trail(c, f, one, now, { from: 0, turn, colour, width: 1.2, least: 0.6 });
  c.globalAlpha = gone;
  trail(c, f, one, now, { from: rowAt(one, t - 0.35), turn, colour, width: small ? 3 : 4 });
  if (phase === "light") {
    const [lx, ly] = at(f, now.r, turn + now.phi);
    halo(c, [[lx, ly]], small ? 20 : 28, colour);
    disc(c, lx, ly, small ? 4 : 5, theme.strong);
  }
  c.globalAlpha = 1;
}

/** Where the mass of the hole and of what it was fed has gone, throw after throw: drawn out, still in the spin, and locked in for good. */
export function books(c, { frame, theme, w, h }) {
  const { books: all } = frame;
  const [start, now] = [all[0].spin, all.at(-1)];
  const most = start + SHARE * SPARES;
  const [left, right, top, bottom] = [2, w - 2, 16, h - 18];
  const columns = Math.max(all.length, 12);
  const wide = (right - left) / columns;
  const y = (v) => bottom - (v / most) * (bottom - top);
  all.forEach((it, i) => {
    const x = left + i * wide;
    let under = 0;
    for (const [v, colour] of [[it.wasted, theme.trough], [it.spin, theme.apart[0]], [it.drawn, lamp(theme)]]) {
      const size = Math.max(v, 0);
      c.fillStyle = colour;
      c.fillRect(x + 0.5, y(under + size), Math.max(wide - 1.5, 1), y(under) - y(under + size));
      under += size;
    }
  });
  polyline(c, [[left, bottom], [right, bottom]], theme.rule, 1);
  c.font = `12px ${SANS}`;
  c.textAlign = "left";
  c.fillStyle = theme.soft;
  c.fillText(`${(100 * most).toFixed(0)}% of the hole's mass`, left, 10);
  const parts = [[lamp(theme), `drawn ${(100 * now.drawn).toFixed(1)}`], [theme.apart[0], `still in the spin ${(100 * now.spin).toFixed(1)}`], [theme.bar, `wasted ${(100 * now.wasted).toFixed(1)}`]];
  let x = left;
  for (const [colour, text] of parts) {
    c.fillStyle = colour;
    c.fillRect(x, h - 11, 8, 8);
    c.fillStyle = theme.soft;
    c.fillText(text, x + 11, h - 3);
    x += c.measureText(text).width + 22;
  }
}
