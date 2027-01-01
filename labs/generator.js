// A game: a power station on a spinning black hole. Capsules are thrown at it and split into two flashes of light on the way down. Deep enough, and in
// time, more light comes back than the capsules were worth. parts/station.js has the station, parts/station-view.js its pictures, and every number of the
// hole's comes from GRKit: crates/grkit-web/src/generator.rs.

import { STORY, choice, define } from "./kit/define.js";
import { scale } from "./kit/effects.js";
import * as gr from "./kit/gr.js";
import { gentle } from "./kit/gentle.js";
import { canvas } from "./kit/pictures.js";
import { AIMS, PACES, SHARE, SPARES, Station } from "./parts/station.js";
import { books, draw, layout, percent, praise } from "./parts/station-view.js";

await gr.load();

const SUNS = 10; // that the hole weighs, where the panel says what its power is worth
const YEARS = 1.787e47 / 6e20; // years for which the mc² of one Sun, in joules, would do for all the energy that the world uses, 6 × 10²⁰ J a year

const powers = "⁰¹²³⁴⁵⁶⁷⁸⁹";
function big(v) {
  const e = Math.floor(Math.log10(v));
  return `${(v / 10 ** e).toFixed(1)} × 10${[...String(e)].map((d) => powers[d]).join("")}`;
}

function story({ phase, playing, last, capsule, over, can, spare, throws, light, towns }) {
  if (!playing) return "It is playing by itself now. Press the picture to take over.";
  if (phase === "over") return over === "spent"
    ? `A split could now win ${percent(can.best - 1)} at the most, too little to go on. The hole still spins, but this trick needs more. Cleverer ones could go further, down to the mass that is locked in for good.`
    : "All your convoys to spare are down the hole. It is heavier than you found it, and still has spin to give.";
  if (phase === "fall") {
    if (capsule.lost) return "Too late. From here even light, sent the best way, falls in.";
    if (capsule.r > 3.4) return "Down they go. The blue circle is the ergosphere, where nothing can stand still.";
    return capsule.back > 1 ? "Now it pays. Each turn deeper brings more, until the light cannot get away any more. The thread shows where it would go." : "Not yet: split here, and the hole keeps a part.";
  }
  if (phase === "light") return light.back > 1 ? `The red half owes the hole energy as it falls in, and so the hole is lighter now. The blue half is worth ${percent(light.back)} of what you threw.` : "Too far out. The red half took energy down with it.";
  if (phase === "fed" || (phase === "told" && last.kind === "fed")) return last.faster
    ? "All of it went in. The hole keeps the mass, but it also took up the turn that the convoy had, and spins faster. That can be had out again."
    : "All of it went in. The hole keeps the mass. It took up the turn that the convoy had as well, but it is no faster for it.";
  if (phase === "told") return {
    gain: `${praise(last)}. The best split of all here would have given ${percent(can.best)}.`,
    loss: "Less came back than went out. Only inside the ergosphere can the hole be made to pay.",
    missed: "Split so far out, both halves of the light went by the hole.",
    by: "Aimed wide, the convoy swings round and comes back by itself. Nothing won, nothing lost.",
  }[last.kind];
  if (!throws) return "Aim the convoy, let go, and split it as deep down as you dare.";
  if (can.best < 1.06 && spare > 1) return "The hole is getting tired. A convoy that falls in whole would spin it up again, if you can spare one.";
  if (last?.kind === "by") return "Aim a little closer in. The richest throws are those that would never come back by themselves.";
  return towns && can.best < 1.1 ? "The slower it spins, the wider you have to aim, and the less it gives." : "The richest throws are those that would fall in if you did nothing.";
}

/** What a press on the picture means depends on what is going on. */
const hand = {
  down(p, { frame, keep }, view) {
    if (!frame.playing || (frame.phase === "over" && frame.wait)) {
      view.act("begin");
      keep.aim = { x: p.x, l: null, seen: [], fresh: true };
    } else if (frame.phase === "fall") {
      view.act("cut");
      return true;
    } else {
      if (frame.phase !== "aim") view.act("next");
      keep.aim = { x: p.x, l: frame.l, seen: [], fresh: frame.phase !== "aim" };
    }
    view.play();
    return true;
  },
  move(p, state, view) {
    const { keep, frame } = state;
    if (!keep.aim || !frame.playing || frame.phase !== "aim") return true;
    keep.aim.l ??= frame.l;
    const { rail } = layout(state);
    const l = keep.aim.l + ((p.x - keep.aim.x) * (AIMS[1] - AIMS[0])) / rail.long;
    keep.aim.fresh = false;
    keep.aim.seen.push([performance.now(), l]);
    view.act("aim", l);
    return true;
  },
  up(p, { keep, frame }, view) {
    const { aim } = keep;
    keep.aim = null;
    if (!aim || aim.fresh || frame.phase !== "aim") return true; // a press that only starts a game or skips a pause throws nothing
    // a finger rolls as it lifts: what counts is where it was a moment before
    const steady = aim.seen.findLast(([t]) => t < performance.now() - 70);
    const last = aim.seen.at(-1);
    if (steady && Math.abs(steady[1] - last[1]) < 0.02) view.act("aim", steady[1]);
    view.act("throw");
    return true;
  },
  cancel(p, { keep }) {
    keep.aim = null;
  },
  key(name, { frame }, view) {
    const by = { ArrowLeft: -0.004, ArrowRight: 0.004 }[name];
    if (by && frame.playing) view.act("aim", frame.l + by);
    else if (name === " " || name === "Enter") {
      if (!frame.playing || frame.phase === "over") view.act("begin");
      else if (frame.phase === "fall") view.act("cut");
      else if (frame.phase === "aim") view.act("throw");
      else view.act("next");
      view.play();
    } else return false;
    return true;
  },
};

export default define({
  name: "generator",
  title: "Black hole energy generator",
  tab: "Energy generator",
  kind: "games",
  line: "Split a capsule at the last moment, and a spinning hole gives back more than you threw.",
  thumb: { from: 1.4, to: 10.4, seconds: 9, fade: 0.5 },
  backends: ["js"],
  params: {
    help: choice("Help on the way down", [["full", "The brink and the last chance"], ["light", "Only where the light would go"], ["none", "None"]], "full", { note: "Your best is kept for each of these." }),
    pace: choice("Pace", Object.keys(PACES).map((k) => [k, { calm: "Calm", usual: "Usual", quick: "Quick" }[k]]), "usual"),
  },
  clock: { unit: "s", pace: () => 1, step: 0.5, hold: false },
  still: 5.2,
  simulate: (p, { random }) => new Station(p, random),
  readings: ({ towns, power, throws, fed, hole, can, phase }) => ({ towns, power, throws, fed, mass: hole.mass, spin: hole.spin, locked: hole.locked, best: can.best, phase }),
  again: { label: "New game", act: "begin", play: true },
  pictures: {
    stage: canvas(draw, {
      hint: "Press to begin, and again to split the capsule as it falls.",
      label: "A spinning black hole from above, inside a ring of a hundred lamps. Arrow keys aim a capsule. The space bar throws it, and splits it on its way down.",
      hand: gentle({ ...hand, cursor: "pointer" }, { takes: (p, { frame }) => !frame.playing || (frame.phase === "over" && frame.wait) }),
    }),
    chart: canvas(books, { label: "Bars, one for each throw: how much of the hole's mass was drawn out, how much is still in its spin, and how much is locked in for good." }),
  },
  shape: "full",
  sound: {
    says: "Ticks that climb as the light would be worth more, a chord when it is split, a run of notes for the lamps that it lights, and a long slide down for what the hole keeps.",
    hear({ frame, t }, { frame: was }) {
      const notes = [];
      const { capsule, phase, last } = frame;
      const now = capsule?.back ?? 0;
      if (phase === "fall" && !capsule.lost && now > 1 && Math.floor(200 * now) !== Math.floor(200 * (was.capsule?.back ?? 0))) notes.push({ body: "tick", pitch: scale(Math.floor(200 * (now - 1)) / 2 | 0, 330), loud: 0.14, t });
      if (phase === "fall" && was.phase === "aim") notes.push({ body: "knock", pitch: 140, loud: 0.16, t });
      if (phase === "light" && was.phase === "fall") notes.push(...[1, 1.5, 2].map((k) => ({ body: "tone", pitch: 262 * k * (last.back > 1 ? 1 + last.quality / 2 : 0.7), seconds: 0.9, loud: 0.13, t })));
      if (phase === "told" && was.phase === "light") for (let i = 0; i < last.lit; i++) notes.push({ body: "tone", pitch: scale(i + 5), seconds: 0.35, loud: 0.12, after: 0.06 * i, t });
      if (phase === "fed" && was.phase !== "fed") notes.push({ body: "tone", pitch: 220, to: 38, seconds: 1.4, loud: 0.35, t }, { body: "knock", pitch: 70, seconds: 0.5, loud: 0.3, after: 1.1, t });
      return notes;
    },
  },
  words: [
    "Drag to aim and let go to throw. Press again to split the capsules into two flashes of light. In the blue circle the hole pays for one of them: the deeper, the more, until neither gets away. The ring round the number closes at the last chance.",
    STORY,
    `A hundred lamps wait for the hole's spin. ${SPARES} convoys are yours to lose.`,
  ],
  tell(frame) {
    const { towns, can, hole, books: all, power } = frame;
    const now = all.at(-1);
    return {
      story: story(frame),
      figure: [String(towns), towns === 1 ? "lamp of 100 lit" : "lamps of 100 lit"],
      rows: [
        ["The hole's spin", `${(100 * hole.spin).toFixed(1)}% of the most there can be`],
        ["The most that a split can bring back now", percent(can.best)],
        ["Its mass", `${(100 * hole.mass).toFixed(1)}% of what it was`],
        ["Wasted, and locked in for good", `${(100 * now.wasted).toFixed(1)}%`],
        [`Your power, from a hole of ${SUNS} Suns`, power > 0 ? `${big(power * SUNS * YEARS)} years of all that the world uses` : "none yet"],
      ],
    };
  },
  notes: [
    ["Why more comes back", "Round a spinning hole space itself is dragged along. In the ergosphere nothing can stand still, and there light can have less than no energy, as counted from far away. One flash of such light falls in. The hole then has less mass than before, and the other flash carries the difference out. Roger Penrose found this way in 1969."],
    ["What is exact", "The ways of the capsules and of the light are geodesics of Kerr's solution. A capsule turns wholly into two flashes, back to back in its own frame, sent the way that pays best. Then the better one is worth $\\tfrac12 + \\tfrac12\\sqrt{2/r}$ of its $mc^2$ for a split at $r\\,GM/c^2$, whatever the spin: all of it at $r = 2$, the edge, and never more than 120.7%. It comes back only if it gets away, and that does depend on the spin. From this hole the best is 118.0%, and below 77% of the most spin there is nothing to win."],
    ["The limit", "No process can shrink the horizon. That locks in at least $1/\\sqrt{2}$ of the mass, so no more than 29.3% can ever come out, from a hole that spins as fast as can be. This one starts at 99.8%, with 27.1% to give. Each throw also wastes some, and shallow ones waste the most. A player without a fault lights about 80 lamps, unless they find out what a swallowed convoy is good for."],
    ["What is idealised", `Matter that turns into two clean flashes is better engineering than anyone has. A convoy weighs ${100 * SHARE}% of the hole, but its capsules are followed as if they weighed nothing, one like the other, and the hole changes only afterwards. Gravitational waves are left out. A hole that is fed is kept at 99.8% spin at the most, which is about where a real one would stop.`],
  ],
});
