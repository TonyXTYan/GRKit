// The settings of how gas looks, the same ones for the lens and the merger, in a group "gas" of each. What they do is in gas.js and haze.js.

import { choice, range } from "../kit/define.js";
import * as gr from "../kit/gr.js";
import { BRIGHT, COLOURS, HOT, tintOf } from "./gas.js";
import { HIGH } from "./haze.js";
import { black, screen } from "./light.js";

const NAMES = { red: "Red", orange: "Orange", gold: "Gold", green: "Green", teal: "Teal", blue: "Blue", violet: "Violet", pink: "Pink", white: "White" };
/** A colour as a small picture, and for that of the temperature what black bodies have, from cool to hot. */
function swatch(c, w, h, value) {
  const across = c.createLinearGradient(0, 0, w, 0);
  for (let k = 0; k <= 8; k++) {
    const seen = black(1500 * 12 ** (k / 8)).slice(0, 3).map((v) => Math.max(v, 0));
    const top = Math.max(...seen);
    across.addColorStop(k / 8, `rgb(${seen.map((v) => Math.round(255 * screen(v / top))).join(" ")})`);
  }
  c.fillStyle = COLOURS[value] ?? across;
  c.fillRect(0, 0, w, h);
}
const through = (v) => 100 * Math.exp(-v);

/** `off(params)` is true where there is no gas and `thick(params)` where it has a thickness. `high` is the thickness that it starts with, in % of the radius, and `notes` has other words on some of them. */
export const looks = ({ off, thick, high, notes = {} }) => ({
  high: range("How thick it is", [100 * HIGH[0], 100 * HIGH[1], 1], high, {
    group: "gas", off: (p) => !thick(p), text: (v) => `${Math.round(v)}% of the radius`, note: notes.high ?? "The height over the middle of the disc at which there is 0.61 times as much gas as there.",
  }),
  colour: choice("Its colour", [["heat", "By its heat"], ...Object.entries(NAMES)], "heat", {
    group: "gas", off, preview: swatch, note: "By its heat it is bluer where it comes towards you. Any other colour is paint, and keeps its hue.",
  }),
  hot: range("The hottest gas", [...HOT, 100], 5000, {
    group: "gas", log: true, off: (p) => off(p) || p.colour !== "heat", text: (v) => `${Math.round(v / 100) * 100} K`,
    note: notes.hot ?? "This sets the colours alone and is chosen, not worked out. Real gas this close to a hole is far hotter, and shines in the ultraviolet or in X-rays.",
  }),
  bright: range("How bright it is shown", [0.1, 10, 0.01], 1, {
    group: "gas", log: true, off, text: (v) => `${v.toFixed(v < 0.995 ? 2 : 1)}×`, note: "Like the exposure of a photograph. Hotter gas is not shown brighter here, but real gas twice as hot gives 16 times as much light.",
  }),
  depth: range("Straight through it comes", [0.1, 10, 0.01], gr.GAS.DEPTH, {
    group: "gas", log: true, off: (p) => !thick(p), text: (v) => `${through(v).toFixed(through(v) < 0.95 ? 2 : 0)}% of the light`, note: "How dense the gas is, away from its edges and its clumps.",
  }),
  clumpy: range("Clumps in it", [0, 200, 1], 100, {
    group: "gas", off, text: (v) => (v < 0.5 ? "none" : Math.abs(v - 100) < 0.5 ? "as usual" : `${Math.round(v)}% of the usual`), note: "They are invented, to show how it goes round.",
  }),
  shift: choice("Its light", [["on", "Shifted by motion and gravity"], ["off", "As it was sent out"]], "on", { group: "gas", off }),
});
/** What these settings come to, for discAt in gas.js and as the `gas` of a merger's scene. */
export const lookOf = (p) => ({ hot: p.hot, shifted: p.shift === "on", bright: BRIGHT * p.bright, tint: tintOf(p.colour), depth: p.depth, clumpy: p.clumpy / 100 });
