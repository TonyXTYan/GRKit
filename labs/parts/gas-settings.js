// The settings of how gas looks, the same ones for the lens and the merger, in a group "gas" of each. What they do is in gas.js and haze.js.

import { choice, range } from "../kit/define.js";
import * as gr from "../kit/gr.js";
import { BRIGHT, HOT } from "./gas.js";
import { HIGH } from "./haze.js";

const through = (v) => 100 * Math.exp(-v);

/** `off(params)` is true where there is no gas and `thick(params)` where it has a thickness. `high` is the thickness that it starts with, in % of the radius, `place` has the
 *  settings of where it is, which stand before that, and `notes` has other words on some of them. */
export const looks = ({ off, thick, high, place, notes = {} }) => ({
  hot: range("Temperature", [...HOT, 100], 5000, {
    group: "gas", log: true, off, text: (v) => `${Math.round(v / 100) * 100} K`,
    note: notes.hot ?? "Of the hottest gas. It sets the colours, from red to blue, and is chosen, not worked out: real gas this close to a hole is far hotter, and shines in the ultraviolet or in X-rays.",
  }),
  bright: range("How bright it is shown", [0.1, 10, 0.01], 1, {
    group: "gas", log: true, off, text: (v) => `${v.toFixed(v < 0.995 ? 2 : 1)}×`, note: "Like the exposure of a photograph. Hotter gas is not shown brighter here, but real gas twice as hot gives 16 times as much light.",
  }),
  ...place,
  high: range("How thick it is", [100 * HIGH[0], 100 * HIGH[1], 1], high, {
    group: "gas", off: (p) => !thick(p), text: (v) => `${Math.round(v)}% of the radius`, note: notes.high ?? "The height over the middle of the disc at which there is 0.61 times as much gas as there.",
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
export const lookOf = (p) => ({ hot: p.hot, shifted: p.shift === "on", bright: BRIGHT * p.bright, depth: p.depth, clumpy: p.clumpy / 100 });
