// The units that these labs can be shown in: GRKit's own, in which G and c are 1, and everyday ones. kit/units.js explains `units`, and keeps what a reader picks for every lab of every kit.
// Only words change. The pictures and the settings in a link stay in the lab's own units.

import * as gr from "../kit/gr.js";

await gr.load();

const C = 299792458; // m/s, exactly
const speed = { by: C / 1000, unit: "km/s" };

/** A hole of so many Suns: 1 is GM/c² for a length and GM/c³ for a time. */
function hole(id, says, suns) {
  const { km, seconds } = gr.unit(suns);
  return { id, words: { says }, in: { si: { speed, length: { by: km, unit: "km" }, time: { by: seconds, unit: "s", prefixes: seconds < 1 } } } };
}
/** For labs round one hole, which look the same whatever it weighs. */
export const HOLE = {
  id: "hole", label: "The hole weighs",
  own: { id: "natural", words: "Natural", says: "$G$, $c$ and the hole's mass $M$ are 1, so these numbers hold for a hole of any mass." },
  scales: [hole("sgr", "4.3 million Suns, as in the middle of our galaxy", 4.3e6), hole("ten", "10 Suns", 10), hole("m87", "6.5 billion Suns, as in the galaxy M87", 6.5e9)],
};
/** For labs in seconds and light-seconds. */
export const SECONDS = {
  id: "seconds",
  own: { id: "natural", words: "Natural", says: "$c$ is 1, so a speed is a share of it, and a light-second is as far as light goes in a second." },
  scales: [{ id: "seconds", words: { says: "SI" }, in: { si: { speed, length: { by: C, unit: "m" }, time: { by: 1, unit: "s" } } } }],
};
