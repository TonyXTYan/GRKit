import { createRequire } from "node:module";

// The shorter cuts of the intro. They are the same film with its beats played faster and its rests kept shorter: the whole story is filmed once, 40 seconds
// long, and node pace.mjs 20 prints the time at which each of its pictures stands in the cut of 20 seconds, as an expression for ffmpeg's setpts.
const { BEATS } = createRequire(import.meta.url)("./apple.js");
const CUTS = { 30: 1, 20: 2, 15: 3 };
const column = CUTS[process.argv[2]];
if (!column) throw new Error(`usage: node pace.mjs ${Object.keys(CUTS).join("|")}`);
let from = 0, to = 0, open = "", close = "";
for (const row of BEATS) {
  const pace = row[column] / (row[0] - from);
  open += `if(lt(T,${row[0]}),${to.toFixed(4)}+(T-${from})*${pace.toFixed(6)},`;
  close += ")";
  from = row[0];
  to += row[column];
}
console.log(`(${open}${to.toFixed(4)}+T-${from}${close})/TB`);
console.error(`${process.argv[2]}: ${to.toFixed(2)} s`);
