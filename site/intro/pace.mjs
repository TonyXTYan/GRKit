// The shorter cuts of the intro. They are the same film with its beats played faster and its rests kept shorter: the whole story is filmed once, 40 seconds
// long, and node pace.mjs 20 prints the time at which each of its pictures stands in the cut of 20 seconds, as an expression for ffmpeg's setpts.
const BEATS = [ //  until, in the story; and how long it takes in the cut of 30, 20 and 15 seconds
  [2.0, 1.7, 1.3, 1.0], //    a head, an apple, g
  [4.5, 2.25, 1.65, 1.25], // it falls, and bounces: one pace, so that it keeps one acceleration
  [5.5, 0.6, 0.2, 0.1], //    rest
  [6.7, 0.9, 0.6, 0.5], //    in on it
  [7.3, 0.4, 0.2, 0.1], //    rest
  [9.4, 1.6, 1.1, 0.9], //    the surface
  [10.5, 0.7, 0.3, 0.1], //   rest
  [13.4, 2.0, 1.3, 1.0], //   the ants, and the geodesic equation
  [14.6, 0.9, 0.4, 0.2], //   rest
  [17.6, 2.2, 1.6, 1.3], //   they walk, and meet
  [19.3, 1.2, 0.6, 0.4], //   rest
  [21.0, 1.3, 0.8, 0.6], //   the hole
  [24.3, 2.3, 1.5, 1.1], //   the metric
  [25.5, 1.0, 0.5, 0.3], //   rest
  [32.3, 5.0, 3.6, 2.9], //   through and round
  [33.7, 0.9, 0.5, 0.3], //   rest
  [37.2, 2.6, 1.9, 1.5], //   the name and the address
  [39.6, 2.45, 1.95, 1.45], // rest
];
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
