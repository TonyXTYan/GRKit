// What Lean has proved about each lab: `[file in lean/GRKitChecks, theorem, what it says]`. pages.mjs links to it from the page of the lab, and stops if a theorem is not there.
// The words say what is proved, about the formulas. lean/coverage.tsv has all of it, with what is left out. The wave labs, merger and message, rest on fits and on a formula that
// Lean has not been given, so they have no line here. A theorem of SRKit, which this kit's proofs import, is in `from`.
export const proofs = {
  orbits: [["Kerr", "potentials", "how far in and out a body can go is set by one function of its energy and spin"]],
  lens: [["Lensing", "dark_edge", "a ray inside the edge of the black disc ends in the hole"]],
  trip: [["Warp", "horizon", "above the speed of light, a signal sent forwards comes to a stand in the wall of the bubble"]],
};
export const from = {
  generator: { to: "https://github.com/TonyXTYan/SRKit/blob/main/lean/SRKitChecks/Kerr.lean", words: "how much of a spinning hole's energy can be got out" },
};
