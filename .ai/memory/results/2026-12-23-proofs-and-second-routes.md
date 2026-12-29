# Proofs and second routes

Date: 23 Dec 2026. Status: settled.

One line: every formula has more than one route to it, and the kit needs none of them to build or run.

- **Lean.** [`lean/`](../../../lean/README.md) holds the proofs about GRKit's own algorithms and imports SRKit's for what the kits share. General relativity that is not about a kit goes to `physlib_Relativity`. Mathlib is the only other dependency, and none is to be added.
- **A proof covers a formula, not the program.** `lean/bridge/compare.py` holds the compiled code against the same formulas at random points. That is sampling, and texts must say so.
- **SymPy and mpmath.** [`oracle/cas/`](../../../oracle/cas/README.md) derives the formulas again from the physics.
- **Wolfram is optional.** A result from it needs a second route beside it (SymPy, numerics or Lean), or the label "Wolfram only". There are none of those now.
- **What each has found.** Writing the proofs found the search that could bounce. SymPy found the flux that a spin radiates by itself missing from the inspiral. The bridge, once it drew spins of either sign and short legs, found `isco_kerr` wrong for a < 0 and `sweep_between` without digits. So draw inputs from the whole domain, awkward ends included.
