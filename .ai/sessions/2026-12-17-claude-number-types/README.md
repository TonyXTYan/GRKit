# 2026-12-17 number types and coordinates for GRKit (Claude)

Research only, docs only: which number types and coordinate schemes can track tiny scales of space and time over
spans far longer than the age of the universe, and what general relativity (horizons, wormholes, warp metrics,
closed timelike curves) does to exact causal decisions. Nothing is settled; the open questions are Tony's.

- `notes.md`: the write-up, recommendation and open questions.
- `checks/`: the six checks behind the tested claims. Run with `python3 -I checks/<name>.py` (needs mpmath);
  the `.out` files are the outputs as run on 17 Dec 2026.
  - `e1_bits.py`: bit budgets (Planck to 10¹⁰⁰ yr needs 501 bits) and de Sitter e-folds.
  - `e2_conformal.py`: ΛCDM comoving event horizon 16.6 Gly (the future is finite in conformal time).
  - `e3_windings.py`: each photon-sphere winding costs 9.06 bits of impact parameter.
  - `e4_rounding.py`: rounding arrivals to nearest makes relayed signals faster than light; rounding up cannot.
  - `e5_rationals.py`: exact rationals double in size every step under a nonlinear force.
  - `e6_certified.py`: f64 gets a Schwarzschild arrival wrong; interval arithmetic certifies it at 128 bits.
