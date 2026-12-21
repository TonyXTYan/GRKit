# SXS import: the first data method

Date: 21 Dec 2026. Status: built on `claude/dev` at Tony's word ("Start SXS import", 21 Dec 2026). Details:
`docs/methods.md` section 6, `crates/grkit-methods/data/sxs/ATTRIBUTION.md`, `tools/sxs/`.

- Source: the catalogue's Zenodo records (data.black-holes.org and data.caltech.edu are not reachable from cloud
  sessions). Runs SXS:BBH:0180 (q = 1, no spin; Lev4 vs Lev3) and SXS:BBH:0305 (q = 1.22, χ +0.33/−0.44; Lev6 vs
  Lev5). CC-BY 4.0, attributed; shipped downsampled (730 KB), raw HDF5 kept out of the repo.
- Checks pass: remnant spin and 1 − M_f within Husa et al. 2016's fit errors (3e-6 at q = 1); (2,2) ringdown fit
  within 7e-4 of the remnant's Kerr QNM from t_peak + 30 M; waveform energy 0.5–0.7% below ADM − M_f (junk, expected
  sign); 0305's kick from the waveform equals the metadata's (4.475e-4, 1.8° apart).
- The QNM value comes from the `qnm` package, not GRKit; a Leaver solver in GRKit is a possible next step.
