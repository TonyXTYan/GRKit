# SXS data in this folder

These files are derived from the SXS Collaboration's catalogue of binary black-hole simulations (SpEC), licensed
under the Creative Commons Attribution 4.0 International licence (CC BY 4.0,
https://creativecommons.org/licenses/by/4.0/). They are **modified**: a subset of the strain modes and horizon
quantities, resampled more coarsely, with derived checks added. They are not the catalogue's data products; use the
original records for science.

| run | Zenodo record (DOI) | resolution used | compared against |
|---|---|---|---|
| SXS:BBH:0180 (equal masses, no spin) | 10.5281/zenodo.13159590 | Lev4 | Lev3 |
| SXS:BBH:0305 (q = 1.22, χ = +0.33, −0.44, aligned) | 10.5281/zenodo.13182440 | Lev6 | Lev5 |

Cite: the SXS Collaboration catalogue (M. Boyle et al., Class. Quantum Grav. 36, 195006 (2019)) and each run by
its DOI, with the papers its metadata lists (`simulation_bibtex_keys`: Lovelace:2016uwp for SXS:BBH:0305; the
catalogue's BibTeX file resolves them).

Made by `tools/sxs/sxs_import.py` on 21 Dec 2026 (sxs 2026.0.8, qnm 0.4.4).
