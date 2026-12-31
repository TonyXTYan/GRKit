# The saved runs of the stellar collision lab

Three encounters of two stars, by a Newtonian smoothed-particle code: `labs/stellar/hydro/sph.cpp` on the source branches. The lab plays them at https://tonyxtyan.github.io/GRKit/lab/stellar/.

| Folder | Encounter |
|---|---|
| `headon` | two equal n = 1.5 polytropes, 40 000 particles each, head-on |
| `offaxis` | the same stars with 20 000 particles each, grazing |
| `unequal` | an n = 3 star of 20 000 particles and a smaller n = 1.5 star of 12 000 |

Each has 16 384 of its particles: `replay.json` with the times, the stars and how well energy was kept, `frames-*.bin.gz` with places, speeds, sizes and energies, and `static.bin.gz` with the star each particle came from and how deep it was. The format is in `labs/stellar/tools/pack_replay.py`, the commands behind each run in `labs/stellar/hydro/RUNS.md`, the method, its checks and its limits in `labs/stellar/hydro/README.md`.

They were made on 21 December 2026 and first published by [demo_stellar_collision](https://github.com/TonyXTYan/demo_stellar_collision). The files here are the ones of its commit f892895, byte for byte: `sha256sum -c SHA256SUMS`. MIT licence.
