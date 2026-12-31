# The stellar collision lab is GRKit's

Date: 31 Dec 2026. Status: decided by Tony ("Move the lab to GRKit"), built, in review.

One line: `labs/stellar/` is a lab with a page and code of its own, at `/lab/stellar/` and `/lab/stellar/merger/`.

- **Why here.** Its merger is GRKit's renderer and its remnant is Schwarzschild's exterior. SRKit's gravity is a patch to special relativity and has no place for either.
- **Newton's stays Newton's.** The gas and the tracers are Newtonian and are called so on the page, on the card and in `docs/labs.md`.
- **Not rewritten for `labs/kit/`.** The drawing, the solver, the playback and the checks are byte for byte those of demo_stellar_collision at f892895, but for addresses. `labs/stellar/site.mjs` writes its pages, called by `labs/tools/pages.mjs`.
- **An exception, on purpose:** `gr/gr.mjs` traces its own rays, though no other lab's script holds a formula of relativity. A second route is worth having, and `gr/grkit.test.mjs` holds it to GRKit's closed form.
- **The runs** are on `assets-only` in `media/stellar/`, 38 MB, so the present build places them. A Pages build fetches them each time.
- **The merger's engine** stays with the flight scene, `/demo_GRKit_first_person/` on the same host, four levels up from the page.
- **No embed page**, unlike the other labs. `docs/labs.md` says so.
- **The bar, the looks and the row of kits** are the shared pages. The pictures stay dark in every style: their colour scales start at black.
- **Not solved:** the photosphere late in each encounter. See "Limits of the photosphere" in `labs/stellar/hydro/README.md`.
