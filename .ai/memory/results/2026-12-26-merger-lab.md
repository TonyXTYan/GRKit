# The merger lab, IMRPhenomD and a faster way to follow light past two holes

- **Date:** 26 Dec 2026
- **Status:** built, tested, merged into `claude/dev` (PR 28, 26 Dec 2026); its picture goes on in [a live version](2026-12-26-merger-live.md)

**Asked:** "How about the binary black hole mergers as a lab demo?" (Tony, 25 Dec 2026).

**Decided**

- The signal is IMRPhenomD (`grkit-methods/src/phenom_d.rs`): one closed form for any mass ratio up to 18 and aligned spins up to 0.85, small enough for a browser. An effective-one-body model needs an integration and more fitted terms; a surrogate needs megabytes of data;
  shipping SXS runs gives only their own masses. Two runs are shipped to lay over it.
- The picture is a separate, weaker claim (`coalescence.rs`): two added Kerr–Schild terms on the signal's orbit, turned into the remnant's over 30 M after the peak. It solves nothing between 10 M apart and then, and the lab says so in the window.
- Light is followed in x(t), pᵢ(t) with p_t from the null condition. No derivative by time is needed, and it takes about a hundredth of the arithmetic of differentiating all ten components.
- The sliders stop at ten to one, short of the model's 18, because (2, ±2) carries only three quarters of the energy there.
- What draws a lab's windows on a graphics card is now shared: `labs/parts/card.js`.

**Measured:** docs/methods.md §10 and §11, docs/labs.md. Worst of thirteen SXS runs: mismatch 3.2e-3 (SXS:BBH:0045). GW150914's remnant, energy and peak power within the published errors.

**Not tested:** a real graphics card, Safari itself, a phone, and the sound by ear. That the model holds between the runs it was compared with is inferred.
