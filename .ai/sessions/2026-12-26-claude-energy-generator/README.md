# A game among the labs: the energy generator

26 December 2026. [Pull request 23](https://github.com/TonyXTYan/GRKit/pull/23) into `claude/dev`, which publishes the page.

- **Built:** Penrose's process with light as a game. `crates/grkit-web/src/generator.rs` has the capsules, the split and who gets away; `labs/parts/station.js` has the rules.
- **Checked:** SymPy, 40-digit sums against the compiled code, a search over all directions, and a whole game drained again at 40 digits. The derivation and the table are in [`docs/labs.md`](../../../docs/labs.md).
- **Found in review and mended:** a setting that never reached the simulation; the weaker flash escaping alone was booked as a lost convoy; the energy emitted, the energy returned and the upper bound were told as one number; the game's own end was told as a law of nature; and light on the critical ray counted as escaping.
- **Lesson.** Say of every "most" whether it is reached, and by which process.
