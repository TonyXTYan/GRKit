# Gas round two black holes, computed

- **Date:** 2 Jan 2027
- **Status:** first stage built, in review. A fluid with pressure and a picture by the gas's own light are planned.

**Asked:** "shall we add a numerical option for the binary merger where the accresction disks pull each other too? let's plan about the numerical diffculties, if it's computationally intensive, we should spin this off into a new lab" (Tony, 2 Jan 2027).

**Found**

- Discs do not noticeably pull at each other: a well-fed one weighs 1e-10 to 1e-8 of its hole. Each hole pulls at the other one's disc. So the gas moves in a given space, and one run holds for any density.
- The merger lab's space, two Kerr–Schild fields added up, errs by the other hole's potential, which is as large as the tide at the edge of a small disc. Small discs fell apart in it at 20 M. Paczyński and Wiita's Newtonian pull, as a second opinion, kept them. With each hole in the field of the other (`nested.rs`) they stay, and the Ricci tensor left near a hole is twenty times smaller.
- Gas that only falls has nothing to bring it inwards, so the ring stays behind when the holes fall together.
- The graphics card's maps are blurred and packed there: to bring the counts back and do it in JavaScript took 140 ms a picture.

**Open**

- The fluid's grid and steps, after a run on a real graphics card has been timed.
- How good the space is at 2PN. It is complete at first order after Newton (SymPy, `FAL-2`) and measured against Einstein's equations, and no more.

**Not tested:** a real graphics card, Safari, a phone.
