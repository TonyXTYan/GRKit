# Gas round two black holes, computed

- **Date:** 2 Jan 2027
- **Status:** gas that only falls, and a fluid with pressure and friction: both built and live. A view in 3D by the gas's own light, through the merger lab's rays: built and live (Tony, 2 Jan 2027: "can we have a 3d view too? how about all the doppler, brightness, lensing etc effects?").

**Asked:** "shall we add a numerical option for the binary merger where the accresction disks pull each other too? let's plan about the numerical diffculties, if it's computationally intensive, we should spin this off into a new lab" (Tony, 2 Jan 2027).

**Found**

- Discs do not noticeably pull at each other: a well-fed one weighs 1e-10 to 1e-8 of its hole. Each hole pulls at the other one's disc. So the gas moves in a given space, and one run holds for any density.
- The merger lab's space, two Kerr–Schild fields added up, errs by the other hole's potential, which is as large as the tide at the edge of a small disc. Small discs fell apart in it at 20 M. Paczyński and Wiita's Newtonian pull, as a second opinion, kept them. With each hole in the field of the other (`nested.rs`) they stay, and the Ricci tensor left near a hole is twenty times smaller.
- Gas that only falls has nothing to bring it inwards, so the ring stays behind when the holes fall together.
- As a fluid the small discs lose two thirds of their gas in 300 GM/c³, by spiral shocks, whatever the grid. The fluid agrees with eleven published codes on the torque of a ring of gas.
- The card's friction once had two slopes swapped. Maps and shares hid it. Only the comparison cell by cell showed it, so compare states and not pictures.
- When two holes merge, taking gas out round each half by itself left a hot crumb that ran away: it goes by Σm/r now.
- On Tony's Mac the 3D view stuttered at first. The gas was worked out in bursts, whenever the film ran out, and the clock went back to where the gas was. Now each picture has the same small share of the gas's steps, sent along with it, and the clock goes by how far the gas is.
- The bands in the light (Tony, 2 Jan 2027: "there seem to be some color gradient steps?") were whole steps of a ray, left out where their far end lay beyond the film although gas was still there. The film reaches further now and the gas thins out towards its edge.
- Gas that left the square grid at a corner came in again over a side, because the cells outside were copies of those inside. Nothing comes in now, and what leaves is counted.
- GRKit does the whole 3D view by itself in double precision (`trace_sheet`, `Film`). That found an error that made-up films had not: with the holes held apart, the card took the eye's turn for that of the holes, and the light was 5 to 13% off.
- The graphics card's maps are blurred and packed there: to bring the counts back and do it in JavaScript took 140 ms a picture.

- From above the lab began with gas that only falls, and in 3D it is always the fluid (Tony, 2 Jan 2027: "it seems this lab's 2D and 3D runs on different engines?"). Now it begins as the fluid, both views show one run, and gas that only falls is a comparison. A pick of 3D brings the fluid with it.

**Open**

- How good the space is at 2PN. It is complete at first order after Newton (SymPy, `FAL-2`) and measured against Einstein's equations, and no more.

**Seen on a real card:** Tony's Mac in Safari, the 3D view at 384 cells: 60 pictures a second (2 Jan 2027).

**Not tested:** other graphics cards, a phone.
