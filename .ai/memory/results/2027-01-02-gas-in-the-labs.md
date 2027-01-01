# Gas round the black holes of the lens and the merger labs

- **Date:** 2 Jan 2027
- **Status:** built, tested, in review

**Asked:** "and we update these black hole live visulation opersions to include the accretion disk too? maybe check the GR first person demo too as the accreation disk has been built there already." (Tony, 1 Jan 2027, of the merger and lens labs).

**Decided**

- Both discs are GRKit's own thin, opaque one (Novikov and Thorne, flux of Page and Thorne), not the first-person demo's. That one is a simulation's gas round a hole of spin 0.9, half transparent, with colours and a heat curve chosen by hand. The formula for the shift is the same in both; brightness and colour differ on purpose.
- The colour is that of a black body of gT, and the brightness (gT)⁴, of light of all colours. By visible light alone the cooler ring came out black.
- The lens needs no ray for a pixel: a plane through the hole cuts the disc in a line, so a table of the rays' ways at half turns answers for every crossing. The merger's rays are followed as before and stopped at the plane of the orbit.
- Round two holes nothing of the gas is computed but where orbits can be: to 0.9 of each Roche lobe, and outside a gap of twice the separation. The ring's edge stays where it began, because gas drifts in some sixty times more slowly than the holes fall. The lab says in the picture that pairs like GW150914 are expected to have no gas.
- Clumps are invented, each at the speed for its own radius, so that one sees the gas go round.
- Gas is on at first in both labs, with a control to leave it out; without it both pictures are what they were.
- WebGPU's net of rays gives way to a ray for each pixel on gas and at its edges: a third to four fifths of a ray a pixel.

**Measured:** docs/labs.md. Against the closed form for Kerr discs, the lens's crossings are within 2.4e-3 GM/c² for 99% and shifts within 8e-4; round the merger's last hole 3.6e-5 and 2.1e-6; round two holes, against the general integrator, 4.4e-3 and 3.2e-5 for 95%.

**Not tested:** a real graphics card and so any speed, Safari itself, a phone. That gas would lie as drawn round a pair is inferred from published simulations.
