// Real waves for the lab and the film, by the numbers that were published for them.

const DEGREE = Math.PI / 180;

/**
 * GW170814, 14 August 2017, 10:30:43 UTC, the first that three detectors heard: Abbott et al., PRL 119, 141101 (2017), arXiv:1709.09660, table I and the text. Masses in Suns before the redshift, distance in millions
 * of parsecs, most likely position 03h 11m, −44° 57′, which stood over 73.0° W. The orbit's tilt could not be told, only that it was seen nearly from above or below: 150° is assumed. `worse` is how much noisier than their plans
 * the detectors were: with it Hanford, Livingston and Virgo hear the wave at the published signal-to-noise ratios, 9.7, 14.8 and 4.8.
 */
export const GW170814 = {
  name: "GW170814",
  wave: { heavy: 30.5, light: 25.3, spin: 0.06, mpc: 540, tilt: 150 * DEGREE, turn: 0, longitude: -72.97 * DEGREE, latitude: -44.95 * DEGREE, psi: 0, before: 0.18 },
  worse: { 0: 2.88, 1: 1.93, 2: 4.61 },
};
