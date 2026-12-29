// What the intro's picture claims, worked out a second way: node site/intro/check.mjs
import assert from "node:assert/strict";
import { createRequire } from "node:module";
const { T, G, UP, LAND, HANG, applePlace, profile, slope, step, point, DS, on, through, SIZE, THROAT, HOLE, bore, feet, onto, FROM, MAY, start } = createRequire(import.meta.url)("./apple.js");
const { sin, cos, PI, hypot, abs, sqrt } = Math;

const at = ([th, ph]) => point(th, ph);
const less = (a, b) => a.map((x, i) => x - b[i]), dot = (a, b) => a.reduce((s, x, i) => s + x * b[i], 0), far = (a, b) => hypot(...less(a, b));

// The film's story, and the ones at the corners of what someone who plays with it may choose (live.js).
for (const from of [FROM, ...MAY[0].flatMap((low) => MAY[1].map((apart) => [low, apart]))]) {
  const { PATH, MEET, NEAR, FAR, TUNNEL, ROUND, THROUGH, EACH, WALKS } = start(from);

  // 1. The ants' paths are geodesics. Clairaut's r sin(psi) stays the same along them, and, without the equations that were integrated, the curve
  //    in space bends only along the surface's normal.
  const clairaut = PATH.map(([th, , psi]) => profile(th)[0] * sin(psi));
  const drift = Math.max(...clairaut.map((c) => abs(c - clairaut[0])));
  assert.ok(drift < 1e-6, `Clairaut's constant drifts by ${drift}`);
  let sideways = 0, bend = 0;
  for (let i = 1; i < PATH.length - 1; i++) {
    const [a, b, c] = [PATH[i - 1], PATH[i], PATH[i + 1]].map(at), turn = b.map((x, k) => (a[k] - 2 * x + c[k]) / DS ** 2), go = less(c, a).map((x) => x / 2 / DS);
    const [dr, dz] = slope(PATH[i][0]), l = hypot(dr, dz), ph = PATH[i][1], n = [-dz / l * sin(ph), dz / l * cos(ph), dr / l];
    const across = [go[1] * n[2] - go[2] * n[1], go[2] * n[0] - go[0] * n[2], go[0] * n[1] - go[1] * n[0]];
    sideways = Math.max(sideways, abs(dot(turn, across)));
    bend = Math.max(bend, hypot(...turn));
  }
  assert.ok(sideways < 1e-3 * bend, `the path bends sideways by ${sideways} against ${bend}`);

  // 2. They set off parallel, both square to the geodesic that joins them: a quarter turn from the one's heading is a way straight to the other, which
  //    arrives as square as it left. The film's two show it too: at first the distance between them, in a straight line, doesn't change. They meet all the same.
  let y = [PATH[0][0], PATH[0][1], PATH[0][2] + PI / 2];
  while (y[1] > -PATH[0][1]) y = step(y, 1e-3);
  assert.ok(abs(y[0] - PATH[0][0]) < 2e-3 && abs(y[2] - (3 * PI - PATH[0][2] - PI / 2)) < 4e-3, `square to one line at both ends: ${y} from ${PATH[0]}`);
  const gap = PATH.map(([th, ph]) => 2 * profile(th)[0] * sin(ph));
  if (from === FROM) assert.ok(abs(gap[1] - gap[0]) < 0.02 * DS && gap.every((g, i) => i < 2 || g < gap[i - 1]), "at first as far apart as they were, and then ever closer");
  assert.ok(abs(gap.at(-1)) < 2 * DS, "they meet");

  // 3. The way through is shorter than any way round. The shortest way round is found by setting off from the near mouth in every direction.
  let round = Infinity;
  for (let k = 0; k <= 900; k++) {
    let y = [NEAR, 0, (PI * k) / 900], s = 0;
    while (s < 5 && y[1] < PI && y[0] > 0.02 && y[0] < PI - 0.02) { y = step(y, 0.01); s += 0.01; if (far(at(y), at([FAR, PI])) < 0.02) round = Math.min(round, s); }
  }
  for (const over of [[0, NEAR, 0, FAR], [NEAR, PI, FAR, PI]]) {     // and the two ways along the meridian, over the stem and under
    let s = 0;
    for (let i = 0; i < 4000; i++) for (const [a, b] of [[over[0], over[1]], [over[2], over[3]]]) s += (hypot(...slope(a + ((b - a) * (i + 0.5)) / 4000)) * (b - a)) / 4000;
    round = Math.min(round, s);
  }
  assert.ok(TUNNEL.length < 0.87 * round, `through: ${TUNNEL.length}, round: ${round}`);
  //    The ant outside takes a geodesic from where it stands to the far mouth. Both go equally far, so equally fast: the first is out by then, and they
  //    stand head to head. The first one's way is measured along its points, not along the tunnel's curve.
  const outside = (ROUND.length - 1) * DS, turning = ROUND.map(([th, , psi]) => profile(th)[0] * sin(psi));
  assert.ok(turning.every((c) => abs(c - turning[0]) < 1e-6) && far(at(ROUND.at(-1)), at([FAR, PI])) < 0.01, "a geodesic, to the far mouth");
  assert.ok(THROUGH.length < 0.75 * outside && THROUGH.length < 0.95 * round, `through ${THROUGH.length}, outside ${outside}`);
  let gone = 0;
  for (let i = 1; i <= 4000; i++) gone += far(through((EACH * i) / 4000).p, through((EACH * (i - 1)) / 4000).p);
  assert.ok(abs(gone - EACH) < 0.01, `the first ant goes ${gone} while the other goes ${EACH}`);
  const meeting = on(ROUND, EACH), apart = far(through(EACH).p, point(meeting.th, meeting.ph));
  assert.ok(abs(apart - SIZE) < 0.02 && EACH > THROUGH.length + HOLE, `they stop ${apart} apart, outside`);

  // 4. The tunnel is as wide as Ellis's: r(l)^2 = b^2 + (k l)^2, narrowest in its middle and as wide as the hole at both ends.
  assert.ok(abs(bore(0) - HOLE) < 1e-9 && abs(bore(TUNNEL.length) - HOLE) < 1e-9 && abs(bore(TUNNEL.length / 2) - THROAT) < 1e-9);

  //    The first ant walks on its wall, along a geodesic of dl^2 + r^2 da^2. Along one, a line from rim to rim is as short as it can be with its ends held: a bump
  //    to either side makes it longer, by as much on the one side as on the other.
  const { h, turn } = THROUGH, m = 4000, dl = TUNNEL.length / m, bumped = (k) => {
    let long = 0, a = 0;
    for (let i = 0; i < m; i++) { const l = (i + 0.5) * dl, r = bore(l), da = h / r / sqrt(r * r - h * h) + k * PI / TUNNEL.length * cos(PI * l / TUNNEL.length); a += da * dl; long += hypot(1, r * da) * dl; }
    return [long, a];
  };
  const [least, across] = bumped(0), [more, less1] = [bumped(0.1)[0] - least, bumped(-0.1)[0] - least];
  assert.ok(abs(across - abs(turn)) < 1e-3 && more > 0 && less1 > 0 && abs(more - less1) < 0.02 * more, `round the tunnel by ${across} of ${turn}; bumps cost ${more} and ${less1}`);

  // 5. No foot slides. While one stands, it stays where it is, on the apple or on the tunnel's wall and off the holes, however the body moves over it; three or
  //    more stand at any time, and all six when the ant does.
  const ground = (p) => { const [th, ph] = onto(p), up = far(p, point(th, ph)), { p: q, s, length } = TUNNEL; let in_ = 9; for (let i = 0; i < q.length; i++) in_ = Math.min(in_, abs(hypot(p[0], p[1] - q[i][0], p[2] - q[i][1]) - bore(s[i]))); return Math.min(up, in_); };
  let steps = 0;
  for (const walk of WALKS) {
    const end = walk.stops.at(-1); let was = null;
    for (let i = 0; i <= 3000; i++) {
      const now = feet(walk, (end * i) / 3000, SIZE);
      assert.ok(now.filter((f) => !f.up).length >= 3, "three feet stand");
      now.forEach((f, k) => { if (f.up) { steps += was && !was[k].up; return; } if (was && !was[k].up) assert.ok(far(f.at, was[k].at) < 1e-9, `a foot slides by ${far(f.at, was[k].at)}`); else assert.ok(ground(f.at) < 0.02, `a foot stands ${ground(f.at)} off the ground at ${(end * i) / 3000} of ${walk.stops}`); });
      was = now;
    }
    for (const q of walk.stops) assert.ok(feet(walk, q, SIZE).every((f) => !f.up), `all six stand at ${q}`);
  }

  console.log(`From ${from[0].toFixed(2)} and ${from[1].toFixed(2)}: the ants walk ${(PATH.length * DS).toFixed(2)} radii along geodesics (Clairaut's constant to ${drift.toExponential(0)}), from ${gap[0].toFixed(2)} apart to 0, and meet ${(MEET * 180 / PI).toFixed(0)}° from the stem.`);
  console.log(`  To the rim of the far mouth, through the apple: ${THROUGH.rise.toFixed(2)} radii; round it, for the other ant: ${(outside - HOLE).toFixed(2)}. Between the mouths, the tunnel is ${TUNNEL.length.toFixed(2)} long, and the shortest way round ${round.toFixed(2)}. ${steps} steps, and no foot slides.`);
}

// 6. The apple falls, and rises off the head, with one constant acceleration, until the picture slows down.
for (const [a, b] of [[T.drop + 0.01, T.bonk - 0.03], [T.bonk + 0.01, T.bonk + 2 * UP / G - 0.03]]) for (let t = a; t < b; t += 0.01) {
  const y = [0, 0.01, 0.02].map((d) => applePlace(t + d));
  assert.ok(abs((y[0] - 2 * y[1] + y[2]) / 1e-4 - G) < 1e-4 * G, `at ${t}`);
}
const left = [0, 1, 2, 3, 4].map((i) => applePlace(T.drop + (i / 4) * (T.bonk - 1e-9 - T.drop))), gaps = [1, 2, 3, 4].map((i) => left[i] - left[i - 1]);
for (const i of [1, 2, 3]) assert.ok(abs(gaps[i] / gaps[0] - (2 * i + 1)) < 1e-6, "the outlines that it leaves are 1 : 3 : 5 : 7 apart");
assert.ok(UP < sqrt(2 * G * (LAND - HANG[1])), "and it bounces less high than it fell");
