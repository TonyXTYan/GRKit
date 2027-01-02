// The numbers that a visitor reads, held to sums done here another way: plain quadratures and textbook formulas that share no code with GRKit.
// GRKit's own tests of what the labs ask of it are crates/grkit-web/tests. Needs labs/grkit.wasm: labs/tools/build_wasm.sh.
//     node --test labs/tests/numbers.test.mjs labs/tests/site.test.mjs

import { test } from "node:test";
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import "./page.mjs";
import { demos, find } from "../all.js";
import { Recorder, themes } from "../kit/draw.js";
import { between } from "../parts/trip-chart.js";
import * as gr from "../kit/gr.js";
import { BRIGHT, LOOK, gasLight, meeting } from "../parts/gas.js";
import { COLUMN, ENDS, gathering, thinned } from "../parts/haze.js";
import { paint } from "../parts/lens-view.js";
import { Run } from "../kit/run.js";
import { Station } from "../parts/station.js";
import { Units } from "../kit/units.js";

const DEGREE = Math.PI / 180;
const start = (name, params = {}, t = 0) => {
  const run = new Run(find(name), params, { seed: 1 });
  run.seek(t);
  return run;
};
const told = (run) => run.demo.tell(run.frame, run.params);
const row = (run, title) => told(run).rows.find(([name]) => name.startsWith(title))?.[1] ?? null;
/** Every number in a text, with a true minus sign read as one. */
const numbers = (text) => (text.replaceAll("−", "-").replaceAll(",", "").match(/-?\d+(\.\d+)?/g) ?? []).map(Number);
const near = (a, b, by, what = "") => assert.ok(Math.abs(a - b) <= by, `${what} ${a} is not ${b} to ${by}`);
/** Midpoint sums over a smooth, even and periodic integrand: from 0 to π they converge faster than any power of 1/n. */
const over = (f, n = 4000) => {
  let sum = 0;
  for (let i = 0; i < n; i++) sum += f(((i + 0.5) * Math.PI) / n);
  return (sum * Math.PI) / n;
};

// --- orbits. With G = c = M = 1 and u = 1/r, a throw at speed v and angle α gives E = γ√(1 − 2/r), L = rγ v sin α, and
//     (du/dφ)² = 2u³ − u² + 2u/L² + (E² − 1)/L² = 2(u − u₁)(u₂ − u)(u₃ − u), where the three roots add up to ½.
function schwarzschild(r, v, alpha) {
  const g = 1 / Math.sqrt(1 - v * v);
  const [E, L] = [g * Math.sqrt(1 - 2 / r), r * g * v * Math.sin(alpha)];
  const f = (u) => 2 * u ** 3 - u * u + (2 * u + E * E - 1) / (L * L);
  const root = (a, b) => {
    for (let i = 0; i < 200; i++) {
      const m = (a + b) / 2;
      if (f(a) * f(m) <= 0) b = m;
      else a = m;
    }
    return (a + b) / 2;
  };
  // f' = 0 at (1 ± √(1 − 12/L²))/6, and the roots lie between and beyond
  const s = Math.sqrt(1 - 12 / (L * L));
  const [low, high] = [(1 - s) / 6, (1 + s) / 6];
  const [u1, u2] = [root(0, low), root(low, high)];
  const u3 = 0.5 - u1 - u2;
  const at = (chi) => (u1 + u2) / 2 - ((u2 - u1) / 2) * Math.cos(chi);
  const turn = 2 * over((chi) => 1 / Math.sqrt(2 * (u3 - at(chi))));
  const period = 2 * over((chi) => E / (L * at(chi) ** 2 * (1 - 2 * at(chi))) / Math.sqrt(2 * (u3 - at(chi))));
  return { E, L, near: 1 / u2, far: 1 / u1, advance: turn - 2 * Math.PI, period };
}

test("orbits: the rosette's turn, its ends and its time are those of the textbook integrals", () => {
  for (const [distance, speed, heading] of [[20, 0.2, 90], [18, 0.2001, 90], [30, 0.17, 60], [12, 0.3, 100]]) {
    const run = start("orbits", { distance, speed, heading, spin: 0 }, 50);
    const it = schwarzschild(distance, speed, heading * DEGREE);
    const { readings } = run;
    near(readings.energy, it.E, 1e-12);
    near(readings.momentum, it.L, 1e-11);
    near(readings.near, it.near, 1e-8 * it.near);
    near(readings.far, it.far, 1e-8 * it.far);
    near(readings.advance, it.advance, 1e-7);
    near(readings.period, it.period, 1e-6 * it.period);
    near(numbers(told(run).figure[0])[0], it.advance / DEGREE, 0.051, "the figure");
    const [closest, , farthest] = numbers(row(run, "Closest and farthest")); // between them stands the 2 of GM/c²
    near(closest, it.near, 0.0051);
    near(farthest, it.far, 0.0051);
    // Einstein's 6π/p, with p from the two ends of the orbit
    const wide = (2 * it.near * it.far) / (it.near + it.far);
    assert.ok(numbers(row(run, "Einstein"))[0] < it.advance / DEGREE, "the first term falls short of the whole");
    near(numbers(row(run, "Einstein"))[0], (6 * Math.PI) / wide / DEGREE, 0.051);
  }
});

test("orbits: whatever has less energy than at rest far away is kept, however far out it goes", () => {
  for (const [distance, speed, heading] of [[20, 0.31, 90], [20, 0.313, 90], [60, 0.17, 90]]) {
    const run = start("orbits", { distance, speed, heading, spin: 0 });
    const it = schwarzschild(distance, speed, heading * DEGREE);
    assert.ok(it.E < 1 && it.far > 350);
    assert.equal(run.readings.end, "round", `${distance} at ${speed}`);
    near(Math.max(...run.frame.path.r), it.far, 2e-3 * it.far);
    near(run.readings.far, it.far, 1e-7 * it.far);
    assert.doesNotMatch(told(run).story, /does not come back/);
  }
  // straight out: it falls back in from 1/r = (1 − E²)/2
  const up = start("orbits", { distance: 20, speed: 0.31, heading: 0 });
  assert.equal(up.readings.end, "swallowed");
  near(Math.max(...up.frame.path.r), 2 / (1 - up.readings.energy ** 2), 0.5);
  // the escape speed is Newton's, √(2/r), and just below it nobody waits for the turn
  const [least, most] = [start("orbits", { distance: 20, speed: 0.316 }), start("orbits", { distance: 20, speed: 0.317 })];
  assert.ok(least.readings.energy < 1 && /turns back in the end/.test(told(least).story));
  assert.ok(most.readings.energy > 1 && /does not come back/.test(told(most).story));
});

test("orbits: the path that is drawn turns by that much between its closest points", () => {
  const { path } = start("orbits", { distance: 20, speed: 0.2, heading: 90, spin: 0 }).frame;
  const lows = [];
  for (let i = 1; i < path.n - 1; i++) {
    if (path.r[i] < path.r[i - 1] && path.r[i] <= path.r[i + 1]) {
      const [a, b, c] = [path.r[i - 1], path.r[i], path.r[i + 1]]; // the lowest point of the parabola through three
      const [p, q, s] = [path.far[i - 1], path.far[i], path.far[i + 1]];
      lows.push(q - 0.5 * ((q - p) ** 2 * (b - c) - (q - s) ** 2 * (b - a)) / ((q - p) * (b - c) - (q - s) * (b - a)));
    }
  }
  assert.ok(lows.length > 5);
  for (let i = 1; i < lows.length; i++) near(lows[i] - lows[i - 1] - 2 * Math.PI, schwarzschild(20, 0.2, Math.PI / 2).advance, 2e-3);
});

test("orbits: the dotted orbit is Newton's, also for a ship thrown straight out, straight in or not at all", async () => {
  for (const [r, speed, degrees] of [[20, 0.2, 90], [20, 0.25, 40], [20, 0.25, -130], [20, 0.2, 0], [20, 0.2, 180], [12, 0, 180], [20, 0.4, 20], [20, Math.sqrt(0.1), 75], [20, 0.5, 0]]) {
    const heading = degrees * DEGREE;
    const reach = 45;
    const flat = gr.newton({ a: 0, r, speed, heading }, reach, 1201);
    const points = Array.from({ length: 1201 }, (_, i) => [flat[2 * i], flat[2 * i + 1]]);
    const off = (x, y) => Math.min(...points.slice(1).map(([bx, by], i) => { // from the nearest piece of the line
      const [ax, ay] = points[i];
      const [dx, dy] = [bx - ax, by - ay];
      const s = Math.min(Math.max(((x - ax) * dx + (y - ay) * dy) / (dx * dx + dy * dy || 1), 0), 1);
      return Math.hypot(ax + s * dx - x, ay + s * dy - y);
    }));
    // the same throw by Newton's law alone, in small steps of leapfrog
    let [x, y, u, w] = [r, 0, speed * Math.cos(heading), speed * Math.sin(heading)];
    let far = 0;
    for (let i = 0, h = 0.02; i < 40000; i++) {
      const pull = (h / 2) / Math.hypot(x, y) ** 3;
      [u, w] = [u - pull * x, w - pull * y];
      [x, y] = [x + h * u, y + h * w];
      const back = (h / 2) / Math.hypot(x, y) ** 3;
      [u, w] = [u - back * x, w - back * y];
      const d = Math.hypot(x, y);
      if (d < 0.5 || d > 0.98 * reach) break;
      far = Math.max(far, d);
      if (i % 500 === 0) assert.ok(off(x, y) < 0.01, `${[r, speed, degrees]}: ${x}, ${y} is off the line by ${off(x, y)}`);
    }
    const top = 1 / (1 / r - speed ** 2 / 2); // how far one thrown straight out gets
    if (degrees === 0 || degrees === 180) near(Math.max(...points.map((p) => Math.hypot(...p))), top > 0 ? top : reach, 1e-6 * reach);
    assert.ok(points.every((p) => p.every(Number.isFinite)));
  }
});

test("orbits: the innermost stable orbit is Bardeen, Press and Teukolsky's, and a tap decides there", () => {
  for (const spin of [0, 0.3, 0.7, 0.95]) {
    const z1 = 1 + Math.cbrt(1 - spin * spin) * (Math.cbrt(1 + spin) + Math.cbrt(1 - spin));
    const z2 = Math.sqrt(3 * spin * spin + z1 * z1);
    for (const [heading, sign] of [[90, -1], [-90, 1]]) {
      const run = start("orbits", { spin, heading, distance: 20, speed: 0.2 });
      near(numbers(row(run, "Innermost stable orbit"))[0], 3 + z2 + sign * Math.sqrt((3 - z1) * (3 + z1 + 2 * z2)), 0.0051);
    }
  }
  assert.equal(start("orbits", { distance: 6, speed: 0.5 }).readings.end, "round");
  assert.equal(start("orbits", { distance: 6, speed: 0.495 }).readings.end, "swallowed");
  assert.equal(start("orbits", { distance: 20, speed: 0.9 }).readings.end, "away");
});

test("orbits: dropped from rest it falls along a cycloid, and by a faraway clock it never arrives", () => {
  const r0 = 12;
  const eta = Math.acos(4 / r0 - 1);
  const fall = Math.sqrt(r0 ** 3 / 8) * (eta + Math.sin(eta)); // its own time down to r = 2
  const own = start("orbits", { distance: r0, speed: 0, heading: 180 }, 5);
  near(numbers(told(own).figure[0])[0], fall, 0.051);
  near(own.readings.rate, (1 - 2 / own.readings.r) / Math.sqrt(1 - 2 / r0), 2e-3, "the clock's rate");
  own.seek(own.end);
  assert.ok(own.readings.r < 1 && row(own, "Its clock runs").startsWith("no rate"));
  const far = start("orbits", { distance: r0, speed: 0, heading: 180, clock: "far" });
  far.seek(far.end);
  assert.ok(far.readings.r >= 2 && far.readings.r < 2.001 && far.readings.t > 40, `${far.readings.r} at ${far.readings.t}`);
  assert.match(told(far).story, /never gets in/);
});

test("orbits: times and lengths for a hole of so many Suns", () => {
  const [km, seconds] = [1.476625, 4.925491e-6]; // GM☉/c² and GM☉/c³
  const run = start("orbits", {});
  near(numbers(row(run, "For a hole of"))[0], (run.readings.period * 4.3e6 * seconds) / 3600, 0.051);
  const { demo, frame, params } = start("orbits", { distance: 20, speed: 0.9 });
  const said = (scale) => Object.fromEntries(demo.tell(frame, params, new Units(demo, { system: "si", scale }).say).rows.filter(([, it]) => it));
  assert.equal(said("ten")["Distance now"], `${Math.round(200 * km)} km`);
  assert.equal(said("sgr")["Distance now"], `${((20 * 4.3e6 * km) / 1e8).toFixed(2)} × 10⁸ km`);
  assert.equal(said("ten")["For a hole of 4.3 million Suns"], undefined, "the numbers are for the hole that was picked");
  const { length, time, speed } = demo.units.scales[1].in.si;
  near(length.by, 10 * km, 1e-4);
  near(time.by, 10 * seconds, 1e-9);
  near(length.by / time.by, speed.by, 1e-6, "light goes a GM/c² in a GM/c³");
});

test("in SI a lab says the same with other words", () => {
  for (const [name, params] of [["orbits", {}], ["orbits", { speed: 0 }], ["orbits", { distance: 12, speed: 1 / Math.sqrt(10) }], ["orbits", { speed: 0.9 }], ["lens", {}], ["trip", {}]]) {
    const { demo, frame, params: p } = start(name, params);
    for (const { id } of demo.units.scales) {
      const units = new Units(demo, { system: "si", scale: id });
      const { figure, rows } = demo.tell(frame, p, units.say);
      const set = Object.entries(demo.params).filter(([, it]) => it.of).map(([key, it]) => units.text(it, p[key], p));
      for (const text of [...figure, ...rows.map(([, it]) => it), ...set]) if (text) assert.doesNotMatch(text, /GM|\\,c\$|light-second|times light|NaN|undefined/, `${name}, ${id}`);
    }
  }
});

// --- the lens. With b = r sin θ/√(1 − 2/r), light goes by (du/dφ)² = 1/b² − u² + 2u³, and turns where that is 0
function sweep(r, theta) {
  const b = (r * Math.sin(theta)) / Math.sqrt(1 - 2 / r);
  // the turning point from r₀ as in Weinberg: 1/b² = u₂²(1 − 2u₂)
  let [lo, hi] = [0, 1 / 3];
  for (let i = 0; i < 200; i++) {
    const m = (lo + hi) / 2;
    if (m * m * (1 - 2 * m) < 1 / (b * b)) lo = m;
    else hi = m;
  }
  const u2 = (lo + hi) / 2;
  // u = u₂ sin ψ takes the root out of the end point. What is left of the cubic is divided by hand.
  const angle = (from) => {
    const n = 20000;
    let sum = 0;
    const [a, z] = [Math.asin(Math.min(from / u2, 1)), Math.PI / 2];
    for (let i = 0; i < n; i++) {
      const s = Math.sin(a + ((i + 0.5) * (z - a)) / n);
      sum += 1 / Math.sqrt(1 - (2 * u2 * (1 + s + s * s)) / (1 + s));
    }
    return (sum * (z - a)) / n;
  };
  return angle(0) + (theta < Math.PI / 2 ? 1 : -1) * angle(1 / r);
}

test("lens: a galaxy is shown where its light really arrives, on both sides, and as bright", () => {
  for (const [distance, x, y] of [[40, 7, 2.5], [40, 20, -9], [12, 10, 4], [120, 3, 0]]) {
    const run = start("lens", { distance, x, y, drift: "off" });
    const { off, first, second, shadow, brighter, ring } = run.readings;
    // seen at θ, it lies at β = π − sweep from the hole, and at −β for the light that comes round the far side
    near(Math.PI - sweep(distance, first * DEGREE), off * DEGREE, 1e-6, "first image");
    near(sweep(distance, second * DEGREE) - Math.PI, off * DEGREE, 1e-6, "second image");
    near(sweep(distance, ring * DEGREE), Math.PI, 1e-6, "ring");
    near(Math.sin(shadow * DEGREE), (Math.sqrt(27) / distance) * Math.sqrt(1 - 2 / distance), 1e-12, "the shadow's edge");
    const gain = (theta) => {
      const d = 1e-4;
      return (Math.sin(theta) * 2 * d) / Math.abs(sweep(distance, theta + d) - sweep(distance, theta - d)) / Math.sin(off * DEGREE);
    };
    near(brighter, gain(first * DEGREE) + gain(second * DEGREE), 2e-4 * brighter, "how bright");
    const shown = numbers(row(run, "Its images"));
    near(shown[0], first, 0.051);
    near(shown[1], second, 0.051);
    near(numbers(told(run).figure[0])[0], 2 * ring, 0.051);
  }
  const lined = start("lens", { x: 0, y: 0, drift: "off" });
  assert.match(told(lined).story, /ring/);
  assert.match(row(lined, "Its images"), /all round/);
});

test("lens: the table that the shader reads is the closed form, and the closed form is the quadrature", () => {
  for (const r of [8, 40, 120]) {
    const lens = gr.lens(r);
    let worst = 0;
    for (let k = 5; k < 400; k++) { // from e⁻¹⁷·⁵ of the way on, where the table begins to be read
      const theta = lens.edge + (Math.PI - lens.edge) * (k / 400) ** 4;
      worst = Math.max(worst, Math.abs(gr.betaOf(lens, theta) - gr.beta(r, theta)));
      if (k % 80 === 0) near(gr.beta(r, theta), Math.PI - sweep(r, theta), 1e-5, `β at ${theta}`);
    }
    assert.ok(worst < 1.3e-4, `the table is off by ${worst}`);
  }
});

// --- the trip: far from the bubble light goes straight and at 1, which is enough to say when most of it left
test("trip: the clocks that each witness sees are those that straight light allows", () => {
  const [v, length] = [2, 16];
  const eye = (end) => [end === "origin" ? -5 : length + 5, -2.5, 0.5];
  const ship = (x) => [x, 0, 0];
  const far = (a, b) => Math.hypot(...a.map((c, i) => c - b[i]));
  const run = start("trip", { v, length, show: "all" });
  const { stop } = run.frame;
  near(stop, length / v + 2, 0.35, "about as long as the cruise and the two ramps take");
  for (const t of [3, 6, 14, 24, 33]) {
    run.seek(t);
    const now = run.frame.t;
    const { readings: seen } = run;
    for (const end of ["origin", "destination"]) {
      const left = seen[`${end}_ship`];
      if (left === undefined || (left > 0 && left < stop)) continue;
      const [first, again] = [now - far(eye(end), ship(0)), now - far(eye(end), ship(length))];
      if (end === "destination" && first < 0 && again > stop) assert.match(told(run).story, /twice/);
      else near(left, left <= 0 ? first : again, 0.92, `${end} at ${now}`); // no part of the ship is more than 0.9 from its middle
    }
  }
});

test("trip: under way the ship is seen slowed by 1 + v from behind, and the destination in fast motion from aboard", () => {
  for (const v of [2, 3]) {
    const run = start("trip", { v, length: 24, show: "all" });
    // light from a ship that recedes at v comes slowed by 1 + v, whatever v is
    run.seek(2 + 5 + (24 / v) * (1 + v) * 0.6);
    const cruise = run.readings;
    assert.ok(cruise.origin_ship > 2 && cruise.origin_ship < run.frame.stop - 2);
    near(cruise.origin_ship_g, 1 / (1 + v), 0.03, "from the origin");
    // from aboard, light from ahead meets the ship at 1 + v times the rate at which it left, a little less for one off to the side
    run.seek(3);
    assert.ok(run.readings.ahead_destination_g > 0.9 * (1 + v) && run.readings.ahead_destination_g < 1 + v, `${run.readings.ahead_destination_g}`);
    run.seek(6);
    assert.ok((run.readings.astern_origin_g ?? 0) < 0.005, "what little light keeps up from behind is reddened to nothing");
    assert.equal(row(run, "The origin's clock"), "not seen");
  }
  const slow = start("trip", { v: 0.8, length: 16, show: "all" }, 8);
  assert.ok(slow.readings.astern_origin !== undefined, "below the speed of light it does");
});

test("trip: the ship is at the destination while its old light still shows it waiting, and is never seen to come", () => {
  for (const [v, length] of [[2, 16], [4, 24]]) {
    const run = start("trip", { v, length, show: "destination" });
    let both = 0;
    for (let t = 0; t < run.end; t += 0.25) {
      run.seek(t);
      const { ship } = run.frame.seen.destination;
      if (!ship) continue;
      if (ship.first < 0 && ship.last > run.frame.stop) both++;
      // what is seen left before the trip, or at its very end when the bubble has slowed down below the speed of light
      if (ship.last < run.frame.stop - 3) assert.ok(ship.last <= 0.1, `${ship.last}`);
    }
    assert.ok(both >= 4, `seen twice for ${both / 4}`);
  }
});

// Light on the axis by a sum of its own: dx/dt = ±1 + v(t) f, with the wall's f = q⁴(35 − 84q + 70q² − 20q³), q = (1.5 − |X|)/0.5, and the speed v(10s³ − 15s⁴ + 6s⁵) up and down in 2 s
function walked(v, length, sent, to, way, x = null) {
  const stop = length / v + 2;
  const speed = (t) => {
    const s = Math.min(Math.max(Math.min(t, stop - t) / 2, 0), 1);
    return v * s ** 3 * (10 - 15 * s + 6 * s * s);
  };
  const f = (r) => {
    const q = Math.min(Math.max((1.5 - Math.abs(r)) / 0.5, 0), 1);
    return q ** 4 * (35 - 84 * q + 70 * q * q - 20 * q ** 3);
  };
  const dt = 5e-4;
  let [t, ship] = [0, 0];
  const go = () => { // the ship's own way, by the middle of each step
    ship += speed(t + dt / 2) * dt;
    t += dt;
  };
  while (t < sent) go();
  x ??= ship;
  const from = Math.sign(x - ship);
  for (;;) {
    const a = way + speed(t) * f(x - ship);
    const half = [x + (a * dt) / 2, ship + (speed(t + dt / 4) * dt) / 2];
    x += (way + speed(t + dt / 2) * f(half[0] - half[1])) * dt;
    go();
    if (to === "ship" ? Math.sign(x - ship) !== from : way * (x - to) >= 0) return t;
    if (t > 200) return NaN;
  }
}
test("trip: the pings in the chart meet their mirrors and come back when a sum of its own says, and none does while the ship outruns light", () => {
  for (const [v, length] of [[2, 16], [0.8, 16], [4, 24]]) {
    const { pings, stop, end } = start("trip", { v, length, show: "chart" }).frame;
    for (const [who, mirror, way] of [["ahead", length + 5, 1], ["back", -5, -1]]) {
      const list = pings[who];
      assert.ok(list.length > 10 && list[0].sent === 0);
      for (const { sent, met, back } of list.slice(0, 7)) {
        // light that was held in the wall comes out within a hair of a second, whenever it went in
        const there = walked(v, length, sent, mirror, way);
        if (there > end) assert.ok(Number.isNaN(met), `${v} ${who} ${sent}: ${met}, ${there}`);
        else near(met, there, 0.01, `${v} ${who} ${sent} out`);
        const again = walked(v, length, there, "ship", -way, mirror);
        if (again < end - 0.1) near(back, again, 0.02, `${v} ${who} ${sent} back`);
      }
      if (v > 1) for (const { back } of list) assert.ok(!(back < stop - 1), `${v} ${who}: an echo at ${back}, before ${stop}`);
    }
    // flashes from the destination, met 1 + v times as often in the cruise, the ship's own counts in the panel
    const met = pings.destination.map((it) => it.met).filter((t) => t > 4 && t < stop - 2.5);
    for (let i = 1; i < met.length; i++) near(met[i] - met[i - 1], pings.every / (1 + v), 1e-3, "how often they come");
  }
  const run = start("trip", { v: 2, length: 16, pings: "both" }, 9);
  assert.equal(row(run, "Pings sent ahead"), "5, 0");
  assert.equal(row(run, "Pings sent astern"), "5, 0");
  // the destination's come from 21 away, and the ship goes to meet them: by t = 9 it has met all that were sent from -21 on and would pass its place by then, one every 2 s
  const { place, pings: { destination, origin } } = run.frame;
  const all = (from, x) => destination.filter((it) => it.sent >= from && it.sent <= 9 - (21 - x)).length;
  assert.ok(Math.abs(Number(row(run, "Flashes met since the start, from the destination")) - all(-21, place)) <= 1);
  assert.equal(Number(row(run, "Flashes met since the start, from the origin")), origin.filter((it) => it.met >= 0 && it.met <= 9).length);
});

test("trip: by the ship's radar the ends are as far away as they are before and after, and their clocks go on", () => {
  const { radar, pings, end } = start("trip", { v: 2, length: 16, show: "chart", frame: "ship", floor: "radar" }).frame;
  for (const [k, first, last] of [["origin", 5, 21], ["destination", 21, 5]]) {
    const { met, back, time, far } = radar.ends[k];
    const side = k === "origin" ? -1 : 1;
    near(between(radar, far, radar.from + 0.5), side * first, 1e-6, k);
    near(between(radar, far, end), side * last, 1e-6, k);
    // the same by the sum above: half way between the ping and its echo, and half of what it took
    const mirror = k === "origin" ? -5 : 21;
    for (const u of [0, 1.5, 4, 8, 12]) {
      const back = walked(2, 16, walked(2, 16, u, mirror, side), "ship", -side, mirror);
      near(between(radar, time, u), (u + back) / 2, 0.02, `${k} ${u}: when`);
      near(between(radar, far, u), (side * (back - u)) / 2, 0.02, `${k} ${u}: how far`);
    }
    for (let i = 1; i < radar.n; i++) assert.ok(met[i] >= met[i - 1] - 1e-9 && back[i] >= back[i - 1] - 1e-9);
  }
  for (const { sent, back } of pings.ahead) if (back === back) near(between(radar, radar.ends.destination.back, sent), back, 0.05, "the chart's two ways to draw a ping");
  assert.equal(start("trip", { frame: "ship" }).frame.radar, null);
});

test("trip: the shift and the angles that the rings aboard are marked with", () => {
  for (const v of [0.8, 2, 3]) {
    const run = start("trip", { v, length: 24 }, (24 / v + 2) / 2);
    near(run.readings.ahead_g, 1 + v, 1e-3, "from straight ahead");
    if (v < 1) near(run.readings.astern_g, 1 - v, 1e-3, "from straight behind");
    else assert.equal(run.readings.astern_g, null);
  }
  // what the words say of 45°: an ordinary ship by tan(θ/2) = √((1 + v)/(1 − v)) tan(θ′/2), and the bubbles
  near(2 * Math.atan(3 * Math.tan(22.5 * DEGREE)) / DEGREE, 102, 0.5);
  const seen = (params) => start("trip", params, 9).frame.around.from[45] / DEGREE;
  near(seen({ v: 0.8 }), 45.4, 0.05);
  near(seen({ v: 2, length: 24, flow: "natario" }), 29.5, 0.05);
  // before the start and after the end nothing turns and nothing shifts
  for (const t of [0, 30]) {
    const { around } = start("trip", { v: 2 }, t).frame;
    around.from.forEach((a, i) => near(a, i * DEGREE, 1e-12));
    around.g.forEach((g) => near(g, 1, 1e-12));
  }
});

test("trip: one field of view for all four windows, and the grid, the rings and the shift change no number", () => {
  // a ball far away covers as much more of a picture as the tangents of half the view say, squared
  const share = (fov) => gr.look({ v: 2, length: 30, view: "ahead", wide: fov, t: 0, w: 640, h: 360 }).destination.share;
  near(share(40) / share(80), (Math.tan(40 * DEGREE) / Math.tan(20 * DEGREE)) ** 2, 0.15);
  for (const view of ["origin", "destination", "ahead", "astern"]) near(gr.scene({ v: 2, length: 16, view, wide: 60 }).wide, Math.tan(30 * DEGREE), 1e-12);
  const plain = start("trip", {}, 9);
  for (const params of [{ grid: "off" }, { grid: "fine" }, { doppler: "off" }, { doppler: "map" }, { doppler: "seen" }, { rings: "off" }]) assert.deepEqual(start("trip", params, 9).readings, plain.readings, JSON.stringify(params));
  // three times as many lines, and the 15° ones are there in both
  const lit = (grid) => gr.look({ v: 2, length: 16, view: "ahead", wide: 60, t: 0, w: 640, h: 360, grid }).pixels;
  const [none, some, more] = gr.GRIDS.map(lit);
  const count = (a) => a.reduce((n, x, i) => n + (i % 4 === 2 && x > none[i] + 8), 0);
  assert.ok(count(some) > 1000 && count(more) > 1.6 * count(some), `${count(some)} and ${count(more)} pixels`);
  assert.ok(more.every((x, i) => x >= some[i] - 1));
  // the ship stays in sight, however narrow the view
  for (const fov of [25, 90]) for (const t of [0, 5, 10, 20, 34]) assert.ok(start("trip", { fov, show: "origin" }, t).frame.seen.origin.ship, `${fov}° at ${t}`);
});

test("trip: from the side, one picture by the light that passes the way now, and one by what comes to an eye there", () => {
  for (const [v, length] of [[2, 16], [0.8, 20], [4, 30]]) {
    // both ends are in sight, with room to spare, whatever the field of view of the windows is
    for (const view of ["side", "now"]) {
      const { eye, wide } = gr.scene({ v, length, view, wide: 30 });
      near(eye[0], length / 2, 1e-12);
      near(-eye[1] * wide, length / 2 + 3, 1e-9);
      // light from either end of the ship's way comes to the nearer one at cos θ with v cos θ < 1, even at four times light
      if (view === "now") assert.ok((v * length) / 2 / Math.hypot(length / 2, eye[1]) < 0.75);
    }
    const run = start("trip", { v, length, show: "chart", side: "both", fov: 30 }, 6);
    const { now, side } = run.frame.seen;
    near(now.ship.left, 6, 0.35, "the ship's clock as it is now");
    assert.ok(side.ship.last < 0, "its light from under way is not at the other eye yet");
  }
  // none of it changes what the windows say
  const { readings } = start("trip", { side: "none" }, 9);
  const more = start("trip", { side: "both" }, 9).readings;
  for (const [k, x] of Object.entries(readings)) assert.equal(more[k], x, k);
});

test("trip: a setting that is changed on the way makes the same picture as one that was there from the start", (t) => {
  t.mock.method(performance, "now", () => 0); // how fine a picture is that is left to the lab depends on how long the last one took, and that on what else this machine does
  const { params } = find("trip");
  // with the long lists as a sum of theirs, or a difference would be put into words pixel by pixel
  const brief = (frame) => JSON.stringify(frame, (_, x) => (ArrayBuffer.isView(x) ? `${x.length}: ${createHash("sha1").update(new Uint8Array(x.buffer, x.byteOffset, x.byteLength)).digest("hex")}` : x));
  const before = { frame: "ship" }; // so that its floor matters
  for (const [k, it] of Object.entries(params)) {
    for (const value of it.options ? it.options.map(([id]) => id) : [it.min, it.max]) {
      if (["usual", "fine", "finest"].includes(value) && k === "detail") continue; // only slower
      const on = start("trip", { detail: "coarse", ...before }, 9);
      void on.frame;
      on.set({ [k]: value });
      on.seek(9);
      const fresh = start("trip", { detail: "coarse", ...before, [k]: value }, 9);
      assert.equal(brief(on.frame), brief(fresh.frame), `${k}: ${value}`);
    }
  }
});

test("trip: without a graphics card a picture that stands still gets finer by steps, and one that moves does not wait for that", () => {
  const run = start("trip", { show: "origin" });
  for (let i = 0; i < 3; i++) (run.advance(0.4), void run.frame);
  const wide = [run.frame.seen.origin.w];
  while (run.frame.finer && wide.length < 9) {
    run.seek(run.t); // as a view does that has stood still for a moment
    wide.push(run.frame.seen.origin.w);
  }
  assert.ok(wide.length > 1 && wide.length < 9, `${wide}`);
  for (let i = 1; i < wide.length; i++) assert.ok(wide[i] > wide[i - 1], `finer each time: ${wide}`);
  const clock = run.frame.seen.origin.ship.left;
  run.advance(0.1);
  assert.ok(run.frame.seen.origin.w < wide.at(-1), "once it moves it is quick again");
  assert.ok(Math.abs(run.frame.seen.origin.ship.left - clock) < 0.2);
});

// --- the gas of the lens. Straight above, every ray meets the disc after a quarter of a turn, and gas that goes round in a plane across the line of sight is only slowed
test("lens: gas is seen where the light that comes from it really arrives, and shifted by its speed and by gravity", () => {
  /** The radius of the ray seen at θ when it has turned by φ: the integral of dφ = du/√(1/b² − u² + 2u³) turned round by halving. Only for rays that still come in. */
  const inwards = (r, theta, phi) => {
    const b = (r * Math.sin(theta)) / Math.sqrt(1 - 2 / r);
    const turned = (to) => {
      const n = 4000;
      let sum = 0;
      for (let i = 0; i < n; i++) {
        const u = 1 / r + ((i + 0.5) * (to - 1 / r)) / n;
        sum += 1 / Math.sqrt(1 / (b * b) - u * u * (1 - 2 * u));
      }
      return (sum * (to - 1 / r)) / n;
    };
    let [lo, hi] = [1 / r, 0.3];
    for (let i = 0; i < 50; i++) {
      const m = (lo + hi) / 2;
      if (turned(m) < phi) lo = m;
      else hi = m;
    }
    return 2 / (lo + hi);
  };
  for (const distance of [12, 40, 100]) {
    const run = start("lens", { distance, x: 0, y: 0, drift: "off", tilt: 0, wide: 20, gas: "disc" });
    const { gas, hole, lens } = run.frame;
    const meets = meeting(gas, { hole, edge: lens.edge, straight: false });
    // just inside the shadow's edge, where the ray falls in past the disc
    const theta = 0.985 * lens.edge;
    const r = inwards(distance, theta, Math.PI / 2);
    const [x, y] = [Math.sin(theta), Math.cos(theta)];
    if (r >= 6) near(meets([x, 0, y], [1, 0, 0], theta, 100)[0], r, 2e-3, `seen from ${distance}`);
    // and further out, by rays that turn back later than that
    let seen = 0;
    for (let k = 1; k < 60; k++) {
      const at = lens.edge * (1 + k / 20);
      const it = meets([Math.sin(at), 0, Math.cos(at)], [1, 0, 0], at, Math.PI - gr.beta(distance, at));
      if (!it) continue;
      seen++;
      near(it[1], Math.sqrt((1 - 3 / it[0]) / (1 - 2 / distance)), 2e-5, "no part of its speed is towards the eye");
    }
    assert.ok(seen > 10, `${seen} rays on the disc`);
  }
  // from the side: no light comes bluer than from gas that flies straight at the eye, and some comes nearly as blue
  const side = start("lens", { distance: 40, x: 0, y: 0, drift: "off", tilt: 88, wide: 12, gas: "disc" });
  const [low, high] = numbers(row(side, "The gas's light"));
  const g = (r, sign) => Math.sqrt((1 - 3 / r) / (1 - 2 / 40)) / (1 - (sign * r ** -0.5) / Math.sqrt(1 - 2 / r));
  const most = Math.max(...Array.from({ length: 61 }, (_, k) => g(6 + k / 10, 1)));
  assert.ok(high <= most + 0.005 && high > most - 0.04, `${high} against ${most}`);
  assert.ok(low >= g(6, -1) - 0.005 && low < g(6, -1) + 0.04, `${low} against ${g(6, -1)}`);
  assert.equal(row(start("lens"), "The gas's light"), null, "there is none until it is asked for");
  assert.equal(start("lens").frame.gas, null);
});

// Straight above a flat layer each ray goes through it once, so what it lets through is e^(−τ) with the depth of the layer there, and its light is that of gas of one temperature.
test("lens: gas with a thickness is as deep as it says, and squeezed flat it is as warm as the thin disc", () => {
  const distance = 100;
  const disc = (set) => {
    const run = start("lens", { distance, x: 0, y: 0, drift: "off", tilt: 0, wide: 20, ...set });
    return [run.frame, { hole: run.frame.hole, edge: run.frame.lens.edge, straight: false }];
  };
  const [thin, scene] = disc({ gas: "disc" });
  const [thick] = disc({ gas: "thick", high: 5 });
  const [flat, deep] = [meeting(thin.gas, scene), gathering({ ...thick.gas, map: thick.gas.map.map(() => 1) }, scene, 8)];
  let seen = 0;
  for (let k = 3; k < 50; k++) {
    const theta = scene.edge * (1 + k / 20);
    const ray = [[Math.sin(theta), 0, Math.cos(theta)], [1, 0, 0], theta, Math.PI - gr.beta(distance, theta)];
    const it = flat(...ray);
    if (!it || it[0] < 9) continue;
    const [light, warm, through] = deep(...ray);
    // the ray's way through the layer is slanted: for the gas it goes down with the part c of the speed of light, so the layer is 1/c times as deep
    const [r, g] = it;
    const b = (distance * Math.sin(theta)) / Math.sqrt(1 - 2 / distance);
    // across the plane the light has the momentum r dφ/dλ = b/r, and for the gas the energy 1/(g √(1 − 2/r_eye))
    const c = (b / r) * g * Math.sqrt(1 - 2 / distance);
    near(-Math.log(through), thinned(r, 6, 20) / c, 0.02, `as deep as it says, ${r} from the hole`);
    near(warm / light, Math.sqrt(it[3]) * g, 0.01, "as warm");
    seen++;
  }
  assert.ok(seen > 5, `${seen} rays`);
});

test("lens: straight at the hole there is as much gas as right beside it", () => {
  for (const light of ["bent", "straight"]) {
    const run = start("lens", { distance: 30, x: 0, y: 0, drift: "off", light, gas: "thick", tilt: 78 });
    const look = gathering(run.frame.gas, { hole: [0, 0, 1], edge: light === "bent" ? run.frame.lens.edge : Math.asin(2 / 30), straight: light === "straight" });
    const [at, beside] = [0, 1e-3].map((theta) => look([Math.sin(theta), 0, Math.cos(theta)], [1, 0, 0], theta, 100));
    assert.ok(beside[2] < 0.9, `${light}: there is gas in the way`);
    at.forEach((v, k) => near(v + 1, beside[k] + 1, 0.005, `${light}, ${k}`));
  }
});

// There the gas comes again in rings much thinner than a pixel, which one ray for each pixel now hits and now misses. Held against 36 rays for each.
test("lens: the rings of gas at the black disc's edge don't break up into dots", () => {
  const { lens, gas } = start("lens", { distance: 30, x: 0, y: 0, drift: "off", gas: "thick", tilt: 78 }).frame;
  const [hole, side] = [[0.0123, 0.0071, 1], [1, 0, -0.0123]].map((d) => d.map((v) => v / Math.hypot(...d)));
  const [n, by, half] = [60, 6, 0.22];
  const picture = (n) => {
    const out = new Uint8ClampedArray(4 * n * n);
    paint(out, n, n, { lens, hole, side, half: [half, half], edge: lens.edge, straight: false, grid: false, disc: gas });
    return (i, j) => out[4 * (j * n + i)];
  };
  const [one, many] = [picture(n), picture(by * n)];
  const off = [];
  for (let j = 0; j < n; j++) {
    for (let i = 0; i < n; i++) {
      const [x, y] = [((2 * (i + 0.5)) / n - 1) * half, (1 - (2 * (j + 0.5)) / n) * half];
      if (Math.abs(Math.acos((x * hole[0] + y * hole[1] + hole[2]) / Math.hypot(x, y, 1)) - lens.edge) > (2 * half) / n) continue;
      let sum = 0;
      for (let k = 0; k < by * by; k++) sum += many(by * i + (k % by), by * j + Math.floor(k / by));
      off.push(Math.abs(sum / by ** 2 - one(i, j)));
    }
  }
  off.sort((a, b) => a - b);
  assert.ok(off.length > 200, `${off.length} pixels`);
  assert.ok(off[Math.floor(0.9 * off.length)] < 12, `90% of them within ${off[Math.floor(0.9 * off.length)]} of 255`);
});

test("lens: by straight light an eye among the gas sees what is ahead of it, and not what is behind", () => {
  const run = start("lens", { distance: 8, x: 0, y: 0, drift: "off", light: "straight", gas: "thick", tilt: 80 });
  const { gas, hole } = run.frame;
  const even = { ...gas, map: gas.map.map(() => 1) };
  const look = gathering(even, { hole, edge: Math.asin(2 / 8), straight: true }, 8);
  const dot = (a, b) => a.reduce((sum, v, k) => sum + v * b[k], 0);
  for (const [theta, turn] of [[0.9, 0.4], [1.4, 2], [1.7, 0.4], [2.2, 2], [2.9, 4]]) {
    const across = [Math.cos(turn), Math.sin(turn), 0];
    const d = hole.map((v, k) => v * Math.cos(theta) + across[k] * Math.sin(theta));
    // ahead, piece by piece: the depth goes with the length, times the frequency that the gas has for the light over that of the eye
    let depth = 0;
    const [n, far] = [40000, 40];
    for (let i = 0; i < n; i++) {
      const t = ((i + 0.5) * far) / n;
      const p = d.map((v, k) => t * v - 8 * hole[k]);
      const r = Math.hypot(...p);
      const rise = dot(p, gas.axis) / r;
      if (!(r > 6 && r < gas.to) || t < 0.1 || Math.abs(rise) > 3 * gas.high) continue;
      const round = [p[1] * gas.axis[2] - p[2] * gas.axis[1], p[2] * gas.axis[0] - p[0] * gas.axis[2], p[0] * gas.axis[1] - p[1] * gas.axis[0]].map((v) => -v * r ** -1.5);
      // light comes along −d, and its momentum is counted as the lab counts it: that of a ray with the impact parameter r sin θ/√(1 − 2/r_eye) over its energy
      const slower = ((1 + dot(d, round) / Math.sqrt(1 - 2 / 8)) * Math.sqrt(1 - 2 / 8)) / Math.sqrt((1 - 3 / r) * (1 + rise ** 2 / (r - 3)));
      depth += (thinned(r, 6, gas.to) * (Math.exp(-0.5 * (rise / gas.high) ** 2) - ENDS) * slower * far) / (n * COLUMN * gas.high * r);
    }
    const it = look(d, across, theta, 100);
    near(-Math.log(it ? it[2] : 1) + 1, depth + 1, 0.01, `${theta} from the hole`);
  }
});

test("gas glows as a black body does: sixteen times less at half the temperature, and redder", () => {
  const gas = { ...LOOK, hot: 5000, shifted: true };
  const light = (...all) => gasLight(...all, gas).map((v) => -Math.log(1 - (v < 0.04045 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4)));
  const lum = ([r, g, b]) => 0.2126 * r + 0.7152 * g + 0.0722 * b;
  const [full, half] = [light(1, 1, 0.3), light(1, 0.5, 0.3)];
  near(lum(full) / lum(half), 16, 0.4);
  assert.ok(half[0] / half[2] > 2 * (full[0] / full[2]), "redder");
  // Wien and Planck: the same shift does the same to the temperature, which comes squared
  light(0.25, 1, 0.3).forEach((v, k) => near(v, half[k], 1e-9));
});

// What the gas tab sets. The disc that begins further out, or is turned, is the same one: each bit of it has the light that it had
test("lens: a disc that is cut, turned or seen from below is the same disc", () => {
  const DOWN = { distance: 40, x: 0, y: 0, drift: "off", gas: "disc", clumpy: 0 };
  const ask = (set) => {
    const { gas, lens } = start("lens", { ...DOWN, ...set }).frame;
    const meets = meeting(gas, { hole: [0, 0, 1], edge: lens.edge, straight: false });
    return (theta, turn) => {
      const across = [Math.cos(turn), Math.sin(turn), 0];
      return meets([Math.sin(theta) * across[0], Math.sin(theta) * across[1], Math.cos(theta)], across, theta, theta > lens.edge ? Math.PI - gr.beta(40, theta) : 100);
    };
  };
  const [all, cut, rolled, below] = [{ tilt: 75 }, { tilt: 75, from: 9 }, { tilt: 75, roll: 40 }, { tilt: 105 }].map(ask);
  let [same, gone] = [0, 0];
  for (const theta of [0.15, 0.2, 0.25, 0.3, 0.38]) {
    for (let turn = 0.05; turn < 6.28; turn += 0.3) {
      const it = all(theta, turn);
      // turned to the left in the picture by 40 degrees
      const other = rolled(theta, turn + 40 * DEGREE);
      assert.equal(Boolean(other), Boolean(it));
      if (it) [0, 1, 2, 3].forEach((k) => near(other[k], it[k], 1e-6 * Math.max(it[0], 1)));
      // from as far below, the picture is the same one upside down, and as the gas then still goes round the same way the same side of it is bright
      const under = below(theta, -turn);
      assert.equal(Boolean(under), Boolean(it));
      if (it) [0, 3].forEach((k) => near(under[k], it[k], 1e-6 * it[0]));
      const now = cut(theta, turn);
      if (it && it[0] > 9.01 && it[4] === 0) {
        [0, 1].forEach((k) => near(now[k], it[k], 1e-3));
        near(now[3], it[3], 2e-3, "nine is still within the hottest part, at 9.55"); // so both are held against the same gas
        same++;
      } else if (it && it[0] < 8.99 && it[4] === 0) gone += !now || now[4] > 0 || now[0] >= 9;
    }
  }
  assert.ok(same > 30 && gone > 5, `${same} and ${gone}`);
  // the slider of the outer edge makes way for the inner one
  const run = start("lens", { ...DOWN, wide: 10, from: 14 });
  assert.equal(run.params.wide, 16);
  // twice the exposure is twice the light
  const linear = (c) => c.map((v) => -Math.log(1 - (v < 0.04045 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4)));
  const look = { ...LOOK, hot: 5000, shifted: true };
  const [one, twice] = [BRIGHT, 2 * BRIGHT].map((bright) => linear(gasLight(1, 1, 0.2, { ...look, bright })));
  one.forEach((v, k) => near(twice[k], 2 * v, 1e-6));
});

test("lens: how dense and how clumpy the gas is", () => {
  const run = (set) => {
    const { gas, lens } = start("lens", { distance: 40, x: 0, y: 0, drift: "off", gas: "thick", tilt: 30, ...set }).frame;
    const look = gathering(gas, { hole: [0, 0, 1], edge: lens.edge, straight: false }, 4);
    return (theta, turn) => {
      const across = [Math.cos(turn), Math.sin(turn), 0];
      const it = look([Math.sin(theta) * across[0], Math.sin(theta) * across[1], Math.cos(theta)], across, theta, Math.PI - gr.beta(40, theta));
      return it ? -Math.log(it[2]) : 0;
    };
  };
  const [usual, dense, smooth] = [{}, { depth: 3 }, { clumpy: 0, tilt: 0 }].map(run);
  for (const turn of [0.3, 1.9, 4]) near(dense(0.25, turn) / usual(0.25, turn), 3, 1e-6, "three times as deep along any ray");
  for (const turn of [1, 2.5, 5]) near(smooth(0.25, turn) / smooth(0.25, 0), 1, 1e-6, "the same all round");
  // on the whole there is about as much gas in clumps as without them
  const mean = (f) => Array.from({ length: 400 }, (_, k) => f(0.17 + 0.0005 * k, 0.7 * k)).reduce((a, b) => a + b) / 400;
  near(mean(run({ tilt: 0 })) / mean(smooth), 1, 0.25);
});

// --- the merger. A Sun's mass is 4.925491 µs, and x = (πMf)^(2/3) for a wave of frequency f from a total mass M, M measured where the frequency is
const SUN = 4.925491025e-6;
const pn = (run) => {
  const { heavy, light, distance } = run.params;
  const total = heavy + light;
  const [z, far] = redshift(distance);
  return { total, z, far, eta: (heavy * light) / total ** 2, own: total * SUN, seen: total * SUN * (1 + z) };
};
/** The redshift at so many millions of parsecs in a flat universe, by small steps outwards from here, and the distance in seconds of light. */
function redshift(mpc) {
  const dz = 1e-5;
  let [z, comoving] = [0, 0];
  while ((1 + z) * comoving < mpc) {
    comoving += ((299792.458 / 67.66) * dz) / Math.sqrt(0.3111 * (1 + z + dz / 2) ** 3 + 0.6889);
    z += dz;
  }
  return [z, mpc * 1.0292712503e14];
}
/** Time to the end from the frequency, for holes without spin, to third and a half order (Blanchet 2014, eq. 314, in the form of Buonanno and others 2009). */
function timeLeft(eta, x) {
  const v = Math.sqrt(x);
  const pi = Math.PI;
  const sixth = -10052469856691 / 23471078400 + (128 / 3) * pi ** 2 + (6848 / 105) * (0.5772156649 + Math.log(4 * v)) + (3147553127 / 3048192 - (451 / 12) * pi ** 2) * eta - (15211 / 1728) * eta ** 2 + (25565 / 1296) * eta ** 3;
  return (5 / (256 * eta)) * v ** -8 * (1 + (743 / 252 + (11 / 3) * eta) * x - (32 / 5) * pi * v ** 3 + (3058673 / 508032 + (5429 / 504) * eta + (617 / 72) * eta ** 2) * x ** 2 - (7729 / 252 - (13 / 3) * eta) * pi * v ** 5 + sixth * v ** 6 + (-15419335 / 127008 - (75703 / 756) * eta + (14809 / 378) * eta ** 2) * pi * v ** 7);
}
/** The signal at many times at once, which spares the picture of the sky for each. */
function everything(run, n, from = 0, to = run.end) {
  const { t } = run.readings;
  const wave = gr.signal(t - run.t + from, t - run.t + to, n, run.params.tilt * DEGREE, run.params.turn * DEGREE);
  assert.equal(wave.plus.length, n);
  return wave;
}
const before = (run) => numbers(row(run, "Now"))[0] * (/ ms/.test(row(run, "Now")) ? 1e-3 : 1);

test("merger: the pitch rises as post-Newtonian theory says, and Kepler's law gives the distance", () => {
  for (const [heavy, light] of [[35.6, 30.6], [20, 5], [50, 6]]) {
    const run = start("merger", { heavy, light, rounds: 20, distance: 440 });
    const { eta, seen, total } = pn(run);
    const went = [];
    for (const s of [0.02, 0.4]) {
      run.seek(s * run.end);
      const { omega, t } = run.readings;
      const x = (omega / 2) ** (2 / 3);
      went.push([t, timeLeft(eta, x)]);
      near(numbers(row(run, "Pitch"))[0], omega / (2 * Math.PI * seen), 0.51, "hertz");
      near(before(run), -t * seen, 0.0051, "seconds");
      // r³ω² = M with the first correction, in harmonic coordinates, which are M less than those of the picture
      const r = (1 / x) * (1 - (1 - eta / 3) * x) + 1;
      near(numbers(row(run, "Between"))[0] / (r * total * SUN * 299792.458), 1, 0.02, "km");
      near(run.readings.speed / Math.cbrt(omega / 2), 1, 0.06, "speed");
    }
    // between two frequencies, because where that series puts the end itself is not the peak of the signal
    const [[from, first], [to, second]] = went;
    near((to - from) / (first - second), 1, 0.01, `${heavy} and ${light}: how long it takes`);
  }
});

test("merger: the strain is that of a changing quadrupole at that distance, seen from that side", () => {
  for (const [tilt, plus, cross] of [[0, 1, 1], [90, 0.5, 0], [60, 0.625, 0.5], [180, 1, -1]]) {
    const run = start("merger", { rounds: 12, tilt, turn: 0, distance: 440 });
    const { eta, seen, far } = pn(run);
    const wave = everything(run, 400, 20, 220); // a little more than a round of the wave
    const [p, c] = [wave.plus, wave.cross].map((list) => Math.max(...list.map(Math.abs)));
    const x = (wave.omega[200] / 2) ** (2 / 3);
    const whole = 4 * eta * x * (1 - (107 / 42 - (55 / 42) * eta) * x + 2 * Math.PI * x ** 1.5);
    near(p / whole, plus, 0.03 * plus, `plus from ${tilt}°`);
    near(c / whole, Math.abs(cross), 0.03, `cross from ${tilt}°`);
    run.seek(100);
    const said = row(run, "It stretches").replace(/ × 10⁻(.*) at most/, (_, e) => `e-${[...e].map((d) => "⁰¹²³⁴⁵⁶⁷⁸⁹".indexOf(d)).join("")}`);
    near(+said / ((Math.hypot(run.readings.plus, run.readings.cross) * seen) / far), 1, 0.06, said);
  }
});

test("merger: what is left, and its ring, are those of simulations and of perturbed Kerr holes", () => {
  // Scheel and others 2009 for equal masses at rest: 0.95162 and 0.68646
  const equal = start("merger", { heavy: 30, light: 30, spin: 0, other: 0 });
  const [left, spin] = numbers(row(equal, "What is left"));
  near(left, 60 * 0.95162, 0.051);
  near(spin, 68.6, 0.51);
  near(numbers(told(equal).figure[0])[0], 60 * (1 - 0.95162), 0.051);
  for (const name of ["GW150914", "GW170729", "GW190814", "Spins with the orbit"]) {
    const run = start("merger", { ...find("merger").presets[name], rounds: 8 });
    const { seen, total } = pn(run);
    const [mass, percent] = numbers(row(run, "What is left"));
    // Berti, Cardoso and Will 2006, table VIII: good to 3% or so
    const j = percent / 100;
    const f = (1.5251 - 1.1568 * (1 - j) ** 0.1292) / ((mass / total) * seen);
    const q = 0.7 + 1.4187 * (1 - j) ** -0.499;
    const [hertz, ms] = numbers(row(run, "It rings"));
    near(hertz * 2 * Math.PI / f, 1, 0.03, `${name}: pitch`);
    near((ms * 1e-3) / ((2 * q) / f), 1, 0.05, `${name}: how fast it fades`);
    run.seek(run.end - 20);
    near(numbers(row(run, "Pitch"))[0], hertz, 5, "and the end of the signal has it");
    near(+row(run, "Redshift"), pn(run).z, 0.0051);
  }
  // the published values (GWTC-1, arXiv:1811.12907; GW190814, arXiv:2006.12611) with their errors
  for (const [name, mass, by] of [["GW150914", 63.1, 3], ["GW151226", 20.5, 1.5], ["GW170729", 79.5, 10.2], ["GW190814", 25.6, 0.9]]) near(numbers(row(start("merger", find("merger").presets[name]), "What is left"))[0], mass, by, name);
});

test("merger: the power adds up to the mass that is gone, less what went before the picture began", () => {
  const run = start("merger", { heavy: 35.6, light: 30.6, rounds: 12 });
  const { eta } = pn(run);
  const wave = everything(run, 4001);
  const sum = (wave.power.reduce((a, b) => a + b) * run.end) / 4000;
  const x = (wave.omega[0] / 2) ** (2 / 3);
  const bound = ((eta * x) / 2) * (1 - ((9 + eta) / 12) * x - ((81 - 57 * eta + eta * eta) / 24) * x * x); // the energy that they had lost by then
  const [left] = numbers(row(run, "What is left"));
  near((sum + bound) / (1 - left / 66.2), 1, 0.05);
});

test("merger: the simulation shows only beside masses and spins like its own, and lies on the model", () => {
  const run = start("merger", { ...find("merger").presets["Beside a simulation"] });
  assert.match(row(run, "Against"), /^SXS:BBH:0305: 99\.99\d% alike$/);
  assert.match(row(start("merger", { heavy: 30, light: 30, spin: 0, other: 0 }), "Against"), /^SXS:BBH:0180: 99\.9\d\d% alike$/);
  assert.equal(row(start("merger", {}), "Against"), null);
  assert.equal(row(start("merger", { heavy: 30, light: 30, check: "off" }), "Against"), null);
});

test("merger: a hole keeps its gas while there is a stable orbit within the tides' reach", () => {
  // Eggleton's lobe, and the last stable orbit of Bardeen, Press and Teukolsky
  const lobe = (q) => (0.49 * q ** (2 / 3)) / (0.6 * q ** (2 / 3) + Math.log(1 + q ** (1 / 3)));
  const last = (chi) => {
    const z1 = 1 + Math.cbrt(1 - chi * chi) * (Math.cbrt(1 + chi) + Math.cbrt(1 - chi));
    const z2 = Math.sqrt(3 * chi * chi + z1 * z1);
    return 3 + z2 - Math.sign(chi) * Math.sqrt((3 - z1) * (3 + z1 + 2 * z2));
  };
  for (const [heavy, light, spin, other] of [[30, 30, 0, 0], [40, 20, 0.8, -0.3], [50, 10, -0.5, 0.5]]) {
    const run = start("merger", { heavy, light, spin, other, rounds: 12, gas: "discs" });
    const at = (k, n = 200) => (run.seek((-run.frame.start * k) / n), run.frame.now.apart);
    const gone = [(last(spin) * heavy) / (0.9 * lobe(heavy / light)), (last(other) * light) / (0.9 * lobe(light / heavy))].map((v) => v / (heavy + light));
    for (let k = 0; k < 200; k += 3) {
      const apart = at(k);
      const [one, two] = gone.map((v) => apart > v);
      const says = row(run, "Gas still");
      assert.match(says, one && two ? /^both/ : one ? /^the heavier/ : two ? /^the lighter/ : /^the wide ring only/, `${apart} apart, and gone at ${gone}`);
    }
  }
  const run = start("merger", { rounds: 8, gas: "thick" });
  const first = run.frame.now.apart;
  near(gr.mergerGas().ring[0], 2 * first, 1e-9, "the gap");
  run.seek(-run.frame.start + 40);
  assert.match(row(run, "Gas still"), /^only the wide ring/);
  assert.equal(row(start("merger"), "Gas still"), null, "there is none until it is asked for");
});

test("merger: the gas is where and as large as it is set to be, and as usual if nothing is", () => {
  const set = (more) => start("merger", { rounds: 8, gas: "thick", ...more });
  const binary = (run) => (void run.frame, gr.mergerGas({ room: run.params.room / 100, wide: run.params.ring, there: { all: 3, small: 1, ring: 2 }[run.params.where] }));
  const usual = binary(set());
  assert.equal(usual.key, (void set().frame, gr.mergerGas().key));
  const other = binary(set({ room: 50, ring: 3 }));
  other.share.forEach((v, k) => near(v, usual.share[k] / 2, 1e-12));
  // inclined by half a turn, gas goes round against the spin, and its last orbit is further out
  const spins = { spin: 0.6, other: 0.6 };
  const [along, against] = [0, 180].map((lean) => (void set({ ...spins, lean }).frame, gr.mergerGas({ lean: lean * DEGREE })));
  near(against.inner[0] / along.inner[0], 7.8507 / 3.8291, 1e-3, "Bardeen, Press and Teukolsky for 60%");
  near(other.ring[1] / other.ring[0], 3, 1e-12);
  assert.deepEqual([...other.inner, other.ring[0]], [...usual.inner, usual.ring[0]], "the last stable orbits and the gap stay");
  near(Math.max(...binary(set({ where: "ring" })).tables.subarray(2 * gr.WARM)), 1, 1e-6, "without the small discs the ring has the hottest gas");
  assert.match(row(set({ where: "ring" }), "Gas still"), /^only the wide ring/);
  assert.match(row(set({ where: "small" }), "Gas still"), /holes?, with no ring$/);
  const late = set({ where: "small" });
  late.seek(-late.frame.start + 40);
  assert.match(row(late, "Gas still"), /^none any more/);
  // what GRKit paints by itself goes by the settings too
  const mean = (more) => {
    const { pixels } = set({ detail: "coarse", tilt: 75, ...more }).frame.sky;
    return [0, 1, 2].map((k) => pixels.reduce((sum, v, i) => sum + (i % 4 === k ? v : 0), 0) / (pixels.length / 4));
  };
  const [plain, bright, blue, none, far] = [{}, { bright: 4 }, { hot: 30000 }, { gas: "none" }, { where: "small" }].map(mean);
  assert.ok(bright[0] > 1.2 * plain[0], `${bright} against ${plain}`);
  assert.ok(plain[0] > plain[2] && blue[2] > blue[0], `${plain} and ${blue}`);
  assert.ok(far[0] > none[0] && far[0] < plain[0], `${far}, ${none}`);
});

test("merger: the lighter hole stays within what the model holds for", () => {
  const run = start("merger", { heavy: 100, light: 2.5 });
  near(run.params.light, 10, 1e-9);
  run.set({ heavy: 5 });
  near(run.params.light, 5, 1e-9);
  assert.equal(numbers(row(run, "What is left")).length, 2);
  for (const bad of [0.9, -0.9]) near(Math.abs(new Run(find("merger"), { spin: bad }, {}).params.spin), 0.85, 1e-12);
});

// --- the energy generator. On the equator of Kerr's hole, G = c = 1 and M the hole's mass now, a capsule from rest far away (E = 1) has
//     r²ṙ² = 2r − L² + 2(L − a)²/r,   ṫ = (r² + a² + 2a²/r − 2aL/r)/Δ,   φ̇ = ((1 − 2/r)L + 2a/r)/Δ,   and light the same with E² (r² + a²) in front
/** Angle and time from `from` in to `to`, by plain midpoint sums in ln r. */
function fall(a, E, L, rest, from, to, n = 40000) {
  let [phi, t] = [0, 0];
  const [x0, x1] = [Math.log(to), Math.log(from)];
  for (let i = 0; i < n; i++) {
    const r = Math.exp(x0 + ((i + 0.5) * (x1 - x0)) / n);
    const D = r * r - 2 * r + a * a;
    const root = Math.sqrt((E * (r * r + a * a) - a * L) ** 2 - D * ((L - a * E) ** 2 + rest * r * r)) / (r * r);
    const by = (((x1 - x0) / n) * r) / root / D;
    phi += by * ((1 - 2 / r) * L + (2 * a * E) / r);
    t += by * ((r * r + a * a + (2 * a * a) / r) * E - (2 * a * L) / r);
  }
  return { phi, t };
}
const irreducible = (M, a) => M * Math.sqrt((1 + Math.sqrt(1 - a * a)) / 2);

test("generator: what comes back is ½ + ½√(2/r), and the hole pays for it to the last digit", () => {
  const run = start("generator");
  run.act("begin");
  let [mass, spin, power] = [1, 0.998, 0];
  for (const [under, early] of [[0.01, 0.2], [0.03, 0.5], [-0.02, null], [0.004, 0.1], [0.012, 0.3]]) {
    run.act("aim", 2 * (1 + Math.sqrt(1 - spin)) * (1 - under));
    run.advance(0.1);
    run.act("throw");
    const { path } = run.frame.capsule;
    run.advance(early === null ? path.low : path.lost - early);
    const { capsule: { r, back } } = run.frame;
    run.act("cut");
    const q = Math.sqrt((2 * mass) / r);
    near(back, (1 + q) / 2, 1e-9, "what comes back");
    // what falls in: k₂ = (u + (∂ₜ − u)/q)/2, whose turn is (L + (g_tφ − L)/q)/2
    const L = path.l;
    const [energy, turn] = [(1 - q) / 2, (L + ((-2 * spin * mass) / r - L) / q) / 2];
    const J = spin * mass * mass + 0.05 * mass * turn;
    const before = irreducible(mass, spin);
    mass += 0.05 * energy;
    spin = J / (mass * mass);
    power += 0.05 * (back - 1);
    near(run.readings.mass, mass, 1e-9, "mass");
    near(run.readings.spin, spin, 1e-9, "spin");
    near(run.readings.locked, irreducible(mass, spin), 1e-9);
    assert.ok(irreducible(mass, spin) > before, "the horizon grows");
    near(run.readings.power, power, 1e-9);
    near(1 - mass, power, 1e-12, "the lamps get what the hole has lost");
    while (run.frame.phase !== "aim") run.advance(0.1);
    assert.equal(run.frame.towns, Math.floor(1000 * power));
    assert.equal(run.frame.lamps.filter((t) => t !== null).length, run.frame.towns);
    near(numbers(row(run, "Its mass"))[0], 100 * mass, 0.051);
  }
});

test("generator: the capsules and the light go where the integrals say", () => {
  const run = start("generator");
  run.act("begin");
  run.act("aim", 2.05);
  run.advance(0.1);
  run.act("throw");
  const { path } = run.frame.capsule;
  const at = (way, r, mass = 1) => { // the angle where a way that goes in has come to r, between two rows
    const i = way.r.findIndex((v) => v < r * mass);
    const s = (way.r[i - 1] - r * mass) / (way.r[i - 1] - way.r[i]);
    return way.phi[i - 1] + s * (way.phi[i] - way.phi[i - 1]);
  };
  for (const r of [5, 2, 1.3]) near(at(path, r), fall(0.998, 1, 2.05, 1, 9, r).phi, 2e-3, `the angle down to ${r}`);
  // cut on the way in, close to the last chance: the light goes in further, turns, and comes out
  run.advance(path.lost - 0.5);
  run.act("cut");
  const { light } = run.frame;
  const q = Math.sqrt(2 / light.r);
  const [E, L] = [(1 + q) / 2, (2.05 - ((-2 * 0.998) / light.r - 2.05) / q) / 2];
  const f = (r) => E * E * r ** 3 + (0.998 ** 2 * E * E - L * L) * r + 2 * (L - 0.998 * E) ** 2;
  let [lo, hi] = [Math.sqrt((L * L - 0.998 ** 2 * E * E) / 3) / E, light.r];
  for (let i = 0; i < 200; i++) {
    const m = (lo + hi) / 2;
    if (f(m) < 0) lo = m;
    else hi = m;
  }
  near(Math.min(...light.one.r), hi, 1e-3 * hi, "where the light turns");
  // from its turning point with r = r₀ + s², so that nothing is infinite there
  const way = (to) => {
    let phi = 0;
    const n = 40000;
    const top = Math.sqrt(to - hi);
    for (let i = 0; i < n; i++) {
      const s = ((i + 0.5) * top) / n;
      const r = hi + s * s;
      phi += ((2 * s * top) / n) * (((1 - 2 / r) * L + (2 * 0.998 * E) / r) / (r * r - 2 * r + 0.998 ** 2)) * (r * r / Math.sqrt(r * f(r)));
    }
    return phi;
  };
  near(light.one.phi.at(-1), way(light.r) + way(light.one.r.at(-1)), 5e-3, "how far round it goes");
});

test("generator: too late is too late, and what is swallowed makes the hole heavier by all of it", () => {
  const run = start("generator");
  run.act("begin");
  run.act("aim", 2.0);
  run.advance(0.1);
  run.act("throw");
  const { path } = run.frame.capsule;
  run.advance(path.lost + 0.02);
  assert.equal(run.frame.capsule.lost, true);
  assert.match(told(run).story, /Too late/);
  run.act("cut");
  assert.equal(run.frame.phase, "fed");
  near(run.readings.mass, 1.05, 1e-12);
  near(run.readings.spin, (0.998 + 0.05 * 2.0) / 1.05 ** 2, 1e-12);
  for (let i = 0; i < 2; i++) {
    while (run.frame.phase !== "aim") run.advance(0.1);
    run.act("aim", 1.9);
    run.advance(0.1);
    run.act("throw");
    while (run.frame.phase === "fall") run.advance(0.1);
  }
  run.advance(3);
  assert.deepEqual([run.frame.phase, run.frame.over, run.readings.towns], ["over", "full", 0]);
});

test("generator: a hole fed when it is tired spins faster, and one that is played without a fault gives 79 lamps", () => {
  const game = (feed) => {
    const run = start("generator");
    run.act("begin");
    const spins = [];
    for (let i = 0; i < 60 && run.frame.phase !== "over"; i++) {
      const spin = run.readings.spin;
      const eat = feed && run.readings.best < 1.08 && run.readings.fed < 2;
      run.act("aim", 2 * (1 + Math.sqrt(1 - spin)) * 0.999);
      run.advance(0.1);
      run.act("throw");
      if (!eat) {
        run.advance(run.frame.capsule.path.lost - 0.02);
        run.act("cut");
      }
      while (!["aim", "over"].includes(run.frame.phase)) run.advance(0.25);
      if (eat) spins.push(run.readings.spin - spin);
    }
    return { towns: run.readings.towns, throws: run.readings.throws, spins };
  };
  const plain = game(false);
  assert.ok(Math.abs(plain.towns - 79) <= 1 && plain.throws === 16, JSON.stringify(plain));
  const fed = game(true);
  assert.ok(fed.towns >= 100 && fed.spins.length === 2 && fed.spins.every((v) => v > 0), JSON.stringify(fed));
});

test("generator: far out the weaker flash can get away where the better one falls in, and the hole gets only what fell", () => {
  const it = new Station({ help: "full", pace: "usual" });
  it.begin();
  it.hole = { mass: 1, spin: 0.9, locked: gr.station(0.9).locked }; // as after a few throws
  it.aim(1.9);
  it.throw();
  const { at, r } = it.fall;
  it.advance(at[r.findIndex((v) => v < 3)]);
  const now = it.frame().capsule.r;
  it.cut();
  const { light, last, hole } = it.frame();
  near(light.back, (1 - Math.sqrt(2 / now)) / 2, 1e-9, "the weaker one comes back");
  assert.deepEqual([last.kind, it.fed, light.one.end, light.two.end], ["loss", 0, "away", "swallowed"]);
  near(hole.mass, 1 + 0.05 * (1 - light.back), 1e-12, "the hole's mass");
});

test("generator: help can be changed in the middle of a throw, and the best goes by the most that a game has had", () => {
  const run = start("generator");
  run.act("begin");
  run.set({ help: "none" });
  assert.equal(run.frame.help, "none");
  run.act("throw");
  run.advance(1.5);
  const drawn = (help) => {
    run.set({ help });
    const c = new Recorder("x");
    run.demo.pictures.stage.still(c, { frame: run.frame, params: run.params, t: run.t, w: 600, h: 400, theme: themes.dark, keep: {}, room: 0, ratio: 1 });
    return c.svg(600, 400).length;
  };
  assert.ok(drawn("none") < drawn("light"), "the light's way is drawn only with help");
  assert.ok(run.t > 1.4, "and the game goes on");
});

// --- a drawn gravitational wave. Two masses m at the ends of a turning rod of half length R, seen from above, at speed v: h₊ and h× swing with 8 (Gm/c²D)(v/c)², twice a turn, and
//     (128/5) (c⁵/G) (Gm/c²)² (v/c)⁴ (ω/c)² leaves in waves. What the detectors make of it is put together here from their surveys and from Ajith's fit to the noise of LIGO.
const C = 299792458;
const [GM, GMC] = [1.32712440018e20, 1.32712440018e20 / C ** 2]; // a Sun's, m
const LY = 9.4607304725808e15;
const SITE = { // latitude, longitude, height; the arms from north through east (LIGO-T980044, VIR-NOT-CAS-1400-61)
  Hanford: [46.4551467, -119.4076571, 142.554, 324.0006, 234.0006], Livingston: [30.5628943, -90.7742404, -6.574, 252.2835, 162.2835], Virgo: [43.6314145, 10.5044966, 51.884, 19.4326, 289.4326],
};
const inner = (a, b) => a.reduce((s, v, i) => s + v * b[i], 0);
/** A place on the ellipsoid of WGS 84, and where north and east are there. */
function ground([lat, lon, height, ...arms]) {
  const [p, l] = [lat * DEGREE, lon * DEGREE];
  const n = 6378137 / Math.sqrt(1 - 0.00669437999014 * Math.sin(p) ** 2);
  const at = [(n + height) * Math.cos(p) * Math.cos(l), (n + height) * Math.cos(p) * Math.sin(l), (n * (1 - 0.00669437999014) + height) * Math.sin(p)];
  const north = [-Math.sin(p) * Math.cos(l), -Math.sin(p) * Math.sin(l), Math.cos(p)];
  const east = [-Math.sin(l), Math.cos(l), 0];
  return { at, arms: arms.map((a) => north.map((v, i) => Math.cos(a * DEGREE) * v + Math.sin(a * DEGREE) * east[i])) };
}
const above = (lon, lat) => [Math.cos(lat * DEGREE) * Math.cos(lon * DEGREE), Math.cos(lat * DEGREE) * Math.sin(lon * DEGREE), Math.sin(lat * DEGREE)];
/** The part of a wave from above that a detector hears, √(F₊² + F×²), for two directions across the line of sight. */
function hears({ arms: [u, v] }, n) {
  const flat = Math.hypot(n[0], n[1]);
  const a = [-n[1] / flat, n[0] / flat, 0];
  const b = [n[1] * a[2] - n[2] * a[1], n[2] * a[0] - n[0] * a[2], n[0] * a[1] - n[1] * a[0]];
  const [ua, ub, va, vb] = [inner(u, a), inner(u, b), inner(v, a), inner(v, b)];
  return Math.hypot((ua * ua - ub * ub - va * va + vb * vb) / 2, ua * ub - va * vb);
}
/** Noise of LIGO as designed, 1/Hz (Ajith 2011, arXiv:1107.1267, eq. 4.7). */
const ligo = (f, x = f / 245.4) => 1e-48 * (0.0152 * x ** -4 + 0.2935 * x ** (9 / 4) + 2.7951 * x ** (3 / 2) - 6.508 * x ** (3 / 4) + 17.7622);
/** What a text gives as 1.2 × 10⁻²¹. */
const small = (text) => { const [, a, e] = /([\d.]+) × 10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)/.exec(text); return +a * 10 ** Number([...e].map((d) => (d === "⁻" ? "-" : "⁰¹²³⁴⁵⁶⁷⁸⁹".indexOf(d))).join("")); };
/** A drawing by hand: seven rounds, opening over the first quarter and closing over the last. */
const rounds = (turns = 7) => Array.from({ length: 1201 }, (_, i) => {
  const s = i / 1200;
  const r = 0.8 * Math.sin(Math.PI * Math.min(2 * s, 2 - 2 * s, 0.5)) ** 2;
  return [s, r * Math.cos(2 * Math.PI * turns * s), r * Math.sin(2 * Math.PI * turns * s)];
});
/** How long it is as loud as in the middle, by the square of the wave: that goes as r⁴, r as sin² while the circle opens and closes, and the average of sin⁸ is 35/128. */
const LOUD = 0.5 + (0.5 * 35) / 128;
const shrunk = Math.exp(-((2 * Math.PI * 7 * 0.003) ** 2) / 2);
const drawnRound = (params) => {
  const run = start("message", { smooth: 0.003, noise: "off", detectors: "H+L+V", ...params });
  run.act("draw", rounds());
  return run;
};

test("message: a circle gives the waves, the size and the lost energy of two masses on a rod", () => {
  for (const [lasts, fastest, suns, distance] of [[0.1, 0.1, 1.4, 2.5e7], [0.5, 0.05, 30, 1e8], [600, 0.2, 10, 1e6]]) {
    const run = drawnRound({ lasts, fastest, suns, distance });
    const { wave } = run.frame;
    const omega = (2 * Math.PI * 7) / lasts;
    const h = 8 * ((suns * GMC) / (distance * LY)) * fastest ** 2;
    // the fastest moment may be where the circle opens, so its size is asked for and the rest follows from it. Smoothing by a bell curve makes a circle smaller by exp(−(ωσ)²/2)
    const v = (shrunk * 0.8 * wave.size * omega) / C;
    assert.ok(v > 0.95 * fastest && v < 1.001 * fastest, `${v} of ${fastest}`);
    const list = gr.strainOf(-0.1 * lasts, 0.1 * lasts, 400);
    for (let i = 0; i < 400; i++) near(Math.hypot(list[2 * i], list[2 * i + 1]) / (h * (v / fastest) ** 2), 1, 2e-3, "strain");
    const power = (128 / 5) * (suns * GMC) ** 2 * v ** 4 * (omega / C) ** 2; // of c⁵/G
    near((wave.energy * GMC) / (power * LOUD * lasts * C), 1, 0.05, "energy");
    near(small(told(run).figure[0]) / wave.peak, 1, 0.05);
  }
});

test("message: gaps and loudness are those of the surveys and of LIGO's noise", () => {
  for (const [longitude, latitude] of [[-73, -40], [20, 50], [150, 0], [-100, 80]]) {
    const run = drawnRound({ lasts: 0.07, longitude, latitude, distance: 1.2e7 });
    const { wave, heard } = run.frame;
    const n = above(longitude, latitude);
    const place = Object.fromEntries(Object.entries(SITE).map(([k, v]) => [k, ground(v)]));
    const early = Object.values(place).map(({ at }) => inner(at, n) / C);
    early.forEach((v, k) => near(wave.detectors[k].early, v, 2e-9, "seconds before the middle of the Earth"));
    const f = (2 * 7) / 0.07; // two waves a turn: 200 Hz
    const v = (shrunk * 0.8 * wave.size * Math.PI * f) / C;
    const h = 8 * ((1.4 * GMC) / (1.2e7 * LY)) * v * v;
    for (const [name, k] of [["Hanford", 0], ["Livingston", 1]]) {
      // ρ² = 4∫|h̃|²/S df = 2∫h²dt/S, and h² is half of its square on average
      const ratio = Math.sqrt((hears(place[name], n) ** 2 * h * h * 0.07 * LOUD) / ligo(f));
      near(heard[k].ratio / ratio, 1, 0.04, `${name} from ${longitude}, ${latitude}`);
      if (ratio > 0.4) near(numbers(row(run, name))[0] / heard[k].ratio, 1, 0.06, name);
    }
    run.seek(1);
    run.seek(1);
    const loud = Object.keys(SITE).filter((_, k) => heard[k].ratio >= 4);
    const first = Math.min(...early.map((e) => -e));
    for (const name of loud) {
      const gap = -early[Object.keys(SITE).indexOf(name)] - first;
      if (gap > 1e-7) near(numbers(row(run, name).split("noise,")[1])[0], 1000 * gap, 0.051, `${name}, ms later`);
      else assert.match(row(run, name), /first on the ground/);
    }
    // each circle on the sky holds the source, and so does one of the crossings
    const { rings, crossings } = run.frame.found;
    if (rings.length < 3) continue;
    for (const r of rings) near(inner(r.axis, n), r.cos, 1e-6);
    near(Math.max(...crossings.map((c) => inner(c, n))), 1, 1e-9);
  }
});

test("message: one line is for LIGO or for LISA, as it goes fast or slowly", () => {
  const presets = find("message").presets;
  const [fast, slow] = ["For LIGO", "The same line, for LISA"].map((k) => start("message", presets[k], 1));
  assert.match(row(fast, "Livingston"), /^heard/);
  assert.equal(row(fast, "LISA"), "nothing");
  assert.match(row(slow, "LISA"), /^heard/);
  for (const k of ["Hanford", "Livingston", "Virgo"]) assert.equal(row(slow, k), "nothing");
  // the same top speed: h goes with 1/distance only, and lengths with time
  near((slow.frame.wave.peak * 3e6) / (fast.frame.wave.peak * 2.5e7), 1, 1e-6);
  near(slow.frame.wave.size / fast.frame.wave.size / (4000 / 0.15), 1, 1e-6);
});

test("message: only a wave longer than the Earth is said to squeeze all of it at once", () => {
  const { presets } = find("message");
  const says = (params) => told(start("message", params, 0.5)).story;
  for (const name of ["For LIGO", "SOS", "GW170814"]) assert.match(says(presets[name]), /at the speed of light/, name);
  assert.match(says(presets["The same line, for LISA"]), /at once/);
  // seven rounds make fourteen waves: 25 000 km long, which is twice the Earth, at 14 / 1.19 s
  const run = drawnRound({ lasts: 1.1 });
  run.seek(0.5);
  assert.match(told(run).story, /at the speed of light/);
  near(run.frame.pitch, 14 / 1.1, 0.6);
  run.set({ lasts: 1.3 });
  run.seek(0.5);
  assert.match(told(run).story, /at once/);
});

test("message: GW170814 is heard, and found, as it was", () => {
  const heardAll = (preset) => {
    const run = start("message", find("message").presets[preset], 1);
    run.seek(1); // where it came from is worked out once nothing moves
    return run;
  };
  const run = heardAll("GW170814");
  // PRL 119, 141101: 9.7, 14.8 and 4.8 times the noise (this day's noise moves that by one or so), 8 and 14 ms after Livingston
  for (const [name, ratio, later] of [["Hanford", 9.7, 8], ["Livingston", 14.8, 0], ["Virgo", 4.8, 14]]) {
    const [r, ms = 0] = numbers(row(run, name));
    near(r, ratio, 0.25, name);
    near(ms, later, 0.5, name);
  }
  const n = above(-72.97, -44.95);
  const found = (it) => numbers(row(it, "Where"))[0];
  assert.ok(found(run) > 10 && found(run) < 60, row(run, "Where"));
  const nearest = Math.max(...run.frame.found.pieces.map((p) => inner(p.n, n)));
  assert.ok(Math.acos(nearest) / DEGREE < 12, "the patch is near the published place");
  const two = heardAll("Only LIGO");
  assert.ok(found(two) > 5 * found(run), `${found(two)} and ${found(run)}`);
  assert.equal(two.frame.found.crossings, null);
  near(small(row(run, "Free masses")) / (0.5 * run.frame.wave.peak * 6371008.8), 1, 0.15);
});

test("message: free masses move by half the strain added up on the way from the middle of the Earth", () => {
  const { wave } = start("message", { source: "round", lasts: 0.07 }).frame;
  const larger = 0.1 / wave.peak;
  const step = 1e-5;
  const list = gr.strainOf(-0.08, 0.08, 16001);
  const h = (t, k) => { const u = (t + 0.08) / step; const i = Math.floor(u); return list[2 * i + k] + (u - i) * (list[2 * i + 2 + k] - list[2 * i + k]); };
  const R = 6371008.8 / C;
  for (const u of [above(10, 5), above(-60, 30), above(130, -50), wave.x, wave.y, wave.n]) {
    const [a, b, c] = [wave.x, wave.y, wave.n].map((e) => inner(e, u));
    // a place at s u gets at t what the middle gets at t + s u·n/c
    for (const t of [-0.01, 0, 0.013]) {
      let sum = 0;
      for (let i = 0; i < 400; i++) { const s = (i + 0.5) / 400; const at = t + R * s * c; sum += (h(at, 0) * (a * a - b * b) + 2 * h(at, 1) * a * b) / 400; }
      near(gr.stretched(t, "ripples", larger, u)[0], 1 + 0.5 * larger * sum, 2e-4);
      near(gr.stretched(t, "usual", larger, u)[0], 1 + 0.5 * larger * (h(t, 0) * (a * a - b * b) + 2 * h(t, 1) * a * b), 2e-4);
    }
  }
});

test("message: a long list still arrives when the memory has to grow for it", () => {
  const { wave } = start("message").frame;
  const n = 400000; // some 10 MB, more than was ever asked for
  const list = Array.from({ length: n }, () => wave.x).flat();
  const got = gr.stretched(0, "ripples", 0.1 / wave.peak, list);
  assert.equal(got.length, n);
  assert.equal(got.at(-1), gr.stretched(0, "ripples", 0.1 / wave.peak, wave.x)[0]);
});

// --- gas round two holes. How it moves is checked in crates/grkit-methods/tests, against closed forms; here it is whether the lab shows what comes out of that
const gasAt = (params, t) => {
  const run = new Run(find("gas"), { many: "few", by: "js", ...params }, { seed: 1 });
  run.seek(t);
  return run;
};

test("gas: it begins even, where the page says, and none of it gets lost", () => {
  for (const params of [{}, { ratio: 4, way: "against" }]) {
    const run = gasAt({ many: "auto", ...params }, 0);
    for (let i = 0; i < 8; i++) run.seek(0); // all bodies come, 65,536
    const { where, rings, facts, map, w, h, sight } = run.frame;
    const q = params.ratio ?? 1;
    const m = [q / (1 + q), 1 / (1 + q)];
    facts.discs.forEach(([from, to], k) => {
      near(from, 6 * m[k], 1e-9, "a disc begins at the last stable orbit");
      // nine tenths of the Roche lobe by Eggleton's formula, and nine tenths of it
      const x = Math.cbrt(m[k] / m[1 - k]);
      near(to / run.frame.apart, (0.9 * 0.49 * x * x) / (0.6 * x * x + Math.log(1 + x)), 0.003, "and ends inside the lobe");
      near(where[k][k], 1, 1e-12, "all of it is beside its own hole");
    });
    // over the rings round the middle where the big ring is, there is as much gas as there was
    const { reach: [low, high], rings: n } = gr.FALL;
    let [all, room] = [0, 0];
    for (let i = 0; i < n; i++) {
      const [a, b] = [0, 1].map((s) => low * (high / low) ** ((i + s) / n));
      if (a < facts.ring[0] || b > facts.ring[1]) continue;
      near(rings[2][i], 1, 0.03, `the ring from ${a.toFixed(0)} on`);
      all += rings[2][i] * (b * b - a * a);
      room += b * b - a * a;
    }
    near(all / room, 1, 0.005, "the whole ring");
    // and the map has it all. Its step is that of the picture's height
    const step = (2 * sight.half) / h;
    const gas = [0, 0, 0];
    map.forEach((v) => {
      const all = gr.gasAt(v >>> 20) * step * step;
      const [one, other] = [((v >>> 10) & 1023) / 1023, (v & 1023) / 1023];
      gas[0] += all * one; gas[1] += all * other; gas[2] += all * (1 - one - other);
    });
    assert.equal(map.length, w * h);
    facts.discs.forEach(([from, to], k) => near(gas[k] / (Math.PI * (to * to - from * from)), 1, 0.03, "the map's small disc"));
  }
  for (const t of [400, 2500]) for (const shares of gasAt({}, t).frame.where) near(shares.reduce((a, b) => a + b), 1, 1e-9, "every body is somewhere");
});

test("gas: on a slow computer a picture that stands still says that more is to come, until all of it is there", (t) => {
  // a clock on which every look at it takes longer than a picture may while it plays
  let now = 0;
  t.mock.method(performance, "now", () => (now += 20));
  const run = gasAt({ many: "some" }, 4);
  assert.ok(run.frame.more, "the first picture has only a few, and says so");
  const few = run.frame.count;
  for (let i = 0; i < 200 && run.frame.more; i++) run.seek(4);
  assert.ok(!run.frame.more && run.frame.count > few, `${few} bodies, then ${run.frame.count}`);
  const { holes, one } = run.frame;
  for (const { m, dark, stable } of holes) assert.deepEqual([dark, stable].map((v) => +(v / m).toFixed(12)), [2, 6], "where no light comes out, and where no circle is stable");
  near(one, 2, 1e-12, "and what they become");
});
test("gas: the holes fall together in the time that they take by their waves, and wear the small discs down", () => {
  const first = gasAt({}, 0);
  const { apart, from } = first.frame;
  // T = 5 d⁴/(256 η) for two points (Peters 1964), which is the first term only
  near(-from / ((5 * apart ** 4) / 64), 1, 0.2, "the time to the peak");
  const left = [0, 2000, 4500].map((t) => gasAt({}, t).frame.where).map((w) => (w[0][0] + w[1][1]) / 2);
  assert.ok(left[0] > left[1] && left[1] > left[2] + 0.1, `what is left: ${left}`);
  const last = gasAt({}, -from + 100);
  assert.ok(last.frame.where[0][0] < 0.01 && last.frame.where[2][2] > 0.5, "no small discs at the end, but the ring");
  assert.match(told(last).story, /^One hole is left/);
});

test("gas: held apart the holes clear a gap to about twice their distance, and two alike treat their discs alike", () => {
  const run = gasAt({ orbit: "held", gap: 1, many: "some" }, 3500);
  const { rings, apart, where } = run.frame;
  const { reach: [low, high], rings: n } = gr.FALL;
  const at = (r) => rings[2][Math.floor((Math.log(r / low) / Math.log(high / low)) * n)];
  near(run.frame.apart, run.frame.first, 1e-9, "they stay where they are");
  assert.ok(at(1.4 * apart) < 0.3 && at(2.6 * apart) > 0.8, `the gap: ${at(1.4 * apart)} and ${at(2.6 * apart)}`);
  near(where[0][0], where[1][1], 0.05, "one disc like the other");
});

test("gas: as a fluid it begins as the gas that falls does, keeps what it has, and says how far it has come", () => {
  const falls = gasAt({ many: "auto" }, 0);
  for (let i = 0; i < 8; i++) falls.seek(0);
  const run = gasAt({ gas: "fluid" }, 0);
  const { rings: [ring], near, map, w, h, first, apart } = run.frame;
  assert.equal(map.length, w * h);
  near.forEach((v) => assert.ok(v > 0));
  const whole = near[0] + near[1] + near[2];
  assert.ok(Math.abs(whole - 1) < 1e-9, `all of it is there: ${whole}`);
  assert.equal(apart, first);
  // the same ring, but for its soft edges: compared where both are even
  const { reach: [low, high], rings: n } = gr.FALL;
  const gas = (of) => of.reduce((sum, v, i) => {
    const r = low * (high / low) ** ((i + 0.5) / n);
    return r > 1.8 * apart && r < 3 * apart ? sum + v * r * r : sum;
  }, 0);
  assert.ok(Math.abs(gas(ring) / gas(falls.frame.rings[2]) - 1) < 0.02, `as much gas in the ring: ${gas(ring) / gas(falls.frame.rings[2])}`);
  do run.seek(25); while (run.frame.more);
  const then = run.frame;
  assert.ok(Math.abs(then.t - 25) < 0.2, "a step or less from there");
  const lost = 1 - then.near.reduce((a, b) => a + b);
  assert.ok(lost > 0 && lost < 0.02, `what the holes have: ${lost}`);
  assert.match(row(run, "Cells"), /^108 by 108, by the processor$/);
  run.seek(0);
  assert.ok(Math.abs(run.frame.near[2] - near[2]) < 1e-12, "and back to the beginning");
});

test("gas: without a graphics card GRKit shows the 3D view itself, coarse at first, with the sky that is asked for", () => {
  const seen = (params) => {
    const run = gasAt({ seen: "eye", ...params }, 0);
    const { sky, by, more, near } = run.frame;
    assert.equal(by, "js");
    assert.equal(sky.pixels.length, 4 * sky.w * sky.h);
    assert.ok(near[2] > 0.9);
    return { run, sky, more };
  };
  const { run, sky, more } = seen({});
  assert.ok(more, "the gas is still on its way to where the light needs it");
  assert.match(row(run, "The gas is on its way"), /which its light needs/);
  assert.match(row(run, "Rays of light"), /^1,536 for this picture$/);
  const lit = (pixels) => pixels.reduce((n, v, k) => n + (k % 4 === 0 && v > 60), 0);
  assert.ok(lit(sky.pixels) > 100, `the discs glow: ${lit(sky.pixels)} points`);
  // where nothing is behind it the corners are black, and squares light them up
  const corner = ({ sky: { pixels } }) => Math.max(...pixels.subarray(0, 3));
  assert.ok(corner(seen({ sky: "nothing", lines: "0", wide: 80 })) < 3);
  assert.ok(corner(seen({ sky: "chequers", lines: "0", wide: 80 })) > 60);
  // the less opaque it is the less of what is behind it is held back, and it gives out its heat all the same
  const eye = { tilt: 0.3, turn: 0, far: 90, half: 0.3, fine: 0.2 };
  const look = { bent: true, colour: true, beamed: true, late: true };
  const [thin, thick] = [0.02, 20].map((deep) => gr.fluidRays(0, eye, { ...look, deep }, 24, 16));
  let [light, all, through] = [0, 0, 0];
  for (let k = 0; k < 24 * 16; k++) {
    light += thin[7 * k + 4];
    all += thick[7 * k + 4];
    through = Math.max(through, thick[7 * k + 6] - thin[7 * k + 6]);
  }
  assert.ok(through <= 1e-9);
  assert.ok(Math.abs(light / all - 1) < 0.25, `as bright when it is thin: ${light / all}`);
});

test("gas: a run that had to make room for others goes on from where it was, and a fluid goes back even by one step", () => {
  const some = (ratio) => gr.fall({ ratio, rounds: 5, lobe: 0.5, ring: [30, 40] }, true);
  const mine = some(1);
  const dt = 0.4 * gr.fluid(48, 0.1, 0.1).least;
  gr.fluidGo(dt, 3);
  gr.fallGo(gr.fallAdd(50), 20);
  const [cells, bodies] = [[...gr.fluidCells()], [...gr.fallBodies(0, 50)]];
  const other = some(2);
  gr.fluid(32, 0.1, 0.1);
  for (let k = 0; k < 2; k++) {
    assert.ok(gr.fallAgain(mine));
    assert.deepEqual([...gr.fluidCells()], cells);
    assert.deepEqual([...gr.fallBodies(0, 50)], bodies);
    assert.ok(gr.fallAgain(other));
    assert.equal(gr.fluidCells().length, 3 * 32 * 32);
  }
  for (const ratio of [3, 4, 5]) some(ratio); // and three are kept beside the one that goes on
  assert.ok(!gr.fallAgain(mine));
  assert.ok(gr.fallAgain(other) === false && some(1).id > other.id);

  const run = gasAt({ gas: "fluid" }, 0);
  const begun = run.frame.near;
  run.seek(1);
  const { at } = run.frame;
  assert.ok(at > 0);
  run.seek(0.3 * at);
  run.seek(0);
  assert.equal(run.frame.at, 0);
  assert.deepEqual(run.frame.near, begun);
});

test("gas: what the notes say of sizes follows from the formulas that they name", () => {
  const notes = find("gas").notes.flat().join(" ");
  const widest = 0.464 - 0.38 * 0.5; // Holman and Wiegert 1999, circles round one of two alike
  assert.match(notes, /about 0\.27 of the distance to an equal one/);
  near(widest, 0.27, 0.005);
  near((6 * 0.5) / widest, 11, 0.1);
  near(1.6 + 4.12 * 0.5 - 5.09 * 0.25, 2.4, 0.05); // and round both, by the same paper
});

// --- two clouds of gas. What the gas does is checked in crates/grkit-methods/tests/clouds.rs; here it is whether the lab says and does what comes out of that
/** At the time `t`, with all the steps to there done: by itself the lab stops now and then to show how far it is. */
const along = (run, t) => {
  do run.seek(t); while (run.frame.now.t < t * (1 - 1e-6));
  return run.frame.now;
};
const cloudsAt = (params, t = 0) => {
  const run = new Run(find("clouds"), { by: "js", ...params }, { seed: 1 });
  along(run, t);
  return run;
};
const SUNS = 1e6 / gr.unit(1000).km; // thousand Suns whose GM/c² is a million km

test("clouds: each begins as it is asked to, in balance, and in the whole none of it moves", () => {
  const { now, r, gamma, unit } = cloudsAt({ one: 30, two: 10, wide1: 1, wide2: 0.8, near: 0, fast: 1 }).frame;
  const [a, b] = [30 / SUNS, 10 / SUNS];
  assert.deepEqual([r, gamma], [[1, 0.8], 5 / 3]);
  near(now.mass, a + b, 1e-3 * a);
  near(now.first, a, 1e-3 * a);
  near(unit, Math.sqrt(1 / (a + b)), 1e-9);
  // −(3/(5 − n))m²/R for each with n = 3/2, and −ab/d between them. In balance the heat is half of what holds a cloud together, and points that come from far away at rest have together no energy
  const own = (6 / 7) * (a * a + (b * b) / 0.8);
  near(now.inner / own, 0.5, 0.01);
  near((now.moving + now.inner + now.bound) / own, -0.5, 0.01);
});

test("clouds: a limit is Einstein's, and no slider goes past nine tenths of it", () => {
  const demo = find("clouds");
  const notes = demo.notes.flat().join(" ");
  const { compact } = gr.meetingLimit(5 / 3);
  near(1 / compact, Number(notes.match(/at \$R=([\d.]+)\$ times/)[1]), 0.005);
  near(0.9 * compact, 1 / 4, 0.01); // "off by a quarter"
  for (const [gamma, wide] of [[5 / 3, 1], [1.5, 0.4], [2, 2]]) {
    const run = cloudsAt({ gamma, wide1: wide, one: 400 });
    near(run.params.one / ((gr.meetingLimit(gamma).compact * wide * SUNS) / 2), 0.9, 0.003, `Γ = ${gamma}`);
  }
});

test("clouds: slow ones can't be asked to pass farther off than they can", () => {
  near(cloudsAt({ near: 1.2, fast: 0.6 }).params.near, 0.7, 1e-9); // 1.3·0.36/0.64, down to a step of the slider
  near(cloudsAt({ near: 1.2, fast: 0.9 }).params.near, 1.2, 1e-9);
});

test("clouds: made heavier on the way, its gas weighs more from there on and goes on as fast; back at an earlier time it is as it was", () => {
  const run = cloudsAt({ one: 20, two: 20, near: 0.3 }, 4);
  const before = run.frame.now;
  const early = along(run, 2);
  const again = along(run, 4);
  near(again.inner / before.inner, 1, 0.01, "by other steps");
  run.set({ one: 30 });
  const after = run.frame.now;
  assert.equal(after.t, again.t);
  near(after.first / again.first, 1.5, 1e-9);
  near(after.mass / again.mass, 1.25, 1e-6);
  near(after.moving / again.moving, 1.25, 2e-3); // both are as fast as each other
  near(along(run, 5).first / after.first, 1, 1e-6);
  near(along(run, 2).first, early.first, 1e-12);
  near(run.frame.now.inner, early.inner, 1e-9);
  near(along(run, 4.5).first / after.first, 1, 1e-6, "the change is made again on the way");
  // back before a change, a new one starts from what the gas weighs there, and not from what the slider said last
  along(run, 2);
  assert.deepEqual(run.frame.m, [20, 20]);
  run.set({ one: 40 });
  near(run.frame.now.first / early.first, 2, 1e-9);
  near(run.frame.m[0], 40, 1e-9);
  run.seek(0);
  run.set({ two: 40 });
  near(run.frame.now.mass * SUNS, 80, 0.1, "at the beginning it is a new pair");
  assert.equal(run.frame.changed, 0);
});

test("every lab has notes, a line and a still of its own", () => {
  assert.deepEqual(demos.map((d) => d.name), ["orbits", "lens", "trip", "merger", "gas", "clouds", "message", "generator"]);
  for (const demo of demos) assert.ok(demo.notes.length >= 3 && demo.line.length < 90, demo.name);
});
