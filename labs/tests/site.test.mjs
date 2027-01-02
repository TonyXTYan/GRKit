// The labs' pages as labs/tools/pages.mjs writes them, run without a browser: page.mjs of QMKit stands in for the page, with no WebGL 2 and no workers, so
// the lens is drawn by the processor and the trip on the page's own thread. It checks what the pages do and say, not how they look: that is
// labs/tests/browser.mjs, with real browsers.
//     node --test labs/tests/numbers.test.mjs labs/tests/site.test.mjs

import { test, after } from "node:test";
import assert from "node:assert/strict";
import { cpSync, existsSync, mkdirSync, mkdtempSync, readFileSync, rmSync } from "node:fs";
import { tmpdir } from "node:os";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { clock, frames, heard, observers, parse, run, settle } from "./page.mjs";
import { demos, find } from "../all.js";
import { Run } from "../kit/run.js";
import { read as readAddress } from "../kit/given.js";
import { asFrame, asLink, asPage, asSlide } from "../kit/advanced.js";
import { asFile, fromFile } from "../kit/share.js";
import { serve } from "../kit/worker.js";
import { still, stillTime } from "../kit/still.js";
import { html, plain } from "../kit/tex.js";
import { defaults, settle as settled } from "../kit/define.js";
import { GUIDE, cards, embed, explanation, page, reading, write } from "../tools/pages.mjs";
import { version } from "../tools/pages/dates.mjs";
import { chartOf } from "../parts/trip-chart.js";
import { component } from "../texcast.js";
import { bounded, settings } from "../tools/pages/explained.mjs";
import { about, known } from "../tools/pages/parts.mjs";
import { held, kept } from "../tools/pages/kept.mjs";
import { lasting } from "../tools/pages/lasting.mjs";
import { changed } from "../tools/pages/take.mjs";

const { place } = await import("../page.js");
const { mount } = await import("../kit/mount.js");
const root = fileURLToPath(new URL("../..", import.meta.url));
const labs = join(root, "labs");
const out = mkdtempSync(join(tmpdir(), "grkit-labs-"));
after(() => rmSync(out, { recursive: true }));
mkdirSync(join(out, "lab"));
for (const file of ["main.js", "embed.js", "page.js", "apart.js", "open.js", "grkit.wasm", ...demos.map((d) => `${d.name}.js`)]) cpSync(join(labs, file), join(out, "lab", file));
for (const folder of ["kit", "parts"]) cpSync(join(labs, folder), join(out, "lab", folder), { recursive: true });
cpSync(join(root, "site/index.html"), join(out, "index.html"));
for (const file of ["apple.js", "live.js"]) cpSync(join(root, "site/intro", file), join(out, "intro", file));
write(out);
const read = (file) => readFileSync(join(out, file), "utf8");

let view = null;
const open = async (name) => {
  view?.destroy();
  parse(page(find(name)));
  view = place(find(name), document.querySelector(".demo"));
  settle([document.querySelector(".demo")]);
  await run(4);
  return view;
};
const canvas = (i = 0) => document.querySelectorAll(".demo canvas")[i];
const words = () => document.querySelector(".demo").textContent;
const button = (text) => document.querySelectorAll(".demo button").find((e) => e.textContent === text);
/** What a person reads of a page: its words, with no scripts, styles or addresses, and what a screen reader says of its pictures. */
const visible = (html) => html.replace(/<(script|style)[\s\S]*?<\/\1>/g, "").replace(/<!--[\s\S]*?-->/g, "").replace(/<(?:"[^"]*"|[^>"])*>/g, (tag) => (/(?:alt|title|aria-label|content)="([^"]*)"/.exec(tag)?.[1] ?? " "));

test("each lab has a page of its own that starts, plays, and says no nonsense", async () => {
  for (const demo of demos) {
    await open(demo.name);
    assert.equal(document.querySelector("title").textContent, `${demo.title} · GRKit labs`);
    assert.deepEqual(document.querySelectorAll("h1").map((e) => e.textContent), [demo.title]);
    assert.ok(document.querySelectorAll(".demo canvas").every((c) => c.context && c.width > 1), demo.name);
    const from = view.t;
    await run(12);
    assert.ok(view.playing && view.t > from, `${demo.name} plays`);
    for (const [name, preset] of Object.entries(demo.presets)) {
      view.set(preset);
      await run(3);
      assert.doesNotMatch(words(), /NaN|undefined|Infinity|\[object/, `${demo.name}, ${name}`);
      for (const c of document.querySelectorAll(".demo canvas")) assert.ok(c.context.words.every((w) => !/NaN|undefined|Infinity/.test(w)), name);
    }
    for (const [v, k] of Object.entries(view.readings).map(([k, v]) => [v, k])) assert.ok(typeof v === "string" || v === null || !Number.isNaN(v), `${demo.name}: ${k} is ${v}`);
  }
});

test("each lab's page has the setting for graphics, and a level that is chosen in one holds in the next", async () => {
  const kept = {};
  globalThis.localStorage = { getItem: (key) => kept[key] ?? null, setItem: (key, text) => (kept[key] = text) };
  await open("orbits");
  assert.deepEqual([labGraphics.levels, labGraphics.get()], [["auto", "lowest", "low", "medium", "high"], "auto"]);
  labGraphics.set("low");
  for (const demo of demos) {
    await open(demo.name);
    assert.deepEqual([labGraphics.get(), labGraphics.now(), view.level], ["low", "low", "low"], demo.name);
  }
  labGraphics.set("auto");
  // The two whose skies are drawn ray by ray draw fewer pixels by themselves while they move. Automatic leaves them on medium, however slow the frames, so that they are sharp once they stand still.
  devicePixelRatio = 2;
  for (const [name, moves, why] of [["orbits", true, /a simpler picture didn't make this lab any faster/], ["merger", false, /draws fewer points by itself while it moves/], ["trip", false, /draws fewer points by itself while it moves/]]) {
    await open(name);
    const levels = new Set([view.level]);
    view.on("quality", () => levels.add(view.level));
    await run(80); // a tenth of a second each
    assert.deepEqual([levels.size > 1, view.level], [moves, "medium"], name);
    assert.match(labGraphics.why(), why, name);
  }
  devicePixelRatio = 1;
  delete globalThis.localStorage;
});

test("orbits: a throw by hand starts where it is pressed and goes the way of the arrow", async () => {
  await open("orbits");
  const at = (x, y) => ({ clientX: x, clientY: y, pointerId: 1, pointerType: "mouse", button: 0, buttons: 1 });
  canvas().fire("pointerdown", at(230, 60));
  canvas().fire("pointermove", at(230, 30));
  await run(2);
  const { params } = view;
  assert.ok(params.speed > 0.2 && params.distance > 5, JSON.stringify(params));
  assert.ok(Math.abs(params.place + params.heading - 90) < 1, "the arrow points straight up");
  canvas().fire("pointerup", at(230, 30));
  await run(6);
  assert.ok(view.playing && view.t > 0);
  assert.deepEqual(view.params.heading, params.heading);
});

test("lens: the hole follows the hand, and stays where it is let go", async () => {
  await open("lens");
  await run(5);
  const at = (x, y) => ({ clientX: x, clientY: y, pointerId: 1, pointerType: "touch", button: 0, buttons: 1 });
  canvas().fire("pointerdown", at(40, 40));
  canvas().fire("pointermove", at(90, 60));
  await run(3);
  const where = [view.params.x, view.params.y];
  assert.equal(view.params.drift, "off");
  canvas().fire("pointermove", at(140, 80));
  canvas().fire("pointerup", at(140, 80));
  await run(3);
  assert.ok(view.params.x > where[0] && view.params.y < where[1]);
  const { x } = view.readings;
  await run(10);
  assert.equal(view.readings.x, x);
  const list = document.querySelectorAll(".demo select.presets")[0];
  list.value = "Line it up";
  list.fire("change");
  await run(4);
  assert.match(words(), /Einstein's ring/);
});

test("trip: the chart takes it to any moment, and only a press on the chart does", async () => {
  await open("trip");
  view.pause();
  await run(2);
  const at = (x, y) => ({ clientX: x, clientY: y, pointerId: 1, pointerType: "mouse", button: 0, buttons: 1 });
  const { clientWidth: w, clientHeight: h } = canvas();
  const before = view.t;
  canvas().fire("pointerdown", at(200, 10)); // on a window
  canvas().fire("pointermove", at(220, 10));
  canvas().fire("pointerup", at(220, 10));
  await run(4);
  assert.equal(view.t, before);
  const { box } = chartOf({ w, h, room: 50, params: view.params });
  const y = (box.top + box.bottom) / 2;
  canvas().fire("pointerdown", at(200, y));
  canvas().fire("pointermove", at(220, y));
  canvas().fire("pointerup", at(220, y));
  await run(4);
  assert.ok(Math.abs(view.t / view.end - (220 - box.left) / (box.right - box.left)) < 0.01, `${view.t}`);
  view.pause();
  await view.seek(14);
  await run(3);
  assert.match(words(), /sees the ship twice/);
});

test("trip: a press on a name over the chart, or the key F, picks its frame, and the time stays", async () => {
  await open("trip");
  view.pause();
  view.set({ show: "all", frame: "ends", v: 2, length: 16, pings: "ship" });
  await view.seek(6);
  await run(3);
  const { clientHeight: height } = canvas();
  const press = (x, y) => ["pointerdown", "pointerup", "click"].forEach((type) => canvas().fire(type, { clientX: x, clientY: y, pointerId: 1, pointerType: "mouse", button: 0, buttons: 1 }));
  assert.equal(view.params.frame, "ends");
  const { pick } = chartOf({ w: canvas().clientWidth, h: height, room: 50, params: view.params });
  press(pick.x + 40, pick.y);
  await run(3);
  assert.deepEqual([view.params.frame, view.t], ["ship", 6]);
  assert.match(words(), /no ping sent on the way comes back/);
  press(pick.x - 40, pick.y);
  await run(3);
  assert.equal(view.params.frame, "ends");
  canvas().fire("keydown", { key: "f", preventDefault() {} });
  await run(3);
  assert.deepEqual([view.params.frame, view.t], ["ship", 6]);
});

test("merger: the wave takes it to any moment, the sky turns by hand, and the wave turns with it", async () => {
  await open("merger");
  view.pause();
  await run(3);
  const at = (x, y) => ({ clientX: x, clientY: y, pointerId: 1, pointerType: "mouse", button: 0, buttons: 1 });
  const { clientWidth: width, clientHeight: height } = canvas();
  const before = view.t;
  canvas().fire("pointerdown", at(0.3 * width, 0.5 * height));
  canvas().fire("pointermove", at(0.5 * width, 0.5 * height));
  canvas().fire("pointerup", at(0.5 * width, 0.5 * height));
  await run(6);
  const middle = view.t;
  assert.ok(Math.abs(middle / view.end - 0.5) < 0.1 && middle !== before, `${middle} of ${view.end}`);
  assert.match(words(), /it does not solve Einstein's equations/, "the limits stand beside the picture");
  const { tilt, turn } = view.params;
  canvas().fire("pointerdown", at(0.3 * width, 0.15 * height));
  canvas().fire("pointermove", at(0.3 * width + 40, 0.15 * height + 50));
  canvas().fire("pointerup", at(0.3 * width + 40, 0.15 * height + 50));
  await run(6);
  assert.deepEqual([view.params.tilt, view.params.turn], [tilt - 20, turn - 16]);
  assert.equal(view.t, middle, "and stays at its moment");
  canvas().fire("keydown", { key: "ArrowDown", preventDefault() {} });
  await run(3);
  assert.equal(view.params.tilt, tilt - 17);
  await view.seek(view.end - 5);
  await run(4);
  assert.match(words(), /ringdown/);
  assert.match(words(), /One quiet, spinning hole/);
});

test("message: a line drawn by hand becomes the source, and its waves set off", async () => {
  await open("message");
  view.pause();
  await run(3);
  const at = (x, y) => ({ clientX: x, clientY: y, pointerId: 1, pointerType: "touch", button: 0, buttons: 1 });
  const { clientWidth: width, clientHeight: height } = canvas();
  const [x, y] = [0.08 * width, 0.12 * height];
  const first = view.readings.peak;
  canvas().fire("pointerdown", at(x, y));
  for (let i = 1; i <= 40; i++) {
    canvas().fire("pointermove", at(x + 0.05 * width * Math.sin(i / 3), y + 0.05 * height * Math.sin(i / 5)));
    await new Promise((go) => setTimeout(go, 6)); // how fast a hand goes is told by a real clock
    await run(1);
  }
  assert.ok(canvas().context.words.includes("Let go to send it"));
  canvas().fire("pointerup", at(x, y));
  await run(4);
  assert.equal(view.params.source, "own");
  assert.ok(view.playing && view.t < 0.2 && view.readings.peak !== first, `${view.t}`);
  await view.seek(1);
  await run(6);
  assert.match(words(), /Mostly heard at/);
  // a dab is no line, and changes nothing
  const { peak } = view.readings;
  canvas().fire("pointerdown", at(x, y));
  canvas().fire("pointerup", at(x, y));
  await run(3);
  assert.equal(view.readings.peak, peak);
  assert.ok(canvas().context.words.includes("Too short: draw more"), "and it says so");
  view.set({ source: "round" });
  canvas().context.words.length = 0;
  await run(3);
  assert.ok(canvas().context.words.includes("Draw here") && !canvas().context.words.includes("Too short: draw more"), "until something else is the source");
  view.set({ source: "own" });
  canvas().context.words.length = 0;
  await run(3);
  assert.ok(!canvas().context.words.includes("Too short: draw more"), "and it does not come back with the own line");
  view.set({ source: "round" });
  await run(3);
  // the Earth turns by hand, and the cross on the sky moves the source
  const { yaw, longitude } = view.params;
  canvas().fire("pointerdown", at(0.72 * width, 0.12 * height));
  canvas().fire("pointermove", at(0.72 * width + 40, 0.12 * height));
  canvas().fire("pointerup", at(0.72 * width + 40, 0.12 * height));
  await run(3);
  assert.equal(view.params.yaw, yaw - 14);
  assert.equal(view.params.longitude, longitude);
});

test("lens, message and merger: their settings stand in groups, every one in one of them or under Advanced", async () => {
  for (const [name, groups] of [["lens", ["The hole", "The gas"]], ["message", ["The source", "The Earth"]], ["merger", ["The holes", "The gas", "Your view", "Playing"]]]) {
    const { params } = find(name);
    for (const [key, p] of Object.entries(params)) assert.ok(Boolean(p.group) !== Boolean(p.advanced), `${name}: ${key}`);
    await open(name);
    const tabs = document.querySelectorAll(".groups button");
    assert.deepEqual(tabs.map((e) => e.textContent), groups);
    for (const tab of tabs) {
      tab.click();
      const shown = document.querySelectorAll(".group").filter((e) => !e.hidden);
      assert.equal(shown.length, 1);
      assert.ok(shown[0].querySelectorAll("[data-param]").length > 0, `${name}: ${tab.textContent}`);
    }
  }
});

test("merger: other holes take over in the middle of it, as far from the peak, and nothing else moves the time", () => {
  const run = new Run(find("merger"), {}, { seed: 1 });
  run.seek(900);
  for (const same of [{ distance: 900 }, { tilt: 10 }, { heavy: 71.2, light: 61.2 }, { play: "even" }, { near: 90 }, { wide: 70 }, { ride: "round" }, { steps: "short" }]) {
    assert.notEqual(run.set(same), "fresh", JSON.stringify(same));
    assert.equal(run.t, 900, JSON.stringify(same));
  }
  const { t, now } = run.frame;
  for (const other of [{ spin: 0.5 }, { heavy: 100, light: 20 }, { rounds: 16 }, { spin: -0.85, other: 0.85 }]) {
    assert.equal(run.set(other), "kept", JSON.stringify(other));
    assert.ok(Math.abs(run.frame.t - t) < 1e-9, `${run.frame.t} from the peak, and not ${t}`);
    assert.notEqual(run.frame.now.apart, now.apart, "and these are other holes");
  }
  // a moment before the new ones begin is their beginning
  const early = new Run(find("merger"), { rounds: 20 }, { seed: 1 });
  early.seek(1);
  early.set({ rounds: 4 });
  assert.equal(early.t, 0);
  run.set({ spin: 0, other: 0, heavy: 71.2, light: 61.2, rounds: 8 });
  // how it plays takes hold by itself, and at once
  run.seek(300);
  run.set({ play: "eased" });
  const eased = run.pace;
  run.set({ play: "even" });
  assert.ok(run.pace > 1.2 * eased && run.t === 300, `${eased}, ${run.pace}`);
  run.set({ play: "real" });
  assert.ok(run.pace > 1000);
  // by the clock of the Earth it plays as fast as it was
  run.set({ play: "real", heavy: 35.6, light: 30.6, distance: 440, spin: 0 });
  assert.ok(Math.abs(run.pace * 66.2 * 4.925491e-6 * 1.0929 - 1) < 1e-3, `${run.pace}`);
});

test("generator: a press takes over, a drag aims and throws, and the next press splits", async () => {
  await open("generator");
  assert.match(words(), /playing by itself/);
  const at = (x) => ({ clientX: x, clientY: 90, pointerId: 1, pointerType: "touch", button: 0, buttons: 1 });
  const press = (x) => (canvas().fire("pointerdown", at(x)), canvas().fire("pointerup", at(x)));
  press(100);
  await run(3);
  assert.match(words(), /Aim the convoy/);
  assert.equal(view.readings.throws, 0, "the press that takes over throws nothing");
  const { l } = view.shown.frame;
  canvas().fire("pointerdown", at(100));
  await run(1);
  canvas().fire("pointermove", at(90));
  await run(2);
  assert.ok(view.shown.frame.l < l, "to the left is closer");
  canvas().fire("pointerup", at(90));
  await run(2);
  assert.equal(view.shown.frame.phase, "fall");
  await run(200, () => /Now it pays/.test(words()));
  await run(3);
  canvas().fire("pointerdown", at(90));
  canvas().fire("pointerup", at(90));
  await run(2);
  assert.equal(view.shown.frame.phase, "light");
  await run(40, () => view.shown.frame.phase === "told");
  assert.ok(view.readings.towns > 0);
  // a tap that skips the pause does not throw again by itself
  press(100);
  await run(3);
  assert.deepEqual([view.shown.frame.phase, view.readings.throws], ["aim", 1]);
  // and by keys
  const key = (name) => canvas().fire("keydown", { key: name });
  const before = view.shown.frame.l;
  key("ArrowRight");
  await run(2);
  assert.ok(view.shown.frame.l > before);
  key(" ");
  await run(2);
  assert.equal(view.shown.frame.phase, "fall");
});

test("a time gives the same whether it is reached at once or in pieces, forwards or back", () => {
  for (const demo of demos) {
    const to = Number.isFinite(new Run(demo, {}, {}).end) ? new Run(demo, {}, {}).end / 3 : 7;
    const [whole, cut] = [new Run(demo, {}, { seed: 1 }), new Run(demo, {}, { seed: 1 })];
    whole.seek(to);
    for (const share of [0.13, 0.5, 0.9, 0.2, 1]) cut.seek(share * to);
    assert.deepEqual(cut.readings, whole.readings, demo.name);
  }
});

for (const [name, more] of [["trip", {}], ["trip", { frame: "ship", floor: "radar", side: "both" }], ["merger", {}]]) test(`the ${name}'s frames survive the way from a worker${Object.keys(more).length ? ", with everything on" : ""}`, async () => {
  const params = { detail: "coarse", ...more };
  const sent = [];
  const scope = { postMessage: (message, transfer) => sent.push(structuredClone(message, { transfer })) };
  serve(scope);
  scope.onmessage({ data: { open: { name, params, seed: 1 }, seek: 9 } });
  for (let i = 0; !sent.length && i < 400; i++) await new Promise((done) => setTimeout(done, 5));
  const direct = new Run(find(name), params, { seed: 1 });
  direct.seek(9);
  assert.deepEqual(sent[0].frame, direct.frame);
});

test("a still of every picture on both themes, with colours from the theme", () => {
  for (const demo of demos) {
    for (const picture of Object.keys(demo.pictures)) {
      const [dark, light] = ["dark", "light"].map((theme) => still(demo, { picture, theme, width: 200, height: 120 }));
      for (const svg of [dark, light]) {
        assert.match(svg, /^<svg /);
        assert.ok(svg.length > 1000);
        assert.doesNotMatch(svg.replace(/base64,[^"]*/g, ""), /NaN|undefined|Infinity|null/, `${demo.name} ${picture}`);
      }
      assert.notEqual(dark, light);
    }
  }
});

test("two labs side by side leave nothing behind", async () => {
  view?.destroy();
  view = null;
  parse('<body><div id="a"></div><div id="b"></div></body>');
  const [a, b] = ["a", "b"].map((id) => document.getElementById(id));
  const views = [mount(a, find("orbits"), {}), mount(b, find("lens"), { theme: "light" })];
  settle([a, b]);
  await run(5);
  for (const v of views) v.destroy();
  assert.deepEqual([a.children.length, b.children.length, observers.length, frames.size], [0, 0, 0, 0]);
});

test("what Lean has proved about a lab is linked from its page, and nothing is promised where there is none", () => {
  for (const demo of demos) {
    const { lean } = reading(demo);
    const [bar, next] = ["", "explained/"].map((it) => /<div class="head labbar">.*?<\/div>/s.exec(read(`lab/${demo.name}/${it}index.html`))[0]);
    assert.doesNotMatch(bar, /\bLean\b/, "it is told once, under the lab");
    assert.ok(bar.includes('class="read" href="explained/"') && next.includes(`#${GUIDE[demo.name]}"`), "the bar leads to what explains it, and from there to the documentation");
    for (const { to } of lean) assert.match(to, /^https:\/\/github\.com\/TonyXTYan\/(GRKit\/blob\/main\/lean\/GRKitChecks\/\w+\.lean#L\d+|SRKit\/blob\/main\/lean\/SRKitChecks\/\w+\.lean)$/);
  }
});

test("every lab has a page that explains it, with each of its notes once, what it leaves out and every setting", () => {
  for (const demo of demos) {
    assert.ok(bounded(demo), `${demo.name}: give it \`leavesOut\`, or a note on what is left out`);
    const [main] = /<main[^]*<\/main>/.exec(explanation(demo));
    const heads = [...main.matchAll(/<h3>(.*?)<\/h3>/g)].map(([, it]) => it).filter((it) => it !== "Under Advanced");
    assert.deepEqual([...heads].sort(), demo.notes.map(([title]) => html(title)).sort(), demo.name);
    assert.equal(main.split("<dt>").length - 1, settings(demo, defaults(demo)).length + [.../<section class="read-more"[^]*/.exec(main)[0].matchAll(/<dt>/g)].length, demo.name);
    assert.doesNotMatch(main.replace(/<[^>]+>/g, " "), /undefined|NaN|\[object|\$|Symbol\(/, demo.name);
  }
});

test("every lab's page says how to cite it, with the commit that it was built from", () => {
  const made = version(root);
  assert.match(made.commit, /^[0-9a-f]{40}$/);
  for (const name of [...demos.map((demo) => demo.name), "stellar"]) {
    const html = read(`lab/${name}/index.html`);
    assert.ok(html.includes(`GRKit, version ${made.commit.slice(0, 7)} of `) && html.includes(`<a href="https://github.com/TonyXTYan/GRKit/tree/${made.commit}">`), name);
  }
});

test("every page leads to its part of the documentation, and to what it needs", () => {
  const headings = [...readFileSync(join(root, "docs/labs.md"), "utf8").matchAll(/^#+ (.*)$/gm)].map(([, text]) => text.toLowerCase().replace(/[^\w\- ]/g, "").replaceAll(" ", "-"));
  assert.ok(headings.includes(GUIDE.stellar) && read("lab/stellar/index.html").includes(`docs/labs.md#${GUIDE.stellar}"`));
  for (const { name } of demos) {
    const html = read(`lab/${name}/index.html`);
    for (const anchor of [GUIDE[name], "in-your-own-page"]) {
      assert.ok(headings.includes(anchor), `docs/labs.md has no heading for #${anchor}`);
      assert.ok(html.includes(`https://github.com/TonyXTYan/GRKit/blob/main/docs/labs.md#${anchor}"`));
    }
    for (const file of [`lab/${name}/index.html`, `lab/${name}/explained/index.html`, `embed/${name}/index.html`]) {
      const from = dirname(join(out, file));
      for (const [, at] of read(file).matchAll(/(?:href|src)="([^"#:]+)[#"]/g)) {
        const to = join(from, at.split("?")[0]);
        assert.ok(existsSync(to.endsWith("/") ? join(to, "index.html") : to), `${file} asks for ${at}`);
      }
    }
    assert.doesNotMatch(read(`embed/${name}/index.html`), /fonts\.g/, "a frame asks nothing of any other site");
  }
  // the module's mark: a page never meets a kept module of another version
  assert.match(read("lab/kit/gr.js"), /const VERSION = "\?v=[0-9a-f]{10}";/);
});

test("the front page has a card for each lab, and still has all that it had", () => {
  const html = read("index.html");
  for (const demo of cards) assert.ok(html.includes(`<a class="card" href="lab/${demo.name}/"`) && html.includes(`lab/${demo.name}.svg`) && existsSync(join(out, `lab/${demo.name}.svg`)), demo.name);
  assert.ok(html.includes(`${cards.length} labs that run`));
  for (const anchor of ["merger", "labs"]) assert.ok(html.includes(`id="${anchor}"`), anchor);
});

test("the folder of the labs leads to the list of them on the front page", () => {
  const html = readFileSync(join(out, "lab/index.html"), "utf8");
  for (const way of [/<meta http-equiv="refresh" content="0;url=([^"]+)"/, /<a href="([^"]+)"/]) assert.equal(way.exec(html)[1], "../#labs");
  assert.match(readFileSync(join(out, "index.html"), "utf8"), / id="labs"/);
});

test("they are labs, in everything that a visitor reads", async () => {
  const pages = ["index.html", "lab/stellar/index.html", "lab/stellar/merger/index.html", ...demos.flatMap((d) => [`lab/${d.name}/index.html`, `lab/${d.name}/explained/index.html`, `embed/${d.name}/index.html`])];
  for (const file of pages) {
    const html = read(file); // of the front page its own part: further down it speaks of another project's demo
    const part = file === "index.html" ? /<div class="labs" id="labs"[\s\S]*?<\/section>/.exec(html)[0] : html;
    assert.ok(part.length > 500 && !/\bdemos?\b/i.test(visible(part)), file);
  }
  for (const demo of demos) {
    await open(demo.name);
    assert.doesNotMatch(words(), /\bdemos?\b/i, demo.name);
  }
  view.destroy();
  view = null;
});

test("the shared parts of the pages are as they were taken, and know every lab", () => {
  assert.deepEqual(changed(), []);
  assert.deepEqual(known("GRKit").toSorted(), cards.map((d) => d.name).toSorted());
  for (const { name, title } of cards) assert.equal(about("GRKit", name).title, title, "a lab has the same title in kit.json as in its own code");
});

test("a lab's page has one way back, and its related labs at the bottom", () => {
  for (const { name } of cards) {
    const html = read(`lab/${name}/index.html`);
    assert.match(html, /<a class="all" href="\.\.\/\.\.\/"[ >]/);
    assert.ok(!html.includes('class="tabs"') && html.indexOf('class="related"') > html.indexOf("</main>"), name);
  }
});

test("a link to the wave keeps where the Earth is seen from, and a drawing by hand says that no link has it", () => {
  const demo = find("message");
  const { options, wrong } = readAddress(demo, "?yaw=120&pitch=-30&tilt=0");
  assert.equal(options.params.yaw, 120);
  assert.equal(options.params.pitch, -30);
  assert.ok(options.yaw === undefined && options.pitch === undefined, JSON.stringify(wrong));
  assert.match(demo.unlinked({ source: "own" }), /drawing/);
  assert.equal(demo.unlinked({ source: "spiral" }), "");
});

// The gas lab began with gas that only falls on its first day, and its links left that out.
test("a link to the gas lab from its first day shows the gas that it did, and a new one says which gas it is", async () => {
  const gas = find("gas"), opened = async (search, then = () => {}) => {
    location.search = search;
    sessionStorage.kept = {}; // another tab
    try {
      const it = await open("gas");
      then(it);
      return it;
    } finally {
      location.search = "";
    }
  };
  assert.equal(defaults(gas).gas, "fluid", "or this test says nothing");
  for (const [search, its] of [
    ["?ratio=4&time=250", "falls"], ["?time=250", "falls"], ["?gas=fluid&ratio=4", "fluid"], ["?gas=falls&ratio=4", "falls"],
    ["?seen=eye&tilt=80", "fluid"], ["?seen=above&ratio=2", "falls"], ["", "fluid"], ["?theme=light", "fluid"],
  ]) assert.equal((await opened(search)).params.gas, its, search);
  // in 3D and back it stays the gas that was seen
  await opened("?ratio=4", (it) => {
    it.set({ seen: "eye" });
    assert.equal(it.params.gas, "fluid");
    it.set({ seen: "above" });
    assert.equal(it.params.gas, "fluid");
  });
  // what a link of today says leads back to the same, for either gas and both views
  for (const params of [{ gas: "fluid" }, { gas: "falls", ratio: 4 }, { seen: "eye" }]) {
    const it = settled(gas, params);
    await opened("", (view) => {
      view.set(params);
      const link = asLink(view);
      assert.match(link, new RegExp(`\\bgas=${it.gas}\\b`));
      assert.equal(settled(gas, readAddress(gas, `?${link}`).options.params).gas, it.gas, link);
    });
  }
});

// The lab opened at twice light over 16 light-seconds until January 2027, and its links left that out.
test("a link to the trip from before it opened otherwise is the voyage that it was", async () => {
  const trip = find("trip"), opened = async (search) => {
    location.search = search;
    sessionStorage.kept = {}; // another tab
    try {
      const { params: { v, length, flow }, shown, t } = await open("trip");
      return { v, length, flow, stop: shown.frame.stop, t };
    } finally {
      location.search = "";
    }
  };
  const today = defaults(trip), was = { v: 2, length: 16, flow: "alcubierre" };
  assert.notDeepEqual({ v: today.v, length: today.length }, { v: was.v, length: was.length }, "or this test says nothing");
  // as the old page wrote them: all as it started, one setting changed, and the others that a link can say
  for (const [search, its] of [["?seed=1&time=9", {}], ["?v=0.8&seed=1", { v: 0.8 }], ["?length=24&seed=1", { length: 24 }], ["?flow=natario&seed=1", { flow: "natario" }], ["?show=aboard&seed=3", {}], ["?seed=1&units=si", {}]]) {
    const { stop, t, ...got } = await opened(search);
    assert.deepEqual(got, { ...was, ...its }, search);
    assert.ok(Math.abs(stop - (got.length / got.v + 2)) < 1e-9, `${search}: the ship stops at ${stop} s`); // two seconds to get going and to stop: 10 s as it was
    if (search.includes("time")) assert.equal(t, 9);
  }
  // the bare page, and one whose address says only how it is to look, start as the lab does today
  for (const search of ["", "?units=si", "?theme=light"]) {
    const { v, length } = await opened(search);
    assert.deepEqual([v, length], [today.v, today.length], `"${search}"`);
  }
  // a frame on somebody's page and a slide stay what they were, whatever little they say
  for (const given of [{}, { time: 9 }, { v: 0.8, time: 9 }]) {
    const svg = (more) => component(trip).svg({ detail: "coarse", show: "chart", side: "none", ...more }, { width: 88, height: 56 });
    assert.equal(svg(given), svg({ ...was, ...given }), JSON.stringify(given));
  }
  assert.notEqual(component(trip).svg({ show: "chart", side: "none", time: 9 }, { width: 88, height: 56 }), component(trip).svg({ show: "chart", side: "none", time: 9, v: today.v, length: today.length }, { width: 88, height: 56 }));
  parse(embed(trip));
  delete document.body.dataset.demo; // or the script starts it at once
  const { start } = await import("../embed.js");
  for (const search of ["", "?time=9", "?controls=on"]) {
    parse(embed(trip));
    const { params } = (view = start(trip, document.body, search));
    assert.deepEqual([params.v, params.length], [was.v, was.length], `a frame with "${search}"`);
    view.destroy();
  }
  view = null;
});

test("a link to the trip says its voyage, also as the lab starts, and opens as the same one once that has changed", async () => {
  const trip = find("trip"), physics = ["v", "length", "flow"];
  // the same lab as some later version might start it
  const later = { ...trip, params: { ...trip.params, v: { ...trip.params.v, value: 3 }, length: { ...trip.params.length, value: 28 }, flow: { ...trip.params.flow, value: "natario" } } };
  for (const set of [{}, { v: 2, length: 16 }, { v: 0.8 }, { flow: "natario" }]) {
    const view = await open("trip");
    view.set({ ...defaults(trip), ...set });
    view.pause();
    await view.settled();
    const link = asLink(view), said = new URLSearchParams(link), its = Object.fromEntries(physics.map((name) => [name, view.params[name]]));
    for (const name of physics) assert.equal(said.get(name), String(its[name]), `${name} in ${link}`);
    for (const demo of [trip, later]) {
      const { options, wrong } = readAddress(demo, `?${link}`), now = settled(demo, options.params);
      assert.deepEqual(wrong, []);
      assert.deepEqual(Object.fromEntries(physics.map((name) => [name, now[name]])), its, link);
    }
    for (const text of [asFrame(view), asPage(view), asSlide(view)]) for (const name of physics) assert.ok(text.includes(name), `${name} in ${text}`);
  }
});

test("each lab saves a setup and opens it again, a drawing by hand included", async () => {
  for (const { name } of demos) {
    const view = await open(name);
    assert.equal(document.querySelectorAll(".share").length, 1, `${name} has the area once`);
    view.pause();
    const [text, link] = [asFile(view), asLink(view)];
    assert.match(text, /"kit": "GRKit"/);
    assert.deepEqual(fromFile(view, text), [], name);
    await view.settled();
    assert.equal(asLink(view), link, name);
  }
  const view = await open("message");
  const points = Array.from({ length: 40 }, (_, i) => [i / 20, 0.6 * Math.cos(i / 6), 0.4 * Math.sin(i / 6)]);
  view.act("draw", points);
  view.set({ source: "own" });
  view.pause();
  await view.settled();
  await view.seek(0.4);
  const text = asFile(view), { spec } = view.shown.frame;
  assert.equal(JSON.parse(text).hand.length, 40);
  view.set({ source: "spiral" });
  view.play();
  await run(3);
  assert.deepEqual(fromFile(view, text), []);
  await view.settled();
  assert.deepEqual([view.params.source, view.t, view.playing], ["own", 0.4, false]);
  assert.ok(view.shown.frame.spec.points.every((v, i) => Math.abs(v - spec.points[i]) < 1e-5));
  for (const hand of [[], "x", points.slice(0, 3), points.map(([t, x]) => [t, x, 7]), points.toReversed()]) assert.deepEqual(fromFile(view, JSON.stringify({ ...JSON.parse(text), hand })), ["hand"]);
});

/** What a lab says before it runs: its words and notes, its settings at both ends and at each preset, and what it says of a run. */
function* sayings(demo) {
  yield* [demo.words, demo.notes].flat(2);
  yield* Object.keys(demo.presets);
  const plays = [{}, ...Object.values(demo.presets)].map((it) => settled(demo, it));
  for (const params of plays) {
    for (const p of Object.values(demo.params)) {
      yield* [typeof p.label === "function" ? p.label(params) : p.label, p.note, ...(p.options ?? []).map(([, text]) => text)];
      if (p.kind === "range") for (const v of [p.min, p.value, p.max]) yield p.text(v, params);
    }
    const run = new Run(demo, params, { seed: 1 });
    run.seek(stillTime(demo, params));
    const { story, key, figure = [], rows = [] } = demo.tell(run.frame, run.params);
    yield* [story, key, figure, rows].flat(2);
  }
}

test("formulas in what the labs say are LaTeX, and it can be read", () => {
  for (const demo of demos) {
    for (const text of sayings(demo)) {
      if (typeof text !== "string") continue;
      const words = html(text).replace(/<math.*?<\/math>|<bdi.*?<\/bdi>/gs, ""); // an error in a formula throws
      assert.doesNotMatch(words, /[$\\²³√αβγδθλπρτφψωΔΩ∝≈=]|\d c\b|GM|(?:^|\s)(?!a\b|h\b)[a-z](?=[\s.,;:)]|$)/, `${demo.name}: typed, or left over, in "${text}"`);
    }
  }
});

/** A formula's text, with a stroke wherever a line may end. */
const lines = (text) => html(text).split("\u200b").map((part) => [...part.matchAll(/>([^<]+)/g)].map(([, it]) => it).join("")).join("|");
const LONG = "$f = (a + b) + (c + d) + (e - f) + (g - h)$";
test("a long formula can end a line after a sign that compares or adds, and a short one nowhere", () => {
  assert.equal(lines("$a = b + c$"), "a=b+c");
  assert.equal(lines("$d\\rho/dt = -(i/\\hbar)[H, \\rho] + \\kappa(a\\rho a^\\dagger - n\\rho)$"), "dρ/dt=|−(i/ℏ)[H,ρ]+|κ(aρa†−nρ)");
  assert.equal(lines(LONG), "f=|(a+b)+|(c+d)+|(e−f)+|(g−h)", "between brackets and not inside them");
  assert.doesNotMatch(html(`$${LONG}$`), /\u200b/, "on a line of its own it stays whole");
});

test("within brackets a line ends only where there is no other place", () => {
  assert.equal(lines("$x = (a, b, c, d, e, f, g, h, k, l, m, n, p, q, r, s, t)$"), "x=|(a,b,c,d,e,f,g,|h,k,l,m,n,p,q,|r,s,t)");
});

test("a minus in front of a letter stays with it, and one between two keeps its room at the end of a line", () => {
  const long = html("$E = -a - b - c - d - e - f - g - h - k = -m$");
  assert.ok(long.startsWith('<math><mi>E</mi><mo form="infix">=</mo></math>\u200b<math><mo form="prefix">−</mo><mi>a</mi><mo form="infix">−</mo></math>\u200b<math><mi>b</mi>'), long);
  assert.ok(long.endsWith('<mo>=</mo><mo form="prefix">−</mo><mi>m</mi></math>'), "nor does a line start with the last two signs");
  assert.equal(lines("$x = (a, b, c, d, e, f, -g, h, k, l)$"), "x=|(a,b,c,d,e,f,−g,|h,k,l)", "nor does one end between a sign and its letter");
});

test("a stop, a comma or a bracket after a formula is held to it", () => {
  assert.match(html("so $a = b$, and"), /^so <bdi class="held"><math>.*<\/math>,<\/bdi> and$/);
  assert.match(html(`It is ${LONG}. Next`), /\u200b<bdi class="held"><math>(?:(?!<math).)*<\/math>\.<\/bdi> Next$/, "to its last part alone");
  assert.match(html("(as $c$); then"), /<\/math>\);<\/bdi> then$/);
  assert.doesNotMatch(html("$c$ and"), /held/);
});

test("a lab's unit of time is a formula beside its number, and letters where only those can stand, as at the top of a table", () => {
  for (const name of ["merger", "orbits"]) {
    const { unit } = demos.find((demo) => demo.name === name).clock;
    assert.match(html(unit), /^<math>.*<msup><mi>c<\/mi><mn>3<\/mn><\/msup><\/math>$/);
    assert.equal(plain(unit), "GM/c³");
  }
});

test("a lab that was opened has all that it needs without a network, and so have all but the stellar collision, whose saved runs are large", async () => {
  lasting(out); // as tools/build_site.sh does at its end
  const one = kept(out), all = kept(out), own = demos.map(({ name }) => `lab/${name}/`);
  await one.keep([own[0]]);
  for (const file of [`lab/${demos[0].name}.js`, "lab/main.js", "lab/grkit.wasm"]) assert.ok(one.names().has(file), file);
  assert.ok(!one.names().has(`lab/${demos[1].name}.js`), "and none of the others");
  const [, wasm] = /<meta name="offline" content="\.\.\/grkit\.wasm(\?v=[0-9a-f]{10})">/.exec(read(`lab/${demos[0].name}/index.html`));
  assert.ok(read("lab/kit/gr.js").includes(`const VERSION = "${wasm}"`), "the module is kept under the address that the script asks for");
  assert.deepEqual(await all.keep([...own, ""]), { kept: own.length + 1, of: own.length + 1, failed: 0 });
  for (const its of [one, all]) assert.deepEqual(await its.lost(), []);
  assert.ok((await one.weight()) < 3 && (await all.weight()) < 15, `${await one.weight()} and ${await all.weight()} MB`);
  assert.deepEqual([...read("index.html").matchAll(/<a class="card" href="lab\/(\w+)\/" data-online>/g)].map((it) => it[1]), ["stellar"]);
  assert.deepEqual(await kept(out).keep(["lab/stellar/"]), { kept: 0, of: 1, failed: 1 });
  const { all: files, wrong } = await held(out);
  assert.ok(files.length, "a visitor fetches each picture and font once");
  assert.deepEqual(wrong, []);
});
