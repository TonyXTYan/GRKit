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
import { registry, validateRegistry } from "../shared-ui/registry.mjs";
import { settle as nativeSettle, defaults } from "../kit/define.js";
import { settingsDelta, settingsURL, readSettings, parseSettingsText } from "../shared-ui/vendor/share-settings.mjs";
import { Run } from "../kit/run.js";
import { serve } from "../kit/worker.js";
import { still } from "../kit/still.js";
import { GUIDE, embed, page, write } from "../tools/pages.mjs";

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
write(out);
const read = (file) => readFileSync(join(out, file), "utf8");

test("shared GR pilots retain native original layout and qualify the merger sky", () => {
  for (const {name} of demos) {
    const shared = read(`lab/${name}/index.html`), original = read(`lab/${name}/original.html`);
    assert.match(shared, /href="original\.html" data-kit-destination="lab">Original layout/);
    assert.match(original, /name="robots" content="noindex"/);
    assert.match(original, /src="..\/main\.js\?v=/);
    assert.doesNotMatch(original, /class="pilot"/);
  }
  const merger=read("lab/merger/index.html");
  assert.match(merger, /IMRPhenomD, calibrated to numerical relativity/);
  assert.match(merger, /instantaneous remnant metric is exact Kerr/);
  assert.match(merger, /its entire path is not necessarily exact/);
  assert.doesNotMatch(merger, /it is exact again/);
});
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
    assert.deepEqual(document.querySelectorAll("h1").map((e) => e.textContent), [demo.title,demo.title]);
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
  button("Line it up").click();
  await run(4);
  assert.match(words(), /Einstein's ring/);
});

test("trip: the chart takes it to any moment, and only a press on the chart does", async () => {
  await open("trip");
  const before = view.t;
  const at = (x, y) => ({ clientX: x, clientY: y, pointerId: 1, pointerType: "mouse", button: 0, buttons: 1 });
  const { height } = canvas();
  canvas().fire("pointerdown", at(200, 0.72 * height));
  canvas().fire("pointermove", at(220, 0.72 * height));
  canvas().fire("pointerup", at(220, 0.72 * height));
  await run(4);
  assert.ok(view.t > before + 5, `${view.t}`);
  view.pause();
  await view.seek(14);
  await run(3);
  assert.match(words(), /sees the ship twice/);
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
  // the Earth turns by hand, and the cross on the sky moves the source
  const { yaw, longitude } = view.params;
  canvas().fire("pointerdown", at(0.72 * width, 0.12 * height));
  canvas().fire("pointermove", at(0.72 * width + 40, 0.12 * height));
  canvas().fire("pointerup", at(0.72 * width + 40, 0.12 * height));
  await run(3);
  assert.equal(view.params.yaw, yaw - 14);
  assert.equal(view.params.longitude, longitude);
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

for (const name of ["trip", "merger"]) test(`the ${name}'s frames survive the way from a worker`, async () => {
  const sent = [];
  const scope = { postMessage: (message, transfer) => sent.push(structuredClone(message, { transfer })) };
  serve(scope);
  scope.onmessage({ data: { open: { name, params: { detail: "coarse" }, seed: 1 }, seek: 9 } });
  for (let i = 0; !sent.length && i < 400; i++) await new Promise((done) => setTimeout(done, 5));
  const direct = new Run(find(name), { detail: "coarse" }, { seed: 1 });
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

test("every page leads to its part of the documentation, and to what it needs", () => {
  const headings = [...readFileSync(join(root, "docs/labs.md"), "utf8").matchAll(/^#+ (.*)$/gm)].map(([, text]) => text.toLowerCase().replace(/[^\w\- ]/g, "").replaceAll(" ", "-"));
  for (const { name } of demos) {
    const html = read(`lab/${name}/index.html`);
    for (const anchor of [GUIDE[name], "in-your-own-page"]) {
      assert.ok(headings.includes(anchor), `docs/labs.md has no heading for #${anchor}`);
      assert.ok(html.includes(`https://github.com/TonyXTYan/GRKit/blob/claude/dev/docs/labs.md#${anchor}"`));
    }
    for (const file of [`lab/${name}/index.html`, `embed/${name}/index.html`]) {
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

test("home pairs four native labs with their actual backend APIs; showcase and legacy routes remain",()=> {
  const html=read("index.html"),showcase=read("showcase/index.html"),library=read("library/index.html");
  for(const demo of demos)assert.ok(showcase.includes(`href="../lab/${demo.name}/">`)&&showcase.includes(`../lab/${demo.name}.svg`),demo.name);
  for(const name of ["orbits","lens","merger","message"])assert.ok(html.includes(`href="lab/${name}/">`),name);
  assert.equal((html.match(/class="paired-item"/g)||[]).length,4);
  assert.equal((html.match(/class="pair-media"/g)||[]).length,4);
  assert.equal((html.match(/class="pair-lab-link"/g)||[]).length,4);
  assert.equal((html.match(/ · source/g)||[]).length,4);
  assert.equal((html.match(/class="pair-links"/g)||[]).length,4);
  for(const api of ["orbits","lens","merger","waves"])assert.ok(html.includes(`blob/c2b424b3469214c58aa4344c8bd9e4d1e73629db/crates/grkit-web/src/${api}.rs`));
  for(const anchor of ["merger","labs","intro","exotic","trip","flyby","films","backends","library"])assert.ok(html.includes(`id="${anchor}"`),anchor);
  assert.ok(html.includes('href="showcase/"'));
  assert.match(html,/Featured showcases &amp; backends/);
  assert.doesNotMatch(html,/Featured backends|class="compact-grid compact-backends"/);
  assert.match(html,/hypothetical source/);
  assert.match(html,/model-based merger/);
  assert.doesNotMatch(html,/<canvas id="merger-chart"|camera-path\.mp4|warp-trip\.mp4/);
  for(const anchor of ["merger","flyby","trip","films","exotic","reference-title"])assert.ok(library.includes(`id="${anchor}"`),anchor);
  assert.match(library,/src="..\/media\/camera-path\.mp4"/);
  assert.match(library,/fetch\('..\/media\/merger\.json'\)/);
  assert.match(library,/GRKit has no model of the merger itself/);
  assert.doesNotMatch(library,/src="[^"]+\/home\.mjs"/);
  assert.match(html,/href="library\/" data-kit-destination="library"/);
  assert.match(showcase,/aria-current="page">Showcase/);
  assert.match(html,/aria-current="page">Home/);
});

test("they are labs, in everything that a visitor reads", async () => {
  const pages = ["index.html", ...demos.flatMap((d) => [`lab/${d.name}/index.html`, `embed/${d.name}/index.html`])];
  for (const file of pages) {
    const html = read(file); // of the front page its own part: further down it speaks of another project's demo
    const part = file === "index.html" ? /<section id="labs"[\s\S]*?<\/section>/.exec(html)[0] : html;
    assert.ok(part.length > 500 && !/\bdemos?\b/i.test(visible(part)), file);
  }
  for (const demo of demos) {
    await open(demo.name);
    assert.doesNotMatch(words(), /\bdemos?\b/i, demo.name);
  }
  view.destroy();
  view = null;
});

test("shared presentation reaches native routes without changing embedded labs", () => {
  const front = read("index.html");
  assert.match(front, /data-kit-view/);
  const catalogue=read("showcase/index.html");
  assert.match(catalogue, /id="catalogueLayout"/);
  assert.match(catalogue, /id="catalogueTheme"/);
  assert.match(front, /Play with it/);
  const pilots = new Set(Object.keys(registry));
  for (const demo of demos) {
    const normal=read(`lab/${demo.name}/index.html`);
    const outside=read(`embed/${demo.name}/index.html`);
    assert.doesNotMatch(outside,/shared-ui\//);
    if(pilots.has(demo.name)){
      assert.match(normal,/data-kit="GRKit" data-native-version="\?v=[0-9a-f]{10}"/);
      const [,module]=/src="\.\.\/(shared-ui\/[0-9a-f]{12}\/pilot\.mjs)"/.exec(normal);
      assert.match(read("lab/"+module),/installLabPopovers/);
      assert.match(normal,/id="pilotLayout"/);
      assert.match(normal,/id="pilotTheme"/);
      assert.match(normal,/data-rendering-roles="[^"]+"/);
      assert.match(normal,/data-solver-keys="[^"]+"/);
    }else assert.doesNotMatch(normal,/shared-ui\//);
  }
});

test("every native parameter has one reviewed presentation role", () => {
  assert.equal(validateRegistry(demos),true);
  const got = name => Object.keys(registry[name].rendering);
  assert.deepEqual(got("lens"),["sky","marks"]);
  assert.ok(registry.lens.model.includes("light"));
  assert.ok(registry.merger.model.includes("turn")&&registry.merger.model.includes("tilt")&&registry.merger.model.includes("near"));
  assert.deepEqual(got("message"),["ground","yaw","pitch"]);
  assert.ok(registry.message.model.includes("longitude")&&registry.message.model.includes("latitude"));
  assert.ok(registry.trip.model.includes("show")&&registry.trip.model.includes("flow")&&registry.trip.solver.includes("detail"));
  assert.deepEqual(registry.generator.model,["help","pace"]);
});

test("shared settings round-trip every preset and conditional edge without changing native limits", () => {
  const edge = {
    orbits:{clock:"far",spin:.95,place:45,newton:"off"},
    lens:{drift:"off",x:7,y:2.5,light:"straight",sky:"grid",marks:"off"},
    trip:{v:4,length:10,show:"aboard",flow:"natario",detail:"fine"},
    merger:{tilt:67,turn:-14,near:54,wide:30,check:"off",detail:"usual"},
    message:{source:"GW170814",detectors:"H+L",noise:"off",yaw:30,pitch:-20},
    generator:{help:"none",pace:"calm"}
  };
  for(const demo of demos){
    const fixtures=[{},...Object.values(demo.presets),edge[demo.name]];
    for(const changed of fixtures){
      const expected=nativeSettle(demo,changed,defaults(demo));
      const delta=settingsDelta(demo,expected,nativeSettle);
      const link=settingsURL("https://example.test/GRKit/lab/"+demo.name+"/?layout=plain&theme=light&panel=left&debug=1",delta);
      assert.deepEqual(readSettings(link,demo,nativeSettle),expected,demo.name);
      const text=Object.entries(expected).map(([k,v])=>k+"="+v).join(", ");
      assert.deepEqual(parseSettingsText(text,demo,nativeSettle).params,expected,demo.name);
      assert.ok(!link.includes("debug=1"));
    }
  }
  const trip=nativeSettle(find("trip"),edge.trip);
  assert.ok(trip.length>=11,"native metric-constrained distance");
  assert.equal(nativeSettle(find("message"),edge.message).detectors,"H+L");
  assert.match(registry.message.settingsNote,/Custom hand-drawn source/);
  assert.match(registry.generator.settingsNote,/Game progress/);
});
