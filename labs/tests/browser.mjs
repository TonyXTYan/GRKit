// The built site in real browsers: Chromium, and WebKit, which is the engine of Safari, each as wide as a desktop and as a phone. It fails on any error in the
// console, on anything that does not load, on a page wider than its screen, on a picture that stays empty or stands still, and on a hand that does nothing.
//     node labs/tests/browser.mjs SITE SHOTS [chromium|webkit]     SITE is what labs/tools/build_site.sh wrote; the pictures go to SHOTS
// Needs Playwright, which CI installs (.github/workflows/labs.yml): `import("playwright")` has to find it.

import assert from "node:assert/strict";
import { createServer } from "node:http";
import { existsSync, mkdirSync, readFileSync, statSync } from "node:fs";
import { createRequire } from "node:module";
import { extname, join, resolve } from "node:path";
import { demos } from "../all.js";
import { cards as all } from "../tools/pages.mjs";
import { reach } from "../tools/pages/reach.mjs";

const { abs } = Math;

const [site, shots, only] = process.argv.slice(2);
if (!shots) throw new Error("usage: node labs/tests/browser.mjs SITE SHOTS [chromium|webkit]");
mkdirSync(shots, { recursive: true });
const playwright = createRequire(join(resolve(process.env.PLAYWRIGHT_AT ?? "."), "x.js"))("playwright");

// the site at the address that it has, /GRKit/, with parts of files for the films, which WebKit asks for
const TYPES = { ".html": "text/html", ".js": "text/javascript", ".mjs": "text/javascript", ".json": "application/json", ".css": "text/css", ".svg": "image/svg+xml", ".wasm": "application/wasm", ".webp": "image/webp", ".jpg": "image/jpeg", ".png": "image/png", ".mp4": "video/mp4" };
let down = false; // as if there were no network: every connection breaks off
const server = createServer((ask, answer) => {
  if (down) return answer.destroy();
  const path = decodeURIComponent(new URL(ask.url, "http://x").pathname);
  let file = path.startsWith("/GRKit/") && !path.includes("..") ? join(site, path.slice(7)) : "";
  if (file && existsSync(file) && statSync(file).isDirectory()) file = join(file, "index.html");
  if (!file || !existsSync(file)) return answer.writeHead(path === "/favicon.ico" ? 204 : 404).end();
  const all = readFileSync(file);
  const head = { "content-type": TYPES[extname(file)] ?? "application/octet-stream", "accept-ranges": "bytes" };
  const part = /^bytes=(\d+)-(\d*)$/.exec(ask.headers.range ?? "");
  if (!part) return answer.writeHead(200, { ...head, "content-length": all.length }).end(all);
  const [from, to] = [+part[1], part[2] ? Math.min(+part[2], all.length - 1) : all.length - 1];
  answer.writeHead(206, { ...head, "content-range": `bytes ${from}-${to}/${all.length}`, "content-length": to - from + 1 }).end(all.subarray(from, to + 1));
});
await new Promise((done) => server.listen(0, "127.0.0.1", done));
const base = `http://127.0.0.1:${server.address().port}/GRKit/`;

const SCREENS = { desktop: { viewport: { width: 1280, height: 860 } }, phone: { ...playwright.devices["iPhone 13"], defaultBrowserType: undefined } };
const words = (page) => page.locator(".demo").innerText();
const row = async (page, title) => (await page.locator(".demo dl div").filter({ hasText: title }).first().innerText()).replace(/\s+/g, " ");
/** Presses, drags by steps and lets go, in shares of the picture. */
async function drag(page, from, to) {
  const canvas = page.locator(".demo .stage canvas").first();
  await canvas.scrollIntoViewIfNeeded();
  const box = await canvas.boundingBox();
  const at = ([x, y]) => [box.x + x * box.width, box.y + y * box.height];
  await page.mouse.move(...at(from));
  await page.mouse.down();
  for (let i = 1; i <= 8; i++) {
    await page.mouse.move(...at(from.map((v, k) => v + ((to[k] - v) * i) / 8)));
    await page.waitForTimeout(30);
  }
  await page.mouse.up();
  await page.waitForTimeout(400);
}
/** That the settings which stand in groups can be seen a few at a time, and not one by one through a slit. */
async function roomy(page) {
  const [seen, all] = await page.evaluate(() => {
    const group = document.querySelector(".demo .group:not([hidden])");
    const end = group.getBoundingClientRect().bottom + 1;
    const rows = [...group.children].filter((it) => it.getClientRects().length);
    return [rows.filter((it) => it.getBoundingClientRect().bottom <= end).length, rows.length];
  });
  assert.ok(all > 1 && seen >= Math.min(all, 3), `${seen} of ${all} settings can be seen`);
}
const SHARP = 90; // about 125 with every pixel of the screen, about 30 with a sixteenth of them
/** How sharp the first of the trip's four windows is, which is under the strip from the side, or the merger's sky, from `top` on: the steepest thousandth of the steps from one pixel to the next, of 255. A picture blown up from fewer pixels has no steep ones. */
const steepest = (page, top = 0.26) => page.evaluate((top) => {
  const it = document.querySelector("canvas");
  const [w, h] = [Math.floor(it.width * 0.44), Math.floor(it.height * 0.12)];
  const { data } = it.getContext("2d").getImageData(Math.floor(it.width * 0.02), Math.floor(it.height * top), w, h);
  const steps = [];
  for (let j = 0; j < h; j++) for (let i = 1; i < w; i++) steps.push(Math.abs(data[4 * (j * w + i) + 1] - data[4 * (j * w + i - 1) + 1]));
  return steps.sort((a, b) => b - a)[Math.floor(steps.length / 1000)];
}, top);
/** Waits until the picture has been the same for a second, or for `quiet` ms, and gives how long that took. */
async function rests(page, quiet = 1000) {
  const from = Date.now();
  const look = () => page.evaluate(() => document.querySelector("canvas").toDataURL());
  let last = await look();
  for (;;) {
    await page.waitForTimeout(quiet);
    const now = await look();
    if (now === last) return (Date.now() - from - quiet) / 1000;
    assert.ok(Date.now() - from < 60000, "a picture that stands still is finished within a minute");
    last = now;
  }
}
/** What a hand does in each lab, and what must come of it. */
const HANDS = {
  async orbits(page) {
    await page.getByRole("button", { name: "The same, 1% slower" }).click();
    await page.waitForTimeout(500);
    assert.match(await words(page), /to the horizon, by its own clock/);
    await page.getByRole("button", { name: "Rosette", exact: true }).click();
    const before = await row(page, "Closest and farthest");
    await drag(page, [0.8, 0.45], [0.8, 0.33]);
    assert.notEqual(await row(page, "Innermost"), "");
    assert.doesNotMatch(await words(page), new RegExp(before.replace(/[.*+?^$()|[\]\\]/g, "\\$&")), "another throw, another orbit");
    await page.waitForTimeout(2500);
  },
  async lens(page) {
    await drag(page, [0.25, 0.3], [0.5, 0.47]);
    const off = await row(page, "From the hole to the galaxy");
    assert.ok(parseFloat(off.match(/([\d.]+)°/)[1]) < 6, off);
    await roomy(page);
    const preset = page.getByLabel("Something to try");
    await preset.selectOption("Line it up");
    await page.waitForTimeout(600);
    assert.match(await words(page), /Einstein's ring/);
    // the gas is there once it is asked for, glowing, and gone again
    const light = () => page.evaluate(() => {
      const it = document.querySelector("canvas");
      const { data } = it.getContext("2d").getImageData(0, 0, it.width, it.height);
      const sums = [0, 0, 0];
      for (let i = 0; i < data.length; i++) if (i % 4 < 3) sums[i % 4] += data[i] / (data.length / 4);
      return sums;
    });
    const all = ([r, g, b]) => r + g + b;
    const dark = all(await light());
    for (const name of ["With gas round it", "A thin disc from its side"]) {
      await preset.selectOption(name);
      await page.waitForTimeout(700);
      const lit = all(await light());
      console.log(`    lens: ${name}: ${lit.toFixed(1)} of 765 on average, and ${dark.toFixed(1)} without`);
      assert.ok(lit > dark + 1, `${name}: ${lit} against ${dark}`);
      assert.match(await row(page, "The gas's light"), /times its frequency/);
    }
    // and what the tab for it sets shows: as hot as it gets it is bluer. The gas alone goes from 0.74 to 1.34 of blue over red, but most of the picture is sky, which stays
    await page.getByRole("tab", { name: "The gas" }).click();
    const [warm, , cold] = await light();
    await page.getByRole("slider", { name: "Temperature" }).focus();
    await page.keyboard.press("End");
    await page.waitForTimeout(700);
    const [red, , blue] = await light();
    console.log(`    lens: blue over red is ${(cold / warm).toFixed(2)} at 5000 K, and ${(blue / red).toFixed(2)} at the top of the slider`);
    assert.ok(blue / red > 1.1 * (cold / warm), `blue ${blue} over red ${red}, and before ${cold} over ${warm}`);
  },
  async trip(page) {
    const pause = page.getByRole("button", { name: "Pause", exact: true });
    const moving = await steepest(page);
    if (await pause.count()) await pause.first().click();
    // a slow card draws fewer pixels while it plays, and every one of them once it stands still
    const took = await rests(page);
    const still = await steepest(page);
    console.log(`    trip: the steepest steps are ${moving} of 255 while it plays and ${still} once paused, which took ${took.toFixed(1)} s`);
    assert.ok(still > SHARP, `a paused picture is sharp: ${still}`);
    await drag(page, [0.3, 0.8], [0.52, 0.8]);
    const now = await row(page, "Time now");
    assert.ok(parseFloat(now.match(/([\d.]+)$/)[1]) > 8, now);
    // one clock: the time that the panel gives is the time that it stays at
    await page.locator(".demo details.advanced summary").click();
    const stay = await page.getByLabel("The time to stay at").inputValue();
    assert.ok(Math.abs(parseFloat(stay) - parseFloat(now.match(/([\d.]+)$/)[1])) < 0.11, `${stay} and ${now}`);
    await page.waitForTimeout(1500);
  },
  async merger(page) {
    await page.locator(".demo .group").first().waitFor();
    await roomy(page);
    await page.getByLabel("Something to try").selectOption("Beside a simulation");
    await page.waitForTimeout(1200);
    assert.match(await row(page, "Against the simulation"), /SXS:BBH:0305: 99\.99\d% alike/);
    const pause = page.getByRole("button", { name: "Pause", exact: true });
    if (await pause.count()) await pause.first().click();
    // along the wave to shortly before the peak, then round the holes
    await drag(page, [0.4, 0.8], [0.9, 0.8]);
    const now = await row(page, "Now");
    assert.match(now, /(inspiral|merger), [\d.]+ ms before the peak/);
    const strain = await row(page, "It stretches");
    await drag(page, [0.3, 0.3], [0.4, 0.45]);
    assert.equal(await row(page, "Now"), now, "another side, and the same moment");
    assert.notEqual(await row(page, "It stretches"), strain);
    const took = await rests(page);
    console.log(`    merger: ${now}; its sky was finished ${took.toFixed(1)} s after the last move`);
    // two black discs, and stars round them
    const [dark, light] = await page.evaluate(() => {
      const it = document.querySelector("canvas");
      const [w, h] = [Math.floor(it.width * 0.55), Math.floor(it.height * 0.4)];
      const { data } = it.getContext("2d").getImageData(Math.floor(it.width * 0.05), Math.floor(it.height * 0.1), w, h);
      let [dark, light] = [0, 0];
      for (let i = 0; i < data.length; i += 4) (data[i] + data[i + 1] + data[i + 2] < 6 ? dark++ : data[i + 1] > 60 && light++);
      return [dark, light].map((v) => v / (w * h));
    });
    assert.ok(dark > 0.02 && dark < 0.6 && light > 0.002, `black ${dark}, bright ${light}`);
  },
  /** Lets the holes go round for a while, comes closer to one of them, and holds them apart. */
  async gas(page) {
    await page.locator('.demo input[data-param="half"]').first().waitFor({ state: "attached" });
    if (await page.locator(".demo .group").count()) await roomy(page);
    await page.waitForTimeout(1500);
    const far = async () => parseFloat((await row(page, "Between the holes")).match(/([\d.]+)/)[1]);
    assert.ok((await far()) > 10 && (await far()) < 20, `${await far()} GM/c² between them`);
    const bodies = await row(page, "Bodies");
    assert.match(bodies, /[\d,]+, by the (processor|graphics card)/);
    const shown = page.locator('.demo input[data-param="half"]').first();
    const before = await shown.inputValue();
    await drag(page, [0.5, 0.7], [0.5, 0.45]);
    assert.ok(parseFloat(await shown.inputValue()) < parseFloat(before), "a hand that goes up brings it closer");
    await page.getByLabel("Something to try").selectOption("Kept apart");
    await page.waitForTimeout(1200);
    const held = await far();
    await page.waitForTimeout(800);
    assert.equal(await far(), held, "they stay apart");
    // as a fluid it comes on a grid, by a graphics card or coarser without one
    await page.getByLabel("Something to try").selectOption("With pressure");
    const cells = page.locator(".demo dl div").filter({ hasText: "Cells" }).first();
    await cells.waitFor();
    const fluid = await row(page, "Cells");
    assert.match(fluid, /\d+ by \d+, by the (processor|graphics card)/);
    // in 3D by a card, and where there is none by GRKit itself
    await page.getByLabel("Something to try").selectOption("In 3D, by its own light");
    await page.locator(".demo dl div").filter({ hasText: "Rays of light" }).first().waitFor();
    assert.match(await row(page, "Rays of light"), /^Rays of light [\d,]+ for/); // a row is its title and what it says
    console.log(`    gas: ${bodies}; ${fluid}`);
  },
  async clouds(page) {
    await page.locator('.demo input[data-param="tilt"]').first().waitFor({ state: "attached" });
    if (await page.locator(".demo .group").count()) await roomy(page);
    await page.locator(".demo dl div").filter({ hasText: "Cells" }).first().waitFor();
    const cells = await row(page, "Cells");
    assert.match(cells, /\d+ each way, by the (processor|graphics card)/);
    const turn = page.locator('.demo input[data-param="turn"]').first();
    const before = await turn.inputValue();
    await drag(page, [0.5, 0.6], [0.7, 0.6]);
    assert.notEqual(await turn.inputValue(), before, "a hand turns the view");
    // heavier on the way: the row says how dense it is then
    const first = await row(page, "The first cloud");
    await page.locator('.demo input[data-param="one"]').first().evaluate((it) => { it.value = it.max; it.dispatchEvent(new Event("input", { bubbles: true })); });
    await page.waitForTimeout(600);
    assert.notEqual(await row(page, "The first cloud"), first);
    assert.match(await row(page, "The first cloud"), /90% of the most/);
    await page.getByLabel("Something to try").selectOption("Whose gas goes where");
    await page.waitForTimeout(600);
    console.log(`    clouds: ${cells}`);
  },
  /** Draws an eight, waits until the waves are through, turns the Earth, and asks for the real merger. */
  message: async (page, title) => {
    await page.locator(".demo .group").first().waitFor();
    await roomy(page);
    const canvas = page.locator(".demo .stage canvas").first();
    await canvas.scrollIntoViewIfNeeded();
    const box = await canvas.boundingBox();
    const at = (i) => [box.x + box.width * (0.2 + 0.1 * Math.sin(i / 4)), box.y + box.height * (0.25 + 0.08 * Math.sin(i / 2))];
    await page.mouse.move(...at(0));
    await page.mouse.down();
    for (let i = 1; i <= 50; i++) {
      await page.mouse.move(...at(i));
      await page.waitForTimeout(16);
    }
    await page.screenshot({ path: join(shots, `${title}-drawing.png`) });
    await page.mouse.up();
    await page.waitForTimeout(500);
    assert.equal(await page.locator('.demo select[data-param="source"]').first().evaluate((it) => it.selectedOptions[0].textContent), "Your drawing", "the line that was drawn is the source");
    await page.waitForTimeout(5500);
    await page.screenshot({ path: join(shots, `${title}-passing.png`) });
    await page.waitForFunction(() => /Where it came from\s+(within|cannot)/.test(document.querySelector(".demo").innerText), null, { timeout: 20000 });
    const own = await row(page, "Livingston");
    await page.screenshot({ path: join(shots, `${title}-found.png`) });
    await drag(page, [0.7, 0.2], [0.85, 0.25]);
    assert.equal(await row(page, "Livingston"), own, "the Earth turned, and the same wave");
    await page.getByLabel("Something to try").selectOption("GW170814");
    await page.waitForTimeout(800);
    assert.match(await row(page, "Virgo"), /a hint, 4\.\d times the noise, 1[34]\.\d ms later/);
    console.log(`    message: the drawing at Livingston: ${own}`);
  },
  /** Plays a few throws as a careful person would: aims a little closer than the brink, and splits half a second after it begins to pay. */
  generator: async (page, title) => {
    const canvas = page.locator(".demo .stage canvas").first();
    await canvas.scrollIntoViewIfNeeded();
    const press = async () => {
      const box = await canvas.boundingBox();
      await page.mouse.move(box.x + 0.5 * box.width, box.y + 0.4 * box.height);
      await page.mouse.down();
      await page.mouse.up();
    };
    const says = (what, most = 15000) => page.waitForFunction((it) => new RegExp(it).test(document.querySelector(".demo").innerText), what, { timeout: most, polling: 30 });
    const lamps = async () => parseInt(await page.locator(".demo .figure b").innerText(), 10);
    await press();
    await says("Aim the convoy");
    assert.equal(await lamps(), 0, "a new game");
    const wide = (await canvas.boundingBox()).width;
    let before = 0;
    for (const [i, by] of [-34, 6, 6].entries()) { // points of the rail, on which 1 is 1.4 / 380 or a little more
      await drag(page, [0.5, 0.45], [0.5 + by / wide, 0.45]);
      await says("Now it pays");
      await page.waitForTimeout(500);
      if (i === 1) await page.screenshot({ path: join(shots, `${title}-deep.png`) });
      await press();
      await says("The red half|Too late|All of it went in");
      await says("The best split of all here|All of it went in");
      if (i === 1) await page.screenshot({ path: join(shots, `${title}-lamps.png`) });
      const now = await lamps();
      console.log(`    generator: throw ${i + 1}, ${now} lamps`);
      assert.ok(now >= before, "lamps stay lit");
      before = now;
      await says("The richest throws|Aim a little|The slower|getting tired");
    }
    assert.ok(before >= 5, `${before} lamps after three throws`);
  },
};

const trouble = [];
for (const name of ["chromium", "webkit"].filter((it) => !only || it === only)) {
  const browser = await playwright[name].launch();
  console.log(`${name} ${browser.version()}`);
  for (const [screen, options] of Object.entries(SCREENS)) {
    const context = await browser.newContext({ ...options, colorScheme: "dark" });
    const visit = async (path, title, act) => {
      const page = await context.newPage();
      const wrong = [];
      page.on("console", (m) => m.type() === "error" && wrong.push(`console: ${m.text()}`));
      page.on("pageerror", (e) => wrong.push(`error: ${e.message}`));
      page.on("response", (r) => r.status() >= 400 && wrong.push(`${r.status()} ${r.url()}`));
      try {
        await page.goto(base + path, { waitUntil: "load" });
        await act(page);
        const { wide, seen } = await page.evaluate(() => ({ wide: document.documentElement.scrollWidth, seen: document.documentElement.clientWidth }));
        assert.ok(wide <= seen + 1, `the page is ${wide} wide on a screen of ${seen}`);
      } catch (e) {
        wrong.push(e.message);
      }
      await page.evaluate(() => scrollTo(0, 0)).catch(() => {});
      await page.waitForTimeout(150);
      await page.screenshot({ path: join(shots, `${title}-${screen}-${name}.png`) });
      console.log(`  ${wrong.length ? "✗" : "✓"} ${title}, ${screen}${wrong.map((w) => `\n      ${w}`).join("")}`);
      trouble.push(...wrong);
      await page.close();
    };
    await visit("", "front", async (page) => {
      const cards = page.locator("#labs .grid li");
      assert.equal(await cards.count(), all.length);
      await page.locator("#labs").scrollIntoViewIfNeeded();
      // the pictures load as they come near the screen, and on a phone the last card is several screens down
      for (const card of await cards.all()) {
        await card.scrollIntoViewIfNeeded();
        await page.waitForTimeout(400);
      }
      await page.waitForTimeout(800);
      assert.ok(await page.evaluate(() => [...document.querySelectorAll("#labs img")].every((i) => i.complete && i.naturalWidth > 0)), "every card has its picture");
      await page.locator("#labs").screenshot({ path: join(shots, `front-labs-${screen}-${name}.png`) });
    });
    for (const { name: lab } of demos) {
      await visit(`lab/${lab}/`, lab, async (page) => {
        const canvas = page.locator(".demo .stage canvas").first();
        await canvas.waitFor();
        await page.waitForTimeout(1500);
        const [one, frames] = [await canvas.screenshot(), await page.evaluate(() => new Promise((done) => {
          let n = 0;
          const from = performance.now();
          const next = () => (n++, performance.now() - from < 2000 ? requestAnimationFrame(next) : done(n / 2));
          requestAnimationFrame(next);
        }))];
        assert.ok(!one.equals(await canvas.screenshot()), "it moves");
        assert.ok(one.length > 4000, "there is something in the picture");
        const card = lab === "lens" ? `, WebGL 2: ${await page.evaluate(() => Boolean(document.createElement("canvas").getContext("webgl2")))}` : "";
        console.log(`    ${lab}: ${frames.toFixed(0)} frames a second on this machine${card}`);
        await HANDS[lab](page, `${lab}-${screen}-${name}`);
        assert.doesNotMatch(await page.locator("body").innerText(), /NaN|undefined|did not load/);
        // The Tab key comes to all that a hand can press. WebKit leaves out links and buttons unless somebody asks for them in its settings, so this is for Chromium.
        if (name === "chromium" && screen === "desktop") {
          const pause = page.getByRole("button", { name: "Pause", exact: true }).first();
          if (await pause.isVisible()) await pause.click(); // a lab that plays leaves a computer without a graphics card little time for keys
          const left = await reach(page);
          assert.deepEqual(left, [], `the Tab key never comes to ${left.join(", ")}`);
        }
      });
      if (screen === "phone") {
        await visit(`embed/${lab}/?caption=on&theme=light`, `embed-${lab}`, async (page) => {
          await page.locator("canvas").first().waitFor();
          await page.waitForTimeout(2500);
          // a lens has a dark sky on any paper; the others stay light round their pictures
          const [r, g, b, a] = await page.evaluate(() => {
            const it = document.querySelector("canvas");
            return [...it.getContext("2d").getImageData(it.width - 3, it.height - 3, 1, 1).data];
          });
          assert.ok(lab === "lens" || a === 0 || r + g + b > 600, `the paper is ${[r, g, b, a]} on a light page`);
        });
      }
    }
    // The button at the bottom of the front page opens every lab in turn. How fast they are here says nothing about a computer with a graphics card.
    await visit("?speed&seconds=0.5", "speed", async (page) => {
      await page.waitForFunction(() => globalThis.labSpeed?.done, null, { timeout: 150000 });
      const { about, names, results } = await page.evaluate(() => globalThis.labSpeed);
      assert.equal(names.length, all.length);
      assert.deepEqual(results.map(({ lab }) => lab), names.map((name) => `GRKit/${name}`));
      for (const it of results) assert.ok(!it.error && it.errors.length === 0 && it.frames > 0, JSON.stringify(it));
      assert.ok(about.rate > 0);
      assert.equal(await page.locator(".speedtest tbody tr").count(), results.length);
      console.log(`    ${results.map(({ lab, fps }) => `${lab.split("/")[1]} ${fps}`).join(", ")} frames a second`);
    });
    // A lab whose files are slow to come has the bar until its first picture is there. On a first visit: later on the worker that keeps the site for reading offline has the files already.
    await visit("", "loading", async () => {
      const first = await browser.newContext({ ...options, colorScheme: "dark", serviceWorkers: "block" });
      try {
        const page = await first.newPage(), waiting = [];
        let slow = true;
        await page.route(/\/lab\/(kit|parts)\//, async (route) => { if (slow) await new Promise((go) => waiting.push(go)); await route.continue(); });
        await page.goto(`${base}lab/orbits/`, { waitUntil: "commit" }); // the page is not whole before its scripts are here
        const bar = page.locator(".lab-loading");
        await bar.waitFor();
        assert.match(await bar.innerText(), /….*(files are here|Starting the lab)/s);
        if (name === "chromium") await page.screenshot({ path: join(shots, `loading-bar-${screen}-${name}.png`) }); // WebKit takes no picture of a page that is still coming
        slow = false;
        for (const go of waiting) go();
        await page.locator(".demo canvas").first().waitFor();
        await bar.waitFor({ state: "detached" });
      } finally {
        await first.close();
      }
    });
    // The page that explains a lab: it is words alone, fits the screen, and the lab and the documentation are one press away.
    await visit("lab/message/", "explained", async (page) => {
      await page.locator(".labbar .read").click();
      await page.locator("main.explained h1").waitFor();
      assert.match(page.url(), /lab\/message\/explained\/$/);
      assert.ok(await page.getByRole("heading", { name: "What it leaves out, and where it stops" }).isVisible());
      assert.match(await page.locator(".labbar .read").getAttribute("href"), /docs\/labs\.md#/);
      await page.screenshot({ path: join(shots, `explained-${screen}-${name}.png`), fullPage: true });
      await page.locator(".labbar .all").click();
      await page.locator(".demo .stage canvas").first().waitFor();
    });
    // What the page does for hands: a hint until one has done something, a way back, and the picture over the whole window where the browser gives no full screen.
    await visit("", "hands", async () => {
      const page = await context.newPage();
      try {
        await page.addInitScript(() => Object.defineProperty(Document.prototype, "fullscreenEnabled", { get: () => false })); // as on an iPhone
        await page.addInitScript(() => localStorage.removeItem("grkit-handled")); // the orbits above have been dragged in this browser already, so it would rightly say nothing
        await page.goto(`${base}lab/orbits/`, { waitUntil: "load" });
        const canvas = page.locator(".demo .stage canvas").first(), hint = page.locator(".qmkit-way"), back = page.getByRole("button", { name: "Start over" }), full = page.locator(".labbar .full");
        await canvas.waitFor();
        await hint.waitFor();
        assert.match(await hint.innerText(), /^Drag the ship/);
        // It is put there with the first picture, which takes a tenth of a second on a computer without a graphics card.
        let over, buttons;
        for (let i = 0; i < 20; i++) {
          [over, buttons] = [await hint.boundingBox(), await page.locator(".qmkit-buttons").last().boundingBox()];
          if (over.y + over.height <= buttons.y + 1) break;
          await page.waitForTimeout(100);
        }
        assert.ok(over.y + over.height <= buttons.y + 1, `it stands over the buttons and covers none: ${JSON.stringify([over, buttons])}`);
        assert.equal(await back.isVisible(), false);
        await page.screenshot({ path: join(shots, `hint-${screen}-${name}.png`) });
        await drag(page, [0.8, 0.45], [0.8, 0.33]);
        await hint.waitFor({ state: "detached" });
        assert.ok(await back.isVisible());
        await back.click();
        assert.equal(await back.isVisible(), false);
        const more = page.locator(".demo .step").last();
        if (await more.count()) assert.ok((await more.boundingBox()).width >= (screen === "phone" ? 40 : 24));
        await full.click();
        const fills = () => page.evaluate(() => {
          const { left, top, width, height } = document.querySelector(".demo .stage").getBoundingClientRect(), bar = document.querySelector(".labbar");
          return { stage: [left, top, width, height].map(Math.round), window: [0, 0, innerWidth, innerHeight], foot: document.querySelector("footer.kits").offsetHeight, bar: Math.round(bar.getBoundingClientRect().width), seen: getComputedStyle(bar).opacity };
        });
        await page.waitForTimeout(600);
        let now = await fills();
        assert.ok(now.stage.every((v, i) => Math.abs(v - now.window[i]) <= 1), `the picture fills the window: ${JSON.stringify(now)}`);
        assert.ok(now.foot === 0 && now.bar < 160 && now.seen === "1", JSON.stringify(now));
        await page.screenshot({ path: join(shots, `filled-${screen}-${name}.png`) });
        await page.waitForTimeout(3600);
        now = await fills();
        assert.equal(now.seen, "0", "the buttons go");
        await page.mouse.move(40, 200);
        await page.mouse.move(60, 220);
        await page.waitForTimeout(500);
        assert.equal((await fills()).seen, "1", "and come back");
        await page.locator(".labbar .side").click();
        await page.waitForTimeout(300);
        now = await fills();
        assert.ok(now.foot > 0 && await page.locator(".demo .beside").isVisible(), "the settings are back, and the page with them");
        await page.locator(".labbar .look").click();
        await page.locator('.view [data-row="motion"] label', { hasText: "Less" }).click();
        assert.ok(await page.getByRole("button", { name: "Play", exact: true }).first().isVisible(), "less motion, and the lab rests");
        await page.locator('.view [data-row="motion"] label', { hasText: "System" }).click();
      } finally {
        await page.close();
      }
    });
    // The circle under a frame opens its switches, and each does what it says.
    await visit("embed/orbits/", "embed-switches", async (page) => {
      const menu = page.locator(".switches"), pick = (row, words) => menu.locator("fieldset", { has: page.locator("legend", { hasText: row }) }).locator("label", { hasText: words }).click();
      await page.locator("canvas").first().waitFor();
      assert.equal(await menu.isVisible(), false);
      await page.locator("footer .look").click();
      const paper = () => page.evaluate(() => getComputedStyle(document.body).backgroundColor);
      assert.equal(await paper(), "rgb(0, 0, 0)");
      await pick("Colours", "Light");
      assert.equal(await paper(), "rgb(255, 255, 255)");
      await pick("Animation", "Off");
      assert.ok(await page.getByRole("button", { name: "Play", exact: true }).isVisible());
      await pick("Units", "SI");
      assert.ok(await menu.getByText("10 Suns").count() > 0, "and what the hole weighs");
      const { top, bottom, left } = await menu.evaluate((it) => it.getBoundingClientRect().toJSON());
      assert.ok(top >= 0 && left >= 0 && bottom <= await page.evaluate(() => innerHeight), "all of it is inside the frame");
      await page.keyboard.press("Escape");
      assert.equal(await menu.isVisible(), false);
      await page.locator("footer .look").click(); // for the picture
    });
    // The lab with a page of its own: its gas plays, each of its pictures has something in it, a link opens it as it stood, and the two other models come.
    await visit("lab/stellar/?scenario=offaxis&right=origin&t=0.35", "stellar", async (page) => {
      const ready = () => page.waitForFunction(() => document.getElementById("stage").getAttribute("aria-busy") === "false" && !document.getElementById("play").disabled, null, { timeout: 60000 });
      /** How many of 255 the brightest thousandth of a picture has, since the remnant is drawn in dots, and its colours in all. */
      const seen = (which) => page.evaluate((id) => {
        const it = document.getElementById(id), { data } = it.getContext("2d").getImageData(0, 0, it.width, it.height), light = [], kinds = new Set();
        for (let i = 0; i < data.length; i += 4) { light.push(Math.max(data[i], data[i + 1], data[i + 2])); kinds.add((data[i] >> 3) << 10 | (data[i + 1] >> 3) << 5 | data[i + 2] >> 3); }
        return { bright: light.sort((a, b) => b - a)[Math.floor(light.length / 1000)], kinds: kinds.size };
      }, which);
      const both = async (what, kinds = 60) => { for (const which of ["slice", "cone"]) { const it = await seen(which); assert.ok(it.bright > 150 && it.kinds > kinds, `${what}, ${which}: ${JSON.stringify(it)}`); } };
      await ready();
      assert.equal(await page.locator("#hydro-right").inputValue(), "origin");
      assert.equal(await page.locator('[data-scenario="offaxis"]').getAttribute("aria-pressed"), "true");
      await both("the grazing encounter");
      await page.screenshot({ path: join(shots, `stellar-origin-${screen}-${name}.png`) });
      const before = await page.locator("#clock").innerText();
      assert.match(before, /^14\.\d+ t_dyn$/, "it opens at the moment of the link");
      await page.locator("#play").click();
      await page.waitForTimeout(1500);
      await page.locator("#play").click();
      assert.notEqual(await page.locator("#clock").innerText(), before, "it plays");
      for (const right of ["energy", "photosphere", "depth"]) {
        await page.locator("#hydro-right").selectOption(right);
        await page.waitForTimeout(300);
      }
      await both("how deep the gas was");
      await page.locator("#hydro-light").check();
      await page.waitForTimeout(500);
      assert.match(await page.locator("#stat-residual").innerText(), /^[\d.]+e-1\d t_dyn$/, "when the light left is solved for");
      for (const model of ["sr", "gr"]) {
        await page.locator(`[data-model="${model}"]`).click();
        await page.waitForTimeout(200);
        await ready();
        await both(model, 20);
        await page.screenshot({ path: join(shots, `stellar-${model}-${screen}-${name}.png`) });
      }
      await page.locator('[data-model="hydro"]').click();
      await ready();
      assert.doesNotMatch(await page.locator("body").innerText(), /NaN|undefined|unavailable/);
      const card = await page.evaluate(() => Boolean(document.createElement("canvas").getContext("webgl2")?.getExtension("EXT_color_buffer_float")));
      console.log(`    stellar: by ${card ? "WebGL 2" : "the processor"}`);
    });
    // one that never plays has to get its sky and all of its pixels too
    await visit("embed/trip/?time=14.4", "embed-trip-still", async (page) => {
      await page.locator("canvas").first().waitFor();
      await page.waitForTimeout(1500);
      const took = await rests(page);
      const still = await steepest(page);
      assert.ok(still > SHARP, `a picture that never moved is sharp: ${still}`);
      console.log(`    trip: the steepest steps are ${still} of 255 on a page that stands still, which took ${took.toFixed(1)} s`);
    });
    await context.close();
  }
  await browser.close();
}
// The intro of the front page (site/intro/), in WebKit and in Chrome itself, since Playwright's Chromium can't play MP4: it starts by itself, moves nothing
// on the page as it does, plays twice, rests and plays again when it is pressed. The button beside the kit's name holds for it and for the labs' pictures.
// Someone who asked for less motion gets its first picture, until they press that button.
for (const [name, options] of [["webkit", {}], ["chromium", { channel: "chrome" }]]) {
  if (only && only !== name) continue;
  const browser = await playwright[name].launch(options);
  for (const reducedMotion of ["no-preference", "reduce"]) {
    const page = await browser.newPage({ ...SCREENS.phone, reducedMotion });
    page.on("pageerror", (e) => trouble.push(e.message));
    const film = () => page.evaluate(() => { const f = document.querySelector("#intro video"); return { at: f.currentTime, long: f.duration, stopped: f.paused, below: document.querySelector("#labs").offsetTop }; });
    const button = page.locator(".motion.all"), rests = () => page.waitForFunction(() => document.querySelector("#intro video").paused, null, { timeout: 20000 });
    try {
      await page.goto(base, { waitUntil: "commit" });
      await button.waitFor();
      const first = await film();
      await page.waitForTimeout(2500);
      const now = await film();
      assert.equal(now.below, first.below, "nothing jumps when it comes");
      if (reducedMotion === "reduce") {
        assert.ok(now.stopped && now.at === 0, `less motion, and yet ${JSON.stringify(now)}`);
        await button.click();
        await page.waitForTimeout(1500);
      }
      const on = await film();
      assert.ok(!on.stopped && on.at > 0.5, `it plays: ${JSON.stringify(on)}`);
      await page.locator("#intro").screenshot({ path: join(shots, `intro-${reducedMotion}-${name}.png`) });
      assert.equal(await page.locator("#intro .over button").first().isVisible(), false, "and has no second button of its own");
      await button.click();
      await rests();
      await button.click();
      for (let round = 0; round < 2; round++) await page.evaluate(() => new Promise((done) => { const f = document.querySelector("#intro video"); f.addEventListener("ended", done, { once: true }); f.currentTime = f.duration - 0.4; }));
      await rests();
      await page.locator("#intro video").click();
      await page.waitForTimeout(1200);
      const again = await film();
      assert.ok(!again.stopped && again.at > 0.3 && again.at < 3, `and again from its start: ${JSON.stringify(again)}`);
      console.log(`  ✓ the intro, ${name}, ${reducedMotion}: ${on.long.toFixed(1)} s, at ${on.at.toFixed(1)} s when looked at`);
    } catch (e) {
      trouble.push(e.message);
      console.log(`  ✗ the intro, ${name}, ${reducedMotion}: ${e.message}`);
    }
    await page.close();
  }
  await browser.close();
}
// The same intro to play with (site/intro/live.js), in the engines of Safari and of Chrome: a press puts it where the film was, the apple turns by hand, a ring moves
// where both ants start, and every moment of it can be drawn.
for (const name of ["webkit", "chromium"]) {
  if (only && only !== name) continue;
  const browser = await playwright[name].launch();
  for (const screen of ["desktop", "phone"]) {
    const page = await browser.newPage({ ...SCREENS[screen], reducedMotion: "reduce" });
    page.on("pageerror", (e) => trouble.push(e.message));
    try {
      await page.goto(base, { waitUntil: "domcontentloaded" });
      await page.locator("#intro button", { hasText: "Play with it" }).click();
      const canvas = page.locator("#intro canvas"), slider = page.locator("#intro input"), row = page.locator("#intro .row button");
      await canvas.waitFor();
      assert.ok(!(await page.locator("#intro video").isVisible()), "the film makes room");
      const picture = () => page.evaluate(() => new Promise((done) => requestAnimationFrame(() => requestAnimationFrame(() => done(document.querySelector("#intro canvas").toDataURL())))));
      const to = async (film) => { await slider.evaluate((it, v) => { it.value = v; it.dispatchEvent(new Event("input")); }, film); return picture(); };
      const box = await canvas.boundingBox(), long = +(await slider.getAttribute("max"));
      assert.ok(abs(long - 20.1) < 0.2 && abs(box.width / box.height - 16 / 9) < 0.02, `${long} s, ${JSON.stringify(box)}`);
      const by = async (from, move) => {
        const at = ([x, y]) => [box.x + (x / 160) * box.width, box.y + (y / 90) * box.height];
        await page.mouse.move(...at(from)); await page.mouse.down();
        for (let i = 1; i <= 6; i++) await page.mouse.move(...at(from.map((v, k) => v + (move[k] * i) / 6)));
        await page.mouse.up();
        return picture();
      };
      const film = await page.evaluate(async () => { const { clock } = await import("./intro/live.js"); return clock(GRKitApple.BEATS.map((b) => [b[0], b[2]])).film(18.4); });
      const met = await to(film);
      await canvas.screenshot({ path: join(shots, `live-met-${screen}-${name}.png`) });
      const turned = await by([80, 75], [14, -4]);
      const yaw = await page.evaluate(() => GRKitApple.hand.yaw);
      assert.ok(turned !== met && abs(yaw - 14 / 30) < 0.05, `it turns with the hand: ${yaw}`);
      await row.last().click();
      assert.deepEqual(await page.evaluate(() => [GRKitApple.hand.yaw, GRKitApple.hand.tilt]), [0, 0], "Put it back does");
      const ring = await page.evaluate(() => { const a = GRKitApple, [th, ph] = a.stand(); return a.view(18.4).put(a.point(th, ph)).slice(0, 2); });
      const moved = await by(ring, [7, -3]);
      assert.ok(moved !== met && (await page.evaluate(() => GRKitApple.hand.yaw)) === 0, "a ring moves the ants and not the apple");
      await canvas.screenshot({ path: join(shots, `live-moved-${screen}-${name}.png`) });
      const all = new Set(); for (let t = 0; t <= long; t += 0.5) all.add(await to(t));
      assert.ok(all.size > 30, `every moment has its own picture: ${all.size}`);
      const ends = await page.evaluate(async (long) => { const { clock } = await import("./intro/live.js"), { story } = clock(GRKitApple.BEATS.map((b) => [b[0], b[2]])); return [story(0), story(long), story(long + 1), GRKitApple.T.end]; }, long);
      assert.deepEqual(ends, [0, ends[3], ends[3], ends[3]], "the slider's ends are the story's");
      await to(film + 6);
      await canvas.screenshot({ path: join(shots, `live-later-${screen}-${name}.png`) });
      await row.first().click();
      const frames = await page.evaluate(() => new Promise((done) => { let n = 0; const from = performance.now(), next = () => (n++, performance.now() - from < 2000 ? requestAnimationFrame(next) : done(n / 2)); requestAnimationFrame(next); }));
      const gone = +(await slider.inputValue()) - film - 6;
      assert.ok(gone > 1.2 && gone < 3.5, `it plays on at its pace: ${gone} s in 2`);
      await page.screenshot({ path: join(shots, `live-page-${screen}-${name}.png`) });
      assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), "no wider than its screen");
      console.log(`  ✓ the intro to play with, ${name}, ${screen}: ${frames.toFixed(0)} frames a second on this machine`);
    } catch (e) {
      trouble.push(e.message);
      console.log(`  ✗ the intro to play with, ${name}, ${screen}: ${e.message}`);
    }
    await page.close();
  }
  await browser.close();
}
// The merger beside the stellar collision takes its engine from another site on the same host. Where that is missing, as here, it says so, and its credits can still be read.
for (const name of ["chromium", "webkit"]) {
  if (only && only !== name) continue;
  const browser = await playwright[name].launch();
  const page = await browser.newPage(SCREENS.desktop);
  const asked = [];
  page.on("request", (r) => asked.push(new URL(r.url()).pathname));
  page.on("pageerror", (e) => trouble.push(e.message));
  try {
    await page.goto(`${base}lab/stellar/merger/`, { waitUntil: "load" });
    await page.locator("#fail").waitFor({ timeout: 10000 });
    assert.ok(asked.includes("/demo_GRKit_first_person/merger-runtime.json"), "it asks for its engine at the address that it has on the site");
    assert.match(await page.locator("#error").innerText(), /shared GRKit renderer is missing/);
    await page.locator("#help").click();
    assert.match(await page.locator("#guide").innerText(), /SXS Collaboration, SXS:BBH:0305[\s\S]*CC BY 4\.0, modified[\s\S]*Axel Mellinger, University of Potsdam/);
    await page.screenshot({ path: join(shots, `stellar-merger-${name}.png`) });
    console.log(`  ✓ the merger beside the stellar collision, without its engine, ${name}`);
  } catch (e) {
    trouble.push(e.message);
    console.log(`  ✗ the merger beside the stellar collision, ${name}: ${e.message}`);
  }
  await browser.close();
}
// Without a network: a lab that was open works again, another one doesn't, and once all are kept all of them do.
for (const name of ["chromium", "webkit"].filter((it) => !only || it === only)) {
  const browser = await playwright[name].launch();
  const context = await browser.newContext({ ...SCREENS.desktop, colorScheme: "dark" });
  const page = await context.newPage(), wrong = [];
  page.on("pageerror", (e) => wrong.push(e.message));
  /** Asks the page again and again, since what a worker keeps comes by way of a promise. */
  const until = async (ask, what, most = 30000) => {
    for (const end = Date.now() + most; !(await page.evaluate(ask)); await page.waitForTimeout(250)) assert.ok(Date.now() < end, what);
  };
  /** A lab without the network: it is there, computes with the module, and moves. */
  const works = async (lab) => {
    await page.goto(`${base}lab/${lab}/`, { waitUntil: "load" });
    const canvas = page.locator(".demo .stage canvas").first();
    await canvas.waitFor({ timeout: 15000 });
    await page.waitForTimeout(1500);
    const one = await canvas.screenshot();
    await page.waitForTimeout(500);
    assert.ok(one.length > 4000 && !one.equals(await canvas.screenshot()), `${lab} moves`);
  };
  try {
    await page.goto(`${base}lab/orbits/`, { waitUntil: "load" });
    if (!(await page.evaluate(() => "serviceWorker" in navigator))) console.log(`  without a network: ${name} here has no service worker`);
    else {
      await until(async () => Boolean(await caches.match(location.href)), "a lab that is open is kept");
      down = true;
      await works("orbits");
      const other = await context.newPage(); // of its own, since Chromium goes on to a page of its own about the error
      await assert.rejects(other.goto(`${base}lab/lens/`, { waitUntil: "load", timeout: 15000 }), "one that was never open has nothing to show");
      await other.close();
      down = false;
      await page.goto(base, { waitUntil: "load" });
      const button = page.locator(".kits .keep"), told = page.locator(".kits .kept");
      await button.waitFor({ timeout: 15000 });
      await button.click();
      await until(() => document.querySelector(".kits .kept").textContent.startsWith("All labs but 1 are kept"), "the button keeps all labs", 60000);
      assert.equal(await button.isVisible(), false, "there is nothing more to keep");
      await page.locator(".kits").screenshot({ path: join(shots, `kept-${name}.png`) });
      down = true;
      for (const { name: lab } of demos) await works(lab);
      await context.setOffline(true);
      await page.goto(base, { waitUntil: "load" });
      await until(() => document.querySelector(".kits .kept").textContent.startsWith("There is no network"), "the list knows that there is no network");
      assert.match(await told.innerText(), new RegExp(`${demos.length} of these labs work without it`));
      assert.deepEqual(await page.evaluate(() => [...document.querySelectorAll("#labs .away")].map((it) => it.dataset.name)), ["stellar"]);
      await page.locator("#labs").screenshot({ path: join(shots, `front-without-network-${name}.png`) });
      assert.deepEqual(wrong, []);
      console.log(`  ✓ without a network, ${name}: a lab that was open, then all ${demos.length}`);
    }
  } catch (e) {
    trouble.push(e.message);
    console.log(`  ✗ without a network, ${name}: ${e.message}`);
    await page.screenshot({ path: join(shots, `without-network-wrong-${name}.png`) }).catch(() => {});
  }
  down = false;
  await browser.close();
}
// Where there is no WebGL at all GRKit draws every window itself, coarsely while it plays and finer by steps once it is paused.
if (!only || only === "chromium") {
  const browser = await playwright.chromium.launch({ args: ["--disable-3d-apis"] });
  console.log("without WebGL");
  for (const lab of ["trip", "merger"]) {
    const page = await browser.newPage({ ...SCREENS.desktop, colorScheme: "dark" });
    page.on("pageerror", (e) => trouble.push(e.message));
    try {
      await page.goto(`${base}lab/${lab}/`, { waitUntil: "load" });
      await page.waitForTimeout(6000);
      assert.equal(await page.evaluate(() => document.createElement("canvas").getContext("webgl2")), null);
      const top = lab === "trip" ? 0.26 : 0.06;
      const moving = await steepest(page, top);
      await page.getByRole("button", { name: "Pause", exact: true }).first().click();
      const took = await rests(page, 4000);
      const still = await steepest(page, top);
      console.log(`    ${lab}: the steepest steps are ${moving} of 255 while it plays and ${still} once paused, which took ${took.toFixed(1)} s`);
      await page.screenshot({ path: join(shots, `${lab}-without-webgl.png`) });
      assert.ok(still > 1.5 * moving, `a paused picture is finer: ${still} after ${moving}`);
    } catch (e) {
      trouble.push(e.message);
      console.log(`  ✗ ${lab} without WebGL: ${e.message}`);
    }
    await page.close();
  }
  await browser.close();
}
// The merger's sky by WebGPU, on Chromium's own software renderer: it is really that which draws, it draws the same sky as WebGL 2, and other holes and
// another place of the eye take hold while it plays.
if (!only || only === "chromium") {
  const browser = await playwright.chromium.launch({ args: ["--enable-unsafe-webgpu", "--use-webgpu-adapter=swiftshader"] });
  console.log("with WebGPU");
  for (const [screen, options] of Object.entries(SCREENS)) {
    const context = await browser.newContext({ ...options, colorScheme: "dark" });
    const page = await context.newPage();
    page.on("pageerror", (e) => trouble.push(e.message));
    page.on("console", (m) => m.type() === "error" && trouble.push(m.text()));
    /** Which of the two draws, as the lab's own module has it. */
    const by = () => page.evaluate(async () => {
      const module = performance.getEntriesByType("resource").find((it) => it.name.includes("merger-gpu.js"));
      if (!module) return { card: false, why: null }; // it is still on its way
      const { gpu } = await import(module.name);
      const card = gpu.why() ? null : gpu.last;
      return card ? { card: true, rays: card.rays, share: card.share } : { card: false, why: gpu.why() };
    });
    /** The pixels of the sky, without its words and what lies on it. */
    const sky = () => page.evaluate(() => {
      const it = document.querySelector("canvas");
      const small = it.getBoundingClientRect().width < 560;
      const [w, h] = [Math.floor(it.width * (small ? 0.6 : 0.55)), Math.floor(it.height * 0.4)];
      return [...it.getContext("2d").getImageData(Math.floor(it.width * 0.03), Math.floor(it.height * 0.12), w, h).data];
    });
    try {
      const pictures = [];
      for (const detail of ["auto", "webgl"]) {
        await page.goto(`${base}embed/merger/?time=465&play=off&detail=${detail}&near=50&wide=34&gas=thick`, { waitUntil: "load" });
        for (let i = 0; detail === "auto" && i < 60 && !(await by()).rays && !(await by()).why; i++) await page.waitForTimeout(500);
        await page.waitForTimeout(1000);
        if (detail === "auto") assert.ok((await by()).card, `WebGPU draws: ${(await by()).why}`);
        const took = await rests(page, 3000);
        if (detail === "auto") {
          const it = await by();
          assert.ok(it.rays > 1e5, `every pixel had its own ray: ${it.rays}`);
          console.log(`    merger, ${screen}: a still sky took ${took.toFixed(1)} s, ${it.rays} rays`);
          await page.screenshot({ path: join(shots, `merger-webgpu-${screen}.png`) });
        }
        else assert.deepEqual(await by(), { card: false, why: null }, "and WebGL 2 the other");
        await page.locator("canvas").first().screenshot({ path: join(shots, `merger-${detail}-${screen}.png`) });
        pictures.push(await sky());
      }
      const [one, other] = pictures;
      assert.equal(one.length, other.length);
      let [far, sum, any, lit] = [0, 0, 0, 0];
      for (let i = 0; i < one.length; i += 4) {
        const d = Math.max(...[0, 1, 2].map((k) => Math.abs(one[i + k] - other[i + k])));
        sum += d;
        if (d > 24) far++;
        if (d) any++;
        if (one[i] + one[i + 1] + one[i + 2] > 30) lit++;
      }
      const n = one.length / 4;
      console.log(`    merger, ${screen}: WebGPU against WebGL 2: ${(sum / n).toFixed(2)} of 255 on average, ${((100 * far) / n).toFixed(2)}% of the pixels off by more than 24, ${((100 * any) / n).toFixed(1)}% off at all; ${((100 * lit) / n).toFixed(0)}% of them are lit`);
      assert.ok(sum / n < 2 && far / n < 0.02 && lit / n > 0.1, "both draw the same sky");
      await page.goto(`${base}lab/merger/`, { waitUntil: "load" });
      await page.waitForTimeout(6000);
      const before = await row(page, "Now");
      await page.getByLabel("Something to try").selectOption("GW190814");
      await page.waitForTimeout(700);
      const now = await row(page, "Now");
      const ms = (text) => parseFloat(text.match(/([\d.]+) m?s before/)?.[1] ?? "0");
      console.log(`    merger, ${screen}: ${before}; other holes, and it goes on: ${now}; ${JSON.stringify(await by())}`);
      assert.match(await words(page), /25\.\d Suns, spin/);
      assert.ok(ms(now) > 0, now);
      await page.screenshot({ path: join(shots, `merger-webgpu-playing-${screen}.png`) });
      assert.ok((await by()).card, "it still draws");
    } catch (e) {
      trouble.push(e.message);
      console.log(`  ✗ merger with WebGPU, ${screen}: ${e.message}`);
      await page.screenshot({ path: join(shots, `merger-webgpu-wrong-${screen}.png`) }).catch(() => {});
    }
    await context.close();
  }
  // and where there is WebGPU but no WebGL 2, it is WebGPU that draws and not the processor
  {
    const page = await browser.newPage({ ...SCREENS.desktop, colorScheme: "dark" });
    page.on("pageerror", (e) => trouble.push(e.message));
    await page.addInitScript(() => {
      for (const it of [HTMLCanvasElement, OffscreenCanvas]) {
        const { getContext } = it.prototype;
        it.prototype.getContext = function (kind, ...rest) {
          return kind.startsWith("webgl") ? null : getContext.call(this, kind, ...rest);
        };
      }
    });
    try {
      await page.goto(`${base}embed/merger/?time=465&play=off`, { waitUntil: "load" });
      const rays = () => page.evaluate(async () => {
        const { gpu } = await import(performance.getEntriesByType("resource").find((it) => it.name.includes("merger-gpu.js")).name);
        return gpu.why() ?? gpu.last?.rays ?? 0;
      });
      for (let i = 0; i < 60 && !(await rays()); i++) await page.waitForTimeout(500);
      await rests(page, 3000);
      const now = await rays();
      assert.equal(await page.evaluate(() => document.createElement("canvas").getContext("webgl2")), null);
      assert.ok(now > 1e5, `WebGPU draws every pixel: ${now}`);
      console.log(`    merger, without WebGL 2: ${now} rays by WebGPU`);
      await page.screenshot({ path: join(shots, "merger-webgpu-alone.png") });
    } catch (e) {
      trouble.push(e.message);
      console.log(`  ✗ merger with WebGPU and without WebGL 2: ${e.message}`);
    }
    await page.close();
  }
  await browser.close();
}
server.close();
if (trouble.length) {
  console.error(`${trouble.length} things are wrong`);
  process.exitCode = 1;
}
