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
import { registry } from "../shared-ui/registry.mjs";

const { abs } = Math;

const [site, shots, only] = process.argv.slice(2);
if (!shots) throw new Error("usage: node labs/tests/browser.mjs SITE SHOTS [chromium|webkit]");
mkdirSync(shots, { recursive: true });
const playwright = createRequire(join(resolve(process.env.PLAYWRIGHT_AT ?? "."), "x.js"))("playwright");

// the site at the address that it has, /GRKit/, with parts of files for the films, which WebKit asks for
const TYPES = { ".html": "text/html", ".js": "text/javascript", ".mjs": "text/javascript", ".woff2": "font/woff2", ".otf": "font/otf", ".css": "text/css", ".svg": "image/svg+xml", ".wasm": "application/wasm", ".webp": "image/webp", ".jpg": "image/jpeg", ".png": "image/png", ".mp4": "video/mp4" };
const server = createServer((ask, answer) => {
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
const SHARP = 90; // about 125 with every pixel of the screen, about 30 with a sixteenth of them
/** How sharp the first window of the trip is: the steepest thousandth of the steps from one pixel to the next, of 255. A picture blown up from fewer pixels has no steep ones. */
const steepest = (page) => page.evaluate(() => {
  const it = document.querySelector("canvas");
  const [w, h] = [Math.floor(it.width * 0.44), Math.floor(it.height * 0.15)];
  const { data } = it.getContext("2d").getImageData(Math.floor(it.width * 0.02), Math.floor(it.height * 0.06), w, h);
  const steps = [];
  for (let j = 0; j < h; j++) for (let i = 1; i < w; i++) steps.push(Math.abs(data[4 * (j * w + i) + 1] - data[4 * (j * w + i - 1) + 1]));
  return steps.sort((a, b) => b - a)[Math.floor(steps.length / 1000)];
});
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
    await page.getByRole("button", { name: "Line it up" }).click();
    await page.waitForTimeout(600);
    assert.match(await words(page), /Einstein's ring/);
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
    assert.ok(parseFloat(now.match(/t ([\d.]+)$/)[1]) > 8, now);
    // one clock: the time that the panel gives is the time that it stays at
    const stay = await page.getByLabel("The time to stay at").inputValue();
    assert.ok(Math.abs(parseFloat(stay) - parseFloat(now.match(/t ([\d.]+)$/)[1])) < 0.11, `${stay} and ${now}`);
    await page.waitForTimeout(1500);
  },
  async merger(page) {
    await page.getByRole("button", { name: "Beside a simulation" }).click();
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
  /** Draws an eight, waits until the waves are through, turns the Earth, and asks for the real merger. */
  message: async (page, title) => {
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
    assert.ok(await page.locator('.demo input[data-param="source"][value="own"]').first().isChecked(), "the line that was drawn is the source");
    await page.waitForTimeout(5500);
    await page.screenshot({ path: join(shots, `${title}-passing.png`) });
    await page.waitForFunction(() => /Where it came from\s+(within|cannot)/.test(document.querySelector(".demo").innerText), null, { timeout: 20000 });
    const own = await row(page, "Livingston");
    await page.screenshot({ path: join(shots, `${title}-found.png`) });
    await drag(page, [0.7, 0.2], [0.85, 0.25]);
    assert.equal(await row(page, "Livingston"), own, "the Earth turned, and the same wave");
    await page.getByRole("button", { name: "GW170814" }).click();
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
    await visit("showcase/", "showcase", async (page) => {
      // The catalogue is progressive enhancement: existing lab cards are moved,
      // not re-created. Exercise the shared live filtering and saved state.
      const search=page.getByRole("searchbox",{name:"Find a simulation"});
      await search.waitFor({state:"visible"});
      await search.fill("orbits");
      // The reviewed learning taxonomy also indexes the orbits-and-energy area.
      assert.match(await page.locator(".native-count").innerText(),/3 of 6/);
      const save=page.getByRole("button",{name:"Save experiment: Black hole orbits"});
      await save.click();
      await search.fill("");
      const open=page.locator("#nativeViewOpen");
      await open.click();
      const menu=page.getByRole("dialog",{name:"View"});
      await menu.locator("#nativeSavedOnly").check();
      assert.match(await page.locator(".native-count").innerText(),/1 of 6/);
      await menu.locator("#nativeSavedOnly").uncheck();
      await menu.getByRole("button",{name:"Done"}).click();
      await page.getByRole("button",{name:"Remove saved experiment: Black hole orbits"}).click();
      await open.click();
      await menu.locator("#nativeTopic").selectOption("waves");
      assert.match(await page.locator(".native-count").innerText(),/2 of 6/);
      await menu.locator("#nativeTopic").selectOption("all");
      assert.ok(await menu.locator("#catalogueLayout").count());
      assert.ok(await menu.locator("#catalogueTheme").count());
      await menu.getByRole("radio",{name:"List",exact:true}).check();
      await menu.getByRole("button",{name:"Done"}).click();
      assert.equal(await page.locator("html").getAttribute("data-catalogue-view"),"list");
      await open.click();
      await menu.getByRole("button",{name:"Reset browsing"}).click();
      await menu.getByRole("button",{name:"Done"}).click();
      const cards = page.locator("#labs .native-card:visible");
      assert.equal(await cards.count(), demos.length);
      const info=page.getByRole("button",{name:"More about A black hole lens"});
      await info.focus();await page.keyboard.press("Enter");
      const popup=page.locator("#native-info-popover");await popup.waitFor({state:"visible"});
      assert.match(await popup.locator("code").innerText(),/hole\.launch/);
      assert.match(await popup.getByRole("link",{name:"Documentation for A black hole lens"}).getAttribute("href"),/docs\/labs\/a-black-hole-lens\.html/);
      await page.keyboard.press("Escape");assert.equal(await info.evaluate(e=>document.activeElement===e),true);
      await page.locator("#nativeViewOpen").click();
      await menu.getByRole("radio",{name:"160%",exact:true}).check();
      await menu.getByRole("button",{name:"Done"}).click();
      const ranges=await page.locator("#labs .native-card:visible .picture").evaluateAll(els=>els.map(e=>e.getBoundingClientRect().width));
      assert.ok(Math.max(...ranges)-Math.min(...ranges)<1,"same thumbnail width across pin groups");
      await page.locator("#nativeViewOpen").click();await menu.getByRole("radio",{name:"100%",exact:true}).check();await menu.getByRole("button",{name:"Done"}).click();
      await page.locator("#labs").scrollIntoViewIfNeeded();
      // the pictures load as they come near the screen, and on a phone the last card is several screens down
      for (const card of await cards.all()) {
        await card.scrollIntoViewIfNeeded();
        await page.waitForTimeout(400);
      }
      await page.waitForTimeout(800);
      assert.ok(await page.evaluate(() => [...document.querySelectorAll("#labs .native-card img")].every((i) => i.complete && i.naturalWidth > 0)), "every card has its picture");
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
        // Production shared adapter, not just the underlying native canvas.
        await page.waitForFunction(()=>document.documentElement.dataset.pilotReady==="true");
        const roles=Object.keys(registry[lab].rendering);
        assert.deepEqual((await page.locator("html").getAttribute("data-rendering-options")||"").split(",").filter(Boolean).sort(),roles.sort());
        const view=page.locator(".lab-view-options > summary");
        await view.click();
        const panel=page.locator(".lab-view-panel");
        await panel.waitFor({state:"visible"});
        // Physical controls must not be duplicated inside View.
        for(const role of registry[lab].model){
          assert.equal(await panel.locator(`[data-param="${role}"]`).count(),0,`model stayed separate: ${lab}.${role}`);
        }
        for(const role of roles){
          assert.ok(await panel.locator(`[data-param="${role}"]`).count()>0,`native control moved: ${lab}.${role}`);
          assert.equal(await page.locator(`.demo .controls [data-param="${role}"]`).count(),0);
        }
        const fields=async()=>page.evaluate(()=>[...document.querySelectorAll(".demo .controls [data-param],.lab-view-panel [data-rendering-param] [data-param]")].map(i=>[i.dataset.param,i.value,i.type==="radio"||i.type==="checkbox"?i.checked:null]));
        const before=await fields();
        await page.locator('#pilotLayout label').filter({hasText:'Academic'}).click();
        await page.locator('#pilotTheme label').filter({hasText:'Light'}).click();
        assert.equal(await page.locator("html").getAttribute("data-theme"),"light");
        assert.deepEqual(await fields(),before,"theme/layout changes no native settings");
        await panel.locator("#closeLabView").click();
        await page.locator(".lab-export-options > summary").click();
        await page.getByRole("button",{name:"Copy settings link"}).click();
        const output=page.getByLabel("Generated settings URL");
        await output.waitFor({state:"visible"});
        const restored=await output.inputValue();
        assert.match(restored,/state=1/);
        assert.match(restored,/theme=light/);
        await page.goto(restored,{waitUntil:"load"});
        await page.waitForFunction(()=>document.documentElement.dataset.pilotReady==="true");
        assert.equal(await page.locator("html").getAttribute("data-settings-restored"),"true");
        await page.screenshot({path:join(shots,`${lab}-shared-${screen}-${name}.png`)});
        // Fallback stays native, with the exact same checked-in model.
        await page.getByRole("link",{name:"Original layout"}).click();
        await page.locator(".demo .stage canvas").first().waitFor();
        assert.equal(await page.locator("body").getAttribute("class"),null);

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
// The interactive HTML introduction is the primary hero. It must cooperate
// with motion preferences, the pause/resume controller and sandbox handoff.
for (const name of ["webkit","chromium"]) {
  if (only && only !== name) continue;
  const browser = await playwright[name].launch();
  for (const reducedMotion of ["no-preference","reduce"]) {
    const page = await browser.newPage({...SCREENS.phone,reducedMotion});
    page.on("pageerror", e=>trouble.push(e.message));
    const intro=page.locator("#intro"),button=intro.locator("[data-intro-toggle]");
    const state=()=>intro.evaluate(e=>({at:Number(e.dataset.introTime),playing:e.dataset.introPlaying==="true",below:document.querySelector("#labs").offsetTop}));
    try{
      await page.goto(base);
      await page.waitForFunction(()=>document.querySelector("#intro").dataset.introReady==="true");
      const first=await state();
      await page.waitForTimeout(1000);
      const now=await state();
      assert.equal(now.below,first.below,"no hero layout jump");
      if(reducedMotion==="reduce"){
        assert.equal(now.playing,false);
        assert.equal(now.at,0);
        await button.click();
      }
      await page.waitForFunction(()=>Number(document.querySelector("#intro").dataset.introTime)>.5);
      await button.click();
      await page.waitForFunction(()=>document.querySelector("#intro").dataset.introPlaying==="false");
      const paused=await state();
      await page.waitForTimeout(500);
      assert.equal((await state()).at,paused.at,"pause remains at the same stage");
      await intro.locator("[data-intro-replay]").click();
      await page.waitForFunction(()=>document.querySelector("#intro").dataset.introPlaying==="true");
      await page.waitForTimeout(500);
      await intro.screenshot({path:join(shots,"intro-"+reducedMotion+"-"+name+".png")});
      await intro.locator("[data-intro-explore]").click();
      await page.waitForURL(/intro\/index\.html\?[^#]*t=/);
      assert.ok(new URL(page.url()).searchParams.has("readingMotion"),"sandbox inherits requested preference");
      await page.locator("#intro canvas").waitFor();
      assert.ok((await page.locator("#intro input").inputValue())!=="","sandbox has the actual timeline");
      console.log("  ✓ live introduction "+name+" "+reducedMotion);
    }catch(e){trouble.push(e.message);console.log("  ✗ live introduction "+name+" "+reducedMotion+": "+e.message)}
    finally{await page.close()}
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
      await page.goto(base+"intro/index.html?readingMotion=reduce&t=0", { waitUntil: "domcontentloaded" });
      const canvas = page.locator("#intro canvas"), slider = page.locator("#intro input"), row = page.locator("#intro .row button");
      await canvas.waitFor();
      assert.equal(await page.locator("#intro video").count(),0,"sandbox is native HTML");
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
      const film = await page.evaluate(async () => { const { clock } = await import("./live.js"); return clock(GRKitApple.BEATS.map((b) => [b[0], b[2]])).film(18.4); });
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
      const ends = await page.evaluate(async (long) => { const { clock } = await import("./live.js"), { story } = clock(GRKitApple.BEATS.map((b) => [b[0], b[2]])); return [story(0), story(long), story(long + 1), GRKitApple.T.end]; }, long);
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
      const moving = await steepest(page);
      await page.getByRole("button", { name: "Pause", exact: true }).first().click();
      const took = await rests(page, 4000);
      const still = await steepest(page);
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
      const { name } = performance.getEntriesByType("resource").find((it) => it.name.includes("merger-gpu.js"));
      const { gpu } = await import(name);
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
        await page.goto(`${base}embed/merger/?time=465&play=off&detail=${detail}&near=50&wide=34`, { waitUntil: "load" });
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
      await page.getByRole("button", { name: "GW190814" }).click();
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
