// The two pages of the lab as they are published: every part that a script asks for is there once, everything that a page or a script loads is in the site,
// the credits stand, and what is drawn on the page can be read in the dark and in the light style. The shared parts of the pages are held to their pin by
// labs/tests/site.test.mjs. Run: node --test labs/stellar/tests/site.test.mjs
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { cpSync, existsSync, mkdtempSync, readFileSync, readdirSync, rmSync } from "node:fs";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { after, test } from "node:test";
import { runs, stellar, write } from "../site.mjs";
import { reading } from "../../tools/pages.mjs";
import { data } from "./data.mjs";

const read = (name) => readFileSync(new URL(`../${name}`, import.meta.url), "utf8");
const out = mkdtempSync(join(tmpdir(), "grkit-stellar-site-"));
after(() => rmSync(out, { recursive: true }));
write(out, { docs: reading(stellar).docs, card: (name) => `<a class="card" href="../../lab/${name}/">${name}</a>` });
const built = (name) => readFileSync(join(out, "lab/stellar", name), "utf8");
const [lab, merger, shared] = ["index.html", "merger/index.html", "shared.css"].map(built);
const ids = (page) => [...page.matchAll(/\sid="([^"]+)"/g)].map(([, id]) => id);

test("each page has every part that its scripts ask for, once", () => {
  const wants = {
    lab: [...read("app.mjs").matchAll(/\bid\('([\w-]+)'\)/g), ...read("hydro-view.mjs").matchAll(/\bq\('#([\w-]+)'\)/g)].map(([, id]) => id)
      .concat([...read("hydro-view.mjs").matchAll(/show\('(\w+)'/g)].map(([, name]) => `stat-${name}`)),
    // The second row is what the renderer of the merger asks for, which is not in this repository.
    merger: [...read("merger/studio.mjs").matchAll(/\$\('([\w-]+)'\)/g)].map(([, id]) => id)
      .concat("fail", "status", "settings", "fps", "help", "note", "view", "method", "cam", "full", "rate", "time", "shift", "mergerEV", "evText", "guide", "diag", "diaglog", "hud", "error",
        "s-detail", "s-tol", "s-scale", "s-aa", "s-refine", "s-adapt", "s-accum"),
  };
  assert.ok(wants.lab.length > 40 && wants.merger.length > 40);
  for (const [name, page] of [["lab", lab], ["merger", merger]]) {
    const has = ids(page);
    assert.equal(new Set(has).size, has.length, `${name}: an id twice`);
    for (const id of wants[name]) assert.ok(has.includes(id), `${name} has no ${id}`);
    for (const [, target] of page.matchAll(/\s(?:for|aria-controls|aria-labelledby)="([^"]+)"/g)) assert.ok(has.includes(target), `${name}: nothing is called ${target}`);
  }
});

test("both have the bar, the looks and a way back, and the lab has the row of kits", () => {
  for (const page of [lab, merger]) {
    assert.equal(page.split('class="head labbar"').length, 2);
    for (const part of ['class="look"', "physics-kits-look", 'data-kit="GRKit"', "shared.css?v=", "lab-ready"]) assert.ok(page.includes(part), part);
    assert.ok(!page.includes("<!-- shared:"));
  }
  assert.match(lab, /class="all" href="\.\.\/\.\.\/"/);
  assert.match(merger, /class="all" href="\.\.\/"/);
  assert.equal(lab.split('<footer class="kits">').length, 2);
  for (const to of ["../../lab/merger/", "../../lab/lens/", "../../lab/orbits/", "https://tonyxtyan.github.io/SRKit/lab/jets/"]) assert.ok(lab.includes(`href="${to}"`), to);
});

test("the ways in and the credits are where they were", () => {
  assert.ok(lab.includes('href="./merger/"') && read("app.mjs").includes("address.get('srkit')==='1'"));
  for (const words of ["SXS Collaboration, SXS:BBH:0305", "https://doi.org/10.5281/zenodo.13182440", "https://creativecommons.org/licenses/by/4.0/", "modified: the run’s masses, spins and horizon tracks were resampled",
    "Milky Way panorama by Axel Mellinger, University of Potsdam, via Stellarium."]) assert.ok(merger.includes(words), words);
  assert.match(built("sr/vendor/SRKIT-LICENSE.txt"), /MIT License/);
});

test("the gas is said to be Newton's, and only the remnant and the merger Einstein's", () => {
  assert.match(lab, /The gas follows Newton’s gravity\. Einstein’s comes in with the compact remnant and the binary merger\./);
  assert.match(read("app.mjs"), /Newtonian smoothed-particle hydrodynamics/);
  assert.match(read("app.mjs"), /Pressureless Newtonian tidal tracers/);
});

test("everything that the pages and their scripts load is there, and all of one build", () => {
  const marks = new Set();
  const has = (from, to) => {
    const [path, mark] = to.split("?v=");
    if (mark) marks.add(mark);
    const file = new URL(path, `file://${join(out, "lab/stellar", from)}`);
    assert.ok(existsSync(file), `${from} asks for ${to}`);
  };
  for (const page of ["index.html", "merger/index.html"]) for (const [, to] of built(page).matchAll(/<(?:link rel="stylesheet"|script type="module") (?:href|src)="(?!https:)([^"]+)"/g)) has(page, to);
  let n = 0;
  for (const file of readdirSync(join(out, "lab/stellar"), { recursive: true }).map(String).filter((name) => name.endsWith(".mjs"))) {
    for (const [, to] of built(file).matchAll(/(?:from |import\()'(\.[^']+)'/g)) { has(file, to); n++; }
  }
  assert.ok(n >= 7 && marks.size === 1, `${n} imports, of the builds ${[...marks]}`);
});

test("the saved runs that the lab asks for are where the site has them", () => {
  assert.match(read("hydro-view.mjs"), /new URL\('\.\.\/\.\.\/media\/stellar\/', import\.meta\.url\)/); // from lab/stellar/
  const sums = Object.fromEntries(readFileSync(join(data, "SHA256SUMS"), "utf8").trim().split("\n").map((line) => line.split("  ").reverse()));
  for (const { dir } of JSON.parse(read("hydro/scenarios.json")).scenarios) {
    const { chunks } = JSON.parse(readFileSync(join(data, dir, "replay.json"), "utf8"));
    for (const name of ["replay.json", "static.bin.gz", ...chunks.map(({ file }) => file)]) assert.match(sums[`${dir}/${name}`] ?? "", /^[0-9a-f]{64}$/, `${dir}/${name}`);
  }
});

test("each file of a saved run has the mark of its content in its address on the site, and none where the site has no runs", () => {
  const all = new Map(readFileSync(join(data, "SHA256SUMS"), "utf8").trim().split("\n").map((line) => line.split("  ").reverse()));
  const own = JSON.parse(readFileSync(new URL("../hydro/scenarios.json", import.meta.url), "utf8")), bare = mkdtempSync(join(tmpdir(), "no-runs-")), site = mkdtempSync(join(tmpdir(), "runs-"));
  assert.deepEqual(JSON.parse(runs(bare)), own);
  cpSync(join(data, "SHA256SUMS"), join(site, "media/stellar/SHA256SUMS"));
  const marked = JSON.parse(runs(site));
  assert.deepEqual({ ...marked, scenarios: marked.scenarios.map(({ marks, ...rest }) => rest) }, own);
  for (const { dir, marks } of marked.scenarios) {
    const { chunks } = JSON.parse(readFileSync(join(data, dir, "replay.json"), "utf8"));
    for (const name of ["replay.json", "static.bin.gz", ...chunks.map(({ file }) => file)]) assert.equal(marks[name], createHash("sha256").update(readFileSync(join(data, dir, name))).digest("hex").slice(0, 10), `${dir}/${name}`);
    assert.ok(Object.entries(marks).every(([name, mark]) => all.get(`${dir}/${name}`).startsWith(mark)));
  }
  assert.match(read("hydro-view.mjs"), /\?c=\$\{entry\.marks\[name\]\}/);
});

test("the merger asks its engine of the site beside this one", () => {
  const at = /new URL\('([^']+)', location\.href\)/.exec(read("merger/studio.mjs"))[1];
  assert.equal(new URL(at, "https://tonyxtyan.github.io/GRKit/lab/stellar/merger/?scene=merger").href, "https://tonyxtyan.github.io/demo_GRKit_first_person/");
  assert.equal(merger.split(`href="${at}?scene=merger"`).length, 3);
});

test("words and lines can be read in every style", () => {
  const light = (colour) => {
    const [r, g, b] = [1, 3, 5].map((i) => parseInt(colour.slice(i, i + 2), 16) / 255).map((v) => (v <= 0.04045 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4));
    return 0.2126 * r + 0.7152 * g + 0.0722 * b;
  };
  const ratio = (a, b) => { const [low, high] = [light(a), light(b)].sort((x, y) => x - y); return (high + 0.05) / (low + 0.05); };
  const find = (text, from, name) => new RegExp(`--${name}: (#[0-9a-f]{6})`).exec(text.slice(text.indexOf(from)))[1];
  const own = read("style.css");
  for (const theme of ["dark", "light"]) {
    const from = `[data-theme="${theme}"] {`, paper = find(shared, from, "paper");
    for (const name of ["ink", "soft"]) assert.ok(ratio(find(shared, from, name), paper) > 4.5, `${name}, ${theme}`);
    assert.ok(ratio(find(own, theme === "light" ? ':root[data-theme="light"]' : ":root {", "curve"), paper) > 4.5, `the light curve, ${theme}`);
  }
});
