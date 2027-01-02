// The two pages of the stellar collision lab, which has a page, controls and a style of its own and is no lab of kit/define.js: lab/stellar/ and lab/stellar/merger/.
// labs/tools/pages.mjs calls write() for the site. The bar, the colours and styles, the related labs and the row of kits are the shared ones, labs/tools/pages/.

import { createHash } from "node:crypto";
import { cpSync, existsSync, mkdirSync, readFileSync, writeFileSync } from "node:fs";
import { dirname, join } from "node:path";
import { bar, barScript, base, css, dress, dressed, fonts, foot, look, readMore, related } from "../tools/pages/parts.mjs";

/** What the other pages need to know of it, as of a lab in labs/all.js. */
export const stellar = {
  name: "stellar",
  title: "Stellar collision",
  line: "Two stars of gas collide, under Newton’s gravity. Follow the gas, its heat, and the light that reaches you. A black hole and a merger stand beside it, by Einstein’s.",
};
/** What the pages load as it stands. The saved runs are not among it: they are in media/stellar/, from the branch assets-only. */
const FILES = ["style.css", "app.mjs", "hydro-view.mjs", "hydro/replay.mjs", "hydro/optics.mjs", "hydro/gl-columns.mjs", "hydro/scenarios.json", "gr/gr.mjs",
  "sr/sr.mjs", "sr/vendor/srkit-0.3.0.js", "sr/vendor/SRKIT-LICENSE.txt", "merger/studio.css", "merger/studio.mjs"];
/** A picture for the card of a site that is built without the branch assets-only. */
const STILL = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 480 300"><rect width="480" height="300" fill="#070f1c"/><circle cx="185" cy="185" r="62" fill="#ffd58d"/><circle cx="295" cy="115" r="62" fill="#e75b5b"/></svg>\n`;
const CODE = "https://github.com/TonyXTYan/GRKit";

const read = (name) => readFileSync(new URL(name, import.meta.url), "utf8");
/** Puts each part in the place that the page keeps for it, <!-- shared:NAME -->. */
const fill = (page, parts) => {
  const out = Object.entries(parts).reduce((text, [name, part]) => {
    if (text.split(`<!-- shared:${name} -->`).length !== 2) throw new Error(`the page has no place for ${name}, or more than one`);
    return text.replace(`<!-- shared:${name} -->`, () => part);
  }, page);
  if (out.includes("<!-- shared:")) throw new Error("a place in the page stays empty");
  return out.replace('<html lang="en">', `<html lang="en" ${dress("GRKit")}>`);
};
const sheet = () => `${base()}\n${css()}`;
/** Changes when anything that the pages load does, and goes after the names of the files, so that a browser never mixes old ones with a new page: labs/tools/fresh.mjs. */
export const mark = () => FILES.reduce((hash, name) => hash.update(name).update(readFileSync(new URL(name, import.meta.url))), createHash("sha256").update(sheet())).digest("hex").slice(0, 10);
const marked = (page, v, names) => names.reduce((text, name) => {
  if (!text.includes(`${name}"`)) throw new Error(`the page has no ${name}`);
  return text.replace(`${name}"`, `${name}?v=${v}"`);
}, page);

/** Both pages. `docs` and `cite` are what readMore() needs, and `card(name)` gives the card of another lab, as on every lab's page. */
export function pages({ docs, cite, card, v = mark() }) {
  const head = (up) => `${dressed()}\n${fonts()}\n<link rel="stylesheet" href="${up}shared.css?v=${v}">`;
  const links = [[`${CODE}/tree/main/labs/stellar`, "The solver, its runs and this page"]];
  const lab = marked(fill(read("index.html"), {
    head: `${head("./")}\n<meta name="offline" content="none">`, // its saved runs are too much to keep on a device
    bar: bar({ kit: "GRKit", home: "../../", read: { docs }, look }),
    below: `${readMore({ docs, links, cite })}\n${related({ kit: "GRKit", name: stellar.name, card })}\n${foot({ kit: "GRKit", links: [[docs.to, "Documentation"], [CODE, "Code"]] })}\n${barScript()}`,
  }), v, ["./style.css", "./app.mjs"]);
  const words = [["settings", "Settings", "Settings of the picture (I)", ' aria-controls="inspector" aria-expanded="false"'], ["help", "About", "About this picture (H)", ""]];
  const over = bar({ kit: stellar.title, home: "../", look, own: words.map(([id, word, title, more]) => `<button class="word" id="${id}" type="button" data-action="${id}" title="${title}"${more}>${word}</button>`).join("\n") })
    .replace(` aria-label="All ${stellar.title} labs"`, "").replace("<i>All </i>", "").replace("<i> labs</i>", "")
    .replace('class="tool full"', 'class="tool full" id="full"'); // the renderer asks for it by this name
  const merger = marked(fill(read("merger/index.html"), { head: head("../"), bar: over, script: barScript() }), v, ["studio.css", "studio.mjs"]);
  return { "index.html": lab, "merger/index.html": merger };
}

/** The list of the saved runs, with the mark of each file of a run: ten digits of its sum in media/stellar/SHA256SUMS, which stands beside the runs. hydro-view.mjs puts it in the address, and the site's
 *  worker, sw.js, then holds the file for the next visit. Without the branch assets-only there are no runs, and the list is as it stands. */
export function runs(out) {
  const list = read("hydro/scenarios.json"), sums = join(out, "media/stellar/SHA256SUMS");
  if (!existsSync(sums)) return list;
  const all = readFileSync(sums, "utf8").trim().split("\n").map((line) => /^([0-9a-f]{64}) [ *](.+)$/.exec(line).slice(1)), { scenarios, ...rest } = JSON.parse(list);
  return `${JSON.stringify({ ...rest, scenarios: scenarios.map((it) => ({ ...it, marks: Object.fromEntries(all.filter(([, file]) => file.startsWith(`${it.dir}/`)).map(([sum, file]) => [file.slice(it.dir.length + 1), sum.slice(0, 10)])) })) }, null, 1)}\n`;
}

/** Writes all of it into the site at `out`. */
export function write(out, { docs, cite, card }) {
  const v = mark(), to = (name) => join(out, "lab", stellar.name, name);
  const put = (name, text) => {
    mkdirSync(dirname(to(name)), { recursive: true });
    writeFileSync(to(name), text);
  };
  for (const [name, text] of Object.entries({ ...pages({ docs, cite, card, v }), "shared.css": sheet() })) put(name, text);
  for (const name of FILES) {
    if (name.endsWith(".mjs")) put(name, read(name).replace(/( from '\.\.?\/[\w./-]+\.mjs)(?=')/g, `$1?v=${v}`));
    else {
      mkdirSync(dirname(to(name)), { recursive: true });
      cpSync(new URL(name, import.meta.url), to(name));
    }
  }
  put("hydro/scenarios.json", runs(out));
  writeFileSync(join(out, "lab", `${stellar.name}.svg`), STILL);
}
