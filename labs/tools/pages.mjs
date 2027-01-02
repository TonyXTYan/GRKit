// Writes the pages of the labs, one for each and one more for a frame elsewhere, and puts their cards on the front page. After tools/pages.mjs of
// QMKit, whose layout this is. labs/tools/build_site.sh calls it once the scripts are in place.
//     node labs/tools/pages.mjs OUT      OUT/index.html is there already, with marks such as <!-- labs: list -->, and so are the scripts in OUT/lab/

import { createHash } from "node:crypto";
import { existsSync, mkdirSync, readFileSync, writeFileSync } from "node:fs";
import { dirname, join, resolve } from "node:path";
import { fileURLToPath } from "node:url";
import { demos } from "../all.js";
import { defaults } from "../kit/define.js";
import { DEFAULT } from "../kit/style.js";
import { html } from "../kit/tex.js";
import { still } from "../kit/still.js";
import { stellar, write as writeStellar } from "../stellar/site.mjs";
import { ahead } from "./ahead.mjs";
import { fresh } from "./fresh.mjs";
import { asked, circle, fonts, sheet } from "./look.mjs";
import { explained, explainedBar } from "./pages/explained.mjs";
import { abstract, bar, barScript, checks, cited, css as shared, dress, dressed, FAILED, failed, finder, foot, list, look, offline, proved, readMore, related, worker } from "./pages/parts.mjs";
import { changes, version } from "./pages/dates.mjs";
import { from, proofs } from "./proofs.mjs";

const labs = fileURLToPath(new URL("..", import.meta.url));
const DOCS = "https://github.com/TonyXTYan/GRKit/blob/main/docs/labs.md";
/** The part of docs/labs.md about each lab: its heading as GitHub makes an address of it. tests/pages.test.mjs checks that it is there. */
export const GUIDE = { orbits: "black-hole-orbits", lens: "a-black-hole-lens", trip: "a-warp-trip", merger: "two-black-holes-merge", gas: "gas-round-two-black-holes", clouds: "two-clouds-of-gas-collide", message: "draw-a-gravitational-wave", generator: "black-hole-energy-generator", stellar: "stellar-collision" };
/** Every lab with a card: those of all.js, and one whose page is its own. */
export const cards = [...demos, stellar];

const safe = (text) => String(text).replace(/[&<>"]/g, (c) => `&#${c.charCodeAt(0)};`);

const head = ({ title, description, style, more = "" }) => `<!DOCTYPE html>
<html lang="en" ${dress("GRKit")}>
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>${safe(title)}</title>
<meta name="description" content="${safe(description)}">
${more}
<link rel="stylesheet" href="${style}">
</head>
`;
/** Where to read more about a lab: its part of the documentation, and what Lean has proved. */
export const reading = ({ name, title }) => ({
  docs: { to: `${DOCS}#${GUIDE[name]}`, words: title, all: ["https://github.com/TonyXTYan/GRKit/tree/main/docs", "All of GRKit's documentation"] },
  proofs: ["https://github.com/TonyXTYan/GRKit/blob/main/lean/README.md", "What is proved for GRKit, and how it is used"],
  lean: from[name] ? [from[name]] : proved(new URL("../../lean/GRKitChecks/", import.meta.url), "https://github.com/TonyXTYan/GRKit/blob/main/lean/GRKitChecks/", proofs[name]),
  links: [[`${DOCS}#in-your-own-page`, "Put this lab in your own page"]],
  cite: cited("GRKit", title, version(join(labs, ".."))),
});
/** The page of one lab. `out` is the site as it stands so far: a related lab shows its recording if that is there. */
export const page = (demo, out) => `${head({ title: `${demo.title} · GRKit labs`, description: demo.line, style: "../style.css", more: `${dressed()}\n${fonts()}` })}<body data-demo="${demo.name}">

<a class="skip" href="#demo">Skip to the lab</a>
${bar({ kit: "GRKit", home: "../../", read: { ...reading(demo), explained: true }, look })}

<main id="demo" tabindex="-1">
<section class="demo"></section>
${failed(demo.title)}
${readMore({ ...reading(demo), explained: true })}
</main>
${related({ kit: "GRKit", name: demo.name, card: (name) => cardOf(name, out, "../../") })}
${foot({ kit: "GRKit", links: [[DOCS, "Documentation"], CODE] })}
<noscript><p class="top">${safe(demo.title)}: ${safe(demo.line)} It is worked out in your browser, so it needs JavaScript.</p></noscript>

${barScript()}
${offline("../../")}
<script type="module" src="../main.js" ${FAILED}></script>
</body>
</html>
`;
/** The page that explains a lab, lab/<name>/explained/: what the lab declares about itself, and no script of its own. */
export const explanation = (demo) => `${head({ title: `${demo.title}, explained · GRKit labs`, description: `What ${demo.title} shows, how it is worked out, and what it leaves out.`, style: "../../style.css", more: `${dressed()}\n${fonts()}` })}<body>

<a class="skip" href="#explained">Skip to the words</a>
${explainedBar({ title: demo.title, read: reading(demo), look })}

${explained({ demo, start: defaults(demo), line: safe(demo.line), html, read: reading(demo) })}
${foot({ kit: "GRKit", links: [[DOCS, "Documentation"], CODE] })}
${offline("../../../")}
</body>
</html>
`;
/** A lab by itself, for a frame on another page: docs/labs.md. It asks nothing of any other site, and search engines pass over it. */
export const embed = (demo) => `${head({ title: `${demo.title} · GRKit`, description: demo.line, style: "../../lab/style.css", more: `<meta name="robots" content="noindex">\n${asked}` })}<body class="embed" data-demo="${demo.name}">
${failed(demo.title)}
<main></main>
<footer><a href="../../lab/${demo.name}/" target="_blank" rel="noopener">${safe(demo.title)}, in GRKit</a>${circle}</footer>
<noscript><p>${safe(demo.title)}: ${safe(demo.line)} It is worked out in your browser, so it needs JavaScript.</p></noscript>
<script type="module" src="../../lab/embed.js" ${FAILED}></script>
</body>
</html>
`;

const CODE = ["https://github.com/TonyXTYan/GRKit", "Code"];
/** A card. Its picture is a recording from labs/tools/thumbs.mjs on the branch assets-only, and until there is one a still. `up` is the way to the front page. */
const card = (d, out = "", up = "") => {
  const at = `media/labs/${d.name}`;
  const recorded = ["webp", "mp4"].every((end) => existsSync(join(out, `${at}.${end}`)));
  const picture = recorded
    ? `<img src="${up}${at}.webp" width="1024" height="640" alt="" loading="lazy" decoding="async"><video src="${up}${at}.mp4" width="1024" height="640" muted loop playsinline preload="none" tabindex="-1" aria-hidden="true"></video>`
    : `<img src="${up}lab/${d.name}.svg" width="1024" height="640" alt="" loading="lazy" decoding="async">`;
  return `<a class="card" href="${up}lab/${d.name}/"${d === stellar ? " data-online" : ""}><span class="picture">${picture}</span>\n<h3>${safe(d.title)}</h3><p>${safe(d.line)}</p></a>`;
};
const cardOf = (name, out, up) => card(cards.find((d) => d.name === name), out, up);
/** When each lab was last changed, by the history of its own file or folder. */
const dates = changes({ root: join(labs, ".."), files: { ...Object.fromEntries(demos.map(({ name }) => [name, [`labs/${name}.js`]])), stellar: ["labs/stellar"] } });
/** What goes in the front page, site/index.html, by the marks that it has for it: `<!-- labs: list -->` and so on. */
const FRONT = {
  head: () => `${dressed()}\n${fonts()}\n<link rel="stylesheet" href="lab/style.css">`,
  abstract: () => safe(abstract("GRKit", cards.length)),
  checks: () => checks("GRKit"),
  bar: () => finder({ kit: "GRKit", names: cards.map((d) => d.name), links: [["#films", "Films"], ["#kit", "In the kit"], [DOCS, "Documentation"]], look, dates }),
  list: (out) => list({
    kit: "GRKit", names: cards.map((d) => d.name), card: (name) => cardOf(name, out),
    words: "Each lab runs in your browser, on GRKit itself. The stellar collision has code of its own, and its gas follows Newton’s gravity.", dates,
  }),
  foot: () => `${foot({ kit: "GRKit", links: [["#films", "Films"], [DOCS, "Documentation"], CODE], keep: true })}\n${offline()}`,
};

export function write(out) {
  const put = (file, text) => {
    mkdirSync(dirname(join(out, file)), { recursive: true });
    writeFileSync(join(out, file), text);
  };
  put("lab/style.css", `${sheet(join(labs, "style.css"))}\n${readFileSync(join(labs, "more.css"), "utf8")}\n${shared()}`);
  put("sw.js", worker());
  // The module is not among the files that fresh() marks, so its own mark goes into the script that fetches it, before that is marked.
  const script = readFileSync(join(out, "lab/kit/gr.js"), "utf8");
  const mark = createHash("sha256").update(readFileSync(join(out, "lab/grkit.wasm"))).digest("hex").slice(0, 10);
  const marked = script.replace('const VERSION = "";', `const VERSION = "?v=${mark}";`);
  if (marked === script) throw new Error("kit/gr.js has no place for the module's mark");
  put("lab/kit/gr.js", marked);

  const front = readFileSync(join(out, "index.html"), "utf8").replace(/<!-- labs: (\w+) -->/g, (_, what) => {
    if (!FRONT[what]) throw new Error(`site/index.html asks for "${what}", which labs/tools/pages.mjs does not have`);
    return FRONT[what](out);
  });
  for (const demo of demos) {
    const own = (at) => [`${demo.name}.js`].map((file) => at + file);
    put(`lab/${demo.name}/explained/index.html`, explanation(demo));
    put(`lab/${demo.name}/index.html`, ahead(page(demo, out).replace("</head>", `<meta name="offline" content="../grkit.wasm?v=${mark}">\n</head>`), join(out, "lab", demo.name), own("../")));
    put(`embed/${demo.name}/index.html`, ahead(embed(demo), join(out, "embed", demo.name), own("../../lab/")));
    if (!existsSync(join(out, `media/labs/${demo.name}.webp`))) {
      console.error(`${demo.name} has no moving thumbnail here, so the front page shows a still`);
      put(`lab/${demo.name}.svg`, still(demo, { theme: DEFAULT, width: 480, height: 300 }));
    }
  }
  put("index.html", front);
  // the folder of the labs leads to the list of them, as in the other kits
  put("lab/index.html", `<!DOCTYPE html>
<html lang="en">
<head><meta charset="utf-8"><title>GRKit labs</title><link rel="canonical" href="../#labs"><meta http-equiv="refresh" content="0;url=../#labs"></head>
<body><p>The labs are on <a href="../#labs">the front page</a>.</p></body>
</html>
`);
  fresh(join(out, "lab"), [join(out, "index.html"), ...demos.map(({ name }) => join(out, "embed", name, "index.html"))]);
  writeStellar(out, { docs: reading(stellar).docs, cite: reading(stellar).cite, card: (name) => cardOf(name, out, "../../") }); // after fresh(): its files have marks of their own
}

if (process.argv[1] && resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  if (!process.argv[2]) throw new Error("usage: node labs/tools/pages.mjs OUT");
  write(process.argv[2]);
}
