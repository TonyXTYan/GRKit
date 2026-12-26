// Writes the pages of the labs, one for each and one more for a frame elsewhere, and puts their cards on the front page. After tools/pages.mjs of
// QMKit, whose layout this is. labs/tools/build_site.sh calls it once the scripts are in place.
//     node labs/tools/pages.mjs OUT      OUT/index.html is there already, with the mark <!-- labs -->, and so are the scripts in OUT/lab/

import { createHash } from "node:crypto";
import { existsSync, mkdirSync, readFileSync, writeFileSync } from "node:fs";
import { dirname, join, resolve } from "node:path";
import { fileURLToPath } from "node:url";
import { demos } from "../all.js";
import { DEFAULT } from "../kit/style.js";
import { still } from "../kit/still.js";
import { ahead } from "./ahead.mjs";
import { fresh } from "./fresh.mjs";
import { asked, button, dressed, fonts, sheet } from "./look.mjs";

const labs = fileURLToPath(new URL("..", import.meta.url));
const DOCS = "https://github.com/TonyXTYan/GRKit/blob/claude/dev/docs/labs.md";
/** The part of docs/labs.md about each lab: its heading as GitHub makes an address of it. tests/pages.test.mjs checks that it is there. */
export const GUIDE = { orbits: "black-hole-orbits", lens: "a-black-hole-lens", trip: "a-warp-trip", merger: "two-black-holes-merge", message: "draw-a-gravitational-wave", generator: "black-hole-energy-generator" };

const safe = (text) => String(text).replace(/[&<>"]/g, (c) => `&#${c.charCodeAt(0)};`);
/** What a page says if its lab does not come or does not start, hidden until then: main.js shows it, and so does `FAILED`, because main.js itself may be
 *  what is missing. */
const failed = (title) => `<p class="use failed" role="alert" hidden>${safe(title)} did not load. Reload the page to try again. It needs WebAssembly, which every browser since 2017 has.</p>`;
const FAILED = `onerror="document.querySelector('.failed').hidden = false"`;

const head = ({ title, description, style, more = "" }) => `<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>${safe(title)}</title>
<meta name="description" content="${safe(description)}">
${more}
<link rel="stylesheet" href="${style}">
</head>
`;
export const page = (demo) => `${head({ title: `${demo.title} · GRKit labs`, description: demo.line, style: "../style.css", more: `${dressed}\n${fonts()}` })}<body data-demo="${demo.name}">

<a class="skip" href="#demo">Skip to the lab</a>
<div class="head">
<nav class="tabs" aria-label="Labs">
<a class="all" href="../../#labs">GRKit</a>
${demos.map((d) => `<a href="../${d.name}/"${d === demo ? ' aria-current="page"' : ""}>${safe(d.tab ?? d.title)}</a>`).join("\n")}
</nav>
${button}
</div>

<main id="demo" tabindex="-1">
<section class="demo"></section>
${failed(demo.title)}
<p class="use">How it works, and what it was checked against, in the documentation: <a href="${DOCS}#${GUIDE[demo.name]}">${safe(demo.title)}</a><br>
<a href="${DOCS}#in-your-own-page">Put this lab in your own page</a></p>
<section class="notes">
<h2>What is computed, and what is drawn</h2>
<div class="columns">
${demo.notes.map(([title, text]) => `<div><h3>${safe(title)}</h3><p>${safe(text)}</p></div>`).join("\n")}
</div>
</section>
</main>
<noscript><p class="top">${safe(demo.title)}: ${safe(demo.line)} It is worked out in your browser, so it needs JavaScript.</p></noscript>

<script type="module" src="../main.js" ${FAILED}></script>
</body>
</html>
`;
/** A lab by itself, for a frame on another page: docs/labs.md. It asks nothing of any other site, and search engines pass over it. */
export const embed = (demo) => `${head({ title: `${demo.title} · GRKit`, description: demo.line, style: "../../lab/style.css", more: `<meta name="robots" content="noindex">\n${asked}` })}<body class="embed" data-demo="${demo.name}">
${failed(demo.title)}
<main></main>
<footer><a href="../../lab/${demo.name}/" target="_blank" rel="noopener">${safe(demo.title)}, in GRKit</a></footer>
<noscript><p>${safe(demo.title)}: ${safe(demo.line)} It is worked out in your browser, so it needs JavaScript.</p></noscript>
<script type="module" src="../../lab/embed.js" ${FAILED}></script>
</body>
</html>
`;

/** The labs' part of the front page. A thumbnail is a recording from labs/tools/thumbs.mjs on the branch assets-only, and until there is one a still. */
const cards = (out) => {
  const card = (d) => {
    const at = `media/labs/${d.name}`;
    const recorded = ["webp", "mp4"].every((end) => existsSync(join(out, `${at}.${end}`)));
    const picture = recorded
      ? `<img src="${at}.webp" width="1024" height="640" alt="" loading="lazy" decoding="async"><video src="${at}.mp4" width="1024" height="640" muted loop playsinline preload="none" tabindex="-1" aria-hidden="true"></video>`
      : `<img src="lab/${d.name}.svg" width="1024" height="640" alt="" loading="lazy" decoding="async">`;
    return `<li><a href="lab/${d.name}/"><span class="picture">${picture}</span><b>${safe(d.title)}</b><span>${safe(d.line)}</span></a></li>`;
  };
  return `<ul class="labs">\n${demos.map(card).join("\n")}\n</ul>`;
};

export function write(out) {
  const put = (file, text) => {
    mkdirSync(dirname(join(out, file)), { recursive: true });
    writeFileSync(join(out, file), text);
  };
  put("lab/style.css", `${sheet(join(labs, "style.css"))}\n${readFileSync(join(labs, "more.css"), "utf8")}`);
  // The module is not among the files that fresh() marks, so its own mark goes into the script that fetches it, before that is marked.
  const script = readFileSync(join(out, "lab/kit/gr.js"), "utf8");
  const mark = createHash("sha256").update(readFileSync(join(out, "lab/grkit.wasm"))).digest("hex").slice(0, 10);
  const marked = script.replace('const VERSION = "";', `const VERSION = "?v=${mark}";`);
  if (marked === script) throw new Error("kit/gr.js has no place for the module's mark");
  put("lab/kit/gr.js", marked);

  const front = readFileSync(join(out, "index.html"), "utf8");
  if (front.split("<!-- labs -->").length !== 2) throw new Error("the front page has no one place for the labs");
  for (const demo of demos) {
    const own = (at) => [`${demo.name}.js`].map((file) => at + file);
    put(`lab/${demo.name}/index.html`, ahead(page(demo), join(out, "lab", demo.name), own("../")));
    put(`embed/${demo.name}/index.html`, ahead(embed(demo), join(out, "embed", demo.name), own("../../lab/")));
    if (!existsSync(join(out, `media/labs/${demo.name}.webp`))) {
      console.error(`${demo.name} has no moving thumbnail here, so the front page shows a still`);
      put(`lab/${demo.name}.svg`, still(demo, { theme: DEFAULT, width: 480, height: 300 }));
    }
  }
  put("index.html", front.replace("<!-- labs -->", () => cards(out)));
  fresh(join(out, "lab"), demos.map(({ name }) => join(out, "embed", name, "index.html")));
}

if (process.argv[1] && resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  if (!process.argv[2]) throw new Error("usage: node labs/tools/pages.mjs OUT");
  write(process.argv[2]);
}
