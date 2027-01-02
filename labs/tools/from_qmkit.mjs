// The layout of these labs is QMKit's (github.com/TonyXTYan/QMKit, MIT, by the same author). This file says which version it was taken
// from and what was changed, and does it: with a checkout of that commit it writes every file that is QMKit's own once more.
//
//     node labs/tools/from_qmkit.mjs ../QMKit            writes them
//     node labs/tools/from_qmkit.mjs ../QMKit --check    fails if one differs from what this would write
//     node labs/tools/from_qmkit.mjs --sums              fails if one differs from labs/qmkit.json, with no checkout: CI runs this
//
// So a change to one of these files goes in CHANGES here, and never into the file alone. What is not listed is GRKit's. SRKit's labs have the same script and the same layout.

import { createHash } from "node:crypto";
import { execFileSync } from "node:child_process";
import { mkdirSync, readFileSync, writeFileSync } from "node:fs";
import { dirname, join, resolve } from "node:path";
import { fileURLToPath } from "node:url";

export const COMMIT = "27e11bec8a49eeb3cd464e12cfff36fd3abed304";
const labs = fileURLToPath(new URL("..", import.meta.url));

const kit = (names) => names.split(" ").map((name) => [`demos/kit/${name}.js`, `kit/${name}.js`]);
/** `[where it is in QMKit, where it is here]`. */
const FILES = [
  ...kit("advanced axes colour controls conventions define draw effects film gathered gentle given glow graphics known later line mount mp4 panel pictures plain quality run saving share shift soft sound still style surface switches tex thread units volume worker zip"),
  ["demos/open.js", "open.js"], ["demos/page.js", "page.js"], ["demos/main.js", "main.js"], ["demos/embed.js", "embed.js"], ["demos/apart.js", "apart.js"], ["demos/style.css", "style.css"],
  ["tools/look.mjs", "tools/look.mjs"], ["tools/ahead.mjs", "tools/ahead.mjs"], ["tools/fresh.mjs", "tools/fresh.mjs"], ["tools/script.mjs", "tools/script.mjs"], ["demos/texcast.js", "texcast.js"], ["tools/thumbs.mjs", "tools/thumbs.mjs"],
  ["tests/js/page.mjs", "tests/page.mjs"],
];
/** The typeface of the numbers and formulas, with its licence: bytes, taken as they are. */
const RAW = ["physics-kits-math.woff2", "GUST-FONT-LICENSE.txt", "README.md"].map((name) => [`demos/fonts/${name}`, `fonts/${name}`]);
const name = (path) => `import { NAME } from "${path}";\n`;
/** `[[what QMKit has, what stands here instead], …]` for each file that is not taken as it is. Each has to be there exactly once, or `all`. */
const CHANGES = {
  // Names and addresses of the project, which kit/brand.js has.
  "kit/advanced.js": [
    // what a link that doesn't say a setting means, once a lab starts otherwise
    ["/** The settings of a view that are not as the demo starts with them. */\nconst changed = ({ demo, params }) => Object.entries(usual(demo, params)).flatMap(([name, value]) => (params[name] === (", "/** The settings of a view that are not as the demo starts with them, and those of `demo.unsaid` in any case: see `read` in given.js. */\nconst changed = ({ demo, params }) => Object.entries(usual(demo, params)).flatMap(([name, value]) => (!Object.hasOwn(demo.unsaid ?? {}, name) && params[name] === ("],
    ['import { DEFAULT, themes } from "./style.js";\n', 'import { DEFAULT, themes } from "./style.js";\nimport { NAME, SITE } from "./brand.js";\n'],
    ['const SITE = "https://tonyxtyan.github.io/QMKit/embed/";\n', ""],
    ["script=qmkit-demos.js", "script=${NAME}-labs.js"], ["]{qmkit-${", "]{${NAME}-${"],
    [" With a seed of your own, Automatic is the same on every device: JavaScript and the usual grid.", ""], // there is one backend, and no grid
    ["{ js: \"JavaScript\",", "{ js: \"GRKit\","], // what works a lab out
  ],
  // What a link that does not say a setting means, once a lab starts otherwise.
  "kit/given.js": [
    [" * left out, and told in `wrong`. A ; does as well as an &, for places where an & has a meaning of its own, such as LaTeX.\n */", " * left out, and told in `wrong`. A ; does as well as an &, for places where an & has a meaning of its own, such as LaTeX.\n *\n * Links once left out whatever was as the demo started. So where a demo starts otherwise today, its `unsaid` has what those settings were\n * then, and a setup that doesn't say them gets that. Those of `unsaid` are said in every link made since: `changed` in advanced.js.\n */"],
    ["  return {\n    options: Object.fromEntries(", "  const setup = Object.keys(kept).length > 0 || [\"time\", \"seed\", \"play\", \"picture\", \"yaw\", \"pitch\", \"above\", \"closer\"].some((name) => options[name] !== undefined);\n  if (setup) options.params = { ...demo.unsaid, ...kept };\n  return {\n    options: Object.fromEntries("],
  ],
  "kit/film.js": [['import { settle } from "./define.js";\n', `import { settle } from "./define.js";\n${name("./brand.js")}`], ["`qmkit-${demo.name}", "`${NAME}-${demo.name}", "all"]],
  "kit/saving.js": [['import { SPEEDS, form, part } from "./advanced.js";\n', `import { SPEEDS, form, part } from "./advanced.js";\n${name("./brand.js")}`], ["`qmkit-${demo.name}", "`${NAME}-${demo.name}", "all"]],
  "page.js": [
    // no lab here colours by a phase, so the menu needs no choice of a wheel for it
    ['import { turnTo } from "./kit/colour.js";\n', ""],
    ["  globalThis.labWheel = true; // the menu then has a choice of two wheels of phases\n" +
      "  addEventListener(\"physics-kits-wheel\", ({ detail }) => {\n" +
      "    turnTo(detail);\n" +
      "    view.theme = style(); // which draws every picture once more\n" +
      "  });\n", ""],
    ['import { movable, style } from "./apart.js";\n', `import { movable, style } from "./apart.js";\n${name("./kit/brand.js")}`], ["`qmkit-${name}`", "`${NAME}-${name}`", "all"], ['"qmkit-handled"', "`${NAME}-handled`", "all"], ['remembered("QMKit"', 'remembered("GRKit"'], ['keep("QMKit"', 'keep("GRKit"']], // both sites share one store
  "kit/switches.js": [
    ['import { turnTo, wheel } from "./colour.js";\n', ""],
    ['    row("Phase", [["usual", "Usual"], ["safe", "Colour-blind safe"]], wheel, (value) => (turnTo(value), wear())),\n', ""],
  ],
  "texcast.js": [
    // what a link that doesn't say a setting means, once a lab starts otherwise
    ["  const params = settle(demo, given);\n", "  const params = settle(demo, { ...demo.unsaid, ...given });\n"],
    ["// QMKit's demos as TeXCast components, qmkit-tunnelling and so on. In a slide:", "// The labs as TeXCast components, by the name of the kit and the lab. In a slide, as QMKit has it:"],
    ['import { demos } from "./all.js";\n', `import { demos } from "./all.js";\n${name("./kit/brand.js")}`], ["component(`qmkit-${", "component(`${NAME}-${"],
  ],
  "kit/share.js": [['const KIT = "QMKit";\n', 'const KIT = "GRKit";\n']],
  "embed.js": [
    // what a link that doesn't say a setting means, once a lab starts otherwise
    ["  const { options, parts, wrong } = read(demo, search);\n", "  const { options, parts, wrong } = read(demo, search);\n  options.params = { ...demo.unsaid, ...options.params }; // also where the address says nothing at all\n"],
    ['import { advanced } from "./kit/advanced.js";\n', `import { advanced } from "./kit/advanced.js";\n${name("./kit/brand.js")}`], ["`QMKit, ${demo.name}", "`${NAME}, ${demo.name}"]],
  // A picture that stands still may get finer: a frame says with `more` that its simulation can do better.
  "kit/mount.js": [
    ["  #rest = 0;\n  #held", "  #rest = 0;\n  #came = 0; // when the last frame did\n  #held"],
    ["    this.#busy = false;\n    if (failed)", "    this.#busy = false;\n    this.#came = performance.now();\n    if (failed)"],
    ["    for (const it of this.#shown) it.tick(seconds);\n", `    // A picture that has stood still for a moment, and says that it could be finer, is worked out once more.
    if (!this.playing && !this.pressed && !this.#held && !this.#busy && this.#goal === null && this.shown?.frame.more && performance.now() - this.#came > 150) {
      this.#goal = this.shown.t;
      this.#ask();
    }
    for (const it of this.#shown) it.tick(seconds);\n`],
    ['    if (this.#choice !== "auto") return null;\n', '    if (this.#choice !== "auto") return null;\n    if (this.main.picture.fits) return "fits";\n'],
    ["if (this.#busiest > 250 || ", "if (this.main.picture.fits || this.#busiest > 250 || "],
  ],
  // A picture whose stage says `fits` draws fewer pixels by itself while it moves and all of them once it stands still. So automatic leaves it on medium, or it would never be sharp again on a slow computer.
  "kit/graphics.js": [
    ["  const found = labs[`${kit}/${demo.name}`];\n", "  if (demo.pictures.stage.fits) return { quality: choice, known: { level: START } };\n  const found = labs[`${kit}/${demo.name}`];\n"],
    ["const WHY = {\n", "const WHY = {\n  fits: \"No graphics setting here: this lab draws fewer points by itself while it moves, and all of them once it stands still.\",\n"],
  ],
  // Another folder.
  "tools/look.mjs": [['"../demos/kit/', '"../kit/', "all"]],
  "tools/thumbs.mjs": [['"../demos/', '"../', "all"], ["demos/thumbs/", "labs/thumbs/", "all"], ["node tools/thumbs.mjs", "node labs/tools/thumbs.mjs", "all"],
    ['import { media } from "./media.mjs";\n', ""], ["media();\n", ""], // QMKit fetches the recordings it has first. Here they are not needed for a new one
    ['docs/demos.md, "Writing a lab"', "docs/labs.md"]],
};

const sum = (text) => createHash("sha256").update(text).digest("hex");
export function made(checkout) {
  const at = (path, encoding = "utf8") => execFileSync("git", ["-C", checkout, "show", `${COMMIT}:${path}`], { encoding, maxBuffer: 2 ** 26 });
  return [...RAW.map(([from, to]) => ({ from, to, text: at(from, "buffer"), changed: false })), ...FILES.map(([from, to]) => {
    let text = at(from);
    for (const [was, now, all] of CHANGES[to] ?? []) {
      const times = text.split(was).length - 1;
      if (!times || (times > 1 && !all)) throw new Error(`${from} has ${times} of ${JSON.stringify(was)}`);
      text = text.replaceAll(was, () => now);
    }
    return { from, to, text, changed: Object.hasOwn(CHANGES, to) };
  })];
}

if (process.argv[1] && resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  const [first, more] = process.argv.slice(2);
  const list = join(labs, "qmkit.json");
  const here = (to) => readFileSync(join(labs, to));
  let wrong = [];
  if (first === "--sums") {
    const { files } = JSON.parse(readFileSync(list, "utf8"));
    wrong = Object.entries(files).filter(([to, { sha256 }]) => sum(here(to)) !== sha256).map(([to]) => to);
  } else if (first) {
    const all = made(first);
    if (more === "--check") wrong = all.filter(({ to, text }) => !here(to).equals(Buffer.from(text))).map(({ to }) => to);
    else {
      for (const { to, text } of all) {
        mkdirSync(dirname(join(labs, to)), { recursive: true });
        writeFileSync(join(labs, to), text);
      }
      writeFileSync(list, `${JSON.stringify({
        source: "https://github.com/TonyXTYan/QMKit", commit: COMMIT, licence: "MIT",
        files: Object.fromEntries(all.map(({ from, to, text, changed }) => [to, { from, changed, sha256: sum(text) }])),
      }, null, 1)}\n`);
      console.log(`${all.length} files from QMKit ${COMMIT.slice(0, 7)}, ${all.filter((f) => f.changed).length} of them changed`);
    }
  } else throw new Error("usage: node labs/tools/from_qmkit.mjs CHECKOUT [--check], or --sums");
  if (wrong.length) {
    console.error(`not what labs/tools/from_qmkit.mjs gives: ${wrong.join(", ")}`);
    process.exit(1);
  }
}
