// Writes every lab, with GRKit in it, as one plain script: for a TeXCast deck, or any page that cannot load modules. tools/build_site.sh puts it on the site as lab/grkit-labs.js.
//
//     node labs/tools/slides.mjs TO.js        needs labs/grkit.wasm from labs/tools/build_wasm.sh

import { readFileSync, readdirSync, writeFileSync } from "node:fs";
import { resolve } from "node:path";
import { fileURLToPath } from "node:url";
import { LATER, OPEN, THREAD, script } from "./script.mjs";

const root = fileURLToPath(new URL("../..", import.meta.url));
const read = (path) => readFileSync(resolve(root, path), "utf8");
/** `text` with `now` in place of `was`, which has to be there once. */
const put = (path, was, now) => {
  const parts = read(path).split(was);
  if (parts.length !== 2) throw new Error(`${path} has ${parts.length - 1} of ${was}`);
  return [path, parts.join(now)];
};
/** In one script nothing can be waited for, so GRKit's module is in it as text and opened at once, and no lab asks for it. */
const inside = () => {
  const bytes = readFileSync(resolve(root, "labs/grkit.wasm")).toString("base64");
  const asking = ["labs", "labs/parts"].flatMap((at) => readdirSync(resolve(root, at)).filter((file) => file.endsWith(".js")).map((file) => `${at}/${file}`)).filter((file) => read(file).includes("\nawait gr.load();\n"));
  return Object.fromEntries([
    ...asking.map((file) => put(file, "\nawait gr.load();\n", "\n")),
    put("labs/kit/gr.js", /export const load = \(\) => [^]*?\n\}\)\(\)\);\n/, `export const load = async () => {};
const known = new Map([..."ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"].map((it, i) => [it.charCodeAt(0), i])); // where TeXCast draws for a PDF there is no atob
const opened = (text) => {
  const out = new Uint8Array((text.length * 3) / 4 - (text.endsWith("==") ? 2 : text.endsWith("=") ? 1 : 0));
  for (let i = 0, k = 0; i < text.length; i += 4) {
    const all = [0, 1, 2, 3].reduce((sum, j) => sum * 64 + (known.get(text.charCodeAt(i + j)) ?? 0), 0);
    for (const by of [65536, 256, 1]) if (k < out.length) out[k++] = Math.floor(all / by) % 256;
  }
  return out;
};
x = new WebAssembly.Instance(new WebAssembly.Module(opened("${bytes}")), {}).exports;
if (x.gr_abi() !== ABI) throw new Error("GRKit's module and its labs are not of one version");
`),
  ]);
};
export const made = () => script("labs/slides.js", "GRKitLabs", "GRKit's labs as one plain script: window.GRKitLabs, and TeXCast components on a TeXCast deck.", {
  root, by: "labs/tools/slides.mjs", licence: read("LICENSE"), also: ["labs/kit/worker.js"],
  swap: { "labs/kit/thread.js": THREAD, "labs/kit/later.js": LATER, "labs/open.js": OPEN, ...inside() },
});

if (process.argv[1] && resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  if (!process.argv[2]) throw new Error("usage: node labs/tools/slides.mjs TO.js");
  writeFileSync(resolve(process.argv[2]), made());
}
