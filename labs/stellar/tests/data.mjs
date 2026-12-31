// Where the saved runs are: on the branch assets-only, at the commit that assets-only.lock names, in media/stellar/. The site has them at /media/stellar/.
// STELLAR_DATA is a folder that has them already, media/stellar of a built site say. Without it they are taken from this clone, or fetched, once for each commit.
//     node labs/stellar/tests/data.mjs          prints the folder
import { execFileSync } from "node:child_process";
import { existsSync, mkdtempSync, readFileSync, renameSync } from "node:fs";
import { tmpdir } from "node:os";
import { join, resolve } from "node:path";
import { fileURLToPath } from "node:url";
import { loadReplay } from "../hydro/replay.mjs";

const root = fileURLToPath(new URL("../../..", import.meta.url));
function taken() {
  const commit = readFileSync(join(root, "assets-only.lock"), "utf8").trim();
  if (!/^[0-9a-f]{40}$/.test(commit)) throw new Error("assets-only.lock has no commit");
  const to = join(tmpdir(), `grkit-stellar-${commit}`);
  if (existsSync(to)) return join(to, "media/stellar");
  const git = (...args) => execFileSync("git", ["-C", root, ...args], { maxBuffer: 2 ** 28, stdio: ["ignore", "pipe", "ignore"] });
  try { git("cat-file", "-e", `${commit}^{commit}`); } catch { git("fetch", "-q", "--depth", "1", "origin", commit); }
  const half = mkdtempSync(join(tmpdir(), "grkit-stellar-"));
  execFileSync("tar", ["-x", "-C", half], { input: git("archive", commit, "media/stellar"), maxBuffer: 2 ** 28 });
  try { renameSync(half, to); } catch (e) { if (!existsSync(to)) throw e; } // another test was faster
  return join(to, "media/stellar");
}
export const data = process.env.STELLAR_DATA ? resolve(process.env.STELLAR_DATA) : taken();
const bytes = (path) => { const b = readFileSync(path); return b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength); };
export const replay = (key) => loadReplay({ fetchJSON: async (name) => JSON.parse(readFileSync(join(data, key, name), "utf8")), fetchBytes: async (name) => bytes(join(data, key, name)) });

if (process.argv[1] && resolve(process.argv[1]) === fileURLToPath(import.meta.url)) console.log(data);
