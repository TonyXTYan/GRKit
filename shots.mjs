import { createServer } from "node:http"; import { existsSync, mkdirSync, readFileSync, statSync } from "node:fs"; import { createRequire } from "node:module"; import { extname, join, resolve } from "node:path";
const [site, out] = process.argv.slice(2); mkdirSync(out, { recursive: true });
const { chromium, devices } = createRequire(join(resolve(process.env.PLAYWRIGHT_AT), "x.js"))("playwright");
const T = { ".html": "text/html", ".js": "text/javascript", ".mjs": "text/javascript", ".json": "application/json", ".css": "text/css", ".svg": "image/svg+xml", ".wasm": "application/wasm", ".webp": "image/webp", ".jpg": "image/jpeg", ".mp4": "video/mp4" };
const s = createServer((q, a) => { let p = decodeURIComponent(new URL(q.url, "http://x").pathname), f = p.startsWith("/GRKit/") ? join(site, p.slice(7)) : ""; if (f && existsSync(f) && statSync(f).isDirectory()) f = join(f, "index.html"); if (!f || !existsSync(f)) return a.writeHead(404).end(); a.writeHead(200, { "content-type": T[extname(f)] ?? "application/octet-stream" }).end(readFileSync(f)); });
await new Promise((d) => s.listen(0, "127.0.0.1", d)); const base = `http://127.0.0.1:${s.address().port}/GRKit/`;
const b = await chromium.launch(); const D = { viewport: { width: 1280, height: 800 } }, P = { ...devices["iPhone 13"], defaultBrowserType: undefined };
const N = { viewport: { width: 390, height: 844 } };
const L = { viewport: { width: 844, height: 390 } }, M = "lab/stellar/merger/";
for (const [name, path, o, full, bottom] of [["m-desk", M + "?look=academic", { ...D, colorScheme: "light" }], ["m-desk-physics", M, { ...D, colorScheme: "dark" }], ["m-phone", M, { ...P, colorScheme: "dark" }], ["m-phone-academic", M + "?look=academic", { ...P, colorScheme: "light" }], ["m-flat", M, { ...P, ...L, colorScheme: "dark" }]]) {
  const p = await b.newPage(o); await p.goto(base + path, { waitUntil: "load" });
  if (path.startsWith("lab/stellar/") && !path.includes("merger")) await p.waitForFunction(() => document.getElementById("stage").getAttribute("aria-busy") === "false").catch(() => {});
  await p.waitForTimeout(3500); if (bottom) { await p.evaluate(() => scrollTo(0, 1e6)); await p.waitForTimeout(1500); }
  await p.evaluate(() => { const f = document.getElementById("fail"); if (f) f.hidden = true; const a = document.getElementById("inspector"); a.hidden = false; a.querySelectorAll("details").forEach((d) => (d.open = true)); });
  console.log("SIZES", name, JSON.stringify(await p.evaluate(() => ({ coarse: matchMedia("(pointer: coarse)").matches, wide: [document.documentElement.scrollWidth, innerWidth], look: document.documentElement.dataset.look, ...Object.fromEntries([".choice button", ".chip", ".pick select", ".slide input[type=range]", "#play", ".stay", ".beside", ".elsewhere", "#engine button", "main select", "#pause", "#time", "#angle", "#markers button", "#shift", "#inspector", "#controls", "#inspector .grid select"].map((q) => { const r = document.querySelector(q)?.getBoundingClientRect(); return [q, r && [r.x, r.y, r.width, r.height].map(Math.round)]; })) }))));
  await p.screenshot({ path: join(out, `${name}.png`), fullPage: Boolean(full) }); await p.close(); }
await b.close(); s.close();
