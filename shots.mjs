import { createServer } from "node:http"; import { existsSync, mkdirSync, readFileSync, statSync } from "node:fs"; import { createRequire } from "node:module"; import { extname, join, resolve } from "node:path";
const [site, out] = process.argv.slice(2); mkdirSync(out, { recursive: true });
const { chromium, devices } = createRequire(join(resolve(process.env.PLAYWRIGHT_AT), "x.js"))("playwright");
const T = { ".html": "text/html", ".js": "text/javascript", ".mjs": "text/javascript", ".json": "application/json", ".css": "text/css", ".svg": "image/svg+xml", ".wasm": "application/wasm", ".webp": "image/webp", ".jpg": "image/jpeg", ".mp4": "video/mp4" };
const s = createServer((q, a) => { let p = decodeURIComponent(new URL(q.url, "http://x").pathname), f = p.startsWith("/GRKit/") ? join(site, p.slice(7)) : ""; if (f && existsSync(f) && statSync(f).isDirectory()) f = join(f, "index.html"); if (!f || !existsSync(f)) return a.writeHead(404).end(); a.writeHead(200, { "content-type": T[extname(f)] ?? "application/octet-stream" }).end(readFileSync(f)); });
await new Promise((d) => s.listen(0, "127.0.0.1", d)); const base = `http://127.0.0.1:${s.address().port}/GRKit/`;
const b = await chromium.launch(); const D = { viewport: { width: 1280, height: 800 } }, P = { ...devices["iPhone 13"], defaultBrowserType: undefined };
for (const [name, path, o, full, bottom] of [["front", "#labs", { ...D, colorScheme: "dark" }], ["lab-dark", "lab/stellar/?scenario=offaxis&t=0.36", { ...D, colorScheme: "dark" }], ["lab-light", "lab/stellar/?scenario=unequal&right=origin&t=0.4", { ...D, colorScheme: "light" }], ["lab-late", "lab/stellar/?scenario=offaxis&right=photosphere&t=1", { ...D, colorScheme: "dark" }],
  ["below", "lab/stellar/", { ...D, colorScheme: "dark" }, false, true], ["academic", "lab/stellar/?look=academic&model=gr", { ...D, colorScheme: "light" }], ["phone", "lab/stellar/", { ...P, colorScheme: "dark" }], ["merger", "lab/stellar/merger/", { ...D, colorScheme: "dark" }], ["merger-lab-below", "lab/merger/", { ...D, colorScheme: "dark" }, false, true]]) {
  const p = await b.newPage(o); await p.goto(base + path, { waitUntil: "load" });
  if (path.startsWith("lab/stellar/") && !path.includes("merger")) await p.waitForFunction(() => document.getElementById("stage").getAttribute("aria-busy") === "false").catch(() => {});
  await p.waitForTimeout(3500); if (bottom) { await p.evaluate(() => scrollTo(0, 1e6)); await p.waitForTimeout(1500); }
  await p.screenshot({ path: join(out, `${name}.png`) }); await p.close(); }
await b.close(); s.close();
