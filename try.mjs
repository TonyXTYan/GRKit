import { createServer } from "node:http";
import { createRequire } from "node:module";
import { join } from "node:path";
const { chromium } = createRequire(join(process.env.PLAYWRIGHT_AT, "x.js"))("playwright");
const server = createServer((q, a) => a.writeHead(200, { "content-type": "text/html" }).end("<!doctype html><title>x</title><body>"));
await new Promise((d) => server.listen(0, "127.0.0.1", d));
const url = `http://127.0.0.1:${server.address().port}/`;
const sets = {
  C: ["--enable-unsafe-webgpu", "--use-webgpu-adapter=swiftshader"],
  E: ["--enable-unsafe-webgpu", "--use-angle=vulkan", "--enable-features=Vulkan", "--disable-vulkan-surface", "--ignore-gpu-blocklist"],
  G: ["--enable-unsafe-webgpu", "--use-webgpu-adapter=swiftshader", "--disable-gpu-compositing"],
  H: ["--enable-unsafe-webgpu", "--use-webgpu-adapter=swiftshader", "--in-process-gpu"],
};
for (const [name, args] of Object.entries(sets)) for (const channel of ["shell", "headed"]) for (const way of ["canvas", "offscreen", "bitmap", "configure", "read"]) {
  try {
    const b = await chromium.launch(channel === 'headed' ? { headless: false, args } : { args });
    const p = await b.newPage();
    const said = [];
    p.on("console", (m) => said.push(m.text()));
    await p.goto(url);
    const r = await Promise.race([p.evaluate(async (way) => {
      const out = { gl: null };
      const g = document.createElement("canvas").getContext("webgl2");
      const e = g?.getExtension("WEBGL_debug_renderer_info");
      out.gl = g ? g.getParameter(e ? e.UNMASKED_RENDERER_WEBGL : g.RENDERER) : null;
      if (!navigator.gpu) return { ...out, no: "gpu" };
      const a = await navigator.gpu.requestAdapter({ powerPreference: "high-performance" });
      if (!a) return { ...out, no: "adapter" };
      out.info = [a.info.vendor, a.info.architecture, a.info.description, a.info.isFallbackAdapter].join("|");
      const d = await a.requestDevice();
      const from = performance.now();
      d.lost.then((l) => (out.lost = `${l.reason}: ${l.message} after ${Math.round(performance.now() - from)}`));
      const errors = (out.errors = []);
      d.addEventListener("uncapturederror", (x) => errors.push(x.error.message));
      const pause = (ms) => new Promise((f) => setTimeout(f, ms));
      await pause(500);
      out.before = out.lost ?? "alive";
      const t = Object.assign(document.createElement("canvas"), { width: 4, height: 4 }).getContext("2d", { willReadFrequently: true });
      const paint = (view) => {
        const enc = d.createCommandEncoder();
        enc.beginRenderPass({ colorAttachments: [{ view, loadOp: "clear", clearValue: [1, 0.5, 0, 1], storeOp: "store" }] }).end();
        d.queue.submit([enc.finish()]);
      };
      if (way === "read") {
        const tex = d.createTexture({ size: [64, 64], format: "rgba8unorm", usage: 16 | 1 });
        paint(tex.createView());
        const buf = d.createBuffer({ size: 256 * 64, usage: 8 | 1 });
        const enc = d.createCommandEncoder();
        enc.copyTextureToBuffer({ texture: tex }, { buffer: buf, bytesPerRow: 256 }, [64, 64]);
        d.queue.submit([enc.finish()]);
        await buf.mapAsync(1);
        out.pixel = [...new Uint8Array(buf.getMappedRange()).slice(0, 4)].join();
      } else {
        const c = way === "canvas" || way === "configure" ? Object.assign(document.createElement("canvas"), { width: 64, height: 64 }) : new OffscreenCanvas(64, 64);
        const x = c.getContext("webgpu");
        x.configure({ device: d, format: navigator.gpu.getPreferredCanvasFormat(), alphaMode: "opaque" });
        if (way !== "configure") {
          paint(x.getCurrentTexture().createView());
          t.drawImage(way === "bitmap" ? c.transferToImageBitmap() : c, 0, 0, 4, 4);
          out.pixel = [...t.getImageData(1, 1, 1, 1).data].join();
        }
      }
      await pause(800);
      return out;
    }, way), new Promise((f) => setTimeout(() => f("hung"), 20000))]);
    console.log("TRY", name, channel, way, JSON.stringify(r), JSON.stringify(said).slice(0, 500));
    await b.close();
  } catch (e) { console.log("TRY", name, channel, way, e.message.slice(0, 300)); }
}
process.exit(0);
