import { createServer } from "node:http";
import { createRequire } from "node:module";
import { join } from "node:path";
const { chromium } = createRequire(join(process.env.PLAYWRIGHT_AT, "x.js"))("playwright");
const server = createServer((q, a) => a.writeHead(200, { "content-type": "text/html" }).end("<!doctype html><title>x</title><body>"));
await new Promise((d) => server.listen(0, "127.0.0.1", d));
const url = `http://127.0.0.1:${server.address().port}/`;
const sets = {
  A: ["--enable-unsafe-webgpu", "--use-webgpu-adapter=swiftshader", "--enable-features=Vulkan", "--use-vulkan=swiftshader", "--ignore-gpu-blocklist"],
  B: ["--enable-unsafe-webgpu", "--use-webgpu-adapter=swiftshader", "--enable-features=Vulkan"],
  C: ["--enable-unsafe-webgpu", "--use-webgpu-adapter=swiftshader"],
  D: ["--enable-unsafe-webgpu", "--use-webgpu-adapter=swiftshader", "--use-angle=swiftshader", "--enable-unsafe-swiftshader"],
  E: ["--enable-unsafe-webgpu", "--use-angle=vulkan", "--enable-features=Vulkan", "--disable-vulkan-surface", "--ignore-gpu-blocklist"],
  F: ["--enable-unsafe-webgpu", "--enable-features=Vulkan,VulkanFromANGLE,DefaultANGLEVulkan", "--ignore-gpu-blocklist"],
};
for (const [name, args] of Object.entries(sets)) for (const channel of ["chromium", undefined]) {
  try {
    const b = await chromium.launch({ channel, args });
    const p = await b.newPage();
    const said = [];
    p.on("console", (m) => said.push(m.text()));
    await p.goto(url);
    const r = await Promise.race([p.evaluate(async () => {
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
      const c = Object.assign(document.createElement("canvas"), { width: 64, height: 64 });
      const x = c.getContext("webgpu");
      x.configure({ device: d, format: navigator.gpu.getPreferredCanvasFormat(), alphaMode: "opaque" });
      const enc = d.createCommandEncoder();
      const pass = enc.beginRenderPass({ colorAttachments: [{ view: x.getCurrentTexture().createView(), loadOp: "clear", clearValue: [1, 0.5, 0, 1], storeOp: "store" }] });
      pass.end();
      d.queue.submit([enc.finish()]);
      const t = Object.assign(document.createElement("canvas"), { width: 4, height: 4 }).getContext("2d", { willReadFrequently: true });
      t.drawImage(c, 0, 0, 4, 4);
      out.pixel = [...t.getImageData(1, 1, 1, 1).data].join();
      await pause(800);
      return out;
    }), new Promise((f) => setTimeout(() => f("hung"), 20000))]);
    console.log("TRY", name, channel ?? "shell", JSON.stringify(r), JSON.stringify(said).slice(0, 500));
    await b.close();
  } catch (e) { console.log("TRY", name, channel ?? "shell", e.message.slice(0, 300)); }
}
process.exit(0);
