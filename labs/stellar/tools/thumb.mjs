// The picture of the lab's card on the front page, and its clip: the grazing encounter from above, gas temperature over column density, drawn by the
// processor with the lab's own projection. It needs ffmpeg with libx264 and libwebp, and takes a minute or two on four cores.
//     node labs/stellar/tools/thumb.mjs OUT          writes OUT/stellar.webp and OUT/stellar.mp4, which go to media/labs/ on the branch assets-only
import { spawn, spawnSync } from "node:child_process";
import { mkdtempSync, writeFileSync } from "node:fs";
import { cpus, tmpdir } from "node:os";
import { join } from "node:path";
import { fileURLToPath } from "node:url";
import { projectColumns, VIEWS } from "../hydro/optics.mjs";
import { replay } from "../tests/data.mjs";

const [W, H, FPS] = [720, 450, 30], SIDE = 360; // the gas is smooth, so half of the points are enough
const FRAMES = 6 * FPS, STILL = 112;
const STOPS = [[9, 14, 33], [41, 23, 88], [117, 43, 125], [231, 91, 91], [255, 213, 141], [255, 250, 219]], BACK = [7, 15, 28];
const colour = (v) => { const z = v * (STOPS.length - 1), j = Math.min(STOPS.length - 2, Math.floor(z)); return STOPS[j].map((c, k) => c + (z - j) * (STOPS[j + 1][k] - c)); };
const within = (x) => Math.max(0, Math.min(1, x));

const [out, dir, share, of] = process.argv.slice(2);
if (dir) {
  const r = await replay("offaxis"), m = r.meta;
  for (let i = +share; i < FRAMES; i += +of) {
    const { grid } = projectColumns(r.at(r.duration * (0.02 + 0.5 * i / FRAMES)), VIEWS.face, { side: SIDE, extent: 3.2, mass: m.particleMass, hscale: m.displaySmoothingScale });
    const h = SIDE * H / W, rgb = Buffer.alloc(3 * SIDE * h);
    for (let y = 0; y < h; y++) for (let x = 0; x < SIDE; x++) {
      const k = 4 * ((y + (SIDE - h) / 2 | 0) * SIDE + x), column = grid[k], heat = column ? Math.log10(grid[k + 1] / column) : -9;
      const v = colour(within((heat + 2.2) / 2.2)), mask = within((Math.log10(column || 1e-9) + 3) / 2.6);
      for (let c = 0; c < 3; c++) rgb[3 * (y * SIDE + x) + c] = BACK[c] + (v[c] - BACK[c]) * mask;
    }
    writeFileSync(join(dir, `${String(i).padStart(4, "0")}.ppm`), Buffer.concat([Buffer.from(`P6 ${SIDE} ${h} 255\n`), rgb]));
  }
} else {
  if (!out) throw new Error("usage: node labs/stellar/tools/thumb.mjs OUT");
  const to = mkdtempSync(join(tmpdir(), "stellar-thumb-")), n = cpus().length;
  await Promise.all(Array.from({ length: n }, (_, i) => new Promise((done, fail) => spawn(process.execPath, [fileURLToPath(import.meta.url), out, to, String(i), String(n)], { stdio: "inherit" })
    .on("close", (code) => (code ? fail(new Error(`a part stopped with ${code}`)) : done())))));
  const ffmpeg = (...args) => { if (spawnSync("ffmpeg", ["-y", "-v", "error", ...args], { stdio: "inherit" }).status) throw new Error("ffmpeg failed"); };
  // the end fades into the beginning, as in the other cards
  ffmpeg("-framerate", String(FPS), "-i", join(to, "%04d.ppm"), "-vf", `scale=${W}:${H}:flags=lanczos,split[a][b];[b]trim=end_frame=1,loop=${FPS / 2}:1:0,setpts=N/${FPS}/TB[c];[a][c]xfade=transition=fade:duration=0.5:offset=${FRAMES / FPS - 0.5},format=yuv420p`,
    "-c:v", "libx264", "-preset", "veryslow", "-crf", "27", "-movflags", "+faststart", "-an", join(out, "stellar.mp4"));
  ffmpeg("-i", join(to, `${String(STILL).padStart(4, "0")}.ppm`), "-vf", "scale=1024:640:flags=lanczos", "-c:v", "libwebp", "-quality", "88", join(out, "stellar.webp"));
}
