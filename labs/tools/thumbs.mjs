// Records the moving thumbnails of the demos' grid: labs/thumbs/<name>.mp4, and <name>.webp, a still of it that shows until it plays.
// They are recorded ahead so that the grid runs no simulation at all. Run it for a new demo, or when a demo's look changes, and put
// what it writes on the branch assets-only: docs/demos.md, "Writing a lab".
//
//     npm install --prefix /tmp/thumbs @resvg/resvg-js @expo-google-fonts/inter @expo-google-fonts/stix-two-text
//     node labs/tools/thumbs.mjs --with /tmp/thumbs hydrogen bell      or --missing for those that have none
//
// It also needs ffmpeg with libx264 and libwebp. A flat picture takes half a minute and one in 3D ten, so let a
// few run at once. Neither is needed for anything else here: a demo without a thumbnail gets a still in the grid.
//
// A demo can say what its thumbnail shows, as `thumb`, all of it optional:
//   from, to       times in the demo's own unit, or (params, end) => time. From 0 to twice its still if left out
//   log            true to spread the times evenly in their logarithm, for counts
//   params         settings that differ from the demo's own
//   seconds        how long it lasts, 5 if left out; `hold`, seconds more to stay on the last picture
//   fade           seconds over which the end turns into the beginning, 0.7 if left out, and 0 where the end is the beginning
//   width          how many points wide it is laid out, 400 if left out. More makes words and lines smaller
//
// One that shows more than a stretch of the demo has a file of its own, tools/thumbs/<name>.mjs, whose default export is { scenes, still, over, fade }. A scene has its `seconds` and `width`, and
// either `params`, `from` and `to` as above or `draw(c, t, { w, h, theme })`, a picture of its own. Each turns into the next over `over` seconds, and `still` is [scene, second].

import { spawn } from "node:child_process";
import { existsSync, globSync, mkdirSync, statSync } from "node:fs";
import { createRequire } from "node:module";
import { dirname, join, resolve } from "node:path";
import { fileURLToPath } from "node:url";
import { demos, find } from "../all.js";
import { Recorder, themes } from "../kit/draw.js";
import { draw } from "../kit/pictures.js";
import { Run } from "../kit/run.js";
import { stillTime } from "../kit/still.js";
import { media } from "./media.mjs";

const FPS = 60;
const [WIDTH, HEIGHT] = [1024, 640]; // pixels: two for each point of a card, as on most screens now
const out = join(dirname(fileURLToPath(import.meta.url)), "../thumbs");

const args = process.argv.slice(2);
const at = args.indexOf("--with");
if (at < 0 || !args[at + 1]) throw new Error("say where the packages are: --with /tmp/thumbs (see the top of this file)");
const packages = join(resolve(args.splice(at, 2)[1]), "node_modules");
const { Resvg } = createRequire(join(packages, "x.js"))("@resvg/resvg-js");
const font = {
  loadSystemFonts: true, defaultFontFamily: "Inter", sansSerifFamily: "Inter", serifFamily: "STIX Two Text",
  fontFiles: globSync(join(packages, "@expo-google-fonts/*/400Regular*/*.ttf")),
};

/** Something to hand pictures to, one after the other, that ffmpeg turns into a file. */
function encoder(file, ...options) {
  const it = spawn("ffmpeg", ["-y", "-v", "error", "-f", "rawvideo", "-pix_fmt", "rgba", "-s", `${WIDTH}x${HEIGHT}`, "-r", String(FPS), "-i", "-", ...options, file],
    { stdio: ["pipe", "inherit", "inherit"] });
  const closed = new Promise((done, fail) => {
    it.on("error", fail);
    it.on("close", (code) => (code ? fail(new Error(`ffmpeg stopped with ${code}`)) : done()));
  });
  return {
    add: (picture) => new Promise((done) => (it.stdin.write(picture) ? done() : it.stdin.once("drain", done))),
    end: () => (it.stdin.end(), closed),
  };
}
// H.264, which every browser plays, with few reference pictures, as the decoders of phones like it. The colours are marked as sRGB, so that they are those of the still.
const MOVING = ["-vf", "scale=out_color_matrix=bt709:out_range=tv,format=yuv420p", "-c:v", "libx264", "-preset", "slower", "-crf", "21", "-refs", "4",
  "-colorspace", "bt709", "-color_primaries", "bt709", "-color_trc", "iec61966-2-1", "-color_range", "tv", "-movflags", "+faststart"];
const STILL = ["-frames:v", "1", "-pix_fmt", "yuv420p", "-c:v", "libwebp", "-quality", "80", "-compression_level", "6"];
const mix = (a, b, s) => Buffer.from(a.map((v, i) => Math.round(v + (b[i] - v) * s)));

async function record(demo) {
  const { params, from = 0, to, log = false, seconds = 5, hold = 0, fade = 0.7, width = 400 } = demo.thumb;
  const run = new Run(demo, params, { seed: 1 });
  const value = (v) => (typeof v === "function" ? v(run.params, run.end) : v);
  const best = Math.min(stillTime(demo, run.params), run.end);
  const [start, end] = [value(from), Math.min(value(to) ?? 2 * best, run.end)];
  const n = Math.round(seconds * FPS);
  const time = (s) => (log ? start * (end / start) ** s : start + (end - start) * s);
  const picture = () => {
    const svg = draw(demo, run, { width, height: (width * HEIGHT) / WIDTH, theme: themes.dark });
    return Buffer.from(new Resvg(svg, { fitTo: { mode: "width", value: WIDTH }, font }).render().pixels);
  };
  const faded = Math.round(fade * FPS);
  const nearest = log ? Math.log(best / start) / Math.log(end / start) : (best - start) / (end - start);
  const typical = Math.round(Math.min(Math.max(nearest, 0), 1) * (n - 1));
  mkdirSync(out, { recursive: true });
  const film = encoder(join(out, `${demo.name}.mp4`), ...MOVING);
  let [first, last] = [];
  // Where the end turns into the beginning it needs a few frames more than it shows. Where it is the beginning, one fewer.
  for (let i = 0; i < n; i++) {
    run.seek(time(fade ? i / (n - 1) : i / n));
    last = picture();
    first ??= last;
    await film.add(last);
    if (i === typical) {
      const still = encoder(join(out, `${demo.name}.webp`), ...STILL);
      await still.add(last);
      await still.end();
    }
  }
  for (let i = 0; i < Math.round(hold * FPS); i++) await film.add(last);
  for (let i = 1; i <= faded; i++) await film.add(mix(last, first, i / (faded + 1)));
  await film.end();
  console.log(`${demo.name}: ${Math.round(statSync(join(out, `${demo.name}.mp4`)).size / 1024)} KB`);
}

/** The pictures of a thumbnail out of scenes. */
async function play(demo, { scenes, still: [which, when], over = 0.25, fade = 0.5 }) {
  mkdirSync(out, { recursive: true });
  const film = encoder(join(out, `${demo.name}.mp4`), ...MOVING);
  const turns = Math.round(over * FPS);
  let [first, last] = [];
  for (const [k, { seconds, width = 400, params, from = 0, to, draw: paint }] of scenes.entries()) {
    const size = { w: width, h: (width * HEIGHT) / WIDTH };
    const run = paint ? null : new Run(demo, params, { seed: 1 });
    const n = Math.round(seconds * FPS);
    const before = last;
    for (let i = 0; i < n; i++) {
      let svg;
      if (paint) {
        const c = new Recorder(`${demo.name}-`);
        paint(c, i / FPS, { ...size, theme: themes.dark });
        svg = c.svg(size.w, size.h, { paper: themes.dark.paper });
      } else {
        run.seek(from + ((to - from) * i) / n);
        svg = draw(demo, run, { width: size.w, height: size.h, theme: themes.dark });
      }
      last = Buffer.from(new Resvg(svg, { fitTo: { mode: "width", value: WIDTH }, font }).render().pixels);
      if (k === which && i === Math.round(when * FPS)) {
        const still = encoder(join(out, `${demo.name}.webp`), ...STILL);
        await still.add(last);
        await still.end();
      }
      first ??= last;
      await film.add(before && i < turns ? mix(before, last, (i + 1) / (turns + 1)) : last);
    }
  }
  const faded = Math.round(fade * FPS);
  for (let i = 1; i <= faded; i++) await film.add(mix(last, first, i / (faded + 1)));
  await film.end();
  console.log(`${demo.name}: ${Math.round(statSync(join(out, `${demo.name}.mp4`)).size / 1024)} KB`);
}

media();
const wanted = args.includes("--missing") ? demos.filter((d) => !existsSync(join(out, `${d.name}.mp4`))) : args.map((name) => {
  const demo = find(name);
  if (!demo) throw new RangeError(`no lab called "${name}"`);
  return demo;
});
for (const demo of wanted) {
  const own = new URL(`./thumbs/${demo.name}.mjs`, import.meta.url);
  if (existsSync(own)) await play(demo, (await import(own)).default);
  else await record(demo);
}
