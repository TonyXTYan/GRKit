// Records the film of a real gravitational wave that crosses the Earth, GW170814, with the pictures of the lab "message" (labs/parts/earth-view.js) and the numbers of GRKit:
//
//     npm install --prefix /tmp/thumbs @resvg/resvg-js @expo-google-fonts/inter @expo-google-fonts/stix-two-text
//     labs/tools/build_wasm.sh && node labs/tools/earth_film.mjs --with /tmp/thumbs OUT.mp4
//
// It needs ffmpeg with libx264. `--part K/N` renders every frame of the K-th of N equal stretches into OUT.mp4 by itself, so that a few can run at once, and `--still SECONDS OUT.png` one picture.
// The film goes on the branch `assets-only`, never on one with code (site/README.md).

import { spawn } from "node:child_process";
import { globSync, writeFileSync } from "node:fs";
import { createRequire } from "node:module";
import { join, resolve } from "node:path";
import { Recorder, SANS, SERIF, polyline, themes } from "../kit/draw.js";
import * as gr from "../kit/gr.js";
import { DEGREE, camera, direction, drawDetectors, drawGlobe, drawMark, drawPieces, drawRing, drawSky, inner } from "../parts/earth-view.js";
import { GW170814 } from "../parts/events.js";

const args = process.argv.slice(2);
await gr.load();
const [W, H, FPS] = [1920, 1080, 30];
const theme = themes.dark;
const [ink, soft, edge] = [theme.ink, theme.soft, "#000000"];
const hues = { 0: "#ff8f8f", 1: "#8fe3a8", 2: "#c9a7ff" }; // Hanford, Livingston, Virgo
const NAMES = { 0: "Hanford", 1: "Livingston", 2: "Virgo" };
const WHICH = [1, 0, 2]; // in the order in which they heard it

// --- the wave -----------------------------------------------------------------------------------------------------------------------
const wave = gr.mergerWave(GW170814.wave);
const ears = Object.fromEntries(WHICH.map((k) => [k, gr.hear(k, { worse: GW170814.worse[k], seed: 4 })]));
WHICH.forEach((k) => gr.hear(k, { worse: GW170814.worse[k] })); // without noise, for the place: the noise of that day is not known here
const sky = gr.whence([0, 1, 2], 128);
const pair = Object.fromEntries(sky.rings.map((r, i) => [["01", "02", "12"][i], r]));
const true_ = direction(GW170814.wave.longitude, GW170814.wave.latitude);
const mirror = sky.crossings.reduce((a, b) => (inner(a, true_) < inner(b, true_) ? a : b));
const RADIUS = 6371.0088; // km
const GROUND = 0.075; // of the radius: how far the ground is drawn to move at the peak
const larger = (2 * GROUND) / wave.peak;
const arms = (2 * 0.32) / wave.peak;
if (args.includes("--numbers")) {
  args.splice(args.indexOf("--numbers"), 1);
  console.log({ peak: wave.peak, larger, arms, metres: 0.5 * wave.peak * RADIUS * 1e3, most: sky.most, half: sky.half });
  for (const k of WHICH) console.log(NAMES[k], "ms after Livingston", 1e3 * (wave.detectors[1].early - wave.detectors[k].early), "ratio", ears[k].ratio, "sigma ms", 1e3 * ears[k].sigma);
}

// --- the script: time of the film in seconds --------------------------------------------------------------------------------------------
const smooth = (a, b, s) => { const u = Math.min(Math.max((s - a) / (b - a), 0), 1); return u * u * (3 - 2 * u); };
const shown = (s, from, to, fade = 0.6) => smooth(from, from + fade, s) * (1 - smooth(to - fade, to, s));
const between = (a, b, u) => a + (b - a) * u;
export const LONG = 57;
const RUN = [4.5, 22.5]; // the wave goes by
const TIMES = [-0.078, 0.026]; // seconds of the wave in that stretch
const AGAIN = [24.5, 34.5]; // the usual picture beside it
const SHORT = [-0.047, 0.013];
const PLACE = 36; // from here on where it came from
const END = 52;
/** The time of the wave. */
function time(s) {
  if (s < 23.6) return between(...TIMES, Math.min(Math.max((s - RUN[0]) / (RUN[1] - RUN[0]), 0), 1));
  if (s < 35.2) return between(...SHORT, Math.min(Math.max((s - AGAIN[0]) / (AGAIN[1] - AGAIN[0]), 0), 1));
  return 0.05;
}
const slower = (from, to) => 10 * Math.round((0.1 * (to[1] - to[0])) / (from[1] - from[0]));

function words(c, text, x, y, { size = 34, alpha = 1, align = "left", colour = ink, face = SERIF, weight = "" } = {}) {
  if (alpha <= 0.003) return;
  c.globalAlpha = alpha;
  c.fillStyle = colour;
  c.font = `${weight} ${size}px ${face}`.trim();
  c.textAlign = align;
  c.textBaseline = "alphabetic";
  text.split("\n").forEach((line, i) => c.fillText(line, x, y + i * size * 1.32));
  c.globalAlpha = 1;
}

/** The three recordings, the time running to the right, on the right of the picture. */
function traces(c, s, t, alpha) {
  if (alpha <= 0) return;
  const box = { left: 1290, right: 1860, top: 250, each: 178 };
  const [from, to] = [-0.075, 0.04];
  const X = (v) => box.left + ((v - from) / (to - from)) * (box.right - box.left);
  c.globalAlpha = alpha;
  WHICH.forEach((k, i) => {
    const e = ears[k];
    const middle = box.top + (i + 0.5) * box.each;
    let most = 0;
    for (const v of e.all) most = Math.max(most, Math.abs(v));
    const line = (list, till) => {
      const out = [];
      for (let j = 0; j < e.n; j++) {
        const v = e.from + j * e.step;
        if (v < from || v > till) continue;
        out.push([X(v), middle - (0.42 * box.each * list[j]) / Math.max(most, 1)]);
      }
      return out;
    };
    polyline(c, [[box.left, middle], [box.right, middle]], theme.line, 1);
    const [noisy, clean] = [line(e.all, t), line(e.signal, t)];
    if (noisy.length > 1) polyline(c, noisy, theme.rule, 1.5);
    if (clean.length > 1) polyline(c, clean, hues[k], 3);
    c.fillStyle = hues[k];
    c.font = `600 24px ${SANS}`;
    c.textAlign = "left";
    c.fillText(NAMES[k], box.left, middle - 0.36 * box.each);
    // the moment at which the peak came by, and the gap to the first
    const at = -wave.detectors[k].early;
    if (t > at) {
      const first = -wave.detectors[1].early;
      polyline(c, [[X(at), middle - 0.3 * box.each], [X(at), middle + 0.44 * box.each]], hues[k], 2, [5, 5]);
      c.textAlign = "right";
      c.font = `22px ${SANS}`;
      c.fillStyle = ink;
      c.fillText(k === 1 ? "first" : `${(1e3 * (at - first)).toFixed(0)} ms later`, box.right, middle - 0.36 * box.each);
    }
  });
  polyline(c, [[X(t), box.top + 6], [X(t), box.top + 3 * box.each - 6]], theme.strong, 1.5);
  c.fillStyle = soft;
  c.font = `20px ${SANS}`;
  c.textAlign = "left";
  c.fillText("Signal (colour) in noise (grey), as each would record it", box.left, box.top + 3 * box.each + 26);
  c.globalAlpha = 1;
}
/** What the two colours mean. The wave comes from below and its first axis lies across the picture, so its second points at the eye. */
function legend(c, x, y, alpha) {
  if (alpha <= 0) return;
  [["#54b2eb", "stretched sideways, squeezed in depth", 30], ["#f09654", "squeezed sideways, stretched in depth", 13]].forEach(([hue, text, far], i) => {
    const [mx, my] = [x + i * 520, y];
    c.globalAlpha = alpha;
    polyline(c, [[mx - far, my], [mx + far, my]], hue, 5);
    for (const side of [-1, 1]) polyline(c, [[mx + side * (far - 8), my - 7], [mx + side * far, my], [mx + side * (far - 8), my + 7]], hue, 4);
    words(c, text, mx + 44, my + 7, { size: 21, face: SANS, alpha, colour: theme.text });
  });
}

function picture(c, s) {
  c.fillStyle = "#000000";
  c.fillRect(0, 0, W, H);
  const t = time(s);
  const two = smooth(23.4, 24.4, s) * (1 - smooth(34.8, 35.8, s));
  const out = smooth(PLACE - 0.4, PLACE + 1.6, s);
  const dim = shown(s, 0.3, 23.6, 0.8);
  // --- one Earth, or the wave's own of two
  const globe = (yaw, pitch, at, size, box, ground, tint, alpha, labels) => {
    if (alpha <= 0.003) return;
    const cam = camera({ yaw, pitch, at, size });
    c.globalAlpha = alpha;
    drawGlobe(c, cam, { box, t, ground, larger, tint, space: tint, rim: 190 });
    c.globalAlpha = 1;
    if (labels > 0) drawDetectors(c, cam, wave, { t, which: WHICH, ground, larger, arms, hues, ink, edge, text: 24, alpha: alpha * labels });
  };
  const home = [-58 * DEGREE, 40 * DEGREE];
  if (s < 23.9) {
    globe(...home, [640, 540], 400, [-190, -190, 1560, H + 380], "ripples", smooth(3.6, 4.6, s), dim, smooth(1.6, 2.4, s));
    legend(c, 120, 1040, shown(s, 8, 22.8));
    traces(c, s, t, shown(s, 3.4, 23.2));
    words(c, "A gravitational wave crosses the Earth", 1290, 110, { size: 35, alpha: shown(s, 0.6, 23.2) });
    words(c, "GW170814: two black holes merged, about\n1.8 billion light-years away. 14 August 2017, 10:30:43 UTC", 1290, 152, { size: 21, face: SANS, colour: soft, alpha: shown(s, 1.2, 23.2) });
    const y = 940;
    words(c, `Slowed down about ${slower(TIMES, RUN)} times.`, 1290, y, { size: 27, alpha: shown(s, 4.6, 9.4) });
    words(c, "It needs 42.5 ms from one side to the other,\nat the speed of light.", 1290, y, { size: 27, alpha: shown(s, 9.6, 14) });
    words(c, "The crests crowd together as the holes spiral in:\n1,500 km from one to the next at the peak.", 1290, y, { size: 27, alpha: shown(s, 14.2, 18.4) });
    words(c, "So the detectors feel it at different moments.", 1290, y, { size: 27, alpha: shown(s, 18.6, 23.2) });
  }
  if (two > 0 && s > 23.4) {
    globe(...home, [500, 560], 330, [20, 110, 960, 900], "usual", 0.0001, two, 0);
    globe(...home, [1420, 560], 330, [940, 110, 960, 900], "ripples", 1, two, 1);
    words(c, "The usual picture", 500, 90, { size: 38, align: "center", alpha: two });
    words(c, "What this wave does", 1420, 90, { size: 38, align: "center", alpha: two });
    words(c, "The whole planet squeezed at once, like jelly.\nTrue only for waves much longer than the Earth.", 500, 960, { size: 25, align: "center", alpha: two, face: SANS, colour: soft });
    words(c, "Stretch and squeeze cancel on the way down.\nOnly a belt across the wave still moves.", 1420, 960, { size: 25, align: "center", alpha: two, face: SANS, colour: soft });
  }
  if (out > 0) {
    // the eye goes round so that both crossings come into view
    const turn = smooth(PLACE + 8.5, PLACE + 12.5, s);
    const yaw = between(home[0], -20 * DEGREE, turn);
    const pitch = between(home[1], -28 * DEGREE, turn);
    const size = between(400, 215, smooth(PLACE - 0.2, PLACE + 1.6, s));
    const alpha = out * (1 - smooth(END - 0.6, END + 0.2, s));
    const at = [640, 540];
    const R = 2.15;
    const cam = camera({ yaw, pitch, at, size });
    c.globalAlpha = alpha;
    drawGlobe(c, cam, { box: [0, 0, 1280, H], t, ground: "still", larger, tint: 0, space: 0, fine: 1 });
    c.globalAlpha = 1;
    drawDetectors(c, cam, wave, { t, which: WHICH, ground: "still", larger, arms, hues, ink, edge, text: 21, alpha });
    drawSky(c, cam, R, theme.rule, alpha);
    const ring = (key, hue, from) => drawRing(c, cam, R, pair[key], { hue, shown: smooth(from, from + 1.6, s), alpha: alpha * (1 - 0.72 * smooth(PLACE + 10.6, PLACE + 11.6, s)) });
    ring("01", "#67c5ed", PLACE + 1.6);
    ring("12", "#ed9c65", PLACE + 5);
    ring("02", "#71d9a1", PLACE + 5.6);
    const cross = smooth(PLACE + 7.4, PLACE + 8, s);
    if (cross > 0) {
      const wrong = 1 - smooth(PLACE + 10.6, PLACE + 11.4, s);
      drawMark(c, cam, R, mirror, { hue: "#ffffff", edge, ink, size: 13, alpha: alpha * cross * wrong });
      drawMark(c, cam, R, sky.crossings.find((v) => v !== mirror), { hue: "#ffffff", edge, ink, size: 13, alpha: alpha * cross * wrong });
    }
    const found = smooth(PLACE + 10.8, PLACE + 11.8, s);
    drawPieces(c, cam, R, sky.pieces, { hue: "#ffe27a", alpha: alpha * found });
    drawMark(c, cam, R, true_, { hue: "#ffffff", edge, ink, size: 8, text: "published position", font: 21, alpha: alpha * smooth(PLACE + 12.6, PLACE + 13.4, s) });
    const say = (from, to, head, body) => {
      const a = shown(s, PLACE + from, PLACE + to) * (1 - smooth(END - 0.5, END, s));
      words(c, head, 1290, 420, { size: 38, alpha: a });
      words(c, body, 1290, 476, { size: 25, alpha: a, face: SANS, colour: theme.text });
    };
    say(1.2, 4.9, "Where did it come from?", "Hanford heard it 8 ms after Livingston.\nEvery direction with that gap\nlies on one circle in the sky,\nas wide as the timing is uncertain.");
    say(5, 8.6, "A third detector: Virgo", "Its two gaps draw two more circles.\nAll three cross in two places,\nmirror images of each other.");
    say(8.7, 12.4, "Which of the two?", "How strongly each detector heard it,\nand in what phase, fits only one.");
    say(12.5, 30, "Found", `The gaps and strengths leave ${Math.round(sky.most / 5) * 5} square\ndegrees of southern sky, if the signal's\nshape is known exactly. The detectors'\nown analysis, which had to find that too,\ngave 60.`);
  }
  const last = smooth(END + 0.2, END + 1, s) * (1 - smooth(LONG - 0.7, LONG - 0.1, s));
  if (last > 0) {
    const metres = 0.5 * wave.peak * RADIUS * 1e3;
    words(c, "What is drawn larger than it is", W / 2, 300, { size: 44, align: "center", alpha: last });
    const power = (v) => { const e = Math.floor(Math.log10(v)); return `${(v / 10 ** e).toFixed(0)} × 10${[...String(e)].map((d) => "⁰¹²³⁴⁵⁶⁷⁸⁹"[d]).join("")}`; };
    words(c, `The ground really moved by ${(metres * 1e15).toFixed(0)} × 10⁻¹⁵ m against the middle of the Earth at most,\nabout two protons' width. Here its motion is ${power(larger)} times larger,\nand the stretch of the arms ${power(arms)} times.\nThe arms are 3 and 4 km long, and drawn as 830 km.`, W / 2, 380, { size: 30, align: "center", alpha: last, face: SANS, colour: theme.text });
    words(c, "Ground motion is that of free masses, which rock follows to a few parts in a million at these frequencies.\nWave: IMRPhenomD with the published masses, distance and position. Tilt of the orbit: assumed. Noise: simulated.\nCircles: from the gaps that the published position gives, two standard deviations either way. Coastlines: Natural Earth.", W / 2, 640, { size: 22, align: "center", alpha: last, face: SANS, colour: soft });
    words(c, "Made with GRKit", W / 2, 860, { size: 40, align: "center", alpha: last });
    words(c, "github.com/TonyXTYan/GRKit", W / 2, 905, { size: 24, align: "center", alpha: last, face: SANS, colour: soft });
  }
}

// --- into a file --------------------------------------------------------------------------------------------------------------------
const option = (name, n = 1) => { const i = args.indexOf(name); return i < 0 ? null : args.splice(i, n + 1).slice(1); };
const [where] = option("--with") ?? [];
const part = option("--part")?.[0].split("/").map(Number) ?? [1, 1];
const still = option("--still");
if (where) {
  const packages = join(resolve(where), "node_modules");
  const { Resvg } = createRequire(join(packages, "x.js"))("@resvg/resvg-js");
  const font = {
    loadSystemFonts: false, defaultFontFamily: "Inter", sansSerifFamily: "Inter", serifFamily: "STIX Two Text",
    fontFiles: globSync(join(packages, "@expo-google-fonts/{inter/{400Regular,600SemiBold},stix-two-text/400Regular}/*.ttf")),
  };
  const render = (s) => {
    const c = new Recorder("film-");
    c.lineJoin = "round";
    picture(c, s);
    return new Resvg(c.svg(W, H, { title: "", paper: "#000000" }), { fitTo: { mode: "width", value: W }, font }).render();
  };
  if (still) for (const s of still[0].split(",")) writeFileSync(args[0].replace("%", s), render(Number(s)).asPng());
  else {
    const all = Math.round(LONG * FPS);
    const [from, to] = [Math.round(((part[0] - 1) * all) / part[1]), Math.round((part[0] * all) / part[1])];
    const film = spawn("ffmpeg", ["-y", "-v", "error", "-f", "rawvideo", "-pix_fmt", "rgba", "-s", `${W}x${H}`, "-r", String(FPS), "-i", "-", "-vf", "scale=out_color_matrix=bt709:out_range=tv,format=yuv420p",
      "-c:v", "libx264", "-preset", "slow", "-crf", "17", "-colorspace", "bt709", "-color_primaries", "bt709", "-color_trc", "iec61966-2-1", "-color_range", "tv", "-movflags", "+faststart", args[0]], { stdio: ["pipe", "inherit", "inherit"] });
    for (let i = from; i < to; i++) if (!film.stdin.write(Buffer.from(render(i / FPS).pixels))) await new Promise((done) => film.stdin.once("drain", done));
    film.stdin.end();
    await new Promise((done) => film.on("close", done));
  }
}
