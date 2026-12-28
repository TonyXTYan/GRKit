// Drawings to begin with, for the lab "message": lists of [time, right, up], time and place in any units.

const TURN = 2 * Math.PI;
const along = (n, f) => Array.from({ length: n + 1 }, (_, i) => [i / n, ...f(i / n)]);
const fade = (s) => Math.sin(Math.PI * Math.min(s / 0.16, (1 - s) / 0.16, 0.5)) ** 2; // from rest to rest

/** Dots and dashes: two swings to and fro, or six. */
function morse(letters) {
  const out = [];
  let t = 0;
  const swing = (n) => {
    for (let i = 0; i <= 12 * n; i++) {
      const s = i / (12 * n);
      out.push([t + n * s, 0.5 + 0.45 * Math.sin(TURN * n * s) * Math.sin(Math.PI * s) ** 0.5, 0.25]);
    }
    t += n;
  };
  for (const letter of letters) {
    for (const sign of letter) {
      swing(sign === "-" ? 6 : 2);
      t += 1.6;
    }
    t += 2.4;
  }
  return out;
}
export const DRAWINGS = {
  spiral: { says: "A spiral", points: along(400, (s) => { const [r, a] = [0.12 + 0.8 * s ** 0.8 * (1 - s ** 12), TURN * 5 * s ** 1.6]; return [r * Math.cos(a), r * Math.sin(a)]; }) },
  round: { says: "Round and round", points: along(400, (s) => { const r = 0.85 * fade(s); return [r * Math.cos(TURN * 7 * s), r * Math.sin(TURN * 7 * s)]; }) },
  shake: { says: "To and fro", points: along(400, (s) => [0.1 + 0.85 * fade(s) * Math.sin(TURN * 6 * s), 0.3]) },
  sos: { says: "SOS, in Morse code", points: morse(["...", "---", "..."]), smooth: 0.004 },
};
/** Whether something drawn by hand is a path at all: long enough in time and in space. */
export const enough = (points) => points.length > 4 && points.at(-1)[0] - points[0][0] > 0.15 && Math.max(...[1, 2].map((k) => Math.max(...points.map((p) => p[k])) - Math.min(...points.map((p) => p[k])))) > 0.06;
/** Fewer points where a hand gave very many, evenly picked, with the first and the last. */
export function fewer(points, most = 1200) {
  if (points.length <= most) return points;
  return Array.from({ length: most }, (_, i) => points[Math.round((i * (points.length - 1)) / (most - 1))]);
}
