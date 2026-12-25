// Colours that mean something in these labs, on either paper. A hue is always a frequency or a clock's rate: towards red is slower. The
// three hues that tell things apart are the style's own, `theme.apart`.

const mix = (a, b, s) => a.map((v, k) => v + (b[k] - v) * s);
const bytes = (hex) => [1, 3, 5].map((k) => parseInt(hex.slice(k, k + 2), 16));

/** A clock that runs at `rate` against one far away: the ink itself at 1, through amber to a dark red where it all but stands. */
export function rated(theme, rate) {
  const amber = bytes(theme.apart[1]);
  const red = theme.light ? [150, 16, 22] : [226, 44, 44];
  const s = Math.min(Math.max(rate, 0), 1);
  const c = s > 0.6 ? mix(amber, bytes(theme.ink), (s - 0.6) / 0.4) : mix(red, amber, s / 0.6);
  return `rgb(${c.map(Math.round).join(" ")})`;
}
