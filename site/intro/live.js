// The intro, live: the picture of apple.js on a canvas, for someone to play with. A press on the page's "Play with it" puts it where the film was.
//   - drag the apple, and it turns, once it is round;
//   - drag one of the two rings, and the ants start from somewhere else: their geodesics, where they meet, the tunnel and the way round it are all worked
//     out again (start() in apple.js);
//   - the slider goes to any moment.
// apple.js writes a picture as SVG, for TeXCast. A browser takes too long to build a few hundred kilobytes of that afresh for each frame, so paint()
// draws the text on a canvas; it knows the few elements that apple.js writes and no others.

const { sin, cos, min, max, abs, hypot, PI } = Math;
const clamp = (x, a, b) => min(b, max(a, x));

// ---------------------------------------------------------------- from the text to the canvas
const numbers = (s) => s.split(/[ ,]+/).map(Number);
/** Draws `svg` on `g`, whose transform takes its millimetres to pixels. `faces`: the surfaces that apple.js left out of the text. `layer()` lends a canvas of the same size. */
export function paint(g, svg, faces, layer) {
  const base = g.getTransform(), stack = [], masks = {};
  let mask = null, clear = 1;                     // the mask being read; and the opacity that what is drawn now has from the groups around it
  const drawn = (a, trace) => {
    const o = clear * (a.opacity ?? 1);
    g.beginPath(); trace();
    if (a.fill && a.fill !== "none") { g.globalAlpha = o; g.fillStyle = a.fill; g.fill(); }
    if (a.stroke) {
      g.globalAlpha = o * (a["stroke-opacity"] ?? 1); g.strokeStyle = a.stroke; g.lineWidth = +a["stroke-width"];
      g.lineCap = a["stroke-linecap"] ?? "butt"; g.lineJoin = a["stroke-linejoin"] ?? "miter"; g.setLineDash(a["stroke-dasharray"] ? numbers(a["stroke-dasharray"]) : []);
      g.stroke();
    }
  };
  const trace = (d) => { for (const sub of d.split("M").slice(1)) { const z = sub.endsWith("Z"), pts = (z ? sub.slice(0, -1) : sub).split("L"); pts.forEach((p, i) => { const k = p.indexOf(" "); g[i ? "lineTo" : "moveTo"](+p.slice(0, k), +p.slice(k + 1)); }); if (z) g.closePath(); } };
  for (const [, end, name, text] of svg.matchAll(/<(\/?)([a-z]+)([^>]*?)\/?>/g)) {
    if (end) {
      if (name === "mask") mask = null;
      if (name === "g") {
        const was = stack.pop();
        if (was.on) { was.on.save(); was.on.setTransform(1, 0, 0, 1, 0, 0); was.on.globalAlpha = was.opacity; was.on.drawImage(g.canvas, 0, 0); was.on.restore(); layer(g); g = was.on; }
        else g.restore();
        clear = was.clear;
      }
      continue;
    }
    const a = {}; for (const [, k, v] of text.matchAll(/([\w-]+)="([^"]*)"/g)) a[k] = v;
    if (name === "mask") masks[a.id] = mask = [];
    else if (mask) { if (name === "path") mask.push(a.d); }        // apple.js cuts holes out of a white page
    else if (name === "g") {
      const was = { clear }; stack.push(was);
      if (a.opacity) {                            // a group fades as one, so it is drawn apart and laid on
        const on = layer(); on.setTransform(g.getTransform()); was.on = g; was.opacity = clear * a.opacity; g = on; clear = 1;
      } else {
        g.save();
        for (const [, what, by] of (a.transform ?? "").matchAll(/(\w+)\(([^)]*)\)/g)) { const [x, y] = numbers(by); if (what === "translate") g.translate(x, y); else g.scale(x, y ?? x); }
        if (a.mask) for (const d of masks[a.mask.slice(5, -1)]) { g.beginPath(); g.rect(-1000, -1000, 3000, 3000); trace(d); g.clip("evenodd"); }
      }
    } else if (name === "path") drawn(a, () => trace(a.d));
    else if (name === "circle") drawn(a, () => g.arc(+a.cx, +a.cy, +a.r, 0, 2 * PI));
    else if (name === "ellipse") drawn(a, () => g.ellipse(+a.cx, +a.cy, +a.rx, +a.ry, 0, 0, 2 * PI));
    else if (name === "faces") {
      g.globalAlpha = clear;
      const grow = 0.09;                          // each reaches a little over its edges, so that no line of the ground shows between two
      for (const [, q, c] of faces[a.n]) {
        const x = (q[0][0] + q[1][0] + q[2][0] + q[3][0]) / 4, y = (q[0][1] + q[1][1] + q[2][1] + q[3][1]) / 4;
        g.fillStyle = c; g.beginPath();
        for (let i = 0; i < 4; i++) { const u = q[i][0] - x, v = q[i][1] - y, k = 1 + grow / (hypot(u, v) + 0.03); g.lineTo(x + k * u, y + k * v); }
        g.fill();
      }
    } else if (name !== "svg" && name !== "rect") throw new Error(`the intro has a new element, ${name}, which live.js can't draw`);
  }
  if (stack.length) throw new Error("the intro's text ends inside a group");
  g.setTransform(base);
}

// ---------------------------------------------------------------- the time
/** The film's clock: `BEATS` of apple.js says how fast each beat of the story goes in the cut that the page plays. Both ways, in seconds. */
export function clock(beats) {
  const at = [[0, 0]]; for (const [until, long] of beats) at.push([until, at.at(-1)[1] + long]);
  const go = (from, to) => (x) => { const i = max(1, at.findIndex((p) => p[from] >= min(x, at.at(-1)[from]))), [a, b] = [at[i - 1], at[i]]; return a[to] + (b[to] - a[to]) * clamp((x - a[from]) / (b[from] - a[from]), 0, 1); };
  return { long: at.at(-1)[1], story: go(1, 0), film: go(0, 1) };
}

// ---------------------------------------------------------------- the ants' start
const within = ({ MAY }, x) => x.map((v, i) => clamp(v, ...MAY[i]));
/** The pair of starts that brings the ring on `side` closest to the place q on the picture. */
export function reach(apple, P, side, q, from) {
  const at = (x) => { const [th, ph] = apple.stand(x); return P.put(apple.point(th, side * ph)); };
  let x = from;
  for (let k = 0; k < 6; k++) {                   // least squares, a step at a time, held to where they may start
    const h = 1e-3, p = at(x), a = at([x[0] + h, x[1]]), b = at([x[0], x[1] + h]), J = [[(a[0] - p[0]) / h, (b[0] - p[0]) / h], [(a[1] - p[1]) / h, (b[1] - p[1]) / h]], e = [q[0] - p[0], q[1] - p[1]];
    const A = J[0][0] ** 2 + J[1][0] ** 2 + 1, B = J[0][0] * J[0][1] + J[1][0] * J[1][1], D = J[0][1] ** 2 + J[1][1] ** 2 + 1, u = J[0][0] * e[0] + J[1][0] * e[1], v = J[0][1] * e[0] + J[1][1] * e[1], det = A * D - B * B;
    x = within(apple, [x[0] + (D * u - B * v) / det, x[1] + (A * v - B * u) / det]);
  }
  return x;
}

// ---------------------------------------------------------------- on the page
/** Puts the live intro into `box`, a figure, at `at` seconds of the film, playing or not. */
export function live(box, apple, { at = 0, playing = true, onState = null, interactive = true } = {}) {
  const { intro, hand, view, front, normal, point, T, BEATS, FROM } = apple, time = clock(BEATS.map((b) => [b[0], b[2]]));
  const make = (tag, props, ...children) => { const e = Object.assign(document.createElement(tag), props); e.append(...children); return e; };
  const canvas = make("canvas", { tabIndex: 0 }), slider = make("input", { type: "range", min: 0, max: time.long.toFixed(2), step: 0.01 }), play = make("button", { type: "button", className: "motion" }), again = make("button", { type: "button", className: "motion", textContent: "Put it back" });
  const row = make("div", { className: "row" }, play, slider, again), hint = make("p", { className: "hint", textContent: "Drag the apple to turn it, once it is round. Drag a ring to move where the ants start." });
  canvas.setAttribute("role", "application");
  canvas.setAttribute("aria-label", "The same animation, live. Arrow keys turn the apple. With Shift, they move where the two ants start. Space plays and pauses.");
  slider.setAttribute("aria-label", "Time");
  box.append(canvas, row, hint);
  if (!interactive) { canvas.tabIndex = -1; canvas.style.pointerEvents = "none"; canvas.setAttribute("role", "img"); canvas.setAttribute("aria-label", "GRKit live apple and geodesic animation"); }

  const g = canvas.getContext("2d"), spare = [];
  const layer = (back) => { if (back) { spare.push(back); return; } const l = spare.pop() ?? document.createElement("canvas").getContext("2d"), c = l.canvas; if (c.width !== canvas.width || c.height !== canvas.height) { c.width = canvas.width; c.height = canvas.height; } else { l.setTransform(1, 0, 0, 1, 0, 0); l.clearRect(0, 0, c.width, c.height); } return l; };
  let film = clamp(at, 0, time.long), starts = FROM, due = false, last = 0, held = null, over = null, seen = true, sharp = min(2, devicePixelRatio || 1), slow = 0;
  let ready = false, stateTimer = null, lastState = -Infinity;
  const state = () => ({ ready, playing: !!(playing && seen && !document.hidden), time: film, duration: time.long, tail: film >= time.long });
  const emit = () => {
    if (!onState || !ready) return;
    const delay = 250 - (performance.now() - lastState);
    if (delay > 0) { if (stateTimer === null) stateTimer = setTimeout(() => { stateTimer = null; emit(); }, delay); return; }
    if (stateTimer !== null) { clearTimeout(stateTimer); stateTimer = null; }
    lastState = performance.now(); onState(state());
  };
  const now = () => time.story(film), round = () => now() > (T.sweep + T.swept) / 2;
  /** The two rings: where the ants start, on the picture, and whether that side of the apple is in front. */
  const rings = () => { const t = now(); if (t < T.arrows || t > T.aside) return []; const P = view(t), [th, ph] = apple.stand(starts); return [-1, 1].map((side) => { const p = point(th, side * ph); return { side, q: P.put(p), near: front(P, p, normal(th, side * ph), th) }; }); };
  function draw() {
    const from = performance.now(), wide = Math.round(canvas.clientWidth * sharp), t = now();
    if (!wide) return;
    if (canvas.width !== wide) { canvas.width = wide; canvas.height = Math.round(wide * 9 / 16); }
    const k = canvas.width / 160;
    g.setTransform(1, 0, 0, 1, 0, 0); g.clearRect(0, 0, canvas.width, canvas.height); g.setTransform(k, 0, 0, k, 0, 0);
    hand.faces = [];
    const svg = intro.svg({ t }, { width: 160, height: 90 });
    paint(g, svg, hand.faces, layer);
    for (const { side, q, near } of rings()) if (near) {
      const on = held?.side === side || over === side;
      g.globalAlpha = on ? 1 : 0.6; g.strokeStyle = side < 0 ? "#ffd83d" : "#58c4dd"; g.lineWidth = on ? 0.8 : 0.5; g.setLineDash([1.4, 1]);
      g.beginPath(); g.arc(q[0], q[1], 4.6, 0, 2 * PI); g.stroke();
    }
    g.globalAlpha = 1; g.setLineDash([]);
    if (document.activeElement !== slider || playing) slider.value = film;
    slider.setAttribute("aria-valuetext", `${film.toFixed(1)} of ${time.long.toFixed(1)} seconds`);
    play.textContent = playing ? "Pause" : film >= time.long ? "Play again" : "Play";
    again.disabled = !hand.yaw && !hand.tilt && starts === FROM;
    canvas.style.cursor = held ? "grabbing" : over ? "pointer" : round() ? "grab" : "";
    // a machine that can't keep up gets fewer pixels
    slow = performance.now() - from > 28 ? slow + 1 : max(0, slow - 0.2);
    if (slow > 6 && sharp > 1) { sharp = max(1, sharp * 0.75); slow = 0; }
    ready = true; emit();
  }
  const ask = () => { if (!due) { due = true; requestAnimationFrame(frame); } };
  function frame(stamp) {
    due = false;
    if (playing && seen && !document.hidden) { if (last) film = min(time.long, film + min(0.1, (stamp - last) / 1000)); last = stamp; if (film >= time.long) playing = false; } else last = 0;
    draw();
    if (playing && seen && !document.hidden) ask(); else last = 0;
  }
  const command = (action) => {
    if (action === "play") { if (film < time.long) playing = true; }
    else if (action === "pause") { playing = false; if (held) held.playing = false; }
    else if (action === "replay") { film = 0; playing = true; }
    else return;
    last = 0; ask(); emit();
  };
  const turn = () => command(playing ? "pause" : film >= time.long ? "replay" : "play");
  const move = (x) => { starts = x; apple.start(x); ask(); };
  const lean = (yaw, tilt) => { hand.yaw += yaw; hand.tilt = clamp(hand.tilt + tilt, -1.6, 1.4); ask(); };

  const where = (e) => { const r = canvas.getBoundingClientRect(); return [(e.clientX - r.left) / r.width * 160, (e.clientY - r.top) / r.height * 90]; };
  const ringAt = (q, wide) => rings().filter((r) => r.near).map((r) => [hypot(r.q[0] - q[0], r.q[1] - q[1]), r]).filter(([d]) => d < wide).sort((a, b) => a[0] - b[0])[0]?.[1];
  canvas.addEventListener("pointerdown", (e) => {
    if (e.button) return;
    const q = where(e), ring = ringAt(q, e.pointerType === "touch" ? 9 : 6);
    held = { q, moved: false, side: ring?.side, off: ring && [ring.q[0] - q[0], ring.q[1] - q[1]], playing };
    canvas.setPointerCapture(e.pointerId);
    if (ring) playing = false;                    // it stands still while the ants are moved, and shows their paths change
    ask();
  });
  canvas.addEventListener("pointermove", (e) => {
    const q = where(e);
    if (!held) { const o = ringAt(q, 6)?.side ?? null; if (o !== over) { over = o; ask(); } return; }
    if (!held.moved && hypot(q[0] - held.q[0], q[1] - held.q[1]) < 1) return;
    held.moved = true;
    if (held.side) move(reach(apple, view(now()), held.side, [q[0] + held.off[0], q[1] + held.off[1]], starts));
    else if (round()) { const { size } = view(now()); lean((q[0] - held.q[0]) / size, (q[1] - held.q[1]) / size); held.q = q; }
  });
  const drop = (e) => { if (!held) return; const h = held; held = null; if (h.side) playing = h.playing; else if (!h.moved && e.type === "pointerup") turn(); ask(); };
  canvas.addEventListener("pointerup", drop);
  canvas.addEventListener("pointercancel", drop);
  canvas.addEventListener("pointerleave", () => { if (over) { over = null; ask(); } });
  canvas.addEventListener("keydown", (e) => {
    const by = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1] }[e.key];
    if (e.key === " ") turn();
    else if (by && e.shiftKey) move(within(apple, [starts[0] + 0.04 * by[1], starts[1] + 0.05 * by[0]]));
    else if (by) { if (round()) lean(0.12 * by[0], 0.12 * by[1]); }
    else return;
    e.preventDefault();
  });
  slider.addEventListener("input", () => { film = min(time.long, +slider.value); playing = false; ask(); });
  play.addEventListener("click", turn);
  again.addEventListener("click", () => { hand.yaw = hand.tilt = 0; move(FROM); });
  new ResizeObserver(ask).observe(canvas);
  new IntersectionObserver(([it]) => { seen = it.isIntersecting; last = 0; ask(); }, { threshold: 0.1 }).observe(canvas);
  document.addEventListener("visibilitychange", () => { last = 0; emit(); if (!document.hidden) ask(); });
  let motion=document.documentElement.dataset.motion;
  document.addEventListener("physics-kit-reading-change",e=>{const next=e.detail.resolvedMotion;if(next===motion)return;motion=next;if(next==="reduce"){playing=false;if(held)held.playing=false;ask();}});
  ask();
  canvas.introController = Object.freeze({ command, state });
  return canvas;
}
