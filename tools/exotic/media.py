#!/usr/bin/env python3
"""Pictures and clips of docs/exotic-views.md, with their captions burnt in.

    cargo build --release -p grkit-exotic
    python3 tools/exotic/media.py OUT [NAME …] [--quick]      all of them, or those named; needs Pillow and ffmpeg

Every caption states who looks, what is assumed, and how the model stands: the white hole is an exact solution,
idealised; the bubble's metric is prescribed.
"""
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / "target/release/grkit-exotic"
QUICK = "--quick" in sys.argv
FONTS = ["/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "/System/Library/Fonts/Helvetica.ttc", "DejaVuSans.ttf"]


def font(size):
    for f in FONTS:
        try:
            return ImageFont.truetype(f, size)
        except OSError:
            pass
    try:
        import matplotlib
        return ImageFont.truetype(str(Path(matplotlib.get_data_path()) / "fonts/ttf/DejaVuSans.ttf"), size)
    except ImportError:
        return ImageFont.load_default()


def render(scene, out, **k):
    k = {a: v for a, v in k.items()}
    if QUICK:
        k["ss"] = 1
    subprocess.run([str(BIN), scene, str(out), *(f"--{a}={v}" for a, v in k.items())], check=True, capture_output=True)


def caption(im, title, lines=()):
    """Text over a darkened strip."""
    im = im.convert("RGB")
    h = im.height
    big, small = font(max(13, h // 30)), font(max(11, h // 42))
    d = ImageDraw.Draw(im, "RGBA")
    sizes = [(title, big)] + [(l, small) for l in lines]
    steps = [int(f.size * 1.4) for _, f in sizes]
    pad = h // 60
    top = h - sum(steps) - pad
    d.rectangle([0, top - pad // 2, im.width, top + sum(steps) + pad // 2], fill=(0, 0, 0, 150))
    y = top
    for (text, f), s in zip(sizes, steps):
        d.text((pad * 1.5, y), text, font=f, fill=(255, 255, 255, 255 if f is big else 215))
        y += s
    return im


def headed(im, title, lines):
    """A strip above the picture, the text broken to its width."""
    big, small = font(max(18, im.width // 62)), font(max(14, im.width // 95))
    pad = big.size
    out = [(title, big)]
    for l in lines:
        row = ""
        for word in l.split():
            if small.getlength(f"{row} {word}") > im.width - 2 * pad:
                out.append((row, small))
                row = word
            else:
                row = f"{row} {word}".strip()
        out.append((row, small))
    h = int(sum(f.size * 1.4 for _, f in out) + pad)
    s = Image.new("RGB", (im.width, im.height + h))
    s.paste(im, (0, h))
    d, y = ImageDraw.Draw(s), pad // 2
    for text, f in out:
        d.text((pad, y), text, font=f, fill=(255, 255, 255) if f is big else (205, 205, 205))
        y += int(f.size * 1.4)
    return s


def grid(ims, cols, gap=6):
    w, h = ims[0].size
    rows = (len(ims) + cols - 1) // cols
    s = Image.new("RGB", (w * cols + gap * (cols - 1), h * rows + gap * (rows - 1)))
    for i, im in enumerate(ims):
        s.paste(im, (i % cols * (w + gap), i // cols * (h + gap)))
    return s


def clip(folder, out, fps, label, still_at=None):
    fs = sorted(folder.glob("*.ppm"))
    for i, f in enumerate(fs):
        im = label(Image.open(f), i)
        im.save(f.with_suffix(".png"), compress_level=1)
        if still_at == i:
            im.save(out.with_suffix(".jpg"), quality=88)
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(fps), "-i", str(folder / "%04d.png"), "-c:v", "libx264",
                    "-crf", "21", "-preset", "slow", "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(out)], check=True)


HOLE = "Exact solution, idealised: no collapse makes a white hole. Eye at rest at r = 15 M, 80° across."


def white_hole(out, tmp):
    """Four answers to one question: what comes out?"""
    size = dict(w=1280, h=720, ss=3, fov=80, r=15)
    cases = [
        ("nothing", dict(inside="dark"), "Nothing shines at the past singularity",
         ["Then it is, pixel for pixel, a black hole: the outside is the same."]),
        ("dust-at-horizon", dict(inside=2), "Dust streams out and shines as it crosses the past horizon, r = 2 M",
         ["Raised 2.15 times in the middle (it comes at you), lowered to 0.28 at the edge."]),
        ("dust-deep", dict(inside=0.2), "The same dust shines deep inside, at r = 0.2 M",
         ["4.5 in the middle, 0.04 at the edge: only light straight out is not lowered away."]),
        ("charged", dict(q=0.8), "A charged one, Q = 0.8 M: the sky of the universe before",
         ["No data at a singularity needed, but an inner horizon that would not survive its blueshift."]),
    ]
    ims = []
    for name, k, title, lines in cases:
        render("hole", tmp / "x.ppm", **size, **k)
        im = Image.open(tmp / "x.ppm")
        caption(im.copy(), title, [*lines, HOLE]).save(out / f"white-hole-{name}.png")
        ims.append(caption(im, title, lines))
    s = grid(ims, 2)
    headed(s, "A white hole looks like what you assume comes out of it", [HOLE + " Sky and ink invented."]).save(out / "white-hole-four-answers.png")


def outburst(out, tmp):
    """The ball's whole life. The first second is slow."""
    size = dict(w=1280, h=720, ss=2, fov=66, r=30, rmax=10)
    parts = [(-30.8, -27.0, 24 if QUICK else 72), (-27.0, 62.0, 40 if QUICK else 216)]
    times = []
    for i, (a, b, n) in enumerate(parts):
        f = tmp / f"p{i}"
        f.mkdir()
        render("outburst", f, **size, **{"from": a, "to": b, "frames": n})
        times += [a + (b - a) * j / (n - 1) for j in range(n)]
    all_ = tmp / "all"
    all_.mkdir()
    i = 0
    for k in range(len(parts)):
        for f in sorted((tmp / f"p{k}").glob("*.ppm")):
            shutil.move(f, all_ / f"{i:04}.ppm")
            i += 1

    def what(t):
        if t < -30.15:
            return "before: nothing assumed to shine, so black"
        if t < -27:
            return "first light, blue: it left the singularity (slowed down here)"
        if t < 0:
            return "out of the white hole, rising to 10 M"
        return "falling back, into a black hole" if t < 50 else "gone, but for the light that went round"

    clip(all_, out / "white-hole-outburst.mp4", 24, lambda im, i: caption(
        im, f"{times[i]:+6.1f} M   {what(times[i])}",
        ["A ball of dust bursts out of a white hole and collapses again. Exact solution, idealised. Eye at rest at 30 M; ball at one temperature, my choice."]),
        parts[0][2] - 20)


def passenger(out, tmp):
    """Ahead and astern at three speeds."""
    ims = []
    n = 480 if QUICK else 760
    for look in ("ahead", "astern"):
        for v, note in ((0.5, "g from 0.5 to 1.5"), (0.9, "g from 0.1 to 1.9"), (2.0, "g from 0 to 3; a quarter of the sky unseen")):
            render("passenger", tmp / "x.ppm", w=n, h=n, ss=3, dome=180, look=look, v=v)
            ims.append(caption(Image.open(tmp / "x.ppm"), f"{look}, v = {v:g}", [note] if look == "ahead" else []))
    s = grid(ims, 3)
    headed(s, "From the middle of a warp bubble: half the sky ahead, half astern",
           ["Alcubierre's flow, wall from r = 1 to 1.5 (a polynomial, flat on both sides), constant speed. The metric is prescribed; its matter "
            "has negative energy. g = 1 + v cos(angle of the source from the direction of flight). A line every 15°."]).save(out / "warp-passenger.png")


NAMES = {"alcubierre": "Alcubierre", "natario": "Natário"}
BUB = "Metric prescribed, matter unknown: negative energy. Wall 1 to 1.5, ship 0.4, eye at rest 4 from the path."


def flyby(out, tmp, flow="alcubierre", name="warp-flyby", v=2.0, a=1.9, b=7.4):
    n = 40 if QUICK else 220
    f = tmp / name
    f.mkdir()
    render("outside", f, w=1280, h=720, ss=2, fov=110, v=v, d=4, flow=flow, frames=n, fine=12, **{"from": a, "to": b})
    t = lambda i: a + (b - a) * i / (n - 1)

    def what(s):
        if v < 1:
            return "slower than light: seen coming"
        return "it has passed, and nothing can be seen yet" if s < 2.11 else "there at once, then going ahead; no image runs backwards"

    clip(f, out / f"{name}.mp4", 24, lambda im, i: caption(
        im, f"{t(i):+.2f}   v = {v:g}, {NAMES[flow]}: {what(t(i))}",
        [f"Time since closest approach, in radii. {BUB}"]), int(n * 0.36))


def flyby_stills(out, tmp):
    """The two flows at the same moments."""
    ims = []
    for flow in ("alcubierre", "natario"):
        for t in (2.3, 3.2, 4.4, 6.0):
            render("outside", tmp / "x.ppm", w=960, h=540, ss=3, fov=110, v=2, d=4, flow=flow, x=-2 * t)
            ims.append(caption(Image.open(tmp / "x.ppm"), f"{NAMES[flow]}, t = {t}"))
    s = grid(ims, 4)
    headed(s, "Faster than light, v = 2, seen from beside the path: Alcubierre's flow above, Natário's below", [BUB]).save(out / "warp-two-flows.png")


def slow(out, tmp):
    ims = []
    for flow, v in (("alcubierre", 0.5), ("natario", 0.25), ("natario", 0.5)):
        render("outside", tmp / "x.ppm", w=960, h=540, ss=3, fov=90, v=v, d=4, flow=flow, x=-0.6)
        note = {("natario", 0.5): "Black: light caught in the wall. It streams back at 3.3 v, faster than light."}.get((flow, v), "")
        ims.append(caption(Image.open(tmp / "x.ppm"), f"{NAMES[flow]}, v = {v}", [note] if note else []))
    headed(grid(ims, 3), "Slower than light: the same walls, the same ship", [BUB]).save(out / "warp-slow.png")


TRIP = dict(v=2, length=16, ramp=2)
SPAN = (-1.5, 33.0)
WHO = {
    "origin": dict(who="origin", fov=75),
    "destination": dict(who="destination", fov=75),
    "ahead": dict(who="traveller", look="ahead", fov=100),
    "astern": dict(who="traveller", look="astern", fov=100),
}
TINT = {"origin": (150, 175, 255), "destination": (240, 170, 100), "ship": (235, 235, 235)}


def speed(t):
    """As in grkit-exotic's voyage."""
    v, ramp, stop = TRIP["v"], TRIP["ramp"], TRIP["length"] / TRIP["v"] + TRIP["ramp"]
    s = min(max(min(t, stop - t) / ramp, 0), 1)
    return v * s**3 * (10 - s * (15 - 6 * s))


def place(t):
    v, ramp, stop = TRIP["v"], TRIP["ramp"], TRIP["length"] / TRIP["v"] + TRIP["ramp"]
    up = lambda t: v * ramp * (t / ramp)**4 * (2.5 - t / ramp * (3 - t / ramp))
    if t <= 0 or t >= stop:
        return 0 if t <= 0 else TRIP["length"]
    return up(t) if t < ramp else TRIP["length"] - up(stop - t) if t > stop - ramp else v * (t - ramp / 2)


def trip_frames(folder, n):
    """Four views of one trip; beside each folder a file that says what is seen, and from when."""
    for name, k in WHO.items():
        (folder / name).mkdir(parents=True)
        r = subprocess.run([str(BIN), "voyage", str(folder / name), "--w=800", "--h=450", "--ss=2", "--fine=12", f"--from={SPAN[0]}", f"--to={SPAN[1]}",
                            f"--frames={n}", *(f"--{a}={v}" for a, v in {**TRIP, **k}.items())], check=True, capture_output=True, text=True)
        (folder / f"{name}.txt").write_text(r.stdout)


def seen(path):
    """Frame by frame: the time, and for each body its share of the view, when the light left (first, middle, last), and g."""
    rows = []
    for line in path.read_text().splitlines():
        w = line.split()
        rows.append((float(w[0]), {w[i]: tuple(map(float, w[i + 1:i + 6])) for i in range(1, len(w), 6)}))
    return rows


def words(name, t, b):
    """What the caption of a view says."""
    stop, v, ship = TRIP["length"] / TRIP["v"] + TRIP["ramp"], speed(t), b.get("ship")
    if name == "origin":
        s = ship[2]
        what = ("the ship is seen waiting" if s < 0 else "the ship is seen at rest at the far end" if s > stop else
                f"the ship is seen going, its light lowered to {ship[4]:.2f}")
        return "From the origin", f"{what}; its clock shows {s:.1f}"
    if name == "destination":
        if ship[3] < 0:
            return "From the destination", f"the ship is seen waiting at the origin; its clock shows {ship[2]:.1f}"
        if ship[1] < 0:
            return "From the destination", f"the ship is here, and still seen waiting at the origin, {-ship[1]:.0f} before it left"
        return "From the destination", "the ship is here" + ("; the dark ball is where the bubble ran over the light" if b.get("fading") else "")
    if name == "ahead":
        d = b.get("destination")
        if 0 < t < stop:
            return "The traveller, looking ahead", f"v = {v:.2f}" + (f"; the destination's clock is seen to run {d[4]:.2f} times as fast" if d else "")
        return "The traveller, looking ahead", "at rest" + (", the destination ahead" if t <= 0 else "; the destination is beside the ship")
    o = b.get("origin")
    if t <= 0:
        return "The traveller, looking astern", "at rest, the origin beside the ship"
    if t < stop:
        return "The traveller, looking astern", (f"the origin's clock is seen to run at {o[4]:.2f}" if o and o[4] > 0.01 else "dark: light from behind cannot keep up")
    if t < stop + 11.5:
        return "The traveller, looking astern", "stopped; dark is where the bubble ran over the light"
    return "The traveller, looking astern", f"at rest, the origin seen as it was at {o[2]:.0f}" if o else "at rest"


def diagram(w, h, t, rows):
    """Time across, distance up: the ship, both eyes, and what each sees of the ship joined to when it left."""
    im = Image.new("RGB", (w, h), (11, 13, 20))
    d = ImageDraw.Draw(im)
    small, big = font(max(12, h // 15)), font(max(15, h // 10))
    l, r, top, bot = int(w * 0.13), w - 14, 12, h - int(small.size * 3.4)
    X = lambda t: l + (t - SPAN[0]) / (SPAN[1] - SPAN[0]) * (r - l)
    Y = lambda x: bot - (x + 6) / (TRIP["length"] + 12) * (bot - top)
    ends = {"origin": -5, "destination": TRIP["length"] + 5}
    for k in range(0, int(SPAN[1]) + 1, 5):
        d.line([X(k), top, X(k), bot], fill=(34, 39, 54))
        d.text((X(k), bot + 4), str(k), font=small, fill=(150, 156, 172), anchor="ma")
    d.text((w / 2, h - 6), "Time across, distance up. A line joins each end to the ship as it sees it now. " + NOTE, font=font(max(11, h // 20)), fill=(150, 156, 172), anchor="mb")
    for name, x in ends.items():
        d.line([l, Y(x), r, Y(x)], fill=TINT[name], width=2)
        d.text((l - 8, Y(x)), name, font=small, fill=TINT[name], anchor="rm")
    path = [(X(SPAN[0] + i * 0.05), Y(place(SPAN[0] + i * 0.05))) for i in range(int((SPAN[1] - SPAN[0]) / 0.05) + 1)]
    d.line(path, fill=(95, 98, 108), width=2)
    past = [p for p in path if p[0] <= X(t)]
    if len(past) > 1:
        d.line(past, fill=TINT["ship"], width=3)
    d.text((l - 8, Y(0)), "ship", font=small, fill=TINT["ship"], anchor="rm")
    for name, x in ends.items():
        s = rows[name].get("ship")
        for left in ([] if not s else [s[1], s[3]] if s[3] - s[1] > 3 else [s[2]]):
            p, q = (X(max(left, SPAN[0])), Y(place(left))), (X(t), Y(x))
            if left < SPAN[0]:
                k = (SPAN[0] - left) / (t - left)
                p = (X(SPAN[0]), Y(place(left) + k * (x - place(left))))
            d.line([p, q], fill=tuple(int(c * 0.75) for c in TINT[name]), width=2)
            if left >= SPAN[0]:
                d.ellipse([p[0] - 4, p[1] - 4, p[0] + 4, p[1] + 4], fill=TINT[name])
    d.line([X(t), top, X(t), bot], fill=(255, 255, 255))
    for x in (*ends.values(), place(t)):
        d.ellipse([X(t) - 5, Y(x) - 5, X(t) + 5, Y(x) + 5], fill=(255, 255, 255))
    d.text((14, (Y(ends["destination"]) + Y(0)) / 2), f"t = {t:.1f}", font=big, fill=(255, 255, 255), anchor="lm")
    return im


NOTE = "Metric prescribed; its matter would need negative energy. v up to 2, c = 1, distance 16, bubble radius 1.5."


def trip_clips(folder, out):
    """All four together with the diagram, and one clip for each who looks."""
    rows = {k: seen(folder / f"{k}.txt") for k in WHO}
    n = len(rows["origin"])
    sets = {"warp-trip": [], "warp-trip-origin": [], "warp-trip-destination": [], "warp-trip-traveller": []}
    for name in sets:
        (folder / f"_{name}").mkdir(exist_ok=True)
    save = lambda im, name, i: im.save(folder / f"_{name}" / f"{i:04d}.png", compress_level=1)

    def one(i):
        t = rows["origin"][i][0]
        now = {k: dict(rows[k][i][1]) for k in WHO}
        now["destination"]["fading"] = t < TRIP["length"] + 11
        im = {k: Image.open(folder / k / f"{i:04d}.ppm").convert("RGB") for k in WHO}
        cap = lambda k, size: caption(im[k].resize(size, Image.LANCZOS) if size != im[k].size else im[k].copy(), ": ".join(words(k, t, now[k])), [NOTE] if size[0] > 700 and k != "ahead" else [])
        W, H = 640, 360
        all4 = Image.new("RGB", (2 * W, 2 * H + 260))
        for j, k in enumerate(WHO):
            all4.paste(cap(k, (W, H)), (W * (j % 2), H * (j // 2)))
        all4.paste(diagram(2 * W, 260, t, now), (0, 2 * H))
        save(all4, "warp-trip", i)
        for k in ("origin", "destination"):
            save(cap(k, (800, 450)), f"warp-trip-{k}", i)
        two = Image.new("RGB", (800, 902))
        two.paste(cap("ahead", (800, 450)), (0, 0))
        two.paste(cap("astern", (800, 450)), (0, 452))
        save(two, "warp-trip-traveller", i)
    with ThreadPoolExecutor() as pool:
        list(pool.map(one, range(n)))
    still = {"warp-trip": 0.46, "warp-trip-origin": 0.22, "warp-trip-destination": 0.46, "warp-trip-traveller": 0.105}
    for name in sets:
        Image.open(folder / f"_{name}" / f"{int(still[name] * n):04d}.png").save(out / f"{name}.jpg", quality=88)
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", "24", "-i", str(folder / f"_{name}" / "%04d.png"), "-c:v", "libx264", "-crf", "23",
                        "-preset", "slow", "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(out / f"{name}.mp4")], check=True)


def trip(out, tmp):
    trip_frames(tmp / "trip", 70 if QUICK else 346)
    trip_clips(tmp / "trip", out)


JOBS = {
    "white-hole": white_hole,
    "outburst": outburst,
    "passenger": passenger,
    "flyby": flyby,
    "flyby-natario": lambda o, t: flyby(o, t, "natario", "warp-flyby-natario"),
    "two-flows": flyby_stills,
    "trip": trip,
    "slow": slow,
}

if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not args:
        sys.exit(__doc__)
    out = Path(args[0])
    out.mkdir(parents=True, exist_ok=True)
    for name in args[1:] or JOBS:
        with tempfile.TemporaryDirectory() as t:
            JOBS[name](out, Path(t))
        print(name, "done", flush=True)
