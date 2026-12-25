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
        [f"Time since the closest approach, in bubble radii. {BUB}"]), int(n * 0.36))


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


JOBS = {
    "white-hole": white_hole,
    "outburst": outburst,
    "passenger": passenger,
    "flyby": flyby,
    "flyby-natario": lambda o, t: flyby(o, t, "natario", "warp-flyby-natario"),
    "two-flows": flyby_stills,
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
