"""Camera diagram for the film. Plot the trajectory in a projected Kerr chart."""

import math
import os
from functools import lru_cache
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

mult = 3
W, H = 352, 576
path = np.loadtxt("path.txt")


def project(row):
    r, th, az = row[2:5]
    theta = np.deg2rad(th)
    return (
        186 + 3.72 * math.sqrt(r * r + 0.9**2) * math.sin(theta) * math.cos(az),
        242 - 3.72 * r * math.cos(theta),
    )


points = [project(row) for row in path]


@lru_cache(None)
def font(weight, size):
    return ImageFont.truetype(
        Path(os.environ.get("OPEN_SANS_DIR", "/usr/share/fonts/truetype/open-sans"))
        / f"OpenSans-{weight}.ttf",
        round(size * mult),
    )


gold = "#ffc579"
cyan = "#95dce2"
ink = "#e5ecf5"
muted = "#9dacc1"
rule = "#283445"
bg = "#0b111c"


def pt(p):
    return tuple(round(v * mult) for v in p)


def render(i):
    im = Image.new("RGB", (W * mult, H * mult), bg)
    draw = ImageDraw.Draw(im)
    row = path[i]

    def line(points, color=rule, width=1):
        draw.line(
            [pt(p) for p in points],
            fill=color,
            width=round(width * mult),
            joint="curve",
        )

    def dot(p, r, fill, border=None, w=1):
        x, y = p
        draw.ellipse(
            [pt((x - r, y - r)), pt((x + r, y + r))],
            fill=fill,
            outline=border,
            width=round(w * mult),
        )

    def label(x, y, txt, size=13, weight="Regular", color=ink, anchor="lm"):
        draw.text(pt((x, y)), txt, anchor=anchor, font=font(weight, size), fill=color)

    line([(1, 0), (1, 576)], rule, 1)
    label(24, 27, "KERR  /  FREE FALL", 14, "Bold", cyan)
    label(329, 27, "a/M = 0.9", 14, "Regular", muted, "rm")
    line([(24, 50), (328, 50)])
    for z in range(64, 417, 7):
        line([(186, z), (186, z + 3)], "#313e4e")
    for y in range(41, 332, 7):
        line([(y, 242), (y + 3, 242)], "#4a586a")
    for x in [98, 194]:
        line([(x, 242), (x + 80, 242)], "#a37352", 2)
    dot((186, 242), 6, "#000000", "#64758a", 1.2)
    label(42, 258, "Equator", 12, "Regular", muted)
    label(265, 226, "12 M", 12, "Semibold", gold)
    line([(230.7, 233), (230.7, 251)], gold, 1)
    for n in range(0, 288, 12):
        dot(points[n], 1.65, "#758299")
    line(points, "#667891", 1.4)
    if i > 0:
        line(points[: i + 1], cyan, 2.1)
    dot(points[0], 3, bg, cyan)
    dot(points[-1], 3, bg, cyan)
    label(34, 78, "Start", 13, "Semibold", muted)
    label(34, 405, "End", 13, "Semibold", muted)
    dot(points[i], 9, "#4d3d31", gold, 0.7)
    dot(points[i], 4.25, gold)
    line([(24, 432), (328, 432)])
    vals = [
        ("Radius", f"{row[2]:.1f} M"),
        ("Local speed", f"{np.hypot(row[5], row[6]):.3f} c"),
        ("Proper time", f"{row[1]:+.1f} M"),
    ]
    for j, (title, txt) in enumerate(vals):
        label(24, 458 + 34 * j, title, 15, "Regular", muted)
        label(328, 458 + 34 * j, txt, 18, "Semibold", ink, "rm")
    label(24, 558, "Side projection   /   G = c = 1", 12, "Regular", muted)
    return im.resize((W, H), Image.Resampling.LANCZOS)


Path("panel").mkdir(exist_ok=True)
for i in range(len(path)):
    render(i).save(f"panel/{i:04d}.ppm")
