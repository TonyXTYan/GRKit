#!/usr/bin/env python3
"""Thins the coastlines of Natural Earth (public domain, 1:50 million) out for the globe of the wave lab: writes crates/grkit-web/data/land.txt.

    curl -LO https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_50m_land.geojson
    python3 tools/coastlines.py ne_50m_land.geojson

One closed ring to a line, longitude and latitude in turn, in hundredths of a degree. No point of the outline moves by more than TOLERANCE, and islands smaller than SMALL are left out.
"""
import json
import math
import pathlib
import sys

TOLERANCE = 0.12  # degrees on the ground
SMALL = 0.25  # square degrees


def thin(p, e):
    """Douglas and Peucker's rule."""
    if len(p) < 3:
        return p
    (x0, y0), (x1, y1) = p[0], p[-1]
    c = math.cos(math.radians(0.5 * (y0 + y1)))
    dx, dy = (x1 - x0) * c, y1 - y0
    l = math.hypot(dx, dy)
    best, at = -1.0, 0
    for i in range(1, len(p) - 1):
        ax, ay = (p[i][0] - x0) * c, p[i][1] - y0
        d = abs(ax * dy - ay * dx) / l if l > 1e-9 else math.hypot(ax, ay)
        if d > best:
            best, at = d, i
    return [p[0], p[-1]] if best <= e else thin(p[: at + 1], e)[:-1] + thin(p[at:], e)


sys.setrecursionlimit(10000)
rings = []
for f in json.load(open(sys.argv[1]))["features"]:
    g = f["geometry"]
    for poly in g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]:
        for ring in poly:
            c = math.cos(math.radians(sum(y for _, y, *_ in ring) / len(ring)))
            area = abs(0.5 * sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(ring, ring[1:]))) * c
            if area < SMALL:
                continue
            half = len(ring) // 2
            pts = [(p[0], p[1]) for p in ring]
            out = thin(pts[: half + 1], TOLERANCE)[:-1] + thin(pts[half:], TOLERANCE)
            rings.append([(round(100 * x), round(100 * y)) for x, y in out])
rings.sort(key=len, reverse=True)
out = pathlib.Path(__file__).parents[1] / "crates/grkit-web/data/land.txt"
out.write_text("".join(" ".join(f"{x} {y}" for x, y in r) + "\n" for r in rings))
print(len(rings), "rings,", sum(map(len, rings)), "points,", out.stat().st_size, "bytes")
