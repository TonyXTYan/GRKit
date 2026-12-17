#!/usr/bin/env python3
"""Plot docs/lensing-vs-patch/{deflection,ring}.csv (from the grkit-match `compare` example) as
docs/lensing-vs-patch/error.png: how far SRKit's gravity patch and the first-order (Born) bend are from exact
Schwarzschild light. Run from the repository root after the example."""
import csv, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = sys.argv[1] if len(sys.argv) > 1 else "docs/lensing-vs-patch"
PATCH, BORN, INK, MUTED, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e5e5e5"


def read(name):
    with open(f"{d}/{name}") as f:
        return list(csv.DictReader(f))


fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.2), constrained_layout=True)
for ax in (a, b):
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.grid(True, which="major", color=GRID, linewidth=0.8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelcolor=INK)
    ax.axhline(0.01, color=MUTED, linewidth=1, linestyle=(0, (4, 3)))

rows = read("deflection.csv")
x = [float(r["b_over_m"]) for r in rows]
gr = [float(r["gr"]) for r in rows]
for key, col, lab in (("patch", PATCH, "patch, traced exactly"), ("born", BORN, "first order, 4m/b")):
    y = [abs(float(r[key]) - g) / g for r, g in zip(rows, gr)]
    a.plot(x, y, color=col, linewidth=2, label=lab)
a.axvline(27 ** 0.5, color=MUTED, linewidth=1)
a.text(12.3, 2e-3, "photon sphere\nb = 3√3 m", color=MUTED, fontsize=8)
a.axvline(11.18, color=MUTED, linewidth=1, linestyle=":")
a.text(12.3, 0.3, "grazes a body\nof radius 10m", color=MUTED, fontsize=8)
a.text(1.2e4, 0.013, "1%", color=MUTED, fontsize=8)
a.set_xlabel("impact parameter b / m", color=INK)
a.set_ylabel("relative error of the bend", color=INK)
a.set_title("Bend of a ray from infinity", color=INK, fontsize=11, loc="left")
a.legend(frameon=False, labelcolor=INK, fontsize=9, loc="lower left")

rows = [r for r in read("ring.csv") if r["gr"] != "NaN"]
x = [float(r["rho_o_over_m"]) for r in rows]
gr = [float(r["gr"]) for r in rows]
for key, col, lab in (("patch", PATCH, "patch, traced exactly"), ("born", BORN, "first order, (2m/D) cot(θ/2)")):
    y = [abs(float(r[key]) - g) / g for r, g in zip(rows, gr)]
    b.plot(x, y, color=col, linewidth=2, label=lab)
b.text(4e6, 0.013, "1%", color=MUTED, fontsize=8)
b.set_xlabel("observer's isotropic radius ρ_o / m", color=INK)
b.set_ylabel("relative error of the Einstein-ring angle", color=INK)
b.set_title("Near field: ring seen by an observer at ρ_o", color=INK, fontsize=11, loc="left")
b.legend(frameon=False, labelcolor=INK, fontsize=9, loc="lower left")

for ax in (a, b):
    ax.set_ylim(1e-5, 1.5)
fig.savefig(f"{d}/error.png", dpi=150, facecolor="white")
print(f"wrote {d}/error.png")
