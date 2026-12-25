#!/usr/bin/env python3
"""The intro's formulas and its name, as outlines: pdflatex sets them, pdftocairo gives their shapes, and this puts them in apple.js,
between the marks LETTERS. Run it after changing one: python3 site/intro/letters.py (needs pdflatex and Poppler)."""
import re, subprocess, tempfile
from pathlib import Path

SET = {  # name: (size of an em in points, LaTeX)
    "g": (9.96264, r"$\color{gold}g\color{ink}=9.8\,\mathrm{m/s^2}$"),
    "geodesic": (9.96264, r"$\ddot x^\mu+{\color{red}\Gamma}^\mu_{\alpha\beta}\,\dot x^\alpha\dot x^\beta=0$"),
    "metric": (9.96264, r"$\begin{aligned}ds^2={}&-c^2\,dt^2+d\ell^2\\[2pt]&{}+{\color{blue}r(\ell)}^2\,d\Omega^2\end{aligned}$"),
    "name": (24.78710, r"\Huge GRKit"),
    "address": (9.96264, r"\texttt{github.com/TonyXTYan/GRKit}"),
}
HEAD = r"\documentclass{article}\usepackage{amsmath,xcolor}\pagestyle{empty}\definecolor{ink}{rgb}{0,0,0}\definecolor{gold}{rgb}{1,1,0}\definecolor{red}{rgb}{1,0,0}\definecolor{blue}{rgb}{0,0,1}\begin{document}\noindent "
COLOURS = {(0, 0, 0): "INK", (100, 100, 0): "GOLD", (100, 0, 0): "RED", (0, 0, 100): "BLUE"}


def outlines(em, tex):
    """Every letter as [colour, path], in thousandths of an em, from the left end and the first baseline."""
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "a.tex").write_text(HEAD + tex + r"\end{document}")
        subprocess.run(["pdflatex", "-interaction=batchmode", "a.tex"], cwd=d, check=True, stdout=subprocess.DEVNULL)
        subprocess.run(["pdftocairo", "-svg", "a.pdf", "a.svg"], cwd=d, check=True)
        svg = (Path(d) / "a.svg").read_text()
    shapes = dict(re.findall(r'<g id="(glyph-\d+-\d+)">\s*<path d="([^"]*)"', svg))
    placed = []
    for colour, inside in re.findall(r'<g fill="rgb\(([^)]*)\)"[^>]*>(.*?)</g>', svg, re.S):
        name = COLOURS[tuple(round(float(x.strip(" %"))) for x in colour.split(","))]
        placed += [(name, shapes[g], float(x), float(y)) for g, x, y in re.findall(r'href="#(glyph-\d+-\d+)" x="([\d.]+)" y="([\d.]+)"', inside)]
    x0, y0 = min(p[2] for p in placed), placed[0][3]
    out = []
    for name, d, x, y in placed:
        text, k = "", 0
        for t in re.sub(r"M [-\d. ]+$", "", d.strip()).split():
            if t.isalpha():
                text, k = text + t, 0
            else:
                v = float(t) + (y - y0 if k % 2 else x - x0)
                text, k = text + ("" if text[-1].isalpha() else " ") + str(round(1000 * v / em)), k + 1
        out.append((name, text))
    return out


here = Path(__file__).parent / "apple.js"
old = here.read_text()
new = "const LETTERS = {\n" + "".join(f"  {n}: [\n" + "".join(f"    [{c}, '{d}'],\n" for c, d in outlines(*v)) + "  ],\n" for n, v in SET.items()) + "};\n"
here.write_text(re.sub(r"(// LETTERS, from letters.py\n).*?(// LETTERS end\n)", lambda m: m[1] + new + m[2], old, flags=re.S))
