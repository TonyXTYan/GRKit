"""Writes wolfram/references.wl: a few of the kit's own numbers, as exact fractions, for elliptic.wl to compare with."""
import random

import cas


def exact(x):
    n, d = float(x).as_integer_ratio()
    return str(n) if d == 1 else f"{n}/{d}"


def write():
    cas.build_probe()
    r = random.Random("references 2026-12-23")
    logu = lambda a, b: cas.logu(r, a, b)
    calls = {
        "num.rf": [[logu(-3, 3) for _ in range(3)] for _ in range(6)],
        "ell.rj": [[logu(-2, 2) for _ in range(3)] + [logu(0, 2)] for _ in range(6)],
        "num.k": [[r.uniform(-20, 0.99)] for _ in range(6)],
        "num.f": [[r.uniform(0.1, 1.5), r.uniform(-20, 0.99)] for _ in range(6)],
    }
    out = {k: [[*a, *v[:1]] for a, v in zip(rows, cas.kitf(k, rows))] for k, rows in calls.items()}
    rows = []
    for _ in range(6):
        mc = r.uniform(0.02, 0.98)
        rows.append([1 - mc, mc, r.uniform(0.2, 1.2), 0.5, 0.5, 0.5])
    got = cas.kitf("ell.jac", rows)
    for i, name in enumerate(("sn", "cn", "dn")):
        out[name] = [[a[0], a[2], g[1 + i]] for a, g in zip(rows, got)]
    path = cas.HERE / "wolfram" / "references.wl"
    with open(path, "w", encoding="utf-8") as f:
        f.write("(* The kit's own numbers, exactly: {arguments ..., value}. Written by `python3 oracle/cas/run.py --references`. *)\n<|\n")
        f.write(",\n".join(f'"{k}" -> {{\n  ' + ",\n  ".join("{" + ", ".join(map(exact, v)) + "}" for v in rows) + "}" for k, rows in out.items()))
        f.write("\n|>\n")
    print("wrote", path)
