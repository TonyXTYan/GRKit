#!/usr/bin/env python3
"""Independent 40-digit reference values for GRKit's Schwarzschild null geodesics.

Writes oracle/oracle.csv (m = 1, geometrised units, times as c·t). Each value is computed here with mpmath's
tanh-sinh quadrature straight from the geodesic equations, with none of GRKit's closed forms or root
formulae; where a closed form exists (Darwin's deflection in Legendre integrals) it is computed too and the
script stops if the two routes disagree beyond 1e-25. The Rust tests read the CSV and compare.

    (dr/dλ)² = E² − (1 − 2m/r) L²/r²,  b = L/E
    dφ/dr = b / (r² √F(r)),   c dt/dr = 1 / ((1 − 2m/r) √F(r)),   F(r) = 1 − b²(1 − 2m/r)/r²

Run: python3 oracle/oracle_check.py           (rewrite the CSV)
     python3 oracle/oracle_check.py --check   (recompute and compare with the CSV in the repository)
"""
import sys, csv, os
from mpmath import mp, mpf, sqrt, quad, pi, cos, acos, asin, ellipk, ellipf, findroot, polyroots, linspace, inf

mp.dps = 40
M = mpf(1)
BC = 3 * sqrt(3) * M


def F(r, b):
    return 1 - b**2 * (1 - 2 * M / r) / r**2


def periapsis(b):
    # largest root of r³ − b² r + 2 m b² = 0
    r0 = 2 * b / sqrt(3) * cos(acos(-3 * sqrt(3) * M / b) / 3)  # trigonometric root, then polished
    return findroot(lambda r: r**3 - b**2 * r + 2 * M * b**2, r0)


def from_periapsis(b, r, kind):
    """∫ from r_p to r of dφ (kind 'phi') or c dt (kind 't').

    With r = r_p + s², r³F(r) = G(r) = r³ − b²r + 2mb² = s²(3r_p² − b² + 3r_p s² + s⁴) exactly (G(r_p) = 0), so
    dr/√F = 2 r^{3/2} ds / √(3r_p² − b² + 3r_p s² + s⁴): no end singularity and nothing cancels.
    """
    rp = periapsis(b)
    a0 = 3 * rp**2 - b**2
    def g(s):
        x = rp + s * s
        k = b / x**2 if kind == "phi" else 1 / (1 - 2 * M / x)
        return 2 * k * x * sqrt(x) / sqrt(a0 + 3 * rp * s * s + s**4)
    if r == inf:
        return quad(g, [0, 1, 10, 100, inf])
    top = sqrt(max(r - rp, 0))
    return quad(g, [0, top] if top <= 1 else [0, 1, top])


def between(b, r1, r2, kind):
    """Monotone leg r1 → r2 with no turning point (F > 0 throughout)."""
    def g(x):
        k = b / x**2 if kind == "phi" else 1 / (1 - 2 * M / x)
        return k / sqrt(F(x, b))
    return quad(g, [r1, r2])


def below_apoapsis(b, r, kind):
    """∫ from r up to the apoapsis r_a < 3m of a ray with b > b_c inside the photon sphere, dφ or c dt.

    r_a is the middle root of r³ − b²r + 2mb². With r = r_a − s², r³F(r) = s²(b² − 3r_a² + 3r_a s² − s⁴) exactly.
    """
    ra = sorted(mp.re(x) for x in polyroots([1, 0, -b**2, 2 * M * b**2], maxsteps=200, extraprec=200))[1]
    def g(s):
        x = ra - s * s
        k = b / x**2 if kind == "phi" else 1 / (1 - 2 * M / x)
        return 2 * k * x * sqrt(x) / sqrt(b**2 - 3 * ra**2 + 3 * ra * s * s - s**4)
    return quad(g, linspace(0, sqrt(ra - r), 9))


def launch_inside(r0, sin_psi, end, up, kind):
    """A static observer's ray from end < r0 < 3m, cos ψ > 0 if up: its azimuth, or time, to where it ends."""
    b = r0 * sin_psi / sqrt(1 - 2 * M / r0)
    if b > BC:
        down, first = below_apoapsis(b, end, kind), below_apoapsis(b, r0, kind)
        return down + first if up else down - first
    if up:
        cuts = [r0, 3 * M - (3 * M - r0) / 100, 3 * M, 3 * M + mpf("0.01"), 4 * M, 10 * M, inf]
        return quad(lambda x: b / x**2 / sqrt(F(x, b)), cuts)
    return quad(lambda x: (b / x**2 if kind == "phi" else 1 / (1 - 2 * M / x)) / sqrt(F(x, b)), linspace(end, r0, 9))


def deflection(b):
    return 2 * from_periapsis(b, inf, "phi") - pi


def darwin(b):
    p = periapsis(b)
    q = sqrt((p - 2 * M) * (p + 6 * M))
    k2 = (q - p + 6 * M) / (2 * q)
    z = asin(sqrt((q - p + 2 * M) / (q - p + 6 * M)))
    return 4 * sqrt(p / q) * (ellipk(k2) - ellipf(z, k2)) - pi


def image_b(re, ro, target, turning):
    near, far = min(re, ro), max(re, ro)
    if turning:
        f = lambda b: from_periapsis(b, re, "phi") + from_periapsis(b, ro, "phi") - target
        b_edge = near / sqrt(1 - 2 * M / near)
        return findroot(f, (BC * (1 + mpf(10) ** -20), b_edge * (1 - mpf(10) ** -20)), solver="anderson")
    f = lambda b: between(b, near, far, "phi") - target
    b_edge = near / sqrt(1 - 2 * M / near)
    return findroot(f, (mpf(10) ** -20, b_edge * (1 - mpf(10) ** -20)), solver="anderson")


def rows():
    out = []
    # GR-01: deflection from infinity to infinity
    for tag, b in [("1e-3", BC * (1 + mpf("1e-3"))), ("1e-6", BC * (1 + mpf("1e-6")))]:
        out.append(("GR-01", "deflection", f"b=b_c(1+{tag})", b, "", "", deflection(b)))
    for b in ["5.3", "6", "8", "10", "20", "30", "100", "1000", "1e4", "1e5"]:
        b = mpf(b)
        a = deflection(b)
        d = darwin(b)
        assert abs(a - d) < mpf(10) ** -25 * max(1, abs(a)), (b, a, d)
        out.append(("GR-01", "deflection", f"b={b}", b, "", "", a))
    # GR-02: azimuth swept from periapsis
    for b, r in [("6", "50"), ("10", "20"), ("10", "1e4"), ("100", "300")]:
        b, r = mpf(b), mpf(r)
        out.append(("GR-02", "sweep_from_periapsis", f"b={b} r={r}", b, r, "", from_periapsis(b, r, "phi")))
    # GR-03: coordinate time c·t from periapsis
    for b, r in [("6", "100"), ("10", "1000"), ("100", "1e4"), ("1e3", "1e5")]:
        b, r = mpf(b), mpf(r)
        out.append(("GR-03", "time_from_periapsis", f"b={b} r={r}", b, r, "", from_periapsis(b, r, "t")))
    # GR-04/05: captured and monotone legs (no turning point)
    for b, r1, r2 in [("4", "3", "30"), ("5", "2.5", "10"), ("0", "3", "100"), ("8", "12", "40")]:
        b, r1, r2 = mpf(b), mpf(r1), mpf(r2)
        out.append(("GR-04", "sweep_between", f"b={b} r={r1}..{r2}", b, r1, r2, between(b, r1, r2, "phi")))
        out.append(("GR-05", "time_between", f"b={b} r={r1}..{r2}", b, r1, r2, between(b, r1, r2, "t")))
    # GR-06: images between static points (impact parameter of each)
    for re, ro, dphi, order in [("30", "30", "3", 0), ("30", "30", "3", 1), ("10", "1000", "0.5", 0),
                                ("1000", "10", "0.5", 1), ("8", "100", "1", 2)]:
        re, ro, dphi = mpf(re), mpf(ro), mpf(dphi)
        target = 2 * pi * ((order + 1) // 2) + (dphi if order % 2 == 0 else -dphi)
        near = min(re, ro)
        b_edge = near / sqrt(1 - 2 * M / near)
        edge = from_periapsis(b_edge, max(re, ro), "phi")
        b = image_b(re, ro, target, target > edge)
        out.append(("GR-06", "image_b", f"r_e={re} r_o={ro} dphi={dphi} order={order}", re, ro,
                    f"{dphi}:{order}", b))
    # GR-07/08: launches from inside the photon sphere. sin ψ is exact in binary; b_c is at sin ψ = b_c √(1−2/r)/r,
    # 0.9295 at r = 2.5, 0.5353 at 2.125 and 0.9990 at 2.9375. The end is the horizon, or a surface at 2.0625.
    for r0, sin_psi in [("2.5", "0"), ("2.5", "0.5"), ("2.5", "0.875"), ("2.5", "0.9296875"), ("2.5", "0.96875"), ("2.125", "0.5"),
                        ("2.125", "0.75"), ("2.9375", "0.75"), ("2.9375", "0.9990234375")]:
        r0, sin_psi = mpf(r0), mpf(sin_psi)
        captured = r0 * sin_psi / sqrt(1 - 2 * M / r0) > BC
        for up in (True, False):
            way = "out" if up else "in"
            at = f"r={r0} sin_psi={sin_psi} {way}"
            out.append(("GR-07", f"launch_sweep_{way}", at, r0, sin_psi, 2 * M, launch_inside(r0, sin_psi, 2 * M, up, "phi")))
            if captured or not up:
                end = mpf("2.0625")
                out.append(("GR-08", f"launch_time_{way}", f"{at} surface={end}", r0, sin_psi, end, launch_inside(r0, sin_psi, end, up, "t")))
    return out


def fmt(x):
    return mp.nstr(x, 30, min_fixed=-5, max_fixed=5) if not isinstance(x, str) else x


def main():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "oracle.csv")
    new = [(i, q, label, fmt(a), fmt(b), fmt(c), mp.nstr(v, 30)) for i, q, label, a, b, c, v in rows()]
    if "--check" in sys.argv:
        with open(path) as f:
            old = [tuple(r) for r in csv.reader(l for l in f if not l.startswith("#"))][1:]
        bad = [(o, n) for o, n in zip(old, new) if abs(mpf(o[6]) - mpf(n[6])) > mpf(10) ** -25 * max(1, abs(mpf(n[6])))]
        if bad or len(old) != len(new):
            print("MISMATCH", bad, len(old), len(new))
            sys.exit(1)
        print(f"oracle.csv agrees: {len(new)} rows")
        return
    with open(path, "w", newline="") as f:
        f.write("# Generated by oracle/oracle_check.py (mpmath, 40 digits, m = 1, times as c·t). Do not edit by hand.\n")
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["id", "quantity", "label", "a", "b", "c", "value"])
        w.writerows(new)
    print(f"wrote {path}: {len(new)} rows")


if __name__ == "__main__":
    main()
