#!/usr/bin/env python3
"""Independent high-precision reference values for grkit-metric.

Every row is computed here by a route different from the crate's:
deflection angles by direct quadrature of the orbit integral (mpmath
tanh-sinh, 40 digits), not by integrating Hamilton's equations; ISCOs by
high-precision numerical differentiation of the circular-orbit energy written
out from the metric functions, not by dual numbers or by the closed-form
polynomials in the crate; the Kerr radial Mino period by quadrature between
the roots of R(r).

Run: python3 oracle.py > oracle.csv   (needs mpmath; sympy for one check)
Units: G = c = M = 1 unless the row says otherwise.
"""
import mpmath as mp

mp.mp.dps = 40
rows = []


def row(rid, metric, qty, params, value, how):
    value = mp.re(value)
    p = ";".join(f"{k}={v}" for k, v in params.items())
    rows.append(f"{rid},{metric},{qty},{p},{mp.nstr(value, 20)},{how}")


def deflate(c, z):
    """Divide polynomial c (highest power first) by (r - z)."""
    out = [c[0]]
    for x in c[1:-1]:
        out.append(x + out[-1] * z)
    return out


# --- Kerr-Newman equatorial light deflection (Q=0: Kerr; a=0: RN) --------
# E = 1, b = L/E. R(r) = (r^2+a^2-a b)^2 - Delta (b-a)^2,
# dphi/dr = [(b-a) + a (r^2+a^2-a b)/Delta] / sqrt(R).
def kn_deflection(a, q, b):
    a, q, b = mp.mpf(a), mp.mpf(q), mp.mpf(b)
    D = lambda r: r * r - 2 * r + a * a + q * q
    R = lambda r: (r * r + a * a - a * b) ** 2 - D(r) * (b - a) ** 2
    # largest real root of the quartic R
    coeffs = mp.taylor(R, 0, 4)[::-1]
    roots = [z.real for z in mp.polyroots(coeffs, maxsteps=200, extraprec=200) if abs(z.imag) < mp.mpf(10) ** -25]
    r0 = max(roots)
    r0 = mp.findroot(R, r0)
    num = lambda r: (b - a) + a * (r * r + a * a - a * b) / D(r)
    q3 = deflate(coeffs, r0)  # R(r) = (r - r0) q3(r)
    f = lambda s: 2 * num(r0 + s * s) / mp.sqrt(mp.polyval(q3, r0 + s * s))
    dphi = 2 * mp.quad(f, [0, 1, 10, mp.inf])
    return abs(dphi) - mp.pi, r0


i = 0
for a, q in [(0, 0), (0.5, 0), (0.9, 0), (0.99, 0), (0, 0.5), (0, 0.9), (0.5, 0.5)]:
    for b in [8, 20, 100, -8, -20, -100]:
        if a == 0 and b < 0:
            continue
        al, r0 = kn_deflection(a, q, b)
        i += 1
        name = "Kerr" if q == 0 else ("ReissnerNordstrom" if a == 0 else "KerrNewman")
        row(f"GRM-D{i:02d}", name, "equatorial_deflection", {"m": 1, "a": a, "q": q, "b": b}, al, "mpmath quadrature of orbit integral")

# --- Ellis wormhole deflection: quadrature vs 2K(b0/b) - pi --------------
for j, bs in enumerate(["1.1", "2", "10"]):
    b = mp.mpf(bs)
    # 2 * int_0^{1/b} b du / (sqrt(1-u^2) sqrt(1-b^2 u^2)), b0 = 1 (u = 1/areal radius)
    f = lambda t: 2 * b * (mp.cos(t) / b) / (mp.sqrt(1 - (mp.sin(t) / b) ** 2) * mp.cos(t))
    quad = mp.quad(f, [0, mp.pi / 2]) - mp.pi
    closed = 2 * mp.ellipk((1 / b) ** 2) - mp.pi
    assert abs(quad - closed) < mp.mpf(10) ** -30, (quad, closed)
    # independent: direct l-integral
    l0 = mp.sqrt(b * b - 1)
    # l = l0 + s^2; 1 - b^2/C = (l - l0)(l + l0)/C with C = l^2 + 1
    g = lambda s: 2 * b / (mp.sqrt((l0 + s * s) ** 2 + 1) * mp.sqrt(2 * l0 + s * s))
    direct = 2 * mp.quad(g, [0, 1, 10, mp.inf]) - mp.pi
    assert abs(direct - closed) < mp.mpf(10) ** -25, (direct, closed)
    row(f"GRM-W{j+1:02d}", "EllisWormhole", "deflection", {"b0": 1, "b": bs}, direct, "mpmath quadrature in l; equals 2K(b0/b)-pi to 1e-25")

# --- ISCOs by numerical differentiation of E(r) at 40 digits --------------
# Equatorial circular orbits from metric functions gtt, gtp, gpp(r):
def circ_E(gtt, gtp, gpp, r, pro):
    d = lambda f: mp.diff(f, r)
    tt, tp, pp = d(gtt), d(gtp), d(gpp)
    s = mp.sqrt(tp * tp - tt * pp) * (1 if pro else -1)
    w = (-tp + s) / pp
    n = gtt(r) + 2 * gtp(r) * w + gpp(r) * w * w
    return -(gtt(r) + gtp(r) * w) / mp.sqrt(-n)


def kn_funcs(a, q):
    a, q = mp.mpf(a), mp.mpf(q)
    w = lambda r: 2 * r - q * q
    gtt = lambda r: -(1 - w(r) / (r * r))
    gtp = lambda r: -a * w(r) / (r * r)
    gpp = lambda r: r * r + a * a + a * a * w(r) / (r * r)
    return gtt, gtp, gpp


def isco(funcs, pro, guess):
    gtt, gtp, gpp = funcs
    E = lambda r: circ_E(gtt, gtp, gpp, r, pro)
    g = lambda r: mp.diff(E, r)
    # scan outward from `guess` (a radius just outside the photon orbit) for
    # the first sign change of dE/dr from - to +
    lo = mp.mpf(guess)
    while True:
        hi = lo * mp.mpf("1.02")
        if g(lo) < 0 < g(hi):
            break
        lo = hi
    for _ in range(140):  # bisection: slow but unconditional
        mid = (lo + hi) / 2
        if g(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


k = 0
for a, q, pro, guess in [(0.5, 0.5, True, 2.6), (0.5, 0.5, False, 4.0), (0, 0.5, True, 3.0), (0.9, 0, True, 1.8), (0.9, 0, False, 4.0)]:
    k += 1
    r = isco(kn_funcs(a, q), pro, guess)
    name = "Kerr" if q == 0 else ("ReissnerNordstrom" if a == 0 else "KerrNewman")
    row(f"GRM-I{k:02d}", name, "isco", {"m": 1, "a": a, "q": q, "prograde": int(pro)}, r, "40-digit numerical d E/dr")

for lam in [1e-4, 5e-4]:
    k += 1
    L = mp.mpf(lam)
    f = lambda r: 1 - 2 / r - L * r * r / 3
    r = isco((lambda r: -f(r), lambda r: mp.mpf(0), lambda r: r * r), True, 3.3)
    row(f"GRM-I{k:02d}", "Kottler", "isco", {"m": 1, "lambda": lam}, r, "40-digit numerical d E/dr")

# --- Kerr bound orbit: radial Mino period between turning points ---------
a, E, Lz, C = mp.mpf("0.9"), mp.mpf("0.96"), mp.mpf("2.9"), mp.mpf("5")
D = lambda r: r * r - 2 * r + a * a
R = lambda r: (E * (r * r + a * a) - a * Lz) ** 2 - D(r) * (r * r + (Lz - a * E) ** 2 + C)
coeffs = mp.taylor(R, 0, 4)[::-1]
roots = sorted([z.real for z in mp.polyroots(coeffs, maxsteps=200, extraprec=200) if abs(z.imag) < mp.mpf(10) ** -25], reverse=True)
r1, r2 = roots[0], roots[1]
# substitution r = (r1+r2)/2 - (r1-r2)/2 cos(chi) removes the endpoint singularities
per = 2 * mp.quad(lambda chi: ((r1 - r2) / 2 * mp.sin(chi)) / mp.sqrt(R((r1 + r2) / 2 - (r1 - r2) / 2 * mp.cos(chi))), [0, mp.pi])
row("GRM-M01", "Kerr", "mino_radial_period", {"m": 1, "a": 0.9, "E": 0.96, "L": 2.9, "Q": 5, "mu2": 1}, mp.re(per), "mpmath quadrature between roots of R")
row("GRM-M02", "Kerr", "apoapsis", {"m": 1, "a": 0.9, "E": 0.96, "L": 2.9, "Q": 5, "mu2": 1}, r1, "largest root of R")
row("GRM-M03", "Kerr", "periapsis", {"m": 1, "a": 0.9, "E": 0.96, "L": 2.9, "Q": 5, "mu2": 1}, r2, "second root of R")

# --- symbolic check of the Kottler and RN ISCO polynomials (sympy) -------
try:
    import sympy as sp
    r, M, Lm, Q = sp.symbols("r M Lambda Q", positive=True)
    for f, poly in [
        (1 - 2 * M / r - Lm * r**2 / 3, M * (r - 6 * M) + 5 * Lm * M * r**3 - sp.Rational(4, 3) * Lm * r**4),
        (1 - 2 * M / r + Q**2 / r**2, M * r**3 - 6 * M**2 * r**2 + 9 * M * Q**2 * r - 4 * Q**4),
    ]:
        L2 = r**3 * sp.diff(f, r) / (2 * f - r * sp.diff(f, r))
        num = sp.numer(sp.together(sp.diff(L2, r)))
        ratio = sp.simplify(sp.factor(num) / poly)
        assert sp.diff(ratio, M) == 0 or ratio.free_symbols <= {r}, ratio
        print(f"# sympy: dL2/dr numerator / crate polynomial = {ratio}", flush=True)
except ImportError:
    print("# sympy missing: polynomial check skipped")

print("id,metric,quantity,params,value,how")
print("\n".join(rows))
