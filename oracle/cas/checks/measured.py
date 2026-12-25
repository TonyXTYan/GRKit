"""Measured holes, and the sign conventions: slopes of the closed forms, and curvature worked out from −g."""
import itertools

import mpmath as mp
import sympy as sp

from cas import check, kitf

from .curvature import I4, curvature, kerr_newman_u, ph_, r_, t_, u_

MEA, CNV, KN = "grkit-metric/measured.rs:", "grkit-metric/conventions.rs:", "grkit-metric/kerr_newman.rs:"


@check("MEA-1", "Horizon, ISCO and photon orbit of a hole with correlated mass and spin: slopes, curvatures, correlation",
       sympy=f"{MEA}from_spin {MEA}through", code=f"{MEA}from_spin {MEA}through {MEA}new")
def holes(t):
    M, x = sp.symbols("M chi", positive=True)
    root = lambda v: v**sp.Rational(1, 3)
    z1 = 1 + root(1 - x**2) * (root(1 + x) + root(1 - x))
    z2 = sp.sqrt(3 * x**2 + z1**2)
    forms = [M * (1 + sp.sqrt(1 - x**2)), M * (3 + z2 - sp.sqrt((3 - z1) * (3 + z1 + 2 * z2))),
             2 * M * (1 + sp.cos(sp.Rational(2, 3) * sp.acos(-x)))]
    # every one is M times a function of χ, so its slope along M at fixed χ is itself over M: the mass's relative error, whole
    for f in forms:
        t.zero("a length of the hole scales with M", M * sp.diff(f, M) - f)
    fns = [[sp.lambdify((M, x), g, "mpmath") for g in (f, sp.diff(f, M), sp.diff(f, x), sp.diff(f, M, x), sp.diff(f, x, 2))]
           for f in forms]
    rows = []
    for _ in range(40):
        m, chi = t.rng.uniform(0.5, 20), t.rng.uniform(0.05, 0.9)
        s1, s2, rho = 1e-3 * m, 1e-3 * (1 - chi), t.rng.uniform(-0.95, 0.95)
        rows.append((m, chi, s1 * s1, rho * s1 * s2, s2 * s2))
    for row, got in zip(rows, kitf("measured", rows)):
        S = mp.matrix([[row[2], row[3]], [row[3], row[4]]])
        J = []
        for i, fs in enumerate(fns):
            v, fm, fx, fmx, fxx = (f(mp.mpf(row[0]), mp.mpf(row[1])) for f in fs)
            j = mp.matrix([[fm, fx]])
            H = mp.matrix([[0, fmx], [fmx, fxx]]) * S
            sig = mp.sqrt((j * S * j.T)[0])
            J.append((j, sig))
            for name, g, w, tol, scale in (("value", got[3 * i], v, 1e-14, None), ("σ", got[3 * i + 1], sig, 1e-6, None),
                                           ("shift of the mean", got[3 * i + 2], (H[0, 0] + H[1, 1]) / 2, 1e-5, sig)):
                t.near(f"form {i}, {name}", g, w, tol, scale=scale)
        (a, sa), (b, sb) = J[0], J[1]
        t.near("correlation of horizon and ISCO", got[9], (a * S * b.T)[0] / (sa * sb), 1e-6, scale=1)


@check("CNV-1", "What each tensor does under g → −g, on Kerr–Newman; and the other two signs from their definitions",
       sympy=f"{CNV}sign {CNV}factor {CNV}from_signs", code=f"{CNV}sign {CNV}from_signs")
def signs(t):
    g, x = kerr_newman_u(), (t_, r_, u_, ph_)
    R, ric, gi, K = curvature(g, x)
    Rf, ricf, gif, Kf = curvature(-g, x)
    t.zero("g^μν flips", sum(sp.cancel(e)**2 for e in gi + gif))
    for k in itertools.product(I4, repeat=4):
        if k[2] < k[3] and R(*k) != 0:
            t.zero(f"R^ρ_σμν {k} stays", R(*k) - Rf(*k))
    t.zero("R_μν stays", sum(sp.cancel(e)**2 for e in ric - ricf))
    t.zero("the Kretschmann scalar stays", K - Kf)
    # S2 and S3, from the definitions: R^ρ_σμν carries S2 and R_μν = S2 S3 R^α_μαν; then G = R_μν − ½Rg against S3·8πT
    s1, s2, s3 = sp.symbols("S1 S2 S3")
    one = {s1**2: 1, s2**2: 1, s3**2: 1}
    ricci = (s2 * s3) * s2                                                   # times GRKit's
    scalar = s1 * ricci
    red = lambda e: sp.expand(e).subs(one)
    table = {"Riemann": s2, "RiemannLowered": s1 * s2, "Ricci": red(ricci), "RicciScalar": red(scalar), "Metric": s1}
    t.zero("G_μν: both terms carry the same sign, S3", red(table["RicciScalar"] * s1) - table["Ricci"])
    t.zero("which is Einstein's equation's own", table["Ricci"] - s3)
    rows = [tuple(map(float, k)) for k in itertools.product((1, -1), repeat=3)]
    for row, got in zip(rows, kitf("signs", rows)):
        at = dict(zip((s1, s2, s3), row))
        for (name, e), v in zip(table.items(), got):
            t.true(f"{name} in {row}: {v}", v == float(sp.sympify(e).subs(at)))
