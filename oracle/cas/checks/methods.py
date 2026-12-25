"""The methods that replaced searches and iterations: roots without derivatives, Jacobi functions and complete integrals
from arithmetic-geometric means, disc radii in closed form, panels sized by singularities, images of high order."""
import functools
import math
import re
from fractions import Fraction

import mpmath as mp
import sympy as sp

from cas import HERE, ball, check, kit, kitf, logu

NUM, PREC, REN = "grkit-num/lib.rs:", "grkit-prec/ell.rs:", "grkit-render/kerr/ell.rs:"
RAY, DISC, QU, SCH = "grkit-render/kerr/ray.rs:", "grkit-render/kerr/disc.rs:", "grkit-render/kerr/quad.rs:", "grkit-schwarzschild/lib.rs:"
R = sp.Rational


@check("NUM-6", "A root without derivatives (Chandrupatla)", sympy=f"{NUM}root", code=f"{NUM}root")
def root(t):
    a, b, c, fa, fb, fc = sp.symbols("a b c f_a f_b f_c")
    # the parabola x(f) through the three points, at f = 0
    x0 = a * fb * fc / ((fa - fb) * (fa - fc)) + b * fa * fc / ((fb - fa) * (fb - fc)) + c * fa * fb / ((fc - fa) * (fc - fb))
    s = fa / (fb - fa) * fc / (fb - fc) + (c - a) / (b - a) * fa / (fc - fa) * fb / (fc - fb)
    t.zero("the step", a + s * (b - a) - x0)
    # in ξ = (x − x_b)/(x_c − x_b), φ = (f − f_b)/(f_c − f_b) it runs through (0, 0), (1, 1) and the newest point (φ₀, ξ₀).
    # It is one-to-one on [0, 1] when its slope is positive at both ends, which is the kit's test, as φ₀² − φ₀ < 0
    f, f0, x = sp.symbols("phi phi0 xi0")
    k = (x - f0) / (f0**2 - f0)
    par = k * f**2 + (1 - k) * f
    t.zero("through the newest point", par.subs(f, f0) - x)
    t.zero("slope at 0", sp.diff(par, f).subs(f, 0) * (f0**2 - f0) - (f0**2 - x))
    t.zero("slope at 1", sp.diff(par, f).subs(f, 1) * (f0**2 - f0) - ((1 - f0)**2 - (1 - x)))
    Rg, rows, want = t.rng, [], []
    for i in range(900):
        k = i % 9
        p = Rg.uniform(0.2, 5)
        lo, hi = -Rg.uniform(0, 3), 5 + logu(Rg, 0, 2)
        if k == 0:
            w = mp.cbrt(mp.mpf(p))
        elif k == 1:
            w = mp.log(mp.mpf(p))
            lo -= 2
        elif k == 2:
            lo, hi, w = 1e-9, 400.0, mp.exp(mp.mpf(p))
        elif k == 5:
            lo, w = 1e-6, 1 / mp.mpf(p)
        elif k == 6:
            w = mp.mpf(p) + mp.mpf(0.1)**2                               # not a number below p
        else:
            w = mp.mpf(p)
        rows.append([float(k), p, *((lo, hi) if Rg.random() < 0.5 else (hi, lo))])
        want.append(w)
    most = [0] * 9
    for v, w, g in zip(rows, want, kitf("num.root", rows)):
        k = int(v[0])
        most[k] = max(most[k], int(g[1]))
        # a flat function is 0 to rounding over a stretch: (x − p)⁹ underflows within 1e-36, so only the others are hard to miss
        t.near(f"root {v}", g[0], w, 1e-15 + (4e-16 / abs(float(w)) if k in (1, 6) else 0))
    t.true("evaluations stay bounded", max(most) <= 200)
    t.note("most evaluations: cube " + ", ".join(f"{n} {m}" for n, m in zip(("", "exp", "log", "arctan", "ninth power", "1/x", "√ with no value on one side", "a jump", "tanh"), most)).lstrip())


@check("NUM-7", "DOP853: every order condition of the pair, and the compiled step", sympy="grkit-metric/ode.rs:integrate_high_order",
       code="grkit-metric/ode.rs:integrate_high_order")
def dop853(t):
    text = (HERE.parents[1] / "crates/grkit-metric/src/dop853.rs").read_text().split("#[cfg(test)]")[0]
    rows = [{int(s): Fraction(c) for s, c in re.findall(r"\(\s*(\d+),\s*(-?[\d.]+)\s*,?\s*\)", b)} for b in re.findall(r"&\[(.*?)\]", text, re.S)]
    A, e5, e3 = [{}, *rows[:12]], rows[12], rows[13]

    @functools.lru_cache(None)
    def trees(n):
        """The rooted trees of n vertices: each the sorted branches at its root."""
        def forests(left, most):
            if left == 0:
                yield ()
            for k in range(min(left, most), 0, -1):
                for u in trees(k):
                    for rest in forests(left - k, k):
                        yield (u, *rest)
        return sorted({tuple(sorted(w)) for w in forests(n - 1, n - 1)})

    size = lambda u: 1 + sum(map(size, u))
    gamma = lambda u: size(u) * math.prod(map(gamma, u))

    @functools.lru_cache(None)
    def stages(u):
        """Φᵢ of the tree, for each stage: Hairer, Nørsett & Wanner's (II.2.14), in exact fractions."""
        return [math.prod(sum(a * stages(w)[j] for j, a in row.items()) for w in u) for row in A]
    counts = []
    for name, w, order, want, tol in (("b", A[12], 8, 1, 5e-16), ("E5", e5, 5, 0, 3e-16), ("E3", e3, 3, 0, 1e-15)):
        n = 0
        for k in range(1, order + 1):
            for u in trees(k):
                off = sum(a * stages(u)[i] for i, a in w.items()) - Fraction(want, gamma(u))
                t.near(f"{name}, tree {u}", float(off), mp.mpf(0), tol, 1)
                n += 1
        counts.append(n)
    t.true(f"{counts} conditions", counts == [200, 17, 4])
    # the same pair one order up fails, so none of this holds by accident
    t.true("not of order 9", any(abs(sum(a * stages(u)[i] for i, a in A[12].items()) - Fraction(1, gamma(u))) > 1e-9 for u in trees(9)))
    # the compiled step against Taylor's method on the same equation: its error falls as h⁹
    f = lambda x, y: (y[1], -mp.sin(y[0]) + y[0] * y[1] / 2)
    falls = []
    for _ in range(9):
        y0 = [t.rng.uniform(-1.4, 1.4) for _ in range(2)]
        way = mp.odefun(f, 0, [mp.mpf(v) for v in y0], tol=mp.mpf(10)**-25)
        bad = []
        for h in (0.5, 0.25):
            o = kitf("high_order", [[*y0, h]])[0][3:6]
            t.true("one whole step", o[0] == h)
            true = way(h)
            bad.append(max(abs(mp.mpf(a) - b) for a, b in zip(o[1:], true)))
        falls.append(mp.log(bad[0] / bad[1], 2))
    mid = sorted(falls)[4]
    t.true(f"the error of a step falls as h^{mp.nstr(mid, 4)}, not h⁹", 8.4 < mid < 9.6)


@check("ELL-7", "Jacobi functions from the means, without arcsines", sympy=f"{REN}new {REN}sncndn {REN}sncndn_red")
def bulirsch(t):
    """Gauss's transformation (DLMF 22.7(i)): with a₁ = (a + b)/2, b₁ = √(ab), κ = (a − b)/(a + b),
    sin φ = (1 + κ) sin ψ/(1 + κ sin²ψ) turns dφ/√(a² cos²φ + b² sin²φ) into dψ/√(a₁² cos²ψ + b₁² sin²ψ)."""
    k, S, C, D, a1 = sp.symbols("k S C D a1", positive=True)            # S, C = sin ψ, cos ψ; D = √(1 − κ²S²)
    rel = [C**2 - 1 + S**2, D**2 - 1 + k**2 * S**2]
    red = lambda e: sp.reduced(sp.expand(sp.numer(sp.together(e))), rel, C, D, S, k, a1)[1]
    a, b = a1 * (1 + k), a1 * (1 - k)
    s0, c0 = (1 + k) * S / (1 + k * S**2), C * D / (1 + k * S**2)
    d0 = (1 - k * S**2) / (1 + k * S**2)
    t.zero("sin² + cos²", red(s0**2 + c0**2 - 1))
    t.zero("Δ² = cos² + (b/a)² sin²", red(c0**2 + (b / a)**2 * s0**2 - d0**2))
    t.zero("Δ₁ = D", red((a1**2 * C**2 + a * b * S**2) / a1**2 - D**2))
    ds = sp.diff(s0, S) * C                                              # d sin φ/dψ
    t.zero("the measure", red(ds / c0 / (a * d0) - 1 / (a1 * D)))
    # what the loop carries: T = a₁ cot ψ, D and cot ψ go to a cot φ, Δ and cot φ
    ct = C / S
    t.zero("t·d", red(a1 * ct * D - a * c0 / s0))
    t.zero("(b + x)/(a + x), x = a₁ cot²ψ", red((b + a1 * ct**2) / (a + a1 * ct**2) - d0))
    # the gap left after a level: a₁ − b₁ = (a − b)²/(8a₁) + ..., so a gap of 1e-8 leaves 1e-17
    e = sp.symbols("e")
    t.zero("the gap is squared", sp.series(1 - sp.sqrt((1 + e) * (1 - e)), e, 0, 4).removeO() - e**2 / 2)
    m = sp.symbols("m", positive=True)
    y = sp.symbols("y")
    t.zero("dn² = m' + m cn²", (1 - m) + m * (1 - y**2) - (1 - m * y**2))
    t.zero("sn from its cotangent", sp.simplify(1 / (1 + sp.cot(y)**2) - sp.sin(y)**2))


@check("ELL-8", "K and E from the mean, with their bounds", sympy=f"{PREC}agm {PREC}new", code=f"{PREC}agm {PREC}new")
def agm(t):
    # Gauss's transformation again: ∫dφ/√(a²c² + b²s²) does not change, and J = ∫√(a²c² + b²s²) dφ obeys 2J₁ = J + ab I
    k, S, C, D, a1 = sp.symbols("k S C D a1", positive=True)
    rel = [C**2 - 1 + S**2, D**2 - 1 + k**2 * S**2]
    red = lambda e: sp.reduced(sp.expand(sp.numer(sp.together(e))), rel, C, D, S, k, a1)[1]
    a, b = a1 * (1 + k), a1 * (1 - k)
    d0 = (1 - k * S**2) / (1 + k * S**2)
    # dφ = (a Δ/(a₁ D)) dψ, so J's integrand is (aΔ)²/(a₁D). The difference is the slope of something zero at both ends
    G = 2 * a1 * k * S * C * D / (1 + k * S**2)
    dG = sp.diff(G, S) * C - sp.diff(G, C) * S - sp.diff(G, D) * k**2 * S * C / D
    t.zero("2J₁ − J − ab I", red((2 * (a1 * D)**2 - (a * d0)**2 - a * b) / (a1 * D) + dG))
    A, B, I, J = sp.symbols("a_n b_n I J")
    J1 = (J + A * B * I) / 2
    t.zero("E's sum: 2(a₁²I − J₁) = (a²I − J) − ½c²I", 2 * (((A + B) / 2)**2 * I - J1) - ((A**2 * I - J) - (A**2 - B**2) / 2 * I))
    # the bounds
    t.zero("a − b = c²/(a + b), c² = a² − b²", (A - B) - (A**2 - B**2) / (A + B))
    t.zero("c₁ = c²/(4a₁)", (A - B) / 2 - (A**2 - B**2) / (4 * (A + B) / 2))
    n, tt = sp.symbols("n t", positive=True)
    t.zero("twice the first term left", 2 * 2**n * (tt / 2)**2 - 2**(n - 1) * tt**2)
    Rg = t.rng
    for w in (4, 8, 16):
        rows = [[w, "ellq", v] for v in (*(logu(Rg, -300, -1) for _ in range(12)), *(1 - logu(Rg, -15.9, -0.5) for _ in range(12)),
                                          *(Rg.uniform(0, 1) for _ in range(12)), 5e-324, 1 - 2.0**-53, 0.0, 0.5)]
        with mp.workdps(20 * w + 660):
            eps = mp.mpf(10)**(-20 * w - 20)
            for a_, g in zip(rows, kit("ball", rows)):
                m = mp.mpf(a_[2])
                K = mp.pi / (2 * mp.agm(1, mp.sqrt(1 - m)))
                q = mp.exp(-mp.pi * mp.agm(1, mp.sqrt(1 - m)) / mp.agm(1, mp.sqrt(m))) if m else mp.mpf(0)
                want = {"K": mp.ellipk(m), "E": mp.ellipe(m), "q": q}
                t.true("mpmath's K is the mean's", abs(K / want["K"] - 1) < eps)
                for i, (name, v) in enumerate(want.items()):
                    x, rad = ball(g[4 * i:4 * i + 4])
                    t.true(f"ball<{w}> {name} at m = {a_[2]} holds the value", abs(x - v) <= rad)
                    # near m = 1 the square root of 1 − m costs nothing, but E is a difference and q's exponent grows as m → 0
                    t.true(f"ball<{w}> {name} at m = {a_[2]} is narrow", rad <= abs(v) * mp.mpf(2)**(-32 * w + 34) or (name == "q" and m == 0))
    rows = [[logu(Rg, -300, 0)] for _ in range(60)] + [[1 - logu(Rg, -15.9, -0.5)] for _ in range(60)]
    mp.mp.dps = 60
    for (m_,), g in zip(rows, kitf("ellq", rows)):
        m = mp.mpf(m_)
        t.near(f"f64 K({m_})", g[0], mp.ellipk(m), 1.2e-15)
        # 1 − Σ is E/K, so rounding in Σ shows K/E times over
        t.near(f"f64 E({m_})", g[1], mp.ellipe(m), 1e-15 * float(1 + mp.ellipk(m)))
        ex = mp.pi * mp.agm(1, mp.sqrt(1 - m)) / mp.agm(1, mp.sqrt(m))
        if ex < 700:
            t.near(f"f64 q({m_})", g[2], mp.exp(-ex), 1e-15 * float(2 + ex))


@check("KER-10", "A disc radius from its Mino time in closed form", sympy=f"{RAY}radius {RAY}sqrt_r {DISC}solve")
def radius(t):
    # r(τ) solves (dr/dτ)² = R(r). In each case r is a rational function of one Jacobi function of a multiple of τ
    r1, r2, r3, r4, y, x = sp.symbols("r1:5 y x")
    d = lambda i, j: (r1, r2, r3, r4)[i - 1] - (r1, r2, r3, r4)[j - 1]
    r = r4 + d(4, 3) * d(4, 1) * y / (d(3, 1) - d(4, 1) * y)             # y = sn²: (dy/du)² = 4y(1 − y)(1 − my), u = ½√(r₃₁r₄₂) τ
    m = d(3, 2) * d(4, 1) / (d(3, 1) * d(4, 2))
    quart = (r - r1) * (r - r2) * (r - r3) * (r - r4)
    t.zero("four real roots", sp.factor(sp.diff(r, y)**2 * y * (1 - y) * (1 - m * y) * d(3, 1) * d(4, 2) - quart))
    t.zero("1 − m", 1 - m - d(4, 3) * d(2, 1) / (d(3, 1) * d(4, 2)))
    # two real roots and p ± iq: a, b the distances of p + iq from r₂, r₁. Everything in a, b, D = r₂ − r₁, r₁ = 0
    a, b, D = sp.symbols("a b D", positive=True)
    p = (b**2 - a**2 + D**2) / (2 * D)                                   # from b² = p² + q², a² = (p − D)² + q²
    r = D + a * D * (1 - y) / ((b - a) + (b + a) * y)                    # y = cn: (dy/du)² = (1 − y²)(m' + m y²), u = √(ab) τ
    m, mc = ((a + b)**2 - D**2) / (4 * a * b), (D**2 - (a - b)**2) / (4 * a * b)
    t.zero("m + m' = 1", m + mc - 1)
    t.zero("a pair and two real roots", sp.factor(sp.diff(r, y)**2 * (1 - y**2) * (mc + m * y**2) * a * b - r * (r - D) * (r**2 - 2 * p * r + b**2)))
    # no real root: −β ± i a₁, β ± i a₂. In c₁, c₂ and w = a₂: a₁ = (c₂² − c₁²)/4w. Exact fractions of polynomials
    F, c1, c2, w, g, B, s, q = sp.field("c1 c2 w g B s q", sp.QQ)
    al = (c2**2 - c1**2) / (4 * w)
    be2 = (c1**2 - (al - w)**2) / 4
    g2 = (4 * w**2 - (c1 - c2)**2) / ((c1 + c2)**2 - 4 * w**2)
    gb = -(4 * w**2 - (c1 - c2)**2) / (8 * w)                            # g₀β: g₀ < 0 with this pair, and the root is rational
    t.zero("(g₀β)²", 0 if gb**2 == g2 * be2 else 1)
    # z = tan am: (dz/du)² = (1 + z²)(1 + m'z²), u = ½(c₁ + c₂) τ;  r = β + w(z − g₀)/(1 + g₀z), and z = g₀s, q = g₀²
    mc = (c2 - c1)**2 / (c1 + c2)**2
    low = 1 + q * s
    ra = w * g * (s - 1)                                                 # (r − β) low
    dr = w * g * (1 + q) / low**2                                        # dr/ds; ds = dz/g₀
    t.zero("dr/ds", 0 if dr == (w * g * low - ra * q) / low**2 else 1)
    lhs = dr**2 / q * (1 + q * s**2) * (1 + mc * q * s**2) * (c1 + c2)**2 / 4 * low**4
    rhs = ((ra + 2 * B * low)**2 + al**2 * low**2) * (ra**2 + w**2 * low**2)
    dif = (lhs - rhs).numer
    ig, ib, iq = 3, 4, 6
    t.true("only even products are left", all((k[ig] + k[ib]) % 2 == 0 for k in dif))
    total = F(0)
    for k, co in dif.terms():
        # an odd pair is g₀β once and squares besides
        i, j = k[ig] - (k[ig] % 2), k[ib] - (k[ib] % 2)
        total += co * c1**k[0] * c2**k[1] * w**k[2] * s**k[5] * g2**(k[iq] + i // 2) * be2**(j // 2) * (gb if k[ig] % 2 else 1)
    t.zero("no real root", 0 if total == 0 else 1)
    # Newton's error in x = 1/r: dG/dx = r²/√R, whose logarithmic slope is ½ r² R'/R·(−1)·(−1) − 2r
    X = sp.symbols("X", positive=True)
    Q = sp.Function("Q")
    G1 = 1 / (X**2 * sp.sqrt(Q(1 / X)))
    val = sp.simplify(sp.diff(G1, X) / G1).subs(X, 1 / x).doit()
    t.zero("G''/G'", sp.simplify(val - (x**2 * sp.diff(Q(x), x) / Q(x) / 2 - 2 * x)))


def constants(row):
    a, ro, th = map(mp.mpf, row[:3])
    d = [mp.mpf(q) for q in row[3:6]]
    s, u0 = mp.sin(th), mp.cos(th)
    S, D = ro**2 + a**2 * u0**2, ro**2 - 2 * ro + a**2
    A = (ro**2 + a**2)**2 - a**2 * D * s**2
    al, om, vp = mp.sqrt(S * D / A), 2 * a * ro / A, mp.sqrt(A / S) * s
    e = al - om * vp * d[2]
    lam, q = -vp * d[2] / e, -mp.sqrt(S) * d[1] / e
    return lam, q**2 + u0**2 * (lam**2 / s**2 - a**2)


def quartic(a, lam, eta):
    a = mp.mpf(a)
    return mp.polyroots([1, 0, a**2 - eta - lam**2, 2 * (eta + (lam - a)**2), -a**2 * eta], maxsteps=500, extraprec=400)


def mino(rts, r):
    """∫_r^∞ dr/√R by Carlson's formula, which KER-2 derives; the last pairing is with the conjugate."""
    w = [mp.sqrt(mp.mpc(r) - z) for z in rts]
    u = [w[0] * w[1] + w[2] * w[3], w[0] * w[2] + w[1] * w[3], w[0] * w[3] + w[1] * w[2]]
    return mp.re(2 * mp.elliprf(*(q**2 for q in u)))


@check("KER-11", "Rays that graze the photon orbits: radii, and azimuths in panels sized by the singularities",
       sympy=f"{QU}reach {RAY}along", code=f"{QU}gauss {QU}gauss_batch {QU}reach {RAY}along {RAY}trace_with {RAY}radius {RAY}sqrt_r {DISC}solve {DISC}r_at {DISC}new")
def edge(t):
    mp.mp.dps = 40
    k, P, x, L = sp.symbols("kappa P x L", real=True)                    # P = |p|, x = Re p
    Lk = 2 * (k * P - x) / (k**2 - 1)
    t.zero("|p| + |p − L| = κL", sp.expand(sp.cancel((k * Lk - P)**2 - (P**2 - 2 * x * Lk + Lk**2))))
    # in w with r = lo + w², and s = 1/w beyond: dr = 2w dw, dw = −ds/s²
    w = sp.symbols("w", positive=True)
    t.zero("the far variable", sp.diff(1 / w, w) * -(w**2) * 2 * w - 2 * w)
    # the rule: exact to degree 31, and a pole on the ellipse κ = 1.6 costs some multiple of ρ⁻³² = 3e-15, ρ = κ + √(κ² − 1)
    rows = [[float(n), 0.0, 1.0] for n in range(32)]
    for v, g in zip(rows, kitf("gauss", rows)):
        t.near(f"x^{int(v[0])}", g[0], 1 / (mp.mpf(v[0]) + 1), 1.2e-15)
    Rg = t.rng
    rows = []
    for _ in range(300):
        ang = Rg.uniform(0.02, 3.12)
        c, h = mp.mpf("1.6"), mp.sqrt(mp.mpf("1.6")**2 - 1)              # an ellipse with foci 0 and 1
        rows.append([float(0.5 + 0.5 * c * mp.cos(ang)), float(0.5 * h * mp.sin(ang)), 0.0, 1.0])
    worst = 0
    for v, g in zip(rows, kitf("gauss", rows)):
        re, im = mp.mpf(v[0]), mp.mpf(v[1])
        want = (mp.atan((1 - re) / im) + mp.atan(re / im)) / im
        t.near(f"reach{v[:2]}", g[1], mp.mpf(1), 1e-14)
        t.near(f"a pole at {v[:2]}", g[0], want, 2e-13)
        worst = max(worst, float(abs(g[0] / want - 1)))
    # rays sent to the edge of the shadow by halving between one that falls in and one that does not
    rays = []
    for i in range(80):
        a = Rg.choice([0.0, 0.3, 0.7, 0.95, 0.998, -0.6])
        ro, th, ph = logu(Rg, 0.7, 2.5), Rg.uniform(0.2, 2.9), Rg.uniform(0, 6.28)
        rays.append([a, ro, th, ph, 0.0, 14.0 / ro, Rg.randint(2, 40)])
    def row(v, s):
        n = mp.sqrt(1 + mp.mpf(s)**2)
        return [v[0], v[1], v[2], float(-1 / n), float(s * mp.cos(v[3]) / n), float(s * mp.sin(v[3]) / n)]
    for step in range(40):
        rows = [row(v, 0.5 * (v[4] + v[5])) for v in rays]
        for v, g in zip(rays, kitf("edge", rows)):
            if step < v[6]:
                v[4], v[5] = (v[4], 0.5 * (v[4] + v[5])) if g[0] else (0.5 * (v[4] + v[5]), v[5])
    fr = [0.1, 0.3, 0.45, 0.5, 0.55, 0.7, 0.9]
    rows = [row(v, v[5 - i % 2]) + fr for i, v in enumerate(rays)]       # half that turn, half that fall in
    seen, tight, evals, fine = [0, 0], 1, 0, 0
    for v, g in zip(rows, kitf("edge", rows)):
        lam, eta = constants(v)
        rts = quartic(v[0], lam, eta)
        real = sorted(mp.re(z) for z in rts if abs(mp.im(z)) < mp.mpf(10)**-25)
        rp = 1 + mp.sqrt(1 - mp.mpf(v[0])**2)
        top = real[-1] if real and real[-1] > rp else None
        turns = top is not None
        t.true(f"fate{v[:6]}", bool(g[0]) == turns)
        if bool(g[0]) != turns or len(g) < 9:
            continue
        seen[turns] += 1
        gap = min(abs(p - q) for i, p in enumerate(rts) for q in rts[:i] if mp.re(p) > rp and mp.re(q) > rp - 1e-3)
        tight = min(tight, float(gap))
        # a double root splits by gap; an ulp in λ or η moves it by ulp/gap, and the Mino time by that over the gap again
        slip = mp.mpf("4e-16") * (1 + eta + lam**2) / gap**2 + mp.mpf("3e-15")
        ro = mp.mpf(v[1])
        far = mino(rts, ro)
        G = 2 * mino(rts, top) - far if turns else mino(rts, rp) - far
        t.near(f"total{v[:6]}", g[7], G, slip, 1)
        for q, r in zip(fr, g[8:]):
            tau = mp.mpf(q) * mp.mpf(g[7])
            back = (mino(rts, r) - far if (not turns or tau <= mino(rts, top) - far) else 2 * mino(rts, top) - far - mino(rts, r)) if r > (top or 0) - gap else mp.nan
            if r > (top or 0):
                bigR = abs(mp.polyval([1, 0, mp.mpf(v[0])**2 - eta - lam**2, 2 * (eta + (lam - v[0])**2), -mp.mpf(v[0])**2 * eta], r))
                # near the turning point an ulp of r, or of the root itself, is worth 1/√R times as much
                lost = mp.mpf("4e-16") * (r + (1 + eta + lam**2) / gap) / mp.sqrt(bigR)
                t.near(f"r at {q}{v[:6]}", back, tau, 2 * slip + lost, 1)
        if turns:
            evals = max(evals, int(g[6]))
            a = mp.mpf(v[0])
            sing = [abs(mp.sqrt(mp.mpc(z - top))) for z in [*rts, rp, 2 - rp] if abs(z - top) > mp.mpf(10)**-25]
            near = min(sing) / 2
            others = [z for z in rts if abs(z - top) > mp.mpf(10)**-25]
            def h(y):
                x_ = top + y * y
                R3 = mp.mpf(1)
                for z in others:
                    R3 = R3 * (x_ - z)
                return mp.re(2 / mp.sqrt(R3)) * a * (2 * x_ - a * lam) / (x_**2 - 2 * x_ + a**2)
            def leg(to):
                pts = [mp.mpf(0)]
                y = near
                while y < min(to, 1000):
                    pts.append(y)
                    y *= 3
                return mp.quad(h, [*pts, to])
            with mp.workdps(22):
                want = leg(mp.inf) + leg(mp.sqrt(ro - top))
            t.near(f"φ_r{v[:6]}", g[4], want, slip * 10 + mp.mpf("1e-14"), 1 + abs(want))
            t.near(f"panels in four{v[:6]}", g[5], mp.mpf(g[4]), 2e-13, 1 + abs(want))
    t.true("both kinds", min(seen) > 25)
    t.note(f"{seen[1]} rays that turn and {seen[0]} that fall in, roots as close as {tight:.0e}; at most {evals} evaluations for the azimuth")


# ---- Schwarzschild ----

def ends(e, m):
    """r³ − b²r + 2mb² = 0 as cosines, the gap between the upper two from e itself: r_p, u₂, u₁, √(u₃ − u₂), b."""
    b = 3 * mp.sqrt(3) * m * (1 + e)
    x = 2 * mp.asin(mp.sqrt(e / (1 + e) / 2)) / 3
    rp, rn = 2 * b / mp.sqrt(3) * mp.cos(mp.pi / 3 - x), -2 * b / mp.sqrt(3) * mp.cos(x)
    ri = rp - 2 * b * mp.sin(x)
    return rp, 1 / rp, 1 / rn, mp.sqrt(1 / ri - 1 / rp), b


def legs(e, r, m=1):
    """(azimuth, time) from periapsis to r of a ray with b = b_c (1 + e): in s with u = u₂ − (c/2m) sinh² s, smooth."""
    with mp.workdps(360):                                                # e down to 1e-280 leaves a gap of 1e-140
        rp, u2, u1, w0, b = ends(mp.mpf(e), m)
    r = mp.mpf(r)
    top = mp.asinh(mp.sqrt(u2 - 1 / r) / w0)
    u = lambda s: u2 - (w0 * mp.sinh(s))**2
    f = lambda s: 2 / mp.sqrt(2 * m * (u(s) - u1))
    g = lambda s: f(s) / (b * u(s)**2 * (1 - 2 * m * u(s)))
    pts = [mp.mpf(0)] + [top - k for k in (12, 8, 5, 3, 2, 1, mp.mpf(1) / 2) if top > k] + [top]
    return mp.quad(f, pts), mp.quad(g, pts)


@check("LEN-10", "Images of high order and captured rays by the photon sphere",
       sympy=f"{SCH}captured_leg {SCH}time_roots {SCH}from_excess {SCH}of {SCH}excess_time_log",
       code=f"{SCH}image {SCH}captured_leg {SCH}time_roots {SCH}from_excess {SCH}of {SCH}sweep_between {SCH}time_between {SCH}sinh_cosh")
def high(t):
    m, b, d, u, w, c, x = sp.symbols("m b d u w c x", positive=True)
    P = lambda u: 1 / b**2 - u**2 + 2 * m * u**3
    bc2 = 27 * m**2
    t.zero("P about the photon sphere", sp.expand(P(1 / (3 * m) + d) - ((1 / b**2 - 1 / bc2) + 2 * m * d**2 * (d + 1 / (2 * m)))))
    s, A = sp.symbols("s A", positive=True)
    q = sp.symbols("q", positive=True)
    # d = √A sinh s: du/√(A + q d²) = cosh s ds/√(1 + q sinh² s), and q = 1 at the peak
    t.zero("the peak flattened", sp.simplify(A * sp.cosh(s)**2 / (A + q * A * sp.sinh(s)**2) - sp.cosh(s)**2 / (1 + q * sp.sinh(s)**2)))
    t.zero("q at the peak", 2 * m * (d + 1 / (2 * m)).subs(d, 0) - 1)
    # u = u₂ − w²: P = (u − u₁) w² (c + 2m w²), c = 2m(u₃ − u₂)
    u1, u2, u3 = sp.symbols("u1:4")
    t.zero("the end removed", (2 * m * (u - u1) * (u - u2) * (u - u3)).subs(u, u2 - w**2).subs(u3, u2 + c / (2 * m)) - (u2 - w**2 - u1) * w**2 * (c + 2 * m * w**2))
    # the excess of the time over the distance, y = √(1 − x)
    y, e = sp.symbols("y epsilon", positive=True)
    t.zero("excess time", ((1 - y**2) / (1 + y) + e * y) / ((1 - e) * y) - (1 / ((1 - e) * y) - 1))
    # the roots r³ − b²r + 2mb² = 0 as cosines, from δ = 1 − b_c/b
    z = sp.symbols("z", real=True)                                       # z = π/3 − x with cos 3z = −b_c/b
    k = 2 * b / sp.sqrt(3)
    t.zero("a root", sp.expand_trig(sp.expand((k * sp.cos(z))**3 - b**2 * k * sp.cos(z) - 2 * b**3 / (3 * sp.sqrt(3)) * sp.cos(3 * z))))
    sg = sp.symbols("sigma", real=True)
    t.zero("cos 3z from s = asin √(δ/2)", sp.simplify(sp.cos(sp.pi - 2 * sg) + (1 - 2 * sp.sin(sg)**2)))
    t.zero("r_p − r_in = 2b sin x", sp.simplify(sp.expand_trig(k * sp.cos(sp.pi / 3 - z) - k * sp.cos(sp.pi / 3 + z) - 2 * b * sp.sin(z))))

    Rg = t.rng
    mp.mp.dps = 40
    rows = [[1.0, Rg.uniform(3.2, 60), Rg.uniform(3.2, 500), Rg.uniform(0.05, 3.1), float(k)] for k in
            [1, 2, 3, 4, 5, 6, 8, 11, 12, 15, 20, 31, 40, 57, 80, 99, 120, 150, 180, 205] for _ in range(3)]
    bad = []
    for v, g in zip(rows, kitf("schw.image", rows)):
        k = int(v[4])
        want = 2 * mp.pi * ((k + 1) // 2) + (mp.mpf(v[3]) if k % 2 == 0 else -mp.mpf(v[3]))
        ex = mp.mpf(g[3])
        t.true(f"a ray for order {k}{v}", ex > 0)
        if not ex > 0:
            continue
        (p1, t1), (p2, t2) = legs(ex, v[1]), legs(ex, v[2])
        t.near(f"order {k}: the sweep its excess gives{v}", p1 + p2, want, 1e-15, 3 + want)
        t.near(f"order {k}: the kit's sweep{v}", g[1], want, 2e-15, 3 + want)
        err = abs(g[2] / (t1 + t2) - 1)
        if err > 1e-13:
            bad.append((k, float(err), float(ex)))
        t.near(f"order {k}: the time{v}", g[2], t1 + t2, 2e-14)
    # captured legs across the photon sphere
    bc = 3 * mp.sqrt(3)
    rows = [[1.0, float(bc * (1 - mp.mpf(logu(Rg, -13, 0)) * mp.mpf("0.999"))), Rg.uniform(2.05, 2.95), logu(Rg, 0.5, 5)] for _ in range(60)]
    rows += [[1.0, float(bc * (1 - mp.mpf(logu(Rg, -15, 0)) * mp.mpf("0.999"))), Rg.uniform(3.1, 6), logu(Rg, 0.9, 4)] for _ in range(20)]
    for v, g in zip(rows, kitf("schw", rows)):
        b_ = mp.mpf(v[1])
        A_ = mp.sqrt(1 / b_**2 - 1 / bc**2)
        lo, hi = (mp.asinh((1 / mp.mpf(r) - mp.mpf(1) / 3) / A_) for r in (v[3], v[2]))
        U = lambda s: mp.mpf(1) / 3 + A_ * mp.sinh(s)
        f = lambda s: mp.cosh(s) / mp.sqrt(1 + 2 * (U(s) + mp.mpf(1) / 6) * mp.sinh(s)**2)
        # in time, 1/u² grows to the far end as e^{2s}: take the straight part out, in ln r
        h = lambda s: f(s) * (1 / (b_ * U(s)**2 * (1 - 2 * U(s))) - mp.sqrt(1 / b_**2 - U(s)**2 + 2 * U(s)**3) / U(s)**2)
        pts = sorted({lo, hi, *(p for p in (lo + 1, lo + 3, lo + 8, mp.mpf(0), hi - 8, hi - 3, hi - 1) if lo < p < hi)})
        far = [lo, *(mp.asinh((1 / mp.mpf(r) - mp.mpf(1) / 3) / A_) for r in (3e4, 1e4, 3e3, 1e3, 300, 100, 30, 12, 6, 4) if v[2] < r < v[3])]
        pts = sorted({*pts, *far})
        with mp.workdps(30):
            sweep, time = mp.quad(f, pts), mp.quad(h, pts) + mp.mpf(v[3]) - mp.mpf(v[2])
        # an ulp of b is worth ulp/(1 − b/b_c) in the logarithm
        cond = 1.2e-16 / float(1 - b_ / bc)
        t.near(f"captured sweep{v}", g[1], sweep, 6e-15 + cond, 1 + sweep)
        t.near(f"captured time{v}", g[2], time, 2e-14 + bc * cond / time, time)
