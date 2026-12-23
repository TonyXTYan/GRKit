"""Light bending: the weak-field series, Schwarzschild's closed form, SRKit's patch, the views, and the thin disc."""
import mpmath as mp
import sympy as sp

from cas import check, kitf, logu

SCH, MAT, LENS = "grkit-schwarzschild/lib.rs:", "grkit-match/lib.rs:", "grkit-methods/lens.rs:"
SPH, GEO, SHI = "grkit-metric/spherical.rs:", "grkit-metric/geodesic.rs:", "grkit-render/shift.rs:"


def bend_series(P, N, v, x, order):
    """2∫₀^{v₀} N dv/√P − π as a series in x, where P = 1 − v² + O(x) turns at v₀. Expanding the integrand in x at
    fixed v gives divergent integrals over [0, 1]; their finite parts, ½B((k + 1)/2, ½ − n) for ∫v^k (1 − v²)^{−n−½},
    sum to the right series (Damour & Schäfer 1988). LEN-2 checks the result against exact quadrature."""
    y = sp.symbols("y", positive=True)                                  # y = 1 − v²
    dP = sp.expand(P - (1 - v**2))
    e = sp.series(N, x, 0, order + 1).removeO() * sum(
        sp.binomial(sp.Rational(-1, 2), n) * dP**n * y**(-n) for n in range(order + 1))
    e = sp.expand(e)
    out = 0
    for o in range(order + 1):
        s = 0
        for c in sp.Add.make_args(e.coeff(x, o)):
            k, n = sp.degree(c, v) if c.has(v) else 0, -sp.degree(c, 1 / y) if c.has(y) else 0
            c0 = c.subs({v: 1, y: 1})
            p, q = sp.Rational(k + 1, 2), sp.Rational(1, 2) + n
            s += c0 * sp.gamma(p) * sp.gamma(q) / sp.gamma(p + q) / 2
        out += 2 * sp.simplify(s) * x**o
    return sp.expand(out - sp.pi)


@check("LEN-1", "Weak-field bends: Kerr, Reissner-Nordström, SRKit's patch", sympy=f"{LENS}kerr_series {LENS}patch_series {SPH}deflection_series")
def series(t):
    v, x, a, q, s = sp.symbols("v x a q s")
    # equatorial light: with v = b/r, x = M/b, â = a/M (signed by the sense) and q = Q²/M²,
    # (dr/dλ)²/E² = 1 − v²(1 − â²x²) + (2x v³ − q x² v⁴)(1 − âx)²; dφ/dv = [1 − w + âx w]/((1 − w + â²x²v²)√...), w = 2xv − qx²v²
    w = 2 * x * v - q * x**2 * v**2
    P = 1 - v**2 * (1 - a**2 * x**2) + w * v**2 * (1 - a * x)**2
    N = (1 - w + a * x * w) / (1 - w + a**2 * x**2 * v**2)
    # that these are the metric's own: R/r⁴ and dφ/dr from KER-1's potentials, with charge through w
    r, A, M, b, Q2 = sp.symbols("r A M b Q2")
    D, W = r**2 - 2 * M * r + A**2 + Q2, 2 * M * r - Q2
    R = (r**2 + A**2 - A * b)**2 - D * (b - A)**2
    sub = {v: b / r, x: M / b, a: A / M, q: Q2 / M**2}
    t.zero("radial equation", R / r**4 - P.subs(sub))
    t.zero("azimuth", ((b - A) + A * (r**2 + A**2 - A * b) / D) / r**2 - (N / b * b / r**2 * b).subs(sub))
    bend = bend_series(P, N, v, x, 3)
    pi = sp.pi
    kerr = 4 * x + (15 * pi / 4 - 4 * s * a) * x**2 + (sp.Rational(128, 3) - 10 * pi * s * a + 4 * a**2) * x**3
    t.zero("Kerr", bend.subs(q, 0) - kerr.subs(s, 1))
    t.zero("Kerr, retrograde", bend.subs({q: 0, a: -a}) - kerr.subs(s, -1))
    m, Q = sp.symbols("m Q", positive=True)
    rn = 4 * m / b + sp.Rational(3, 4) * pi * (5 * m**2 - Q**2) / b**2 + (sp.Rational(128, 3) * m**3 - 16 * m * Q**2) / b**3
    t.zero("Reissner-Nordström", sp.expand(bend.subs(a, 0).subs({q: Q**2 / m**2, x: m / b}) - rn))
    e = sp.symbols("e", positive=True)
    patch = 2 / sp.sqrt(1 - 4 * e**2) * (pi / 2 + sp.asin(2 * e)) - pi
    t.zero("patch", sp.series(patch, e, 0, 4).removeO() - (4 * e + 2 * pi * e**2 + sp.Rational(32, 3) * e**3))
    # thin ring: b/D = α(b) = 4M/b + (15π/4)M²/b² at the next order gives θ = √(4M/D)(1 + (15π/64)√(M/D))
    z, c = sp.symbols("z c", positive=True)                             # z = √(M/D), θ = 2z(1 + cz), b = θD
    th = 2 * z * (1 + c * z)
    eq = sp.series(th - 4 * z**2 / th - 15 * pi / 4 * z**4 / th**2, z, 0, 3).removeO()
    t.zero("thin ring", sp.solve(eq.coeff(z, 2), c)[0] - 15 * pi / 64)


def bend(a, q, b):
    """Exact equatorial bend by quadrature, M = 1, signed b."""
    a, q, b = mp.mpf(a), mp.mpf(q), mp.mpf(b)
    D = lambda r: r * r - 2 * r + a * a + q * q
    co = [1, 0, a * a - b * b, 2 * (b - a)**2, -q * q * (b - a)**2]
    r0 = max(mp.re(z) for z in mp.polyroots(co, maxsteps=300, extraprec=200) if abs(mp.im(z)) < mp.mpf(10)**-25)
    c = [1, r0, co[2] + r0**2, co[3] + r0 * (co[2] + r0**2)]
    f = lambda s: 2 * ((b - a) + a * ((r0 + s * s)**2 + a * a - a * b) / D(r0 + s * s)) / mp.sqrt(mp.polyval(c, r0 + s * s))
    k = mp.sqrt(r0)
    return abs(2 * mp.quad(f, [0, k / 4, k, 4 * k, mp.inf])) - mp.pi


@check("LEN-2", "The series against exact quadrature, and the kit's bends", code=f"{LENS}kerr_series {LENS}patch_series {SPH}deflection_series "
       f"{GEO}equatorial_deflection {GEO}trace {SPH}deflection")
def series_code(t):
    R = t.rng
    pi = mp.pi
    for a, q, sg in ((0.0, 0.0, 1), (0.9, 0.0, 1), (0.9, 0.0, -1), (0.0, 0.8, 1)):
        left = []
        for b in (2e3, 4e3):
            x = 1 / mp.mpf(b)
            s3 = 4 * x + (15 * pi / 4 - 4 * sg * mp.mpf(a) - 3 * pi / 4 * mp.mpf(q)**2) * x**2 + (
                mp.mpf(128) / 3 - 10 * pi * sg * mp.mpf(a) + 4 * mp.mpf(a)**2 - 16 * mp.mpf(q)**2) * x**3
            left.append((bend(a, q, sg * b) - s3) / x**4)
        t.true(f"remainder is O(x⁴) for a={a} q={q}: {float(left[0]):.1f}, {float(left[1]):.1f}", abs(left[0] / left[1] - 1) < 0.02 and abs(left[1]) < 2000)
    rows = [[R.uniform(0, 0.1), R.uniform(-1, 1), R.choice([1.0, -1.0])] for _ in range(60)]
    for (x, a, s), g in zip(rows, kitf("kerr_series", rows)):
        x, a = mp.mpf(x), mp.mpf(a)
        t.near("kerr_series", g[0], 4 * x + (15 * pi / 4 - 4 * s * a) * x**2 + (mp.mpf(128) / 3 - 10 * pi * s * a + 4 * a**2) * x**3, 1e-15)
    rows = [[R.uniform(0, 0.1)] for _ in range(30)]
    for (x,), g in zip(rows, kitf("patch_series", rows)):
        t.near("patch_series", g[0], 4 * mp.mpf(x) + 2 * pi * mp.mpf(x)**2 + 32 * mp.mpf(x)**3 / 3, 1e-15)
    rows = [[1.0, R.uniform(0, 1), logu(R, 1.5, 6)] for _ in range(30)]
    for (m, q, b), g in zip(rows, kitf("rn_series", rows)):
        x, q = 1 / mp.mpf(b), mp.mpf(q)
        t.near("RN series", g[0], 4 * x + 3 * pi / 4 * (5 - q**2) * x**2 + (mp.mpf(128) / 3 - 16 * q**2) * x**3, 1e-15)
    rows, want = [], []
    for _ in range(12):
        a, q, b = R.uniform(-0.9, 0.9), R.choice([0.0, 0.3]), R.choice([-1, 1]) * R.uniform(8, 200)
        rows.append([1.0, a, q, b, 1e8, 1.0])
        want.append(bend(a, q, b))
    for r, g, w in zip(rows, kitf("eq_deflection", rows), want):
        t.near(f"equatorial_deflection{tuple(r)}", g[0], w, 3e-11, 1)
    rows = [[1.0, R.uniform(1.02, 30)] for _ in range(30)]
    for (b0, b), g in zip(rows, kitf("ellis", rows)):
        k = 1 / mp.mpf(b)
        w = 2 * mp.quad(lambda s: 1 / mp.sqrt(1 - k**2 * mp.sin(s)**2), [0, pi / 4, pi / 2]) - pi
        t.near("Ellis deflection", g[0], w, 2e-15, 2 + abs(w))


@check("LEN-3", "Schwarzschild's azimuth as one R_F", sympy=f"{SCH}sweep_from_periapsis {SCH}sweep_between {SCH}deflection")
def schwarzschild(t):
    """φ(u) = ∫_u^{u₂} du'/√(2m(u' − u₁)(u₂ − u')(u₃ − u')). Put w = (u₂ − u')/(u₂ − u) and T = (u₂ − u₁)c(1/w − 1)."""
    m, u, u1, u2, u3, w = sp.symbols("m u u1 u2 u3 w", positive=True)
    c = 2 * m * (u3 - u2)
    up = u2 - w * (u2 - u)
    T = (u2 - u1) * c * (1 / w - 1)
    x, y, z = (u - u1) * c, (u2 - u1) * c, (c + 2 * m * (u2 - u)) * (u2 - u1)
    t.zero("T + x", T + x - c * (up - u1) / w)
    t.zero("T + y", T + y - (u2 - u1) * c / w)
    t.zero("T + z", T + z - (u2 - u1) * 2 * m * (u3 - up) / w)
    # squared: (√(u₂ − u) dT)² / Π = du'²/P
    lhs = (u2 - u) * sp.diff(T, w)**2 / ((T + x) * (T + y) * (T + z))
    rhs = sp.diff(up, w)**2 / (2 * m * (up - u1) * (u2 - up) * (u3 - up))
    t.zero("2√(u₂ − u)R_F = φ", lhs - rhs)
    # the roots, from the trigonometric solution: θ/3 = π/3 − x with r_p = (2b/√3)cos(π/3 − x)
    b, X = sp.symbols("b X", positive=True)
    rp, rn = 2 * b / sp.sqrt(3) * sp.cos(sp.pi / 3 - X), -2 * b / sp.sqrt(3) * sp.cos(X)
    ri = -(rp + rn)
    t.zero("r_p − r_in = 2b sin x", sp.simplify(sp.expand_trig(rp - ri - 2 * b * sp.sin(X))))
    t.zero("−Σ of pairs = b²", sp.simplify(sp.expand_trig(sp.expand(rp * rn + rp * ri + rn * ri + b**2))))
    th = sp.symbols("theta")
    t.zero("product", sp.simplify(sp.expand_trig(sp.expand((-rp * rn * ri) * 27 / (2 * b**3 * 3 * sp.sqrt(3)) - (-sp.cos(3 * (sp.pi / 3 - X)))))))


def polar_from(b, r, kind, m=1):
    """From periapsis to r, by quadrature with the end smoothed (r = r_p + s²)."""
    b, r = mp.mpf(b), mp.mpf(r)
    rp = max(mp.re(z) for z in mp.polyroots([1, 0, -b * b, 2 * m * b * b], maxsteps=400, extraprec=300) if abs(mp.im(z)) < mp.mpf(10)**-20)
    a0 = 3 * rp**2 - b**2
    def g(s):
        x = rp + s * s
        k = b / x**2 if kind == "phi" else 1 / (1 - 2 * m / x)
        return 2 * k * x * mp.sqrt(x) / mp.sqrt(a0 + 3 * rp * s * s + s**4)
    top = mp.sqrt(max(r - rp, 0))
    w = mp.sqrt(a0 / (3 * rp))
    return mp.quad(g, sorted({mp.mpf(0), *(p for p in (w, 5 * w, mp.sqrt(rp), 8 * mp.sqrt(rp)) if p < top), top}))


@check("LEN-4", "The kit's Schwarzschild sweeps, times, bends and images",
       code=f"{SCH}sweep_from_periapsis {SCH}sweep_between {SCH}deflection {SCH}time_between {SCH}periapsis {SCH}image")
def schwarzschild_code(t):
    mp.mp.dps = 30
    R = t.rng
    bc = 3 * mp.sqrt(3)
    rows, near = [], []
    for k in range(80):
        d = logu(R, -9, 0) if k % 2 else R.uniform(0.05, 60)
        b = float(bc * (1 + d))
        r1 = 3.0 + logu(R, 0.3, 3) * (1 + d) + b
        rows.append([1.0, b, r1, r1 * R.uniform(1, 4)])
    for v, g in zip(rows, kitf("schw", rows)):
        p1, p2 = polar_from(v[1], v[2], "phi"), polar_from(v[1], v[3], "phi")
        inf = polar_from(v[1], mp.inf, "phi")
        # near b_c the sweep moves by −½ dδ/δ, so an ulp of b is worth ulp/δ
        cond = 1 + float(1 / (mp.mpf(v[1]) / bc - 1)) * 0.5
        t.near(f"sweep_from_periapsis{v}", g[0], p1, 3e-15 + 2.3e-16 * cond, 1 + p1)
        t.near(f"sweep_between{v}", g[1], p2 - p1, 5e-15 + 2.3e-16 * cond, 1 + p1)
        t.near(f"deflection{v}", g[3], 2 * inf - mp.pi, 5e-15 + 5e-16 * cond, 1 + inf)
        t1, t2 = polar_from(v[1], v[2], "t"), polar_from(v[1], v[3], "t")
        t.near(f"time_between{v}", g[2], t2 - t1, 3e-14 + 5e-16 * cond, t2)
    # images: feed b back into the quadrature, which must return the asked sweep and the kit's time
    rows = [[1.0, 3 + logu(R, 0.2, 2.5), 3 + logu(R, 0.2, 2.5), R.uniform(0.02, 3.1), float(R.choice([0, 0, 1, 2]))] for _ in range(40)]
    for v, g in zip(rows, kitf("schw.image", rows)):
        re, ro, dphi, k = mp.mpf(v[1]), mp.mpf(v[2]), mp.mpf(v[3]), int(v[4])
        target = 2 * mp.pi * ((k + 1) // 2) + (dphi if k % 2 == 0 else -dphi)
        b = mp.mpf(g[0])
        lo, hi = min(re, ro), max(re, ro)
        edge = lo / mp.sqrt(1 - 2 / lo)
        F = lambda x: 1 / b**2 - x**2 * (1 - 2 * x)
        grazing = abs(b / edge - 1) < 1e-6
        if g[0] < edge and target < polar_from(edge * (1 - mp.mpf(10)**-20), hi, "phi"):
            sw = mp.quad(lambda x: 1 / mp.sqrt(F(x)), [1 / hi, (1 / hi + 1 / lo) / 2, 1 / lo])
            tm = mp.quad(lambda x: 1 / (b * x**2 * (1 - 2 * x) * mp.sqrt(F(x))), [1 / hi, (1 / hi + 1 / lo) / 2, 1 / lo])
            slope = 1 / (1 - (b / edge)**2)
        else:
            sw = polar_from(b, re, "phi") + polar_from(b, ro, "phi")
            tm = polar_from(b, re, "t") + polar_from(b, ro, "t")
            slope = 1 / abs(1 - b / edge) + 1 / (b / bc - 1)
        if not grazing:
            t.near(f"image sweep{v}", sw, target, 1e-14 + 1e-15 * float(slope), 1 + target)
            t.near(f"image time{v}", g[2], tm, 1e-13 + 1e-15 * float(slope), tm)


@check("LEN-5", "SRKit's patch in closed form", sympy=f"{MAT}sweep_from_turning_by_quadrature {MAT}patch_turning_sweep {MAT}image {MAT}view")
def patch(t):
    m, b, X = sp.symbols("m b X", positive=True)                         # X = ρ + 2m; n ρ sin ψ = X sin ψ = b
    rho = X - 2 * m
    # dφ/dρ = b/(ρ√(X² − b²)), c dt/dρ = X²/(ρ√(X² − b²)): from tan ψ = ρ dφ/dρ and n ds
    sinp = b / X
    tan2 = sinp**2 / (1 - sinp**2)
    t.zero("dφ/dρ", tan2 / rho**2 - b**2 / (rho**2 * (X**2 - b**2)))
    t.zero("c dt/dρ", (X / rho)**2 / (1 - sinp**2) - X**4 / (rho**2 * (X**2 - b**2)))
    # φ_p = (2b/√a) asin√σ, σ = (b + 2m)(ρ − ρ_t)/(2bρ), a = b² − 4m²: (dφ/dρ)² = (4b²/a) σ'²/(4σ(1 − σ))
    a = b**2 - 4 * m**2
    sg = (b + 2 * m) * (X - b) / (2 * b * rho)
    t.zero("φ_p", 4 * b**2 / a * sp.diff(sg, X)**2 / (4 * sg * (1 - sg)) - b**2 / (rho**2 * (X**2 - b**2)))
    # c t = √(X² − b²) + 2m arcosh(X/b) + (4m²/b)φ: derivative times √(X² − b²)
    t.zero("t_p", X + 2 * m + 4 * m**2 / rho - X**2 / rho)
    w = sp.symbols("w", positive=True)                                  # the quadrature: 1/ρ = x_t − w²
    xt = (b + 2 * m) / a
    Q = lambda x: 1 + 4 * m * x - a * x**2
    t.zero("Q", Q(xt - w**2) - w**2 * (2 * b - a * w**2))
    t.zero("Q from dφ/dρ", Q(1 / rho) - (X**2 - b**2) / rho**2)
    # b ≤ 2m (time_between): d/dρ of ½ × nothing left out
    s = sp.sqrt(X**2 - b**2)
    t.zero("capture time", sp.simplify(sp.diff(s + 2 * m * sp.log(X + s), X) + 4 * m**2 / (rho * s) - X**2 / (rho * s)))


@check("LEN-6", "The patch, the views, the ring and the dark disc against quadrature",
       code=f"{MAT}sweep_from_turning_by_quadrature {MAT}patch_turning_sweep {MAT}image {MAT}view {MAT}gr_view {MAT}seen_bend "
            f"{MAT}einstein_ring {MAT}dark_disc {MAT}sweep_from_turning {MAT}sweep_between {MAT}time_between {MAT}deflection {MAT}born_bend")
def patch_code(t):
    mp.mp.dps = 25
    R = t.rng
    def sweep(b, r1, r2, m=1):
        """Patch azimuth between r1 and r2 ≤ ∞ on one side of the turning point, X = b cosh-like substitution."""
        lo = mp.sqrt(max(r1 + 2 * m - b, 0))
        hi = mp.sqrt(r2 + 2 * m - b) if r2 != mp.inf else mp.inf
        f = lambda s: 2 * b / ((b + s * s - 2 * m) * mp.sqrt(2 * b + s * s))
        k = mp.sqrt(b)
        return mp.quad(f, sorted({lo, *(p for p in (mp.sqrt(b - 2 * m) if b > 2 * m else k / 3, k, 5 * k) if lo < p < hi), hi}))
    def tm(b, r1, r2, m=1):
        lo, hi = mp.sqrt(max(r1 + 2 * m - b, 0)), mp.sqrt(r2 + 2 * m - b)
        f = lambda s: 2 * (b + s * s)**2 / ((b + s * s - 2 * m) * mp.sqrt(2 * b + s * s))
        k = mp.sqrt(b)
        return mp.quad(f, sorted({lo, *(p for p in (k / 3, k, 5 * k) if lo < p < hi), hi}))
    rows = [[1.0, b, b - 2 + logu(R, -3, 3), 0.0] for b in (2 + logu(R, -1.5, 3) for _ in range(50))]
    for v in rows:
        v[3] = v[2] * R.uniform(1.1, 5)
    for v, g in zip(rows, kitf("patch", rows)):
        b, r1, r2 = map(mp.mpf, v[1:])
        rt = b - 2
        c = 1e-15 * float(1 + b / rt)
        A, B = sweep(b, rt, r1), sweep(b, rt, r2)
        t.near(f"patch sweep{v}", g[0], A, 5 * c)
        t.near(f"its quadrature{v}", g[1], A, 20 * c)
        t.near(f"sweep_between{v}", g[2], B - A, 9 * c, B)
        t.near(f"time_between{v}", g[3], tm(b, r1, r2), 9e-15 * float(1 + b / rt), tm(b, rt, r2))
        t.near(f"deflection{v}", g[4], 2 * sweep(b, rt, mp.inf) - mp.pi, 9 * c, 1)
        t.near(f"patch_turning_sweep{v}", g[5], A + B, 5 * c)
    rows = [[1.0, logu(R, 0.3, 2.5), logu(R, 0.3, 2.5), R.uniform(0.05, 3.1)] for _ in range(40)]
    for v, g in zip(rows, kitf("patch.image", rows)):
        re, ro, d = map(mp.mpf, v[1:])
        b = mp.mpf(g[0])
        lo, hi = min(re, ro), max(re, ro)
        if abs(b / (lo + 2) - 1) < 1e-7:
            continue
        turns = d > sweep(lo + 2, lo, hi)
        s = 1 / abs(1 - b / (lo + 2)) + b / abs(b - 2)
        if turns:
            sw, tt = sweep(b, b - 2, re) + sweep(b, b - 2, ro), tm(b, b - 2, re) + tm(b, b - 2, ro)
        else:
            f = lambda X: b / ((X - 2) * mp.sqrt(X * X - b * b))
            h = lambda X: X * X / ((X - 2) * mp.sqrt(X * X - b * b))
            pts = [lo + 2, (lo + 2) * mp.sqrt((hi + 2) / (lo + 2)), hi + 2]
            sw, tt = mp.quad(f, pts), mp.quad(h, pts)
        t.near(f"patch image sweep{v}", sw, d, 1e-14 + 1e-15 * float(s), 1)
        t.near(f"patch image time{v}", g[1], tt, 1e-13 + 1e-15 * float(s), tt)
    # what an observer sees: patch and GR, sky or body
    ar = lambda p: p * (1 + 1 / (2 * p))**2
    rows = []
    for _ in range(60):
        ro = logu(R, 0.5, 2.5)
        srf = R.choice([0.5, R.uniform(0.6, 0.6 * ro)])
        rows.append([1.0, ro, R.uniform(0.02, 3.1), srf, float(ar(mp.mpf(srf))) if srf > 0.5 else 2.0])
    for v, g in zip(rows, kitf("views", rows)):
        ro, th, sf, sa = map(mp.mpf, v[1:])
        b = (ro + 2) * mp.sin(th)
        if th >= mp.pi / 2:
            f = lambda X: b / ((X - 2) * mp.sqrt(X * X - b * b))
            w = mp.quad(f, [ro + 2, 3 * ro + 6, 20 * ro, mp.inf])
        else:
            w = mp.mpf(-1) if b - 2 <= sf else sweep(b, b - 2, ro) + sweep(b, b - 2, mp.inf)
        t.near(f"view{v}", g[0], w, 1e-12, 1 + abs(w))
        if w >= 0:
            t.near(f"seen_bend{v}", g[2], w + th - mp.pi, 1e-12, 1 + abs(w))
        r = ar(ro)
        b = r * mp.sin(th) / mp.sqrt(1 - 2 / r)
        if th >= mp.pi / 2:
            w = mp.quad(lambda x: 1 / mp.sqrt(1 / b**2 - x**2 + 2 * x**3), [0, 1 / (2 * r), 1 / r])
        else:
            rp = 0
            if b > 3 * mp.sqrt(3):
                rp = max(mp.re(z) for z in mp.polyroots([1, 0, -b * b, 2 * b * b], maxsteps=200, extraprec=100))
            w = polar_from(b, r, "phi") + polar_from(b, mp.inf, "phi") if rp > sa else mp.mpf(-1)
        t.near(f"gr_view{v}", g[1], w, 1e-12, 1 + abs(w))
        t.near(f"born_bend{v}", g[4], 2 / (ro * mp.tan(th / 2)), 2e-15)
    # the ring: at the returned angle the exact sweep must be π
    rows = [[1.0, logu(R, 0.9, 6)] for _ in range(20)]
    for v, g in zip(rows, kitf("ring", rows)):
        ro = mp.mpf(v[1])
        r = ar(ro)
        b = r * mp.sin(mp.mpf(g[0])) / mp.sqrt(1 - 2 / r)
        t.near(f"GR ring{v}", polar_from(b, r, "phi") + polar_from(b, mp.inf, "phi"), mp.pi, 3e-13)
        b = (ro + 2) * mp.sin(mp.mpf(g[1]))
        t.near(f"patch ring{v}", sweep(b, b - 2, ro) + sweep(b, b - 2, mp.inf), mp.pi, 3e-13)
        t.near(f"Born ring{v}", 2 / (ro * mp.tan(mp.mpf(g[2]) / 2)), mp.mpf(g[2]), 1e-14)
    # dark disc: the critical ray, or the one that grazes the surface
    for ro, sa in ((30.0, 2.0), (4.0, 2.0), (1.2, 2.0), (30.0, 5.0), (12.0, 2.6), (200.0, 40.0)):
        g = kitf("dark", [[1.0, ro, sa]])[0]
        r = ar(mp.mpf(ro))
        b = sa / mp.sqrt(1 - 2 / mp.mpf(sa)) if sa > 3 else 3 * mp.sqrt(3)
        w = mp.asin(b * mp.sqrt(1 - 2 / r) / r)
        t.near(f"dark disc {ro} {sa}", g[0], w if r > 3 or sa > 3 else mp.pi - w, 2e-14)
        rr = (mp.sqrt(sa) + mp.sqrt(mp.mpf(sa) - 2))**2 / 4
        t.near(f"patch dark disc {ro} {sa}", g[1], mp.asin((rr + 2) / (mp.mpf(ro) + 2)), 2e-14)


@check("LEN-7", "Page and Thorne's flux from the conservation laws", sympy=f"{SHI}page_thorne {SHI}emitter {SHI}g")
def page_thorne(t):
    """F/Ṁ = −Ω'/(4πr(E − ΩL)²) ∫(E − ΩL)L' dr, with circular orbits taken from the metric, in x = √r."""
    x, a = sp.symbols("x a", positive=True)
    r = x**2
    # equatorial Kerr as functions of r; prime = d/dr = (1/2x) d/dx
    d = lambda e: sp.diff(e, x) / (2 * x)
    gtt, gtp, gpp = -(1 - 2 / r), -2 * a / r, r**2 + a**2 + 2 * a**2 / r
    Om = 1 / (x**3 + a)
    t.zero("Ω solves the radial geodesic equation", d(gtt) + 2 * Om * d(gtp) + Om**2 * d(gpp))
    q = x**3 - 3 * x + 2 * a
    n = -(gtt + 2 * gtp * Om + gpp * Om**2)                             # (u^t)⁻²
    t.zero("u^t", n - x**3 * q / (x**3 + a)**2)
    ut2 = 1 / sp.cancel(n)
    # E and L carry one factor u^t; work with squares and logarithmic derivatives
    e, l = -(gtt + gtp * Om), gtp + gpp * Om
    lp = d(l) + l * d(ut2) / (2 * ut2)                                  # L'/u^t
    t.zero("E − ΩL = 1/u^t", (e - Om * l) * ut2 - 1)
    integrand = sp.cancel((e - Om * l) * lp * ut2 * 2 * x)              # (E − ΩL)L' dr/dx
    isco = x**4 - 6 * x**2 + 8 * a * x - 3 * a**2
    t.zero("(E − ΩL)L' vanishes at the ISCO", integrand - isco / (x * q))
    # the bracket's derivative: 1 − 3a/(2x) − Σ 3(ξ − a)²/(ξ q'(ξ)(x − ξ)) over the roots ξ of q. The sum is the
    # partial fraction of 3(x − a)²/(x q) without its pole at 0, whose residue is 3a²/(2a)
    t.zero("bracket'", 1 - 3 * (x - a)**2 / (x * q) - isco / (x * q))
    t.zero("residue at 0", (3 * (x - a)**2 / q).subs(x, 0) - 3 * a / 2)
    xi, xj, xk = sp.symbols("x1:4")
    t.zero("q' at a root", sp.diff((x - xi) * (x - xj) * (x - xk), x).subs(x, xi) - (xi - xj) * (xi - xk))
    pre = -d(Om) * ut2 / (4 * sp.pi * r)
    t.zero("prefactor", pre - 3 / (8 * sp.pi * x**4 * q))
    c = sp.symbols("c", real=True)
    t.zero("the three roots", sp.expand_trig((2 * sp.cos(c))**3 - 3 * (2 * sp.cos(c)) - 2 * sp.cos(3 * c)))
    # g between a camera and the disc: −p·u = E u^t(1 − Ωλ), with u^t from the ZAMO form
    al, vp, w, O, lam = sp.symbols("alpha varpi omega Omega lambda", positive=True)
    g_tt, g_tp, g_pp = -al**2 + vp**2 * w**2, -vp**2 * w, vp**2
    t.zero("(u^t)⁻²", -(g_tt + 2 * g_tp * O + g_pp * O**2) - (al - vp * (O - w)) * (al + vp * (O - w)))


@check("LEN-8", "The kit's disc flux, temperature and camera shift", code=f"{SHI}page_thorne {SHI}temperature {SHI}emitter {SHI}g {SHI}pixel {SHI}isco")
def disc_code(t):
    mp.mp.dps = 25
    R = t.rng
    def circ(a, x):
        q = x**3 - 3 * x + 2 * a
        s = mp.sqrt(x**3 * q)
        E, L = (x**4 - 2 * x**2 + a * x) / (x * s), (x**4 - 2 * a * x + a**2) * x / (x * s)
        return E, L, 1 / (x**3 + a), q
    def flux(a, r):
        a, x = mp.mpf(a), mp.sqrt(mp.mpf(r))
        x0 = mp.findroot(lambda y: y**4 - 6 * y**2 + 8 * a * y - 3 * a**2, x0_guess(a))
        if x <= x0:
            return mp.mpf(0), x0**2
        E, L, O, q = circ(a, x)
        I = mp.quad(lambda y: (circ(a, y)[0] - circ(a, y)[2] * circ(a, y)[1]) * mp.diff(lambda z: circ(a, z)[1], y), [x0, (x0 + x) / 2, x])
        dO = -3 * x**2 * O**2 / (2 * x)
        return -dO / (4 * mp.pi * x**2 * (E - O * L)**2) * I, x0**2
    def x0_guess(a):
        z1 = 1 + mp.cbrt(1 - a * a) * (mp.cbrt(1 + a) + mp.cbrt(1 - a))
        z2 = mp.sqrt(3 * a * a + z1 * z1)
        return mp.sqrt(3 + z2 - mp.sign(a) * mp.sqrt((3 - z1) * (3 + z1 + 2 * z2)))
    rows = [[a, None] for a in (0.0, 1e-7, 0.3, 0.9, 0.998, -0.6) for _ in range(6)]
    for v in rows:
        v[1] = float(x0_guess(mp.mpf(v[0]))**2) * (1 + logu(R, -2, 1.7))
    for v, g in zip(rows, kitf("page_thorne", rows)):
        F, r0 = flux(*v)
        dx = 1 - mp.sqrt(r0 / mp.mpf(v[1]))
        # the bracket rises as (x − x₀)², from terms of order x
        t.near(f"page_thorne{v}", g[0], F, 3e-15 / float(dx)**2 + 2e-14)
        # 3 − Z₁ ≈ (8/3)a² cancels in the closed form, so a small spin costs figures: 1e-8 at worst, near |a| = 1e-8
        t.near(f"isco{v}", g[1], r0, 2e-15 + (min(1e-15 / abs(v[0]), 2e-8) if v[0] else 0))
    for a in (0.0, 0.9):
        r0 = float(x0_guess(mp.mpf(a))**2)
        grid = [r0 * (1.02 + 0.04 * k) for k in range(60)]
        fl = [flux(a, r)[0] for r in grid[::4]]
        k = 4 * max(range(len(fl)), key=lambda i: fl[i])
        lo, hi = mp.mpf(grid[max(k - 4, 0)]), mp.mpf(grid[k + 4])
        for _ in range(45):                                             # golden section
            p, q = hi - (hi - lo) * mp.mpf("0.6180339887"), lo + (hi - lo) * mp.mpf("0.6180339887")
            lo, hi = (p, hi) if flux(a, p)[0] < flux(a, q)[0] else (lo, q)
        pk = flux(a, (lo + hi) / 2)[0]
        rows = [[a, 0.0, 40.0, 9000.0, R.uniform(r0 * 1.05, 39)] for _ in range(5)]
        for v, g in zip(rows, kitf("disc_t", rows)):
            t.near(f"temperature{v}", g[0], 9000 * (flux(a, v[4])[0] / pk)**mp.mpf("0.25"), 1e-11)
    # the camera: carry the photon's four-momentum through two boosts and contract with both observers
    rows = []
    for _ in range(60):
        d = [R.gauss(0, 1) for _ in range(3)]
        n = sum(c * c for c in d)**0.5
        b = [R.uniform(-0.5, 0.5) for _ in range(3)]
        rows.append([R.uniform(0, 0.99), R.uniform(3, 60), R.uniform(0.3, 2.8), R.choice([0.0, 1.0]), *b, *(c / n for c in d), R.uniform(7, 40)])
    for v, g in zip(rows, kitf("camera", rows)):
        a, r, th = map(mp.mpf, v[:3])
        S, D = r * r + (a * mp.cos(th))**2, r * r - 2 * r + a * a
        A = (r * r + a * a)**2 - a * a * D * mp.sin(th)**2
        al, w, vp = mp.sqrt(S * D / A), 2 * a * r / A, mp.sqrt(A / S) * mp.sin(th)
        vf = vp * (0 - w) / al if v[3] else mp.mpf(0)
        k = [mp.mpf(1)] + [-mp.mpf(c) for c in v[7:10]]                 # camera frame, energy 1
        for be in ([mp.mpf(c) for c in v[4:7]], [mp.mpf(0), mp.mpf(0), vf]):
            g2 = 1 / mp.sqrt(1 - sum(c * c for c in be))
            bk = sum(p * q for p, q in zip(be, k[1:]))
            k = [g2 * (k[0] + bk)] + [k[1 + i] + be[i] * (g2 * k[0] + g2**2 / (g2 + 1) * bk) for i in range(3)]
        t.near(f"doppler{v}", g[3], 1 / k[0], 5e-15)
        for i in range(3):
            t.near(f"d_zamo{v}", g[i], -k[1 + i] / k[0], 5e-15, 1)
        # p_t, p_φ in Boyer-Lindquist, and the disc's four-velocity from the metric
        pphi = vp * k[3]
        En = al * k[0] + w * pphi
        lam = pphi / En
        re = mp.mpf(v[10])
        Oe = 1 / (re**mp.mpf(1.5) + a)
        ute = 1 / mp.sqrt(1 - 2 / re + 4 * a / re * Oe - (re**2 + a**2 + 2 * a * a / re) * Oe**2)
        t.near(f"g{v}", g[4], 1 / (En * ute * (1 - Oe * lam)), 3e-14)


@check("LEN-9", "Circular orbits found by bisection, against the closed forms",
       sympy="grkit-metric/circular.rs:photon_orbit grkit-metric/circular.rs:isco", code="grkit-metric/circular.rs:photon_orbit grkit-metric/circular.rs:isco")
def circles(t):
    # charged, no spin: null circles at (r²/f)' = 0, and E² = f²/(f − rf'/2) is least at r³ − 6r² + 9q²r − 4q⁴ = 0
    r, q = sp.symbols("r q", positive=True)
    f = 1 - 2 / r + q**2 / r**2
    t.zero("photon circle", sp.cancel(sp.diff(r**2 / f, r) * f**2 * r / 2 - (r**2 - 3 * r + 2 * q**2)))
    E2 = f**2 / (f - r * sp.diff(f, r) / 2)
    t.zero("ISCO", sp.rem(sp.numer(sp.cancel(sp.diff(E2, r))), r**3 - 6 * r**2 + 9 * q**2 * r - 4 * q**4, r))
    # spinning: Bardeen, Press & Teukolsky's photon radius 2(1 + cos(⅔ arccos(∓a))) solves r^{3/2} − 3r^{1/2} ± 2a = 0
    c = sp.symbols("c", real=True)                                      # √r = 2cos c, ∓a = cos 3c
    t.zero("photon circle in Kerr", sp.expand_trig(sp.expand((2 * sp.cos(c))**3 - 3 * (2 * sp.cos(c)) - 2 * sp.cos(3 * c))))
    t.zero("its radius", sp.expand_trig(2 * (1 + sp.cos(2 * c)) - (2 * sp.cos(c))**2))
    R = t.rng
    rows, want = [], []
    for k in range(40):
        a, Q = (R.uniform(0, 0.99), 0.0) if k % 2 else (0.0, R.uniform(0, 0.99))
        s = R.choice([1.0, 0.0])
        rows.append([1.0, a, Q, s, 1.001 * float(1 + mp.sqrt(1 - mp.mpf(a)**2 - mp.mpf(Q)**2)), 20.0])
        A, Q = mp.mpf(a) * (1 if s else -1), mp.mpf(Q)
        if a:
            z1 = 1 + mp.cbrt(1 - A * A) * (mp.cbrt(1 + A) + mp.cbrt(1 - A))
            z2 = mp.sqrt(3 * A * A + z1 * z1)
            want.append((2 * (1 + mp.cos(2 * mp.acos(-A) / 3)), 3 + z2 - mp.sign(A) * mp.sqrt((3 - z1) * (3 + z1 + 2 * z2))))
        else:
            want.append(((3 + mp.sqrt(9 - 8 * Q**2)) / 2, max(mp.re(z) for z in mp.polyroots([1, -6, 9 * Q**2, -4 * Q**4]) if abs(mp.im(z)) < 1e-20)))
    for v, g, w in zip(rows, kitf("circular", rows), want):
        t.near(f"photon circle{v}", g[0], w[0], 2e-14)
        t.near(f"ISCO{v}", g[1], w[1], 1e-12)
