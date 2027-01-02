"""Gas that holds itself together: a ball of it at rest by Newton and by Einstein, the waves between two cells, and how two balls begin."""
import mpmath as mp
import sympy as sp

from cas import check, kitf

BAL, CLO = "grkit-methods/ball.rs:", "grkit-methods/clouds.rs:"


def lane(n, upto=None):
    """Lane and Emden's ball in 20 digits: where it ends and −θ′ there, or θ and −θ′ at `upto`."""
    f = lambda x, y: [y[1], -mp.power(y[0], n) - 2 * y[1] / x]
    x0 = mp.mpf("0.1")
    # the series from the middle, whose terms follow from the equation
    c = [mp.mpf(1)]
    for k in range(1, 16):
        # θⁿ as a series in ξ², by Miller's recurrence
        p = [mp.mpf(1)]
        for j in range(1, k):
            p.append(sum((n * i - (j - i)) * c[i] * p[j - i] for i in range(1, j + 1)) / j)
        c.append(-p[k - 1] / ((2 * k) * (2 * k + 1)))
    th = sum(a * x0**(2 * k) for k, a in enumerate(c))
    dth = sum(2 * k * a * x0**(2 * k - 1) for k, a in enumerate(c) if k)
    sol = mp.odefun(f, x0, [th, dth], tol=mp.mpf(10)**-16)
    if upto is not None:
        y = sol(upto)
        return y[0], -y[1]
    # by Newton's rule from before the end, where θ is still positive
    x = x0
    step = mp.mpf("0.25")
    while sol(x + step)[0].real > mp.mpf("0.05"):
        x += step
    for _ in range(60):
        y = sol(x)
        x += mp.mpf("0.9") * y[0] / -y[1]  # never past it, where θⁿ is no number
    y = sol(x)
    return x, -y[1]


@check("CLO-1", "A ball of gas in balance with its own gravity: Lane and Emden's equation, its closed form for n = 1, and what a heavier ball of the same size has", sympy=" ".join(BAL + n for n in ("new", "at", "within", "deepest")) + " " + CLO + "weigh", code=" ".join(BAL + n for n in ("new", "at", "within")))
def _(t):
    r, a, K, n, rc, x, f = sp.symbols("r a K n rho_c xi f", positive=True)
    th = sp.Function("theta")
    # dP/dr = −ρ m/r², dm/dr = 4πr²ρ with ρ = ρc θⁿ, P = K ρ^(1 + 1/n), r = a ξ
    rho = rc * th(x)**n
    P = K * rc**(1 + 1 / n) * th(x)**(n + 1)
    m = -sp.diff(P, x) / a * (a * x)**2 / rho
    scale = K * (n + 1) * rc**(1 / n - 1) / (4 * sp.pi)
    lane_ = sp.diff(x**2 * sp.diff(th(x), x), x) / x**2 + th(x)**n
    t.zero("Lane and Emden", sp.simplify((sp.diff(m, x) / a - 4 * sp.pi * (a * x)**2 * rho).subs(a, sp.sqrt(scale)).doit() / (4 * sp.pi * scale * x**2 * rc) + lane_))
    s = sp.sin(x) / x
    t.zero("n = 1", sp.simplify(sp.diff(x**2 * sp.diff(s, x), x) / x**2 + s))
    t.zero("its mass", sp.simplify(sp.integrate(x**2 * s, x) - (sp.sin(x) - x * sp.cos(x))))
    # P = 4π a² ρc²/(n + 1) in the middle, as the code has it, and f times the mass at the same a has f² times that
    t.zero("the middle", sp.simplify((K * rc**(1 + 1 / n) - 4 * sp.pi * scale * rc**2 / (n + 1))))
    mid = lambda rc: 4 * sp.pi * a**2 * rc**2 / (n + 1)
    t.zero("heavier", sp.simplify(mid(f * rc) - f**2 * mid(rc)))
    with mp.workdps(20):
        for g in ("1.5", "1.6", "1.75", "2"):
            n_ = 1 / (mp.mpf(g) - 1)
            end, slope = lane(n_) if g != "2" else (mp.pi, 1 / mp.pi)
            for u in ("0.2", "0.55", "0.9"):
                M, R = mp.mpf("0.7"), mp.mpf("1.3")
                got = kitf("clouds.ball", [[float(g), float(M), float(R), float(R * mp.mpf(u))]])[0]
                xi = mp.mpf(u) * end
                th_, dth = lane(n_, xi) if g != "2" else (mp.sin(xi) / xi, (mp.sin(xi) - xi * mp.cos(xi)) / xi**2)
                mid_ = end / (3 * slope) * M / (4 * mp.pi / 3 * R**3)
                t.near("ξ₁", got[0], end, 1e-8)
                t.near("−θ′", got[1], slope, 1e-8)
                t.near("density", got[2], mid_ * th_**n_, 3e-6)  # read off evenly between 2000 rows
                t.near("pressure", got[3], 4 * mp.pi * (R / end)**2 * mid_**2 / (n_ + 1) * th_**(n_ + 1), 3e-6)
                t.near("within", got[4], xi**2 * dth / (end**2 * slope), 3e-3)  # and by whole rows


@check("CLO-2", "The same by Einstein: the equation of Tolman, Oppenheimer and Volkoff with the enthalpy in place of the radius, and the last ball that is stable", sympy=BAL + "star", code=" ".join(BAL + n for n in ("star", "last")))
def _(t):
    K, g, rho, r, m = sp.symbols("K Gamma rho r m", positive=True)
    P = K * rho**g
    e = rho + P / (g - 1)
    # dh = dP/(e + P) is that of ln((e + P)/ρ), and that is ln(1 + Γ/(Γ − 1) P/ρ)
    h = sp.log(1 + g / (g - 1) * P / rho)
    t.zero("the enthalpy", sp.simplify(sp.diff(h, rho) - sp.diff(P, rho) / (e + P)))
    # far from light's speed the equation is Newton's
    c = sp.symbols("c", positive=True)
    pull = (e + P / c**2) * (m + 4 * sp.pi * r**3 * P / c**2) / (r * (r - 2 * m / c**2))
    t.zero("Newton's", sp.limit(pull, c, sp.oo) - e * m / r**2)

    def star(G, s):
        """Mass and radius for the pressure over the density `s` in the middle, K = 1."""
        n = 1 / (G - 1)
        rc = s**n
        hc = mp.log(1 + G / (G - 1) * s)
        ec, Pc = rc + n * s * rc, s * rc
        # in steps of √(hc − h), for which r begins evenly, by Runge and Kutta's rule, and twice as fine for the error
        def go(N):
            w = mp.sqrt(hc) / N
            r0 = mp.sqrt(3 / (2 * mp.pi * (ec + 3 * Pc)))  # r = r0 √(hc − h) at first
            y = [r0, 4 * mp.pi / 3 * ec * r0**3]  # r/x, m/x³ with x = √(hc − h)
            def f(x, y):
                r, m = y
                h = hc - x * x
                q = max((mp.exp(h) - 1) * (G - 1) / G, 0)
                rho = q**n if q > 0 else mp.mpf(0)
                P = q * rho
                e = rho + n * P
                d = 2 * x * r * (r - 2 * m) / (m + 4 * mp.pi * r**3 * P)
                return [d, 4 * mp.pi * r * r * e * d]
            x = w
            y = [y[0] * x, y[1] * x**3]
            for _ in range(N - 1):
                a = f(x, y)
                b = f(x + w / 2, [u + w / 2 * v for u, v in zip(y, a)])
                c_ = f(x + w / 2, [u + w / 2 * v for u, v in zip(y, b)])
                d = f(x + w, [u + w * v for u, v in zip(y, c_)])
                y = [u + w / 6 * (p + 2 * q + 2 * r_ + s_) for u, p, q, r_, s_ in zip(y, a, b, c_, d)]
                x += w
            return y
        return go(400)
    with mp.workdps(16):
        for G, s in ((mp.mpf(5) / 3, "0.15"), (mp.mpf("1.5"), "0.03"), (mp.mpf(2), "0.3")):
            r_, m_ = star(G, mp.mpf(s))
            got = kitf("clouds.star", [[float(G), float(s)]])[0]
            t.near("mass", got[0], m_, 2e-5)
            t.near("radius", got[1], r_, 1e-3)
        # the most mass for Γ = 5/3 lies between two that have less, and 2m/R there
        G = mp.mpf(5) / 3
        (compact, warm), = kitf("clouds.last", [[float(G)]])
        top = star(G, mp.mpf(warm))[1]
        t.true("it is the heaviest", all(star(G, mp.mpf(warm) * k)[1] < top for k in (mp.mpf("0.97"), mp.mpf("1.03"))))
        t.near("R/2m = 3.716", 1 / compact, mp.mpf("3.716003"), 3e-3)


@check("CLO-3", "The waves between two cells: what each of the outer ones keeps, and that a contact and a shock by themselves go through as they are", sympy=CLO + "waves", code=CLO + "waves")
def _(t):
    r, v, p, e, s, S, g = sp.symbols("rho v p e s S gamma", positive=True)
    m = r * (s - v)
    star = m / (s - S)
    ps = p + m * (S - v)
    es = ((s - v) * e - p * v + ps * S) / (s - S)
    # Rankine and Hugoniot across the wave s: F* − F = s (U* − U)
    t.zero("mass", sp.simplify(star * S - r * v - s * (star - r)))
    t.zero("momentum", sp.simplify(star * S**2 + ps - r * v**2 - p - s * (star * S - r * v)))
    t.zero("energy", sp.simplify((es + ps) * S - (e + p) * v - s * (es - e)))
    rows = []
    for _i in range(200):
        side = lambda: [t.rng.uniform(0.1, 3), t.rng.uniform(-1.5, 1.5), t.rng.uniform(-1, 1), t.rng.uniform(-1, 1), t.rng.uniform(0.1, 3), t.rng.uniform(0, 1)]
        rows.append([t.rng.uniform(1.3, 2), float(_i % 3)] + side() + side())
    for row, got in zip(rows, kitf("clouds.waves", rows)):
        G, k = mp.mpf(row[0]), int(row[1])
        L, R = ([mp.mpf(x) for x in row[i:i + 6]] for i in (2, 8))
        full = lambda w: [w[0], w[0] * w[1], w[0] * w[2], w[0] * w[3], w[4] / (G - 1) + w[0] * (w[1]**2 + w[2]**2 + w[3]**2) / 2, w[0] * w[5]]
        def flow(w):
            u = full(w)
            f = [x * w[1 + k] for x in u]
            f[1 + k] += w[4]
            f[4] += w[4] * w[1 + k]
            return f
        c = [mp.sqrt(G * w[4] / w[0]) for w in (L, R)]
        sl, sr = min(L[1 + k] - c[0], R[1 + k] - c[1]), max(L[1 + k] + c[0], R[1 + k] + c[1])
        al, ar = L[0] * (sl - L[1 + k]), R[0] * (sr - R[1 + k])
        mid = (R[4] - L[4] + al * L[1 + k] - ar * R[1 + k]) / (al - ar)
        def behind(w, s):
            u = [w[0] * (s - w[1 + k]) / (s - mid) * x for x in (1, w[1], w[2], w[3], full(w)[4] / w[0] + (mid - w[1 + k]) * (mid + w[4] / (w[0] * (s - w[1 + k]))), w[5])]
            u[1 + k] = u[0] * mid
            return [a + s * (b - c_) for a, b, c_ in zip(flow(w), u, full(w))]
        want = flow(L) if sl >= 0 else behind(L, sl) if mid >= 0 else behind(R, sr) if sr > 0 else flow(R)
        for a, b in zip(got, want):
            t.near("flow", a, b, 1e-13, max(1, abs(b)))


@check("CLO-4", "How two clouds begin: as points they have the energy and the nearest approach that is asked for, and their centre of mass is at rest", sympy=CLO + "starts", code=CLO + "starts")
def _(t):
    G, q, E, d = sp.symbols("M q E d", positive=True)
    # at the nearest point all of the speed is across: h = q v, v² = 2(E + M/q)
    h = q * sp.sqrt(2 * (E + G / q))
    rate = lambda r: 2 * (E + G / r) - h**2 / r**2  # (dr/dt)²
    t.zero("nearest", sp.simplify(rate(q)))
    rows = [[t.rng.uniform(0.001, 0.1), t.rng.uniform(0.001, 0.1), t.rng.uniform(0.4, 2), t.rng.uniform(0.4, 2), t.rng.uniform(0.02, 1), t.rng.uniform(0.9, 1.5), 1.3] for _ in range(40)]
    for row, got in zip(rows, kitf("clouds.starts", rows)):
        m1, m2, r1, r2, near, fast, apart = map(mp.mpf, row)
        a, u, b, v = got[0:3], got[3:6], got[6:9], got[9:12]
        M = m1 + m2
        D = apart * (r1 + r2)
        w = [mp.mpf(v[i]) - mp.mpf(u[i]) for i in range(3)]
        t.near("apart", mp.mpf(b[0]) - mp.mpf(a[0]), D, 1e-14)
        t.near("speed", sum(x * x for x in w), fast**2 * 2 * M / D, 1e-13)
        E_ = sum(x * x for x in w) / 2 - M / D
        h_ = D * w[1]
        q_ = near * (r1 + r2)
        t.near("nearest", 2 * (E_ + M / q_) * q_**2, h_**2, 1e-12)
        for i in range(3):
            t.near("at rest", m1 * mp.mpf(u[i]) + m2 * mp.mpf(v[i]), 0, 1e-15, 1)
            t.near("in the middle", m1 * mp.mpf(a[i]) + m2 * mp.mpf(b[i]), 0, 1e-15, 1)


@check("CLO-5", "On the cells: gravity does no work that is not in its own energy, and the gas has no pull on itself", sympy=CLO + "step")
def _(t):
    # Σ ∇²φ · slope of φ over a block with nothing beyond it, by hand on a small cube of any numbers
    n = 3
    cells = {(i, j, k): sp.Symbol(f"p{i}{j}{k}") for i in range(n) for j in range(n) for k in range(n)}
    at = lambda *p: cells.get(p, sp.Integer(0))
    total = 0
    for i in range(-1, n + 1):
        for j in range(-1, n + 1):
            for k in range(-1, n + 1):
                bend = at(i + 1, j, k) + at(i - 1, j, k) + at(i, j + 1, k) + at(i, j - 1, k) + at(i, j, k + 1) + at(i, j, k - 1) - 6 * at(i, j, k)
                total += bend * (at(i + 1, j, k) - at(i - 1, j, k))
    t.zero("no pull on itself", sp.expand(total))
    F = sp.symbols("F0:6")
    phi = sp.symbols("phi0:7")
    work = sum(-(F[i - 1] * (phi[i] - phi[i - 1]) + F[i] * (phi[i + 1] - phi[i])) / 2 for i in range(1, 6))
    stays = sum(phi[i] * (F[i - 1] - F[i]) for i in range(1, 6))
    t.zero("work", sp.expand(work + stays - F[0] * (phi[0] + phi[1]) / 2 + F[5] * (phi[5] + phi[6]) / 2))
