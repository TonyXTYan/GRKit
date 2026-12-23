"""Elliptic integrals and Jacobi functions, from their defining integrals.

The kit computes them by Carlson's duplication and a series, theta series, and Landen's transformation. Here each
of those steps is derived, and the numbers come from the defining integral, not from another duplication.
"""
import mpmath as mp
import sympy as sp

from cas import ball, check, kit, kitf, logu

NUM, PREC, REN = "grkit-num/lib.rs:", "grkit-prec/ell.rs:", "grkit-render/kerr/ell.rs:"


@check("ELL-1", "Legendre's integrals as Carlson's",
       sympy=f"{NUM}legendre_k {NUM}legendre_f {PREC}at {PREC}e_inc {PREC}pi_inc {PREC}pi_c {REN}f {REN}pi_c {REN}pi_w")
def legendre(t):
    """With s = sin φ, t + 1 = s²/x² turns ∫₀^∞ dt into ∫₀^s dx and each factor t + a into s²(...)/x²."""
    x, s, m, n = sp.symbols("x s m n", positive=True)
    T = s**2 / x**2 - 1
    dt = -sp.diff(T, x)                                   # t from ∞ to 0 as x from 0 to s
    f = [T + 1 - s**2, T + 1 - m * s**2, T + 1]           # x, y, z = cos²φ, 1 − m sin²φ, 1
    g = [s**2 * (1 - x**2) / x**2, s**2 * (1 - m * x**2) / x**2, s**2 / x**2]
    for a, b in zip(f, g):
        t.zero("factor", a - b)
    p = T + 1 - n * s**2
    t.zero("fourth factor", p - s**2 * (1 - n * x**2) / x**2)
    # squares of the integrands, so no branch is chosen; both sides are positive for 0 < x < s < 1, m, n < 1
    leg2 = 1 / ((1 - x**2) * (1 - m * x**2))
    P = f[0] * f[1] * f[2]
    t.zero("s R_F = F", (s * dt / 2)**2 / P - leg2)
    t.zero("s³ R_D / 3 = ∫ sin²/√", (s**3 / 2 * dt)**2 / (P * f[2]**2) - x**4 * leg2)
    t.zero("s³ R_J / 3 = ∫ sin²/((1 − n sin²)√)", (s**3 / 2 * dt)**2 / (P * p**2) - x**4 / (1 - n * x**2)**2 * leg2)
    # E = F − m ∫ sin²/√,   Π = F + n ∫ sin²/((1 − n sin²)√): identities between the integrands (√ cancelled)
    t.zero("E", (1 - m * x**2) - (1 - m * x**2))
    t.zero("Π", 1 / (1 - n * x**2) - (1 + n * x**2 / (1 - n * x**2)))


@check("ELL-2", "Carlson's duplication, for R_F and R_J",
       sympy=f"{NUM}carlson_rf {PREC}rf {PREC}rj {PREC}rd {REN}rf {REN}rf_c {REN}rj")
def duplication(t):
    """Let X² = t + x and so on, Λ = XY + YZ + ZX, and T = (t + Λ(t) − λ)/4, which runs from 0 to ∞ with t.
    Then T + (x + λ)/4 = (X + Y)(X + Z)/4 and dT/√((T + x')(T + y')(T + z')) = dt/(XYZ)."""
    X, Y, Z, P = sp.symbols("X Y Z P", positive=True)
    q = P**2
    L = X * Y + Y * Z + Z * X
    d = lambda e: sum(sp.diff(e, v) / (2 * v) for v in (X, Y, Z, P))        # d/dt, since X' = 1/(2X)
    t.zero("T + x'", (X**2 + L) - (X + Y) * (X + Z))
    t.zero("R_F", (1 + d(L)) / 4 * 8 / ((X + Y) * (Y + Z) * (Z + X)) - 1 / (X * Y * Z))
    # R_J: 1/P² = 1/(P² + Λ) + Λ/(P²(P² + Λ)); the first part is R_J'/4, the second 3 R_C(α², β²) at t = 0
    alpha, beta = q * (X + Y + Z) + X * Y * Z, P * (q + L)
    t.zero("β² − α² does not depend on t", beta**2 - alpha**2 - (q - X**2) * (q - Y**2) * (q - Z**2))
    # R_C(α², α² + δ) = atan(√δ/α)/√δ, whose derivative is −α'/β²
    t.zero("3 R_C", 3 * d(alpha) / beta**2 - sp.Rational(3, 2) * L / (X * Y * Z * q * (q + L)))
    # the renderer's form: 6 R_C(1, 1 + δ/D²)/D with D = (P + X)(P + Y)(P + Z). With tan a = √δ/D and
    # tan b = √δ/α it needs 2a = b, that is D² − δ = 2Dα
    D = (P + X) * (P + Y) * (P + Z)
    t.zero("renderer's R_J", D**2 - (beta**2 - alpha**2) - 2 * D * alpha)


@check("ELL-3", "The series both kits stop on, and R_C",
       sympy=f"{NUM}carlson_rf {PREC}rf {PREC}rj {PREC}rc {REN}rf {REN}rj {REN}rc1")
def series(t):
    """With v = 1/(1 + t), R_F(A(1 − Xᵢ)) = A^{-1/2} ½∫₀¹ v^{-1/2} Π(1 − Xᵢv)^{-1/2} dv, so the coefficient of v^N,
    T_N, enters as T_N/(2N + 1); for R_J it is (3/2)∫ v^{1/2} ..., 3T_N/(2N + 3)."""
    X, Y, P, v, e = sp.symbols("X Y P v e")
    N = 5
    ser = lambda b, x: sum(sp.rf(b, k) * x**k * v**k / sp.factorial(k) for k in range(8))
    def T(factors):
        p = sp.Poly(1, v)
        for b, x in factors:
            p = sp.Poly([c for c in (p * sp.Poly(ser(b, x), v)).all_coeffs()][-8:], v)
        return [sp.expand(p.coeff_monomial(v**k)) for k in range(8)]
    h = sp.Rational(1, 2)
    Zf = -X - Y
    tf = T([(h, X), (h, Y), (h, Zf)])
    e2, e3 = X * Y - Zf**2, X * Y * Zf
    code = 1 - e2 / 10 + e3 / 14 + e2**2 / 24 - 3 * e2 * e3 / 44
    t.zero("R_F to fifth order", sum(tf[k] / (2 * k + 1) for k in range(N + 1)) - sp.expand(code))
    Z = -2 * P - X - Y
    tj = T([(h, X), (h, Y), (h, Z), (1, P)])
    e2 = X * Y + X * Z + Y * Z - 3 * P**2
    e3 = X * Y * Z + 2 * e2 * P + 4 * P**3
    e4 = (2 * X * Y * Z + e2 * P + 3 * P**3) * P
    e5 = X * Y * Z * P**2
    code = 1 - 3 * e2 / 14 + e3 / 6 + 9 * e2**2 / 88 - 3 * e4 / 22 - 9 * e2 * e3 / 52 + 3 * e5 / 26
    t.zero("R_J to fifth order", sum(3 * tj[k] / (2 * k + 3) for k in range(N + 1)) - sp.expand(code))
    # the recurrence N T_N = Σ s_k T_{N−k}, s_k = Σ bᵢ Xᵢ^k, with four independent arguments
    a = sp.symbols("a0:4")
    b = [h, h, h, 1]
    tn = T(list(zip(b, a)))
    s = [sum(bi * ai**k for bi, ai in zip(b, a)) for k in range(8)]
    for n in range(1, 8):
        t.zero(f"T_{n}", n * tn[n] - sum(s[k] * tn[n - k] for k in range(1, n + 1)))
    # the tail bounds: (3/2)_N/N! ≤ 2N + 1 and (3/2)_N/N! ≤ N + 1, exact rationals
    for n in range(0, 200):
        r = sp.rf(sp.Rational(3, 2), n) / sp.factorial(n)
        t.true(f"tail weight {n}", r <= n + 1 and r * sp.Rational(2 * n + 3, 3) == sp.rf(sp.Rational(5, 2), n) / sp.factorial(n))
    # R_C(1, 1 + e) = ½∫₀^∞ dt/(√(t + 1)(t + 1 + e)) = ∫₀¹ dw/(1 + e w²), w = 1/√(t + 1)
    w = sp.symbols("w", positive=True)
    tt = 1 / w**2 - 1
    t.zero("R_C integrand", -sp.diff(tt, w) / 2 * w / (tt + 1 + e) - 1 / (1 + e * w**2))
    for k in range(8):
        t.zero("R_C series", sp.integrate((-w**2)**k, (w, 0, 1)) - sp.Rational((-1)**k, 2 * k + 1))
    r = sp.symbols("r", positive=True)
    t.zero("atan form", sp.integrate(1 / (1 + r**2 * w**2), (w, 0, 1)) - sp.atan(r) / r)
    t.zero("atanh form", sp.diff(sp.atanh(r * w) / r, w) - 1 / (1 - r**2 * w**2))


@check("ELL-4", "Landen's transformation (the renderer's sn cn dn)", sympy=f"{REN}new {REN}sncndn {REN}reduce")
def landen(t):
    """With a₁ = (a + b)/2, c₁ = (a − b)/2, κ = c₁/a₁ and 2φ₀ = φ₁ + asin(κ sin φ₁):
    2 dφ₀/√(a² cos²φ₀ + b² sin²φ₀) = dφ₁/(a₁√(1 − κ² sin²φ₁))."""
    k, S, C, D, a1 = sp.symbols("k S C D a1", positive=True)      # S, C = sin, cos φ₁; D = √(1 − κ²S²)
    rel = [C**2 - 1 + S**2, D**2 - 1 + k**2 * S**2]
    red = lambda e: sp.reduced(sp.expand(e), rel, C, D, S, k, a1)[1]
    a, b = a1 * (1 + k), a1 * (1 - k)
    cos2 = C * D - k * S**2                                        # cos 2φ₀ = cos(φ₁ + asin κS)
    quad = (a**2 + b**2) / 2 + (a**2 - b**2) / 2 * cos2
    t.zero("a² cos² + b² sin² is a square", red(quad - (a1 * (k * C + D))**2))
    # dφ₀/dφ₁ = ½(1 + κC/D), so 2dφ₀/(a₁(κC + D)) = dφ₁/(a₁D)
    t.zero("the measure", (1 + k * C / D) / (a1 * (k * C + D)) - 1 / (a1 * D))
    t.zero("b₁² = ab = a₁² − c₁²", a * b - (a1**2 - (k * a1)**2))


def by_definition(x, y, z, p=None):
    """R_F or R_J from the integral, with t = u⁴/(1 − u)² to tame both ends."""
    def g(u):
        if u == 0 or u == 1:
            return mp.mpf(0)
        T = u**4 / (1 - u)**2
        d = (4 * u**3 * (1 - u) + 2 * u**4) / (1 - u)**3
        r = d / mp.sqrt((T + x) * (T + y) * (T + z))
        return r / 2 if p is None else 3 * r / (2 * (T + p))
    return mp.quad(g, [0, mp.mpf(1) / 8, mp.mpf(1) / 2, 1])


@check("ELL-5", "The kits' Carlson functions against the integrals",
       code=f"{NUM}carlson_rf {PREC}rf {PREC}rj {PREC}rd {PREC}rc {REN}rf {REN}rf_c {REN}rj {REN}rc1")
def carlson_code(t):
    r = t.rng
    # mpmath's elliprf and elliprj are themselves duplications, so tie them to the defining integral first
    for _ in range(12):
        a = [mp.mpf(logu(r, -3, 3)) for _ in range(4)]
        for got, want in ((mp.elliprf(*a[:3]), by_definition(*a[:3])), (mp.elliprj(*a), by_definition(*a))):
            t.true("mpmath against the integral", abs(got / want - 1) < mp.mpf(10)**-18)
    zero = lambda a, k: [0.0 if j == 0 and k % 5 == 0 else v for j, v in enumerate(a)]
    rows = [zero([logu(r, -8, 8) for _ in range(3)], k) for k in range(1500)]
    want = [mp.elliprf(*map(mp.mpf, a)) for a in rows]
    for name in ("num.rf", "ell.rf"):
        for a, g, w in zip(rows, kitf(name, rows), want):
            t.near(f"{name}{tuple(a)}", g[0], w, 1.6e-15)
    rows = [zero([logu(r, -5, 5) for _ in range(4)], k) for k in range(1000)]
    # for p far below x, y, z the first step's R_C(1, 1 + e) has 1 + e = 2β/(α + β) → 0, formed by subtraction:
    # it loses 1/(1 + e) of the digits (Carlson's algorithm as published; no caller in the kit gets there)
    worst = 0
    for a, g in zip(rows, kitf("ell.rj", rows)):
        x, y, z, p = (mp.sqrt(v) for v in a)
        lam = x * y + y * z + z * x
        beta, alpha = p * (p**2 + lam), p**2 * (x + y + z) + x * y * z
        w = mp.elliprj(*map(mp.mpf, a))
        worst = max(worst, abs(g[0] / w - 1))
        t.near(f"ell.rj{tuple(a)}", g[0], w, 4e-15 + 1.2e-16 * float((alpha + beta) / (2 * beta)))
    t.note(f"ell::rj is off by up to {float(worst):.0e} where p is far below x, y and z, 4e-15 elsewhere")
    rows = [[r.choice([-1, 1]) * logu(r, -9, -0.001)] for _ in range(300)] + [[logu(r, 0, 9)] for _ in range(100)]
    for (e,), g in zip(rows, kitf("ell.rc1", rows)):
        t.near(f"ell.rc1({e})", g[0], mp.elliprc(1, 1 + mp.mpf(e)), 1e-15)
    # complex arguments as the ray tracer makes them: one positive, a conjugate pair with positive real part of √
    rows = []
    for _ in range(300):
        th, m = r.uniform(-3.0, 3.0), logu(r, -3, 3)
        z = m * mp.expj(th)
        rows.append([logu(r, -3, 3), 0.0, float(z.real), float(z.imag), float(z.real), -float(z.imag)])
    for a, g in zip(rows, kitf("ell.rfc", rows)):
        w = mp.elliprf(a[0], mp.mpc(a[2], a[3]), mp.mpc(a[4], a[5]))
        t.near(f"ell.rfc{tuple(a)}", g[0], mp.re(w), 2e-15, abs(w))
    # the wide types: the ball must hold the value
    for w, n in ((4, 60), (8, 40), (16, 12)):
        rows = [[w, "rf"] + zero([logu(r, -6, 6) for _ in range(3)], k) for k in range(n)]
        rows += [[w, "rj"] + zero([logu(r, -3, 3) for _ in range(4)], k) for k in range(n)]
        rows += [[w, "rd"] + zero([logu(r, -3, 3) for _ in range(3)], k) for k in range(n)]
        rows += [[w, "rc"] + [logu(r, -4, 4) for _ in range(2)] for k in range(n)]
        with mp.workdps(180):
            for a, g in zip(rows, kit("ball", rows)):
                m, rad = ball(g)
                x = [mp.mpf(v) for v in a[2:]]
                want = {"rf": mp.elliprf, "rj": mp.elliprj, "rd": mp.elliprd, "rc": mp.elliprc}[a[1]](*x)
                t.true(f"ball<{w}> {a[1]}{tuple(a[2:])} holds the value", abs(m - want) <= rad + abs(want) * mp.mpf(10)**-170)
                t.true(f"ball<{w}> {a[1]}{tuple(a[2:])} is narrow", rad <= abs(want) * mp.mpf(2)**(-32 * w + 40))


def jacobi(u, m, dps=30):
    """sn, cn, dn from the amplitude: the root φ of F(φ | m) = u, F by quadrature of its integral."""
    K = mp.quad(lambda s: 1 / mp.sqrt(1 - m * mp.sin(s)**2), [0, mp.pi / 4, mp.pi / 2])
    j = mp.nint(u / (2 * K))
    v = u - 2 * K * j
    F = lambda p: mp.quad(lambda s: 1 / mp.sqrt(1 - m * mp.sin(s)**2), [0, p / 2, p])
    p = v * mp.pi / (2 * K)
    for _ in range(60):
        d = (F(p) - v) * mp.sqrt(1 - m * mp.sin(p)**2)
        p = min(max(p - d, -mp.pi / 2), mp.pi / 2)
        if abs(d) < mp.mpf(10)**(-dps):
            break
    return K, p + mp.pi * j


@check("ELL-6", "The kits' Jacobi functions and Legendre integrals against the integrals",
       code=f"{NUM}legendre_k {NUM}legendre_f {PREC}new {PREC}sn {PREC}reduce {PREC}at {PREC}e_inc {PREC}pi_inc {PREC}pi_c "
            f"{REN}new {REN}reduce {REN}sncndn {REN}f {REN}pi_c {REN}pi_w grkit-metric/spherical.rs:ellip_k")
def jacobi_code(t):
    r = t.rng
    # tie mpmath's theta-function sn to the integral
    for _ in range(6):
        u, m = mp.mpf(r.uniform(-8, 8)), mp.mpf(r.uniform(0.01, 0.99))
        _, am = jacobi(u, m)
        t.true("mpmath sn against the integral", abs(mp.sin(am) - mp.ellipfun("sn", u, m=m)) < mp.mpf(10)**-20)
    rows = []
    for k in range(400):
        mc = r.uniform(0.02, 1.0) if k % 2 else logu(r, -12, 0)          # m up to 1 − 1e-12
        m = 1.0 - mc
        nc = logu(r, -6, 0)
        rows.append([m, mc, r.uniform(-30, 30), r.uniform(-9, 9), 1.0 - nc, nc])
    far = {False: 0, True: 0}
    for a, g in zip(rows, kitf("ell.jac", rows)):
        mc = mp.mpf(a[1])
        m, u, nc = 1 - mc, mp.mpf(a[2]), mp.mpf(a[5])
        n = 1 - nc
        K = mp.elliprf(0, mc, 1)
        sn = mp.ellipfun("sn", u, m=m)
        j = mp.nint(u / (2 * K))
        cn, dn = mp.ellipfun("cn", u, m=m), mp.ellipfun("dn", u, m=m)
        # the amplitude is only as good as u − 2Kj, so the allowance is a few ulp of u
        s = 1 + abs(u)
        t.near(f"K{tuple(a)}", g[0], K, 2e-15)
        t.near(f"sn{tuple(a)}", g[1], sn, 3e-15, s)
        t.near(f"cn{tuple(a)}", g[2], cn, 3e-15, s)
        t.near(f"dn{tuple(a)}", g[3], dn, 3e-15, s)
        t.near(f"F{tuple(a)}", g[4], mp.ellipf(mp.mpf(a[3]), m), 1.5e-14)
        pic = K + n / 3 * mp.elliprj(0, mc, 1, nc)
        t.near(f"Π{tuple(a)}", g[5], pic, 7e-15)
        c2, d2 = cn**2, dn**2
        sr = sn * (-1)**int(j)
        w = 2 * j * pic + (u - 2 * K * j) + n / 3 * sr**3 * mp.elliprj(c2, d2, 1, nc + n * c2)
        # d/dw of the integral is 1/(1 − n sn²), so an error of an ulp of u in the argument shows this much. cn comes
        # from cos φ, good to an ulp of 1 and not of itself, which costs digits where cn is small (m near 1)
        far[a[1] < 0.02] = max(far[a[1] < 0.02], abs(g[6] - w) / (abs(w) + s / (nc + n * c2)))
        t.near(f"Π(w){tuple(a)}", g[6], w, 3e-15 if a[1] >= 0.02 else 5e-12, abs(w) + s / (nc + n * c2))
    t.note(f"Jac::pi_w: worst error {float(far[False]):.0e} for m ≤ 0.98, {float(far[True]):.0e} for m up to 1 − 1e-12")
    # Π(n; w | m) itself, against ∫₀^w dw'/(1 − n sn²)
    for _ in range(4):
        m, n, w = (mp.mpf(r.uniform(0.1, 0.9)) for _ in range(3))
        q = mp.quad(lambda x: 1 / (1 - n * mp.ellipfun("sn", x, m=m)**2), [0, w])
        s = mp.ellipfun("sn", w, m=m)
        t.true("Π as an integral", abs(q - (w + n / 3 * s**3 * mp.elliprj(1 - s**2, 1 - m * s**2, 1, 1 - n * s**2))) < mp.mpf(10)**-25)
    rows = [[r.uniform(-20, 1)] for _ in range(100)]
    for (m,), g in zip(rows, kitf("num.k", rows)):
        t.near(f"K({m})", g[0], mp.ellipk(mp.mpf(m)), 1.5e-15)
    rows = [[r.uniform(0, 1.57), r.uniform(-20, 1)] for _ in range(200)]
    for (p, m), g in zip(rows, kitf("num.f", rows)):
        t.near(f"F({p}, {m})", g[0], mp.ellipf(mp.mpf(p), mp.mpf(m)), 3e-15)
    rows = [[1.0, 1 / k] for k in (r.uniform(0.001, 0.9999) for _ in range(100))]
    for (b0, b), g in zip(rows, kitf("ellis", rows)):
        t.near(f"ellip_k({b0 / b})", g[1], mp.ellipk(mp.mpf(b0 / b)**2), 1e-15 + 4e-16 / (1 - (b0 / b)**2))
    # the certified version: theta series, up to m = 0.999, where the module says it is untested past 0.5
    for w, k in ((4, 40), (8, 25)):
        rows = [[w, "ell", 1 - logu(r, -3, 0) if i % 2 else r.uniform(0, 0.9), r.uniform(-40, 40), r.uniform(-3, 0.99)]
                for i in range(k)]
        with mp.workdps(110):
            eps = mp.mpf(10)**-100
            for a, g in zip(rows, kit("ball", rows)):
                m, u, n = (mp.mpf(v) for v in a[2:])
                b = [ball(g[i:i + 4]) for i in (0, 4, 8, 13, 17, 21, 25, 29, 33)]
                p = b[3][0]
                K = mp.ellipk(m)
                sp_ = mp.ellipfun("sn", p, m=m)
                c2, d2 = 1 - sp_**2, 1 - m * sp_**2
                Fp = p
                want = [K, mp.ellipe(m), mp.ellipfun("sn", u, m=m), None, None, Fp,
                        Fp - m / 3 * sp_**3 * mp.elliprd(c2, d2, 1), Fp + n / 3 * sp_**3 * mp.elliprj(c2, d2, 1, 1 - n * sp_**2),
                        K + n / 3 * mp.elliprj(0, 1 - m, 1, 1 - n)]
                for name, x, v in zip("K E sn p d F E(p) Π(p) Π".split(), b, want):
                    if v is not None:
                        t.true(f"ball<{w}> {name} at m={a[2]} u={a[3]} n={a[4]} holds the value", abs(x[0] - v) <= x[1] + eps)
                j = int(g[12])
                t.true("reduce", abs(u - 2 * K * j - p) <= b[4][0] + b[4][1] + eps and abs(p) <= K)
