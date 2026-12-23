"""Kerr geodesics: the closed forms of the ray tracer and of the bound orbits, and both against plain quadrature."""
import mpmath as mp
import sympy as sp

from cas import ball, check, kit, kitf, logu

RAY, DISC, CF = "grkit-render/kerr/ray.rs:", "grkit-render/kerr/disc.rs:", "grkit-prec/kerr_cf.rs:"


@check("KER-1", "Constants of a camera ray, and the radial and polar potentials, from the metric",
       sympy=f"{RAY}alpha {RAY}omega {RAY}varpi {RAY}sig {RAY}new {RAY}trace_with {RAY}trace {DISC}new "
             f"grkit-prec/problems.rs:kerr_initial grkit-prec/problems.rs:kerr_constraints grkit-metric/kerr_newman.rs:integrate_mino")
def constants(t):
    a, r, u, L, m2 = sp.symbols("a r u L mu2", real=True)
    al, si, E = sp.symbols("alpha Sigma E", positive=True)
    S = r**2 + a**2 * u**2
    D = r**2 - 2 * r + a**2
    s2 = 1 - u**2
    A = (r**2 + a**2)**2 - a**2 * D * s2
    # ZAMO form of the metric: −α² dt² + ϖ²(dφ − ω dt)² + (Σ/Δ) dr² + Σ dθ²
    alpha2, om, varpi2 = S * D / A, 2 * a * r / A, A / S * s2
    t.zero("g_tt", -alpha2 + varpi2 * om**2 + (1 - 2 * r / S))
    t.zero("g_tφ", -varpi2 * om + 2 * a * r * s2 / S)
    t.zero("g_φφ", varpi2 - (r**2 + a**2 + 2 * a**2 * r * s2 / S) * s2)
    # g^{μν}p_μp_ν = −μ²: −(E − ωL)²/α² + L²/ϖ² + (Δ p_r² + p_θ²)/Σ. Times Σ it separates:
    # Δ p_r² = R/Δ and p_θ² = Θ, with one constant Q
    Q = sp.symbols("Q", real=True)
    P = E * (r**2 + a**2) - a * L
    R = P**2 - D * (m2 * r**2 + (L - a * E)**2 + Q)
    Th = Q - u**2 * (a**2 * (m2 - E**2) + L**2 / s2)
    t.zero("Hamilton-Jacobi", S * (-(E - om * L)**2 / alpha2 + L**2 / varpi2 + m2) + R / D + Th)
    # light, per E²: the depressed quartic of roots.rs, and Θ in u: sin²θ·Θ/E² = (du/dτ)²
    lam, eta, x = sp.symbols("lambda eta x", real=True)
    light = {m2: 0, L: lam * E, Q: eta * E**2}
    Rl = sp.expand(R.subs(light) / E**2)
    t.zero("R(r)", Rl - (r**4 + (a**2 - eta - lam**2) * r**2 + 2 * (eta + (lam - a)**2) * r - a**2 * eta))
    U = sp.cancel(s2 * Th.subs(light) / E**2)
    t.zero("(du/dτ)²", U - (eta - (eta + lam**2 - a**2) * u**2 - a**2 * u**4))
    # a photon travelling along −d in the ZAMO frame with local energy 1
    dt, dp = sp.symbols("d_theta d_phi", real=True)
    vp, w = sp.symbols("varpi omega", positive=True)
    # p_φ = −ϖ d_φ, p_t = −(α − ωϖ d_φ), p_θ = −√Σ d_θ: check the ZAMO energy and momentum it gives
    pt, pphi = -(al - w * vp * dp), -vp * dp
    t.zero("local energy", -(pt + w * pphi) / al - 1)
    t.zero("local azimuthal momentum", pphi / vp + dp)
    q = sp.symbols("q", real=True)
    t.zero("η from p_θ", (q**2 + u**2 * (lam**2 / s2 - a**2)) - sp.solve(Th.subs(light) / E**2 - q**2, eta)[0])
    # bound bodies: Z(z) of problems.rs is sin²θ·Θ with μ = 1
    t.zero("Z(z)", sp.cancel(s2 * Th.subs(m2, 1)) - (Q - u**2 * (Q + L**2 + a**2 * (1 - E**2)) + a**2 * (1 - E**2) * u**4))
    # r'' = R'/2 and z'' = Z'/2 follow from (r')² = R; the code's R' is
    t.zero("R'", sp.diff(R.subs(m2, 1), r) - (4 * E * r * P - (2 * r - 2) * (r**2 + (L - a * E)**2 + Q) - 2 * r * D))
    # dt/dλ and dφ/dλ from raising the index: Σ g^{tμ}p_μ, Σ g^{φμ}p_μ
    gtt, gtp, gpp = -1 / alpha2, -om / alpha2, 1 / varpi2 - om**2 / alpha2
    t.zero("dt/dλ", S * (-gtt * E + gtp * L) - ((r**2 + a**2) * P / D - a**2 * E * s2 + a * L))
    t.zero("dφ/dλ", S * (-gtp * E + gpp * L) - (a * P / D - a * E + L / s2))
    t.zero("light's radial azimuth", sp.cancel((a * P / D - a * E).subs(L, lam * E) / E - a * (2 * r - a * lam) / D))


@check("KER-2", "Carlson's formula for ∫dr/√R", sympy=f"{RAY}trace_with {DISC}r_at {DISC}crossing {DISC}new")
def radial(t):
    """Let U_ij(x) = (X_iX_jY_kY_l + Y_iY_jX_kX_l)/(x − y), X_i² = x − r_i, Y_i² = y − r_i. The differences
    U_ij² − U_ik² do not depend on x, U_ij(∞) = Y_iY_j + Y_kY_l, and U₁₂' = −U₁₃U₁₄/(2X₁X₂X₃X₄). So T = U₁₂(x)² − U₁₂(∞)²
    turns ∫_y^∞ dx/√R into ∫₀^∞ dT/√((T + U₁₂²)(T + U₁₃²)(T + U₁₄²)) = 2R_F. Polynomial identities, so they hold for
    complex pairs too."""
    X, Y = sp.symbols("X1:5", positive=True), sp.symbols("Y1:5", positive=True)
    d = sp.symbols("d", positive=True)                                  # x − y = X_i² − Y_i² for every i
    red = lambda e: sp.reduced(sp.expand(e), [x**2 - y**2 - d for x, y in zip(X, Y)], *X, *Y, d)[1]
    def N(i, j):
        k, l = [m for m in range(4) if m not in (i, j)]
        return X[i] * X[j] * Y[k] * Y[l] + Y[i] * Y[j] * X[k] * X[l]
    for i, j, k, l in ((0, 1, 2, 3), (0, 2, 1, 3)):
        # U_ij² − U_il² = (Y_i² − Y_k²)(Y_j² − Y_l²)·(±1)
        diff = red(N(i, j)**2 - N(i, l)**2 - d**2 * (Y[i]**2 - Y[k]**2) * (Y[j]**2 - Y[l]**2))
        t.zero(f"U_{i+1}{j+1}² − U_{i+1}{l+1}² is constant", diff)
    # U₁₂' with X_i' = 1/(2X_i), (x − y)' = 1; times 2 d² X₁X₂X₃X₄
    P = X[0] * X[1] * X[2] * X[3]
    dN = sum(sp.diff(N(0, 1), x) / (2 * x) for x in X)
    t.zero("U₁₂'", red(sp.expand(2 * P * (dN * d - N(0, 1))) + N(0, 2) * N(0, 3)))
    # the azimuth's split: f(r) − f(r_c) over r − r_c, f = a(2r − aλ)/Δ
    a, r, c, lam = sp.symbols("a r c lambda")
    D = lambda x: x**2 - 2 * x + a**2
    fr = lambda x: a * (2 * x - a * lam) / D(x)
    t.zero("remainder", fr(r) - fr(c) - a * (r - c) * (2 * D(c) - (2 * c - a * lam) * (r + c - 2)) / (D(r) * D(c)))


@check("KER-3", "The polar motion and azimuth in Jacobi functions", sympy=f"{RAY}trace_with {DISC}u_at {DISC}crossing")
def polar(t):
    s, c, d, m, k, a2, up, um = sp.symbols("s c d m k a2 u_p u_m")
    # s, c, d = sn, cn, dn: s' = cd, c' = −sd, d' = −m s c;  c² = 1 − s², d² = 1 − m s²
    red = lambda e: sp.cancel(sp.expand(sp.expand(e).subs({c**2: 1 - s**2, d**2: 1 - m * s**2}).subs({c**4: (1 - s**2)**2, d**4: (1 - m * s**2)**2})))
    pot = lambda x: a2 * (up - x) * (x - um)                            # (du/dτ)² as a function of x = u²
    # η > 0: u = √u₊ cn(ψ), κ² = a²(u₊ − u₋), m = u₊/(u₊ − u₋)
    f = {m: up / (up - um)}
    t.zero("u = √u₊ cn", sp.cancel(red(up * a2 * (up - um) * s**2 * d**2).subs(f) - pot(up * (1 - s**2))))
    # η < 0: u = √u₊ dn(ψ), κ² = a²u₊, m = 1 − u₋/u₊
    f = {m: 1 - um / up}
    t.zero("u = √u₊ dn", sp.cancel(red(up * a2 * up * m**2 * s**2 * c**2).subs(f) - pot(up * (1 - m * s**2)).subs(f)))
    # 1/(1 − u²) at ψ = χ + K, where cn² = m₁s²/d² and dn² = m₁/d² (DLMF 22.4.3), m₁ = 1 − m, s = sn χ
    n = m + up * (1 - m)
    t.zero("η > 0: 1/(1 − u²)", 1 / (1 - up * (1 - m) * s**2 / (1 - m * s**2)) - (m / n + up * (1 - m) / n / (1 - n * s**2)))
    t.zero("its complement", 1 - n - (1 - up) * (1 - m))
    p = 1 - um
    n = m / p
    sub = {up: um / (1 - m)}
    t.zero("η < 0: 1/(1 − u²)", (1 / (1 - up * (1 - m) / (1 - m * s**2)) - (1 + um / p / (1 - n * s**2))).subs(sub))
    t.zero("its complement", (1 - n - um * (1 - up) / (up * p)).subs(sub))


def _ray(a, ro, th, d):
    """(captured, λ, η, G, u, φ_r, φ_t, w) by quadrature alone: no elliptic function, no ODE. `w` is the polar angle's
    phase at the end. None for a ray this simple route does not cover (nearly degenerate roots)."""
    a, ro, th = mp.mpf(a), mp.mpf(ro), mp.mpf(th)
    s, u0 = mp.sin(th), mp.cos(th)
    S, D = ro**2 + a**2 * u0**2, ro**2 - 2 * ro + a**2
    A = (ro**2 + a**2)**2 - a**2 * D * s**2
    al, om, vp = mp.sqrt(S * D / A), 2 * a * ro / A, mp.sqrt(A / S) * s
    e = al - om * vp * d[2]
    lam, q = -vp * d[2] / e, -mp.sqrt(S) * d[1] / e
    eta = q**2 + u0**2 * (lam**2 / s**2 - a**2)
    co = [1, 0, a**2 - eta - lam**2, 2 * (eta + (lam - a)**2), -a**2 * eta]
    rts = mp.polyroots(co, maxsteps=300, extraprec=120)
    reals = sorted(mp.re(z) for z in rts if abs(mp.im(z)) < mp.mpf(10)**-14)
    top = reals[-1] if reals else -mp.inf
    rp = 1 + mp.sqrt(1 - a**2)
    escapes = top <= ro and (d[0] >= 0 or top > rp)
    turn = d[0] < 0 and top > rp
    if min(abs(x - y) for i, x in enumerate(rts) for y in rts[:i]) < mp.mpf("0.02"):
        return None
    if not escapes:
        return True, lam, eta, 0, 0, 0, 0, None
    lo = top if turn else ro
    # r = lo + v²; when lo is a root, R/(r − lo) is a cubic and the end is smooth
    if turn:
        c3 = [1, lo, co[2] + lo**2, co[3] + lo * (co[2] + lo**2)]
        w = lambda v: 2 / mp.sqrt(mp.polyval(c3, lo + v * v))
    else:
        w = lambda v: 2 * v / mp.sqrt(mp.polyval(co, lo + v * v))
    az = lambda v: a * (2 * (lo + v * v) - a * lam) / ((lo + v * v)**2 - 2 * (lo + v * v) + a**2)
    legs = [[0, mp.sqrt(lo) / 4, mp.sqrt(lo), 4 * mp.sqrt(lo), mp.inf]]
    if turn:
        e1 = mp.sqrt(ro - lo)
        legs.append([0, min(mp.sqrt(lo) / 2, e1 / 2), e1])
    G = sum(mp.quad(w, l) for l in legs)
    pr = sum(mp.quad(lambda v: w(v) * az(v), l) for l in legs)
    # polar: x± roots of a²x² + (η + λ² − a²)x − η = 0 in x = u²
    if a == 0:
        up, um2 = eta / (eta + lam**2), None
    else:
        b = eta + lam**2 - a**2
        sq = mp.sqrt(b**2 + 4 * a**2 * eta)
        up, um2 = (sq - b) / (2 * a**2), (-sq - b) / (2 * a**2)
    if eta > 0:
        # u = √u₊ cos w, dw/dτ = |a|√(u² − u₋), never zero
        rate = (lambda z: mp.sqrt(eta + lam**2)) if a == 0 else (lambda z: abs(a) * mp.sqrt(up * mp.cos(z)**2 - um2))
        x2 = lambda z: up * mp.cos(z)**2
        w0 = mp.acos(max(min(u0 / mp.sqrt(up), 1), -1))
        sgn = 1 if d[1] >= 0 else -1                                    # going back along the ray, θ' has the sign of d_θ
        uof = lambda z: mp.sqrt(up) * mp.cos(z)
    else:
        # u² = u₊cos²w + u₋sin²w, dw/dτ = |a||u|
        x2 = lambda z: up * mp.cos(z)**2 + um2 * mp.sin(z)**2
        rate = lambda z: abs(a) * mp.sqrt(x2(z))
        w0 = mp.acos(mp.sqrt(max(min((u0**2 - um2) / (up - um2), 1), 0)))
        sv = 1 if u0 >= 0 else -1
        sgn = (1 if d[1] >= 0 else -1) * sv
        uof = lambda z: sv * mp.sqrt(x2(z))
    F = lambda z: mp.quad(lambda y: 1 / rate(y), mp.linspace(w0, z, 2 + int(abs(z - w0) / 1.5)))
    z = w0 + sgn * G * rate(w0)
    for _ in range(60):
        st = (sgn * F(z) - G) * rate(z) * sgn
        z -= st
        if abs(st) < mp.mpf(10)**-17:
            break
    # near the axis 1/(1 − u²) peaks where u² = u₊, at w = jπ, with width √(1 − u₊): put breakpoints there
    lo_w, hi_w, wd = min(w0, z), max(w0, z), mp.sqrt(1 - up)
    pts = {lo_w, hi_w} | {p for j in range(-9, 10) for p in (j * mp.pi, *(j * mp.pi + k * wd for k in (-30, -5, -1, 1, 5, 30)))
                          if lo_w < p < hi_w}
    pt = mp.quad(lambda y: lam / (rate(y) * (1 - x2(y))), sorted(pts))
    return False, lam, eta, G, uof(z), pr, pt, (w0, z, sgn, F, w, lo, turn, legs, up)


def _views(r, n):
    rows = []
    for k in range(n):
        a = r.choice([0.0, 0.3, 0.7, 0.95, 0.998, -0.6])
        ro = logu(r, 0.65, 3.0)
        v = [r.gauss(0, 1) for _ in range(3)]
        th = r.uniform(0.15, 2.99)
        if k % 3 == 0:                                                  # aim near the hole
            v = [-1.0, v[1] * 6 / ro, v[2] * 6 / ro]
        if k % 5 == 0:                                                  # near the axis, for vortical rays
            a, ro, th = r.choice([0.7, 0.95, 0.998]), r.uniform(4.5, 7.0), r.choice([r.uniform(0.05, 0.3), 3.1415 - r.uniform(0.05, 0.3)])
            v = [r.choice([-1, 1]) * 1.0, r.uniform(-0.02, 0.02), r.uniform(-0.04, 0.04)]
        s = sum(x * x for x in v)**0.5
        rows.append([a, ro, th] + [x / s for x in v])
    return rows


def _rays(t, n):
    mp.mp.dps = 20
    rows = _views(t.rng, n)
    kinds = {"captured": 0, "turning": 0, "outward": 0, "vortical": 0, "left out (nearly double root)": 0}
    for row, g in zip(rows, kitf("trace", rows)):
        w = _ray(row[0], row[1], row[2], row[3:])
        name = f"trace{tuple(row)}"
        if w is None:
            kinds["left out (nearly double root)"] += 1
            continue
        t.near(name + " λ", g[1], w[1], 5e-15, 1 + abs(w[1]))
        t.near(name + " η", g[2], w[2], 1e-14, 1 + abs(w[2]) + w[1]**2)
        t.true(name + " fate", (g[0] == 0) == w[0])
        if w[0]:
            kinds["captured"] += 1
            continue
        kinds["vortical" if w[2] < 0 else "turning" if w[7][6] else "outward"] += 1
        # the ends amplify: a turning ray's G feels its impact parameter as 1/(distance to a double root)
        t.near(name + " G", g[3], w[3], 2e-13)
        t.near(name + " u", g[4], w[4], 1e-12, 1)
        t.near(name + " φ_r", g[5], w[5], 1e-12, 1)
        t.near(name + " φ_t", g[6], w[6], 5e-12, 1 + abs(w[6]))
        s = mp.sqrt(1 - w[4]**2)
        ph = -(w[5] + w[6])
        for i, v in enumerate((s * mp.cos(ph), s * mp.sin(ph), w[4])):
            t.near(name + f" sky {i}", g[7 + i], v, 5e-12, 1)
    t.note(", ".join(f"{v} {k}" for k, v in kinds.items()))


for _k in range(3):
    check(f"KER-4{'abc'[_k]}", "The ray tracer against quadrature of dr/√R and du/√U",
          code=f"{RAY}new {RAY}alpha {RAY}omega {RAY}varpi {RAY}sig {RAY}trace {RAY}trace_with")(lambda t: _rays(t, 45))


@check("KER-5", "Disc crossings and radii against quadrature", code=f"{DISC}new {DISC}u_at {DISC}crossing {DISC}r_at {DISC}disc_hit")
def disc(t):
    mp.mp.dps = 20
    rows = [v for v in _views(t.rng, 90) if v[1] > 4.0]
    n = 0
    for row, g in zip(rows, kit("disc", rows)):
        w = _ray(row[0], row[1], row[2], row[3:])
        if w is None or w[0] or g == ["none"] or w[2] <= 0:
            continue                                                    # captured rays: their Mino time is KER-2's formula too
        g = [float(x) for x in g]
        w0, z, sgn, F, dens, lo, turn, legs, up = w[7]
        name = f"disc{tuple(row)}"
        t.near(name + " total", g[0], w[3], 2e-13)
        # crossings: u = 0 at w = π/2 + jπ, strictly between w0 and z
        ks = [mp.pi / 2 + j * mp.pi for j in range(-6, 7)]
        cr = sorted((sgn * F(k) for k in ks if (k - w0) * sgn > 0 and (z - k) * sgn > 0))[:3]
        got = [g[2 + 3 * i:5 + 3 * i] for i in range((len(g) - 5) // 3)]
        t.true(name + " number of crossings", len(got) == len(cr))
        ro = mp.mpf(row[1])
        def radius_ok(tau, r):
            """Mino time from the camera to radius r, on the leg tau is on."""
            v = mp.sqrt(max(mp.mpf(r) - lo, 0))
            I = lambda x: mp.quad(dens, [0, x / 2, x]) if x > 0 else mp.mpf(0)
            if not turn:
                return I(v)
            first = I(mp.sqrt(ro - lo))
            return first - I(v) if tau <= first else first + I(v)
        for c, (tau, r, u) in zip(cr, got):
            t.near(name + " τ", tau, c, 1e-12, 1 / ro + c)
            t.near(name + " r(τ)", radius_ok(tau, r), mp.mpf(tau), 1e-12, 1 / ro + tau)
            t.near(name + " u = 0", u, mp.mpf(0), 1e-12, 1)
            n += 1
        tau, r, u = g[-3:]
        t.near(name + " r(0.37 G)", radius_ok(tau, r), mp.mpf(tau), 1e-12, 1 / ro + tau)
    t.true("enough crossings", n > 25)


@check("KER-6", "The quartic's roots", code="grkit-render/kerr/roots.rs:roots")
def quartic(t):
    mp.mp.dps = 60
    r = t.rng
    rows, want = [], []
    for k in range(600):
        lam, eta, a = r.uniform(-9, 9), r.choice([1, 1, -0.05]) * logu(r, -2, 2.5), r.choice([0.0, 0.5, 0.9, 0.998])
        rows.append([a * a - eta - lam * lam, 2 * (eta + (lam - a)**2), -a * a * eta])
    for q, g in zip(rows, kitf("roots", rows)):
        z = mp.polyroots([1, 0] + [mp.mpf(x) for x in q], maxsteps=500, extraprec=300)
        got = [mp.mpc(g[1 + 2 * i], g[2 + 2 * i]) for i in range(4)]
        for w in got:
            i = min(range(len(z)), key=lambda k: abs(z[k] - w))
            v = z.pop(i)
            # backward error: moving the coefficients by an ulp moves a root by ~ ulp·Σ|cᵢvⁱ|/|R'(v)|
            size = abs(v)**4 + abs(q[0] * v**2) + abs(q[1] * v) + abs(q[2])
            slope = abs(4 * v**3 + 2 * q[0] * v + q[1])
            t.near(f"root of {q}", abs(w - v), mp.mpf(0), 1e-14 if slope else 1, (size / slope if slope else mp.mpf(1)) + abs(v))
    t.true("depressed quartic of Ferrari", True)


@check("KER-7", "Ferrari's factorisation", sympy="grkit-render/kerr/roots.rs:roots")
def ferrari(t):
    A, B, C, y, s, r = sp.symbols("A B C y s r")
    e = sp.expand((r**2 - s * r + y / 2 + B / (2 * s)) * (r**2 + s * r + y / 2 - B / (2 * s)) - (r**4 + A * r**2 + B * r + C))
    e = sp.expand(e.subs(s, sp.sqrt(y - A)))
    # what is left is the resolvent over 4(y − A)
    t.zero("resolvent", sp.together(e) - (y**3 - A * y**2 - 4 * C * y + (4 * A * C - B**2)) / (4 * (y - A)))


@check("KER-8", "Bound orbits in closed form (Fujita-Hikida)",
       sympy=f"{CF}new {CF}at {CF}radial_period {CF}polar_period {CF}mean_dt_dlambda")
def bound(t):
    s, m, n = sp.symbols("s m n")
    r1, r2, r3, r4, h, x = sp.symbols("r1 r2 r3 r4 h x")
    mr = (r1 - r2) * (r3 - r4) / ((r1 - r3) * (r2 - r4))
    hh = (r1 - r2) / (r1 - r3)
    r = r3 + (r2 - r3) / (1 - hh * s**2)
    # (dr/du)² with s'² = (1 − s²)(1 − m s²), against R = (1 − E²)(r₁ − r)(r − r₂)(r − r₃)(r − r₄), κ² = (1 − E²)(...)/4
    lhs = sp.diff(r, s)**2 * (1 - s**2) * (1 - mr * s**2) * (r1 - r3) * (r2 - r4) / 4
    t.zero("(dr/dλ)² = R", sp.factor(lhs - (r1 - r) * (r - r2) * (r - r3) * (r - r4)))
    zp, zm, b = sp.symbols("z_p z_m beta", positive=True)
    lhs = zm**2 * b * zp**2 * (1 - s**2) * (1 - zm**2 / zp**2 * s**2)
    t.zero("(dz/dλ)² = Z", lhs - b * (zp**2 - zm**2 * s**2) * (zm**2 - zm**2 * s**2))
    # 1/(r − r_h) = (1 − h s²)/((r₂ − r_h)(1 − n s²)) with n = h(r₃ − r_h)/(r₂ − r_h)
    H = sp.symbols("H")
    nh = h * (r3 - H) / (r2 - H)
    t.zero("pole", 1 / (r3 + (r2 - r3) / (1 - h * s**2) - H) - (1 - h * s**2) / ((r2 - H) * (1 - nh * s**2)))
    t.zero("its two integrals", (1 - h * s**2) / (1 - n * s**2) - (h / n + (1 - h / n) / (1 - n * s**2)))
    # ∫du/(1 − n s²)²: differentiate the stated antiderivative. E' = 1 − m s², Π' = 1/(1 − n s²);
    # (s c d/(1 − n s²))' with s' = cd, c' = −sd, d' = −m s c
    w = 1 - n * s**2
    c2, d2 = 1 - s**2, 1 - m * s**2
    scd = (c2 * d2 - s**2 * d2 - m * s**2 * c2) / w + s * c2 * d2 * 2 * n * s / w**2
    I = (n * (1 - m * s**2) + (m - n) + (2 * n * m + 2 * n - n**2 - 3 * m) / w - n**2 * scd) / (2 * (m - n) * (n - 1))
    t.zero("∫du/(1 − n sn²)²", I - 1 / w**2)
    # partial fractions of dt/dλ and dφ/dλ in r
    a, E, L, rr = sp.symbols("a E L r")
    q = sp.symbols("q", positive=True)                                  # √(1 − a²)
    rp, rm = 1 + q, 1 - q
    P = lambda y: E * (y**2 + a**2) - a * L
    D = (rr - rp) * (rr - rm)
    Ap, Am = 2 * rp * P(rp) / (2 * q), -2 * rm * P(rm) / (2 * q)
    e = (rr**2 + a**2) * P(rr) / D - a**2 * E + a * L - (E * rr**2 + 2 * E * rr + 4 * E + Ap / (rr - rp) + Am / (rr - rm))
    t.zero("dt/dλ", sp.rem(sp.numer(sp.together(e)), q**2 - 1 + a**2, q))
    Bp, Bm = a * P(rp) / (2 * q), -a * P(rm) / (2 * q)
    e = a * P(rr) / D - a * E - (Bp / (rr - rp) + Bm / (rr - rm))
    t.zero("dφ/dλ", sp.rem(sp.numer(sp.together(e)), q**2 - 1 + a**2, q))
    t.zero("a²E∫z²", zm**2 * s**2 - zp**2 * (1 - (1 - zm**2 / zp**2 * s**2)))


@check("KER-9", "Bound orbits against quadrature in Mino time",
       code=f"{CF}new {CF}at {CF}radial_period {CF}polar_period {CF}mean_dt_dlambda grkit-prec/problems.rs:kerr_rk4 "
            f"grkit-prec/problems.rs:kerr_initial grkit-prec/problems.rs:kerr_constraints grkit-metric/kerr_newman.rs:integrate_mino")
def bound_code(t):
    mp.mp.dps = 25
    r = t.rng
    orbits = []
    while len(orbits) < 8:
        a, E, L, Q = r.choice([0.0, 0.2, 0.7, 0.95, 0.99]), r.uniform(0.92, 0.985), r.uniform(-4.5, 4.5), r.uniform(0.1, 9)
        co = [E * E - 1, 2, a * a * (E * E - 1) - L * L - Q, 2 * ((L - a * E)**2 + Q), -a * a * Q]
        z = mp.polyroots(co, maxsteps=300, extraprec=100)
        if all(abs(mp.im(v)) < 1e-9 for v in z):
            z = sorted((mp.re(v) for v in z), reverse=True)
            if z[1] > 1 + mp.sqrt(1 - a * a) + 0.4 and z[1] - z[2] > 0.3 and z[0] - z[1] > 0.3 and z[0] < 60:
                orbits.append((a, E, L, Q))
    lam = [r.uniform(0.1, 6.0) for _ in orbits]
    rows = [[*o, x] for o, x in zip(orbits, lam)]
    f64 = kitf("kerr_cf64", rows)
    balls = kit("ball", [[4, "kerr_cf", *x] for x in rows])
    mino, rk = [], []
    for o, x, g, b in zip(orbits, lam, f64, balls):
        a, E, L, Q = map(mp.mpf, o)
        x = mp.mpf(x)
        co = [E * E - 1, 2, a * a * (E * E - 1) - L * L - Q, 2 * ((L - a * E)**2 + Q), -a * a * Q]
        r1, r2, r3, r4 = sorted((mp.re(v) for v in mp.polyroots(co, maxsteps=500, extraprec=200)), reverse=True)
        # r = mid − half·cos χ: dλ = dχ/√((1 − E²)(r − r₃)(r − r₄))
        rad = lambda c: (r1 + r2) / 2 - (r1 - r2) / 2 * mp.cos(c)
        fr = lambda c: 1 / mp.sqrt((1 - E * E) * (rad(c) - r3) * (rad(c) - r4))
        be = a * a * (1 - E * E)
        cc = Q + L * L + be
        um = 2 * Q / (cc + mp.sqrt(cc * cc - 4 * Q * be))
        fz = lambda p: 1 / mp.sqrt(cc - be * um * (1 + mp.sin(p)**2))   # β(z₊² − z₋²sin²ψ), β z₊² = cc − β z₋²
        per = lambda f, top: mp.quad(f, mp.linspace(0, top, 3))
        lr, lz = 2 * per(fr, mp.pi), 4 * per(fz, mp.pi / 2)
        P = lambda y: E * (y * y + a * a) - a * L
        D = lambda y: y * y - 2 * y + a * a
        tr = lambda c: fr(c) * ((rad(c)**2 + a * a) * P(rad(c)) / D(rad(c)) - a * a * E + a * L)
        pr = lambda c: fr(c) * (a * P(rad(c)) / D(rad(c)) - a * E)
        tz = lambda p: fz(p) * a * a * E * um * mp.sin(p)**2
        pz = lambda p: fz(p) * L / (1 - um * mp.sin(p)**2)
        def at(f, period, turn):
            k = int(x / period)
            rest = x - k * period
            c = turn * rest / period
            for _ in range(60):
                st = (mp.quad(f, mp.linspace(0, c, 3)) - rest) / f(c)
                c -= st
                if abs(st) < mp.mpf(10)**-20:
                    break
            return k, c
        kr, cr = at(fr, lr, 2 * mp.pi)
        kz, cz = at(fz, lz, 2 * mp.pi)
        whole = lambda f, k, c: k * 2 * per(f, mp.pi) + mp.quad(f, mp.linspace(0, c, 4))
        wt = whole(tr, kr, cr) + whole(tz, kz, cz)
        wp = whole(pr, kr, cr) + whole(pz, kz, cz)
        mean = 2 * per(tr, mp.pi) / lr + 4 * per(tz, mp.pi / 2) / lz
        want = [lr, lz, mean, rad(cr), mp.sqrt(um) * mp.sin(cz), wt, wp]
        name = f"orbit{o} λ={float(x)}"
        for what, got, w, tol in zip("Λ_r Λ_θ mean_dt r z t φ".split(), g, want, [2e-13] * 3 + [4e-12] * 4):
            t.near(f"{name} {what}", got, w, tol, 1 + abs(w))
        bb = [ball(b[i:i + 4]) for i in range(0, len(b), 4)]
        for what, (mid, rr), w in zip("r1 r2 r3 r4 Λ_r Λ_θ mean_dt r z t φ".split(), bb, [r1, r2, r3, r4] + want):
            t.true(f"{name} ball {what} holds the value", abs(mid - w) <= rr + mp.mpf(10)**-18 * (1 + abs(w)))
            t.true(f"{name} ball {what} is narrow", rr < mp.mpf(10)**-25 * (1 + abs(w)))
        # the integrators, from pericentre on the equator (θ' = −√Q as z rises), to min(λ, 1)
        mino.append([1.0, o[0], 0.0, o[1], o[2], o[3], 1.0, float(r2), float(mp.pi / 2), float(x), 0.0, -1.0])
        t.want = want
        y = kitf("mino", [mino[-1]])[0]
        for what, got, w in zip("t r cosθ φ".split(), (y[0], y[1], mp.cos(y[2]), y[3]), (want[5], want[3], want[4], want[6])):
            t.near(f"{name} integrate_mino {what}", got, w, 1e-8, 1 + abs(w))   # its tolerance, not f64's
    # RK4: halving the step must cut the error in the constants 16-fold (order 4)
    o = [0.9, 0.9416437460366555, 2.6986351151957764, 2.4504885070714595, 6.0]
    y = kitf("rk4", [o + [float(-h), float(2**(h + 1))] for h in (5, 6, 7)])
    cf = kitf("kerr_cf64", [o[:4] + [2.0]])[0]
    err = [abs(v[2] - cf[5]) for v in y]
    for e0, e1 in zip(err, err[1:]):
        t.true(f"RK4 converges at order 4 ({e0 / e1:.1f}×)", 12 < e0 / e1 < 21)
    for v in y:
        t.near("constraint", v[6], mp.mpf(0), 1e-2, 1)
