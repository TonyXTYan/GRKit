"""White holes, the inner horizon and throats: `grkit-bridges` from the Schwarzschild, Reissner-Nordström and Morris-Thorne metrics."""
import mpmath as mp
import sympy as sp

from cas import check, kitf, logu

KRU, RAD, WOR = "grkit-bridges/kruskal.rs:", "grkit-bridges/radial.rs:", "grkit-bridges/wormhole.rs:"
r, U, V, E, h, x = sp.symbols("r U V E h x")
M, R0, a, b, k, q = sp.symbols("M R a b k q", positive=True)


@check("BRI-1", "Kruskal's chart: from Schwarzschild's metric, and the areal radius",
       sympy=f"{KRU}conformal_factor {KRU}energy {KRU}from_static {KRU}radial_velocity",
       code=f"{KRU}areal_ratio {KRU}radius {KRU}conformal_factor {KRU}from_static")
def kruskal(t):
    # −UV = P(r) = (r/2M − 1) e^{r/2M}, t = 2M ln(−V/U): dr and dt in dU, dV, then −A dt² + dr²/A
    A, P = 1 - 2 * M / r, (r / (2 * M) - 1) * sp.exp(r / (2 * M))
    dP = sp.diff(P, r)
    dr, dt = (-V / dP, -U / dP), (-2 * M / U, 2 * M / V)
    F = 32 * M**3 / r * sp.exp(-r / (2 * M))
    g = lambda i, j: sp.simplify((-A * dt[i] * dt[j] + dr[i] * dr[j] / A).subs(V, -P / U))
    t.zero("g_UU", g(0, 0))
    t.zero("g_VV", g(1, 1))
    t.zero("g_UV = −F/2", g(0, 1) + F / 2)
    # ∂_t = (V ∂_V − U ∂_U)/4M: it moves t by 1 and leaves r alone
    t.zero("ξ(t) = 1", (V * dt[1] - U * dt[0]) / (4 * M) - 1)
    t.zero("ξ(r) = 0", V * dr[1] - U * dr[0])
    # a radial velocity (U̇, V̇) with V U̇ = (4M/F)(E − w), U V̇ = −(4M/F)(E + w), w = ṙ
    w = sp.symbols("w")
    Ud, Vd = 4 * M / F * (E - w) / V, -4 * M / F * (E + w) / U
    t.zero("its E", F / (8 * M) * (V * Ud - U * Vd) - E)
    t.zero("its ṙ", sp.simplify((dr[0] * Ud + dr[1] * Vd - w)))
    t.zero("its norm", sp.simplify((-F * Ud * Vd).subs(V, -P / U) + (E**2 - w**2) / A))
    R = t.rng
    s = [-1 + logu(R, -14, 0) for _ in range(150)] + [logu(R, -8, 300) for _ in range(150)] + [-logu(R, -8, -0.01) for _ in range(50)]
    for v, o in zip(s, kitf("bridge.ratio", [[v] for v in s])):
        want = 1 + mp.lambertw(mp.mpf(v) / mp.e).real
        t.near(f"y({v})", o[0], want, 1, 6e-16 * want + 4e-16 * abs(v) * mp.exp(-want) / want)
    rows = []
    while len(rows) < 60:
        u, v = R.uniform(-3, 3), R.uniform(-3, 3)
        if u * v < 0.97:
            rows.append([R.uniform(0.3, 2), 0.0, 0.0, u, v, 1.1, 0.2])
    for v, ric, K in zip(rows, kitf("metric", [["kruskal", "ricci"] + v for v in rows]),
                         kitf("metric", [["kruskal", "kretschmann"] + v for v in rows])):
        m = mp.mpf(v[0])
        rr = 2 * m * (1 + mp.lambertw(-mp.mpf(v[3]) * v[4] / mp.e).real)
        size = m / rr**3
        t.near(f"Kretschmann {v}", K[0], 48 * m**2 / rr**6, 1e-11 * (1 + float(m / rr)**2))
        for z in ric:
            t.near(f"Ricci {v}", z, mp.mpf(0), 1e-12, size * (rr**2 + 32 * m**3 / rr))
    rows = [[R.uniform(0.5, 2), R.uniform(-20, 20), R.uniform(4.1, 40)] for _ in range(20)]
    for (m, tt, rr), o in zip(rows, kitf("bridge.static", rows)):
        root = mp.sqrt(mp.mpf(rr) / (2 * m) - 1)
        t.near("U", o[0], -root * mp.exp((mp.mpf(rr) - tt) / (4 * m)), 1e-14)
        t.near("V", o[1], root * mp.exp((mp.mpf(rr) + tt) / (4 * m)), 1e-14)


@check("BRI-2", "A body out of the white hole and into the black hole, in one closed form",
       sympy=f"{KRU}at {KRU}energy {KRU}time_outside", code=f"{KRU}at {KRU}energy {KRU}time_outside")
def cycloid(t):
    # η = 2h, c = cos h, s = sin h; α² = R/2M − 1
    al = sp.symbols("alpha", positive=True)
    R = 2 * M * (1 + al**2)
    rr = R * sp.cos(h)**2
    swing = 2 * h + sp.sin(2 * h)
    tau = sp.sqrt(R**3 / (8 * M)) * swing
    ph = al / 2 * (2 * h + R / (4 * M) * swing)
    c, s = sp.cos(h), sp.sin(h)
    lnV = lambda sign: (al * c + sign * s, rr / (4 * M) + sign * ph)      # V, −U = first · exp(second)
    (v0, v1), (u0, u1) = lnV(1), lnV(-1)
    A = 1 - 2 * M / rr
    t.zero("−UV = (r/2M − 1) e^{r/2M}", sp.trigsimp(sp.expand(v0 * u0 - (rr / (2 * M) - 1))))
    t.zero("the exponents add to r/2M", v1 + u1 - rr / (2 * M))
    dtau = sp.diff(tau, h)
    E2 = 1 - 2 * M / R
    t.zero("ṙ² = E² − A", sp.simplify((sp.diff(rr, h) / dtau)**2 - (E2 - A)))
    # V̇/V = (E + ṙ)/4MA and U̇/U = (ṙ − E)/4MA, which with −UV above give the norm and E; E = α/√(1 + α²)
    e = al / sp.sqrt(1 + al**2)
    rd = sp.diff(rr, h) / dtau
    for nm, f0, f1, want in (("V", v0, v1, e + rd), ("U", u0, u1, rd - e)):
        t.zero(f"{nm} along the orbit", sp.simplify((sp.diff(f0, h) / f0 + sp.diff(f1, h)) / dtau - want / (4 * M * A)))
    G = t.rng
    rows = [[m := G.uniform(0.5, 2), m * G.uniform(2.2, 14), G.uniform(-3, 3)] for _ in range(60)]
    for (m, R, eta), o in zip(rows, kitf("bridge.cycloid", rows)):
        m, R, eta = mp.mpf(m), mp.mpf(R), mp.mpf(eta)
        e = mp.sqrt(1 - 2 * m / R)
        rr = R * mp.cos(eta / 2)**2
        # τ and t by quadrature from the top: r = R − z², ṙ² = 2m/r − 2m/R = 2mz²/rR
        rate = lambda z, f: 2 * mp.sqrt((R - z * z) * R / (2 * m)) * f(R - z * z)
        top, sg = mp.sqrt(R - rr), mp.sign(eta)
        t.near("r", o[1], rr, 1e-14)
        t.near("τ", o[0], sg * mp.quad(lambda z: rate(z, lambda r: mp.mpf(1)), [0, top]), 1e-13)
        t.near("E", o[4], e, 1e-15)
        if rr > 2.02 * m:
            ts = sg * mp.quad(lambda z: rate(z, lambda r: e / (1 - 2 * m / r)), [0, top / 2, 0.9 * top, top])
            root = mp.sqrt(rr / (2 * m) - 1)
            t.near("U", o[2], -root * mp.exp((rr - ts) / (4 * m)), 3e-13)
            t.near("V", o[3], root * mp.exp((rr + ts) / (4 * m)), 3e-13)
        t.near("time outside", o[5], 2 * mp.quad(lambda z: rate(z, lambda r: mp.mpf(1)), [0, mp.sqrt(R - 2 * m)]), 1e-13)


@check("BRI-3", "Radial fall with charge: the turn, the proper time, and the shift 1/(κΔτ)",
       sympy=f"{RAD}turning_radius {RAD}proper_time {RAD}bounce_period {RAD}surface_gravity {RAD}light_shift",
       code=f"{RAD}turning_radius {RAD}proper_time {RAD}bounce_period {RAD}surface_gravity {RAD}light_shift")
def radial(t):
    Q = sp.symbols("Q", positive=True)
    S = sp.symbols("S", positive=True)                                     # √(M² + kQ²), so k = (S² − M²)/Q²
    k_ = (S**2 - M**2) / Q**2
    lo = Q**2 / (M + S)
    t.zero("r²ṙ² = x²(c + kx²)", sp.simplify(k_ * (lo + x**2)**2 + 2 * M * (lo + x**2) - Q**2 - x**2 * (2 * S + k_ * x**2)))
    rt = sp.sqrt(2 * M * r - Q**2)
    t.zero("E = 1", sp.simplify(sp.diff((M * r + Q**2) * rt / (3 * M**2), r) - r / rt))
    # one period: r = a(1 − e cos y), dτ = r dy/√−k, a = M/−k
    y, n = sp.symbols("y n", positive=True)
    ecc = sp.symbols("e_0", positive=True)
    t.zero("period", sp.integrate(M / n**2 * (1 - ecc * sp.cos(y)) / n, (y, 0, 2 * sp.pi)) - 2 * sp.pi * M / n**3)
    t.zero("(E + ṙ)/A · (E − ṙ)/A = 1/A", (E + x) * (E - x) / (E**2 - x**2)**2 - 1 / (E**2 - x**2))
    # near a zero of A: A = 2κz + O(z²), and a body with E = −|E|, ṙ → −|E|, has z = |E|Δτ to first order
    ka, z, p = sp.symbols("kappa z p", positive=True)
    w = -sp.sqrt(p**2 + 2 * ka * z)                                        # between the horizons A = −2|κ₋|z
    t.zero("shift · |κ|Δτ → 1", sp.limit((-p + w) / (-2 * ka * z) * ka * (z / p), z, 0) - 1)
    rp, rm = sp.symbols("r_p r_m", positive=True)
    AA = (r - rp) * (r - rm) / r**2
    t.zero("κ₋", sp.diff(AA, r).subs(r, rm) / 2 + (rp - rm) / (2 * rm**2))
    G = t.rng
    rows = []
    for _ in range(120):
        m, e = G.uniform(0.5, 2), G.choice([1.0, 1 + logu(G, -9, 0), G.uniform(0.3, 0.999), 1 - logu(G, -9, -2)])
        qq = G.choice([0.0, m * G.uniform(0.05, 0.99)])
        k2 = mp.mpf(e)**2 - 1
        S_ = mp.sqrt(mp.mpf(m)**2 + k2 * mp.mpf(qq)**2)
        lo_ = mp.mpf(qq)**2 / (m + S_)
        hi = min((m + S_) / -k2 if k2 < 0 else mp.mpf(60), mp.mpf(60))
        rows.append([m, qq, e, float(lo_ + G.uniform(0.02, 0.98) * (hi - lo_))])
    for (m, qq, e, rr), o in zip(rows, kitf("bridge.radial", rows)):
        m, qq, e, rr = map(mp.mpf, (m, qq, e, rr))
        k2 = e * e - 1
        A_ = lambda r: 1 - 2 * m / r + qq**2 / r**2
        if qq:
            lo_ = mp.findroot(lambda r: k2 * r * r + 2 * m * r - qq**2, qq**2 / (2 * m))
            t.near("turn", o[0], lo_, 1e-14)
        else:
            lo_ = mp.mpf(0)
        X = mp.sqrt(rr - lo_)
        f = lambda z: 2 * (lo_ + z * z) / mp.sqrt(2 * mp.sqrt(m**2 + k2 * qq**2) + k2 * z * z)       # by the first identity
        t.near(f"τ({m}, {qq}, {e}, {rr})", o[1], mp.quad(f, [0, X / 8, X / 2, X]), 1e-13)
        if k2 < 0:
            t.near("period", o[2], 2 * mp.pi * m / (-k2)**1.5, 1e-14)
        t.near("κ", o[3], m / rr**2 - qq**2 / rr**3, 1e-14, m / rr**2)
        w = -mp.sqrt(e * e - A_(rr))
        if abs(A_(rr)) > 1e-6:
            tol = 1e-13 / float(abs(A_(rr)))
            t.near("ingoing", o[4], 1 / (e - w), tol)
            t.near("outgoing", o[5], 1 / (e + w), tol)


def morris_thorne():
    """The Riemann tensor of −e^{2Φ(l)}dt² + dl² + R(l)²dΩ² in the static frame, straight from the definitions."""
    T, l, th, p = sp.symbols("t l theta phi")
    Ph, R = sp.Function("Phi")(l), sp.Function("R", positive=True)(l)
    X = [T, l, th, p]
    g = [-sp.exp(2 * Ph), sp.S.One, R**2, R**2 * sp.sin(th)**2]
    I = range(4)
    d = lambda i, j, k: sp.diff(g[i], X[k]) if i == j else 0
    G = [[[sp.simplify((d(i, j, k) + d(i, k, j) - d(j, k, i)) / (2 * g[i])) for k in I] for j in I] for i in I]
    def riem(i, j, k, m):
        return (sp.diff(G[i][m][j], X[k]) - sp.diff(G[i][k][j], X[m])
                + sum(G[i][k][n] * G[n][m][j] - G[i][m][n] * G[n][k][j] for n in I))
    # K(i, j) = R_{îĵîĵ}; every other frame component of a static spherical metric follows from these or vanishes
    K = lambda i, j: sp.simplify(g[i] * riem(i, j, i, j) / abs_(g[i], i) / abs_(g[j], j))
    abs_ = lambda e, i: -e if i == 0 else e
    return l, Ph, R, K


@check("BRI-4", "The matter that a throat needs, and its tides, from the curvature",
       sympy=f"{WOR}matter {WOR}null_energy {WOR}tide {WOR}shape_function",
       code=f"{WOR}shape {WOR}matter {WOR}null_energy {WOR}tide")
def matter(t):
    l, Ph, R, K = morris_thorne()
    tl, tth, lth, thp = K(0, 1), K(0, 2), K(1, 2), K(2, 3)
    d = lambda f, n=1: sp.diff(f, l, n)
    # Ricci in the frame, η = (−, +, +, +): R_00 = Σ R_{i0i0}, R_ii = −R_{0i0i} + Σ_j R_{jiji}
    r00, rll, rth = tl + 2 * tth, -tl + 2 * lth, -tth + lth + thp
    sc = -r00 + rll + 2 * rth
    k8 = (1 - d(R)**2) / R**2
    rho, pl, pt = r00 + sc / 2, rll - sc / 2, rth - sc / 2
    t.zero("8πρ", rho - (k8 - 2 * d(R, 2) / R))
    t.zero("8πp_l", pl - (2 * d(Ph) * d(R) / R - k8))
    t.zero("8πp_t", pt - (d(Ph, 2) + d(Ph)**2 + (d(Ph) * d(R) + d(R, 2)) / R))
    t.zero("8π(ρ + p_l)", rho + pl + 2 * (d(R, 2) - d(Ph) * d(R)) / R)
    bb = R * (1 - d(R)**2)
    t.zero("8πρ = b′(R)/R², Morris & Thorne", rho - d(bb) / d(R) / R**2)
    v = sp.symbols("v")
    g2 = 1 / (1 - v**2)
    t.zero("radial tide", -tl + d(Ph, 2) + d(Ph)**2)
    t.zero("lateral tide", -g2 * (tth + v**2 * lth) - (v**2 * d(R, 2) - d(Ph) * d(R)) / (R * (1 - v**2)))
    G = t.rng
    def compact(p, l):
        x = l / p[1]
        return p[0] + (p[1] * x**2 * (15 - 5 * x**2 + x**4) / 16 if abs(x) < 1 else abs(l) - p[1] * mp.mpf(5) / 16)
    one = lambda p, r: mp.mpf(1)
    kinds = {
        "compact": (lambda: [G.uniform(0.5, 2), G.uniform(0.3, 3)], one, compact),
        "ellis": (lambda: [G.uniform(0.5, 2), 0.0], one, lambda p, r: mp.sqrt(r * r + p[0]**2)),
        "bounce": (lambda: [1.0, G.uniform(2.05, 4)], lambda p, r: 1 - 2 * p[0] / mp.sqrt(r * r + p[1]**2),
                   lambda p, r: mp.sqrt(r * r + p[1]**2)),
    }
    for kind, (draw, A, Rf) in kinds.items():
        rows = [[kind] + (p := draw()) + [p[1 if kind == "compact" else 0] * G.uniform(-0.95, 0.95) * G.choice([1, 1, 4]), G.uniform(0, 0.95)]
                for _ in range(40)]
        for (_, p0, p1, rr, v), o in zip(rows, kitf("bridge.shape", rows)):
            p, rr, v = (mp.mpf(p0), mp.mpf(p1)), mp.mpf(rr), mp.mpf(v)
            if kind == "compact" and abs(abs(rr) / p[1] - 1) < 1e-3:
                continue
            f, Q = lambda z: mp.log(A(p, z)) / 2, lambda z: Rf(p, z)
            s = mp.sqrt(A(p, rr))                                          # d/dl = √A d/dr when AB = 1
            with mp.workdps(60):
                R_, R1, R2 = Q(rr), s * mp.diff(Q, rr), s**2 * (mp.diff(Q, rr, 2) + mp.diff(f, rr) * mp.diff(Q, rr))
                P1, P2 = s * mp.diff(f, rr), s**2 * (mp.diff(f, rr, 2) + mp.diff(f, rr)**2)
            k_, w = (1 - R1**2) / R_**2, 1 / (8 * mp.pi)
            want = [w * (k_ - 2 * R2 / R_), w * (2 * P1 * R1 / R_ - k_), w * (P2 + P1**2 + (P1 * R1 + R2) / R_),
                    -2 * (R2 - P1 * R1) / R_, -(P2 + P1**2), (v * v * R2 - P1 * R1) / (R_ * (1 - v * v))]
            for nm, g_, w_ in zip(("ρ", "p_l", "p_t", "NEC", "radial tide", "lateral tide"), o, want):
                t.near(f"{kind} {nm} at {float(rr)}", g_, w_, 2e-14, (1 / R_**2 + abs(R2) / R_) / (1 - v * v) / A(p, rr))


@check("BRI-5", "The null-energy integral, the compact throat's energy, crossing times, light through Ellis",
       sympy=f"{WOR}null_energy {WOR}energy", code=f"{WOR}null_energy {WOR}energy {WOR}cross_at_speed {WOR}cross_freely "
       f"{WOR}light_angle {WOR}ellis_through_angle")
def integrals(t):
    l = sp.symbols("l", real=True)
    Ph, R = sp.Function("Phi")(l), sp.Function("R")(l)
    d = lambda f: sp.diff(f, l)
    # dλ = e^Φ dl and T_kk = (ρ + p)e^{−2Φ} for unit Killing energy
    t.zero("by parts", -2 * sp.exp(-Ph) * (d(d(R)) - d(Ph) * d(R)) / R
           - (d(-2 * sp.exp(-Ph) * d(R) / R) - 2 * sp.exp(-Ph) * (d(R) / R)**2))
    t.zero("−π/a", sp.integrate(-2 * a**2 / (l**2 + a**2)**2, (l, -sp.oo, sp.oo)) + sp.pi / a)
    y = l / a
    Rp = sp.Rational(15, 8) * (y - 2 * y**3 / 3 + y**5 / 5)
    Rc = b + a * y**2 * (15 - 5 * y**2 + y**4) / 16
    t.zero("R′ is its derivative", sp.expand(sp.diff(Rc, l) - Rp))
    t.zero("R″ = (15/8a)(1 − x²)²", sp.expand(sp.diff(Rp, l) - 15 * (1 - y**2)**2 / (8 * a)))
    t.zero("R′(a) = 1", Rp.subs(l, a) - 1)
    t.zero("energy", sp.expand(sp.integrate(sp.expand((1 - Rp**2 - 2 * Rc * sp.diff(Rp, l)) / 2), (l, -a, a))) + 2 * b - sp.Rational(355, 1848) * a)
    G = t.rng
    for kind, draw in (("compact", lambda: [G.uniform(0.5, 2), G.uniform(0.2, 3)]), ("ellis", lambda: [G.uniform(0.5, 2), 0.0]),
                       ("bounce", lambda: [1.0, G.uniform(2.1, 4)])):
        for _ in range(5):
            p = draw()
            lo, hi, v, e = -G.uniform(2, 9), G.uniform(2, 9), G.uniform(0.05, 0.95), G.uniform(1.0, 3) + (kind != "bounce") * 0.1
            P0, P1 = map(mp.mpf, p)
            A = (lambda z: 1 - 2 * P0 / mp.sqrt(z * z + P1**2)) if kind == "bounce" else (lambda z: mp.mpf(1))
            C = {"ellis": lambda z: z * z + P0**2, "bounce": lambda z: z * z + P1**2,
                 "compact": lambda z: (P0 + (z * z / P1 * (15 - 5 * (z / P1)**2 + (z / P1)**4) / 16 if abs(z) < P1
                                             else abs(z) - 5 * P1 / 16))**2}[kind]
            bi = 0.8 * float(mp.sqrt(C(0) / A(0)))
            cuts = sorted({mp.mpf(lo), mp.mpf(hi), mp.mpf(0), *[z for z in (-P1, P1) if kind == "compact" and lo < z < hi]})
            Qd = lambda f: mp.quad(f, cuts)
            if kind == "compact":
                want = Qd(lambda z: -2 * 15 * (1 - (z / P1)**2)**2 / (8 * P1) / mp.sqrt(C(z)) if abs(z) < P1 else mp.mpf(0))
            else:
                n2 = P0**2 if kind == "ellis" else P1**2
                want = Qd(lambda z: -2 * n2 / (z * z + n2)**2)
            t.near(f"{kind} null-energy integral", kitf("bridge.null", [[kind, *p, *map(float, cuts)]])[0][0], want, 1e-12)
            o = kitf("bridge.cross", [[kind, *p, v, e, bi, *map(float, cuts)]])[0]
            t.near(f"{kind} t at speed v", o[0], Qd(lambda z: 1 / A(z)) / v, 1e-12)
            t.near(f"{kind} τ at speed v", o[1], Qd(lambda z: 1 / mp.sqrt(A(z))) / v * mp.sqrt(1 - mp.mpf(v)**2), 1e-12)
            fall = lambda z: 1 / mp.sqrt(mp.mpf(e)**2 - A(z))
            t.near(f"{kind} t in free fall", o[2], Qd(lambda z: e / A(z) * fall(z)), 1e-12)
            t.near(f"{kind} τ in free fall", o[3], Qd(fall), 1e-12)
            t.near(f"{kind} light", o[4], Qd(lambda z: bi / C(z) / mp.sqrt(1 - A(z) * mp.mpf(bi)**2 / C(z))), 1e-12)
        if kind == "compact":
            t.near("energy", kitf("bridge.compact_energy", [p])[0][0], -2 * P0 + 355 * P1 / 1848, 1e-15)
    for bi in (0.05, 0.5, 0.9, 0.9999):
        # l = b₀ tan ψ
        want = mp.quad(lambda s: bi / mp.sqrt(1 - (bi * mp.cos(s))**2), mp.linspace(-mp.pi / 2, mp.pi / 2, 9))
        t.near(f"through Ellis, b = {bi}", kitf("bridge.ellis_through", [[1.0, bi]])[0][0], want, 2e-12 if bi > 0.99 else 1e-14)
