"""Curvature from the metric alone, in SymPy: Γ, Riemann, Ricci, Kretschmann, and the charts' maps."""
import itertools

import mpmath as mp
import sympy as sp

from cas import check, kitf, logu

MET, KS, BIN = "grkit-metric/metric.rs:", "grkit-metric/kerr_schild.rs:", "grkit-methods/binary.rs:"
I4 = range(4)


def curvature(g, x):
    """Γ^ρ_μν, R^ρ_σμν (the kit's sign convention), R_σν and R_abcd R^abcd for a symbolic metric that mixes only t and φ.
    The arithmetic is exact, in the field of rational functions, which is far faster than general expressions."""
    names = sorted({v for e in g for v in e.free_symbols} | {x[1], x[2]}, key=str)
    F = sp.QQ.frac_field(*names)
    el = F.from_sympy
    var = {i: F.field.gens[names.index(v)] for i, v in enumerate(x) if v in names}
    Z = F.zero
    d = lambda e, m: e.diff(var[m]) if m in var else Z
    h = [[el(g[a, b]) for b in I4] for a in I4]
    det = h[0][0] * h[3][3] - h[0][3]**2
    gi = [[Z] * 4 for _ in I4]
    gi[0][0], gi[3][3], gi[0][3], gi[3][0] = h[3][3] / det, h[0][0] / det, -h[0][3] / det, -h[0][3] / det
    gi[1][1], gi[2][2] = 1 / h[1][1], 1 / h[2][2]
    tot = lambda it: sum(it, Z)
    dg = [[[d(h[a][b], m) for b in I4] for a in I4] for m in I4]
    G = [[[tot(gi[r][s] * (dg[m][s][n] + dg[n][s][m] - dg[s][m][n]) for s in I4) / 2 for n in I4] for m in I4] for r in I4]
    Rm = {}
    for r, s, m, n in itertools.product(I4, repeat=4):
        if m < n:
            e = d(G[r][n][s], m) - d(G[r][m][s], n) + tot(G[r][m][l] * G[l][n][s] - G[r][n][l] * G[l][m][s] for l in I4)
            Rm[r, s, m, n], Rm[r, s, n, m] = e, -e
    full = lambda r, s, m, n: Rm.get((r, s, m, n), Z)
    ric = [[tot(full(r, s, r, n) for r in I4) for n in I4] for s in I4]
    # K = R^{ab}_{cd} R^{cd}_{ab}, over pairs, with R^{ab}_{cd} = g^{bs} R^a_{scd}
    pairs = list(itertools.combinations(I4, 2))
    up = {(p, q): tot(gi[p[1]][s] * full(p[0], s, *q) for s in I4) for p in pairs for q in pairs}
    K = 4 * tot(up[p, q] * up[q, p] for p in pairs for q in pairs)
    ex = lambda e: F.to_sympy(e)
    return (lambda *k: ex(full(*k)), sp.Matrix(4, 4, lambda i, j: ex(ric[i][j])), sp.Matrix(4, 4, lambda i, j: ex(gi[i][j])), ex(K))


t_, r_, u_, ph_ = sp.symbols("t r u phi", real=True)
M, A_, Q_, La, B0 = sp.symbols("M a Q Lambda b0", positive=True)


def kerr_newman_u():
    """Boyer-Lindquist with u = cos θ in place of θ, so that every component is a rational function."""
    S, D = r_**2 + A_**2 * u_**2, r_**2 - 2 * M * r_ + A_**2 + Q_**2
    w, s2 = 2 * M * r_ - Q_**2, 1 - u_**2
    g = sp.zeros(4)
    g[0, 0] = -(1 - w / S)
    g[0, 3] = g[3, 0] = -A_ * w * s2 / S
    g[1, 1], g[2, 2] = S / D, S / s2
    g[3, 3] = (r_**2 + A_**2 + A_**2 * w * s2 / S) * s2
    return g


def compare(t, kind, params, g, full, ric, K, subs, points, theta_is_u, tol):
    """The kit's curvature at `points`, against the symbolic one. With u = cos θ a lower θ index brings du/dθ = −sin θ."""
    sy = list(subs)
    f = lambda e: sp.lambdify(sy, e, "mpmath")
    rm = {k: f(e) for k in itertools.product(I4, repeat=4) if (e := full(*k)) != 0}
    rc = [[f(ric[a, b]) for b in I4] for a in I4]
    kf, gf = f(K), [[f(g[a, b]) for b in I4] for a in I4]
    rows = [[*params(p), *p[1]] for p in points]
    what = {w: kitf("metric", [[kind, w] + r for r in rows]) for w in ("riemann", "ricci", "kretschmann", "jet")}
    for i, p in enumerate(points):
        v = [mp.mpf(q) for q in p[0]] + [mp.mpf(q) for q in p[1]]
        th = v[-2] if theta_is_u else None
        J = [1, 1, -mp.sin(th), 1] if theta_is_u else [1] * 4
        if theta_is_u:
            v[-2] = mp.cos(th)
        # the size of a component before cancellation: √|g_ρρ⁻¹ g_σσ g_μμ g_νν|·√K in magnitude
        kv = kf(*v)
        root = mp.sqrt(abs(kv)) + mp.mpf(10)**-12
        dia = [mp.sqrt(abs(gf[a][a](*v))) * abs(J[a]) + mp.mpf(10)**-9 for a in I4]
        for a, b, c, d in itertools.product(I4, repeat=4):
            want = rm[a, b, c, d](*v) * J[b] * J[c] * J[d] / J[a] if (a, b, c, d) in rm else mp.mpf(0)
            t.near(f"{kind} Riemann{a}{b}{c}{d} at {p}", what["riemann"][i][64 * a + 16 * b + 4 * c + d], want, tol,
                   (root + 1 / v[-3]**2) * dia[b] * dia[c] * dia[d] / dia[a] + abs(want))
        for a, b in itertools.product(I4, I4):
            t.near(f"{kind} Ricci{a}{b} at {p}", what["ricci"][i][4 * a + b], rc[a][b](*v) * J[a] * J[b], tol,
                   (root + 1 / v[-3]**2) * dia[a] * dia[b])
        t.near(f"{kind} Kretschmann at {p}", what["kretschmann"][i][0], kv, 20 * tol, abs(kv) + root / v[-3]**2)
        # metric_jet: g and ∂_μ g_αβ, in θ
        jet = what["jet"][i]
        for a, b in itertools.product(I4, I4):
            t.near(f"{kind} g{a}{b}", jet[4 * a + b], gf[a][b](*v) * J[a] * J[b], 1e-13, dia[a] * dia[b])


def _points(r, params, rlo, rhi, n):
    return [(params(), [0.0, r.uniform(rlo, rhi), r.uniform(0.3, 2.8), r.uniform(-3, 3)]) for _ in range(n)]


@check("CUR-1", "Kerr-Newman: Ricci, Kretschmann, and the kit's nested duals",
       sympy=f"{MET}riemann {MET}ricci {MET}kretschmann", code=f"{MET}riemann {MET}ricci {MET}kretschmann {MET}metric_jet")
def kerr_newman(t):
    x = [t_, r_, u_, ph_]
    g = kerr_newman_u()
    full, ric, gi, K = curvature(g, x)
    S = r_**2 + A_**2 * u_**2
    mixed = (gi * ric).applyfunc(sp.cancel)
    t.zero("Kerr is Ricci-flat", sum(sp.cancel(ric[a, b].subs(Q_, 0))**2 for a in I4 for b in I4))
    t.zero("R = 0", mixed.trace())
    sq = (mixed * mixed).applyfunc(sp.cancel)
    t.zero("R^μ_λR^λ_ν = (Q²/Σ²)² δ (Rainich: a Maxwell field)",
           sum((sq[a, b] - (Q_**4 / S**4 if a == b else 0))**2 for a in I4 for b in I4))
    r, c = r_, A_ * u_
    henry = 8 / S**6 * (6 * M**2 * (r**6 - 15 * r**4 * c**2 + 15 * r**2 * c**4 - c**6)
                        - 12 * M * Q_**2 * r * (r**4 - 10 * r**2 * c**2 + 5 * c**4)
                        + Q_**4 * (7 * r**4 - 34 * r**2 * c**2 + 7 * c**4))
    t.zero("Kretschmann (Henry 2000)", K - henry)
    R = t.rng
    pts = _points(R, lambda: (1.0, R.uniform(0.05, 0.85), R.uniform(0.05, 0.5)), 2.3, 30, 14)
    compare(t, "kn", lambda p: list(p[0]), g, full, ric, K, (M, A_, Q_, t_, r_, u_, ph_), pts, True, 3e-11)
    # the same scalar in the Kerr-Schild chart, also inside the horizon, and Ricci-flat there for Q = 0
    kf = sp.lambdify((M, A_, Q_, r_, u_), henry, "mpmath")
    rows, want = [], []
    for k in range(25):
        a, q, rr, u, p = R.uniform(0.05, 0.9), R.choice([0.0, 0.3]), R.uniform(0.6, 12), R.uniform(-0.9, 0.9), R.uniform(-3, 3)
        z = mp.mpc(rr, a) * mp.sqrt(1 - mp.mpf(u)**2) * mp.expj(p)
        rows.append([1.0, a, q, 0.0, float(z.real), float(z.imag), float(mp.mpf(rr) * u)])
        want.append(kf(1, mp.mpf(a), mp.mpf(q), mp.mpf(rr), mp.mpf(u)))
    ks = kitf("metric", [["ks", "kretschmann"] + v for v in rows])
    rc = kitf("metric", [["ks", "ricci"] + v for v in rows])
    for v, k, w, c in zip(rows, ks, want, rc):
        s = v[4]**2 + v[5]**2 + v[6]**2
        t.near(f"Kerr-Schild Kretschmann at {v}", k[0], w, 1e-9, abs(w) + 48 / mp.mpf(s)**3)
        if v[2] == 0:
            for q in c:
                t.near(f"Kerr-Schild Ricci at {v}", q, mp.mpf(0), 1e-9, 1 + 7 / mp.mpf(s)**1.5)


@check("CUR-2", "Reissner-Nordström, Kottler and Ellis",
       sympy=f"{MET}riemann {MET}ricci {MET}kretschmann", code=f"{MET}riemann {MET}ricci {MET}kretschmann {MET}metric_jet")
def static(t):
    x = [t_, r_, u_, ph_]
    R = t.rng
    s2 = 1 - u_**2
    def diag(f, b, c):
        return sp.diag(-f, b, c / s2, c * s2)
    f = 1 - 2 * M / r_ + Q_**2 / r_**2
    full, ric, gi, K = curvature(diag(f, 1 / f, r_**2), x)
    t.zero("RN Kretschmann", K - 8 * (6 * M**2 * r_**2 - 12 * M * Q_**2 * r_ + 7 * Q_**4) / r_**8)
    compare(t, "rn", lambda p: [p[0][0], p[0][1], 0.0], diag(f, 1 / f, r_**2), full, ric, K, (M, Q_, t_, r_, u_, ph_),
            _points(R, lambda: (1.0, R.uniform(0.1, 0.9)), 2.3, 30, 8), True, 3e-11)
    f = 1 - 2 * M / r_ - La * r_**2 / 3
    g = diag(f, 1 / f, r_**2)
    full, ric, gi, K = curvature(g, x)
    t.zero("Kottler: R_μν = Λ g_μν", sum((ric[a, b] - La * g[a, b])**2 for a in I4 for b in I4))
    t.zero("Kottler Kretschmann", K - (48 * M**2 / r_**6 + 8 * La**2 / 3))
    compare(t, "kottler", lambda p: [p[0][0], p[0][1], 0.0], g, full, ric, K, (M, La, t_, r_, u_, ph_),
            _points(R, lambda: (1.0, R.uniform(1e-4, 1e-2)), 2.5, 12, 8), True, 3e-11)
    g = diag(sp.S.One, sp.S.One, r_**2 + B0**2)
    full, ric, gi, K = curvature(g, x)
    t.zero("Ellis: only R_ll = −2b₀²/(l² + b₀²)²",
           sum((ric[a, b] - (-2 * B0**2 / (r_**2 + B0**2)**2 if a == b == 1 else 0))**2 for a in I4 for b in I4))
    t.zero("Ellis Kretschmann", K - 12 * B0**4 / (r_**2 + B0**2)**4)
    compare(t, "ellis", lambda p: [p[0][0], 0.0, 0.0], g, full, ric, K, (B0, t_, r_, u_, ph_),
            _points(R, lambda: (R.uniform(0.5, 2),), 0.3, 9, 8), True, 3e-11)


@check("CUR-3", "Boyer-Lindquist to Kerr-Schild", sympy=f"{KS}bl_to_ks {KS}lz", code=f"{KS}bl_to_ks {KS}lz")
def charts(t):
    """Pull g_KS = η + f l⊗l back along the Jacobian: it must be g_BL. With s, c and C, D for the sines and cosines."""
    r, a, s, c, Cp, Sp = sp.symbols("r a s c C_p S_p")
    w = 2 * M * r - Q_**2
    De, Si = r**2 - 2 * M * r + a**2 + Q_**2, r**2 + a**2 * c**2
    # x + iy = (r + ia) s e^{iφ_K}, z = rc; columns: ∂/∂r, ∂/∂θ, ∂/∂φ_K
    X = [s * (r * Cp - a * Sp), s * (r * Sp + a * Cp), r * c]
    dr = [s * Cp, s * Sp, c]
    dth = [c * (r * Cp - a * Sp), c * (r * Sp + a * Cp), -r * s]
    dph = [-X[1], X[0], 0]
    J = sp.zeros(4)
    J[0, 0], J[0, 1] = 1, w / De
    for i in range(3):
        J[1 + i, 1], J[1 + i, 2], J[1 + i, 3] = dr[i] + dph[i] * a / De, dth[i], dph[i]
    l = [1, (r * X[0] + a * X[1]) / (r**2 + a**2), (r * X[1] - a * X[0]) / (r**2 + a**2), c]
    f = w / Si                                                           # r²w/(r⁴ + a²z²)
    g = sp.Matrix(4, 4, lambda i, j: (0 if i != j else (-1 if i == 0 else 1)) + f * l[i] * l[j])
    pull = J.T * g * J
    s2 = s**2
    bl = sp.zeros(4)
    bl[0, 0], bl[0, 3], bl[3, 0] = -(1 - w / Si), -a * w * s2 / Si, -a * w * s2 / Si
    bl[1, 1], bl[2, 2], bl[3, 3] = Si / De, Si, (r**2 + a**2 + a**2 * w * s2 / Si) * s2
    rel = [Cp**2 + Sp**2 - 1, s**2 + c**2 - 1]
    for i in I4:
        for j in range(i, 4):
            n = sp.numer(sp.together(pull[i, j] - bl[i, j]))
            t.zero(f"pull-back {i}{j}", sp.reduced(sp.expand(n), rel, Cp, s, Sp, c, r, a, M, Q_)[1])
    t.zero("r solves the Kerr-Schild quartic", sp.reduced(sp.expand(
        r**4 - (X[0]**2 + X[1]**2 + X[2]**2 - a**2) * r**2 - a**2 * X[2]**2), rel, Cp, s, Sp, c, r, a)[1])
    p = sp.symbols("p_x p_y p_z")
    t.zero("L_z = p_φ", sum(dph[i] * p[i] for i in range(3)) - (X[0] * p[1] - X[1] * p[0]))
    R = t.rng
    rows = [[1.0, R.uniform(-0.9, 0.9), R.uniform(0, 0.4), 0.3, R.uniform(2.2, 20), R.uniform(0.1, 3.0), R.uniform(-3, 3)] for _ in range(60)]
    Jf = sp.lambdify((M, a, Q_, r, s, c, Cp, Sp), [*X, *J], "mpmath")
    for v, k in zip(rows, kitf("bl_to_ks", rows)):
        m, aa, q, _, rr, th, ph = map(mp.mpf, v)
        w_ = Jf(m, aa, q, rr, mp.sin(th), mp.cos(th), mp.cos(ph), mp.sin(ph))
        for i, z in enumerate(w_):
            t.near(f"bl_to_ks{tuple(v)}[{i}]", k[1 + i], mp.mpf(z), 2e-14, rr + 2 / (rr * rr - 2 * rr + aa * aa + q * q))
    rows = [[R.uniform(-9, 9) for _ in range(8)] for _ in range(20)]
    for v, k in zip(rows, kitf("ks_lz", rows)):
        t.near("lz", k[0], mp.mpf(v[1]) * v[6] - mp.mpf(v[2]) * v[5], 1e-15, 200)


@check("CUR-4", "A boosted hole's Kerr-Schild term", sympy=f"{BIN}term {BIN}horizon", code=f"{BIN}term {BIN}horizon {BIN}total_mass {BIN}separation")
def boosted(t):
    """x'^μ = Λ^μ_ν x^ν with the general boost, so l_μ = Λ^ν_μ l'_ν and f is evaluated at x'."""
    v = sp.Matrix(sp.symbols("v1:4", real=True))
    g = sp.symbols("gamma", positive=True)
    k = g**2 / (g + 1)
    L = sp.zeros(4)
    L[0, 0] = g
    for i in range(3):
        L[0, 1 + i] = L[1 + i, 0] = -g * v[i]
        for j in range(3):
            L[1 + i, 1 + j] = (1 if i == j else 0) + k * v[i] * v[j]
    eta = sp.diag(-1, 1, 1, 1)
    rel = lambda e: sp.cancel(sp.together(e).subs(v[2]**2, 1 - 1 / g**2 - v[0]**2 - v[1]**2))
    n = (L.T * eta * L - eta).applyfunc(lambda e: rel(sp.expand(e)))
    t.zero("Λ is a Lorentz matrix", sum(rel(sp.expand(e))**2 for e in n))
    lp = sp.Matrix([1, *sp.symbols("l1:4")])
    l = L.T * lp
    vl = sum(v[i] * lp[1 + i] for i in range(3))
    t.zero("l_0", l[0] - g * (1 - vl))
    for i in range(3):
        t.zero(f"l_{i + 1}", l[1 + i] - (lp[1 + i] + k * vl * v[i] - g * v[i]))
    # the separation: at coordinate time t the hole is at z + vt, and x' = Δ + k(v·Δ)v with Δ = x − z − vt
    D, T = sp.Matrix(sp.symbols("D1:4")), sp.symbols("T")
    x = sp.Matrix([T, *(D[i] + v[i] * T for i in range(3))])
    xp = L * x
    vD = sum(v[i] * D[i] for i in range(3))
    for i in range(3):
        t.zero(f"x'_{i + 1}", rel(sp.expand(xp[1 + i] - (D[i] + k * vD * v[i]))))
    R = t.rng
    rows = []
    for _ in range(80):
        sp_ = R.uniform(0, 0.95)
        d = [R.gauss(0, 1) for _ in range(3)]
        q = sp_ / sum(c * c for c in d)**0.5
        m = R.uniform(0.3, 2)
        rows.append([m, m * R.uniform(-0.95, 0.95)] + [R.uniform(-3, 3) for _ in range(3)] + [c * q for c in d]
                    + [R.uniform(-5, 5)] + [R.uniform(-9, 9) for _ in range(3)])
    for w, o in zip(rows, kitf("hole.term", rows)):
        m, a, z0, vv, ev = mp.mpf(w[0]), mp.mpf(w[1]), w[2:5], w[5:8], w[8:12]
        gam = 1 / mp.sqrt(1 - sum(mp.mpf(c)**2 for c in vv))
        Lf = mp.matrix(4, 4)
        for i in I4:
            for j in I4:
                Lf[i, j] = (gam if i == j == 0 else -gam * vv[max(i, j) - 1] if i * j == 0
                            else (i == j) + gam**2 / (gam + 1) * mp.mpf(vv[i - 1]) * vv[j - 1])
        X = Lf * mp.matrix([mp.mpf(ev[0])] + [mp.mpf(ev[1 + i]) - z0[i] for i in range(3)])
        x, y, zz = X[1], X[2], X[3]
        # r from its definition: the root of x²+y² over (r² + a²) + z²/r² = 1
        r0 = mp.sqrt(max(x * x + y * y + zz * zz - a * a, zz * zz) + mp.mpf(10)**-30)
        rr = mp.findroot(lambda q: (x * x + y * y) * q**2 + zz**2 * (q**2 + a**2) - q**2 * (q**2 + a**2), r0)
        rr = abs(rr)
        lpr = mp.matrix([1, (rr * x + a * y) / (rr**2 + a**2), (rr * y - a * x) / (rr**2 + a**2), zz / rr])
        l_ = Lf.T * lpr
        cond = 1 + (abs(x) + abs(y) + abs(zz)) / rr
        t.near(f"f{tuple(w)}", o[0], 2 * m * rr**3 / (rr**4 + a**2 * zz**2), 3e-14 * float(cond**2 * gam**2))
        for i in I4:
            t.near(f"l_{i}{tuple(w)}", o[1 + i], l_[i], 3e-14 * float(cond**2 * gam**2), gam)
        t.near("horizon", o[5], m + mp.sqrt(m * m - a * a), 1e-15)
    rows = [[R.uniform(0.2, 2), R.uniform(0.2, 2), R.uniform(8, 40), R.uniform(0, 6), R.uniform(-50, 50)] for _ in range(20)]
    for w, o in zip(rows, kitf("kepler_pair", rows)):
        t.near("total mass", o[0], mp.mpf(w[0]) + w[1], 2e-16)
        t.near("separation", o[1], mp.mpf(w[2]), 1e-14)
    # a single boosted hole solves the vacuum equations; the sum of two terms is the metric
    pair = [r[:8] + s[:8] + s[8:] for r, s in zip(rows_pairs(R, 10), rows_pairs(R, 10))]
    for w, o in zip(pair, kitf("pair.g", pair)):
        a, b = kitf("hole.term", [w[:8] + w[16:], w[8:]])
        for i, j in itertools.product(I4, I4):
            e = (0 if i != j else -1 if i == 0 else 1) + a[0] * a[1 + i] * a[1 + j] + b[0] * b[1 + i] * b[1 + j]
            t.near("superposition", o[4 * i + j], mp.mpf(e), 1e-13, 1 + a[0] + b[0])


def rows_pairs(R, n):
    return [[1.0, R.uniform(-0.8, 0.8)] + [R.uniform(-9, 9) for _ in range(3)] + [R.uniform(-0.4, 0.4) for _ in range(3)]
            + [0.5] + [R.uniform(-15, 15) for _ in range(3)] for _ in range(n)]


@check("CUR-5", "The natural cubic spline", sympy=f"{BIN}spline_second_derivatives {BIN}spline_eval {BIN}spline_eval_at",
       code=f"{BIN}spline_second_derivatives {BIN}spline_eval {BIN}spline_eval_at {BIN}locate")
def spline(t):
    x0, x1, x2, y0, y1, y2, m0, m1, m2, x = sp.symbols("x0 x1 x2 y0 y1 y2 m0 m1 m2 x")
    def piece(xa, xb, ya, yb, ma, mb):
        h = xb - xa
        a, b = (xb - x) / h, (x - xa) / h
        return a * ya + b * yb + (a**3 - a) * ma * h**2 / 6 + (b**3 - b) * mb * h**2 / 6
    p, q = piece(x0, x1, y0, y1, m0, m1), piece(x1, x2, y1, y2, m1, m2)
    t.zero("value at a knot", p.subs(x, x1) - y1)
    t.zero("second derivative at a knot", sp.diff(p, x, 2).subs(x, x1) - m1)
    h0, h1 = x1 - x0, x2 - x1
    t.zero("continuous slope is the tridiagonal row",
           sp.diff(q, x).subs(x, x1) - sp.diff(p, x).subs(x, x1)
           - ((y2 - y1) / h1 - (y1 - y0) / h0 - (h0 / 6 * m0 + (h0 + h1) / 3 * m1 + h1 / 6 * m2)))
    R = t.rng
    for _ in range(25):
        n = R.randint(3, 9)
        xs = sorted({R.uniform(-5, 5) for _ in range(n)})
        ys = [R.uniform(-3, 3) for _ in xs]
        A, b = mp.eye(n), mp.zeros(n, 1)
        for i in range(1, n - 1):
            h0, h1 = mp.mpf(xs[i]) - xs[i - 1], mp.mpf(xs[i + 1]) - xs[i]
            A[i, i - 1], A[i, i], A[i, i + 1] = h0 / 6, (h0 + h1) / 3, h1 / 6
            b[i] = (mp.mpf(ys[i + 1]) - ys[i]) / h1 - (mp.mpf(ys[i]) - ys[i - 1]) / h0
        m = mp.lu_solve(A, b)
        big = 1 + max(abs(v) for v in m)
        T = R.uniform(xs[0], xs[-1])
        o = kitf("spline", [[float(n), *xs, *ys, T]])[0]
        k = max(i for i in range(n - 1) if xs[i] <= T)
        h = mp.mpf(xs[k + 1]) - xs[k]
        B = (mp.mpf(T) - xs[k]) / h
        a = 1 - B
        v = a * ys[k] + B * ys[k + 1] + ((a**3 - a) * m[k] + (B**3 - B) * m[k + 1]) * h**2 / 6
        d = (mp.mpf(ys[k + 1]) - ys[k]) / h - (3 * a**2 - 1) / 6 * h * m[k] + (3 * B**2 - 1) / 6 * h * m[k + 1]
        t.near("spline value", o[0], v, 1e-13, big)
        t.near("spline slope", o[1], d, 1e-13, big / h)
        t.true("interval", o[2] == k)
        for i in range(n):
            t.near("second derivative", o[3 + i], m[i], 1e-13, big)
