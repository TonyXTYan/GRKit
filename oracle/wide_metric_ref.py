#!/usr/bin/env python3
"""High-precision references for grkit-metric on the wide number types (crates/grkit-prec/tests/wide_metric.rs).

Independent of the Rust code: the metrics are typed in here again from the literature, differentiated symbolically
(sympy) instead of by dual numbers, and evaluated by mpmath. The inverse is mpmath's LU inverse, not a closed form;
the Riemann tensor comes from second derivatives of g and the lowered connection,

    R_rsmn = 1/2 (d_s d_m g_rn + d_r d_n g_sm - d_r d_m g_sn - d_s d_n g_rm)
             + g_kl (G^k_sm G^l_rn - G^k_sn G^l_rm),

not from derivatives of the connection; and the Kretschmann scalar is contracted from it and compared here with the
published closed forms. Parameters and coordinates are exact dyadic numbers, or r+ plus a dyadic number.

Rays: ingoing principal null rays of Kerr have dr = -E dl, dt/dr = -(r^2 + a^2)/D, dphi/dr = -a/D at fixed theta,
which integrate to logarithms. One bound Kerr-Newman orbit (GRKit has no closed form for q != 0) comes from Carter's
separated equations by quadrature.

Run: python3 oracle/wide_metric_ref.py      (needs mpmath and sympy; under a minute)
Writes crates/grkit-prec/tests/wide_metric_ref.txt: one value a line, `case kind indices value`.
"""
import io
import multiprocessing
import os
import sympy as sp
from mpmath import mp, mpf, matrix, sqrt, log, cos, quad

R = sp.Rational
DPS_WORK = 420
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "crates", "grkit-prec", "tests", "wide_metric_ref.txt")
t, x1, x2, x3 = X = sp.symbols("t x1 x2 x3", real=True)
M, A, Q, L = sp.symbols("M A Q L", real=True)


def bl():
    r, th = x1, x2
    S = r**2 + A**2 * sp.cos(th) ** 2
    D = r**2 - 2 * M * r + A**2 + Q**2
    # Carter's orthonormal form, not the expanded one in the Rust source.
    w0 = [1, 0, 0, -A * sp.sin(th) ** 2]
    w3 = [A, 0, 0, -(r**2 + A**2)]
    g = sp.zeros(4)
    for i in range(4):
        for j in range(4):
            g[i, j] = -D / S * w0[i] * w0[j] + sp.sin(th) ** 2 / S * w3[i] * w3[j]
    g[1, 1] += S / D
    g[2, 2] += S
    return g


def ks():
    x, y, z = x1, x2, x3
    b = x**2 + y**2 + z**2 - A**2
    r = sp.sqrt((b + sp.sqrt(b**2 + 4 * A**2 * z**2)) / 2)
    H = (2 * M * r - Q**2) * r**2 / (r**4 + A**2 * z**2)
    l = [1, (r * x + A * y) / (r**2 + A**2), (r * y - A * x) / (r**2 + A**2), z / r]
    return sp.Matrix(4, 4, lambda i, j: sp.diag(-1, 1, 1, 1)[i, j] + H * l[i] * l[j])


def sph(a, b, c):
    return sp.diag(-a, b, c, c * sp.sin(x2) ** 2)


RN = 1 - 2 * M / x1 + Q**2 / x1**2
KO = 1 - 2 * M / x1 - L * x1**2 / 3
METRICS = {
    "bl": bl(),
    "ks": ks(),
    "rn": sph(RN, 1 / RN, x1**2),
    "kottler": sph(KO, 1 / KO, x1**2),
    "ellis": sph(1, 1, x1**2 + A**2),
}
FUN = {}
for name, g in METRICS.items():
    v = (*X, M, A, Q, L)
    d1 = [[[sp.diff(g[i, j], X[k]) for k in range(4)] for j in range(4)] for i in range(4)]
    d2 = [[[[sp.diff(d1[i][j][k], X[l]) for l in range(4)] for k in range(4)] for j in range(4)] for i in range(4)]
    FUN[name] = [sp.lambdify(v, e, "mpmath", cse=True) for e in (g.tolist(), d1, d2)]


def dy(m, e):
    return mpf(m) * mpf(2) ** e


def rplus(m, a, q):
    return m + sqrt(m * m - a * a - q * q)


# Parameters carry a small last bit so that their squares do not fit in an f64: a rounded constant would show.
# name: (metric, M, a, q, Lambda, coordinates (r = None: r+ + 2^e), digits, print the Riemann tensor?)
CASES = {
    "kn": ("bl", 1, dy(11, -4) + dy(1, -40), dy(3, -3) + dy(1, -40), 0, (0, 3, dy(3, -2), dy(1, -2)), 165, True),
    "kerr9": ("bl", 10, 9, 0, 0, (0, None, 1, 0), 320, False),
    "spin": ("bl", 1, 1 - dy(1, -50), 0, 0, (0, None, dy(5, -2), 0), 165, True),
    "ks": ("ks", 1, dy(15, -4) + dy(1, -40), dy(1, -2) + dy(1, -40), 0, (0, dy(3, -2), dy(1, -2), dy(5, -3)), 165, True),
    "rn": ("rn", 1, 0, dy(5, -3) + dy(1, -40), 0, (0, dy(5, -1), 1, 0), 165, False),
    "kottler": ("kottler", 1, 0, 0, dy(1, -8), (0, 5, 1, 0), 165, False),
    "ellis": ("ellis", 0, dy(5, -2) + dy(1, -40), 0, 0, (0, dy(-3, -1), 1, 0), 165, True),
}
NEAR = {"kerr9": -100, "spin": -90}


def out(f, case, kind, idx, v, digits):
    f.write(f"{case} {kind} {''.join(map(str, idx)) or '-'} {mp.nstr(v, digits, min_fixed=0, max_fixed=0)}\n")


def curvature(f, case):
    met, m, a, q, lam, x, digits, full = CASES[case]
    m, a, q, lam = map(mpf, (m, a, q, lam))
    x = [rplus(m, a, q) + mpf(2) ** NEAR[case] if c is None else mpf(c) for c in x]
    v = (*x, m, a, q, lam)
    G, d1, d2 = (h(*v) for h in FUN[met])
    g = matrix(G)
    gi = g**-1
    N = range(4)
    low = [[[(d1[s][n][u] + d1[s][u][n] - d1[u][n][s]) / 2 for n in N] for u in N] for s in N]
    gam = [[[sum(gi[r, s] * low[s][u][n] for s in N) for n in N] for u in N] for r in N]

    def rie(r, s, u, n):
        z = (d2[r][n][s][u] + d2[s][u][r][n] - d2[s][n][r][u] - d2[r][u][s][n]) / 2
        for k in N:
            z += gam[k][s][u] * low[k][r][n] - gam[k][s][n] * low[k][r][u]
        return z

    Rl = [[[[rie(r, s, u, n) for n in N] for u in N] for s in N] for r in N]

    def raise1(T):  # raise the first index of a rank-4 tensor and cycle it to the end
        return [[[[sum(gi[e, r] * T[r][s][u][n] for r in N) for e in N] for n in N] for u in N] for s in N]

    up = raise1(raise1(raise1(raise1(Rl))))
    K = sum(Rl[r][s][u][n] * up[r][s][u][n] for r in N for s in N for u in N for n in N)
    # published closed forms
    if met == "bl" and q == 0:
        r2, c2 = x[1] ** 2, a * a * cos(x[2]) ** 2
        S = r2 + c2
        want = 48 * m * m * (r2 - c2) * (S * S - 16 * r2 * c2) / S**6
    elif met == "rn":
        r = x[1]
        want = (48 * m**2 * r**2 - 96 * m * q**2 * r + 56 * q**4) / r**8
    elif met == "kottler":
        want = 48 * m**2 / x[1] ** 6 + 8 * lam**2 / 3
    elif met == "ellis":
        want = 12 * a**4 / (x[1] ** 2 + a * a) ** 4
    else:
        want = K
    assert abs(K / want - 1) < mpf(10) ** (-digits - 10), (case, mp.nstr(K / want - 1, 5))
    tiny = mpf(10) ** (-digits - 20)
    for i in N:
        for j in range(i, 4):
            if abs(g[i, j]) > tiny:
                out(f, case, "g", (i, j), g[i, j], digits)
            if abs(gi[i, j]) > tiny:
                out(f, case, "gi", (i, j), gi[i, j], digits)
    for r in N:
        for u in N:
            for n in range(u, 4):
                if abs(gam[r][u][n]) > tiny:
                    out(f, case, "gam", (r, u, n), gam[r][u][n], digits)
    if full:
        for r in N:
            for s in N:
                for u in N:
                    for n in range(u + 1, 4):
                        z = sum(gi[r, k] * Rl[k][s][u][n] for k in N)
                        if abs(z) > tiny:
                            out(f, case, "rie", (r, s, u, n), z, digits)
    out(f, case, "K", (), K, digits)


def principal(f, case, a, e, r0, digits):
    """Ingoing principal null ray, M = 1, E = 1, from r0 to r+ + 2^e: elapsed t and phi."""
    rp = rplus(mpf(1), a, mpf(0))
    rm = a * a / rp
    r1 = rp + mpf(2) ** e
    ft = lambda r: r + 2 * (rp * log(r - rp) - rm * log(r - rm)) / (rp - rm)
    fp = lambda r: a / (rp - rm) * log((r - rp) / (r - rm))
    out(f, case, "t", (), ft(r0) - ft(r1), digits)
    out(f, case, "phi", (), fp(r0) - fp(r1), digits)


def orbit(f):
    """Kerr-Newman, M = 1, a = 3/4, q = 1/2: a bound, inclined orbit from r = 8, past apocentre, back in to r = 7.

    Carter's separated equations (his constants from the initial state), not Hamilton's: Mino time from r by
    tanh-sinh quadrature, cos(theta) at that Mino time from Jacobi's sn, then t, phi and the affine parameter
    (dl_affine = (r^2 + a^2 cos^2 theta) dl_Mino) by quadrature.
    """
    mp.dps = 110
    m, a, q = mpf(1), dy(3, -2), mpf(1) / 2
    r0, th0, E, pr0, pth0, l = mpf(8), mpf(5) / 4, dy(15, -4), dy(1, -3), mpf(2), mpf(5) / 2
    D = lambda r: r * r - 2 * m * r + a * a + q * q
    z0, S0 = cos(th0), r0**2 + a * a * cos(th0) ** 2
    P = lambda r: E * (r * r + a * a) - a * l
    # Mass shell from the separated form: Sigma mu^2 = P^2/D - D p_r^2 - p_th^2 - (l - a E s^2)^2/s^2.
    s2 = 1 - z0 * z0
    mu2 = (P(r0) ** 2 / D(r0) - D(r0) * pr0**2 - pth0**2 - (l - a * E * s2) ** 2 / s2) / S0
    C = pth0**2 + z0 * z0 * (a * a * (mu2 - E * E) + l * l / s2)
    k = (l - a * E) ** 2 + C
    # R(r) = P^2 - D (mu2 r^2 + k) as a quartic, and its largest root.
    c = [
        E * E - mu2,
        2 * m * mu2,
        2 * E * (E * a * a - a * l) - (a * a + q * q) * mu2 - k,
        2 * m * k,
        (E * a * a - a * l) ** 2 - (a * a + q * q) * k,
    ]
    roots = sorted((z.real for z in mp.polyroots(c, maxsteps=500, extraprec=800)), reverse=True)
    ra, rb = roots[0], roots[1]
    assert rb < 7 < r0 < ra, roots
    # r = ra - u^2 removes the square root at the turning point; the factor (ra - r) is divided out exactly.
    lead = -c[0]
    rest = lambda r: sqrt(lead * (r - roots[1]) * (r - roots[2]) * (r - roots[3]))
    r1 = mpf(7)
    ua, ub = -sqrt(ra - r0), sqrt(ra - r1)  # u < 0 going out, > 0 coming back
    rad = lambda h: quad(lambda u: 2 * h(ra - u * u) / rest(ra - u * u), [ua, 0, ub])
    lam = rad(lambda r: mpf(1))
    # polar: (dz/dl)^2 = C - (C + l^2 + b) z^2 + b z^4, b = a^2 (mu2 - E^2)
    b = a * a * (mu2 - E * E)
    B = C + l * l + b
    zp2 = (B + sqrt(B * B - 4 * b * C)) / (2 * b)
    zm2 = C / (b * zp2)
    w, mm = sqrt(b * zp2), zm2 / zp2
    ph = mp.ellipf(mp.asin(z0 / sqrt(zm2)), mm)  # sn(ph) = z0/z-
    z = lambda x: sqrt(zm2) * mp.ellipfun("sn", ph - w * x, m=mm)  # p_th > 0: z falls first
    pts = mp.linspace(0, lam, 9)
    pol = lambda h: quad(lambda x: h(z(x) ** 2), pts)
    tt = rad(lambda r: (r * r + a * a) * P(r) / D(r)) - a * pol(lambda y: a * E * (1 - y) - l)
    pp = rad(lambda r: a * P(r) / D(r)) - pol(lambda y: a * E - l / (1 - y))
    aff = rad(lambda r: r * r) + a * a * pol(lambda y: y)
    z1 = z(lam)
    u1 = ph - w * lam
    dz = -sqrt(zm2) * w * mp.ellipfun("cn", u1, m=mm) * mp.ellipfun("dn", u1, m=mm)
    pr1 = -sqrt(ra - r1) * rest(r1) / D(r1)
    y = [tt, r1, mp.acos(z1), pp, -E, pr1, -dz / sqrt(1 - z1 * z1), l]
    out(f, "orbit", "lambda", (), aff, 80)
    for i in range(8):
        out(f, "orbit", "y", (i,), y[i], 80)


def job(j):
    mp.dps = DPS_WORK
    f = io.StringIO()
    j[0](f, *j[1:])
    return f.getvalue()


if __name__ == "__main__":
    jobs = [(curvature, c) for c in CASES]
    jobs += [
        (principal, "ray9", dy(7, -3), -60, mpf(4), 120),
        (principal, "rayx", 1 - dy(1, -40), -30, mpf(4), 120),
        (orbit,),
    ]
    with multiprocessing.get_context("fork").Pool() as pool:
        parts = pool.map(job, jobs, chunksize=1)
    with open(OUT, "w") as f:
        f.write("# Made by oracle/wide_metric_ref.py (sympy derivatives, mpmath values). Do not edit.\n")
        f.writelines(parts)
