"""Warp bubbles: the profile, the Einstein tensor of −dt² + |dx − β dt|² for a general flow, energies, and light."""
import itertools

import mpmath as mp
import sympy as sp

from cas import check, kitf

SH, BU, MA, LI = (f"grkit-warp/{f}.rs:" for f in ("shape", "bubble", "matter", "light"))
I3, I4 = range(3), range(4)
x, y, z = X3 = sp.symbols("X y z", real=True)
r, v, s, R, c = sp.symbols("r v sigma R c", positive=True)
ALC, NAT = 0.0, 1.0


def einstein(beta):
    """The metric, n^μ and the Einstein tensor for a steady flow β(X, y, z)."""
    X = [sp.Symbol("t", real=True), *X3]
    g = sp.eye(4)
    g[0, 0] = sum(b**2 for b in beta) - 1
    for i in I3:
        g[0, i + 1] = g[i + 1, 0] = -beta[i]
    n = sp.Matrix([1, *beta])
    gi = sp.diag(0, 1, 1, 1) - n * n.T
    d, ex = sp.diff, sp.expand
    G = [[[ex(sum(gi[a, e] * (d(g[e, m], X[k]) + d(g[e, k], X[m]) - d(g[m, k], X[e])) for e in I4) / 2)
           for k in I4] for m in I4] for a in I4]
    ric = sp.Matrix(4, 4, lambda p, q: ex(sum(
        d(G[a][q][p], X[a]) - d(G[a][a][p], X[q]) + sum(G[a][a][l] * G[l][q][p] - G[a][q][l] * G[l][a][p] for l in I4)
        for a in I4)))
    scalar = ex(sum(gi[a, b] * ric[a, b] for a in I4 for b in I4))
    return g, gi, n, (ric - g * scalar / 2).applyfunc(ex)


def flows(f):
    """β − v x̂ of both flows, for a profile f(X, y, z) that depends on r only."""
    fu = f.diff(x) / (2 * x)
    return [v * (f - 1), 0, 0], [v * (f - 1 + fu * (y**2 + z**2)), -v * fu * x * y, -v * fu * x * z]


@check("WRP-1", "the profiles", sympy=f"{SH}f {SH}wall_integral",
       code=f"{SH}f {SH}radial {SH}wall_integral {SH}bend_integral {MA}total_energy {LI}horizon_radius {LI}horizon_rate")
def profiles(t):
    ex = lambda e: sp.simplify(e.rewrite(sp.exp))
    f = (sp.tanh(s * (r + R)) - sp.tanh(s * (r - R))) / (2 * sp.tanh(s * R))
    t.zero("tanh profile = 1/(1 + sinh²σr/cosh²σR)", ex(1 / f - 1 - sp.sinh(s * r)**2 / sp.cosh(s * R)**2))
    t.zero("sinh² 2y", sp.expand_trig(sp.sinh(2 * r)**2) - sp.expand(4 * sp.sinh(r)**2 * (1 + sp.sinh(r)**2)).subs(
        sp.sinh(r)**4, sp.sinh(r)**2 * (sp.cosh(r)**2 - 1)))
    k = sp.Symbol("k", integer=True, positive=True)
    t.zero("term ratio of its series", sp.gammasimp((4 * r)**(k + 1) / sp.factorial(2 * k + 2) / ((4 * r)**k / sp.factorial(2 * k)))
           - r / ((2 * k + 1) * (k / 2 + sp.Rational(1, 2))))
    q, a, w = sp.symbols("q a w", positive=True)
    P = q**4 * (35 - 84 * q + 70 * q**2 - 20 * q**3)
    t.zero("wall: f' = −140 q³(1−q)³/w", sp.diff(P, q) - 140 * q**3 * (1 - q)**3)
    t.zero("wall: P(1) = 1", P.subs(q, 1) - 1)
    t.zero("wall: ∫r²f'²dr", sp.integrate(sp.expand((a + w * (1 - q))**2 * sp.diff(P, q)**2 / w), (q, 0, 1))
           - 19600 / w * ((a**2 + a * w) / 12012 + w**2 / 45045))
    rng = t.rng
    for _ in range(40):
        r0, sg = rng.uniform(0.5, 3), rng.uniform(0.5, 30)
        u = float(rng.uniform(0, 2) * r0)
        g = lambda q: (mp.tanh(sg * (q + r0)) - mp.tanh(sg * (q - r0))) / (2 * mp.tanh(mp.mpf(sg) * r0))
        got = kitf("warp.shape", [[ALC, 1.0, r0, sg, 1.0, u]])[0]
        for i in range(3):
            t.near(f"tanh f^({i}) at R {r0} σ {sg} r {u}", got[i], mp.diff(g, mp.mpf(u), i), 3e-14 * (1 + sg * u), mp.mpf(sg)**i)
    # integrals, energies and horizons
    for kind, p in ((0.0, (1.0, 1.5)), (0.0, (0.2, 4.0)), (1.0, (1.0, 4.0)), (1.0, (2.0, 0.6)), (1.0, (1.0, 200.0))):
        vv, sp_ = 1.75, kind == 0.0
        g, cuts = profile(kind, *p)
        i1 = mp.quad(lambda q: (q * g(q, 1))**2, cuts)
        i2 = mp.quad(lambda q: (q * q * g(q, 2))**2, cuts)
        for fl, want in ((ALC, i1 / 12), (NAT, i1 / 12 + i2 / 48)):
            got = kitf("warp.total", [[fl, kind, *p, vv]])[0]
            t.near(f"energy {fl} {p}", got[0], -mp.mpf(vv)**2 * want, 1e-11)
            t.near("∫r²f'²", got[1], i1, 1e-12)
            t.near("∫r⁴f''²", got[2], i2, 1e-11)
            rh = mp.findroot(lambda q: g(q, 0) - 1 + 1 / mp.mpf(vv), (cuts[0], cuts[-1]), solver="anderson", tol=1e-60, maxsteps=400)
            t.near("r_H", got[3], rh, 1e-14 if sp_ else 1e-13)
            t.near("κ", got[4], -vv * g(rh, 1), 1e-12)


def profile(kind, a, b):
    """(g(r, n) = nth derivative of f, break points), in mpmath from the textbook formulas."""
    a, b = mp.mpf(a), mp.mpf(b)
    if kind == 0.0:
        w = b - a

        def g(q, n):
            u = (b - q) / w
            if not 0 <= u <= 1:
                return mp.mpf(1 if u > 1 and n == 0 else 0)
            return (u**4 * (35 - 84 * u + 70 * u**2 - 20 * u**3), -140 * (u * (1 - u))**3 / w,
                    420 * (u * (1 - u))**2 * (1 - 2 * u) / w**2)[n]
        return g, [a, a + w / 3, a + 2 * w / 3, b]
    T = mp.tanh(a * b)

    def g(q, n):
        h, l = mp.tanh(b * (q + a)), mp.tanh(b * (q - a))
        return ((h - l) / (2 * T), b * (l * l - h * h) / (2 * T),
                b * b * (h**3 - h - l**3 + l) / T)[n]
    return g, sorted({mp.mpf(0), *(max(mp.mpf(0), a + k / b) for k in (-20, -5, -1, 1, 5, 20, 45))})


@check("WRP-2", "the matter behind both flows, for any profile",
       sympy=f"{MA}einstein {MA}energy_density {MA}expansion {MA}null_energy_axial {MA}total_energy {MA}strain {BU}beta",
       code=f"{MA}einstein {MA}energy_density {MA}expansion {MA}null_energy_axial {MA}strain")
def matter(t):
    F = sp.Function("f")
    rr = sp.sqrt(x**2 + y**2 + z**2)
    at = {x: r * c, y: r * sp.sqrt(1 - c**2), z: 0}               # rotation about the axis is a symmetry
    polar = lambda e: sp.expand(sp.simplify(sp.expand(e.doit().subs(at).doit())))
    f1, f2 = F(r).diff(r), F(r).diff(r, 2)
    want = {ALC: f1**2 * (1 - c**2), NAT: 3 * f1**2 * c**2 + (f1 + r * f2 / 2)**2 * (1 - c**2)}
    A = sp.Function("A")(x, y, z)                                  # Alcubierre's flow, for any function A at all
    g, gi, n, G = einstein([A, 0, 0])
    t.zero("inverse", sum(e**2 for e in (g * gi - sp.eye(4)).applyfunc(sp.expand)))
    t.zero("det g = −1", g.det() + 1)
    perp = A.diff(y)**2 + A.diff(z)**2
    lap = A.diff(y, 2) + A.diff(z, 2)
    con = lambda G, a, b: sp.expand((a.T * G * b)[0])
    t.zero("G(n, n) = −¼(∇⊥β)²", con(G, n, n) + perp / 4)
    for sg in (1, -1):
        k = n + sg * sp.Matrix([0, 1, 0, 0])
        t.zero("k is null", con(g, k, k))
        t.zero("G(k, k) = −(∇⊥β)² ± ∇⊥²β", con(G, k, k) + perp - sg * lap)
    t.zero("∇⊥² in r", polar(F(rr).diff(y, 2) + F(rr).diff(z, 2)) - sp.expand(f2 * (1 - c**2) + f1 / r * (1 + c**2)))
    fl = flows(F(rr))
    for kind, b in ((ALC, fl[0]), (NAT, fl[1])):
        th = sp.Matrix(3, 3, lambda i, j: (sp.diff(b[i], X3[j]) + sp.diff(b[j], X3[i])) / 2)
        tr = polar(th.trace())
        t.zero("expansion", tr - (v * f1 * c if kind == ALC else 0))
        t.zero("θ² − θ_ijθ_ij", tr**2 - polar(sum(e**2 for e in th)) + v**2 / 2 * sp.expand(want[kind]))
        shell = sp.integrate(sp.expand(-v**2 / (32 * sp.pi) * want[kind] * 2 * sp.pi * r**2), (c, -1, 1))
        by_parts = 0 if kind == ALC else sp.diff(r**3 * f1**2, r) * v**2 / 24
        t.zero("energy in a shell", shell + by_parts + v**2 * (r**2 * f1**2 / 12 + int(kind == NAT) * r**4 * f2**2 / 48))
    # Gauss's equation G(n, n) = ½(θ² − θ_ijθ_ij), for a general flow
    B = [sp.Function(n)(x, y, z) for n in ("a", "b", "c")]
    g, gi, n, G = einstein(B)
    th = sp.Matrix(3, 3, lambda i, j: (sp.diff(B[i], X3[j]) + sp.diff(B[j], X3[i])) / 2)
    t.zero("G(n, n) for any flow", con(G, n, n) - sp.expand(th.trace()**2 - sum(e**2 for e in th)) / 2)
    # the kit's tensors: G as a function of β and its derivatives, these in mpmath
    der = sorted({d for e in G for d in e.atoms(sp.Derivative)}, key=str)
    sym = {d: sp.Symbol(f"d{i}") for i, d in enumerate(der)}
    b0 = {B[i]: sp.Symbol(f"b{i}") for i in I3}
    fn = sp.lambdify([*b0.values(), *sym.values()], G.subs(sym).subs(b0), "mpmath")
    rng = t.rng
    for kind, p in ((0.0, (1.0, 1.5)), (1.0, (1.0, 4.0))):
        gg, _ = profile(kind, *p)
        for flow in (ALC, NAT):
            for _ in range(6):
                q, u, ph, vv = rng.uniform(1.05, 1.45), rng.uniform(-1, 1), rng.uniform(-3, 3), rng.uniform(0.2, 3)
                d = [q * u, q * (1 - u * u)**0.5 * float(mp.cos(ph)), q * (1 - u * u)**0.5 * float(mp.sin(ph))]
                def beta(i):
                    def b(a1, a2, a3):
                        l = mp.sqrt(a1**2 + a2**2 + a3**2)
                        f = gg(l, 0)
                        if flow == ALC:
                            return vv * (f - 1) if i == 0 else mp.mpf(0)
                        fu = gg(l, 1) / (2 * l)
                        return vv * (f - 1 + fu * (a2**2 + a3**2)) if i == 0 else -vv * fu * a1 * (a2, a3)[i - 1]
                    return b
                vals = [beta(i)(*map(mp.mpf, d)) for i in I3]
                with mp.workdps(60):
                    for D in der:
                        i = B.index(D.expr)
                        o = [0, 0, 0]
                        for a, m in D.variable_count:
                            o[X3.index(a)] += int(m)
                        vals.append(mp.diff(beta(i), tuple(map(mp.mpf, d)), tuple(o)))
                W = fn(*vals)
                size = max(abs(W[a, b]) for a in I4 for b in I4)
                row = [flow, kind, *p, vv, *d]
                got = kitf("warp.einstein", [row])[0]
                for a, b in itertools.product(I4, I4):
                    t.near(f"G{a}{b} {row}", got[4 * a + b], W[a, b], 1e-12, size)
                nn = [mp.mpf(1), *vals[:3]]
                dot = lambda k: sum(W[a, b] * k[a] * k[b] for a in I4 for b in I4) / (8 * mp.pi)
                m = kitf("warp.matter", [row])[0]
                st = kitf("warp.strain", [row])[0]
                t.near("expansion", m[0], mp.mpf(st[0]) + st[4] + st[8], 1e-12, mp.sqrt(size))
                t.near("ρ", m[1], dot(nn), 1e-12, size)
                if flow == ALC:
                    for i, sg in ((2, 1), (3, -1)):
                        t.near("null energy", m[i], dot([nn[0], nn[1] + sg, nn[2], nn[3]]), 1e-12, size)


@check("WRP-3", "the centre, the horizon and the Mach cone", sympy=f"{LI}mach_cone_from {LI}generator {LI}null_momentum")
def centre(t):
    f2, a, b, k = sp.symbols("f2 a b kappa", real=True)
    f = 1 + f2 * (x**2 + y**2 + z**2) / 2                          # any smooth profile, as far as curvature at 0 sees it
    fu = f2 / 2
    for b_ in ([v * (f - 1), 0, 0], [v * (f - 1 + fu * (y**2 + z**2)), -v * fu * x * y, -v * fu * x * z]):
        X = [sp.Symbol("t", real=True), *X3]
        g, gi, n, _ = einstein(b_)
        G = [[[sum(gi[p, e] * (sp.diff(g[e, m], X[q]) + sp.diff(g[e, q], X[m]) - sp.diff(g[m, q], X[e])) for e in I4) / 2
               for q in I4] for m in I4] for p in I4]
        O = {x: 0, y: 0, z: 0}
        t.zero("the centre falls freely", sum(G[p][0][0].subs(O)**2 for p in I4))
        tide = lambda p, q: (sp.diff(G[p][0][0], X[q]) - sp.diff(G[p][q][0], X[0])
                             + sum(G[p][q][l] * G[l][0][0] - G[p][0][l] * G[l][q][0] for l in I4)).subs(O)
        t.zero("no tide at the centre: R^i_0j0 = 0", sum(tide(p, q)**2 for p in I4 for q in I4))
    # null: E = ω(1 + w·n) from p_i = ωn_i and n^μ p_μ = −ω
    w = sp.symbols("w1:4", real=True)
    p = sp.symbols("p1:4", real=True)
    om = sp.Symbol("omega", positive=True)
    pt = -om - sum(i * j for i, j in zip(w, p))
    gi = sp.diag(0, 1, 1, 1) - sp.Matrix([1, *w]) * sp.Matrix([[1, *w]])
    P = sp.Matrix([pt, *p])
    t.zero("mass shell", sp.expand((P.T * gi * P)[0]) - (sum(i**2 for i in p) - om**2))
    # the edge near the stagnation point: y' = q + b y, q' = −a y − (b + κ) q, on X = r_H − ½(λ − b)y²
    lam = (sp.sqrt(k**2 + 4 * b * (b + k) - 4 * a) - k) / 2
    M = sp.Matrix([[b, 1], [-a, -(b + k)]])
    t.zero("λ is an eigenvalue", sp.expand(M.charpoly(sp.Symbol("l")).as_expr().subs(sp.Symbol("l"), lam)))
    q = lam - b
    t.zero("E = 0 on it, to second order in y", sp.expand(q**2 / 2 + k * q / 2 + a / 2 + b * q))
    # beyond the bubble E = 0 is n_x = 1/v, and the ray slides along a cone of half-angle asin(1/v)
    nx, ny = 1 / v, sp.sqrt(1 - 1 / v**2)
    t.zero("Mach's cone", sp.simplify(nx * (nx - v) + ny * ny))


def optics(kind, p, vv, d, n, T, flow):
    """The ray by dX/dt = n + w, dp/dt = −∇(w·p) in 30 digits."""
    g, _ = profile(kind, *p)

    def h(q, m):
        # f_u and its derivative, u = r²
        l = mp.sqrt(q[0]**2 + q[1]**2 + q[2]**2)
        f1, f2 = g(l, 1), g(l, 2)
        return g(l, 0), f1 / (2 * l), (f2 - f1 / l) / (4 * l * l)

    def rhs(_, q):
        f, fu, fuu = h(q, 0)
        P = q[3:]
        o = mp.sqrt(sum(e * e for e in P))
        X, Y, Z = q[:3]
        if flow == ALC:
            w = [vv * (f - 1), 0, 0]
            grad = [2 * vv * fu * P[0] * e for e in (X, Y, Z)]
        else:
            t2, s = Y * Y + Z * Z, Y * P[1] + Z * P[2]
            w = [vv * (f - 1 + fu * t2), -vv * fu * X * Y, -vv * fu * X * Z]
            # w·p/v = p_X (f − 1 + fu t2) − fu X s
            A = P[0] * (fu + fuu * t2) - fuu * X * s
            grad = [vv * (2 * X * A - fu * s), vv * (2 * Y * A + 2 * Y * fu * P[0] - fu * X * P[1]),
                    vv * (2 * Z * A + 2 * Z * fu * P[0] - fu * X * P[2])]
        return [P[i] / o + w[i] for i in I3] + [-e for e in grad]
    y0 = [mp.mpf(e) for e in (*d, *n)]
    # Gragg's midpoint rule, extrapolated: fixed steps, order 16; halving them moves nothing the checks below can see
    N = 100
    H = mp.mpf(T) / N
    for i in range(N):
        tab = []
        for j in range(1, 9):
            m = 2 * j
            hh = H / m
            a, b = y0, [u + hh * w for u, w in zip(y0, rhs(0, y0))]
            for _ in range(m - 1):
                a, b = b, [u + 2 * hh * w for u, w in zip(a, rhs(0, b))]
            e = rhs(0, b)
            row = [[(u + w + hh * q) / 2 for u, w, q in zip(a, b, e)]]
            for k in range(1, j):
                row.append([u + (u - w) / ((mp.mpf(j) / (j - k))**2 - 1) for u, w in zip(row[k - 1], tab[-1][k - 1])])
            tab.append(row)
        y0 = tab[-1][-1]
    return y0


@check("WRP-4", "light and dust through the bubble", code=f"{LI}follow {LI}axis_time {LI}axis_lead {LI}dust_drag {LI}mach_cone {LI}null_momentum")
def light(t):
    mp.mp.dps = 30
    for kind, p in ((0.0, (1.0, 1.5)), (1.0, (1.0, 4.0))):
        g, cuts = profile(kind, *p)
        edge = [c for c in cuts if c > 0]
        for vv in (0.5, 0.9, 3.0):
            for a, b in ((0.0, 0.9), (0.0, 7.0), (7.0, -7.0), (-7.0, 7.0)):
                sg = 1 if b > a else -1
                pts = sorted({mp.mpf(a), mp.mpf(b), mp.mpf(0), *edge, *(-e for e in edge)})
                pts = [q for q in pts if min(a, b) <= q <= max(a, b)]
                got = kitf("warp.axis", [[ALC, kind, *p, vv, a, b, 1.2]])[0]
                if vv > 1 and sg > 0 and b > 1:
                    t.true("no way ahead", got[0] == float("inf"))
                    continue
                want = mp.quad(lambda q: 1 / (1 - sg * vv * (1 - g(abs(q), 0))), pts)
                t.near(f"time {a} to {b} at {vv}", got[0], want, 1e-11)
            if vv < 1:
                pts = sorted({mp.mpf(0), *edge, *(-e for e in edge)})
                lead = mp.quad(lambda q: vv * g(abs(q), 0) / (1 - vv * (1 - g(abs(q), 0))), pts)
                t.near("lead", got[1], lead, 1e-11)
            top = mp.sqrt(edge[-1]**2 - mp.mpf(1.2)**2)
            drag = 2 * mp.quad(lambda q: (lambda f: f / (1 - f))(g(mp.sqrt(q * q + mp.mpf(1.2)**2), 0)), mp.linspace(0, top, 9))
            t.near("drag", got[2], drag, 1e-11 if kind == 0.0 else 1e-9)
    # rays, against the equations of light in a moving medium
    P = (1.0, 4.0)
    for flow in (ALC, NAT):
        for vv, d, n in ((0.7, (0.1, 0.2, -0.1), (0.6, 0.48, 0.64)), (2.0, (0.1, 0.2, -0.1), (0.0, 0.6, 0.8)),
                         (2.0, (1.8, 0.9, 0.3), (-1.0, 0.0, 0.0))):
            got = kitf("warp.ray", [[flow, 1.0, *P, vv, *d, *n, 2.0]])[0]
            q = optics(1.0, P, mp.mpf(vv), d, n, got[0], flow)
            o = mp.sqrt(sum(e * e for e in q[3:]))
            for i in I3:
                t.near(f"ray {flow} {vv}, place", got[1 + i], q[i], 1e-9, 1)
                t.near(f"ray {flow} {vv}, direction", got[4 + i], q[3 + i] / o, 1e-9, 1)
    # Mach's cone from its own equations: the generator as a curve, started nearer the point than the kit's
    for vv in (1.5, 3.0):
        g, cuts = profile(1.0, *P)
        rh = mp.findroot(lambda q: g(q, 0) - 1 + 1 / mp.mpf(vv), 1.0)
        k = -vv * g(rh, 1)
        lam = (mp.sqrt(k * k + 4 * k / rh) - k) / 2
        e = mp.mpf(10)**-3 * rh
        q = optics(1.0, P, mp.mpf(vv), (rh - lam * e * e / 2, e, 0.0), (1.0, lam * e, 0.0), mp.log(1000) / lam + 3, ALC)
        apex = q[0] + mp.sqrt(mp.mpf(vv)**2 - 1) * q[1]
        got = kitf("warp.cone", [[ALC, 1.0, *P, vv]])[0]
        t.near("Mach angle", got[0], mp.asin(1 / mp.mpf(vv)), 1e-15)
        t.near(f"apex at v = {vv}", got[1], apex, 1e-8)
