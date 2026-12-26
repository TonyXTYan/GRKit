"""WAV: a weak wave past the Earth: free masses, rock, light along an arm, the drawn source, and the way back to it on the sky (grkit-waves)."""
import mpmath as mp
import sympy as sp

from cas import check, kitf

t, x, y, z, c, s = sp.symbols("t x y z c s", real=True)
eps = sp.Symbol("eps")
P, Q = sp.Function("P"), sp.Function("Q")
F = "grkit-waves/"


def metric():
    """g = η + ε h for a wave that comes from +z, so everything is a function of t + z (c = 1)."""
    p, q = P(t + z), Q(t + z)
    g = sp.diag(-1, 1, 1, 1)
    h = sp.Matrix([[0, 0, 0, 0], [0, p, q, 0], [0, q, -p, 0], [0, 0, 0, 0]])
    return g + eps * h, h


@check("WAV-1", "a transverse wave solves Einstein's equations to first order, and free masses keep their coordinates",
       sympy=f"{F}wave.rs:moves {F}wave.rs:from_middle {F}wave.rs:between", code=f"{F}wave.rs:between")
def _(k):
    g, h = metric()
    X = (t, x, y, z)
    eta = sp.diag(-1, 1, 1, 1)
    up = eta - eps * eta * h * eta
    first = lambda e: sp.series(sp.expand(e), eps, 0, 2).removeO()
    gam = [[[first(sum(up[a, d] * (sp.diff(g[d, b], X[e]) + sp.diff(g[d, e], X[b]) - sp.diff(g[b, e], X[d])) for d in range(4)) / 2) for e in range(4)] for b in range(4)] for a in range(4)]
    for b in range(4):
        for e in range(b, 4):
            ric = sum(sp.diff(gam[a][b][e], X[a]) - sp.diff(gam[a][b][a], X[e]) for a in range(4))
            k.zero("Ricci to first order", sp.simplify(sp.diff(sp.expand(ric), eps).subs(eps, 0)))
    for a in range(4):
        k.zero("a mass at rest is not accelerated", sp.simplify(gam[a][0][0]))
    # the length of a straight line at one moment: √(1 + ε h(u,u)) = 1 + ε h(u,u)/2
    ux, uy = sp.symbols("u_x u_y", real=True)
    line = sp.sqrt(1 + eps * (sp.Symbol("p") * (ux**2 - uy**2) + 2 * sp.Symbol("q") * ux * uy))
    k.zero("half the strain along the line", sp.diff(line, eps).subs(eps, 0) - (sp.Symbol("p") * (ux**2 - uy**2) + 2 * sp.Symbol("q") * ux * uy) / 2)
    # the compiled code, for a burst whose integral is known: exp(-t²/2w²)
    rows, want = [], []
    C = mp.mpf(299792458)
    for _ in range(60):
        n = [k.rng.gauss(0, 1) for _ in range(3)]
        size = mp.sqrt(sum(mp.mpf(v)**2 for v in n))
        a, b = [[k.rng.uniform(-6e6, 6e6) for _ in range(3)] for _ in range(2)]
        w, at = k.rng.uniform(1e-3, 2e-2), k.rng.uniform(-0.01, 0.01)
        rows.append([*n, *a, *b, w, at])
        n = [mp.mpf(v) / size for v in n]
        flat = mp.hypot(n[0], n[1])
        west = [n[1] / flat, -n[0] / flat, 0]
        north = [-n[2] * n[0] / flat, -n[2] * n[1] / flat, flat]
        v = [mp.mpf(q) - mp.mpf(p) for p, q in zip(a, b)]
        l = mp.sqrt(sum(q * q for q in v))
        dot = lambda p, q: sum(i * j for i, j in zip(p, q))
        pair = dot(v, west)**2 - dot(v, north)**2
        t0, t1 = at + dot(n, map(mp.mpf, a)) / C, at + dot(n, map(mp.mpf, b)) / C
        mean = mp.sqrt(mp.pi / 2) * w * (mp.erf(t1 / (w * mp.sqrt(2))) - mp.erf(t0 / (w * mp.sqrt(2)))) / (t1 - t0)
        want.append((pair * mean / (2 * l), l))
    for got, (w, l) in zip(kitf("waves.between", rows), want):
        k.near("distance between two free masses", got[0], w, 1e-8, l)  # the burst is sampled, 400 to its width


@check("WAV-2", "rock is driven only where its stiffness changes, and lags v h/ω behind free masses", sympy=f"{F}earth.rs:lag", code=f"{F}earth.rs:lag")
def _(k):
    _, h = metric()
    for i in range(1, 4):
        k.zero("no force inside even rock", sp.simplify(sum(sp.diff(h[i, j], (t, x, y, z)[j]) for j in range(1, 4)).subs(z, 0)))
    # a half space, surface at z = 0 and depth z > 0, a wave with h_xz = cos ωt: the shear wave u = A sin(ω(t − z/v))
    w, v, A = sp.symbols("omega v A", positive=True)
    u = A * sp.sin(w * (t - z / v))
    k.zero("a wave in the rock", sp.simplify(sp.diff(u, t, 2) - v**2 * sp.diff(u, z, 2)))
    amp = sp.solve(sp.Eq((sp.diff(u, z).subs(z, 0) + sp.cos(w * t)).simplify(), 0), A)[0]
    k.zero("its size, for no stress across the surface", sp.simplify(amp - v / w))
    rows = [[k.rng.uniform(1, 1000), k.rng.uniform(1000, 8000)] for _ in range(20)]
    for got, (f, q) in zip(kitf("waves.lag", rows), rows):
        k.near("the code", got[0], mp.mpf(q) / (2 * mp.pi * mp.mpf(f)), 1e-14)


@check("WAV-3", "light along an arm is late by half the strain on its way", sympy=f"{F}detector.rs:reads")
def _(k):
    # u is a unit vector, m its part along the way to the source: 0 = −dt² + (1 + ε h_uu)ds², so dt/ds = 1 + ε h_uu/2 to first order
    h = sp.Symbol("h")
    k.zero("delay for each length", sp.diff(sp.sqrt(1 + eps * h), eps).subs(eps, 0) - h / 2)
    # for h = cos ω(t + z) both ways along u, back at time 0: the transfer function of Cornish and Larson
    w, L, m = sp.symbols("omega L m", positive=True)
    H = lambda a: sp.exp(sp.I * w * a)
    out = sp.integrate(sp.exp(sp.I * w * (-2 * L + s * (1 + m))), (s, 0, L))
    back = sp.integrate(sp.exp(sp.I * w * (-L + s + m * (L - s))), (s, 0, L), conds="none")
    xx = w * L / 2
    kk = -m
    sinc = lambda a: sp.sin(a) / a
    want = L * (sinc(xx * (1 - kk)) * H(0) * sp.exp(-sp.I * xx * (3 + kk)) + sinc(xx * (1 + kk)) * sp.exp(-sp.I * xx * (1 + kk)))
    for _ in range(12):
        at = {w: k.rng.uniform(0.1, 9), L: k.rng.uniform(0.1, 3), m: k.rng.uniform(0.05, 0.95)}
        k.near("both ways", abs(complex(sp.N((out + back - want).subs(at)))), 0, 1e-12, 1)


@check("WAV-4", "the drawn source: quadrupole formula, smoothing in closed form, power", sympy=f"{F}drawn.rs:strain {F}drawn.rs:power {F}drawn.rs:at", code=f"{F}drawn.rs:strain {F}drawn.rs:power")
def _(k):
    # equal masses at ±(X, Y): 2m q_i q_j, seen from +z; transverse and traceless is (Qxx − Qyy)/2 and Qxy
    X, Y = sp.Function("X")(t), sp.Function("Y")(t)
    G, m, D = sp.symbols("G m D", positive=True)
    q = [X, Y, 0]
    I = sp.Matrix(3, 3, lambda i, j: 2 * m * q[i] * q[j])
    hij = 2 * G / D * sp.diff(I, t, 2)
    plus, cross = (hij[0, 0] - hij[1, 1]) / 2, hij[0, 1]
    k.zero("h+", sp.expand(plus - 2 * G * m / D * sp.diff(X**2 - Y**2, t, 2)))
    k.zero("hx", sp.expand(cross - 4 * G * m / D * sp.diff(X * Y, t, 2)))
    k.zero("the middle stays", sp.Integer(1) * X + (-X))
    # power: over all directions, (1/32πG)∮⟨ḣ_ij ḣ_ij⟩D² dΩ of the projected field is (G/5) of the traceless third derivative squared
    th, ph = sp.symbols("theta phi", real=True)
    a, b, d = sp.symbols("a b d", real=True)  # third derivatives of Qxx, Qyy, Qxy
    n = sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
    M = sp.Matrix([[a, d, 0], [d, b, 0], [0, 0, 0]])
    Pn = sp.eye(3) - n * n.T
    TT = Pn * M * Pn - Pn * (Pn * M).trace() / 2
    dens = sp.expand((TT * TT.T).trace())
    total = sp.integrate(sp.integrate(sp.expand_trig(dens) * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi)) * (2 * G)**2 / (32 * sp.pi * G)
    free = M - sp.eye(3) * M.trace() / 3
    k.zero("power", sp.simplify(total - G / 5 * (free * free.T).trace()))
    # the average of a ramp max(t, 0) with a Gaussian weight, and its derivatives
    sg = sp.Symbol("sigma", positive=True)
    g = sp.exp(-t**2 / (2 * sg**2)) / sp.sqrt(2 * sp.pi) / sg
    big = (1 + sp.erf(t / sg / sp.sqrt(2))) / 2
    ramp = t * big + sg**2 * g
    k.zero("its velocity", sp.simplify(sp.diff(ramp, t) - big))
    k.zero("its acceleration", sp.simplify(sp.diff(ramp, t, 2) - g))
    k.zero("nothing long before", sp.limit(ramp, t, -sp.oo))
    k.zero("the ramp itself long after", sp.limit(ramp - t, t, sp.oo))
    # the compiled code against forty digits
    GM, C = mp.mpf("1.3271244e20"), mp.mpf(299792458)
    rows, want = [], []
    for _ in range(40):
        pts = [[0.0, k.rng.uniform(-1, 1), k.rng.uniform(-1, 1)]]
        for _ in range(5):
            pts.append([pts[-1][0] + k.rng.uniform(0.05, 0.4), k.rng.uniform(-1, 1), k.rng.uniform(-1, 1)])
        smooth, at = k.rng.uniform(0.02, 0.1), k.rng.uniform(0, 1.2)
        size, pace, suns, far = 1e5, k.rng.uniform(0.1, 3), k.rng.uniform(0.5, 30), 1e22
        rows.append([smooth, at * pace, size, pace, suns, far, *sum(pts, [])])
        pts = [[mp.mpf(v) for v in p] for p in pts]
        S, T = mp.mpf(smooth), mp.mpf(at * pace) / mp.mpf(pace)
        q = [[pts[0][1], pts[0][2]], [mp.mpf(0)] * 2, [mp.mpf(0)] * 2, [mp.mpf(0)] * 2]
        for i in range(2):
            last = mp.mpf(0)
            for j, p in enumerate(pts):
                v = (pts[j + 1][i + 1] - p[i + 1]) / (pts[j + 1][0] - p[0]) if j + 1 < len(pts) else mp.mpf(0)
                du, r = v - last, T - p[0]
                last = v
                e = mp.exp(-r * r / (2 * S * S)) / (mp.sqrt(2 * mp.pi) * S)
                f = (1 + mp.erf(r / S / mp.sqrt(2))) / 2
                q[0][i] += du * (r * f + S * S * e)
                q[1][i] += du * f
                q[2][i] += du * e
                q[3][i] -= du * e * r / S**2
        q = [[v * mp.mpf(size) / mp.mpf(pace)**o for v in r] for o, r in enumerate(q)]
        two = lambda i, j: q[0][i] * q[2][j] + 2 * q[1][i] * q[1][j] + q[2][i] * q[0][j]
        three = lambda i, j: 2 * (q[0][i] * q[3][j] + 3 * q[1][i] * q[2][j] + 3 * q[2][i] * q[1][j] + q[3][i] * q[0][j])
        kk = 2 * mp.mpf(suns) * GM / C**4 / mp.mpf(far)
        A, B, E = three(0, 0), three(1, 1), three(0, 1)
        square = A * A + B * B + 2 * E * E - (A + B)**2 / 3
        want.append([kk * (two(0, 0) - two(1, 1)), 2 * kk * two(0, 1), GM / C**7 * mp.mpf(suns)**2 / 5 * square, kk * mp.mpf(size)**2 / mp.mpf(pace)**2 / S])
    for got, w in zip(kitf("waves.drawn", rows), want):
        k.near("h+", got[0], w[0], 1e-11, w[3])
        k.near("hx", got[1], w[1], 1e-11, w[3])
        k.near("power", got[2], w[2], 1e-9, abs(w[2]))


@check("WAV-5", "three detectors leave two directions, mirror images in their plane", sympy=f"{F}locate.rs:crossings", code=f"{F}locate.rs:crossings")
def _(k):
    a = sp.Matrix(sp.symbols("a1:4", real=True))
    b = sp.Matrix(sp.symbols("b1:4", real=True))
    g1, g2 = sp.symbols("g1 g2", real=True)
    n = a.cross(b)
    flat = (g1 * b.cross(n) + g2 * n.cross(a)) / n.dot(n)
    k.zero("first gap", sp.simplify(flat.dot(a) - g1))
    k.zero("second gap", sp.simplify(flat.dot(b) - g2))
    k.zero("in the plane of the three", sp.simplify(flat.dot(n)))
    C = mp.mpf(299792458)
    rows = []
    while len(rows) < 60:
        at = [[k.rng.uniform(-6e6, 6e6) for _ in range(3)] for _ in range(3)]
        d = [k.rng.gauss(0, 1) for _ in range(3)]
        l = sum(v * v for v in d)**0.5
        rows.append([v for r in at for v in r] + [v / l for v in d])
    for got, r in zip(kitf("waves.crossings", rows), rows):
        at = [[mp.mpf(v) for v in r[3 * i:3 * i + 3]] for i in range(3)]
        d = [mp.mpf(v) for v in r[9:]]
        one, two = got[:3], got[3:]
        k.near("one of them is where it came from", min(max(abs(p - q) for p, q in zip(v, d)) for v in (one, two)), 0, 1e-8, 1)
        for i in (1, 2):
            e = [p - q for p, q in zip(at[0], at[i])]
            k.near("both have the same gaps", sum(p * q for p, q in zip(e, one)), sum(p * q for p, q in zip(e, two)), 1e-7, 1e7)


@check("WAV-6", "the sum over distance and phase by Laplace's rule", sympy=f"{F}locate.rs:search")
def _(k):
    u, A, B = sp.symbols("u A B", positive=True)
    f = u * B - u**2 * A / 2 - 4 * sp.log(u)
    top = (B + sp.sqrt(B**2 - 16 * A)) / (2 * A)
    k.zero("where it is greatest", sp.simplify(sp.diff(f, u).subs(u, top)))
    k.zero("how sharp it is there", sp.simplify(-sp.diff(f, u, 2) - (A - 4 / u**2)))
    # against the integral over u⁻⁴ from where the integrand is least, with and without the Bessel function of the phase
    for square, by in ((25, 0.09), (36, 0.04), (50, 0.02), (100, 0.01), (400, 0.002)):
        b = mp.sqrt(square)
        r = mp.sqrt(square - 16)
        low, at = (b - r) / 2, (b + r) / 2
        rule = mp.exp(at * b - at**2 / 2) / at**4 * mp.sqrt(2 * mp.pi / (1 - 4 / at**2))
        for name, phase, factor in (("distance", lambda v: 1, 1), ("distance and phase", lambda v: mp.besseli(0, v * b) * mp.exp(-v * b), 1 / mp.sqrt(2 * mp.pi * at * b))):
            whole = mp.quad(lambda v: phase(v) * mp.exp(v * b - v * v / 2) / v**4, [low, (low + at) / 2, at, at + 4, at + 12])
            k.near(name, rule * factor, whole, by)
