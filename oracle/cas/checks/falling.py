"""Gas that falls round two holes: the space in which it does, each hole in the field of the other, and a body's way through it."""
import mpmath as mp
import sympy as sp

from cas import check, kitf

NES, FAL, FLU = "grkit-methods/nested.rs:", "grkit-methods/falling.rs:", "grkit-methods/fluid.rs:"


@check("FAL-1", "A lonely hole that moves, in isotropic coordinates: lapse, shift and space from the Lorentz transformation", sympy=" ".join(NES + n for n in ("nested", "at")))
def _(t):
    m, r, h, k = sp.symbols("m r h k", positive=True)
    q = m / (2 * r)
    N, P = (1 - q) / (1 + q), (1 + q)**-4
    # at rest this is Schwarzschild's: the circumference and the proper length of dr with R = r (1 + m/2r)²
    R = r * (1 + q)**2
    t.zero("clock", N**2 - (1 - 2 * m / R))
    t.zero("ruler", (1 + q)**4 - sp.diff(R, r)**2 / (1 - 2 * m / R))
    N, P = sp.symbols("N P", positive=True)  # whatever they are
    # the inverse metric boosted in any direction. Half the rapidity's and the direction's tangents make everything rational
    n = [(1 - k**2) / (1 + k**2), 2 * k / (1 + k**2)]
    gam, V = (1 + h**2) / (1 - h**2), 2 * h / (1 + h**2)
    v, g2, v2 = [V * n[0], V * n[1]], gam**2, V**2
    t.zero("a Lorentz factor", g2 * (1 - v2) - 1)
    L = sp.Matrix([[gam, gam * v[0], gam * v[1]]] + [[gam * v[i]] + [int(i == j) + (gam - 1) * n[i] * n[j] for j in (0, 1)] for i in (0, 1)])
    up = L * sp.diag(-1 / N**2, P, P) * L.T
    s = (1 - N**2 * P) / 4
    C = 4 * g2 * s / (1 + 4 * g2 * s * v2)
    lapse2 = N**2 * (1 - C * v2)
    t.zero("lapse", sp.cancel(up[0, 0] + 1 / lapse2))
    for i in range(2):
        t.zero(f"shift {i}", sp.cancel(up[0, i + 1] * lapse2 + C * v[i]))
        for j in range(2):
            t.zero(f"space {i}{j}", sp.cancel(up[i + 1, j + 1] + C**2 * v[i] * v[j] / lapse2 - P * (int(i == j) - C * v[i] * v[j])))


@check("FAL-2", "Two holes, each in the field of the other: the whole first order after Newton, in harmonic coordinates", sympy=" ".join(NES + n for n in ("nested", "at")))
def _(t):
    e, m1, m2, d = sp.symbols("epsilon m1 m2 d", positive=True)
    m = [m1, m2]
    X = [sp.Matrix(sp.symbols(f"e{k}x e{k}y")) for k in (1, 2)]
    V = [sp.Matrix(sp.symbols(f"v{k}x v{k}y")) for k in (1, 2)]
    A = [sp.Matrix(sp.symbols(f"a{k}x a{k}y")) for k in (1, 2)]
    R = sp.symbols("r1 r2", positive=True)
    # masses are of second order in v/c, accelerations too, and everything is kept up to the fourth
    cut = lambda x: sum(c * e**k for (k,), c in sp.Poly(sp.expand(x), e).terms() if k <= 4)
    z = sp.Symbol("z")
    small = lambda f, x: cut(sum(c * x**k for k, c in enumerate(reversed(sp.Poly(sp.series(f(z), z, 0, 5).removeO(), z).all_coeffs()))))  # f of something small
    drag = lambda q: (1 - (1 - q)**2 / (1 + q)**6) / 4
    dot = lambda p, q: cut(sum(a * b for a, b in zip(p, q)))
    psi, low, slow, shift, K = 1, 1, 1, [0, 0], [[1, 0], [0, 1]]
    for a in (0, 1):
        b = 1 - a
        ma, mb, va, vb = e**2 * m[a], e**2 * m[b], e * V[a], e * V[b]
        u = mb / (2 * d)
        over = small(lambda u: 1 / (1 + u), u)
        w = [cut(va[i] - 4 * small(drag, u) * vb[i]) for i in (0, 1)]
        own = [cut(w_ * small(lambda u: (1 + u)**3 / (1 - u), u)) for w_ in w]
        v2 = dot(own, own)
        g2 = small(lambda x: 1 / (1 - x), v2)
        # one over the distance, whose square is r² + γ² (V·e)²
        near = cut(small(lambda x: 1 / sp.sqrt(1 + x), cut(g2 * dot(own, X[a])**2 / R[a]**2)) / R[a])
        s = small(drag, cut(ma * over**2 * near / 2))
        C = cut(4 * g2 * s * small(lambda x: 1 / (1 + x), cut(4 * g2 * s * v2)))
        psi += cut(ma * over * near / 2)
        low -= cut(ma * (1 - u) * over**2 * near / 2)
        slow += cut(-C * v2 + s * e**2 * A[a].dot(X[a]))
        for i in (0, 1):
            shift[i] -= cut(C * w[i])
            for j in (0, 1):
                K[i][j] -= cut(C * own[i] * own[j])
    order = lambda x, n: sum(c * e**k for (k,), c in sp.Poly(sp.expand(x), e).terms() if k <= n)
    lapse2 = cut(cut(low**2) * cut(small(lambda x: (1 + x)**-2, psi - 1) * slow))
    space = cut(small(lambda x: (1 + x)**4, psi - 1))
    # Blanchet & Faye 2001, eq. (7.2), first order after Newton. ∂²r/∂t² = (v² − (n·v)²)/r − n·a for the distance r from a hole
    U = m1 / R[0] + m2 / R[1]
    g00 = -1 + 2 * e**2 * U - 2 * e**4 * U**2
    for a in (0, 1):
        nv = V[a].dot(X[a]) / R[a]
        g00 += e**4 * m[a] * (4 * V[a].dot(V[a]) / R[a] - nv**2 / R[a] - A[a].dot(X[a]) / R[a] - 2 * m[1 - a] / (d * R[a]))
    # and the inverse of K is 1 up to the third order
    t.zero("g_tt", sp.expand(-lapse2 + dot(shift, shift) - g00))
    for i in (0, 1):
        t.zero(f"g_t{'xy'[i]}", sp.expand(order(shift[i] * space, 3) + 4 * e**3 * sum(m[a] * V[a][i] / R[a] for a in (0, 1))))
        for j in (0, 1):
            t.zero(f"g_{'xy'[i]}{'xy'[j]}", sp.expand(order(space * K[i][j], 2) - (1 + 2 * e**2 * U) * sp.KroneckerDelta(i, j)))


def metric(m, d, om, phase, x):
    """The metric from its definition, in mpmath: each hole's own clock, ruler and drag, in the field of the other."""
    c, s = mp.cos(phase), mp.sin(phase)
    fade = 1 / (1 + (mp.mpf(5) / d)**4)
    drag = lambda q: (1 - (1 - q)**2 / (1 + q)**6) / 4
    at = [[-m[1] * d * c, -m[1] * d * s], [m[0] * d * c, m[0] * d * s]]
    v = [[-om * p[1], om * p[0]] for p in at]
    psi, low, slow, shift, K = mp.mpf(1), mp.mpf(1), mp.mpf(1), [0, 0], mp.eye(2)
    for a in (0, 1):
        b = 1 - a
        u = m[b] / (2 * d) * fade
        w = [v[a][i] - 4 * fade * drag(u) * v[b][i] for i in (0, 1)]
        own = [w_ * (1 + u)**3 / (1 - u) for w_ in w]
        v2 = own[0]**2 + own[1]**2
        g2 = 1 / (1 - v2)
        e = [x[0] - at[a][0], x[1] - at[a][1], x[2]]
        far = mp.sqrt(sum(i**2 for i in e) + g2 * (own[0] * e[0] + own[1] * e[1])**2)
        sd = drag(m[a] / (2 * (1 + u)**2 * far))
        C = 4 * g2 * sd / (1 + 4 * g2 * sd * v2)
        psi += m[a] / (1 + u) / (2 * far)
        low -= m[a] * (1 - u) / (1 + u)**2 / (2 * far)
        slow += -C * v2 - sd * om**2 * (at[a][0] * e[0] + at[a][1] * e[1])
        for i in (0, 1):
            shift[i] -= C * w[i]
            for j in (0, 1):
                K[i, j] -= C * own[i] * own[j]
    return (low / psi)**2 * slow, shift, K / psi**4, psi**4


@check("FAL-3", "The compiled space round two holes, and a body's motion in it by Hamilton's equations", code=" ".join([NES + n for n in ("nested", "at", "flow")] + [FAL + n for n in ("jacobi", "isotropic")]))
def _(t):
    rows, rows2 = [], []
    for _i in range(60):
        m1 = t.rng.uniform(0.5, 0.9)
        d = t.rng.uniform(4, 40)
        pair = [m1, 1 - m1, d, d**-1.5 * t.rng.uniform(0.7, 1.0), t.rng.uniform(0, 6.28)]
        far, phi = t.rng.uniform(1.5, 60), t.rng.uniform(0, 6.28)
        k = t.rng.choice([0, 1, 2])  # round one of them or round both
        at = [0, 0] if k == 2 else [x * (-pair[1] if k == 0 else pair[0]) * d for x in (float(mp.cos(pair[4])), float(mp.sin(pair[4])))]
        x, y = at[0] + far * float(mp.cos(phi)), at[1] + far * float(mp.sin(phi))
        rows.append(pair + [x, y, t.rng.uniform(-3, 3)])
        rows2.append(pair + [x, y, t.rng.uniform(-1, 1), t.rng.uniform(-1, 1), pair[3]])
    for row, got in zip(rows, kitf("falling.metric", rows)):
        m1, m2, d, om, phase, x, y, z = map(mp.mpf, row)
        lapse2, shift, up, p4 = metric([m1, m2], d, om, phase, [x, y, z])
        low = up**-1
        down = [low[i, 0] * shift[0] + low[i, 1] * shift[1] for i in (0, 1)]
        t.near("g_tt", got[0], down[0] * shift[0] + down[1] * shift[1] - lapse2, 1e-13, 1)
        t.near("g_zz", got[15], p4, 1e-13)
        for i in (0, 1):
            t.near("g_ti", got[i + 1], down[i], 1e-13, 1)
            for j in (0, 1):
                t.near("g_ij", got[4 * (i + 1) + j + 1], low[i, j], 1e-13, p4)
    used = 0
    for row, got in zip(rows2, kitf("falling.flow", rows2)):
        m1, m2, d, om, phase, x, y, px, py, _w = map(mp.mpf, row)

        def H(x, y, px, py):
            lapse2, shift, up, _p = metric([m1, m2], d, om, phase, [x, y, mp.mpf(0)])
            K = up[0, 0] * px**2 + 2 * up[0, 1] * px * py + up[1, 1] * py**2
            return mp.sqrt(lapse2) * mp.sqrt(1 + K) - shift[0] * px - shift[1] * py
        lonely = min(mp.hypot(x - f * d * mp.cos(phase), y - f * d * mp.sin(phase)) / m_ for f, m_ in ((-m2, m1), (m1, m2)))
        if lonely < 1:  # as good as at a horizon, where nobody asks
            continue
        used += 1
        q, h = [x, y, px, py], mp.mpf(10)**-12
        part = []
        for i in range(4):
            moved = [[q[j] + (s * h if j == i else 0) for j in range(4)] for s in (-2, -1, 1, 2)]
            f = [H(*p) for p in moved]
            part.append((f[0] - 8 * f[1] + 8 * f[2] - f[3]) / (12 * h))
        for name, a, b in (("dx", got[0], part[2]), ("dy", got[1], part[3]), ("dpx", got[2], -part[0]), ("dpy", got[3], -part[1]), ("energy", got[4], H(*q)),
                           ("Jacobi", got[5], H(*q) - om * (x * py - y * px))):
            t.near(name, a, b, 2e-12, max(1, abs(b)))
    t.true("enough places", used > 40)
    rows = [[m, m * t.rng.uniform(2.0001, 60)] for m in (1.0, 0.5, 0.2) for _ in range(20)]
    for (m, rho), (r,) in zip(rows, kitf("falling.isotropic", rows)):
        t.near("isotropic", r * (1 + mp.mpf(m) / (2 * mp.mpf(r)))**2, mp.mpf(rho), 1e-14)


@check("FAL-4", "A fluid of such bodies is the usual thin disc far from light's speed: its balance, its friction, and the ring of Lynden-Bell and Pringle", sympy=FLU + "step")
def _(t):
    x, y, r, h, M, nu, T, z = sp.symbols("x y r h M nu T z", positive=True)
    # what rubs: σ_ij = ∂_i p_j + ∂_j p_i − δ_ij ∂_k p_k. Nothing in a rigid turn, and r dω/dr across the radius where it shears
    w = sp.Function("omega")
    rad = sp.sqrt(x**2 + y**2)
    sigma = lambda p: sp.Matrix(2, 2, lambda i, j: sp.diff(p[j], (x, y)[i]) + sp.diff(p[i], (x, y)[j]) - (sp.diff(p[0], x) + sp.diff(p[1], y) if i == j else 0))
    for e in sigma([-3 * y, 3 * x]):
        t.zero("a rigid turn", e)
    s = sigma([-w(rad) * y, w(rad) * x]).subs(y, 0).doit()
    t.zero("σ_rφ", sp.simplify(s[0, 1].subs(x, r) - r * sp.Derivative(w(z), z).subs(z, r).doit()))
    # the balance of a disc: v²/r = M/r² + (1/D) d(D c²)/dr with c² = h² M/r
    D = sp.Function("D")(r)
    v2 = M / r * (1 + h**2 * (sp.diff(D, r) * r / D - 1))
    t.zero("how fast it goes", sp.simplify(-v2 / r + M / r**2 + sp.diff(D * h**2 * M / r, r) / D))
    # angular momentum then gives Pringle's equation with the drift v = −3/(D √r) ∂(ν D √r)/∂r
    l, om = sp.sqrt(r), r**sp.Rational(-3, 2)
    drift = sp.diff(nu * D * r**3 * sp.diff(om, r), r) / (r * D * sp.diff(l, r))
    t.zero("the drift", sp.simplify(drift + 3 / (D * sp.sqrt(r)) * sp.diff(nu * D * sp.sqrt(r), r)))
    # and their ring solves it, M = 1, its radius 1 and T = 12 ν t: ∂D/∂T = (1/4r) ∂/∂r (√r ∂(D √r)/∂r)
    for rr, TT in ((0.7, 0.05), (1.1, 0.03), (1.3, 0.2)):
        ring = lambda r, T: mp.besseli(mp.mpf(1) / 4, 2 * r / T) * mp.exp(-(1 + r**2) / T) / (mp.pi * T * mp.root(r, 4))
        left = mp.diff(lambda T: ring(mp.mpf(rr), T), TT)
        right = mp.diff(lambda r: mp.sqrt(r) * mp.diff(lambda q: ring(q, mp.mpf(TT)) * mp.sqrt(q), r), rr) / (4 * mp.mpf(rr))
        t.near("the ring", left, right, 1e-12)


@check("FAL-5", "What friction takes from the motion of a fluid is its heat, and a layer of it that gives that out is as bright as the heat", sympy=" ".join(FLU + n for n in ("heat", "ring_heat")))
def _(t):
    x, y, r, nu, m, D, q, T = sp.symbols("x y r nu m D q T", positive=True)
    X = (x, y)
    p = [sp.Function("p1")(x, y), sp.Function("p2")(x, y)]
    d = sp.diff(p[0], x) + sp.diff(p[1], y)
    s = sp.Matrix(2, 2, lambda i, j: sp.diff(p[j], X[i]) + sp.diff(p[i], X[j]) - (d if i == j else 0))
    # the work of the force ∂_i(ν D σ_ij) on the gas is what goes out at the edge, less the heat ½ ν D σ_ij σ_ij
    f = sp.Function("f")(x, y)  # ν D
    work = sum(p[j] * sp.diff(f * s[i, j], X[i]) for i in range(2) for j in range(2))
    edge = sum(sp.diff(f * s[i, j] * p[j], X[i]) for i in range(2) for j in range(2))
    square = sum(s[i, j] ** 2 for i in range(2) for j in range(2))
    t.zero("work and heat", sp.expand(edge - work - f * square / 2))
    t.zero("½ σ_ij σ_ij", sp.expand(square / 2 - s[0, 0] ** 2 - s[0, 1] ** 2))
    # round a lonely hole σ_rφ = r dω/dr
    om = sp.sqrt(m) * r ** sp.Rational(-3, 2)
    t.zero("9/4 ν ω²", sp.simplify(nu * (r * sp.diff(om, r)) ** 2 - sp.Rational(9, 4) * nu * om**2))
    # dI/dτ = S − I through the depth D with the source q/(1 − e^(−D))
    I = q / (1 - sp.exp(-D)) * (1 - sp.exp(-T))
    t.zero("light", sp.simplify(sp.diff(I, T) - (q / (1 - sp.exp(-D)) - I)))
    t.zero("as bright as the heat", sp.simplify(I.subs(T, D) - q))


@check("FAL-6", "The gas's light on its way: the shift, what it does to a black body's brightness, the clock that light is followed by, and how the gas lies over its height", sympy="grkit-methods/coalescence.rs:trace_sheet grkit-web/fluid.rs:watch")
def _(t):
    m, r, E, L, om = sp.symbols("m r E L omega", positive=True)
    th, v = sp.symbols("theta v", real=True)
    f = 2 * m / r
    # Kerr and Schild's form round one hole at rest, g = η + f l⊗l with l = (1, x/r), at x = (r, 0, 0), and gas on a circle there
    g = sp.diag(-1, 1, 1, 1) + f * sp.Matrix([1, 1, 0, 0]) * sp.Matrix([[1, 1, 0, 0]])
    w = sp.Matrix([1, 0, r * om, 0])
    clock = -(w.T * g * w)[0]
    t.zero("its clock, as `shift` has it", sp.simplify(clock - (1 - (r * om) ** 2 - f * (1 + 0) ** 2)))
    t.zero("on a circle 1 − 3m/r", sp.simplify(clock.subs(om, sp.sqrt(m / r**3)) - (1 - 3 * m / r)))
    # light of the energy E and the angular momentum L, as both are kept: p_t = −E, p_y = L/r. The gas has it at −p·u
    p = sp.Matrix([-E, sp.Symbol("p_r"), L / r, 0])
    seen = -(p.T * w)[0] / sp.sqrt(clock)
    usual = sp.sqrt(1 - 3 * m / r) / (1 - sp.sqrt(m / r**3) * L / E)
    t.zero("the usual shift of gas on a circle", sp.simplify((E / seen).subs(om, sp.sqrt(m / r**3)) - usual))
    # without gravity it is Doppler's: gas at the speed v, light that leaves at the angle θ to it
    flat = sp.Matrix([1, v * sp.cos(th), v * sp.sin(th), 0])
    q = sp.Matrix([-1, 1, 0, 0])
    nu = -(q.T * flat)[0] / sp.sqrt(-(flat.T * sp.diag(-1, 1, 1, 1) * flat)[0])
    t.zero("Doppler", sp.simplify(1 / nu - sp.sqrt(1 - v**2) / (1 - v * sp.cos(th))))
    # I_ν/ν³ is kept, so a black body of T is seen as one of gT, and g⁴ times as bright
    x, T, k = sp.symbols("x T g", positive=True)
    planck = lambda x, T: x**3 / (sp.exp(x / T) - 1)
    t.zero("a black body stays one", sp.simplify(k**3 * planck(x / k, T) - planck(x, k * T)))
    t.zero("and is g⁴ times as bright", sp.integrate(planck(x, 1), (x, 0, sp.oo)) * (k * T) ** 4 - k**4 * sp.integrate(planck(x, 1), (x, 0, sp.oo)) * T**4)
    # the clock of Kerr and Schild beside that of somebody far away, on which the fluid is worked out
    t.zero("dt + 2m dr/(r − 2m)", sp.simplify(sp.diff(2 * m * sp.log(r / (2 * m) - 1), r) - 2 * m / (r - 2 * m)))
    rate = f / (1 - f)
    t.zero("as the film has it", sp.simplify(rate - 2 * m / (r - 2 * m)))
    # a layer that ends at three heights without an edge, and holds all of the gas
    z = sp.Symbol("z", real=True)
    ends = sp.exp(-sp.Rational(9, 2))
    whole = sp.integrate(sp.exp(-(z**2) / 2) - ends, (z, -3, 3))
    t.zero("its column", sp.simplify(whole - (sp.sqrt(2 * sp.pi) * sp.erf(3 / sp.sqrt(2)) - 6 * ends)))
    t.near("as the labs have it", 2.4332069, mp.mpf(str(sp.N(whole, 30))), 3e-8)
