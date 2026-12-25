"""What an observer sees of a white hole and of a warp bubble: paths, shifts, and who can see what."""
import mpmath as mp
import sympy as sp

from cas import check, kitf

HO, OU, BU = (f"grkit-exotic/{f}.rs:" for f in ("hole", "outburst", "bubble"))
VO = "grkit-exotic/voyage.rs:"
r, b, u, w, Q, v = sp.symbols("r b u w Q v", positive=True)
A = 1 - 2 / r + Q**2 / r**2
Au = 1 - 2 * u + Q**2 * u**2


@check("EXO-1", "light round a charged hole, through its horizons", sympy=f"{HO}launch {HO}photon_radius {HO}b_edge {HO}start")
def path(t):
    # outgoing Eddington: −A du² − 2 du dr + r²dφ², from t = u + r*; H = ½ g^μν p_μ p_ν
    pu, pr, ph = sp.symbols("p_u p_r p_phi", real=True)
    g = sp.Matrix([[-A, -1, 0], [-1, 0, 0], [0, 0, r**2]])
    P = sp.Matrix([pu, pr, ph])
    H = sp.expand((P.T * g.inv() * P)[0] / 2)
    rd, fd, ud = H.diff(pr), H.diff(ph), H.diff(pu)
    E1 = {pu: -1, ph: b}                                        # unit Killing energy
    shell = sp.solve(H.subs(E1), pr)
    for s in shell:
        k = {**E1, pr: s}
        t.zero("ṙ² + A b²/r² = 1", rd.subs(k)**2 + A * b**2 / r**2 - 1)
        t.zero("φ̇ = b/r²", fd.subs(k) - b / r**2)
        # u̇ = (1 − ṙ)/A = (b²/r²)/(1 + ṙ), finite where A = 0
        t.zero("u̇ (1 + ṙ) = b²/r²", sp.simplify(ud.subs(k) * (1 + rd.subs(k)) - b**2 / r**2))
    # backwards with dσ = u²dλ and x = 1/r: x' = ṙ =: w, φ' = b; w' from the first integral
    F = 1 - b**2 * u**2 * Au
    t.zero("w' = −b²(x − 3x² + 2Q²x³)", F.diff(u) / 2 + b**2 * (u - 3 * u**2 + 2 * Q**2 * u**3))
    # the circular orbit and the edge of the disc
    rp = (3 + sp.sqrt(9 - 8 * Q**2)) / 2
    t.zero("photon sphere", sp.simplify((A / r**2).diff(r).subs(r, rp)))
    # the eye: tan ψ from its static frame, b = r sin ψ/√A, w = cos ψ
    psi = sp.Symbol("psi", real=True)
    t.zero("w = cos ψ at the eye", F.subs(b, r * sp.sin(psi) / sp.sqrt(A)).subs(u, 1 / r) - sp.cos(psi)**2)
    # Kerr–Schild's radial part: t = t' + r* − r gives p_r' = p_r + p_t(1/A − 1)
    f = 1 - A
    t.zero("reversed Kerr–Schild from Schwarzschild: g_rr", -A * (1 / A - 1)**2 + 1 / A - (1 + f))
    t.zero("and g_tr", -A * (1 / A - 1) + f)


@check("EXO-2", "the sweep without roots", sympy=f"{HO}quartic_integral {HO}sweep", code=f"{HO}sweep {HO}dust_shift")
def sweep(t):
    a = sp.symbols("a0:5")
    x, y, X, Y = sp.symbols("x y X Y")
    p = lambda s: a[0] * s**4 + 4 * a[1] * s**3 + 6 * a[2] * s**2 + 4 * a[3] * s + a[4]
    F = (a[0] * x**2 * y**2 + 2 * a[1] * x * y * (x + y) + a[2] * (x**2 + 4 * x * y + y**2) + 2 * a[3] * (x + y) + a[4])
    W = (F + X * Y) / (2 * (x - y)**2)
    # d℘/dz with dz = dx/√p(x), X² = p(x): (X d℘/dx)² must be 4℘³ − g₂℘ − g₃
    dW = sp.expand(sp.together((W.diff(x) * X + W.diff(X) * p(x).diff(x) / 2) * 2 * (x - y)**3))
    g2 = a[0] * a[4] - 4 * a[1] * a[3] + 3 * a[2]**2
    g3 = a[0] * a[2] * a[4] + 2 * a[1] * a[2] * a[3] - a[2]**3 - a[0] * a[3]**2 - a[1]**2 * a[4]
    lhs = sp.cancel(dW)**2 / (4 * (x - y)**6)
    e = sp.expand(sp.cancel((lhs - (4 * W**3 - g2 * W - g3)) * 4 * (x - y)**6))
    e = sp.rem(sp.rem(e, X**2 - p(x), X), Y**2 - p(y), Y)
    t.zero("℘ of a quartic's integral", sp.expand(e))
    q2 = Q**2
    c = [-b**2 * q2, b**2 / 2, -b**2 / 6, 0, 1]
    t.zero("the path's quartic", sum(k * n * u**(4 - i) for i, (k, n) in enumerate(zip(c, (1, 4, 6, 4, 1)))) - (1 - b**2 * u**2 * Au))
    # the compiled sweep against quadrature
    rng = t.rng
    for i in range(36):
        q = [0.0, 0.0, 0.5, 0.8, 0.99][i % 5]
        re, rs = rng.uniform(4, 40), [2.0, 0.7, 0.1][i % 3]
        a_ = 1 - 2 / mp.mpf(re) + mp.mpf(q)**2 / mp.mpf(re)**2
        rp = (3 + mp.sqrt(9 - 8 * mp.mpf(q)**2)) / 2
        bc = rp / mp.sqrt(1 - 2 / rp + mp.mpf(q)**2 / rp**2)
        edge = mp.asin(bc * mp.sqrt(a_) / re)
        psi = float(edge * rng.choice([rng.uniform(0.02, 0.98), rng.uniform(1.02, 2)]))
        d = (-float(mp.cos(psi)), float(mp.sin(psi)), 0.0)
        s, co = mp.mpf(d[1]) / mp.hypot(d[0], d[1]), -mp.mpf(d[0]) / mp.hypot(d[0], d[1])
        bb = re * s / mp.sqrt(a_)
        F = lambda x: 1 - bb**2 * x * x * (1 - 2 * x + mp.mpf(q)**2 * x * x)
        got = kitf("exotic.sweep", [[q, re, rs, *d]])[0]
        inn = bb < bc
        t.true(f"goes in or not, {i}", (got[0] == 1.0) == bool(inn))
        u0 = 1 / mp.mpf(re)
        if inn and q == 0:
            want = bb * mp.quad(lambda x: 1 / mp.sqrt(F(x)), mp.linspace(u0, 1 / mp.mpf(rs), 9))
            # dust of energy 1: p·u in Schwarzschild's own coordinates, away from r = 2
            if rs != 2.0:
                B = 1 - 2 / mp.mpf(rs)
                om = (1 - mp.sqrt(2 / mp.mpf(rs)) * mp.sqrt(F(1 / mp.mpf(rs)))) / B
                t.near(f"shift of the dust, {i}", got[2], 1 / (om * mp.sqrt(a_)), 1e-12)
        else:
            roots = [mp.re(z) for z in mp.polyroots([-bb**2 * mp.mpf(q)**2, 2 * bb**2, -bb**2, 0, 1] if q else [2 * bb**2, -bb**2, 0, 1], maxsteps=200, extraprec=200)
                     if abs(mp.im(z)) < 1e-25 and mp.re(z) > u0]
            ut = min(roots)
            # x = u_t − s², the end taken out
            leg = lambda lo: mp.quad(lambda s: 2 * s / mp.sqrt(F(ut - s * s)), mp.linspace(0, mp.sqrt(ut - lo), 9))
            want = bb * (leg(u0) + leg(mp.mpf(0)))
        near = float(abs(1 - bb / bc))
        t.near(f"sweep, {i}", got[1], want, 1e-13 / min(1.0, near))


@check("EXO-3", "the light of what comes out", sympy=f"{HO}dust_shift {OU}surface {OU}lit",
       code=f"{OU}surface {OU}first_light {OU}ray")
def light(t):
    A0 = 1 - 2 / r
    E, rd = sp.symbols("E rdot", positive=True)
    # ω/E = (E₀ − ṙw)/A for a radial mover in Schwarzschild; both rationalised forms
    ph = sp.Symbol("w", real=True)                                      # the photon's ṙ, w² = 1 − A b²/r²
    full = (E**2 - rd**2 * ph**2) / (A0 * (E + rd * ph))
    t.zero("rationalised", sp.simplify(full - (E - rd * ph) / A0))
    top = sp.expand((E**2 - (E**2 - A0) * (1 - A0 * b**2 / r**2)) / A0)
    t.zero("its numerator", sp.simplify(top - (1 + (E**2 - A0) * b**2 / r**2)))
    s = sp.sqrt(2 / r)
    W = sp.sqrt(1 - A0 * b**2 / r**2)
    om = (1 + s**2 * b**2 / r**2) / (1 + s * W)
    t.zero("middle, from the horizon: ω = 1/2", om.subs(b, 0).subs(r, 2) - sp.Rational(1, 2))
    t.zero("off the middle near the singularity: ω → b/r", sp.limit(om.subs(b, 3) * r, r, 0, "+") - 3)
    t.zero("in the middle there: ω → √(r/2)", sp.limit(om.subs(b, 0) / sp.sqrt(r / 2), r, 0, "+") - 1)
    # the ball's surface: u(η) has u̇ = 1/(E + ṙ) along the cycloid r = R(1 + cos η)/2
    eta, R = sp.symbols("eta R", positive=True)
    al = sp.sqrt(R / 2 - 1)
    rr = R * sp.cos(eta / 2)**2
    U = -4 * (sp.log(al * sp.cos(eta / 2) - sp.sin(eta / 2)) + rr / 4 - al / 2 * (eta + R / 4 * (eta + sp.sin(eta))))
    tau = sp.sqrt(R**3 / 8) * (eta + sp.sin(eta))
    e0 = sp.sqrt(1 - 2 / R)
    dr = rr.diff(eta) / tau.diff(eta)
    e = U.diff(eta) / tau.diff(eta) * (e0 + dr) - 1
    for R0, n0 in ((3, "0.4"), (10, "-1.3"), (10, "2.0"), (7, "-2.9")):
        t.zero(f"u̇ = 1/(E + ṙ) at R {R0}, η {n0}", sp.Integer(0) if abs(e.subs({R: R0, eta: sp.Rational(n0)}).evalf(50)) < 1e-45 else 1)
    # the compiled surface, first light and hits in the middle of the disc
    for R0 in (3.0, 10.0, 25.0):
        for n0 in (-3.0, -1.0, 0.0, 0.5):
            got = kitf("exotic.surface", [[R0, n0]])[0]
            want = mp.mpf(str(sp.N(U.subs({R: sp.Rational(R0), eta: sp.Rational(n0)}), 40)))
            t.near(f"u({n0}) at R {R0}", got[0], want, 3e-15, 1 + abs(want))
    Re, R0 = mp.mpf(30), mp.mpf(10)
    a0 = mp.sqrt(1 - 2 / Re)
    e0 = mp.sqrt(1 - 2 / R0)
    tstar = lambda q: q + 2 * mp.log(abs(q / 2 - 1))
    f = sp.lambdify((R, eta), U, "mpmath")
    t.near("first light", kitf("exotic.burst", [[30.0, 10.0, 0.0, -1.0, 0.0, 0.0]])[0][0], (f(R0, -mp.pi) - f(R0, mp.mpf(0))) * a0, 1e-13)
    for n0 in ("-2.8", "-2", "0.7", "1.9"):
        n0 = mp.mpf(n0)
        seen = (f(R0, n0) - f(R0, mp.mpf(0))) * a0
        q = R0 * mp.cos(n0 / 2)**2
        rdot = -mp.sign(n0) * mp.sqrt(2 / q - 2 / R0)
        got = kitf("exotic.burst", [[30.0, 10.0, float(seen), -1.0, 0.0, 0.0]])[0]
        t.near(f"g in the middle, η {n0}", got[2], (e0 + rdot) / a0, 1e-9)


@check("EXO-4", "light through a moving medium, by hand", sympy=f"{BU}drag {BU}energy {BU}sky {BU}far {BU}unseen", code=f"{BU}ray {BU}batch")
def medium(t):
    X = sp.symbols("X y z", real=True)
    P = sp.symbols("p1:4", real=True)
    B = [sp.Function(f"b{i}")(*X) for i in range(3)]
    size = sp.sqrt(sum(p**2 for p in P))
    # H = ½(−(p_t + β·p)² + p²) in the bubble's chart, w = β − v x̂; on the shell p_t = −|p| − w·p
    pt = sp.Symbol("p_t", real=True)
    wind = [B[0] - v, B[1], B[2]]
    wp = sum(a * c for a, c in zip(wind, P))
    H = (-(pt + wp)**2 + size**2) / 2
    on = {pt: -size - wp}
    td = -sp.expand(pt + wp).subs(on)
    t.zero("ṫ = |p|", sp.expand(H.diff(pt)).subs(on).doit() - td)
    for i in range(3):
        t.zero("dX/dt = n + w", sp.simplify(H.diff(P[i]).subs(on) / size - (P[i] / size + wind[i])))
        t.zero("dp/dt = −∇(β·p)", sp.simplify(-H.diff(X[i]).subs(on) / size + sum(P[j] * B[j].diff(X[i]) for j in range(3))))
    # the two gradients that the engines carry, with f = f(r), h = f'/2r, k = h'/r
    f = sp.Function("f")
    q = sp.Symbol("r", positive=True)
    R = sp.sqrt(sum(x**2 for x in X))
    F, h = f(R), (f(q).diff(q) / (2 * q)).subs(q, R).doit()
    k = ((f(q).diff(q) / (2 * q)).diff(q) / q).subs(q, R).doit()
    rho2, side = X[1]**2 + X[2]**2, X[1] * P[1] + X[2] * P[2]
    nat = [v * (F + h * rho2), -v * h * X[0] * X[1], -v * h * X[0] * X[2]]
    pot = sum(a * c for a, c in zip(nat, P))
    com = v * ((2 * h + k * rho2) * P[0] - k * X[0] * side)
    mine = [com * X[0] - v * h * side, com * X[1] + v * h * (2 * X[1] * P[0] - X[0] * P[1]),
            com * X[2] + v * h * (2 * X[2] * P[0] - X[0] * P[2])]
    trial = {f: sp.Lambda(q, sp.exp(-q**2) * (1 + q**3))}
    for i in range(3):
        t.zero("Alcubierre's gradient", sp.simplify((v * F * P[0]).diff(X[i]).doit() - 2 * v * h * P[0] * X[i]))
        for pt_ in ((0.3, -0.7, 1.1), (1.2, 0.4, -0.5)):
            at = {**dict(zip(X, map(sp.Rational, map(str, pt_)))), **dict(zip(P, (sp.Rational(1, 3), -2, sp.Rational(5, 7)))), v: sp.Rational(7, 5)}
            d = (pot.diff(X[i]) - mine[i]).subs(f, trial[f]).doit().subs(at).evalf(40)
            t.zero("Natário's gradient, at a point", 0 if abs(d) < 1e-35 else d)
    # shifts from E = |p|(1 + w·n), w = −v x̂ outside and 0 at the centre
    n, m = sp.symbols("n m", real=True)
    t.zero("passenger", (1 * (1 - v * n)) - (1 - v * n))
    cap = sp.integrate(sp.sin(q), (q, 0, sp.acos(1 / v))) / 2
    t.zero("unseen part of the sky", sp.simplify(cap - (1 - 1 / v) / 2))
    # the ship's light has E = ω₀ > 0, so far away n_x < 1/v; flat space has no such bound: the times at which a source on
    # x = vs sends light that reaches (0, D) at time T: two roots, with n_x on either side of 1/v
    D, T, s = sp.symbols("D T s", positive=True)
    root = sp.solve(sp.Eq((T - s)**2, (v * s)**2 + D**2), s)
    t.true("flat space: two images", len(root) == 2)
    dT = 1 + v * (v * s) / sp.sqrt((v * s)**2 + D**2)                    # dT/ds = 1 − v n_x
    val = {v: 2, D: 4, T: 6}
    sg = sorted(sp.sign(dT.subs(s, z).subs(val).evalf()) for z in root)
    t.true("they have dT/ds = 1 − v n_x of either sign", sg == [-1, 1])
    # compiled engines against extrapolated midpoint steps in 30 digits, wall 1 to 1.5
    mp.mp.dps = 30

    def prof(l, n):
        # the wall's polynomial, continued past its ends, so that no step sees a joint
        q = 3 - 2 * l
        return (q**4 * (35 - 84 * q + 70 * q**2 - 20 * q**3), -280 * (q * (1 - q))**3, 1680 * (q * (1 - q))**2 * (1 - 2 * q))[n]
    for flow in (0.0, 1.0):
        for vv, d in ((0.5, (0.6, 0.64, 0.48)), (2.0, (-0.6, 0.0, 0.8)), (2.0, (0.28, 0.96, 0.0))):
            got = kitf("exotic.passenger", [[flow, vv, *d]])[0]
            # straight to the wall, across it on a clock, and on to where the profile is zero
            d = [mp.mpf(c) for c in d]
            nn = mp.sqrt(sum(c * c for c in d))
            d = [c / nn for c in d]
            q, T = [*d, *(-c for c in d)], mp.mpf("0.02") / (1 + vv)
            gap = lambda T: mp.sqrt(sum(c * c for c in back(prof, q, vv, T, flow)[:3])) - mp.mpf(3) / 2
            while gap(T) < 0:
                q = back(prof, q, vv, T, flow)
            q = back(prof, q, vv, mp.findroot(gap, (0, T), solver="anderson", tol=1e-24), flow)
            o = mp.sqrt(sum(c * c for c in q[3:]))
            for e in range(2):
                for i in range(3):
                    t.near(f"passenger {flow} {vv} engine {e}", got[4 * e + i], -q[3 + i] / o, (1e-7, 1e-8)[e], 1)
                t.near(f"passenger's shift {flow} {vv} engine {e}", got[4 * e + 3], 1 / o, (1e-7, 1e-8)[e])


def back(prof, q, vv, T, flow):
    """One step of order 8 back in time: Gragg's midpoint rule, extrapolated."""

    def rhs(q):
        X, P = q[:3], q[3:]
        l = mp.sqrt(sum(c * c for c in X))
        o = mp.sqrt(sum(c * c for c in P))
        f0, f1, f2 = prof(l, 0), prof(l, 1), prof(l, 2)
        fu, fuu = f1 / (2 * l), (f2 - f1 / l) / (4 * l * l)
        if flow == 0.0:
            wi = [vv * (f0 - 1), 0, 0]
            gr = [2 * vv * fu * P[0] * c for c in X]
        else:
            t2, s = X[1]**2 + X[2]**2, X[1] * P[1] + X[2] * P[2]
            wi = [vv * (f0 - 1 + fu * t2), -vv * fu * X[0] * X[1], -vv * fu * X[0] * X[2]]
            a = P[0] * (fu + fuu * t2) - fuu * X[0] * s
            gr = [vv * (2 * X[0] * a - fu * s), vv * (2 * X[1] * a + 2 * X[1] * fu * P[0] - fu * X[0] * P[1]),
                  vv * (2 * X[2] * a + 2 * X[2] * fu * P[0] - fu * X[0] * P[2])]
        return [-(P[i] / o + wi[i]) for i in range(3)] + gr
    tab = []
    for j in range(1, 5):
        m = 2 * j
        h = T / m
        a, c = q, [x + h * y for x, y in zip(q, rhs(q))]
        for _ in range(m - 1):
            a, c = c, [x + 2 * h * y for x, y in zip(a, rhs(c))]
        row = [[(x + y + h * z) / 2 for x, y, z in zip(a, c, rhs(c))]]
        for k in range(1, j):
            row.append([x + (x - y) / ((mp.mpf(j) / (j - k))**2 - 1) for x, y in zip(row[k - 1], tab[-1][k - 1])])
        tab.append(row)
    return tab[-1][-1]


@check("EXO-5", "a trip from rest to rest", sympy=f"{VO}speed {VO}place {VO}stop", code=f"{VO}optics {VO}hamilton {VO}place {VO}speed")
def trip(t):
    T = sp.Symbol("t", real=True)
    X = sp.symbols("X y z", real=True)
    P = sp.symbols("p1:4", real=True)
    s, ramp = sp.symbols("s tau", positive=True)
    V = sp.Function("V")(T)
    # the inside: dx = dX + V dt, β = V x̂, whatever V(t): flat, and the ship's clock reads t
    dt, dX, dy, dz = sp.symbols("dt dX dy dz")
    t.zero("inside, ds² = −dt² + |dX|²", sp.expand(-dt**2 + (dX + V * dt - V * dt)**2 + dy**2 + dz**2 - (-dt**2 + dX**2 + dy**2 + dz**2)))
    # the ray equations hold with the speed of the moment: H = ½(−(p_t + w·p)² + p²), w = β(t, X) − V x̂
    B = [sp.Function(f"b{i}")(T, *X) for i in range(3)]
    size, pt = sp.sqrt(sum(p**2 for p in P)), sp.Symbol("p_t", real=True)
    wind = [B[0] - V, B[1], B[2]]
    wp = sum(a * c for a, c in zip(wind, P))
    H = (-(pt + wp)**2 + size**2) / 2
    on = {pt: -size - wp}
    for i in range(3):
        t.zero("dX/dt = n + w", sp.simplify(H.diff(P[i]).subs(on) / size - (P[i] / size + wind[i])))
        t.zero("dp/dt = −∇(β·p)", sp.simplify(-H.diff(X[i]).subs(on) / size + sum(P[j] * B[j].diff(X[i]) for j in range(3))))
    # the speed's law: from rest to v with no jump in it or its first two derivatives; the place is its integral
    up = 10 * s**3 - 15 * s**4 + 6 * s**5
    way = s**4 * (sp.Rational(5, 2) - s * (3 - s))
    t.zero("x_s′ = v", sp.expand(way.diff(s) - up))
    for k in range(3):
        t.zero("smooth at rest", up.diff(s, k).subs(s, 0))
        t.zero("smooth at the cruise", up.diff(s, k).subs(s, 1) - (1 if k == 0 else 0))
    L = sp.Symbol("L", positive=True)
    end = L / v + ramp
    t.zero("it covers L", sp.simplify(2 * v * ramp * way.subs(s, 1) + v * (end - 2 * ramp) - L))
    # seen from the origin in the cruise: an extra second at the ship is 1 + v at the eye
    t.zero("rate of the clock seen", 1 / (1 + v) - 1 / sp.diff(s + v * s, s))
    # the compiled engines on the axis against a plain Runge-Kutta in one dimension
    for vv, l, r, x, d, at in ((2.0, 20.0, 2.0, -5.0, 1.0, 15.0), (2.0, 20.0, 2.0, 25.0, -1.0, 15.0), (2.0, 20.0, 2.0, 25.0, -1.0, 14.6),
                               (0.8, 12.0, 3.0, -4.0, 1.0, 22.0), (3.0, 16.0, 1.0, 20.0, -1.0, 9.7)):
        got = kitf("exotic.trip", [[vv, l, r, x, d, at]])[0]
        left, g, stop = along(vv, l, r, x, d, at)
        t.near(f"stop {vv}", got[4], stop, 1e-14)
        for e, tol in enumerate((1e-7, 1e-7)):
            t.near(f"when the light left, {vv} from {x}, engine {e}", got[2 * e], left, tol, 1)
            t.near(f"its shift, {vv} from {x}, engine {e}", got[2 * e + 1], g, 10 * tol)


def along(v, L, ramp, x, d, t):
    """Light on the axis back from `x` at `t`, seen looking along `d`, to the hull of a ship of radius 0.4: when, and g."""
    end = L / v + ramp

    def speed(t):
        s = min(max(min(t, end - t) / ramp, 0.0), 1.0)
        return v * s**3 * (10 - s * (15 - 6 * s))

    def rate(t, y):
        # X from the ship, ln p; back in time, n = −d
        r = abs(y[0])
        q = min(max(3 - 2 * r, 0.0), 1.0)
        f, f1 = q**4 * (35 - q * (84 - q * (70 - 20 * q))), -280 * (q * (1 - q))**3
        w = speed(t)
        return (d + w * (1 - f), w * f1 * (1 if y[0] > 0 else -1)), w
    h = 2e-4
    # the ship's place, by the same rule
    n = round(max(end, t) / h) + 1
    k, xs, u = max(t, 0.0) / n, 0.0, 0.0
    for i in range(n):
        xs += k / 6 * (speed(u) + 4 * speed(u + k / 2) + speed(u + k))
        u += k
    y = [x - xs, 0.0]
    while True:
        a, _ = rate(t, y)
        b, _ = rate(t - h / 2, [y[0] + h / 2 * a[0], y[1] + h / 2 * a[1]])
        c, _ = rate(t - h / 2, [y[0] + h / 2 * b[0], y[1] + h / 2 * b[1]])
        e, _ = rate(t - h, [y[0] + h * c[0], y[1] + h * c[1]])
        z = [y[i] + h / 6 * (a[i] + 2 * (b[i] + c[i]) + e[i]) for i in (0, 1)]
        if abs(z[0]) <= 0.4:
            # the inside is flat, so the last piece is straight
            return t - (abs(y[0]) - 0.4), mp.exp(-y[1]), end
        y, t = z, t - h
