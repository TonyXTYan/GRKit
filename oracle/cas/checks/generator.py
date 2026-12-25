"""GEN: energy out of a spinning hole by a capsule that turns into two flashes of light (grkit-web, the lab "Black hole energy generator")."""
import mpmath as mp
import sympy as sp

from cas import check, kitf

r, a, L, M = sp.symbols("r a L M", positive=True)


def equator(a, r):
    """Kerr's metric on the equator, coordinates (t, r, φ), M = 1."""
    return sp.Matrix([[-(1 - 2 / r), 0, -2 * a / r], [0, r**2 / (r**2 - 2 * r + a**2), 0], [-2 * a / r, 0, r**2 + a**2 + 2 * a**2 / r]])


F = "grkit-web/generator.rs:"


@check("GEN-1", "the better flash is worth (1 + √(2/r))/2, whatever the spin and the way of the capsule",
       sympy=f"{F}flashes {F}split {F}momentum", code=f"{F}split {F}flashes")
def _(t):
    g = equator(a, r)
    up = g.inv()
    p = sp.Symbol("p", real=True)
    # rest far away: u_t = −1. The size of p_r follows from u·u = −1
    size = sp.solve(sp.Eq((sp.Matrix([-1, p, L]).T * up * sp.Matrix([-1, p, L]))[0], -1), p**2)[0]
    u = sp.Matrix([-1, p, L])
    # ∂_t with its part along u taken off
    xi = g[:, 0]
    q = xi - u
    square = sp.simplify((q.T * up * q)[0].subs(p**2, size))
    t.zero("(∂_t across u)² = 2/r", square - 2 / r)
    t.zero("across u", sp.simplify((q.T * up * u)[0].subs(p**2, size)))
    n = -q / sp.sqrt(2 / r)
    one, two = (u + n) / 2, (u - n) / 2
    for k in (one, two):
        t.zero("light", sp.simplify(sp.expand((k.T * up * k)[0]).subs(p**2, size)))
    t.zero("its energy", sp.simplify(-one[0] - (1 + sp.sqrt(2 / r)) / 2))
    t.zero("nothing lost", sum((one + two - u)[:]))
    t.zero("worth all of it at the edge of the ergosphere", (-one[0]).subs(r, 2) - 1)
    t.zero("(1 + √2)/2 at the most", (-one[0]).subs(r, 1) - (1 + sp.sqrt(2)) / 2)
    # the compiled code
    rows, want = [], []
    while len(rows) < 300:
        spin, way = t.rng.uniform(0, 0.998), t.rng.uniform(-4, 2)
        x = 1 + mp.sqrt(1 - spin**2) + 10 ** t.rng.uniform(-3, 1)
        x = float(x)
        if 2 * x * x - way * way * x + 2 * (way - spin)**2 < 1e-3:
            continue  # the capsule cannot be there
        rows.append([spin, way, x, float(t.rng.choice([0, 1]))])
        m = {a: mp.mpf(spin), r: mp.mpf(x), L: mp.mpf(way)}
        gf = -2 * m[a] / m[r]
        s = mp.sqrt(2 / m[r])
        want.append([(1 + s) / 2, (m[L] - (gf - m[L]) / s) / 2, (1 - s) / 2, (m[L] + (gf - m[L]) / s) / 2])
    for got, w in zip(kitf("generator.split", rows), want):
        for v, z in zip(got, w):
            t.near("energies and momenta of both", v, z, 1e-12, 1 + abs(z))


def cubic(a, e, l):
    return [e * e, 0, a * a * e * e - l * l, 2 * (l - a * e)**2]


@check("GEN-2", "light on the equator turns where a cubic has a root: who gets away", sympy=f"{F}escapes", code=f"{F}escapes")
def _(t):
    e, l, k = sp.symbols("e l k", real=True)
    g = equator(a, r)
    up = g.inv()
    null = (sp.Matrix([-e, k, l]).T * up * sp.Matrix([-e, k, l]))[0]
    ksq = sp.solve(null, k**2)[0]
    # dr/dλ = g^rr k_r
    out = sp.simplify((up[1, 1]**2 * ksq) * r**4 / r)
    t.zero("(r² ṙ)²/r", sp.expand(out - (e**2 * r**3 + (a**2 * e**2 - l**2) * r + 2 * (l - a * e)**2)))
    b = sp.Symbol("b", positive=True)
    c = e**2 * r**3 - b * r
    t.zero("its lowest point", sp.simplify(c.diff(r).subs(r, sp.sqrt(b / 3) / sp.Abs(e))))
    rows, want = [], []
    while len(rows) < 400:
        s, en, lz = t.rng.uniform(0, 0.998), t.rng.uniform(0.05, 1.2), t.rng.uniform(-6, 4)
        rp = 1 + mp.sqrt(1 - mp.mpf(s)**2)
        x = float(rp + 10 ** t.rng.uniform(-2.5, 1))
        f = mp.polyval(cubic(mp.mpf(s), mp.mpf(en), mp.mpf(lz)), x)
        if f <= 1e-6:
            continue
        way = t.rng.choice([-1, 1])
        roots = [mp.re(z) for z in mp.polyroots(cubic(mp.mpf(s), mp.mpf(en), mp.mpf(lz)), maxsteps=200, extraprec=200) if abs(mp.im(z)) < 1e-20]
        walls = [z for z in roots if z > rp]
        if any(abs(z - x) < 1e-6 for z in walls):
            continue
        # outwards it goes unless there is a wall further out; inwards it comes back only from a wall further in
        want.append(all(z < x for z in walls) if way > 0 else any(z < x for z in walls) and all(z < x for z in walls))
        rows.append([s, en, lz, float(way), x])
    for got, w, q in zip(kitf("generator.escapes", rows), want, rows):
        t.true(f"{q}", bool(got[0]) == w)
    t.true("both kinds", 40 < sum(want) < 360)


@check("GEN-3", "the brink, and the most that a hole can give back", sympy=f"{F}brink", code=f"{F}brink {F}best {F}dragged")
def _(t):
    g = equator(a, r)
    up = g.inv()
    p = sp.Symbol("p", real=True)
    size = sp.solve(sp.Eq((sp.Matrix([-1, p, L]).T * up * sp.Matrix([-1, p, L]))[0], -1), p**2)[0]
    way = sp.simplify(up[1, 1]**2 * size * r**4 / r)
    t.zero("(r² ṙ)²/r of a capsule", sp.expand(way - (2 * r**2 - L**2 * r + 2 * (L - a)**2)))
    s = sp.Symbol("s", positive=True)  # √(1 − a)
    on = {a: 1 - s**2, L: 2 * (1 + s), r: (1 + s)**2}
    t.zero("it stands still there", sp.expand(way.subs(on)))
    t.zero("and stays", sp.expand(sp.expand(2 * r**2 - L**2 * r + 2 * (L - a)**2).diff(r).subs(on)))
    spins = [0.0, 0.3, 0.6, 0.75, 0.9, 0.95, 0.99, 0.998]
    for x, (l, at, back, start) in zip(spins, kitf("generator.best", [[x] for x in spins])):
        x = mp.mpf(x)
        root = mp.sqrt(1 - x)
        t.near("brink", l, 2 * (1 + root), 1e-14)
        t.near("where", at, (1 + root)**2, 1e-14)

        # the flash that starts at y on the last way: its cubic has a double root
        def last(y):
            q = mp.sqrt(2 / y)
            lz = 2 * (1 + root)
            e1, l1 = (1 + q) / 2, (lz - (-2 * x / y - lz) / q) / 2
            c = cubic(x, e1, l1)
            return 4 * c[2]**3 + 27 * c[0] * c[3]**2  # the discriminant, but for a factor
        lo, hi = 2 * (1 + mp.cos(2 * mp.acos(-x) / 3)), (1 + root)**2 * (1 - mp.mpf(10)**-12)
        y = mp.findroot(last, (lo, hi), solver="anderson", tol=1e-30)
        t.near(f"from where, spin {x}", start, y, 1e-7)
        t.near(f"the best, spin {x}", back, (1 + mp.sqrt(2 / y)) / 2, 1e-7)
    rows = [[t.rng.uniform(0, 0.998), t.rng.uniform(2.1, 9)] for _ in range(60)]
    for (x, y), (got,) in zip(rows, kitf("generator.dragged", rows)):
        x, y = mp.mpf(x), mp.mpf(y)
        t.near("dragging", got, 2 * x / (y**3 + x * x * y + 2 * x * x), 1e-13, 1)


@check("GEN-4", "the horizon never shrinks, 1 − 1/√2 at the most comes out, and what a game without a fault gives",
       sympy=f"{F}irreducible {F}locked {F}after", code=f"{F}irreducible {F}locked {F}after {F}best")
def _(t):
    J, E, l = sp.symbols("J E l", real=True)
    m = sp.Symbol("m", positive=True)
    # M_irr² = (M² + √(M⁴ − J²))/2, and its change is a positive factor times E − Ω l
    d = sp.sqrt(m**4 - J**2)
    irr2 = (m**2 + d) / 2
    omega = J / (2 * m * (m**2 + d))
    t.zero("the first law", sp.simplify(irr2.diff(m) * E + irr2.diff(J) * l - (irr2.diff(m)) * (E - omega * l)))
    t.zero("the limit", (1 - sp.sqrt(irr2.subs(J, m**2)) / m) - (1 - 1 / sp.sqrt(2)))
    # all that falls in has E ≥ Ω l: at the horizon the cubic's root is (r₊² + a²)(E − Ω l), and it points inwards
    s = sp.Symbol("s", positive=True)
    rp, x = 1 + s, sp.sqrt(1 - s**2)
    t.zero("at the horizon", sp.simplify((E * (rp**2 + x**2) - x * l) - (rp**2 + x**2) * (E - x / (2 * rp) * l)))
    t.zero("r₊² + a² = 2r₊", sp.expand(rp**2 + x**2 - 2 * rp))
    # the game played without a fault, once by the kit and once here
    def irr(m, x):
        return m * mp.sqrt((1 + mp.sqrt(1 - x * x)) / 2)
    m, x, share = mp.mpf(1), mp.mpf("0.998"), mp.mpf("0.05")
    k, first, n = [1.0, 0.998], irr(m, x), 0
    before = first
    while True:
        l, _, back, y = kitf("generator.best", [[k[1]]])[0]
        if back <= 1:
            break
        q = mp.sqrt(2 / mp.mpf(y))
        e2, l2 = (1 - q) / 2, (l + (-2 * x / y - l) / q) / 2
        turn = x * m * m + share * l2 * m
        m += share * e2
        x = turn / m**2
        *k, locked = kitf("generator.after", [[*k, 0.05, float(e2), float(l2)]])[0]
        t.near("mass", k[0], m, 1e-12)
        t.near("spin", k[1], x, 1e-12)
        t.near("locked", locked, irr(m, x), 1e-12)
        t.true("the horizon grows", irr(m, x) > before)
        before, n = irr(m, x), n + 1
    t.near("drawn in all", 1 - k[0], mp.mpf("0.08464"), 1e-3)
    t.true("under the limit", 1 - m < 1 - first)
    t.note(f"{n} throws of 5% each draw {mp.nstr(100 * (1 - m), 4)}% of the mass; the limit from a spin of 0.998 is {mp.nstr(100 * (1 - first), 4)}%")
