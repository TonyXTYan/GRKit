#!/usr/bin/env python3
"""Hold GRKit's code against the definitions that the Lean theorems are about.

    python3 lean/bridge/compare.py            builds the probe, compares, under a minute
    python3 lean/bridge/compare.py balls      only the groups whose name starts so

Lean proves statements about the formulas in `model.py`, in exact arithmetic. This is the other half: that the code computes
those formulas, on random inputs: bit for bit for intervals, balls, bounds, conversions and tick decisions, to rounding for the
rest. It samples; it does not prove. It needs cargo and mpmath, no Lean. The probe is the one in `oracle/cas`, which holds more
of the same functions against numbers derived another way.
"""
import math
import random
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import mpmath as mp

import model as M
from model import cos, mpf, pi, sin, sqrt

mp.mp.dps = 30
PROBE = Path(__file__).resolve().parents[2] / "oracle" / "cas" / "probe"
rng = random.Random(20261223)
ROWS, GROUPS = [], {}


def group(f):
    GROUPS[f.__name__] = f
    return f


def ask(name, args, want, tol=1e-11):
    """One call. `want` is a list, or a function that makes a list of pairs (got, want) out of the answer's words. A number is
    compared relative to its own size, or to `size` where `want` is (value, size); anything else must be equal."""
    ROWS.append((name, " ".join(repr(float(a)) if isinstance(a, (float, mpf)) else str(a) for a in args), want, tol))


def u(lo, hi): return mpf(rng.uniform(lo, hi))
def lg(lo, hi): return mpf(10 ** rng.uniform(lo, hi))
def num(words): return [mpf(w) for w in words]


def unit():
    v = [rng.gauss(0, 1) for _ in range(3)]
    n = math.hypot(*v)
    return [mpf(x / n) for x in v]


def wild():
    """A float of any size, now and then a special one."""
    if rng.random() < .15:
        return rng.choice([0.0, -0.0, math.inf, -math.inf, 5e-324, -5e-324, 2.2250738585072014e-308, 1.7976931348623157e308])
    if rng.random() < .5:
        return rng.uniform(-4, 4)
    return rng.choice([-1, 1]) * M.of_bits(rng.randrange(M.INF))


def near_one():
    return rng.choice([-1, 1]) * 2.0 ** rng.choice([rng.randint(-9, 9), rng.randint(-200, 200)]) * rng.uniform(1, 2)


# ---- bit for bit

@group
def intervals(n):
    for _ in range(20 * n):
        x = wild()
        ask("steps", [x], lambda w, x=x: [(tuple(map(float, w)), (M.up(x), M.down(x)))])
        I, J = [M.new(*sorted((wild(), wild()))) for _ in range(2)]
        k = rng.randint(1, 5)
        want = [I, J, M.add(I, J), M.sub(I, J), M.mul(I, J), M.div(I, J), M.neg(I), M.isqrt(I), M.hull(I, J), M.powi(I, k), M.piIvl]
        ask("ivl", [*I, *J, k], lambda w, want=want: [(tuple(map(float, w[2 * i:2 * i + 2])), v) for i, v in enumerate(want)])


@group
def ticks(n):
    c = 299792458
    for _ in range(20 * n):
        f = 10 ** rng.randint(0, 9)
        lo = rng.choice([0.0, rng.uniform(0, 9), float(c * rng.randint(1, 10 ** 6)),       # the last: on a tick
                         10 ** rng.uniform(-9, 45), 5e-324])
        hi = lo
        for _ in range(rng.choice([0, 1, 3, 40])):
            hi = M.up(hi)
        start = rng.choice([0, 7, 2 ** 100])
        near = int(Fraction(lo) * f / c)
        now = min(max(start + near + rng.randint(-2, 2), 0), 2 ** 128 - 1) if rng.random() < .8 else rng.randrange(2 ** 128)
        ask("tick", [lo, hi, f, start, now], [M.arrival(2, c, f, (lo, hi), start, now)])


def mag_of(w): return int(w[0], 16), int(w[1])


def ball_of(w):
    return M.NAN if w[0] == "nan" else (w[0][0] == "-", int(w[0][1:], 16), int(w[1]), mag_of(w[2:4]), False)


@group
def balls(n):
    for _ in range(4 * n):
        for W in (4, 8, 16):
            P = 32 * W
            a = [near_one() for _ in range(4)]
            if rng.random() < .15:
                a[2:4] = a[0], rng.choice([a[1], M.up(a[1])])                 # equal, or cancelling
            if rng.random() < .05:
                a[rng.choice([0, 2])] = 0.0
            radius = lambda: rng.choice([0.0, 2.0 ** rng.randint(-600, 0) * rng.uniform(1, 2), 2.0 ** rng.randint(-60, 2)])
            if rng.random() < .3:
                a[1] = a[3] = 1.0                                              # no rounding yet
            k = rng.choice([rng.randint(-9, 9), rng.randint(-2 ** 53, 2 ** 53)])

            def check(w, P=P, k=k):
                b = [ball_of(w[4 * i:4 * i + 4]) for i in range(11)]
                m = [mag_of(w[44 + 2 * i:46 + 2 * i]) for i in range(4)]
                x, y = b[:2]
                want = [M.ballAdd(P, x, y), M.ballSub(P, x, y), M.ballMul(P, x, y), M.ballDiv(P, x, y), M.ballSqrt(P, x),
                        M.divNat(P, x, abs(k)), M.ballHull(P, x, y), M.ofInt(P, k, 0), M.widen(128, max(P - 256, 0), x)]
                yes = {None: "None", True: "Some(true)", False: "Some(false)"}[M.leInt(P, x, k)]
                return (list(zip(b[2:], want)) + list(zip(m, [M.magUp(P, x), M.magDown(P, x), M.lowerAbs(P, x), M.absUp(P, x)]))
                        + [(w[52:], [yes, str(M.isPos(P, x)).lower()])])
            ask("balls", [W, *a, radius(), radius(), float(k)], check)


@group
def bounds(n):
    def bound():
        return rng.choice([rng.randrange(2 ** 63, 2 ** 64), 2 ** 63, 2 ** 64 - 1]), rng.randint(-90, 90)
    for _ in range(20 * n):
        a, b, k = bound(), bound(), rng.randint(0, 9)
        if rng.random() < .1:
            b = a[0], a[1] + rng.randint(-1, 1)
        want = [M.addUp(a, b), M.subDown(a, b), M.magMul(True, a, b), M.magMul(False, a, b), M.divUp(a, b),
                M.magSqrt(False, a), M.magSqrt(True, a), M.powUp(a, k)]

        def check(w, a=a, b=b, want=want):
            x, top = float(w[17]), M.frac(a)
            order = "Greater" if M.gt(a, b) else "Less" if M.gt(b, a) else "Equal"
            return ([(mag_of(w[2 * i:2 * i + 2]), v) for i, v in enumerate(want)]
                    + [(w[16], order), (True, Fraction(x) >= top > Fraction(M.down(x)))])
        ask("mags", [*a, *b, k], check)


@group
def conversions(n):
    for _ in range(20 * n):
        m, e = rng.choice([-1, 1]) * rng.getrandbits(rng.randint(1, 126)), rng.randint(-1200, 60)
        if rng.random() < .3:                                                  # half way between two floats
            e = -1074 - rng.randint(1, 80)
            m = rng.choice([-1, 1]) * (2 * rng.getrandbits(rng.randint(1, 45)) + 1) << -1075 - e
        a, s = abs(m), -1074 - e
        if s >= 1 and a < 2 ** (52 + s):                                       # below the normal range: one rounding, `nearest`
            x = math.ldexp(M.nearest(a, s), -1074)
        else:
            x = float(Fraction(a) * Fraction(2) ** e)
        ask("dyadic", [m, e], lambda w, x=math.copysign(x, m) if m else 0.0: [(float(w[0]), x)])
        a, e = rng.randrange(2 ** 63, 2 ** 64), rng.randint(-1180, -1100)
        s = -1074 - e
        want = math.ldexp(M.stepsUp(a, s), -1074) if a < 2 ** (52 + s) else None
        if want is not None:
            ask("mag.f64", [a, e], lambda w, a=a, e=e, want=want: [(mag_of(w), (a, e)), (float(w[2]), want)])
        x, y, k = [rng.choice([-1, 1]) * 2.0 ** rng.randint(-140, 60) * rng.uniform(1, 2) for _ in range(2)] + [rng.randint(-99, 99)]
        X, Y = [M.fromPow2(128, int(Fraction(v) * 2 ** 1074), -1074) for v in (x, y)]
        ask("fixed", [x, y, k], [str(X), str(X + Y), str(X - Y), str(X * k), "any"])
        steps = [rng.uniform(-3e6, 3e6) for _ in range(4)]

        def check(w, steps=steps):
            cell, off, whole = int(w[0]), float(w[1]), int(w[2])
            return [(True, abs(off) <= 2 ** 19), (whole, cell * 2 ** 148 + M.fromPow2(128, int(Fraction(off) * 2 ** 1074), -1074)),
                    (mpf(whole) / 2 ** 128, (mp.fsum(map(mpf, steps)), 3e6))]
        ask("cells", steps, check, 1e-15)


# ---- to rounding

@group
def steps(n):
    for _ in range(2 * n):
        h, y = u(-.3, .3), [u(-1, 1) for _ in range(3)]
        f = lambda y: [y[1] * y[2], y[2] - y[0] * y[0], sin(y[0]) + y[1]]
        ask("dp", [h, *y], [(v, 1) for v in M.rungeKutta(M.dpA, M.dpB5, f, y, h)])
    for _ in range(n // 2):
        a, E, L, Q, r0 = u(.1, .95), u(.9, .99), u(2, 4), u(.5, 4), u(4, 12)

        def f(y, a=a, E=E, L=L, Q=Q):
            r, z, _, _, pr, pz = y
            P, D = E * (r * r + a * a) - a * L, r * r - 2 * r + a * a
            return [pr, pz, (r * r + a * a) * P / D - a * (a * E * (1 - z * z) - L), a * P / D - a * E + L / (1 - z * z),
                    M.stepRd(a, E, L, Q, r) / 2, M.stepZd(a, E, L, Q, z) / 2]
        y = [r0, mpf(0), mpf(0), mpf(0), mpf(0), sqrt(Q)]
        for _ in range(3):
            y = M.rungeKutta(M.rk4A, M.rk4b, f, y, mpf(1) / 512)
        size = r0 ** 4
        ask("rk4", [a, E, L, Q, r0, -9, 3], [*[(v, 1) for v in y], (y[4] ** 2 - M.stepR(a, E, L, Q, y[0]), size),
                                             (y[5] ** 2 - M.stepZ(a, E, L, Q, y[1]), size)])


@group
def elliptic(n):
    for _ in range(n // 3):
        x, y, z, p = [lg(-2, 2) for _ in range(4)]
        ask("ell.rf", [x, y, z], [M.RF(x, y, z)])
        ask("num.rf", [x, y, z], [M.RF(x, y, z)])
        ask("ell.rj", [x, y, z, p], [M.RJ(x, y, z, p)])
        ask("ell.rc1", [y], [M.RF(mpf(1), 1 + y, 1 + y)])
        B = u(-9, 9)
        ask("ell.rfc", [x, 0.0, y, B, y, -B],
            [(mp.quad(lambda t: t / (sqrt(t * t + x) * sqrt((t * t + y) ** 2 + B * B)), [0, 1, mp.inf]), 1), (0, 1)])
        m, phi = mpf(float(u(0, .99))), u(.1, 1.5)
        mc = mpf(float(1 - m))
        K, F = M.J(1, sqrt(1 - m), pi / 2), M.J(1, sqrt(1 - m), phi)
        ask("num.k", [m], [K])
        ask("num.f", [phi, m], [F])
        q, v = mp.exp(-pi * M.J(1, sqrt(m), pi / 2) / K), u(-7, 7)
        s = M.thetaS(q, pi * v / (2 * K))
        if m == 1 - mc:
            ask("ell.jac", [m, mc, v, phi, .5, .5],
                lambda w, K=K, F=F, s=s, m=m: list(zip(num(w), [K, (s, 1)])) + [
                    (mpf(w[2]) ** 2, (1 - s * s, 1)), (mpf(w[3]) ** 2, 1 - m * s * s), (mpf(w[4]), F)])
        ell = [m, v, .25]                                                      # the same with certified balls: K, the nome and sn
        inside = lambda b, x: abs(x - (-1) ** b[0] * mpf(b[1]) * mpf(2) ** b[2]) <= mpf(b[3][0]) * mpf(2) ** b[3][1] + mpf(10) ** -25
        ask("ball", [4, "ell", *ell], lambda w, K=K, s=s: [(True, inside(ball_of(w), K)), (True, inside(ball_of(w[8:]), s))])
        ask("ball", [4, "ellq", m], lambda w, q=q: [(True, inside(ball_of(w[8:]), q))])


@group
def rays(n):
    """Schwarzschild: sweep and time along both kinds of ray, the closed form of the periapsis, and where a launch ends."""
    for _ in range(n // 2):
        m = lg(-1, 1)
        bc = 3 * sqrt(mpf(3)) * m
        r, s = m * u(2.2, 60), u(0, 1)
        k = sqrt(1 - 2 * m / r)
        rho = (r - m + sqrt(r * (r - 2 * m))) / 2
        h = m / (2 * rho)
        ask("static", [m, r, s], [bc, k, r * s / k, rho, r, (1 + h) ** 3 / (1 - h)])
        b = mpf(float(bc * (1 + lg(-3, 1))))
        rp = M.periapsis(m, b)
        R = mpf(float(rp * (1 + lg(-1, 1.5))))
        sw = M.sweepTurning(m, rp, R)
        ask("leg", [m, b, R], [rp, (rp - 3 * m, 3 * m), sw, sw, M.legTime(m, rp, R), (2 * M.sweepTurning(m, rp, mp.inf) - pi, 1)], 1e-10)
        near, far = [mpf(float(m * v)) for v in sorted((u(3.2, 30), u(3.2, 30)))]
        b = mpf(float(sqrt(M.edgeSq(m, near)) * u(0, .97)))
        ask("schw", [m, b, near, far], ["any", M.sweepDirect(m, near, far, b), M.timeDirect(m, near, far, b), "any", "any"])
        near = mpf(float(m * (2 + lg(-3, 6))))                                 # short legs: `captured_leg`, on either side of 3m,
        b, end = mpf(float(bc * u(.001, .999))), mpf(float(near * (1 + lg(-12, -2))))
        ask("schw", [m, b, near, end], ["any", M.sweepDirect(m, near, end, b), "any", "any", "any"])
        near = mpf(float(m * u(3.2, 30)))
        b = mpf(float(bc + (sqrt(M.edgeSq(m, near)) - bc) * u(.02, .97)))
        end = mpf(float(near * (1 + lg(-12, -2))))                             # and `sweep_leg`
        ask("schw", [m, b, near, end], ["any", M.sweepDirect(m, near, end, b), "any", "any", "any"])
        r, out, s = mpf(float(m * u(2.05, 8))), rng.random() < .5, u(0, 1)
        b = r * s / sqrt(1 - 2 * m / r)
        if abs(b / bc - 1) > .01:
            free = out and (r > 3 * m or b < bc) or (not out and r > 3 * m and b > bc)     # Ray.escapes_*, Ray.absorbed_*
            sweep = mp.quad(lambda x: b / sqrt(1 - b ** 2 * x * x * (1 - 2 * m * x)), [0, 1 / r]) if free and out else "any"
            ask("launch", [m, r, s, sqrt(1 - s * s) * (1 if out else -1)], [int(free), sweep], 1e-9)


def solve(f, lo, hi):
    """The zero of a monotone f in [lo, hi], which is narrow: by secants."""
    a, b = lo, hi
    fa, fb = f(a), f(b)
    for _ in range(6):
        if fa == fb:
            break
        a, fa, b = b, fb, b - fb * (b - a) / (fb - fa)
        fb = f(b)
    return b


@group
def certified(n):
    """The enclosures of one ray against the one ray there is, found at 30 digits."""
    for i in range(n // 5):
        m, order = lg(-1, 1), i % 4
        re, ro, dphi = m * u(5, 40), m * u(5, 40), u(.05, 3)
        near, far = min(re, ro), max(re, ro)
        target = 2 * pi * ((order + 1) // 2) + (dphi if order % 2 == 0 else -dphi)

        def check(w, m=m, near=near, far=far, target=target):
            if w == ["none"]:
                return []
            b, sweep, time, turn = [[mpf(x) for x in w[2 * i:2 * i + 2]] for i in range(4)]
            inside = lambda i, x: (True, bool(i[0] <= x <= i[1]))
            if turn[1] > 0:
                miss = lambda rp: M.turningTotal(m, near, far, rp) - target
                rp = solve(miss, turn[0], turn[1] if turn[1] > turn[0] else M.up(float(turn[0])))
                return [inside(turn, rp), inside(b, sqrt(M.edgeSq(m, rp))), inside(sweep, target),
                        inside(time, M.legTime(m, rp, near) + M.legTime(m, rp, far))]
            t = solve(lambda b: M.sweepDirect(m, near, far, b) - target, b[0], b[1] if b[1] > b[0] else M.up(float(b[0])))
            return [inside(b, t), inside(sweep, target), inside(time, M.timeDirect(m, near, far, t))]
        ask("certified", [m, re, ro, dphi, order, 1e-10], check)


@group
def holes(n):
    for _ in range(3 * n):
        m, a, Q = mpf(1), u(-.7, .7), u(-.6, .6)
        E, L, C, mu2, th = u(.8, 1.2), u(-5, 5), u(0, 9), rng.choice([0.0, 1.0]), u(.3, 2.8)
        r, pr, pth = u(2.5, 20), u(-1, 1), u(-2, 2)
        s, c, D, w = sin(th), cos(th), M.Del(m, a, Q, r), 2 * m * r - Q * Q
        P, k = E * (r * r + a * a) - a * L, (L - a * E) ** 2 + C
        R = P ** 2 - D * (mu2 * r * r + k)
        Rd = 4 * E * r * P - (2 * r - 2 * m) * (mu2 * r * r + k) - D * 2 * mu2 * r
        Td = 2 * c * s * a * a * (mu2 - E * E) + 2 * L * L * c / s ** 3
        root, S = sqrt(m * m - a * a - Q * Q), M.Sig(a, r, c)
        # μ² out of the state itself, then Carter's constant (`potentials`)
        mu = -((D * pr ** 2 - (E * (r * r + a * a) - a * L) ** 2 / D) + (pth ** 2 + (a * E * s - L / s) ** 2)) / S
        xi = (r * r + a * a - 4 * r * D / (2 * r - 2 * m)) / a
        eta = 16 * r * r * D / (2 * r - 2 * m) ** 2 - (xi - a) ** 2
        big = r ** 4
        ask("kn", [m, a, Q, E, L, C, mu2, r, th, pr, pth],
            [D, m + root, (m - root, 1), m + sqrt(m * m - Q * Q - a * a * c * c), (r * r - 3 * m * r + 2 * Q * Q + 2 * a * sqrt(m * r - Q * Q), r * r),
             (R, big), (C - c * c * (a * a * (mu2 - E * E) + L * L / (s * s)), 100),
             (pth ** 2 + c * c * (a * a * (mu - E * E) + L * L / (s * s)), big),
             ((r * r + a * a) * P / D - a * (a * E * s * s - L), big), pr, pth, (a * P / D - (a * E - L / (s * s)), 100), (Rd / 2, big),
             (Td / 2, 1000), (xi, abs(xi) + r * r / abs(a)), (eta, (r * r / abs(a)) ** 2)])
        ask("kerr", [m, a, r + 7], lambda w, a=a, r=r + 7: kerr_closed(num(w), a, r))
        ph, v = u(-3, 3), [u(-1, 1) for _ in range(4)]
        J = M.jacobian(a, w, r, s, c, sin(ph), cos(ph), *v[1:])
        length = M.boyerLindquist(a, w, r, s, c, v)
        ask("chart", [m, a, Q, u(-9, 9), r, th, ph, *v], ["any", *[(j, r) for j in J], (length, r * r), (length, r * r), r])
        eye = [int(i == j) * (-1 if i == 0 else 1) for i in range(4) for j in range(i, 4)]
        ask("tetrad", [m, a, Q, *[r * t for t in unit()]], [(e, 1) for e in eye])
        al, om, vp = M.station(m, a, r + 3, s, c)
        Om, lam = om + u(-.9, .9) * al / vp, u(-3, 3)
        ut, X = 1 / sqrt(al ** 2 - vp ** 2 * (Om - om) ** 2), (r + 3) ** mpf("1.5")
        ask("observers", [a, r + 3, th, Om, lam],
            [1 - 2 * (r + 3) / M.Sig(a, r + 3, c), 1 / al, (om, 1), (X + a) / sqrt(X * (X - 3 * sqrt(r + 3) + 2 * a)), 1 / (X + a), ut,
             (vp * (Om - om) / al, 1), (ut * (1 - Om * lam), 1)])
        ask("station", [a, r, th], [al2 for al2 in M.station(m, a, r, s, c)] + [S])
        e, q, l = lg(-1, 1), u(.05, .99), u(.001, .1)
        t = sqrt(1 - q * q)
        q *= e
        r = e * u(3, 20)
        ask("charged", [e, q, r], [e + e * t, e - e * t, (3 * e + sqrt(9 * e * e - 8 * q * q)) / 2,
                                   (e * r ** 3 - 6 * e * e * r * r + 9 * e * q * q * r - 4 * q ** 4, e * r ** 3)])
        l /= e * e
        zero = lambda x, l=l, e=e: (l * x ** 3 - 3 * x + 6 * e) / e
        ask("kottler", [e, l, r], lambda w, zero=zero, e=e, l=l, r=r: [
            (zero(mpf(w[0])), (0, 1)), (zero(mpf(w[1])), (0, mpf(w[1]) / e)), (mpf(w[2]), 3 * e), (mpf(w[3]) ** 3, 3 * e / l),
            (mpf(w[4]), (e * (r - 6 * e) + 5 * l * e * r ** 3 - 4 * l * r ** 4 / 3, l * r ** 4 + e * r))])


def kerr_closed(w, a, r):
    """`photon_orbit`, `isco_signed` and the energy (`isco_condition`'s E²) of the orbits in `+φ`, then with −a. Either sign of a."""
    out = []
    for (light, last, E), a in ((w[:3], a), (w[3:], -a)):
        x, y, z = sqrt(light), sqrt(last), sqrt(r)
        out += [(x ** 3 - 3 * x + 2 * a, (0, 9)), (y ** 4 - 6 * y ** 2 + 8 * a * y - 3 * a * a, (0, 40)),
                (E, (z ** 3 - 2 * z + a) / sqrt(z ** 3 * (z ** 3 - 3 * z + 2 * a)))]
    return out


@group
def images(n):
    """One pixel's ray in Kerr: constants, quartic and roots, and for a ray that leaves outwards the radius and height on it."""
    for _ in range(2 * n):
        a, r, th, d = u(-.95, .95), u(5, 40), u(.3, 2.8), unit()
        s, c = sin(th), cos(th)
        al, om, vp = M.station(1, a, r, s, c)
        E = al - om * vp * d[2]                                                # `launch_constants`
        lam, qt = -vp * d[2] / E, -sqrt(M.Sig(a, r, c)) * d[1] / E
        eta = qt ** 2 + c * c * (lam ** 2 / s ** 2 - a * a)
        ask("trace", [a, r, th, *d], ["any", (lam, 1), (eta, 1 + r * r)] + ["any"] * 8)
        A, B, C = M.quartic(a, lam, eta)

        def factors(w, A=A, B=B, C=C):                                         # `ferrari`: the four roots make the quartic up
            z = [mp.mpc(*w[i:i + 2]) for i in (1, 3, 5, 7)]
            size = max(abs(x) for x in z)
            pair = [z[i] * z[j] for i in range(4) for j in range(i)]
            three = [z[0] * z[1] * z[2], z[0] * z[1] * z[3], z[0] * z[2] * z[3], z[1] * z[2] * z[3]]
            return [(sum(z).real, (0, size)), (sum(pair).real, (A, size ** 2)), (-sum(three).real, (B, size ** 3)),
                    ((z[0] * z[1] * z[2] * z[3]).real, (C, size ** 4))]
        ask("roots", [A, B, C], factors)
        if d[0] <= .1 or eta <= 0:
            continue
        rate = lambda x, A=A, B=B, C=C: 1 / sqrt(1 + A * x * x + B * x ** 3 + C * x ** 4)     # dτ = dr/√R in x = 1/r
        S = sqrt((eta + lam ** 2 - a * a) ** 2 + 4 * a * a * eta)              # `polar_potential`, `polar_cn`
        plus, minus = [(-(eta + lam ** 2 - a * a) + t * S) / (2 * a * a) for t in (1, -1)]
        k, m = abs(a) * sqrt(plus - minus), plus / (plus - minus)
        start = mp.ellipf(mp.acos(c / sqrt(plus)), m)

        def along(w, r=r, rate=rate, plus=plus, k=k, m=m, start=start, way=1 if d[1] >= 0 else -1):
            total, (t, at, h) = mpf(w[0]), num(w[-3:])
            out = [(total, mp.quad(rate, [0, 1 / r])), (t, mp.quad(rate, [1 / at, 1 / r])),
                   (h, (sqrt(plus) * mp.ellipfun("cn", start + way * k * t, m), 1))]
            return out + [(mpf(w[i + 2]), (0, 1)) for i in range(2, len(w) - 3, 3)]     # `crossing`: cos θ = 0 there
        ask("disc", [a, r, th, *d], along, 1e-10)


@group
def kerr_panels(_):
    """Compare the compiled table exactly, then integrate monomials and Kerr rays independently."""
    proof = (Path(__file__).resolve().parents[1] / "GRKitChecks/KerrPanels.lean").read_text()
    def coefficients(name):
        data = proof.split("def " + name + " (i : Fin 8) : ℚ :=", 1)[1]
        m = re.match(r"\s*\(!\[([\d,\s]+)\] i : ℚ\) / 2\^(\d+)", data)
        assert m, name
        values = [Fraction(int(x), 2**int(m[2])) for x in m[1].split(",")]
        assert len(values) == 8
        return values
    pairs = zip(coefficients("node"), coefficients("weight"))
    table = [entry for x, w in pairs for entry in (-x, w, x, w)]
    ask("gauss_table", [], lambda words: list(zip(map(lambda x: Fraction(float(x)), words), table, strict=True)))
    for j in range(32):
        ask("gauss", [j, -1, 1], [((1-(-1)**(j+1))/mpf(j+1), 1)], 2e-15)

    # The first power outside the rule's range. On [-h,h] its error
    # scales as h^33. Use the stored dyadic table to separate the
    # truncation error from arithmetic in the Rust evaluation.
    x, w = coefficients("node"), coefficients("weight")
    q32 = 2*sum(b*a**32 for a, b in zip(x, w))
    defect = Fraction(2, 33)-q32
    assert Fraction(720, 10**12) < defect < Fraction(721, 10**12)
    for k in range(5):
        h = mpf(2)**-k
        value = mpf(q32.numerator)/q32.denominator * h**33
        ask("gauss", [32, -h, h], [(value, h**33)], 2e-15)

    # Use the returned constants of motion to isolate the radial
    # integral. The launch constants have their own test in images().
    for a in [-.8, .2, .95, .998]:
        for r, d in [(5, (.8, .48, -.36)), (20, (.6, 0, .8)), (20, (-.6, .48, .64))]:
            def check(w, a=a, r=r, inward=d[0]<0):
                with mp.workdps(70):
                    assert float(w[0]) == 1 and 0 < float(w[6]) <= 6448 and float(w[6]) % 16 == 0
                    lam, eta = [mpf(float(t)) for t in w[1:3]]
                    phi = M.radial_phi(mpf(a), mpf(r), lam, eta, inward)
                    return [(mpf(float(t)), (phi, 1+abs(phi))) for t in w[4:6]]
            ask("edge", [a, r, 1.1, *d], check, 2e-11)


@group
def tables(n):
    for _ in range(n // 2):
        k = rng.randint(4, 9)
        x = [mpf(float(v)) for v in sorted(u(0, 9) for _ in range(k))]
        if min(b - a for a, b in zip(x, x[1:])) < .05:
            continue
        y, t = [u(-2, 2) for _ in x], mpf(float(u(x[0], x[-1])))
        i = max(j for j in range(k - 1) if x[j] <= t)

        def check(w, x=x, y=y, t=t, i=i, k=k):
            v, d, at, *m = num(w)
            of = lambda j, g, t: g(x[j], x[j + 1] - x[j], y[j], y[j + 1], m[j], m[j + 1], t)
            size = max(map(abs, m)) + 1
            return ([(v, (of(i, M.piece, t), size)), (d, (of(i, M.slope, t), size)), (int(at), i), (m[0], (0, 1)), (m[-1], (0, 1))]
                    + [(of(j, M.slope, x[j + 1]), (of(j + 1, M.slope, x[j + 1]), size)) for j in range(k - 2)])   # C²
        ask("spline", [k, *x, *y, t], check)
        a = u(-.9, .95)
        rest = lambda x, a=a: x ** 4 - 6 * x ** 2 + 8 * a * x - 3 * a * a
        x0 = mp.findroot(rest, (sqrt(mpf(4)) if a > .5 else 2.4, 3.2), solver="anderson") if abs(rest(mpf(2))) > 1e-9 else mpf(2)
        r = u(1.1, 9) * x0 ** 2
        ask("page_thorne", [a, r], [M.flux(a, x0, sqrt(r)), x0 ** 2], 1e-9)
        z = u(-9, 9), u(.1, 9)
        size = mp.hypot(*z)
        ask("gauss", [*z, 0.0, 1.0], lambda w, z=z, size=size: [                # `reach`: the ellipse through the pole
            (mp.hypot(*z) + mp.hypot(z[0] - mpf(w[1]), z[1]), (mpf(1.6) * mpf(w[1]), size))])


@group
def patch(n):
    for _ in range(n):
        m = lg(-2, 0)
        b = 2 * m + lg(-1, 1)
        lo, hi = [mpf(float((b - 2 * m) * v)) for v in sorted((u(1.01, 9), u(1.01, 9)))]
        S = lambda rho: M.patchSweep(m, b, 1 / rho)
        ask("patch", [m, b, lo, hi], [S(lo), S(lo), (S(hi) - S(lo), 1), (M.patchTime(m, b, hi) - M.patchTime(m, b, lo), hi),
                                      2 * M.patchSweep(m, b, 0) - pi, "any"], 1e-10)
        b = m * u(.1, 1.9)
        f = lambda rho: (rho + 2 * m) ** 2 / (rho * sqrt((rho + 2 * m) ** 2 - b * b))
        ask("patch", [m, b, lo, hi], ["any", "any", (M.patchBetween(m, b, 1 / hi, 1 / lo), 1), mp.quad(f, [lo, (lo * hi) ** .5, hi]),
                                      "any", "any"], 1e-10)


@group
def search(n):
    """`grkit_num::root`: the answer is no further from the root than the width at which it says it stops."""
    for _ in range(4 * n):
        p = lg(-3, 3)
        for k, x in ((0, mp.cbrt(p)), (1, mp.log(p)), (2, mp.exp(p) if p < 9 else None), (3, p), (5, 1 / p), (8, p)):
            if x is not None:
                lo, hi = (x * lg(-2, -.01), x * lg(.01, 2)) if k in (2, 5) else (x - lg(-3, 2), x + lg(-3, 2))
                ask("num.root", [k, p, lo, hi], lambda w, x=x, k=k: [(mpf(w[0]), (x, abs(x) + 1)), (True, float(w[1]) <= 200)], 1e-14)


@group
def tensors(n):
    """`metric.rs` and `circular.rs`, against metrics written as matrices, inverted and differentiated by mpmath."""
    for i in range(n // 2):
        m, a, q = mpf(1), u(-.7, .7), u(-.6, .6)
        if i % 2:
            name, g, x = "kn", M.knMetric, [u(-9, 9), u(2.5, 15), u(.3, 2.8), u(-3, 3)]
        else:
            name, g, x = "ks", M.ksMetric, [u(-9, 9), *[u(2, 12) * t for t in unit()]]
            if abs(x[3]) < .1:
                continue
        at = lambda y, g=g, a=a, q=q: g(mpf(1), a, q, y)
        G, dG = at(x), M.slopes(at, x)
        Gi, p, v = G ** -1, mp.matrix([u(-3, 3) for _ in range(4)]), mp.matrix([u(-2, 2) for _ in range(4)])
        up = Gi * p
        rest = 1 + sum(Gi[j, k] * p[j] * p[k] for j in (1, 2, 3) for k in (1, 2, 3))
        half = sum(Gi[0, j] * p[j] for j in (1, 2, 3))
        pt = (-half + sqrt(half ** 2 - Gi[0, 0] * rest)) / Gi[0, 0]
        ends = sorted([pt, (-half - sqrt(half ** 2 - Gi[0, 0] * rest)) / Gi[0, 0]])
        force = [sum(d[j, k] * up[j] * up[k] for j in range(4) for k in range(4)) / 2 for d in dG]
        big = max(abs(e) for e in up) ** 2 * max(abs(G[j, k]) for j in range(4) for k in range(4)) + 1
        geo = [*[(e, big) for e in up], *[(e, big) for e in force]]
        ask("tensor", [name, m, a, q, *x, *p, *v],
            [mp.det(G), ((p.T * up)[0], big), *[(Gi[j, k], 1) for j in range(4) for k in range(4)],
             *[(d[j, k], (1, 300)[j == 3 and k == 3]) for d in dG for j in range(4) for k in range(4)], *[(e, big) for e in up],
             *[(e, 1000) for e in G * v], (ends[0], big), *p[1:], *geo, *geo])
    for _ in range(n):
        m, a, q, r, on = mpf(1), u(-.7, .7), u(-.6, .6), u(6.5, 40), rng.random() < .5
        at = lambda r, a=a, q=q: M.knMetric(mpf(1), a, q, [0, r, pi / 2, 0])

        def orbit(r, at=at, on=on):
            h = mpf(10) ** -5
            g, dg = at(r), (8 * (at(r + h) - at(r - h)) - (at(r + 2 * h) - at(r - 2 * h))) / (12 * h)
            w = M.ringRate(g, dg, 1 if on else -1)
            N = g[0, 0] + 2 * g[0, 3] * w + g[3, 3] * w * w
            t, l = g[0, 0] + g[0, 3] * w, g[0, 3] + g[3, 3] * w
            return w, N, -t / sqrt(-N), l / sqrt(-N), -l / t
        w, N, E, L, b = orbit(r)
        dE = mp.diff(lambda r: orbit(r)[2], r, h=mpf(10) ** -8)
        ask("circle", [m, a, q, r, int(on)], [w, (N, 1), E, L, (dE, mpf(1) / r), b])
        x, k = u(-4, 4), u(-4, 4)
        ask("duals", [x, k], [x, 1, k, 0, x, 0, k, 1, x, 0, 1])
        e = lg(-9, -1)
        a, q = sqrt(1 - e) * .8, sqrt(1 - e) * .6
        root = sqrt(1 - a * a - q * q)
        ask("horizons_in", [1, a, q], [(1 + root, 1e6), (1 - root, 1e6)])
        a, r, th = u(.3, .95), u(1.6, 3.9), u(.4, 1.5)
        want = mp.nan
        D = r * r - 2 * r + a * a
        xi = (r * r + a * a - 4 * r * D / (2 * r - 2)) / a
        eta = 16 * r * r * D / (2 * r - 2) ** 2 - (xi - a) ** 2
        want = eta + a * a * cos(th) ** 2 - xi ** 2 / mp.tan(th) ** 2
        if want > .01:
            ask("shadow_point", [1, a, 0, r, th], [-xi / sin(th), sqrt(want)], 1e-9)


@group
def fall(n):
    """`grkit-bridges`: the chart by Lambert's function, throats by differentiating `R` and `Φ` along the proper distance."""
    for _ in range(2 * n):
        m, U, V, e = lg(-1, 1), u(-1.6, 1.6), u(-1.6, 1.6), u(.2, 2)
        inside = U * V < 1
        mu2, y = rng.choice([0.0, 1.0]), M.ratio(-U * V) if inside else mpf(1)
        if abs(U * V) < 1e-2 or abs(U * V - 1) < 1e-2 or mu2 * (1 - 1 / y) > e * e * .98 or abs(U) > .99:
            continue
        region = 0 if not inside else {(False, True): 1, (True, True): 2, (True, False): 3, (False, False): 4}[U >= 0, V >= 0]
        wide = 2 * m * M.ratio(-U * U)
        if not inside:
            ask("kruskal", [m, U, V, e, mu2], lambda w, r=region, b=wide: [(float(w[0]), r), (mpf(w[1]), b)])
            continue
        F, out = M.kruskalRates(m, U, V, e, mu2, 1)
        _, back = M.kruskalRates(m, U, V, e, mu2, -1)
        ask("kruskal", [m, U, V, e, mu2], [region, wide, *out, *back, F, (e, 1)], 1e-10)
    for _ in range(n):
        m, k, t = lg(-1, 1), u(1.1, 9), u(.05, .95)
        ask("cycloid_angle", [m, 2 * m * k, 2 * m * k * t], [2 * mp.acos(sqrt(t))])
        q, a, r = u(0, .9) * m, u(.1, 5) * m, u(2.3, 9) * m
        b, z = lg(-1, 1), u(-.97, .97)
        one = lambda r: mpf(1)
        for kind, args, A, B, R, at in (
                ("rn", [m, q], lambda r, m=m, q=q: 1 - 2 * m / r + q * q / r ** 2, None, lambda r: r, r),
                ("bounce", [m, a], lambda r, m=m, a=a: 1 - 2 * m / sqrt(r * r + a * a), None, lambda r, a=a: sqrt(r * r + a * a), r),
                ("compact", [b, a], one, one, lambda l, b=b, a=a: b + a / 16 * (l / a) ** 2 * (15 - (l / a) ** 2 * (5 - (l / a) ** 2)), z * a)):
            s = M.throat(A, B or (lambda r, A=A: 1 / A(r)), R, at)
            ask("throat", [kind, *args, at], [s[0], (s[1], 1), (s[2], 1 / m), (s[3], 1 / m), (s[4], 1 / m ** 2), (s[0] * (1 - s[1] ** 2), s[0])], 1e-10)


@group
def warp(n):
    """`grkit-warp`: the flow and the matter from the profile, by mpmath's derivatives."""
    for i in range(n):
        nat, soft, v = i % 2, i // 2 % 2, u(.1, .9)
        one, two = (u(.8, 1.5), u(3, 8)) if soft else (u(.5, 1), u(1.6, 2.5))
        f = M.tanhProfile(one, two) if soft else M.wall(one, two)
        n_, r = unit(), u(one * .7, one * 1.3) if soft else u(one * 1.05, two * .95)
        d, look, om = [r * t for t in unit()], unit(), u(.5, 2)
        b = M.flow(nat, v, f, d)
        w = [b[0] - v, b[1], b[2]]
        rho = M.eulerianDensity(nat, v, f, d)

        def pairs(g, w=w, look=look, om=om, rho=rho, v=v, soft=soft):
            g = [mpf(x) for x in g]
            out = [(a, (b, 1)) for a, b in zip(g[:3], w)]
            out += [(g[3], (-om * (1 + sum(a * b for a, b in zip(w, look))), 1))] + [(a, om * b) for a, b in zip(g[4:7], look)]
            out += [(g[7], (rho, abs(rho) + 1e-3)), (g[10], (g[9] / (8 * pi), 1))]
            # what the centre sees: a unit direction and the shift it goes with; the soft profile never quite ends
            tail = 1e3 if soft else 10
            return out + [(sum(x * x for x in g[11:14]), (1, 1)), (g[14], (1 + v * g[11], tail))]
        ask("bubble", [nat, soft, one, two, v, *d, *look, om, 60], pairs, 1e-9)


@group
def high_order(n):
    """DOP853: the decimals in `dop853.rs` are those of the Lean file, and two compiled steps with the step control are what they say."""
    text = (PROBE.parents[2] / "crates/grkit-metric/src/dop853.rs").read_text().split("#[cfg(test)]")[0]
    rows = [[(int(s), Fraction(c) * 10 ** 18) for s, c in re.findall(r"\(\s*(\d+),\s*(-?[\d.]+)\s*,?\s*\)", b)]
            for b in re.findall(r"&\[(.*?)\]", text, re.S)]
    if rows != [*M.hoA, M.hoE5, M.hoE3]:
        sys.exit("dop853.rs and lean/GRKitChecks/HighOrder.lean hold different numbers")
    f = lambda y: [y[1], -sin(y[0]) + y[0] * y[1] / 2]
    for _ in range(n):
        y, h = [u(-1.5, 1.5), u(-1.5, 1.5)], lg(-.3, .3)
        got = M.highOrder(f, y, h, mpf(1e-7), mpf(1e-9), 2)
        # the length of the second step goes as the eighth root of the estimate
        ask("high_order", [*y, h], [(v, 1 + abs(v)) for s in got for v in s], 1e-9)
    for _ in range(n // 6):
        a, q, r, th = u(-.7, .7), u(-.4, .4), u(8, 15), u(.8, 2.2)
        p = [mpf("-0.96"), u(-.05, .05), u(-1, 1), u(2, 4)]
        ask("two_ways", [1, a, q, 0, r, th, 0, *p, 12, mpf("0.95"), 3, 2, 10, mpf("1.6"), 1],
            lambda w: [(mpf(w[i]), (mpf(w[i + k]), 1 + abs(mpf(w[i])))) for s, k in ((0, 8), (16, 6)) for i in range(s, s + k)], 1e-8)


@group
def odds(n):
    """The small ones."""
    for _ in range(4 * n):
        x, lo, hi = wild(), wild(), wild()
        lo, hi = min(lo, hi), max(lo, hi)
        ask("floats", [x, lo, hi], (lambda w, x=x, lo=lo, hi=hi: [
            (float(w[0]), M.up(x)), (float(w[1]), M.down(x)), (w[2], str(lo <= x <= hi).lower()), (w[3], str(lo > 0).lower())]))
    for _ in range(n):
        x, k = abs(near_one()), rng.randint(-300, 300)
        ask("zeros", [x, k], lambda w, x=x, k=k: [
            (w[0], "true"), (w[1], "false"), (float(w[2]), 0.0), (int(w[3]), 0), ((int(w[4]), int(w[5]) + k), (int(w[6]), int(w[7]))),
            (Fraction(int(w[4])) * Fraction(2) ** int(w[5]) >= Fraction(x), True)])
        m, R = lg(-2, 2), lg(-2, 2)
        ask("small", [m, R], [R + 2 * m, 3 * m])
        b = 2 * m * u(1.05, 8)
        rho = (b - 2 * m) * u(1.1, 30)
        way = lambda s, m=m, b=b: 2 * mp.sqrt((s * s + b) ** 2) / sqrt(s * s + 2 * b) * (1 + 2 * m / (s * s + b - 2 * m))
        ask("patch_turning", [m, b, rho], [mp.quad(way, [0, sqrt(rho - b + 2 * m)])])
        c = lg(-3, 3)
        x = mp.cbrt(c)
        ask("bisect", [c, x * u(.1, .9), x * u(1.1, 9)], [x, x], 1e-15)
        a, r, th, lam = u(-.95, .95), u(2.2, 20), u(.2, 2.9), u(-3, 3)
        al, om, vp = M.station(1, a, r, sin(th), cos(th))[:3]
        Om, A = om + u(-.9, .9) * al / vp, sqrt(1 - 2 * r / M.Sig(a, r, cos(th)))
        ut = 1 / sqrt(al ** 2 - vp ** 2 * (Om - om) ** 2)
        ask("static_kerr", [a, r, th, lam, Om], [1 / A, 0, (ut * (1 - Om * lam) * A, 1 + ut * abs(Om * lam))], 1e-10)
        beta = [u(0, .95) * t for t in unit()]
        ask("beta_zamo", [a, r, th, *beta], [(t, 1) for t in M.boosted(-vp * om / al, beta)])


def main():
    subprocess.run(["cargo", "build", "--release", "--quiet", "--locked"], cwd=PROBE, check=True)
    names = [g for g in GROUPS if not sys.argv[1:] or any(g.startswith(a) for a in sys.argv[1:])]
    if not names:
        sys.exit("the groups are " + ", ".join(GROUPS))
    for g in names:
        GROUPS[g](60)
    out = subprocess.run([PROBE / "target/release/grkit-probe"], input="\n".join(f"{n} {a}" for n, a, *_ in ROWS) + "\n",
                         capture_output=True, text=True, check=True).stdout.splitlines()
    if len(out) != len(ROWS):
        sys.exit(f"{len(out)} answers to {len(ROWS)} calls")
    numbers = bad = 0
    worst = {}
    for (name, args, want, tol), line in zip(ROWS, out):
        words = line.split()
        if callable(want):
            pairs = want(words)
        elif len(words) != len(want):
            sys.exit(f"{name} {args}: {line}, not {len(want)} numbers")
        else:
            pairs = [(w if isinstance(v, str) else mpf(w), v) for w, v in zip(words, want) if v != "any"]
        for i, (g, w) in enumerate(pairs):
            numbers += 1
            if isinstance(g, mpf) and g != w:
                w, size = w if isinstance(w, tuple) else (w, abs(w))
                error = abs(g - w) / size if mp.isfinite(g) else mp.inf
                worst[name] = max(worst.get(name, 0), error)
                same = error <= tol
            else:
                same = g == w
            if not same:
                bad += 1
                if bad <= 20:
                    print(f"DIFFERS {name} {args}: number {i} is {g}, not {w}")
    print(f"{len(ROWS)} calls, {numbers} numbers, {bad} differences. Largest relative error, by function: "
          + ", ".join(f"{k} {mp.nstr(v, 1)}" for k, v in worst.items()))
    return 1 if bad or not numbers else 0


if __name__ == "__main__":
    sys.exit(main())
