"""The Lean definitions and formulas of `lean/GRKitChecks`, written out in Python by hand, for `compare.py`.

Each function has the name of its Lean definition, or of the theorem whose formula it is, and the file that it is in stands
above it. Floats of the first part are the machine's own (`Arith` is the hypothesis that they follow IEEE 754), whole numbers are
exact, and the rest runs in mpmath at the precision set there. If a definition changes in one place, change it in the other.
"""
import math
import struct
from fractions import Fraction

from mpmath import acos, asin, asinh, cos, inf, log, mpf, pi, quad, sin, sqrt  # noqa: F401

# ---- Interval (binary64, by its bits)

INF = 0x7ff << 52


def bits(x): return struct.unpack("<Q", struct.pack("<d", x))[0]
def of_bits(n): return struct.unpack("<d", struct.pack("<Q", n))[0]


def up(x):
    neg, n = bits(x) >> 63, bits(x) & (1 << 63) - 1
    if n > INF or (not neg and n == INF):
        return x
    if n == 0:
        return of_bits(1)
    return of_bits(n + 1) if not neg else of_bits((1 << 63) + n - 1)


def down(x): return -up(-x)


ENTIRE = (-math.inf, math.inf)


def new(lo, hi): return ENTIRE if math.isnan(lo) or math.isnan(hi) or hi < lo else (lo, hi)
def add(I, J): return new(down(I[0] + J[0]), up(I[1] + J[1]))
def neg(I): return new(-I[1], -I[0])
def sub(I, J): return new(down(I[0] + -J[1]), up(I[1] + -J[0]))


def corners(p):
    if any(math.isnan(x) for x in p):
        return ENTIRE
    lo, hi = math.inf, -math.inf
    for x in p:
        lo, hi = (lo if lo <= x else x), (x if hi <= x else hi)
    return new(down(lo), up(hi))


def mul(I, J): return corners([a * b for a in I for b in J])
def div(I, J): return ENTIRE if J[0] <= 0 <= J[1] else corners([a / b for a in I for b in J])


def isqrt(I):
    if I[1] < 0:
        return ENTIRE
    return new(0.0 if I[0] <= 0 else max(down(math.sqrt(I[0])), 0.0), up(math.sqrt(I[1])))


def powi(I, k): return I if k <= 1 else mul(powi(I, k - 1), I)
def hull(I, J): return new(min(I[0], J[0]), max(I[1], J[1]))


piBits = (1023 + 1) * 2 ** 52 + 0x921FB54442D18
piIvl = new(of_bits(piBits), up(of_bits(piBits)))

# ---- CertifiedArrival: whole ticks


def ceilScaled(N, x, f):
    n = bits(x)
    if n == 0:
        return 0
    mant = n % 2 ** 52 + (2 ** 52 if n >> 52 else 0)
    prod = mant * f
    if n >> 52 >= 1075:
        return None if 64 * N < prod.bit_length() + (n >> 52) - 1075 else prod * 2 ** ((n >> 52) - 1075)
    sh = 1075 - (n >> 52) if n >> 52 else 1074
    q = 1 if sh >= 128 else (prod + 2 ** sh - 1) // 2 ** sh
    return q if q < 2 ** (64 * N) else None


def arrival(N, c, f, time, emitted, now):
    if math.isinf(time[0]) or math.isinf(time[1]) or time[0] < 0:
        return "Undecided"
    if now < emitted:
        return "NotYet"
    n = (now - emitted) * c
    n = n if n < 2 ** (64 * N) else None
    hi, lo = ceilScaled(N, time[1], f), ceilScaled(N, time[0], f)
    if n is None:
        return "Undecided" if hi is None else "Arrived"
    if hi is not None and hi <= n:
        return "Arrived"
    return "NotYet" if lo is None or n < lo else "Undecided"


# ---- Balls, BallTools: a bound is (m, e), a ball (neg, m, e, r, nan)

ZERO = (0, 0)


def pow2(e): return (2 ** 63, e - 63)


def fromU128(v, e, up):
    size = v.bit_length()
    if v == 0:
        return ZERO
    if size > 64:
        s = size - 64
        q = v >> s
        if up and v % 2 ** s:
            return (2 ** 63, e + s + 1) if q + 1 == 2 ** 64 else (q + 1, e + s)
        return q, e + s
    return v << 64 - size, e - (64 - size)


def gt(a, b): return a[0] != 0 and (b[0] == 0 or a[1] > b[1] or (a[1] == b[1] and a[0] > b[0]))


def align(m, s):
    if s <= 0:
        return m << -s
    return 1 if s >= 128 else (m >> s) + (m % 2 ** s != 0)


def addUp(a, b):
    if a[0] == 0:
        return b
    if b[0] == 0:
        return a
    if b[1] > a[1]:
        a, b = b, a
    return fromU128(a[0] * 2 ** 62 + align(b[0], a[1] - 62 - b[1]), a[1] - 62, True)


def subDown(a, b):
    if b[0] == 0:
        return a
    if not gt(a, b):
        return ZERO
    return fromU128(a[0] * 2 ** 63 - align(b[0], a[1] - 63 - b[1]), a[1] - 63, False)


def magMul(up, a, b): return ZERO if a[0] == 0 or b[0] == 0 else fromU128(a[0] * b[0], a[1] + b[1], up)


def divUp(a, b):
    if a[0] == 0:
        return ZERO
    return fromU128(a[0] * 2 ** 64 // b[0] + (a[0] * 2 ** 64 % b[0] != 0), a[1] - 64 - b[1], True)


def mul2(a, k): return a if a[0] == 0 else (a[0], a[1] + k)


def magSqrt(rise, a):
    if a[0] == 0:
        return ZERO
    t = a[0] // 2 ** 11 + (rise and a[0] % 2 ** 11 != 0)
    t, e = (t, a[1] + 11) if (a[1] + 11) % 2 == 0 else (2 * t, a[1] + 10)
    n = bits((up if rise else down)(math.sqrt(float(t))))
    return fromU128(n % 2 ** 52 + 2 ** 52, (n >> 52) - 1075 + e // 2, rise)


def powUp(a, n):
    r = pow2(0)
    for _ in range(n):
        r = magMul(True, r, a)
    return r


def frac(a): return Fraction(a[0]) * Fraction(2) ** a[1]


NAN = (False, 0, 0, ZERO, True)


def norm(P, neg, m, e, r):
    if m == 0:
        return False, 0, 0, r, False
    s = m.bit_length() - P
    if s > 0:
        return neg, m >> s, e + s, addUp(r, pow2(e + s)) if m % 2 ** s else r, False
    return neg, m << -s, e + s, r, False


def ofInt(P, m, e): return norm(P, m < 0, abs(m), e, ZERO)


def magUp(P, b):
    s = P - 64
    return ZERO if b[1] == 0 else fromU128((b[1] >> s) + (b[1] % 2 ** s != 0), b[2] + s, True)


def magDown(P, b): return ZERO if b[1] == 0 else fromU128(b[1] >> P - 64, b[2] + P - 64, False)
def lowerAbs(P, b): return subDown(magDown(P, b), b[3])
def absUp(P, b): return addUp(magUp(P, b), b[3])
def isPos(P, b): return not b[4] and not b[0] and b[1] != 0 and lowerAbs(P, b)[0] != 0


def addSigned(P, a, b, negate):
    if a[4] or b[4]:
        return NAN
    r, bn = addUp(a[3], b[3]), b[0] != negate
    if b[1] == 0:
        return a[0], a[1], a[2], r, False
    if a[1] == 0:
        return bn, b[1], b[2], r, False
    x, y = (a[:3], (bn,) + b[1:3])
    if b[2] > a[2]:
        x, y = y, x
    d = x[2] - y[2]
    k = min(d, P - 1)
    sh = d - k
    if sh:
        r = addUp(r, pow2(x[2] - k))
    X, Y = x[1] << k, y[1] if sh == 0 else 0 if sh >= 2 * P else y[1] >> sh
    if x[0] == y[0]:
        return norm(P, x[0], X + Y, x[2] - k, r)
    return norm(P, x[0], X - Y, x[2] - k, r) if Y <= X else norm(P, y[0], Y - X, x[2] - k, r)


def ballAdd(P, a, b): return addSigned(P, a, b, False)
def ballSub(P, a, b): return addSigned(P, a, b, True)


def ballMul(P, a, b):
    if a[4] or b[4]:
        return NAN
    r = addUp(addUp(magMul(True, magUp(P, a), b[3]), magMul(True, magUp(P, b), a[3])), magMul(True, a[3], b[3]))
    if a[1] == 0 or b[1] == 0:
        return False, 0, 0, r, False
    return norm(P, a[0] != b[0], a[1] * b[1], a[2] + b[2], r)


def divNat(P, a, k):
    if a[4] or k == 0:
        return NAN
    r = divUp(a[3], fromU128(k, 0, False))
    if a[1] == 0:
        return False, 0, 0, r, False
    q, rest = divmod(a[1] * 2 ** 64, k)
    return norm(P, a[0], q, a[2] - 64, addUp(r, pow2(a[2] - 64)) if rest else r)


def ballDiv(P, a, b):
    if a[4] or b[4] or lowerAbs(P, b)[0] == 0:
        return NAN
    num = addUp(magMul(True, magUp(P, a), b[3]), magMul(True, magUp(P, b), a[3]))
    den = magMul(False, magDown(P, b), lowerAbs(P, b))
    if den[0] == 0:
        return NAN
    if a[1] == 0:
        return False, 0, 0, divUp(num, den), False
    q, rest = divmod(a[1] * 2 ** P, b[1])
    e = a[2] - P - b[2]
    return norm(P, a[0] != b[0], q, e, addUp(divUp(num, den), pow2(e)) if rest else divUp(num, den))


def ballSqrt(P, a):
    if a[4] or a[0]:
        return NAN
    if a[1] == 0:
        return (False, 0, 0, ZERO, False) if a[3][0] == 0 else NAN
    if lowerAbs(P, a)[0] == 0:
        return NAN
    s = P if (a[2] - P) % 2 == 0 else P - 1
    e = (a[2] - s) // 2
    return norm(P, False, math.isqrt(a[1] << s), e, addUp(pow2(e), divUp(a[3], mul2(magSqrt(False, lowerAbs(P, a)), 1))))


def midB(b): return NAN if b[4] else b[:3] + (ZERO, False)
def scale(b, k): return b[0], b[1], b[2] + (k if b[1] else 0), mul2(b[3], k), b[4]


def ballHull(P, a, b):
    if a[4] or b[4]:
        return NAN
    s = midB(scale(ballAdd(P, midB(a), midB(b)), -1))
    da = addUp(absUp(P, ballSub(P, s, midB(a))), a[3])
    db = addUp(absUp(P, ballSub(P, s, midB(b))), b[3])
    return s[:3] + (addUp(s[3], db if gt(db, da) else da), False)


def widen(P, s, b):
    if b[4]:
        return NAN
    return norm(P, b[0], b[1] >> s, b[2] + s, addUp(b[3], pow2(b[2] + s)) if b[1] % 2 ** s else b[3])


def leInt(P, a, n):
    d = ballSub(P, a, ofInt(P, n, 0))
    if d[4]:
        return None
    if d[1] == 0:
        return True if d[3][0] == 0 else None
    if d[0]:
        return None if gt(d[3], magDown(P, d)) else True
    return False if gt(magDown(P, d), d[3]) else None


# ---- Subnormal, Gaps, Tables: conversions

def nearest(a, s):
    return a // 2 ** s + (a % 2 ** s > 2 ** (s - 1) or (a % 2 ** s == 2 ** (s - 1) and a // 2 ** s % 2 == 1))


def stepsUp(a, s): return a // 2 ** s + (a % 2 ** s != 0)


def fromPow2(F, m, k): return m * 2 ** (F + k) if F + k >= 0 else m // 2 ** -(F + k)

# ---- Integrators, KerrStep: the tables


def table(rows): return [[Fraction(x) for x in r.split()] for r in rows]


dpA = table(["", "1/5", "3/40 9/40", "44/45 -56/15 32/9", "19372/6561 -25360/2187 64448/6561 -212/729",
             "9017/3168 -355/33 46732/5247 49/176 -5103/18656", "35/384 0 500/1113 125/192 -2187/6784 11/84"])
dpB5 = table(["35/384 0 500/1113 125/192 -2187/6784 11/84 0"])[0]
rk4A = table(["", "1/2", "0 1/2", "0 0 1"])
rk4b = table(["1/6 1/3 1/3 1/6"])[0]


def rungeKutta(A, b, f, y, h):
    """What a step with the table `A`, `b` is."""
    k = []
    for row in A:
        k.append(f([v + h * sum((mpf(a.numerator) / a.denominator * d[i] for a, d in zip(row, k)), mpf(0))
                    for i, v in enumerate(y)]))
    return [v + h * sum(mpf(w.numerator) / w.denominator * d[i] for w, d in zip(b, k)) for i, v in enumerate(y)]


def stepR(a, E, L, Q, r): return (E * (r ** 2 + a ** 2) - a * L) ** 2 - (r ** 2 - 2 * r + a ** 2) * (r ** 2 + (L - a * E) ** 2 + Q)


def stepRd(a, E, L, Q, r):
    return (4 * E * r * (E * (r ** 2 + a ** 2) - a * L) - (2 * r - 2) * (r ** 2 + (L - a * E) ** 2 + Q)
            - 2 * r * (r ** 2 - 2 * r + a ** 2))


def stepZ(a, E, L, Q, z): return Q - z ** 2 * (Q + L ** 2 + a ** 2 * (1 - E ** 2)) + a ** 2 * (1 - E ** 2) * z ** 2 * z ** 2


def stepZd(a, E, L, Q, z):
    return 4 * (a ** 2 * (1 - E ** 2)) * z ** 2 * z - 2 * (Q + L ** 2 + a ** 2 * (1 - E ** 2)) * z


# ---- RaySweep, CertifiedArrival: Schwarzschild's rays

def cubicQ(m, b, r): return r ** 3 - b ** 2 * r + 2 * m * b ** 2
def edgeSq(m, r): return r ** 3 / (r - 2 * m)
def codeW(m, rp, r): return (r - rp) * (r + 2 * rp) + 2 * rp ** 2 * (rp - 3 * m) / (rp - 2 * m)


def sweepTurning(m, rp, r):
    """`turnIntegrand` with y = 1 − w² and the end's zero divided out (`turn_factor`)."""
    eps = 2 * m / rp

    def g(w):
        y = 1 - w * w
        return 2 / sqrt(1 + y - eps * (1 + y + y ** 2))
    return quad(g, [0, sqrt(1 - rp / r)])


def legTime(m, rp, r):
    def g(s):
        R = rp + s ** 2 * (r - rp)
        return R * R * sqrt(R) * (2 * sqrt(r - rp)) / ((R - 2 * m) * sqrt(codeW(m, rp, R)))
    return quad(g, [0, .5, 1])


def turningTotal(m, near, far, rp): return sweepTurning(m, rp, near) + sweepTurning(m, rp, far)
def sweepDirect(m, near, far, b): return quad(lambda r: b / sqrt(r * cubicQ(m, b, r)), [near, far])
def timeDirect(m, near, far, b): return quad(lambda r: r * r * sqrt(r) / ((r - 2 * m) * sqrt(cubicQ(m, b, r))), [near, far])
def relExcess(m, b): return (b - 3 * sqrt(3) * m) / b
def rootAngle(m, b): return 2 * asin(sqrt(relExcess(m, b) / 2)) / 3
def periapsis(m, b): return 2 * b / sqrt(3) * cos(pi / 3 - rootAngle(m, b))


# ---- Carlson, Jacobi, Theta: the integrals that the functions are defined as (t = u², for the root at 0)

def RF(x, y, z): return quad(lambda u: u / sqrt((u * u + x) * (u * u + y) * (u * u + z)), [0, 1, inf])
def RJ(x, y, z, p): return 3 * quad(lambda u: u / (sqrt((u * u + x) * (u * u + y) * (u * u + z)) * (u * u + p)), [0, 1, inf])
def J(a, b, phi): return quad(lambda t: 1 / sqrt(a ** 2 * cos(t) ** 2 + b ** 2 * sin(t) ** 2), [0, phi])


def T(q, x): return 1 + 2 * sum(q ** (n * n) * cos(2 * n * x) for n in range(1, 40))
def U(q, x): return 2 * sum(q ** (n * (n + 1)) * cos((2 * n + 1) * x) for n in range(0, 40))
def thetaS(q, v): return T(q, mpf(0)) / T(q, v + pi / 2) * (U(q, v - pi / 2) / U(q, mpf(0)))


# ---- Kerr (SRKit's), KerrRays, Gaps

def Sig(a, r, c): return r ** 2 + a ** 2 * c ** 2
def Del(M, a, Q, r): return r ** 2 - 2 * M * r + a ** 2 + Q ** 2
def bigA(M, a, Q, r, s): return (r ** 2 + a ** 2) ** 2 - a ** 2 * Del(M, a, Q, r) * s ** 2


def station(M, a, r, s, c):
    S, D, A = Sig(a, r, c), Del(M, a, 0, r), bigA(M, a, 0, r, s)
    return sqrt(S * D / A), 2 * M * a * r / A, sqrt(A / S) * s


def quartic(a, lam, eta):
    return a * a - eta - lam * lam, 2 * (eta + (lam - a) * (lam - a)), -a * a * eta


def jacobian(a, w, r, s, c, S, C, R, Th, Ph):
    psi = Ph + a / (r ** 2 + a ** 2 - w) * R
    return [s * C * R + c * (r * C - a * S) * Th + s * (-r * S - a * C) * psi,
            s * S * R + c * (r * S + a * C) * Th + s * (r * C - a * S) * psi, c * R - r * s * Th]


def boyerLindquist(a, w, r, s, c, v):
    D, Sg, (t, R, Th, Ph) = r ** 2 + a ** 2 - w, Sig(a, r, c), v
    return -(D / Sg) * (t - a * s ** 2 * Ph) ** 2 + s ** 2 / Sg * ((r ** 2 + a ** 2) * Ph - a * t) ** 2 + Sg / D * R ** 2 + Sg * Th ** 2


# ---- Tables: splines and the disc's flux

def piece(x0, h, y0, y1, m0, m1, x):
    a = (x0 + h - x) / h
    b = 1 - a
    return a * y0 + b * y1 + (a ** 3 - a) * (m0 * (h * h / 6)) + (b ** 3 - b) * (m1 * (h * h / 6))


def slope(x0, h, y0, y1, m0, m1, x):
    a = (x0 + h - x) / h
    b = 1 - a
    return (y1 - y0) / h - (3 * a * a - 1) / 6 * h * m0 + (3 * b * b - 1) / 6 * h * m1


def flux(a, x0, x):
    I = quad(lambda x: (x ** 4 - 6 * x ** 2 + 8 * a * x - 3 * a ** 2) / (x * (x ** 3 - 3 * x + 2 * a)), [x0, x])
    return 3 * I / (8 * pi * x ** 4 * (x ** 3 - 3 * x + 2 * a))


# ---- Statics, Lensing: SRKit's gravity patch

def patchSweep(m, b, x):
    """From the turning point out to x = 1/ρ (`turning_mono`'s expression)."""
    return 2 * b / sqrt((b - 2 * m) * (b + 2 * m)) * asin(sqrt((b + 2 * m) * (1 - (b - 2 * m) * x) / (2 * b)))


def patchBetween(m, b, x0, x1): return quad(lambda x: b / sqrt(1 + 4 * m * x + (4 * m * m - b * b) * x * x), [x0, x1])


def patchTime(m, b, rho):
    W = sqrt((rho + 2 * m) ** 2 - b ** 2)
    return W + 2 * m * asinh(W / b) + 4 * m * m / b * patchSweep(m, b, 1 / rho)
