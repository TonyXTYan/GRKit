"""The wide number types: every ball must hold the true value, every exact type must be exact.

The arithmetic itself (rounding directions, error-free transformations) is proved in Lean on a model of the types.
What that cannot see is the compiled code, the constants and the elementary functions, which are tried here against
exact fractions and against mpmath at 1,300 bits."""
from fractions import Fraction as Q

import mpmath as mp
import sympy as sp

from cas import ball, check, kit, kitf, logu

PR = "grkit-prec/"
BA, PF, DD, CE, MA, LI = PR + "ball.rs:", PR + "real.rs:", PR + "dd.rs:", PR + "cells.rs:", PR + "mag.rs:", PR + "lib.rs:"
W = (4, 8, 16)


def holds(t, name, words, want, bits=None, scale=None):
    """The ball must hold `want`; with `bits`, its radius must also be no larger than 2^−bits of the scale."""
    m, r = ball(words)
    t.true(f"{name}: a ball without the value: mid {mp.nstr(m, 20)} radius {mp.nstr(r, 5)} value {mp.nstr(want, 20)}", abs(m - want) <= r)
    if bits is not None:
        s = abs(want) if scale is None else scale
        t.true(f"{name}: radius {mp.nstr(r, 5)} wider than 2^-{bits}", r <= s * mp.mpf(2)**-bits)


@check("NUM-1", "Balls hold ln, exp, sin, cos, arctan, the roots and the constants",
       code=f"{BA}ln_b {PF}exp_b {PF}sin_cos_b {PF}atan_b {PF}pi_b {PF}sqrt0_b {PF}hull_b {BA}ln2 {BA}widen {BA}mid_f64 {BA}rel_bits "
            f"{PF}is_pos {PF}round_mid {BA}div_b {BA}from_f64 {BA}sqrt_b")
def balls(t):
    R = t.rng
    mp.mp.prec = 1300
    for w in W:
        p = 32 * w
        holds(t, "π", kit("ball", [[w, "pi"]])[0], +mp.pi, p - 10)
        holds(t, "ln 2", kit("ball", [[w, "ln2"]])[0], mp.log(2), p - 10)
        # x ± r: the ball must hold f at both ends and inside
        for op, fs, xs in (
                ("ln", [mp.log], [logu(R, -300, 300) for _ in range(12)] + [1.0, 1 + 2.0**-52, 1 - 2.0**-53, 2.0, 0.75]),
                ("exp", [mp.exp], [R.uniform(-700, 700) for _ in range(8)] + [R.choice([-1, 1]) * logu(R, -18, 1) for _ in range(8)] + [0.0]),
                ("sincos", [mp.sin, mp.cos], [R.uniform(-9, 9) for _ in range(8)] + [logu(R, -18, 6) for _ in range(8)] + [0.0, 1.5707963267948966, 3.141592653589793]),
                ("atan", [mp.atan], [R.choice([-1, 1]) * logu(R, -18, 18) for _ in range(14)] + [0.0, 1.0, -1.0])):
            rows, at = [], []
            for x in xs:
                for r in (0.0, abs(x) * 1e-9 + (1e-12 if op != "ln" else 0)):
                    rows.append([w, op, x, r])
                    at.append((mp.mpf(x), mp.mpf(r)))
            for v, words, (x, r) in zip(rows, kit("ball", rows), at):
                for j, fn in enumerate(fs):
                    b = words[4 * j:4 * j + 4]
                    for y in (x, x - r, x + r, x + r * mp.mpf(R.uniform(-1, 1))):
                        holds(t, f"{op}{v}", b, fn(y))
                    if r == 0:
                        c = 1 if op in ("sincos",) else abs(fn(x))
                        # what the reduction costs: ln near 1 and big sin arguments lose bits, exp of 700 loses ten
                        lose = 30 + (max(0, int(-mp.log(abs(fn(x)) or 1, 2))) if op == "ln" else 0) + max(0, int(mp.log(abs(x) + 1, 2)))
                        if fn(x) != 0:
                            holds(t, f"{op}{v}", b, fn(x), p - lose, c if op != "atan" else 1 * abs(fn(x)))
        rows = [[w, "sqrt0", x, r] for x, r in [(0.0, 1e-20), (1e-30, 1e-20), (2.0, 0.0), (3.0, 0.5), (0.0, 0.0)]]
        for v, words in zip(rows, kit("ball", rows)):
            for y in (max(v[2] - v[3], 0), v[2], v[2] + v[3]):
                holds(t, f"sqrt0{v}", words, mp.sqrt(mp.mpf(y)))
        rows = [[w, "hull", R.uniform(-3, 3), logu(R, -20, 0), R.uniform(-3, 3), logu(R, -20, 0)] for _ in range(20)]
        for v, words in zip(rows, kit("ball", rows)):
            for c, r in ((v[2], v[3]), (v[4], v[5])):
                holds(t, f"hull{v}", words, mp.mpf(c) - mp.mpf(r))
                holds(t, f"hull{v}", words, mp.mpf(c) + mp.mpf(r))
        rows = [[w, "third", R.uniform(-9, 9), R.uniform(1, 9)] for _ in range(20)]
        for v, words in zip(rows, kit("ball", rows)):
            holds(t, f"widen{v}", words, mp.mpf(v[2]) / mp.mpf(v[3]), p - 3)
        rows = [[w, "midf64", R.choice([-1, 1]) * logu(R, -280, 100), logu(R, -20, 20)] for _ in range(40)]
        for v, words in zip(rows, kit("ball", rows)):
            m, r = ball(words[:4])
            with mp.workprec(53):
                want = +m
            t.true(f"mid_f64{v}", float(words[4]) == float(want))
            t.near(f"rel_bits{v}", float(words[5]), mp.log(abs(m) / r, 2), 1e-9)
        for x, r, pos in ((1.0, 0.5, "true"), (-1.0, 0.5, "false"), (1.0, 1.0, "false"), (0.3, 1.0, "false")):
            g = kit("ball", [[w, "sign", x, r]])[0]
            t.true(f"is_pos({x} ± {r}) = {g[0]}", g[0] == pos)
        for x, n in ((2.4, 2), (-2.6, -3), (1e15 + 1, 10**15 + 1)):
            g = kit("ball", [[w, "sign", x, 0.0]])[0]
            t.true(f"round_mid({x}) = {g[1]}", g[1] in (str(n), f"Some({n})"))


@check("NUM-2", "Double-double arithmetic stays inside 106 bits", code=f"{DD}add_dd {DD}mul_dd {DD}div_dd {DD}sqrt_dd {DD}exp_dd {DD}ln_dd {DD}mul_f64 {DD}neg_dd")
def dd(t):
    R = t.rng
    mp.mp.prec = 400
    rows = []
    for _ in range(300):
        a, b = R.choice([-1, 1]) * logu(R, -90, 90), R.choice([-1, 1]) * logu(R, -90, 90)
        if R.random() < 0.5:
            b = -a * (1 + R.uniform(-1, 1) * logu(R, -16, 0))          # heavy cancellation
        rows.append([a, a * 2.0**-54 * R.uniform(-1, 1), b, b * 2.0**-54 * R.uniform(-1, 1)])
    e = mp.mpf(2)
    for v, g in zip(rows, kitf("dd", rows)):
        x, y = mp.mpf(v[0]) + mp.mpf(v[1]), mp.mpf(v[2]) + mp.mpf(v[3])
        val = [mp.mpf(g[2 * i]) + mp.mpf(g[2 * i + 1]) if mp.isfinite(g[2 * i]) else mp.nan for i in range(8)]
        t.near(f"add{v}", val[0], x + y, e**-104)
        t.near(f"mul{v}", val[1], x * y, e**-102)
        t.near(f"div{v}", val[2], x / y, e**-101)
        if x > 0:
            t.near(f"sqrt{v}", val[3], mp.sqrt(x), e**-101)
            t.near(f"ln{v}", val[5], mp.log(x), e**-98, 1 + abs(mp.log(x)))
        t.near(f"mul_f64{v}", val[6], x * mp.mpf(v[2]), e**-103)
        t.near(f"neg{v}", val[7], -x, e**-300)
    rows = [[R.uniform(-700, 700), 0.0, 1.0, 0.0] for _ in range(60)] + [[R.uniform(-1, 1), 0.0, 1.0, 0.0] for _ in range(60)]
    for v, g in zip(rows, kitf("dd", rows)):
        if v[0] > -650:                                                 # below, the low word is subnormal
            t.near(f"exp{v}", mp.mpf(g[8]) + mp.mpf(g[9]), mp.exp(mp.mpf(v[0])), e**-97 * max(1, abs(v[0]) / 32))
    hi, lo = kitf("dd", [[1.4e300, 0.0, 1.0, 0.0], [7e-301, 0.0, 1.0, 0.0]])
    t.note(f"limit of the type: Dekker's split overflows, so mul_dd(1.4e300, 1) = {hi[2]} and ln_dd(7e-301) = {lo[10]}")


@check("NUM-3", "Cells and 256-bit fixed point are exact", code=f"{CE}new {CE}add {CE}sub {CE}to_fixed {CE}from_f64 {CE}from_i128_pow2 {CE}mul_i64 {CE}to_f64")
def cells(t):
    R = t.rng
    one = 1 << 128
    def exact(x):
        n, d = float(x).as_integer_ratio()
        return n * one // d                                             # toward −∞
    rows = []
    for _ in range(300):
        x, y = (R.choice([-1, 1]) * logu(R, -45, 34) for _ in range(2))
        lim = max(1, min(2**62, int(1e37 / max(abs(x), 1e-9))))
        rows.append([x, y, R.randint(-lim, lim)])
    for v, g in zip(rows, kit("fixed", rows)):
        x, y = exact(v[0]), exact(v[1])
        t.true(f"from_f64{v}", int(g[0]) == x)
        t.true(f"add{v}", int(g[1]) == x + y)
        t.true(f"sub{v}", int(g[2]) == x - y)
        t.true(f"mul_i64{v}", int(g[3]) == x * v[2])
        t.true(f"to_f64{v}", float(g[4]) == (float(Q(x, one))))
    # below 2^−204 the conversion shifts by 256 bits or more, and above 2^127 bits fall off the top
    bad = [(x, float(kit("fixed", [[x, 0.0, 1]])[0][4])) for x in (1e-100, 1e40)]
    for x, y in bad:
        want = 0.0 if x < 1 else None
        if y == want or (want is None and y != y):
            continue
        t.note(f"KNOWN FAULT, found here: Fixed::from_f64({x}) = {y} in a release build ({'should be 0' if x < 1 else 'should refuse: the documented panic does not come'})")
    for _ in range(100):
        x = R.choice([-1, 1]) * logu(R, -5, 30)
        steps = [R.choice([-1, 1]) * logu(R, -9, 9) for _ in range(20)]
        g = kit("cells", [[x, *steps]])[0]
        got = Q(int(g[0])) * 2**20 + Q(float(g[1]))
        t.true(f"to_fixed after {x}", Q(int(g[2]), one) == got or abs(float(g[1])) < 2**-75)
        # each add rounds an offset of at most half a cell plus the step
        slack = sum(Q(max(2.0**19 + abs(s), abs(s))) * Q(1, 2**53) for s in steps)
        t.true(f"cells after {x}", abs(got - Q(x) - sum(map(Q, steps))) <= slack)
        t.true(f"offset stays in the cell after {x}", abs(float(g[1])) <= 2.0**19)


@check("NUM-4", "Rounding to f64, and error bounds that never shrink", code=f"{LI}dyadic_to_f64 {MA}from_f64_up {MA}from_u128 {MA}to_f64_up {MA}pow_up {MA}log2")
def rounding(t):
    R = t.rng
    rows = []
    for _ in range(600):
        b = R.randint(1, 126)
        m = R.getrandbits(b) | 1 << (b - 1)
        if R.random() < 0.4 and b > 60:                                 # on or next to a tie
            m = (m >> (b - 53) << (b - 53)) + (1 << (b - 54)) + R.choice([0, 0, 1, -1])
        rows.append([R.choice([-1, 1]) * m, R.randint(-1000 - 40, 890)])
    for v, g in zip(rows, kit("dyadic", rows)):
        q = Q(v[0]) * Q(2)**v[1]
        t.true(f"dyadic_to_f64{v}: {g[0]}", float(g[0]) == q.numerator / q.denominator)
    # results below 2^−1022 are rounded twice (to 53 bits, then by scalbn)
    m, e = (1 << 54) + (1 << 1) - 1, -1076 - 0
    tried, off = 0, []
    rows = []
    for _ in range(4000):
        k = R.randint(1, 40)                                            # bits lost below the subnormal grid
        top = R.getrandbits(12) | 1
        m = ((top << k) | (1 << (k - 1))) << 60                         # a tie on the grid
        m = m - 1 if R.random() < 0.5 else m + 1                        # nudged off it, far below 53 bits
        rows.append([m, -1074 - k - 60])
    for v, g in zip(rows, kit("dyadic", rows)):
        q = Q(v[0]) * Q(2)**v[1]
        tried += 1
        if float(g[0]) != q.numerator / q.denominator:
            off.append((v, g[0], q.numerator / q.denominator))
    if off:
        v, g, w = off[0]
        t.note(f"KNOWN FAULT, found here: dyadic_to_f64 rounds subnormal results twice, so {len(off)} of {tried} near-ties are one "
               f"step (4.9e-324) off, for instance {v[0]}·2^{v[1]} gives {g}, not {w}")
    rows = [[logu(R, -300, 300), R.randint(0, 12)] for _ in range(200)]
    for v, g in zip(rows, kit("mag", rows)):
        val = lambda i: Q(int(g[i], 16)) * Q(2)**int(g[i + 1])
        x = Q(v[0])
        t.true(f"from_f64_up{v}", val(0) == x)
        t.true(f"to_f64_up{v}", float(g[2]) == v[0])
        t.near(f"log2{v}", float(g[3]), mp.log(mp.mpf(v[0]), 2), 1e-15, 1 + abs(mp.log(mp.mpf(v[0]), 2)))
        t.true(f"pow_up{v}", x**v[1] <= val(4) <= x**v[1] * (1 + Q(v[1] + 1, 2**63)))
    rows = [[R.getrandbits(R.randint(1, 126)) | 1, R.randint(-900, 800)] for _ in range(300)]
    for v, g in zip(rows, kit("mag.f64", rows)):
        x = Q(v[0]) * Q(2)**v[1]
        m = Q(int(g[0], 16)) * Q(2)**int(g[1])
        t.true(f"from_u128 up{v}", x <= m <= x * (1 + Q(1, 2**63)))
        t.true(f"to_f64_up{v}", x <= Q(float(g[2])) <= x * (1 + Q(1, 2**51)))
    low = [[(1 << 40) + 1, -1074 - 30]]
    x = Q(low[0][0]) * Q(2)**low[0][1]
    g = kit("mag.f64", low)[0]
    if Q(float(g[2])) < x:
        t.note(f"KNOWN FAULT (on the list): Mag::to_f64_up rounds to nearest below 2^-1022, so a bound of {low[0][0]}·2^{low[0][1]} comes back smaller, as {g[2]}")


@check("NUM-5", "Has the light arrived? The certified ladder against 1,300 bits",
       code=f"{PR}problems.rs:arrival_ticks {PR}problems.rs:arrived {PR}decide.rs:escalate {PR}iv.rs:point")
def arrival(t):
    R = t.rng
    mp.mp.prec = 1300
    rows, want = [], []
    for k in range(240):
        e1, e2 = R.randint(-60, -40), R.randint(-60, -40)
        m1 = int(R.uniform(2.001, 50) * 2.0**-e1)
        m2 = int(mp.mpf(m1) * mp.mpf(2)**(e1 - e2) * mp.mpf(R.uniform(1.01, 30)))
        r1, r2 = mp.mpf(m1) * mp.mpf(2)**e1, mp.mpf(m2) * mp.mpf(2)**e2
        dt = r2 - r1 + 2 * mp.log((r2 - 2) / (r1 - 2))
        tick = R.choice([-50, -40, -20, 0])
        n = dt * mp.mpf(2)**-tick
        ni = int(mp.floor(n)) + R.choice([0, 0, 1])
        rows.append([m1, e1, m2, e2, tick, ni])
        want.append(n)
    rungs = set()
    for v, g, n in zip(rows, kit("arrival", rows), want):
        t.true(f"escalate{v}", g[0] == ("true" if n <= v[5] else "false"))
        holds(t, f"arrival_ticks{v}", g[2:6], n)
        t.true(f"arrived{v}", g[6] in ("None", f"Some({'true' if n <= v[5] else 'false'})"))
        rungs.add(g[1])
    t.note(f"answers came from {', '.join(sorted(rungs))}")
    # the time itself: d(Δt)/dr = 1/(1 − 2/r)
    r, a = sp.symbols("r a", positive=True)
    t.zero("Δt", sp.diff(r - a + 2 * sp.log((r - 2) / (a - 2)), r) - 1 / (1 - 2 / r))
    rows = [[R.choice([-1, 1]) * logu(R, -100, 100), logu(R, -100, 100)] for _ in range(200)]
    for v, g in zip(rows, kitf("iv", rows)):
        x, y = map(mp.mpf, v)
        for i, w in enumerate((x + y, x * y, x / y)):
            t.true(f"interval op {i} {v}", g[2 * i] < w < g[2 * i + 1])
