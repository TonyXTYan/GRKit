"""TaylorT4 re-expanded from the binding energy and the flux, and the 1PN circular orbit from the two-body equation."""
import mpmath as mp
import sympy as sp

from cas import check, kitf

PN = "grkit-methods/pn.rs:"
X, nu, S, Sig, de = sp.symbols("x nu S Sigma delta")
R = sp.Rational
Y = sp.symbols("y", positive=True)                                       # y = √x


def energy_flux():
    """−2E/(Mν x) and F/((32/5)ν²x⁵) as polynomials in y = √x: Blanchet (2014) eqs. 232, 314, 415, 414; spin-spin for
    black holes from Bohé et al. (2015) eqs. 3.33, 4.14. S = (S₁ + S₂)/M², Σ = (S₂/m₂ − S₁/m₁)/M, δ = (m₁ − m₂)/M."""
    pi, L = sp.pi, sp.Symbol("L")                                        # L = ln(16x)
    e = 1 + Y**2 * (-R(3, 4) - nu / 12) + Y**3 * (R(14, 3) * S + 2 * de * Sig) + Y**4 * (
        -R(27, 8) + R(19, 8) * nu - nu**2 / 24 - (2 * S + de * Sig)**2) + Y**5 * (
        (11 - R(61, 9) * nu) * S + de * (3 - R(10, 3) * nu) * Sig) + Y**6 * (
        -R(675, 64) + (R(34445, 576) - R(205, 96) * pi**2) * nu - R(155, 96) * nu**2 - R(35, 5184) * nu**3)
    f = 1 + Y**2 * (-R(1247, 336) - R(35, 12) * nu) + Y**3 * (4 * pi - 4 * S - R(5, 4) * de * Sig) + Y**4 * (
        -R(44711, 9072) + R(9271, 504) * nu + R(65, 18) * nu**2 + 8 * S**2 + 8 * de * S * Sig + (R(33, 16) - 8 * nu) * Sig**2) + Y**5 * (
        (-R(8191, 672) - R(583, 24) * nu) * pi + (-R(9, 2) + R(272, 9) * nu) * S + de * (-R(13, 16) + R(43, 4) * nu) * Sig) + Y**6 * (
        R(6643739519, 69854400) + R(16, 3) * pi**2 - R(1712, 105) * sp.EulerGamma - R(856, 105) * L
        + (-R(134543, 7776) + R(41, 48) * pi**2) * nu - R(94403, 3024) * nu**2 - R(775, 324) * nu**3) + Y**7 * pi * (
        -R(16285, 504) + R(214745, 1728) * nu + R(193385, 3024) * nu**2)
    return e, f


def t4(absorb):
    """aₖ of dx/dt = (64/5)(ν/M)x⁵Σaₖy^k, from dE/dt = −F. `absorb` adds the flux into the holes."""
    e, f = energy_flux()
    f = f + absorb * Y**5
    # E = −(Mν/2) y² e(y), d/dx = (1/2y) d/dy ⇒ dx/dt = F/(−dE/dx) = (64/5)(ν/M) y¹⁰ f / [(1/2y) d(y² e)/dy]
    g = sp.expand(sp.diff(Y**2 * e, Y) / (2 * Y))
    inv, one = [sp.Integer(1)], [g.coeff(Y, k) for k in range(8)]
    for k in range(1, 8):
        inv.append(sp.expand(-sum(one[j] * inv[k - j] for j in range(1, k + 1))))
    fk = [sp.expand(f).coeff(Y, k) for k in range(8)]
    return [sp.expand(sum(fk[j] * inv[k - j] for j in range(k + 1))) for k in range(8)]


C1, C2, X1 = sp.symbols("chi1 chi2 X1")


# Each spin's own field also radiates: +(1/16) Σ (mᵢ/M)²χᵢ² in a₄ (Mikóczi, Vasúth & Gergely 2005, eq. 9c, aligned).
# Santamaría et al. (2010) eq. A3 leaves it out, and so does the kit, which follows that equation.
OWN = (X1**2 * C1**2 + (1 - X1)**2 * C2**2) / 16


def in_spins(a):
    x2 = 1 - X1
    s1, s2 = X1**2 * C1, x2**2 * C2
    return sp.expand(a.subs({S: s1 + s2, Sig: x2 * C2 - X1 * C1, de: X1 - x2, nu: X1 * x2}))


def coefficients():
    x2 = 1 - X1
    # flux through the horizons at 2.5PN: −¼ Σ (mᵢ/M)³ (χᵢ + 3χᵢ³) of the leading flux (Tagoshi, Mano & Takasugi 1997)
    ab = sp.symbols("H")
    a = [in_spins(c) for c in t4(ab)]
    return [sp.expand(c.subs(ab, -R(1, 4) * (X1**3 * (C1 + 3 * C1**3) + x2**3 * (C2 + 3 * C2**3)))) for c in a]


@check("PN-1", "TaylorT4's coefficients from the energy and the flux", sympy=f"{PN}coefficients {PN}xdot")
def coeffs(t):
    """The kit cites the finished series (Santamaría et al. 2010, A3). Here it is re-expanded from E(x) and F(x), which
    are taken from the literature, so what is checked is the expansion and the transcription of the finished series."""
    a = coefficients()
    n, pi, L = X1 * (1 - X1), sp.pi, sp.Symbol("L")
    chi, cs, cc = C1 * X1 + C2 * (1 - X1), C1 + C2, C1 * C2
    want = [1, 0, -R(743, 336) - R(11, 4) * n, 4 * pi - R(113, 12) * chi + R(19, 6) * n * cs,
            R(34103, 18144) + 5 * chi**2 + n * (R(13661, 2016) - cc / 8) + R(59, 18) * n**2,
            -pi * (R(4159, 672) + R(189, 8) * n) - chi * (R(31571, 1008) - R(1165, 24) * n) + cs * (R(21863, 1008) * n - R(79, 6) * n**2)
            - R(3, 4) * chi**3 + R(9, 4) * n * chi * cc,
            R(16447322263, 139708800) - R(1712, 105) * sp.EulerGamma + R(16, 3) * pi**2 - R(856, 105) * L
            + n * (R(451, 48) * pi**2 - R(56198689, 217728)) + R(541, 896) * n**2 - R(5605, 2592) * n**3,
            -pi * (R(4415, 4032) - R(358675, 6048) * n - R(91495, 1512) * n**2)]
    for k in range(8):
        d = a[k] if k < 6 else a[k].subs({C1: 0, C2: 0})                 # the kit leaves the spin parts of a₆, a₇ out
        t.zero(f"a{k}", sp.expand(d - want[k] - (OWN if k == 4 else 0)))


@check("PN-2", "The circular orbit's radius, and its energy at 1PN", sympy=f"{PN}separation")
def circular(t):
    g, x, n = sp.symbols("gamma x nu")
    # 1PN relative acceleration (Einstein-Infeld-Hoffmann, centre of mass), circular: a_r = −(M/r²)[1 + (1 + 3ν)v² − 2(2 + ν)M/r]
    k1 = sp.symbols("k1")
    om2 = 1 + k1 * g                                                    # Ω²r³/M
    lhs = om2 - (1 + (1 + 3 * n) * g - 2 * (2 + n) * g)
    k = sp.solve(sp.expand(lhs).coeff(g, 1), k1)[0]
    t.zero("Ω² at 1PN", k - (n - 3))
    # x³ = γ³ Ω²r³/M, with Blanchet's (2014) 2PN term, inverted
    c1, c2 = sp.symbols("c1 c2")
    ser = x * (1 + c1 * x + c2 * x**2)
    eq = sp.expand(ser**3 * (1 + (n - 3) * ser + (6 + sp.Rational(41, 4) * n + n**2) * ser**2) / x**3 - 1)
    s = sp.solve([eq.coeff(x, 1), eq.coeff(x, 2)], [c1, c2], dict=True)[0]
    t.zero("γ₁", s[c1] - (1 - n / 3))
    t.zero("γ₂", s[c2] - (1 - sp.Rational(65, 12) * n))
    # E/(Mν) = v²/2 − γ + (3/8)(1 − 3ν)v⁴ + ½(3 + ν)v²γ + ½γ² at v² = γ(1 + (ν − 3)γ)
    v2 = g * (1 + (n - 3) * g)
    E = v2 / 2 - g + sp.Rational(3, 8) * (1 - 3 * n) * v2**2 + (3 + n) * v2 * g / 2 + g**2 / 2
    E = sp.expand(E.subs(g, x * (1 + (1 - n / 3) * x)))
    t.zero("E at Newton", E.coeff(x, 1) + sp.Rational(1, 2))
    t.zero("E at 1PN", E.coeff(x, 2) + sp.Rational(1, 2) * (-sp.Rational(3, 4) - n / 12))


@check("PN-3", "The kit's TaylorT4 against the re-expansion", code=f"{PN}coefficients {PN}xdot {PN}separation")
def code(t):
    a = coefficients()
    L = sp.Symbol("L")
    f = sp.lambdify((X1, C1, C2, L), [c if k < 6 else c.subs({C1: 0, C2: 0}) for k, c in enumerate(a)], "mpmath")
    own = sp.lambdify((X1, C1, C2), OWN, "mpmath")
    R_ = t.rng
    rows = [[R_.uniform(0.2, 3), R_.uniform(0.2, 3), R_.uniform(-1, 1), R_.uniform(-1, 1), R_.uniform(0.005, 0.17)] for _ in range(60)]
    out = kitf("t4", rows)
    m1, m2, c1, c2, x = map(mp.mpf, rows[0])
    whole = abs(out[0][4] - f(m1 / (m1 + m2), c1, c2, mp.log(16 * x))[4]) < 1e-12
    if not whole:
        t.note("KNOWN OMISSION, found here: a₄ leaves out (1/16) Σ (mᵢ/M)²χᵢ², the 2PN flux from each spin's own field (as its source, "
               "Santamaría et al. 2010 eq. A3, does). At most 1/16 on an a₄ of 2 to 9; the numbers below are compared without it")
    for v, g in zip(rows, out):
        m1, m2, c1, c2, x = map(mp.mpf, v)
        M, n = m1 + m2, m1 * m2 / (m1 + m2)**2
        w = f(m1 / M, c1, c2, mp.log(16 * x))
        if not whole:
            w[4] -= own(m1 / M, c1, c2)
        for k in range(8):
            t.near(f"a{k}{v}", g[k], w[k], 3e-15, 1 + 4 * abs(w[k]) + (300 if k > 4 else 20))
        t.near(f"xdot{v}", g[8], mp.mpf(64) / 5 * n / M * x**5 * sum(w[k] * x**(mp.mpf(k) / 2) for k in range(8)), 3e-14)
        t.near(f"separation{v}", g[9], M / (x * (1 + (1 - n / 3) * x + (1 - 65 * n / 12) * x**2)), 1e-15)
