"""Penrose and Kruskal chart maps: `grkit-bridges/diagrams.rs`."""
import mpmath as mp
import sympy as sp

from cas import check, kitf

DIA = "grkit-bridges/diagrams.rs:"
t, r, m, q, rp, rm = sp.symbols("t r m q r_p r_m", real=True)
M = sp.symbols("M", positive=True)


@check("DIA-1", "Minkowski's Penrose diamond: compactified null coordinates, and the line element",
       sympy=f"{DIA}minkowski_penrose {DIA}minkowski_from_penrose {DIA}compactify_null",
       code=f"{DIA}minkowski_penrose {DIA}minkowski_from_penrose")
def minkowski(t_):
    u, v = t - r, t + r
    up, vp = sp.atan(u), sp.atan(v)
    tp, rp_ = (vp + up) / 2, (vp - up) / 2
    # −dt² + dr² = −du dv, and du = (1+u²) dU′, so the conformal factor is (1+u²)(1+v²)
    t_.zero("T′ of the origin", tp.subs({t: 0, r: 0}))
    t_.zero("outgoing light from the origin", (tp - rp_).subs({t: 2, r: 2}))
    R = t_.rng
    rows = [[R.uniform(-8, 8), R.uniform(0, 8)] for _ in range(40)]
    for (tt, rr), o in zip(rows, kitf("bridge.minkowski", rows)):
        want_t = 0.5 * (mp.atan(tt + rr) + mp.atan(tt - rr))
        want_r = 0.5 * (mp.atan(tt + rr) - mp.atan(tt - rr))
        t_.near("T′", o[0], want_t, 1e-14, 1)
        t_.near("R′", o[1], want_r, 1e-14, 1)


@check("DIA-2", "Schwarzschild tortoise, Kruskal in every region, and the inverse",
       sympy=f"{DIA}tortoise_schwarzschild {DIA}schwarzschild_to_uv {DIA}kruskal_to_schwarzschild",
       code=f"{DIA}tortoise_schwarzschild {DIA}schwarzschild_to_uv {DIA}kruskal_to_schwarzschild {DIA}schwarzschild_penrose")
def schwarzschild(t_):
    rs = r + 2 * M * sp.log(r / (2 * M) - 1)  # exterior, r > 2M
    t_.zero("dr*/dr = 1/A", sp.simplify(sp.diff(rs, r) - 1 / (1 - 2 * M / r)))
    R = t_.rng
    rows = [[R.uniform(0.4, 2), R.uniform(2.2, 20)] for _ in range(30)]
    for (mm, rr), o in zip(rows, kitf("bridge.tortoise_s", rows)):
        want = rr + 2 * mm * mp.log(abs(rr / (2 * mm) - 1))
        t_.near("r*", o[0], want, 1e-13, 1 + abs(want))
    rows = [[1.0, R.uniform(-5, 5), R.uniform(2.2, 12), 1] for _ in range(20)]
    for (mm, tt, rr, _), o in zip(rows, kitf("bridge.uv", rows)):
        root = mp.sqrt(rr / (2 * mm) - 1)
        k = 0.25 / mm
        t_.near("U", o[0], -root * mp.exp((rr - tt) * k), 1e-12, 1 + abs(o[0]))
        t_.near("V", o[1], root * mp.exp((rr + tt) * k), 1e-12, 1 + abs(o[1]))
        back = kitf("bridge.inverse", [[mm, o[0], o[1]]])[0]
        t_.near("t back", back[0], tt, 1e-10, 1 + abs(tt))
        t_.near("r back", back[1], rr, 1e-12, rr)
        t_.true("region I", back[2] == 1)
    # large |t|: Penrose stays finite
    far = kitf("bridge.penrose_s", [[1.0, 4000.0, 10.0, 1]])[0]
    t_.true("Penrose finite at t = 4000 M", mp.isfinite(far[0]) and mp.isfinite(far[1]))


@check("DIA-3", "Tortoise coordinates of Reissner–Nordström and Kottler: the derivative is 1/A",
       sympy=f"{DIA}tortoise_rn {DIA}tortoise_kottler",
       code=f"{DIA}tortoise_rn {DIA}tortoise_kottler {DIA}kottler_horizons")
def tortoise(t_):
    rs = r + (rp**2 / (rp - rm)) * sp.log(r - rp) - (rm**2 / (rp - rm)) * sp.log(r - rm)  # r > r₊
    # 1/A = r² / ((r − r₊)(r − r₋))
    t_.zero("RN dr*/dr", sp.simplify(sp.diff(rs, r) - r**2 / ((r - rp) * (r - rm))))
    # extremal: r* = r + 2M ln(r − M) − M²/(r − M), A = (1 − M/r)²
    rs_x = r + 2 * M * sp.log(r - M) - M**2 / (r - M)
    t_.zero("extremal dr*/dr", sp.simplify(sp.diff(rs_x, r) - 1 / (1 - M / r) ** 2))
    R = t_.rng
    h = mp.mpf("1e-6")
    for mm, qq, rr in [(1.0, 0.5, 3.0), (1.0, 0.5, 0.2), (1.0, 1.0, 2.0), (1.0, 1.3, 0.7)]:
        got = kitf("bridge.tortoise_rn", [[mm, qq, rr]])[0][0]
        a = 1 - 2 * mm / rr + qq * qq / (rr * rr)
        num = (mp.mpf(kitf("bridge.tortoise_rn", [[mm, qq, float(rr + 1e-6)]])[0][0])
               - mp.mpf(kitf("bridge.tortoise_rn", [[mm, qq, float(rr - 1e-6)]])[0][0])) / (2 * h)
        t_.near(f"RN slope {rr}", num, 1 / a, 2e-5, abs(1 / a))
        t_.true("RN finite", mp.isfinite(got))
    # Kottler AdS horizon solves A = 0; SdS horizons match the crate
    rh = kitf("bridge.kottler_h", [[1.0, -0.03]])[0]
    Aads = 1 - 2 / rh[0] - (-0.03) * rh[0] ** 2 / 3
    t_.near("AdS A(r_h)", Aads, 0, 1e-12, 1)
    rb, rc = kitf("bridge.kottler_h", [[1.0, 0.01]])[0]
    t_.true("SdS order", rb < rc)
    rr = 0.5 * (rb + rc)
    a = 1 - 2 / rr - 0.01 * rr ** 2 / 3
    num = (mp.mpf(kitf("bridge.tortoise_k", [[1.0, 0.01, float(rr + 1e-6)]])[0][0])
           - mp.mpf(kitf("bridge.tortoise_k", [[1.0, 0.01, float(rr - 1e-6)]])[0][0])) / (2 * h)
    t_.near("Kottler slope", num, 1 / a, 3e-5, abs(1 / a))


@check("DIA-4", "Collapse: the surface reaches r = 2M at finite proper time, on the future horizon",
       sympy=f"{DIA}collapse_surface {DIA}collapse_horizon_eta",
       code=f"{DIA}collapse_surface")
def collapse(t_):
    Rmax = sp.symbols("R", positive=True)
    eta = sp.symbols("eta", positive=True)
    rr = Rmax * sp.cos(eta / 2) ** 2
    t_.zero("cycloid radius", sp.simplify(rr - Rmax * (1 + sp.cos(eta)) / 2))
    # η_h: tan(η/2) = α, r = 2M when R = 2M(1+α²)
    alpha = sp.symbols("alpha", positive=True)
    t_.zero("horizon radius", (Rmax * sp.cos(eta / 2) ** 2).subs({eta: 2 * sp.atan(alpha), Rmax: 2 * M * (1 + alpha**2)}) - 2 * M)
    row = kitf("bridge.collapse", [[1.0, 10.0, 0.0]])[0]
    t_.near("starts at r_max", row[1], 10.0, 1e-14)
    # horizon eta
    alpha = mp.sqrt(10 / 2 - 1)
    eta_h = 2 * mp.atan(alpha)
    row = kitf("bridge.collapse", [[1.0, 10.0, float(eta_h)]])[0]
    t_.near("r at horizon", row[1], 2.0, 1e-12)
    t_.near("U at horizon", row[2], 0.0, 1e-12, 1)
    t_.true("finite tau", mp.isfinite(row[0]) and row[0] > 0)
