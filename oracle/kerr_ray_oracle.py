#!/usr/bin/env python3
"""Independent mpmath oracle for the Kerr pixel rays of grkit-render (crates/grkit-render/src/kerr/ray.rs).

Each ray is integrated without elliptic functions: the Mino time G and the radial azimuth integral by mpmath
quadrature over r (turning points handled by r = r4 + t^2), the polar motion by mpmath's Taylor ODE solver on
u'' = U'(u)/2 with U(u) = eta(1-u^2) + a^2 u^2 (1-u^2) - lambda^2 u^2, carrying Phi' = lambda/(1-u^2).
30 significant digits. Writes crates/grkit-render/tests/kerr_ray_ref.txt.
"""
import mpmath as mp, random, sys
mp.mp.dps = 30

def consts(a, ro, th, d):
    a, ro, th = mp.mpf(a), mp.mpf(ro), mp.mpf(th)
    s, u = mp.sin(th), mp.cos(th)
    sig = ro**2 + a**2*u**2; dl = ro**2 - 2*ro + a**2
    big = (ro**2 + a**2)**2 - a**2*dl*s**2
    al = mp.sqrt(sig*dl/big); om = 2*a*ro/big; vp = mp.sqrt(big/sig)*s
    dr, dt, dp = [mp.mpf(x) for x in d]
    E = al - om*vp*dp
    lam = -vp*dp/E
    q = -mp.sqrt(sig)*dt/E
    eta = q**2 + u**2*(lam**2/s**2 - a**2)
    return E, lam, q, eta, s, u

def ray_escapes(a, ro, th, d):
    E, lam, q, eta, s, u0 = consts(a, ro, th, d)
    if E <= 0: return False
    a = mp.mpf(a); A = a**2 - eta - lam**2; B = 2*(eta + (lam - a)**2); C = -a**2*eta
    rs = mp.polyroots([1, 0, A, B, C], maxsteps=200, extraprec=200)
    reals = sorted([mp.re(r) for r in rs if abs(mp.im(r)) < mp.mpf(10)**-20])
    rp = 1 + mp.sqrt(1 - a**2); rmax = reals[-1] if reals else None; tol = mp.mpf(10)**-12*ro
    if d[0] >= 0: return not (rmax is not None and rmax > ro + tol)
    return rmax is not None and rp < rmax <= ro + tol

def ray(a, ro, th, d):
    E, lam, q, eta, s, u0 = consts(a, ro, th, d)
    a = mp.mpf(a); ro = mp.mpf(ro)
    if E <= 0: return None
    A = a**2 - eta - lam**2; B = 2*(eta + (lam - a)**2); C = -a**2*eta
    rs = mp.polyroots([1, 0, A, B, C], maxsteps=200, extraprec=200)
    reals = sorted([mp.re(r) for r in rs if abs(mp.im(r)) < mp.mpf(10)**-20])
    rp = 1 + mp.sqrt(1 - a**2)
    rmax = reals[-1] if reals else None
    tol = mp.mpf(10)**-12*ro
    if d[0] >= 0:
        if rmax is not None and rmax > ro + tol: return None
        turn = False; lo = ro
    else:
        if rmax is not None and rp < rmax <= ro + tol: turn = True; lo = min(rmax, ro)
        else: return None
    R = lambda r: r**4 + A*r**2 + B*r + C
    f = lambda r: a*(2*r - a*lam)/(r**2 - 2*r + a**2)
    brk = [mp.re(r) for r in rs if abs(mp.im(r)) >= mp.mpf(10)**-20 and mp.re(r) > lo]
    def from_(lo_, g):
        pts = [lo_] + sorted(brk) + [mp.inf]
        return mp.quad(lambda r: g(r)/mp.sqrt(R(r)), pts)
    if turn:
        r4 = lo
        rest = lambda r: ((r + r4)*r + (A + r4**2))*r + (B + A*r4 + r4**3)  # R(r)/(r - r4), synthetic division
        others = sorted([x for x in reals if x < r4])
        gap = (r4 - others[-1]) if others else mp.mpf(1)
        seg = lambda g, top: mp.quad(lambda t: 2*g(r4 + t**2)/mp.sqrt(rest(r4 + t**2)), [0] + [t for t in (mp.sqrt(gap), 10*mp.sqrt(gap)) if t < mp.sqrt(top - r4)] + [mp.sqrt(top - r4)])
        X = r4 + 1
        G = seg(lambda r: 1, ro) + seg(lambda r: 1, X) + from_(X, lambda r: 1)
        PR = seg(f, ro) + seg(f, X) + from_(X, f)
    else:
        G = from_(ro, lambda r: 1); PR = from_(ro, f)
    G, PR = mp.re(G), mp.re(PR)
    U = lambda uu: eta*(1 - uu**2) + a**2*uu**2*(1 - uu**2) - lam**2*uu**2
    dU = lambda uu: -2*eta*uu + a**2*(2*uu - 4*uu**3) - 2*lam**2*uu
    up0 = s*q
    sol = mp.odefun(lambda t, y: [y[1], dU(y[0])/2, lam/(1 - y[0]**2)], 0, [u0, up0, mp.mpf(0)], tol=mp.mpf(10)**-24)
    y = sol(G)
    return lam, eta, G, y[0], PR, y[2]

def main():
    random.seed(2026)
    out = ["# a r_o theta_o d_r d_theta d_phi | captured(0/1) lambda eta G u_end phi_r phi_t ; mpmath 30 digits, oracle/kerr_ray_oracle.py"]
    cases = []
    for a in [0.0, 0.5, 0.9, 0.998]:
        for ro in [6.0, 15.0, 60.0, 500.0]:
            for _ in range(4):
                th = random.uniform(0.05, mp.pi - 0.05)
                v = [random.gauss(0, 1) for _ in range(3)]; n = sum(x*x for x in v)**0.5
                d = [x/n for x in v]
                if ro >= 60: d[0] = -abs(d[0])*4; n = sum(x*x for x in d)**0.5; d = [x/n for x in d]
                cases.append((a, ro, float(th), d))
    # vortical rays (eta < 0) from cameras near the axis
    for _ in range(8):
        a = random.choice([0.5, 0.9, 0.998]); ro = random.uniform(2.6, 5.0)
        th = random.uniform(0.05, 0.35); th = th if random.random() < 0.5 else float(mp.pi) - th
        d = [random.choice([-1, 1])*random.uniform(0.3, 1), random.uniform(-0.02, 0.02), random.uniform(-0.1, 0.1)]
        n = sum(x*x for x in d)**0.5; cases.append((a, ro, th, [x/n for x in d]))
    # lambda = 0 rays (they cross the axis)
    for _ in range(6):
        a = random.choice([0.0, 0.6, 0.95]); ro = random.choice([8.0, 40.0])
        th = random.uniform(0.2, 2.9); t = random.uniform(0, 2*float(mp.pi))
        cases.append((a, ro, th, [-abs(mp.cos(t))*0 - 0.9 if random.random()<0.5 else 0.4, float(mp.sin(t)), 0.0]))
        d = cases[-1][3]; n = sum(x*x for x in d)**0.5; cases[-1] = (a, ro, th, [float(x/n) for x in d])
    # near-critical rays: bisect the shadow edge along a pixel line, then step outside by 10^-k
    def dline(t, psi):
        return [-float(mp.cos(t)), float(mp.sin(t)*mp.cos(psi)), float(mp.sin(t)*mp.sin(psi))]
    for (a, ro, th, psi) in [(0.0, 20.0, 1.2, 0.7), (0.9, 30.0, 1.4, 0.0), (0.9, 30.0, 1.4, float(mp.pi)), (0.998, 15.0, 0.6, 2.0), (0.7, 60.0, 2.5, 4.0)]:
        lo_t, hi_t = 0.0, 1.5
        for _ in range(55):
            mid = 0.5*(lo_t + hi_t)
            if ray_escapes(a, ro, th, dline(mid, psi)): hi_t = mid
            else: lo_t = mid
        for k in [2, 4, 7, 10]:
            cases.append((a, ro, th, dline(hi_t + 10.0**-k, psi)))
    for (a, ro, th, d) in cases:
        r = ray(a, ro, th, d)
        head = " ".join(repr(float(x)) for x in [a, ro, th] + d)
        if r is None:
            out.append(head + " 1 0 0 0 0 0 0")
        else:
            out.append(head + " 0 " + " ".join(repr(float(x)) for x in r))
        print(out[-1], file=sys.stderr)
    open("crates/grkit-render/tests/kerr_ray_ref.txt", "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    main()
