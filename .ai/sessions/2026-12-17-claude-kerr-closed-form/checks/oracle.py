"""Independent oracle for the closed-form Kerr orbit (grkit-prec kerr_cf).

Integrates the second-order Mino-time equations (d²r/dλ² = R'(r)/2, d²z/dλ² = Z'(z)/2, dt/dλ, dφ/dλ)
with mpmath's Taylor-series ODE solver at 60 digits, from the true pericentre r₂ (mpmath polyroots) on the
equator, t = φ = 0. No elliptic functions are used, so it checks the closed form independently.
Constants are the f64 values of grkit-prec's ORBIT (a = 0.9 as the f64 0.9). Output: for each λ (an f64),
r, z, t, φ as sign and hex of round(|x|·2^200).
"""
from mpmath import mp, mpf, sqrt, odefun, polyroots, polyval, nint
mp.dps = 60
a = mpf(0.9); E = mpf(0.9416437460366555); L = mpf(2.6986351151957764); Q = mpf(2.4504885070714595)
cs = [E*E-1, 2, a*a*(E*E-1)-L*L-Q, 2*((L-a*E)**2+Q), -a*a*Q]
r1, r2, r3, r4 = sorted([t.real for t in polyroots(cs, maxsteps=400, extraprec=400)], reverse=True)
beta = a*a*(1-E*E); C = Q+L*L+beta
def P(r): return E*(r*r+a*a)-a*L
def rhs(lam, y):
    r, z, t, ph, pr, pz = y
    D = r*r-2*r+a*a; s2 = 1-z*z
    return [pr, pz, (r*r+a*a)*P(r)/D-a*a*E*s2+a*L, a*P(r)/D-a*E+L/s2,
            polyval([4*cs[0], 3*cs[1], 2*cs[2], cs[3]], r)/2, (4*beta*z**3-2*C*z)/2]
f = odefun(rhs, 0, [r2, mpf(0), mpf(0), mpf(0), mpf(0), sqrt(Q)])
print('# r1 r2 r3 r4 =', [mp.nstr(x, 40) for x in (r1, r2, r3, r4)])
for lam in [0.7, 2.0, 4.1, 6.3, 9.9]:
    y = f(mpf(lam))
    row = []
    for v in y[:4]:
        n = int(nint(abs(v)*mpf(2)**200))
        row.append(('-' if v < 0 else '+') + format(n, 'x'))
    print(repr(lam), ' '.join(row))
