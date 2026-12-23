"""Judge a sample of Kerr disc crossings (results/disc_sample.csv) against mpmath at 40 digits: the radial integral
from R(r) itself, by quadrature, no elliptic functions. Run from bench/numerics after roots_orbit."""
import csv
from mpmath import mp, mpf, quad, sqrt, findroot, inf
mp.dps = 40
worst = {}
rows = list(csv.DictReader(open('results/disc_sample.csv')))[:120]
for w in rows:
    a, lam, eta, g = (mpf(float(w[k])) for k in ('a', 'lambda', 'eta', 'target'))
    A, B, C = a*a - eta - lam*lam, 2*(eta + (lam - a)**2), -a*a*eta
    R = lambda r: ((r*r + A)*r + B)*r + C
    r0 = mpf(float(w['bisect']))
    # one Newton step from the f64 answer is exact to about its square
    G = quad(lambda x: 1/sqrt(1 + A*x*x + B*x**3 + C*x**4), [0, 1/r0/4, 1/r0/2, 1/r0])
    slope = 1/sqrt(1 + A/r0**2 + B/r0**3 + C/r0**4)
    x = 1/r0 - (G - g)/slope
    r = 1/x
    # the integral itself is known only to the rounding of its target: an ulp of g over the slope
    unit = mpf(2)**-52 * g * slope**-1 * r
    for k in ('bisect', 'newton', 'closed', 'closed_newton'):
        e = abs(mpf(float(w[k])) - r)/r
        u = worst.setdefault(k, [mpf(0), mpf(0)])
        u[0] = max(u[0], e); u[1] = max(u[1], e/unit)
for k, (e, u) in worst.items():
    print(f'{k:14s} worst relative error {float(e):.2e}, in units of the target\'s own rounding {float(u):.1f}  ({len(rows)} rays)')
