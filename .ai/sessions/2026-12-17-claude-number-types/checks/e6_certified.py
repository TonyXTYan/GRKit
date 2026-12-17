"""E6. A certified arrival decision in GR, and how f64 gets it wrong near a tick boundary.
Radial light in Schwarzschild (M = 1, geometrised units), Killing time from r1 out to r2:
    dt = (r2 - r1) + 2M ln((r2 - 2M)/(r1 - 2M))        (exact; e.g. MTW 25.x, or integrate dt/dr = 1/(1-2M/r))
Question asked of the clock: has light from r1 at tick 0 arrived at r2 by tick N?  (tick = 1 M of time)
r1, r2 are exact grid values (rationals). r2 is chosen so that the true dt exceeds N by about 2e-31:
the true answer is NO. Interval arithmetic (mpmath.iv, outward rounding) is evaluated at growing precision
until the enclosure no longer straddles N.
Why the refinement must end here: ln(q) for rational q != 1 is transcendental (Lindemann), so dt is never
exactly an integer. That guarantee is special to this closed form; for Kerr's elliptic integrals no such
theorem is known, so a real implementation needs a precision cap and a fixed tie rule."""
from fractions import Fraction as Q
from mpmath import mp, mpf, iv, log, findroot, floor
import math
M = 1; r1 = Q(3); N = 1000
mp.dps = 80
f = lambda r2: (r2 - r1.numerator) + 2*M*log((r2 - 2*M)/(mpf(r1.numerator) - 2*M)) - N
root = findroot(f, mpf(980))
# exact grid value of r2: root rounded *up* at 1e-30 resolution, so dt exceeds N by a hair
r2 = Q(int(mp.ceil(root*mpf(10)**30)), 10**30)
true_dt = (mpf(r2.numerator)/r2.denominator - 3) + 2*log((mpf(r2.numerator)/r2.denominator - 2)/1)
print(f"true dt - N = {mp.nstr(true_dt - N, 5)}  -> correct answer: not arrived by tick {N}")
# f64
r2f = r2.numerator / r2.denominator
dtf = (r2f - 3.0) + 2.0*math.log((r2f - 2.0)/1.0)
print(f"f64: dt - N = {dtf - N:.3e}  -> f64 says {'arrived' if dtf <= N else 'not arrived'}")
for bits in (53, 64, 80, 100, 128, 160):
    iv.prec = bits
    R2 = iv.mpf(r2.numerator)/r2.denominator
    dt = (R2 - 3) + 2*iv.log((R2 - 2)/1)
    lo, hi = mpf(dt.a.a), mpf(dt.b.b)
    verdict = "arrived (certified)" if hi <= N else ("NOT arrived (certified)" if lo > N else "straddles: refine")
    print(f"{bits:4d}-bit interval: [{mp.nstr(lo - N, 4)}, {mp.nstr(hi - N, 4)}] relative to N -> {verdict}")
