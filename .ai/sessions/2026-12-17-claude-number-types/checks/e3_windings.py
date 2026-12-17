"""E3. How fast precision is used up near the photon sphere (Schwarzschild, M = 1).
Exact bend of a light ray with impact parameter b = b_c (1 + delta), b_c = 3 sqrt(3) M:
  phi_total = 2 int_0^{u0} du / sqrt(1/b^2 - u^2 + 2 M u^3),  u0 = 1/r_min, alpha = phi_total - pi.
Claim (Darwin 1959; Bozza 2002, strong-deflection limit): alpha = -ln(delta) + const, so each extra winding
(alpha += 2 pi) needs delta smaller by exp(2 pi) = 535.5, i.e. log2(e^{2 pi}) = 9.06 bits of the impact
parameter per winding. Checked here at 60 digits."""
from mpmath import mp, mpf, sqrt, pi, quad, polyroots, log, re
mp.dps = 60
M = mpf(1); bc = 3*sqrt(3)*M
def bend(delta):
    b = bc*(1+delta)
    # turning point: largest root below 3M of 2M u^3 - u^2 + 1/b^2 = 0 ... smallest positive root u0 < 1/(3M)
    roots = sorted([r.real for r in polyroots([2*M, -1, 0, 1/b**2], maxsteps=200, extraprec=200) if abs(r.imag) < mpf(10)**-40])
    u0 = [r for r in roots if r > 0][0]
    # substitute u = u0 (1 - s^2) to remove the 1/sqrt endpoint singularity
    F = lambda u: 1/b**2 - u**2 + 2*M*u**3
    g = lambda s: 2*u0*s/sqrt(F(u0*(1-s**2)))
    phi = 2*quad(g, [0, mpf(10)**-12, mpf(10)**-6, mpf(10)**-3, 0.1, 1])
    return re(phi) - pi  # rounding at the turning point leaves an imaginary part of 1e-20 or less
prev = None
print(" delta        alpha(rad)   windings   d(alpha)/d(ln delta)")
for k in range(2, 31, 4):
    d = mpf(10)**-k
    a = bend(d)
    slope = "" if prev is None else mp.nstr((a-prev[1])/(log(d)-log(prev[0])), 8)
    print(f" 1e-{k:<3d}  {mp.nstr(a,12):>16}  {mp.nstr(a/(2*pi),6):>8}   {slope}")
    prev = (d, a)
print("bits per winding if the slope is -1:", mp.nstr(2*pi/log(2), 6))
