"""E1. Bit budgets: how many bits a fixed-point integer needs for a given range and resolution.
bits = ceil(log2(range / resolution)) + 1 sign bit where signed. Constants: CODATA 2018 / IAU."""
from mpmath import mp, mpf, log, ceil, sqrt, e
mp.dps = 40
yr = mpf(365.25)*86400            # Julian year, s
c = mpf(299792458)
tP = mpf('5.391247e-44'); lP = mpf('1.616255e-35')
def bits(r): return int(ceil(log(r, 2)))
rows = [
 ("time: age of universe (13.8 Gyr) in Planck ticks", mpf('13.8e9')*yr/tP),
 ("time: 1e100 yr in Planck ticks", mpf(10)**100*yr/tP),
 ("time: 1e100 yr in ns ticks", mpf(10)**100*yr/mpf('1e-9')),
 ("time: 1e100 yr in ms ticks", mpf(10)**100*yr/mpf('1e-3')),
 ("time: 1e1000 yr in Planck ticks", mpf(10)**1000*yr/tP),
 ("space: observable-universe radius (4.40e26 m) in Planck lengths", mpf('4.40e26')/lP),
 ("space: light travel over 1e100 yr in Planck lengths", c*mpf(10)**100*yr/lP),
 ("space: light travel over 1e100 yr in metres", c*mpf(10)**100*yr),
 ("space: Milky Way (1e21 m) in Planck lengths", mpf('1e21')/lP),
 ("space: 100 m warp bubble with Planck-thick wall, local", mpf(100)/lP),
]
for name, r in rows: print(f"{bits(r):6d} bits  {name}  (ratio {mp.nstr(r,4)})")
# what the SRKit widths reach
for n in (384, 512, 768, 1024):
    print(f"U{n}: Planck ticks reach {mp.nstr(mpf(2)**n*tP/yr,3)} yr; ns ticks reach {mp.nstr(mpf(2)**n*mpf('1e-9')/yr,3)} yr")
# de Sitter: proper distance grows as exp(H_L t). H_L = H0*sqrt(Omega_L)
H0 = mpf(67.66)*1000/mpf('3.0856775814913673e22')   # Planck 2018, s^-1
OL = mpf('0.6889')
HL = H0*sqrt(OL)
efolds = HL*mpf(10)**100*yr
print(f"1/H_Lambda = {mp.nstr(1/HL/yr/1e9,4)} Gyr; e-folds in 1e100 yr = {mp.nstr(efolds,4)}; "
      f"bits to write a proper distance positionally ~ {mp.nstr(efolds/log(2),3)}; "
      f"binary exponent needed ~ {mp.nstr(efolds/log(2),3)} vs MPFR max exponent 2^62-1 = {mp.nstr(mpf(2)**62,3)}")
