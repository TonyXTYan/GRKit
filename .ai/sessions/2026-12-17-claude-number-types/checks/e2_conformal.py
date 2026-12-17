"""E2. In flat LambdaCDM the future is finite in conformal time: the comoving event horizon
d_E = c * int_1^inf da / (a^2 H(a)) is finite, so comoving coordinates + conformal time need a bounded range
even for t -> infinity, while proper distances grow as exp(H_L t). Planck 2018 parameters."""
from mpmath import mp, mpf, quad, sqrt, inf
mp.dps = 30
c = mpf(299792458); Mpc = mpf('3.0856775814913673e22'); ly = mpf('9.4607304725808e15')
H0 = mpf(67.66)*1000/Mpc; Om = mpf('0.3111'); Or = mpf('9.1e-5'); OL = 1-Om-Or
H = lambda a: H0*sqrt(Or/a**4 + Om/a**3 + OL)
dE = c*quad(lambda a: 1/(a**2*H(a)), [1, 10, 1e3, inf])
dP = c*quad(lambda a: 1/(a**2*H(a)), [mpf('1e-12'), 1e-6, 1e-3, 1])   # particle horizon (past)
print(f"comoving event horizon (all of the future): {mp.nstr(dE/ly/1e9,4)} Gly")
print(f"comoving particle horizon (all of the past): {mp.nstr(dP/ly/1e9,4)} Gly")
# fraction of the total future conformal time still left after cosmic time t (de Sitter tail ~ exp(-H_L t))
HL = H0*sqrt(OL); yr = mpf(365.25)*86400
print(f"in the Lambda era the remaining conformal time falls as exp(-H_L t), 1/H_L = {mp.nstr(1/HL/yr/1e9,4)} Gyr:")
print("  after 1e100 yr the remaining conformal interval is exp(-5.7e89) of the present one: nothing left to resolve")
