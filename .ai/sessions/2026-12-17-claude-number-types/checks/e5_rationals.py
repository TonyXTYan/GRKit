"""E5. Exact rationals under time stepping. A geodesic integrator applies a nonlinear map each step; with exact
rationals the size of numerator and denominator multiplies by the map's degree every step.
(a) Linear oscillator, leapfrog with h = 1/10: bits grow linearly in the number of steps.
(b) Henon-Heiles (polynomial force of degree 2, the simplest nonlinear Hamiltonian), same leapfrog: bits roughly
    double each step, so 40 steps would need ~5e13 bits. (Square roots, which every metric with a horizon
    needs, are not rational at all.)"""
from fractions import Fraction as Q
def bits(q): return q.numerator.bit_length() + q.denominator.bit_length()
h = Q(1, 10)
def leap(x, y, px, py, fx, fy):
    ax, ay = fx(x, y), fy(x, y)
    px += h/2*ax; py += h/2*ay
    x += h*px; y += h*py
    ax, ay = fx(x, y), fy(x, y)
    px += h/2*ax; py += h/2*ay
    return x, y, px, py
lin = (lambda x, y: -x, lambda x, y: -y)
hh  = (lambda x, y: -x - 2*x*y, lambda x, y: -y - x*x + y*y)
for name, (fx, fy) in (("linear", lin), ("Henon-Heiles", hh)):
    s = (Q(1, 10), Q(0), Q(0), Q(1, 7))
    out = []
    for n in range(1, 13):
        s = leap(*s, fx, fy)
        out.append(f"{n}:{max(bits(v) for v in s)}")
    print(f"{name:13s} bits of the largest coordinate after n steps: " + " ".join(out))
