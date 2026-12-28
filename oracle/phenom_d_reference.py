#!/usr/bin/env python3
"""IMRPhenomD by its authors' own code, for crates/grkit-methods/tests/phenom.rs.

    pip install lalsuite && python3 oracle/phenom_d_reference.py > oracle/phenom_d_reference.csv

Each row: mass ratio, both spins, Mf, |h22| over f and its phase, in units of the total mass, by LALSimulation's
SimIMRPhenomDGenerateFD. That code was run, and nothing was taken from it: the crate's is written from the two papers. The
phase's constant and slope are free, so the test takes a straight line off the difference.
"""
import math

import lal
import lalsimulation as sim
import numpy as np

CASES = [(1, 0, 0), (1.22, 0.33, -0.44), (2, 0.6, 0.1), (3, 0.85, -0.85), (4, 0.5, 0.5), (8, -0.5, 0), (10, 0, 0),
         (10, 0.85, 0.85), (10, -0.85, 0.85), (1, 0.8, 0.8), (1, -0.85, -0.85), (18, 0.4, 0)]
SUNS = 60.0
M = SUNS * lal.MTSUN_SI
# seen face on h+ is the real part of h22 Y22, so half of it for each sign of the frequency; Y22 = sqrt(5/4 pi)
SCALE = 2 * 1e6 * lal.PC_SI / (SUNS * lal.MRSUN_SI) / M / math.sqrt(5 / (4 * math.pi))

print(f"# LALSimulation {sim.__version__}: ratio,chi1,chi2,Mf,amplitude,phase")
for q, c1, c2 in CASES:
    m1 = SUNS * q / (1 + q)
    df = 1 / 64
    h = sim.SimIMRPhenomDGenerateFD(0.0, 100.0, df, m1 * lal.MSUN_SI, (SUNS - m1) * lal.MSUN_SI, c1, c2, 8.0, 0.19 / M,
                                    1e6 * lal.PC_SI, None, sim.NoNRT_V)
    a = h.data.data
    # unwrapped from bin to bin, after taking off the slope that a shift in time makes
    k = np.arange(int(12 / df), int(0.18 / M / df))
    z = a[k]
    turn = np.angle(np.sum(np.exp(1j * np.angle(z[1:] * np.conj(z[:-1])))))
    z = z * np.exp(-1j * turn * (k - k[0]))
    p = -np.unwrap(np.angle(z))
    for i in np.unique(np.geomspace(1, len(k) - 1, 36).astype(int)):
        print(f"{q},{c1},{c2},{k[i] * df * M:.10g},{abs(a[k[i]]) * SCALE:.10g},{p[i]:.10g}")
