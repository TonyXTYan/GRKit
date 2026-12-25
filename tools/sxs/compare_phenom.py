"""Hold the labs' merger signal (IMRPhenomD, crates/grkit-methods/src/phenom_d.rs) against simulations of the SXS collaboration.

For each run: the mismatch of the (2, 2) modes over the last eight rounds before the peak and 50 M after it, all frequencies counting the same, best over
time and phase; the greatest difference in phase up to 20 M after the peak; the remnant against the fits; and how much of the energy in waves over that
stretch the (2, +-2) modes carry.

Run (needs Node, and: pip install sxs h5py scipy):
    labs/tools/build_wasm.sh && python tools/sxs/compare_phenom.py CACHE_DIR
Downloads about 1 GB from Zenodo the first time (CC BY 4.0), one file after the other, because Zenodo asks for that.
"""
import json
import os
import subprocess
import sys
import urllib.request
import warnings

import numpy as np
import sxs
from scipy.interpolate import CubicSpline

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
# SXS:BBH number: Zenodo record
RUNS = {
    "0180": 13159590, "0305": 13182440,
    "0154": 13165899, "0155": 13165811, "0045": 13167304, "0036": 13167178, "0056": 13165791, "0169": 13167391,
    "0166": 13167344, "1107": 13154391, "0063": 13167443, "1419": 13157891, "0303": 13181486,
}
FILES = ["Strain_N2.h5", "Strain_N2.json", "metadata.json"]
ROUNDS = 8


def fetch(cache, name, record):
    d = os.path.join(cache, name)
    os.makedirs(d, exist_ok=True)
    missing = [f for f in FILES if not os.path.exists(os.path.join(d, f))]
    if missing:
        with urllib.request.urlopen(f"https://zenodo.org/api/records/{record}/files") as r:
            keys = [e["key"] for e in json.load(r)["entries"]]
        lev = max(k.split(":")[0] for k in keys if k.startswith("Lev") and k.endswith("Strain_N2.h5"))
        for f in missing:
            urllib.request.urlretrieve(f"https://zenodo.org/api/records/{record}/files/{lev}:{f}/content", os.path.join(d, f))
    return d


def compare(d):
    meta = json.load(open(os.path.join(d, "metadata.json")))
    m1, m2 = meta["reference_mass1"], meta["reference_mass2"]
    c1, c2 = meta["reference_dimensionless_spin1"][2], meta["reference_dimensionless_spin2"][2]
    if m1 < m2:
        m1, m2, c1, c2 = m2, m1, c2, c1
    ratio = max(m1 / m2, 1.0)
    w = sxs.load(os.path.join(d, "Strain_N2.h5"))
    w = w[int(np.searchsorted(w.t, meta["reference_time"])):]
    t, h = np.asarray(w.t), w[:, w.index(2, 2)].ndarray
    amp, psi = np.abs(h), -np.unwrap(np.angle(h))
    peak = amp.argmax()
    start = max(t[np.searchsorted(psi, psi[peak] - 4 * np.pi * ROUNDS)] - t[peak], t[0] - t[peak] + 1)
    out = subprocess.run(["node", os.path.join(HERE, "phenom_signal.mjs"), *(repr(float(v)) for v in (ratio, c1, c2)), str(ROUNDS + 2)], capture_output=True, text=True, check=True)
    own = json.loads(out.stdout)
    s = np.linspace(own["start"], own["end"], len(own["amp"]))
    a, p = CubicSpline(s, own["amp"]), CubicSpline(s, own["psi"])
    x = np.arange(start, 50, 0.5)
    nr = CubicSpline(t - t[peak], amp)(x) * np.exp(-1j * CubicSpline(t - t[peak], psi)(x))

    def fit(shift):
        model = a(x + shift) * np.exp(-1j * p(x + shift))
        over = np.vdot(model, nr)
        return 1 - abs(over) / np.linalg.norm(model) / np.linalg.norm(nr), shift, model * over / abs(over)

    best = min((fit(v) for v in np.arange(-12, 12, 0.5)), key=lambda b: b[0])
    best = min((fit(v) for v in np.arange(best[1] - 0.6, best[1] + 0.6, 0.02)), key=lambda b: b[0])
    late = x < 20
    phase = np.abs(np.angle(best[2] / nr))[late].max()
    # the energy of each mode, r^2 |dh/dt|^2 / 16 pi, all with l <= 8
    k = (t - t[peak] > start) & (t - t[peak] < 60)
    rate = np.abs(np.gradient(w.ndarray[k], t[k], axis=0)) ** 2
    parts = np.trapezoid(rate, t[k], axis=0)
    lead = sum(parts[w.index(2, m)] for m in (2, -2)) / parts.sum()
    total = m1 + m2
    return ratio, c1, c2, best[0], phase, meta["remnant_mass"] / total, own["mass"], meta["remnant_dimensionless_spin"][2], own["chi"], lead


def main(cache):
    print("run    mass ratio  spins            mismatch  phase, rad  remnant's mass, and the fit  its spin, and the fit  energy in (2, 2)")
    for name, record in RUNS.items():
        q, c1, c2, miss, phase, m, mf, c, cf, lead = compare(fetch(cache, name, record))
        print(f"{name}   {q:5.2f}      {c1:+.2f} {c2:+.2f}     {miss:.1e}   {phase:.2f}        {m:.4f}  {mf:.4f}               {c:+.4f}  {cf:+.4f}        {100 * lead:.1f}%", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
