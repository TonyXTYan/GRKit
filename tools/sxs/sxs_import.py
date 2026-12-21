"""Import a few SXS binary-black-hole runs into GRKit as small, checked data files.

Downloads the catalogue files from Zenodo (CC-BY 4.0), keeps the modes, horizon tracks and metadata the merger demo
needs, downsampled, and checks them:

  * remnant spin and radiated energy against the fits of Husa et al. 2016 (arXiv:1508.07250, eqs. 3.6-3.8);
  * the (2,2) ringdown frequency against the Kerr quasi-normal mode of the remnant (Leaver's method, `qnm` package);
  * the energy radiated in the waveform (all modes, l <= 8) against the drop from the ADM energy to the remnant mass;
  * the kick from the waveform's momentum flux against the remnant velocity in the metadata;
  * every number again on the next-lower resolution, as an error estimate.

Run (needs: pip install sxs qnm h5py scipy):
    python tools/sxs/sxs_import.py CACHE_DIR crates/grkit-methods/data/sxs
"""
import json
import os
import sys
import urllib.request
import warnings

import h5py
import numpy as np
import qnm
import sxs

warnings.filterwarnings("ignore")

RUNS = [
    # (SXS id, Zenodo record, levels: best first, then the comparison level, modes kept (m > 0))
    # Equal masses without spin: odd-m modes vanish by symmetry (only numerical noise), so they are not kept.
    ("SXS:BBH:0180", 13159590, ["Lev4", "Lev3"], [(2, 2), (3, 2), (4, 4), (4, 2)]),
    ("SXS:BBH:0305", 13182440, ["Lev6", "Lev5"], [(2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (4, 3)]),
]
FILES = ["Strain_N2.h5", "Strain_N2.json", "Horizons.h5", "metadata.json"]


def fetch(cache, record, lev):
    d = os.path.join(cache, str(record), lev)
    os.makedirs(d, exist_ok=True)
    for f in FILES:
        p = os.path.join(d, f)
        if not os.path.exists(p):
            url = f"https://zenodo.org/api/records/{record}/files/{lev}:{f}/content"
            urllib.request.urlretrieve(url, p)
    return d


def husa_fits(m1, m2, chi1, chi2):
    """Final spin (eq. 3.6) and radiated energy over initial mass (eqs. 3.7-3.8), Husa et al. 2016."""
    eta = m1 * m2 / (m1 + m2) ** 2
    s = (m1**2 * chi1 + m2**2 * chi2) / (m1 + m2) ** 2
    a = (s + 2 * np.sqrt(3) * eta - 4.399 * eta**2 + 9.397 * eta**3 - 13.181 * eta**4
         + (-0.085 * s + 0.102 * s**2 - 1.355 * s**3 - 0.868 * s**4) * eta
         + (-5.837 * s - 2.097 * s**2 + 4.109 * s**3 + 2.064 * s**4) * eta**2)
    sh = s / (1 - 2 * eta)
    ens = 0.0559745 * eta + 0.580951 * eta**2 - 0.960673 * eta**3 + 3.35241 * eta**4
    erad = ens * (1 + sh * (-0.00303023 - 2.00661 * eta + 7.70506 * eta**2)) / (
        1 + sh * (-0.67144 - 1.47569 * eta + 7.30468 * eta**2))
    return a, erad


def ringdown_fit(t, h, t0, t1):
    """Least-squares fit of ln h = ln A - i w t on [t0, t1]: one damped mode. Returns w (Re > 0, Im < 0)."""
    k = (t >= t0) & (t <= t1)
    tt, hh = t[k], h[k]
    lnh = np.log(np.abs(hh)) + 1j * np.unwrap(np.angle(hh))
    slope = np.polyfit(tt, lnh.real, 1)[0] + 1j * np.polyfit(tt, lnh.imag, 1)[0]
    return 1j * slope  # ln h = c - i w t  =>  w = i d(ln h)/dt


def analyse(d, meta):
    w = sxs.load(os.path.join(d, "Strain_N2.h5"))
    t_relax = meta["reference_time"]
    w = w[int(np.searchsorted(w.t, t_relax)):]
    t_peak = w.max_norm_time()
    # Radiated energy and momentum from the waveform after relaxation.
    e_flux = np.asarray(w.energy_flux())
    e_rad = float(np.trapezoid(e_flux, w.t))
    p_flux = np.asarray(w.momentum_flux())
    p_rad = np.array([np.trapezoid(p_flux[:, i], w.t) for i in range(3)])
    h22 = w[:, w.index(2, 2)].ndarray
    mf = meta["remnant_mass"]
    chif = float(np.linalg.norm(meta["remnant_dimensionless_spin"]))
    q220 = qnm.modes_cache(s=-2, l=2, m=2, n=0)(a=chif)[0] / mf  # e^{-i w t}, Im w < 0
    fits = {}
    for t0 in (10.0, 15.0, 20.0, 25.0, 30.0, 35.0):
        wf = ringdown_fit(w.t, h22, t_peak + t0, t_peak + 70.0)
        fits[t0] = wf
    return w, t_peak, e_rad, p_rad, q220, fits, chif


def resample(w, t_peak):
    """Times: about 0.2 rad of (2,2) phase per step, at most 10 M, to t_peak + 120 M."""
    h22 = w[:, w.index(2, 2)].ndarray
    ph = np.unwrap(np.angle(h22))
    om = np.abs(np.gradient(ph, w.t))
    ts = [w.t[0]]
    t_end = min(w.t[-1], t_peak + 120.0)
    while ts[-1] < t_end:
        o = np.interp(ts[-1], w.t, om)
        ts.append(min(ts[-1] + min(10.0, 0.2 / max(o, 1e-6)), t_end))
    return np.array(ts)


def cubic4(xs, ys, x):
    """The interpolation the Rust side uses: Lagrange cubic through the four nearest samples."""
    i = np.clip(np.searchsorted(xs, x) - 2, 0, len(xs) - 4)
    out = np.empty_like(x)
    for k, (ii, xx) in enumerate(zip(i, x)):
        X, Y = xs[ii:ii + 4], ys[ii:ii + 4]
        s = 0.0
        for a in range(4):
            l = 1.0
            for b in range(4):
                if a != b:
                    l *= (xx - X[b]) / (X[a] - X[b])
            s += Y[a] * l
        out[k] = s
    return out


def main(cache, out):
    os.makedirs(out, exist_ok=True)
    report = []
    for sid, rec, levs, MODES in RUNS:
        res = {}
        for lev in levs:
            d = fetch(cache, rec, lev)
            meta = json.load(open(os.path.join(d, "metadata.json")))
            res[lev] = (d, meta) + analyse(d, meta)
        best, low = levs
        d, meta, w, t_peak, e_rad, p_rad, q220, fits, chif = res[best]
        m1, m2 = meta["reference_mass1"], meta["reference_mass2"]
        chi1, chi2 = meta["reference_dimensionless_spin1"][2], meta["reference_dimensionless_spin2"][2]
        a_fit, erad_fit = husa_fits(m1, m2, chi1, chi2)
        mi = m1 + m2
        lo = res[low]
        # Downsampled modes (m > 0; non-precessing, so h_{l,-m} = (-1)^l conj(h_{lm})).
        ts = resample(w, t_peak)
        cols = ["t"]
        data = [ts]
        interp_err = {}
        for (l, m) in MODES:
            h = w[:, w.index(l, m)].ndarray
            amp, ph = np.abs(h), np.unwrap(np.angle(h))
            a_s, p_s = np.interp(ts, w.t, amp), np.interp(ts, w.t, ph)
            # sample exactly (the grid is coarser than the data; take the data's own values by cubic spline)
            from scipy.interpolate import CubicSpline
            a_s, p_s = CubicSpline(w.t, amp)(ts), CubicSpline(w.t, ph)(ts)
            cols += [f"amp_{l}{m}", f"phase_{l}{m}"]
            data += [a_s, p_s]
            # how well the 4-point cubic recovers the original samples (complex relative to the peak amplitude)
            sel = w.t <= ts[-1]
            back = cubic4(ts, a_s, w.t[sel]) * np.exp(1j * cubic4(ts, p_s, w.t[sel]))
            interp_err[f"{l}{m}"] = float(np.max(np.abs(back - h[sel])) / np.max(amp))
        hd = w.dot
        e_kept = 0.0
        for (l, m) in MODES:
            hdl = hd[:, hd.index(l, m)].ndarray
            e_kept += 2.0 * np.trapezoid(np.abs(hdl) ** 2, w.t) / (16 * np.pi)
        arr = np.array(data).T
        stem = sid.replace(":", "_")
        with open(os.path.join(out, stem + "_modes.csv"), "w") as f:
            f.write(",".join(cols) + "\n")
            for row in arr:
                f.write(",".join(f"{v:.9g}" for v in row) + "\n")
        # Horizon tracks (simulation coordinate time; gauge-dependent coordinates).
        hz = h5py.File(os.path.join(d, "Horizons.h5"))
        tracks = {}
        for ah in ("AhA", "AhB", "AhC"):
            c = hz[f"{ah}.dir/CoordCenterInertial.dat"][:]
            mm = hz[f"{ah}.dir/ChristodoulouMass.dat"][:]
            ch = hz[f"{ah}.dir/chiInertial.dat"][:]
            c = c[c[:, 0] >= (meta["reference_time"] if ah != "AhC" else 0)]
            keep = [0]
            # about 0.15 rad of orbital angle per sample (at most 20 M apart), every 2 M for the common horizon
            ang = np.unwrap(np.arctan2(c[:, 2], c[:, 1]))
            for i in range(1, len(c)):
                dt = c[i, 0] - c[keep[-1], 0]
                big = abs(ang[i] - ang[keep[-1]]) >= 0.15 or dt >= 20.0
                if (ah == "AhC" and dt >= 2.0) or (ah != "AhC" and big) or i == len(c) - 1:
                    keep.append(i)
            c = c[keep]
            tracks[ah] = (c, mm, ch)
        with open(os.path.join(out, stem + "_horizons.csv"), "w") as f:
            f.write("horizon,t,x,y,z,mass,chi_z\n")
            for ah, (c, mm, ch) in tracks.items():
                for row in c:
                    mass = np.interp(row[0], mm[:, 0], mm[:, 1])
                    cz = np.interp(row[0], ch[:, 0], ch[:, 3])
                    f.write(f"{ah}," + ",".join(f"{v:.9g}" for v in row) + f",{mass:.9g},{cz:.9g}\n")
        fit = fits[20.0]
        rec = {
            "id": sid,
            "doi": f"10.5281/zenodo.{rec}",
            "zenodo_record": rec,
            "licence": "CC-BY-4.0",
            "attribution": "SXS Collaboration, SXS catalogue of binary black-hole simulations (SpEC); data downsampled for GRKit",
            "simulation_name": meta["simulation_name"],
            "level": best,
            "comparison_level": low,
            "extrapolation": "N2",
            "units": "geometric, total mass at the reference time = m1 + m2",
            "reference_time": meta["reference_time"],
            "mass1": m1, "mass2": m2, "chi1_z": chi1, "chi2_z": chi2,
            "eccentricity": meta["reference_eccentricity"],
            "number_of_orbits": meta["number_of_orbits"],
            "initial_adm_energy": meta["initial_ADM_energy"],
            "common_horizon_time": meta["common_horizon_time"],
            "remnant_mass": meta["remnant_mass"],
            "remnant_chi": chif,
            "remnant_velocity": meta["remnant_velocity"],
            "t_peak": t_peak,
            "modes": [f"{l}{m}" for l, m in MODES],
            "checks": {
                "e_rad_waveform_l_le_8": e_rad,
                "e_rad_waveform_lower_level": lo[4],
                "e_rad_kept_modes": float(e_kept),
                "adm_minus_remnant": meta["initial_ADM_energy"] - meta["remnant_mass"],
                "husa2016_final_spin": a_fit,
                "husa2016_e_rad_from_infinity": erad_fit * mi,
                "one_minus_remnant_over_mi": mi - meta["remnant_mass"],
                "kick_from_waveform": list(map(float, -p_rad / meta["remnant_mass"])),
                "qnm_220_leaver": [q220.real, q220.imag],
                "qnm_220_package": f"qnm {qnm.__version__} (Leaver continued fraction)",
                "ringdown_fit_t0": {str(k): [v.real, v.imag] for k, v in fits.items()},
                "ringdown_fit_t0_20_lower_level": [lo[7][20.0].real, lo[7][20.0].imag],
                "remnant_mass_lower_level": lo[1]["remnant_mass"],
                "remnant_chi_lower_level": lo[8],
                "interpolation_max_error_rel_peak": interp_err,
            },
        }
        with open(os.path.join(out, stem + ".json"), "w") as f:
            json.dump(rec, f, indent=1)
        report.append(rec)
        c = rec["checks"]
        print(f"\n== {sid} ({best} vs {low}); {len(ts)} samples, t_peak {t_peak:.2f}")
        print(f"remnant chi {chif:.6f} (lower lev {lo[8]:.6f}); Husa fit {a_fit:.6f}")
        print(f"remnant mass {meta['remnant_mass']:.6f} (lower {lo[1]['remnant_mass']:.6f}); "
              f"1 - Mf = {mi - meta['remnant_mass']:.6f}; Husa E_rad {erad_fit * mi:.6f}")
        print(f"E_rad waveform {e_rad:.6f} (lower {lo[4]:.6f}); ADM - Mf {c['adm_minus_remnant']:.6f}")
        print(f"E_rad kept modes {e_kept:.6f} ({e_kept / e_rad:.5f} of all)")
        print(f"kick waveform {np.linalg.norm(p_rad) / meta['remnant_mass']:.3e} {c['kick_from_waveform']}; "
              f"metadata {np.linalg.norm(meta['remnant_velocity']):.3e} {meta['remnant_velocity']}")
        print(f"QNM 220 {q220:.6f}")
        for k, v in fits.items():
            print(f"  fit t0 = {k}: {v:.6f}  rel diff {abs(v - q220) / abs(q220):.2e}")
        print(f"  lower level t0 = 20: {lo[7][20.0]:.6f}")
        print("interp errors", interp_err)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
