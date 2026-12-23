"""Read Athena++ block dumps, restore 4-velocity and comoving magnetic energy."""

import sys
from pathlib import Path

sys.path.insert(0, "athena-main/vis/python")
import athena_read as ath
import numpy as np


def read(n, last):
    blocks = []
    for i in range(4):
        fn = Path(f"sim/fm_torus.block{i}.prim.{n:05d}.vtk")
        with fn.open("rb") as f:
            f.readline()
            time = float(f.readline().split(b"time=")[1].split()[0])
        x, y, z, d = ath.vtk(str(fn))
        blocks.append((z[0], d))
    blocks.sort(key=lambda b: b[0])
    assert np.allclose([z for z, _ in blocks], np.arange(4) * np.pi / 2)
    rho, p, v, B = [
        np.concatenate([d[k] for _, d in blocks])
        for k in ["rho", "press", "vel", "Bcc"]
    ]
    assert np.all(rho > 0) and np.all(p > 0)
    r = (x[1:] + x[:-1]) * 0.5
    theta = ((y[1:] + y[:-1]) * 0.5)[:, None]
    assert np.allclose(r, r[0] * (30 / 1.3) ** (np.arange(48) / 48))
    a = 0.9
    s = np.sin(theta) ** 2
    sig = r * r + a * a * (1 - s)
    f = 2 * r / sig
    D = 1 + f
    g33 = (r * r + a * a * (1 + f * s)) * s
    g13 = -a * s * D

    def dot(i, j, k):
        return D * i * i + 2 * g13 * i * k + sig * j * j + g33 * k * k

    vx, vy, vz = v.transpose(3, 0, 1, 2)
    ut = np.sqrt((1 + dot(vx, vy, vz)) * D)
    ur = vx - f / D * ut
    norm = (f - 1) * ut * ut + 2 * f * ut * (ur - a * s * vz) + dot(ur, vy, vz)
    assert np.max(abs(norm + 1)) < 1e-8
    bx, by, bz = B.transpose(3, 0, 1, 2)
    bt = (D * vx + g13 * vz) * bx + sig * vy * by + (g13 * vx + g33 * vz) * bz
    b2 = (dot(bx, by, bz) + bt**2) / ut**2
    if n % 5 == 0 or n == last:
        print(
            "time, peak rho, peak p, peak b², azimuthal rms at r~8.5, median beta, mass inflow proxy",
            np.round(
                [
                    time,
                    rho.max(),
                    p.max(),
                    b2.max(),
                    rho[:, 20, 28].std(),
                    np.median(2 * p[rho > 0.1] / (1e-20 + b2[rho > 0.1])),
                    (-ur * rho)[:, 20, 18].mean(),
                ],
                6,
            ),
        )
    # first four primitive transport fields, then thermodynamics in code units
    data = np.stack([ut, ur, vy, vz, rho, p, b2, np.zeros_like(p)], axis=-1)
    assert np.isfinite(data).all()
    return time, data.astype("<f4")


if __name__ == "__main__":
    last = int(sys.argv[1])
    times = []
    with open("gas.bin", "wb") as f:
        for n in range(last + 1):
            t, g = read(n, last)
            times.append(t)
            g.tofile(f)
    np.savetxt("times.txt", times)
