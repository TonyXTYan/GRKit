"""Cross-check proper-time samples against integration in Mino time."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

data = np.loadtxt("path.txt")
spin = 0.9
E = 1.028
p = 12.0


def delta(r):
    return r * r - 2 * r + spin**2


q = E**2 * (p * p + spin**2) ** 2 / delta(p) - p * p - spin**2 * E**2


def mino(l, y):
    r, rd, theta, _phi, _tau, _clock = y
    return [
        rd,
        2 * (E**2 - 1) * r**3
        + 3 * r * r
        + (spin**2 * (E**2 - 1) - q) * r
        + q
        + spin**2 * E**2,
        np.sqrt(q + spin**2 * (E**2 - 1) * np.cos(theta) ** 2),
        2 * spin * E * r / delta(r),
        r * r + spin**2 * np.cos(theta) ** 2,
        E * ((r * r + spin**2) ** 2 / delta(r) - spin**2 * np.sin(theta) ** 2),
    ]


s = solve_ivp(
    mino,
    (0, 0.355),
    [p, 0, np.pi / 2, 0, 0, 0],
    rtol=1.0e-12,
    atol=1.0e-13,
    method="DOP853",
    dense_output=True,
)
assert s.success
res = []
for i, tau, r, deg, phi, br, bt, pitch, err, time in data:
    l = brentq(lambda a, target=tau: s.sol(a)[4] - abs(target), 0, 0.355, xtol=1.0e-15)
    R, V, T, P, _, clock = s.sol(l)
    gamma = 1 / np.sqrt(1 - br * br - bt * bt)
    beta = np.array([br, bt])
    ray = np.array([np.cos(np.radians(pitch)), np.sin(np.radians(pitch))])
    photon = (ray + gamma * beta * (1 + gamma / (1 + gamma) * np.dot(ray, beta))) / (
        gamma * (1 + np.dot(ray, beta))
    )
    res.append(
        [
            abs(r - R),
            abs(abs(deg - 90) - (np.degrees(T) - 90)),
            abs(abs(phi) - P),
            err,
            np.linalg.norm(photon - [1, 0]),
            abs(clock - abs(time)),
        ]
    )
print(
    "Maximum residuals in r, inclination (deg), azimuth, scaled radial potential, camera aim, BL time"
)
print(np.max(res, axis=0))
assert np.max(res) < 1e-8
# Integrate r and the polar cosine in Mino time independently from
# the production inverse-radius recurrence and its Simpson time integral.
rays = np.loadtxt("clock.txt")
assert np.isfinite(rays).all()
idx = np.unique(
    np.r_[np.linspace(0, len(rays) - 1, 384).astype(int), np.argsort(rays[:, 7])[-16:]]
)
errors = []
for r0, z0, du, dz, L, Q, mino_time, delay, u1, z1 in rays[idx]:
    k = Q + L * L

    def photon_rhs(lam, y, k=k, L=L, Q=Q):
        r, dr, z, dz, _t = y
        radial = 2 * r**3 + (spin**2 - k) * r + Q + (L - spin) ** 2
        polar = (spin**2 - k) * z - 2 * spin**2 * z**3
        clock = (r * r + spin**2) * (r * r + spin**2 - spin * L) / delta(r) + spin * (
            L - spin * (1 - z * z)
        )
        return dr, radial, dz, polar, clock

    p = solve_ivp(
        photon_rhs,
        (0, mino_time),
        [r0, -du * r0 * r0, z0, dz, 0.0],
        rtol=2.0e-12,
        atol=1.0e-13,
        method="DOP853",
    )
    assert p.success
    r, _, z, _, t = p.y[:, -1]
    errors.append([abs(1 / r - u1), abs(z - z1), abs(t - delay)])
print(
    "Sample count, median and max |delta u|, |delta z|, |delta t|",
    len(idx),
    np.median(errors, axis=0),
    np.max(errors, axis=0),
)
assert np.max(errors, axis=0)[2] < 0.001
assert np.all(rays[:, 7] > 0)
print("Cumulative lookback range, geometric units", rays[:, 7].min(), rays[:, 7].max())
