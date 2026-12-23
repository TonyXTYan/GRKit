// Timelike Kerr, Boyer-Lindquist coordinates, G=M=c=1. Lz=0.
// Carter's separated potentials in Mino time. Setting R(rp)=0 fixes Q.
const a = 0.9,
  E = 1.028,
  rp = 12,
  D = (r) => r * r - 2 * r + a * a,
  b = (r) => r * r + a * a;
const Q = (E * E * b(rp) ** 2) / D(rp) - rp * rp - a * a * E * E;
const R = (r) => E * E * b(r) ** 2 - D(r) * (r * r + a * a * E * E + Q);
const T = (th) => Q + a * a * (E * E - 1) * Math.cos(th) ** 2;
function deriv([r, v, th]) {
  const s = r * r + a * a * Math.cos(th) ** 2;
  return [
    v / s,
    (2 * E * E * r * b(r) - (r - 1) * (r * r + a * a * E * E + Q) - r * D(r)) /
      s,
    Math.sqrt(T(th)) / s,
    (2 * a * E * r) / (s * D(r)),
    E * (1 + (2 * r * b(r)) / (s * D(r))),
  ];
}
const inc = (y, k, h) => y.map((x, i) => x + h * k[i]);
function step(y, h) {
  const k = deriv(y),
    l = deriv(inc(y, k, h / 2)),
    m = deriv(inc(y, l, h / 2)),
    n = deriv(inc(y, m, h));
  return y.map((x, i) => x + (h * (k[i] + 2 * l[i] + 2 * m[i] + n[i])) / 6);
}
function pose(tau) {
  let y = [rp, 0, Math.PI / 2, 0, 0];
  const steps = Math.ceil(Math.abs(tau) * 10) + 1;
  for (let i = 0; i < steps; i++) y = step(y, tau / steps);
  const [r, v, th, az] = y,
    S = r * r + a * a * Math.cos(th) ** 2;
  const lapse = Math.sqrt(
      (S * D(r)) / (b(r) ** 2 - a * a * D(r) * Math.sin(th) ** 2),
    ),
    gamma = E / lapse;
  const br = v / Math.sqrt(S * D(r)) / gamma,
    bt = Math.sqrt(T(th) / S) / gamma;
  const err = Math.abs(v * v - R(r)) / r ** 4;
  if (err > 1e-10 || Math.abs(1 - br * br - bt * bt - 1 / gamma ** 2) > 1e-10)
    throw Error("orbit residual");
  // Aim at the aberrated inward radial direction. Pitch positive towards north.
  const pitch = -Math.asin((bt * (1 - (gamma * br) / (gamma + 1))) / (1 - br));
  return {
    t: y[4],
    r,
    theta: (th * 180) / Math.PI,
    az,
    br,
    bt,
    pitch: (pitch * 180) / Math.PI,
    err,
  };
}
const N = 288;
for (let i = 0; i < N; i++) {
  const u = (2 * (i - 48 + 0.5)) / 192 - 1,
    tau = (38 * Math.sinh(2.8 * u)) / Math.sinh(2.8);
  const { t, r, theta, az, br, bt, pitch, err } = pose(tau);
  console.log([i, tau, r, theta, az, br, bt, pitch, err, t].join(" "));
}
