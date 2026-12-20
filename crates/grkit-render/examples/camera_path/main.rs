use rayon::prelude::*;
use std::{env, fs, io::Write};

fn hash(x: i32, y: i32) -> f32 {
    let mut a = (x as u32).wrapping_mul(0x9e3779b9) ^ (y as u32).wrapping_mul(0x85ebca6b);
    a = (a ^ (a >> 16)).wrapping_mul(0x7feb352d);
    a = (a ^ (a >> 15)).wrapping_mul(0x846ca68b);
    (a ^ (a >> 16)) as f32 / 2147483648.0 - 1.0
}
fn smooth(t: f32) -> f32 {
    t * t * (3.0 - 2.0 * t)
}
// Positive coordinate lookback rate for a past-directed ray per unit Mino time.
// Sigma + 2r(r²+a²-a lambda)/Delta, expressed in u=1/r, z=cos(theta).
#[inline(always)]
fn rate(u: f64, z: f64, l: f64) -> f64 {
    let a2 = A * A;
    1. / (u * u) + a2 * z * z + 2. * (1. + (a2 - A * l) * u * u) / (u * (1. - 2. * u + a2 * u * u))
}
// Separable box filter with clamped edges. Each pass writes transposed for the next axis.
fn pass(src: &[f32], dst: &mut [f32], width: usize, height: usize, r: usize) {
    for (y, row) in src.chunks_exact(width).enumerate() {
        let mut s = row[0] * (r + 1) as f32 + row[1..=r].iter().sum::<f32>();
        for x in 0..width {
            dst[x * height + y] = s.max(0.0) / (2 * r + 1) as f32;
            s += row[(x + r + 1).min(width - 1)] - row[x.saturating_sub(r)];
        }
    }
}
use grkit_render::{
    fan::Sky,
    kerr::render::KerrCam,
    shift::{BlackbodyTable, Camera, Frame, KerrPoint},
};
const A: f64 = 0.9;
const N: usize = 48 * 40 * 64;
const TAU: f64 = std::f64::consts::TAU;
type Cell = [f32; 8];
#[inline(always)]
fn mix(a: Cell, b: Cell, t: f32) -> Cell {
    std::array::from_fn(|i| a[i] + (b[i] - a[i]) * t)
}
struct Scene {
    sky: Sky,
    bg: Vec<u8>,
    gas: Vec<Cell>,
    times: Vec<f64>,
    palette: Vec<[f32; 3]>,
    angle: f64,
    tilt: f64,
    roll: f64,
    table: Vec<[f64; 3]>,
    brightness: f32,
    epoch: f64,
    earlier: f64,
    opacity: f32,
    exposure: f32,
}
impl Scene {
    fn new() -> Self {
        let times: Vec<f64> = fs::read_to_string("times.txt")
            .unwrap()
            .lines()
            .map(|s| s.parse().unwrap())
            .collect();
        let raw = fs::read("gas.bin").unwrap();
        let gas: Vec<Cell> = raw
            .chunks_exact(32)
            .map(|v| {
                let mut a: Cell = std::array::from_fn(|i| {
                    f32::from_le_bytes(v[i * 4..i * 4 + 4].try_into().unwrap())
                });
                let [_, _, _, _, rho, p, b2, _] = a;
                // Grey absorption and an isotropic relativistic thermal synchrotron
                // proxy, j_bol proportional to n_e B_comoving^2 Theta_e^2.
                // A smooth cap limits the assumed electron heating in hot, thin gas.
                let den = rho;
                let heat = p / (rho * 0.0025);
                let hot = heat / (1. + heat / 4.);
                let power = rho * 1000. * b2 * hot * hot;
                a[4] = den;
                a[5] = power;
                a[6] = power * hot.powf(0.13);
                a
            })
            .collect();
        assert_eq!(gas.len(), times.len() * N);
        let bb = BlackbodyTable::new();

        let palette = (0..=32768)
            .map(|i| {
                let c = bb.rgby(i.max(1200) as f64);
                let base = c[3].max(1e-30);
                [
                    (1.4 * c[0] / base) as f32,
                    (0.76 * c[1] / base) as f32,
                    (0.43 * c[2] / base) as f32,
                ]
            })
            .collect();
        let value = |s: &str, d: f64| {
            env::var(s)
                .ok()
                .map(|v| v.parse::<f64>().unwrap())
                .unwrap_or(d)
        };
        Self {
            sky: Sky::new(),
            bg: fs::read("sky.raw").unwrap(),
            gas,
            times,
            palette,
            angle: value("ANGLE", -0.8),
            tilt: value("TILT", 0.),
            roll: value("ROLL", 0.),
            table: (0..=32768)
                .map(|i| {
                    let r = 1. / ((i as f64 / 32768.).clamp(1. / 25., 1. / 1.60));
                    let d = (1. - A * A).sqrt();
                    let p = 1. + d;
                    let m = 1. - d;
                    let lp = ((r - p) / (12. - p)).ln();
                    let lm = ((r - m) / (12. - m)).ln();
                    [
                        (p * lp - m * lm) / d,
                        0.5 * A * (lp - lm) / d,
                        ((r / (1.3 * (1. + 1.0675778134313862) * 0.5)).ln()
                            / 1.0675778134313862_f64.ln())
                        .clamp(0., 46.99999),
                    ]
                })
                .collect(),
            brightness: value("BG", 0.64) as f32,
            epoch: value("EPOCH", 495.),
            earlier: value("EARLY", 309.),
            opacity: value("OPACITY", 0.14) as f32,
            exposure: value("LIGHT", 0.085) as f32,
        }
    }
    fn galaxy(&self, dir: [f64; 3]) -> [f32; 3] {
        let [x, y, z] = dir;
        let (s, c) = self.roll.sin_cos();
        let (y, z) = (c * y - s * z, c * z + s * y);
        let (s, c) = self.tilt.sin_cos();
        let (x, z) = (c * x - s * z, c * z + s * x);
        let (s, c) = self.angle.sin_cos();
        let u = 2048. * (0.5 + (c * y - s * x).atan2(-(c * x + s * y)) / TAU);
        let v = (1024. * (0.5 - z.asin() / std::f64::consts::PI)).clamp(0., 1022.999);
        let i = u as usize;
        let j = v as usize;
        let a = (u - i as f64) as f32;
        let b = (v - j as f64) as f32;
        std::array::from_fn(|k| {
            let get = |x: usize, y: usize| self.bg[3 * (2048 * y + x % 2048) + k] as f32 / 255.;
            let line = |j| (1. - a) * get(i, j) + a * get(i + 1, j);
            let t = (1. - b) * line(j) + b * line(j + 1);
            self.brightness * t * t
        })
    }
    #[inline(always)]
    fn read(&self, u: f64, z: f64, lon: f64, t: f64) -> Cell {
        // Boyer-Lindquist events transformed to ingoing Kerr-Schild coordinates.
        let index = u * 32768.;
        let i = index as usize;
        let f = index - i as f64;
        let entry = |j: usize| self.table[i][j] * (1. - f) + self.table[i + 1][j] * f;
        let ks_time = t + self.epoch + entry(0);
        if ks_time < self.times[0] || ks_time > self.times[self.times.len() - 1] {
            if self.epoch > 0. {
                panic!("Event outside available snapshots: {}", ks_time);
            }
            return [0.; 8];
        }
        let h = ((ks_time / 3.) as usize).min(self.times.len() - 2);
        let h = if self.times[h] > ks_time {
            h.saturating_sub(1)
        } else {
            h
        };
        let q = ((ks_time - self.times[h]) / (self.times[h + 1] - self.times[h])) as f32;
        let az = (lon + entry(1)) / TAU;
        let x = entry(2);
        let y =
            ((z.acos() - 0.63) * (40. / (std::f64::consts::PI - 1.26)) - 0.5).clamp(0., 38.99999);
        let az = az - 0.5 / 64.;
        let w = (az - az.floor()) * 64.;
        let i = x as usize;
        let j = y as usize;
        let k = (w as usize).min(63);
        let (a, b, c) = (
            (x - i as f64) as f32,
            (y - j as f64) as f32,
            (w - k as f64) as f32,
        );
        let plane = |n: usize| {
            let off = n * 1920 + 48 * j + i;
            let row = |l: usize| mix(self.gas[l], self.gas[l + 1], a);
            mix(row(off), row(off + 48), b)
        };
        let vol = |n: usize| mix(plane(n * 64 + k), plane(n * 64 + (k + 1) % 64), c);
        mix(vol(h), vol(h + 1), q)
    }
}
struct View<'a> {
    cam: KerrCam,
    roll: f64,
    observer: Camera,
    sc: &'a Scene,
    az: f64,
    time: f64,
    step: f64,
}
impl View<'_> {
    fn sample<const CHECK: bool>(&self, x: f64, y: f64, diagnostic: bool) -> [[f32; 3]; 2] {
        let px = self
            .observer
            .pixel(self.cam.direction(self.roll * x, self.roll * y));
        let d = px.d_zamo;
        let p = self.observer.p;
        let e = p.alpha - p.omega * p.varpi * d[2];
        let l = -p.varpi * d[2] / e;
        let nu = self.observer.energy_per_e(&px, l);
        let a2 = A * A;
        let z0 = self.cam.theta.cos();
        let q = p.sig * d[1] * d[1] / (e * e) + z0 * z0 * (l * l / (p.s * p.s) - a2);
        let k = q + l * l;
        let b = 3. * (q + (l - A) * (l - A));
        let c = -2. * a2 * q;
        // Backward Mino time. Radius u=1/r, and a unit vector in a frame stripped of radial dragging.
        // Bound the fractional radial step on long, near-radial rays.
        let h = self.step / (k + 20. + 0.12 * (p.r - 18.).max(0.).powi(2)).sqrt();
        let h2 = h * h;
        let mut u = 1. / p.r;
        let mut nx = p.s;
        let mut ny = 0.;
        let mut z = z0;
        let du = -d[0] * (p.sig * p.del).sqrt() * u * u / e;
        let dz = -p.s * d[1] * p.sig.sqrt() / e;
        let dx = z0 * d[1] * p.sig.sqrt() / e;
        let dy = -l / p.s;
        let f = -k - 2. * a2 * z * z;
        let a0 = u * (a2 - k + u * (b + c * u));
        let f0 = a2 - k + u * (2. * b + 3. * c * u);
        let mut pu = u - h * du + 0.5 * h2 * a0 - h * h2 * du * f0 / 6.
            + h2 * h2 * (f0 * a0 + (2. * b + 6. * c * u) * du * du) / 24.;
        let mut pz = z - h * dz + 0.5 * h2 * (f + a2) * z
            - h2 * h * (f + a2 - 4. * a2 * z * z) * dz / 6.
            + h2 * h2 * ((f + a2 - 4. * a2 * z * z) * (f + a2) * z - 12. * a2 * z * dz * dz) / 24.;
        let mut py = -h * dy - h * h2 * f * dy / 6.;
        let mut xx =
            nx - h * dx + 0.5 * h2 * f * nx - h * h2 * (f * dx - 4. * a2 * z * dz * nx) / 6.;
        let mut phi = self.az;
        let mut tr = [1f32; 2];
        let mut delay = 0.;
        let mut last = rate(u, z, l);
        let mut col = [[0f32; 3]; 2];
        let mut prior_drag = A * u * (2. - A * l * u) / (1. - 2. * u + a2 * u * u);
        for step_index in 0..1350 {
            // Fourth-order correction to centred differences using the Kerr first integrals.
            let f = -k - 2. * a2 * z * z;
            let au = u * (a2 - k + u * (b + c * u));
            let du2 = 1. + u * u * (a2 - k + u * (2. * b / 3. + 0.5 * c * u));
            let dz2 = q + z * z * (a2 - k - a2 * z * z);
            let fourth = (a2 - k + u * (2. * b + 3. * c * u)) * au + (2. * b + 6. * c * u) * du2;
            let un = 2. * u - pu + h2 * (au + h2 * fourth / 12.);
            let zn = 2. * z - pz
                + h2 * ((f + a2) * z
                    + h2 / 12. * ((f + a2 - 4. * a2 * z * z) * (f + a2) * z - 12. * a2 * z * dz2));
            let g = h2 * (f + h2 / 12. * (f * f - 4. * a2 * (dz2 + (f + a2) * z * z)));
            let j = -h2 * 8. * a2 * z * (z - pz) / 12.;
            let xn = (2. + g) * nx - xx + j * (nx - xx);
            let yn = (2. + g) * ny - py + j * (ny - py);
            if un >= 0.69 {
                break;
            }
            let drag = A * un * (2. - A * l * un) / (1. - 2. * un + a2 * un * un);
            let dphi = -0.5 * h * (prior_drag + drag);
            if un <= 0. {
                let t = u / (u - un);
                let a = phi + t * dphi;
                let (sn, cs) = a.sin_cos();
                let ex = nx + t * (xn - nx);
                let ey = ny + t * (yn - ny);
                let ez = z + t * (zn - z);
                let norm = (ex * ex + ey * ey + ez * ez).sqrt();
                let dir = [
                    (cs * ex - sn * ey) / norm,
                    (sn * ex + cs * ey) / norm,
                    ez / norm,
                ];
                if CHECK {
                    return [dir.map(|v| v as f32); 2];
                }
                let rgb = self.sc.sky.colour(dir);
                let lum = rgb[1] as f32;
                let bg = self.sc.galaxy(dir);
                for i in 0..3 {
                    let light = (0.004 + 0.45 * lum * lum) * rgb[i] as f32 + bg[i];
                    for channel in 0..2 {
                        col[channel][i] += tr[channel] * light;
                    }
                }
                break;
            }
            // Simpson quadrature includes the vacuum between disc intersections.
            let mid_u = 0.5 * (u + un) - h2 * au * 0.125;
            let mid_z = 0.5 * (z + zn) - h2 * (f + a2) * z * 0.125;
            let next = rate(un, zn, l);
            let half = rate(mid_u, mid_z, l);
            let dt_ray = h * (last + 4. * half + next) / 6.;
            let elapsed_mid = delay + h * (5. * last + 8. * half - next) / 24.;
            delay += dt_ray;
            last = next;
            let mu = 0.5 * (z + zn);
            let iv = 0.5 * (u + un);
            if diagnostic && mu.abs() < 0.80 && iv > 0.05 && iv < 0.4308 && step_index % 9 == 2 {
                println!(
                    "{} {} {} {} {} {} {} {} {} {}",
                    p.r,
                    z0,
                    du,
                    dz,
                    l,
                    q,
                    h * (step_index as f64 + 0.5),
                    elapsed_mid,
                    mid_u,
                    mid_z
                );
            }
            if !CHECK
                && self.sc.exposure > 0.
                && mid_z.abs() < 0.8
                && mid_u > 1. / 24.
                && mid_u < 1. / 1.65
            {
                let r = 1. / mid_u;
                let lon = (ny + yn).atan2(nx + xn) + phi + 0.5 * dphi;
                for ch in 0..2 {
                    let offset = if ch == 0 {
                        0.
                    } else {
                        self.sc.earlier - self.sc.epoch
                    };
                    let [ut, ur, uth, uph, density, power, colour, _] =
                        self.sc
                            .read(mid_u, mid_z, lon, self.time - elapsed_mid + offset);
                    if density > 0.0001 {
                        let sig = r * r + a2 * mid_z * mid_z;
                        let delta = r * r - 2. * r + a2;
                        let s2 = 1. - mid_z * mid_z;
                        // Interpolating four-velocities changes their norm. Restore it at this event.
                        let f = 2. * r / sig;
                        let (ut, ur, uth, uph) = (ut as f64, ur as f64, uth as f64, uph as f64);
                        let norm = ut * ut - ur * ur - f * (ut + ur - A * s2 * uph).powi(2)
                            + 2. * A * s2 * ur * uph
                            - sig * uth * uth
                            - (r * r + a2) * s2 * uph * uph;
                        // Forward photon momentum in the simulation chart, normalised to -k_t=1.
                        let kr = ((un - u) * r * r / h + 2. * r - A * l) / delta;
                        let kth = (zn - z) / (h * s2.sqrt());
                        let freq = (ut - l * uph - kr * ur - kth * uth) / norm.max(0.1).sqrt();
                        if freq > 0. {
                            let edge = smooth(((24. - r as f32) / 5.).clamp(0., 1.))
                                * smooth(((0.8 - mid_z.abs() as f32) * 9.).clamp(0., 1.));
                            let len = (freq * sig * h) as f32 * edge;
                            let tau = self.sc.opacity * density * len;
                            let drop = 1. - (-tau).exp();
                            let bolometric = ((nu / freq) as f32).powi(4);
                            let temp = 6100. * (colour / power.max(1e-22)) as f64 * nu / freq;
                            let rgb = self.sc.palette[temp.min(32768.) as usize];
                            let dose = tr[ch]
                                * bolometric
                                * self.sc.exposure
                                * power
                                * len
                                * if tau < 0.001 {
                                    1. - 0.5 * tau
                                } else {
                                    drop / tau
                                };
                            for (i, value) in rgb.iter().enumerate() {
                                col[ch][i] += value * dose;
                            }
                            tr[ch] *= 1. - drop;
                        }
                    }
                }
                if tr.iter().all(|v| *v < 0.001) {
                    break;
                }
            }
            phi += dphi;
            prior_drag = drag;
            pu = u;
            u = un;
            pz = z;
            z = zn;
            xx = nx;
            nx = xn;
            py = ny;
            ny = yn;
        }
        col
    }
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args().collect();
    if args.len() == 2 && args[1] == "fields" {
        verify_fields();
        return Ok(());
    }
    if args.len() != 6 {
        return Err("Usage: camera_path WIDTH PATH (LATE_DIR|check|clock) EARLY_DIR STEP".into());
    }
    let w: usize = args[1].parse()?;
    let h = w * 9 / 16;
    let sc = Scene::new();
    for row in fs::read_to_string(&args[2])?.lines() {
        let a: Vec<f64> = row.split_whitespace().map(|v| v.parse().unwrap()).collect();
        let id = a[0] as usize;
        let start = std::time::Instant::now();
        // Unwrapped meridional angle crosses both rotation poles. Convert
        // to the canonical chart, preserving a continuous camera orientation.
        let angle = a[3].to_radians();
        let roll = if angle.sin() < 0. { -1. } else { 1. };
        let theta = if roll < 0. { angle.cos().acos() } else { angle };
        let cam = KerrCam {
            a: A,
            r: a[2],
            theta,
            w,
            h,
            fov_deg: 103.,
            pitch: roll * a[7].to_radians(),
            yaw: 0.,
            beta: [0.; 3],
            ss: 1,
            max_order: 8,
        };
        let observer = Camera::new(
            KerrPoint::new(A, cam.r, cam.theta),
            Frame::Zamo,
            [a[5], roll * a[6], 0.],
        )
        .unwrap();
        let view = View {
            cam,
            observer,
            sc: &sc,
            roll,
            az: a[4] + if roll < 0. { TAU / 2. } else { 0. },
            time: a[9],
            step: args[5].parse()?,
        };
        if args[3] == "check" || args[3] == "clock" {
            use grkit_render::kerr::ray::{trace, Fate, Hole, Station};
            let hole = Hole::new(A);
            let st = Station::new(&hole, cam.r, cam.theta);
            for i in 0..600 {
                let x = (i % 30) as f64 / 8.4 - 1.72;
                let y = (i / 30) as f64 / 10. - 0.96;
                let px = view
                    .observer
                    .pixel(cam.direction(view.roll * x, view.roll * y));
                let (fate, _) = trace(&hole, &st, px.d_zamo);
                let dir = view.sample::<true>(x, y, args[3] == "clock")[0];
                if args[3] == "clock" {
                    continue;
                }
                let (s, c) = view.az.sin_cos();
                let target = match fate {
                    Fate::Captured => [0.; 3],
                    Fate::Sky { dir: [x, y, z], .. } => [x * c - y * s, x * s + y * c, z],
                };
                let err = (0..3)
                    .map(|k| (dir[k] as f64 - target[k]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                println!("{} {} {}", id, i, err);
            }
            continue;
        }
        let paired: Vec<_> = (0..w * h)
            .into_par_iter()
            .map(|i| {
                view.sample::<false>(
                    (2. * (i % w) as f64 + 1. - w as f64) / h as f64,
                    1. - (2. * (i / w) as f64 + 1.) / h as f64,
                    false,
                )
            })
            .collect();
        for ch in 0..2 {
            let pixels: Vec<_> = paired.iter().map(|p| p[ch]).collect();
            let mut blur: Vec<f32> = pixels
                .iter()
                .map(|p| (p[0] * 0.4 + p[1] * 0.6).min(3.0))
                .collect();
            let mut tmp = vec![0.0; w * h];
            let mut glow = tmp.clone();
            for (scale, strength) in [(0.002, 0.20), (0.009, 0.13), (0.035, 0.034), (0.09, 0.017)] {
                let r = (w as f32 * scale).round() as usize;
                for _ in 0..3 {
                    pass(&blur, &mut tmp, w, h, r);
                    pass(&tmp, &mut blur, h, w, r);
                }
                for (g, v) in glow.iter_mut().zip(&blur) {
                    *g += strength * v;
                }
            }
            let mut bytes = format!("P6\n{w} {h}\n255\n").into_bytes();
            for (i, (rgb, b)) in pixels.iter().zip(glow).enumerate() {
                let grain = 0.8 * hash((i % w) as i32, (i / w) as i32);
                for (c, channel) in rgb.iter().enumerate() {
                    let v = 1.85 * (channel + [1.0, 0.65, 0.42][c] * b);
                    let film =
                        (v * (2.51 * v + 0.03) / (v * (2.43 * v + 0.59) + 0.14)).clamp(0.0, 1.0);
                    bytes.push((255.0 * film.powf(1.0 / 2.2) + 0.5 + grain) as u8);
                }
            }
            fs::File::create(format!("{}/{:04}.ppm", args[3 + ch], id))?.write_all(&bytes)?;
        }
        eprintln!("{} {:.3}", id, start.elapsed().as_secs_f64());
    }
    Ok(())
}

fn verify_fields() {
    let s = Scene::new();
    let mut err = 0.0_f64;
    let mut count = 0;
    // Coordinate centres at several radii and heights. Construct events using
    // the integral of 2r/Delta and a/Delta by numerical quadrature.
    let dtheta = (std::f64::consts::PI - 1.26) / 40.;
    for i in 5..44 {
        let r = 1.3 * (1. + 1.0675778134313862_f64) * 0.5 * 1.0675778134313862_f64.powi(i);
        let step = (r - 12.) / 32768.;
        let (mut dt, mut dp) = (0., 0.);
        for n in 0..32768 {
            let x = 12. + (n as f64 + 0.5) * step;
            let w = step / (x * x - 2. * x + A * A);
            dt += 2. * x * w;
            dp += A * w;
        }
        for j in [4, 11, 19, 24, 36] {
            let z = (0.63 + dtheta * (j as f64 + 0.5)).cos();
            for k in [0, 7, 32, 63] {
                let phi = (k as f64 + 0.5) * TAU / 64. - dp;
                for time in (2..s.times.len() - 2).step_by(7) {
                    let index = time * N + k * 1920 + j * 48 + i as usize;
                    let t = (s.times[time] + s.times[time + 1]) * 0.5 - s.epoch - dt;
                    let got = s.read(1. / r, z, phi, t);
                    let wrap = s.read(1. / r, z, phi - TAU, t);
                    let expect = mix(s.gas[index], s.gas[index + N], 0.5);
                    for m in 0..7 {
                        err = err.max(((got[m] - expect[m]) / (1. + expect[m].abs())).abs() as f64);
                        assert!((got[m] - wrap[m]).abs() / (1. + got[m].abs()) < 0.00001);
                    }
                    count += 1;
                }
            }
        }
    }
    println!(
        "Grid interpolation test, {} events, peak scaled absolute error {}",
        count, err
    );
    assert!(err < 0.0001);
}
