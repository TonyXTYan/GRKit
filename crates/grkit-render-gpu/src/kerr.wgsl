// Kerr pixel rays on the GPU in f32: a line-by-line port of grkit-render's f64 closed forms
// (crates/grkit-render/src/kerr/{cx,ell,roots,quad,ray}.rs), with f64-specific thresholds rescaled to f32.
// Each invocation traces one (sub)pixel ray and writes (sky direction, order), order −1 = captured.
// Drawing only. The f64 CPU renderer is the oracle; see README for the measured per-pixel error.

struct Params {
    a: f32, rp: f32, ro: f32, uo: f32,
    so: f32, alpha: f32, omega: f32, varpi: f32,
    sig: f32, f: f32, aspect: f32, offset: u32,
    w: u32, h: u32, ss: u32, count: u32,
    look: vec4<f32>, up: vec4<f32>, right: vec4<f32>,
};

@group(0) @binding(0) var<uniform> P: Params;
@group(0) @binding(1) var<storage, read_write> OUT: array<vec4<f32>>;

const PI: f32 = 3.14159265358979;
const RF_Q: f32 = 13.322930842489667;   // (3 · 2⁻²⁴)^(−1/6)
const RJ_Q: f32 = 20.158736798317967;   // (2⁻²⁴ / 4)^(−1/6)
const TINY: f32 = 1e-30;

// ---------------- complex ----------------
fn cmul(x: vec2<f32>, y: vec2<f32>) -> vec2<f32> { return vec2(x.x * y.x - x.y * y.y, x.x * y.y + x.y * y.x); }
fn cdiv(x: vec2<f32>, o: vec2<f32>) -> vec2<f32> {
    if (abs(o.x) >= abs(o.y)) {
        let r = o.y / o.x; let d = o.x + o.y * r;
        return vec2((x.x + x.y * r) / d, (x.y - x.x * r) / d);
    }
    let r = o.x / o.y; let d = o.x * r + o.y;
    return vec2((x.x * r + x.y) / d, (x.y * r - x.x) / d);
}
fn cabs(z: vec2<f32>) -> f32 {
    let m = max(abs(z.x), abs(z.y));
    if (m == 0.0) { return 0.0; }
    let p = z / m;
    return m * sqrt(dot(p, p));
}
fn csqrt(z: vec2<f32>) -> vec2<f32> {
    if (z.x == 0.0 && z.y == 0.0) { return vec2(0.0); }
    let r = cabs(z);
    if (z.x >= 0.0) {
        let t = sqrt(0.5 * (r + z.x));
        return vec2(t, z.y / (2.0 * t));
    }
    let t = sqrt(0.5 * (r - z.x));
    return vec2(abs(z.y) / (2.0 * t), select(t, -t, z.y < 0.0));
}
fn rnd(x: f32) -> f32 { return sign(x) * floor(abs(x) + 0.5); } // libm::round: half away from zero

// ---------------- Carlson ----------------
fn rf(x0: f32, y0: f32, z0: f32) -> f32 {
    var x = x0; var y = y0; var z = z0;
    let a0 = (x + y + z) / 3.0;
    let q = RF_Q * max(max(abs(a0 - x), abs(a0 - y)), abs(a0 - z));
    var a = a0; var f = 1.0; var n = 0;
    loop {
        if (!(q * f >= abs(a) && n < 60)) { break; }
        let sx = sqrt(x); let sy = sqrt(y); let sz = sqrt(z);
        let lam = sx * sy + sy * sz + sz * sx;
        x = 0.25 * (x + lam); y = 0.25 * (y + lam); z = 0.25 * (z + lam); a = 0.25 * (a + lam);
        f *= 0.25; n += 1;
    }
    let xx = (a0 - x0) * f / a; let yy = (a0 - y0) * f / a; let zz = -xx - yy;
    let e2 = xx * yy - zz * zz; let e3 = xx * yy * zz;
    return (1.0 - e2 / 10.0 + e3 / 14.0 + e2 * e2 / 24.0 - 3.0 * e2 * e3 / 44.0) / sqrt(a);
}
fn rf_c(x0: vec2<f32>, y0: vec2<f32>, z0: vec2<f32>) -> vec2<f32> {
    var x = x0; var y = y0; var z = z0;
    let a0 = (x + y + z) * (1.0 / 3.0);
    let q = RF_Q * max(max(cabs(a0 - x), cabs(a0 - y)), cabs(a0 - z));
    var a = a0; var f = 1.0; var n = 0;
    loop {
        if (!(q * f >= cabs(a) && n < 60)) { break; }
        let sx = csqrt(x); let sy = csqrt(y); let sz = csqrt(z);
        let lam = cmul(sx, sy) + cmul(sy, sz) + cmul(sz, sx);
        x = (x + lam) * 0.25; y = (y + lam) * 0.25; z = (z + lam) * 0.25; a = (a + lam) * 0.25;
        f *= 0.25; n += 1;
    }
    let xx = cdiv((a0 - x0) * f, a); let yy = cdiv((a0 - y0) * f, a); let zz = -xx - yy;
    let e2 = cmul(xx, yy) - cmul(zz, zz); let e3 = cmul(cmul(xx, yy), zz);
    let s = vec2(1.0, 0.0) - e2 * 0.1 + e3 * (1.0 / 14.0) + cmul(e2, e2) * (1.0 / 24.0) - cmul(e2, e3) * (3.0 / 44.0);
    return cdiv(s, csqrt(a));
}
fn rc1(e: f32) -> f32 {
    if (abs(e) < 1e-2) {
        var s = 0.0; var t = 1.0;
        for (var k = 0; k < 8; k++) { s += t / f32(2 * k + 1); t *= -e; }
        return s;
    }
    if (e > 0.0) { let r = sqrt(e); return atan(r) / r; }
    let r = sqrt(-e);
    return 0.5 * log((1.0 + r) / (1.0 - r)) / r;
}
fn rj(x0: f32, y0: f32, z0: f32, p0: f32) -> f32 {
    var x = x0; var y = y0; var z = z0; var p = p0;
    let a0 = (x + y + z + 2.0 * p) / 5.0;
    let delta = (p - x) * (p - y) * (p - z);
    let q = RJ_Q * max(max(abs(a0 - x), abs(a0 - y)), max(abs(a0 - z), abs(a0 - p)));
    var a = a0; var f = 1.0; var sum = 0.0; var n = 0;
    loop {
        if (!(q * f >= abs(a) && n < 60)) { break; }
        let sx = sqrt(x); let sy = sqrt(y); let sz = sqrt(z); let sp = sqrt(p);
        let lam = sx * sy + sy * sz + sz * sx;
        let d = (sp + sx) * (sp + sy) * (sp + sz);
        let e = delta * f * f * f / (d * d);
        sum += f / d * rc1(e);
        x = 0.25 * (x + lam); y = 0.25 * (y + lam); z = 0.25 * (z + lam); p = 0.25 * (p + lam); a = 0.25 * (a + lam);
        f *= 0.25; n += 1;
    }
    let xx = (a0 - x0) * f / a; let yy = (a0 - y0) * f / a; let zz = (a0 - z0) * f / a;
    let pp = -0.5 * (xx + yy + zz);
    let e2 = xx * yy + xx * zz + yy * zz - 3.0 * pp * pp;
    let e3 = xx * yy * zz + 2.0 * e2 * pp + 4.0 * pp * pp * pp;
    let e4 = (2.0 * xx * yy * zz + e2 * pp + 3.0 * pp * pp * pp) * pp;
    let e5 = xx * yy * zz * pp * pp;
    let s = 1.0 - 3.0 * e2 / 14.0 + e3 / 6.0 + 9.0 * e2 * e2 / 88.0 - 3.0 * e4 / 22.0 - 9.0 * e2 * e3 / 52.0 + 3.0 * e5 / 26.0;
    return f * s / (a * sqrt(a)) + 6.0 * sum;
}

// ---------------- Jacobi (one parameter per ray: module-private state) ----------------
var<private> J_m: f32;
var<private> J_mc: f32;
var<private> J_k: f32;
var<private> J_land: array<vec2<f32>, 32>;
var<private> J_nl: i32;

fn jac_new(m: f32, mc: f32) {
    J_m = m; J_mc = mc; J_k = rf(0.0, mc, 1.0);
    var a = 1.0; var b = sqrt(mc); J_nl = 0;
    if (m > 0.0) {
        var c = sqrt(m);
        loop {
            J_land[J_nl] = vec2(a, c);
            // stop on the last slot so J_land[J_nl] is always a computed level (see `Jac::new` in grkit-render)
            if (abs(c) <= 1e-7 * a || J_nl >= 31) { break; }
            let an = 0.5 * (a + b); c = 0.5 * (a - b); b = sqrt(a * b); a = an;
            J_nl += 1;
        }
    }
}
fn sncndn_red(u: f32) -> vec3<f32> {
    if (J_nl == 0) { return vec3(sin(u), cos(u), 1.0); }
    let n = J_nl;
    var phi = ldexp(J_land[n].x, n) * u;
    for (var j = n; j >= 1; j--) {
        let ac = J_land[j];
        phi = 0.5 * (phi + asin(clamp(ac.y / ac.x * sin(phi), -1.0, 1.0)));
    }
    let s = sin(phi); let c = cos(phi);
    return vec3(s, c, sqrt(J_mc + J_m * c * c));
}
fn reduce(u: f32) -> vec2<f32> { let j = rnd(u / (2.0 * J_k)); return vec2(j, u - 2.0 * J_k * j); }
fn sncndn(u: f32) -> vec3<f32> {
    let jr = reduce(u);
    let r = sncndn_red(jr.y);
    if ((i32(abs(jr.x)) & 1) == 0) { return r; }
    return vec3(-r.x, -r.y, r.z);
}
fn jac_f(phi: f32) -> f32 {
    let j = rnd(phi / PI); let p = phi - PI * j;
    let s = sin(p); let c = cos(p);
    return 2.0 * J_k * j + s * rf(c * c, c * c + J_mc * s * s, 1.0);
}
fn pi_c(n: f32, nc: f32) -> f32 { return J_k + n / 3.0 * rj(0.0, J_mc, 1.0, nc); }
fn pi_w(n: f32, nc: f32, w: f32, pic: f32) -> f32 {
    let jr = reduce(w);
    let r = sncndn_red(jr.y);
    return 2.0 * jr.x * pic + jr.y + n / 3.0 * r.x * r.x * r.x * rj(r.y * r.y, r.z * r.z, 1.0, nc + n * r.y * r.y);
}

// ---------------- roots of r⁴ + A r² + B r + C ----------------
struct Roots { nr: i32, re: vec4<f32>, z0: vec2<f32>, z1: vec2<f32>, };
struct Q2 { real: bool, x: vec2<f32>, z: vec2<f32>, };

fn quartic(a: f32, b: f32, c: f32, r: f32) -> vec2<f32> {
    let r2 = r * r;
    return vec2((r2 + a) * r2 + b * r + c, (4.0 * r2 + 2.0 * a) * r + b);
}
fn polish(a: f32, b: f32, c: f32, r0: f32) -> f32 {
    var r = r0; var f = quartic(a, b, c, r).x;
    for (var i = 0; i < 4; i++) {
        let d = quartic(a, b, c, r).y;
        if (d == 0.0 || f == 0.0) { break; }
        let rn = r - f / d; let fnew = quartic(a, b, c, rn).x;
        if (abs(fnew) < abs(f)) { r = rn; f = fnew; } else { break; }
    }
    return r;
}
fn quartic_c(a: f32, b: f32, c: f32, z: vec2<f32>) -> array<vec2<f32>, 2> {
    let z2 = cmul(z, z);
    let f = cmul(z2 + vec2(a, 0.0), z2) + z * b + vec2(c, 0.0);
    let d = cmul(z2 * 4.0 + vec2(2.0 * a, 0.0), z) + vec2(b, 0.0);
    return array<vec2<f32>, 2>(f, d);
}
fn polish_c(a: f32, b: f32, c: f32, z0: vec2<f32>) -> vec2<f32> {
    var z = z0; var f = quartic_c(a, b, c, z)[0];
    for (var i = 0; i < 4; i++) {
        let d = quartic_c(a, b, c, z)[1];
        if (cabs(d) == 0.0 || cabs(f) == 0.0) { break; }
        let zn = z - cdiv(f, d); let fnew = quartic_c(a, b, c, zn)[0];
        if (cabs(fnew) < cabs(f)) { z = zn; f = fnew; } else { break; }
    }
    return z;
}
fn quad2(p: f32, q: f32) -> Q2 {
    let disc = 0.25 * p * p - q;
    if (disc >= 0.0) {
        let t = -0.5 * p - select(sqrt(disc), -sqrt(disc), p < 0.0);
        var x1 = 0.0; var x2 = 0.0;
        if (t != 0.0) { x1 = t; x2 = q / t; }
        return Q2(true, vec2(min(x1, x2), max(x1, x2)), vec2(0.0));
    }
    return Q2(false, vec2(0.0), vec2(-0.5 * p, sqrt(-disc)));
}
fn cbrt(x: f32) -> f32 { if (x == 0.0) { return 0.0; } return sign(x) * pow(abs(x), 1.0 / 3.0); }
fn resolvent(a: f32, b: f32, c: f32) -> f32 {
    let b2 = -a; let c2 = -4.0 * c; let d2 = 4.0 * a * c - b * b;
    let p = c2 - b2 * b2 / 3.0;
    let q = 2.0 * b2 * b2 * b2 / 27.0 - b2 * c2 / 3.0 + d2;
    let disc = 0.25 * q * q + p * p * p / 27.0;
    var t = 0.0;
    if (disc > 0.0) {
        let u = cbrt(-0.5 * q - select(sqrt(disc), -sqrt(disc), q < 0.0));
        if (u != 0.0) { t = u - p / (3.0 * u); }
    } else if (p < 0.0) {
        let rr = sqrt(-p / 3.0);
        let arg = clamp(-0.5 * q / (rr * rr * rr), -1.0, 1.0);
        t = 2.0 * rr * cos(acos(arg) / 3.0);
    }
    var y = max(t - b2 / 3.0, a);
    for (var i = 0; i < 3; i++) {
        let f = ((y + b2) * y + c2) * y + d2;
        let d = (3.0 * y + 2.0 * b2) * y + c2;
        if (d <= 0.0 || f == 0.0) { break; }
        y = max(y - f / d, a);
    }
    return y;
}
fn sq_or_im(x: f32) -> Q2 {
    if (x >= 0.0) { let s = sqrt(x); return Q2(true, vec2(-s, s), vec2(0.0)); }
    return Q2(false, vec2(0.0), vec2(0.0, sqrt(-x)));
}
fn roots(a: f32, b: f32, c: f32) -> Roots {
    let scale = 1.0 + max(abs(a), max(sqrt(abs(b)), sqrt(abs(c))));
    var q1: Q2; var q2: Q2;
    var biq = abs(b) <= 1e-6 * scale * scale * sqrt(scale);
    var y = 0.0; var s = 0.0; var forced = false;
    if (!biq) {
        y = resolvent(a, b, c);
        s = sqrt(max(y - a, 0.0));
        if (s == 0.0) { biq = true; forced = true; } // the f64 code recurses with B = 0 here
    }
    let bb = select(b, 0.0, forced);
    if (biq) {
        let qq = quad2(a, c);
        if (qq.real) { q1 = sq_or_im(qq.x.x); q2 = sq_or_im(qq.x.y); }
        else {
            let w = csqrt(qq.z);
            q1 = Q2(false, vec2(0.0), vec2(-w.x, w.y)); q2 = Q2(false, vec2(0.0), w);
        }
    } else {
        q1 = quad2(-s, 0.5 * y + b / (2.0 * s));
        q2 = quad2(s, 0.5 * y - b / (2.0 * s));
    }
    var re = array<f32, 4>(0.0, 0.0, 0.0, 0.0); var nr = 0;
    var cx = array<vec2<f32>, 2>(vec2(0.0), vec2(0.0)); var nc = 0;
    var qs = array<Q2, 2>(q1, q2);
    for (var i = 0; i < 2; i++) {
        let q = qs[i];
        if (q.real) { re[nr] = polish(a, bb, c, q.x.x); re[nr + 1] = polish(a, bb, c, q.x.y); nr += 2; }
        else { let z = polish_c(a, bb, c, q.z); cx[nc] = vec2(z.x, abs(z.y)); nc += 1; }
    }
    // sort the reals ascending (insertion), the pairs by real part
    for (var i = 1; i < nr; i++) {
        var j = i;
        loop { if (j == 0 || re[j - 1] <= re[j]) { break; } let t = re[j]; re[j] = re[j - 1]; re[j - 1] = t; j -= 1; }
    }
    if (nc == 2 && cx[1].x < cx[0].x) { let t = cx[0]; cx[0] = cx[1]; cx[1] = t; }
    return Roots(nr, vec4(re[0], re[1], re[2], re[3]), cx[0], cx[1]);
}

// ---------------- radial ----------------
var<private> R_re: vec4<f32>;
var<private> R_nr: i32;
var<private> R_z: array<vec2<f32>, 2>;
var<private> R_np: i32;
// centre: kind 0 Real(x), 1 Pair(z), 2 Free(x)
var<private> C_kind: i32;
var<private> C_x: f32;
var<private> C_z: vec2<f32>;
var<private> G_a: f32;
var<private> G_rc: f32;
var<private> G_delc: f32;
var<private> G_k2: f32;

fn mino(y: f32) -> f32 {
    if (R_np == 0) {
        let yv = sqrt(max(vec4(y) - R_re, vec4(0.0)));
        let u12 = yv.x * yv.y + yv.z * yv.w; let u13 = yv.x * yv.z + yv.y * yv.w; let u14 = yv.x * yv.w + yv.y * yv.z;
        return 2.0 * rf(u12 * u12, u13 * u13, u14 * u14);
    }
    if (R_np == 1) {
        let y1 = sqrt(max(y - R_re.x, 0.0)); let y2 = sqrt(max(y - R_re.y, 0.0));
        let yz = csqrt(vec2(y, 0.0) - R_z[0]); let yzb = vec2(yz.x, -yz.y);
        let u12 = y1 * y2 + dot(yz, yz);
        let u13 = yz * y1 + yzb * y2; let u14 = yzb * y1 + yz * y2;
        return 2.0 * rf_c(vec2(u12 * u12, 0.0), cmul(u13, u13), cmul(u14, u14)).x;
    }
    let y1 = csqrt(vec2(y, 0.0) - R_z[0]); let y3 = csqrt(vec2(y, 0.0) - R_z[1]);
    let u12 = dot(y1, y1) + dot(y3, y3);
    let u13 = 2.0 * cmul(y1, y3).x; let u14 = 2.0 * cmul(y1, vec2(y3.x, -y3.y)).x;
    return 2.0 * rf(u12 * u12, u13 * u13, u14 * u14);
}
fn qfun(r: f32) -> f32 {
    var prod = 1.0; var num = 1.0; var done_c = false;
    for (var i = 0; i < R_nr; i++) {
        let d = r - R_re[i];
        if (C_kind == 0 && !done_c && R_re[i] == C_x) { num = sqrt(max(d, 0.0)); done_c = true; continue; }
        prod *= d;
    }
    for (var i = 0; i < R_np; i++) {
        let z = R_z[i];
        let m2 = (r - z.x) * (r - z.x) + z.y * z.y;
        if (C_kind == 1 && !done_c && all(z == C_z)) { num = (r - z.x) / sqrt(m2); done_c = true; continue; }
        prod *= m2;
    }
    if (C_kind == 2) { return (r - C_x) / sqrt(max(prod, 0.0)); }
    return num / sqrt(max(prod, 0.0));
}
fn gfun(r: f32) -> f32 {
    let a = G_a;
    let del = r * r - 2.0 * r + a * a;
    return a * qfun(r) * (2.0 * G_delc - G_k2 * (r + G_rc - 2.0)) / (del * G_delc);
}
// the change of variable of `remainder`: mode 0 [lo, ∞) via r = lo + c w², w = t/(1−t); mode 1 [lo, hi] via r = lo + span t²
fn integrand(mode: i32, lo: f32, span: f32, t: f32) -> f32 {
    if (mode == 0) {
        if (t >= 1.0) { return 0.0; }
        let c = max(lo, 1.0);
        let w = t / (1.0 - t);
        return gfun(lo + c * w * w) * (2.0 * c * w / ((1.0 - t) * (1.0 - t)));
    }
    return gfun(lo + span * t * t) * 2.0 * span * t;
}
const XGK = array<f32, 8>(0.991455371120812639, 0.949107912342758525, 0.864864423359769073, 0.741531185599394440,
                          0.586087235467691130, 0.405845151377397167, 0.207784955007898468, 0.0);
const WGK = array<f32, 8>(0.022935322010529225, 0.063092092629978553, 0.104790010322250184, 0.140653259715525919,
                          0.169004726639267903, 0.190350578064785410, 0.204432940075298892, 0.209482141084727828);
const WG = array<f32, 4>(0.129484966168869693, 0.279705391489276668, 0.381830050505118945, 0.417959183673469388);

var<private> EVALS: u32;
// adaptive GK15 on [0, 1]; f32 tolerance, depth ≤ 24 and at most 512 panels per call
fn remainder(mode: i32, lo: f32, hi: f32, tol: f32) -> f32 {
    if (mode == 1 && !(hi > lo)) { return 0.0; }
    let span = hi - lo;
    var stack: array<vec3<f32>, 26>;
    stack[0] = vec3(0.0, 1.0, 0.0);
    var top = 1; var sum = 0.0; var panels = 0;
    loop {
        if (top == 0) { break; }
        top -= 1;
        let e3 = stack[top];
        let a = e3.x; let b = e3.y; let depth = e3.z;
        let c = 0.5 * (a + b); let h = 0.5 * (b - a);
        let fc = integrand(mode, lo, span, c);
        var k = WGK[7] * fc; var g = WG[3] * fc;
        for (var i = 0; i < 7; i++) {
            let x = h * XGK[i];
            let s = integrand(mode, lo, span, c - x) + integrand(mode, lo, span, c + x);
            k += WGK[i] * s;
            if (i % 2 == 1) { g += WG[i / 2] * s; }
        }
        let v = k * h; let e = abs((k - g) * h);
        EVALS += 15u; panels += 1;
        if (e <= tol * max(b - a, 1e-6) || depth >= 24.0 || !(e <= 3.0e38) || panels >= 512) {
            sum += v;
        } else {
            let mid = 0.5 * (a + b);
            stack[top] = vec3(a, mid, depth + 1.0);
            stack[top + 1] = vec3(mid, b, depth + 1.0);
            top += 2;
        }
    }
    return sum;
}

// ---------------- one ray ----------------
fn trace(d: vec3<f32>) -> vec4<f32> {
    let CAPT = vec4(0.0, 0.0, 0.0, -1.0);
    let a = P.a;
    let e = P.alpha - P.omega * P.varpi * d.z;
    if (!(e > 0.0)) { return CAPT; }
    let lam = -P.varpi * d.z / e;
    let qth = -sqrt(P.sig) * d.y / e;
    let eta = qth * qth + P.uo * P.uo * (lam * lam / (P.so * P.so) - a * a);

    // radial
    let rt = roots(a * a - eta - lam * lam, 2.0 * (eta + (lam - a) * (lam - a)), -a * a * eta);
    R_nr = rt.nr; R_re = rt.re;
    if (rt.nr == 4) { R_np = 0; }
    else if (rt.nr == 2) { R_np = 1; R_z[0] = rt.z0; }
    else { R_np = 2; R_z[0] = rt.z0; R_z[1] = rt.z1; }
    let ro = P.ro;
    let tol_r = 1e-6 * ro;
    let has_max = R_nr > 0;
    let rmax = select(0.0, R_re[max(R_nr - 1, 0)], has_max);
    var lo = ro; var turn = false;
    if (d.x >= 0.0) {
        if (has_max && rmax > ro + tol_r) { return CAPT; }
    } else {
        if (has_max && rmax > P.rp && rmax <= ro + tol_r) { lo = min(rmax, ro); turn = true; }
        else { return CAPT; }
    }
    var g_total: f32;
    if (turn) { g_total = 2.0 * mino(lo) - mino(ro); } else { g_total = mino(ro); }

    C_kind = 2; C_x = lo;
    if (has_max && rmax > P.rp) { C_kind = 0; C_x = rmax; }
    if (C_kind == 2) {
        var found = false; var best = vec2(0.0);
        for (var i = 0; i < R_np; i++) {
            let z = R_z[i];
            if (!found || z.x > best.x) { best = z; found = true; }
        }
        if (found && best.x > P.rp + 0.01 * (1.0 - P.rp + 1.0)) { C_kind = 1; C_z = best; }
    }
    var rc = C_x;
    if (C_kind == 1) { rc = C_z.x; }
    G_a = a; G_rc = rc; G_delc = rc * rc - 2.0 * rc + a * a; G_k2 = 2.0 * rc - a * lam;
    let fc = a * G_k2 / G_delc;
    let tol = 1e-6;
    var rem = 0.0;
    if (a != 0.0) {
        if (turn) { rem += remainder(1, lo, ro, tol); }
        if (C_kind == 1 && rc > lo) { rem += remainder(1, lo, rc, tol); rem += remainder(0, rc, 0.0, tol); }
        else { rem += remainder(0, lo, 0.0, tol); }
    }
    var phi_r = 0.0;
    if (a != 0.0) { phi_r = fc * g_total + rem; }

    // polar
    let s_th = select(-1.0, 1.0, d.y >= 0.0);
    let uo = P.uo;
    let ssum = eta + lam * lam - a * a;
    let sd = sqrt(max(ssum * ssum + 4.0 * a * a * eta, 0.0));
    var u_end: f32; var s_end: f32; var phi_t: f32; var order: f32;
    let vortical = a != 0.0 && (eta < 0.0 || (eta == 0.0 && ssum < 0.0));
    if (!vortical) {
        var xp: f32; var xm: f32;
        if (ssum >= 0.0) {
            xm = -0.5 * (ssum + sd);
            xp = select(0.0, -a * a * eta / xm, xm != 0.0);
        } else {
            xp = 0.5 * (-ssum + sd);
            xm = -a * a * eta / xp;
        }
        xm = min(xm, -TINY);
        let up = clamp(-eta / xm, 0.0, 1.0);
        let t = eta - lam * lam + a * a;
        var upc: f32;
        if (t >= 0.0) { upc = 2.0 * lam * lam * eta / ((t + sd) * (-xm)); } else { upc = (sd - t) / (2.0 * (-xm)); }
        upc = clamp(upc, 0.0, 1.0);
        let span = xp - xm;
        let m = xp / span; let mc = -xm / span; let kap = sqrt(span);
        jac_new(m, mc);
        let k = J_k;
        let gap = max(P.so * P.so * qth * qth / (a * a * uo * uo - xm), 0.0);
        var psi0 = k;
        if (up > 0.0) { psi0 = jac_f(atan2(sqrt(gap), uo)); }
        let psi1 = psi0 + s_th * kap * g_total;
        let sc = sncndn(psi1);
        let sq = sqrt(up);
        u_end = sq * sc.y;
        let one_m_abs = upc / (1.0 + sq) + sq * sc.x * sc.x / (1.0 + abs(sc.y));
        s_end = sqrt(one_m_abs * (1.0 + abs(u_end)));
        order = floor(kap * g_total / (2.0 * k));
        let chi0 = psi0 - k; let chi1 = psi1 - k;
        if (up == 0.0) {
            phi_t = lam * g_total;
        } else {
            let n = m + up * mc; let nc = upc * mc;
            if (nc > 0.0 && lam != 0.0) {
                let pic = pi_c(n, nc);
                let h1 = m / n * chi1 + up * mc / n * pi_w(n, nc, chi1, pic);
                let h0 = m / n * chi0 + up * mc / n * pi_w(n, nc, chi0, pic);
                phi_t = lam * s_th * (h1 - h0) / kap;
            } else {
                phi_t = PI * abs(floor((chi1 + k) / (2.0 * k)) - floor((chi0 + k) / (2.0 * k)));
            }
        }
    } else {
        let xp = 0.5 * (-ssum + sd);
        let xm = max(-a * a * eta / xp, TINY * xp);
        let up = xp / (a * a); let um = xm / (a * a);
        let den = 2.0 * a * a + ssum + sd;
        var upc = 1.0 - up;
        if (den > 0.0) { upc = 2.0 * lam * lam / den; }
        let m = (xp - xm) / xp; let mc = xm / xp; let kap = sqrt(xp);
        jac_new(m, mc);
        let k = J_k;
        let sv = select(-1.0, 1.0, uo >= 0.0);
        var psi0 = 0.0;
        if (xp > xm) {
            let x0 = a * a * uo * uo;
            let span = xp - xm;
            var sn2 = 0.0; var cn2 = 1.0;
            if (x0 >= 0.5 * (xp + xm)) {
                let gap = max(P.so * P.so * qth * qth / (x0 - xm), 0.0);
                sn2 = clamp(gap / (up * m), 0.0, 1.0);
                cn2 = clamp((x0 - xm) / span, 0.0, 1.0);
            } else {
                let low = max(P.so * P.so * qth * qth / (xp - x0), 0.0);
                sn2 = clamp((xp - x0) / span, 0.0, 1.0);
                cn2 = clamp(low / (up * m), 0.0, 1.0);
            }
            psi0 = jac_f(atan2(sqrt(sn2), sqrt(cn2)));
        }
        let psi1 = psi0 + s_th * sv * kap * g_total;
        let sc = sncndn(psi1);
        u_end = sv * sqrt(up) * sc.z;
        s_end = sqrt(max(upc + up * m * sc.x * sc.x, 0.0));
        order = floor(kap * g_total / (2.0 * k));
        let p = 1.0 - um; let n = m / p; let nc = um * upc / (up * p);
        if (nc > 0.0 && lam != 0.0) {
            let pic = pi_c(n, nc);
            let h1 = (psi1 - k) + um / p * pi_w(n, nc, psi1 - k, pic);
            let h0 = (psi0 - k) + um / p * pi_w(n, nc, psi0 - k, pic);
            phi_t = lam * s_th * sv * (h1 - h0) / kap;
        } else {
            phi_t = PI * abs(floor(psi1 / (2.0 * k)) - floor(psi0 / (2.0 * k)));
        }
    }
    let phi = -(phi_r + phi_t);
    // reduce φ to [−π, π] before sin/cos: WGSL's sin and cos are only specified there
    let ph = phi - 2.0 * PI * rnd(phi / (2.0 * PI));
    let nn = sqrt(s_end * s_end + u_end * u_end);
    return vec4(s_end * cos(ph) / nn, s_end * sin(ph) / nn, u_end / nn, max(order, 0.0));
}

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let id = gid.x + P.offset;
    if (gid.x >= P.count) { return; }
    let ss = P.ss;
    let per = ss * ss;
    let pix = id / per; let sub = id % per;
    let px = pix % P.w; let py = pix / P.w;
    let sx = sub % ss; let sy = sub / ss;
    let fx = (f32(px) + (f32(sx) + 0.5) / f32(ss)) / f32(P.w);
    let fy = (f32(py) + (f32(sy) + 0.5) / f32(ss)) / f32(P.h);
    let u = (2.0 * fx - 1.0) * P.aspect;
    let v = 1.0 - 2.0 * fy;
    let d = normalize(P.f * P.look.xyz + u * P.right.xyz + v * P.up.xyz);
    EVALS = 0u;
    OUT[id] = trace(d);
}
