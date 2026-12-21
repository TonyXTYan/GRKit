// Merger rays on the GPU, f32: a port of grkit_render::merger's backward ray tracing through the time-dependent
// superposed Kerr–Schild metric (two holes on tabulated orbits, blended into the remnant). Preview grade: the f64
// CPU renderer is the oracle (see merger.rs and the README).
//
// Times are relative to the camera time and orbital phases relative to a per-hole reference phase, both taken off
// in f64 on the CPU before the tables are rounded to f32, so f32 never holds a large time or angle.
// The metric's first derivatives come from four-lane forward mode (J), as on the CPU (Jet4).

struct HoleP {
    m: f32,
    a: f32,
    f: f32,
    cap: f32, // capture radius: margin × √(r₊² + a²)
    off: u32, // table offset: t[n], r[n], φ[n], r''[n], φ''[n]
    n: u32,
    _p0: u32,
    _p1: u32,
}

struct Params {
    x0: vec4<f32>,
    t_c: f32,
    blend: f32,
    t_split: f32,
    max_age: f32,
    r_sky: f32,
    rtol: f32,
    atol: f32,
    h0: f32,
    h_max: f32,
    max_steps: u32,
    count: u32,
    offset: u32,
    holes: array<HoleP, 3>,
    // Preview "hug" rule: a ray older than hug_age and within hug_scale × cap of a hole is called captured
    // (hug_age ≥ 1e30: off, the reference rule).
    hug_age: f32,
    hug_scale: f32,
    _q0: u32,
    _q1: u32,
}

@group(0) @binding(0) var<uniform> P: Params;
@group(0) @binding(1) var<storage, read> tbl: array<f32>;
@group(0) @binding(2) var<storage, read> p0: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read_write> out_dir: array<vec4<f32>>;
@group(0) @binding(4) var<storage, read_write> out_steps: array<u32>;
// g = ν_observed / ν_emitted for a sky emitter at rest where the ray ended (0 unless it reached the sky).
@group(0) @binding(5) var<storage, read_write> out_g: array<f32>;

struct J {
    v: f32,
    d: vec4<f32>,
}

fn jc(c: f32) -> J { return J(c, vec4<f32>(0.0)); }
fn ja(a: J, b: J) -> J { return J(a.v + b.v, a.d + b.d); }
fn js(a: J, b: J) -> J { return J(a.v - b.v, a.d - b.d); }
fn jm(a: J, b: J) -> J { return J(a.v * b.v, a.d * b.v + a.v * b.d); }
fn jd(a: J, b: J) -> J {
    let q = a.v / b.v;
    return J(q, (a.d - q * b.d) / b.v);
}
fn jk(a: J, c: f32) -> J { return J(a.v * c, a.d * c); }
fn jsqrt(a: J) -> J {
    let s = sqrt(a.v);
    return J(s, a.d / (2.0 * s));
}

const PI: f32 = 3.14159265358979;
// A quiet NaN, from a private variable: WGSL forbids a constant expression that evaluates to NaN (Chrome's and
// Safari's compilers refuse the whole shader; naga accepts it), so `bitcast<f32>(0x7fc00000u)` cannot be written.
var<private> NAN_BITS: u32 = 0x7fc00000u;
const TAU: f32 = 6.28318530717959;

// Last k with t[k] ≤ x, clamped to 0..n−2; −1 outside the table.
fn locate(off: u32, n: u32, x: f32) -> i32 {
    if (n < 2u) {
        return -1;
    }
    if (!(x >= tbl[off]) || !(x <= tbl[off + n - 1u])) {
        return -1;
    }
    // c = count of samples ≤ x, in [lo, hi] = [1, n].
    var lo: u32 = 1u;
    var hi: u32 = n;
    loop {
        if (lo >= hi) { break; }
        let mid = (lo + hi + 1u) / 2u;
        if (tbl[off + mid - 1u] <= x) { lo = mid; } else { hi = mid - 1u; }
    }
    return i32(clamp(lo, 1u, n - 1u) - 1u);
}

// Natural cubic spline on interval i: value and derivative, in J.
fn spline(off: u32, n: u32, which: u32, t: J, i: u32) -> array<J, 2> {
    let ys = off + which * n;
    let ms = off + (which + 2u) * n;
    let x0 = tbl[off + i];
    let x1 = tbl[off + i + 1u];
    let h = x1 - x0;
    let a = jk(js(jc(x1), t), 1.0 / h);
    let b = js(jc(1.0), a);
    let h26 = h * h / 6.0;
    let m0 = tbl[ms + i];
    let m1 = tbl[ms + i + 1u];
    let y0 = tbl[ys + i];
    let y1 = tbl[ys + i + 1u];
    let a3 = js(jm(jm(a, a), a), a);
    let b3 = js(jm(jm(b, b), b), b);
    let v = ja(ja(jk(a, y0), jk(b, y1)), ja(jk(a3, m0 * h26), jk(b3, m1 * h26)));
    let da = js(jk(jm(a, a), 3.0), jc(1.0));
    let db = js(jk(jm(b, b), 3.0), jc(1.0));
    let dv = ja(js(jc((y1 - y0) / h), jk(da, m0 * h / 6.0)), jk(db, m1 * h / 6.0));
    return array<J, 2>(v, dv);
}

// Position (x, y) and velocity (vx, vy) of a hole at time t (z = 0 for all holes here). NaN outside its table.
fn state(hp: HoleP, t: J) -> array<J, 4> {
    let i = locate(hp.off, hp.n, t.v);
    if (i < 0) {
        let nan = jc(bitcast<f32>(NAN_BITS));
        return array<J, 4>(nan, nan, nan, nan);
    }
    let rr = spline(hp.off, hp.n, 1u, t, u32(i));
    let pp = spline(hp.off, hp.n, 2u, t, u32(i));
    // WGSL promises sin/cos only on [−π, π]: reduce the (relative) phase first.
    let pr = pp[0].v - TAU * round(pp[0].v / TAU);
    let sn = sin(pr);
    let cs = cos(pr);
    let s = J(sn, cs * pp[0].d);
    let c = J(cs, -(sn * pp[0].d));
    let ff = hp.f;
    let r = rr[0];
    let dr = rr[1];
    let dp = pp[1];
    return array<J, 4>(
        jk(jm(r, c), ff),
        jk(jm(r, s), ff),
        jk(js(jm(dr, c), jm(jm(r, s), dp)), ff),
        jk(ja(jm(dr, s), jm(jm(r, c), dp)), ff),
    );
}

// One hole's Kerr–Schild term (f, l_μ) at x, in the order of grkit_methods::binary::Hole::term.
fn term(hp: HoleP, x: array<J, 4>) -> array<J, 5> {
    let st = state(hp, x[0]);
    let d0 = js(x[1], st[0]);
    let d1 = js(x[2], st[1]);
    let d2 = x[3];
    let v0 = st[2];
    let v1 = st[3];
    let v2 = ja(jm(v0, v0), jm(v1, v1));
    let g = jd(jc(1.0), jsqrt(js(jc(1.0), v2)));
    let k = jd(jm(g, g), ja(g, jc(1.0)));
    let vd = ja(jm(v0, d0), jm(v1, d1));
    let kv = jm(k, vd);
    let xp0 = ja(d0, jm(kv, v0));
    let xp1 = ja(d1, jm(kv, v1));
    let xp2 = d2;
    let a = hp.a;
    let a2 = a * a;
    let rho2 = ja(ja(jm(xp0, xp0), jm(xp1, xp1)), jm(xp2, xp2));
    let dd = js(rho2, jc(a2));
    let r2 = jk(ja(dd, jsqrt(ja(jm(dd, dd), jk(jm(xp2, xp2), 4.0 * a2)))), 0.5);
    let r = jsqrt(r2);
    let ra = ja(jm(r, r), jc(a2));
    let ls0 = jd(ja(jm(r, xp0), jk(xp1, a)), ra);
    let ls1 = jd(js(jm(r, xp1), jk(xp0, a)), ra);
    let ls2 = jd(xp2, r);
    let w = jk(r, 2.0 * hp.m);
    let rr = jm(r, r);
    let f = jd(jm(rr, w), ja(jm(rr, rr), jk(jm(xp2, xp2), a2)));
    let vl = ja(jm(v0, ls0), jm(v1, ls1));
    let kvl = jm(k, vl);
    return array<J, 5>(
        f,
        jm(g, js(jc(1.0), vl)),
        js(ja(ls0, jm(kvl, v0)), jm(g, v0)),
        js(ja(ls1, jm(kvl, v1)), jm(g, v1)),
        ls2,
    );
}

// g += wgt · f l ⊗ l for one hole's term (f, l).
fn accum(g0: array<J, 16>, tl: array<J, 5>, wgt: J) -> array<J, 16> {
    // Unrolled: llvmpipe fails to compile a dynamic index into the by-value array `tl`.
    let f = jm(tl[0], wgt);
    let l = array<J, 4>(tl[1], tl[2], tl[3], tl[4]);
    let fl = array<J, 4>(jm(f, l[0]), jm(f, l[1]), jm(f, l[2]), jm(f, l[3]));
    return array<J, 16>(
        ja(g0[0], jm(fl[0], l[0])), ja(g0[1], jm(fl[0], l[1])), ja(g0[2], jm(fl[0], l[2])), ja(g0[3], jm(fl[0], l[3])),
        ja(g0[4], jm(fl[1], l[0])), ja(g0[5], jm(fl[1], l[1])), ja(g0[6], jm(fl[1], l[2])), ja(g0[7], jm(fl[1], l[3])),
        ja(g0[8], jm(fl[2], l[0])), ja(g0[9], jm(fl[2], l[1])), ja(g0[10], jm(fl[2], l[2])), ja(g0[11], jm(fl[2], l[3])),
        ja(g0[12], jm(fl[3], l[0])), ja(g0[13], jm(fl[3], l[1])), ja(g0[14], jm(fl[3], l[2])), ja(g0[15], jm(fl[3], l[3])),
    );
}

// The scene's metric with first derivatives: pair, blend, remnant by time.
fn metric(x: array<J, 4>) -> array<J, 16> {
    var gm: array<J, 16>;
    for (var i = 0u; i < 16u; i++) { gm[i] = jc(0.0); }
    gm[0] = jc(-1.0);
    gm[5] = jc(1.0);
    gm[10] = jc(1.0);
    gm[15] = jc(1.0);
    let t = x[0].v;
    var wp = jc(1.0);
    var wr = jc(0.0);
    if (t >= P.t_c + P.blend) {
        wp = jc(0.0);
        wr = jc(1.0);
    } else if (t >= P.t_c) {
        // g = (1 − w) g_pair + w g_remnant = η + (1 − w) Σ_pair + w Σ_remnant.
        let u = jk(js(x[0], jc(P.t_c)), 1.0 / P.blend);
        wr = jm(jm(u, u), js(jc(3.0), jk(u, 2.0)));
        wp = js(jc(1.0), wr);
    }
    if (t < P.t_c + P.blend) {
        gm = accum(gm, term(P.holes[0], x), wp);
        gm = accum(gm, term(P.holes[1], x), wp);
    }
    if (t >= P.t_c) {
        gm = accum(gm, term(P.holes[2], x), wr);
    }
    return gm;
}

fn inverse(a: array<f32, 16>) -> array<f32, 16> {
    let s0 = a[0] * a[5] - a[4] * a[1];
    let s1 = a[0] * a[6] - a[4] * a[2];
    let s2 = a[0] * a[7] - a[4] * a[3];
    let s3 = a[1] * a[6] - a[5] * a[2];
    let s4 = a[1] * a[7] - a[5] * a[3];
    let s5 = a[2] * a[7] - a[6] * a[3];
    let c0 = a[8] * a[13] - a[12] * a[9];
    let c1 = a[8] * a[14] - a[12] * a[10];
    let c2 = a[8] * a[15] - a[12] * a[11];
    let c3 = a[9] * a[14] - a[13] * a[10];
    let c4 = a[9] * a[15] - a[13] * a[11];
    let c5 = a[10] * a[15] - a[14] * a[11];
    let r = 1.0 / (s0 * c5 - s1 * c4 + s2 * c3 + s3 * c2 - s4 * c1 + s5 * c0);
    return array<f32, 16>(
        (a[5] * c5 - a[6] * c4 + a[7] * c3) * r,
        (-a[1] * c5 + a[2] * c4 - a[3] * c3) * r,
        (a[13] * s5 - a[14] * s4 + a[15] * s3) * r,
        (-a[9] * s5 + a[10] * s4 - a[11] * s3) * r,
        (-a[4] * c5 + a[6] * c2 - a[7] * c1) * r,
        (a[0] * c5 - a[2] * c2 + a[3] * c1) * r,
        (-a[12] * s5 + a[14] * s2 - a[15] * s1) * r,
        (a[8] * s5 - a[10] * s2 + a[11] * s1) * r,
        (a[4] * c4 - a[5] * c2 + a[7] * c0) * r,
        (-a[0] * c4 + a[1] * c2 - a[3] * c0) * r,
        (a[12] * s4 - a[13] * s2 + a[15] * s0) * r,
        (-a[8] * s4 + a[9] * s2 - a[11] * s0) * r,
        (-a[4] * c3 + a[5] * c1 - a[6] * c0) * r,
        (a[0] * c3 - a[1] * c1 + a[2] * c0) * r,
        (-a[12] * s3 + a[13] * s1 - a[14] * s0) * r,
        (a[8] * s3 - a[9] * s1 + a[10] * s0) * r,
    );
}

fn seed(y: array<f32, 8>) -> array<J, 4> {
    return array<J, 4>(
        J(y[0], vec4<f32>(1.0, 0.0, 0.0, 0.0)),
        J(y[1], vec4<f32>(0.0, 1.0, 0.0, 0.0)),
        J(y[2], vec4<f32>(0.0, 0.0, 1.0, 0.0)),
        J(y[3], vec4<f32>(0.0, 0.0, 0.0, 1.0)),
    );
}

// Contravariant u = g⁻¹ p at the position part of y.
fn raise(y: array<f32, 8>) -> vec4<f32> {
    // A var: llvmpipe fails to compile dynamic indices into a by-value (let) array.
    var gm = metric(seed(y));
    var g: array<f32, 16>;
    for (var i = 0u; i < 16u; i++) { g[i] = gm[i].v; }
    let gi = inverse(g);
    let p = vec4<f32>(y[4], y[5], y[6], y[7]);
    return vec4<f32>(
        dot(vec4<f32>(gi[0], gi[1], gi[2], gi[3]), p),
        dot(vec4<f32>(gi[4], gi[5], gi[6], gi[7]), p),
        dot(vec4<f32>(gi[8], gi[9], gi[10], gi[11]), p),
        dot(vec4<f32>(gi[12], gi[13], gi[14], gi[15]), p),
    );
}

// Hamilton's equations: dx/dλ = u, dp_μ/dλ = ½ ∂_μ g_αβ u^α u^β.
fn rhs(y: array<f32, 8>) -> array<f32, 8> {
    // A var: llvmpipe fails to compile dynamic indices into a by-value (let) array.
    var gm = metric(seed(y));
    var g: array<f32, 16>;
    for (var i = 0u; i < 16u; i++) { g[i] = gm[i].v; }
    let gi = inverse(g);
    let p = vec4<f32>(y[4], y[5], y[6], y[7]);
    let u = vec4<f32>(
        dot(vec4<f32>(gi[0], gi[1], gi[2], gi[3]), p),
        dot(vec4<f32>(gi[4], gi[5], gi[6], gi[7]), p),
        dot(vec4<f32>(gi[8], gi[9], gi[10], gi[11]), p),
        dot(vec4<f32>(gi[12], gi[13], gi[14], gi[15]), p),
    );
    var f = vec4<f32>(0.0);
    for (var a = 0u; a < 4u; a++) {
        for (var b = 0u; b < 4u; b++) {
            f += gm[a * 4u + b].d * (u[a] * u[b]);
        }
    }
    f *= 0.5;
    return array<f32, 8>(u.x, u.y, u.z, u.w, f.x, f.y, f.z, f.w);
}

fn near_a_hole(y: array<f32, 8>, scale: f32) -> bool {
    var first = 0u;
    var last = 1u;
    if (y[0] >= P.t_split) {
        first = 2u;
        last = 2u;
    }
    for (var h = first; h <= last; h++) {
        var hp = P.holes[0];
        if (h == 1u) { hp = P.holes[1]; } else if (h == 2u) { hp = P.holes[2]; }
        let st = state(hp, jc(y[0]));
        let dx = y[1] - st[0].v;
        let dy = y[2] - st[1].v;
        let dz = y[3];
        let cap = hp.cap * scale;
        if (dx * dx + dy * dy + dz * dz < cap * cap) {
            return true;
        }
    }
    return false;
}

// Dormand–Prince 5(4), as grkit_metric::ode::integrate, backwards in λ.
@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let ray = gid.x + P.offset;
    if (gid.x >= P.count) {
        return;
    }
    let pin = p0[ray];
    var y = array<f32, 8>(P.x0.x, P.x0.y, P.x0.z, P.x0.w, pin.x, pin.y, pin.z, pin.w);
    var h = -min(abs(P.h0), P.h_max);
    var k: array<array<f32, 8>, 7>;
    k[0] = rhs(y);
    var steps = 0u;
    var fate = 0u;
    // Affine rescaling: a ray that hugs a horizon backwards in time is blueshifted without bound and overflows
    // f32 (the f64 CPU only reaches 1e308). p → p/s with λ → sλ is the same null geodesic, so the momentum is
    // rescaled when it grows past 1e4 and the step sizes (and h_max) scaled to match.
    var hmax = P.h_max;
    // Product of the rescalings, so that the true momentum is p · pscale.
    var pscale = 1.0;
    loop {
        if (steps >= P.max_steps) { break; }
        for (var s = 1u; s < 7u; s++) {
            var ys = y;
            for (var i = 0u; i < 8u; i++) {
                var acc = 0.0;
                if (s == 1u) { acc = 0.2 * k[0][i]; }
                else if (s == 2u) { acc = 0.075 * k[0][i] + 0.225 * k[1][i]; }
                else if (s == 3u) { acc = (44.0 / 45.0) * k[0][i] - (56.0 / 15.0) * k[1][i] + (32.0 / 9.0) * k[2][i]; }
                else if (s == 4u) {
                    acc = (19372.0 / 6561.0) * k[0][i] - (25360.0 / 2187.0) * k[1][i] + (64448.0 / 6561.0) * k[2][i]
                        - (212.0 / 729.0) * k[3][i];
                } else if (s == 5u) {
                    acc = (9017.0 / 3168.0) * k[0][i] - (355.0 / 33.0) * k[1][i] + (46732.0 / 5247.0) * k[2][i]
                        + (49.0 / 176.0) * k[3][i] - (5103.0 / 18656.0) * k[4][i];
                } else {
                    acc = (35.0 / 384.0) * k[0][i] + (500.0 / 1113.0) * k[2][i] + (125.0 / 192.0) * k[3][i]
                        - (2187.0 / 6784.0) * k[4][i] + (11.0 / 84.0) * k[5][i];
                }
                ys[i] += h * acc;
            }
            k[s] = rhs(ys);
        }
        var y5 = y;
        var err = 0.0;
        var finite = true;
        for (var i = 0u; i < 8u; i++) {
            let s5 = (35.0 / 384.0) * k[0][i] + (500.0 / 1113.0) * k[2][i] + (125.0 / 192.0) * k[3][i]
                - (2187.0 / 6784.0) * k[4][i] + (11.0 / 84.0) * k[5][i];
            let s4 = (5179.0 / 57600.0) * k[0][i] + (7571.0 / 16695.0) * k[2][i] + (393.0 / 640.0) * k[3][i]
                - (92097.0 / 339200.0) * k[4][i] + (187.0 / 2100.0) * k[5][i] + (1.0 / 40.0) * k[6][i];
            y5[i] = y[i] + h * s5;
            let e = h * (s5 - s4);
            let sc = P.atol + P.rtol * max(abs(y[i]), abs(y5[i]));
            err = max(err, abs(e / sc));
            // NaN or inf fails every comparison: count it as not finite.
            if (!(abs(y5[i]) < 3.0e38) || !(abs(e) < 3.0e38)) { finite = false; }
        }
        if (!finite || !(err < 3.0e38)) {
            h *= 0.25;
            if (abs(h) < 1.0e-30) { break; }
            continue;
        }
        if (err <= 1.0) {
            y = y5;
            k[0] = k[6];
            steps += 1u;
            if (near_a_hole(y, 1.0) || y[0] < -P.max_age
                || (y[0] < -P.hug_age && near_a_hole(y, P.hug_scale))) { fate = 1u; break; }
            if (y[1] * y[1] + y[2] * y[2] + y[3] * y[3] > P.r_sky * P.r_sky) { fate = 2u; break; }
            var fac = 5.0;
            if (err > 0.0) { fac = clamp(0.9 * pow(err, -0.2), 0.2, 5.0); }
            h = -min(abs(h * fac), hmax);
            let pm = max(max(abs(y[4]), abs(y[5])), max(abs(y[6]), abs(y[7])));
            if (pm > 1.0e4) {
                for (var i = 4u; i < 8u; i++) { y[i] /= pm; }
                pscale *= pm;
                h *= pm;
                hmax *= pm;
                k[0] = rhs(y);
            }
        } else {
            h *= clamp(0.9 * pow(err, -0.2), 0.1, 0.9);
            if (abs(h) < 1.0e-30) { break; }
        }
    }
    var d = vec3<f32>(0.0);
    var gr = 0.0;
    if (fate == 2u) {
        let u = raise(y);
        d = normalize(-u.yzw);
        // A sky emitter at rest measures E = −p_t / √(−g_tt); the observer measured 1.
        var gm = metric(seed(y));
        gr = sqrt(max(0.0, -gm[0].v)) / (-y[4] * pscale);
    }
    if (fate == 0u) {
        // Unfinished: report where the ray stopped (relative t and the distance from the origin).
        d = vec3<f32>(y[0], length(vec3<f32>(y[1], y[2], y[3])), h);
    }
    out_dir[ray] = vec4<f32>(d, f32(fate));
    out_steps[ray] = steps;
    out_g[ray] = gr;
}
