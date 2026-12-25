// The rays of grkit-exotic in f32: a white hole's (mode 0) by the path equation of `hole::binet`, a warp bubble's
// (mode 1) by the ray optics of `bubble::optics`. Same steps, same strides; see those modules for the physics.

struct Params {
    mode: u32,
    offset: u32,
    count: u32,
    natario: u32,
    // hole
    q2: f32,
    r_eye: f32,
    root_a: f32,
    u_in: f32,
    // both: steps to a radian, or to the wall
    fine: f32,
    v: f32,
    inner: f32,
    outer: f32,
    ship: f32,
    inside: u32, // 0 dark, 1 dust, 2 another universe
    centre: u32,
    pad: u32,
    eye: vec4<f32>,
};
@group(0) @binding(0) var<uniform> P: Params;
@group(0) @binding(1) var<storage, read> look: array<vec4<f32>>;
// two per ray: (direction, fate) and (g, steps, 0, 0)
@group(0) @binding(2) var<storage, read_write> out: array<vec4<f32>>;

const DARK = 0.0;
const SKY = 1.0;
const SURFACE = 2.0;
const OTHER = 3.0;

struct Hit { a: vec4<f32>, b: vec4<f32> };

fn bend(b2: f32, u: f32) -> f32 {
    return -b2 * u * (1.0 - u * (3.0 - 2.0 * P.q2 * u));
}
fn stride(b2: f32, s: vec2<f32>, h: f32) -> vec2<f32> {
    let k1 = vec2(s.y, bend(b2, s.x));
    let a = s + 0.5 * h * k1;
    let k2 = vec2(a.y, bend(b2, a.x));
    let b = s + 0.5 * h * k2;
    let k3 = vec2(b.y, bend(b2, b.x));
    let c = s + h * k3;
    let k4 = vec2(c.y, bend(b2, c.x));
    return s + h / 6.0 * (k1 + 2.0 * (k2 + k3) + k4);
}
const TAU = 6.28318530717958648;

fn hole(d: vec3<f32>) -> Hit {
    let s = length(d.yz);
    var across = vec2(1.0, 0.0);
    if (s > 0.0) { across = d.yz / s; }
    let b = P.r_eye * s / P.root_a;
    let b2 = b * b;
    var y = vec2(1.0 / P.r_eye, -d.x);
    var sig = 0.0;
    var deep = false;
    let u_plus = 1.0 / (1.0 + sqrt(1.0 - P.q2));
    var n = 0.0;
    for (var i = 0; i < 6000; i++) {
        let h = 1.0 / (P.fine * sqrt(0.25 + b2 * (1.0 + y.x * (6.0 + 6.0 * P.q2 * y.x))));
        let z = stride(b2, y, h);
        n += 1.0;
        deep = deep || z.x > u_plus;
        var end = -1.0;
        if (z.x <= 0.0) { end = 0.0; }
        if (P.inside != 2u && z.x >= P.u_in) { end = P.u_in; }
        if (end >= 0.0) {
            var x = h * (end - y.x) / (z.x - y.x);
            var e = y;
            for (var k = 0; k < 3; k++) {
                e = stride(b2, y, x);
                x += (end - e.x) / e.y;
            }
            var phi = b * (sig + x);
            phi -= TAU * round(phi / TAU);
            let dir = vec3(cos(phi), sin(phi) * across);
            var g = 1.0 / P.root_a;
            if (end > 0.0) {
                if (P.inside == 0u) { break; }
                let s2 = end * (2.0 - P.q2 * end);
                g = (1.0 + sqrt(s2) * e.y) / ((1.0 + s2 * b2 * end * end) * P.root_a);
                return Hit(vec4(dir, SURFACE), vec4(g, n, 0.0, 0.0));
            }
            return Hit(vec4(dir, select(SKY, OTHER, P.inside == 2u && deep)), vec4(g, n, 0.0, 0.0));
        }
        y = z;
        sig += h;
        if (sig * b > 60.0) { break; }
    }
    return Hit(vec4(0.0, 0.0, 0.0, DARK), vec4(0.0, n, 0.0, 0.0));
}

struct Ray { x: vec3<f32>, p: vec3<f32> };

// backwards in time: dx/ds = -(n + w), dp/ds = grad(beta . p)
fn rate(y: Ray) -> Ray {
    let r = length(y.x);
    let w = P.outer - P.inner;
    let q = clamp((P.outer - r) / w, 0.0, 1.0);
    let k = 1.0 - q;
    let h0 = 1.0 / max(r, 1e-20);
    let qk = q * k;
    let f = q * q * q * q * (35.0 - q * (84.0 - q * (70.0 - 20.0 * q)));
    let d1 = -140.0 * qk * qk * qk / w;
    let h = 0.5 * d1 * h0;
    var grad: vec3<f32>;
    var beta: vec3<f32>;
    if (P.natario == 0u) {
        grad = (2.0 * P.v * h * y.p.x) * y.x;
        beta = vec3(P.v * f, 0.0, 0.0);
    } else {
        let d2 = 420.0 * qk * qk * (1.0 - 2.0 * q) / (w * w);
        let hr = 0.5 * (d2 - d1 * h0) * h0 * h0;
        let rho2 = dot(y.x.yz, y.x.yz);
        let side = dot(y.x.yz, y.p.yz);
        let c = P.v * ((2.0 * h + hr * rho2) * y.p.x - hr * y.x.x * side);
        let vh = P.v * h;
        grad = c * y.x + vec3(-vh * side, vh * (2.0 * y.x.yz * y.p.x - y.x.x * y.p.yz));
        beta = vec3(P.v * (f + h * rho2), -vh * y.x.x * y.x.yz);
    }
    return Ray(-(normalize(y.p) + beta - vec3(P.v, 0.0, 0.0)), grad);
}
fn shifted(y: Ray, k: Ray, c: f32) -> Ray { return Ray(y.x + c * k.x, y.p + c * k.p); }

// the nearer s > 0 with |x + c s| = r, or -1
fn first(x: vec3<f32>, c: vec3<f32>, r: f32) -> f32 {
    let xc = dot(x, c);
    if (xc >= 0.0) { return -1.0; }
    let m = cross(x, c);
    let d = r * r * dot(c, c) - dot(m, m);
    if (d < 0.0) { return -1.0; }
    return (dot(x, x) - r * r) / (-xc + sqrt(d));
}
fn sky(e: f32, n: vec3<f32>, steps: f32) -> Hit {
    return Hit(vec4(-n, SKY), vec4((1.0 - P.v * n.x) / e, steps, 0.0, 0.0));
}

fn bubble(d: vec3<f32>) -> Hit {
    let n0 = -d;
    var x = P.eye.xyz;
    var e = 1.0;
    if (P.centre == 1u) {
        x = d * P.inner;
    } else {
        e = 1.0 - P.v * n0.x;
        let c = vec3(P.v, 0.0, 0.0) - n0;
        let s = first(x, c, P.outer);
        if (s < 0.0) { return sky(e, n0, 0.0); }
        x += c * s;
    }
    var y = Ray(x, n0);
    let h = (P.outer - P.inner) / (P.fine * (1.0 + abs(P.v)));
    var grown = 0.0;
    let most = i32(min(60.0 * P.outer / h, 200000.0));
    for (var i = 0; i < most; i++) {
        let k1 = rate(y);
        let k2 = rate(shifted(y, k1, 0.5 * h));
        let k3 = rate(shifted(y, k2, 0.5 * h));
        let k4 = rate(shifted(y, k3, h));
        y.x += h / 6.0 * (k1.x + 2.0 * (k2.x + k3.x) + k4.x);
        // only the direction of p steers, and p can grow without bound:
        // so it is kept at length 1, and the logarithm of what is taken off gives the shift
        let p = y.p + h / 6.0 * (k1.p + 2.0 * (k2.p + k3.p) + k4.p);
        let size = length(p);
        let n = p / size;
        grown += log(size);
        y.p = n;
        if (grown > 230.0) { break; } // held in the wall, as `HELD` in bubble.rs
        let r2 = dot(y.x, y.x);
        if (r2 >= P.outer * P.outer) {
            if (-dot(y.x, n - vec3(P.v, 0.0, 0.0)) > 0.0) {
                return Hit(vec4(-n, SKY), vec4(exp(-grown), f32(i), 0.0, 0.0));
            }
        } else if (r2 <= P.inner * P.inner && dot(y.x, n) > 0.0) {
            if (P.ship > 0.0 && P.centre == 0u) {
                let s = first(y.x, -n, P.ship);
                if (s >= 0.0) {
                    return Hit(vec4((y.x - n * s) / P.ship, SURFACE), vec4(1.0 / e, f32(i), 0.0, 0.0));
                }
            }
            let b = dot(y.x, n);
            y.x -= n * (b + sqrt(max(b * b + P.inner * P.inner - r2, 0.0)));
        }
    }
    return Hit(vec4(0.0, 0.0, 0.0, DARK), vec4(0.0, f32(most), 0.0, 0.0));
}

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    if (id.x >= P.count) { return; }
    let i = P.offset + id.x;
    let d = look[i].xyz;
    var h: Hit;
    if (P.mode == 0u) { h = hole(d); } else { h = bubble(d); }
    out[2u * i] = h.a;
    out[2u * i + 1u] = h.b;
}
