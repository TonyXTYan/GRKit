// A view of the merger scene from traced sky maps, f32 (preview grade). One invocation per output pixel.
//
// A sky map (grkit_render::merger_map) holds, for one event, what the normal observer of the t = const slice sees in
// each direction: whether the backward ray was captured, the sky direction it came from and g = ν_obs / ν_emit. A
// map has a coarse cube (6 × res² texels, faces as merger_map::cube_dir) and a finer gnomonic inset around one
// direction. This shader turns maps into a picture for an observer at the same event with any orientation and any
// velocity β relative to the normal observer: the view direction is aberrated into the normal frame exactly
// (Lorentz boost of the photon's momentum) and the frequency ratio picks up the Doppler factor. Two maps (events A
// and B, for example neighbouring baked events on rails) can be blended by colour with weight `w_b`.
//
// Interpolation between texels: bilinear over the four nearest texels. Captured texels contribute black, so shadow
// edges are anti-aliased to about one texel. Where the four sky directions agree to within `coherence` texel
// spacings the direction itself is interpolated (sharp lensed stars); otherwise each texel's colour is looked up and the colours
// are blended (near the critical curve, where neighbouring rays leave in very different directions).

struct View {
    // Camera axes in the observer's rest frame (normal triad components): right, up, forward (the direction looked
    // along, i.e. light arrives from it).
    right: vec4<f32>,
    up: vec4<f32>,
    fwd: vec4<f32>,
    // Observer's velocity relative to the normal observer, normal triad components (|β| < 1); w unused.
    beta: vec4<f32>,
    // Inset: centre c and axes a, b (normal triad), w of c = tan of the inset's half-width.
    inset_c: vec4<f32>,
    inset_a: vec4<f32>,
    inset_b: vec4<f32>,
    // Rotation of sky directions into the panorama's frame (rows), w unused.
    sky0: vec4<f32>,
    sky1: vec4<f32>,
    sky2: vec4<f32>,
    // Output size, tan of half the vertical field of view, colour gain.
    width: u32,
    height: u32,
    tan_half: f32,
    gain: f32,
    // Texels per cube edge and per inset edge; maps present (1 or 2); weight of map B.
    cube_res: u32,
    inset_res: u32,
    maps: u32,
    w_b: f32,
    // Frequency shift on (1) or off (0); coherence threshold (texel spacings); sky panorama longitude offset (turns).
    shift: u32,
    coherence: f32,
    lon0: f32,
    _p: f32,
}

@group(0) @binding(0) var<uniform> V: View;
// Per texel: sky direction and fate (1 captured, 2 sky, 0 unfinished). Map A's cube then map B's cube.
@group(0) @binding(1) var<storage, read> cube: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> cube_g: array<f32>;
@group(0) @binding(3) var<storage, read> inset: array<vec4<f32>>;
@group(0) @binding(4) var<storage, read> inset_g: array<f32>;
@group(0) @binding(5) var sky: texture_2d<f32>;
@group(0) @binding(6) var sky_s: sampler;
@group(0) @binding(7) var out_tex: texture_storage_2d<rgba8unorm, write>;

const PI: f32 = 3.14159265358979;

// g = observed / emitted frequency. RGB panoramas carry no spectra, so the hue change is a smooth red/blue tilt
// that keeps luminance, then the bolometric brightness I_obs = g⁴ I_emit (as demo_GRKit_first_person's rays.glsl).
fn observed(source: vec3<f32>, g0: f32) -> vec3<f32> {
    if (V.shift == 0u) { return source; }
    let g = clamp(g0, 0.08, 3.0);
    let gg = g * g;
    let shifted = source * vec3<f32>(1.0 / (gg * g), 1.0, gg * g);
    let luma = vec3<f32>(0.2126, 0.7152, 0.0722);
    return shifted * (dot(source, luma) / max(1e-12, dot(shifted, luma))) * gg * gg;
}

fn sky_colour(d0: vec3<f32>) -> vec3<f32> {
    let d = vec3<f32>(dot(V.sky0.xyz, d0), dot(V.sky1.xyz, d0), dot(V.sky2.xyz, d0));
    let lon = atan2(d.y, d.x) / (2.0 * PI) + V.lon0;
    let lat = asin(clamp(d.z, -1.0, 1.0));
    let uv = vec2<f32>(fract(lon + 1.0), 0.5 - lat / PI);
    return textureSampleLevel(sky, sky_s, uv, 0.0).rgb;
}

// Face and (u, v) ∈ [−1, 1]² of a direction (as merger_map::cube_face_uv).
fn cube_face_uv(d: vec3<f32>) -> vec3<f32> {
    let a = abs(d);
    if (a.x >= a.y && a.x >= a.z) {
        if (d.x > 0.0) { return vec3<f32>(0.0, d.y / a.x, d.z / a.x); }
        return vec3<f32>(1.0, -d.y / a.x, d.z / a.x);
    }
    if (a.y >= a.z) {
        if (d.y > 0.0) { return vec3<f32>(2.0, -d.x / a.y, d.z / a.y); }
        return vec3<f32>(3.0, d.x / a.y, d.z / a.y);
    }
    if (d.z > 0.0) { return vec3<f32>(4.0, d.x / a.z, d.y / a.z); }
    return vec3<f32>(5.0, -d.x / a.z, d.y / a.z);
}

struct Tex {
    d: vec4<f32>,
    g: f32,
}

fn fetch(which: u32, map: u32, idx: u32) -> Tex {
    if (which == 0u) {
        let k = map * 6u * V.cube_res * V.cube_res + idx;
        return Tex(cube[k], cube_g[k]);
    }
    let k = map * V.inset_res * V.inset_res + idx;
    return Tex(inset[k], inset_g[k]);
}

// Colour from four texels with bilinear weights.
// `spacing`: the texels' angular spacing (radians).
fn blend4(t0: array<Tex, 4>, w: vec4<f32>, spacing: f32) -> vec3<f32> {
    // A var: llvmpipe fails to compile dynamic indices into a by-value (let) array.
    var t = t0;
    var sky_w = 0.0;
    var dsum = vec3<f32>(0.0);
    var gsum = 0.0;
    var dmin = 1.0;
    var first = vec3<f32>(0.0);
    var have = false;
    for (var i = 0u; i < 4u; i++) {
        if (t[i].d.w == 2.0 && w[i] > 0.0) {
            sky_w += w[i];
            dsum += t[i].d.xyz * w[i];
            gsum += t[i].g * w[i];
            if (!have) { first = t[i].d.xyz; have = true; }
            dmin = min(dmin, dot(first, t[i].d.xyz));
        }
    }
    if (sky_w <= 0.0) { return vec3<f32>(0.0); }
    if (dmin >= cos(V.coherence * spacing)) {
        return observed(sky_colour(normalize(dsum)), gsum / sky_w) * sky_w;
    }
    var c = vec3<f32>(0.0);
    for (var i = 0u; i < 4u; i++) {
        if (t[i].d.w == 2.0 && w[i] > 0.0) {
            c += observed(sky_colour(t[i].d.xyz), t[i].g) * w[i];
        }
    }
    return c;
}

// Colour seen along normal-frame direction n in map `map`, for the normal observer.
fn look(n: vec3<f32>, map: u32) -> vec3<f32> {
    // The inset, where it covers n.
    let cz = dot(n, V.inset_c.xyz);
    if (V.inset_res > 0u && cz > 0.0) {
        let u = dot(n, V.inset_a.xyz) / (cz * V.inset_c.w);
        let v = dot(n, V.inset_b.xyz) / (cz * V.inset_c.w);
        let N = f32(V.inset_res);
        let x = (u + 1.0) * 0.5 * N - 0.5;
        let y = (v + 1.0) * 0.5 * N - 0.5;
        if (x >= 0.0 && y >= 0.0 && x <= N - 1.0 && y <= N - 1.0) {
            let i0 = min(u32(floor(x)), V.inset_res - 2u);
            let j0 = min(u32(floor(y)), V.inset_res - 2u);
            let fx = x - f32(i0);
            let fy = y - f32(j0);
            let r = V.inset_res;
            let t = array<Tex, 4>(
                fetch(1u, map, j0 * r + i0), fetch(1u, map, j0 * r + i0 + 1u),
                fetch(1u, map, (j0 + 1u) * r + i0), fetch(1u, map, (j0 + 1u) * r + i0 + 1u));
            return blend4(t, vec4<f32>((1.0 - fx) * (1.0 - fy), fx * (1.0 - fy), (1.0 - fx) * fy, fx * fy),
                2.0 * V.inset_c.w / N);
        }
    }
    // The cube: bilinear within one face, clamped at its edges.
    let f = cube_face_uv(n);
    let face = u32(f.x);
    let N = f32(V.cube_res);
    let x = clamp((f.y + 1.0) * 0.5 * N - 0.5, 0.0, N - 1.0);
    let y = clamp((f.z + 1.0) * 0.5 * N - 0.5, 0.0, N - 1.0);
    let i0 = min(u32(floor(x)), V.cube_res - 2u);
    let j0 = min(u32(floor(y)), V.cube_res - 2u);
    let fx = x - f32(i0);
    let fy = y - f32(j0);
    let r = V.cube_res;
    let b = face * r * r;
    let t = array<Tex, 4>(
        fetch(0u, map, b + j0 * r + i0), fetch(0u, map, b + j0 * r + i0 + 1u),
        fetch(0u, map, b + (j0 + 1u) * r + i0), fetch(0u, map, b + (j0 + 1u) * r + i0 + 1u));
    return blend4(t, vec4<f32>((1.0 - fx) * (1.0 - fy), fx * (1.0 - fy), (1.0 - fx) * fy, fx * fy), 2.0 / N);
}

@compute @workgroup_size(8, 8)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    if (gid.x >= V.width || gid.y >= V.height) { return; }
    let aspect = f32(V.width) / f32(V.height);
    let sx = ((f32(gid.x) + 0.5) / f32(V.width) * 2.0 - 1.0) * V.tan_half * aspect;
    let sy = (1.0 - (f32(gid.y) + 0.5) / f32(V.height) * 2.0) * V.tan_half;
    // Direction light arrives from, in the observer's rest frame.
    let d = normalize(V.fwd.xyz + sx * V.right.xyz + sy * V.up.xyz);
    // Photon momentum in the observer's frame k' = (1, −d); boosted to the normal frame by the observer's β.
    let b = V.beta.xyz;
    let b2 = dot(b, b);
    let gam = inverseSqrt(max(1e-12, 1.0 - b2));
    let kp = -d;
    let bk = dot(b, kp);
    let k0 = gam * (1.0 + bk);
    var kv = kp;
    if (b2 > 1e-12) {
        kv = kp + ((gam - 1.0) * bk / b2 + gam) * b;
    }
    let n = -kv / k0;
    // ν_obs = ν_normal / k0, so g_obs = g_map / k0. The colour is looked up with the map's g (normal observer) and
    // then shifted once more by 1 / k0: the tilt and g⁴ of observed() compose, T(g₁) T(g₂) = T(g₁ g₂), apart from
    // its clamp of each factor to [0.08, 3].
    var c = look(n, 0u);
    if (V.maps > 1u && V.w_b > 0.0) {
        c = mix(c, look(n, 1u), V.w_b);
    }
    // Doppler of the observer relative to the normal observer: the same tilt and g⁴ with g = 1 / k0.
    c = observed(c, 1.0 / k0);
    let o = 1.0 - exp(-2.0 * V.gain * max(c, vec3<f32>(0.0)));
    textureStore(out_tex, vec2<i32>(i32(gid.x), i32(gid.y)), vec4<f32>(o, 1.0));
}
