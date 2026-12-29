// The small network of `src/learned/network.rs` in single precision, many boxes at
// once. Two passes, a workgroup an atom in each and nothing scattered:
//
//   atoms   finds the atom's neighbours, sums their density, makes the energy and
//           takes the energy's slopes back to that density;
//   pulls   goes round the neighbours again with both atoms' slopes, so that each
//           atom has its whole force from its own workgroup.
//
// KINDS, the radials, mixes and hidden numbers in fours, and MOST are put in by `learned.rs`.

struct Atom {
    at: vec3<f32>,
    kind: u32,
    edge: f32,
    first: u32,
    count: u32,
    wide: f32,
    high: f32,
};
struct Near {
    d: vec3<f32>,
    j: u32,
};
struct Said {
    force: vec3<f32>,
    energy: f32,
    stretch: f32,
    near: u32,
    pad0: u32,
    pad1: u32,
};

@group(0) @binding(0) var<storage, read> atoms_in: array<Atom>;
// mix [kind][l][channel][mix], then mean, 1/spread [kind][feature], first [kind][hidden][feature],
// its shift, second [kind][to][from], its shift, last, rest; every row to a multiple of 4.
@group(0) @binding(1) var<storage, read> w: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read_write> near: array<Near>;
@group(0) @binding(3) var<storage, read_write> back: array<vec4<f32>>;
@group(0) @binding(4) var<storage, read_write> said: array<Said>;

const PI: f32 = 3.14159265358979;
const REACH: f32 = {REACH};
const KINDS: u32 = {KINDS}u;
const R4: u32 = {R4}u;            // radials in fours
const C4: u32 = KINDS * R4;       // channels in fours
const M4: u32 = {M4}u;
const MIXES: u32 = 4u * M4;
const PAIRS: u32 = MIXES * (MIXES + 1u) / 2u;
const FEATURES: u32 = 4u * PAIRS;
const F4: u32 = (FEATURES + 3u) / 4u;
const HIDDEN: u32 = {HIDDEN}u;
const H4: u32 = HIDDEN / 4u;
const MOST: u32 = {MOST}u;
const HANDS: u32 = 16u * C4;

const MEAN: u32 = KINDS * 4u * C4 * 4u * M4;
const OVER: u32 = MEAN + KINDS * F4;
const FIRST: u32 = OVER + KINDS * F4;
const FIRST_SHIFT: u32 = FIRST + KINDS * HIDDEN * F4;
const SECOND: u32 = FIRST_SHIFT + KINDS * H4;
const SECOND_SHIFT: u32 = SECOND + KINDS * HIDDEN * H4;
const LAST: u32 = SECOND_SHIFT + KINDS * H4;
const REST: u32 = LAST + KINDS * H4;
const FIRST_BACK: u32 = REST + (KINDS + 3u) / 4u;
const SECOND_BACK: u32 = FIRST_BACK + KINDS * 4u * F4 * H4;

fn degree(q: u32) -> u32 {
    return select(select(select(3u, 2u, q < 9u), 1u, q < 4u), 0u, q < 1u);
}

struct Radial {
    v: array<vec4<f32>, R4>,
    s: array<vec4<f32>, R4>,
};
fn radial(s: f32) -> Radial {
    let t = clamp(s / REACH, 1e-3, 1.0);
    let q = (1.0 - t) * (1.0 - t);
    let cut = q * (1.0 - t) * (1.0 + 3.0 * t + 6.0 * t * t);
    let down = -30.0 * q * t * t;
    var out: Radial;
    for (var g = 0u; g < R4; g++) {
        let n = PI * (4.0 * f32(g) + vec4(1.0, 2.0, 3.0, 4.0));
        let sn = sin(n * t);
        out.v[g] = sn / t * cut;
        out.s[g] = ((n * cos(n * t) - sn / t) * cut + sn * down) / (t * REACH);
    }
    return out;
}

const A1: f32 = 1.7320508075688772;
const B2: f32 = 3.872983346207417;
const C2: f32 = 1.118033988749895;
const D3: f32 = 2.091650066335189;
const E3: f32 = 10.246950765959598;
const F3: f32 = 1.6201851746019651;
const G3: f32 = 1.3228756555322954;
fn harmonics(u: vec3<f32>) -> array<f32, 16> {
    let x = u.x; let y = u.y; let z = u.z;
    return array<f32, 16>(1.0, A1 * x, A1 * y, A1 * z,
        B2 * x * y, B2 * y * z, C2 * (3.0 * z * z - 1.0), B2 * x * z, 0.5 * B2 * (x * x - y * y),
        D3 * y * (3.0 * x * x - y * y), E3 * x * y * z, F3 * y * (5.0 * z * z - 1.0), G3 * z * (5.0 * z * z - 3.0),
        F3 * x * (5.0 * z * z - 1.0), 0.5 * E3 * z * (x * x - y * y), D3 * x * (x * x - 3.0 * y * y));
}
fn slopes(u: vec3<f32>) -> array<vec3<f32>, 16> {
    let x = u.x; let y = u.y; let z = u.z;
    return array<vec3<f32>, 16>(vec3(0.0), vec3(A1, 0.0, 0.0), vec3(0.0, A1, 0.0), vec3(0.0, 0.0, A1),
        B2 * vec3(y, x, 0.0), B2 * vec3(0.0, z, y), vec3(0.0, 0.0, 6.0 * C2 * z), B2 * vec3(z, 0.0, x), B2 * vec3(x, -y, 0.0),
        D3 * vec3(6.0 * x * y, 3.0 * (x * x - y * y), 0.0), E3 * vec3(y * z, x * z, x * y), F3 * vec3(0.0, 5.0 * z * z - 1.0, 10.0 * y * z),
        vec3(0.0, 0.0, G3 * (15.0 * z * z - 3.0)), F3 * vec3(5.0 * z * z - 1.0, 0.0, 10.0 * x * z),
        E3 * vec3(x * z, -y * z, 0.5 * (x * x - y * y)), D3 * vec3(3.0 * (x * x - y * y), -6.0 * x * y, 0.0));
}

var<workgroup> found: atomic<u32>;
var<workgroup> g_kind: array<u32, MOST>;
var<workgroup> g_radial: array<vec4<f32>, MOST * R4>;
var<workgroup> g_harmonic: array<array<f32, 16>, MOST>;
var<workgroup> g_density: array<vec4<f32>, HANDS>;
var<workgroup> g_mixed: array<vec4<f32>, 16u * M4>;
var<workgroup> g_mixed_back: array<vec4<f32>, 16u * M4>;
var<workgroup> g_feature: array<vec4<f32>, F4>;
var<workgroup> g_one: array<vec4<f32>, H4>;
var<workgroup> g_slope: array<vec4<f32>, H4>;
var<workgroup> g_two: array<vec4<f32>, H4>;
var<workgroup> g_sum: array<vec4<f32>, HANDS>;

fn silu(x: f32) -> vec2<f32> {
    let s = 1.0 / (1.0 + exp(-x));
    return vec2(x * s, s * (1.0 + x * (1.0 - s)));
}
// The pair of mixes a feature is of, within its l.
fn pair_of(at: u32) -> vec2<u32> {
    var x = 0u;
    var left = at;
    loop {
        if (left < MIXES - x) { break; }
        left -= MIXES - x;
        x++;
    }
    return vec2(x, x + left);
}
fn from_l(l: u32) -> u32 { return l * l; }

@compute @workgroup_size(HANDS)
fn atoms(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) me: u32, @builtin(num_workgroups) wgs: vec3<u32>) {
    let i = wg.x + wg.y * wgs.x;
    let there = i < arrayLength(&atoms_in);
    let a = atoms_in[min(i, arrayLength(&atoms_in) - 1u)];
    let kind = a.kind;
    // The memory is not cleared for us: asked for, it is all of it, and only this needs it.
    if (me == 0u) { atomicStore(&found, 0u); }
    workgroupBarrier();
    // Who is near: every atom of the box and its nearest images, dealt out.
    let candidates = select(0u, a.count * 27u, there);
    for (var c = me; c < candidates; c += HANDS) {
        let j = a.first + c / 27u;
        let m = c % 27u;
        var d = atoms_in[j].at - a.at;
        let sides = vec3(a.edge, a.wide, a.high);
        d -= sides * round(d / sides);
        d += sides * (vec3(f32(m % 3u), f32(m / 3u % 3u), f32(m / 9u)) - 1.0);
        let r2 = dot(d, d);
        if (r2 < REACH * REACH && r2 > 1e-6) {
            let e = atomicAdd(&found, 1u);
            if (e < MOST) {
                near[i * MOST + e] = Near(d, j);
                let s = sqrt(r2);
                let f = radial(s);
                for (var g = 0u; g < R4; g++) { g_radial[e * R4 + g] = f.v[g]; }
                g_harmonic[e] = harmonics(d / s);
                g_kind[e] = atoms_in[j].kind;
            }
        }
    }
    workgroupBarrier();
    let count = min(atomicLoad(&found), MOST);
    // Its density: a hand has one harmonic and four channels.
    let q = me / C4;
    let c4 = me % C4;
    var sum = vec4(0.0);
    for (var e = 0u; e < count; e++) {
        if (g_kind[e] == c4 / R4) { sum += g_radial[e * R4 + c4 % R4] * g_harmonic[e][q]; }
    }
    g_density[me] = sum;
    workgroupBarrier();
    for (var t = me; t < 16u * M4; t += HANDS) {
        let q = t / M4;
        let row = (kind * 4u + degree(q)) * C4 * 4u * M4 + t % M4;
        var s = vec4(0.0);
        for (var c = 0u; c < C4; c++) {
            let d = g_density[q * C4 + c];
            for (var k = 0u; k < 4u; k++) { s += d[k] * w[row + (c * 4u + k) * M4]; }
        }
        g_mixed[t] = s;
    }
    workgroupBarrier();
    for (var t = me; t < F4; t += HANDS) {
        var v = vec4(0.0);
        for (var k = 0u; k < 4u; k++) {
            let at = t * 4u + k;
            if (at >= FEATURES) { break; }
            let l = at / PAIRS;
            let xy = pair_of(at % PAIRS);
            var s = 0.0;
            for (var q = from_l(l); q < from_l(l + 1u); q++) { s += g_mixed[q * M4 + xy.x / 4u][xy.x % 4u] * g_mixed[q * M4 + xy.y / 4u][xy.y % 4u]; }
            v[k] = s / f32(2u * l + 1u);
        }
        g_feature[t] = (v - w[MEAN + kind * F4 + t]) * w[OVER + kind * F4 + t];
    }
    workgroupBarrier();
    for (var t = me; t < H4; t += HANDS) {
        var v = w[FIRST_SHIFT + kind * H4 + t];
        for (var k = 0u; k < 4u; k++) {
            let row = FIRST + (kind * HIDDEN + t * 4u + k) * F4;
            for (var f = 0u; f < F4; f++) { v[k] += dot(w[row + f], g_feature[f]); }
        }
        var d = vec4(0.0);
        for (var k = 0u; k < 4u; k++) { let s = silu(v[k]); v[k] = s.x; d[k] = s.y; }
        g_one[t] = v;
        g_slope[t] = d;
    }
    workgroupBarrier();
    for (var t = me; t < H4; t += HANDS) {
        var v = w[SECOND_SHIFT + kind * H4 + t];
        for (var k = 0u; k < 4u; k++) {
            let row = SECOND + (kind * HIDDEN + t * 4u + k) * H4;
            for (var f = 0u; f < H4; f++) { v[k] += dot(w[row + f], g_one[f]); }
        }
        let last = w[LAST + kind * H4 + t];
        var e = 0.0;
        for (var k = 0u; k < 4u; k++) {
            let s = silu(v[k]);
            e += (g_one[t][k] + s.x) * last[k];
            v[k] = s.y * last[k];
        }
        g_two[t] = v;
        g_sum[t].x = e;
    }
    workgroupBarrier();
    if (me == 0u && there) {
        var e = w[REST + kind / 4u][kind % 4u];
        for (var t = 0u; t < H4; t++) { e += g_sum[t].x; }
        said[i].energy = e;
        said[i].near = atomicLoad(&found);
    }
    // Backwards.
    for (var t = me; t < H4; t += HANDS) {
        var v = w[LAST + kind * H4 + t];
        for (var k = 0u; k < 4u; k++) {
            let row = SECOND_BACK + (kind * HIDDEN + t * 4u + k) * H4;
            for (var f = 0u; f < H4; f++) { v[k] += dot(w[row + f], g_two[f]); }
        }
        g_one[t] = v * g_slope[t];
    }
    workgroupBarrier();
    for (var t = me; t < F4; t += HANDS) {
        var v = vec4(0.0);
        for (var k = 0u; k < 4u; k++) {
            let row = FIRST_BACK + (kind * 4u * F4 + t * 4u + k) * H4;
            for (var f = 0u; f < H4; f++) { v[k] += dot(w[row + f], g_one[f]); }
        }
        g_feature[t] = v * w[OVER + kind * F4 + t];
    }
    workgroupBarrier();
    for (var t = me; t < 16u * M4; t += HANDS) {
        let q = t / M4;
        let l = degree(q);
        var v = vec4(0.0);
        for (var k = 0u; k < 4u; k++) {
            let x = (t % M4) * 4u + k;
            for (var y = 0u; y < MIXES; y++) {
                let a = min(x, y);
                let b = max(x, y);
                let at = l * PAIRS + a * MIXES - a * (a + 1u) / 2u + b;
                v[k] += select(1.0, 2.0, x == y) * g_feature[at / 4u][at % 4u] * g_mixed[q * M4 + y / 4u][y % 4u];
            }
        }
        g_mixed_back[t] = v / f32(2u * l + 1u);
    }
    workgroupBarrier();
    if (there) {
        let row = (kind * 4u + degree(q)) * C4 * 4u * M4;
        var v = vec4(0.0);
        for (var k = 0u; k < 4u; k++) {
            for (var m = 0u; m < M4; m++) { v[k] += dot(w[row + (c4 * 4u + k) * M4 + m], g_mixed_back[q * M4 + m]); }
        }
        back[i * HANDS + me] = v;
    }
}

@compute @workgroup_size(32)
fn pulls(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) me: u32, @builtin(num_workgroups) wgs: vec3<u32>) {
    let i = wg.x + wg.y * wgs.x;
    let there = i < arrayLength(&atoms_in);
    let mine_kind = atoms_in[min(i, arrayLength(&atoms_in) - 1u)].kind;
    let count = select(0u, min(said[min(i, arrayLength(&atoms_in) - 1u)].near, MOST), there);
    var pull = vec4(0.0);
    for (var e = me; e < count; e += 32u) {
        let n = near[i * MOST + e];
        let s = length(n.d);
        let u = n.d / s;
        let f = radial(s);
        let y = harmonics(u);
        let dy = slopes(u);
        let theirs_kind = atoms_in[n.j].kind;
        var along = 0.0;
        var across = vec3(0.0);
        for (var q = 0u; q < 16u; q++) {
            let sign = select(1.0, -1.0, (degree(q) & 1u) == 1u);
            var v = 0.0;
            var d = 0.0;
            for (var g = 0u; g < R4; g++) {
                let b = back[i * HANDS + q * C4 + theirs_kind * R4 + g] + sign * back[n.j * HANDS + q * C4 + mine_kind * R4 + g];
                v += dot(b, f.v[g]);
                d += dot(b, f.s[g]);
            }
            along += d * y[q];
            across += v * dy[q];
        }
        let g = along * u + (across - dot(across, u) * u) / s;
        // The pair is met again from the other end: half its stretch is there.
        pull += vec4(g, 0.5 * dot(g, n.d));
    }
    g_sum[me] = pull;
    workgroupBarrier();
    if (me == 0u && there) {
        var all = vec4(0.0);
        for (var t = 0u; t < 32u; t++) { all += g_sum[t]; }
        said[i].force = all.xyz;
        said[i].stretch = all.w;
    }
}
