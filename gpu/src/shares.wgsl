// Stratmann's shares of space moving with the atoms, against a weight a point:
// `phys::electrons::linear::shares`, whose lists these are and which argues every screen.
// A lane an invocation, one point after another, each with sums of its own for every
// atom (there are no atomic floats); `total` adds the lanes.
struct Params {
    points: u32,
    lanes: u32,
    atoms: u32,
    each: u32,      // points a lane takes, one after another
    cubes: u32,
    point0: u32,
    pad0: u32,
    pad1: u32,
    reach: f64,     // how far a cube's list is complete, and an atom's
    wide: f64,
    lost: f64,      // a cell function this much of the nearest atom's is nothing
    pad2: f64,
}
struct Point {
    x: f64, y: f64, z: f64,
    w: f64,
    ox: f64, oy: f64, oz: f64,  // its owner's image
    off: f64,                   // how far it is from its cube's middle
    owner: u32, cube: u32, pad0: u32, pad1: u32,
}
@group(0) @binding(0) var<uniform> b: Params;
@group(0) @binding(1) var<storage, read> points: array<Point>;
@group(0) @binding(2) var<storage, read> ranges: array<vec2<u32>>;
@group(0) @binding(3) var<storage, read> near: array<vec4<f64>>;
@group(0) @binding(4) var<storage, read> near_atom: array<u32>;
@group(0) @binding(5) var<storage, read> round: array<vec4<f64>>;
// The same in singles, with `a R`, for asking which can enter: one in ten does.
@group(0) @binding(6) var<storage, read> asked: array<vec4<f32>>;
@group(0) @binding(7) var<storage, read> round_atom: array<u32>;
@group(0) @binding(8) var<storage, read_write> sums: array<f64>;  // [(atom 3 + e) lanes + lane]
@group(0) @binding(9) var<storage, read_write> left: array<u32>;  // a point it has no room for
@group(0) @binding(10) var<storage, read_write> out: array<f64>;

const A: f64 = 0.64lf;
const Q: f64 = 4.555555555555556lf;  // (1 + a) / (1 - a)
const WIDER: f64 = 1.000000001lf;
const MOST: u32 = 32u;

fn away(v: vec3<f64>) -> f64 {
    return sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

// Whether an atom's image in singles, `q.w = a R`, can give a factor that is not one; a
// good deal wider than singles can be wrong, and one let in for nothing is exactly one.
fn enters(v: vec3<f32>, rk: f32, q: vec4<f32>) -> bool {
    let d = v - q.xyz;
    let most = rk + q.w;
    return dot(d, d) <= most * most * 1.0001f + 1e-3f;
}

// The cell function of an atom `rk` from the point, `v` from it to the point; nothing as
// soon as it is below `least`.
fn cell_function(atom: u32, v: vec3<f64>, rk: f64, least: f64) -> f64 {
    let list = ranges[b.cubes + atom];
    let v1 = vec3<f32>(f32(v.x), f32(v.y), f32(v.z));
    let r1 = f32(rk);
    // Nobody beyond `2 rk / (1 - a)` enters, and the list is in order.
    let stop = r1 * 3.5556f * 1.0001f;
    var product = 1.0lf;
    for (var i = list.x; i < list.x + list.y; i = i + 1u) {
        let q = asked[i];
        if (q.w > stop) { break; }
        if (!enters(v1, r1, q)) { continue; }
        let to = round[i];
        let u = (rk - away(v - to.xyz)) * to.w;
        if (u >= 1.0lf) { return 0.0lf; }
        if (u > -1.0lf) {
            let u2 = u * u;
            product = product * (0.5lf * (1.0lf - u * (35.0lf + u2 * (-35.0lf + u2 * (21.0lf - 5.0lf * u2))) * 0.0625lf));
            if (product < least) { return 0.0lf; }
        }
    }
    return product;
}

// Whether an image is the owner's own.
fn is_owner(i: u32, owner: u32, o: vec3<f64>) -> bool {
    let d = abs(near[i].xyz - o);
    return near_atom[i] == owner && d.x < 1e-3lf && d.y < 1e-3lf && d.z < 1e-3lf;
}

// Whether somebody beyond an atom's list may enter a cell function that is something. One
// that is nothing would be so with them too.
// No test gets here: that far off, the nearer atoms' images leave nothing.
fn short(f: f64, rk: f64) -> bool {
    return f != 0.0lf && 2.0lf * rk / 0.36lf * WIDER > b.wide;
}

fn add(atom: u32, lane: u32, v: vec3<f64>) {
    let at = atom * 3u * b.lanes + lane;
    sums[at] = sums[at] + v.x;
    sums[at + b.lanes] = sums[at + b.lanes] + v.y;
    sums[at + 2u * b.lanes] = sums[at + 2u * b.lanes] + v.z;
}

// Whether there was room for the point.
fn moved(index: u32, lane: u32) -> bool {
    let point = points[index];
    let p = vec3<f64>(point.x, point.y, point.z);
    let o = vec3<f64>(point.ox, point.oy, point.oz);
    let r_own = away(p - o);
    let list = ranges[point.cube];
    if (list.y == 0u) { return false; }
    var to = (near[list.x].w + 2.0lf * point.off) * WIDER;
    if (to > b.reach) { return false; }
    var nearest2 = r_own * r_own;
    var nearest = 0xffffffffu;
    for (var i = list.x; i < list.x + list.y; i = i + 1u) {
        let x = near[i];
        if (x.w > to) { break; }
        let d = p - x.xyz;
        let r2 = d.x * d.x + d.y * d.y + d.z * d.z;
        if (nearest == 0xffffffffu || r2 < nearest2) {
            if (r2 <= nearest2) { nearest2 = r2; nearest = i; }
        }
    }
    let r_min = sqrt(nearest2);
    if (r_own >= Q * r_min) { return true; }
    to = (Q * r_min + point.off) * WIDER;
    if (to > b.reach) { return false; }
    // The nearest first, then the owner: both decide what the rest cost.
    var least = 0.0lf;
    var first = 1.0lf;
    let own_nearest = nearest == 0xffffffffu || is_owner(nearest, point.owner, o);
    if (!own_nearest) {
        first = cell_function(near_atom[nearest], p - near[nearest].xyz, r_min, 0.0lf);
        if (short(first, r_min)) { return false; }
        least = b.lost * first;
    }
    var mine = cell_function(point.owner, p - o, r_own, least);
    if (mine == 0.0lf) { return true; }
    if (short(mine, r_own)) { return false; }
    if (own_nearest) { least = b.lost * mine; }
    // Who else is anything beside the nearest.
    var who: array<u32, MOST>;
    var value: array<f64, MOST>;
    var n = 0u;
    var total = mine;
    for (var i = list.x; i < list.x + list.y; i = i + 1u) {
        let x = near[i];
        if (x.w > to) { break; }
        let v = p - x.xyz;
        let r = away(v);
        if (r >= Q * r_min || is_owner(i, point.owner, o)) { continue; }
        var f = first;
        if (own_nearest) {
            if (r - r_min >= A * away(x.xyz - o)) { continue; }
            f = cell_function(near_atom[i], v, r, least);
        } else if (i != nearest) {
            if (r - r_min >= A * away(x.xyz - near[nearest].xyz)) { continue; }
            f = cell_function(near_atom[i], v, r, least);
        }
        if (f == 0.0lf) { continue; }
        if (n == MOST || short(f, r)) { return false; }
        who[n] = i;
        value[n] = f;
        n = n + 1u;
        total = total + f;
    }
    if (n == 0u) { return true; }
    // `1 - s` as the others' shares, which does not lose them where `s` is nearly one.
    var others = 0.0lf;
    for (var k = 0u; k < n; k = k + 1u) { others = others + value[k] / total; }
    mine = mine / total;
    // The others, and the owner last.
    for (var k = 0u; k <= n; k = k + 1u) {
        var by = point.w * mine * others;
        var atom = point.owner;
        var v = p - o;
        if (k < n) {
            by = -(point.w * mine * (value[k] / total));
            atom = near_atom[who[k]];
            v = p - near[who[k]].xyz;
        }
        let rk = away(v);
        let v1 = vec3<f32>(f32(v.x), f32(v.y), f32(v.z));
        let r1 = f32(rk);
        let stop = r1 * 3.5556f * 1.0001f;
        let round_of = ranges[b.cubes + atom];
        var sum = 0.0lf;
        var with_point = vec3<f64>(0.0lf, 0.0lf, 0.0lf);
        var with_atom = vec3<f64>(0.0lf, 0.0lf, 0.0lf);
        for (var j = round_of.x; j < round_of.x + round_of.y; j = j + 1u) {
            let q = asked[j];
            if (q.w > stop) { break; }
            if (!enters(v1, r1, q)) { continue; }
            let there = round[j];
            let d = v - there.xyz;
            let r = away(d);
            let u = (rk - r) * there.w;
            if (u <= -1.0lf) { continue; }
            let u2 = u * u;
            let s = 0.5lf * (1.0lf - u * (35.0lf + u2 * (-35.0lf + u2 * (21.0lf - 5.0lf * u2))) * 0.0625lf);
            let t = 1.0lf - u2;
            let along = by * (-1.09375lf * t * t * t) / s * there.w;
            let point_part = (along / r) * d;
            let turn_part = (-(along * u * there.w * 0.4096lf)) * there.xyz;
            sum = sum + along;
            with_point = with_point + point_part;
            with_atom = with_atom + turn_part;
            add(round_atom[j], lane, point_part + turn_part);
        }
        let g = (sum / rk) * v;
        add(point.owner, lane, g - with_point);
        add(atom, lane, -(g + with_atom));
    }
    return true;
}

@compute @workgroup_size(64)
fn main(@builtin(local_invocation_id) l: vec3<u32>, @builtin(workgroup_id) group: vec3<u32>) {
    let lane = group.x * 64u + l.x;
    // Neighbours on the grid are neighbours in a workgroup.
    for (var k = 0u; k < b.each; k = k + 1u) {
        let at = (group.x * b.each + k) * 64u + l.x;
        if (at >= b.points) { return; }
        if (!moved(at, lane)) { left[b.point0 + at] = 1u; }
    }
}

@compute @workgroup_size(64)
fn total(@builtin(global_invocation_id) id: vec3<u32>) {
    if (id.x >= b.atoms * 3u) { return; }
    var s = 0.0lf;
    for (var lane = 0u; lane < b.lanes; lane = lane + 1u) { s = s + sums[id.x * b.lanes + lane]; }
    out[id.x] = s;
}
