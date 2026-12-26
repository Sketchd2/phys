// The short potentials at each point: one invocation a point, 64 neighbours a
// workgroup, which walk the images that come within reach of any of them. With
// GRADIENT (a line `images.rs` puts first), also the gradient from other atoms'
// images, and for each atom the workgroup's weighted sum of it.

struct Slope {
    value: f32,
    grad: vec3<f32>,
};

// first point, points, first image in `lists`, one past the last
@group(0) @binding(4) var<storage, read> groups: array<vec4<u32>>;
// Atom by atom.
@group(0) @binding(5) var<storage, read> lists: array<u32>;
// By atom, node, order m, degree l: U at (l, m) and (l, -m), times
// what the harmonic is of its polynomial.
@group(0) @binding(6) var<storage, read> u: array<vec2<f32>>;
// A point: its potential, and the gradient of the other atoms' part.
@group(0) @binding(7) var<storage, read_write> out: array<vec4<f32>>;
// [group atoms + atom]: what the group's points pull on it.
@group(0) @binding(8) var<storage, read_write> pulls: array<vec4<f32>>;

var<workgroup> shared_pull: array<vec3<f32>, 64>;

fn at_image(atom: u32, d: vec3<f32>, r: f32) -> Slope {
    let n = d / r;
    let p = place(atom, r);
    let below = select(p.node, p.node - 1, p.off < 0.0);
    let first = clamp(below - 1, 0, i32(P.nodes) - 2);
    let f = f32(p.node - first) + p.off;
    let k = weights(f);
    let row = P.w * (P.w + 1u) / 2u;
    let u0 = (atom * (P.nodes + 2u) + u32(first)) * row;
    let u1 = u0 + row;
    let u2 = u1 + row;
    let u3 = u2 + row;
    var dk = vec4<f32>(0.0);
    if (GRADIENT) {
        let scale = radial[P.atom0 + atom * P.per_atom].x;
        let dfdr = -P.per_h * sqrt(scale / r) / (r + scale);
        let b = f - 1.0;
        let c = f - 2.0;
        let e = f - 3.0;
        dk = dfdr * vec4<f32>(-(c * e + b * e + b * c) / 6.0, (c * e + f * e + f * c) * 0.5, -(b * e + f * e + f * b) * 0.5, (b * c + f * c + f * b) / 6.0);
    }
    var value = 0.0;
    var along = 0.0;
    var g = vec3<f32>(0.0);
    // (x + i y)^m, and the power below it.
    var re = 1.0;
    var im = 0.0;
    var re0 = 0.0;
    var im0 = 0.0;
    var i = 0u;
    for (var m = 0u; m < P.w; m = m + 1u) {
        if (m > 0u) {
            re0 = re;
            im0 = im;
            re = re0 * n.x - im0 * n.y;
            im = re0 * n.y + im0 * n.x;
        }
        var p1 = 0.0;
        var p2 = 0.0;
        var d1 = 0.0;
        var d2 = 0.0;
        // Over l, for +m and -m: U P, U' P, U P'.
        var s = vec2<f32>(0.0);
        var sr = vec2<f32>(0.0);
        var sd = vec2<f32>(0.0);
        for (var l = m; l < P.w; l = l + 1u) {
            var pl = 1.0;
            var dl = 0.0;
            if (l > m) {
                let b = radial[i].x;
                pl = n.z * p1 - b * p2;
                if (GRADIENT) { dl = n.z * d1 + p1 - b * d2; }
            }
            p2 = p1;
            p1 = pl;
            d2 = d1;
            d1 = dl;
            let a0 = u[u0 + i];
            let a1 = u[u1 + i];
            let a2 = u[u2 + i];
            let a3 = u[u3 + i];
            let here = k.x * a0 + k.y * a1 + k.z * a2 + k.w * a3;
            s = s + pl * here;
            if (GRADIENT) {
                sr = sr + pl * (dk.x * a0 + dk.y * a1 + dk.z * a2 + dk.w * a3);
                sd = sd + dl * here;
            }
            i = i + 1u;
        }
        value = value + s.x * re + s.y * im;
        if (GRADIENT) {
            let order = f32(m);
            along = along + sr.x * re + sr.y * im;
            g = g + vec3<f32>(order * (s.x * re0 + s.y * im0), order * (s.y * re0 - s.x * im0), sd.x * re + sd.y * im);
        }
    }
    return Slope(value, along * n + (g - n * dot(g, n)) / r);
}

@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_id) lid: vec3<u32>) {
    let group = groups[wg.x];
    let live = lid.x < group.y;
    var me: Point;
    if (live) { me = points[group.x + lid.x]; }
    // Two numbers each, the second what the first rounded away.
    var v = 0.0;
    var v_lost = 0.0;
    var g = vec3<f32>(0.0);
    var g_lost = vec3<f32>(0.0);
    var i = group.z;
    loop {
        if (i >= group.w) { break; }
        let atom = images[lists[i]].atom;
        let reach2 = radial[P.atom0 + atom * P.per_atom].y;
        // An atom's own points move with it.
        let moves = GRADIENT && me.owner != atom;
        var pull = vec3<f32>(0.0);
        loop {
            if (i >= group.w) { break; }
            let image = images[lists[i]];
            if (image.atom != atom) { break; }
            if (live && lists[i] != me.without) {
                let d = between(me, image);
                let r2 = dot(d, d);
                if (r2 <= reach2) {
                    let got = at_image(atom, d, sqrt(r2));
                    let next = kept(v + got.value);
                    v_lost = v_lost + lost(v, got.value, next);
                    v = next;
                    if (moves) { pull = pull + got.grad; }
                }
            }
            i = i + 1u;
        }
        if (GRADIENT) {
            let next = kept3(g + pull);
            g_lost = g_lost + lost3(g, pull, next);
            g = next;
            shared_pull[lid.x] = pull * me.weight;
            workgroupBarrier();
            if (lid.x == 0u) {
                var sum = vec3<f32>(0.0);
                var sum_lost = vec3<f32>(0.0);
                for (var q = 0u; q < 64u; q = q + 1u) {
                    let next = kept3(sum + shared_pull[q]);
                    sum_lost = sum_lost + lost3(sum, shared_pull[q], next);
                    sum = next;
                }
                pulls[wg.x * P.atoms + atom] = vec4<f32>(sum + sum_lost, 0.0);
            }
            workgroupBarrier();
        }
    }
    if (live) { out[group.x + lid.x] = vec4<f32>(v + v_lost, g + g_lost); }
}
