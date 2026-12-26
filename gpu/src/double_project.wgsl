// A chunk's functions, or one of their slopes, against the density matrix's factor,
// held[p r + e] = sum_i phi_i(p) L_ie, and without slopes the density at each point,
// their squares added (`double_density.wgsl` makes it with them). A workgroup is
// 32 points and, one after another, 32 columns: 8 x 8 threads of four points and four
// columns, staged through workgroup memory sixteen functions at a time
// (`matrix_project.wgsl`'s way).

@group(0) @binding(1) var<storage, read> f: array<f64>;                 // [(part funcs + i) points + p]
@group(0) @binding(2) var<storage, read> named: array<u32>;
@group(0) @binding(3) var<storage, read> factor: array<f64>;            // [function r + e]
@group(0) @binding(4) var<storage, read_write> held: array<f64>;      // [(part points + p) r + e]
@group(0) @binding(5) var<storage, read_write> density: array<f64>;

const NONE: u32 = 0xffffffffu;

var<workgroup> tf: array<f64, 512>;     // [p 16 + i]
var<workgroup> tl: array<f64, 512>;     // [i 32 + e]
var<workgroup> parts: array<f64, 256>;  // [p 8 + thread]

@compute @workgroup_size(8, 8)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_id) li: vec3<u32>, @builtin(local_invocation_index) me: u32) {
    let p0 = wg.x * 32u;
    let begin = b.part * b.funcs;
    let held0 = b.held0 + b.part * b.points * b.r;
    var sum = vec4<f64>(0.0lf, 0.0lf, 0.0lf, 0.0lf);
    for (var e0 = 0u; e0 < b.r; e0 = e0 + 32u) {
        // A column each, over this thread's four points.
        var u0 = vec4<f64>(0.0lf, 0.0lf, 0.0lf, 0.0lf);
        var u1 = u0;
        var u2 = u0;
        var u3 = u0;
        for (var i0 = 0u; i0 < b.funcs; i0 = i0 + 16u) {
            for (var l = 0u; l < 8u; l = l + 1u) {
                let o = me + l * 64u;
                tf[o] = f[(begin + i0 + o % 16u) * b.points + p0 + o / 16u];
                let i = named[b.func0 + i0 + o / 32u];
                let e = e0 + o % 32u;
                var x = 0.0lf;
                if (i != NONE && e < b.r) {
                    x = factor[i * b.r + e];
                }
                tl[o] = x;
            }
            workgroupBarrier();
            for (var i = 0u; i < 16u; i = i + 1u) {
                let row = li.y * 64u + i;
                let x = vec4<f64>(tf[row], tf[row + 16u], tf[row + 32u], tf[row + 48u]);
                let col = i * 32u + li.x * 4u;
                u0 = u0 + x * tl[col];
                u1 = u1 + x * tl[col + 1u];
                u2 = u2 + x * tl[col + 2u];
                u3 = u3 + x * tl[col + 3u];
            }
            workgroupBarrier();
        }
        sum = sum + u0 * u0 + u1 * u1 + u2 * u2 + u3 * u3;
        let u = array<vec4<f64>, 4>(u0, u1, u2, u3);
        for (var c = 0u; c < 4u; c = c + 1u) {
            let e = e0 + li.x * 4u + c;
            if (e < b.r) {
                let v = u[c];
                let to = held0 + (p0 + li.y * 4u) * b.r + e;
                held[to] = v.x;
                held[to + b.r] = v.y;
                held[to + 2u * b.r] = v.z;
                held[to + 3u * b.r] = v.w;
            }
        }
    }
    if (b.gradient != 0u) {
        return;
    }
    let to = li.y * 32u + li.x;
    parts[to] = sum.x;
    parts[to + 8u] = sum.y;
    parts[to + 16u] = sum.z;
    parts[to + 24u] = sum.w;
    workgroupBarrier();
    if (me < 32u) {
        var whole = 0.0lf;
        for (var t = 0u; t < 8u; t = t + 1u) {
            whole = whole + parts[me * 8u + t];
        }
        density[b.point0 + p0 + me] = whole;
    }
}
