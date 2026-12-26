// The functions and their gradients at a chunk's points against two factors, u = f^T A
// and v = f^T B, and from them sum_e u_e v_e and its gradient at each point. A
// workgroup is 32 points and, one after another, 32 columns: 8 x 8 threads of four points and
// four columns, staged through workgroup memory sixteen functions at a time.

@group(0) @binding(1) var<storage, read> f: array<vec4<f32>>;           // [i points + p], phi and its gradient
@group(0) @binding(2) var<storage, read> named: array<u32>;
@group(0) @binding(3) var<storage, read> factors: array<vec4<f32>>;     // two columns of A and B together
@group(0) @binding(4) var<storage, read_write> density: array<vec4<f32>>;

const NONE: u32 = 0xffffffffu;

var<workgroup> tf: array<vec4<f32>, 512>;       // [p 16 + i]
var<workgroup> tl: array<vec4<f32>, 256>;       // [i 16 + e / 2]
var<workgroup> parts: array<vec4<f32>, 256>;    // [p 8 + thread]

@compute @workgroup_size(8, 8)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_id) li: vec3<u32>, @builtin(local_invocation_index) me: u32) {
    let p0 = wg.x * 32u;
    var sum: array<vec4<f32>, 4>;
    for (var q = 0u; q < 4u; q = q + 1u) {
        sum[q] = vec4<f32>(0.0);
    }
    for (var e0 = 0u; e0 < b.columns; e0 = e0 + 32u) {
        // [point 4 + column]
        var u: array<vec4<f32>, 16>;
        var v: array<vec4<f32>, 16>;
        for (var k = 0u; k < 16u; k = k + 1u) {
            u[k] = vec4<f32>(0.0);
            v[k] = vec4<f32>(0.0);
        }
        for (var i0 = 0u; i0 < b.funcs; i0 = i0 + 16u) {
            for (var l = 0u; l < 8u; l = l + 1u) {
                let o = me + l * 64u;
                tf[o] = f[(i0 + o % 16u) * b.points + p0 + o / 16u];
            }
            for (var l = 0u; l < 4u; l = l + 1u) {
                let o = me + l * 64u;
                let i = named[b.func0 + i0 + o / 16u];
                let e = e0 + 2u * (o % 16u);
                var x = vec4<f32>(0.0);
                if (i != NONE && e < b.columns) {
                    x = factors[(i * b.columns + e) / 2u];
                }
                tl[o] = x;
            }
            workgroupBarrier();
            for (var i = 0u; i < 16u; i = i + 1u) {
                let l0 = tl[i * 16u + li.x * 2u];
                let l1 = tl[i * 16u + li.x * 2u + 1u];
                for (var q = 0u; q < 4u; q = q + 1u) {
                    let x = tf[(li.y * 4u + q) * 16u + i];
                    u[q * 4u] = u[q * 4u] + x * l0.x;
                    v[q * 4u] = v[q * 4u] + x * l0.y;
                    u[q * 4u + 1u] = u[q * 4u + 1u] + x * l0.z;
                    v[q * 4u + 1u] = v[q * 4u + 1u] + x * l0.w;
                    u[q * 4u + 2u] = u[q * 4u + 2u] + x * l1.x;
                    v[q * 4u + 2u] = v[q * 4u + 2u] + x * l1.y;
                    u[q * 4u + 3u] = u[q * 4u + 3u] + x * l1.z;
                    v[q * 4u + 3u] = v[q * 4u + 3u] + x * l1.w;
                }
            }
            workgroupBarrier();
        }
        for (var q = 0u; q < 4u; q = q + 1u) {
            for (var e = 0u; e < 4u; e = e + 1u) {
                let x = u[q * 4u + e];
                let y = v[q * 4u + e];
                sum[q] = sum[q] + vec4<f32>(x.x * y.x, x.yzw * y.x + x.x * y.yzw);
            }
        }
    }
    for (var q = 0u; q < 4u; q = q + 1u) {
        parts[(li.y * 4u + q) * 8u + li.x] = sum[q];
    }
    workgroupBarrier();
    if (me < 32u) {
        var whole = vec4<f32>(0.0);
        for (var t = 0u; t < 8u; t = t + 1u) {
            whole = whole + parts[me * 8u + t];
        }
        density[b.first + p0 + me] = whole;
    }
}
