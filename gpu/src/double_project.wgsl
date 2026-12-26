// The functions and their gradients at one batch's points against the density
// matrix's factor, held[p r + e] = sum_i f_i(p) L_ie, and from them the density and
// its gradient. A workgroup is four points of sixteen threads, as in
// `matrix_density.wgsl`.

@group(0) @binding(1) var<storage, read> f: array<vec4<f64>>;
@group(0) @binding(2) var<storage, read> funcs: array<u32>;
@group(0) @binding(3) var<storage, read> factor: array<f64>;            // [i r + e]
@group(0) @binding(4) var<storage, read_write> held: array<vec4<f64>>;
@group(0) @binding(5) var<storage, read_write> density: array<vec4<f64>>;

const SHARES: u32 = 16u;
const WIDEST: u32 = 16u;    // columns a thread can take

var<workgroup> made: array<vec4<f64>, 64>;

@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let share = li % SHARES;
    let p = wg.x * 4u + li / SHARES;
    let wide = (b.r + SHARES - 1u) / SHARES;
    let e0 = share * wide;
    var sum = vec4<f64>(0.0lf, 0.0lf, 0.0lf, 0.0lf);
    if (p < b.np && e0 < b.r) {
        let m = min(min(wide, b.r - e0), WIDEST);
        var u: array<vec4<f64>, 16>;
        for (var e = 0u; e < m; e = e + 1u) {
            u[e] = vec4<f64>(0.0lf, 0.0lf, 0.0lf, 0.0lf);
        }
        for (var i = 0u; i < b.k; i = i + 1u) {
            let x = f[i * b.np + p];
            let row = funcs[b.func0 + i] * b.r + e0;
            for (var e = 0u; e < m; e = e + 1u) {
                u[e] = u[e] + x * factor[row + e];
            }
        }
        for (var e = 0u; e < m; e = e + 1u) {
            held[b.held0 + p * b.r + e0 + e] = u[e];
            sum = sum + vec4<f64>(u[e].x * u[e].x, 2.0lf * u[e].x * u[e].y, 2.0lf * u[e].x * u[e].z, 2.0lf * u[e].x * u[e].w);
        }
    }
    made[li] = sum;
    workgroupBarrier();
    if (share == 0u && p < b.np) {
        var whole = sum;
        for (var s = 1u; s < SHARES; s = s + 1u) {
            whole = whole + made[li + s];
        }
        density[b.point0 + p] = whole;
    }
}
