// `double_project.wgsl` for the functions alone: held[p r + e] = sum_i phi_i(p) L_ie,
// and the density, their squares added.

@group(0) @binding(1) var<storage, read> f: array<real>;
@group(0) @binding(2) var<storage, read> funcs: array<u32>;
@group(0) @binding(3) var<storage, read> factor: array<f64>;            // [i r + e]
@group(0) @binding(4) var<storage, read_write> held: array<kept>;
@group(0) @binding(5) var<storage, read_write> density: array<vec4<f64>>;

const SHARES: u32 = 16u;
const WIDEST: u32 = 16u;    // columns a thread can take

var<workgroup> made: array<real, 64>;

@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let share = li % SHARES;
    let p = wg.x * 4u + li / SHARES;
    let wide = (b.r + SHARES - 1u) / SHARES;
    let e0 = share * wide;
    var sum = real(0.0);
    if (p < b.np && e0 < b.r) {
        let m = min(min(wide, b.r - e0), WIDEST);
        var u: array<real, 16>;
        for (var e = 0u; e < m; e = e + 1u) {
            u[e] = real(0.0);
        }
        for (var i = 0u; i < b.k; i = i + 1u) {
            let x = f[i * b.np + p];
            let row = funcs[b.func0 + i] * b.r + e0;
            for (var e = 0u; e < m; e = e + 1u) {
                u[e] = u[e] + x * real(factor[row + e]);
            }
        }
        for (var e = 0u; e < m; e = e + 1u) {
            held[b.held0 + p * b.r + e0 + e] = kept(u[e]);
            sum = sum + u[e] * u[e];
        }
    }
    made[li] = sum;
    workgroupBarrier();
    if (share == 0u && p < b.np) {
        var whole = sum;
        for (var s = 1u; s < SHARES; s = s + 1u) {
            whole = whole + made[li + s];
        }
        density[b.point0 + p] = vec4<f64>(f64(whole), 0.0lf, 0.0lf, 0.0lf);
    }
}
