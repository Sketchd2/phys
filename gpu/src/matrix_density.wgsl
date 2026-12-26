// A density at one batch's points from its matrix's factor, or the change of one:
// sum_e u_e v_e and its gradient, for u = phi a and v = phi b, over the batch's
// functions, whose values and gradients `matrix_gradients.wgsl` has just made. A
// workgroup is four points, sixteen threads to each, which share the factor's
// columns out and add up what they made: with a thread a point, a batch of 128 would
// leave most of a card idle.

struct Params {
    np: u32,
    k: u32,
    point0: u32,
    cell0: u32,
    cells: u32,
    func0: u32,
    n: u32,
    gradient: u32,      // here, the factor's columns
};

@group(0) @binding(0) var<uniform> b: Params;
@group(0) @binding(1) var<storage, read> f: array<vec4<f32>>;       // f[i np + p] = phi_i, grad phi_i
@group(0) @binding(2) var<storage, read> funcs: array<u32>;
@group(0) @binding(3) var<storage, read> factors: array<vec2<f32>>; // [i r + e] = a, b
@group(0) @binding(4) var<storage, read_write> density: array<vec4<f32>>;

const SHARES: u32 = 16u;
const WIDEST: u32 = 16u;    // columns a thread can take

var<workgroup> made: array<vec4<f32>, 64>;

@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let share = li % SHARES;
    let p = wg.x * 4u + li / SHARES;
    let r = b.gradient;
    let wide = (r + SHARES - 1u) / SHARES;
    let e0 = share * wide;
    var sum = vec4<f32>(0.0);
    if (p < b.np && e0 < r) {
        let m = min(min(wide, r - e0), WIDEST);
        var u: array<vec4<f32>, 16>;
        var v: array<vec4<f32>, 16>;
        for (var e = 0u; e < m; e = e + 1u) {
            u[e] = vec4<f32>(0.0);
            v[e] = vec4<f32>(0.0);
        }
        for (var i = 0u; i < b.k; i = i + 1u) {
            let x = f[i * b.np + p];
            let row = funcs[b.func0 + i] * r + e0;
            for (var e = 0u; e < m; e = e + 1u) {
                let l = factors[row + e];
                u[e] = u[e] + x * l.x;
                v[e] = v[e] + x * l.y;
            }
        }
        for (var e = 0u; e < m; e = e + 1u) {
            sum = sum + vec4<f32>(u[e].x * v[e].x, u[e].yzw * v[e].x + u[e].x * v[e].yzw);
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
