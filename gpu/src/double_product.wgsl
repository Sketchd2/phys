// One batch's block of a potential's matrix in double, M_ij = sum_p phi_i(p) (s_0 phi_j +
// s . grad phi_j)(p), added into the matrix: `matrix_product.wgsl` with the functions as
// `double_values.wgsl` leaves them. Without a gradient (`held0` 0) the block is symmetric
// and only i <= j is made, twice off the diagonal, the transpose being added at the end.
// `r` is the order of the matrix here.

@group(0) @binding(1) var<storage, read> f: array<vec4<f64>>;
@group(0) @binding(2) var<storage, read> slopes: array<vec4<f64>>;
@group(0) @binding(3) var<storage, read> funcs: array<u32>;
@group(0) @binding(4) var<storage, read_write> total: array<f64>;

const TILE: u32 = 64u;
const KT: u32 = 16u;

var<workgroup> ta: array<f64, 1024>;
var<workgroup> tb: array<f64, 1024>;

@compute @workgroup_size(16, 16)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_id) li: vec3<u32>) {
    let tid = li.y * 16u + li.x;
    let row0 = wg.y * TILE;
    let col0 = wg.x * TILE;
    let gradient = b.held0 != 0u;
    // Wholly below the diagonal.
    let wanted = gradient || col0 + TILE > row0;
    var acc: array<f64, 16>;
    for (var q = 0u; q < 16u; q = q + 1u) {
        acc[q] = 0.0lf;
    }
    for (var p0 = 0u; p0 < b.np; p0 = p0 + KT) {
        if (wanted) {
            for (var l = 0u; l < 4u; l = l + 1u) {
                let idx = tid + l * 256u;
                let r = idx / KT;
                let p = p0 + idx % KT;
                var x = 0.0lf;
                var y = 0.0lf;
                if (p < b.np) {
                    if (row0 + r < b.k) {
                        x = f[(row0 + r) * b.np + p].x;
                    }
                    if (col0 + r < b.k) {
                        let v = f[(col0 + r) * b.np + p];
                        let s = slopes[b.point0 + p];
                        y = s.x * v.x;
                        if (gradient) {
                            y = y + s.y * v.y + s.z * v.z + s.w * v.w;
                        }
                    }
                }
                ta[idx] = x;
                tb[idx] = y;
            }
        }
        workgroupBarrier();
        if (wanted) {
            for (var q = 0u; q < KT; q = q + 1u) {
                var ra: array<f64, 4>;
                var rb: array<f64, 4>;
                for (var i = 0u; i < 4u; i = i + 1u) {
                    ra[i] = ta[(li.y * 4u + i) * KT + q];
                    rb[i] = tb[(li.x * 4u + i) * KT + q];
                }
                for (var i = 0u; i < 4u; i = i + 1u) {
                    for (var j = 0u; j < 4u; j = j + 1u) {
                        acc[i * 4u + j] = acc[i * 4u + j] + ra[i] * rb[j];
                    }
                }
            }
        }
        workgroupBarrier();
    }
    for (var i = 0u; i < 4u; i = i + 1u) {
        let r = row0 + li.y * 4u + i;
        for (var j = 0u; j < 4u; j = j + 1u) {
            let c = col0 + li.x * 4u + j;
            if (r >= b.k || c >= b.k || (!gradient && c < r)) {
                continue;
            }
            var x = acc[i * 4u + j];
            if (!gradient && c > r) {
                x = 2.0lf * x;
            }
            let o = funcs[b.func0 + r] * b.r + funcs[b.func0 + c];
            total[o] = total[o] + x;
        }
    }
}
