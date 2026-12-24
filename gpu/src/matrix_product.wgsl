// One batch's block, M_ij = sum_p phi_i(p) a_j(p), added into the matrix. A
// 64 x 64 tile a workgroup of 16 x 16 threads, each a 4 x 4 block, staged through
// workgroup memory sixteen points at a time, as `gemm.wgsl`. The matrix is kept as
// two numbers an element whose sum it is (each addition's rounding goes in the
// second), so that a thousand batches added up lose nothing. Every pair of
// functions is in one tile, and batches follow one another, so no two threads
// write to one element.
//
// Without a gradient the block is symmetric: only i <= j is made, counted twice
// off the diagonal, for the transpose is added to the whole at the end.

struct Params {
    np: u32,
    k: u32,
    point0: u32,
    cell0: u32,
    cells: u32,
    func0: u32,
    n: u32,
    gradient: u32,
};

@group(0) @binding(0) var<uniform> b: Params;
@group(0) @binding(1) var<storage, read> phi: array<f32>;
@group(0) @binding(2) var<storage, read> a: array<f32>;
@group(0) @binding(3) var<storage, read> funcs: array<u32>;
@group(0) @binding(4) var<storage, read_write> high: array<f32>;
@group(0) @binding(5) var<storage, read_write> low: array<f32>;

const TILE: u32 = 64u;
const KT: u32 = 16u;
const PITCH: u32 = 17u;

var<workgroup> ta: array<f32, 1088>;
var<workgroup> tb: array<f32, 1088>;

// `x`, with its bits passed through a zero the compiler cannot know to be one:
// it may otherwise rearrange a sum's rounding into nothing (Mesa does).
fn kept(x: f32) -> f32 {
    return bitcast<f32>(bitcast<u32>(x) ^ (b.gradient >> 1u));
}

@compute @workgroup_size(16, 16)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_id) li: vec3<u32>) {
    let tid = li.y * 16u + li.x;
    let row0 = wg.y * TILE;
    let col0 = wg.x * TILE;
    // Wholly below the diagonal.
    let wanted = b.gradient != 0u || col0 + TILE > row0;
    var acc: array<f32, 16>;
    for (var q = 0u; q < 16u; q = q + 1u) {
        acc[q] = 0.0;
    }
    for (var p0 = 0u; p0 < b.np; p0 = p0 + KT) {
        if (wanted) {
            for (var l = 0u; l < 4u; l = l + 1u) {
                let idx = tid + l * 256u;
                let r = idx / KT;
                let q = idx % KT;
                let p = p0 + q;
                var x = 0.0;
                var y = 0.0;
                if (p < b.np) {
                    if (row0 + r < b.k) {
                        x = phi[(row0 + r) * b.np + p];
                    }
                    if (col0 + r < b.k) {
                        y = a[(col0 + r) * b.np + p];
                    }
                }
                ta[r * PITCH + q] = x;
                tb[r * PITCH + q] = y;
            }
        }
        workgroupBarrier();
        if (wanted) {
            for (var q = 0u; q < KT; q = q + 1u) {
                var ra: array<f32, 4>;
                var rb: array<f32, 4>;
                for (var i = 0u; i < 4u; i = i + 1u) {
                    ra[i] = ta[(li.y * 4u + i) * PITCH + q];
                    rb[i] = tb[(li.x * 4u + i) * PITCH + q];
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
            if (r >= b.k || c >= b.k || (b.gradient == 0u && c < r)) {
                continue;
            }
            var x = acc[i * 4u + j];
            if (b.gradient == 0u && c > r) {
                x = 2.0 * x;
            }
            let o = funcs[b.func0 + r] * b.n + funcs[b.func0 + c];
            // The sum and exactly what it rounded away.
            let h = high[o];
            let sum = kept(h + x);
            let back = kept(sum - h);
            high[o] = sum;
            low[o] = low[o] + (kept(h - kept(sum - back)) + kept(x - back));
        }
    }
}
