// A chunk's part of the matrix, M_ij = sum_p phi_i(p) a_j(p), a 64 x 64 tile of it a
// workgroup: 8 x 8 threads of 8 x 8 elements, staged through workgroup memory sixteen
// points at a time, so that a number fetched serves four multiply-adds. The sums are written
// out by `matrix.rs` between the marks. Every pair of functions is in one tile, so no
// two threads write to one element; and every 512 points what has been summed goes
// into the matrix, kept as two numbers an element whose sum it is, so that single
// precision's rounding is of a short sum and not of the grid's.
//
// Without a gradient the matrix is symmetric: only the tiles from the diagonal on are
// made, and only i <= j in them, counted twice off the diagonal, for the transpose is
// added to the whole at the end. `tiles` names the tiles to make.

@group(0) @binding(1) var<storage, read> phi: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> a: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read> named: array<u32>;
@group(0) @binding(4) var<storage, read> tiles: array<vec2<u32>>;
@group(0) @binding(5) var<storage, read_write> high: array<f32>;
@group(0) @binding(6) var<storage, read_write> low: array<f32>;

const NONE: u32 = 0xffffffffu;
const SHORT: u32 = 512u;

// Sixteen points of each of 64 functions, four together.
var<workgroup> ta: array<vec4<f32>, 256>;
var<workgroup> tb: array<vec4<f32>, 256>;

// `x`, with its bits passed through a zero the compiler cannot know to be one: it may
// otherwise rearrange a sum's rounding into nothing (Mesa does).
fn kept(x: f32) -> f32 {
    return bitcast<f32>(bitcast<u32>(x) ^ b.zero);
}

fn put(i: u32, j: u32, made: f32) {
    let r = named[b.func0 + i];
    let c = named[b.func0 + j];
    if (r == NONE || c == NONE || (b.gradient == 0u && j < i)) {
        return;
    }
    let x = select(made, 2.0 * made, b.gradient == 0u && j > i);
    let o = r * b.order + c;
    // The sum and exactly what it rounded away.
    let h = high[o];
    let sum = kept(h + x);
    let back = kept(sum - h);
    high[o] = sum;
    low[o] = low[o] + (kept(h - kept(sum - back)) + kept(x - back));
}

@compute @workgroup_size(8, 8)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_id) li: vec3<u32>, @builtin(local_invocation_index) me: u32) {
    let tile = tiles[b.first + wg.x] * 64u;
    let row = li.y * 8u;
    let col = li.x * 8u;
    let deep = b.points / 4u;
    for (var begin = 0u; begin < b.points; begin = begin + SHORT) {
        //ZERO
        let end = min(begin + SHORT, b.points);
        for (var p0 = begin; p0 < end; p0 = p0 + 16u) {
            for (var l = 0u; l < 4u; l = l + 1u) {
                let o = me + l * 64u;
                let p = p0 / 4u + o % 4u;
                ta[o] = phi[(tile.x + o / 4u) * deep + p];
                tb[o] = a[(tile.y + o / 4u) * deep + p];
            }
            workgroupBarrier();
            for (var q = 0u; q < 4u; q = q + 1u) {
                //SUMS
            }
            workgroupBarrier();
        }
        //PUT
    }
}
