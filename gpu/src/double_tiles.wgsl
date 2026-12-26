// A chunk's part of the matrix in double, M_ij = sum_p phi_i(p) a_j(p) (`tiles`), with
// a_j = v phi_j + w . grad phi_j made first (`weigh`). A 64 x 64 tile is a workgroup: 8 x 8
// threads of 8 x 8 elements, staged through workgroup memory eight points at a time
// (`matrix_tiles.wgsl`'s way; double's sums need none of its two-number ones). The sums are
// written out by `double.rs` between the marks. Every pair of functions is in one tile, so
// no two threads write to one element.
//
// Without a gradient the matrix is symmetric: only i <= j is made, counted twice off the
// diagonal, for the transpose is added to the whole at the end.

@group(0) @binding(1) var<storage, read> f: array<f64>;                 // [(part funcs + i) points + p]
@group(0) @binding(2) var<storage, read> weights: array<f64>;           // [point 4 + k], or [point]
@group(0) @binding(3) var<storage, read> named: array<u32>;
@group(0) @binding(4) var<storage, read_write> a: array<f64>;           // [i points + p]
@group(0) @binding(5) var<storage, read_write> total: array<f64>;

const NONE: u32 = 0xffffffffu;

// Eight points of each of 64 functions.
var<workgroup> ta: array<f64, 512>;
var<workgroup> tb: array<f64, 512>;

@compute @workgroup_size(64)
fn weigh(@builtin(global_invocation_id) id: vec3<u32>) {
    if (id.x >= b.points) {
        return;
    }
    let at = id.y * b.points + id.x;
    let p = b.point0 + id.x;
    if (b.gradient == 0u) {
        a[at] = weights[p] * f[at];
        return;
    }
    let deep = b.funcs * b.points;
    a[at] = weights[4u * p] * f[at] + weights[4u * p + 1u] * f[at + deep] + weights[4u * p + 2u] * f[at + 2u * deep] + weights[4u * p + 3u] * f[at + 3u * deep];
}

fn put(i: u32, j: u32, made: f64) {
    let r = named[b.func0 + i];
    let c = named[b.func0 + j];
    if (r == NONE || c == NONE || (b.gradient == 0u && j < i)) {
        return;
    }
    var x = made;
    if (b.gradient == 0u && j > i) {
        x = 2.0lf * made;
    }
    let o = r * b.order + c;
    total[o] = total[o] + x;
}

@compute @workgroup_size(8, 8)
fn tiles(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_id) li: vec3<u32>, @builtin(local_invocation_index) me: u32) {
    if (b.gradient == 0u && wg.x < wg.y) {
        return;
    }
    let row0 = wg.y * 64u;
    let col0 = wg.x * 64u;
    let row = li.y * 8u;
    let col = li.x * 8u;
    //ZERO
    for (var p0 = 0u; p0 < b.points; p0 = p0 + 8u) {
        for (var l = 0u; l < 8u; l = l + 1u) {
            let o = me + l * 64u;
            ta[o] = f[(row0 + o / 8u) * b.points + p0 + o % 8u];
            tb[o] = a[(col0 + o / 8u) * b.points + p0 + o % 8u];
        }
        workgroupBarrier();
        for (var q = 0u; q < 8u; q = q + 1u) {
            //SUMS
        }
        workgroupBarrier();
    }
    //PUT
}
