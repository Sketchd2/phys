// The non-local correlation's double sum, one row per invocation, in single
// precision: phys::electrons::vdw::CpuRows on the GPU (PLAY.md E7). Each
// dispatch adds the columns [j0, j1) to every row's running sums, with Kahan
// compensation carried across dispatches in `acc`.

struct Params {
    n: u32,
    j0: u32,
    j1: u32,
    m: u32,
    d_max: f32,
    scale: f32,
    asym_from: f32,
    asym_c: f32,
    with_c: u32,
    // Columns further than its root from a row's point add nothing to it.
    reach2: f32,
    // Where the columns' blocks begin among `blocks`, after the rows'.
    col_blocks: u32,
    _pad2: u32,
}

@group(0) @binding(0) var<uniform> params: Params;
// x, y, z from the middle of the row's block, w n
@group(0) @binding(1) var<storage, read> pts: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> qs: array<f32>;
@group(0) @binding(3) var<storage, read> table: array<vec4<f32>>;
// Per row: sums a, b, cx, cy, cz, then their compensations.
@group(0) @binding(4) var<storage, read_write> acc: array<f32>;
// The columns: the points themselves, or in a box they and their images.
@group(0) @binding(5) var<storage, read> cols: array<vec4<f32>>;
@group(0) @binding(6) var<storage, read> col_qs: array<f32>;
// The ball round each 256 rows, and then round each 256 columns: centre, radius.
// Points are held from their block's middle, and the middles are multiples of 2^-10
// bohr, whose differences single precision has exactly: a separation is then good to
// its own size and not to the box's.
@group(0) @binding(7) var<storage, read> blocks: array<vec4<f32>>;

const TILE: u32 = 256u;
var<workgroup> tile_p: array<vec4<f32>, 256>;
var<workgroup> tile_q: array<f32, 256>;

// phi(d1, d2) and its two partial derivatives: KernelTable::phi_and_slopes.
fn phi3(d1: f32, d2: f32) -> vec3<f32> {
    if (min(d1, d2) >= params.asym_from) {
        let s = d1 * d1 + d2 * d2;
        let f = -params.asym_c / (d1 * d1 * d2 * d2 * s);
        return vec3<f32>(f, f * (-2.0 / d1 - 2.0 * d1 / s), f * (-2.0 / d2 - 2.0 * d2 / s));
    }
    let c1 = min(d1, params.d_max);
    let c2 = min(d2, params.d_max);
    let side = params.m - 1u;
    let x = min(c1 / (1.0 + c1) * params.scale, f32(side));
    let y = min(c2 / (1.0 + c2) * params.scale, f32(side));
    let i = min(u32(x), side - 1u);
    let j = min(u32(y), side - 1u);
    let tx = x - f32(i);
    let ty = y - f32(j);
    // The cell's polynomial: powers of tx by row, of ty along it.
    let at = 4u * (i * side + j);
    let k0 = table[at];
    let k1 = table[at + 1u];
    let k2 = table[at + 2u];
    let k3 = table[at + 3u];
    let along = ((k3 * tx + k2) * tx + k1) * tx + k0;
    let turning = (3.0 * k3 * tx + 2.0 * k2) * tx + k1;
    let s = ((along.w * ty + along.z) * ty + along.y) * ty + along.x;
    let sx = ((turning.w * ty + turning.z) * ty + turning.y) * ty + turning.x;
    let sy = (3.0 * along.w * ty + 2.0 * along.z) * ty + along.y;
    var gx = 0.0;
    if (d1 < params.d_max) { gx = params.scale / ((1.0 + c1) * (1.0 + c1)); }
    var gy = 0.0;
    if (d2 < params.d_max) { gy = params.scale / ((1.0 + c2) * (1.0 + c2)); }
    return vec3<f32>(s, sx * gx, sy * gy);
}

@compute @workgroup_size(256)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(global_invocation_id) gid: vec3<u32>, @builtin(local_invocation_id) lid: vec3<u32>) {
    let i = gid.x;
    let live = i < params.n;
    var me = vec4<f32>(0.0);
    var qi = 0.0;
    if (live) { me = pts[i]; qi = qs[i]; }
    var s: array<f32, 5>;
    var c: array<f32, 5>;
    for (var k = 0u; k < 5u; k = k + 1u) {
        if (live) { s[k] = acc[i * 10u + k]; c[k] = acc[i * 10u + 5u + k]; } else { s[k] = 0.0; c[k] = 0.0; }
    }
    var start = params.j0;
    loop {
        if (start >= params.j1) { break; }
        // A block of columns no row here can reach.
        let mine = blocks[wg.x];
        let theirs = blocks[params.col_blocks + start / TILE];
        let shift = mine.xyz - theirs.xyz;
        let gap = max(length(shift) - mine.w - theirs.w, 0.0);
        if (gap * gap > params.reach2) { start = start + TILE; continue; }
        let j = start + lid.x;
        if (j < params.j1) { tile_p[lid.x] = cols[j]; tile_q[lid.x] = col_qs[j]; }
        workgroupBarrier();
        let count = min(TILE, params.j1 - start);
        if (live) {
            for (var t = 0u; t < count; t = t + 1u) {
                let o = tile_p[t];
                let d = (me.xyz - o.xyz) + shift;
                let r2 = dot(d, d);
                if (r2 > params.reach2) { continue; }
                let r = sqrt(r2);
                let f = phi3(qi * r, tile_q[t] * r);
                var add: array<f32, 5>;
                add[0] = o.w * f.x;
                add[1] = o.w * r * f.y;
                add[2] = 0.0; add[3] = 0.0; add[4] = 0.0;
                if (params.with_c != 0u && r > 0.0) {
                    let radial = o.w * (qi * f.y + tile_q[t] * f.z) / r;
                    add[2] = radial * d.x; add[3] = radial * d.y; add[4] = radial * d.z;
                }
                for (var k = 0u; k < 5u; k = k + 1u) {
                    // Kahan.
                    let yk = add[k] - c[k];
                    let tk = s[k] + yk;
                    c[k] = (tk - s[k]) - yk;
                    s[k] = tk;
                }
            }
        }
        workgroupBarrier();
        start = start + TILE;
    }
    if (live) {
        for (var k = 0u; k < 5u; k = k + 1u) { acc[i * 10u + k] = s[k]; acc[i * 10u + 5u + k] = c[k]; }
    }
}
