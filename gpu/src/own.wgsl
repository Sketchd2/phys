// The rows that take the kink off the non-local sum, in single precision:
// phys::electrons::vdw::Own::row on the GPU. Shaped as `rows.wgsl`: a row an
// invocation, the columns [j0, j1) a dispatch, Kahan sums carried in `acc`.

struct Params {
    n: u32,
    j0: u32,
    j1: u32,
    with_c: u32,
    steps: f32,     // of D to one
    reach: f32,     // where psi ends
    cells: u32,
    // Where the columns' blocks begin among `blocks`, after the rows'.
    col_blocks: u32,
}

@group(0) @binding(0) var<uniform> params: Params;
// x, y, z from the middle of the row's block (`rows.wgsl`), q
@group(0) @binding(1) var<storage, read> pts: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> n2s: array<f32>;
// x, y, z, q; w, n^2
@group(0) @binding(3) var<storage, read> cols: array<vec4<f32>>;
@group(0) @binding(4) var<storage, read> wn2: array<vec2<f32>>;
@group(0) @binding(5) var<storage, read> cells: array<vec4<f32>>;
// Per row: s, s1, t, cx, cy, cz, then their compensations.
@group(0) @binding(6) var<storage, read_write> acc: array<f32>;
// Two to a block, each 256 rows' and then each 256 columns': the ball round it
// (centre, radius), and how far any of it reaches.
@group(0) @binding(7) var<storage, read> blocks: array<vec4<f32>>;

const TILE: u32 = 256u;
var<workgroup> tile_p: array<vec4<f32>, 256>;
var<workgroup> tile_w: array<vec2<f32>, 256>;

// psi and its slope.
fn psi(d: f32) -> vec2<f32> {
    let x = d * params.steps;
    let i = min(u32(x), params.cells - 1u);
    let t = x - f32(i);
    let c = cells[i];
    return vec2<f32>(((c.w * t + c.z) * t + c.y) * t + c.x, ((3.0 * c.w * t + 2.0 * c.z) * t + c.y) * params.steps);
}

@compute @workgroup_size(256)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(global_invocation_id) gid: vec3<u32>, @builtin(local_invocation_id) lid: vec3<u32>) {
    let i = gid.x;
    let live = i < params.n;
    var me = vec4<f32>(0.0);
    var mine = 0.0;
    if (live) { me = pts[i]; mine = n2s[i]; }
    var s: array<f32, 6>;
    var c: array<f32, 6>;
    for (var k = 0u; k < 6u; k = k + 1u) {
        if (live) { s[k] = acc[i * 12u + k]; c[k] = acc[i * 12u + 6u + k]; } else { s[k] = 0.0; c[k] = 0.0; }
    }
    let wanted = live && (mine > 0.0 || params.with_c != 0u);
    var start = params.j0;
    loop {
        if (start >= params.j1) { break; }
        let ours = blocks[2u * wg.x];
        let others = params.col_blocks + 2u * (start / TILE);
        let theirs = blocks[others];
        var reach = blocks[2u * wg.x + 1u].x;
        if (params.with_c != 0u) { reach = max(reach, blocks[others + 1u].x); }
        let shift = ours.xyz - theirs.xyz;
        if (length(shift) - ours.w - theirs.w > reach) { start = start + TILE; continue; }
        let j = start + lid.x;
        if (j < params.j1) { tile_p[lid.x] = cols[j]; tile_w[lid.x] = wn2[j]; }
        workgroupBarrier();
        let count = min(TILE, params.j1 - start);
        if (wanted) {
            for (var t = 0u; t < count; t = t + 1u) {
                let o = tile_p[t];
                let e = tile_w[t];
                let d = (me.xyz - o.xyz) + shift;
                let r = sqrt(dot(d, d));
                let near = mine > 0.0 && me.w * r < params.reach;
                let far = params.with_c != 0u && e.y > 0.0 && o.w * r < params.reach;
                if (!near && !far) { continue; }
                var add: array<f32, 6>;
                for (var k = 0u; k < 6u; k = k + 1u) { add[k] = 0.0; }
                var slope = 0.0;
                if (near) {
                    let f = psi(me.w * r);
                    add[0] = e.x * f.x;
                    add[1] = e.x * r * f.y;
                    slope = mine * me.w * f.y;
                }
                if (far) {
                    let f = psi(o.w * r);
                    add[2] = e.x * e.y * f.x;
                    slope = slope + e.y * o.w * f.y;
                }
                if (params.with_c != 0u && r > 0.0) {
                    let radial = e.x * slope / r;
                    add[3] = radial * d.x; add[4] = radial * d.y; add[5] = radial * d.z;
                }
                for (var k = 0u; k < 6u; k = k + 1u) {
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
        for (var k = 0u; k < 6u; k = k + 1u) { acc[i * 12u + k] = s[k]; acc[i * 12u + 6u + k] = c[k]; }
    }
}
