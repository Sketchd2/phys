// The rows that take the kink off the non-local sum, in single precision:
// phys::electrons::vdw::Own::row on the GPU. Shaped as `rows.wgsl`: a row an
// invocation, the columns [j0, j1) a dispatch, the sums kept in `acc`.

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
    // The step that leaves the near part (`vdw::Fade`), as in `rows.wgsl`; no cells of it
    // for the whole.
    from_r: f32,
    to_r: f32,
    per: f32,
    fades: u32,
}

@group(0) @binding(0) var<uniform> params: Params;
// x, y, z from the middle of the row's block (`rows.wgsl`), q
@group(0) @binding(1) var<storage, read> pts: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> n2s: array<f32>;
// x, y, z, q; w, n^2
@group(0) @binding(3) var<storage, read> cols: array<vec4<f32>>;
@group(0) @binding(4) var<storage, read> wn2: array<vec2<f32>>;
@group(0) @binding(5) var<storage, read> cells: array<vec4<f32>>;
// Per row: s, s1, t, cx, cy, cz.
@group(0) @binding(6) var<storage, read_write> acc: array<f32>;
// Two to a block, each 256 rows' and then each 256 columns': the ball round it
// (centre, radius), and how far any of it reaches.
@group(0) @binding(7) var<storage, read> blocks: array<vec4<f32>>;
// The step's cubics.
@group(0) @binding(8) var<storage, read> fade: array<vec4<f32>>;

const TILE: u32 = 256u;
// Blocks added together before they are added to the rest.
const LEVEL: u32 = 64u;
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

// The step and its slope: Fade::at.
fn step_at(r: f32) -> vec2<f32> {
    let x = (r - params.from_r) * params.per;
    if (params.fades == 0u || x <= 0.0) { return vec2<f32>(1.0, 0.0); }
    let i = min(u32(x), params.fades - 1u);
    let t = x - f32(i);
    let c = fade[i];
    return vec2<f32>(((c.w * t + c.z) * t + c.y) * t + c.x, ((3.0 * c.w * t + 2.0 * c.z) * t + c.y) * params.per);
}

@compute @workgroup_size(256)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(global_invocation_id) gid: vec3<u32>, @builtin(local_invocation_id) lid: vec3<u32>) {
    let i = gid.x;
    let live = i < params.n;
    var me = vec4<f32>(0.0);
    var mine = 0.0;
    if (live) { me = pts[i]; mine = n2s[i]; }
    var s: array<f32, 6>;
    var run: array<f32, 6>;
    var blocks_in = 0u;
    for (var k = 0u; k < 6u; k = k + 1u) {
        if (live) { s[k] = acc[i * 6u + k]; }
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
            var part: array<f32, 6>;
            for (var t = 0u; t < count; t = t + 1u) {
                let o = tile_p[t];
                let e = tile_w[t];
                let d = (me.xyz - o.xyz) + shift;
                let r = sqrt(dot(d, d));
                let near = mine > 0.0 && me.w * r < params.reach;
                let far = params.with_c != 0u && e.y > 0.0 && o.w * r < params.reach;
                if ((!near && !far) || r >= params.to_r) { continue; }
                let by = step_at(r);
                var slope = 0.0;
                if (near) {
                    let f = psi(me.w * r);
                    part[0] += e.x * f.x * by.x;
                    part[1] += e.x * r * f.y * by.x;
                    slope = mine * (me.w * f.y * by.x + f.x * by.y);
                }
                if (far) {
                    let f = psi(o.w * r);
                    part[2] += e.x * e.y * f.x * by.x;
                    slope = slope + e.y * (o.w * f.y * by.x + f.x * by.y);
                }
                if (params.with_c != 0u && r > 0.0) {
                    let radial = e.x * slope / r;
                    part[3] += radial * d.x; part[4] += radial * d.y; part[5] += radial * d.z;
                }
            }
            // By level, as in `rows.wgsl`.
            for (var k = 0u; k < 6u; k = k + 1u) { run[k] += part[k]; }
            blocks_in += 1u;
            if (blocks_in == LEVEL) {
                for (var k = 0u; k < 6u; k = k + 1u) { s[k] += run[k]; run[k] = 0.0; }
                blocks_in = 0u;
            }
        }
        workgroupBarrier();
        start = start + TILE;
    }
    if (live) {
        for (var k = 0u; k < 6u; k = k + 1u) { acc[i * 6u + k] = s[k] + run[k]; }
    }
}
