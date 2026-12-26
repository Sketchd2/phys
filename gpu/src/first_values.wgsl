// One batch's functions at its points and nothing of their gradients, by function:
// f[i np + p] = phi_i(p). `real` is the precision (`forces.rs`); a distance is taken
// in double either way, so that a function far from the origin is as good as one near.

@group(0) @binding(1) var<storage, read> points: array<vec4<f64>>;
@group(0) @binding(2) var<storage, read> cells: array<Cell>;
@group(0) @binding(3) var<storage, read> images: array<u32>;
@group(0) @binding(4) var<storage, read> centres: array<vec4<f64>>;
@group(0) @binding(5) var<storage, read> prims: array<vec2<f64>>;
@group(0) @binding(6) var<storage, read> comps: array<Component>;
@group(0) @binding(7) var<storage, read_write> f: array<real>;

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    let p = id.x;
    if (p >= b.np || id.y >= b.cells) {
        return;
    }
    let c = cells[b.cell0 + id.y];
    let at = points[b.point0 + p];
    let m = min(c.comps, MOST);
    // The primitives and components as they are used: once, not for every image.
    var e: array<vec2<real>, HELD_PRIMS>;
    let held = min(c.prims, HELD_PRIMS);
    for (var q = 0u; q < held; q = q + 1u) {
        let x = prims[c.prim0 + q];
        e[q] = vec2<real>(real(x.x), real(x.y));
    }
    var values: array<real, 28>;
    for (var i = 0u; i < m; i = i + 1u) {
        values[i] = real(0.0);
    }
    var px: array<real, 7>;
    var py: array<real, 7>;
    var pz: array<real, 7>;
    px[0] = real(1.0);
    py[0] = real(1.0);
    pz[0] = real(1.0);
    for (var g = 0u; g < c.images; g = g + 1u) {
        let o = centres[images[c.image0 + g]];
        let dx = real(at.x - o.x);
        let dy = real(at.y - o.y);
        let dz = real(at.z - o.z);
        let r2 = dx * dx + dy * dy + dz * dz;
        var rad = real(0.0);
        var any = false;
        for (var q = 0u; q < c.prims; q = q + 1u) {
            let x = e[q].x * r2;
            if (x <= real(40.0)) {
                rad = rad + e[q].y * exp_of(x);
                any = true;
            }
        }
        if (!any) {
            continue;
        }
        for (var n = 1u; n <= c.l; n = n + 1u) {
            px[n] = px[n - 1u] * dx;
            py[n] = py[n - 1u] * dy;
            pz[n] = pz[n - 1u] * dz;
        }
        for (var i = 0u; i < m; i = i + 1u) {
            let n = comps[c.comp0 + i].n;
            values[i] = values[i] + rad * px[n.x] * py[n.y] * pz[n.z];
        }
    }
    for (var i = 0u; i < m; i = i + 1u) {
        f[(c.slot + i) * b.np + p] = values[i] * real(comps[c.comp0 + i].scale);
    }
}
