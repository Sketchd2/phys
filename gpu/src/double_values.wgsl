// One batch's functions at its points with their gradients in double, by function:
// f[i np + p] = phi_i(p), grad phi_i(p); as `matrix_gradients.wgsl`.

@group(0) @binding(1) var<storage, read> points: array<vec4<f64>>;
@group(0) @binding(2) var<storage, read> cells: array<Cell>;
@group(0) @binding(3) var<storage, read> images: array<u32>;
@group(0) @binding(4) var<storage, read> centres: array<vec4<f64>>;
@group(0) @binding(5) var<storage, read> prims: array<vec2<f64>>;
@group(0) @binding(6) var<storage, read> comps: array<Component>;
@group(0) @binding(7) var<storage, read_write> f: array<vec4<f64>>;

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    let p = id.x;
    if (p >= b.np || id.y >= b.cells) {
        return;
    }
    let c = cells[b.cell0 + id.y];
    let at = points[b.point0 + p];
    let m = min(c.comps, MOST);
    var values: array<vec4<f64>, 28>;
    for (var i = 0u; i < m; i = i + 1u) {
        values[i] = vec4<f64>(0.0lf, 0.0lf, 0.0lf, 0.0lf);
    }
    var px: array<f64, 7>;
    var py: array<f64, 7>;
    var pz: array<f64, 7>;
    px[0] = 1.0lf;
    py[0] = 1.0lf;
    pz[0] = 1.0lf;
    for (var g = 0u; g < c.images; g = g + 1u) {
        let o = centres[images[c.image0 + g]];
        let dx = at.x - o.x;
        let dy = at.y - o.y;
        let dz = at.z - o.z;
        let r2 = dx * dx + dy * dy + dz * dz;
        var rad = 0.0lf;
        var drad = 0.0lf;
        var any = false;
        for (var q = 0u; q < c.prims; q = q + 1u) {
            let e = prims[c.prim0 + q];
            let x = e.x * r2;
            if (x <= 60.0lf) {
                let v = e.y * exp_neg(x);
                rad = rad + v;
                drad = drad - 2.0lf * e.x * v;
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
            let q = comps[c.comp0 + i];
            let x0 = px[q.n.x];
            let y0 = py[q.n.y];
            let z0 = pz[q.n.z];
            var x1 = 0.0lf;
            var y1 = 0.0lf;
            var z1 = 0.0lf;
            if (q.n.x > 0u) { x1 = f64(q.n.x) * px[q.n.x - 1u]; }
            if (q.n.y > 0u) { y1 = f64(q.n.y) * py[q.n.y - 1u]; }
            if (q.n.z > 0u) { z1 = f64(q.n.z) * pz[q.n.z - 1u]; }
            let a = q.scale * rad;
            let t = q.scale * drad * x0 * y0 * z0;
            values[i] = values[i] + vec4<f64>(a * x0 * y0 * z0, a * x1 * y0 * z0 + t * dx, a * x0 * y1 * z0 + t * dy, a * x0 * y0 * z1 + t * dz);
        }
    }
    for (var i = 0u; i < m; i = i + 1u) {
        f[(c.slot + i) * b.np + p] = values[i];
    }
}
