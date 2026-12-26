// The functions of each of a batch's shells moving with their atom, at each of its
// points: parts[c np + p] = sum_i z_i d_k phi_i + x_i d_k (w . grad phi_i) over shell c's
// functions and images, as `electrons::values::moving_over_points`, with x = D phi and
// z = D (v phi + w . grad phi) made here from the density's factor.

@group(0) @binding(1) var<storage, read> points: array<vec4<f64>>;
@group(0) @binding(2) var<storage, read> cells: array<Cell>;
@group(0) @binding(3) var<storage, read> images: array<u32>;
@group(0) @binding(4) var<storage, read> centres: array<vec4<f64>>;
@group(0) @binding(5) var<storage, read> prims: array<vec2<f64>>;
@group(0) @binding(6) var<storage, read> comps: array<Component>;
@group(0) @binding(7) var<storage, read> funcs: array<u32>;
@group(0) @binding(8) var<storage, read> factor: array<f64>;
@group(0) @binding(9) var<storage, read> held: array<vec4<f64>>;
@group(0) @binding(10) var<storage, read> slopes: array<vec4<f64>>;     // v, w
@group(0) @binding(11) var<storage, read_write> parts: array<vec4<f64>>;

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    let p = id.x;
    if (p >= b.np || id.y >= b.cells) {
        return;
    }
    let c = cells[b.cell0 + id.y];
    let at = points[b.point0 + p];
    let s = slopes[b.point0 + p];
    let m = min(c.comps, MOST);
    var x: array<f64, 28>;
    var z: array<f64, 28>;
    for (var i = 0u; i < m; i = i + 1u) {
        x[i] = 0.0lf;
        z[i] = 0.0lf;
    }
    let row = funcs[b.func0 + c.slot] * b.r;    // a shell's functions follow one another
    for (var e = 0u; e < b.r; e = e + 1u) {
        let h = held[b.held0 + p * b.r + e];
        let against = s.x * h.x + s.y * h.y + s.z * h.z + s.w * h.w;
        for (var i = 0u; i < m; i = i + 1u) {
            let l = factor[row + i * b.r + e];
            x[i] = x[i] + l * h.x;
            z[i] = z[i] + l * against;
        }
    }
    var ox = 0.0lf;
    var oy = 0.0lf;
    var oz = 0.0lf;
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
        // The radial part and its two slopes over r.
        var r0 = 0.0lf;
        var r1 = 0.0lf;
        var rr = 0.0lf;
        var any = false;
        for (var q = 0u; q < c.prims; q = q + 1u) {
            let e = prims[c.prim0 + q];
            let t = e.x * r2;
            if (t <= 60.0lf) {
                let v = e.y * exp_neg(t);
                let two = -2.0lf * e.x;
                r0 = r0 + v;
                r1 = r1 + two * v;
                rr = rr + two * two * v;
                any = true;
            }
        }
        if (!any) {
            continue;
        }
        let wd = s.y * dx + s.z * dy + s.w * dz;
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
            var x2 = 0.0lf;
            var y2 = 0.0lf;
            var z2 = 0.0lf;
            if (q.n.x > 0u) { x1 = f64(q.n.x) * px[q.n.x - 1u]; }
            if (q.n.y > 0u) { y1 = f64(q.n.y) * py[q.n.y - 1u]; }
            if (q.n.z > 0u) { z1 = f64(q.n.z) * pz[q.n.z - 1u]; }
            if (q.n.x > 1u) { x2 = f64(q.n.x * (q.n.x - 1u)) * px[q.n.x - 2u]; }
            if (q.n.y > 1u) { y2 = f64(q.n.y * (q.n.y - 1u)) * py[q.n.y - 2u]; }
            if (q.n.z > 1u) { z2 = f64(q.n.z * (q.n.z - 1u)) * pz[q.n.z - 2u]; }
            let a = x0 * y0 * z0;
            let ax = x1 * y0 * z0;
            let ay = x0 * y1 * z0;
            let az = x0 * y0 * z1;
            let xy = x1 * y1 * z0;
            let xz = x1 * y0 * z1;
            let yz = x0 * y1 * z1;
            let wa = s.y * ax + s.z * ay + s.w * az;
            let xi = q.scale * x[i];
            let zi = q.scale * z[i];
            // The factors of d_k, of the angular part's slope, of w_k and of its bend.
            let along = xi * (wa * r1 + a * rr * wd) + zi * a * r1;
            let turning = xi * r1 * wd + zi * r0;
            let straight = xi * a * r1;
            let bent = xi * r0;
            ox = ox + (s.y * x2 * y0 * z0 + s.z * xy + s.w * xz) * bent + along * dx + ax * turning + straight * s.y;
            oy = oy + (s.y * xy + s.z * x0 * y2 * z0 + s.w * yz) * bent + along * dy + ay * turning + straight * s.z;
            oz = oz + (s.y * xz + s.z * yz + s.w * x0 * y0 * z2) * bent + along * dz + az * turning + straight * s.w;
        }
    }
    parts[id.y * b.np + p] = vec4<f64>(ox, oy, oz, 0.0lf);
}
