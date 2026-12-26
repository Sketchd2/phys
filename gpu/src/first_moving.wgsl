// The functions of each of a batch's shells moving with their atom, at each of its
// points, where the slopes are by the density only: parts[c np + p] =
// v sum_i x_i grad phi_i over shell c's functions and images, x = D phi made here from
// the density's factor. `double_moving.wgsl` without its second derivatives.

@group(0) @binding(1) var<storage, read> points: array<vec4<f64>>;
@group(0) @binding(2) var<storage, read> cells: array<Cell>;
@group(0) @binding(3) var<storage, read> images: array<u32>;
@group(0) @binding(4) var<storage, read> centres: array<vec4<f64>>;
@group(0) @binding(5) var<storage, read> prims: array<vec2<f64>>;
@group(0) @binding(6) var<storage, read> comps: array<Component>;
@group(0) @binding(7) var<storage, read> funcs: array<u32>;
@group(0) @binding(8) var<storage, read> factor: array<f64>;
@group(0) @binding(9) var<storage, read> held: array<kept>;
@group(0) @binding(10) var<storage, read> slopes: array<vec4<f64>>;     // v
@group(0) @binding(11) var<storage, read_write> parts: array<vec4<f64>>;

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    let p = id.x;
    if (p >= b.np || id.y >= b.cells) {
        return;
    }
    let c = cells[b.cell0 + id.y];
    let to = id.y * b.np + p;
    let v = slopes[b.point0 + p].x;
    parts[to] = vec4<f64>(0.0lf, 0.0lf, 0.0lf, 0.0lf);
    if (v == 0.0lf) {
        return;
    }
    let at = points[b.point0 + p];
    let m = min(c.comps, MOST);
    var e: array<vec2<real>, HELD_PRIMS>;
    let few = min(c.prims, HELD_PRIMS);
    for (var q = 0u; q < few; q = q + 1u) {
        let x = prims[c.prim0 + q];
        e[q] = vec2<real>(real(x.x), real(x.y));
    }
    var x: array<real, 28>;
    for (var i = 0u; i < m; i = i + 1u) {
        x[i] = real(0.0);
    }
    let row = funcs[b.func0 + c.slot] * b.r;    // a shell's functions follow one another
    for (var k = 0u; k < b.r; k = k + 1u) {
        let h = real(held[b.held0 + p * b.r + k]);
        for (var i = 0u; i < m; i = i + 1u) {
            x[i] = x[i] + real(factor[row + i * b.r + k]) * h;
        }
    }
    for (var i = 0u; i < m; i = i + 1u) {
        x[i] = x[i] * real(comps[c.comp0 + i].scale);
    }
    var ox = real(0.0);
    var oy = real(0.0);
    var oz = real(0.0);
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
        // The radial part and its slope over r.
        var r0 = real(0.0);
        var r1 = real(0.0);
        var any = false;
        for (var q = 0u; q < c.prims; q = q + 1u) {
            let t = e[q].x * r2;
            if (t <= real(40.0)) {
                let w = e[q].y * exp_of(t);
                r0 = r0 + w;
                r1 = r1 - real(2.0) * e[q].x * w;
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
        // The components against `x`, and their own slopes.
        var s = real(0.0);
        var sx = real(0.0);
        var sy = real(0.0);
        var sz = real(0.0);
        for (var i = 0u; i < m; i = i + 1u) {
            let n = comps[c.comp0 + i].n;
            let yz = py[n.y] * pz[n.z];
            let xx = x[i] * px[n.x];
            s = s + xx * yz;
            if (n.x > 0u) { sx = sx + x[i] * real(n.x) * px[n.x - 1u] * yz; }
            if (n.y > 0u) { sy = sy + xx * real(n.y) * py[n.y - 1u] * pz[n.z]; }
            if (n.z > 0u) { sz = sz + xx * py[n.y] * real(n.z) * pz[n.z - 1u]; }
        }
        ox = ox + r0 * sx + r1 * s * dx;
        oy = oy + r0 * sy + r1 * s * dy;
        oz = oz + r0 * sz + r1 * s * dz;
    }
    parts[to] = v * vec4<f64>(f64(ox), f64(oy), f64(oz), 0.0lf);
}
