// One batch's functions at its points with their gradients, by function:
// f[i np + p] = phi_i(p), grad phi_i(p). As `matrix_values.wgsl`, which has the
// gradients only against a potential's slopes.

struct Params {
    np: u32,        // points
    k: u32,         // functions
    point0: u32,    // its first point among all the batches'
    cell0: u32,     // its first shell
    cells: u32,     // how many
    func0: u32,     // its first function in `funcs`
    n: u32,         // order of the matrix
    gradient: u32,
};

struct Cell {
    l: u32,
    slot: u32,      // its first function
    image0: u32,
    images: u32,
    prim0: u32,
    prims: u32,
    comp0: u32,     // its first component in `comps`
    comps: u32,
};

@group(0) @binding(0) var<uniform> b: Params;
@group(0) @binding(1) var<storage, read> points: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> cells: array<Cell>;
@group(0) @binding(3) var<storage, read> images: array<vec4<f32>>;
@group(0) @binding(4) var<storage, read> prims: array<vec2<f32>>;
@group(0) @binding(5) var<storage, read> comps: array<vec4<f32>>;
@group(0) @binding(6) var<storage, read_write> f: array<vec4<f32>>;

const MOST: u32 = 28u;      // components up to l = 6

fn power(x: f32, n: i32) -> f32 {
    var r = 1.0;
    for (var i = 0; i < n; i = i + 1) {
        r = r * x;
    }
    return r;
}

// n x^(n - 1)
fn slope(x: f32, n: i32) -> f32 {
    if (n == 0) {
        return 0.0;
    }
    return f32(n) * power(x, n - 1);
}

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    let p = id.x;
    if (p >= b.np || id.y >= b.cells) {
        return;
    }
    let c = cells[b.cell0 + id.y];
    let at = points[b.point0 + p].xyz;
    var values: array<vec4<f32>, 28>;
    let m = min(c.comps, MOST);
    for (var i = 0u; i < m; i = i + 1u) {
        values[i] = vec4<f32>(0.0);
    }
    for (var g = 0u; g < c.images; g = g + 1u) {
        let d = at - images[c.image0 + g].xyz;
        let r2 = dot(d, d);
        // The radial part, and its slope over r.
        var rad = 0.0;
        var drad = 0.0;
        for (var q = 0u; q < c.prims; q = q + 1u) {
            let e = prims[c.prim0 + q];
            let x = e.x * r2;
            if (x < 60.0) {
                let v = e.y * exp(-x);
                rad = rad + v;
                drad = drad - 2.0 * e.x * v;
            }
        }
        if (rad == 0.0 && drad == 0.0) {
            continue;
        }
        for (var i = 0u; i < m; i = i + 1u) {
            let q = comps[c.comp0 + i];
            let nx = i32(q.x);
            let ny = i32(q.y);
            let nz = i32(q.z);
            let px = power(d.x, nx);
            let py = power(d.y, ny);
            let pz = power(d.z, nz);
            let ang = px * py * pz;
            // grad (ang rad), grad rad = drad d.
            let turning = vec3<f32>(slope(d.x, nx) * py * pz, px * slope(d.y, ny) * pz, px * py * slope(d.z, nz));
            values[i] = values[i] + q.w * vec4<f32>(ang * rad, turning * rad + ang * drad * d);
        }
    }
    for (var i = 0u; i < m; i = i + 1u) {
        f[(c.slot + i) * b.np + p] = values[i];
    }
}
