// The functions of a chunk's shells of one angular momentum at their batches' points.
// A workgroup is one shell of one batch and 64 of its points; the shell's images are
// added up, so nothing is written twice. Positions are from the batch's own middle, each in two numbers, what
// single precision holds and the rest: a point 0.003 bohr from a nucleus must be known to
// a part in ten million of that.
// What each component adds is written out for the angular momentum by `matrix.rs`
// (between the marks): a loop over components indexes arrays a card keeps in memory.

struct Cell {
    point0: u32,        // the batch's first point among the grid's
    at: u32,            // and among the chunk's
    np: u32,
    func: u32,          // the shell's first function in the chunk
    image0: u32,
    images: u32,
    prim0: u32,
    prims: u32,
};

@group(0) @binding(1) var<storage, read> cells: array<Cell>;
@group(0) @binding(2) var<storage, read> points: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read> images: array<vec4<f32>>;      // and its ways' signs, a bit each
@group(0) @binding(4) var<storage, read> prims: array<vec2<f32>>;
//BINDINGS

@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let c = cells[b.first + wg.x];
    let q = wg.y * 64u + li;
    if (q >= c.np) {
        return;
    }
    let at = points[2u * (c.point0 + q)].xyz;
    let rest = points[2u * (c.point0 + q) + 1u].xyz;
    //START
    for (var g = 0u; g < c.images; g = g + 1u) {
        let i0 = 2u * (c.image0 + g);
        let d = (at - images[i0].xyz) + (rest - images[i0 + 1u].xyz);
        let r2 = dot(d, d);
        let sign = 1.0 - 2.0 * f32((u32(images[i0].w) >> b.way) & 1u);
        // The radial part, and its slope over r.
        var rad = 0.0;
        var drad = 0.0;
        for (var i = 0u; i < c.prims; i = i + 1u) {
            let e = prims[c.prim0 + i];
            let x = e.x * r2;
            if (x < 60.0) {
                let v = sign * e.y * exp(-x);
                rad = rad + v;
                drad = drad - 2.0 * e.x * v;
            }
        }
        if (rad == 0.0 && drad == 0.0) {
            continue;
        }
        //EACH
    }
    //END
}
