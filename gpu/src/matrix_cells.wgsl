// The functions of a chunk's shells of one angular momentum at their batches' points.
// A workgroup is one shell of one batch and 64 of its points; the shell's images are
// added up, so nothing is written twice. Positions are from the batch's own middle.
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
@group(0) @binding(3) var<storage, read> images: array<vec4<f32>>;
@group(0) @binding(4) var<storage, read> prims: array<vec2<f32>>;
//BINDINGS

@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let c = cells[b.first + wg.x];
    let q = wg.y * 64u + li;
    if (q >= c.np) {
        return;
    }
    let at = points[c.point0 + q].xyz;
    //START
    for (var g = 0u; g < c.images; g = g + 1u) {
        let d = at - images[c.image0 + g].xyz;
        let r2 = dot(d, d);
        // The radial part, and its slope over r.
        var rad = 0.0;
        var drad = 0.0;
        for (var i = 0u; i < c.prims; i = i + 1u) {
            let e = prims[c.prim0 + i];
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
        //EACH
    }
    //END
}
