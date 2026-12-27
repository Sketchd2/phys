// The functions of a chunk's shells of one angular momentum at their batches' points, in
// double: their values, with their slopes or without, or how they move with their atom
// against a weight. A workgroup is one shell of
// one batch and 64 of its points; the shell's images are added up, so nothing is
// written twice. What each component does is written out for the angular momentum by
// `double.rs` (between the marks): a loop over components indexes arrays a card
// keeps in memory.

struct Cell {
    batch: u32,
    func: u32,          // the shell's first function in the chunk
    shell: u32,         // and its place among the chunk's shells
    image0: u32,
    images: u32,
    prim0: u32,
    prims: u32,
    name: u32,          // its first function's name in the matrix
};

@group(0) @binding(1) var<storage, read> cells: array<Cell>;
@group(0) @binding(2) var<storage, read> batches: array<vec4<u32>>;     // first point, first in the chunk, points
@group(0) @binding(3) var<storage, read> points: array<vec4<f64>>;
@group(0) @binding(4) var<storage, read> images: array<u32>;
@group(0) @binding(5) var<storage, read> centres: array<vec4<f64>>;
@group(0) @binding(6) var<storage, read> prims: array<vec2<f64>>;
//BINDINGS

@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    let c = cells[b.first + wg.x];
    let placed = batches[c.batch];
    let q = wg.y * 64u + li;
    if (q >= placed.z) {
        return;
    }
    let p = placed.y + q;           // among the chunk's points
    let at = points[placed.x + q].xyz;
    //START
    for (var g = 0u; g < c.images; g = g + 1u) {
        let image = centres[images[c.image0 + g]];      // and its sign
        let d = at - image.xyz;
        let r2 = d.x * d.x + d.y * d.y + d.z * d.z;
        // The radial part, and its slope over r.
        var rad = 0.0lf;
        var drad = 0.0lf;       // and the slope of that over r
        var any = false;
        for (var i = 0u; i < c.prims; i = i + 1u) {
            let e = prims[c.prim0 + i];
            let x = e.x * r2;
            if (x <= //MOST) {
                let v = image.w * e.y * exp_neg(x);
                rad = rad + v;
                //SLOPE
                any = true;
            }
        }
        if (!any) {
            continue;
        }
        //EACH
    }
    //END
}
