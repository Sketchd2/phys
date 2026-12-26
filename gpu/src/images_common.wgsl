// What both passes over atoms' images share (`images.rs`): where a point is from
// an image, and where that distance is among the atom's radial nodes.

struct Params {
    w: u32,             // lmax + 1
    nodes: u32,         // radial nodes of an atom, less the two at the ends
    atoms: u32,
    atom0: u32,         // where `radial` turns from coefficients to atoms
    per_atom: u32,      // entries of `radial` an atom
    per_h: f32,         // (nodes + 1) / pi
    zero: u32,
    _pad: u32,
};

struct Point {
    high: vec3<f32>,    // the position in multiples of 2^-12 bohr
    weight: f32,
    low: vec3<f32>,     // what is left of the position
    owner: u32,         // the atom it moves with
    without: u32,       // the image it has nothing from
    _pad0: u32,
    _pad1: u32,
    _pad2: u32,
};

struct Image {
    high: vec3<f32>,
    atom: u32,
    low: vec3<f32>,
    _pad: u32,
};

@group(0) @binding(0) var<uniform> P: Params;
@group(0) @binding(1) var<storage, read> points: array<Point>;
@group(0) @binding(2) var<storage, read> images: array<Image>;
// First the harmonics' recurrence, one number by order m and then degree l:
// P_l = z P_(l-1) - B P_(l-2), P_m = 1. The harmonics' own factors are in `u`.
// Then for each atom (scale, reach^2, 0, 0) and its nodes 0 to n + 1, each
// (r, sqrt(scale / r), scale / r, what r's rounding left).
@group(0) @binding(3) var<storage, read> radial: array<vec4<f32>>;

// A number the compiler cannot see through, so that it cannot rearrange the sum
// that made it (`matrix.rs`).
fn kept(x: f32) -> f32 {
    return bitcast<f32>(bitcast<u32>(x) ^ P.zero);
}

fn kept3(x: vec3<f32>) -> vec3<f32> {
    return bitcast<vec3<f32>>(bitcast<vec3<u32>>(x) ^ vec3<u32>(P.zero));
}

// What adding `x` to `h` rounded away, `sum` being the rounded sum.
fn lost(h: f32, x: f32, sum: f32) -> f32 {
    let back = kept(sum - h);
    return kept(h - kept(sum - back)) + kept(x - back);
}

fn lost3(h: vec3<f32>, x: vec3<f32>, sum: vec3<f32>) -> vec3<f32> {
    let back = kept3(sum - h);
    return kept3(h - kept3(sum - back)) + kept3(x - back);
}

// From an image to a point, to single precision of the distance itself: the
// first difference is exact.
fn between(p: Point, i: Image) -> vec3<f32> {
    return kept3(p.high - i.high) + kept3(p.low - i.low);
}

struct Place {
    node: i32,          // the node nearest
    off: f32,           // and how far beyond it, in nodes
};

// t = 2 atan(sqrt(R / r)) in units of the nodes' spacing. The arctangent the card
// has only chooses the node; the distance from it is another arctangent, of
// (q - T) / (1 + q T) with q - T = (R / r - R / r_j) / (q + T), small, so that a
// few terms are exact and no two large numbers are subtracted but r_j - r.
fn place(atom: u32, r: f32) -> Place {
    let at = P.atom0 + atom * P.per_atom;
    let q = sqrt(radial[at].x / r);
    let j = clamp(i32(round(2.0 * atan(q) * P.per_h)), 1, i32(P.nodes));
    let node = radial[at + 1u + u32(j)];
    let t = node.z * (kept(node.x - r) + node.w) / (r * (q + node.y) * (1.0 + q * node.y));
    let t2 = t * t;
    return Place(j, 2.0 * P.per_h * t * (1.0 - t2 * (1.0 / 3.0 - 0.2 * t2)));
}

// Lagrange's weights of nodes 0 to 3 at f.
fn weights(f: f32) -> vec4<f32> {
    let b = f - 1.0;
    let c = f - 2.0;
    let d = f - 3.0;
    return vec4<f32>(-b * c * d / 6.0, f * c * d * 0.5, -f * b * d * 0.5, f * b * c / 6.0);
}
