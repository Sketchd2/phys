struct Params {
    np: u32,        // the batch's points
    k: u32,         // functions
    point0: u32,    // its first point among all the batches'
    cell0: u32,     // its first shell
    cells: u32,     // how many
    func0: u32,     // its first function in `funcs`
    r: u32,         // the factor's columns
    held0: u32,     // its first number in `held`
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

struct Component {
    n: vec4<u32>,   // powers of x, y and z
    scale: f64,
    unused: f64,
};

@group(0) @binding(0) var<uniform> b: Params;

const MOST: u32 = 28u;      // components up to l = 6
