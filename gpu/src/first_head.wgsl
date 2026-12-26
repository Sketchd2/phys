struct Params {
    first: u32,         // the first of the cells
    points: u32,        // the chunk's points, a multiple of 32
    funcs: u32,         // its functions, a multiple of 16
    shells: u32,        // and shells
    func0: u32,         // where its functions are named in `named`
    point0: u32,        // its first point among all the chunks'
    held0: u32,         // and its first number in `held`
    r: u32,             // the factor's columns
};

@group(0) @binding(0) var<uniform> b: Params;
