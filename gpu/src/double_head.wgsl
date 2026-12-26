struct Params {
    first: u32,         // the first of the cells
    points: u32,        // the chunk's points, a multiple of 32
    funcs: u32,         // its functions, a multiple of 64
    shells: u32,        // and shells
    func0: u32,         // where its functions are named in `named`
    point0: u32,        // its first point among all the chunks'
    held0: u32,         // and its first number in `held`
    r: u32,             // the factor's columns
    part: u32,          // of the functions and their three slopes, which
    gradient: u32,      // whether there are the three
    order: u32,         // the matrix's
    spare: u32,
};

@group(0) @binding(0) var<uniform> b: Params;
