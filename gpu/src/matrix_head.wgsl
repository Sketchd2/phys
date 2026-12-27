struct Params {
    first: u32,         // the first of the cells, or of the tiles
    points: u32,        // the chunk's points, a multiple of 32
    funcs: u32,         // its functions, a multiple of 64
    func0: u32,         // where they are named in `named`
    order: u32,         // the matrix's order
    zero: u32,          // nothing, which the compiler cannot know
    gradient: u32,
    columns: u32,       // the factors', a multiple of 4
    way: u32,           // of the functions' ways of turning, whose signs the images carry
    spare0: u32,
    spare1: u32,
    spare2: u32,
};

@group(0) @binding(0) var<uniform> b: Params;
