// What `double_moving.wgsl` made of one batch, added up over its points for each shell,
// into the shell's first function's sum, and over its shells for each point.

@group(0) @binding(1) var<storage, read> parts: array<vec4<f64>>;
@group(0) @binding(2) var<storage, read> cells: array<Cell>;
@group(0) @binding(3) var<storage, read> funcs: array<u32>;
@group(0) @binding(4) var<storage, read_write> sums: array<vec4<f64>>;
@group(0) @binding(5) var<storage, read_write> at: array<vec4<f64>>;

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    var sum = vec4<f64>(0.0lf, 0.0lf, 0.0lf, 0.0lf);
    if (id.y == 0u) {
        if (id.x >= b.cells) {
            return;
        }
        for (var p = 0u; p < b.np; p = p + 1u) {
            sum = sum + parts[id.x * b.np + p];
        }
        let i = funcs[b.func0 + cells[b.cell0 + id.x].slot];
        sums[i] = sums[i] + sum;
    } else {
        if (id.x >= b.np) {
            return;
        }
        for (var c = 0u; c < b.cells; c = c + 1u) {
            sum = sum + parts[c * b.np + id.x];
        }
        at[b.point0 + id.x] = sum;
    }
}
