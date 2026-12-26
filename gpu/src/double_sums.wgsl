// What `double_cells.wgsl` made of a chunk, a shell's three slopes at each point: added
// over the points for each shell, into its first function's sum (`by_shell`), and over
// the shells for each point (`by_point`).

@group(0) @binding(1) var<storage, read> parts: array<f64>;             // [(shell points + p) 3 + k]
@group(0) @binding(2) var<storage, read> named: array<u32>;             // a shell's first function
@group(0) @binding(3) var<storage, read_write> sums: array<f64>;        // [function 3 + k]
@group(0) @binding(4) var<storage, read_write> at: array<f64>;          // [point 3 + k]

var<workgroup> some: array<vec3<f64>, 64>;

fn part(shell: u32, p: u32) -> vec3<f64> {
    let i = (shell * b.points + p) * 3u;
    return vec3<f64>(parts[i], parts[i + 1u], parts[i + 2u]);
}

@compute @workgroup_size(64)
fn by_shell(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
    var sum = vec3<f64>(0.0lf, 0.0lf, 0.0lf);
    for (var p = li; p < b.points; p = p + 64u) {
        sum = sum + part(wg.x, p);
    }
    some[li] = sum;
    workgroupBarrier();
    if (li == 0u) {
        for (var t = 1u; t < 64u; t = t + 1u) {
            sum = sum + some[t];
        }
        let to = named[b.func0 + wg.x] * 3u;
        sums[to] = sums[to] + sum.x;
        sums[to + 1u] = sums[to + 1u] + sum.y;
        sums[to + 2u] = sums[to + 2u] + sum.z;
    }
}

@compute @workgroup_size(64)
fn by_point(@builtin(global_invocation_id) id: vec3<u32>) {
    if (id.x >= b.points) {
        return;
    }
    var sum = vec3<f64>(0.0lf, 0.0lf, 0.0lf);
    for (var s = 0u; s < b.shells; s = s + 1u) {
        sum = sum + part(s, id.x);
    }
    let to = (b.point0 + id.x) * 3u;
    at[to] = sum.x;
    at[to + 1u] = sum.y;
    at[to + 2u] = sum.z;
}
