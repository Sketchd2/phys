// From a chunk's functions and their slopes against the factor (`double_project.wgsl`):
// the density and its gradient at each point (`main`), and, for the functions moving,
// u_e(p) = v h_e + w . grad h_e, which is what the factor meets in D (v phi + w . grad
// phi), written where the first slope was (`against`).

@group(0) @binding(1) var<storage, read> weights: array<f64>;           // [point 4 + k]: v, w
@group(0) @binding(2) var<storage, read_write> held: array<f64>;        // [(part points + p) r + e]
@group(0) @binding(3) var<storage, read_write> density: array<f64>;     // [point 4 + k]

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    if (id.x >= b.points) {
        return;
    }
    let deep = b.points * b.r;
    var sum = vec4<f64>(0.0lf, 0.0lf, 0.0lf, 0.0lf);
    for (var e = 0u; e < b.r; e = e + 1u) {
        let at = b.held0 + id.x * b.r + e;
        let h = held[at];
        sum = sum + h * vec4<f64>(h, held[at + deep], held[at + 2u * deep], held[at + 3u * deep]);
    }
    let to = (b.point0 + id.x) * 4u;
    density[to] = sum.x;
    density[to + 1u] = 2.0lf * sum.y;
    density[to + 2u] = 2.0lf * sum.z;
    density[to + 3u] = 2.0lf * sum.w;
}

@compute @workgroup_size(64)
fn against(@builtin(global_invocation_id) id: vec3<u32>) {
    if (id.x >= b.points) {
        return;
    }
    let deep = b.points * b.r;
    let s = (b.point0 + id.x) * 4u;
    let v = weights[s];
    let w = vec3<f64>(weights[s + 1u], weights[s + 2u], weights[s + 3u]);
    for (var e = 0u; e < b.r; e = e + 1u) {
        let at = b.held0 + id.x * b.r + e;
        held[at + deep] = v * held[at] + w.x * held[at + deep] + w.y * held[at + 2u * deep] + w.z * held[at + 3u * deep];
    }
}
