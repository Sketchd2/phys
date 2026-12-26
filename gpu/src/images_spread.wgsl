// The transpose of reading the potentials: each point's weight, times each of an
// image's harmonics and each of the four nodes' interpolation weights, added to
// those nodes. No two invocations may add into one number, so the pairs of a point
// and an image come sorted by atom and first node (`images.rs`), a workgroup takes
// a run of pairs that all add into the same four nodes, and each of those numbers
// is summed by one invocation: 64 pairs at a time make the harmonics of one order
// side by side, then each sums what all 64 made.

// (atom, first node, first pair, pairs)
@group(0) @binding(4) var<storage, read> jobs: array<vec4<u32>>;
// The point, and the image counted from the atom's first, 16 bits each.
@group(0) @binding(5) var<storage, read> pairs: array<u32>;
// Each atom's first image.
@group(0) @binding(6) var<storage, read> first_image: array<u32>;
// By job, (m, l) as in `radial`, and node: the sums for (l, m) and (l, -m),
// the harmonics without the factors `u` has.
@group(0) @binding(7) var<storage, read_write> out: array<vec2<f32>>;

var<workgroup> made: array<vec2<f32>, 832>;     // [(l - m) 64 + pair], to lmax 12
var<workgroup> nodes: array<vec4<f32>, 64>;

@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wg: vec3<u32>, @builtin(local_invocation_id) lid: vec3<u32>) {
    let job = jobs[wg.x];
    let atom = job.x;
    let me = lid.x;
    // Of each order, the number this invocation sums: degree m + me / 4, node me % 4.
    var sums: array<vec2<f32>, 13>;
    var rest: array<vec2<f32>, 13>;
    for (var m = 0u; m < 13u; m = m + 1u) {
        sums[m] = vec2<f32>(0.0);
        rest[m] = vec2<f32>(0.0);
    }
    for (var start = 0u; start < job.w; start = start + 64u) {
        var n = vec3<f32>(0.0, 0.0, 1.0);
        var k = vec4<f32>(0.0);
        if (start + me < job.w) {
            let pair = pairs[job.z + start + me];
            let point = points[pair & 0xffffu];
            let d = between(point, images[first_image[atom] + (pair >> 16u)]);
            let r = sqrt(dot(d, d));
            n = d / r;
            let p = place(atom, r);
            k = point.weight * weights(f32(p.node - i32(job.y)) + p.off);
        }
        nodes[me] = k;
        var re = 1.0;
        var im = 0.0;
        var i = 0u;
        for (var m = 0u; m < P.w; m = m + 1u) {
            if (m > 0u) {
                let was = re;
                re = was * n.x - im * n.y;
                im = was * n.y + im * n.x;
            }
            var p1 = 0.0;
            var p2 = 0.0;
            for (var l = m; l < P.w; l = l + 1u) {
                var pl = 1.0;
                if (l > m) { pl = n.z * p1 - radial[i].x * p2; }
                p2 = p1;
                p1 = pl;
                made[(l - m) * 64u + me] = pl * vec2<f32>(re, im);
                i = i + 1u;
            }
            workgroupBarrier();
            let l = me / 4u;
            if (m + l < P.w) {
                var sum = vec2<f32>(0.0);
                for (var q = 0u; q < 64u; q = q + 1u) {
                    sum = sum + made[l * 64u + q] * nodes[q][me % 4u];
                }
                let had = sums[m];
                let next = vec2<f32>(kept(had.x + sum.x), kept(had.y + sum.y));
                rest[m] = rest[m] + vec2<f32>(lost(had.x, sum.x, next.x), lost(had.y, sum.y, next.y));
                sums[m] = next;
            }
            workgroupBarrier();
        }
    }
    let row = P.w * (P.w + 1u) / 2u;
    var i = 0u;
    for (var m = 0u; m < P.w; m = m + 1u) {
        let l = me / 4u;
        if (m + l < P.w) { out[(wg.x * row + i + l) * 4u + me % 4u] = sums[m] + rest[m]; }
        i = i + P.w - m;
    }
}
