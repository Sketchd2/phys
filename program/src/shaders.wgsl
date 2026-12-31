// Drawing what `picture.rs` works out. Everything is in the camera's axes, x
// right, y up and z *away*, from the camera, in metres or in units of a thing's
// own distance; and depth is `near / z`, whose step is the same share of the
// distance at any distance, so there is no far plane.

struct Globals {
    // 1/tan of half the view across and up; near, metres; radians a pixel covers
    lens: vec4f,
    // which way the light is and how far, metres
    light: vec4f,
    // its colour, and how much light comes from nowhere in particular
    colour: vec4f,
    // which way is up, and whether anything says so
    up: vec4f,
    // pixels across and down; world seconds; whether cells are ruled
    size: vec4f,
    // the sky, as it is reflected
    sky: vec4f,
    // where a sea has a sheet of water in place of it: four planes each
    holes: array<vec4f, 64>,
    // The water the camera is in (`picture::Under`): which way its surface is and
    // how far; what it takes, and its index; what it scatters; what is left here of
    // the light on it, and how much further than straight down that has come; its bed
    // and how deep that is; its waves and their slope
    water: vec4f,
    absorbs: vec4f,
    scatters: vec4f,
    left: vec4f,
    bed: vec4f,
    wave: vec4f,
    // The air over it: which way down is and how far the middle of the world; its
    // bottom, how far over that its water stands, how high it goes, and the phase of the
    // waves; and what it scatters
    air: vec4f,
    air_shape: vec4f,
    air_scatters: vec4f,
};

@group(0) @binding(0) var<uniform> g: Globals;
@group(1) @binding(0) var behind: texture_2d<f32>;
@group(1) @binding(1) var depth: texture_depth_2d;
@group(1) @binding(2) var wet: texture_depth_2d;

fn project(p: vec3f) -> vec4f {
    return vec4f(p.x * g.lens.x, p.y * g.lens.y, g.lens.z, p.z);
}

// A card that says for itself how deep it is, or is looked at against what is
// already there: it is only ever *across* the screen that matters.
fn hold(p: vec3f) -> vec4f {
    return vec4f(p.x * g.lens.x, p.y * g.lens.y, 0.5 * p.z, p.z);
}

fn depth_of(z: f32) -> f32 {
    return clamp(g.lens.z / max(z, 1e-37), 0.0, 1.0);
}

// The light on a surface at `p`, in units of `unit` metres.
fn lit(p: vec3f, unit: f32, n: vec3f, view: vec3f, albedo: vec3f, rough: f32, metal: f32) -> vec3f {
    let far = min(g.light.w / unit, 1e12);
    let to = g.light.xyz * far - p;
    let d = length(to);
    let l = to / d;
    let fall = min((far / d) * (far / d), 4.0);
    let face = max(dot(n, l), 0.0);
    let h = normalize(l + view);
    let power = 2.0 / max(rough * rough * rough * rough, 1e-4);
    let shine = pow(max(dot(n, h), 0.0), power) * (power + 2.0) * 0.125 * (1.0 - rough);
    let f0 = mix(vec3f(0.04), albedo, metal);
    var ambient = g.colour.w;
    if (g.up.w > 0.0) {
        ambient *= 0.65 + 0.35 * dot(n, g.up.xyz);
    }
    return g.colour.rgb * (albedo * (1.0 - 0.7 * metal) * (face * fall + ambient) + f0 * shine * face * fall);
}

struct Out {
    @location(0) colour: vec4f,
    @builtin(frag_depth) depth: f32,
};

const CORNER = array<vec2f, 6>(vec2f(-1, -1), vec2f(1, -1), vec2f(-1, 1), vec2f(1, -1), vec2f(1, 1), vec2f(-1, 1));

fn across(u: vec3f) -> mat2x3f {
    let s = select(vec3f(1, 0, 0), vec3f(0, 1, 0), abs(u.x) > 0.7);
    let a = normalize(cross(u, s));
    return mat2x3f(a, cross(u, a));
}

// Where on a card held square to a ball a corner is, `t` its half-width seen
// from one unit away; the whole screen when it is close enough to fill it.
fn card(k: u32, u: vec3f, ratio: f32, t: f32) -> vec3f {
    let c = CORNER[k];
    if (ratio > 0.8) {
        return vec3f(c.x / g.lens.x, c.y / g.lens.y, 1.0);
    }
    let b = across(u);
    return u + b * (c * t * 1.03);
}

// ---------------------------------------------------------------------------
// balls
// ---------------------------------------------------------------------------

struct BallIn {
    @location(0) dir: vec4f,
    @location(1) shape: vec4f,
    @location(2) albedo: vec4f,
    @location(3) glow: vec4f,
};

struct BallAt {
    @builtin(position) clip: vec4f,
    @location(0) ray: vec3f,
    @location(1) @interpolate(flat) dir: vec4f,
    @location(2) @interpolate(flat) shape: vec4f,
    @location(3) @interpolate(flat) albedo: vec4f,
    @location(4) @interpolate(flat) glow: vec4f,
};

@vertex
fn ball_vs(@builtin(vertex_index) k: u32, b: BallIn) -> BallAt {
    var o: BallAt;
    let small = max(b.shape.x, 0.75 * g.lens.w);
    let t = max(b.shape.x / sqrt(max(b.shape.y, 1e-6)), 0.75 * g.lens.w);
    let p = card(k, b.dir.xyz, b.shape.x, t);
    o.ray = p;
    o.clip = hold(p);
    o.dir = b.dir;
    o.shape = vec4f(small, b.shape.yzw);
    o.albedo = b.albedo;
    o.glow = b.glow;
    return o;
}

// How far along `d` the ray meets the ball, in units of its distance; negative
// for never.
fn meets(d: vec3f, u: vec3f, ratio: f32, clear: f32) -> f32 {
    let b = dot(d, u);
    let miss = length(u - d * b);
    // Near the edge of something close and large the two are all but the same
    // number, and what is left of `b^2` is not.
    let disc = select((ratio - miss) * (ratio + miss), b * b - clear, b < 0.3);
    if (disc < 0.0) {
        return -1.0;
    }
    let s = sqrt(disc);
    if (clear > 0.0) {
        if (b <= 0.0) {
            return -1.0;
        }
        return clear / (b + s);
    }
    return b + s;
}

@fragment
fn ball_fs(i: BallAt) -> Out {
    let d = normalize(i.ray);
    let t = meets(d, i.dir.xyz, i.shape.x, i.shape.y);
    if (t < 0.0) {
        discard;
    }
    let p = d * t;
    var n = normalize(p - i.dir.xyz);
    if (dot(n, d) > 0.0) {
        n = -n;
    }
    // A ball of gas is seen into, least deep at its edge: Eddington's grey law.
    let limb = select(1.0, 0.4 + 0.6 * max(-dot(n, d), 0.0), i.glow.w > 0.0);
    var o: Out;
    o.colour = vec4f(lit(p, i.dir.w, n, -d, i.albedo.rgb, i.shape.z, i.shape.w) + i.glow.rgb * limb, 1.0);
    o.depth = depth_of(p.z * i.dir.w);
    return o;
}

// ---------------------------------------------------------------------------
// boxes and bars
// ---------------------------------------------------------------------------

struct SolidIn {
    @location(0) x: vec4f,
    @location(1) y: vec4f,
    @location(2) z: vec4f,
    @location(3) at: vec4f,
    @location(4) albedo: vec4f,
    @location(5) glow: vec4f,
};

struct SolidAt {
    @builtin(position) clip: vec4f,
    @location(0) p: vec3f,
    @location(1) n: vec3f,
    @location(2) @interpolate(flat) albedo: vec4f,
    @location(3) @interpolate(flat) glow: vec4f,
    @location(4) @interpolate(flat) sheen: vec2f,
};

fn solid(b: SolidIn, q: vec3f, m: vec3f) -> SolidAt {
    var o: SolidAt;
    o.p = b.at.xyz + b.x.xyz * q.x + b.y.xyz * q.y + b.z.xyz * q.z;
    o.clip = project(o.p);
    o.n = normalize(normalize(b.x.xyz) * m.x + normalize(b.y.xyz) * m.y + normalize(b.z.xyz) * m.z);
    o.albedo = b.albedo;
    o.glow = b.glow;
    o.sheen = vec2f(b.x.w, b.y.w);
    return o;
}

@vertex
fn box_vs(@builtin(vertex_index) k: u32, b: SolidIn) -> SolidAt {
    let side = k / 6u;
    let c = CORNER[k % 6u];
    let s = select(-1.0, 1.0, side % 2u == 0u);
    var q = vec3f(s, c.x, c.y);
    var m = vec3f(s, 0, 0);
    if (side / 2u == 1u) {
        q = vec3f(c.x, s, c.y);
        m = vec3f(0, s, 0);
    } else if (side / 2u == 2u) {
        q = vec3f(c.x, c.y, s);
        m = vec3f(0, 0, s);
    }
    return solid(b, q, m);
}

const ROUND: u32 = 12u;

@vertex
fn bar_vs(@builtin(vertex_index) k: u32, b: SolidIn) -> SolidAt {
    // Its side, then the two ends.
    let part = k / (ROUND * 6u);
    let face = (k % (ROUND * 6u)) / 6u;
    let c = CORNER[k % 6u];
    let turn = 6.2831853 / f32(ROUND);
    if (part == 0u) {
        let a = (f32(face) + 0.5 * (c.x + 1.0)) * turn;
        let r = vec2f(cos(a), sin(a));
        return solid(b, vec3f(r, c.y), vec3f(r, 0));
    }
    let end = select(-1.0, 1.0, c.x > 0.0);
    let which = k % 6u;
    var a = f32(face) * turn;
    var r = 1.0;
    let v = which % 3u;
    if (v == 0u) {
        r = 0.0;
    } else if (v == 2u) {
        a += turn;
    }
    let top = select(-1.0, 1.0, which >= 3u);
    return solid(b, vec3f(r * cos(a), r * sin(a), top), vec3f(0, 0, top));
}

@fragment
fn solid_fs(i: SolidAt) -> @location(0) vec4f {
    let unit = max(abs(i.p.z), 1e-30);
    let p = i.p / unit;
    let d = normalize(p);
    var n = normalize(i.n);
    if (dot(n, d) > 0.0) {
        n = -n;
    }
    return vec4f(lit(p, unit, n, -d, i.albedo.rgb, i.sheen.x, i.sheen.y) + i.glow.rgb, 1.0);
}

// ---------------------------------------------------------------------------
// ground
// ---------------------------------------------------------------------------

struct CornerIn {
    @location(0) at: vec3f,
    @location(1) n: vec3f,
    @location(2) cell: vec2f,
    @location(3) albedo: vec3f,
    @location(4) glow: vec3f,
};

struct GroundAt {
    @builtin(position) clip: vec4f,
    @location(0) p: vec3f,
    @location(1) n: vec3f,
    @location(2) cell: vec2f,
    @location(3) albedo: vec3f,
    @location(4) glow: vec3f,
};

@vertex
fn ground_vs(c: CornerIn) -> GroundAt {
    var o: GroundAt;
    o.p = c.at;
    o.clip = project(c.at);
    o.n = c.n;
    o.cell = c.cell;
    o.albedo = c.albedo;
    o.glow = c.glow;
    return o;
}

@fragment
fn ground_fs(i: GroundAt) -> @location(0) vec4f {
    let unit = max(abs(i.p.z), 1e-30);
    let p = i.p / unit;
    let d = normalize(p);
    var c = lit(p, unit, normalize(i.n), -d, i.albedo, 0.95, 0.0);
    // The cells it is held as, ruled faintly where they are wide enough to see.
    let w = max(fwidth(i.cell), vec2f(1e-6));
    let off = abs(fract(i.cell - 0.5) - 0.5) / w;
    let line = 1.0 - smoothstep(0.4, 1.4, min(off.x, off.y));
    let fade = 1.0 - smoothstep(0.03, 0.14, max(w.x, w.y));
    c *= 1.0 - 0.22 * line * fade * g.size.w;
    return vec4f(c + i.glow, 1.0);
}

// ---------------------------------------------------------------------------
// water
// ---------------------------------------------------------------------------

// Where a place is on the screen, in its pixels.
fn pixel_of(p: vec3f) -> vec2f {
    return (vec2f(p.x, -p.y) * vec2f(g.lens.x, g.lens.y) / p.z * 0.5 + 0.5) * g.size.xy;
}

// How far off the surface drawn there is, straight on; or nothing's.
fn drawn(at: vec2f) -> f32 {
    let px = clamp(vec2i(at), vec2i(0), vec2i(g.size.xy) - 1);
    return g.lens.z / max(max(textureLoad(depth, px, 0), textureLoad(wet, px, 0)), 1e-37);
}

struct Struck {
    // the pixel what it meets is drawn in, and how far along the ray that is
    at: vec2f,
    far: f32,
    // 1 where it does meet it, a half where that was hidden by something nearer and
    // `at` is beside it, and 0 where it went off the screen, or out of sight
    // behind something nearer, or `reach` without meeting anything
    met: f32,
};

// Follow a ray from `p` along `r` over the picture there is, until it goes behind
// what is drawn. By equal steps on the screen, `most` of them, which are not equal
// ones in space.
fn follow(p: vec3f, r: vec3f, reach: f32, most: f32) -> Struck {
    var l = reach;
    // Not past the camera.
    if (r.z < 0.0) {
        l = min(l, 0.98 * p.z / -r.z);
    }
    let z1 = p.z + l * r.z;
    let a = pixel_of(p);
    let b = pixel_of(p + r * l);
    // And no further than the edge of the screen.
    let edge = (select(vec2f(0.5), g.size.xy - 0.5, b > a) - a) / select(b - a, vec2f(1e-9), abs(b - a) < vec2f(1e-9));
    let last = clamp(min(edge.x, edge.y), 0.0, 1.0);
    let n = clamp(ceil(length(b - a) * last), 1.0, most);
    var before = 0.0;
    var out: Struck;
    out.at = a;
    out.far = 0.0;
    out.met = 0.0;
    var clear = true;
    var lost = 0.0;
    for (var k = 1.0; k <= n; k += 1.0) {
        let s = last * k / n;
        let t = l * s * p.z / (z1 * (1.0 - s) + p.z * s);
        let at = mix(a, b, s);
        let there = drawn(at);
        if (p.z + t * r.z < there) {
            clear = true;
            before = s;
            out.at = at;
            out.far = t;
            continue;
        }
        if (clear) {
            // Behind it since the step before. Where, by halving.
            var x = before;
            var y = s;
            for (var h = 0; h < 8; h++) {
                let m = 0.5 * (x + y);
                let tm = l * m * p.z / (z1 * (1.0 - m) + p.z * m);
                if (p.z + tm * r.z < drawn(mix(a, b, m))) { x = m; } else { y = m; }
            }
            let ty = l * y * p.z / (z1 * (1.0 - y) + p.z * y);
            let tx = l * x * p.z / (z1 * (1.0 - x) + p.z * x);
            let into = mix(a, b, y);
            let z = p.z + ty * r.z;
            // Past the edge of something in front of it is not into it. How thick that is
            // cannot be told from the front, and is taken as a share of how far off.
            let on = normalize(b - a + vec2f(1e-9));
            // Of what is there, and not from it to what is past its edge.
            let next = drawn(into + on);
            let fall = min(abs(drawn(into + 2.0 * on) - next), abs(next - drawn(into)));
            let slope = select(fall, 0.0, fall > z);
            let past = min(y + 1.0 / max(length(b - a), 1e-6), 1.0);
            let step = abs(l * past * p.z / (z1 * (1.0 - past) + p.z * past) - tx) * abs(r.z);
            let gap = z - drawn(into);
            // What runs on through there is as near on the other side of it.
            let other = drawn(mix(a, b, x)) - (p.z + tx * r.z);
            if (gap < 0.015 * z + step || (gap < slope + step && other < 2.0 * slope + step)) {
                out.at = into;
                out.far = ty;
                out.met = 1.0;
                return out;
            }
            clear = false;
            lost = z;
        }
        if (there > lost) {
            // Out from behind that, and by now behind what is further off: it went into
            // it out of sight, and this is the nearest to there that is seen.
            out.at = at;
            out.far = t;
            out.met = 0.5;
            return out;
        }
    }
    return out;
}

// What is seen of a water surface at `p` (metres), over what is behind it, `deep`
// metres down where it is known.
fn through(at: vec2f, p: vec3f, normal: vec3f, absorbs: vec3f, scatters: vec3f, index: f32, deep: f32) -> vec3f {
    let unit = max(p.z, 1e-30);
    let q = p / unit;
    let d = normalize(q);
    var n = normalize(normal);
    if (dot(n, d) > 0.0) {
        n = -n;
    }
    // Light by way of the surface goes on steeper than it came.
    let bent = refract(d, n, 1.0 / index);
    // As far as any of it would be left.
    let takes = absorbs + scatters;
    let lost = 12.0 / max(min(takes.x, min(takes.y, takes.z)), 1e-12);
    // Nor far under the bed, which may be deeper further on.
    let down = deep / max(dot(-n, bent), 0.02);
    let hit = follow(p, bent, min(lost, 4.0 * down), 32.0);
    var path = hit.far;
    var bed = textureLoad(behind, clamp(vec2i(hit.at), vec2i(0), vec2i(g.size.xy) - 1), 0).rgb;
    if (hit.met < 1.0) {
        // Off the screen, or behind something. The bed is as deep as it is said to be, and
        // like the last that was seen of it.
        path = select(max(path, down), down, hit.met > 0.0);
        if (textureLoad(depth, clamp(vec2i(hit.at), vec2i(0), vec2i(g.size.xy) - 1), 0) == 0.0) {
            path = 1e9;
        }
    }
    // What is wet is darker: about half of what a bed sends up through a surface
    // is turned back down to it, and it takes its share again.
    let turned = 1.0 - 1.0 / (index * index) * 0.92;
    bed *= (1.0 - turned) / (1.0 - turned * clamp(bed, vec3f(0), vec3f(0.95)));
    let kept = exp(-takes * path);
    let far = min(g.light.w / unit, 1e12);
    let l = normalize(g.light.xyz * far - q);
    let sun = max(dot(n, l), 0.0) + g.colour.w;
    let cloudy = 0.5 * scatters / takes * g.colour.rgb * sun;
    let r0 = pow((index - 1.0) / (index + 1.0), 2.0);
    let fresnel = r0 + (1.0 - r0) * pow(1.0 - max(dot(-d, n), 0.0), 5.0);
    let h = normalize(l - d);
    let glint = pow(max(dot(n, h), 0.0), 900.0) * 8.0;
    let mirror = g.sky.rgb + g.colour.rgb * glint;
    return mix(bed * kept + cloudy * (1.0 - kept), mirror, clamp(fresnel, 0.0, 1.0));
}

struct WetIn {
    @location(0) at: vec3f,
    @location(1) n: vec3f,
    @location(2) absorbs: vec4f,
    @location(3) scatters: vec4f,
};

struct WetAt {
    @builtin(position) clip: vec4f,
    @location(0) p: vec3f,
    @location(1) n: vec3f,
    @location(2) absorbs: vec4f,
    @location(3) scatters: vec4f,
};

@vertex
fn sheet_vs(c: WetIn) -> WetAt {
    var o: WetAt;
    o.p = c.at;
    o.clip = project(c.at);
    o.n = c.n;
    o.absorbs = c.absorbs;
    o.scatters = c.scatters;
    return o;
}

@fragment
fn sheet_fs(i: WetAt) -> @location(0) vec4f {
    // A film too thin to stand over the grains is damp and not a surface.
    let film = smoothstep(0.0, 3e-4, i.scatters.w);
    if (textureLoad(depth, vec2i(i.clip.xy), 0) > g.lens.z / i.p.z) {
        discard;
    }
    return vec4f(through(i.clip.xy, i.p, i.n, i.absorbs.rgb, i.scatters.rgb, i.absorbs.w, i.scatters.w), film);
}

struct SeaIn {
    @location(0) dir: vec4f,
    @location(1) shape: vec4f,
    @location(2) absorbs: vec4f,
    @location(3) wave: vec4f,
    @location(4) scatters: vec4f,
};

struct SeaAt {
    @builtin(position) clip: vec4f,
    @location(0) ray: vec3f,
    @location(1) @interpolate(flat) dir: vec4f,
    @location(2) @interpolate(flat) shape: vec4f,
    @location(3) @interpolate(flat) absorbs: vec4f,
    @location(4) @interpolate(flat) wave: vec4f,
    @location(5) @interpolate(flat) scatters: vec4f,
};

@vertex
fn sea_vs(@builtin(vertex_index) k: u32, s: SeaIn) -> SeaAt {
    var o: SeaAt;
    let c = CORNER[k];
    o.ray = vec3f(c.x / g.lens.x, c.y / g.lens.y, 1.0);
    o.clip = vec4f(c, 0.5, 1.0);
    o.dir = s.dir;
    o.shape = s.shape;
    o.absorbs = s.absorbs;
    o.wave = s.wave;
    o.scatters = s.scatters;
    return o;
}

@fragment
fn sea_fs(i: SeaAt) -> Out {
    let d = normalize(i.ray);
    let ratio = sqrt(max(1.0 - i.shape.x, 0.0));
    let t = meets(d, i.dir.xyz, ratio, i.shape.x);
    if (t < 0.0) {
        discard;
    }
    let p = d * (t * i.dir.w);
    let first = u32(i.absorbs.w);
    for (var h = first; h < first + u32(i.wave.w); h++) {
        var inside = true;
        for (var k = 4u * h; k < 4u * h + 4u; k++) {
            inside = inside && dot(g.holes[k].xyz, p) + g.holes[k].w > 0.0;
        }
        if (inside) {
            discard;
        }
    }
    // Ground at the very height of the sea is under it, or it would come and go.
    let me = depth_of(p.z) * 1.000002;
    if (textureLoad(depth, vec2i(i.clip.xy), 0) > me) {
        discard;
    }
    var n = normalize(d * t - i.dir.xyz);
    // The waves on it, until a pixel is wider than one.
    let k = length(i.wave.xyz);
    if (k > 0.0) {
        let wide = g.lens.w * t * i.dir.w * k / max(-dot(n, d), 0.05);
        let slope = i.shape.z * cos(dot(i.wave.xyz, p) + i.shape.w) * exp(-wide * wide);
        n = normalize(n - i.wave.xyz / k * slope);
    }
    var o: Out;
    o.colour = vec4f(through(i.clip.xy, p, n, i.absorbs.rgb, i.scatters.rgb, i.shape.y, i.scatters.w), 1.0);
    o.depth = me;
    return o;
}

// ---------------------------------------------------------------------------
// points of light, and things seen through
// ---------------------------------------------------------------------------

struct PuffAt {
    @builtin(position) clip: vec4f,
    @location(0) ray: vec3f,
    @location(1) @interpolate(flat) dir: vec4f,
    @location(2) @interpolate(flat) shape: vec4f,
    @location(3) @interpolate(flat) colour: vec4f,
};

struct PuffIn {
    @location(0) dir: vec4f,
    @location(1) shape: vec4f,
    @location(2) colour: vec4f,
};

@vertex
fn puff_vs(@builtin(vertex_index) k: u32, b: PuffIn) -> PuffAt {
    var o: PuffAt;
    let least = select(1.0, 2.2, b.shape.z > 0.0) * g.lens.w;
    // A crowd has no edge: it thins away over twice the size it is said to be.
    let ratio = max(min(b.shape.x * select(1.0, 2.0, b.shape.z > 0.0), 0.999), select(least, 1.1 * g.lens.w, b.shape.z < 0.0));
    let p = card(k, b.dir.xyz, ratio, ratio / sqrt(1.0 - ratio * ratio));
    o.ray = p;
    o.clip = hold(p);
    o.dir = b.dir;
    o.shape = vec4f(ratio, b.shape.yzw);
    o.colour = b.colour;
    return o;
}

@fragment
fn puff_fs(i: PuffAt) -> @location(0) vec4f {
    let d = normalize(i.ray);
    let miss = length(i.dir.xyz - d * dot(d, i.dir.xyz)) / i.shape.x;
    if (miss > 1.0 && i.shape.x < 0.99) {
        discard;
    }
    let at = vec2i(i.clip.xy);
    let nearest = max(textureLoad(depth, at, 0), textureLoad(wet, at, 0));
    if (nearest > depth_of(i.dir.w * max(d.z, 1e-6))) {
        discard;
    }
    let body = max(1.0 - miss * miss, 0.0);
    if (i.shape.z < 0.0) {
        // A drop: its surface, and through it.
        let ray = dot(d, i.dir.xyz);
        let half = i.shape.x * sqrt(body);
        let into = d * max(ray - half, 0.0);
        let n = normalize(into - i.dir.xyz);
        let index = i.colour.w;
        let r0 = pow((index - 1.0) / (index + 1.0), 2.0);
        let turned = r0 + (1.0 - r0) * pow(1.0 - clamp(-dot(d, n), 0.0, 1.0), 5.0);
        let l = g.light.xyz;
        let glint = pow(max(dot(n, normalize(l - d)), 0.0), 900.0) * 8.0;
        let hidden = 1.0 - exp(-i.shape.y * sqrt(body));
        let sun = max(dot(n, l), 0.0) + g.colour.w;
        if (i.shape.w > 0.0) {
            // In at the front, across, and out at the back.
            let inside = refract(d, n, 1.0 / index);
            let chord = -2.0 * i.shape.x * dot(inside, n);
            let back = into + inside * chord;
            let m = normalize(back - i.dir.xyz);
            let onward = refract(inside, -m, index);
            let hit = follow(back * i.dir.w, onward, 1e6 * i.dir.w, 256.0);
            let seen = textureLoad(behind, clamp(vec2i(hit.at), vec2i(0), vec2i(g.size.xy) - 1), 0).rgb;
            let lost = 1.0 - exp(-i.shape.y * chord / (2.0 * i.shape.x));
            let lit_up = i.colour.rgb * g.colour.rgb * sun * lost;
            // As much is turned back going out as coming in.
            let on = (seen * (1.0 - lost) * (1.0 - turned) + lit_up) * (1.0 - turned);
            return vec4f((g.sky.rgb + g.colour.rgb * glint) * turned + on, 1.0);
        }
        return vec4f((g.sky.rgb + g.colour.rgb * glint) * turned + i.colour.rgb * g.colour.rgb * sun * hidden * (1.0 - turned), turned + hidden * (1.0 - turned));
    }
    if (i.shape.z > 0.0) {
        return vec4f(i.colour.rgb * body * body * body, 0.0);
    }
    let hidden = 1.0 - exp(-i.shape.y * 2.0 * body * sqrt(body));
    return vec4f(i.colour.rgb * hidden, hidden);
}

// ---------------------------------------------------------------------------
// air
// ---------------------------------------------------------------------------

struct AirIn {
    @location(0) dir: vec4f,
    @location(1) shape: vec4f,
    @location(2) scatters: vec4f,
};

struct AirAt {
    @builtin(position) clip: vec4f,
    @location(0) ray: vec3f,
    @location(1) @interpolate(flat) dir: vec4f,
    @location(2) @interpolate(flat) shape: vec4f,
    @location(3) @interpolate(flat) scatters: vec4f,
};

@vertex
fn air_vs(@builtin(vertex_index) k: u32, a: AirIn) -> AirAt {
    var o: AirAt;
    let c = CORNER[k];
    o.ray = vec3f(c.x / g.lens.x, c.y / g.lens.y, 1.0);
    o.clip = vec4f(c, 0.5, 1.0);
    o.dir = a.dir;
    o.shape = a.shape;
    o.scatters = a.scatters;
    return o;
}

// Light scattered more than once, over what is scattered once: a guess, and
// nothing else about the air is.
const SKY: f32 = 1.5;

// How much air there is on the way to the light from a height, in heights'
// worth of what is there: Kasten and Young's, which knows the ground is round.
fn slant(c: f32) -> f32 {
    let z = degrees(acos(clamp(c, 0.0, 1.0)));
    return 1.0 / (max(c, 0.0) + 0.15 * pow(93.885 - z, -1.253));
}

// What the air along a ray sends this way, and how much it lets by of what is
// behind it. `down` is the way to the middle of the world, `outward` how far that
// is, `over` how high over the bottom of the air the ray begins.
fn air_along(down: vec3f, outward: f32, base: f32, over: f32, h: f32, scatters: vec3f, d: vec3f, far: f32) -> vec4f {
    let clear = vec4f(0, 0, 0, 1);
    let rise = -dot(d, down);
    // In and out of the top of it.
    let top = base + 12.0 * h;
    let c = (over - 12.0 * h) * (outward + top);
    let b = outward * rise;
    let miss = outward * sqrt(max(1.0 - rise * rise, 0.0));
    if (miss > top) {
        return clear;
    }
    let s = sqrt((top - miss) * (top + miss));
    var start = 0.0;
    if (c > 0.0) {
        if (b > 0.0) {
            return clear;
        }
        start = -b - s;
    }
    let end = min(far, -b + s);
    if (end <= start) {
        return clear;
    }
    // Steps that crowd where the ray is lowest are not worth it at this many.
    let n = 32.0;
    var seen = vec3f(0);
    var through = vec3f(1);
    let l = g.light.xyz;
    let mu = dot(d, l);
    let phase = 0.1875 * (1.0 + mu * mu);
    var t = start;
    for (var k = 0.0; k < n; k += 1.0) {
        // Finer near the camera, and even from far off.
        let x0 = k / n;
        let x1 = (k + 1.0) / n;
        let span = end - start;
        let e = select(1.0, 2.0, c <= 0.0);
        let step = span * (pow(x1, e) - pow(x0, e));
        let q = t + 0.5 * step;
        t += step;
        let up = over + q * (2.0 * outward * rise + q) / (outward + sqrt(outward * outward + q * (2.0 * outward * rise + q)));
        let dens = exp(-max(up, 0.0) / h);
        let part = scatters * dens * step;
        let r = base + max(up, 0.0);
        let sunward = (dot(-down, l) * outward + q * mu) / r;
        // In the world's own shadow, below its edge as seen from up there.
        let edge = -sqrt(max(1.0 - (base / r) * (base / r), 0.0));
        let day = smoothstep(edge - 0.01, edge + 0.01, sunward);
        let way = exp(-scatters * dens * h * slant(sunward));
        let gone = exp(-part);
        seen += through * (1.0 - gone) * way * day * phase * SKY;
        through *= gone;
    }
    return vec4f(seen * g.colour.rgb, dot(through, vec3f(0.3333)));
}

@fragment
fn air_fs(i: AirAt) -> @location(0) vec4f {
    let d = normalize(i.ray);
    let at = vec2i(i.clip.xy);
    let nearest = max(textureLoad(depth, at, 0), textureLoad(wet, at, 0));
    var end = 1e30;
    if (nearest > 0.0) {
        end = g.lens.z / nearest / max(d.z, 1e-6);
    }
    return air_along(i.dir.xyz, i.dir.w, i.shape.x, i.shape.y, i.shape.z, i.scatters.rgb, d, end);
}

// ---------------------------------------------------------------------------
// a young star's disc
// ---------------------------------------------------------------------------

struct Disc {
    // its middle, and the inner edge, metres; its own axes, the last up out of it; its
    // outer edge; and the thinnest and thickest it lies, over the distance
    at: vec4f,
    x: vec4f,
    y: vec4f,
    z: vec4f,
    // the star's light at a metre; and where the tables begin
    light: vec4f,
};

@group(2) @binding(0) var<uniform> disc: Disc;
@group(2) @binding(1) var pieces: texture_2d<f32>;
@group(2) @binding(2) var shade: texture_2d<f32>;

// `disc.rs`'s
const DISC_ROWS: i32 = 4;
const DISC_STEEPEST: f32 = 1.0;

struct DiscAt {
    @builtin(position) clip: vec4f,
    @location(0) ray: vec3f,
};

@vertex
fn disc_vs(@builtin(vertex_index) k: u32) -> DiscAt {
    var o: DiscAt;
    let c = CORNER[k];
    o.ray = vec3f(c.x / g.lens.x, c.y / g.lens.y, 1.0);
    o.clip = vec4f(c, 0.5, 1.0);
    return o;
}

// The tables' row for a distance from the middle, or none.
fn disc_ring(r: f32) -> i32 {
    if (r < disc.at.w || r > disc.x.w) {
        return -1;
    }
    let n = f32(textureDimensions(shade).y);
    return i32(clamp(n * log(r / disc.light.w) / log(disc.x.w / disc.light.w), 0.0, n - 1.0));
}

// What is said of a piece: `row` of the four there are.
fn disc_piece(ring: i32, round: f32, row: i32) -> vec4f {
    let n = i32(textureDimensions(pieces).x);
    let y = ring * DISC_ROWS + row;
    if (n == 1) {
        return textureLoad(pieces, vec2i(0, y), 0);
    }
    let a = round * f32(n) - 0.5;
    let k = i32(floor(a));
    let one = textureLoad(pieces, vec2i((k + n) % n, y), 0);
    let two = textureLoad(pieces, vec2i((k + 1) % n, y), 0);
    var m = mix(one, two, a - f32(k));
    if (one.w == 0.0 || two.w == 0.0) {
        m.w = max(one.w, two.w);
    }
    return m;
}

fn layer(z: f32, h: f32) -> f32 {
    if (h <= 0.0) {
        return 0.0;
    }
    let x = z / h;
    return 0.39894228 / h * exp(-0.5 * x * x);
}

// How far up or down to go at a time through a layer `h` thick, from `z`: what is over
// a place there falls by the same share for each step, and past six of it is nothing.
fn stride(z: f32, h: f32) -> f32 {
    if (h <= 0.0) {
        return 1e30;
    }
    let x = z / h;
    return select(0.45 * h / (1.0 + x), max(z - 5.9 * h, 0.05 * h), x > 6.0);
}

@fragment
fn disc_fs(i: DiscAt) -> @location(0) vec4f {
    let clear = vec4f(0, 0, 0, 1);
    let ray = normalize(i.ray);
    let nearest = max(textureLoad(depth, vec2i(i.clip.xy), 0), textureLoad(wet, vec2i(i.clip.xy), 0));
    let c = -disc.at.xyz;
    let o = vec3f(dot(c, disc.x.xyz), dot(c, disc.y.xyz), dot(c, disc.z.xyz));
    let d = vec3f(dot(ray, disc.x.xyz), dot(ray, disc.y.xyz), dot(ray, disc.z.xyz));
    let outer = disc.x.w;
    // In and out of a box round it: a drum five times as high as it is thick.
    let top = 5.0 * disc.z.w * outer;
    var start = 0.0;
    var end = 1e30;
    if (nearest > 0.0) {
        end = g.lens.z / nearest / max(ray.z, 1e-6);
    }
    let rise = select(d.z, select(-1e-12, 1e-12, d.z >= 0.0), abs(d.z) < 1e-12);
    let t0 = (-top - o.z) / rise;
    let t1 = (top - o.z) / rise;
    start = max(start, min(t0, t1));
    end = min(end, max(t0, t1));
    let a = dot(d.xy, d.xy);
    if (a > 1e-12) {
        // By how near it goes, for the square of a far camera's distance has no room.
        let mid = -dot(o.xy, d.xy) / a;
        let miss = length(o.xy + d.xy * mid);
        if (miss >= outer) {
            return clear;
        }
        let half = sqrt((outer - miss) * (outer + miss) / a);
        start = max(start, mid - half);
        end = min(end, mid + half);
    }
    if (end <= start) {
        return clear;
    }
    var seen = vec3f(0);
    var through = vec3f(1);
    var t = start;
    let slopes = i32(textureDimensions(shade).x);
    // A ray that skims the inner disc has some hundreds of layers to go through; any other is out long before.
    for (var k = 0; k < 1000; k++) {
        if (t >= end) {
            break;
        }
        // As far at a time as things stay much the same: a share of the distance to the
        // middle, and up through each layer of what it falls away over at that height.
        var p = o + d * t;
        var r = length(p.xy);
        var step = 0.1 * max(length(p), disc.light.w);
        let here = disc_ring(r);
        var high = vec2f(max(r, disc.light.w) * disc.y.w);
        if (here >= 0) {
            let round = fract(atan2(p.y, p.x) / 6.2831853 + 1.0);
            high = vec2f(disc_piece(here, round, 0).w, disc_piece(here, round, 2).w);
        }
        step = min(step, min(stride(abs(p.z), high.x), stride(abs(p.z), high.y)) / abs(rise));
        step = min(max(step, 1e-4 * r), end - t);
        if (k == 0) {
            // Each dot of the screen from a place of its own, or the steps would be seen.
            step *= fract(52.982919 * fract(dot(i.clip.xy, vec2f(0.06711056, 0.00583715))));
        }
        p = o + d * (t + 0.5 * step);
        t += step;
        r = length(p.xy);
        let ring = disc_ring(r);
        if (ring < 0) {
            continue;
        }
        let round = fract(atan2(p.y, p.x) / 6.2831853 + 1.0);
        let grains = disc_piece(ring, round, 0);
        let gas = disc_piece(ring, round, 2);
        let of_grains = layer(p.z, grains.w) * step;
        let sends = grains.rgb * of_grains + gas.rgb * layer(p.z, gas.w) * step;
        let takes = disc_piece(ring, round, 1).rgb * of_grains;
        let stops = sends + takes;
        if (max(stops.r, max(stops.g, stops.b)) < 1e-7) {
            continue;
        }
        // The star's light, along its own slope.
        let x = sqrt(min(abs(p.z) / max(r, 1.0) / DISC_STEEPEST, 1.0)) * f32(slopes - 1);
        let j = min(i32(x), slopes - 2);
        let way = mix(textureLoad(shade, vec2i(j, ring), 0).rgb, textureLoad(shade, vec2i(j + 1, ring), 0).rgb, x - f32(j));
        let far = length(p);
        let lit = disc.light.rgb / far / far * exp(-way);
        // A wall sends back over half a round what this sends over a whole one.
        let source = (sends * lit * 0.25 * SKY + takes * disc_piece(ring, round, 3).rgb) / max(stops, vec3f(1e-20));
        let gone = exp(-stops);
        seen += through * (1.0 - gone) * source;
        through *= gone;
        if (max(through.r, max(through.g, through.b)) < 0.002) {
            break;
        }
    }
    return vec4f(seen, dot(through, vec3f(0.3333)));
}

// ---------------------------------------------------------------------------
// under water
// ---------------------------------------------------------------------------

@vertex
fn under_vs(@builtin(vertex_index) k: u32) -> @builtin(position) vec4f {
    return vec4f(CORNER[k], 0.5, 1.0);
}

// `(1 - e^-x) / x`
fn share(x: vec3f) -> vec3f {
    return select((1.0 - exp(-x)) / x, 1.0 - 0.5 * x, abs(x) < vec3f(1e-3));
}

// How much light there is from above to go round, straight on.
fn daylight() -> f32 {
    return max(dot(g.water.xyz, g.light.xyz), 0.0) + g.colour.w;
}

// What water sends this way along `path` metres of it, from a place with `left` of
// the light and `rise` the way up of the ray. What is higher has more light on it.
fn cloud(path: f32, left: vec3f, rise: f32) -> vec3f {
    let e = g.absorbs.rgb + g.scatters.rgb;
    let x = (e - e * g.left.w * rise) * path;
    return 0.5 * g.scatters.rgb * g.colour.rgb * daylight() * left * path * share(x);
}

// Everything, looked at from inside water whose surface is flat as far as can be
// seen: what is in it, and up through the surface, what is over it.
@fragment
fn under_fs(@builtin(position) clip: vec4f) -> @location(0) vec4f {
    let px = vec2i(clip.xy);
    let d = normalize(vec3f((2.0 * clip.x / g.size.x - 1.0) / g.lens.x, (1.0 - 2.0 * clip.y / g.size.y) / g.lens.y, 1.0));
    let up = g.water.xyz;
    let over = g.water.w;
    let index = g.absorbs.w;
    let e = g.absorbs.rgb + g.scatters.rgb;
    // How much of the light is gone for each metre further down.
    let sunk = e * g.left.w;
    let rise = dot(d, up);
    let solid = textureLoad(depth, px, 0);
    let stop = select(1e12, g.lens.z / max(solid, 1e-37) / max(d.z, 1e-6), solid > 0.0);
    var out = 1e12;
    if (rise > 1e-7) {
        out = over / rise;
    }
    if (stop <= out) {
        // As dark as it is wet, as from above.
        var c = textureLoad(behind, px, 0).rgb;
        let turned = 1.0 - 1.0 / (index * index) * 0.92;
        c *= (1.0 - turned) / (1.0 - turned * clamp(c, vec3f(0), vec3f(0.95)));
        let there = g.left.rgb * exp(min(sunk * rise * stop, vec3f(50.0)));
        return vec4f(c * there * exp(-e * stop) + cloud(stop, g.left.rgb, rise), 1.0);
    }
    if (rise <= 1e-7) {
        return vec4f(cloud(1e9, g.left.rgb, rise), 1.0);
    }
    // The surface, from under it.
    let p = d * out;
    var n = up;
    let k = length(g.wave.xyz);
    if (k > 0.0) {
        let wide = g.lens.w * out * k / max(rise, 0.05);
        n = normalize(n - g.wave.xyz / k * g.wave.w * cos(dot(g.wave.xyz, p) + g.air_shape.w) * exp(-wide * wide));
    }
    let ci = max(dot(d, n), 1e-4);
    let s2 = index * index * (1.0 - ci * ci);
    // What it mirrors: the water under it, and the bed at the bottom of that.
    let top = vec3f(1.0);
    let fall = g.bed.w / max(ci, 0.02);
    var mirror = cloud(fall, top, -ci) + g.bed.rgb * g.colour.rgb * daylight() * exp(-(e / max(ci, 0.02) + sunk) * g.bed.w);
    var c = mirror;
    if (s2 < 1.0) {
        let co = sqrt(1.0 - s2);
        let bent = normalize(d * index + n * (co - index * ci));
        let rs = (index * ci - co) / (index * ci + co);
        let rp = (ci - index * co) / (ci + index * co);
        let turned = 0.5 * (rs * rs + rp * rp);
        // What is there in the way the ray goes on, if that is on the screen: as
        // far off as what is straight on, or as far as can be.
        // What is off it is not known, and is taken to be the dark there is where
        // there is nothing (`Renderer::draw`).
        var beyond = vec3f(0.0012, 0.0014, 0.002);
        var end = 1e30;
        let guess = select(1e12, max(stop - out, 0.0), solid > 0.0);
        let q = p + bent * guess;
        if (q.z > 0.0) {
            let to = vec2f(q.x, q.y) / q.z * g.lens.xy;
            if (max(abs(to.x), abs(to.y)) < 1.0) {
                let at = vec2i((vec2f(to.x, -to.y) * 0.5 + 0.5) * g.size.xy);
                let there = textureLoad(depth, at, 0);
                let way = normalize(vec3f(to / g.lens.xy, 1.0));
                let far = g.lens.z / max(there, 1e-37) / way.z;
                if (there == 0.0) {
                    beyond = textureLoad(behind, at, 0).rgb;
                } else if (far * dot(way, up) > over) {
                    beyond = textureLoad(behind, at, 0).rgb;
                    end = max(far - out, 0.0);
                }
            }
        }
        if (g.air_shape.z > 0.0) {
            let a = air_along(g.air.xyz, g.air.w, g.air_shape.x, max(g.air_shape.y, 0.0), g.air_shape.z, g.air_scatters.rgb, bent, end);
            beyond = beyond * a.w + a.rgb;
        }
        c = mix(beyond, mirror, turned);
    }
    return vec4f(c * exp(-e * out) + cloud(out, g.left.rgb, rise), 1.0);
}

// ---------------------------------------------------------------------------
// to the screen
// ---------------------------------------------------------------------------

struct Flat {
    @builtin(position) clip: vec4f,
    @location(0) uv: vec2f,
};

@group(0) @binding(0) var picture: texture_2d<f32>;
@group(0) @binding(1) var smooth_: sampler;
@group(0) @binding(2) var words: texture_2d<f32>;
@group(0) @binding(3) var<uniform> screen: vec4f;

@vertex
fn flat_vs(@builtin(vertex_index) k: u32) -> Flat {
    var o: Flat;
    let c = CORNER[k];
    o.clip = vec4f(c, 0, 1);
    o.uv = vec2f(0.5 + 0.5 * c.x, 0.5 - 0.5 * c.y);
    return o;
}

fn tone(c: vec3f) -> vec3f {
    let m = max(max(c.r, c.g), max(c.b, 1e-9)) * 1.15;
    // Bright things go to white and keep their colour on the way there.
    let k = (1.0 - exp(-m)) / m * 1.15;
    let out = c * k;
    return mix(out, vec3f(1.0), smoothstep(6.0, 400.0, m) * 0.55);
}

fn encode(c: vec3f) -> vec3f {
    return select(1.055 * pow(c, vec3f(1.0 / 2.4)) - 0.055, 12.92 * c, c <= vec3f(0.0031308));
}

@fragment
fn tone_fs(i: Flat) -> @location(0) vec4f {
    // Four looks a pixel: the picture is drawn finer than the screen.
    let o = 0.25 / screen.xy;
    var c = vec3f(0);
    for (var k = 0; k < 4; k++) {
        let s = vec2f(f32(k & 1) * 2.0 - 1.0, f32(k >> 1u) * 2.0 - 1.0);
        c += tone(textureSampleLevel(picture, smooth_, i.uv + s * o, 0.0).rgb * screen.w);
    }
    c *= 0.25;
    let w = vec2i(textureDimensions(words));
    let at = vec2i(i.clip.xy);
    if (at.x < w.x && at.y < w.y) {
        let t = textureLoad(words, at, 0);
        c = c * (1.0 - t.a) + t.rgb;
    }
    c = clamp(c, vec3f(0), vec3f(1));
    if (screen.z > 0.0) {
        c = encode(c);
    }
    return vec4f(c, 1.0);
}
