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

// What is seen of a water surface at `p` (metres), over what is behind it.
fn through(at: vec2f, p: vec3f, normal: vec3f, absorbs: vec3f, scatters: vec3f, index: f32) -> vec3f {
    let unit = max(p.z, 1e-30);
    let q = p / unit;
    let d = normalize(q);
    var n = normalize(normal);
    if (dot(n, d) > 0.0) {
        n = -n;
    }
    let px = vec2i(at);
    let under = textureLoad(depth, px, 0);
    // How much water the ray goes through before it meets something: to where
    // the ground is, along a ray bent down by the surface.
    var path = 1e9;
    if (under > 0.0) {
        path = max(g.lens.z / under - p.z, 0.0) / max(d.z, 1e-3);
    }
    let bent = refract(d, n, 1.0 / index);
    let steep = max(dot(-n, d), 0.02);
    path *= steep / max(dot(-n, bent), 0.02);
    // The ground is seen a little aside from where it is, by what the ray turns.
    let aside = (bent - d) * path;
    let to = px + vec2i(vec2f(aside.x, -aside.y) / max(p.z, 1e-30) * 0.5 * g.size.xy * g.lens.xy);
    let limit = vec2i(g.size.xy) - 1;
    let seen = clamp(to, vec2i(0), limit);
    var bed = textureLoad(behind, seen, 0).rgb;
    if (textureLoad(depth, seen, 0) > g.lens.z / unit) {
        bed = textureLoad(behind, px, 0).rgb;
    }
    // What is wet is darker: about half of what a bed sends up through a surface
    // is turned back down to it, and it takes its share again.
    let turned = 1.0 - 1.0 / (index * index) * 0.92;
    bed *= (1.0 - turned) / (1.0 - turned * clamp(bed, vec3f(0), vec3f(0.95)));
    let kept = exp(-(absorbs + scatters) * path);
    let far = min(g.light.w / unit, 1e12);
    let l = normalize(g.light.xyz * far - q);
    let sun = max(dot(n, l), 0.0) + g.colour.w;
    let cloudy = 0.5 * scatters / (absorbs + scatters) * g.colour.rgb * sun;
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
    return vec4f(through(i.clip.xy, i.p, i.n, i.absorbs.rgb, i.scatters.rgb, i.absorbs.w), film);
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
    o.colour = vec4f(through(i.clip.xy, p, n, i.absorbs.rgb, i.scatters.rgb, i.shape.y), 1.0);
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
    let ratio = max(min(b.shape.x * select(1.0, 2.0, b.shape.z > 0.0), 0.999), least);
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

@fragment
fn air_fs(i: AirAt) -> @location(0) vec4f {
    let d = normalize(i.ray);
    let base = i.shape.x;
    let over = i.shape.y;
    let h = i.shape.z;
    let rise = -dot(d, i.dir.xyz);
    let outward = i.dir.w;
    let at = vec2i(i.clip.xy);
    let nearest = max(textureLoad(depth, at, 0), textureLoad(wet, at, 0));
    var end = 1e30;
    if (nearest > 0.0) {
        end = g.lens.z / nearest / max(d.z, 1e-6);
    }
    // In and out of the top of it.
    let top = base + 12.0 * h;
    let c = (over - 12.0 * h) * (outward + top);
    let b = outward * rise;
    let miss = outward * sqrt(max(1.0 - rise * rise, 0.0));
    if (miss > top) {
        discard;
    }
    let s = sqrt((top - miss) * (top + miss));
    var start = 0.0;
    if (c > 0.0) {
        if (b > 0.0) {
            discard;
        }
        start = -b - s;
    }
    end = min(end, -b + s);
    if (end <= start) {
        discard;
    }
    // Steps that crowd where the ray is lowest are not worth it at this many.
    let n = 32.0;
    var seen = vec3f(0);
    var through = vec3f(1);
    let l = g.light.xyz;
    let mu = dot(d, l);
    let phase = 0.1875 * (1.0 + mu * mu);
    let near = min(end - start, 30.0 * h);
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
        let part = i.scatters.rgb * dens * step;
        let r = base + max(up, 0.0);
        let sunward = (dot(-i.dir.xyz, l) * outward + q * mu) / r;
        // In the world's own shadow, below its edge as seen from up there.
        let edge = -sqrt(max(1.0 - (base / r) * (base / r), 0.0));
        let day = smoothstep(edge - 0.01, edge + 0.01, sunward);
        let way = exp(-i.scatters.rgb * dens * h * slant(sunward));
        let gone = exp(-part);
        seen += through * (1.0 - gone) * way * day * phase * SKY;
        through *= gone;
    }
    return vec4f(seen * g.colour.rgb, dot(through, vec3f(0.3333)));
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
