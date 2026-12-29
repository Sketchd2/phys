//! The functions on a grid against a density matrix's factor or against each other, on the
//! card in **double**: the density at the points, with its gradient or without; the
//! functions moving with their atoms against a potential's slopes; and a potential's whole
//! matrix. The forces ask it (`electrons::gradient`, `electrons::linear::box_coulomb`) and
//! so does a solve, whose energy is taken of its full grids' densities
//! (`electrons::linear::follow`).
//!
//! **A chunk of the grid at a time**, as `matrix.rs`: some thousands of points against
//! every function any of them sees, in dense arrays with nothing where a batch has none.
//! A batch at a time, as this was first, single precision was hardly faster than double
//! on a card that makes singles 25 times faster (6.6 s for 9.1, the density at
//! 920,537 points on the owner's RTX 2060): 128 points are too few to fill a card, and each
//! dispatch waited for the last to leave it empty. By chunks that density took 1.7 s.
//!
//! Double because what is asked is no change of anything: in single eight waters' forces
//! were 6.4e-7 Ha/bohr out, and with only the functions moving in single 1.1e-7, for an aim
//! of 1e-7; and a density's rounding is in the energy itself.
//!
//! With `PHYS_PROFILE` the card's own clock is read round each part.

use crate::matrix::with_its_transpose;
use phys::electrons::basis::{component_scale, components, Basis};
use phys::electrons::gradient::{Moving, PointForces};
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::xc::AtPoints;
use phys::electrons::scf::Batches;
use std::sync::{Arc, Mutex, OnceLock};
use wgpu::util::DeviceExt;

/// Bytes of a chunk's functions, and of its shells' slopes, at most.
const ROOM: u64 = 1 << 27;

/// The most the factor against the functions at all the points may take on the card.
const HELD: u64 = 1 << 30;

/// A chunk's points and functions are padded to these, as the shaders take them.
const POINTS: usize = 32;
const FUNCS: usize = 64;

/// A place among a chunk's functions that holds none.
const NONE: u32 = u32::MAX;

/// The highest angular momentum there is a shader for.
const MOST_L: usize = 6;

#[repr(C)]
#[derive(Clone, Copy, Default, bytemuck::Pod, bytemuck::Zeroable)]
struct Params {
    first: u32,
    points: u32,
    funcs: u32,
    shells: u32,
    func0: u32,
    point0: u32,
    held0: u32,
    r: u32,
    part: u32,
    gradient: u32,
    order: u32,
    spare: u32,
}

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Cell {
    batch: u32,
    func: u32,
    shell: u32,
    image0: u32,
    images: u32,
    prim0: u32,
    prims: u32,
    name: u32,
}

/// Pipelines that take the same buffers, so that one group of them serves all.
struct Family {
    label: &'static str,
    groups: wgpu::BindGroupLayout,
    layout: wgpu::PipelineLayout,
}

/// The functions' shaders of each angular momentum, without slopes and with, compiled
/// when first asked for: seven of each, and most grids want three.
type ByL = [[OnceLock<wgpu::ComputePipeline>; MOST_L + 1]; 2];

/// The shaders, and the room a chunk is made in.
pub(crate) struct Double {
    pub(crate) device: wgpu::Device,
    pub(crate) queue: wgpu::Queue,
    values: (Family, ByL),
    moving: (Family, ByL),
    project: (Family, wgpu::ComputePipeline),
    /// The density and its gradient, and what the factor meets for the functions moving.
    held: (Family, [wgpu::ComputePipeline; 2]),
    /// By shell and by point.
    sums: (Family, [wgpu::ComputePipeline; 2]),
    /// The weighted functions, and the tiles.
    matrix: (Family, [wgpu::ComputePipeline; 2]),
    room: u64,
    rooms: OnceLock<(wgpu::Buffer, wgpu::Buffer)>,
    /// Seconds of a tick of the card's clock, where it is to be read.
    tick: Option<f64>,
    /// One grid's work at a time: a solve asks from two threads.
    turn: Mutex<()>,
}

/// The components of angular momentum `l` in the shaders' words.
struct Written {
    l: usize,
    /// Powers of x, y and z, and scale.
    of: Vec<([usize; 3], f64)>,
}

const AXES: [char; 3] = ['x', 'y', 'z'];

impl Written {
    fn new(l: usize) -> Written {
        Written { l, of: components(l).iter().map(|c| (*c, component_scale(l, *c))).collect() }
    }

    /// The powers above the first, as [`Written::product`] names them.
    fn powers(&self) -> String {
        AXES.iter().flat_map(|x| (2..=self.l).map(move |n| format!("let {x}{n} = {} * d.{x};\n", Written::power(*x, n - 1)))).collect()
    }

    fn power(x: char, n: usize) -> String {
        match n {
            0 => "1.0lf".to_string(),
            1 => format!("d.{x}"),
            _ => format!("{x}{n}"),
        }
    }

    /// `x^a y^b z^c` differentiated along each of `by`; `None` where that is nothing.
    fn product(n: &[usize; 3], by: &[usize]) -> Option<String> {
        let (mut n, mut factor) = (*n, 1);
        for &k in by {
            if n[k] == 0 {
                return None;
            }
            factor *= n[k];
            n[k] -= 1;
        }
        let mut out = format!("{factor}.0lf");
        for (x, n) in AXES.into_iter().zip(n).filter(|(_, n)| *n > 0) {
            out += &format!(" * {}", Written::power(x, n));
        }
        Some(out)
    }
}

/// Between two directions of `double.rs`'s second slopes, which of the six.
const PAIRS: [[usize; 2]; 6] = [[0, 0], [1, 1], [2, 2], [0, 1], [0, 2], [1, 2]];

/// `double_cells.wgsl` for angular momentum `l`, its components written out: their values,
/// and with `gradient` their slopes.
fn values_source(l: usize, gradient: bool) -> String {
    let w = Written::new(l);
    let (mut start, mut each, mut end) = (String::new(), w.powers(), String::new());
    if gradient {
        each += "let turn = drad * d;\n";
    }
    for (i, (n, scale)) in w.of.iter().enumerate() {
        start += &format!("var v{i} = 0.0lf;\n");
        each += &format!("let a{i} = {};\nv{i} = v{i} + rad * a{i};\n", Written::product(n, &[]).expect("itself"));
        end += &format!("f[(c.func + {i}u) * b.points + p] = {scale:e}lf * v{i};\n");
        if gradient {
            for (k, x) in AXES.iter().enumerate() {
                start += &format!("var v{i}{x} = 0.0lf;\n");
                each += &format!("v{i}{x} = v{i}{x} + turn.{x} * a{i}{};\n", Written::product(n, &[k]).map_or(String::new(), |s| format!(" + rad * ({s})")));
                end += &format!("f[({}u * b.funcs + c.func + {i}u) * b.points + p] = {scale:e}lf * v{i}{x};\n", k + 1);
            }
        }
    }
    // Slopes bring the exponents up from the exponential.
    let (most, slope) = if gradient { ("60.0lf", "drad = drad - 2.0lf * e.x * v;") } else { ("40.0lf", "") };
    include_str!("double_cells.wgsl")
        .replace("//BINDINGS", "@group(0) @binding(7) var<storage, read_write> f: array<f64>;")
        .replace("//MOST", most)
        .replace("//START", &start)
        .replace("//SLOPE", slope)
        .replace("//EACH", &each)
        .replace("//END", &end)
}

/// `double_cells.wgsl` for angular momentum `l`, its components written out: a shell moving
/// with its atom, `sum_i x_i v grad phi_i` with `x = D phi` made from the factor, and with
/// `gradient` `sum_i z_i d_k phi_i + x_i d_k (w . grad phi_i)`, `z = D (v phi + w . grad phi)`.
fn moving_source(l: usize, gradient: bool) -> String {
    let w = Written::new(l);
    let (mut start, mut each) = (String::new(), w.powers());
    start += if gradient {
        "let s = vec4<f64>(weights[(b.point0 + p) * 4u], weights[(b.point0 + p) * 4u + 1u], weights[(b.point0 + p) * 4u + 2u], weights[(b.point0 + p) * 4u + 3u]);\nlet w = s.yzw;\n"
    } else {
        "let v = weights[b.point0 + p];\nif (v == 0.0lf) { return; }\n"
    };
    // The factor's rows against its products with the functions, and with `gradient`
    // against what `against` made of those.
    let kinds: &[(&str, &str)] = if gradient { &[("x", "h"), ("z", "u")] } else { &[("x", "h")] };
    let many = w.of.len();
    for (x, _) in kinds {
        (0..many).for_each(|i| start += &format!("var {x}of{i} = 0.0lf;\n"));
    }
    start += "for (var e = 0u; e < b.r; e = e + 1u) {\nlet h = held[b.held0 + p * b.r + e];\n";
    if gradient {
        start += "let u = held[b.held0 + (b.points + p) * b.r + e];\n";
    }
    for i in 0..many {
        start += &format!("let l{i} = factor[(c.name + {i}u) * b.r + e];\n");
        kinds.iter().for_each(|(x, h)| start += &format!("{x}of{i} = {x}of{i} + l{i} * {h};\n"));
    }
    start += "}\nvar out = vec3<f64>(0.0lf, 0.0lf, 0.0lf);\n";
    for (i, (_, scale)) in w.of.iter().enumerate() {
        kinds.iter().for_each(|(x, _)| start += &format!("{x}of{i} = {x}of{i} * {scale:e}lf;\n"));
    }
    // The components' angular parts and their slopes, each times its number.
    for (x, _) in kinds {
        each += &format!("var {x}a = 0.0lf;\nvar {x}g = vec3<f64>(0.0lf, 0.0lf, 0.0lf);\n");
        for (i, (n, _)) in w.of.iter().enumerate() {
            each += &format!("{x}a = {x}a + {x}of{i} * {};\n", Written::product(n, &[]).expect("itself"));
            for (k, axis) in AXES.iter().enumerate() {
                if let Some(s) = Written::product(n, &[k]) {
                    each += &format!("{x}g.{axis} = {x}g.{axis} + {x}of{i} * ({s});\n");
                }
            }
        }
    }
    each += &if gradient {
        let mut bend = String::new();
        for (m, by) in PAIRS.iter().enumerate() {
            bend += &format!("var h{m} = 0.0lf;\n");
            for (i, (n, _)) in w.of.iter().enumerate() {
                if let Some(s) = Written::product(n, by) {
                    bend += &format!("h{m} = h{m} + xof{i} * ({s});\n");
                }
            }
        }
        bend + "let along = dot3(w, d);
out = out + rad * (vec3<f64>(h0 * w.x + h3 * w.y + h4 * w.z, h3 * w.x + h1 * w.y + h5 * w.z, h4 * w.x + h5 * w.y + h2 * w.z) + zg)
    + drad * (along * xg + xa * w + (dot3(w, xg) + za) * d) + (bend * xa * along) * d;\n"
    } else {
        "out = out + rad * xg + (drad * xa) * d;\n".to_string()
    };
    let end = |x: &str| format!("let to = (c.shell * b.points + p) * 3u;\nparts[to] = {x}.x;\nparts[to + 1u] = {x}.y;\nparts[to + 2u] = {x}.z;\n");
    let source = include_str!("double_cells.wgsl")
        .replace("//BINDINGS", "@group(0) @binding(7) var<storage, read> factor: array<f64>;\n@group(0) @binding(8) var<storage, read> held: array<f64>;\n@group(0) @binding(9) var<storage, read> weights: array<f64>;\n@group(0) @binding(10) var<storage, read_write> parts: array<f64>;\n\nfn dot3(x: vec3<f64>, y: vec3<f64>) -> f64 {\n    return x.x * y.x + x.y * y.y + x.z * y.z;\n}")
        .replace("//MOST", if gradient { "60.0lf" } else { "40.0lf" })
        .replace("//START", &start)
        .replace("//SLOPE", if gradient { "drad = drad - 2.0lf * e.x * v;\nbend = bend + 4.0lf * e.x * e.x * v;" } else { "drad = drad - 2.0lf * e.x * v;" })
        .replace("//EACH", &each)
        .replace("//END", &if gradient { end("out") } else { "out = v * out;\n".to_string() + &end("out") });
    if gradient {
        source.replace("        var drad = 0.0lf;", "        var bend = 0.0lf;       // the slope of that over r again\n        var drad = 0.0lf;")
    } else {
        source
    }
}

/// `double_tiles.wgsl` with a thread's 8 x 8 sums written out.
fn tiles_source() -> String {
    let each = |f: &dyn Fn(usize, usize) -> String| (0..16).map(|k| f(k / 2, k % 2)).collect::<Vec<_>>().join("\n");
    let rows: String = (0..8).map(|i| format!("let r{i} = ta[(row + {i}u) * 8u + q];\n")).collect();
    let cols: String = (0..2).map(|j| format!("let c{j} = vec4<f64>({});\n", (0..4).map(|k| format!("tb[(col + {}u) * 8u + q]", 4 * j + k)).collect::<Vec<_>>().join(", "))).collect();
    include_str!("double_tiles.wgsl")
        .replace("//ZERO", &each(&|i, j| format!("var m{i}{j} = vec4<f64>(0.0lf, 0.0lf, 0.0lf, 0.0lf);")))
        .replace("//SUMS", &(rows + &cols + &each(&|i, j| format!("m{i}{j} = m{i}{j} + r{i} * c{j};"))))
        .replace("//PUT", &each(&|i, j| AXES.iter().chain(&['w']).enumerate().map(|(k, x)| format!("put(row0 + row + {i}u, col0 + col + {}u, m{i}{j}.{x});", 4 * j + k)).collect::<Vec<_>>().join("\n")))
}

impl Family {
    /// With `reads` buffers read after the parameters, and `writes` written after those.
    fn new(device: &wgpu::Device, label: &'static str, reads: u32, writes: u32) -> Family {
        // The parameters change from dispatch to dispatch within one submission, so their
        // binding takes an offset.
        let entries: Vec<_> = (0..=reads + writes).map(|i| wgpu::BindGroupLayoutEntry {
            binding: i,
            visibility: wgpu::ShaderStages::COMPUTE,
            ty: wgpu::BindingType::Buffer { ty: if i == 0 { wgpu::BufferBindingType::Uniform } else { wgpu::BufferBindingType::Storage { read_only: i <= reads } }, has_dynamic_offset: i == 0, min_binding_size: None },
            count: None,
        }).collect();
        let groups = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some(label), entries: &entries });
        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some(label), bind_group_layouts: &[Some(&groups)], ..Default::default() });
        Family { label, groups, layout }
    }

    fn pipeline(&self, device: &wgpu::Device, source: &str, entry: &str) -> wgpu::ComputePipeline {
        let source = format!("{}{}{source}", include_str!("double_head.wgsl"), include_str!("double_exp.wgsl"));
        // SAFETY: every index is within what `prepare` sized: cells, batches, points,
        // images and primitives by its own lists, a chunk's functions and slopes by its
        // padded points and its functions and shells, names below the matrix's order.
        // Every loop ends.
        let module = unsafe { device.create_shader_module_trusted(wgpu::ShaderModuleDescriptor { label: Some(self.label), source: wgpu::ShaderSource::Wgsl(source.into()) }, wgpu::ShaderRuntimeChecks::unchecked()) };
        // Every shader fills its workgroup memory before it reads it.
        let options = wgpu::PipelineCompilationOptions { zero_initialize_workgroup_memory: false, ..Default::default() };
        device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some(self.label), layout: Some(&self.layout), module: &module, entry_point: Some(entry), compilation_options: options, cache: None })
    }

    fn group(&self, device: &wgpu::Device, params: &wgpu::Buffer, of: &[&wgpu::Buffer]) -> wgpu::BindGroup {
        let size = std::num::NonZeroU64::new(std::mem::size_of::<Params>() as u64);
        let mut entries = vec![wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding { buffer: params, offset: 0, size }) }];
        entries.extend(of.iter().enumerate().map(|(i, b)| wgpu::BindGroupEntry { binding: i as u32 + 1, resource: b.as_entire_binding() }));
        device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some(self.label), layout: &self.groups, entries: &entries })
    }
}

impl Double {
    /// On a device that has double precision, its chunks within `room` bytes.
    pub(crate) fn new(device: &wgpu::Device, queue: &wgpu::Queue, room: Option<u64>) -> Double {
        let family = |label: &'static str, reads: u32, writes: u32| Family::new(device, label, reads, writes);
        let two = |f: Family, source: &str, entries: [&str; 2]| {
            let made = entries.map(|e| f.pipeline(device, source, e));
            (f, made)
        };
        let project = family("double project", 3, 2);
        let made = project.pipeline(device, include_str!("double_project.wgsl"), "main");
        let limits = device.limits();
        Double {
            device: device.clone(),
            queue: queue.clone(),
            values: (family("double values", 6, 1), Default::default()),
            moving: (family("double moving", 9, 1), Default::default()),
            project: (project, made),
            held: two(family("double density", 1, 2), include_str!("double_density.wgsl"), ["main", "against"]),
            sums: two(family("double sums", 2, 2), include_str!("double_sums.wgsl"), ["by_shell", "by_point"]),
            matrix: two(family("double matrix", 3, 2), &tiles_source(), ["weigh", "tiles"]),
            room: room.unwrap_or(ROOM).min(limits.max_storage_buffer_binding_size as u64).min(limits.max_buffer_size) / 24 * 24,
            rooms: OnceLock::new(),
            tick: (device.features().contains(wgpu::Features::TIMESTAMP_QUERY) && std::env::var_os("PHYS_PROFILE").is_some()).then(|| queue.get_timestamp_period() as f64 * 1e-9),
            turn: Mutex::new(()),
        }
    }

    fn buffer(&self, label: &str, size: u64, usage: wgpu::BufferUsages) -> wgpu::Buffer {
        self.device.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size, usage, mapped_at_creation: false })
    }

    /// Ready for one grid, the functions with their slopes if `gradient`, or `None` if the
    /// card cannot take it.
    pub(crate) fn prepare(card: &Arc<Double>, basis: &Basis, batches: &Batches, n: usize, gradient: bool) -> Option<Box<dyn PointForces + Send>> {
        Double::prepare_ways(card, &[basis], batches, n, gradient)?.pop()
    }

    /// The same for each of `ways`, which differ in the signs of their shells: one set of
    /// lists, and the shells' centres with their signs for each.
    pub(crate) fn prepare_ways(card: &Arc<Double>, ways: &[&Basis], batches: &Batches, n: usize, gradient: bool) -> Option<Vec<Box<dyn PointForces + Send>>> {
        let basis = *ways.first()?;
        crate::matrix::signs_of_ways(ways)?;
        if basis.shells.iter().any(|s| s.l > MOST_L) {
            return None;
        }
        // Numbers to a function at a point, and to a point.
        let wide = if gradient { 4 } else { 1 };
        // Images of one shell share its primitives, each with its own sign.
        let signs: Vec<f64> = basis.shells.iter().map(crate::matrix::sign).collect();
        let mut prims: Vec<[f64; 2]> = Vec::new();
        let mut seen = std::collections::HashMap::new();
        let prim0: Vec<u32> = basis.shells.iter().zip(&signs).map(|(s, by)| {
            let key: Vec<u64> = s.exponents.iter().copied().chain(s.coefficients.iter().map(|c| by * c)).map(f64::to_bits).collect();
            *seen.entry(key).or_insert_with(|| {
                prims.extend(s.exponents.iter().zip(&s.coefficients).map(|(a, c)| [*a, by * c]));
                (prims.len() - s.exponents.len()) as u32
            })
        }).collect();
        let (mut cells, mut images, mut places) = (Vec::<Cell>::new(), Vec::<u32>::new(), Vec::<[u32; 4]>::new());
        let (mut points, mut order, mut named, mut firsts) = (Vec::<[f64; 4]>::new(), Vec::<u32>::new(), Vec::<u32>::new(), Vec::<u32>::new());
        let mut chunks = Vec::new();
        let some: Vec<usize> = (0..batches.batches.len()).filter(|&b| !batches.batches[b].0.is_empty() && !batches.batches[b].2.is_empty()).collect();
        let mut from = 0;
        while from < some.len() {
            // As many batches as the room takes, a function in three at least being the
            // first of a shell where nothing better is known.
            let (mut sees, mut starts, mut deep, mut many, mut shells, mut to) = (vec![false; n], vec![u32::MAX; n], 0, 0, 0, from);
            // One batch's shells as they fall among its functions: first name, images.
            let mut taken: Vec<(usize, Vec<(u32, Vec<usize>)>)> = Vec::new();
            while to < some.len() {
                let b = some[to];
                let (pts, _, fs, of) = &batches.batches[b];
                let of = &of.all();
                let mut slots: Vec<(u32, usize)> = Vec::with_capacity(of.len());
                let mut next = 0;
                for (i, &s) in of.iter().enumerate() {
                    slots.push((batches.slots_of(b).map_or(next, |f| f[i]), s));
                    next += basis.shells[s].size() as u32;
                }
                slots.sort_by_key(|x| x.0);
                let mut here: Vec<(u32, Vec<usize>)> = Vec::new();
                for (slot, s) in slots {
                    match here.last_mut() {
                        Some((last, of)) if *last == slot => of.push(s),
                        _ => here.push((slot, vec![s])),
                    }
                }
                // Different shells in one place would need primitives of their own, and a
                // shell's functions are written one after another.
                if here.iter().any(|(slot, of)| {
                    let sh = &basis.shells[of[0]];
                    of.iter().any(|s| prim0[*s] != prim0[of[0]] || basis.shells[*s].l != sh.l) || (0..sh.size()).any(|c| fs[*slot as usize + c] != fs[*slot as usize] + c)
                }) {
                    return None;
                }
                let more = fs.iter().filter(|f| !sees[**f]).count();
                let new = here.iter().filter(|(slot, _)| starts[fs[*slot as usize]] == u32::MAX).count();
                let deeper = (deep + pts.len()).next_multiple_of(POINTS) as u64;
                let fits = deeper * (many + more).next_multiple_of(FUNCS) as u64 * 8 * wide as u64 <= card.room && deeper * (shells + new) as u64 * 24 <= card.room;
                if !fits {
                    if to == from {
                        return None;
                    }
                    break;
                }
                fs.iter().for_each(|f| sees[*f] = true);
                here.iter().for_each(|(slot, _)| starts[fs[*slot as usize]] = 0);
                (deep, many, shells) = (deep + pts.len(), many + more, shells + new);
                taken.push((b, here));
                to += 1;
            }
            from = to;
            let (point0, func0, shell0) = (order.len(), named.len(), firsts.len());
            let mut place = vec![NONE; n];
            for f in 0..n {
                if sees[f] {
                    place[f] = (named.len() - func0) as u32;
                    named.push(f as u32);
                }
                if starts[f] != u32::MAX {
                    starts[f] = (firsts.len() - shell0) as u32;
                    firsts.push(f as u32);
                }
            }
            named.resize(func0 + many.next_multiple_of(FUNCS), NONE);
            let mut by_l: Vec<Vec<Cell>> = vec![Vec::new(); MOST_L + 1];
            for (b, here) in taken {
                let (pts, _, fs, _) = &batches.batches[b];
                for (slot, of) in here {
                    let (sh, name) = (&basis.shells[of[0]], fs[slot as usize]);
                    by_l[sh.l].push(Cell { batch: places.len() as u32, func: place[name], shell: starts[name], image0: images.len() as u32, images: of.len() as u32, prim0: prim0[of[0]], prims: sh.exponents.len() as u32, name: name as u32 });
                    images.extend(of.iter().map(|s| *s as u32));
                }
                places.push([points.len() as u32, (order.len() - point0) as u32, pts.len() as u32, 0]);
                points.extend(pts.iter().map(|p| [p[0], p[1], p[2], 0.0]));
                order.extend(batches.points_of(b).iter().map(|i| *i as u32));
            }
            order.resize(point0 + deep.next_multiple_of(POINTS), NONE);
            let cells = by_l.into_iter().map(|c| {
                let from = cells.len();
                cells.extend(c);
                from..cells.len()
            }).collect();
            chunks.push(Chunk { points: order.len() - point0, funcs: named.len() - func0, shells, point0, func0, shell0, cells });
        }
        let limits = card.device.limits();
        let fits = |bytes: usize| bytes as u64 <= limits.max_storage_buffer_binding_size as u64 && bytes as u64 <= limits.max_buffer_size;
        if chunks.is_empty() || ![cells.len() * 32, images.len() * 4, points.len() * 32, order.len() * 8 * wide.max(3), (order.len() * wide.max(3) + n * 3) * 8].into_iter().all(fits) {
            return None;
        }
        let storage = |label: &str, bytes: &[u8]| card.device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some(label), contents: bytes, usage: wgpu::BufferUsages::STORAGE });
        let made = wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST;
        let deep = places.iter().map(|p| p[2].div_ceil(64)).max().unwrap_or(1);
        let all = order.len() as u64;
        let lists = (storage("cells", bytemuck::cast_slice(&cells)), storage("batches", bytemuck::cast_slice(&places)), storage("points", bytemuck::cast_slice(&points)), storage("images", bytemuck::cast_slice(&images)), storage("primitives", bytemuck::cast_slice(&prims)), storage("names", bytemuck::cast_slice(&named)), storage("shells' names", bytemuck::cast_slice(&firsts)));
        let (chunks, order) = (Arc::new(chunks), Arc::new(order));
        Some(ways.iter().map(|way| Box::new(OnCard {
            n,
            gradient,
            deep,
            cells: lists.0.clone(),
            batches: lists.1.clone(),
            points: lists.2.clone(),
            images: lists.3.clone(),
            centres: storage("centres", bytemuck::cast_slice(&way.shells.iter().map(|s| [s.centre[0], s.centre[1], s.centre[2], crate::matrix::sign(s)]).collect::<Vec<[f64; 4]>>())),
            prims: lists.4.clone(),
            named: lists.5.clone(),
            firsts: lists.6.clone(),
            weights: card.buffer("weights", all * 8 * wide as u64, wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST),
            density: card.buffer("densities", all * 8 * wide as u64, made),
            sums: card.buffer("sums", n as u64 * 24, made),
            at: card.buffer("slopes at the points", all * 24, made),
            back: card.buffer("back", (all * wide.max(3) as u64 + n as u64 * 3) * 8, wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST),
            card: card.clone(),
            chunks: chunks.clone(),
            order: order.clone(),
            last: None,
        }) as Box<dyn PointForces + Send>).collect())
    }
}

/// Some batches that follow one another, and every function any of them sees.
struct Chunk {
    /// Points and functions, padded, and shells.
    points: usize,
    funcs: usize,
    shells: usize,
    /// Its first point, name and shell's name among all the chunks'.
    point0: usize,
    func0: usize,
    shell0: usize,
    /// Its cells of each angular momentum.
    cells: Vec<std::ops::Range<usize>>,
}

/// The last factor taken.
struct Last {
    l: Vec<f64>,
    r: usize,
    factor: wgpu::Buffer,
    /// The factor against the functions, for all the points or for a chunk's at a time.
    held: wgpu::Buffer,
    whole: bool,
    made: bool,
}

/// One grid on the card.
struct OnCard {
    card: Arc<Double>,
    n: usize,
    /// Whether the functions have their slopes made too.
    gradient: bool,
    chunks: Arc<Vec<Chunk>>,
    /// Workgroups to a batch's points.
    deep: u32,
    /// The grid's index of each point as the card has them; a chunk's padding has none.
    order: Arc<Vec<u32>>,
    cells: wgpu::Buffer,
    batches: wgpu::Buffer,
    points: wgpu::Buffer,
    images: wgpu::Buffer,
    centres: wgpu::Buffer,
    prims: wgpu::Buffer,
    named: wgpu::Buffer,
    firsts: wgpu::Buffer,
    weights: wgpu::Buffer,
    density: wgpu::Buffer,
    sums: wgpu::Buffer,
    at: wgpu::Buffer,
    back: wgpu::Buffer,
    last: Option<Last>,
}

/// What a chunk goes through, each with the card's clock read round it: the density is
/// the first two, the functions moving the next two, a matrix the first and the last.
const STAGES: [&str; 5] = ["functions", "against the factor", "moving", "sums", "products"];

/// What is to be made.
#[derive(Clone, Copy)]
enum Made<'a> {
    Density,
    /// And, `with` it, the density's stages first.
    Moving { with: bool },
    Matrix(&'a wgpu::Buffer),
}

/// A pipeline over some workgroups.
type Dispatch<'a> = (&'a wgpu::ComputePipeline, &'a wgpu::BindGroup, Params, [u32; 2]);

impl OnCard {
    /// The factor on the card and room for its products.
    fn load(&mut self, l: &[f64], r: usize) -> Option<()> {
        if self.last.as_ref().is_some_and(|x| x.r == r && x.l == l) {
            return Some(());
        }
        let limits = self.card.device.limits();
        let most = HELD.min(limits.max_storage_buffer_binding_size as u64).min(limits.max_buffer_size);
        let of = |points: usize| (points * r * 8 * self.wide()) as u64;
        let deepest = self.chunks.iter().map(|c| c.points).max().unwrap_or(0);
        if r == 0 || of(deepest) > most || (l.len() * 8) as u64 > most {
            return None;
        }
        let whole = of(self.order.len()) <= most;
        let size = of(if whole { self.order.len() } else { deepest });
        // The last one's room is given back before this one's is asked for.
        self.last = None;
        let factor = self.card.device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("factor"), contents: bytemuck::cast_slice(l), usage: wgpu::BufferUsages::STORAGE });
        let held = self.card.buffer("held", size, wgpu::BufferUsages::STORAGE);
        self.last = Some(Last { l: l.to_vec(), r, factor, held, whole, made: false });
        Some(())
    }

    /// Numbers to a function at a point: itself, and its three slopes.
    fn wide(&self) -> usize {
        if self.gradient { 4 } else { 1 }
    }

    /// Every chunk through the stages of what is to be `made`: a submission a chunk, one
    /// after another without waiting. Then what `after` puts in `back`, to `read`.
    fn run(&self, made: Made, back: &wgpu::Buffer, after: &dyn Fn(&mut wgpu::CommandEncoder), read: &mut dyn FnMut(&[u8])) {
        let _turn = self.card.turn.lock().unwrap_or_else(|e| e.into_inner());
        let clock = std::time::Instant::now();
        let card = &self.card;
        let (dev, queue) = (&card.device, &card.queue);
        let (f, parts) = card.rooms.get_or_init(|| {
            let room = |label: &str| card.buffer(label, card.room, wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST);
            (room("a chunk's functions"), room("a chunk's slopes"))
        });
        let limits = dev.limits();
        let most = limits.max_compute_workgroups_per_dimension as usize;
        let stride = std::mem::size_of::<Params>().next_multiple_of(limits.min_uniform_buffer_offset_alignment as usize);
        // A cell's dispatch may be cut in pieces; and what is not by cells is at most eight.
        let count: usize = self.chunks.iter().map(|c| 2 * c.cells.iter().map(|c| c.len().div_ceil(most)).sum::<usize>() + 8).sum();
        let params = card.buffer("parameters", (count * stride) as u64, wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST);
        let grid = [&self.cells, &self.batches, &self.points, &self.images, &self.centres, &self.prims];
        let group = |family: &Family, of: &[&wgpu::Buffer]| family.group(dev, &params, of);
        let values = group(&card.values.0, &[&grid[..], &[f]].concat());
        // The factor's stages: against the functions, the density of that, moving.
        let factored = self.last.as_ref().map(|last| [
            group(&card.project.0, &[f, &self.named, &last.factor, &last.held, &self.density]),
            group(&card.held.0, &[&self.weights, &last.held, &self.density]),
            group(&card.moving.0, &[&grid[..], &[&last.factor, &last.held, &self.weights, parts]].concat()),
        ]);
        let sums = group(&card.sums.0, &[parts, &self.firsts, &self.sums, &self.at]);
        let products = match made {
            Made::Matrix(total) => Some(group(&card.matrix.0, &[f, &self.weights, &self.named, parts, total])),
            _ => None,
        };
        let functions = |of: &'_ (Family, ByL), l: usize, source: fn(usize, bool) -> String| of.1[self.gradient as usize][l].get_or_init(|| of.0.pipeline(dev, &source(l, self.gradient), "main")).clone();
        let used: Vec<bool> = (0..=MOST_L).map(|l| self.chunks.iter().any(|c| !c.cells[l].is_empty())).collect();
        let by_l = |of: &(Family, ByL), source: fn(usize, bool) -> String, wanted: bool| -> Vec<Option<wgpu::ComputePipeline>> { used.iter().enumerate().map(|(l, used)| (*used && wanted).then(|| functions(of, l, source))).collect() };
        let (density, moving) = match made {
            Made::Density => (true, false),
            Made::Moving { with } => (with, true),
            Made::Matrix(_) => (false, false),
        };
        let valued = density || products.is_some();
        let value_of = by_l(&card.values, values_source, valued);
        let moving_of = by_l(&card.moving, moving_source, moving);
        let mut all = vec![0u8; count * stride];
        let mut at = 0;
        let readings = (self.chunks.len() * STAGES.len() * 2) as u32;
        let clocks = card.tick.filter(|_| readings <= wgpu::QUERY_SET_MAX_QUERIES).map(|tick| {
            let size = readings as u64 * 8;
            (tick, dev.create_query_set(&wgpu::QuerySetDescriptor { label: Some("the card's clock"), ty: wgpu::QueryType::Timestamp, count: readings }), card.buffer("the card's clock", size, wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC), card.buffer("the card's clock", size, wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST))
        });
        let mut given = Vec::new();
        for (k, c) in self.chunks.iter().enumerate() {
            let (r, whole) = self.last.as_ref().map_or((0, false), |l| (l.r, l.whole));
            let held0 = if whole { c.point0 * r * self.wide() } else { 0 };
            let p = Params { first: 0, points: c.points as u32, funcs: c.funcs as u32, shells: c.shells as u32, func0: c.func0 as u32, point0: c.point0 as u32, held0: held0 as u32, r: r as u32, part: 0, gradient: self.gradient as u32, order: self.n as u32, spare: 0 };
            let cells = |of: &'_ [Option<wgpu::ComputePipeline>]| -> Vec<(usize, Params, [u32; 2])> {
                c.cells.iter().enumerate().filter(|(l, _)| of[*l].is_some()).flat_map(|(l, over)| over.clone().step_by(most).map(move |from| (l, Params { first: from as u32, ..p }, [(over.end - from).min(most) as u32, self.deep]))).collect()
            };
            let mut stages: [Vec<Dispatch>; STAGES.len()] = Default::default();
            stages[0] = cells(&value_of).into_iter().map(|(l, p, size)| (value_of[l].as_ref().expect("used"), &values, p, size)).collect();
            let over_points = [c.points.div_ceil(64) as u32, 1];
            if let Some([project, held, slopes]) = factored.as_ref().filter(|_| density || moving) {
                if density {
                    stages[1] = (0..self.wide() as u32).map(|part| (&card.project.1, project, Params { part, ..p }, [(c.points / POINTS) as u32, 1])).collect();
                    if self.gradient {
                        stages[1].push((&card.held.1[0], held, p, over_points));
                    }
                }
                if moving {
                    if self.gradient {
                        stages[2].push((&card.held.1[1], held, p, over_points));
                    }
                    stages[2].extend(cells(&moving_of).into_iter().map(|(l, p, size)| (moving_of[l].as_ref().expect("used"), slopes, p, size)));
                    let p = Params { func0: c.shell0 as u32, ..p };
                    stages[3] = vec![(&card.sums.1[0], &sums, p, [c.shells as u32, 1]), (&card.sums.1[1], &sums, p, over_points)];
                }
            }
            if let Some(products) = &products {
                let side = (c.funcs / FUNCS) as u32;
                stages[4] = vec![(&card.matrix.1[0], products, p, [over_points[0], c.funcs as u32]), (&card.matrix.1[1], products, p, [side, side])];
            }
            let mut encoder = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("a chunk") });
            if k == 0 && moving {
                encoder.clear_buffer(&self.sums, 0, None);
            }
            // Nothing where a batch does not see one of the chunk's functions.
            if valued {
                encoder.clear_buffer(f, 0, Some((c.points * c.funcs * 8 * self.wide()) as u64));
            }
            if moving {
                encoder.clear_buffer(parts, 0, Some((c.points * c.shells * 24) as u64));
            }
            for (s, dispatches) in stages.iter().enumerate() {
                let first = ((k * STAGES.len() + s) * 2) as u32;
                let writes = clocks.as_ref().map(|c| wgpu::ComputePassTimestampWrites { query_set: &c.1, beginning_of_pass_write_index: Some(first), end_of_pass_write_index: Some(first + 1) });
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some(STAGES[s]), timestamp_writes: writes });
                for (pipeline, group, params, size) in dispatches {
                    all[at..at + std::mem::size_of::<Params>()].copy_from_slice(bytemuck::bytes_of(params));
                    pass.set_pipeline(pipeline);
                    pass.set_bind_group(0, *group, &[at as u32]);
                    pass.dispatch_workgroups(size[0], size[1], 1);
                    at += stride;
                }
            }
            if k + 1 == self.chunks.len() {
                after(&mut encoder);
                if let Some((_, set, from, to)) = &clocks {
                    encoder.resolve_query_set(set, 0..readings, from, 0);
                    encoder.copy_buffer_to_buffer(from, 0, to, 0, from.size());
                }
            }
            given.push(encoder.finish());
        }
        queue.write_buffer(&params, 0, &all);
        for commands in given {
            queue.submit(Some(commands));
        }
        let (slice, submitted) = (back.slice(..), clock.elapsed().as_secs_f64());
        slice.map_async(wgpu::MapMode::Read, |r| r.expect("what the card made"));
        if let Some(c) = &clocks {
            c.3.slice(..).map_async(wgpu::MapMode::Read, |r| r.expect("the card's clock"));
        }
        dev.poll(wgpu::PollType::wait_indefinitely()).expect("the card finished its chunks");
        let waited = clock.elapsed().as_secs_f64() - submitted;
        read(&slice.get_mapped_range().expect("what the card made"));
        back.unmap();
        if let Some((tick, _, _, to)) = &clocks {
            let data = to.slice(..).get_mapped_range().expect("the card's clock");
            let t: &[u64] = bytemuck::cast_slice(&data);
            let did = [valued, density, moving, moving, products.is_some()];
            let of: Vec<String> = STAGES.iter().enumerate().filter(|(s, _)| did[*s]).map(|(s, name)| {
                format!("{name} {:.3}", t.chunks_exact(STAGES.len() * 2).map(|t| t[2 * s + 1].saturating_sub(t[2 * s]) as f64 * tick).sum::<f64>())
            }).collect();
            eprintln!("  card in double, functions on a grid: {} chunks of {} points{}; given by {submitted:.3} s, waited {waited:.3}, read by {:.3}; by its own clock {}", self.chunks.len(), self.order.len(), if self.gradient { ", with slopes" } else { "" }, clock.elapsed().as_secs_f64(), of.join(", "));
        }
    }

    /// The density of the factor given, `with` each point's index on the grid and its
    /// numbers.
    fn densities(&mut self, l: &[f64], r: usize, with: &mut dyn FnMut(usize, &[f64])) -> Option<()> {
        self.load(l, r)?;
        self.run(Made::Density, &self.back, &|e| e.copy_buffer_to_buffer(&self.density, 0, &self.back, 0, self.density.size()), &mut |made| {
            for (&i, x) in self.order.iter().zip(bytemuck::cast_slice::<u8, f64>(made).chunks_exact(self.wide())).filter(|x| *x.0 != NONE) {
                with(i as usize, x);
            }
        });
        let last = self.last.as_mut().expect("a factor loaded");
        last.made = last.whole;
        Some(())
    }

    /// Up to the card, the numbers `of` gives for each point of the grid.
    fn weigh(&self, of: &dyn Fn(usize, usize) -> f64) {
        let up: Vec<f64> = self.order.iter().flat_map(|&i| (0..self.wide()).map(move |k| if i == NONE { 0.0 } else { of(k, i as usize) })).collect();
        self.card.queue.write_buffer(&self.weights, 0, bytemuck::cast_slice(&up));
    }

    /// The functions moving, for the factor and the slopes given at the grid's `points`.
    fn moved(&mut self, l: &[f64], r: usize, points: usize, of: &dyn Fn(usize, usize) -> f64) -> Option<Moving> {
        self.load(l, r)?;
        self.weigh(of);
        let made = self.last.as_ref().expect("a factor loaded").made;
        let deep = self.at.size();
        let (mut sums, mut at): Moving = (Vec::new(), std::array::from_fn(|_| vec![0.0; points]));
        self.run(Made::Moving { with: !made }, &self.back, &|e| {
            e.copy_buffer_to_buffer(&self.at, 0, &self.back, 0, deep);
            e.copy_buffer_to_buffer(&self.sums, 0, &self.back, deep, self.sums.size());
        }, &mut |made| {
            let (by_point, by_shell) = made.split_at(deep as usize);
            for (&i, x) in self.order.iter().zip(bytemuck::cast_slice::<u8, [f64; 3]>(by_point)).filter(|x| *x.0 != NONE) {
                (0..3).for_each(|k| at[k][i as usize] = x[k]);
            }
            sums = bytemuck::cast_slice::<u8, [f64; 3]>(&by_shell[..self.n * 24]).to_vec();
        });
        let last = self.last.as_mut().expect("a factor loaded");
        // With slopes what the factor met has been written over them (`double_density.wgsl`).
        last.made = last.whole && !self.gradient;
        Some((sums, at))
    }
}

/// A grid made ready with slopes answers what asks for them, and one without what does not.
impl PointForces for OnCard {
    fn density(&mut self, l: &[f64], r: usize, points: usize) -> Option<AtPoints> {
        let mut all: AtPoints = std::array::from_fn(|_| vec![0.0; points]);
        self.gradient.then_some(())?;
        self.densities(l, r, &mut |i, x| all.iter_mut().zip(x).for_each(|(a, x)| a[i] = *x))?;
        Some(all)
    }

    fn moving(&mut self, l: &[f64], r: usize, s: &AtPoints) -> Option<Moving> {
        self.gradient.then_some(())?;
        self.moved(l, r, s[0].len(), &|k, i| s[k][i])
    }

    fn density_alone(&mut self, l: &[f64], r: usize, points: usize) -> Option<Vec<f64>> {
        let mut all = vec![0.0; points];
        (!self.gradient).then_some(())?;
        self.densities(l, r, &mut |i, x| all[i] = x[0])?;
        Some(all)
    }

    fn moving_by_density(&mut self, l: &[f64], r: usize, v: &[f64]) -> Option<Moving> {
        (!self.gradient).then_some(())?;
        self.moved(l, r, v.len(), &|_, i| v[i])
    }

    fn rest(&mut self) {
        self.last = None;
        // What is let go of is free once the card has been asked how far it is.
        self.card.device.poll(wgpu::PollType::Poll).ok();
    }

    fn matrix(&mut self, s: &AtPoints, gradient: bool) -> Option<Matrix> {
        (self.gradient == gradient).then_some(())?;
        let limits = self.card.device.limits();
        let size = (self.n * self.n * 8) as u64;
        if size > limits.max_storage_buffer_binding_size as u64 || size > limits.max_buffer_size {
            return None;
        }
        // A factor's room is not needed meanwhile.
        self.last = None;
        self.weigh(&|k, i| s[k][i]);
        let total = self.card.buffer("matrix", size, wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC);
        let back = self.card.buffer("matrix back", size, wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST);
        let mut m = None;
        // A new buffer holds nothing but zeros.
        self.run(Made::Matrix(&total), &back, &|e| e.copy_buffer_to_buffer(&total, 0, &back, 0, size), &mut |made| m = Some(with_its_transpose(bytemuck::cast_slice(made), self.n)));
        m
    }
}
