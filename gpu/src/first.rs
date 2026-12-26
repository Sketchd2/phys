//! The electrostatic forces' functions on the grids on the card, in **double**: the
//! density at the points, and the functions moving with their atoms against a weight
//! (`PointForces::density_alone`, `moving_by_density`; asked for by
//! `electrons::linear::box_coulomb`). First derivatives only, where `forces.rs` makes
//! second ones.
//!
//! **A chunk of the grid at a time**, as `matrix.rs`: some ten thousand points against
//! every function any of them sees, in dense arrays with nothing where a batch has none.
//! A batch at a time, as this was first, single precision was hardly faster than double
//! on a card that makes singles 25 times faster (6.6 s for 9.1, the density at
//! 920,537 points on the owner's RTX 2060): 128 points are too few to fill a card, and each
//! dispatch waited for the last to leave it empty.
//!
//! Double because the forces ask it: in single eight waters' were 6.4e-7 Ha/bohr out,
//! and with only the functions moving in single 1.1e-7, for an aim of 1e-7.
//!
//! With `PHYS_PROFILE` the card's own clock is read round each part.

use phys::electrons::basis::{component_scale, components, Basis};
use phys::electrons::gradient::{Moving, PointForces};
use phys::electrons::linear::xc::AtPoints;
use phys::electrons::scf::Batches;
use std::sync::{Arc, OnceLock};
use wgpu::util::DeviceExt;

/// Bytes of a chunk's functions, and of its shells' slopes, at most.
const ROOM: u64 = 1 << 27;

/// The most the factor against the functions at all the points may take on the card.
const HELD: u64 = 1 << 30;

/// A chunk's points and functions are padded to these, as the shaders take them.
const POINTS: usize = 32;
const FUNCS: usize = 16;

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

/// The shaders, and the room a chunk is made in: one grid's work at a time.
pub(crate) struct First {
    device: wgpu::Device,
    queue: wgpu::Queue,
    values: Vec<wgpu::ComputePipeline>,
    moving: Vec<wgpu::ComputePipeline>,
    project: wgpu::ComputePipeline,
    by_shell: wgpu::ComputePipeline,
    by_point: wgpu::ComputePipeline,
    room: u64,
    rooms: OnceLock<(wgpu::Buffer, wgpu::Buffer)>,
    /// Seconds of a tick of the card's clock, where it is to be read.
    tick: Option<f64>,
}

/// `first_cells.wgsl` for angular momentum `l`, its components written out: their values,
/// or, `moving`, `v sum_i x_i grad phi_i` with `x = D phi` made from the factor.
fn cells_source(l: usize, moving: bool) -> String {
    use std::fmt::Write;
    let power = |x: char, n: usize| match n {
        0 => "1.0lf".to_string(),
        1 => format!("d.{x}"),
        _ => format!("{x}{n}"),
    };
    let slope = |x: char, n: usize| format!("{n}.0lf * {}", power(x, n - 1));
    let (mut start, mut each, mut end) = (String::new(), String::new(), String::new());
    for x in ['x', 'y', 'z'] {
        for n in 2..=l {
            writeln!(each, "let {x}{n} = {} * d.{x};", power(x, n - 1)).expect("a string");
        }
    }
    let comps: Vec<([usize; 3], f64)> = components(l).iter().map(|c| (*c, component_scale(l, *c))).collect();
    let product = |n: &[usize; 3]| format!("{} * {} * {}", power('x', n[0]), power('y', n[1]), power('z', n[2]));
    if moving {
        start += "let v = weights[b.point0 + p];\nif (v == 0.0lf) { return; }\n";
        (0..comps.len()).for_each(|i| writeln!(start, "var along{i} = 0.0lf;").expect("a string"));
        start += "for (var e = 0u; e < b.r; e = e + 1u) {\nlet h = held[b.held0 + p * b.r + e];\n";
        (0..comps.len()).for_each(|i| writeln!(start, "along{i} = along{i} + factor[(c.name + {i}u) * b.r + e] * h;").expect("a string"));
        start += "}\nvar out = vec3<f64>(0.0lf, 0.0lf, 0.0lf);\n";
        each += "var s = 0.0lf;\nvar sx = 0.0lf;\nvar sy = 0.0lf;\nvar sz = 0.0lf;\n";
        for (i, (n, scale)) in comps.iter().enumerate() {
            writeln!(start, "along{i} = along{i} * {scale:e}lf;").expect("a string");
            writeln!(each, "s = s + along{i} * {};", product(n)).expect("a string");
            for (k, x) in ['x', 'y', 'z'].into_iter().enumerate().filter(|(k, _)| n[*k] > 0) {
                let part = |j: usize, y: char| if j == k { slope(y, n[j]) } else { power(y, n[j]) };
                writeln!(each, "s{x} = s{x} + along{i} * {} * {} * {};", part(0, 'x'), part(1, 'y'), part(2, 'z')).expect("a string");
            }
        }
        each += "out = out + rad * vec3<f64>(sx, sy, sz) + (drad * s) * d;\n";
        end += "let to = (c.shell * b.points + p) * 3u;\nparts[to] = v * out.x;\nparts[to + 1u] = v * out.y;\nparts[to + 2u] = v * out.z;\n";
    } else {
        for (i, (n, scale)) in comps.iter().enumerate() {
            writeln!(start, "var v{i} = 0.0lf;").expect("a string");
            writeln!(each, "v{i} = v{i} + rad * {};", product(n)).expect("a string");
            writeln!(end, "f[(c.func + {i}u) * b.points + p] = {scale:e}lf * v{i};").expect("a string");
        }
    }
    let bindings = if moving {
        "@group(0) @binding(7) var<storage, read> factor: array<f64>;\n@group(0) @binding(8) var<storage, read> held: array<f64>;\n@group(0) @binding(9) var<storage, read> weights: array<f64>;\n@group(0) @binding(10) var<storage, read_write> parts: array<f64>;"
    } else {
        "@group(0) @binding(7) var<storage, read_write> f: array<f64>;"
    };
    include_str!("first_cells.wgsl")
        .replace("//BINDINGS", bindings)
        .replace("//START", &start)
        .replace("//SLOPE", if moving { "drad = drad - 2.0lf * e.x * v;" } else { "" })
        .replace("//EACH", &each)
        .replace("//END", &end)
}

impl First {
    /// On a device that has double precision, its chunks within `room` bytes.
    pub(crate) fn new(device: &wgpu::Device, queue: &wgpu::Queue, room: Option<u64>) -> First {
        let pipeline = |label: &str, source: &str, entry: &str, reads: u32, writes: u32| {
            let source = format!("{}{}{source}", include_str!("first_head.wgsl"), include_str!("double_exp.wgsl"));
            // SAFETY: every index is within what `prepare` sized: cells, batches, points,
            // images and primitives by its own lists, a chunk's functions and slopes by its
            // padded points and its functions and shells, names below the matrix's order.
            // Every loop ends.
            let module = unsafe { device.create_shader_module_trusted(wgpu::ShaderModuleDescriptor { label: Some(label), source: wgpu::ShaderSource::Wgsl(source.into()) }, wgpu::ShaderRuntimeChecks::unchecked()) };
            // The parameters change from dispatch to dispatch within one submission, so
            // their binding takes an offset. The last `writes` are written.
            let entries: Vec<_> = (0..=reads + writes).map(|i| wgpu::BindGroupLayoutEntry {
                binding: i,
                visibility: wgpu::ShaderStages::COMPUTE,
                ty: wgpu::BindingType::Buffer { ty: if i == 0 { wgpu::BufferBindingType::Uniform } else { wgpu::BufferBindingType::Storage { read_only: i <= reads } }, has_dynamic_offset: i == 0, min_binding_size: None },
                count: None,
            }).collect();
            let groups = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some(label), entries: &entries });
            let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some(label), bind_group_layouts: &[Some(&groups)], ..Default::default() });
            // Every shader fills its workgroup memory before it reads it.
            let options = wgpu::PipelineCompilationOptions { zero_initialize_workgroup_memory: false, ..Default::default() };
            device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some(label), layout: Some(&layout), module: &module, entry_point: Some(entry), compilation_options: options, cache: None })
        };
        let limits = device.limits();
        let sums = include_str!("first_sums.wgsl");
        First {
            device: device.clone(),
            queue: queue.clone(),
            values: (0..=MOST_L).map(|l| pipeline("first values", &cells_source(l, false), "main", 6, 1)).collect(),
            moving: (0..=MOST_L).map(|l| pipeline("first moving", &cells_source(l, true), "main", 9, 1)).collect(),
            project: pipeline("first project", include_str!("first_project.wgsl"), "main", 3, 2),
            by_shell: pipeline("first sums by shell", sums, "by_shell", 2, 2),
            by_point: pipeline("first sums by point", sums, "by_point", 2, 2),
            room: room.unwrap_or(ROOM).min(limits.max_storage_buffer_binding_size as u64).min(limits.max_buffer_size) / 24 * 24,
            rooms: OnceLock::new(),
            tick: (device.features().contains(wgpu::Features::TIMESTAMP_QUERY) && std::env::var_os("PHYS_PROFILE").is_some()).then(|| queue.get_timestamp_period() as f64 * 1e-9),
        }
    }

    fn buffer(&self, label: &str, size: u64, usage: wgpu::BufferUsages) -> wgpu::Buffer {
        self.device.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size, usage, mapped_at_creation: false })
    }

    /// Ready for one grid, or `None` if the card cannot take it.
    pub(crate) fn prepare(card: &Arc<First>, basis: &Basis, batches: &Batches, n: usize) -> Option<Box<dyn PointForces + Send>> {
        if basis.shells.iter().any(|s| s.l > MOST_L) {
            return None;
        }
        // Images of one shell share its primitives.
        let mut prims: Vec<[f64; 2]> = Vec::new();
        let mut seen = std::collections::HashMap::new();
        let prim0: Vec<u32> = basis.shells.iter().map(|s| {
            let key: Vec<u64> = s.exponents.iter().chain(&s.coefficients).map(|x| x.to_bits()).collect();
            *seen.entry(key).or_insert_with(|| {
                prims.extend(s.exponents.iter().zip(&s.coefficients).map(|(a, c)| [*a, *c]));
                (prims.len() - s.exponents.len()) as u32
            })
        }).collect();
        let centres: Vec<[f64; 4]> = basis.shells.iter().map(|s| [s.centre[0], s.centre[1], s.centre[2], 0.0]).collect();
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
                let fits = deeper * (many + more).next_multiple_of(FUNCS) as u64 * 8 <= card.room && deeper * (shells + new) as u64 * 24 <= card.room;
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
        if chunks.is_empty() || ![cells.len() * 32, images.len() * 4, points.len() * 32, order.len() * 24, n * 24].into_iter().all(fits) {
            return None;
        }
        let storage = |label: &str, bytes: &[u8]| card.device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some(label), contents: bytes, usage: wgpu::BufferUsages::STORAGE });
        let made = wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST;
        let deep = places.iter().map(|p| p[2].div_ceil(64)).max().unwrap_or(1);
        let all = order.len() as u64;
        Some(Box::new(OnCard {
            n,
            deep,
            cells: storage("cells", bytemuck::cast_slice(&cells)),
            batches: storage("batches", bytemuck::cast_slice(&places)),
            points: storage("points", bytemuck::cast_slice(&points)),
            images: storage("images", bytemuck::cast_slice(&images)),
            centres: storage("centres", bytemuck::cast_slice(&centres)),
            prims: storage("primitives", bytemuck::cast_slice(&prims)),
            named: storage("names", bytemuck::cast_slice(&named)),
            firsts: storage("shells' names", bytemuck::cast_slice(&firsts)),
            weights: card.buffer("weights", all * 8, wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST),
            density: card.buffer("densities", all * 8, made),
            sums: card.buffer("sums", n as u64 * 24, made),
            at: card.buffer("slopes at the points", all * 24, made),
            back: card.buffer("back", (all + n as u64) * 24, wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST),
            card: card.clone(),
            chunks,
            order,
            last: None,
        }))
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
    card: Arc<First>,
    n: usize,
    chunks: Vec<Chunk>,
    /// Workgroups to a batch's points.
    deep: u32,
    /// The grid's index of each point as the card has them; a chunk's padding has none.
    order: Vec<u32>,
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

/// A pipeline over some workgroups.
struct Dispatch<'a> {
    pipeline: &'a wgpu::ComputePipeline,
    group: &'a wgpu::BindGroup,
    params: Params,
    size: [u32; 2],
}

/// What a chunk goes through, each with the card's clock read round it.
const STAGES: [&str; 4] = ["functions", "against the factor", "moving", "sums"];

impl OnCard {
    /// The factor on the card and room for its products.
    fn load(&mut self, l: &[f64], r: usize) -> Option<()> {
        if self.last.as_ref().is_some_and(|x| x.r == r && x.l == l) {
            return Some(());
        }
        let limits = self.card.device.limits();
        let most = HELD.min(limits.max_storage_buffer_binding_size as u64).min(limits.max_buffer_size);
        let of = |points: usize| (points * r * 8) as u64;
        let deepest = self.chunks.iter().map(|c| c.points).max().unwrap_or(0);
        if r == 0 || of(deepest) > most || (l.len() * 8) as u64 > most {
            return None;
        }
        let whole = of(self.order.len()) <= most;
        // The last one's room is given back before this one's is asked for.
        self.last = None;
        let factor = self.card.device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("factor"), contents: bytemuck::cast_slice(l), usage: wgpu::BufferUsages::STORAGE });
        let held = self.card.buffer("held", of(if whole { self.order.len() } else { deepest }), wgpu::BufferUsages::STORAGE);
        self.last = Some(Last { l: l.to_vec(), r, factor, held, whole, made: false });
        Some(())
    }

    fn group(&self, pipeline: &wgpu::ComputePipeline, params: &wgpu::Buffer, of: &[&wgpu::Buffer]) -> wgpu::BindGroup {
        let size = std::num::NonZeroU64::new(std::mem::size_of::<Params>() as u64);
        let mut entries = vec![wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding { buffer: params, offset: 0, size }) }];
        entries.extend(of.iter().enumerate().map(|(i, b)| wgpu::BindGroupEntry { binding: i as u32 + 1, resource: b.as_entire_binding() }));
        self.card.device.create_bind_group(&wgpu::BindGroupDescriptor { label: None, layout: &pipeline.get_bind_group_layout(0), entries: &entries })
    }

    /// Every chunk through the density's stages, if `density`, and the moving ones, if
    /// `moving`: a submission a chunk, one after another without waiting. Then `bytes` of
    /// what `after` puts in `back`, to `read`.
    fn run(&self, density: bool, moving: bool, after: &dyn Fn(&mut wgpu::CommandEncoder), bytes: u64, read: &mut dyn FnMut(&[u8])) {
        let clock = std::time::Instant::now();
        let card = &self.card;
        let (dev, queue) = (&card.device, &card.queue);
        let last = self.last.as_ref().expect("a factor loaded");
        let (f, parts) = card.rooms.get_or_init(|| {
            let room = |label: &str| card.buffer(label, card.room, wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST);
            (room("a chunk's functions"), room("a chunk's slopes"))
        });
        let limits = dev.limits();
        let most = limits.max_compute_workgroups_per_dimension as usize;
        let stride = std::mem::size_of::<Params>().next_multiple_of(limits.min_uniform_buffer_offset_alignment as usize);
        // A cell's dispatch may be cut in pieces.
        let count: usize = self.chunks.iter().map(|c| 2 * c.cells.iter().map(|c| c.len().div_ceil(most)).sum::<usize>() + 3).sum();
        let params = card.buffer("parameters", (count * stride) as u64, wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST);
        let grid = [&self.cells, &self.batches, &self.points, &self.images, &self.centres, &self.prims];
        let values = self.group(&card.values[0], &params, &[&grid[..], &[f]].concat());
        let project = self.group(&card.project, &params, &[f, &self.named, &last.factor, &last.held, &self.density]);
        let slopes = self.group(&card.moving[0], &params, &[&grid[..], &[&last.factor, &last.held, &self.weights, parts]].concat());
        let sums = self.group(&card.by_shell, &params, &[parts, &self.firsts, &self.sums, &self.at]);
        // A layout made for one pipeline serves another only if it is that one's.
        let of_l = |pipelines: &[wgpu::ComputePipeline], group: &wgpu::BindGroup, with: &[&wgpu::Buffer]| -> Vec<wgpu::BindGroup> {
            pipelines.iter().enumerate().map(|(l, p)| if l == 0 { group.clone() } else { self.group(p, &params, with) }).collect()
        };
        let values = of_l(&card.values, &values, &[&grid[..], &[f]].concat());
        let slopes = of_l(&card.moving, &slopes, &[&grid[..], &[&last.factor, &last.held, &self.weights, parts]].concat());
        let sums_at = self.group(&card.by_point, &params, &[parts, &self.firsts, &self.sums, &self.at]);
        let mut all = vec![0u8; count * stride];
        let mut at = 0;
        let readings = (self.chunks.len() * STAGES.len() * 2) as u32;
        let clocks = card.tick.filter(|_| readings <= wgpu::QUERY_SET_MAX_QUERIES).map(|tick| {
            let size = readings as u64 * 8;
            (tick, dev.create_query_set(&wgpu::QuerySetDescriptor { label: Some("the card's clock"), ty: wgpu::QueryType::Timestamp, count: readings }), card.buffer("the card's clock", size, wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC), card.buffer("the card's clock", size, wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST))
        });
        let mut given = Vec::new();
        for (k, c) in self.chunks.iter().enumerate() {
            let p = Params { first: 0, points: c.points as u32, funcs: c.funcs as u32, shells: c.shells as u32, func0: c.func0 as u32, point0: c.point0 as u32, held0: if last.whole { (c.point0 * last.r) as u32 } else { 0 }, r: last.r as u32 };
            let by_l = |pipelines: &'_ [wgpu::ComputePipeline], groups: &'_ [wgpu::BindGroup]| -> Vec<(usize, Params, [u32; 2])> {
                debug_assert_eq!(pipelines.len(), groups.len());
                c.cells.iter().enumerate().flat_map(|(l, over)| over.clone().step_by(most).map(move |from| (l, Params { first: from as u32, ..p }, [(over.end - from).min(most) as u32, self.deep]))).collect()
            };
            let mut stages: [Vec<Dispatch>; 4] = Default::default();
            if density {
                stages[0] = by_l(&card.values, &values).into_iter().map(|(l, params, size)| Dispatch { pipeline: &card.values[l], group: &values[l], params, size }).collect();
                stages[1] = vec![Dispatch { pipeline: &card.project, group: &project, params: p, size: [(c.points / POINTS) as u32, 1] }];
            }
            if moving {
                stages[2] = by_l(&card.moving, &slopes).into_iter().map(|(l, params, size)| Dispatch { pipeline: &card.moving[l], group: &slopes[l], params, size }).collect();
                let p = Params { func0: c.shell0 as u32, ..p };
                stages[3] = vec![Dispatch { pipeline: &card.by_shell, group: &sums, params: p, size: [c.shells as u32, 1] }, Dispatch { pipeline: &card.by_point, group: &sums_at, params: p, size: [c.points.div_ceil(64) as u32, 1] }];
            }
            let mut encoder = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("a chunk") });
            if k == 0 && moving {
                encoder.clear_buffer(&self.sums, 0, None);
            }
            // Nothing where a batch does not see one of the chunk's functions.
            if density {
                encoder.clear_buffer(f, 0, Some((c.points * c.funcs * 8) as u64));
            }
            if moving {
                encoder.clear_buffer(parts, 0, Some((c.points * c.shells * 24) as u64));
            }
            for (s, dispatches) in stages.iter().enumerate() {
                let first = ((k * STAGES.len() + s) * 2) as u32;
                let writes = clocks.as_ref().map(|c| wgpu::ComputePassTimestampWrites { query_set: &c.1, beginning_of_pass_write_index: Some(first), end_of_pass_write_index: Some(first + 1) });
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some(STAGES[s]), timestamp_writes: writes });
                for d in dispatches {
                    all[at..at + std::mem::size_of::<Params>()].copy_from_slice(bytemuck::bytes_of(&d.params));
                    pass.set_pipeline(d.pipeline);
                    pass.set_bind_group(0, d.group, &[at as u32]);
                    pass.dispatch_workgroups(d.size[0], d.size[1], 1);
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
        let (slice, submitted) = (self.back.slice(..bytes), clock.elapsed().as_secs_f64());
        slice.map_async(wgpu::MapMode::Read, |r| r.expect("what the card made"));
        if let Some(c) = &clocks {
            c.3.slice(..).map_async(wgpu::MapMode::Read, |r| r.expect("the card's clock"));
        }
        dev.poll(wgpu::PollType::wait_indefinitely()).expect("the card finished its chunks");
        let waited = clock.elapsed().as_secs_f64() - submitted;
        read(&slice.get_mapped_range().expect("what the card made"));
        self.back.unmap();
        if let Some((tick, _, _, to)) = &clocks {
            let data = to.slice(..).get_mapped_range().expect("the card's clock");
            let t: &[u64] = bytemuck::cast_slice(&data);
            let of: Vec<String> = STAGES.iter().enumerate().filter(|(s, _)| if *s < 2 { density } else { moving }).map(|(s, name)| {
                format!("{name} {:.3}", t.chunks_exact(STAGES.len() * 2).map(|t| t[2 * s + 1].saturating_sub(t[2 * s]) as f64 * tick).sum::<f64>())
            }).collect();
            eprintln!("  card, functions on a grid: {} chunks of {} points; given by {submitted:.3} s, waited {waited:.3}, read by {:.3}; by its own clock {}", self.chunks.len(), self.order.len(), clock.elapsed().as_secs_f64(), of.join(", "));
        }
    }
}

impl PointForces for OnCard {
    /// `forces.rs` has these.
    fn density(&mut self, _: &[f64], _: usize, _: usize) -> Option<AtPoints> {
        None
    }

    fn moving(&mut self, _: &[f64], _: usize, _: &AtPoints) -> Option<Moving> {
        None
    }

    fn density_alone(&mut self, l: &[f64], r: usize, points: usize) -> Option<Vec<f64>> {
        self.load(l, r)?;
        let bytes = self.order.len() as u64 * 8;
        let mut all = vec![0.0; points];
        self.run(true, false, &|e| e.copy_buffer_to_buffer(&self.density, 0, &self.back, 0, bytes), bytes, &mut |made| {
            for (&i, x) in self.order.iter().zip(bytemuck::cast_slice::<u8, f64>(made)).filter(|x| *x.0 != NONE) {
                all[i as usize] = *x;
            }
        });
        let last = self.last.as_mut().expect("a factor loaded");
        last.made = last.whole;
        Some(all)
    }

    fn moving_by_density(&mut self, l: &[f64], r: usize, v: &[f64]) -> Option<Moving> {
        self.load(l, r)?;
        let up: Vec<f64> = self.order.iter().map(|&i| if i == NONE { 0.0 } else { v[i as usize] }).collect();
        self.card.queue.write_buffer(&self.weights, 0, bytemuck::cast_slice(&up));
        let made = self.last.as_ref().expect("a factor loaded").made;
        let (points, sums) = (self.order.len() * 24, self.n * 24);
        let (mut of, mut at): Moving = (Vec::new(), std::array::from_fn(|_| vec![0.0; v.len()]));
        self.run(!made, true, &|e| {
            e.copy_buffer_to_buffer(&self.at, 0, &self.back, 0, points as u64);
            e.copy_buffer_to_buffer(&self.sums, 0, &self.back, points as u64, sums as u64);
        }, (points + sums) as u64, &mut |made| {
            let (points, sums) = made.split_at(points);
            for (&i, x) in self.order.iter().zip(bytemuck::cast_slice::<u8, [f64; 3]>(points)).filter(|x| *x.0 != NONE) {
                (0..3).for_each(|k| at[k][i as usize] = x[k]);
            }
            of = bytemuck::cast_slice(sums).to_vec();
        });
        let last = self.last.as_mut().expect("a factor loaded");
        last.made = last.whole;
        Some((of, at))
    }
}
