//! Matrices of potentials' *changes* on the card, in single precision — the
//! liquid's solves, `docs/PLAY.md` Phase 6. The why, and why only changes, is in
//! `phys::electrons::linear::follow`, whose [`MatrixEngine`] this implements.
//!
//! The card is sent the grid once: every batch's points and the shells it sees,
//! positions from the batch's own middle and in two numbers, so that single precision holds
//! them. A matrix
//! then costs four numbers a point up and the matrix down.
//!
//! **Many batches at a time.** The functions are made and multiplied a *chunk* of the
//! grid at a time, some fifteen thousand points against every function that any of them
//! sees: a batch's functions go straight to their places in the chunk's, with nothing where
//! it has none, and the product is one of dense arrays. A batch at a time, as this was
//! first, is two dispatches of a few hundred workgroups for every 128 points, each waiting
//! for the one before to leave the card empty. In a box of this size a point sees nearly
//! every function, so there is little nothing to multiply; the chunks are cut by how much
//! memory they take and batches follow one another in space, so that a larger box
//! has chunks that see less.
//!
//! The functions are made by `matrix_cells.wgsl`, a shader for each angular
//! momentum with its components written out here; the matrix by `matrix_tiles.wgsl`, added
//! into a total kept in two numbers an element; the densities at the points from a
//! density matrix's factor by `matrix_project.wgsl`.
//!
//! With `PHYS_PROFILE` the card's own clock is read round each part and its times
//! printed, beside what the processor waited.
//!
//! `install_matrix` puts it in place for a process; without it the processor
//! makes every matrix, in double.

use phys::electrons::basis::{component_scale, components, Basis};
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::follow::{MatrixEngine, PointMatrix, Slopes};
use phys::electrons::linear::xc::AtPoints;
use phys::electrons::scf::Batches;
use std::sync::Arc;
use wgpu::util::DeviceExt;

/// Multiply-adds of a chunk's matrix, at most. Each chunk is given to the card by
/// itself, and Windows resets a display driver whose work runs past two seconds: at the
/// rate the first form of this reached on the owner's RTX 2060, 8e10 a second, it is
/// half of one.
const WORK_PER_CHUNK: f64 = 4e10;

/// Bytes of a chunk's functions with their gradients, at most.
const HELD: u64 = 1 << 28;

/// A chunk's points and functions are padded to these, as the shaders take them.
const POINTS: usize = 32;
const FUNCS: usize = 64;

/// A place among a chunk's functions that holds none.
const NONE: u32 = u32::MAX;

#[repr(C)]
#[derive(Clone, Copy, Default, bytemuck::Pod, bytemuck::Zeroable)]
struct Params {
    first: u32,
    points: u32,
    funcs: u32,
    func0: u32,
    order: u32,
    zero: u32,
    gradient: u32,
    columns: u32,
    way: u32,
    spare: [u32; 3],
}

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Cell {
    point0: u32,
    at: u32,
    np: u32,
    func: u32,
    image0: u32,
    images: u32,
    prim0: u32,
    prims: u32,
}

struct Card {
    device: wgpu::Device,
    queue: wgpu::Queue,
    /// The functions of each angular momentum, and with their slopes.
    weighed: Vec<wgpu::ComputePipeline>,
    gradients: Vec<wgpu::ComputePipeline>,
    tiles: wgpu::ComputePipeline,
    project: wgpu::ComputePipeline,
    /// A chunk's functions with their gradients, or their values alone, and what
    /// each is multiplied by: one grid's work at a time, so that every grid shares them.
    room: (wgpu::Buffer, wgpu::Buffer),
    /// Seconds of a tick of the card's clock, where it is to be read.
    tick: Option<f64>,
}

/// The highest angular momentum there is a shader for.
const MOST_L: usize = 6;

/// `matrix_cells.wgsl` for angular momentum `l`: each component's part written out,
/// either the value and what it is multiplied by or the value and its gradient.
fn cells_source(l: usize, gradients: bool) -> String {
    use std::fmt::Write;
    let power = |x: char, n: i32| match n {
        0 => "1.0".to_string(),
        1 => format!("d.{x}"),
        _ => format!("{x}{n}"),
    };
    let slope = |x: char, n: i32| if n == 0 { "0.0".to_string() } else { format!("{n}.0 * {}", power(x, n - 1)) };
    let (mut start, mut each, mut end) = (String::new(), String::new(), String::new());
    for x in ['x', 'y', 'z'] {
        for n in 2..=l {
            write!(each, "let {x}{n} = {} * d.{x};\n", power(x, n as i32 - 1)).expect("a string");
        }
    }
    if !gradients {
        start += "let s = slopes[c.point0 + q];\n";
        each += "let along = dot(s.yzw, d) * drad;\n";
    }
    for (i, c) in components(l).iter().enumerate() {
        let n = [c[0] as i32, c[1] as i32, c[2] as i32];
        let scale = component_scale(l, *c);
        let by = |of: [bool; 3]| {
            let part = |k: usize, x: char| if of[k] { slope(x, n[k]) } else { power(x, n[k]) };
            format!("{} * {} * {}", part(0, 'x'), part(1, 'y'), part(2, 'z'))
        };
        let turning = format!("vec3<f32>({}, {}, {})", by([true, false, false]), by([false, true, false]), by([false, false, true]));
        let o = format!("(c.func + {i}u) * b.points + c.at + q");
        write!(each, "let g{i} = {scale:e} * ({});\n", by([false; 3])).expect("a string");
        if gradients {
            write!(start, "var v{i} = vec4<f32>(0.0);\n").expect("a string");
            write!(each, "v{i} = v{i} + vec4<f32>(g{i} * rad, {scale:e} * rad * {turning} + g{i} * drad * d);\n").expect("a string");
            write!(end, "f[{o}] = v{i};\n").expect("a string");
        } else {
            write!(start, "var v{i} = 0.0;\nvar w{i} = 0.0;\n").expect("a string");
            write!(each, "v{i} = v{i} + g{i} * rad;\nif (b.gradient != 0u) {{ w{i} = w{i} + {scale:e} * rad * dot(s.yzw, {turning}) + g{i} * along; }}\n").expect("a string");
            write!(end, "phi[{o}] = v{i};\na[{o}] = s.x * v{i} + w{i};\n").expect("a string");
        }
    }
    let bindings = if gradients {
        "@group(0) @binding(5) var<storage, read_write> f: array<vec4<f32>>;"
    } else {
        "@group(0) @binding(5) var<storage, read> slopes: array<vec4<f32>>;\n@group(0) @binding(6) var<storage, read_write> phi: array<f32>;\n@group(0) @binding(7) var<storage, read_write> a: array<f32>;"
    };
    include_str!("matrix_cells.wgsl").replace("//BINDINGS", bindings).replace("//START", &start).replace("//EACH", &each).replace("//END", &end)
}

/// `matrix_tiles.wgsl` with a thread's 8 x 8 sums written out.
fn tiles_source() -> String {
    let each = |f: &dyn Fn(usize, usize) -> String| (0..64).map(|k| f(k / 8, k % 8)).collect::<Vec<_>>().join("\n");
    let rows: String = (0..8).map(|i| format!("let r{i} = ta[(row + {i}u) * 4u + q];\nlet c{i} = tb[(col + {i}u) * 4u + q];\n")).collect();
    include_str!("matrix_tiles.wgsl")
        .replace("//ZERO", &each(&|i, j| format!("var m{i}{j} = 0.0;")))
        .replace("//SUMS", &(rows + &each(&|i, j| format!("m{i}{j} = m{i}{j} + dot(r{i}, c{j});"))))
        .replace("//PUT", &each(&|i, j| format!("put(tile.x + row + {i}u, tile.y + col + {j}u, m{i}{j});")))
}

/// The card and its compiled shaders.
pub struct GpuMatrices {
    card: Arc<Card>,
    name: String,
}

impl GpuMatrices {
    /// The first GPU wgpu finds, or why there is none.
    pub fn new() -> Result<GpuMatrices, String> {
        GpuMatrices::with_room(HELD)
    }

    /// [`GpuMatrices::new`] with other bytes for a chunk's functions than its own.
    pub fn with_room(held: u64) -> Result<GpuMatrices, String> {
        let instance = wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle());
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            force_fallback_adapter: false,
            compatible_surface: None,
            ..Default::default()
        }))
        .map_err(|e| format!("no adapter: {e}"))?;
        let info = adapter.get_info();
        let clock = adapter.features() & wgpu::Features::TIMESTAMP_QUERY;
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
            label: Some("phys-gpu-matrix"),
            required_features: clock,
            required_limits: adapter.limits(),
            ..Default::default()
        }))
        .map_err(|e| format!("no device: {e}"))?;
        keeps_what_it_rounds_away(&device, &queue)?;
        // CHECKED=1 leaves in the bounds checks and loop counts wgpu writes into a shader,
        // to measure what they cost.
        let checks = if std::env::var_os("CHECKED").is_some() { wgpu::ShaderRuntimeChecks::checked() } else { wgpu::ShaderRuntimeChecks::unchecked() };
        // The parameters change from dispatch to dispatch within one submission, so their
        // binding takes an offset. The last `writes` are written.
        let pipeline = |label: &str, source: &str, reads: u32, writes: u32| {
            let source = format!("{}{source}", include_str!("matrix_head.wgsl"));
            // SAFETY: every index is within what `prepare` sized: cells, points, images and
            // primitives by its own lists, a chunk's functions by its padded points and
            // functions, the matrix by names below its order. Every loop ends.
            let module = unsafe { device.create_shader_module_trusted(wgpu::ShaderModuleDescriptor { label: Some(label), source: wgpu::ShaderSource::Wgsl(source.into()) }, checks) };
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
            device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some(label), layout: Some(&layout), module: &module, entry_point: Some("main"), compilation_options: options, cache: None })
        };
        let weighed = (0..=MOST_L).map(|l| pipeline("matrix functions", &cells_source(l, false), 5, 2)).collect();
        let gradients = (0..=MOST_L).map(|l| pipeline("matrix gradients", &cells_source(l, true), 4, 1)).collect();
        let tiles = pipeline("matrix tiles", &tiles_source(), 4, 2);
        let project = pipeline("matrix project", include_str!("matrix_project.wgsl"), 3, 1);
        let limits = device.limits();
        let held = held.min(limits.max_storage_buffer_binding_size as u64).min(limits.max_buffer_size) / 16 * 16;
        let room = |size: u64| device.create_buffer(&wgpu::BufferDescriptor { label: Some("a chunk's functions"), size, usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
        let room = (room(held), room(held / 4));
        let tick = (!clock.is_empty() && std::env::var_os("PHYS_PROFILE").is_some()).then(|| queue.get_timestamp_period() as f64 * 1e-9);
        Ok(GpuMatrices { card: Arc::new(Card { device, queue, weighed, gradients, tiles, project, room, tick }), name: format!("gpu matrices of changes (f32, {} via {:?})", info.name, info.backend) })
    }

    pub fn name(&self) -> &str {
        &self.name
    }
}

/// A thousandth-millionth added to one a thousand times, by `matrix_product.wgsl`'s
/// own sum. A compiler allowed to rearrange floating-point sums finds the second
/// number to be zero (Mesa's did, before `kept`), and the matrices would then be a
/// thousand batches' roundings out: such a card is refused.
const SUM: &str = "
@group(0) @binding(0) var<storage, read_write> v: array<f32>;
fn kept(x: f32) -> f32 {
    return bitcast<f32>(bitcast<u32>(x) ^ bitcast<u32>(v[3]));
}
@compute @workgroup_size(1)
fn main() {
    let x = v[2];
    for (var i = 0u; i < 1000u; i = i + 1u) {
        let h = v[0];
        let sum = kept(h + x);
        let back = kept(sum - h);
        v[0] = sum;
        v[1] = v[1] + (kept(h - kept(sum - back)) + kept(x - back));
    }
}";

pub(crate) fn keeps_what_it_rounds_away(device: &wgpu::Device, queue: &wgpu::Queue) -> Result<(), String> {
    let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("sum"), source: wgpu::ShaderSource::Wgsl(SUM.into()) });
    let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some("sum"), layout: None, module: &module, entry_point: Some("main"), compilation_options: Default::default(), cache: None });
    let v = device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("sum"), contents: bytemuck::cast_slice(&[1.0f32, 0.0, 1e-9, 0.0]), usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC });
    let back = device.create_buffer(&wgpu::BufferDescriptor { label: Some("sum back"), size: 12, usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
    let group = device.create_bind_group(&wgpu::BindGroupDescriptor { label: None, layout: &pipeline.get_bind_group_layout(0), entries: &[wgpu::BindGroupEntry { binding: 0, resource: v.as_entire_binding() }] });
    let mut encoder = device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("sum") });
    {
        let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("sum"), timestamp_writes: None });
        pass.set_pipeline(&pipeline);
        pass.set_bind_group(0, &group, &[]);
        pass.dispatch_workgroups(1, 1, 1);
    }
    encoder.copy_buffer_to_buffer(&v, 0, &back, 0, 12);
    queue.submit(Some(encoder.finish()));
    let slice = back.slice(..);
    slice.map_async(wgpu::MapMode::Read, |r| r.expect("the sum mapped"));
    device.poll(wgpu::PollType::wait_indefinitely()).map_err(|e| format!("the card did not answer: {e}"))?;
    let data = slice.get_mapped_range().map_err(|e| format!("the sum: {e}"))?;
    let got: &[f32] = bytemuck::cast_slice(&data);
    let sum = got[0] as f64 + got[1] as f64;
    if (sum - 1.000001).abs() < 1e-10 {
        Ok(())
    } else {
        Err(format!("the card's compiler drops what a sum rounds away: 1 and 1e-9 a thousand times made {sum:.12}"))
    }
}

/// Install the card's matrices for this process, returning its name; or why
/// not, in which case the processor's stay.
pub fn install_matrix() -> Result<String, String> {
    let gpu = GpuMatrices::new()?;
    let name = gpu.name.clone();
    phys::electrons::linear::follow::set_matrix_engine(Some(Arc::new(gpu)));
    Ok(name)
}

/// Some batches that follow one another, and every function any of them sees.
struct Chunk {
    /// Points and functions, padded.
    points: usize,
    funcs: usize,
    /// Its first point in what comes back, and its first name in `named`.
    point0: usize,
    func0: usize,
    /// Its cells of each angular momentum.
    cells: Vec<std::ops::Range<usize>>,
    /// Its tiles, all of them and those from the diagonal on.
    tiles: [std::ops::Range<usize>; 2],
}

/// One grid on the card.
struct OnCard {
    card: Arc<Card>,
    n: usize,
    /// Which of the ways prepared together, whose lists are the same.
    way: u32,
    chunks: Arc<Vec<Chunk>>,
    /// Workgroups to a batch's points.
    deep: u32,
    /// The grid's index of each point as the card has them, and as densities come
    /// back, where a chunk's padding has none.
    order: Arc<Vec<u32>>,
    padded: Arc<Vec<u32>>,
    cells: wgpu::Buffer,
    points: wgpu::Buffer,
    images: wgpu::Buffer,
    prims: wgpu::Buffer,
    named: wgpu::Buffer,
    tiles: wgpu::Buffer,
    slopes: wgpu::Buffer,
    /// The matrix in two numbers an element, and the densities.
    high: wgpu::Buffer,
    low: wgpu::Buffer,
    made: wgpu::Buffer,
    /// What comes back: the matrix's, or the densities.
    back: wgpu::Buffer,
}

/// The sign a shell's coefficients are counted from.
pub(crate) fn sign(s: &phys::electrons::basis::Shell) -> f64 {
    if s.coefficients.first().is_some_and(|c| *c < 0.0) { -1.0 } else { 1.0 }
}

/// For each shell the ways in which its coefficients are the other way round from its
/// primitives', a bit each; `None` where the ways differ in more than that.
pub(crate) fn signs_of_ways(ways: &[&Basis]) -> Option<Vec<u32>> {
    let first = ways[0];
    let same = |a: &phys::electrons::basis::Shell, b: &phys::electrons::basis::Shell| {
        let by = sign(a) * sign(b);
        a.l == b.l && a.centre == b.centre && a.exponents == b.exponents && a.coefficients.len() == b.coefficients.len() && a.coefficients.iter().zip(&b.coefficients).all(|(x, y)| *x == by * y)
    };
    let alike = ways.len() <= 24 && ways.iter().all(|w| w.shells.len() == first.shells.len() && w.shells.iter().zip(&first.shells).all(|(a, b)| same(a, b)));
    alike.then(|| (0..first.shells.len()).map(|s| ways.iter().enumerate().filter(|(_, w)| sign(&w.shells[s]) < 0.0).map(|(k, _)| 1 << k).sum()).collect())
}

impl MatrixEngine for GpuMatrices {
    fn prepare(&self, basis: &Basis, batches: &Batches, n: usize) -> Option<Box<dyn PointMatrix>> {
        self.prepare_ways(&[basis], batches, n)?.pop()
    }

    /// One set of lists for all, half a gigabyte for eight waters, each image with every
    /// way's sign.
    fn prepare_ways(&self, ways: &[&Basis], batches: &Batches, n: usize) -> Option<Vec<Box<dyn PointMatrix>>> {
        let (dev, basis) = (&self.card.device, *ways.first()?);
        if basis.shells.iter().any(|s| s.l > MOST_L) {
            return None;
        }
        // Images of one shell share its primitives, each with its own sign: a turned cell's
        // (`periodic::Cell::turned`) differ in nothing else.
        let signs: Vec<f64> = basis.shells.iter().map(sign).collect();
        let turned = signs_of_ways(ways)?;
        let mut prims: Vec<[f32; 2]> = Vec::new();
        let mut seen = std::collections::HashMap::new();
        let prim0: Vec<u32> = basis.shells.iter().zip(&signs).map(|(s, by)| {
            let key: Vec<u64> = s.exponents.iter().copied().chain(s.coefficients.iter().map(|c| by * c)).map(f64::to_bits).collect();
            *seen.entry(key).or_insert_with(|| {
                prims.extend(s.exponents.iter().zip(&s.coefficients).map(|(a, c)| [*a as f32, (by * c) as f32]));
                (prims.len() - s.exponents.len()) as u32
            })
        }).collect();
        // The batches of each chunk: as many as its room and its work allow.
        let room = self.card.room.0.size() as usize / 16;
        let some: Vec<usize> = (0..batches.batches.len()).filter(|&b| !batches.batches[b].0.is_empty() && !batches.batches[b].2.is_empty()).collect();
        let mut chunks: Vec<(Vec<usize>, Vec<bool>)> = Vec::new();
        let (mut points, mut funcs) = (0, 0);
        for &b in &some {
            let (pts, _, fs, _) = &batches.batches[b];
            if let Some((of, sees)) = chunks.last_mut() {
                let more = fs.iter().filter(|f| !sees[**f]).count();
                let (p, k) = ((points + pts.len()).next_multiple_of(POINTS), (funcs + more).next_multiple_of(FUNCS));
                if p * k <= room && p as f64 * (k as f64).powi(2) <= WORK_PER_CHUNK {
                    of.push(b);
                    fs.iter().for_each(|f| sees[*f] = true);
                    points += pts.len();
                    funcs += more;
                    continue;
                }
            }
            let mut sees = vec![false; n];
            fs.iter().for_each(|f| sees[*f] = true);
            chunks.push((vec![b], sees));
            (points, funcs) = (pts.len(), fs.len());
            if points.next_multiple_of(POINTS) * funcs.next_multiple_of(FUNCS) > room {
                return None;
            }
        }
        let (mut points, mut order, mut padded) = (Vec::<[f32; 4]>::new(), Vec::<u32>::new(), Vec::<u32>::new());
        let (mut cells, mut images, mut named, mut tiles) = (Vec::<Cell>::new(), Vec::<[f32; 4]>::new(), Vec::<u32>::new(), Vec::<[u32; 2]>::new());
        let mut made = Vec::new();
        for (of, sees) in chunks {
            let func0 = named.len();
            let mut place = vec![NONE; n];
            for f in (0..n).filter(|f| sees[*f]) {
                place[f] = (named.len() - func0) as u32;
                named.push(f as u32);
            }
            named.resize(func0 + (named.len() - func0).next_multiple_of(FUNCS), NONE);
            let point0 = padded.len();
            let mut by_l: Vec<Vec<Cell>> = vec![Vec::new(); MOST_L + 1];
            for b in of {
                let (pts, _, fs, shells) = &batches.batches[b];
                let shells = &shells.all();
                let middle: [f64; 3] = std::array::from_fn(|e| pts.iter().map(|p| p[e]).sum::<f64>() / pts.len() as f64);
                let near = |x: [f64; 3]| {
                    let x: [f64; 3] = std::array::from_fn(|e| x[e] - middle[e]);
                    let rest = x.map(|x| (x - x as f32 as f64) as f32);
                    [[x[0] as f32, x[1] as f32, x[2] as f32, 0.0], [rest[0], rest[1], rest[2], 0.0]]
                };
                // The images that go into one place among the functions, together.
                let mut places: std::collections::BTreeMap<u32, Vec<usize>> = std::collections::BTreeMap::new();
                let mut next = 0;
                for (i, &s) in shells.iter().enumerate() {
                    let slot = batches.slots_of(b).map_or(next, |f| f[i]);
                    next += basis.shells[s].size() as u32;
                    places.entry(slot).or_default().push(s);
                }
                for (slot, of) in places {
                    let (sh, slot) = (&basis.shells[of[0]], slot as usize);
                    // Different shells in one place would need primitives of their own, and
                    // a shell's functions are written one after another.
                    if of.iter().any(|s| prim0[*s] != prim0[of[0]] || basis.shells[*s].l != sh.l) || (0..sh.size()).any(|c| fs[slot + c] != fs[slot] + c) {
                        return None;
                    }
                    by_l[sh.l].push(Cell {
                        point0: (points.len() / 2) as u32,
                        at: (padded.len() - point0) as u32,
                        np: pts.len() as u32,
                        func: place[fs[slot]],
                        image0: (images.len() / 2) as u32,
                        images: of.len() as u32,
                        prim0: prim0[of[0]],
                        prims: sh.exponents.len() as u32,
                    });
                    images.extend(of.iter().flat_map(|s| {
                        let [x, rest] = near(basis.shells[*s].centre);
                        [[x[0], x[1], x[2], turned[*s] as f32], rest]
                    }));
                }
                points.extend(pts.iter().flat_map(|p| near(*p)));
                order.extend(batches.points_of(b).iter().map(|i| *i as u32));
                padded.extend(batches.points_of(b).iter().map(|i| *i as u32));
            }
            padded.resize(point0 + (padded.len() - point0).next_multiple_of(POINTS), NONE);
            let of_l = by_l.into_iter().map(|c| {
                let from = cells.len();
                cells.extend(c);
                from..cells.len()
            }).collect();
            let side = ((named.len() - func0) / FUNCS) as u32;
            let lists = [false, true].map(|upper| {
                let from = tiles.len();
                tiles.extend((0..side).flat_map(|i| (if upper { i } else { 0 }..side).map(move |j| [i, j])));
                from..tiles.len()
            });
            made.push(Chunk { points: padded.len() - point0, funcs: named.len() - func0, point0, func0, cells: of_l, tiles: lists });
        }
        let limits = dev.limits();
        let fits = |bytes: usize| bytes as u64 <= limits.max_storage_buffer_binding_size as u64 && bytes as u64 <= limits.max_buffer_size;
        if made.is_empty() || ![2 * n * n * 4, images.len() * 16, points.len() * 16, padded.len() * 16, cells.len() * 32, tiles.len() * 8].into_iter().all(fits) {
            return None;
        }
        let storage = |label: &str, bytes: &[u8]| dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some(label), contents: bytes, usage: wgpu::BufferUsages::STORAGE });
        let empty = |label: &str, size: usize, usage: wgpu::BufferUsages| dev.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size: size as u64, usage, mapped_at_creation: false });
        let total = wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST;
        let deep = cells.iter().map(|c| c.np.div_ceil(64)).max().unwrap_or(1);
        let lists = (storage("cells", bytemuck::cast_slice(&cells)), storage("points", bytemuck::cast_slice(&points)), storage("images", bytemuck::cast_slice(&images)), storage("primitives", bytemuck::cast_slice(&prims)), storage("names", bytemuck::cast_slice(&named)), storage("tiles", bytemuck::cast_slice(&tiles)));
        let (chunks, order, padded) = (Arc::new(made), Arc::new(order), Arc::new(padded));
        Some((0..ways.len() as u32).map(|way| Box::new(OnCard {
            card: self.card.clone(),
            n,
            way,
            deep,
            cells: lists.0.clone(),
            points: lists.1.clone(),
            images: lists.2.clone(),
            prims: lists.3.clone(),
            named: lists.4.clone(),
            tiles: lists.5.clone(),
            slopes: empty("slopes", order.len() * 16, wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST),
            high: empty("high", n * n * 4, total),
            low: empty("low", n * n * 4, total),
            made: empty("densities", padded.len() * 16, total),
            back: empty("back", (2 * n * n * 4).max(padded.len() * 16), wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST),
            chunks: chunks.clone(),
            order: order.clone(),
            padded: padded.clone(),
        }) as Box<dyn PointMatrix>).collect())
    }

    fn name(&self) -> &str {
        &self.name
    }

    /// DENSITIES=0 leaves them to the processor. A batch at a time they lost to it, a coarse
    /// step of eight waters 3.4 s with them for 2.9 on the owner's RTX 2060; many batches at
    /// a time they win, exchange-correlation 0.4 s of a coarse step for 1.7.
    fn makes_densities(&self) -> bool {
        std::env::var("DENSITIES").map_or(true, |d| d != "0")
    }
}

/// A pipeline over some workgroups.
struct Dispatch<'a> {
    pipeline: &'a wgpu::ComputePipeline,
    group: &'a wgpu::BindGroup,
    params: Params,
    size: [u32; 2],
}

impl OnCard {
    /// A pipeline's buffers; the parameters are all of the submission's.
    fn group(&self, pipeline: &wgpu::ComputePipeline, params: &wgpu::Buffer, of: &[&wgpu::Buffer]) -> wgpu::BindGroup {
        let size = std::num::NonZeroU64::new(std::mem::size_of::<Params>() as u64);
        let mut entries = vec![wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding { buffer: params, offset: 0, size }) }];
        entries.extend(of.iter().enumerate().map(|(i, b)| wgpu::BindGroupEntry { binding: i as u32 + 1, resource: b.as_entire_binding() }));
        self.card.device.create_bind_group(&wgpu::BindGroupDescriptor { label: None, layout: &pipeline.get_bind_group_layout(0), entries: &entries })
    }

    fn params_buffer(&self) -> wgpu::Buffer {
        let limits = self.card.device.limits();
        // A cell's dispatch may be cut in pieces, as may the tiles'.
        let most = limits.max_compute_workgroups_per_dimension as usize;
        let count: usize = self.chunks.iter().map(|c| c.cells.iter().map(|c| c.len().div_ceil(most)).sum::<usize>() + c.tiles[0].len().div_ceil(most) + 1).sum();
        self.card.device.create_buffer(&wgpu::BufferDescriptor { label: Some("parameters"), size: (count * self.stride()) as u64, usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false })
    }

    /// How far apart two dispatches' parameters are.
    fn stride(&self) -> usize {
        std::mem::size_of::<Params>().next_multiple_of(self.card.device.limits().min_uniform_buffer_offset_alignment as usize)
    }

    /// `over` in as many dispatches as the card's most workgroups ask.
    fn pieces<'a>(&self, pipeline: &'a wgpu::ComputePipeline, group: &'a wgpu::BindGroup, params: Params, over: &std::ops::Range<usize>, deep: u32) -> Vec<Dispatch<'a>> {
        let most = self.card.device.limits().max_compute_workgroups_per_dimension as usize;
        over.clone().step_by(most).map(|from| Dispatch { pipeline, group, params: Params { first: from as u32, ..params }, size: [(over.end - from).min(most) as u32, deep] }).collect()
    }

    /// Every chunk's functions and then what is made of them, a submission a chunk one
    /// after another without waiting, then `bytes` of what `back` is given; `read` has them.
    fn run(&self, what: &str, params: &wgpu::Buffer, parts: &[[Vec<Dispatch>; 2]], rooms: &[(&wgpu::Buffer, usize)], after: &dyn Fn(&mut wgpu::CommandEncoder), bytes: u64, clock: std::time::Instant, read: &mut dyn FnMut(&[u8])) {
        let (dev, queue) = (&self.card.device, &self.card.queue);
        let stride = self.stride();
        let mut all = vec![0u8; params.size() as usize];
        for (d, to) in parts.iter().flatten().flatten().zip(all.chunks_exact_mut(stride)) {
            to[..std::mem::size_of::<Params>()].copy_from_slice(bytemuck::bytes_of(&d.params));
        }
        queue.write_buffer(params, 0, &all);
        // Two readings a part.
        let readings = parts.len() as u32 * 4;
        let clocks = self.card.tick.filter(|_| readings <= wgpu::QUERY_SET_MAX_QUERIES).map(|tick| {
            let size = readings as u64 * 8;
            let buffer = |usage| dev.create_buffer(&wgpu::BufferDescriptor { label: Some("the card's clock"), size, usage, mapped_at_creation: false });
            (tick, dev.create_query_set(&wgpu::QuerySetDescriptor { label: Some("the card's clock"), ty: wgpu::QueryType::Timestamp, count: readings }), buffer(wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC), buffer(wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST))
        });
        let mut at = 0u32;
        for (k, (chunk, two)) in self.chunks.iter().zip(parts).enumerate() {
            let mut encoder = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("a chunk") });
            // Nothing where a batch does not see one of the chunk's functions.
            for (room, wide) in rooms {
                encoder.clear_buffer(room, 0, Some((chunk.points * chunk.funcs * wide) as u64));
            }
            for (part, dispatches) in two.iter().enumerate() {
                let first = (4 * k + 2 * part) as u32;
                let writes = clocks.as_ref().map(|c| wgpu::ComputePassTimestampWrites { query_set: &c.1, beginning_of_pass_write_index: Some(first), end_of_pass_write_index: Some(first + 1) });
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("a chunk"), timestamp_writes: writes });
                for d in dispatches {
                    pass.set_pipeline(d.pipeline);
                    pass.set_bind_group(0, d.group, &[at * stride as u32]);
                    pass.dispatch_workgroups(d.size[0], d.size[1], 1);
                    at += 1;
                }
            }
            if k + 1 == self.chunks.len() {
                after(&mut encoder);
                if let Some((_, set, from, to)) = &clocks {
                    encoder.resolve_query_set(set, 0..readings, from, 0);
                    encoder.copy_buffer_to_buffer(from, 0, to, 0, from.size());
                }
            }
            queue.submit(Some(encoder.finish()));
        }
        let given = clock.elapsed().as_secs_f64();
        let slice = self.back.slice(..bytes);
        slice.map_async(wgpu::MapMode::Read, |r| r.expect("what the card made"));
        if let Some(c) = &clocks {
            c.3.slice(..).map_async(wgpu::MapMode::Read, |r| r.expect("the card's clock"));
        }
        dev.poll(wgpu::PollType::wait_indefinitely()).expect("the card finished its chunks");
        let waited = clock.elapsed().as_secs_f64() - given;
        read(&slice.get_mapped_range().expect("what the card made"));
        self.back.unmap();
        if let Some((tick, _, _, to)) = &clocks {
            let data = to.slice(..).get_mapped_range().expect("the card's clock");
            let t: &[u64] = bytemuck::cast_slice(&data);
            let part = |p: usize| t.chunks_exact(4).map(|t| t[2 * p + 1].saturating_sub(t[2 * p]) as f64 * tick).sum::<f64>();
            let whole = t.iter().max().unwrap_or(&0).saturating_sub(*t.iter().min().unwrap_or(&0)) as f64 * tick;
            let work: f64 = self.chunks.iter().map(|c| c.points as f64 * (c.funcs as f64).powi(2)).sum();
            eprintln!("  card, {what}: {} chunks, {work:.2e} multiply-adds a whole matrix; given by {given:.3} s, waited {waited:.3}, read by {:.3}; by its own clock functions {:.3} s, products {:.3}, from first to last {whole:.3}", self.chunks.len(), clock.elapsed().as_secs_f64(), part(0), part(1));
        }
    }

    /// A chunk's parameters.
    fn of(&self, c: &Chunk) -> Params {
        Params { points: c.points as u32, funcs: c.funcs as u32, func0: c.func0 as u32, order: self.n as u32, way: self.way, ..Params::default() }
    }
}

/// `half` and its transpose together, a block at a time.
pub(crate) fn with_its_transpose(half: &[f64], n: usize) -> Matrix {
    let mut m = Matrix::zeros(n);
    const SIDE: usize = 32;
    for i in (0..n).step_by(SIDE) {
        for j in (0..n).step_by(SIDE) {
            for a in i..(i + SIDE).min(n) {
                for b in j..(j + SIDE).min(n) {
                    m.a[a * n + b] = half[a * n + b] + half[b * n + a];
                }
            }
        }
    }
    m
}

impl PointMatrix for OnCard {
    fn matrix(&mut self, s: &Slopes, gradient: bool) -> Matrix {
        let clock = std::time::Instant::now();
        let (card, n) = (&self.card, self.n);
        let up: Vec<[f32; 4]> = self.order.iter().map(|&i| {
            let i = i as usize;
            if gradient { [s[0][i] as f32, s[1][i] as f32, s[2][i] as f32, s[3][i] as f32] } else { [s[0][i] as f32, 0.0, 0.0, 0.0] }
        }).collect();
        card.queue.write_buffer(&self.slopes, 0, bytemuck::cast_slice(&up));
        let params = self.params_buffer();
        let cells = self.group(&card.weighed[0], &params, &[&self.cells, &self.points, &self.images, &self.prims, &self.slopes, &card.room.1, &card.room.0]);
        let cells: Vec<_> = card.weighed.iter().map(|_| cells.clone()).collect();
        let tiles = self.group(&card.tiles, &params, &[&card.room.1, &card.room.0, &self.named, &self.tiles, &self.high, &self.low]);
        let parts: Vec<[Vec<Dispatch>; 2]> = self.chunks.iter().map(|c| {
            let p = Params { gradient: gradient as u32, ..self.of(c) };
            let functions = c.cells.iter().enumerate().flat_map(|(l, over)| self.pieces(&card.weighed[l], &cells[l], p, over, self.deep)).collect();
            [functions, self.pieces(&card.tiles, &tiles, p, &c.tiles[!gradient as usize], 1)]
        }).collect();
        let mut clear = card.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("nothing yet") });
        clear.clear_buffer(&self.high, 0, None);
        clear.clear_buffer(&self.low, 0, None);
        card.queue.submit(Some(clear.finish()));
        let size = (n * n * 4) as u64;
        let mut half = vec![0.0; n * n];
        self.run("a matrix", &params, &parts, &[(&card.room.1, 4), (&card.room.0, 4)], &|e| {
            e.copy_buffer_to_buffer(&self.high, 0, &self.back, 0, size);
            e.copy_buffer_to_buffer(&self.low, 0, &self.back, size, size);
        }, 2 * size, clock, &mut |bytes| {
            let (high, low) = bytemuck::cast_slice::<u8, f32>(bytes).split_at(n * n);
            for ((x, h), l) in half.iter_mut().zip(high).zip(low) {
                *x = *h as f64 + *l as f64;
            }
        });
        with_its_transpose(&half, n)
    }

    fn density(&mut self, a: &[f64], b: &[f64], r: usize, points: usize) -> Option<AtPoints> {
        let clock = std::time::Instant::now();
        let card = &self.card;
        let mut all: AtPoints = std::array::from_fn(|_| vec![0.0; points]);
        if r == 0 {
            return Some(all);
        }
        // Two columns of both factors in four numbers, the columns padded to fours.
        let wide = r.next_multiple_of(4);
        let mut both = vec![[0.0f32; 2]; self.n * wide];
        for ((to, a), b) in both.chunks_exact_mut(wide).zip(a.chunks_exact(r)).zip(b.chunks_exact(r)) {
            to.iter_mut().zip(a.iter().zip(b)).for_each(|(to, (a, b))| *to = [*a as f32, *b as f32]);
        }
        if (both.len() * 8) as u64 > card.device.limits().max_storage_buffer_binding_size as u64 {
            return None;
        }
        let factors = card.device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("factors"), contents: bytemuck::cast_slice(&both), usage: wgpu::BufferUsages::STORAGE });
        let params = self.params_buffer();
        let cells = self.group(&card.gradients[0], &params, &[&self.cells, &self.points, &self.images, &self.prims, &card.room.0]);
        let project = self.group(&card.project, &params, &[&card.room.0, &self.named, &factors, &self.made]);
        let parts: Vec<[Vec<Dispatch>; 2]> = self.chunks.iter().map(|c| {
            let p = Params { columns: wide as u32, ..self.of(c) };
            let functions = c.cells.iter().enumerate().flat_map(|(l, over)| self.pieces(&card.gradients[l], &cells, p, over, self.deep)).collect();
            [functions, vec![Dispatch { pipeline: &card.project, group: &project, params: Params { first: c.point0 as u32, ..p }, size: [(c.points / POINTS) as u32, 1] }]]
        }).collect();
        let size = self.padded.len() as u64 * 16;
        self.run("densities", &params, &parts, &[(&card.room.0, 16)], &|e| e.copy_buffer_to_buffer(&self.made, 0, &self.back, 0, size), size, clock, &mut |bytes| {
            for (&i, x) in self.padded.iter().zip(bytemuck::cast_slice::<u8, [f32; 4]>(bytes)) {
                if i != NONE {
                    (0..4).for_each(|c| all[c][i as usize] = x[c] as f64);
                }
            }
        });
        Some(all)
    }
}
