//! The forces' sums over a grid on the card, in **double** precision: how
//! exchange-correlation and dispersion pull on each atom (`electrons::gradient`,
//! whose [`ForceEngine`] this implements).
//!
//! A force is a small remainder of large terms and has no last value to be a change
//! of, so what `matrix.rs` does in single precision cannot be done here. A card of the
//! owner's kind makes double-precision numbers at a 32nd of its single rate, which is
//! still a hundred thousand million multiply-adds a second; and the work is mostly
//! exponentials, which a processor does badly. The numbers are the processor's
//! to its own rounding.
//!
//! Three steps a batch: its functions with their gradients (`double_values.wgsl`),
//! those against the density's factor (`double_project.wgsl`), and, once the processor
//! has made a potential of the density, the functions moving with their atoms
//! (`double_moving.wgsl`, `double_sums.wgsl`). What the second step makes is kept for the
//! third where the card holds it for all the points, and made again where not.
//!
//! The electrostatics ask for less (`PointForces::density_alone`, `moving_by_density`):
//! the functions themselves, and their first derivatives against a weight. Those have
//! shaders of their own (`first_*.wgsl`), a quarter of the numbers and no second
//! derivatives, which can be made in either precision ([`First`]).
//!
//! `install_forces` puts it in place for a process.

use phys::electrons::basis::{component_scale, components, Basis};
use phys::electrons::gradient::{ForceEngine, Moving, PointForces};
use crate::matrix::with_its_transpose;
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::xc::AtPoints;
use phys::electrons::scf::Batches;
use std::sync::Arc;
use wgpu::util::DeviceExt;

/// Functions squared times points between two waits for the card, at most. A
/// thirty-second of `matrix.rs`'s would keep the same time if this were as much
/// work; it is a good deal less.
const WORK_PER_SUBMIT: f64 = 1e10;

/// The most the factor against the functions at all the points may take on the card.
const HELD: u64 = 1 << 30;

/// The widest factor `double_project.wgsl` takes.
const WIDEST: usize = 256;

/// The most primitives a shell may have for `first_*.wgsl`.
const PRIMITIVES: usize = 64;

/// The precision of the electrostatics' passes over the functions: of the density, and of
/// the functions moving against a weight. The sums over points are in double always.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum First {
    /// Left to the processor.
    None,
    Double,
    /// The density in double and the functions moving in single.
    DensityDouble,
    Single,
}

impl First {
    /// As the examples' `FIRST` names them; double where it is not set.
    pub fn from_env() -> First {
        match std::env::var("FIRST").as_deref() {
            Err(_) | Ok("double") => First::Double,
            Ok("none") => First::None,
            Ok("mixed") => First::DensityDouble,
            Ok("single") => First::Single,
            Ok(x) => panic!("FIRST is none, double, mixed or single, not {x}"),
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Params {
    np: u32,
    k: u32,
    point0: u32,
    cell0: u32,
    cells: u32,
    func0: u32,
    r: u32,
    held0: u32,
}

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Cell {
    l: u32,
    slot: u32,
    image0: u32,
    images: u32,
    prim0: u32,
    prims: u32,
    comp0: u32,
    comps: u32,
}

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Component {
    n: [u32; 4],
    scale: f64,
    unused: f64,
}

struct Card {
    device: wgpu::Device,
    queue: wgpu::Queue,
    values: wgpu::ComputePipeline,
    project: wgpu::ComputePipeline,
    moving: wgpu::ComputePipeline,
    sums: wgpu::ComputePipeline,
    product: wgpu::ComputePipeline,
    /// `first_*.wgsl`: values, project, moving.
    first: [wgpu::ComputePipeline; 3],
    /// Bytes to a number of the factor's products they keep.
    kept: u64,
    /// Whether they are asked for at all.
    asked: bool,
}

/// The card and its compiled shaders.
pub struct GpuForces {
    card: Arc<Card>,
    name: String,
    /// Double precision's rate as a part of single's.
    double: f64,
}

/// The part of its single rate that a card's double must reach to be given a solve's
/// matrices. Cards come in two kinds, a half or a third on one side and a 16th to a
/// 64th on the other, and this lies between. The owner's RTX 2060 is a 32nd, and with a
/// solve's first matrices and whole densities on it the first coarse step of eight waters
/// took 11.7 s for the processor's 5.8, and a visit to the full grid 9 s more.
const LARGE_PART: f64 = 0.2;

/// Multiply-adds alone, in one precision: what `double_part` times.
const RATE: &str = "
@group(0) @binding(0) var<storage, read_write> v: array<REAL>;
@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    var x = vec4<REAL>(v[id.x], v[id.x] + ONE, v[id.x] - ONE, v[id.x] * v[id.x]);
    let y = vec4<REAL>(v[id.x + 1u]);
    for (var i = 0u; i < 1024u; i = i + 1u) {
        x = x * y + y;
        x = x * y - y;
        x = x * y + y;
        x = x * y - y;
    }
    v[id.x] = x.x + x.y + x.z + x.w;
}";

/// How fast the card multiplies and adds in double, as a part of how fast in single:
/// the best of a few goes of each.
fn double_part(device: &wgpu::Device, queue: &wgpu::Queue) -> f64 {
    const THREADS: u32 = 1 << 16;
    let best = |real: &str, one: &str, size: u64| {
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("rate"), source: wgpu::ShaderSource::Wgsl(RATE.replace("REAL", real).replace("ONE", one).into()) });
        let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some("rate"), layout: None, module: &module, entry_point: Some("main"), compilation_options: Default::default(), cache: None });
        let v = device.create_buffer(&wgpu::BufferDescriptor { label: Some("rate"), size: (THREADS as u64 + 1) * size, usage: wgpu::BufferUsages::STORAGE, mapped_at_creation: false });
        let group = device.create_bind_group(&wgpu::BindGroupDescriptor { label: None, layout: &pipeline.get_bind_group_layout(0), entries: &[wgpu::BindGroupEntry { binding: 0, resource: v.as_entire_binding() }] });
        (0..4).map(|_| {
            let mut encoder = device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("rate") });
            {
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("rate"), timestamp_writes: None });
                pass.set_pipeline(&pipeline);
                pass.set_bind_group(0, &group, &[]);
                pass.dispatch_workgroups(THREADS / 64, 1, 1);
            }
            let clock = std::time::Instant::now();
            queue.submit(Some(encoder.finish()));
            let _ = device.poll(wgpu::PollType::wait_indefinitely());
            clock.elapsed().as_secs_f64()
        }).fold(f64::INFINITY, f64::min)
    };
    best("f32", "1.0", 4) / best("f64", "1.0lf", 8)
}

impl GpuForces {
    /// The first GPU wgpu finds, or why there is none that will do.
    pub fn new() -> Result<GpuForces, String> {
        GpuForces::with(First::Double)
    }

    /// [`GpuForces::new`], the electrostatics' passes in `first`.
    pub fn with(first: First) -> Result<GpuForces, String> {
        let instance = wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle());
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            force_fallback_adapter: false,
            compatible_surface: None,
            ..Default::default()
        }))
        .map_err(|e| format!("no adapter: {e}"))?;
        let info = adapter.get_info();
        if !adapter.features().contains(wgpu::Features::SHADER_F64) {
            return Err(format!("{} has no double precision", info.name));
        }
        if adapter.limits().max_storage_buffers_per_shader_stage < 11 {
            return Err(format!("{} takes too few buffers at once", info.name));
        }
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
            label: Some("phys-gpu-forces"),
            required_features: wgpu::Features::SHADER_F64,
            required_limits: adapter.limits(),
            ..Default::default()
        }))
        .map_err(|e| format!("no device: {e}"))?;
        // The parameters change from batch to batch within one submission, so
        // their binding takes an offset. The last `writes` are written.
        let pipeline = |label: &str, source: &str, reads: u32, writes: u32| {
            let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some(label), source: wgpu::ShaderSource::Wgsl(format!("{}{source}", include_str!("double_head.wgsl")).into()) });
            let buffer = |binding: u32, ty: wgpu::BufferBindingType| wgpu::BindGroupLayoutEntry {
                binding,
                visibility: wgpu::ShaderStages::COMPUTE,
                ty: wgpu::BindingType::Buffer { ty, has_dynamic_offset: binding == 0, min_binding_size: None },
                count: None,
            };
            let entries: Vec<_> = (0..=reads + writes).map(|i| buffer(i, if i == 0 { wgpu::BufferBindingType::Uniform } else { wgpu::BufferBindingType::Storage { read_only: i <= reads } })).collect();
            let groups = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some(label), entries: &entries });
            let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some(label), bind_group_layouts: &[Some(&groups)], ..Default::default() });
            device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some(label), layout: Some(&layout), module: &module, entry_point: Some("main"), compilation_options: Default::default(), cache: None })
        };
        let values = pipeline("force values", include_str!("double_values.wgsl"), 6, 1);
        let project = pipeline("force project", include_str!("double_project.wgsl"), 3, 2);
        let moving = pipeline("force moving", include_str!("double_moving.wgsl"), 10, 1);
        let sums = pipeline("force sums", include_str!("double_sums.wgsl"), 3, 2);
        let product = pipeline("double product", include_str!("double_product.wgsl"), 3, 1);
        let double = double_part(&device, &queue);
        let what = if double < LARGE_PART { "forces only" } else { "forces and whole matrices" };
        let types = |real: &str, kept: &str| {
            let exp = if real == "f32" { include_str!("single_exp.wgsl") } else { "fn exp_of(x: f64) -> f64 { return exp_neg(x); }" };
            format!("alias real = {real};\nalias kept = {kept};\nconst HELD_PRIMS: u32 = {PRIMITIVES}u;\n{exp}\n")
        };
        let single = |x: bool| if x { "f32" } else { "f64" };
        let (density, moved) = (single(first == First::Single), single(first != First::Double));
        let (kept, asked) = (if first == First::Double { 8 } else { 4 }, first != First::None);
        let first = [
            pipeline("first values", &(types(density, moved) + include_str!("first_values.wgsl")), 6, 1),
            pipeline("first project", &(types(density, moved) + include_str!("first_project.wgsl")), 3, 2),
            pipeline("first moving", &(types(moved, moved) + include_str!("first_moving.wgsl")), 10, 1),
        ];
        Ok(GpuForces { double, card: Arc::new(Card { device, queue, values, project, moving, sums, product, first, kept, asked }), name: format!("gpu forces (f64, {} via {:?}; double {double:.3} of single: {what})", info.name, info.backend) })
    }

    pub fn name(&self) -> &str {
        &self.name
    }
}

/// Install the card's forces for this process, returning its name; or why not, in
/// which case the processor's stay.
pub fn install_forces() -> Result<String, String> {
    let first = First::from_env();
    let gpu = GpuForces::with(first)?;
    let name = format!("{}, the electrostatics' functions {first:?}", gpu.name);
    phys::electrons::gradient::set_force_engine(Some(Arc::new(gpu)));
    Ok(name)
}

/// One grid on the card.
struct OnCard {
    card: Arc<Card>,
    n: usize,
    batches: Vec<Params>,
    /// The grid's index of each point as the card has them.
    order: Vec<u32>,
    /// How far apart two batches' parameters are.
    stride: u32,
    params: wgpu::Buffer,
    points: wgpu::Buffer,
    cells: wgpu::Buffer,
    images: wgpu::Buffer,
    centres: wgpu::Buffer,
    prims: wgpu::Buffer,
    comps: wgpu::Buffer,
    funcs: wgpu::Buffer,
    /// One batch's functions and one batch's shells' parts.
    f: wgpu::Buffer,
    parts: wgpu::Buffer,
    /// Four numbers a point down, and up.
    made: wgpu::Buffer,
    slopes: wgpu::Buffer,
    sums: wgpu::Buffer,
    back: wgpu::Buffer,
    /// The last factor taken, and its products with the functions at every point if
    /// they are all held.
    last: Option<Last>,
    /// Whether every shell has few enough primitives for `first_*.wgsl`.
    few: bool,
}

struct Last {
    l: Vec<f64>,
    factor: wgpu::Buffer,
    held: wgpu::Buffer,
    /// Whether what `held` is for has been made in it, for all the points.
    made: bool,
    /// Whether there is room for those of all the points.
    whole: bool,
    /// The functions alone (`first_project.wgsl`), or with their gradients.
    alone: bool,
}

impl ForceEngine for GpuForces {
    fn prepare(&self, basis: &Basis, batches: &Batches, n: usize) -> Option<Box<dyn PointForces>> {
        let dev = &self.card.device;
        let most_l = basis.shells.iter().map(|s| s.l).max().unwrap_or(0);
        if most_l > 6 {
            return None;
        }
        let (mut comps, mut comp0) = (Vec::<Component>::new(), Vec::new());
        for l in 0..=most_l {
            let c = components(l);
            comp0.push((comps.len() as u32, c.len() as u32));
            comps.extend(c.iter().map(|c| Component { n: [c[0] as u32, c[1] as u32, c[2] as u32, 0], scale: component_scale(l, *c), unused: 0.0 }));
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
        let (mut points, mut cells, mut images, mut funcs, mut order) = (Vec::<[f64; 4]>::new(), Vec::<Cell>::new(), Vec::<u32>::new(), Vec::<u32>::new(), Vec::<u32>::new());
        let mut list = Vec::new();
        let (mut widest, mut most_parts) = (1, 1);
        for (bi, (pts, _, fs, shells)) in batches.batches.iter().enumerate() {
            let (np, k) = (pts.len(), fs.len());
            if np == 0 || k == 0 {
                continue;
            }
            // The images that go into one place among the functions, together.
            let mut places: std::collections::BTreeMap<u32, Vec<usize>> = std::collections::BTreeMap::new();
            let mut next = 0;
            for (i, &s) in shells.iter().enumerate() {
                let slot = batches.slots_of(bi).map_or(next, |f| f[i]);
                next += basis.shells[s].size() as u32;
                places.entry(slot).or_default().push(s);
            }
            widest = widest.max(np * k);
            most_parts = most_parts.max(np * places.len());
            list.push(Params { np: np as u32, k: k as u32, point0: points.len() as u32, cell0: cells.len() as u32, cells: places.len() as u32, func0: funcs.len() as u32, r: 0, held0: 0 });
            for (slot, of) in places {
                let sh = &basis.shells[of[0]];
                // Different shells in one place would need primitives of their own.
                if of.iter().any(|s| prim0[*s] != prim0[of[0]] || basis.shells[*s].l != sh.l) {
                    return None;
                }
                // `double_moving.wgsl` reads a shell's functions' rows one after another.
                if (0..sh.size()).any(|c| fs[slot as usize + c] != fs[slot as usize] + c) {
                    return None;
                }
                cells.push(Cell { l: sh.l as u32, slot, image0: images.len() as u32, images: of.len() as u32, prim0: prim0[of[0]], prims: sh.exponents.len() as u32, comp0: comp0[sh.l].0, comps: comp0[sh.l].1 });
                images.extend(of.iter().map(|s| *s as u32));
            }
            points.extend(pts.iter().map(|p| [p[0], p[1], p[2], 0.0]));
            order.extend(batches.points_of(bi).iter().map(|i| *i as u32));
            funcs.extend(fs.iter().map(|f| *f as u32));
        }
        let limits = dev.limits();
        let fits = |bytes: usize| bytes as u64 <= limits.max_storage_buffer_binding_size as u64 && bytes as u64 <= limits.max_buffer_size;
        if list.is_empty() || ![n * 32, widest * 32, most_parts * 32, images.len() * 4, points.len() * 32, cells.len() * 32].into_iter().all(fits) {
            return None;
        }
        let storage = |label: &str, bytes: &[u8]| dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some(label), contents: bytes, usage: wgpu::BufferUsages::STORAGE });
        let empty = |label: &str, size: usize, usage: wgpu::BufferUsages| dev.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size: size as u64, usage, mapped_at_creation: false });
        let (up, down) = (wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST, wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC);
        let stride = (std::mem::size_of::<Params>() as u32).next_multiple_of(limits.min_uniform_buffer_offset_alignment);
        Some(Box::new(OnCard {
            card: self.card.clone(),
            n,
            stride,
            params: empty("params", list.len() * stride as usize, wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST),
            points: storage("points", bytemuck::cast_slice(&points)),
            cells: storage("cells", bytemuck::cast_slice(&cells)),
            images: storage("images", bytemuck::cast_slice(&images)),
            centres: storage("centres", bytemuck::cast_slice(&centres)),
            prims: storage("primitives", bytemuck::cast_slice(&prims)),
            comps: storage("components", bytemuck::cast_slice(&comps)),
            funcs: storage("functions", bytemuck::cast_slice(&funcs)),
            f: empty("functions with gradients", widest * 32, wgpu::BufferUsages::STORAGE),
            parts: empty("parts", most_parts * 32, wgpu::BufferUsages::STORAGE),
            made: empty("densities", points.len() * 32, down),
            slopes: empty("slopes", points.len() * 32, up),
            sums: empty("sums", n * 32, down | wgpu::BufferUsages::COPY_DST),
            back: empty("back", (points.len() + n) * 32, wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST),
            batches: list,
            order,
            last: None,
            few: basis.shells.iter().all(|s| s.exponents.len() <= PRIMITIVES),
        }))
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn serves_solves(&self) -> bool {
        self.double >= LARGE_PART
    }
}

/// What to do with each batch.
#[derive(Clone, Copy, PartialEq)]
enum Step {
    Values,
    Project,
    Moving,
    Sums,
    Product,
    FirstValues,
    FirstProject,
    FirstMoving,
}

impl OnCard {
    fn group(&self, pipeline: &wgpu::ComputePipeline, of: &[&wgpu::Buffer]) -> wgpu::BindGroup {
        let size = std::num::NonZeroU64::new(std::mem::size_of::<Params>() as u64);
        let mut entries = vec![wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding { buffer: &self.params, offset: 0, size }) }];
        entries.extend(of.iter().enumerate().map(|(i, b)| wgpu::BindGroupEntry { binding: i as u32 + 1, resource: b.as_entire_binding() }));
        self.card.device.create_bind_group(&wgpu::BindGroupDescriptor { label: None, layout: &pipeline.get_bind_group_layout(0), entries: &entries })
    }

    /// The steps for every batch in turn, and at the end `after` the last.
    fn run(&self, steps: &[(Step, wgpu::BindGroup)], before: &dyn Fn(&mut wgpu::CommandEncoder), after: &dyn Fn(&mut wgpu::CommandEncoder)) {
        let (dev, queue) = (&self.card.device, &self.card.queue);
        let mut from = 0;
        while from < self.batches.len() {
            let (mut to, mut work) = (from, 0.0);
            while to < self.batches.len() && (to == from || work < WORK_PER_SUBMIT) {
                let b = &self.batches[to];
                work += b.np as f64 * (b.k as f64).powi(2);
                to += 1;
            }
            let mut encoder = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("forces") });
            if from == 0 {
                before(&mut encoder);
            }
            {
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("forces"), timestamp_writes: None });
                for (i, b) in self.batches.iter().enumerate().take(to).skip(from) {
                    for (step, group) in steps {
                        let (pipeline, [x, y]) = match step {
                            Step::Values => (&self.card.values, [b.np.div_ceil(64), b.cells]),
                            Step::Project => (&self.card.project, [b.np.div_ceil(4), 1]),
                            Step::Moving => (&self.card.moving, [b.np.div_ceil(64), b.cells]),
                            Step::FirstValues => (&self.card.first[0], [b.np.div_ceil(64), b.cells]),
                            Step::FirstProject => (&self.card.first[1], [b.np.div_ceil(4), 1]),
                            Step::FirstMoving => (&self.card.first[2], [b.np.div_ceil(64), b.cells]),
                            Step::Sums => (&self.card.sums, [b.np.max(b.cells).div_ceil(64), 2]),
                            Step::Product => (&self.card.product, [b.k.div_ceil(64), b.k.div_ceil(64)]),
                        };
                        pass.set_pipeline(pipeline);
                        pass.set_bind_group(0, group, &[i as u32 * self.stride]);
                        pass.dispatch_workgroups(x, y, 1);
                    }
                }
            }
            if to == self.batches.len() {
                after(&mut encoder);
            }
            queue.submit(Some(encoder.finish()));
            dev.poll(wgpu::PollType::wait_indefinitely()).expect("the card finished its batches");
            from = to;
        }
    }

    /// Every batch's parameters, as `of` has them.
    fn send_params(&self, of: impl Fn(&Params) -> Params) {
        let mut params = vec![0u8; self.batches.len() * self.stride as usize];
        for (p, to) in self.batches.iter().zip(params.chunks_exact_mut(self.stride as usize)) {
            to[..std::mem::size_of::<Params>()].copy_from_slice(bytemuck::bytes_of(&of(p)));
        }
        self.card.queue.write_buffer(&self.params, 0, &params);
    }

    /// The factor on the card, room for its products with the functions `alone` or with
    /// their gradients too, and every batch's parameters.
    fn load(&mut self, l: &[f64], r: usize, alone: bool) -> Option<()> {
        if r == 0 || r > WIDEST {
            return None;
        }
        if self.last.as_ref().is_some_and(|x| x.alone == alone && x.l == l) {
            return Some(());
        }
        let dev = &self.card.device;
        let limits = dev.limits();
        let most = HELD.min(limits.max_storage_buffer_binding_size as u64).min(limits.max_buffer_size);
        let each = r as u64 * if alone { self.card.kept } else { 32 };
        let all = self.order.len() as u64 * each;
        let whole = all <= most;
        let widest = self.batches.iter().map(|b| b.np as usize).max().unwrap_or(1);
        // The last one's room is given back before this one's is asked for.
        self.last = None;
        let factor = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("factor"), contents: bytemuck::cast_slice(l), usage: wgpu::BufferUsages::STORAGE });
        let held = dev.create_buffer(&wgpu::BufferDescriptor { label: Some("held"), size: if whole { all } else { widest as u64 * each }, usage: wgpu::BufferUsages::STORAGE, mapped_at_creation: false });
        self.send_params(|p| Params { r: r as u32, held0: if whole { p.point0 * r as u32 } else { 0 }, ..*p });
        self.last = Some(Last { l: l.to_vec(), factor, held, made: false, whole, alone });
        Some(())
    }

    /// The groups of the first two steps.
    fn first_steps(&self) -> Vec<(Step, wgpu::BindGroup)> {
        let Last { factor, held, alone, .. } = self.last.as_ref().expect("a factor loaded");
        if *alone {
            let [values, project, _] = &self.card.first;
            return vec![
                (Step::FirstValues, self.group(values, &[&self.points, &self.cells, &self.images, &self.centres, &self.prims, &self.comps, &self.f])),
                (Step::FirstProject, self.group(project, &[&self.f, &self.funcs, factor, held, &self.made])),
            ];
        }
        vec![
            (Step::Values, self.group(&self.card.values, &[&self.points, &self.cells, &self.images, &self.centres, &self.prims, &self.comps, &self.f])),
            (Step::Project, self.group(&self.card.project, &[&self.f, &self.funcs, factor, held, &self.made])),
        ]
    }

    /// Four numbers for each of `count`, from the start of what came back.
    fn read(&self, count: usize, with: &mut dyn FnMut(&[[f64; 4]])) {
        let slice = self.back.slice(..count as u64 * 32);
        slice.map_async(wgpu::MapMode::Read, |r| r.expect("the sums mapped"));
        self.card.device.poll(wgpu::PollType::wait_indefinitely()).expect("the card sent the sums");
        {
            let data = slice.get_mapped_range().expect("the sums' range");
            with(bytemuck::cast_slice(&data));
        }
        self.back.unmap();
    }
}

impl OnCard {
    /// The density of the factor loaded, `with` each point's index on the grid.
    fn densities(&mut self, with: &mut dyn FnMut(usize, &[f64; 4])) {
        let count = self.order.len();
        self.run(&self.first_steps(), &|_| (), &|e| e.copy_buffer_to_buffer(&self.made, 0, &self.back, 0, count as u64 * 32));
        self.read(count, &mut |v| self.order.iter().zip(v).for_each(|(&i, x)| with(i as usize, x)));
        let last = self.last.as_mut().expect("a factor loaded");
        last.made = last.whole;
    }

    /// The functions moving, for the factor loaded and the slopes `s` at each of the
    /// grid's `points`.
    fn moved(&mut self, points: usize, s: &dyn Fn(usize) -> [f64; 4]) -> Moving {
        let up: Vec<[f64; 4]> = self.order.iter().map(|&i| s(i as usize)).collect();
        self.card.queue.write_buffer(&self.slopes, 0, bytemuck::cast_slice(&up));
        let Last { factor, held, made, alone, .. } = self.last.as_ref().expect("a factor loaded");
        let mut steps = if *made { Vec::new() } else { self.first_steps() };
        let (step, pipeline) = if *alone { (Step::FirstMoving, &self.card.first[2]) } else { (Step::Moving, &self.card.moving) };
        steps.push((step, self.group(pipeline, &[&self.points, &self.cells, &self.images, &self.centres, &self.prims, &self.comps, &self.funcs, factor, held, &self.slopes, &self.parts])));
        steps.push((Step::Sums, self.group(&self.card.sums, &[&self.parts, &self.cells, &self.funcs, &self.sums, &self.made])));
        let (count, n) = (self.order.len(), self.n);
        self.run(&steps, &|e| e.clear_buffer(&self.sums, 0, None), &|e| {
            e.copy_buffer_to_buffer(&self.made, 0, &self.back, 0, count as u64 * 32);
            e.copy_buffer_to_buffer(&self.sums, 0, &self.back, count as u64 * 32, n as u64 * 32);
        });
        let (mut sums, mut at): Moving = (Vec::new(), std::array::from_fn(|_| vec![0.0; points]));
        self.read(count + n, &mut |v| {
            for (&i, x) in self.order.iter().zip(v) {
                (0..3).for_each(|c| at[c][i as usize] = x[c]);
            }
            sums = v[count..].iter().map(|x| [x[0], x[1], x[2]]).collect();
        });
        (sums, at)
    }
}

impl PointForces for OnCard {
    fn density(&mut self, l: &[f64], r: usize, points: usize) -> Option<AtPoints> {
        self.load(l, r, false)?;
        let mut all: AtPoints = std::array::from_fn(|_| vec![0.0; points]);
        self.densities(&mut |i, x| (0..4).for_each(|c| all[c][i] = x[c]));
        Some(all)
    }

    fn moving(&mut self, l: &[f64], r: usize, s: &AtPoints) -> Option<Moving> {
        self.load(l, r, false)?;
        Some(self.moved(s[0].len(), &|i| std::array::from_fn(|c| s[c][i])))
    }

    fn density_alone(&mut self, l: &[f64], r: usize, points: usize) -> Option<Vec<f64>> {
        if !self.card.asked {
            return None;
        }
        self.load(l, r, self.few)?;
        let mut all = vec![0.0; points];
        self.densities(&mut |i, x| all[i] = x[0]);
        Some(all)
    }

    fn moving_by_density(&mut self, l: &[f64], r: usize, v: &[f64]) -> Option<Moving> {
        self.load(l, r, self.few)?;
        Some(self.moved(v.len(), &|i| [v[i], 0.0, 0.0, 0.0]))
    }

    fn matrix(&mut self, s: &AtPoints, gradient: bool) -> Option<Matrix> {
        let (dev, n) = (&self.card.device, self.n);
        let limits = dev.limits();
        let size = (n * n * 8) as u64;
        if size > limits.max_storage_buffer_binding_size as u64 || size > limits.max_buffer_size {
            return None;
        }
        // The parameters are a factor's no longer, nor is there need of its room.
        self.last = None;
        self.send_params(|p| Params { r: n as u32, held0: gradient as u32, ..*p });
        let up: Vec<[f64; 4]> = self.order.iter().map(|&i| std::array::from_fn(|c| if c == 0 || gradient { s[c][i as usize] } else { 0.0 })).collect();
        self.card.queue.write_buffer(&self.slopes, 0, bytemuck::cast_slice(&up));
        let buffer = |label: &str, usage: wgpu::BufferUsages| dev.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size, usage: usage | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
        let total = buffer("matrix", wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC);
        let back = buffer("matrix back", wgpu::BufferUsages::MAP_READ);
        let steps = [
            (Step::Values, self.group(&self.card.values, &[&self.points, &self.cells, &self.images, &self.centres, &self.prims, &self.comps, &self.f])),
            (Step::Product, self.group(&self.card.product, &[&self.f, &self.slopes, &self.funcs, &total])),
        ];
        self.run(&steps, &|e| e.clear_buffer(&total, 0, None), &|e| e.copy_buffer_to_buffer(&total, 0, &back, 0, size));
        let slice = back.slice(..);
        slice.map_async(wgpu::MapMode::Read, |r| r.expect("the matrix mapped"));
        dev.poll(wgpu::PollType::wait_indefinitely()).expect("the card sent the matrix");
        let data = slice.get_mapped_range().expect("the matrix's range");
        Some(with_its_transpose(bytemuck::cast_slice(&data), n))
    }
}
