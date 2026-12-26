//! Matrices of potentials' *changes* on the card, in single precision — the
//! liquid's solves, `docs/PLAY.md` Phase 6. The why, and why only changes, is in
//! `phys::electrons::linear::follow`, whose [`MatrixEngine`] this implements.
//!
//! At 27 waters each matrix is 4 to 17 trillion multiply-adds and there is one
//! or two an iteration. The card is sent the grid once: every batch's points and
//! the shells it sees, positions from the batch's own middle so that single
//! precision holds them. A matrix then costs four numbers a point up and the
//! matrix down. The functions' values are made on the card, batch by batch
//! (`matrix_values.wgsl`), multiplied, and added into a total kept in two numbers
//! an element (`matrix_product.wgsl`).
//!
//! The densities at the points go the same way (`follow`'s `density`): the
//! density matrix's factor up, forty numbers a function, and four a point back. The
//! functions' values and gradients are made again (`matrix_gradients.wgsl`) and
//! multiplied by the factor (`matrix_density.wgsl`).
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

/// Multiply-adds between two waits for the card, at most: a few tenths of a
/// second on the owner's RTX 2060. Windows resets a display driver whose work
/// runs past two.
const WORK_PER_SUBMIT: f64 = 1.5e11;

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Params {
    np: u32,
    k: u32,
    point0: u32,
    cell0: u32,
    cells: u32,
    func0: u32,
    n: u32,
    gradient: u32,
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

struct Card {
    device: wgpu::Device,
    queue: wgpu::Queue,
    values: wgpu::ComputePipeline,
    product: wgpu::ComputePipeline,
    gradients: wgpu::ComputePipeline,
    density: wgpu::ComputePipeline,
}

/// The card and its four compiled shaders.
pub struct GpuMatrices {
    card: Arc<Card>,
    name: String,
}

impl GpuMatrices {
    /// The first GPU wgpu finds, or why there is none.
    pub fn new() -> Result<GpuMatrices, String> {
        let instance = wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle());
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            force_fallback_adapter: false,
            compatible_surface: None,
            ..Default::default()
        }))
        .map_err(|e| format!("no adapter: {e}"))?;
        let info = adapter.get_info();
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
            label: Some("phys-gpu-matrix"),
            required_limits: adapter.limits(),
            ..Default::default()
        }))
        .map_err(|e| format!("no device: {e}"))?;
        keeps_what_it_rounds_away(&device, &queue)?;
        // The parameters change from batch to batch within one submission, so
        // their binding takes an offset.
        let layout = |label: &str, writes: &[bool]| {
            let mut entries = vec![wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::COMPUTE,
                ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: true, min_binding_size: None },
                count: None,
            }];
            for (i, write) in writes.iter().enumerate() {
                entries.push(wgpu::BindGroupLayoutEntry {
                    binding: i as u32 + 1,
                    visibility: wgpu::ShaderStages::COMPUTE,
                    ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Storage { read_only: !write }, has_dynamic_offset: false, min_binding_size: None },
                    count: None,
                });
            }
            device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some(label), entries: &entries })
        };
        let pipeline = |label: &str, source: &str, writes: &[bool]| {
            let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some(label), source: wgpu::ShaderSource::Wgsl(source.into()) });
            let groups = layout(label, writes);
            let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some(label), bind_group_layouts: &[Some(&groups)], ..Default::default() });
            device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some(label), layout: Some(&layout), module: &module, entry_point: Some("main"), compilation_options: Default::default(), cache: None })
        };
        let values = pipeline("matrix values", include_str!("matrix_values.wgsl"), &[false, false, false, false, false, false, true, true]);
        let product = pipeline("matrix product", include_str!("matrix_product.wgsl"), &[false, false, false, true, true]);
        let gradients = pipeline("matrix gradients", include_str!("matrix_gradients.wgsl"), &[false, false, false, false, false, true]);
        let density = pipeline("matrix density", include_str!("matrix_density.wgsl"), &[false, false, false, true]);
        Ok(GpuMatrices { card: Arc::new(Card { device, queue, values, product, gradients, density }), name: format!("gpu matrices of changes (f32, {} via {:?})", info.name, info.backend) })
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

/// One grid on the card.
struct OnCard {
    card: Arc<Card>,
    n: usize,
    batches: Vec<Params>,
    /// The grid's index of each point as the card has them.
    order: Vec<u32>,
    slopes: wgpu::Buffer,
    params: wgpu::Buffer,
    /// How far apart two batches' parameters are.
    stride: u32,
    high: wgpu::Buffer,
    low: wgpu::Buffer,
    back: wgpu::Buffer,
    values: wgpu::BindGroup,
    product: wgpu::BindGroup,
    gradients: wgpu::BindGroup,
    /// The functions with their gradients, the functions' places in the matrix, and
    /// the densities going out and coming back.
    f: wgpu::Buffer,
    funcs: wgpu::Buffer,
    made: wgpu::Buffer,
    made_back: wgpu::Buffer,
}

impl OnCard {
    /// Every batch's parameters, the last of them `last`.
    fn send_params(&self, last: u32) {
        let mut params = vec![0u8; self.batches.len() * self.stride as usize];
        for (p, to) in self.batches.iter().zip(params.chunks_exact_mut(self.stride as usize)) {
            let p = Params { gradient: last, ..*p };
            to[..std::mem::size_of::<Params>()].copy_from_slice(bytemuck::bytes_of(&p));
        }
        self.card.queue.write_buffer(&self.params, 0, &params);
    }

    /// The batches in runs of `WORK_PER_SUBMIT` at most.
    fn runs(&self) -> Vec<std::ops::Range<usize>> {
        let mut runs = Vec::new();
        let mut from = 0;
        while from < self.batches.len() {
            let (mut to, mut work) = (from, 0.0);
            while to < self.batches.len() && (to == from || work < WORK_PER_SUBMIT) {
                let b = &self.batches[to];
                work += b.np as f64 * (b.k as f64).powi(2);
                to += 1;
            }
            runs.push(from..to);
            from = to;
        }
        runs
    }
}

impl MatrixEngine for GpuMatrices {
    fn prepare(&self, basis: &Basis, batches: &Batches, n: usize) -> Option<Box<dyn PointMatrix>> {
        let dev = &self.card.device;
        let most_l = basis.shells.iter().map(|s| s.l).max().unwrap_or(0);
        if most_l > 6 {
            return None;
        }
        // Every angular momentum's components, and every shell's primitives.
        let (mut comps, mut comp0) = (Vec::<[f32; 4]>::new(), Vec::new());
        for l in 0..=most_l {
            let c = components(l);
            comp0.push((comps.len() as u32, c.len() as u32));
            comps.extend(c.iter().map(|c| [c[0] as f32, c[1] as f32, c[2] as f32, component_scale(l, *c) as f32]));
        }
        // Images of one shell share its primitives.
        let mut prims: Vec<[f32; 2]> = Vec::new();
        let mut seen = std::collections::HashMap::new();
        let prim0: Vec<u32> = basis.shells.iter().map(|s| {
            let key: Vec<u64> = s.exponents.iter().chain(&s.coefficients).map(|x| x.to_bits()).collect();
            *seen.entry(key).or_insert_with(|| {
                prims.extend(s.exponents.iter().zip(&s.coefficients).map(|(a, c)| [*a as f32, *c as f32]));
                (prims.len() - s.exponents.len()) as u32
            })
        }).collect();
        let (mut points, mut cells, mut images, mut funcs, mut order) = (Vec::<[f32; 4]>::new(), Vec::<Cell>::new(), Vec::<[f32; 4]>::new(), Vec::<u32>::new(), Vec::<u32>::new());
        let mut list = Vec::new();
        let mut widest = 1;
        for (bi, (pts, _, fs, shells)) in batches.batches.iter().enumerate() {
            let (np, k) = (pts.len(), fs.len());
            if np == 0 || k == 0 {
                continue;
            }
            widest = widest.max(np * k);
            let middle: [f64; 3] = std::array::from_fn(|e| pts.iter().map(|p| p[e]).sum::<f64>() / np as f64);
            let near = |x: [f64; 3]| [(x[0] - middle[0]) as f32, (x[1] - middle[1]) as f32, (x[2] - middle[2]) as f32, 0.0];
            // The images that go into one place among the functions, together.
            let mut places: std::collections::BTreeMap<u32, Vec<usize>> = std::collections::BTreeMap::new();
            let mut next = 0;
            for (i, &s) in shells.iter().enumerate() {
                let slot = batches.slots_of(bi).map_or(next, |f| f[i]);
                next += basis.shells[s].size() as u32;
                places.entry(slot).or_default().push(s);
            }
            list.push(Params { np: np as u32, k: k as u32, point0: points.len() as u32, cell0: cells.len() as u32, cells: places.len() as u32, func0: funcs.len() as u32, n: n as u32, gradient: 0 });
            for (slot, of) in places {
                let sh = &basis.shells[of[0]];
                // Different shells in one place would need primitives of their own.
                if of.iter().any(|s| prim0[*s] != prim0[of[0]] || basis.shells[*s].l != sh.l) {
                    return None;
                }
                cells.push(Cell { l: sh.l as u32, slot, image0: images.len() as u32, images: of.len() as u32, prim0: prim0[of[0]], prims: sh.exponents.len() as u32, comp0: comp0[sh.l].0, comps: comp0[sh.l].1 });
                images.extend(of.iter().map(|s| near(basis.shells[*s].centre)));
            }
            points.extend(pts.iter().map(|p| near(*p)));
            order.extend(batches.points_of(bi).iter().map(|i| *i as u32));
            funcs.extend(fs.iter().map(|f| *f as u32));
        }
        let limits = dev.limits();
        let fits = |bytes: usize| bytes as u64 <= limits.max_storage_buffer_binding_size as u64 && bytes as u64 <= limits.max_buffer_size;
        if list.is_empty() || ![n * n * 4, widest * 16, images.len() * 16, points.len() * 16, cells.len() * 32].into_iter().all(fits) {
            return None;
        }
        let storage = |label: &str, bytes: &[u8]| dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some(label), contents: bytes, usage: wgpu::BufferUsages::STORAGE });
        let empty = |label: &str, size: usize, usage: wgpu::BufferUsages| dev.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size: size as u64, usage, mapped_at_creation: false });
        let (points_b, cells_b, images_b, prims_b, comps_b, funcs_b) = (
            storage("points", bytemuck::cast_slice(&points)),
            storage("cells", bytemuck::cast_slice(&cells)),
            storage("images", bytemuck::cast_slice(&images)),
            storage("primitives", bytemuck::cast_slice(&prims)),
            storage("components", bytemuck::cast_slice(&comps)),
            storage("functions", bytemuck::cast_slice(&funcs)),
        );
        let slopes = empty("slopes", points.len() * 16, wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST);
        let phi = empty("phi", widest * 4, wgpu::BufferUsages::STORAGE);
        let a = empty("a", widest * 4, wgpu::BufferUsages::STORAGE);
        let f = empty("functions with gradients", widest * 16, wgpu::BufferUsages::STORAGE);
        let made = empty("densities", points.len() * 16, wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC);
        let made_back = empty("densities back", points.len() * 16, wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST);
        let total = wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST;
        let (high, low) = (empty("high", n * n * 4, total), empty("low", n * n * 4, total));
        let back = empty("back", 2 * n * n * 4, wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST);
        let stride = (std::mem::size_of::<Params>() as u32).next_multiple_of(limits.min_uniform_buffer_offset_alignment);
        let params = empty("params", list.len() * stride as usize, wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST);
        let group = |pipeline: &wgpu::ComputePipeline, of: &[&wgpu::Buffer]| {
            let mut entries = vec![wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding { buffer: &params, offset: 0, size: std::num::NonZeroU64::new(std::mem::size_of::<Params>() as u64) }) }];
            entries.extend(of.iter().enumerate().map(|(i, b)| wgpu::BindGroupEntry { binding: i as u32 + 1, resource: b.as_entire_binding() }));
            dev.create_bind_group(&wgpu::BindGroupDescriptor { label: None, layout: &pipeline.get_bind_group_layout(0), entries: &entries })
        };
        let values = group(&self.card.values, &[&points_b, &slopes, &cells_b, &images_b, &prims_b, &comps_b, &phi, &a]);
        let product = group(&self.card.product, &[&phi, &a, &funcs_b, &high, &low]);
        let gradients = group(&self.card.gradients, &[&points_b, &cells_b, &images_b, &prims_b, &comps_b, &f]);
        Some(Box::new(OnCard { card: self.card.clone(), n, batches: list, order, slopes, params, stride, high, low, back, values, product, gradients, f, funcs: funcs_b, made, made_back }))
    }

    fn name(&self) -> &str {
        &self.name
    }

    /// Not as the densities are made now: on the owner's RTX 2060 a coarse step went from
    /// 2.9 to 3.4 s by it, eight waters, against the processor's.
    fn makes_densities(&self) -> bool {
        false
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
        let (dev, queue, n) = (&self.card.device, &self.card.queue, self.n);
        let up: Vec<[f32; 4]> = self.order.iter().map(|&i| {
            let i = i as usize;
            if gradient { [s[0][i] as f32, s[1][i] as f32, s[2][i] as f32, s[3][i] as f32] } else { [s[0][i] as f32, 0.0, 0.0, 0.0] }
        }).collect();
        queue.write_buffer(&self.slopes, 0, bytemuck::cast_slice(&up));
        self.send_params(gradient as u32);
        let mut encoder = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("matrix") });
        encoder.clear_buffer(&self.high, 0, None);
        encoder.clear_buffer(&self.low, 0, None);
        for run in self.runs() {
            let (from, to) = (run.start, run.end);
            {
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("matrix"), timestamp_writes: None });
                for (i, b) in self.batches.iter().enumerate().take(to).skip(from) {
                    let offset = [i as u32 * self.stride];
                    pass.set_pipeline(&self.card.values);
                    pass.set_bind_group(0, &self.values, &offset);
                    pass.dispatch_workgroups(b.np.div_ceil(64), b.cells, 1);
                    pass.set_pipeline(&self.card.product);
                    pass.set_bind_group(0, &self.product, &offset);
                    pass.dispatch_workgroups(b.k.div_ceil(64), b.k.div_ceil(64), 1);
                }
            }
            if to == self.batches.len() {
                let size = (n * n * 4) as u64;
                encoder.copy_buffer_to_buffer(&self.high, 0, &self.back, 0, size);
                encoder.copy_buffer_to_buffer(&self.low, 0, &self.back, size, size);
            }
            queue.submit(Some(encoder.finish()));
            dev.poll(wgpu::PollType::wait_indefinitely()).expect("the card finished its batches");
            encoder = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("matrix") });
        }
        let slice = self.back.slice(..);
        slice.map_async(wgpu::MapMode::Read, |r| r.expect("the matrix mapped"));
        dev.poll(wgpu::PollType::wait_indefinitely()).expect("the card sent the matrix");
        let mut half = vec![0.0; n * n];
        {
            let data = slice.get_mapped_range().expect("the matrix's range");
            let v: &[f32] = bytemuck::cast_slice(&data);
            let (high, low) = v.split_at(n * n);
            for ((x, h), l) in half.iter_mut().zip(high).zip(low) {
                *x = *h as f64 + *l as f64;
            }
        }
        self.back.unmap();
        with_its_transpose(&half, n)
    }

    fn density(&mut self, a: &[f64], b: &[f64], r: usize, points: usize) -> Option<AtPoints> {
        let (dev, queue) = (&self.card.device, &self.card.queue);
        let mut all: AtPoints = std::array::from_fn(|_| vec![0.0; points]);
        if r == 0 {
            return Some(all);
        }
        // `matrix_density.wgsl`'s most columns.
        if r > 256 {
            return None;
        }
        let both: Vec<[f32; 2]> = a.iter().zip(b).map(|(a, b)| [*a as f32, *b as f32]).collect();
        let factors = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("factors"), contents: bytemuck::cast_slice(&both), usage: wgpu::BufferUsages::STORAGE });
        self.send_params(r as u32);
        let size = std::num::NonZeroU64::new(std::mem::size_of::<Params>() as u64);
        let mut entries = vec![wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding { buffer: &self.params, offset: 0, size }) }];
        entries.extend([&self.f, &self.funcs, &factors, &self.made].into_iter().enumerate().map(|(i, b)| wgpu::BindGroupEntry { binding: i as u32 + 1, resource: b.as_entire_binding() }));
        let density = dev.create_bind_group(&wgpu::BindGroupDescriptor { label: None, layout: &self.card.density.get_bind_group_layout(0), entries: &entries });
        for run in self.runs() {
            let last = run.end == self.batches.len();
            let mut encoder = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("density") });
            {
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("density"), timestamp_writes: None });
                for i in run {
                    let (b, offset) = (&self.batches[i], [i as u32 * self.stride]);
                    pass.set_pipeline(&self.card.gradients);
                    pass.set_bind_group(0, &self.gradients, &offset);
                    pass.dispatch_workgroups(b.np.div_ceil(64), b.cells, 1);
                    pass.set_pipeline(&self.card.density);
                    pass.set_bind_group(0, &density, &offset);
                    pass.dispatch_workgroups(b.np.div_ceil(4), 1, 1);
                }
            }
            if last {
                encoder.copy_buffer_to_buffer(&self.made, 0, &self.made_back, 0, self.order.len() as u64 * 16);
            }
            queue.submit(Some(encoder.finish()));
            dev.poll(wgpu::PollType::wait_indefinitely()).expect("the card finished its batches");
        }
        let slice = self.made_back.slice(..);
        slice.map_async(wgpu::MapMode::Read, |r| r.expect("the densities mapped"));
        dev.poll(wgpu::PollType::wait_indefinitely()).expect("the card sent the densities");
        {
            let data = slice.get_mapped_range().expect("the densities' range");
            let v: &[[f32; 4]] = bytemuck::cast_slice(&data);
            for (&i, x) in self.order.iter().zip(v) {
                (0..4).for_each(|c| all[c][i as usize] = x[c] as f64);
            }
        }
        self.made_back.unmap();
        Some(all)
    }
}
