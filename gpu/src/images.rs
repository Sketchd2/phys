//! The short potentials of every atom and image at a grid's points, on the card in
//! single precision: `phys::electrons::linear::images`, whose [`ImageEngine`] this
//! implements and which says what is left to the processor in double.
//!
//! Two passes. `images_values.wgsl` reads: one invocation a point sums the
//! potentials, and for the forces their gradients. `images_spread.wgsl` is the
//! transpose, which adds many points into one table; without atomics on floats
//! each number of the table must be one invocation's, so the processor first sorts
//! the pairs of a point and an image by the nodes they add into. That is a distance
//! and a search a pair, some twentieth of what the pair costs done whole there.
//!
//! **What keeps single precision enough.** A position is two singles, the first a
//! multiple of 2^-12 bohr, so that a separation is good to its own size and not to
//! the box's. The place among the radial nodes is found from the nearest one, not
//! from the end. The sums over images are kept in two numbers. No constant that
//! every pair shares is rounded: an error common to them all does not average out.
//!
//! The work goes over in pieces with a wait between: Windows resets a display
//! driver whose work runs past two seconds.

use phys::electrons::linear::images::{set_image_engine, AtomTable, ImageEngine, Pulled, Reached};
use phys::electrons::scf::parallel_interleaved;
use std::sync::Arc;
use std::time::Instant;
use wgpu::util::DeviceExt;

/// Pairs of a point and an image between two waits, at most (or one workgroup's).
/// A pair with its gradient is some 4,000 operations: 3e10, a fiftieth of a second
/// at a quarter of an RTX 2060's peak. Unmeasured there, so with room to be wrong
/// by a factor of twenty before Windows' two seconds.
const PAIRS: usize = 8_000_000;

/// The same for the transpose, which takes about twice as long a pair.
const PAIRS_SPREAD: usize = 4_000_000;

/// Pairs one workgroup of the transpose takes, at most.
const PAIRS_A_JOB: usize = 8192;

/// Workgroups of the transpose in one dispatch, at most: what they leave is 3 kB each
/// and a binding may be 128 MiB.
const JOBS: usize = 16384;

/// Points a workgroup.
const GROUP: usize = 64;

/// `images_spread.wgsl` has room for this degree.
const MOST_L: usize = 12;

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Params {
    w: u32,
    nodes: u32,
    atoms: u32,
    atom0: u32,
    per_atom: u32,
    per_h: f32,
    zero: u32,
    _pad: u32,
}

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Point {
    high: [f32; 3],
    weight: f32,
    low: [f32; 3],
    owner: u32,
    without: u32,
    _pad: [u32; 3],
}

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Image {
    high: [f32; 3],
    atom: u32,
    low: [f32; 3],
    _pad: u32,
}

/// The card and its three compiled shaders.
pub struct GpuImages {
    device: wgpu::Device,
    queue: wgpu::Queue,
    values: wgpu::ComputePipeline,
    slopes: wgpu::ComputePipeline,
    spread: wgpu::ComputePipeline,
    name: String,
}

impl GpuImages {
    /// The first GPU wgpu finds, or why there is none.
    pub fn new() -> Result<GpuImages, String> {
        let instance = wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle());
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            force_fallback_adapter: false,
            compatible_surface: None,
            ..Default::default()
        }))
        .map_err(|e| format!("no adapter: {e}"))?;
        let info = adapter.get_info();
        // wgpu's own limits, not the adapter's: whatever runs here runs anywhere.
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor { label: Some("phys-gpu-images"), ..Default::default() })).map_err(|e| format!("no device: {e}"))?;
        super::matrix::keeps_what_it_rounds_away(&device, &queue)?;
        let pipeline = |label: &str, first: &str, rest: &str| {
            let source = format!("{first}{}{rest}", include_str!("images_common.wgsl"));
            let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some(label), source: wgpu::ShaderSource::Wgsl(source.into()) });
            device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some(label), layout: None, module: &module, entry_point: Some("main"), compilation_options: Default::default(), cache: None })
        };
        let values = pipeline("images' potentials", "const GRADIENT: bool = false;\n", include_str!("images_values.wgsl"));
        let slopes = pipeline("images' gradients", "const GRADIENT: bool = true;\n", include_str!("images_values.wgsl"));
        let spread = pipeline("images' transpose", "", include_str!("images_spread.wgsl"));
        Ok(GpuImages { device, queue, values, slopes, spread, name: format!("gpu images (f32, {} via {:?})", info.name, info.backend) })
    }

    fn storage(&self, label: &str, bytes: &[u8]) -> wgpu::Buffer {
        self.device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some(label), contents: bytes, usage: wgpu::BufferUsages::STORAGE })
    }

    fn result(&self, label: &str, bytes: usize) -> wgpu::Buffer {
        self.device.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size: bytes as u64, usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC, mapped_at_creation: false })
    }

    /// One dispatch of `groups` workgroups over the buffers `bound`, in order, and
    /// what it leaves in the `results` among them.
    fn run(&self, pipeline: &wgpu::ComputePipeline, bound: &[&wgpu::Buffer], groups: usize, results: &[&wgpu::Buffer]) -> Vec<Vec<f32>> {
        let entries: Vec<wgpu::BindGroupEntry> = bound.iter().enumerate().map(|(i, b)| wgpu::BindGroupEntry { binding: i as u32, resource: b.as_entire_binding() }).collect();
        let bind = self.device.create_bind_group(&wgpu::BindGroupDescriptor { label: None, layout: &pipeline.get_bind_group_layout(0), entries: &entries });
        let backs: Vec<wgpu::Buffer> = results.iter().map(|b| self.device.create_buffer(&wgpu::BufferDescriptor { label: Some("back"), size: b.size(), usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false })).collect();
        let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("images") });
        {
            let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("images"), timestamp_writes: None });
            pass.set_pipeline(pipeline);
            pass.set_bind_group(0, &bind, &[]);
            pass.dispatch_workgroups(groups as u32, 1, 1);
        }
        for (from, to) in results.iter().zip(&backs) {
            encoder.copy_buffer_to_buffer(from, 0, to, 0, from.size());
        }
        self.queue.submit(Some(encoder.finish()));
        for b in &backs {
            b.slice(..).map_async(wgpu::MapMode::Read, |r| r.expect("the sums mapped"));
        }
        self.device.poll(wgpu::PollType::wait_indefinitely()).expect("the card finished its images");
        backs.iter().map(|b| bytemuck::cast_slice(&b.slice(..).get_mapped_range().expect("the sums' range")).to_vec()).collect()
    }

    fn sums(&self, at: &Reached, weights: Option<&[f64]>) -> Option<Pulled> {
        let clock = Instant::now();
        // PHYS_PROFILE: how long the longest wait for the card was, and all of them.
        let (mut longest, mut waited, mut waits) = (0.0f64, 0.0, 0);
        let mut timed = |run: &dyn Fn() -> Vec<Vec<f32>>| {
            let clock = Instant::now();
            let got = run();
            let t = clock.elapsed().as_secs_f64();
            (longest, waited, waits) = (longest.max(t), waited + t, waits + 1);
            got
        };
        let set = Prepared::new(at, weights)?;
        let na = at.atoms.len();
        let nlm = set.nlm;
        let mut out = Pulled { potential: vec![0.0; at.points.len()], gradient: vec![[0.0; 3]; na], sources: if weights.is_some() { vec![vec![0.0; (set.nodes + 2) * nlm]; na] } else { Vec::new() } };
        if set.images.is_empty() || at.points.is_empty() {
            return Some(out);
        }
        let limit = self.device.limits().max_storage_buffer_binding_size as u64;
        let (u_bytes, i_bytes): (&[u8], &[u8]) = (bytemuck::cast_slice(&set.u), bytemuck::cast_slice(&set.images));
        if [u_bytes, i_bytes].iter().any(|b| b.len() as u64 > limit) {
            return None;
        }
        let params = Params { w: at.lmax as u32 + 1, nodes: set.nodes as u32, atoms: na as u32, atom0: set.order.len() as u32, per_atom: set.nodes as u32 + 3, per_h: ((set.nodes + 1) as f64 / std::f64::consts::PI) as f32, zero: 0, _pad: 0 };
        let params = self.device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("params"), contents: bytemuck::bytes_of(&params), usage: wgpu::BufferUsages::UNIFORM });
        let (images, radial, u) = (self.storage("images", i_bytes), self.storage("radial", bytemuck::cast_slice(&set.radial)), self.storage("u", u_bytes));
        // The potentials.
        for piece in set.pieces(PAIRS, u16::MAX as usize) {
            let groups = &set.lists[piece.clone()];
            let first = piece.start * GROUP;
            let points = &set.points[first..(piece.end * GROUP).min(set.points.len())];
            let mut lists: Vec<u32> = Vec::new();
            let heads: Vec<[u32; 4]> = groups.iter().enumerate().map(|(g, list)| {
                let from = lists.len() as u32;
                lists.extend(list);
                [(g * GROUP) as u32, GROUP.min(points.len() - g * GROUP) as u32, from, lists.len() as u32]
            }).collect();
            if lists.is_empty() {
                continue;
            }
            let (points_b, heads_b, lists_b) = (self.storage("points", bytemuck::cast_slice(points)), self.storage("groups", bytemuck::cast_slice(&heads)), self.storage("lists", bytemuck::cast_slice(&lists)));
            let values = self.result("values", points.len() * 16);
            // The potentials' shader names this one too, and never reaches it.
            let pulls = self.result("pulls", if weights.is_some() { groups.len() * na * 16 } else { 16 });
            let bound = [&params, &points_b, &images, &radial, &heads_b, &lists_b, &u, &values, &pulls];
            if weights.is_none() {
                let got = timed(&|| self.run(&self.values, &bound, groups.len(), &[&values]));
                for (to, v) in out.potential[first..].iter_mut().zip(got[0].chunks_exact(4)) {
                    *to = v[0] as f64;
                }
                continue;
            }
            let got = timed(&|| self.run(&self.slopes, &bound, groups.len(), &[&values, &pulls]));
            for (p, v) in got[0].chunks_exact(4).enumerate() {
                let p = first + p;
                out.potential[p] = v[0] as f64;
                let (a, own) = (weights.expect("just looked")[p], at.without[p].0);
                for e in 0..3 {
                    out.gradient[own][e] += a * v[e + 1] as f64;
                }
            }
            for (i, v) in got[1].chunks_exact(4).enumerate() {
                for e in 0..3 {
                    out.gradient[i % na][e] -= v[e] as f64;
                }
            }
        }
        let pairs: usize = set.lists.iter().map(|l| l.len() * GROUP).sum();
        if weights.is_none() {
            if std::env::var_os("PHYS_PROFILE").is_some() {
                eprintln!("  images: {} points, {pairs} pairs looked at, {:.2} s, {waited:.2} of them waiting for the card {waits} times, {longest:.3} at most", at.points.len(), clock.elapsed().as_secs_f64());
            }
            return Some(out);
        }
        let mut added = 0;
        // The transpose.
        let first_image = self.storage("first images", bytemuck::cast_slice(&set.first_image));
        let row = set.order.len();
        for piece in set.pieces(PAIRS_SPREAD, (1 << 16) / GROUP) {
            let first = piece.start * GROUP;
            let points = &set.points[first..(piece.end * GROUP).min(set.points.len())];
            let (jobs, pairs) = set.sorted(at, piece.clone());
            added += pairs.len();
            if jobs.is_empty() {
                continue;
            }
            let (points_b, pairs_b) = (self.storage("points", bytemuck::cast_slice(points)), self.storage("pairs", bytemuck::cast_slice(&pairs)));
            for jobs in jobs.chunks(JOBS) {
                let jobs_b = self.storage("jobs", bytemuck::cast_slice(jobs));
                let sums = self.result("sums", jobs.len() * row * 32);
                let got = timed(&|| self.run(&self.spread, &[&params, &points_b, &images, &radial, &jobs_b, &pairs_b, &first_image, &sums], jobs.len(), &[&sums]));
                for (job, got) in jobs.iter().zip(got[0].chunks_exact(row * 8)) {
                    let to = &mut out.sources[job[0] as usize][job[1] as usize * nlm..];
                    for (&(plus, minus, by), v) in set.order.iter().zip(got.chunks_exact(8)) {
                        for k in 0..4 {
                            to[k * nlm + plus] += by * v[2 * k] as f64;
                            if minus != plus {
                                to[k * nlm + minus] += by * v[2 * k + 1] as f64;
                            }
                        }
                    }
                }
            }
        }
        if std::env::var_os("PHYS_PROFILE").is_some() {
            eprintln!("  images with gradients: {} points, {pairs} pairs looked at, {added} put back, {:.2} s, {waited:.2} of them waiting for the card {waits} times, {longest:.3} at most", at.points.len(), clock.elapsed().as_secs_f64());
        }
        Some(out)
    }
}

/// A position as the shaders hold it: a multiple of 2^-12 bohr, exact in single
/// precision to 4,096 bohr, and the rest.
fn split(x: [f64; 3]) -> ([f32; 3], [f32; 3]) {
    let high = x.map(|x| (x * 4096.0).round() / 4096.0);
    (high.map(|x| x as f32), std::array::from_fn(|e| (x[e] - high[e]) as f32))
}

/// Everything in the shaders' order and precision.
struct Prepared {
    nodes: usize,
    nlm: usize,
    /// The places of `(l, m)` and `(l, -m)` among the harmonics, by order `m` and
    /// then degree `l`, which is how the shaders go through them, and what the
    /// harmonic is of the polynomial they make. The factor goes into the table: in
    /// the recurrence it would be rounded once for every pair alike (1 / sqrt(4 pi)
    /// by 5e-8 of itself), and eight waters' energy was 1e-6 hartree out for 1e-7.
    order: Vec<(usize, usize, f64)>,
    radial: Vec<[f32; 4]>,
    u: Vec<[f32; 2]>,
    points: Vec<Point>,
    images: Vec<Image>,
    centres: Vec<[f64; 3]>,
    /// Each atom's first image, and one past the last atom's last.
    first_image: Vec<u32>,
    /// For each group of points, the images that reach the box round it.
    lists: Vec<Vec<u32>>,
}

impl Prepared {
    fn new(at: &Reached, weights: Option<&[f64]>) -> Option<Prepared> {
        let w = at.lmax + 1;
        let nlm = w * w;
        let nodes = at.atoms.first()?.nodes;
        let far = at.points.iter().flatten().chain(&at.lengths).fold(0.0f64, |a, x| a.max(x.abs())) + at.atoms.iter().fold(0.0f64, |a, t| a.max(t.reach));
        if at.lmax > MOST_L || nodes < 2 || at.atoms.iter().any(|a| a.nodes != nodes || a.u.len() != (nodes + 2) * nlm) || !(far < 2000.0) {
            return None;
        }
        // A harmonic is `norm lead` times a polynomial in z whose leading coefficient
        // is one, times (x + i y)^m: norm sqrt((2l + 1) / 4 pi (l - m)! / (l + m)!),
        // with the root of two for m > 0, and lead (2l - 1)!! / (l - m)!.
        let norm = |l: usize, m: usize| {
            let ratio: f64 = (l - m + 1..=l + m).map(|k| k as f64).product();
            ((2 * l + 1) as f64 / (4.0 * std::f64::consts::PI) / ratio * if m > 0 { 2.0 } else { 1.0 }).sqrt()
        };
        let (mut order, mut radial) = (Vec::new(), Vec::new());
        for m in 0..w {
            for l in m..w {
                let lead = (1..=l).map(|k| (2 * k - 1) as f64).product::<f64>() / (1..=l - m).map(|k| k as f64).product::<f64>();
                order.push((l * l + l + m, l * l + l - m, norm(l, m) * lead));
                let b = if l < m + 2 { 0.0 } else { ((l - 1).pow(2) - m * m) as f64 / (4 * (l - 1).pow(2) - 1) as f64 };
                radial.push([b as f32, 0.0, 0.0, 0.0]);
            }
        }
        let mut u = Vec::with_capacity(at.atoms.len() * (nodes + 2) * order.len());
        for a in at.atoms {
            radial.push([a.scale as f32, (a.reach * a.reach) as f32, 0.0, 0.0]);
            for j in 0..nodes + 2 {
                let r = radius(a, j);
                // The two at the ends are never the nearest.
                radial.push(if j == 0 || j == nodes + 1 { [0.0; 4] } else { [r as f32, (a.scale / r).sqrt() as f32, (a.scale / r) as f32, (r - r as f32 as f64) as f32] });
            }
            for row in a.u.chunks_exact(nlm) {
                u.extend(order.iter().map(|&(plus, minus, by)| [(by * row[plus]) as f32, if plus == minus { 0.0 } else { (by * row[minus]) as f32 }]));
            }
        }
        // Each atom's images that any point could have.
        let bounds = |points: &[[f64; 3]]| {
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for p in points {
                for e in 0..3 {
                    lo[e] = lo[e].min(p[e]);
                    hi[e] = hi[e].max(p[e]);
                }
            }
            (lo, hi)
        };
        let (lo, hi) = bounds(at.points);
        let l = at.lengths;
        let (mut images, mut centres, mut first_image, mut boxes) = (Vec::new(), Vec::new(), vec![0u32], Vec::new());
        for (b, a) in at.atoms.iter().enumerate() {
            let from: [i32; 3] = std::array::from_fn(|e| ((lo[e] - a.reach - a.centre[e]) / l[e]).floor() as i32);
            let to: [i32; 3] = std::array::from_fn(|e| ((hi[e] + a.reach - a.centre[e]) / l[e]).ceil() as i32);
            let many: [i32; 3] = std::array::from_fn(|e| to[e] - from[e] + 1);
            if a.reach > 0.0 {
                for i in from[0]..=to[0] {
                    for j in from[1]..=to[1] {
                        for k in from[2]..=to[2] {
                            let c = [a.centre[0] + i as f64 * l[0], a.centre[1] + j as f64 * l[1], a.centre[2] + k as f64 * l[2]];
                            let (high, low) = split(c);
                            images.push(Image { high, atom: b as u32, low, _pad: 0 });
                            centres.push(c);
                        }
                    }
                }
            }
            if images.len() - *first_image.last().expect("one at least") as usize > 1 << 16 {
                return None;
            }
            boxes.push((from, many));
            first_image.push(images.len() as u32);
        }
        let points = at.points.iter().zip(at.without).enumerate().map(|(p, (x, (own, k)))| {
            let (high, low) = split(*x);
            let (from, many) = boxes[*own];
            let i: [i32; 3] = std::array::from_fn(|e| k[e] - from[e]);
            let listed = at.atoms[*own].reach > 0.0 && (0..3).all(|e| i[e] >= 0 && i[e] < many[e]);
            let without = if listed { first_image[*own] + ((i[0] * many[1] + i[1]) * many[2] + i[2]) as u32 } else { u32::MAX };
            Point { high, weight: weights.map_or(0.0, |w| w[p] as f32), low, owner: *own as u32, without, _pad: [0; 3] }
        }).collect();
        let mut lists = vec![Vec::new(); at.points.len().div_ceil(GROUP)];
        for (g, list) in parallel_interleaved(lists.len(), &|it: &mut dyn Iterator<Item = usize>| {
            it.map(|g| {
                let (lo, hi) = bounds(&at.points[g * GROUP..((g + 1) * GROUP).min(at.points.len())]);
                let near = |(c, i): (&[f64; 3], &Image)| {
                    let gap: f64 = (0..3).map(|e| (lo[e] - c[e]).max(c[e] - hi[e]).max(0.0).powi(2)).sum();
                    gap <= at.atoms[i.atom as usize].reach.powi(2) * (1.0 + 1e-6)
                };
                (g, centres.iter().zip(&images).enumerate().filter(|(_, x)| near(*x)).map(|(i, _)| i as u32).collect::<Vec<u32>>())
            }).collect::<Vec<_>>()
        }).into_iter().flatten() {
            lists[g] = list;
        }
        Some(Prepared { nodes, nlm, order, radial, u, points, images, centres, first_image, lists })
    }

    /// The groups in runs of at most `most` groups and about `pairs` pairs.
    fn pieces(&self, pairs: usize, most: usize) -> Vec<std::ops::Range<usize>> {
        let (mut out, mut from, mut have) = (Vec::new(), 0, 0);
        for (g, list) in self.lists.iter().enumerate() {
            let more = list.len() * GROUP;
            if g > from && (have + more > pairs || g - from == most) {
                out.push(from..g);
                (from, have) = (g, 0);
            }
            have += more;
        }
        out.push(from..self.lists.len());
        out
    }

    /// The pairs of these groups' points and the images that reach them, a run for
    /// each atom and first node (split at [`PAIRS_A_JOB`]).
    fn sorted(&self, at: &Reached, groups: std::ops::Range<usize>) -> (Vec<[u32; 4]>, Vec<u32>) {
        let first = groups.start * GROUP;
        let parts = parallel_interleaved(at.atoms.len(), &|it: &mut dyn Iterator<Item = usize>| {
            it.map(|b| {
                let a = &at.atoms[b];
                // Squares, falling with the node: a point between nodes j and j + 1
                // reads from node j - 1.
                let squares: Vec<f64> = (1..=self.nodes).map(|j| radius(a, j).powi(2)).collect();
                let mut bins = vec![Vec::new(); self.nodes - 1];
                let images = self.first_image[b]..self.first_image[b + 1];
                let reach2 = a.reach * a.reach;
                for g in groups.clone() {
                    let list = &self.lists[g];
                    let mine = list.partition_point(|&i| i < images.start)..list.partition_point(|&i| i < images.end);
                    for &i in &list[mine] {
                        let c = self.centres[i as usize];
                        for p in g * GROUP..((g + 1) * GROUP).min(self.points.len()) {
                            let x = at.points[p];
                            let r2 = (x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2);
                            if r2 > reach2 || self.points[p].without == i || self.points[p].weight == 0.0 {
                                continue;
                            }
                            let below = squares.partition_point(|&s| s >= r2);
                            bins[below.saturating_sub(1).min(self.nodes - 2)].push((p - first) as u32 | (i - images.start) << 16);
                        }
                    }
                }
                (b, bins)
            }).collect::<Vec<_>>()
        });
        let (mut jobs, mut pairs) = (Vec::new(), Vec::new());
        for (b, bins) in parts.into_iter().flatten() {
            for (node, bin) in bins.iter().enumerate() {
                for run in bin.chunks(PAIRS_A_JOB) {
                    jobs.push([b as u32, node as u32, pairs.len() as u32, run.len() as u32]);
                    pairs.extend_from_slice(run);
                }
            }
        }
        (jobs, pairs)
    }
}

/// The radius of node `j` of an atom's (infinite for `j = 0`).
fn radius(a: &AtomTable, j: usize) -> f64 {
    let c = (j as f64 * std::f64::consts::PI / (a.nodes + 1) as f64).cos();
    a.scale * (1.0 + c) / (1.0 - c)
}

impl ImageEngine for GpuImages {
    fn potential(&self, at: &Reached) -> Option<Vec<f64>> {
        Some(self.sums(at, None)?.potential)
    }

    fn pulled(&self, at: &Reached, weights: &[f64]) -> Option<Pulled> {
        self.sums(at, Some(weights))
    }

    fn name(&self) -> &str {
        &self.name
    }
}

/// Install the card's sums over images for this process, returning its name; or
/// why not, in which case the processor's stay.
pub fn install_images() -> Result<String, String> {
    let gpu = GpuImages::new()?;
    let name = gpu.name.clone();
    set_image_engine(Some(Arc::new(gpu)));
    Ok(name)
}
