//! The non-local correlation's double sum on the GPU, in single precision —
//! `docs/PLAY.md` Phase 6, E7.
//!
//! # Why this exists, and what it is not
//!
//! The double sum is the one part of the van der Waals density functional
//! that grows as the square of the grid's points, and on the owner's machine
//! it was most of a dimer's cost: 20 s an evaluation at (50, 12), minutes at
//! (75, 18). It is shaped for a GPU — billions of independent pairs over a
//! small table — but this card does double precision at 1/32 of single, no
//! faster than the twelve-thread CPU, and wgpu's shading language has no
//! double at all. So the owner had it built in single precision, each row
//! summed level by level (`rows.wgsl`) and the rows added in double on the CPU,
//! with its precision to be measured after E8 before anything relies on it.
//! Until then the CPU's [`phys::electrons::vdw::CpuRows`] stays the reference
//! and the default.
//!
//! The core crate carries no GPU code (it has no dependencies and builds for
//! wasm32); this crate implements its [`RowEngine`] seam, and a program that
//! wants it calls [`install`].
//!
//! # Windows and long dispatches
//!
//! Windows resets a display driver whose GPU work runs past about two
//! seconds. The columns are therefore added in slices, one dispatch each,
//! sized to keep a dispatch short, with each row's sums carried from one to
//! the next.

pub mod ewald;
pub mod ewald_step;
pub mod fock;
pub mod images;
mod double;
pub mod forces;
pub mod induction;
pub mod learned;
pub mod matrix;
mod shares;
pub mod sitepair;
pub mod product;
pub use ewald::{install_ewald, GpuEwald};
pub use ewald_step::{install_ewald_step, GpuEwaldStep};
pub use fock::install_fock;
pub use images::{install_images, GpuImages};
pub use forces::{install_forces, GpuForces};
pub use shares::GpuShares;
pub use induction::{install_induction, GpuInduction};
pub use sitepair::{install_pairs, GpuPairs};
pub use learned::GpuNetwork;
pub use matrix::{install_matrix, GpuMatrices};
pub use product::install_product;

use phys::electrons::vdw::{blocks, own, own_blocks, OwnColumns, OwnPoint, OwnRow, OWN_REACH, OWN_STEPS, Columns, Fade, KernelTable, RowEngine, RowPoint, RowSums, ASYMPTOTE_C, ASYMPTOTIC_FROM};
use std::sync::{Arc, Mutex};
use wgpu::util::DeviceExt;

/// Pairs one dispatch adds, at most: about a tenth of a second on the
/// owner's RTX 2060, far inside Windows' two-second limit.
const PAIRS_PER_DISPATCH: u64 = 1 << 31;

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Params {
    n: u32,
    j0: u32,
    j1: u32,
    m: u32,
    d_max: f32,
    scale: f32,
    asym_from: f32,
    asym_c: f32,
    with_c: u32,
    reach2: f32,
    col_blocks: u32,
    near: u32,
    from_r: f32,
    to_r: f32,
    per: f32,
    fades: u32,
}

/// The GPU and the compiled shader.
pub struct GpuRows {
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::ComputePipeline,
    own: wgpu::ComputePipeline,
    name: String,
    /// The kernel table last uploaded, by its address and size, so that a
    /// field's every iteration does not upload it again.
    table: Mutex<Option<(usize, usize, Arc<wgpu::Buffer>)>>,
}

impl GpuRows {
    /// The first GPU wgpu finds, or why there is none.
    pub fn new() -> Result<GpuRows, String> {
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
            label: Some("phys-gpu"),
            required_limits: adapter.limits(),
            ..Default::default()
        }))
        .map_err(|e| format!("no device: {e}"))?;
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("rows"),
            source: wgpu::ShaderSource::Wgsl(include_str!("rows.wgsl").into()),
        });
        let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("rows"),
            layout: None,
            module: &module,
            entry_point: Some("main"),
            compilation_options: Default::default(),
            cache: None,
        });
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("own"), source: wgpu::ShaderSource::Wgsl(include_str!("own.wgsl").into()) });
        let own = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some("own"), layout: None, module: &module, entry_point: Some("main"), compilation_options: Default::default(), cache: None });
        Ok(GpuRows { device, queue, pipeline, own, name: format!("gpu (f32, {} via {:?})", info.name, info.backend), table: Mutex::new(None) })
    }

    fn table_buffer(&self, table: &KernelTable) -> Arc<wgpu::Buffer> {
        let key = (table.values.as_ptr() as usize, table.values.len());
        let mut cached = self.table.lock().expect("the table cache");
        if let Some((a, l, b)) = cached.as_ref() {
            if (*a, *l) == key {
                return b.clone();
            }
        }
        let values: Vec<f32> = table.cells().iter().flatten().flatten().map(|v| *v as f32).collect();
        let buffer = Arc::new(self.device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("kernel table"),
            contents: bytemuck::cast_slice(&values),
            usage: wgpu::BufferUsages::STORAGE,
        }));
        *cached = Some((key.0, key.1, buffer.clone()));
        buffer
    }
}

/// `r` as the shaders hold it: each point from the middle of its block of 256, and
/// each block's middle, a multiple of 2^-10 bohr, with the radius round it.
fn held(r: &[[f64; 3]]) -> (Vec<[f32; 3]>, Vec<[f32; 4]>) {
    let by: [Vec<f64>; 3] = std::array::from_fn(|k| r.iter().map(|p| p[k]).collect());
    let (mut near, mut round) = (Vec::with_capacity(r.len()), Vec::new());
    for (block, points) in blocks([&by[0], &by[1], &by[2]], |_| 0.0).iter().zip(r.chunks(256)) {
        let middle = block.centre.map(|x| (x * 1024.0).round() / 1024.0);
        near.extend(points.iter().map(|p| -> [f32; 3] { std::array::from_fn(|k| (p[k] - middle[k]) as f32) }));
        // The middle has moved by less than a thousandth.
        round.push([middle[0] as f32, middle[1] as f32, middle[2] as f32, (block.radius + 1e-3) as f32]);
    }
    (near, round)
}

/// What prints the card's seconds since it was last asked, where `PHYS_PROFILE` is set.
fn laps(of: &'static str) -> impl FnMut(&str) {
    let on = std::env::var_os("PHYS_PROFILE").is_some();
    let mut clock = std::time::Instant::now();
    move |name| {
        if on {
            eprintln!("  card, {of}, {name}: {:.3} s", clock.elapsed().as_secs_f64());
        }
        clock = std::time::Instant::now();
    }
}

/// How many pairs of points the blocks within reach of one another hold, which is what a
/// sum costs: `rows` and `columns` are each block's ball, and `reach` how far two of
/// them, by number, may see.
fn pairs_within(rows: &[[f32; 4]], columns: &[[f32; 4]], reach: impl Fn(usize, usize) -> f32) -> String {
    if std::env::var_os("PHYS_PROFILE").is_none() {
        return String::new();
    }
    let gap = |a: &[f32; 4], b: &[f32; 4]| (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f32>().sqrt() - a[3] - b[3];
    let met: usize = rows.iter().enumerate().map(|(i, a)| columns.iter().enumerate().filter(|(j, b)| gap(a, b) <= reach(i, *j)).count()).sum();
    format!("{:.2e} pairs of blocks in reach", met as f64 * 65536.0)
}

/// A step's cubics as the shaders read them; one of nothing where there is none.
fn steps(fade: Option<&Fade>) -> Vec<[f32; 4]> {
    fade.map_or(vec![[0.0; 4]], |f| f.cells.iter().map(|c| c.map(|x| x as f32)).collect())
}

/// Install the GPU's rows for this process, returning its name; or why not,
/// in which case the CPU's stay.
pub fn install() -> Result<String, String> {
    let gpu = GpuRows::new()?;
    let name = gpu.name.clone();
    phys::electrons::vdw::set_row_engine(Some(Arc::new(gpu)));
    Ok(name)
}

/// Install the GPU's rows for the final fine-grid non-local energy alone
/// (`vdw::energy_on_finer_grid`), leaving the self-consistent field's on the
/// CPU in double precision; returns the GPU's name, or why not.
pub fn install_fine() -> Result<String, String> {
    let gpu = GpuRows::new()?;
    let name = gpu.name.clone();
    phys::electrons::vdw::set_fine_row_engine(Some(Arc::new(gpu)));
    Ok(name)
}

impl GpuRows {
    /// The rows, of the whole kernel or of what `fade` leaves of it.
    fn rows_of(&self, points: &[RowPoint], among: &Columns, reach: f64, fade: Option<&Fade>, table: &KernelTable, with_c: bool) -> Vec<RowSums> {
        let (n, all) = (points.len(), among.wn.len());
        if n == 0 || all == 0 {
            return vec![RowSums::default(); n];
        }
        let mut lap = laps("the double sum");
        // Positions from their blocks' middles (`rows.wgsl`).
        let (near, mut round) = held(&points.iter().map(|p| p.r).collect::<Vec<_>>());
        let pts: Vec<[f32; 4]> = near.iter().zip(points).map(|(r, p)| [r[0], r[1], r[2], p.wn as f32]).collect();
        let qs: Vec<f32> = points.iter().map(|p| p.q as f32).collect();
        let dev = &self.device;
        let pts_buf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("points"), contents: bytemuck::cast_slice(&pts), usage: wgpu::BufferUsages::STORAGE });
        let qs_buf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("q"), contents: bytemuck::cast_slice(&qs), usage: wgpu::BufferUsages::STORAGE });
        let (near, others) = held(&(0..all).map(|j| std::array::from_fn(|k| among.r[k][j])).collect::<Vec<_>>());
        round.extend(others);
        let cols: Vec<[f32; 4]> = near.iter().zip(&among.wn).map(|(r, wn)| [r[0], r[1], r[2], *wn as f32]).collect();
        let col_qs: Vec<f32> = among.q.iter().map(|q| *q as f32).collect();
        let cols_buf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("columns"), contents: bytemuck::cast_slice(&cols), usage: wgpu::BufferUsages::STORAGE });
        let col_qs_buf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("columns' q"), contents: bytemuck::cast_slice(&col_qs), usage: wgpu::BufferUsages::STORAGE });
        let round_buf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("blocks"), contents: bytemuck::cast_slice(&round), usage: wgpu::BufferUsages::STORAGE });
        let acc_size = (n * 5 * 4) as u64;
        let acc = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("sums"), contents: bytemuck::cast_slice(&vec![0.0f32; n * 5]), usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC });
        let readback = dev.create_buffer(&wgpu::BufferDescriptor { label: Some("readback"), size: acc_size, usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
        let params_buf = dev.create_buffer(&wgpu::BufferDescriptor { label: Some("params"), size: std::mem::size_of::<Params>() as u64, usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
        let table_buf = self.table_buffer(table);
        let fade_buf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("the step"), contents: bytemuck::cast_slice(&steps(fade)), usage: wgpu::BufferUsages::STORAGE });
        let layout = self.pipeline.get_bind_group_layout(0);
        let bind = dev.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("rows"),
            layout: &layout,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: params_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: pts_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 2, resource: qs_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 3, resource: table_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 4, resource: acc.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 5, resource: cols_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 6, resource: col_qs_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 7, resource: round_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 8, resource: fade_buf.as_entire_binding() },
            ],
        });
        lap("listed and sent");
        let pairs = pairs_within(&round[..n.div_ceil(256)], &round[n.div_ceil(256)..], |_, _| reach as f32);
        lap(&format!("{pairs}, counted"));
        let u_max = table.d_max / (1.0 + table.d_max);
        let columns = ((PAIRS_PER_DISPATCH / n as u64).max(256) as usize).next_multiple_of(256);
        let groups = n.div_ceil(256) as u32;
        let mut j0 = 0usize;
        while j0 < all {
            let j1 = (j0 + columns).min(all);
            let params = Params {
                n: n as u32,
                j0: j0 as u32,
                j1: j1 as u32,
                m: table.m as u32,
                d_max: table.d_max as f32,
                scale: ((table.m - 1) as f64 / u_max) as f32,
                asym_from: ASYMPTOTIC_FROM as f32,
                asym_c: ASYMPTOTE_C as f32,
                with_c: with_c as u32,
                reach2: (reach * reach).min(f32::MAX as f64) as f32,
                col_blocks: n.div_ceil(256) as u32,
                near: fade.is_some() as u32,
                from_r: fade.map_or(0.0, |f| f.from as f32),
                to_r: fade.map_or(0.0, |f| f.to as f32),
                per: fade.map_or(0.0, |f| (f.cells.len() as f64 / (f.to - f.from)) as f32),
                fades: fade.map_or(0, |f| f.cells.len() as u32),
            };
            self.queue.write_buffer(&params_buf, 0, bytemuck::bytes_of(&params));
            let mut encoder = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("rows") });
            {
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("rows"), timestamp_writes: None });
                pass.set_pipeline(&self.pipeline);
                pass.set_bind_group(0, &bind, &[]);
                pass.dispatch_workgroups(groups, 1, 1);
            }
            self.queue.submit(Some(encoder.finish()));
            // One dispatch at a time, so that no submission holds the GPU
            // for longer than one slice.
            dev.poll(wgpu::PollType::wait_indefinitely()).expect("the GPU finished its slice");
            j0 = j1;
        }
        lap("summed");
        let mut encoder = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("readback") });
        encoder.copy_buffer_to_buffer(&acc, 0, &readback, 0, acc_size);
        self.queue.submit(Some(encoder.finish()));
        let slice = readback.slice(..);
        slice.map_async(wgpu::MapMode::Read, |r| r.expect("the sums mapped"));
        dev.poll(wgpu::PollType::wait_indefinitely()).expect("the sums arrived");
        let data: Vec<f32> = bytemuck::cast_slice(&slice.get_mapped_range().expect("the sums' range")).to_vec();
        readback.unmap();
        lap("read back");
        (0..n).map(|i| {
            let s = &data[i * 5..i * 5 + 5];
            RowSums { a: s[0] as f64, b: s[1] as f64, c: if with_c { [s[2] as f64, s[3] as f64, s[4] as f64] } else { [0.0; 3] } }
        }).collect()
    }

    /// The rows of `vdw::Own`'s sums, or of `fade` times them.
    fn own_rows_of(&self, points: &[OwnPoint], among: &OwnColumns, fade: Option<&Fade>, with_c: bool) -> Vec<OwnRow> {
        let (n, all) = (points.len(), among.w.len());
        if n == 0 || all == 0 {
            return vec![OwnRow::default(); n];
        }
        let mut lap = laps("the kink's sums");
        let (near, balls) = held(&points.iter().map(|p| p.r).collect::<Vec<_>>());
        let (col_near, col_balls) = held(&(0..all).map(|j| std::array::from_fn(|k| among.r[k][j])).collect::<Vec<_>>());
        let dev = &self.device;
        let storage = |label: &str, bytes: &[u8]| dev.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some(label), contents: bytes, usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC });
        let pts: Vec<[f32; 4]> = near.iter().zip(points).map(|(r, p)| [r[0], r[1], r[2], p.q as f32]).collect();
        let n2s: Vec<f32> = points.iter().map(|p| p.n2 as f32).collect();
        let cols: Vec<[f32; 4]> = col_near.iter().zip(&among.q).map(|(r, q)| [r[0], r[1], r[2], *q as f32]).collect();
        let wn2: Vec<[f32; 2]> = among.w.iter().zip(&among.n2).map(|(w, n2)| [*w as f32, *n2 as f32]).collect();
        let cells: Vec<[f32; 4]> = own().cells.iter().map(|c| c.map(|x| x as f32)).collect();
        let end = fade.map_or(f64::INFINITY, |f| f.to);
        let reach = |i: usize| if points[i].n2 > 0.0 { (OWN_REACH / points[i].q).min(end) } else { 0.0 };
        let mut round: Vec<[f32; 4]> = Vec::new();
        for (block, ball) in balls.into_iter().enumerate() {
            let most = (block * 256..((block + 1) * 256).min(n)).map(reach).fold(0.0, f64::max);
            round.extend([ball, [(most * 1.00001) as f32, 0.0, 0.0, 0.0]]);
        }
        let col_blocks = round.len() as u32;
        for (b, ball) in own_blocks(among).iter().zip(col_balls) {
            round.extend([ball, [(b.reach.min(end) * 1.00001) as f32, 0.0, 0.0, 0.0]]);
        }
        let sums = vec![0.0f32; n * 6];
        let size = (sums.len() * 4) as u64;
        let params_buf = dev.create_buffer(&wgpu::BufferDescriptor { label: Some("params"), size: 48, usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
        let buffers = [storage("points", bytemuck::cast_slice(&pts)), storage("n2", bytemuck::cast_slice(&n2s)), storage("columns", bytemuck::cast_slice(&cols)), storage("w n2", bytemuck::cast_slice(&wn2)), storage("cells", bytemuck::cast_slice(&cells)), storage("sums", bytemuck::cast_slice(&sums)), storage("blocks", bytemuck::cast_slice(&round)), storage("the step", bytemuck::cast_slice(&steps(fade)))];
        let mut entries = vec![wgpu::BindGroupEntry { binding: 0, resource: params_buf.as_entire_binding() }];
        entries.extend(buffers.iter().enumerate().map(|(i, b)| wgpu::BindGroupEntry { binding: i as u32 + 1, resource: b.as_entire_binding() }));
        let bind = dev.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("own"), layout: &self.own.get_bind_group_layout(0), entries: &entries });
        let columns = ((PAIRS_PER_DISPATCH / n as u64).max(256) as usize).next_multiple_of(256);
        lap("listed and sent");
        let (balls, far): (Vec<[f32; 4]>, Vec<f32>) = (round.iter().step_by(2).copied().collect(), round.iter().skip(1).step_by(2).map(|x| x[0]).collect());
        let ours = n.div_ceil(256);
        let pairs = pairs_within(&balls[..ours], &balls[ours..], |i, j| if with_c { far[i].max(far[ours + j]) } else { far[i] });
        lap(&format!("{pairs}, counted"));
        let step = fade.map_or([0.0, f32::MAX, 0.0], |f| [f.from as f32, f.to as f32, (f.cells.len() as f64 / (f.to - f.from)) as f32]);
        for j0 in (0..all).step_by(columns) {
            let words = [n as u32, j0 as u32, (j0 + columns).min(all) as u32, with_c as u32, (OWN_STEPS as f32).to_bits(), (OWN_REACH as f32).to_bits(), cells.len() as u32, col_blocks, step[0].to_bits(), step[1].to_bits(), step[2].to_bits(), fade.map_or(0, |f| f.cells.len() as u32)];
            self.queue.write_buffer(&params_buf, 0, bytemuck::cast_slice(&words));
            let mut encoder = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("own") });
            {
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("own"), timestamp_writes: None });
                pass.set_pipeline(&self.own);
                pass.set_bind_group(0, &bind, &[]);
                pass.dispatch_workgroups(n.div_ceil(256) as u32, 1, 1);
            }
            self.queue.submit(Some(encoder.finish()));
            // One slice at a time, as in `rows_among`.
            dev.poll(wgpu::PollType::wait_indefinitely()).expect("the GPU finished its slice");
        }
        lap("summed");
        let readback = dev.create_buffer(&wgpu::BufferDescriptor { label: Some("readback"), size, usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST, mapped_at_creation: false });
        let mut encoder = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("readback") });
        encoder.copy_buffer_to_buffer(&buffers[5], 0, &readback, 0, size);
        self.queue.submit(Some(encoder.finish()));
        let slice = readback.slice(..);
        slice.map_async(wgpu::MapMode::Read, |r| r.expect("the sums mapped"));
        dev.poll(wgpu::PollType::wait_indefinitely()).expect("the sums arrived");
        let data: Vec<f32> = bytemuck::cast_slice(&slice.get_mapped_range().expect("the sums' range")).to_vec();
        readback.unmap();
        lap("read back");
        data.chunks_exact(6).map(|s| OwnRow { s: s[0] as f64, s1: s[1] as f64, t: s[2] as f64, c: [s[3] as f64, s[4] as f64, s[5] as f64] }).collect()
    }
}

impl RowEngine for GpuRows {
    fn rows_among(&self, points: &[RowPoint], among: &Columns, reach: f64, table: &KernelTable, with_c: bool) -> Vec<RowSums> {
        self.rows_of(points, among, reach, None, table, with_c)
    }

    fn near_rows(&self, points: &[RowPoint], among: &Columns, fade: &Fade, table: &KernelTable, with_c: bool) -> Vec<RowSums> {
        self.rows_of(points, among, fade.to, Some(fade), table, with_c)
    }

    fn own_rows(&self, points: &[OwnPoint], among: &OwnColumns, with_c: bool) -> Vec<OwnRow> {
        self.own_rows_of(points, among, None, with_c)
    }

    fn own_near_rows(&self, points: &[OwnPoint], among: &OwnColumns, fade: &Fade, with_c: bool) -> Vec<OwnRow> {
        self.own_rows_of(points, among, Some(fade), with_c)
    }

    fn name(&self) -> &str {
        &self.name
    }
}
