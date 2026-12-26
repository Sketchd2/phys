//! The shares of space of a grid's points moving with the atoms, on the card in double:
//! `phys::electrons::linear::shares`, whose [`ShareEngine`] this implements. Nothing but
//! positions and plain arithmetic, some tens of thousands of operations a point.
//!
//! Each of some thousands of lanes takes points one after another and keeps sums of its
//! own for every atom, which a last pass adds: there are no atomic floats. A point with
//! more neighbours than a lane has room for goes back to the processor.

use phys::electrons::gradient::Moved;
use phys::electrons::linear::shares::{Lists, ShareEngine};
use wgpu::util::DeviceExt;

/// Lanes, at most: enough to fill a card.
const LANES: usize = 8192;

/// Points a lane takes in one dispatch: 32,768 with all the lanes, which a thread of the
/// owner's PC takes some two seconds over. Windows resets a display driver whose work
/// runs past two seconds, so a card may be as slow as that thread. Unmeasured on a card.
const EACH: usize = 4;

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Params {
    points: u32,
    lanes: u32,
    atoms: u32,
    each: u32,
    cubes: u32,
    point0: u32,
    pad: [u32; 2],
    reach: f64,
    wide: f64,
    lost: f64,
    pad2: f64,
}

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Point {
    x: [f64; 3],
    w: f64,
    o: [f64; 3],
    off: f64,
    owner: u32,
    cube: u32,
    pad: [u32; 2],
}

pub struct GpuShares {
    device: wgpu::Device,
    queue: wgpu::Queue,
    main: wgpu::ComputePipeline,
    total: wgpu::ComputePipeline,
    name: String,
}

impl GpuShares {
    /// On a device that has double precision and takes ten storage buffers.
    pub(crate) fn new(device: &wgpu::Device, queue: &wgpu::Queue, card: &str) -> GpuShares {
        let entries: Vec<_> = (0..=10).map(|i| wgpu::BindGroupLayoutEntry {
            binding: i,
            visibility: wgpu::ShaderStages::COMPUTE,
            ty: wgpu::BindingType::Buffer { ty: if i == 0 { wgpu::BufferBindingType::Uniform } else { wgpu::BufferBindingType::Storage { read_only: i < 8 } }, has_dynamic_offset: false, min_binding_size: None },
            count: None,
        }).collect();
        let groups = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some("shares"), entries: &entries });
        let layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor { label: Some("shares"), bind_group_layouts: &[Some(&groups)], ..Default::default() });
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("shares"), source: wgpu::ShaderSource::Wgsl(include_str!("shares.wgsl").into()) });
        let pipeline = |entry: &str| device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some("shares"), layout: Some(&layout), module: &module, entry_point: Some(entry), compilation_options: Default::default(), cache: None });
        GpuShares { main: pipeline("main"), total: pipeline("total"), device: device.clone(), queue: queue.clone(), name: format!("gpu shares of space (f64, {card})") }
    }
}

impl ShareEngine for GpuShares {
    fn moved(&self, lists: &Lists, of: &[Moved]) -> Option<(Vec<[f64; 3]>, Vec<u32>)> {
        let clock = std::time::Instant::now();
        let (atoms, cubes) = (lists.atoms.len(), lists.cubes.iter().product::<usize>());
        if of.is_empty() || atoms == 0 {
            return Some((vec![[0.0; 3]; atoms], Vec::new()));
        }
        let limits = self.device.limits();
        let most = (limits.max_storage_buffer_binding_size as u64).min(limits.max_buffer_size) as usize;
        let lanes = LANES.min(most / (atoms * 24)) / 64 * 64;
        if lanes == 0 || lists.near.len() * 32 > most || lists.round.len() * 32 > most || of.len() * 4 > most {
            return None;
        }
        // Into the cell, the owner's image going with the point, as `Partition::weigh`.
        let points: Vec<Point> = of.iter().map(|m| {
            let l = lists.lengths;
            let by: [f64; 3] = std::array::from_fn(|e| (m.at[e] / l[e]).floor() * l[e]);
            let x: [f64; 3] = std::array::from_fn(|e| m.at[e] - by[e]);
            let at: [usize; 3] = std::array::from_fn(|e| ((x[e] / l[e] * lists.cubes[e] as f64).max(0.0) as usize).min(lists.cubes[e] - 1));
            let off = (0..3).map(|e| (x[e] - (at[e] as f64 + 0.5) * l[e] / lists.cubes[e] as f64).powi(2)).sum::<f64>().sqrt();
            Point { x, w: m.weight, o: std::array::from_fn(|e| lists.atoms[m.owner][e] - by[e]), off, owner: m.owner as u32, cube: ((at[0] * lists.cubes[1] + at[1]) * lists.cubes[2] + at[2]) as u32, pad: [0; 2] }
        }).collect();
        // `a R` in single; a list's end is out of everybody's reach.
        let asked: Vec<[f32; 4]> = lists.round.iter().map(|q| if q[0].is_finite() { [q[0] as f32, q[1] as f32, q[2] as f32, (1.0 / q[3]) as f32] } else { [0.0, 0.0, 0.0, f32::MAX] }).collect();
        let round: Vec<[f64; 4]> = lists.round.iter().map(|q| if q[0].is_finite() { *q } else { [0.0; 4] }).collect();
        use wgpu::BufferUsages as Use;
        let storage = |bytes: &[u8]| self.device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("shares"), contents: bytes, usage: Use::STORAGE });
        let room = |size: usize, usage: Use| self.device.create_buffer(&wgpu::BufferDescriptor { label: Some("shares"), size: size as u64, usage, mapped_at_creation: false });
        let some = lanes * EACH;
        let params = room(std::mem::size_of::<Params>(), Use::UNIFORM | Use::COPY_DST);
        let piece = room(some.min(points.len()) * std::mem::size_of::<Point>(), Use::STORAGE | Use::COPY_DST);
        // Fresh buffers are zeros.
        let sums = room(lanes * atoms * 24, Use::STORAGE);
        let left = room(of.len() * 4, Use::STORAGE | Use::COPY_SRC);
        let out = room(atoms * 24, Use::STORAGE | Use::COPY_SRC);
        let back = room(atoms * 24 + of.len() * 4, Use::MAP_READ | Use::COPY_DST);
        let all = [storage(bytemuck::cast_slice(&lists.ranges)), storage(bytemuck::cast_slice(&lists.near)), storage(bytemuck::cast_slice(&lists.near_atom)), storage(bytemuck::cast_slice(&round)), storage(bytemuck::cast_slice(&asked)), storage(bytemuck::cast_slice(&lists.round_atom))];
        let entries: Vec<_> = [&params, &piece].into_iter().chain(&all).chain([&sums, &left, &out]).enumerate().map(|(i, b)| wgpu::BindGroupEntry { binding: i as u32, resource: b.as_entire_binding() }).collect();
        let group = self.device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("shares"), layout: &self.main.get_bind_group_layout(0), entries: &entries });
        let pieces = points.len().div_ceil(some);
        for (k, these) in points.chunks(some).enumerate() {
            let p = Params { points: these.len() as u32, lanes: lanes as u32, atoms: atoms as u32, each: EACH as u32, cubes: cubes as u32, point0: (k * some) as u32, pad: [0; 2], reach: lists.reach, wide: lists.wide, lost: lists.lost, pad2: 0.0 };
            self.queue.write_buffer(&params, 0, bytemuck::bytes_of(&p));
            self.queue.write_buffer(&piece, 0, bytemuck::cast_slice(these));
            let mut encoder = self.device.create_command_encoder(&Default::default());
            {
                let mut pass = encoder.begin_compute_pass(&Default::default());
                pass.set_bind_group(0, &group, &[]);
                pass.set_pipeline(&self.main);
                pass.dispatch_workgroups(these.len().div_ceil(64 * EACH) as u32, 1, 1);
                if k + 1 == pieces {
                    pass.set_pipeline(&self.total);
                    pass.dispatch_workgroups((atoms * 3).div_ceil(64) as u32, 1, 1);
                }
            }
            if k + 1 == pieces {
                encoder.copy_buffer_to_buffer(&out, 0, &back, 0, out.size());
                encoder.copy_buffer_to_buffer(&left, 0, &back, out.size(), left.size());
            }
            self.queue.submit(Some(encoder.finish()));
        }
        let given = clock.elapsed().as_secs_f64();
        back.slice(..).map_async(wgpu::MapMode::Read, |r| r.expect("what the shares gave"));
        self.device.poll(wgpu::PollType::wait_indefinitely()).expect("the card finished the shares");
        let data = back.slice(..).get_mapped_range().expect("what the shares gave");
        let (g, flags) = data.split_at(atoms * 24);
        let left: Vec<u32> = bytemuck::cast_slice::<u8, u32>(flags).iter().enumerate().filter(|x| *x.1 != 0).map(|x| x.0 as u32).collect();
        if std::env::var_os("PHYS_PROFILE").is_some() {
            eprintln!("  card, shares moving: {} points in {pieces} pieces, {} left out; given by {given:.3} s, done by {:.3}", of.len(), left.len(), clock.elapsed().as_secs_f64());
        }
        Some((bytemuck::cast_slice(g).to_vec(), left))
    }

    fn name(&self) -> &str {
        &self.name
    }
}
