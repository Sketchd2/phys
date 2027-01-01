//! The stored surface's small network on the card: many boxes at once, in single
//! precision (`learned.wgsl`), behind [`phys::learned::Between`].
//!
//! Each atom is a workgroup and gathers its own force, so nothing is scattered and no
//! two atoms write one number. The energy of each atom comes back on its own and a
//! box's are added in double here. A step of a simulation is one submission and one
//! read back, whatever the number of boxes, so it pays to run many.

use phys::learned::network::Network;
use phys::learned::{Answer, Arrangement, Between};
use std::sync::Mutex;
use wgpu::util::DeviceExt;

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Atom {
    at: [f32; 3],
    kind: u32,
    edge: f32,
    first: u32,
    count: u32,
    wide: f32,
    high: f32,
    pad: [u32; 3],
}

#[repr(C)]
#[derive(Clone, Copy, bytemuck::Pod, bytemuck::Zeroable)]
struct Said {
    force: [f32; 3],
    energy: f32,
    stretch: f32,
    near: u32,
    pad: [u32; 2],
}

/// The buffers for so many atoms, and the shader for so many neighbours.
struct Room {
    atoms: usize,
    most: usize,
    input: wgpu::Buffer,
    said: wgpu::Buffer,
    back: wgpu::Buffer,
    bind: [wgpu::BindGroup; 2],
    pipelines: [wgpu::ComputePipeline; 2],
}

pub struct GpuNetwork {
    device: wgpu::Device,
    queue: wgpu::Queue,
    weights: wgpu::Buffer,
    reach: f64,
    kinds: usize,
    /// Radials, mixes and hidden numbers, in fours.
    fours: [usize; 3],
    room: Mutex<Option<Room>>,
    name: String,
}

/// Neighbours an atom has room for at first; more is made if one has more.
const MOST: usize = 96;
/// Workgroups along one side of a dispatch.
const SIDE: u32 = 256;

/// The weights as the shader lays them: every row filled out to fours with nothing.
fn laid(n: &Network) -> (Vec<f32>, [usize; 3]) {
    let up = |x: usize| x.div_ceil(4) * 4;
    let (r, m, h) = (up(n.radials), up(n.mixes), up(n.hidden));
    let (k, c) = (n.kinds, n.kinds * r);
    let pairs = m * (m + 1) / 2;
    let f = up(4 * pairs);
    // Where the network's own feature is among the filled-out ones.
    let mut to = Vec::new();
    for l in 0..4 {
        for x in 0..n.mixes {
            for y in x..n.mixes {
                to.push(l * pairs + x * m + y - x * (x + 1) / 2);
            }
        }
    }
    let own = to.len();
    let mut out: Vec<f32> = Vec::new();
    let mut table = |rows: usize, across: usize, at: &dyn Fn(&mut dyn FnMut(usize, usize, f64))| {
        let from = out.len();
        out.resize(from + rows * up(across), 0.0);
        at(&mut |row, col, v| out[from + row * up(across) + col] = v as f32);
    };
    table(k * 4 * c, m, &|put| {
        for kind in 0..k * 4 {
            for other in 0..k {
                for i in 0..n.radials {
                    for x in 0..n.mixes {
                        put(kind * c + other * r + i, x, n.mix[((kind * k + other) * n.radials + i) * n.mixes + x]);
                    }
                }
            }
        }
    });
    table(k, f, &|put| (0..k * own).for_each(|i| put(i / own, to[i % own], n.mean[i])));
    table(k, f, &|put| (0..k * own).for_each(|i| put(i / own, to[i % own], 1.0 / n.spread[i])));
    let first = |i: usize| (i / (own * n.hidden), to[i / n.hidden % own], i % n.hidden, n.first[i]);
    let second = |i: usize| (i / (n.hidden * n.hidden), i / n.hidden % n.hidden, i % n.hidden, n.second[i]);
    let hidden = |v: &[f64], put: &mut dyn FnMut(usize, usize, f64)| v.iter().enumerate().for_each(|(i, v)| put(i / n.hidden, i % n.hidden, *v));
    table(k * h, f, &|put| (0..n.first.len()).map(first).for_each(|(k, a, b, v)| put(k * h + b, a, v)));
    table(k, h, &|put| hidden(&n.first_shift, put));
    table(k * h, h, &|put| (0..n.second.len()).map(second).for_each(|(k, a, b, v)| put(k * h + b, a, v)));
    table(k, h, &|put| hidden(&n.second_shift, put));
    table(k, h, &|put| hidden(&n.last, put));
    table(1, k, &|put| n.rest.iter().enumerate().for_each(|(i, v)| put(0, i, *v)));
    table(k * f, h, &|put| (0..n.first.len()).map(first).for_each(|(k, a, b, v)| put(k * f + a, b, v)));
    table(k * h, h, &|put| (0..n.second.len()).map(second).for_each(|(k, a, b, v)| put(k * h + a, b, v)));
    (out, [r / 4, m / 4, h / 4])
}

impl GpuNetwork {
    /// The network on the first card wgpu finds, or why there is none.
    pub fn new(n: &Network) -> Result<GpuNetwork, String> {
        let instance = wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle());
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions { power_preference: wgpu::PowerPreference::HighPerformance, force_fallback_adapter: false, compatible_surface: None, ..Default::default() }))
            .map_err(|e| format!("no adapter: {e}"))?;
        let info = adapter.get_info();
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor { label: Some("phys-gpu-learned"), required_limits: adapter.limits(), ..Default::default() })).map_err(|e| format!("no device: {e}"))?;
        let (w, fours) = laid(n);
        let hands = 16 * n.kinds * fours[0];
        if hands as u32 > device.limits().max_compute_invocations_per_workgroup {
            return Err(format!("{hands} hands an atom is more than this card allows"));
        }
        let weights = device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: Some("weights"), contents: bytemuck::cast_slice(&w), usage: wgpu::BufferUsages::STORAGE });
        Ok(GpuNetwork { device, queue, weights, reach: n.reach, kinds: n.kinds, fours, room: Mutex::new(None), name: format!("{} via {:?}", info.name, info.backend) })
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    fn room(&self, atoms: usize, most: usize) -> Room {
        let [r, m, h] = self.fours;
        let text = include_str!("learned.wgsl")
            .replace("{REACH}", &format!("{:e}", self.reach as f32))
            .replace("{KINDS}", &self.kinds.to_string())
            .replace("{R4}", &r.to_string())
            .replace("{M4}", &m.to_string())
            .replace("{HIDDEN}", &(4 * h).to_string())
            .replace("{MOST}", &most.to_string());
        let module = self.device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("learned"), source: wgpu::ShaderSource::Wgsl(text.into()) });
        let pipelines = ["atoms", "pulls"].map(|entry| {
            let compilation_options = wgpu::PipelineCompilationOptions { zero_initialize_workgroup_memory: false, ..Default::default() };
            self.device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor { label: Some(entry), layout: None, module: &module, entry_point: Some(entry), compilation_options, cache: None })
        });
        let buffer = |label, size: usize, usage| self.device.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size: size as u64, usage, mapped_at_creation: false });
        use wgpu::BufferUsages as U;
        let input = buffer("atoms", atoms * size_of::<Atom>(), U::STORAGE | U::COPY_DST);
        let near = buffer("near", atoms * most * 16, U::STORAGE);
        let slopes = buffer("slopes", atoms * 16 * self.kinds * r * 16, U::STORAGE);
        let said = buffer("said", atoms * size_of::<Said>(), U::STORAGE | U::COPY_SRC);
        let back = buffer("back", atoms * size_of::<Said>(), U::MAP_READ | U::COPY_DST);
        let all = [&input, &self.weights, &near, &slopes, &said];
        let bind = [0, 1].map(|p| {
            let entries: Vec<wgpu::BindGroupEntry> = all.iter().enumerate().filter(|(i, _)| p == 0 || *i != 1).map(|(i, b)| wgpu::BindGroupEntry { binding: i as u32, resource: b.as_entire_binding() }).collect();
            self.device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some("learned"), layout: &pipelines[p].get_bind_group_layout(0), entries: &entries })
        });
        Room { atoms, most, input, said, back, bind, pipelines }
    }

    /// Every atom's answer, or the most neighbours any had when there was no room for them.
    fn asked(&self, room: &Room, atoms: &[Atom]) -> Result<Vec<Said>, usize> {
        self.queue.write_buffer(&room.input, 0, bytemuck::cast_slice(atoms));
        let mut encoder = self.device.create_command_encoder(&Default::default());
        for p in 0..2 {
            let mut pass = encoder.begin_compute_pass(&Default::default());
            pass.set_pipeline(&room.pipelines[p]);
            pass.set_bind_group(0, &room.bind[p], &[]);
            pass.dispatch_workgroups(SIDE.min(atoms.len() as u32), (atoms.len() as u32).div_ceil(SIDE), 1);
        }
        encoder.copy_buffer_to_buffer(&room.said, 0, &room.back, 0, (atoms.len() * size_of::<Said>()) as u64);
        self.queue.submit(Some(encoder.finish()));
        let slice = room.back.slice(..);
        slice.map_async(wgpu::MapMode::Read, |r| r.expect("the answers mapped"));
        self.device.poll(wgpu::PollType::wait_indefinitely()).expect("the card finished");
        let said: Vec<Said> = bytemuck::cast_slice(&slice.get_mapped_range().expect("the answers")).to_vec();
        room.back.unmap();
        match said.iter().map(|s| s.near as usize).max() {
            Some(n) if n > room.most => Err(n),
            _ => Ok(said),
        }
    }
}

impl Between for GpuNetwork {
    fn answers(&self, a: &[Arrangement]) -> Vec<Answer> {
        let mut atoms = Vec::new();
        for a in a {
            let sides = a.box_of();
            assert!(a.square(), "the card has not been taught a box that leans");
            assert!(sides.iter().all(|l| self.reach < 1.5 * l), "a box so small that an atom sees past its nearest images");
            let first = atoms.len() as u32;
            for (x, k) in a.at.iter().zip(a.kinds.iter()) {
                // Into the box, so that single precision is spent on where in it.
                let at = std::array::from_fn(|e| (x[e] - sides[e] * (x[e] / sides[e]).floor()) as f32);
                atoms.push(Atom { at, kind: *k as u32, edge: sides[0] as f32, first, count: a.at.len() as u32, wide: sides[1] as f32, high: sides[2] as f32, pad: [0; 3] });
            }
        }
        if atoms.is_empty() {
            return Vec::new();
        }
        let mut held = self.room.lock().expect("the card's room");
        if held.as_ref().is_none_or(|r| r.atoms != atoms.len()) {
            *held = Some(self.room(atoms.len(), held.as_ref().map_or(MOST, |r| r.most)));
        }
        let said = loop {
            match self.asked(held.as_ref().expect("room"), &atoms) {
                Ok(said) => break said,
                Err(n) => *held = Some(self.room(atoms.len(), (n + n / 8).div_ceil(16) * 16)),
            }
        };
        let mut said = said.iter();
        a.iter()
            .map(|a| {
                let mut out = Answer { energy: 0.0, forces: Vec::with_capacity(a.at.len()), stretch: 0.0 };
                for s in said.by_ref().take(a.at.len()) {
                    out.energy += s.energy as f64;
                    out.stretch += s.stretch as f64;
                    out.forces.push(s.force.map(f64::from));
                }
                out
            })
            .collect()
    }
}
