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
//! `double.rs` has the work, a chunk of the grid at a time: the density with its gradient,
//! and the functions moving with their atoms against a potential's slopes; for the
//! electrostatics, which ask for less (`PointForces::density_alone`, `moving_by_density`),
//! the functions themselves and their first derivatives against a weight; and whole
//! matrices.
//!
//! `install_forces` puts it in place for a process.

use crate::double::Double;
use crate::shares::GpuShares;
use phys::electrons::basis::Basis;
use phys::electrons::gradient::{ForceEngine, PointForces};
use phys::electrons::scf::Batches;
use std::sync::Arc;

/// The card and its compiled shaders.
pub struct GpuForces {
    card: Arc<Double>,
    /// Whether the electrostatics' passes are done here.
    alone: bool,
    name: String,
    /// Whether a solve's whole matrices are made here.
    products: bool,
}

/// The part of its single rate that a card's double must reach to be given a solve's
/// whole matrices. Cards come in two kinds, a half or a third on one side and a 16th to a
/// 64th on the other, and this lies between. The owner's RTX 2060 is a 32nd, and a batch
/// at a time its first coarse step of eight waters took 11.7 s for the processor's 5.8.
/// `WHOLE=card` or `WHOLE=processor` in the environment decides it instead, to measure one
/// against the other.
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
        let first = match std::env::var("FIRST").as_deref() {
            Err(_) | Ok("double") => true,
            Ok("none") => false,
            Ok(x) => panic!("FIRST is none or double, not {x}"),
        };
        GpuForces::with(first, None)
    }

    /// [`GpuForces::new`], with the electrostatics' passes or without, and with other bytes
    /// for a chunk than its own.
    pub fn with(first: bool, room: Option<u64>) -> Result<GpuForces, String> {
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
            required_features: wgpu::Features::SHADER_F64 | adapter.features() & wgpu::Features::TIMESTAMP_QUERY,
            required_limits: adapter.limits(),
            ..Default::default()
        }))
        .map_err(|e| format!("no device: {e}"))?;
        let double = double_part(&device, &queue);
        let products = match std::env::var("WHOLE").as_deref() {
            Err(_) => double >= LARGE_PART,
            Ok("card") => true,
            Ok("processor") => false,
            Ok(x) => panic!("WHOLE is card or processor, not {x}"),
        };
        let what = if products { "forces, whole densities and matrices" } else { "forces and whole densities" };
        let card = Arc::new(Double::new(&device, &queue, room));
        Ok(GpuForces { products, alone: first, card, name: format!("gpu forces (f64, {} via {:?}; double {double:.3} of single: {what}{})", info.name, info.backend, if first { "" } else { ", the electrostatics' left to the processor" }) })
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    /// The shares of space moving, on the same card.
    pub fn shares(&self) -> GpuShares {
        GpuShares::new(&self.card.device, &self.card.queue, &self.name)
    }
}

/// Install the card's forces for this process, returning its name; or why not, in
/// which case the processor's stay.
pub fn install_forces() -> Result<String, String> {
    let gpu = GpuForces::new()?;
    let name = gpu.name.clone();
    // The shares of space moving.
    // Asked for with SHARES=1. On the owner's RTX 2060 the card is slower at them than eight
    // threads: 6.3 and 9.7 s for 5.9 and 5.7 in the electrostatics' two passes, and the
    // exchange-correlation forces 17.8 s for 12.6.
    if std::env::var("SHARES").is_ok_and(|s| s != "0") {
        phys::electrons::linear::shares::set_share_engine(Some(Arc::new(gpu.shares())));
    }
    phys::electrons::gradient::set_force_engine(Some(Arc::new(gpu)));
    Ok(name)
}

impl ForceEngine for GpuForces {
    fn prepare(&self, basis: &Basis, batches: &Batches, n: usize) -> Option<Box<dyn PointForces>> {
        Double::prepare(&self.card, basis, batches, n, true).map(|on| on as Box<dyn PointForces>)
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn prepare_alone(&self, basis: &Basis, batches: &Batches, n: usize) -> Option<Box<dyn PointForces + Send>> {
        self.alone.then(|| Double::prepare(&self.card, basis, batches, n, false))?
    }

    fn serves_solves(&self) -> bool {
        self.products
    }
}
