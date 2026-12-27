//! The forces' sums over a grid on the card, in **double** precision: how
//! exchange-correlation and dispersion pull on each atom (`electrons::gradient`,
//! whose [`ForceEngine`] this implements).
//!
//! A force is a small remainder of large terms and has no last value to be a change
//! of, so what `matrix.rs` does in single precision cannot be done here. A card of the
//! owner's kind makes double-precision numbers at some 25th of its single rate, which is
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
    /// Whether a solve's whole matrices are made here. They are, unless `WHOLE=processor` in
    /// the environment: eight waters' first visit to the full grids took 18.8 s with them on
    /// the owner's RTX 2060 and 28.7 without, though that card's double is a 25th of its
    /// single. A rule by that ratio stood here, a fifth or more, from when the card was given
    /// a batch at a time and lost by two to one; what it is given now is dense enough that
    /// its double beats the processor's all the same.
    products: bool,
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
        let products = match std::env::var("WHOLE").as_deref() {
            Err(_) | Ok("card") => true,
            Ok("processor") => false,
            Ok(x) => panic!("WHOLE is card or processor, not {x}"),
        };
        let what = if products { "forces, whole densities and matrices" } else { "forces and whole densities" };
        let card = Arc::new(Double::new(&device, &queue, room));
        Ok(GpuForces { products, alone: first, card, name: format!("gpu forces (f64, {} via {:?}: {what}{})", info.name, info.backend, if first { "" } else { ", the electrostatics' left to the processor" }) })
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

    fn prepare_ways(&self, ways: &[&Basis], batches: &Batches, n: usize, gradient: bool) -> Option<Vec<Box<dyn PointForces>>> {
        let made = (gradient || self.alone).then(|| Double::prepare_ways(&self.card, ways, batches, n, gradient))??;
        Some(made.into_iter().map(|on| on as Box<dyn PointForces>).collect())
    }

    fn serves_solves(&self) -> bool {
        self.products
    }
}
