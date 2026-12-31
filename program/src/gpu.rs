//! Drawing a [`Picture`] on a card, or on a processor pretending to be one.
//!
//! Five passes: what is solid, with its depth; the water over it, which reads
//! both; what is seen through; the air in front of all of it; and that onto the
//! screen with the words on top. From under water the order is another: see
//! `Renderer::draw`. The picture is drawn finer than the screen and
//! brought down, which is what smooths its edges.

use bytemuck::{Pod, Zeroable};
use wgpu::util::DeviceExt;

use crate::disc::Disc;
use crate::hud::Words;
use crate::picture::{Air, Ball, Corner, Picture, Puff, Sea, Solid, Under, WetCorner};

const HDR: wgpu::TextureFormat = wgpu::TextureFormat::Rgba16Float;
const DEPTH: wgpu::TextureFormat = wgpu::TextureFormat::Depth32Float;

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct Globals {
    lens: [f32; 4],
    light: [f32; 4],
    colour: [f32; 4],
    up: [f32; 4],
    size: [f32; 4],
    sky: [f32; 4],
    holes: [[[f32; 4]; 4]; crate::picture::HOLES],
    water: [f32; 4],
    absorbs: [f32; 4],
    scatters: [f32; 4],
    left: [f32; 4],
    bed: [f32; 4],
    wave: [f32; 4],
    air: [f32; 4],
    air_shape: [f32; 4],
    air_scatters: [f32; 4],
}

/// A card that was found, and the way to talk to it.
pub struct Card {
    pub instance: wgpu::Instance,
    pub adapter: wgpu::Adapter,
    pub device: wgpu::Device,
    pub queue: wgpu::Queue,
}

/// What to ask for a card, one after the other until one has it. On Windows that is
/// DirectX 12 and nothing else to begin with: only to ask Vulkan and OpenGL what there
/// is loads their drivers, and on a laptop with Intel UHD 620 graphics the program died
/// inside that. `WGPU_BACKEND` names others.
fn backends() -> Vec<wgpu::Backends> {
    match wgpu::Backends::from_env() {
        Some(named) => vec![named],
        None if cfg!(windows) => vec![wgpu::Backends::DX12, wgpu::Backends::all() - wgpu::Backends::DX12],
        None => vec![wgpu::Backends::all()],
    }
}

impl Card {
    /// The first card there is, and what `surface` made to draw on with it.
    pub fn first<S>(software: bool, mut surface: impl FnMut(&wgpu::Instance) -> Result<S, String>, of: impl Fn(&S) -> Option<&wgpu::Surface<'static>>) -> Result<(Card, S), String> {
        let mut why = Vec::new();
        for backends in backends() {
            let instance = wgpu::Instance::new(wgpu::InstanceDescriptor { backends, ..wgpu::InstanceDescriptor::new_without_display_handle_from_env() });
            let found = surface(&instance).and_then(|s| Ok((Card::find(instance, of(&s), software)?, s)));
            match found {
                Ok(f) => return Ok(f),
                Err(e) => why.push(e),
            }
        }
        Err(why.join("; "))
    }

    /// Find one: the fastest there is, or one made of software where a test
    /// wants the same picture on every machine.
    fn find(instance: wgpu::Instance, surface: Option<&wgpu::Surface<'_>>, software: bool) -> Result<Card, String> {
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            force_fallback_adapter: software,
            compatible_surface: surface,
            ..Default::default()
        }))
        .map_err(|e| format!("no graphics adapter: {e}"))?;
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
            label: Some("phys"),
            required_limits: wgpu::Limits::default().using_resolution(adapter.limits()),
            ..Default::default()
        }))
        .map_err(|e| format!("the graphics adapter would not start: {e}"))?;
        Ok(Card { instance, adapter, device, queue })
    }

    pub fn offscreen(software: bool) -> Result<Card, String> {
        Ok(Card::first(software, |_| Ok(()), |_| None)?.0)
    }

    pub fn name(&self) -> String {
        let i = self.adapter.get_info();
        format!("{} ({:?})", i.name, i.backend)
    }
}

/// A buffer that grows and never shrinks.
struct Room {
    buffer: wgpu::Buffer,
    usage: wgpu::BufferUsages,
    count: u32,
}

impl Room {
    fn new(device: &wgpu::Device, usage: wgpu::BufferUsages) -> Room {
        let usage = usage | wgpu::BufferUsages::COPY_DST;
        let buffer = device.create_buffer(&wgpu::BufferDescriptor { label: None, size: 1024, usage, mapped_at_creation: false });
        Room { buffer, usage, count: 0 }
    }

    fn fill<T: Pod>(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, items: &[T]) {
        let bytes: &[u8] = bytemuck::cast_slice(items);
        if bytes.len() as u64 > self.buffer.size() {
            self.buffer = device.create_buffer(&wgpu::BufferDescriptor {
                label: None,
                size: (bytes.len() as u64).next_power_of_two(),
                usage: self.usage,
                mapped_at_creation: false,
            });
        }
        if !bytes.is_empty() {
            queue.write_buffer(&self.buffer, 0, bytes);
        }
        self.count = items.len() as u32;
    }
}

struct Targets {
    width: u32,
    height: u32,
    hdr: wgpu::Texture,
    hdr_view: wgpu::TextureView,
    behind: wgpu::Texture,
    depth: wgpu::TextureView,
    wet: wgpu::TextureView,
    /// What the water reads: the solid picture, its depth, and nothing in the
    /// place of its own.
    for_water: wgpu::BindGroup,
    for_rest: wgpu::BindGroup,
}

/// How many times finer than the screen a picture is drawn, each way.
pub const FINER: f32 = 1.5;

pub struct Renderer {
    globals: wgpu::Buffer,
    globals_group: wgpu::BindGroup,
    reads: wgpu::BindGroupLayout,
    ball: wgpu::RenderPipeline,
    boxes: wgpu::RenderPipeline,
    bars: wgpu::RenderPipeline,
    ground: wgpu::RenderPipeline,
    sheet: wgpu::RenderPipeline,
    sea: wgpu::RenderPipeline,
    puff: wgpu::RenderPipeline,
    air: wgpu::RenderPipeline,
    disc: wgpu::RenderPipeline,
    disc_reads: wgpu::BindGroupLayout,
    under: wgpu::RenderPipeline,
    tone: wgpu::RenderPipeline,
    tone_reads: wgpu::BindGroupLayout,
    sampler: wgpu::Sampler,
    screen: wgpu::Buffer,
    rooms: [Room; 10],
    targets: Option<Targets>,
    nothing_wet: wgpu::TextureView,
    words: wgpu::Texture,
    said: u64,
    /// The format drawn to, and whether it does its own encoding.
    encode: bool,
    /// How many times finer than the screen the picture is drawn, each way.
    pub finer: f32,
    /// Whether the ground's cells are ruled.
    pub ruled: bool,
}

fn layout_of(floats: &[u32]) -> (u64, Vec<wgpu::VertexAttribute>) {
    let mut at = 0;
    let mut out = Vec::new();
    for (k, n) in floats.iter().enumerate() {
        let format = match n {
            2 => wgpu::VertexFormat::Float32x2,
            3 => wgpu::VertexFormat::Float32x3,
            _ => wgpu::VertexFormat::Float32x4,
        };
        out.push(wgpu::VertexAttribute { format, offset: at, shader_location: k as u32 });
        at += 4 * *n as u64;
    }
    (at, out)
}

impl Renderer {
    /// A renderer onto textures of `format`.
    pub fn new(card: &Card, format: wgpu::TextureFormat) -> Renderer {
        let device = &card.device;
        let shader = device.create_shader_module(wgpu::include_wgsl!("shaders.wgsl"));
        let uniform = |binding, visibility| wgpu::BindGroupLayoutEntry {
            binding,
            visibility,
            ty: wgpu::BindingType::Buffer { ty: wgpu::BufferBindingType::Uniform, has_dynamic_offset: false, min_binding_size: None },
            count: None,
        };
        let texture = |binding, sample_type| wgpu::BindGroupLayoutEntry {
            binding,
            visibility: wgpu::ShaderStages::FRAGMENT,
            ty: wgpu::BindingType::Texture { sample_type, view_dimension: wgpu::TextureViewDimension::D2, multisampled: false },
            count: None,
        };
        let world = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("globals"),
            entries: &[uniform(0, wgpu::ShaderStages::VERTEX_FRAGMENT)],
        });
        let reads = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("behind"),
            entries: &[
                texture(0, wgpu::TextureSampleType::Float { filterable: false }),
                texture(1, wgpu::TextureSampleType::Depth),
                texture(2, wgpu::TextureSampleType::Depth),
            ],
        });
        let globals = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("globals"),
            size: std::mem::size_of::<Globals>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let globals_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: None,
            layout: &world,
            entries: &[wgpu::BindGroupEntry { binding: 0, resource: globals.as_entire_binding() }],
        });
        let alone = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: None,
            bind_group_layouts: &[Some(&world)],
            immediate_size: 0,
        });
        let reading = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: None,
            bind_group_layouts: &[Some(&world), Some(&reads)],
            immediate_size: 0,
        });

        let disc_reads = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("disc"),
            entries: &[
                uniform(0, wgpu::ShaderStages::FRAGMENT),
                texture(1, wgpu::TextureSampleType::Float { filterable: false }),
                texture(2, wgpu::TextureSampleType::Float { filterable: false }),
            ],
        });
        let of_a_disc = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: None,
            bind_group_layouts: &[Some(&world), Some(&reads), Some(&disc_reads)],
            immediate_size: 0,
        });

        let pipeline = |name: &str,
                        layout: &wgpu::PipelineLayout,
                        vs: &str,
                        fs: &str,
                        floats: &[u32],
                        each: wgpu::VertexStepMode,
                        depth: bool,
                        format: wgpu::TextureFormat,
                        blend: Option<wgpu::BlendState>| {
            let (stride, attributes) = layout_of(floats);
            let buffers = [Some(wgpu::VertexBufferLayout { array_stride: stride, step_mode: each, attributes: &attributes })];
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(name),
                layout: Some(layout),
                vertex: wgpu::VertexState {
                    module: &shader,
                    entry_point: Some(vs),
                    compilation_options: Default::default(),
                    buffers: if floats.is_empty() { &[] } else { &buffers },
                },
                primitive: wgpu::PrimitiveState::default(),
                depth_stencil: depth.then(|| wgpu::DepthStencilState {
                    format: DEPTH,
                    depth_write_enabled: Some(true),
                    depth_compare: Some(wgpu::CompareFunction::Greater),
                    stencil: Default::default(),
                    bias: Default::default(),
                }),
                multisample: Default::default(),
                fragment: Some(wgpu::FragmentState {
                    module: &shader,
                    entry_point: Some(fs),
                    compilation_options: Default::default(),
                    targets: &[Some(wgpu::ColorTargetState { format, blend, write_mask: wgpu::ColorWrites::ALL })],
                }),
                multiview_mask: None,
                cache: None,
            })
        };
        use wgpu::VertexStepMode::{Instance, Vertex};
        let over = wgpu::BlendState::PREMULTIPLIED_ALPHA_BLENDING;
        let haze = wgpu::BlendState {
            color: wgpu::BlendComponent { src_factor: wgpu::BlendFactor::One, dst_factor: wgpu::BlendFactor::SrcAlpha, operation: wgpu::BlendOperation::Add },
            alpha: wgpu::BlendComponent { src_factor: wgpu::BlendFactor::Zero, dst_factor: wgpu::BlendFactor::One, operation: wgpu::BlendOperation::Add },
        };

        let tone_reads = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("tone"),
            entries: &[
                texture(0, wgpu::TextureSampleType::Float { filterable: true }),
                wgpu::BindGroupLayoutEntry {
                    binding: 1,
                    visibility: wgpu::ShaderStages::FRAGMENT,
                    ty: wgpu::BindingType::Sampler(wgpu::SamplerBindingType::Filtering),
                    count: None,
                },
                texture(2, wgpu::TextureSampleType::Float { filterable: true }),
                uniform(3, wgpu::ShaderStages::FRAGMENT),
            ],
        });
        let toning = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: None,
            bind_group_layouts: &[Some(&tone_reads)],
            immediate_size: 0,
        });
        let solid = &[4, 4, 4, 4, 4, 4];
        let v = wgpu::BufferUsages::VERTEX;
        let room = |u| Room::new(device, u);
        Renderer {
            ball: pipeline("balls", &alone, "ball_vs", "ball_fs", &[4, 4, 4, 4], Instance, true, HDR, None),
            boxes: pipeline("boxes", &alone, "box_vs", "solid_fs", solid, Instance, true, HDR, None),
            bars: pipeline("bars", &alone, "bar_vs", "solid_fs", solid, Instance, true, HDR, None),
            ground: pipeline("ground", &alone, "ground_vs", "ground_fs", &[3, 3, 2, 3, 3], Vertex, true, HDR, None),
            sheet: pipeline("sheet", &reading, "sheet_vs", "sheet_fs", &[3, 3, 4, 4], Vertex, true, HDR, Some(wgpu::BlendState::ALPHA_BLENDING)),
            sea: pipeline("sea", &reading, "sea_vs", "sea_fs", &[4, 4, 4, 4, 4], Instance, true, HDR, None),
            puff: pipeline("puffs", &reading, "puff_vs", "puff_fs", &[4, 4, 4], Instance, false, HDR, Some(over)),
            air: pipeline("air", &reading, "air_vs", "air_fs", &[4, 4, 4], Instance, false, HDR, Some(haze)),
            disc: pipeline("disc", &of_a_disc, "disc_vs", "disc_fs", &[], Vertex, false, HDR, Some(haze)),
            disc_reads,
            under: pipeline("under water", &reading, "under_vs", "under_fs", &[], Vertex, false, HDR, None),
            tone: pipeline("tone", &toning, "flat_vs", "tone_fs", &[], Vertex, false, format, None),
            globals,
            globals_group,
            reads,
            tone_reads,
            sampler: device.create_sampler(&wgpu::SamplerDescriptor {
                mag_filter: wgpu::FilterMode::Linear,
                min_filter: wgpu::FilterMode::Linear,
                ..Default::default()
            }),
            screen: device.create_buffer(&wgpu::BufferDescriptor {
                label: None,
                size: 16,
                usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            }),
            rooms: [
                room(v),
                room(v),
                room(v),
                room(v),
                room(wgpu::BufferUsages::INDEX),
                room(v),
                room(wgpu::BufferUsages::INDEX),
                room(v),
                room(v),
                room(v),
            ],
            targets: None,
            nothing_wet: depth_texture(device, 1, 1),
            words: words_texture(card, &Words::none()),
            said: 0,
            encode: !format.is_srgb(),
            finer: FINER,
            ruled: true,
        }
    }

    fn target(&mut self, device: &wgpu::Device, width: u32, height: u32) {
        if self.targets.as_ref().is_some_and(|t| t.width == width && t.height == height) {
            return;
        }
        let colour = |usage| {
            device.create_texture(&wgpu::TextureDescriptor {
                label: Some("picture"),
                size: wgpu::Extent3d { width, height, depth_or_array_layers: 1 },
                mip_level_count: 1,
                sample_count: 1,
                dimension: wgpu::TextureDimension::D2,
                format: HDR,
                usage,
                view_formats: &[],
            })
        };
        let hdr = colour(wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_SRC);
        let behind = colour(wgpu::TextureUsages::TEXTURE_BINDING | wgpu::TextureUsages::COPY_DST);
        let (hdr_view, behind_view) = (hdr.create_view(&Default::default()), behind.create_view(&Default::default()));
        let (depth, wet) = (depth_texture(device, width, height), depth_texture(device, width, height));
        let group = |wet: &wgpu::TextureView| {
            device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: None,
                layout: &self.reads,
                entries: &[
                    wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::TextureView(&behind_view) },
                    wgpu::BindGroupEntry { binding: 1, resource: wgpu::BindingResource::TextureView(&depth) },
                    wgpu::BindGroupEntry { binding: 2, resource: wgpu::BindingResource::TextureView(wet) },
                ],
            })
        };
        let (for_water, for_rest) = (group(&self.nothing_wet), group(&wet));
        self.targets = Some(Targets { width, height, hdr, hdr_view, behind, depth, wet, for_water, for_rest });
    }

    /// What the card reads of a disc.
    fn disc_of(&self, card: &Card, d: &Disc) -> wgpu::BindGroup {
        let device = &card.device;
        let (table, shade) = d.laid();
        let four = |v: [f32; 3], w: f32| [v[0], v[1], v[2], w];
        let said = [
            four(d.at, d.inner),
            four(d.axes[0], d.outer),
            four(d.axes[1], d.thin),
            four(d.axes[2], d.thick),
            four(d.light, d.near()),
        ];
        let uniform = device.create_buffer_init(&wgpu::util::BufferInitDescriptor { label: None, contents: bytemuck::cast_slice(&said), usage: wgpu::BufferUsages::UNIFORM });
        let texture = |width: usize, of: &[[f32; 4]]| {
            let size = wgpu::Extent3d { width: width as u32, height: (of.len() / width) as u32, depth_or_array_layers: 1 };
            let desc = wgpu::TextureDescriptor {
                label: Some("disc"),
                size,
                mip_level_count: 1,
                sample_count: 1,
                dimension: wgpu::TextureDimension::D2,
                format: wgpu::TextureFormat::Rgba32Float,
                usage: wgpu::TextureUsages::TEXTURE_BINDING,
                view_formats: &[],
            };
            device.create_texture_with_data(&card.queue, &desc, wgpu::util::TextureDataOrder::LayerMajor, bytemuck::cast_slice(of)).create_view(&Default::default())
        };
        let (table, shade) = (texture(d.around, &table), texture(crate::disc::SLOPES, &shade));
        device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: None,
            layout: &self.disc_reads,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: uniform.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: wgpu::BindingResource::TextureView(&table) },
                wgpu::BindGroupEntry { binding: 2, resource: wgpu::BindingResource::TextureView(&shade) },
            ],
        })
    }

    /// Draw a picture `width` by `height` onto `to`, with `words` over it.
    pub fn draw(&mut self, card: &Card, p: &Picture, words: &Words, to: &wgpu::TextureView, width: u32, height: u32) {
        let (device, queue) = (&card.device, &card.queue);
        let most = device.limits().max_texture_dimension_2d;
        let fine = |n: u32| ((n as f32 * self.finer).round() as u32).clamp(1, most);
        let (w, h) = (fine(width), fine(height));
        self.target(device, w, h);
        if words.version != self.said {
            self.words = words_texture(card, words);
            self.said = words.version;
        }

        let fy = 1.0 / (0.5 * p.fov).tan() as f32;
        let fx = fy * height as f32 / width as f32;
        // As near as nothing gets: a twentieth of the way to the nearest thing.
        let near = (p.nearest * 0.05).clamp(1e-12, 1e25) as f32;
        let up = p.up;
        let has_up = up.iter().any(|x| *x != 0.0);
        let light = p.light;
        let in_air = p.airs.iter().any(|a| a.over < 8.0 * a.height);
        let lit = light.map(|l| l.colour).unwrap_or([0.0; 3]);
        // What there is to be mirrored: a sky, or the dim round of a lamp.
        let day = light.map(|l| (l.dir[0] * up[0] + l.dir[1] * up[1] + l.dir[2] * up[2]).max(0.0)).unwrap_or(0.0);
        let sky = if in_air { [0.20 * day, 0.34 * day, 0.62 * day] } else { [0.30, 0.36, 0.44] };
        let ambient = match light {
            Some(l) if l.lamp => 0.16,
            _ if in_air => 0.14 * day.max(0.02),
            _ => 0.012,
        };
        let g = Globals {
            lens: [fx, fy, near, (2.0 / fy) / h as f32],
            light: light.map(|l| [l.dir[0], l.dir[1], l.dir[2], l.dist]).unwrap_or([0.0, 0.0, 1.0, 1e30]),
            colour: [lit[0], lit[1], lit[2], ambient],
            up: [up[0], up[1], up[2], has_up as u32 as f32],
            size: [w as f32, h as f32, (p.instant % 1e6) as f32, self.ruled as u32 as f32],
            sky: [sky[0] * lit[0], sky[1] * lit[1], sky[2] * lit[2], 0.0],
            holes: std::array::from_fn(|k| p.holes.get(k).copied().unwrap_or_default()),
            ..p.under.map(|u| under_water(&u, p.airs.first())).unwrap_or(bytemuck::Zeroable::zeroed())
        };
        queue.write_buffer(&self.globals, 0, bytemuck::bytes_of(&g));
        queue.write_buffer(&self.screen, 0, bytemuck::cast_slice(&[width as f32, height as f32, self.encode as u32 as f32, p.exposure]));
        let r = &mut self.rooms;
        r[0].fill::<Ball>(device, queue, &p.balls);
        r[1].fill::<Solid>(device, queue, &p.boxes);
        r[2].fill::<Solid>(device, queue, &p.bars);
        r[3].fill::<Corner>(device, queue, &p.ground);
        r[4].fill::<u32>(device, queue, &p.ground_faces);
        r[5].fill::<WetCorner>(device, queue, &p.water);
        r[6].fill::<u32>(device, queue, &p.water_faces);
        r[7].fill::<Sea>(device, queue, &p.seas);
        r[8].fill::<Puff>(device, queue, &p.puffs);
        r[9].fill::<Air>(device, queue, &p.airs);

        let discs: Vec<wgpu::BindGroup> = p.discs.iter().map(|d| self.disc_of(card, d)).collect();
        let t = self.targets.as_ref().expect("made above");
        let r = &self.rooms;
        let mut enc = device.create_command_encoder(&Default::default());
        let clear = wgpu::Operations { load: wgpu::LoadOp::Clear(wgpu::Color { r: 0.0012, g: 0.0014, b: 0.002, a: 1.0 }), store: wgpu::StoreOp::Store };
        let keep = wgpu::Operations { load: wgpu::LoadOp::Load, store: wgpu::StoreOp::Store };
        let nothing = wgpu::Operations { load: wgpu::LoadOp::Clear(0.0), store: wgpu::StoreOp::Store };
        let pass = |enc: &mut wgpu::CommandEncoder, view: &wgpu::TextureView, ops, depth: Option<&wgpu::TextureView>, what: &dyn Fn(&mut wgpu::RenderPass<'_>)| {
            let mut rp = enc.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: None,
                color_attachments: &[Some(wgpu::RenderPassColorAttachment { view, depth_slice: None, resolve_target: None, ops })],
                depth_stencil_attachment: depth.map(|view| wgpu::RenderPassDepthStencilAttachment { view, depth_ops: Some(nothing), stencil_ops: None }),
                ..Default::default()
            });
            what(&mut rp);
        };
        let each = |rp: &mut wgpu::RenderPass<'_>, pipe: &wgpu::RenderPipeline, room: &Room, corners: u32| {
            if room.count > 0 {
                rp.set_pipeline(pipe);
                rp.set_vertex_buffer(0, room.buffer.slice(..));
                rp.draw(0..corners, 0..room.count);
            }
        };
        let mesh = |rp: &mut wgpu::RenderPass<'_>, pipe: &wgpu::RenderPipeline, corners: &Room, faces: &Room| {
            if faces.count > 0 {
                rp.set_pipeline(pipe);
                rp.set_vertex_buffer(0, corners.buffer.slice(..));
                rp.set_index_buffer(faces.buffer.slice(..), wgpu::IndexFormat::Uint32);
                rp.draw_indexed(0..faces.count, 0, 0..1);
            }
        };
        pass(&mut enc, &t.hdr_view, clear, Some(&t.depth), &|rp| {
            rp.set_bind_group(0, &self.globals_group, &[]);
            each(rp, &self.ball, &r[0], 6);
            each(rp, &self.boxes, &r[1], 36);
            each(rp, &self.bars, &r[2], 144);
            mesh(rp, &self.ground, &r[3], &r[4]);
        });
        let copy = |enc: &mut wgpu::CommandEncoder| enc.copy_texture_to_texture(t.hdr.as_image_copy(), t.behind.as_image_copy(), wgpu::Extent3d { width: w, height: h, depth_or_array_layers: 1 });
        // From the furthest, stopping for each drop that has to see what is so far drawn.
        let puffs = |enc: &mut wgpu::CommandEncoder, reads: &wgpu::BindGroup| {
            let mut from = 0;
            while from < p.puffs.len() {
                let bends = p.puffs[from].bends > 0.0;
                let to = if bends { from + 1 } else { p.puffs[from..].iter().position(|x| x.bends > 0.0).map_or(p.puffs.len(), |n| from + n) };
                if bends {
                    copy(enc);
                }
                pass(enc, &t.hdr_view, keep, None, &|rp| {
                    rp.set_bind_group(0, &self.globals_group, &[]);
                    rp.set_bind_group(1, reads, &[]);
                    rp.set_pipeline(&self.puff);
                    rp.set_vertex_buffer(0, r[8].buffer.slice(..));
                    rp.draw(0..6, from as u32..to as u32);
                });
                from = to;
            }
        };
        // From under water everything else is behind it, the lights and hazes over it
        // too; its own shader has the air.
        if p.under.is_some() {
            puffs(&mut enc, &t.for_water);
        }
        copy(&mut enc);
        pass(&mut enc, &t.hdr_view, keep, Some(&t.wet), &|rp| {
            rp.set_bind_group(0, &self.globals_group, &[]);
            rp.set_bind_group(1, &t.for_water, &[]);
            if p.under.is_none() {
                mesh(rp, &self.sheet, &r[5], &r[6]);
                each(rp, &self.sea, &r[7], 6);
            }
        });
        if p.under.is_none() {
            puffs(&mut enc, &t.for_rest);
        }
        pass(&mut enc, &t.hdr_view, keep, None, &|rp| {
            rp.set_bind_group(0, &self.globals_group, &[]);
            if p.under.is_some() {
                rp.set_bind_group(1, &t.for_water, &[]);
                rp.set_pipeline(&self.under);
                rp.draw(0..6, 0..1);
                return;
            }
            rp.set_bind_group(1, &t.for_rest, &[]);
            for d in &discs {
                rp.set_pipeline(&self.disc);
                rp.set_bind_group(2, d, &[]);
                rp.draw(0..6, 0..1);
            }
            each(rp, &self.air, &r[9], 6);
        });
        let tone = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: None,
            layout: &self.tone_reads,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: wgpu::BindingResource::TextureView(&t.hdr_view) },
                wgpu::BindGroupEntry { binding: 1, resource: wgpu::BindingResource::Sampler(&self.sampler) },
                wgpu::BindGroupEntry { binding: 2, resource: wgpu::BindingResource::TextureView(&self.words.create_view(&Default::default())) },
                wgpu::BindGroupEntry { binding: 3, resource: self.screen.as_entire_binding() },
            ],
        });
        pass(&mut enc, to, clear, None, &|rp| {
            rp.set_pipeline(&self.tone);
            rp.set_bind_group(0, &tone, &[]);
            rp.draw(0..6, 0..1);
        });
        queue.submit([enc.finish()]);
    }
}

/// What the shader is told of the water the camera is in, and the air over that.
fn under_water(u: &Under, air: Option<&Air>) -> Globals {
    let four = |v: [f32; 3], w: f32| [v[0], v[1], v[2], w];
    Globals {
        water: four(u.up, u.over as f32),
        absorbs: four(u.absorbs, u.index),
        scatters: four(u.scatters, 0.0),
        left: four(u.left, u.slant),
        bed: four(u.bed, u.deep as f32),
        wave: four(u.wave, u.slope),
        air: air.map_or([0.0; 4], |a| four(a.dir, a.dist + u.over as f32)),
        air_shape: air.map_or([0.0, 0.0, 0.0, u.phase], |a| [a.base, a.over + u.over as f32, a.height, u.phase]),
        air_scatters: air.map_or([0.0; 4], |a| four(a.scatters, 0.0)),
        ..bytemuck::Zeroable::zeroed()
    }
}

fn depth_texture(device: &wgpu::Device, width: u32, height: u32) -> wgpu::TextureView {
    device
        .create_texture(&wgpu::TextureDescriptor {
            label: Some("depth"),
            size: wgpu::Extent3d { width, height, depth_or_array_layers: 1 },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: DEPTH,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::TEXTURE_BINDING,
            view_formats: &[],
        })
        .create_view(&Default::default())
}

fn words_texture(card: &Card, w: &Words) -> wgpu::Texture {
    card.device.create_texture_with_data(
        &card.queue,
        &wgpu::TextureDescriptor {
            label: Some("words"),
            size: wgpu::Extent3d { width: w.width.max(1), height: w.height.max(1), depth_or_array_layers: 1 },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format: wgpu::TextureFormat::Rgba8Unorm,
            usage: wgpu::TextureUsages::TEXTURE_BINDING,
            view_formats: &[],
        },
        wgpu::util::TextureDataOrder::LayerMajor,
        &w.rgba,
    )
}

/// A picture as bytes: three to a pixel, top row first.
pub struct Image {
    pub width: u32,
    pub height: u32,
    pub rgb: Vec<u8>,
}

impl Image {
    pub fn at(&self, x: u32, y: u32) -> [u8; 3] {
        let k = 3 * (y * self.width + x) as usize;
        [self.rgb[k], self.rgb[k + 1], self.rgb[k + 2]]
    }

    pub fn save(&self, path: &str) -> std::io::Result<()> {
        let mut c = phys::render::Canvas::new(self.width as usize, self.height as usize);
        c.rgb.copy_from_slice(&self.rgb);
        phys::render::write_png(&c, path)
    }
}

/// Somewhere to draw that is not a window.
pub struct Offscreen {
    pub card: Card,
    pub renderer: Renderer,
    width: u32,
    height: u32,
    target: wgpu::Texture,
}

impl Offscreen {
    pub fn new(width: u32, height: u32, software: bool) -> Result<Offscreen, String> {
        let card = Card::offscreen(software)?;
        let format = wgpu::TextureFormat::Rgba8Unorm;
        let renderer = Renderer::new(&card, format);
        let target = card.device.create_texture(&wgpu::TextureDescriptor {
            label: Some("offscreen"),
            size: wgpu::Extent3d { width, height, depth_or_array_layers: 1 },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::COPY_SRC,
            view_formats: &[],
        });
        Ok(Offscreen { card, renderer, width, height, target })
    }

    pub fn shoot(&mut self, p: &Picture, words: &Words) -> Image {
        let view = self.target.create_view(&Default::default());
        self.renderer.draw(&self.card, p, words, &view, self.width, self.height);
        let device = &self.card.device;
        let row = (4 * self.width).next_multiple_of(wgpu::COPY_BYTES_PER_ROW_ALIGNMENT);
        let buffer = device.create_buffer(&wgpu::BufferDescriptor {
            label: None,
            size: row as u64 * self.height as u64,
            usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
            mapped_at_creation: false,
        });
        let mut enc = device.create_command_encoder(&Default::default());
        enc.copy_texture_to_buffer(
            self.target.as_image_copy(),
            wgpu::TexelCopyBufferInfo {
                buffer: &buffer,
                layout: wgpu::TexelCopyBufferLayout { offset: 0, bytes_per_row: Some(row), rows_per_image: None },
            },
            wgpu::Extent3d { width: self.width, height: self.height, depth_or_array_layers: 1 },
        );
        self.card.queue.submit([enc.finish()]);
        buffer.slice(..).map_async(wgpu::MapMode::Read, |r| r.expect("the picture could not be read back"));
        device.poll(wgpu::PollType::wait_indefinitely()).expect("the card stopped");
        let mapped = buffer.slice(..).get_mapped_range().expect("mapped above");
        let mut rgb = Vec::with_capacity((3 * self.width * self.height) as usize);
        for y in 0..self.height as usize {
            for x in 0..self.width as usize {
                let k = y * row as usize + 4 * x;
                rgb.extend_from_slice(&mapped[k..k + 3]);
            }
        }
        Image { width: self.width, height: self.height, rgb }
    }
}
