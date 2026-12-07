//! Optional GPU backend for anchored 5' adapter matching.
//!
//! Scope is deliberately narrow. Profiling this pipeline showed the work is
//! dominated by parsing, buffer copies and IO, not arithmetic, so offloading
//! the whole classifier would move very little. The one part that *is* compute
//! bound is brute-force nearest-adapter search: for every read, the Hamming
//! distance between its packed 5' prefix and every adapter. On the CPU that is
//! avoided entirely by [`crate::matcher::VariantIndex`], but the index is only
//! affordable while `adapters x variants` stays small — past a few errors over
//! a few thousand barcodes it stops fitting, and the brute-force scan is what
//! remains. That scan is embarrassingly parallel and is what this module runs.
//!
//! One wgpu backend covers all the targets of interest: Vulkan on Linux
//! (RTX-class cards and GB10), Vulkan or DX12 on Windows, Metal on Apple
//! silicon. Everything falls back to the CPU when no adapter is available.

use bytemuck::{Pod, Zeroable};
use wgpu::util::DeviceExt;

/// Sentinel written when no adapter is within the error budget.
pub const NO_MATCH: u32 = u32::MAX;

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct Params {
    n_reads: u32,
    n_adapters: u32,
    max_err: u32,
    _pad: u32,
}

const SHADER: &str = r#"
struct Params {
    n_reads: u32,
    n_adapters: u32,
    max_err: u32,
    _pad: u32,
};

@group(0) @binding(0) var<uniform> params: Params;
@group(0) @binding(1) var<storage, read> reads: array<u32>;
@group(0) @binding(2) var<storage, read> adapters: array<u32>;
@group(0) @binding(3) var<storage, read_write> best: array<u32>;

// Both operands are 2 bits per base, so XOR marks differing bases as non-zero
// 2-bit groups. Folding each group down to its low bit turns the popcount into
// a Hamming distance in bases.
fn hamming2(a: u32, b: u32) -> u32 {
    let x = a ^ b;
    let m = (x | (x >> 1u)) & 0x55555555u;
    return countOneBits(m);
}

@compute @workgroup_size(256)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let i = gid.x;
    if (i >= params.n_reads) {
        return;
    }
    let r = reads[i];
    var bd: u32 = 0xFFFFFFFFu;
    var bi: u32 = 0xFFFFFFFFu;
    var tied: u32 = 0u;
    for (var a: u32 = 0u; a < params.n_adapters; a = a + 1u) {
        let d = hamming2(r, adapters[2u*a]);
        // Strictly-less keeps the earliest adapter on a tie, matching the CPU.
        if (d < bd) {
            bd = d;
            bi = a;
            tied = 0u;
        } else if (d == bd && adapters[2u*a+1u] != adapters[2u*bi+1u]) {
            tied = 0x80000000u;
        }
    }
    if (bd <= params.max_err) {
        best[i] = bi | tied;
    } else {
        best[i] = 0xFFFFFFFFu;
    }
}
"#;

pub struct GpuMatcher {
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::ComputePipeline,
    layout: wgpu::BindGroupLayout,
    adapters_buf: wgpu::Buffer,
    n_adapters: u32,
    max_err: u32,
    info: String,
}

impl GpuMatcher {
    /// Bring up a compute device and upload the adapter table.
    /// Returns `None` when no usable adapter exists, so the caller can fall
    /// back to the CPU without treating it as an error.
    #[cfg(test)]
    pub fn new(packed_adapters: &[u32], max_err: u32) -> Option<GpuMatcher> {
        Self::with_labels(packed_adapters, &vec![0; packed_adapters.len()], max_err)
    }

    pub fn with_labels(packed_adapters: &[u32], labels: &[u16], max_err: u32) -> Option<GpuMatcher> {
        assert_eq!(packed_adapters.len(), labels.len());
        if packed_adapters.is_empty() {
            log::warn!("GPU matcher received an empty adapter sequence table");
            return None;
        }
        let instance = wgpu::Instance::default();
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            compatible_surface: None,
            force_fallback_adapter: false,
        })).or_else(|| {
            let available = instance.enumerate_adapters(wgpu::Backends::all());
            log::warn!("wgpu could not select a compute adapter; visible adapters: {:?}",
                available.iter().map(|a| a.get_info()).collect::<Vec<_>>());
            None
        })?;
        let ainfo = adapter.get_info();
        let info = format!("{} ({:?}, {:?})", ainfo.name, ainfo.device_type, ainfo.backend);

        let (device, queue) = pollster::block_on(adapter.request_device(
            &wgpu::DeviceDescriptor {
                label: Some("segpe"),
                required_features: wgpu::Features::empty(),
                required_limits: wgpu::Limits::downlevel_defaults(),
                memory_hints: wgpu::MemoryHints::Performance,
            },
            None,
        ))
        .map_err(|err| log::warn!("wgpu device request failed for {info}: {err}"))
        .ok()?;

        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("segpe-match"),
            source: wgpu::ShaderSource::Wgsl(SHADER.into()),
        });

        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: None,
            entries: &[
                bind_entry(0, wgpu::BufferBindingType::Uniform),
                bind_entry(1, wgpu::BufferBindingType::Storage { read_only: true }),
                bind_entry(2, wgpu::BufferBindingType::Storage { read_only: true }),
                bind_entry(3, wgpu::BufferBindingType::Storage { read_only: false }),
            ],
        });

        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: None,
            bind_group_layouts: &[&layout],
            push_constant_ranges: &[],
        });

        let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("segpe-match"),
            layout: Some(&pipeline_layout),
            module: &shader,
            entry_point: "main",
            compilation_options: Default::default(),
            cache: None,
        });

        let entries: Vec<_> = packed_adapters.iter().zip(labels)
            .flat_map(|(&code, &label)| [code, u32::from(label)]).collect();
        let adapters_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("adapters"),
            contents: bytemuck::cast_slice(&entries),
            usage: wgpu::BufferUsages::STORAGE,
        });

        Some(GpuMatcher {
            device,
            queue,
            pipeline,
            layout,
            adapters_buf,
            n_adapters: packed_adapters.len() as u32,
            max_err,
            info,
        })
    }

    pub fn info(&self) -> &str {
        &self.info
    }

    /// Nearest adapter for each packed read prefix, or [`NO_MATCH`].
    pub fn match_batch(&self, packed_reads: &[u32], out: &mut Vec<u32>) {
        out.clear();
        if packed_reads.is_empty() {
            return;
        }
        let n = packed_reads.len();
        let bytes = (n * 4) as u64;

        let reads_buf = self
            .device
            .create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("reads"),
                contents: bytemuck::cast_slice(packed_reads),
                usage: wgpu::BufferUsages::STORAGE,
            });
        let best_buf = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("best"),
            size: bytes,
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
            mapped_at_creation: false,
        });
        let staging = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("staging"),
            size: bytes,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let params = Params {
            n_reads: n as u32,
            n_adapters: self.n_adapters,
            max_err: self.max_err,
            _pad: 0,
        };
        let params_buf = self
            .device
            .create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("params"),
                contents: bytemuck::bytes_of(&params),
                usage: wgpu::BufferUsages::UNIFORM,
            });

        let bind = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: None,
            layout: &self.layout,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: params_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: reads_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 2, resource: self.adapters_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 3, resource: best_buf.as_entire_binding() },
            ],
        });

        let mut enc = self
            .device
            .create_command_encoder(&wgpu::CommandEncoderDescriptor { label: None });
        {
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor {
                label: None,
                timestamp_writes: None,
            });
            pass.set_pipeline(&self.pipeline);
            pass.set_bind_group(0, &bind, &[]);
            pass.dispatch_workgroups(((n + 255) / 256) as u32, 1, 1);
        }
        enc.copy_buffer_to_buffer(&best_buf, 0, &staging, 0, bytes);
        self.queue.submit(Some(enc.finish()));

        let slice = staging.slice(..);
        let (tx, rx) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        self.device.poll(wgpu::Maintain::Wait);
        if rx.recv().is_err() {
            return;
        }
        let data = slice.get_mapped_range();
        out.extend_from_slice(bytemuck::cast_slice(&data));
        drop(data);
        staging.unmap();
    }
}

fn bind_entry(binding: u32, ty: wgpu::BufferBindingType) -> wgpu::BindGroupLayoutEntry {
    wgpu::BindGroupLayoutEntry {
        binding,
        visibility: wgpu::ShaderStages::COMPUTE,
        ty: wgpu::BindingType::Buffer {
            ty,
            has_dynamic_offset: false,
            min_binding_size: None,
        },
        count: None,
    }
}

/// The same search the shader performs, used both as a fallback and as the
/// oracle the GPU results are checked against.
pub fn match_batch_cpu(
    packed_reads: &[u32],
    packed_adapters: &[u32],
    max_err: u32,
    out: &mut Vec<u32>,
) {
    out.clear();
    out.reserve(packed_reads.len());
    for &r in packed_reads {
        let mut bd = u32::MAX;
        let mut bi = NO_MATCH;
        for (a, &ad) in packed_adapters.iter().enumerate() {
            let x = r ^ ad;
            let m = (x | (x >> 1)) & 0x5555_5555;
            let d = m.count_ones();
            if d < bd {
                bd = d;
                bi = a as u32;
            }
        }
        out.push(if bd <= max_err { bi } else { NO_MATCH });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn device_tie_requires_equal_distance_to_different_labels() {
        if let Some(gpu) = GpuMatcher::with_labels(&[0, 1, 2], &[4, 4, 5], 1) {
            let mut out = Vec::new();
            gpu.match_batch(&[0, 3], &mut out);
            assert_eq!(out, vec![0, 0x8000_0000]);
        }
    }
    use crate::matcher::pack2bit;

    fn packed(seqs: &[&[u8]]) -> Vec<u32> {
        seqs.iter().map(|s| pack2bit(s).unwrap() as u32).collect()
    }

    #[test]
    fn cpu_reference_finds_the_nearest_adapter() {
        let ad = packed(&[b"ACGTACGTACGTACGT", b"TTTTGGGGCCCCAAAA"]);
        let rd = packed(&[
            b"ACGTACGTACGTACGT", // exact, adapter 0
            b"TTTTGGGGCCCCAAAC", // one error, adapter 1
            b"ACGTACGTACGTACAA", // two errors from 0
        ]);
        let mut out = Vec::new();
        match_batch_cpu(&rd, &ad, 1, &mut out);
        assert_eq!(out, vec![0, 1, NO_MATCH]);
        // With two errors allowed the third read resolves to adapter 0.
        match_batch_cpu(&rd, &ad, 2, &mut out);
        assert_eq!(out, vec![0, 1, 0]);
    }

    /// Where brute-force matching starts paying for the PCIe round trip.
    ///
    /// Run with:
    ///   cargo test --release --features gpu -- --ignored --nocapture crossover
    #[test]
    #[ignore]
    fn crossover_sweep() {
        let Some(_probe) = GpuMatcher::new(&[0u32], 0) else {
            eprintln!("no GPU adapter available; skipping sweep");
            return;
        };
        let mut seed: u64 = 0x0BAD_C0DE_1234_5678;
        let mut rnd = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let n_reads = 1_000_000usize;
        let reads: Vec<u32> = (0..n_reads).map(|_| rnd() as u32).collect();

        println!("{:>10} {:>12} {:>12} {:>10}", "adapters", "cpu_ms", "gpu_ms", "speedup");
        for &n_ad in &[64usize, 384, 1536, 6144, 24576] {
            let adapters: Vec<u32> = (0..n_ad).map(|_| rnd() as u32).collect();
            let g = GpuMatcher::new(&adapters, 2).expect("gpu");

            let mut cpu_out = Vec::new();
            let t0 = std::time::Instant::now();
            match_batch_cpu(&reads, &adapters, 2, &mut cpu_out);
            let cpu_ms = t0.elapsed().as_secs_f64() * 1000.0;

            let mut gpu_out = Vec::new();
            g.match_batch(&reads, &mut gpu_out); // warm up
            let t1 = std::time::Instant::now();
            g.match_batch(&reads, &mut gpu_out);
            let gpu_ms = t1.elapsed().as_secs_f64() * 1000.0;

            assert_eq!(cpu_out, gpu_out, "mismatch at {} adapters", n_ad);
            println!(
                "{:>10} {:>12.1} {:>12.1} {:>9.2}x",
                n_ad,
                cpu_ms,
                gpu_ms,
                cpu_ms / gpu_ms
            );
        }
    }

    /// Runs only where a GPU is actually present; skips cleanly otherwise so the
    /// suite stays green on headless machines.
    #[test]
    fn gpu_agrees_with_the_cpu_reference() {
        let mut seed: u64 = 0xA5A5_1234_DEAD_0001;
        let mut rnd = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let bases = b"ACGT";
        let mk = |n: usize, rnd: &mut dyn FnMut() -> u64| -> Vec<u32> {
            (0..n)
                .map(|_| {
                    let s: Vec<u8> = (0..16).map(|_| bases[(rnd() % 4) as usize]).collect();
                    pack2bit(&s).unwrap() as u32
                })
                .collect()
        };
        let adapters = mk(64, &mut rnd);
        let reads = mk(5000, &mut rnd);

        for max_err in [0u32, 1, 2, 4] {
            let mut want = Vec::new();
            match_batch_cpu(&reads, &adapters, max_err, &mut want);

            match GpuMatcher::new(&adapters, max_err) {
                Some(g) => {
                    let mut got = Vec::new();
                    g.match_batch(&reads, &mut got);
                    assert_eq!(got.len(), want.len(), "backend {}", g.info());
                    assert_eq!(got, want, "backend {} max_err {}", g.info(), max_err);
                }
                None => {
                    eprintln!("no GPU adapter available; skipping GPU comparison");
                    return;
                }
            }
        }
    }
}
