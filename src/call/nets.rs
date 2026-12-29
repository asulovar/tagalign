//! The two networks that genotype SNPs and small indels, run on the CPU with `tract` or on an
//! NVIDIA GPU with ONNX Runtime (`gpu_nets`).
//!
//! The trained weights are part of the program (`models/*.onnx`), written by
//! `scripts/export_models.py` from the PyTorch checkpoints. `--models DIR` loads others, as
//! `scripts/train_models.py` writes them.

use std::io::{self, Cursor};
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::Arc;
use std::time::Instant;

use rayon::prelude::*;
use tract_onnx::prelude::*;
use tract_onnx::tract_core::internal::bail;

use super::gpu_nets::{self, GpuNet};
use super::pileup::{PILEUP_CH, PILEUP_N_CLASSES, PILEUP_SCALE, PILEUP_WIN};
use super::pileup2d::{PILEUP2D_CH, PILEUP2D_MAX_READS, PILEUP2D_SCALE, PILEUP2D_WIN};
use crate::seed::Preset;

/// Probabilities of the ten genotype classes, in the order of the training labels.
pub type Probs = [f32; PILEUP_N_CLASSES];

/// Sites per GPU batch. Every batch is filled up to this size, so the GPU meets one shape only.
const GPU_COLUMN_BATCH: usize = 1024;
const GPU_READS_BATCH: usize = 256;
/// Largest difference between GPU and CPU probabilities that the start-up check accepts.
const GPU_CHECK_TOLERANCE: f32 = 1e-3;
/// The same for the 16-bit copies of the networks. On an H100 they differed by up to 1.1e-3.
const GPU_HALF_CHECK_TOLERANCE: f32 = 1e-2;

const GPU_HELP: &str = "A GPU needs ONNX Runtime 1.17 or newer with CUDA: \
    pip install 'onnxruntime-gpu[cuda,cudnn]', then set ORT_DYLIB_PATH to the folder \
    onnxruntime/capi of that installation.";

/// Where the networks run (`--device`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Device {
    /// The GPU if there is one that works, the CPU otherwise.
    Auto,
    Cpu,
    Gpu,
    /// The GPU route without a GPU, to test it on any machine that has ONNX Runtime.
    OnnxRuntimeCpu,
}

impl Device {
    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "auto" => Some(Self::Auto),
            "cpu" => Some(Self::Cpu),
            "gpu" => Some(Self::Gpu),
            "onnxruntime-cpu" => Some(Self::OnnxRuntimeCpu),
            _ => None,
        }
    }
}

struct Net {
    plan: Arc<TypedRunnableModel>,
    /// Input shape, sites first. Every run scores this many sites.
    shape: Vec<usize>,
    scale: f32,
    gpu: Option<GpuNet>,
    gpu_batch: usize,
    /// Time spent scoring, in milliseconds, and sites scored.
    spent_ms: AtomicU64,
    sites: AtomicU64,
}

/// Both networks for one read type.
pub struct Nets {
    column: Net,
    reads: Net,
    /// Names of the models, for the VCF header.
    pub names: [String; 2],
    /// Weight of the read network where both score a site, tuned per read type on chr20 of HG002.
    pub reads_weight: f32,
    /// Continue on the CPU if the GPU fails.
    may_use_cpu: bool,
    gpu_failed: AtomicBool,
}

fn net_err(e: TractError) -> io::Error {
    io::Error::other(format!("genotyping network failed: {e:#}"))
}

/// Network input for `sites`, filled up with zeros to `shape`.
fn input<T: Copy + Into<f32> + Sync>(sites: &[&[T]], shape: &[usize], scale: f32) -> Vec<f32> {
    let mut x = vec![0f32; shape.iter().product()];
    let per_site = x.len() / shape[0];
    for (row, site) in x.chunks_exact_mut(per_site).zip(sites) {
        for (v, &s) in row.iter_mut().zip(*site) {
            *v = s.into() / scale;
        }
    }
    x
}

fn probabilities(logits: &[f32], sites: usize) -> Vec<Probs> {
    logits.chunks_exact(PILEUP_N_CLASSES).take(sites).map(softmax).collect()
}

impl Net {
    fn load(onnx: &[u8], shape: Vec<usize>, scale: f32, gpu_batch: usize) -> TractResult<Self> {
        let plan = tract_onnx::onnx()
            .model_for_read(&mut Cursor::new(onnx))?
            .with_input_fact(0, f32::fact(&shape).into())?
            .into_optimized()?;
        let want = [shape[0], PILEUP_N_CLASSES];
        let got = plan.output_fact(0)?.shape.as_concrete().map(<[usize]>::to_vec);
        if got.as_deref() != Some(&want) {
            bail!("expected scores for {PILEUP_N_CLASSES} genotype classes, got shape {got:?}");
        }
        let plan = plan.into_runnable()?;
        Ok(Self {
            plan,
            shape,
            scale,
            gpu: None,
            gpu_batch,
            spent_ms: AtomicU64::new(0),
            sites: AtomicU64::new(0),
        })
    }

    /// Score one batch; `sites` holds at most `shape[0]` tensors.
    fn score_batch<T: Copy + Into<f32> + Sync>(&self, sites: &[&[T]]) -> TractResult<Vec<Probs>> {
        let x = input(sites, &self.shape, self.scale);
        let out = self.plan.run(tvec!(Tensor::from_shape(&self.shape, &x)?.into()))?;
        let logits = out[0].to_plain_array_view::<f32>()?;
        let logits: Vec<f32> = logits.iter().copied().collect();
        Ok(probabilities(&logits, sites.len()))
    }

    fn score_cpu<T: Copy + Into<f32> + Sync>(&self, sites: &[&[T]]) -> io::Result<Vec<Probs>> {
        let batches: Vec<Vec<Probs>> = sites
            .par_chunks(self.shape[0])
            .map(|b| self.score_batch(b).map_err(net_err))
            .collect::<io::Result<_>>()?;
        Ok(batches.concat())
    }

    fn score_gpu<T: Copy + Into<f32> + Sync>(
        &self,
        gpu: &GpuNet,
        sites: &[&[T]],
    ) -> io::Result<Vec<Probs>> {
        let mut shape = self.shape.clone();
        shape[0] = self.gpu_batch;
        let mut probs = Vec::with_capacity(sites.len());
        for batch in sites.chunks(self.gpu_batch) {
            let logits = gpu.run(&shape, &input(batch, &shape, self.scale))?;
            if logits.len() != self.gpu_batch * PILEUP_N_CLASSES
                || logits.iter().any(|v| !v.is_finite())
            {
                return Err(io::Error::other("the GPU returned scores that are not numbers"));
            }
            probs.extend(probabilities(&logits, batch.len()));
        }
        Ok(probs)
    }

    /// Move the network to the GPU, and make sure that it gives the scores it gives on the CPU.
    /// `half` says that `onnx` is a 16-bit copy, which may differ more from the CPU.
    fn start_gpu<T>(&mut self, onnx: &[u8], half: bool, on_cpu: bool) -> io::Result<()>
    where
        T: Copy + Into<f32> + Sync + From<i8>,
    {
        if on_cpu {
            self.gpu_batch = self.shape[0];
        }
        let per_site: usize = self.shape[1..].iter().product();
        let ramp: Vec<T> = (0..per_site).map(|i| T::from((i % 101) as i8)).collect();
        let empty = vec![T::from(0); per_site];
        let sites = [ramp.as_slice(), empty.as_slice()];
        let name = if self.shape.len() == 3 { "column" } else { "reads" };
        let other = gpu_nets::other_model(name)?;
        if let Some(batch) = gpu_nets::setting("BATCH") {
            let part = batch.split(',').nth(self.shape.len() - 3).and_then(|b| b.parse().ok());
            self.gpu_batch = part.filter(|&b| b > 0).ok_or_else(|| {
                io::Error::other(format!("TAGALIGN_GPU_BATCH={batch}: expected two numbers"))
            })?;
        }
        let gpu = GpuNet::load(other.as_deref().unwrap_or(onnx), self.gpu_batch, on_cpu)?;
        let tolerance = gpu_nets::setting("TOLERANCE")
            .and_then(|t| t.parse().ok())
            .unwrap_or(if half { GPU_HALF_CHECK_TOLERANCE } else { GPU_CHECK_TOLERANCE });
        let (on_gpu, on_cpu) = (self.score_gpu(&gpu, &sites)?, self.score_cpu(&sites)?);
        let largest = on_gpu
            .iter()
            .flatten()
            .zip(on_cpu.iter().flatten())
            .fold(0f32, |m, (a, b)| m.max((a - b).abs()));
        if largest > tolerance {
            return Err(io::Error::other(format!(
                "its scores differ from the CPU by {largest}, more than {tolerance}"
            )));
        }
        eprintln!("[tagalign call] {name} network: scores differ from the CPU by {largest:.1e}");
        self.gpu = Some(gpu);
        Ok(())
    }
}

fn softmax(logits: &[f32]) -> Probs {
    let max = logits.iter().copied().fold(f32::MIN, f32::max);
    let mut p: Probs = std::array::from_fn(|i| (logits[i] - max).exp());
    let sum: f32 = p.iter().sum();
    p.iter_mut().for_each(|v| *v /= sum);
    p
}

fn column_shape() -> Vec<usize> {
    vec![16, PILEUP_WIN, PILEUP_CH]
}

fn reads_shape() -> Vec<usize> {
    vec![4, PILEUP2D_MAX_READS, PILEUP2D_WIN, PILEUP2D_CH]
}

impl Nets {
    /// The networks in `dir` (`column.onnx`, `reads.onnx` and `reads_weight.txt`).
    pub fn load_dir(dir: &Path, device: Device) -> io::Result<Self> {
        let fail = |path: &Path, e: String| {
            io::Error::new(io::ErrorKind::InvalidInput, format!("cannot use model file '{}': {e}", path.display()))
        };
        let net = |name: &str, shape: Vec<usize>, scale: f32, gpu_batch: usize| {
            let path = dir.join(name);
            let onnx = std::fs::read(&path).map_err(|e| fail(&path, e.to_string()))?;
            let net = Net::load(&onnx, shape, scale, gpu_batch)
                .map_err(|e| fail(&path, format!("{e:#}")))?;
            Ok::<_, io::Error>((net, onnx, path.display().to_string()))
        };
        let (column, column_onnx, column_name) =
            net("column.onnx", column_shape(), PILEUP_SCALE, GPU_COLUMN_BATCH)?;
        let (reads, reads_onnx, reads_name) =
            net("reads.onnx", reads_shape(), PILEUP2D_SCALE, GPU_READS_BATCH)?;
        let path = dir.join("reads_weight.txt");
        let text = std::fs::read_to_string(&path).map_err(|e| fail(&path, e.to_string()))?;
        let reads_weight = text
            .trim()
            .parse()
            .ok()
            .filter(|w| (0.0..=1.0).contains(w))
            .ok_or_else(|| fail(&path, "expected a number from 0 to 1".to_string()))?;
        let names = [column_name, reads_name];
        Self::on_device(column, reads, names, reads_weight, device, [&column_onnx, &reads_onnx], None)
    }

    /// The networks built into the program.
    pub fn load(preset: Preset, device: Device) -> io::Result<Self> {
        type Files = [&'static [u8]; 2];
        let (names, [column_onnx, reads_onnx], half, reads_weight): (_, Files, Files, f32) = match preset {
            Preset::Hifi => (
                ["tagpolisher1d_v32_hifi", "tagpolisher2d_v32_hifi"],
                [
                    include_bytes!("../../models/tagpolisher1d_v32_hifi.onnx"),
                    include_bytes!("../../models/tagpolisher2d_v32_hifi.onnx"),
                ],
                [
                    include_bytes!("../../models/tagpolisher1d_v32_hifi_fp16.onnx"),
                    include_bytes!("../../models/tagpolisher2d_v32_hifi_fp16.onnx"),
                ],
                0.40,
            ),
            Preset::Ont | Preset::OntDuplex => (
                ["tagpolisher1d_v32_ont", "tagpolisher2d_v32_ont"],
                [
                    include_bytes!("../../models/tagpolisher1d_v32_ont.onnx"),
                    include_bytes!("../../models/tagpolisher2d_v32_ont.onnx"),
                ],
                [
                    include_bytes!("../../models/tagpolisher1d_v32_ont_fp16.onnx"),
                    include_bytes!("../../models/tagpolisher2d_v32_ont_fp16.onnx"),
                ],
                0.55,
            ),
        };
        let column = Net::load(column_onnx, column_shape(), PILEUP_SCALE, GPU_COLUMN_BATCH)
            .map_err(net_err)?;
        let reads = Net::load(reads_onnx, reads_shape(), PILEUP2D_SCALE, GPU_READS_BATCH)
            .map_err(net_err)?;
        let names = names.map(String::from);
        let full = [column_onnx, reads_onnx];
        Self::on_device(column, reads, names, reads_weight, device, full, Some(half))
    }

    /// Move the networks to the GPU if `device` asks for it.
    ///
    /// `half` holds 16-bit copies of the two networks. A GPU runs those, as the PyTorch caller
    /// did: 9.4 instead of 15.1 minutes for a HiFi genome on an H100, and the same accuracy on
    /// chr20 of HG005. `TAGALIGN_GPU_FLOATS=32` keeps the 32-bit networks, whose calls are those of
    /// the CPU.
    fn on_device(
        column: Net,
        reads: Net,
        names: [String; 2],
        reads_weight: f32,
        device: Device,
        full: [&[u8]; 2],
        half: Option<[&[u8]; 2]>,
    ) -> io::Result<Self> {
        let mut nets = Self {
            column,
            reads,
            names,
            reads_weight,
            may_use_cpu: device == Device::Auto,
            gpu_failed: AtomicBool::new(false),
        };
        let try_gpu = match device {
            Device::Auto => gpu_nets::has_nvidia_driver(),
            Device::Cpu => false,
            Device::Gpu | Device::OnnxRuntimeCpu => true,
        };
        if try_gpu {
            let on_cpu = device == Device::OnnxRuntimeCpu;
            let wants_full = on_cpu || gpu_nets::setting("FLOATS").as_deref() == Some("32");
            let half = half.filter(|_| !wants_full);
            let mut floats = if half.is_some() { 16 } else { 32 };
            let mut started = nets.start_gpu(half.unwrap_or(full), half.is_some(), on_cpu);
            if let (Some(_), Err(e)) = (half, &started) {
                eprintln!("[tagalign call] 16-bit networks not used ({e}); trying 32-bit");
                floats = 32;
                started = nets.start_gpu(full, false, on_cpu);
            }
            match started {
                Ok(()) => eprintln!(
                    "[tagalign call] SNP and indel networks run on the {}",
                    if on_cpu {
                        "CPU through ONNX Runtime".to_string()
                    } else {
                        format!("GPU with {floats}-bit floats")
                    }
                ),
                Err(e) if nets.may_use_cpu => eprintln!(
                    "[tagalign call] cannot use the GPU, so the SNP and indel networks run on \
                     the CPU: {e}\n[tagalign call] {GPU_HELP}"
                ),
                Err(e) => {
                    let driver = if on_cpu || gpu_nets::has_nvidia_driver() {
                        ""
                    } else {
                        "this machine has no NVIDIA driver; "
                    };
                    return Err(io::Error::other(format!(
                        "cannot run the SNP and indel networks on a GPU: {driver}{e}\n{GPU_HELP}"
                    )));
                }
            }
        }
        Ok(nets)
    }

    fn start_gpu(&mut self, [column, reads]: [&[u8]; 2], half: bool, on_cpu: bool) -> io::Result<()> {
        gpu_nets::load_runtime()?;
        let started = self
            .column
            .start_gpu::<i16>(column, half, on_cpu)
            .and_then(|()| self.reads.start_gpu::<i8>(reads, half, on_cpu));
        if started.is_err() {
            (self.column.gpu, self.reads.gpu) = (None, None);
        }
        started
    }

    fn score<T>(&self, net: &Net, sites: &[&[T]]) -> io::Result<Vec<Probs>>
    where
        T: Copy + Into<f32> + Sync,
    {
        let start = Instant::now();
        let scored = self.score_on_device(net, sites);
        net.spent_ms.fetch_add(start.elapsed().as_millis() as u64, Ordering::Relaxed);
        net.sites.fetch_add(sites.len() as u64, Ordering::Relaxed);
        scored
    }

    fn score_on_device<T>(&self, net: &Net, sites: &[&[T]]) -> io::Result<Vec<Probs>>
    where
        T: Copy + Into<f32> + Sync,
    {
        if let Some(gpu) = net.gpu.as_ref().filter(|_| !self.gpu_failed.load(Ordering::Relaxed)) {
            match net.score_gpu(gpu, sites) {
                Err(e) if self.may_use_cpu => {
                    eprintln!("[tagalign call] the GPU failed, continuing on the CPU: {e}");
                    self.gpu_failed.store(true, Ordering::Relaxed);
                }
                scored => return scored,
            }
        }
        net.score_cpu(sites)
    }

    /// Whether the networks run through ONNX Runtime.
    pub fn on_gpu(&self) -> bool {
        self.column.gpu.is_some() && !self.gpu_failed.load(Ordering::Relaxed)
    }

    /// The network that sees counts per reference column (`tagalign pileup` tensors).
    pub fn score_columns(&self, sites: &[&[i16]]) -> io::Result<Vec<Probs>> {
        self.score(&self.column, sites)
    }

    /// The network that sees the reads one by one (`tagalign pileup2d` tensors).
    pub fn score_reads(&self, sites: &[&[i8]]) -> io::Result<Vec<Probs>> {
        self.score(&self.reads, sites)
    }

    /// Weighted mean of both networks' log probabilities.
    pub fn fuse(&self, column: &Probs, reads: &Probs) -> Probs {
        let w = self.reads_weight;
        let floor = |p: f32| p.clamp(1e-6, 1.0).ln();
        let logs: Probs =
            std::array::from_fn(|i| (1.0 - w) * floor(column[i]) + w * floor(reads[i]));
        softmax(&logs)
    }
}

impl Drop for Nets {
    /// One line on where the time went.
    fn drop(&mut self) {
        let part = |net: &Net| {
            let (ms, sites) = (net.spent_ms.load(Ordering::Relaxed), net.sites.load(Ordering::Relaxed));
            format!("{sites} sites in {:.1}s", ms as f64 / 1000.0)
        };
        if self.column.sites.load(Ordering::Relaxed) > 0 {
            eprintln!(
                "[tagalign call] networks: columns {}, reads {}",
                part(&self.column),
                part(&self.reads)
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_embedded_models_score_partial_batches() {
        for preset in [Preset::Hifi, Preset::Ont] {
            let nets = Nets::load(preset, Device::Cpu).unwrap();
            let site: Vec<i16> = (0..PILEUP_WIN * PILEUP_CH).map(|i| (i % 700) as i16).collect();
            let empty = vec![0i16; site.len()];
            let mut sites: Vec<&[i16]> = vec![&empty; 17];
            sites[16] = &site;
            let many = nets.score_columns(&sites).unwrap();
            let alone = nets.score_columns(&[&site]).unwrap();
            assert_eq!((many.len(), alone.len()), (17, 1));
            for (a, b) in many[16].iter().zip(&alone[0]) {
                assert!((a - b).abs() < 1e-5, "a site's score must not depend on its batch");
            }
            assert!((alone[0].iter().sum::<f32>() - 1.0).abs() < 1e-5);

            let stack = vec![0i8; PILEUP2D_MAX_READS * PILEUP2D_WIN * PILEUP2D_CH];
            assert_eq!(nets.score_reads(&[stack.as_slice(); 5]).unwrap().len(), 5);
        }
    }

    /// Runs where `ORT_DYLIB_PATH` names an ONNX Runtime library; no GPU needed.
    #[test]
    fn test_gpu_route_matches_cpu_and_falls_back() {
        if std::env::var_os("ORT_DYLIB_PATH").is_none() {
            eprintln!("skipped: ORT_DYLIB_PATH is not set");
            return;
        }
        let close = |a: &[Probs], b: &[Probs]| {
            a.len() == b.len()
                && a.iter().flatten().zip(b.iter().flatten()).all(|(x, y)| (x - y).abs() < 1e-4)
        };
        for preset in [Preset::Hifi, Preset::Ont] {
            let mut nets = Nets::load(preset, Device::OnnxRuntimeCpu).unwrap();
            let columns: Vec<Vec<i16>> = (0..19)
                .map(|k| (0..PILEUP_WIN * PILEUP_CH).map(|i| (i * k % 700) as i16).collect())
                .collect();
            let columns: Vec<&[i16]> = columns.iter().map(Vec::as_slice).collect();
            let stacks: Vec<Vec<i8>> = (0..5)
                .map(|k| {
                    let values = PILEUP2D_MAX_READS * PILEUP2D_WIN * PILEUP2D_CH;
                    (0..values).map(|i| (i * k % 101) as i8).collect()
                })
                .collect();
            let stacks: Vec<&[i8]> = stacks.iter().map(Vec::as_slice).collect();
            let on_cpu = nets.column.score_cpu(&columns).unwrap();
            assert!(close(&nets.score_columns(&columns).unwrap(), &on_cpu));
            let reads_on_cpu = nets.reads.score_cpu(&stacks).unwrap();
            assert!(close(&nets.score_reads(&stacks).unwrap(), &reads_on_cpu));

            // A failure while calling: this model does not take the column tensors.
            let other = include_bytes!("../../models/tagpolisher2d_v32_hifi.onnx");
            nets.column.gpu = Some(GpuNet::load(other, nets.column.gpu_batch, true).unwrap());
            assert!(nets.score_columns(&columns).is_err(), "--device gpu stops at a failure");
            nets.may_use_cpu = true;
            assert_eq!(nets.score_columns(&columns).unwrap(), on_cpu);
            assert!(nets.gpu_failed.load(Ordering::Relaxed));
        }
    }

    #[test]
    fn test_load_dir_checks_files() {
        let dir = std::env::temp_dir().join(format!("tagalign_nets_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let error = || Nets::load_dir(&dir, Device::Cpu).err().unwrap().to_string();
        assert!(error().contains("column.onnx"));
        let released = |k: &str| format!("{}/models/tagpolisher{k}_v32_ont.onnx", env!("CARGO_MANIFEST_DIR"));
        std::fs::copy(released("1d"), dir.join("column.onnx")).unwrap();
        // A column network in place of the read network has the wrong input shape.
        std::fs::copy(released("1d"), dir.join("reads.onnx")).unwrap();
        assert!(error().contains("reads.onnx"));
        std::fs::copy(released("2d"), dir.join("reads.onnx")).unwrap();
        std::fs::write(dir.join("reads_weight.txt"), "1.5").unwrap();
        assert!(error().contains("from 0 to 1"));
        std::fs::write(dir.join("reads_weight.txt"), "0.55\n").unwrap();
        assert_eq!(Nets::load_dir(&dir, Device::Cpu).unwrap().reads_weight, 0.55);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn test_fuse_weights_log_probabilities() {
        let mut nets = Nets::load(Preset::Hifi, Device::Cpu).unwrap();
        let mut a = [0.0; PILEUP_N_CLASSES];
        let mut b = a;
        (a[0], a[1], b[0], b[1]) = (0.8, 0.2, 0.2, 0.8);
        assert!(nets.fuse(&a, &b)[0] > 0.5, "the column network weighs more on HiFi");
        nets.reads_weight = 0.5;
        assert!((nets.fuse(&a, &b)[0] - 0.5).abs() < 1e-4);
    }
}
