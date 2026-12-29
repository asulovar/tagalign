//! The genotyping networks on an NVIDIA GPU, through ONNX Runtime.
//!
//! ONNX Runtime is loaded while the program runs, so building TagAlign needs neither CUDA nor
//! ONNX Runtime, and one program serves machines with and without a GPU. The networks are the same
//! ONNX files, in the same 32-bit floats, as on the CPU.

use std::env;
use std::fmt::Display;
use std::io;
use std::path::{Path, PathBuf};
use std::mem::ManuallyDrop;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Mutex;

use ort::ep::{cuda::ConvAlgorithmSearch, CUDA};
use ort::logging::LogLevel;
use ort::session::Session;
use ort::value::TensorRef;

/// Names the ONNX Runtime library, or the folder that holds it.
const LIBRARY_VAR: &str = "ORT_DYLIB_PATH";
const LIBRARY_NAME: &str = "libonnxruntime.so";
/// Name of the first input dimension, sites, in the ONNX files.
const BATCH_DIMENSION: &str = "b";

/// NVIDIA libraries that ONNX Runtime needs, each after the ones it depends on.
const NVIDIA_LIBRARIES: [&str; 14] = [
    "libcudart.so",
    "libnvrtc.so",
    "libcublasLt.so",
    "libcublas.so",
    "libcurand.so",
    "libcufft.so",
    "libcudnn.so",
    "libcudnn_graph.so",
    "libcudnn_ops.so",
    "libcudnn_heuristic.so",
    "libcudnn_adv.so",
    "libcudnn_cnn.so",
    "libcudnn_engines_precompiled.so",
    "libcudnn_engines_runtime_compiled.so",
];

fn gpu_err(e: impl Display) -> io::Error {
    io::Error::other(e.to_string().trim_end().to_string())
}

/// Whether this machine has an NVIDIA driver (`/dev/dxg` is the one of Windows' Linux layer).
pub fn has_nvidia_driver() -> bool {
    Path::new("/dev/nvidiactl").exists() || Path::new("/dev/dxg").exists()
}

/// First file in `dir`, by name, that is `name` or a version of it (`name.1.2`).
fn find_library(dir: &Path, name: &str) -> Option<PathBuf> {
    let mut found: Vec<PathBuf> = dir
        .read_dir()
        .ok()?
        .filter_map(|e| Some(e.ok()?.path()))
        .filter(|p| {
            let rest = p.file_name().and_then(|f| f.to_str()).and_then(|f| f.strip_prefix(name));
            rest.is_some_and(|r| r.is_empty() || r.starts_with('.'))
        })
        .collect();
    found.sort();
    found.into_iter().next()
}

/// The ONNX Runtime library: `ORT_DYLIB_PATH`, then the folder of this program, then wherever the
/// system looks for libraries.
fn library_path() -> io::Result<PathBuf> {
    if let Some(given) = env::var_os(LIBRARY_VAR).filter(|v| !v.is_empty()) {
        let given = PathBuf::from(given);
        if !given.is_dir() {
            return Ok(given);
        }
        return find_library(&given, LIBRARY_NAME).ok_or_else(|| {
            gpu_err(format!("no {LIBRARY_NAME} in {LIBRARY_VAR}={}", given.display()))
        });
    }
    let beside = env::current_exe().ok().and_then(|p| find_library(p.parent()?, LIBRARY_NAME));
    Ok(beside.unwrap_or_else(|| LIBRARY_NAME.into()))
}

/// `pip install onnxruntime-gpu[cuda,cudnn]` puts the NVIDIA libraries in `nvidia/*/lib` beside the
/// `onnxruntime` folder, where the system does not look. Load them from there if they exist; what
/// is missing is reported when ONNX Runtime starts the GPU.
fn preload_nvidia_libraries(runtime: &Path) {
    let Some(packages) = runtime.ancestors().nth(3) else {
        return;
    };
    let Ok(entries) = packages.join("nvidia").read_dir() else {
        return;
    };
    let dirs: Vec<PathBuf> = entries.flatten().map(|e| e.path().join("lib")).collect();
    for name in NVIDIA_LIBRARIES {
        if let Some(lib) = dirs.iter().find_map(|d| find_library(d, name)) {
            let _ = ort::util::preload_dylib(lib);
        }
    }
}

/// Load ONNX Runtime. Must succeed before a `GpuNet` is made.
pub fn load_runtime() -> io::Result<()> {
    let path = library_path()?;
    preload_nvidia_libraries(&path);
    ort::init_from(&path).map_err(gpu_err)?.with_telemetry(false).commit();
    RUNTIME_LOADED.store(true, Ordering::Relaxed);
    Ok(())
}

/// Settings to try for speed, read from the environment. Each can change scores slightly, so none
/// is on by default: the defaults give the CPU's calls.
/// - `TAGALIGN_GPU_TF32=1`: NVIDIA's faster, less exact 32-bit arithmetic.
/// - `TAGALIGN_GPU_FLOATS=32`: 32-bit networks on the GPU instead of the 16-bit copies; calls are
///   then those of the CPU, and a HiFi genome takes 15.1 instead of 9.4 minutes on an H100.
/// - `TAGALIGN_GPU_CONV_SEARCH=exhaustive`: time every convolution method once and keep the fastest.
/// - `TAGALIGN_GPU_MODELS=DIR`: `column.onnx` and `reads.onnx` for the GPU alone, such as the
///   16-bit copies that `scripts/convert_models_fp16.py` writes.
/// - `TAGALIGN_GPU_BATCH=COLUMN,READS`: sites per batch.
/// - `TAGALIGN_GPU_TOLERANCE=X`: largest difference from the CPU that the start-up check accepts.
pub fn setting(name: &str) -> Option<String> {
    env::var(format!("TAGALIGN_GPU_{name}")).ok().filter(|v| !v.is_empty())
}

/// The network `name` (`column` or `reads`) from `TAGALIGN_GPU_MODELS`, if that is set.
pub fn other_model(name: &str) -> io::Result<Option<Vec<u8>>> {
    let Some(dir) = setting("MODELS") else {
        return Ok(None);
    };
    let path = Path::new(&dir).join(format!("{name}.onnx"));
    let onnx = std::fs::read(&path)
        .map_err(|e| gpu_err(format!("cannot read '{}': {e}", path.display())))?;
    Ok(Some(onnx))
}

/// Set once ONNX Runtime is loaded.
static RUNTIME_LOADED: AtomicBool = AtomicBool::new(false);

unsafe extern "C" {
    fn _exit(code: i32) -> !;
}

/// End the program if ONNX Runtime was loaded, without the clean-up that the loaded libraries
/// register for the end of the program. On an H100 that clean-up ended some runs with
/// "corrupted double-linked list" after the output was complete. Call it when all output is
/// written; it returns if ONNX Runtime was never loaded.
pub fn exit_if_runtime_loaded(code: i32) {
    if RUNTIME_LOADED.load(Ordering::Relaxed) {
        use std::io::Write;
        let _ = std::io::stdout().flush();
        let _ = std::io::stderr().flush();
        // SAFETY: `_exit` of the C library takes any code and does not return.
        unsafe { _exit(code) }
    }
}

/// One network on the GPU. The session is never taken down: see `exit_if_runtime_loaded`.
pub struct GpuNet {
    session: Mutex<ManuallyDrop<Session>>,
}

impl GpuNet {
    /// `on_cpu` runs ONNX Runtime without a GPU, to test this route on any machine.
    ///
    /// Every run scores `batch` sites. ONNX Runtime is told so, and then works out all array shapes
    /// once instead of in every run: 376 operations are left of 579 in the read network.
    pub fn load(onnx: &[u8], batch: usize, on_cpu: bool) -> io::Result<Self> {
        let mut builder = Session::builder()
            .map_err(gpu_err)?
            .with_log_level(LogLevel::Fatal)
            .map_err(gpu_err)?
            .with_dimension_override(BATCH_DIMENSION, batch as i64)
            .map_err(gpu_err)?;
        if !on_cpu {
            // 32-bit arithmetic throughout: TF32, the default, rounds matrix products to 10 bits.
            let search = match setting("CONV_SEARCH").as_deref() {
                Some("exhaustive") => ConvAlgorithmSearch::Exhaustive,
                _ => ConvAlgorithmSearch::Heuristic,
            };
            let cuda = CUDA::default()
                .with_tf32(setting("TF32").as_deref() == Some("1"))
                .with_conv_algorithm_search(search)
                .build()
                .error_on_failure();
            builder = builder
                .with_intra_threads(1)
                .map_err(gpu_err)?
                .with_execution_providers([cuda])
                .map_err(gpu_err)?;
        }
        let session = builder.commit_from_memory(onnx).map_err(gpu_err)?;
        Ok(Self { session: Mutex::new(ManuallyDrop::new(session)) })
    }

    /// Logits of one batch, sites first.
    pub fn run(&self, shape: &[usize], x: &[f32]) -> io::Result<Vec<f32>> {
        let input = TensorRef::from_array_view((shape, x)).map_err(gpu_err)?;
        let mut session = self.session.lock().expect("no thread panicked while scoring");
        let out = session.run(ort::inputs![input]).map_err(gpu_err)?;
        let (_, logits) = out[0].try_extract_tensor::<f32>().map_err(gpu_err)?;
        Ok(logits.to_vec())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_find_library() {
        let dir = env::temp_dir().join(format!("tagalign_find_library_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for f in ["libcudnn_ops.so.9", "libcudnn.so.9", "libonnxruntime.so.1.32.0", "notes.txt"] {
            std::fs::write(dir.join(f), "").unwrap();
        }
        assert_eq!(find_library(&dir, "libcudnn.so"), Some(dir.join("libcudnn.so.9")));
        assert_eq!(find_library(&dir, LIBRARY_NAME), Some(dir.join("libonnxruntime.so.1.32.0")));
        assert_eq!(find_library(&dir, "libcublas.so"), None);
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!(find_library(&dir, LIBRARY_NAME), None);
    }
}
