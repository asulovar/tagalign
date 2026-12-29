//! Build script: stamps the version with the source commit, and builds the optional CUDA code
//! (`cargo build --release --features cuda`).
//!
//! Default CPU builds need no CUDA toolkit.
//! When `--features cuda` is enabled, compiles `cuda/gotoh_extend.cu` with `nvcc` into a
//! static library `libtagalign_cuda.a` and links against `cudart` + `stdc++`.

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

/// Commit of this source tree: `.git_commit` in a packed copy (written by the cloud launchers),
/// otherwise what git says, with `-dirty` for uncommitted changes. `None` outside both.
fn source_commit() -> Option<String> {
    let packed = fs::read_to_string(".git_commit").ok();
    let commit = packed.or_else(|| {
        let out = Command::new("git")
            .args(["describe", "--always", "--dirty", "--abbrev=9", "--exclude=*"])
            .output()
            .ok()?;
        out.status.success().then(|| String::from_utf8_lossy(&out.stdout).into_owned())
    })?;
    let commit = commit.trim();
    (!commit.is_empty()).then(|| commit.to_string())
}

/// `TAGALIGN_VERSION` names the code in every BAM and VCF header, e.g. `3.5.0+9cae72943`.
fn emit_version() {
    for path in [".git_commit", ".git/HEAD", ".git/index", "src"] {
        if Path::new(path).exists() {
            println!("cargo:rerun-if-changed={}", path);
        }
    }
    let version = env::var("CARGO_PKG_VERSION").expect("CARGO_PKG_VERSION not set");
    let commit = source_commit().map_or(String::new(), |c| format!("+{}", c));
    println!("cargo:rustc-env=TAGALIGN_VERSION={}{}", version, commit);
}

fn main() {
    emit_version();
    println!("cargo:rerun-if-changed=cuda/gotoh_extend.cu");
    println!("cargo:rerun-if-changed=cuda/movetag_seed.cu");
    println!("cargo:rerun-if-env-changed=NVCC");
    println!("cargo:rerun-if-env-changed=TAGALIGN_CUDA_ARCH");
    println!("cargo:rerun-if-env-changed=CUDA_HOME");

    if env::var_os("CARGO_FEATURE_CUDA").is_none() {
        return;
    }

    let out_dir = PathBuf::from(env::var("OUT_DIR").expect("OUT_DIR not set"));
    let gotoh_obj = out_dir.join("gotoh_extend.o");
    let seed_obj = out_dir.join("movetag_seed.o");
    let lib_path = out_dir.join("libtagalign_cuda.a");

    let cuda_home = env::var("CUDA_HOME").unwrap_or_else(|_| "/usr/local/cuda".to_string());
    let nvcc = env::var("NVCC").unwrap_or_else(|_| {
        let candidate = format!("{}/bin/nvcc", cuda_home);
        if PathBuf::from(&candidate).exists() {
            candidate
        } else {
            "nvcc".to_string()
        }
    });
    // Default targets NVIDIA L4 (sm_89) and H100 (sm_90) via fatbin gencode + PTX fallback
    let arch_env = env::var("TAGALIGN_CUDA_ARCH").unwrap_or_else(|_| "sm_89,sm_90".to_string());
    let mut arch_flags: Vec<String> = Vec::new();
    let mut last_num = String::new();
    for arch in arch_env.split(',').map(str::trim).filter(|s| !s.is_empty()) {
        let num = arch.trim_start_matches("sm_");
        arch_flags.push(format!("-gencode=arch=compute_{},code=sm_{}", num, num));
        last_num = num.to_string();
    }
    if !last_num.is_empty() {
        arch_flags.push(format!("-gencode=arch=compute_{},code=compute_{}", last_num, last_num));
    }

    for (src, obj) in [
        ("cuda/gotoh_extend.cu", &gotoh_obj),
        ("cuda/movetag_seed.cu", &seed_obj),
    ] {
        let mut cmd = Command::new(&nvcc);
        cmd.args([
            "-O3",
            "-std=c++17",
            "-Xcompiler",
            "-fPIC",
            "-DTAGALIGN_CUDA_LIB",
            "-c",
            src,
            "-o",
        ])
        .arg(obj)
        .args(&arch_flags);

        let status = cmd
            .status()
            .unwrap_or_else(|e| panic!("failed to invoke nvcc ('{}'): {}", nvcc, e));
        assert!(status.success(), "nvcc failed compiling {}", src);
    }

    let ar_status = Command::new("ar")
        .args(["crus"])
        .arg(&lib_path)
        .arg(&gotoh_obj)
        .arg(&seed_obj)
        .status()
        .expect("failed to invoke ar");
    assert!(ar_status.success(), "ar failed archiving libtagalign_cuda.a");

    println!("cargo:rustc-link-search=native={}", out_dir.display());
    println!("cargo:rustc-link-search=native={}/lib64", cuda_home);
    println!("cargo:rustc-link-lib=static=tagalign_cuda");
    println!("cargo:rustc-link-lib=cudart");
    println!("cargo:rustc-link-lib=stdc++");
}
