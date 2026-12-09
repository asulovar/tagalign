use std::fs;
use std::path::PathBuf;
use std::process::Command;

fn bin_path() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_tagalign"))
}

fn manifest_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

#[test]
fn test_cli_help_version_and_missing_args_no_panic() {
    let bin = bin_path();

    let v = Command::new(&bin).arg("--version").output().unwrap();
    assert!(v.status.success());
    let v_out = String::from_utf8_lossy(&v.stdout);
    assert!(v_out.contains("tagalign "), "unexpected --version: {}", v_out);

    let h = Command::new(&bin).arg("--help").output().unwrap();
    assert!(h.status.success());

    // Missing required flags must exit cleanly with code 2, NOT panic!
    let bad = Command::new(&bin).arg("align").arg("--index").output().unwrap();
    assert!(!bad.status.success());
    let stderr = String::from_utf8_lossy(&bad.stderr);
    assert!(
        !stderr.contains("panicked"),
        "CLI panicked instead of clean error: {}",
        stderr
    );
}

#[test]
fn test_e2e_gzip_fastq_unmapped_flag4_and_corrupt_tidx() {
    let bin = bin_path();
    let root = manifest_dir();
    let gfa = root.join("testdata/mini_pangenome.gfa");
    let reads_gz = root.join("testdata/mini_reads.fastq.gz");
    assert!(gfa.exists(), "missing bundled testdata/mini_pangenome.gfa");
    assert!(reads_gz.exists(), "missing bundled testdata/mini_reads.fastq.gz");

    let tmp_dir = std::env::temp_dir().join(format!("tagalign_e2e_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp_dir);
    let idx = tmp_dir.join("mini.tidx");
    let idx_nocanon = tmp_dir.join("mini_nocanon.tidx");

    // 1. Build canonicalized TAGIDX05 index
    let st = Command::new(&bin)
        .args(["index", "--gfa"])
        .arg(&gfa)
        .args(["--out"])
        .arg(&idx)
        .args(["--ref-prefix", "REF"])
        .output()
        .unwrap();
    assert!(
        st.status.success(),
        "index failed: {}",
        String::from_utf8_lossy(&st.stderr)
    );

    // 2. Also verify --no-canonicalize flag works
    let st_nc = Command::new(&bin)
        .args(["index", "--gfa"])
        .arg(&gfa)
        .args(["--out"])
        .arg(&idx_nocanon)
        .args(["--ref-prefix", "REF", "--no-canonicalize"])
        .output()
        .unwrap();
    assert!(
        st_nc.status.success(),
        "index --no-canonicalize failed: {}",
        String::from_utf8_lossy(&st_nc.stderr)
    );

    // 3. Align gzipped FASTQ (12 real-haplotype reads + 1 random unmapped read = 13 total)
    let aln = Command::new(&bin)
        .args(["align", "--index"])
        .arg(&idx)
        .args(["--reads"])
        .arg(&reads_gz)
        .args(["--format", "sam", "-t", "2"])
        .output()
        .unwrap();
    assert!(
        aln.status.success(),
        "align failed: {}",
        String::from_utf8_lossy(&aln.stderr)
    );

    let sam = String::from_utf8(aln.stdout).unwrap();
    let mut mapped = 0usize;
    let mut unmapped = 0usize;
    for line in sam.lines() {
        if line.starts_with('@') || line.is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        let flag: u16 = cols[1].parse().unwrap();
        if (flag & 4) != 0 {
            unmapped += 1;
            assert_eq!(cols[0], "unmapped_random_read");
        } else {
            mapped += 1;
            assert!(cols.iter().any(|c| c.starts_with("NM:i:")));
            assert!(cols.iter().any(|c| c.starts_with("ph:Z:")));
        }
    }
    assert_eq!(mapped, 12, "expected 12 mapped reads, got {}", mapped);
    assert_eq!(
        unmapped, 1,
        "expected 1 unmapped flag-4 record, got {}",
        unmapped
    );

    // 4. Verify ablation flags (--single-piece-gap, --no-polish) run cleanly
    let aln_ab = Command::new(&bin)
        .args(["align", "--index"])
        .arg(&idx)
        .args(["--reads"])
        .arg(&reads_gz)
        .args(["--format", "sam", "--single-piece-gap", "--no-polish", "-t", "1"])
        .output()
        .unwrap();
    assert!(aln_ab.status.success());

    // 5. Verify corrupted .tidx fails cleanly via checksum check (zero panic!)
    let mut bytes = fs::read(&idx).unwrap();
    let n = bytes.len();
    bytes[n - 1] ^= 0xFF; // flip last byte of checksum trailer
    let corrupt_idx = tmp_dir.join("corrupt.tidx");
    fs::write(&corrupt_idx, &bytes).unwrap();
    let bad_load = Command::new(&bin)
        .args(["align", "--index"])
        .arg(&corrupt_idx)
        .args(["--reads"])
        .arg(&reads_gz)
        .output()
        .unwrap();
    assert!(!bad_load.status.success());
    let bad_err = String::from_utf8_lossy(&bad_load.stderr);
    assert!(
        bad_err.contains("checksum") || bad_err.contains("Corrupted"),
        "expected clean corruption error, got: {}",
        bad_err
    );
    assert!(!bad_err.contains("panicked"));

    // 6. Verify build-wgs & align-wgs end-to-end on the mini shard
    let manifest = tmp_dir.join("chroms.tsv");
    fs::write(&manifest, format!("chrMini\t{}\n", idx.display())).unwrap();
    let wgs_out = tmp_dir.join("mini.wgs");
    let bw = Command::new(&bin)
        .args(["build-wgs", "--manifest"])
        .arg(&manifest)
        .args(["--out"])
        .arg(&wgs_out)
        .args(["--window", "31"])
        .output()
        .unwrap();
    assert!(
        bw.status.success(),
        "build-wgs failed: {}",
        String::from_utf8_lossy(&bw.stderr)
    );
    let aw = Command::new(&bin)
        .args(["align-wgs", "--wgs"])
        .arg(&wgs_out)
        .args(["--reads"])
        .arg(&reads_gz)
        .args(["--format", "sam", "-t", "2"])
        .output()
        .unwrap();
    assert!(
        aw.status.success(),
        "align-wgs failed: {}",
        String::from_utf8_lossy(&aw.stderr)
    );
    let wgs_sam = String::from_utf8(aw.stdout).unwrap();
    let wgs_records = wgs_sam.lines().filter(|l| !l.starts_with('@') && !l.is_empty()).count();
    assert_eq!(wgs_records, 13, "align-wgs must emit all 13 reads (12 mapped + 1 flag-4)");

    let _ = fs::remove_dir_all(&tmp_dir);
}
