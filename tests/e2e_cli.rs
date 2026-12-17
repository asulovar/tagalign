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
    let h_out = String::from_utf8_lossy(&h.stdout);
    assert!(h_out.contains("Commands:"), "--help must print to stdout: {}", h_out);

    // Every subcommand has its own help that documents its own flags.
    for (cmd, flag) in [
        ("index", "--tag-rate"),
        ("align", "--copy-comment"),
        ("align-wgs", "--wgs"),
        ("build-wgs", "--manifest"),
        ("upgrade", "--in"),
    ] {
        for argv in [vec![cmd, "--help"], vec!["help", cmd]] {
            let o = Command::new(&bin).args(&argv).output().unwrap();
            assert!(o.status.success(), "{:?} should exit 0", argv);
            let text = String::from_utf8_lossy(&o.stdout);
            assert!(
                text.contains(&format!("tagalign {}", cmd)) && text.contains(flag),
                "{:?} help is missing '{}': {}",
                argv,
                flag,
                text
            );
        }
    }

    // A stray flag in command position is reported as an option, not a subcommand.
    let bogus = Command::new(&bin).arg("--bogus").output().unwrap();
    assert_eq!(bogus.status.code(), Some(2));
    let bogus_err = String::from_utf8_lossy(&bogus.stderr);
    assert!(bogus_err.contains("unknown option '--bogus'"), "{}", bogus_err);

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

fn load_fasta_seq(path: &std::path::Path) -> Vec<u8> {
    let text = fs::read_to_string(path).unwrap();
    let mut seq = Vec::new();
    for line in text.lines() {
        if !line.starts_with('>') {
            seq.extend_from_slice(line.trim().as_bytes());
        }
    }
    seq
}

fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' => b'A',
            _ => b'N',
        })
        .collect()
}

#[test]
fn test_gate9_ont_preset_split_reads_md_rg_cigar_m_stdin_and_tag_rate() {
    use std::io::Write;
    use std::process::Stdio;

    let bin = bin_path();
    let root = manifest_dir();
    let gfa = root.join("testdata/mini_pangenome.gfa");
    let ref_fa = root.join("testdata/mini_ref.fa");
    let ref_seq = load_fasta_seq(&ref_fa);
    assert!(ref_seq.len() >= 18_000, "mini_ref too short: {}", ref_seq.len());

    let tmp_dir = std::env::temp_dir().join(format!("tagalign_gate9_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp_dir);
    let idx_r16 = tmp_dir.join("mini_r16.tidx");
    let idx_r32 = tmp_dir.join("mini_r32.tidx");

    // 1. Build default (--tag-rate 16) and compact (--tag-rate 32) indexes
    for (rate, outp) in [("16", &idx_r16), ("32", &idx_r32)] {
        let st = Command::new(&bin)
            .args(["index", "--gfa"])
            .arg(&gfa)
            .args(["--out"])
            .arg(outp)
            .args(["--ref-prefix", "REF", "--tag-rate", rate])
            .output()
            .unwrap();
        assert!(
            st.status.success(),
            "index --tag-rate {} failed: {}",
            rate,
            String::from_utf8_lossy(&st.stderr)
        );
    }
    let sz16 = fs::metadata(&idx_r16).unwrap().len();
    let sz32 = fs::metadata(&idx_r32).unwrap().len();
    assert!(
        sz32 < sz16,
        "expected --tag-rate 32 ({} B) to be smaller than --tag-rate 16 ({} B)",
        sz32,
        sz16
    );

    // 2. Synthesize 4 challenging test reads:
    //    (a) noisy_ont_read: 5,000 bp with ~3.5% deterministic SNPs + 1-2bp indels (ONT R10.4.1 profile)
    //    (b) inv_split_read: ref[1000..3200] (+) + revcomp(ref[10000..12200]) (-) -> inverted split read!
    //    (c) dup_split_read: ref[13500..15500] (+) + ref[1500..3500] (+) -> out-of-order tandem-dup split read!
    //    (d) del_linear_read: ref[1500..3500] (+) + ref[13500..15500] (+) -> 10 kb collinear deletion (linear 10000D)!
    let mut noisy_ont = Vec::with_capacity(5100);
    for (i, &b) in ref_seq[2000..7000].iter().enumerate() {
        if i > 100 && i < 4900 {
            if i % 97 == 0 {
                // 1bp deletion
                continue;
            }
            if i % 113 == 0 {
                // 1bp insertion
                noisy_ont.push(b);
                noisy_ont.push(b"ACGT"[(i / 113) & 3]);
                continue;
            }
            if i % 53 == 0 {
                // SNP
                let alt = match b {
                    b'A' => b'G',
                    b'C' => b'T',
                    b'G' => b'A',
                    _ => b'C',
                };
                noisy_ont.push(alt);
                continue;
            }
        }
        noisy_ont.push(b);
    }

    let mut inv_split = Vec::with_capacity(4400);
    inv_split.extend_from_slice(&ref_seq[1000..3200]);
    inv_split.extend_from_slice(&revcomp(&ref_seq[10000..12200]));

    let mut dup_split = Vec::with_capacity(4000);
    dup_split.extend_from_slice(&ref_seq[13500..15500]);
    dup_split.extend_from_slice(&ref_seq[1500..3500]);

    let mut del_linear = Vec::with_capacity(4000);
    del_linear.extend_from_slice(&ref_seq[1500..3500]);
    del_linear.extend_from_slice(&ref_seq[13500..15500]);

    let mut fq_buf = String::new();
    for (name, seq) in [
        ("noisy_ont_read", &noisy_ont),
        ("inv_split_read", &inv_split),
        ("dup_split_read", &dup_split),
        ("del_linear_read", &del_linear),
    ] {
        let s = std::str::from_utf8(seq).unwrap();
        let q: String = std::iter::repeat('I').take(seq.len()).collect();
        fq_buf.push_str(&format!("@{}\n{}\n+\n{}\n", name, s, q));
    }

    // 3. Stream reads via STDIN (`--reads -`) with `-x ont --MD -R '@RG\tID:ont1\tSM:HG002\tPL:ONT'`
    let mut child = Command::new(&bin)
        .args([
            "align",
            "--index",
            idx_r32.to_str().unwrap(),
            "--reads",
            "-",
            "-x",
            "ont",
            "--format",
            "sam",
            "--MD",
            "-R",
            "@RG\\tID:ont1\\tSM:HG002\\tPL:ONT",
            "-t",
            "2",
        ])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.as_mut().unwrap().write_all(fq_buf.as_bytes()).unwrap();
    let out = child.wait_with_output().unwrap();
    assert!(
        out.status.success(),
        "align -x ont stdin failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let sam = String::from_utf8(out.stdout).unwrap();

    // Verify @RG header
    assert!(
        sam.lines().any(|l| l == "@RG\tID:ont1\tSM:HG002\tPL:ONT"),
        "missing @RG header in SAM:\n{}",
        sam.lines().take(10).collect::<Vec<_>>().join("\n")
    );

    let mut noisy_mapped = false;
    let mut inv_prim = false;
    let mut inv_supp_rev = false;
    let mut dup_prim = false;
    let mut dup_supp = false;
    let mut del_linear_ok = false;

    for line in sam.lines() {
        if line.starts_with('@') || line.is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        let qname = cols[0];
        let flag: u16 = cols[1].parse().unwrap();
        let pos: usize = cols[3].parse().unwrap();
        let mapq: u8 = cols[4].parse().unwrap();
        let cigar = cols[5];
        assert!(cols.iter().any(|c| *c == "RG:Z:ont1"), "missing RG:Z:ont1 on {}", line);
        assert!(cols.iter().any(|c| c.starts_with("MD:Z:")), "missing MD:Z: on {}", line);
        assert!(cols.iter().any(|c| c.starts_with("AS:i:")), "missing AS:i: on {}", line);

        match qname {
            "noisy_ont_read" => {
                if (flag & 2048) == 0 && (flag & 4) == 0 {
                    noisy_mapped = true;
                    assert!(
                        pos >= 1950 && pos <= 2060,
                        "noisy_ont_read placed at wrong pos {}",
                        pos
                    );
                    assert!(mapq >= 30, "noisy_ont_read low mapq {}", mapq);
                }
            }
            "inv_split_read" => {
                assert!(cols.iter().any(|c| c.starts_with("SA:Z:")), "inv_split_read missing SA:Z: on {}", line);
                if (flag & 2048) == 0 {
                    inv_prim = true;
                } else {
                    inv_supp_rev = true;
                }
            }
            "dup_split_read" => {
                assert!(cols.iter().any(|c| c.starts_with("SA:Z:")), "dup_split_read missing SA:Z: on {}", line);
                if (flag & 2048) == 0 {
                    dup_prim = true;
                } else {
                    dup_supp = true;
                }
            }
            "del_linear_read" => {
                if (flag & 2048) == 0 && (cigar.contains("10000D") || cols.iter().any(|c| c.starts_with("SA:Z:"))) {
                    del_linear_ok = true;
                }
            }
            _ => {}
        }
    }
    assert!(noisy_mapped, "noisy ONT read failed to map");
    assert!(inv_prim && inv_supp_rev, "inverted split read failed to emit primary+supplementary (prim={}, supp={})", inv_prim, inv_supp_rev);
    assert!(dup_prim && dup_supp, "tandem-dup split read failed to emit primary+supplementary (prim={}, supp={})", dup_prim, dup_supp);
    assert!(del_linear_ok, "10kb deletion read failed to emit 10000D or split alignment");

    // 4. Verify `--cigar-m` & `--no-supplementary`
    let fq_path = tmp_dir.join("gate9.fq");
    fs::write(&fq_path, &fq_buf).unwrap();
    let cm = Command::new(&bin)
        .args([
            "align",
            "--index",
            idx_r16.to_str().unwrap(),
            "--reads",
            fq_path.to_str().unwrap(),
            "-x",
            "ont-duplex",
            "--format",
            "sam",
            "--cigar-m",
            "--no-supplementary",
            "-t",
            "2",
        ])
        .output()
        .unwrap();
    assert!(cm.status.success());
    let cm_sam = String::from_utf8(cm.stdout).unwrap();
    for line in cm_sam.lines() {
        if line.starts_with('@') || line.is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        let flag: u16 = cols[1].parse().unwrap();
        assert_eq!(flag & 2048, 0, "--no-supplementary still emitted flag 2048");
        assert!(!cols.iter().any(|c| c.starts_with("SA:Z:")));
        let cigar = cols[5];
        assert!(cigar.contains('M'), "--cigar-m missing M op: {}", cigar);
        assert!(!cigar.contains('=') && !cigar.contains('X'), "--cigar-m still emitted =/X: {}", cigar);
    }

    // 5. Verify `-y` / `--copy-comment` preserves PacBio/ONT `MM:Z:` & `ML:B:` base-modification tags
    //    on mapped AND unmapped reads while filtering out non-SAM comment text.
    let mod_fq = tmp_dir.join("mod_tags.fq");
    let mapped_seq = std::str::from_utf8(&ref_seq[2000..4500]).unwrap();
    let mapped_q: String = std::iter::repeat('I').take(mapped_seq.len()).collect();
    let unmapped_seq = "A".repeat(200);
    let unmapped_q = "I".repeat(200);
    let mod_fq_text = format!(
        "@mod_mapped\tMM:Z:C+m?,0,2;\tML:B:C,250,12\tnot_a_sam_tag\n{}\n+\n{}\n\
         @mod_unmapped\tMM:Z:A+a.,1,0;\tML:B:C,180,220\n{}\n+\n{}\n",
        mapped_seq, mapped_q, unmapped_seq, unmapped_q
    );
    fs::write(&mod_fq, mod_fq_text).unwrap();
    let mod_out = Command::new(&bin)
        .args([
            "align",
            "--index",
            idx_r16.to_str().unwrap(),
            "--reads",
            mod_fq.to_str().unwrap(),
            "-x",
            "hifi",
            "--format",
            "sam",
            "-y",
            "-t",
            "2",
        ])
        .output()
        .unwrap();
    assert!(
        mod_out.status.success(),
        "-y alignment failed: {}",
        String::from_utf8_lossy(&mod_out.stderr)
    );
    let mod_sam = String::from_utf8(mod_out.stdout).unwrap();
    let mut saw_mapped_mod = false;
    let mut saw_unmapped_mod = false;
    for line in mod_sam.lines() {
        if line.starts_with('@') || line.is_empty() {
            continue;
        }
        assert!(
            !line.contains("not_a_sam_tag"),
            "non-SAM comment token leaked into SAM line: {}",
            line
        );
        let cols: Vec<&str> = line.split('\t').collect();
        if cols[0] == "mod_mapped" {
            assert!(cols.contains(&"MM:Z:C+m?,0,2;"), "missing MM:Z on mapped read: {}", line);
            assert!(cols.contains(&"ML:B:C,250,12"), "missing ML:B on mapped read: {}", line);
            saw_mapped_mod = true;
        } else if cols[0] == "mod_unmapped" {
            assert!(cols.contains(&"MM:Z:A+a.,1,0;"), "missing MM:Z on unmapped read: {}", line);
            assert!(cols.contains(&"ML:B:C,180,220"), "missing ML:B on unmapped read: {}", line);
            saw_unmapped_mod = true;
        }
    }
    assert!(saw_mapped_mod && saw_unmapped_mod, "missing mod records in -y SAM output");

    let _ = fs::remove_dir_all(&tmp_dir);
}

#[test]
fn test_decoy_sink_shard_absorption_and_sq_header() {
    let bin = bin_path();
    let root = manifest_dir();
    let gfa = root.join("testdata/mini_pangenome.gfa");
    let ref_seq = load_fasta_seq(&root.join("testdata/mini_ref.fa"));

    let tmp_dir = std::env::temp_dir().join(format!("tagalign_decoy_{}", std::process::id()));
    let _ = fs::create_dir_all(&tmp_dir);

    // Build primary shard (chr1) from mini_pangenome.gfa
    let chr1_idx = tmp_dir.join("chr1.tidx");
    let st1 = Command::new(&bin)
        .args(["index", "--gfa"])
        .arg(&gfa)
        .args(["--out"])
        .arg(&chr1_idx)
        .args(["--ref-prefix", "REF"])
        .output()
        .unwrap();
    assert!(st1.status.success(), "chr1 index failed: {}", String::from_utf8_lossy(&st1.stderr));

    // Synthesize a distinct 10 kb decoy sequence (different deterministic PRNG) + 1 decoy paralog read
    let bases = [b'A', b'C', b'G', b'T'];
    let mut state: u64 = 0xDEC0_1234_5678_9ABC;
    let mut decoy_seq = Vec::with_capacity(10_000);
    for _ in 0..10_000 {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        decoy_seq.push(bases[((state >> 32) & 3) as usize]);
    }
    let decoy_str = String::from_utf8(decoy_seq.clone()).unwrap();
    let decoy_gfa = tmp_dir.join("chrUn_decoys.gfa");
    fs::write(
        &decoy_gfa,
        format!("H\tVN:Z:1.1\nS\t1\t{}\nW\tGRCh38\t0\tchrUn_decoys\t0\t10000\t>1\n", decoy_str),
    )
    .unwrap();

    let decoy_idx = tmp_dir.join("chrUn_decoys.tidx");
    let st2 = Command::new(&bin)
        .args(["index", "--gfa"])
        .arg(&decoy_gfa)
        .args(["--out"])
        .arg(&decoy_idx)
        .args(["--ref-prefix", "GRCh38"])
        .output()
        .unwrap();
    assert!(st2.status.success(), "decoy index failed: {}", String::from_utf8_lossy(&st2.stderr));

    // Build 2-shard WGS index (chr1 + chrUn_decoys)
    let manifest = tmp_dir.join("wgs.tsv");
    fs::write(
        &manifest,
        format!("chr1\t{}\nchrUn_decoys\t{}\n", chr1_idx.display(), decoy_idx.display()),
    )
    .unwrap();
    let wgs_out = tmp_dir.join("test.wgs");
    let st3 = Command::new(&bin)
        .args(["build-wgs", "--manifest"])
        .arg(&manifest)
        .args(["--out"])
        .arg(&wgs_out)
        .output()
        .unwrap();
    assert!(st3.status.success(), "build-wgs failed: {}", String::from_utf8_lossy(&st3.stderr));

    // Create 2 reads: one exact from chr1, one exact from chrUn_decoys
    let fq = tmp_dir.join("reads.fq");
    let prim_read = std::str::from_utf8(&ref_seq[2000..6000]).unwrap();
    let dec_read = std::str::from_utf8(&decoy_seq[1500..5500]).unwrap();
    let q4k = "I".repeat(4000);
    fs::write(
        &fq,
        format!("@prim_read\n{}\n+\n{}\n@decoy_read\n{}\n+\n{}\n", prim_read, q4k, dec_read, q4k),
    )
    .unwrap();

    let aw = Command::new(&bin)
        .args(["align-wgs", "--wgs"])
        .arg(&wgs_out)
        .args(["--reads"])
        .arg(&fq)
        .args(["--format", "sam", "-t", "2"])
        .output()
        .unwrap();
    assert!(aw.status.success(), "align-wgs failed: {}", String::from_utf8_lossy(&aw.stderr));
    let sam = String::from_utf8(aw.stdout).unwrap();

    assert!(sam.contains("@SQ\tSN:chr1\t"), "missing primary chr1 @SQ header");
    assert!(
        !sam.contains("@SQ\tSN:chrUn_decoys\t"),
        "decoy sink contig chrUn_decoys must NOT appear in @SQ header!"
    );

    let mut saw_prim = false;
    let mut saw_decoy = false;
    for line in sam.lines() {
        if line.starts_with('@') || line.is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols[0] == "prim_read" {
            assert_eq!(cols[1], "0", "primary read should map forward");
            assert_eq!(cols[2], "chr1", "primary read should map to chr1");
            saw_prim = true;
        } else if cols[0] == "decoy_read" {
            assert_eq!(cols[1], "4", "decoy-winning read must be emitted unmapped (FLAG 4)");
            assert_eq!(cols[2], "*", "decoy-winning read RNAME must be *");
            saw_decoy = true;
        }
    }
    assert!(saw_prim && saw_decoy, "expected both primary and decoy reads in SAM output");

    let _ = fs::remove_dir_all(&tmp_dir);
}

