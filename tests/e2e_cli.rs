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
        ("call", "--emit-nested-small"),
        ("call", "--only"),
        ("call", "--sex"),
        ("assemble", "--switch-penalty"),
        ("pileup", "--truth-vcf"),
        ("pileup2d", "--max-reads"),
        ("phase", "--father"),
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


// ---- New-user paths: input formats, index auto-detection, selftest, clean errors ----

fn run_ok(cmd: &mut Command) -> std::process::Output {
    let o = cmd.output().unwrap();
    assert!(
        o.status.success(),
        "command failed: {:?}\n{}",
        cmd,
        String::from_utf8_lossy(&o.stderr)
    );
    o
}

/// SAM records without the header, keeping columns 1-11 (through QUAL) or 1-10, sorted.
fn sam_core(stdout: &[u8], cols: usize) -> Vec<String> {
    let mut v: Vec<String> = String::from_utf8_lossy(stdout)
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| l.split('\t').take(cols).collect::<Vec<_>>().join("\t"))
        .collect();
    v.sort();
    v
}

fn gz(data: &[u8]) -> Vec<u8> {
    use std::io::Write;
    let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    e.write_all(data).unwrap();
    e.finish().unwrap()
}

/// Append one BAM alignment record. `seq`/`qual` are given as stored in the BAM.
fn push_bam_record(out: &mut Vec<u8>, name: &str, flag: u16, seq: &[u8], qual: &[u8]) {
    let mut rec = Vec::new();
    rec.extend((-1i32).to_le_bytes()); // refID
    rec.extend((-1i32).to_le_bytes()); // pos
    rec.push(name.len() as u8 + 1); // l_read_name incl. NUL
    rec.push(0); // mapq
    rec.extend(4680u16.to_le_bytes()); // bin
    rec.extend(0u16.to_le_bytes()); // n_cigar_op
    rec.extend(flag.to_le_bytes());
    rec.extend((seq.len() as u32).to_le_bytes());
    rec.extend((-1i32).to_le_bytes()); // next refID
    rec.extend((-1i32).to_le_bytes()); // next pos
    rec.extend(0i32.to_le_bytes()); // tlen
    rec.extend(name.as_bytes());
    rec.push(0);
    let code = |b: u8| b"=ACMGRSVTWYHKDBN".iter().position(|&c| c == b).unwrap() as u8;
    for pair in seq.chunks(2) {
        let hi = code(pair[0]);
        let lo = if pair.len() == 2 { code(pair[1]) } else { 0 };
        rec.push((hi << 4) | lo);
    }
    rec.extend(qual.iter().map(|q| q - 33));
    rec.extend(b"RGZgrp\0"); // one aux tag, to check trailing data is skipped
    out.extend((rec.len() as u32).to_le_bytes());
    out.extend(rec);
}

#[test]
fn test_e2e_new_user_paths() {
    use std::io::Read;
    let bin = bin_path();
    let root = manifest_dir();
    let gfa = root.join("testdata/mini_pangenome.gfa");
    let reads_gz = root.join("testdata/mini_reads.fastq.gz");
    let tmp = std::env::temp_dir().join(format!("tagalign_e2e_newuser_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp).unwrap();
    let idx = tmp.join("mini.tidx");

    // selftest passes on its own embedded data
    let st = run_ok(Command::new(&bin).arg("selftest"));
    assert!(String::from_utf8_lossy(&st.stdout).contains("PASS"));

    // A wrong --ref-prefix (here the default, GRCh38) is a clean error naming the paths.
    let bad = Command::new(&bin)
        .args(["index", "--gfa"])
        .arg(&gfa)
        .arg("--out")
        .arg(&idx)
        .output()
        .unwrap();
    assert_eq!(bad.status.code(), Some(1));
    let bad_err = String::from_utf8_lossy(&bad.stderr);
    assert!(!bad_err.contains("panicked"), "{}", bad_err);
    assert!(bad_err.contains("--ref-prefix") && bad_err.contains("REF#0"), "{}", bad_err);

    run_ok(Command::new(&bin)
        .args(["index", "--ref-prefix", "REF", "--gfa"])
        .arg(&gfa)
        .arg("--out")
        .arg(&idx));
    let align = |index: &PathBuf, reads: &PathBuf, cmd: &str, flag: &str| {
        let mut c = Command::new(&bin);
        c.args([cmd, "-x", "hifi", "-t", "2", "--format", "sam", "--MD", flag])
            .arg(index)
            .arg("--reads")
            .arg(reads);
        c
    };
    let base = run_ok(&mut align(&idx, &reads_gz, "align", "--index")).stdout;
    let base11 = sam_core(&base, 11);
    let base10 = sam_core(&base, 10);
    assert_eq!(base11.len(), 13);

    // Gzip input is decoded in-process when no gzip/bgzip/pigz is on PATH.
    let native = run_ok(align(&idx, &reads_gz, "align", "--index").env("PATH", "")).stdout;
    assert_eq!(sam_core(&native, 11), base11, "built-in gzip decoder changed the output");

    // Parse the FASTQ so the same reads can be rewritten as FASTA and BAM.
    let mut fq = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(&reads_gz).unwrap())
        .read_to_string(&mut fq)
        .unwrap();
    let lines: Vec<&str> = fq.lines().collect();
    let recs: Vec<(&str, &[u8], &[u8])> = lines
        .chunks(4)
        .map(|c| (c[0][1..].split_whitespace().next().unwrap(), c[1].as_bytes(), c[3].as_bytes()))
        .collect();
    assert_eq!(recs.len(), 13);

    // FASTA with wrapped sequence lines, plain and gzipped: same alignments, QUAL '*'.
    let mut fa = String::new();
    for (name, seq, _) in &recs {
        fa.push_str(&format!(">{}\n", name));
        for chunk in seq.chunks(60) {
            fa.push_str(std::str::from_utf8(chunk).unwrap());
            fa.push('\n');
        }
    }
    let fa_path = tmp.join("reads.fa");
    let fa_gz_path = tmp.join("reads.fa.gz");
    fs::write(&fa_path, &fa).unwrap();
    fs::write(&fa_gz_path, gz(fa.as_bytes())).unwrap();
    for p in [&fa_path, &fa_gz_path] {
        let out = run_ok(&mut align(&idx, p, "align", "--index")).stdout;
        assert_eq!(sam_core(&out, 10), base10, "FASTA input {:?} changed the output", p);
        assert!(sam_core(&out, 11).iter().all(|l| l.ends_with("\t*")));
    }

    // BAM: every other read is stored reverse-complemented (flag 16), and a supplementary
    // record (flag 2048) is added that must be ignored. Output must match FASTQ incl. QUAL.
    let mut bam = Vec::new();
    bam.extend(b"BAM\x01");
    let text = b"@HD\tVN:1.6\tSO:unsorted\n";
    bam.extend((text.len() as u32).to_le_bytes());
    bam.extend(text);
    bam.extend(1u32.to_le_bytes()); // one reference, to check the dictionary is skipped
    bam.extend(5u32.to_le_bytes());
    bam.extend(b"chr1\0");
    bam.extend(1000u32.to_le_bytes());
    for (i, (name, seq, qual)) in recs.iter().enumerate() {
        if i % 2 == 1 {
            let rq: Vec<u8> = qual.iter().rev().copied().collect();
            push_bam_record(&mut bam, name, 16, &revcomp(seq), &rq);
        } else {
            push_bam_record(&mut bam, name, 4, seq, qual);
        }
        if i == 0 {
            push_bam_record(&mut bam, name, 2048, &seq[..50], &qual[..50]);
        }
    }
    let bam_path = tmp.join("reads.bam");
    fs::write(&bam_path, gz(&bam)).unwrap();
    let out = run_ok(&mut align(&idx, &bam_path, "align", "--index")).stdout;
    assert_eq!(sam_core(&out, 11), base11, "BAM input changed the output");
    let out = run_ok(align(&idx, &bam_path, "align", "--index").env("PATH", "")).stdout;
    assert_eq!(sam_core(&out, 11), base11, "BAM input via built-in decoder changed the output");

    // Unrecognized input is a clean error.
    let junk = tmp.join("junk.txt");
    fs::write(&junk, "not reads\n").unwrap();
    let o = align(&idx, &junk, "align", "--index").output().unwrap();
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("Unrecognized read input"));

    // `align` takes a .wgs index and `align-wgs` takes a .tidx.
    let manifest = tmp.join("chroms.tsv");
    fs::write(&manifest, "chrMini\tmini.tidx\n").unwrap();
    let wgs = tmp.join("genome.wgs");
    run_ok(Command::new(&bin)
        .args(["build-wgs", "--manifest"])
        .arg(&manifest)
        .arg("--out")
        .arg(&wgs));
    let wgs_ref = sam_core(&run_ok(&mut align(&wgs, &reads_gz, "align-wgs", "--wgs")).stdout, 11);
    assert_eq!(wgs_ref.len(), 13);
    let via_align = run_ok(&mut align(&wgs, &reads_gz, "align", "--index")).stdout;
    assert_eq!(sam_core(&via_align, 11), wgs_ref);
    let via_wgs = run_ok(&mut align(&idx, &reads_gz, "align-wgs", "--wgs")).stdout;
    assert_eq!(sam_core(&via_wgs, 11), base11);

    // 3-phase cross-read `--gpu` (GPU Move-TAG seeding + GPU Gotoh) must produce 0-byte SAM parity vs CPU!
    for (cmd, flag, target, expected) in [
        ("align", "--index", &idx, &base11),
        ("align-wgs", "--wgs", &wgs, &wgs_ref),
    ] {
        let mut c = align(target, &reads_gz, cmd, flag);
        c.arg("--gpu");
        let gpu_out = run_ok(&mut c);
        assert_eq!(
            sam_core(&gpu_out.stdout, 11),
            *expected,
            "GPU Move-TAG seed + Gotoh diverged from CPU on `{}`",
            cmd
        );
        let err = String::from_utf8_lossy(&gpu_out.stderr);
        assert!(
            err.contains("GPU Gotoh stats:")
                && err.contains("gpu_secs=")
                && err.contains("GPU Move-TAG Seed stats:")
                && err.contains("gpu_seed=true"),
            "missing GPU seed/Gotoh telemetry on `{}`: {}",
            cmd,
            err
        );

        let mut c_ns = align(target, &reads_gz, cmd, flag);
        c_ns.args(["--gpu", "--no-gpu-seed"]);
        let ns_out = run_ok(&mut c_ns);
        assert_eq!(
            sam_core(&ns_out.stdout, 11),
            *expected,
            "`--gpu --no-gpu-seed` diverged from CPU on `{}`",
            cmd
        );
        let err_ns = String::from_utf8_lossy(&ns_out.stderr);
        assert!(
            err_ns.contains("gpu_seed=false") && !err_ns.contains("GPU Move-TAG Seed stats:"),
            "unexpected GPU seed activation with --no-gpu-seed on `{}`: {}",
            cmd,
            err_ns
        );
    }

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn test_wave6c_chrom_grouped_wgs_zero_byte_parity() {
    let bin = bin_path();
    let tmp = std::env::temp_dir().join(format!("tagalign_w6c_parity_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp).unwrap();

    // Synthesize 3 distinct chromosome shards sharing a 2.5 kb segmental duplication block
    let mut rng: u64 = 0x9e37_79b9_7f4a_7c15;
    let bases = [b'A', b'C', b'G', b'T'];
    let mut gen_seq = |len: usize| -> String {
        let mut s = String::with_capacity(len);
        for _ in 0..len {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            s.push(bases[((rng >> 33) & 3) as usize] as char);
        }
        s
    };

    let shared_segdup = gen_seq(2500);
    let mut shard_seqs = Vec::new();
    let mut manifest = String::new();
    for ci in 0..3 {
        let cname = format!("chr{}", ci + 1);
        let left = gen_seq(4000);
        let right = gen_seq(4000);
        // Slightly diverge the shared segdup on chr2 so cross-chrom disambiguation is exercised
        let mut dup = shared_segdup.as_bytes().to_vec();
        if ci == 1 {
            for p in (100..2400).step_by(80) {
                dup[p] = match dup[p] {
                    b'A' => b'G',
                    b'G' => b'A',
                    b'C' => b'T',
                    _ => b'C',
                };
            }
        }
        let full = format!("{}{}{}", left, String::from_utf8(dup).unwrap(), right);
        let gfa = tmp.join(format!("{}.gfa", cname));
        let tidx = tmp.join(format!("{}.tidx", cname));
        fs::write(
            &gfa,
            format!("H\tVN:Z:1.1\nS\t1\t{full}\nW\tREF\t0\t{cname}\t0\t{}\t>1\n", full.len()),
        )
        .unwrap();
        let st = Command::new(&bin)
            .args(["index", "--gfa"])
            .arg(&gfa)
            .args(["--out"])
            .arg(&tidx)
            .args(["--ref-prefix", "REF"])
            .output()
            .unwrap();
        assert!(st.status.success(), "index failed: {}", String::from_utf8_lossy(&st.stderr));
        manifest.push_str(&format!("{}\t{}.tidx\n", cname, cname));
        shard_seqs.push(full);
    }

    let manifest_p = tmp.join("chroms.tsv");
    let wgs_p = tmp.join("three_chrom.wgs");
    fs::write(&manifest_p, &manifest).unwrap();
    let bw = Command::new(&bin)
        .args(["build-wgs", "--manifest"])
        .arg(&manifest_p)
        .args(["--out"])
        .arg(&wgs_p)
        .args(["--window", "15"])
        .output()
        .unwrap();
    assert!(bw.status.success(), "build-wgs failed: {}", String::from_utf8_lossy(&bw.stderr));

    // Build interleaved reads spanning all 3 chroms, shared segdups, revcomp, and an unmapped read
    let mut fq = String::new();
    for i in 0..30 {
        let ci = i % 3;
        let start = if i % 5 == 0 { 4100 } else { 500 + (i * 210) % 7000 };
        let mut r = shard_seqs[ci].as_bytes()[start..start + 1500].to_vec();
        if i % 2 == 1 {
            r = revcomp(&r);
        }
        fq.push_str(&format!("@r{i:02}\n{}\n+\n{}\n", String::from_utf8(r).unwrap(), "I".repeat(1500)));
    }
    fq.push_str(&format!("@r_unmapped\n{}\n+\n{}\n", "A".repeat(1200), "I".repeat(1200)));
    let fq_p = tmp.join("reads.fq");
    let fq_text = fq;
    fs::write(&fq_p, &fq_text).unwrap();

    let run_reads = |reads: &std::path::Path, extra: &[&str]| {
        let mut c = Command::new(&bin);
        c.args(["align-wgs", "--wgs"])
            .arg(&wgs_p)
            .arg("--reads")
            .arg(reads)
            .args(["--format", "sam", "--MD", "-t", "2"])
            .args(extra);
        c
    };
    let run_sam = |extra: &[&str]| -> (Vec<String>, String) {
        let mut c = run_reads(&fq_p, extra);
        let o = c.output().unwrap();
        assert!(o.status.success(), "align-wgs failed: {}", String::from_utf8_lossy(&o.stderr));
        let lines: Vec<String> = String::from_utf8(o.stdout)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('@') && !l.is_empty())
            .map(String::from)
            .collect();
        (lines, String::from_utf8_lossy(&o.stderr).into_owned())
    };

    let (cpu_legacy, _) = run_sam(&["--no-chrom-grouped"]);
    let (cpu_grouped, err_cpu) = run_sam(&["--chrom-grouped", "--super-batch", "256"]);
    let (gpu_legacy, _) = run_sam(&["--gpu", "--no-chrom-grouped"]);
    let (gpu_grouped_noseed, err_gpu_ns) =
        run_sam(&["--gpu", "--no-gpu-seed", "--chrom-grouped", "--super-batch", "256"]);
    let (gpu_grouped, err_gpu) = run_sam(&["--gpu", "--chrom-grouped", "--super-batch", "256"]);

    assert_eq!(cpu_legacy.len(), 31);
    assert!(err_cpu.contains("chrom_grouped=true"), "expected chrom_grouped=true: {}", err_cpu);
    assert!(
        err_gpu_ns.contains("chrom_grouped=true") && err_gpu_ns.contains("gpu_seed=false"),
        "expected chrom_grouped=true gpu_seed=false: {}",
        err_gpu_ns
    );
    assert!(
        err_gpu.contains("chrom_grouped=true")
            && err_gpu.contains("gpu_seed=true")
            && err_gpu.contains("GPU Move-TAG Seed stats:"),
        "expected chrom_grouped=true gpu_seed=true + stats: {}",
        err_gpu
    );
    assert_eq!(cpu_grouped, cpu_legacy, "CPU --chrom-grouped diverged from legacy align-wgs!");
    assert_eq!(gpu_grouped_noseed, cpu_legacy, "GPU --no-gpu-seed diverged from CPU legacy!");
    assert_eq!(gpu_grouped, gpu_legacy, "GPU Move-TAG seed + chrom-grouped diverged from GPU legacy!");
    assert_eq!(gpu_grouped, cpu_legacy, "GPU Move-TAG seed + chrom-grouped diverged from CPU legacy!");

    // Several super-batches overlap in the GPU lanes, and must still come out in input order.
    let copies: String = (0..30).map(|i| fq_text.replace("@r", &format!("@c{i}_r"))).collect();
    let many_p = tmp.join("many.fq");
    fs::write(&many_p, &copies).unwrap();
    let records = |c: &mut Command| -> Vec<String> {
        let out = String::from_utf8(run_ok(c).stdout).unwrap();
        out.lines().filter(|l| !l.starts_with('@')).map(String::from).collect()
    };
    let cpu_many = records(&mut run_reads(&many_p, &[]));
    assert_eq!(cpu_many.len(), 30 * cpu_legacy.len());
    for lanes in ["1", "3"] {
        let args = ["--gpu", "--super-batch", "256", "--gpu-lanes", lanes];
        assert_eq!(records(&mut run_reads(&many_p, &args)), cpu_many, "{lanes} lanes");
    }

    // Bad input after good batches ends the run with an error instead of a hang or a short file.
    fs::write(&many_p, copies + "@broken\nACGT\n+\nII\n").unwrap();
    let o = run_reads(&many_p, &["--gpu", "--super-batch", "256"]).output().unwrap();
    assert_eq!(o.status.code(), Some(1), "{}", String::from_utf8_lossy(&o.stderr));

    let _ = fs::remove_dir_all(&tmp);
}


/// `call` refuses a reference that does not match the reads instead of writing an empty VCF, asks
/// for a BAM index when it needs one, and writes structural variants from the bundled reads.
#[test]
fn test_e2e_call_reference_index_and_only() {
    let bin = bin_path();
    let data = manifest_dir().join("testdata");
    let tmp = std::env::temp_dir().join(format!("tagalign_e2e_call_{}", std::process::id()));
    fs::create_dir_all(&tmp).unwrap();
    let (idx, sam, vcf) = (tmp.join("mini.tidx"), tmp.join("mini.sam"), tmp.join("mini.vcf"));
    run_ok(Command::new(&bin)
        .args(["index", "--ref-prefix", "REF", "--gfa"])
        .arg(data.join("mini_pangenome.gfa"))
        .arg("--out")
        .arg(&idx));
    let aln = run_ok(Command::new(&bin)
        .args(["align", "-f", "sam", "--index"])
        .arg(&idx)
        .arg("--reads")
        .arg(data.join("mini_reads.fastq.gz")));
    fs::write(&sam, &aln.stdout).unwrap();

    let call = |reference: &std::path::Path, extra: &[&str]| {
        Command::new(&bin)
            .args(["call", "--min-support", "1", "--bam"])
            .arg(&sam)
            .arg("--ref")
            .arg(reference)
            .arg("-o")
            .arg(&vcf)
            .args(extra)
            .output()
            .unwrap()
    };
    let reference = data.join("mini_ref.fa");
    let ok = call(&reference, &["--only", "sv"]);
    assert!(ok.status.success(), "{}", String::from_utf8_lossy(&ok.stderr));
    let text = fs::read_to_string(&vcf).unwrap();
    assert!(text.contains("SVTYPE=INS;SVLEN=120;"), "the 120 bp insertion is missing: {}", text);

    let no_index = call(&reference, &[]);
    assert_eq!(no_index.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&no_index.stderr).contains("samtools index"));

    let renamed = tmp.join("renamed.fa");
    let fasta = fs::read_to_string(&reference).unwrap();
    fs::write(&renamed, fasta.replacen('>', ">other_", 1)).unwrap();
    let wrong = call(&renamed, &["--only", "sv"]);
    assert_eq!(wrong.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&wrong.stderr).contains("the reads were aligned to"));

    assert_eq!(call(&reference, &["--only", "snps"]).status.code(), Some(2));

    let no_x = call(&reference, &["--only", "sv", "--sex", "male"]);
    assert_eq!(no_x.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&no_x.stderr).contains("--sex needs a reference with X and Y"));
    assert_eq!(call(&reference, &["--sex", "m"]).status.code(), Some(2));
    assert_eq!(call(&reference, &["--device", "tpu"]).status.code(), Some(2));
    let _ = fs::remove_dir_all(&tmp);
}

/// `align -o`, `run` and `download`: reads to a sorted BAM file and a VCF file with no other tool.
#[test]
fn test_e2e_sorted_bam_run_and_download() {
    let bin = bin_path();
    for (cmd, flag) in [("run", "--region"), ("run", "--sex"), ("run", "--device"), ("download", "--from"), ("align", "--sample")] {
        let o = run_ok(Command::new(&bin).args([cmd, "--help"]));
        let text = String::from_utf8_lossy(&o.stdout);
        assert!(text.contains(&format!("tagalign {cmd}")) && text.contains(flag), "{cmd}: {text}");
    }
    let data = manifest_dir().join("testdata");
    let dir = std::env::temp_dir().join(format!("tagalign_e2e_run_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(dir.join("set")).unwrap();
    let idx = dir.join("set/mini.tidx");
    let reference = dir.join("set/mini_ref.fa");
    fs::copy(data.join("mini_ref.fa"), &reference).unwrap();
    run_ok(Command::new(&bin).args(["index", "--ref-prefix", "REF", "--gfa"]).arg(data.join("mini_pangenome.gfa")).arg("--out").arg(&idx));
    let reads = data.join("mini_reads.fastq.gz");

    // A sorted BAM file with an index, and the same records as text when the name ends in .sam.
    let bam = dir.join("mini.bam");
    run_ok(Command::new(&bin).args(["align", "--sample", "S1", "--index"]).arg(&idx).arg("--reads").arg(&reads).arg("-o").arg(&bam));
    assert_eq!(&fs::read(&bam).unwrap()[..4], [0x1f, 0x8b, 8, 4]);
    assert_eq!(&fs::read(dir.join("mini.bam.bai")).unwrap()[..4], b"BAI\x01");
    assert!(!dir.join("mini.bam.part").exists());
    let sam = dir.join("mini.sam");
    run_ok(Command::new(&bin).args(["align", "--sample", "S1", "--index"]).arg(&idx).arg("--reads").arg(&reads).arg("-o").arg(&sam));
    let sam = fs::read_to_string(sam).unwrap();
    assert!(sam.contains("@RG\tID:S1\tSM:S1\tPL:PACBIO\n") && sam.contains("\tRG:Z:S1"));
    let call = |input: &std::path::Path| {
        let o = run_ok(Command::new(&bin).args(["call", "--only", "sv", "--ref"]).arg(&reference).arg("--bam").arg(input));
        String::from_utf8(o.stdout).unwrap().lines().filter(|l| !l.starts_with('#')).map(str::to_string).collect::<Vec<_>>()
    };
    let from_bam = call(&bam);
    assert!(from_bam.len() == 1 && from_bam[0].contains("SVLEN=120"), "{from_bam:?}");

    let unknown = Command::new(&bin).args(["align", "--index"]).arg(&idx).arg("--reads").arg(&reads).args(["-o", "x.out"]).output().unwrap();
    assert_eq!(unknown.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&unknown.stderr).contains("cannot tell the format"));

    // A reference that is not the one of the index stops the run before the alignment.
    let other = dir.join("other.fa");
    fs::write(&other, ">chrOther\nACGT\n").unwrap();
    let wrong = Command::new(&bin).args(["run", "--index"]).arg(&idx).arg("--ref").arg(&other).arg("--reads").arg(&reads).arg("--out").arg(dir.join("wrong")).output().unwrap();
    assert_eq!(wrong.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&wrong.stderr).contains("no sequence of the index"));
    assert!(!dir.join("wrong/wrong.bam").exists());
    // `pileup` with that reference is an error too, and writes no files.
    let wrong = Command::new(&bin).args(["pileup", "--bam"]).arg(&bam).arg("--ref").arg(&other).arg("-o").arg(dir.join("pw")).output().unwrap();
    assert_eq!(wrong.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&wrong.stderr).contains("the reads were aligned to"));
    assert!(!dir.join("pw.cand.tsv").exists());
    run_ok(Command::new(&bin).args(["pileup", "--bam"]).arg(&bam).arg("--ref").arg(&reference).arg("-o").arg(dir.join("pr")));
    assert!(dir.join("pr.cand.tsv").exists());

    // `run` hands --sex and --device to the caller: this reference has no X and Y.
    let no_x = Command::new(&bin).args(["run", "--sex", "male", "--device", "cpu", "--index"]).arg(&idx).arg("--ref").arg(&reference).arg("--reads").arg(&reads).arg("--out").arg(dir.join("male")).output().unwrap();
    assert_eq!(no_x.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&no_x.stderr).contains("--sex needs a reference with X and Y"));
    let bad = Command::new(&bin).args(["run", "--device", "tpu"]).output().unwrap();
    assert_eq!(bad.status.code(), Some(2));

    // Download the index and its reference from a list, then use them by name.
    let sha = |path: &std::path::Path| {
        use sha2::Digest;
        let digest = sha2::Sha256::digest(fs::read(path).unwrap());
        digest.iter().map(|b| format!("{b:02x}")).collect::<String>()
    };
    let line = |kind: &str, path: &std::path::Path| {
        let name = path.file_name().unwrap().to_str().unwrap();
        format!("{kind}\t{}\t{}\t{name}\n", sha(path), fs::metadata(path).unwrap().len())
    };
    let list = dir.join("set/manifest.tsv");
    fs::write(&list, line("index", &idx) + &line("reference", &reference)).unwrap();
    let store = dir.join("store");
    let tagalign = || {
        let mut c = Command::new(&bin);
        c.env("TAGALIGN_DATA", &store).env_remove("TAGALIGN_DATA_URL");
        c
    };
    run_ok(tagalign().args(["download", "mini", "--from"]).arg(&list));
    assert!(store.join("mini/manifest.tsv").exists() && !store.join("mini/mini.tidx.part").exists());
    // A name that the source does not hold (a local folder here, so that the test needs no network).
    let no_source = tagalign().args(["download", "other"]).env("TAGALIGN_DATA_URL", &dir).output().unwrap();
    assert_eq!(no_source.status.code(), Some(1));
    let not_there = tagalign().args(["align", "--index", "grch38", "--reads"]).arg(&reads).output().unwrap();
    assert!(String::from_utf8_lossy(&not_there.stderr).contains("tagalign download grch38"));

    let out = dir.join("NA1");
    run_ok(tagalign().args(["run", "--index", "mini", "-t", "2", "--reads"]).arg(&reads).arg("--out").arg(&out));
    for name in ["NA1.bam", "NA1.bam.bai", "NA1.vcf.gz", "NA1.vcf.gz.tbi", "NA1.summary.json"] {
        assert!(out.join(name).exists(), "{name} is missing");
    }
    let summary = fs::read_to_string(out.join("NA1.summary.json")).unwrap();
    assert!(summary.contains("\"reads\": {\"total\": 13, \"aligned\": 12, \"bases\": 75000}"), "{summary}");
    assert!(summary.contains("\"insertions\": 1") && summary.contains("\"snps\": "), "{summary}");
    // The alignment is kept when the command is run again.
    let again = run_ok(tagalign().args(["run", "--index", "mini", "-t", "2", "--reads"]).arg(&reads).arg("--out").arg(&out));
    assert!(String::from_utf8_lossy(&again.stderr).contains("not aligning again"));
    assert_eq!(call(&out.join("NA1.bam")), from_bam);
    fs::remove_dir_all(&dir).unwrap();
}
