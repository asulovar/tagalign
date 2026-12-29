use std::io;

use super::reads::{edit_distance, MAX_VOTE};
use super::*;

/// A change on the test reference: 1-based position, REF length, ALT alleles, phased genotype.
type Variant = (usize, usize, &'static [&'static str], [usize; 2]);

/// Repeat-free sequence, with a homopolymer at 3000.
fn reference(len: usize) -> Vec<u8> {
    let mut state = 7u32;
    let mut seq: Vec<u8> = (0..len)
        .map(|_| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            b"ACGT"[(state >> 27) as usize % 4]
        })
        .collect();
    seq[2999..3012].copy_from_slice(b"CAAAAAAAAAAAT");
    seq
}

fn other_base(base: u8) -> &'static str {
    if base == b'A' { "C" } else { "A" }
}

/// SAM line of a read that copies haplotype `hap` between two reference positions.
fn sam_line(ref_seq: &[u8], variants: &[Variant], hap: usize, start: usize, end: usize) -> String {
    let (mut cigar, mut seq, mut at) = (String::new(), Vec::new(), start);
    for &(pos, ref_len, alts, gt) in variants {
        let pos = pos - 1;
        if gt[hap] == 0 || pos < start || pos + ref_len > end {
            continue;
        }
        let alt = alts[gt[hap] - 1].as_bytes();
        cigar += &format!("{}M", pos + 1 - at);
        match alt.len().cmp(&ref_len) {
            std::cmp::Ordering::Greater => cigar += &format!("{}I", alt.len() - ref_len),
            std::cmp::Ordering::Less => cigar += &format!("{}D", ref_len - alt.len()),
            std::cmp::Ordering::Equal => {}
        }
        seq.extend_from_slice(&ref_seq[at..pos]);
        seq.extend_from_slice(alt);
        at = pos + ref_len;
    }
    cigar += &format!("{}M", end - at);
    seq.extend_from_slice(&ref_seq[at..end]);
    let seq = String::from_utf8(seq).unwrap();
    let qual = "I".repeat(seq.len());
    format!("r\t0\tchr1\t{}\t60\t{cigar}\t*\t0\t0\t{seq}\t{qual}\n", start + 1)
}

/// Run the command on `(haplotype, start, end)` reads; returns the text of the output VCF.
fn run(name: &str, ref_seq: &[u8], variants: &[Variant], reads: &[(usize, usize, usize)], threads: usize) -> String {
    let dir = std::env::temp_dir().join(format!("tagalign_phase_{name}_{threads}_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    run_in(&dir, ref_seq, variants, reads, threads, |_| {})
}

/// The same in directory `dir`, which is removed afterwards; `change` may add the parents.
fn run_in(
    dir: &Path,
    ref_seq: &[u8],
    variants: &[Variant],
    reads: &[(usize, usize, usize)],
    threads: usize,
    change: impl Fn(&mut PhaseConfig),
) -> String {
    let path = |file: &str| dir.join(file);
    let mut sam = format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{}\n", ref_seq.len());
    let mut reads = reads.to_vec();
    reads.sort_by_key(|r| r.1);
    for (hap, start, end) in reads {
        sam += &sam_line(ref_seq, variants, hap, start, end);
    }
    let mut vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n".to_string();
    for &(pos, ref_len, alts, gt) in variants {
        let ref_allele = std::str::from_utf8(&ref_seq[pos - 1..pos - 1 + ref_len]).unwrap();
        let (low, high) = (gt[0].min(gt[1]), gt[0].max(gt[1]));
        vcf += &format!("chr1\t{pos}\t.\t{ref_allele}\t{}\t30\tPASS\t.\tGT:PS:DP\t{low}|{high}:7:30\n", alts.join(","));
    }
    std::fs::write(path("reads.sam"), sam).unwrap();
    std::fs::write(path("in.vcf"), vcf).unwrap();
    std::fs::write(path("ref.fa"), [b">chr1\n", ref_seq, b"\n"].concat()).unwrap();
    let mut cfg = PhaseConfig {
        vcf_path: path("in.vcf"),
        out_path: path("out.vcf.gz"),
        reads: Some(ReadsConfig {
            bam_path: path("reads.sam"),
            ref_path: path("ref.fa"),
            preset: Preset::Hifi,
            min_mapq: 10,
        }),
        father: None,
        mother: None,
        region: None,
        threads,
    };
    change(&mut cfg);
    run_phase(&cfg).unwrap();
    let mut text = String::new();
    io::Read::read_to_string(&mut open_vcf(&path("out.vcf.gz")).unwrap(), &mut text).unwrap();
    std::fs::remove_dir_all(dir).unwrap();
    text
}

/// Phase set of each record, after checking that every block is right up to a swap.
fn check(vcf: &str, variants: &[Variant]) -> Vec<Option<usize>> {
    let mut swapped = std::collections::HashMap::new();
    let records = vcf.lines().filter(|l| !l.starts_with('#'));
    let sets = records.zip(variants).map(|(line, &(_, _, _, [a, b]))| {
        let cols: Vec<&str> = line.split('\t').collect();
        let Some((gt, set)) = cols[9].strip_suffix(":30").map(|gt| (gt, None)).or_else(|| {
            let (gt, set) = cols[9].split_once(":30:")?;
            Some((gt, set.parse().ok()))
        }) else {
            panic!("fields lost: {line}");
        };
        if a == b {
            assert_eq!((gt, set), (format!("{a}|{b}").as_str(), None));
            return None;
        }
        assert_eq!(cols[8], if set.is_some() { "GT:DP:PS" } else { "GT:DP" });
        if set.is_none() {
            assert_eq!(gt, format!("{}/{}", a.min(b), a.max(b)));
            return None;
        }
        let swap = gt != format!("{a}|{b}");
        assert!(!swap || gt == format!("{b}|{a}"), "{line}");
        assert_eq!(*swapped.entry(set).or_insert(swap), swap, "switch at {line}");
        set
    });
    sets.collect()
}

/// Reads of `len` bases from both haplotypes, starting every `step` bases.
fn tiled(ref_len: usize, len: usize, step: usize) -> Vec<(usize, usize, usize)> {
    (0..=ref_len - len).step_by(step).flat_map(|s| [(0, s, s + len), (1, s, s + len)]).collect()
}

fn snv(ref_seq: &[u8], pos: usize, gt: [usize; 2]) -> Variant {
    (pos, 1, Box::leak(Box::new([other_base(ref_seq[pos - 1])])), gt)
}

fn text(seq: &[u8]) -> &'static str {
    Box::leak(String::from_utf8(seq.to_vec()).unwrap().into_boxed_str())
}

fn alts(alleles: &[&'static str]) -> &'static [&'static str] {
    Box::leak(alleles.to_vec().into_boxed_slice())
}

#[test]
fn phases_snvs_indels_and_multiallelic_sites() {
    let r = reference(6000);
    let inserted = |pos: usize, bases: &str| text(&[&r[pos - 1..pos], bases.as_bytes()].concat());
    let variants = [
        snv(&r, 1000, [0, 1]),
        snv(&r, 1700, [1, 0]),
        (2200, 4, alts(&[text(&r[2199..2200])]), [1, 0]),
        (3000, 1, alts(&["CA"]), [0, 1]),
        (3600, 1, alts(&[inserted(3600, "GATTACA"), inserted(3600, "GG")]), [2, 1]),
        snv(&r, 4100, [1, 1]),
        snv(&r, 4500, [0, 1]),
    ];
    let sets = check(&run("small", &r, &variants, &tiled(6000, 2000, 200), 2), &variants);
    let set = Some(1000);
    assert_eq!(sets, [set, set, set, set, set, None, set]);
}

#[test]
fn an_sv_bridges_two_groups_of_snvs() {
    let r = reference(8000);
    let groups = [snv(&r, 2100, [0, 1]), snv(&r, 2300, [1, 0]), snv(&r, 5500, [1, 0]), snv(&r, 5700, [0, 1])];
    let deletion = (4000, 401, alts(&[text(&r[3999..4000])]), [0, 1]);
    let reads = tiled(8000, 2400, 100);
    assert_eq!(
        check(&run("gap", &r, &groups, &reads, 1), &groups),
        [Some(2100), Some(2100), Some(5500), Some(5500)]
    );
    let bridged = [groups[0], groups[1], deletion, groups[2], groups[3]];
    assert_eq!(check(&run("sv", &r, &bridged, &reads, 1), &bridged), [Some(2100); 5]);
}

#[test]
fn insertions_of_both_haplotypes_in_separate_records_are_told_apart() {
    let r = reference(6000);
    let insertion = |from: usize| alts(&[text(&[&r[3499..3500], &r[from..from + 90]].concat())]);
    let variants = [
        snv(&r, 3100, [0, 1]),
        (3500, 1, insertion(100), [1, 0]),
        (3500, 1, insertion(300), [0, 1]),
        snv(&r, 3900, [1, 0]),
    ];
    let sets = check(&run("twins", &r, &variants, &tiled(6000, 2000, 200), 1), &variants);
    assert_eq!(sets, [Some(3100); 4]);
}

#[test]
fn one_read_links_blocks_until_another_contradicts_it() {
    let r = reference(6000);
    let variants = [snv(&r, 1000, [0, 1]), snv(&r, 1200, [0, 1]), snv(&r, 4000, [0, 1]), snv(&r, 4200, [0, 1])];
    let mut reads: Vec<_> = (0..5)
        .flat_map(|i| [(0, 500 + i, 1500), (1, 500 + i, 1500), (0, 3500 + i, 4500), (1, 3500 + i, 4500)])
        .collect();
    reads.push((0, 600, 4400));
    let vcf = run("one_link", &r, &variants, &reads, 1);
    assert_eq!(check(&vcf, &variants), [Some(1000); 4]);

    // A chimeric read: one haplotype on the left, the other on the right.
    let chimera = [variants[0], variants[1], snv(&r, 4000, [1, 0]), snv(&r, 4200, [1, 0])];
    let votes = |variants: &[Variant], reads: &[(usize, usize, usize)]| {
        let mut table = VoteTable::default();
        for &(hap, start, end) in reads {
            for (i, v) in (0..).zip(variants).filter(|(_, v)| (start..end).contains(&v.0)) {
                table.votes.push((i, if v.3[hap] == 0 { MAX_VOTE } else { -MAX_VOTE }));
            }
            table.ends.push(table.votes.len());
        }
        table
    };
    let mut table = votes(&variants, &reads);
    assert_eq!(Phaser::new(votes(&variants, &reads), vec![0.0; 4]).solve(2.0), [0..4]);
    table.append(&votes(&chimera, &[(0, 600, 4400)]));
    assert_eq!(Phaser::new(table, vec![0.0; 4]).solve(2.0), [0..2, 2..4]);
}

#[test]
fn output_does_not_depend_on_the_thread_count() {
    let r = reference(2_300_000);
    let variants: Vec<Variant> =
        (1..220).map(|i| snv(&r, i * 10_000 + 13 * (i % 7), [i % 2, 1 - i % 2])).collect();
    let reads = tiled(r.len(), 25_000, 4_000);
    let one = run("threads", &r, &variants, &reads, 1);
    assert!(check(&one, &variants).iter().all(|&s| s == Some(10_013)));
    assert!(one == run("threads", &r, &variants, &reads, 3));
}

#[test]
fn edit_distance_equals_the_textbook_recurrence() {
    let textbook = |a: &[u8], b: &[u8]| {
        let mut row: Vec<usize> = (0..=b.len()).collect();
        for (i, x) in a.iter().enumerate() {
            let mut diagonal = std::mem::replace(&mut row[0], i + 1);
            for (j, y) in b.iter().enumerate() {
                let best = (diagonal + (x != y) as usize).min(row[j].min(row[j + 1]) + 1);
                diagonal = std::mem::replace(&mut row[j + 1], best);
            }
        }
        row[b.len()]
    };
    let r = reference(5000);
    for (len, shift) in [(0, 5), (1, 1), (40, 3), (64, 30), (65, 64), (128, 9), (200, 77), (300, 500)] {
        for at in (0..900).step_by(150) {
            let a = &r[at..at + len];
            let mut b = r[at + shift..at + shift + len + at / 100].to_vec();
            b.extend_from_slice(&a[..len / 2]);
            assert_eq!(edit_distance(a, &b), textbook(a, &b), "{len} {shift} {at}");
            assert_eq!(edit_distance(&b, a), textbook(a, &b));
        }
    }
}

/// Phase `child` (position, REF, ALT, genotype) with the parents' records and no reads; returns
/// the sample columns.
fn run_family(name: &str, child: &[&str], father: &[&str], mother: Option<&[&str]>) -> Vec<String> {
    let dir = std::env::temp_dir().join(format!("tagalign_family_{name}_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let write = |file: &str, records: &[&str]| {
        let mut vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n".to_string();
        for record in records {
            let [pos, ref_allele, alt, gt] = record.split(' ').collect::<Vec<_>>()[..] else {
                panic!("{record}");
            };
            let info = if alt == "<DEL>" { "SVTYPE=DEL;END=9000;HAP_SUPPORT=3,7" } else { "." };
            vcf += &format!("chr1\t{pos}\t.\t{ref_allele}\t{alt}\t30\tPASS\t{info}\tGT:GQ\t{gt}:30\n");
        }
        std::fs::write(dir.join(file), vcf).unwrap();
        dir.join(file)
    };
    run_phase(&PhaseConfig {
        vcf_path: write("child.vcf", child),
        out_path: dir.join("out.vcf"),
        reads: None,
        father: Some(write("father.vcf", father)),
        mother: mother.map(|records| write("mother.vcf", records)),
        region: None,
        threads: 1,
    })
    .unwrap();
    let text = std::fs::read_to_string(dir.join("out.vcf")).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(text.contains("##FORMAT=<ID=PM,"));
    let records = text.lines().filter(|l| !l.starts_with('#'));
    records.map(|l| l.split('\t').skip(7).collect::<Vec<_>>().join(" ")).collect()
}

#[test]
fn parents_give_the_order_of_the_alleles() {
    let child = [
        "100 A G 0/1",       // only the father has G
        "200 C T 0/1",       // only the mother has T
        "300 G A 0/1",       // all three heterozygous: no answer
        "400 T C 0/1",       // new in the child: no answer
        "500 A C 1/1",       // homozygous
        "600 ACGT A,ACG 1/2", // one allele from each parent
        "700 C G 0/1",       // the mother has no reference allele
        "800 G <DEL> 1|0",   // called on the other haplotype before
    ];
    let father = ["100 A G 0/1", "300 G A 0/1", "500 A C 0/1", "600 ACGT ACG 0/1", "700 C G 0/1"];
    let mother = ["200 C T 1/1", "300 G A 0/1", "500 A C 1/1", "600 ACGT A 0/1", "700 C G 1/1", "800 G <DEL> 0/1"];
    let got = run_family("trio", &child, &father, Some(&mother));
    let phased = |gt: &str| format!(". GT:GQ:PS:PM {gt}:30:100:FAMILY");
    assert_eq!(got[0], phased("1|0"));
    assert_eq!(got[1], phased("0|1"));
    assert_eq!(got[2], ". GT:GQ 0/1:30");
    assert_eq!(got[3], ". GT:GQ 0/1:30");
    assert_eq!(got[4], ". GT:GQ 1/1:30");
    assert_eq!(got[5], phased("2|1"));
    assert_eq!(got[6], phased("0|1"));
    assert_eq!(got[7], "SVTYPE=DEL;END=9000;HAP_SUPPORT=7,3 GT:GQ:PS:PM 0|1:30:100:FAMILY");
}

#[test]
fn one_parent_is_enough_where_that_parent_is_homozygous() {
    let child = ["100 A G 0/1", "200 C T 0/1", "300 G A 0/1", "400 AT A 0/1"];
    let father = ["100 A G 1/1", "300 G A 0/1"];
    let got = run_family("duo", &child, &father, None);
    assert_eq!(got[0], ". GT:GQ:PS:PM 1|0:30:100:FAMILY");
    // Absent from the father: from the mother, unless he was missed.
    assert_eq!(got[1], ". GT:GQ:PS:PM 0|1:30:100:FAMILY");
    assert_eq!(got[2], ". GT:GQ 0/1:30");
    assert_eq!(got[3], ". GT:GQ:PS:PM 0|1:30:100:FAMILY");
}

#[test]
fn reads_carry_the_parents_phase_to_a_new_mutation() {
    let r = reference(6000);
    // Phased truth: the first allele is the father's.
    let variants = [snv(&r, 1000, [1, 0]), snv(&r, 1700, [0, 1]), snv(&r, 2400, [1, 0]), snv(&r, 4500, [0, 1])];
    let dir = std::env::temp_dir().join(format!("tagalign_family_reads_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let parent = |genotypes: [&str; 2]| {
        let mut vcf = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n".to_string();
        // The parents are called at the first and last site only; the third site is new.
        for (v, gt) in [variants[0], variants[3]].iter().zip(genotypes) {
            let ref_allele = r[v.0 - 1] as char;
            vcf += &format!("chr1\t{}\t.\t{ref_allele}\t{}\t30\tPASS\t.\tGT:GQ\t{gt}:40\n", v.0, v.2[0]);
        }
        vcf
    };
    std::fs::write(dir.join("father.vcf"), parent(["1/1", "0/0"])).unwrap();
    std::fs::write(dir.join("mother.vcf"), parent(["0/0", "0/1"])).unwrap();
    let text = run_in(&dir, &r, &variants, &tiled(6000, 2000, 200), 1, |cfg| {
        cfg.father = Some(dir.join("father.vcf"));
        cfg.mother = Some(dir.join("mother.vcf"));
    });
    let records: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
    let samples: Vec<&str> = records.iter().map(|l| l.rsplit('\t').next().unwrap()).collect();
    assert_eq!(samples, ["1|0:30:1000:FAMILY", "0|1:30:1000:FAMILY", "1|0:30:1000:FAMILY", "0|1:30:1000:FAMILY"]);
}
