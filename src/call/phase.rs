//! Give neighbouring windows one phase.
//!
//! Every window separates its reads into two haplotypes on its own, so which one is called first is
//! arbitrary. Reads that cross two windows tell which haplotypes belong together.

use super::CalledVariant;
use std::collections::HashMap;

/// Reads two windows must share before their haplotypes are linked.
const MIN_SHARED: usize = 3;
/// At least this many times more shared reads must agree than disagree.
const MIN_RATIO: usize = 4;

/// Order the haplotypes of each window like those of the window before it and put both into one
/// phase set. `windows` holds the calls of one contig in window order. A window whose reads do not
/// settle the question starts a new phase set.
pub(super) fn link_windows(windows: &mut [Vec<CalledVariant>]) {
    // Side of every read in the current phase set (`true`: first haplotype).
    let mut side: HashMap<u32, bool> = HashMap::new();
    let mut set: Option<u32> = None;
    for calls in windows {
        let Some(het) = calls.iter().find(|v| !v.reads.is_empty()) else {
            continue;
        };
        let first = het.gt == "1|0";
        let mut sides: Vec<(u32, bool)> = het.reads.iter().map(|&(r, alt)| (r, alt == first)).collect();
        let shared = || sides.iter().filter_map(|(r, s)| side.get(r).map(|p| p == s));
        let same = shared().filter(|&agrees| agrees).count();
        let opposite = shared().count() - same;
        let linked = same.max(opposite) >= MIN_SHARED.max(MIN_RATIO * same.min(opposite));
        if linked {
            if opposite > same {
                calls.iter_mut().for_each(swap_haplotypes);
                sides.iter_mut().for_each(|(_, s)| *s = !*s);
            }
            calls.iter_mut().for_each(|v| v.ps = set);
        } else {
            side.clear();
            set = het.ps;
        }
        side.extend(sides);
    }
}

fn swap_haplotypes(v: &mut CalledVariant) {
    v.gt = match v.gt {
        "1|0" => "0|1",
        "0|1" => "1|0",
        same => same,
    };
    v.hap_support = (v.hap_support.1, v.hap_support.0);
    if let Some((a, b)) = v.ph_haps.split_once('|') {
        v.ph_haps = format!("{b}|{a}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call::classify::SvClass;

    /// One heterozygous insertion whose ALT is carried by `alt` and not by `other`.
    fn window(pos: u32, gt: &'static str, alt: &[u32], other: &[u32]) -> Vec<CalledVariant> {
        let reads = alt.iter().map(|&r| (r, true)).chain(other.iter().map(|&r| (r, false)));
        vec![CalledVariant {
            tid: 0,
            chrom: "chr1".into(),
            pos,
            ref_allele: b"A".to_vec(),
            alt_allele: b"ACGT".to_vec(),
            qual: 60,
            filter: "PASS",
            svtype: "INS",
            svlen: 3,
            end: pos + 1,
            svclass: SvClass::VntrExp,
            motif: None,
            copy_delta: None,
            flank_sim: None,
            gt,
            gq: 60,
            dp: 8,
            ad_ref: other.len() as u32,
            ad_alt: alt.len() as u32,
            ps: Some(pos),
            hap_support: if gt == "1|0" { (4, 0) } else { (0, 4) },
            phase_method: "LENGTH",
            ph_haps: ".".into(),
            mate_chrom: None,
            mate_pos: None,
            reads: reads.collect(),
            phase_reads: Vec::new(),
        }]
    }

    #[test]
    fn shared_reads_put_neighbours_in_one_phase_set() {
        // The same reads carry both insertions, but the second window names them haplotype 2.
        let mut w = [
            window(100, "1|0", &[1, 2, 3, 4], &[5, 6, 7]),
            window(900, "0|1", &[1, 2, 3], &[5, 6, 7, 8]),
            window(1900, "1|0", &[5, 6, 8], &[1, 2, 9]),
        ];
        link_windows(&mut w);
        assert_eq!(w.each_ref().map(|c| c[0].gt), ["1|0", "1|0", "0|1"]);
        assert_eq!(w.each_ref().map(|c| c[0].ps), [Some(100); 3]);
        assert_eq!(w[1][0].hap_support, (4, 0));
    }

    #[test]
    fn unclear_reads_start_a_new_phase_set() {
        let mut w = [
            window(100, "1|0", &[1, 2, 3, 4], &[5, 6, 7]),
            window(900, "0|1", &[1, 2, 5], &[3, 6, 7]),
            window(9000, "0|1", &[20, 21, 22], &[23, 24, 25]),
        ];
        link_windows(&mut w);
        assert_eq!(w.each_ref().map(|c| c[0].gt), ["1|0", "0|1", "0|1"]);
        assert_eq!(w.each_ref().map(|c| c[0].ps), [Some(100), Some(900), Some(9000)]);
    }
}
