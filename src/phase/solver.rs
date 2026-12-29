//! Finds the haplotype of every site from the votes of the reads and of the parents.

use std::ops::Range;

/// No read says more than this about how two sites are linked: it may be chimeric or misplaced.
const MAX_LINK: f32 = 10.0;
/// A site is phased if its net evidence is at least this share of its total evidence.
const MIN_CONSISTENCY: f32 = 0.2;
/// Net log-odds that a site must reach.
const MIN_SITE_SUPPORT: f32 = 3.0;
const MAX_ROUNDS: usize = 10;

/// Rows of `(index, vote)` pairs stored back to back.
#[derive(Default)]
pub struct VoteTable {
    pub ends: Vec<usize>,
    pub votes: Vec<(u32, f32)>,
}

impl VoteTable {
    fn row(&self, i: usize) -> &[(u32, f32)] {
        let start = if i == 0 { 0 } else { self.ends[i - 1] };
        &self.votes[start..self.ends[i]]
    }

    pub fn append(&mut self, other: &VoteTable) {
        let base = self.votes.len();
        self.ends.extend(other.ends.iter().map(|e| base + e));
        self.votes.extend_from_slice(&other.votes);
    }

    /// The same votes with rows and indices exchanged.
    fn transposed(&self, rows: usize) -> VoteTable {
        let mut next = vec![0usize; rows + 1];
        for &(i, _) in &self.votes {
            next[i as usize + 1] += 1;
        }
        for i in 0..rows {
            next[i + 1] += next[i];
        }
        let mut votes = vec![(0, 0.0); self.votes.len()];
        for r in 0..self.ends.len() {
            for &(i, vote) in self.row(r) {
                votes[next[i as usize]] = (r as u32, vote);
                next[i as usize] += 1;
            }
        }
        next.pop();
        VoteTable { ends: next, votes }
    }
}

/// Log-odds that two groups of votes from one read agree in orientation.
#[inline]
fn link(a: f32, b: f32) -> f32 {
    a.abs().min(b.abs()).min(MAX_LINK).copysign(a * b)
}

/// Orients sites so that the votes of each read point to one haplotype.
pub struct Phaser {
    /// Per site: log-odds from the parents that the first allele is the father's.
    /// These count as votes for haplotype 1.
    family: Vec<f32>,
    by_read: VoteTable,
    by_site: VoteTable,
    /// Positive if the first allele is on haplotype 1, negative if on haplotype 2, zero if
    /// undecided. The size, at most 1, is the weight of the site's votes.
    pub side: Vec<f32>,
    /// Per read: sum of its votes for haplotype 1 over all oriented sites.
    score: Vec<f32>,
}

impl Phaser {
    pub fn new(by_read: VoteTable, family: Vec<f32>) -> Self {
        let n_sites = family.len();
        Self {
            family,
            by_site: by_read.transposed(n_sites),
            side: vec![0.0; n_sites],
            score: vec![0.0; by_read.ends.len()],
            by_read,
        }
    }

    /// Net and total evidence that `site` belongs on side `1.0`, given all other sites.
    fn site_support(&self, site: usize) -> (f32, f32) {
        let side = self.side[site];
        let family = self.family[site];
        self.by_site.row(site).iter().fold((family, family.abs()), |(net, total), &(read, vote)| {
            let l = link(self.score[read as usize] - side * vote, vote);
            (net + l, total + l.abs())
        })
    }

    fn set_side(&mut self, site: usize, side: f32) {
        let change = side - self.side[site];
        if change != 0.0 {
            self.side[site] = side;
            for &(read, vote) in self.by_site.row(site) {
                self.score[read as usize] += change * vote;
            }
        }
    }

    /// Give every site its best side, left to right. Returns whether anything changed.
    fn sweep(&mut self) -> bool {
        let mut changed = false;
        for site in 0..self.side.len() {
            let (net, _) = self.site_support(site);
            let side = match self.side[site] {
                old if net == 0.0 && old != 0.0 => old,
                _ => 1.0f32.copysign(net),
            };
            changed |= side != self.side[site];
            self.set_side(site, side);
        }
        changed
    }

    /// Net evidence of the reads that the sites before `i` and those from `i` on are oriented
    /// consistently.
    fn boundary_support(&self) -> Vec<f32> {
        let mut support = vec![0.0; self.side.len()];
        for (read, &score) in self.score.iter().enumerate() {
            let mut left = 0.0;
            for pair in self.by_read.row(read).windows(2) {
                let (site, vote) = pair[0];
                left += self.side[site as usize] * vote;
                let l = link(left, score - left);
                for s in &mut support[site as usize + 1..=pair[1].0 as usize] {
                    *s += l;
                }
            }
        }
        support
    }

    /// Flip the stretches of sites that agree better with the reads and the parents the other way
    /// round. Returns whether there were any.
    fn flip_stretches(&mut self) -> bool {
        let mut support = self.boundary_support();
        // Neighbouring negative boundaries usually share one cause, so only the worst one counts.
        for run in support.chunk_by_mut(|a, b| (*a < 0.0) == (*b < 0.0)) {
            let worst = run.iter().copied().fold(0.0, f32::min);
            let at = run.iter().position(|&s| s == worst);
            run.iter_mut().enumerate().filter(|(i, s)| **s < 0.0 && Some(*i) != at).for_each(|(_, s)| *s = 0.0);
        }
        // Best evidence with the current site kept or flipped, and whether the state changed there.
        let mut best = [0.0f64, 0.0];
        let mut switched = Vec::with_capacity(support.len());
        for (site, &link) in support.iter().enumerate() {
            let cost = f64::from(if site == 0 { 0.0 } else { link });
            let switch = [best[1] - cost > best[0], best[0] - cost > best[1]];
            let parents = f64::from(self.side[site] * self.family[site]);
            best = [
                if switch[0] { best[1] - cost } else { best[0] } + parents,
                if switch[1] { best[0] - cost } else { best[1] } - parents,
            ];
            switched.push(switch);
        }
        let mut flipped = best[1] > best[0];
        let mut any = false;
        for site in (0..switched.len()).rev() {
            if flipped {
                self.set_side(site, -self.side[site]);
                any = true;
            }
            flipped ^= switched[site][usize::from(flipped)];
        }
        any
    }

    /// Scale each site by how consistent its evidence is, and drop those that contradict the rest.
    fn weigh_sites(&mut self) {
        let sides: Vec<f32> = (0..self.side.len())
            .map(|site| {
                let (net, total) = self.site_support(site);
                let consistency = net * self.side[site] / total;
                let keep = net * self.side[site] >= MIN_SITE_SUPPORT && consistency >= MIN_CONSISTENCY;
                if keep { net / total } else { 0.0 }
            })
            .collect();
        for (site, side) in sides.into_iter().enumerate() {
            self.set_side(site, side);
        }
    }

    /// Net evidence of the parents that the sites of `block` are oriented as found.
    pub fn family_support(&self, block: &Range<usize>) -> f32 {
        block.clone().map(|site| self.side[site] * self.family[site]).sum()
    }

    /// Orient the sites. Returns the index ranges between links with less support than `min_link`;
    /// `side` then holds the haplotypes.
    pub fn solve(&mut self, min_link: f32) -> Vec<Range<usize>> {
        for site in 0..self.side.len() {
            if self.family[site] != 0.0 {
                self.set_side(site, 1.0f32.copysign(self.family[site]));
            }
        }
        self.sweep();
        for _ in 0..MAX_ROUNDS {
            if !(self.flip_stretches() | self.sweep()) {
                break;
            }
        }
        self.weigh_sites();
        let support = self.boundary_support();
        let mut blocks = Vec::new();
        let mut start = 0;
        for i in 1..=support.len() {
            if i == support.len() || support[i] < min_link {
                blocks.push(start..i);
                start = i;
            }
        }
        blocks
    }
}
