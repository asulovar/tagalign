//! Linear-time O(N) Suffix Array construction via SA-IS (Nong, Zhang, Chan 2009).
//! Supports texts up to 2^31 - 1 bytes using compact u32/i32 indices.

const EMPTY: u32 = u32::MAX;

/// Build the Suffix Array of `text` where `text[text.len() - 1] == 0` is strictly unique
/// and all other symbols satisfy `1 <= text[i] < alphabet_size`.
pub fn build_sa_u8(text: &[u8], alphabet_size: usize) -> Vec<u32> {
    let n = text.len();
    assert!(n > 0 && n < (i32::MAX as usize), "text length out of range");
    assert_eq!(text[n - 1], 0, "text must end with unique 0 sentinel");
    let mut sa = vec![0u32; n];
    sais_u8(text, &mut sa, alphabet_size);
    sa
}

/// Build the Suffix Array of integer sequence `text` where `text[text.len() - 1] == 0` is strictly unique
/// and all other symbols satisfy `1 <= text[i] < alphabet_size`.
pub fn build_sa_u32(text: &[u32], alphabet_size: usize) -> Vec<u32> {
    let n = text.len();
    assert!(n > 0 && n < (i32::MAX as usize), "text length out of range");
    assert_eq!(text[n - 1], 0, "text must end with unique 0 sentinel");
    let mut sa = vec![0u32; n];
    sais_u32(text, &mut sa, alphabet_size);
    sa
}

#[inline(always)]
fn get_bit(bits: &[u64], i: usize) -> bool {
    (bits[i >> 6] >> (i & 63)) & 1 != 0
}

#[inline(always)]
fn set_bit(bits: &mut [u64], i: usize) {
    bits[i >> 6] |= 1u64 << (i & 63);
}

#[inline(always)]
fn is_lms(is_s: &[u64], i: usize) -> bool {
    i > 0 && get_bit(is_s, i) && !get_bit(is_s, i - 1)
}

fn sais_u8(text: &[u8], sa: &mut [u32], k: usize) {
    let n = text.len();
    if n == 1 {
        sa[0] = 0;
        return;
    }
    if n == 2 {
        sa[0] = 1;
        sa[1] = 0;
        return;
    }

    // 1. Classify S-type (true) vs L-type (false)
    let mut is_s = vec![0u64; (n + 63) >> 6];
    set_bit(&mut is_s, n - 1);
    for i in (0..n - 1).rev() {
        let a = text[i];
        let b = text[i + 1];
        if a < b || (a == b && get_bit(&is_s, i + 1)) {
            set_bit(&mut is_s, i);
        }
    }

    // 2. Bucket sizes
    let mut bkt_sizes = vec![0u32; k];
    for &c in text {
        bkt_sizes[c as usize] += 1;
    }
    let mut bkt = vec![0u32; k];

    // 3. Place LMS suffixes at bucket tails
    sa.fill(EMPTY);
    get_bucket_tails(&bkt_sizes, &mut bkt);
    for i in 1..n {
        if is_lms(&is_s, i) {
            let c = text[i] as usize;
            bkt[c] -= 1;
            sa[bkt[c] as usize] = i as u32;
        }
    }

    // 4. Induce L-type and S-type
    induce_l_u8(text, sa, &is_s, &bkt_sizes, &mut bkt);
    induce_s_u8(text, sa, &is_s, &bkt_sizes, &mut bkt);

    // 5. Compact sorted LMS substrings into sa[0..n1]
    let mut n1 = 0usize;
    for i in 0..n {
        let pos = sa[i] as usize;
        if is_lms(&is_s, pos) {
            sa[n1] = pos as u32;
            n1 += 1;
        }
    }

    // 6. Name LMS substrings in sa[n1..n]
    sa[n1..n].fill(EMPTY);
    let mut name = 0u32;
    let mut prev = EMPTY as usize;
    for i in 0..n1 {
        let pos = sa[i] as usize;
        let mut diff = false;
        if prev == EMPTY as usize {
            diff = true;
        } else {
            for d in 0..n {
                if text[pos + d] != text[prev + d]
                    || get_bit(&is_s, pos + d) != get_bit(&is_s, prev + d)
                {
                    diff = true;
                    break;
                } else if d > 0 && (is_lms(&is_s, pos + d) || is_lms(&is_s, prev + d)) {
                    break;
                }
            }
        }
        if diff {
            name += 1;
            prev = pos;
        }
        let slot = pos >> 1;
        sa[n1 + slot] = name - 1;
    }

    // Compact reduced string s1 at the end of sa
    let mut j = n - 1;
    for i in (n1..n).rev() {
        if sa[i] != EMPTY {
            sa[j] = sa[i];
            j -= 1;
        }
    }

    // 7. Recursively sort reduced string if names aren't unique
    let s1_start = n - n1;
    if (name as usize) < n1 {
        let s1: Vec<u32> = sa[s1_start..n].to_vec();
        sais_u32(&s1, &mut sa[0..n1], name as usize);
    } else {
        for i in 0..n1 {
            let v = sa[s1_start + i] as usize;
            sa[v] = i as u32;
        }
    }

    // 8. Map sorted LMS indices back to original positions
    let mut lms_idx = 0usize;
    for i in 1..n {
        if is_lms(&is_s, i) {
            sa[s1_start + lms_idx] = i as u32;
            lms_idx += 1;
        }
    }
    for i in 0..n1 {
        sa[i] = sa[s1_start + sa[i] as usize];
    }
    sa[n1..n].fill(EMPTY);

    // 9. Place sorted LMS suffixes into their exact bucket tails
    get_bucket_tails(&bkt_sizes, &mut bkt);
    for i in (0..n1).rev() {
        let pos = sa[i];
        sa[i] = EMPTY;
        let c = text[pos as usize] as usize;
        bkt[c] -= 1;
        sa[bkt[c] as usize] = pos;
    }

    // 10. Final induced sort
    induce_l_u8(text, sa, &is_s, &bkt_sizes, &mut bkt);
    induce_s_u8(text, sa, &is_s, &bkt_sizes, &mut bkt);
}

fn sais_u32(text: &[u32], sa: &mut [u32], k: usize) {
    let n = text.len();
    if n == 1 {
        sa[0] = 0;
        return;
    }
    if n == 2 {
        if text[0] < text[1] {
            sa[0] = 0;
            sa[1] = 1;
        } else {
            sa[0] = 1;
            sa[1] = 0;
        }
        return;
    }

    let mut is_s = vec![0u64; (n + 63) >> 6];
    set_bit(&mut is_s, n - 1);
    for i in (0..n - 1).rev() {
        let a = text[i];
        let b = text[i + 1];
        if a < b || (a == b && get_bit(&is_s, i + 1)) {
            set_bit(&mut is_s, i);
        }
    }

    let mut bkt_sizes = vec![0u32; k];
    for &c in text {
        bkt_sizes[c as usize] += 1;
    }
    let mut bkt = vec![0u32; k];

    sa.fill(EMPTY);
    get_bucket_tails(&bkt_sizes, &mut bkt);
    for i in 1..n {
        if is_lms(&is_s, i) {
            let c = text[i] as usize;
            bkt[c] -= 1;
            sa[bkt[c] as usize] = i as u32;
        }
    }

    induce_l_u32(text, sa, &is_s, &bkt_sizes, &mut bkt);
    induce_s_u32(text, sa, &is_s, &bkt_sizes, &mut bkt);

    let mut n1 = 0usize;
    for i in 0..n {
        let pos = sa[i] as usize;
        if is_lms(&is_s, pos) {
            sa[n1] = pos as u32;
            n1 += 1;
        }
    }

    sa[n1..n].fill(EMPTY);
    let mut name = 0u32;
    let mut prev = EMPTY as usize;
    for i in 0..n1 {
        let pos = sa[i] as usize;
        let mut diff = false;
        if prev == EMPTY as usize {
            diff = true;
        } else {
            for d in 0..n {
                if text[pos + d] != text[prev + d]
                    || get_bit(&is_s, pos + d) != get_bit(&is_s, prev + d)
                {
                    diff = true;
                    break;
                } else if d > 0 && (is_lms(&is_s, pos + d) || is_lms(&is_s, prev + d)) {
                    break;
                }
            }
        }
        if diff {
            name += 1;
            prev = pos;
        }
        let slot = pos >> 1;
        sa[n1 + slot] = name - 1;
    }

    let mut j = n - 1;
    for i in (n1..n).rev() {
        if sa[i] != EMPTY {
            sa[j] = sa[i];
            j -= 1;
        }
    }

    let s1_start = n - n1;
    if (name as usize) < n1 {
        let s1: Vec<u32> = sa[s1_start..n].to_vec();
        sais_u32(&s1, &mut sa[0..n1], name as usize);
    } else {
        for i in 0..n1 {
            let v = sa[s1_start + i] as usize;
            sa[v] = i as u32;
        }
    }

    let mut lms_idx = 0usize;
    for i in 1..n {
        if is_lms(&is_s, i) {
            sa[s1_start + lms_idx] = i as u32;
            lms_idx += 1;
        }
    }
    for i in 0..n1 {
        sa[i] = sa[s1_start + sa[i] as usize];
    }
    sa[n1..n].fill(EMPTY);

    get_bucket_tails(&bkt_sizes, &mut bkt);
    for i in (0..n1).rev() {
        let pos = sa[i];
        sa[i] = EMPTY;
        let c = text[pos as usize] as usize;
        bkt[c] -= 1;
        sa[bkt[c] as usize] = pos;
    }

    induce_l_u32(text, sa, &is_s, &bkt_sizes, &mut bkt);
    induce_s_u32(text, sa, &is_s, &bkt_sizes, &mut bkt);
}

#[inline]
fn get_bucket_heads(sizes: &[u32], bkt: &mut [u32]) {
    let mut sum = 0u32;
    for (s, b) in sizes.iter().zip(bkt.iter_mut()) {
        *b = sum;
        sum += *s;
    }
}

#[inline]
fn get_bucket_tails(sizes: &[u32], bkt: &mut [u32]) {
    let mut sum = 0u32;
    for (s, b) in sizes.iter().zip(bkt.iter_mut()) {
        sum += *s;
        *b = sum;
    }
}

fn induce_l_u8(text: &[u8], sa: &mut [u32], is_s: &[u64], sizes: &[u32], bkt: &mut [u32]) {
    get_bucket_heads(sizes, bkt);
    let n = text.len();
    for i in 0..n {
        let v = sa[i];
        if v != EMPTY && v > 0 {
            let j = (v - 1) as usize;
            if !get_bit(is_s, j) {
                let c = text[j] as usize;
                let dst = bkt[c] as usize;
                sa[dst] = j as u32;
                bkt[c] += 1;
            }
        }
    }
}

fn induce_s_u8(text: &[u8], sa: &mut [u32], is_s: &[u64], sizes: &[u32], bkt: &mut [u32]) {
    get_bucket_tails(sizes, bkt);
    let n = text.len();
    for i in (0..n).rev() {
        let v = sa[i];
        if v != EMPTY && v > 0 {
            let j = (v - 1) as usize;
            if get_bit(is_s, j) {
                let c = text[j] as usize;
                bkt[c] -= 1;
                sa[bkt[c] as usize] = j as u32;
            }
        }
    }
}

fn induce_l_u32(text: &[u32], sa: &mut [u32], is_s: &[u64], sizes: &[u32], bkt: &mut [u32]) {
    get_bucket_heads(sizes, bkt);
    let n = text.len();
    for i in 0..n {
        let v = sa[i];
        if v != EMPTY && v > 0 {
            let j = (v - 1) as usize;
            if !get_bit(is_s, j) {
                let c = text[j] as usize;
                let dst = bkt[c] as usize;
                sa[dst] = j as u32;
                bkt[c] += 1;
            }
        }
    }
}

fn induce_s_u32(text: &[u32], sa: &mut [u32], is_s: &[u64], sizes: &[u32], bkt: &mut [u32]) {
    get_bucket_tails(sizes, bkt);
    let n = text.len();
    for i in (0..n).rev() {
        let v = sa[i];
        if v != EMPTY && v > 0 {
            let j = (v - 1) as usize;
            if get_bit(is_s, j) {
                let c = text[j] as usize;
                bkt[c] -= 1;
                sa[bkt[c] as usize] = j as u32;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn naive_sa(text: &[u8]) -> Vec<u32> {
        let mut sa: Vec<u32> = (0..text.len() as u32).collect();
        sa.sort_by(|&a, &b| text[a as usize..].cmp(&text[b as usize..]));
        sa
    }

    #[test]
    fn test_sais_exact_on_repetitive_dna() {
        let mut t: Vec<u8> = Vec::new();
        let s = b"ACGTACGTAAAACCCCGGGGTTTTACGTACGT";
        for _ in 0..5 {
            for &b in s {
                t.push(crate::dna::encode_base(b));
            }
            t.push(crate::dna::SYM_SEP);
        }
        t.push(0);
        let sa = build_sa_u8(&t, crate::dna::ALPHABET_SIZE);
        let expected = naive_sa(&t);
        assert_eq!(sa, expected);
    }
}
