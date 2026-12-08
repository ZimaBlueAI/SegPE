//! Short 3' read-through inferred from both mates of one physical fragment.

/// For a short dovetail, estimate the chance of this many matches from the
/// two non-overlapping flanks. A uniform null is the least stringent case.
pub fn unlikely_random_overlap(left: &[u8], right: &[u8], len: usize, differences: usize) -> bool {
    if len < 10 { return false; }
    let frequencies = |flank: &[u8]| {
        let mut counts = [1.0; 4];
        for &base in flank {
            if b"ACGT".contains(&base) {
                counts[((base >> 1) & 3) as usize] += 1.0;
            }
        }
        let total: f64 = counts.iter().sum();
        counts.map(|n| n / total)
    };
    let a = frequencies(&left[left.len().saturating_sub(64)..]);
    let b = frequencies(&right[..right.len().min(64)]);
    let p = a.iter().zip(b).map(|(x,y)| x*y).sum::<f64>().max(0.25);
    // Binomial tail for at most 'differences' mismatches at this placement.
    let mut mass = p.powi(len as i32);
    let mut cumulative = mass;
    for i in 1..=differences {
        mass *= ((len+1-i) as f64 / i as f64) * ((1.0-p)/p);
        cumulative += mass;
    }
    cumulative <= 1e-6
}

pub fn short_adapter_prefixes(adapters: &[Option<Vec<u8>>]) -> Vec<[u8;16]> {
    let mut result = Vec::new();
    for adapter in adapters.iter().flatten() {
        if let Some(prefix) = adapter.get(..16) {
            if prefix.iter().all(|b| b"ACGT".contains(b)) && informative(prefix) {
                result.push(prefix.try_into().unwrap());
            }
        }
    }
    result.sort_unstable();
    result.dedup();
    result
}

/// Both sequenced mates must enter a declared adapter at the same molecular
/// endpoint. An ambiguous endpoint stays paired. Compare payload orientation
/// independently of the two adapter observations.
pub fn short_insert(a: &[u8], b: &[u8], reverse_b: &[u8], adapters: &[[u8;16]], tolerance: u8) -> Option<usize> {
    let max_end = a.len().min(b.len()).saturating_sub(16).min(23);
    if max_end < 6 || adapters.is_empty() { return None; }
    let allowed = usize::from(tolerance > 0);
    let matches = |seq: &[u8], adapter: &[u8;16]| {
        // With at most one substitution, one of two disjoint seeds is exact.
        (seq[..8] == adapter[..8] || seq[8..16] == adapter[8..]) &&
            seq[..16].iter().zip(adapter).filter(|(x,y)| x != y).take(allowed+1).count() <= allowed
    };
    let mut found = None;
    for n in 6..=max_end {
        if !adapters.iter().any(|p| matches(&a[n..],p)) ||
           !adapters.iter().any(|p| matches(&b[n..],p)) { continue; }
        let mate = &reverse_b[reverse_b.len()-n..];
        if a[..n].iter().any(|b| !b"ACGT".contains(b)) || mate.contains(&b'N') { continue; }
        let max_diff = if n >= 16 { allowed } else { 0 };
        if a[..n].iter().zip(mate).filter(|(x,y)| x != y).take(max_diff+1).count() > max_diff { continue; }
        if found.is_some() { return None; }
        found = Some(n);
    }
    found
}

fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => 0,
    }
}

/// Mark unequal bytes in parallel. The mate aligner also rejects its zero
/// sentinel for an unrecognized base, even if the other byte is zero.
#[inline(always)]
fn anchor_word<const REJECT_ZERO: bool>(a: &[u8], b: &[u8]) -> u64 {
    const LOW: u64 = 0x7f7f7f7f7f7f7f7f;
    let x = u64::from_le_bytes(a[..8].try_into().unwrap());
    let y = u64::from_le_bytes(b[..8].try_into().unwrap());
    let nonzero = |v: u64| ((v & LOW) + LOW) | v;
    (nonzero(x ^ y) | if REJECT_ZERO { !nonzero(y) } else { 0 }) & !LOW
}

#[inline]
pub fn anchor_matches<const REJECT_ZERO: bool>(x: &[u8], y: &[u8]) -> bool {
    let first = anchor_word::<REJECT_ZERO>(x, y).count_ones();
    first < 4 && first + (anchor_word::<REJECT_ZERO>(&x[4..], &y[4..]) >> 32).count_ones() < 4
}

fn insert_errors(a: &[u8], reverse_mate: &[u8]) -> Option<(usize, bool)> {
    let anchor = |start: usize| anchor_matches::<true>(&a[start..], &reverse_mate[start..]);
    if !anchor(0) && !anchor(a.len() / 2) {
        return None;
    }
    let budget = (a.len() / 8).min(20);
    let mut errors = 0;
    let mut bases = 0u8;
    for (&x, &y) in a.iter().zip(reverse_mate) {
        if x != y || y == 0 {
            errors += 1;
            if errors > budget {
                return None;
            }
        } else {
            bases |= 1 << ((x >> 1) & 3);
        }
    }
    let diversity = bases.count_ones();
    (diversity >= 3 || (diversity == 2 && errors == 0 && informative(a)))
        .then_some((errors, diversity == 2))
}

/// Count eight distinct 5-mers, using a 1024-bit set.
fn informative(seq: &[u8]) -> bool {
    let mut seen = [0u64; 16];
    let mut key = 0;
    let mut distinct = 0;
    for (i, &base) in seq.iter().enumerate() {
        key = ((key << 2) | usize::from((base >> 1) & 3)) & 1023;
        if i >= 4 {
            let bit = 1 << (key % 64);
            let word = &mut seen[key / 64];
            if *word & bit == 0 {
                *word |= bit;
                distinct += 1;
                if distinct == 8 {
                    return true;
                }
            }
        }
    }
    false
}

/// Two equal-length reads from a longer insert overlap at their 3' ends.
/// An informative suffix overlap supports retaining both complete reads,
/// even if one end contains an adapter-like sequence inside the fragment.
fn longer_insert(a: &[u8], reverse_mate: &[u8]) -> bool {
    const MIN_OVERLAP: usize = 32;
    if a.len() != reverse_mate.len() || a.len() <= MIN_OVERLAP {
        return false;
    }
    let last = a.len() - MIN_OVERLAP;
    for offset in [0, 12] {
        let anchor = &reverse_mate[offset..offset + 12];
        if anchor.contains(&0) {
            continue;
        }
        let window = &a[1 + offset..last + offset + anchor.len()];
        for hit in memchr::memmem::find_iter(window, anchor).take(8) {
            let start = hit + 1;
            let overlap = &a[start..];
            let mate = &reverse_mate[..overlap.len()];
            let consistent = overlap == mate
                || (overlap.len() >= 48
                    && overlap
                        .iter()
                        .zip(mate)
                        .filter(|(x, y)| x != y)
                        .nth(1)
                        .is_none());
            if consistent && informative(overlap) {
                return true;
            }
        }
    }
    false
}

/// Require a unique lowest-error insert length and adapter support on both visible tails.
/// A clean fully overlapping pair also supplies a candidate boundary.
pub fn boundary(
    a: &[u8],
    b: &[u8],
    max_tail: usize,
    adapters: &[Option<Vec<u8>>],
) -> Option<usize> {
    #[cfg(feature = "experimental-partial-mate")]
    if a.len() != b.len() {
        let (long, short) = if a.len() > b.len() { (a,b) } else { (b,a) };
        // One mate may stop inside the insert. Search only geometries not
        // covered by the existing two-tail solver; never infer from a tail alone.
        if short.len() >= 32 && long.len().saturating_sub(max_tail) > short.len() {
            let rev: Vec<_> = short.iter().rev().map(|&x| complement(x)).collect();
            let mut choice = None;
            for n in long.len().saturating_sub(max_tail)..=long.len()+short.len()-32 {
                let start = n-short.len();
                let end = n.min(long.len());
                let overlap = &long[start..end];
                if !informative(overlap) || overlap.iter().zip(&rev).filter(|(x,y)| x!=y).take(2).count()>1 {continue;}
                let tail = &long[end..];
                if !tail.is_empty() && !adapters.iter().flatten().filter_map(|a|a.get(..tail.len())).any(|p|p.iter().zip(tail).filter(|(x,y)|x!=y).count()<=usize::from(tail.len()>=2)) {continue;}
                if choice.is_some() {return None;}
                choice = Some(end);
            }
            return choice;
        }
    }
    let short = a.len().min(b.len());
    let min_insert = a.len().max(b.len()).saturating_sub(max_tail).max(24);
    if min_insert > short {
        return None;
    }
    let mut scratch = [0; 256];
    let mut heap;
    let reverse_mate = if b.len() <= scratch.len() {
        &mut scratch[..b.len()]
    } else {
        heap = vec![0; b.len()];
        &mut heap[..]
    };
    for (dest, &base) in reverse_mate.iter_mut().zip(b.iter().rev()) {
        *dest = complement(base);
    }
    let mut found = None;
    let mut best = usize::MAX;
    for n in min_insert..=short {
        let Some((errors, require_exact_tails)) =
            insert_errors(&a[..n], &reverse_mate[b.len() - n..])
        else {
            continue;
        };
        let tail_check = |tail: &[u8]| -> (usize, usize) {
            if tail.is_empty() {
                return (0, 0);
            }
            let mut best = (tail.len(), tail.len());
            for adapter in adapters.iter().flatten() {
                if adapter.is_empty() {
                    continue;
                }
                let cmp_len = adapter.len().min(tail.len());
                let mm = adapter[..cmp_len]
                    .iter()
                    .zip(&tail[..cmp_len])
                    .filter(|(x, y)| x != y)
                    .count();
                if mm < best.0 || (mm == best.0 && cmp_len > best.1) {
                    best = (mm, cmp_len);
                }
            }
            best
        };
        let (err_a, cmp_a) = tail_check(&a[n..]);
        let (err_b, cmp_b) = tail_check(&b[n..]);
        let visible = cmp_a + cmp_b;
        let allowed = if visible < 2 || require_exact_tails {
            0
        } else {
            1 + visible / 8
        };
        let tail_errors = err_a + err_b;
        if tail_errors <= allowed {
            let cost = errors + tail_errors;
            if cost < best {
                best = cost;
                found = Some(n);
            } else if cost == best {
                found = None;
            }
        }
    }
    if best == usize::MAX && longer_insert(a, reverse_mate) {
        Some(short)
    } else {
        found
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn conservative_short_inserts_require_both_tails_and_complementary_payloads() {
        let prefix = *b"AGATCGGAAGAGCACA";
        let a = [b"TGCTACC".as_slice(), &prefix].concat();
        let mut b = [b"GGTAGCA".as_slice(), &prefix].concat();
        let reverse = |s: &[u8]| s.iter().rev().map(|&c| complement(c)).collect::<Vec<_>>();
        assert_eq!(short_insert(&a,&b,&reverse(&b),&[prefix],0),Some(7));
        b[15]=b'T';
        assert_eq!(short_insert(&a,&b,&reverse(&b),&[prefix],0),None);
        assert_eq!(short_insert(&a,&b,&reverse(&b),&[prefix],1),Some(7));
        b[0]=b'C';
        assert_eq!(short_insert(&a,&b,&reverse(&b),&[prefix],1),None);
        assert_eq!(short_insert(&a,&b,&reverse(&b),&[],1),None);
    }

    #[test]
    fn collision_probability_changes_with_flank_composition() {
        let mixed=b"ACGT".repeat(16);
        assert!(!unlikely_random_overlap(&mixed,&mixed,8,0));
        assert!(unlikely_random_overlap(&mixed,&mixed,11,0));
        assert!(!unlikely_random_overlap(&[b'A';64],&[b'A';64],11,0));
        assert!(!unlikely_random_overlap(&mixed,&mixed,11,1));
    }

    #[test]
    fn requires_mates_and_declared_tails() {
        let a = b"ACGTCCTACTGAGCTAGGTCGCTAACTGCA";
        let b: Vec<_> = a.iter().rev().map(|&v| complement(v)).collect();
        let adapters = [Some(b"AGATCG".to_vec())];
        for left in [0, 1, 2, 5] {
            for right in [0, 1, 3] {
                assert_eq!(
                    boundary(
                        &[a.as_slice(), &b"AGATC"[..left]].concat(),
                        &[b.as_slice(), &b"AGA"[..right]].concat(),
                        6,
                        &adapters
                    ),
                    Some(a.len())
                );
            }
        }
        assert_eq!(
            boundary(&[a.as_slice(), b"T"].concat(), &b, 6, &adapters),
            None
        );
        assert_eq!(boundary(a, a, 6, &adapters), None);
        assert_eq!(boundary(&[b'A'; 50], &[b'T'; 50], 6, &adapters), None);
    }

    #[test]
    fn distinguishes_varied_two_base_inserts_from_short_repeats() {
        let insert = b"CAACCAACCCCCACCACACCAACCCAACCACCAACAAACCAA";
        let mut read = insert.to_vec();
        let mut mate: Vec<_> = insert.iter().rev().map(|&b| complement(b)).collect();
        read.push(b'A');
        mate.push(b'A');
        let adapters = [Some(b"AGATCGGA".to_vec())];
        assert_eq!(boundary(&read, &mate, 8, &adapters), Some(insert.len()));
        assert!(!informative(b"ACACACACACACACACACACACACAC"));
    }

    #[test]
    fn retains_template_derived_adapter_sequence_with_long_mate_overlap() {
        let fragment =
            b"AGCACGCCGTACGTCCAGTCCGGCATGGCTTTACGAGTTCTGCTATGAGATCGGAAGAGCTAGGCTAATACGCTGT";
        let a = &fragment[..64];
        let b: Vec<_> = fragment
            .iter()
            .rev()
            .take(64)
            .map(|&x| complement(x))
            .collect();
        let adapters = [Some(b"AGATCGGAAGAGCTAGGCTA".to_vec())];
        assert_eq!(boundary(a, &b, 20, &adapters), Some(64));
        assert_eq!(boundary(a, &[b'G'; 64], 20, &adapters), None);
    }

    #[test]
    fn trims_full_adapter_followed_by_polyg_tail() {
        let insert = b"ACGTCCTACTGAGCTAGGTCGCTAACTGCAACGTTGCATGCTAGCATCGATCGATC";
        let adapter = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA";
        let a = [insert.as_slice(), adapter.as_slice(), &[b'G'; 30]].concat();
        let rc: Vec<u8> = insert.iter().rev().map(|&v| complement(v)).collect();
        let b = [rc.as_slice(), adapter.as_slice(), &[b'G'; 30]].concat();
        let adapters = [Some(adapter.to_vec())];
        assert_eq!(boundary(&a, &b, a.len(), &adapters), Some(insert.len()));
    }
}
