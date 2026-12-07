//! Adapter matching primitives.
//!
//! Two pieces live here:
//!
//! * [`VariantIndex`] — a lookup table holding every sequence within `max_err`
//!   substitutions of an anchored adapter, so classifying a read prefix is one
//!   hash probe instead of a scan over every candidate adapter. cutadapt builds
//!   the same structure for anchored adapters at up to three errors and reports
//!   it as purely a speed optimisation: "whether an index is created or not
//!   should not affect the results, only how fast you get them."
//!
//! * [`bounded_edit_distance`] — banded Levenshtein with an early exit, used
//!   for the non-anchored fallback where indels have to be tolerated.

use std::collections::{HashMap, HashSet};

/// Interned-name id, mirroring the type used by the caller.
pub type NameId = u16;

/// Pack up to 32 nucleotides into a `u64`, two bits per base.
/// Returns `None` for anything that is not A/C/G/T (an `N` in the read, for
/// example), which sends the caller down the alignment path instead.
#[inline]
pub fn pack2bit(seq: &[u8]) -> Option<u64> {
    if seq.len() > 32 {
        return None;
    }
    let mut key: u64 = 0;
    for &b in seq {
        let code = match b {
            b'A' | b'a' => 0u64,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => return None,
        };
        key = (key << 2) | code;
    }
    Some(key)
}

/// Maps every sequence within `max_err` substitutions of a known adapter to
/// that adapter's id. Only fixed-length, pure-ACGT adapters participate;
/// anything else is left to the alignment fallback.
pub struct VariantIndex {
    pub len: usize,
    pub max_err: usize,
    table: HashMap<u64, NameId>,
    /// Keys that sit equally close to adapters carrying *different* index labels.
    /// The table still resolves them — first adapter wins, deterministically — but the
    /// choice is a tie-break rather than evidence, so callers can report or divert them.
    ambiguous: HashSet<u64>,
}

/// Number of sequences within `k` substitutions of a length-`len` word.
fn variant_count(len: usize, k: usize) -> u64 {
    let mut total: u64 = 0;
    let mut choose: u64 = 1; // C(len, d)
    let mut pow3: u64 = 1; // 3^d
    for d in 0..=k {
        if d > 0 {
            choose = choose.saturating_mul((len - d + 1) as u64) / d as u64;
            pow3 = pow3.saturating_mul(3);
        }
        total = total.saturating_add(choose.saturating_mul(pow3));
    }
    total
}

impl VariantIndex {
    /// Build the index over `adapters`, which must already be in the order that
    /// should win ties. Returns `None` when the table would be unreasonably
    /// large, in which case the caller falls back to alignment.
    ///
    /// Variants are inserted in increasing distance order, so a read prefix
    /// always resolves to the nearest adapter; among equally distant adapters
    /// the earlier one wins.
    /// `label_of` maps an adapter id to the index label it carries. Two adapters that
    /// carry the same label are interchangeable for demultiplexing and do not count as
    /// ambiguous; two that carry different labels do.
    pub fn build(
        adapters: &[(Vec<u8>, NameId)],
        label_of: &[NameId],
        len: usize,
        max_err: usize,
        budget: u64,
    ) -> Option<VariantIndex> {
        if adapters.is_empty() || len == 0 || len > 32 {
            return None;
        }
        let usable: Vec<&(Vec<u8>, NameId)> = adapters
            .iter()
            .filter(|(s, _)| s.len() == len && pack2bit(s).is_some())
            .collect();
        if usable.is_empty() {
            return None;
        }
        let est = variant_count(len, max_err).saturating_mul(usable.len() as u64);
        if est > budget {
            return None;
        }

        let label = |id: NameId| -> NameId {
            label_of.get(id as usize).copied().unwrap_or(id)
        };

        let mut table: HashMap<u64, NameId> = HashMap::with_capacity(est as usize);
        let mut ambiguous: HashSet<u64> = HashSet::new();
        let mut positions: Vec<usize> = Vec::with_capacity(max_err);

        for d in 0..=max_err {
            // Everything produced at this distance, before any of it is committed, so
            // "equally close" can be told apart from "one is closer".
            let mut level: HashMap<u64, NameId> = HashMap::new();
            let mut level_conflict: HashSet<u64> = HashSet::new();
            for (seq, id) in &usable {
                let base = pack2bit(seq).unwrap();
                positions.clear();
                enumerate_substitutions(base, len, d, 0, &mut positions, &mut |key| {
                    if table.contains_key(&key) {
                        return; // a nearer adapter already owns it
                    }
                    match level.get(&key) {
                        None => {
                            level.insert(key, *id);
                        }
                        Some(&first) => {
                            if label(first) != label(*id) {
                                level_conflict.insert(key);
                            }
                        }
                    }
                });
            }
            for (key, id) in level {
                table.insert(key, id);
            }
            ambiguous.extend(level_conflict);
        }

        Some(VariantIndex {
            len,
            max_err,
            table,
            ambiguous,
        })
    }

    /// The adapter this sequence resolves to, and whether that resolution was a
    /// tie-break between adapters carrying different labels.
    #[inline]
    pub fn lookup(&self, seq: &[u8]) -> Option<(NameId, bool)> {
        if seq.len() != self.len {
            return None;
        }
        let key = pack2bit(seq)?;
        let id = *self.table.get(&key)?;
        Some((id, self.ambiguous.contains(&key)))
    }

    pub fn entries(&self) -> usize {
        self.table.len()
    }

    /// How many indexed variants are decided by a tie-break.
    pub fn ambiguous_entries(&self) -> usize {
        self.ambiguous.len()
    }
}

/// Visit every key at exactly `remaining` substitutions from `key`, choosing
/// positions in increasing order so no variant is produced twice.
fn enumerate_substitutions(
    key: u64,
    len: usize,
    remaining: usize,
    start: usize,
    positions: &mut Vec<usize>,
    emit: &mut impl FnMut(u64),
) {
    if remaining == 0 {
        emit(key);
        return;
    }
    // Not enough positions left to place the remaining substitutions.
    if len < start + remaining {
        return;
    }
    for pos in start..len {
        // Bases are packed most-significant-first, so position 0 is the top pair.
        let shift = 2 * (len - 1 - pos);
        let orig = (key >> shift) & 0b11;
        for code in 0u64..4 {
            if code == orig {
                continue;
            }
            let mutated = (key & !(0b11 << shift)) | (code << shift);
            positions.push(pos);
            enumerate_substitutions(mutated, len, remaining - 1, pos + 1, positions, emit);
            positions.pop();
        }
    }
}

/// Levenshtein distance between `a` and `b`, giving up once it exceeds `k`.
///
/// Only the `|i - j| <= k` band of the DP matrix is evaluated, so the cost is
/// `O(len * (2k + 1))` — for a 16 bp adapter at one error that is a few dozen
/// operations, far cheaper than setting up a full block aligner.
pub fn bounded_edit_distance(a: &[u8], b: &[u8], k: usize) -> Option<usize> {
    let (n, m) = (a.len(), b.len());
    if n.abs_diff(m) > k {
        return None;
    }
    if n == 0 || m == 0 {
        return Some(n.max(m));
    }
    if k == 0 {
        return if a == b { Some(0) } else { None };
    }

    let inf = k + 1;
    // prev[j] holds D[i-1][j]; only the band around the diagonal is meaningful.
    let mut prev: Vec<usize> = (0..=m).map(|j| if j <= k { j } else { inf }).collect();
    let mut cur: Vec<usize> = vec![inf; m + 1];

    for i in 1..=n {
        let lo = i.saturating_sub(k);
        let hi = (i + k).min(m);
        cur[..].fill(inf);
        if i <= k {
            cur[0] = i;
        }
        let mut row_min = inf;
        for j in lo.max(1)..=hi {
            let sub = prev[j - 1] + usize::from(a[i - 1] != b[j - 1]);
            let del = prev[j].saturating_add(1);
            let ins = cur[j - 1].saturating_add(1);
            let v = sub.min(del).min(ins).min(inf);
            cur[j] = v;
            row_min = row_min.min(v);
        }
        if row_min > k {
            return None;
        }
        std::mem::swap(&mut prev, &mut cur);
    }

    let d = prev[m];
    if d <= k {
        Some(d)
    } else {
        None
    }
}

/// Best edit distance between `pattern` and any substring of `text`, capped at
/// `k`. `None` means no substring is within the budget.
///
/// This is Sellers' variant of the edit-distance recurrence: the first row is
/// zeroed so a match may start anywhere in the text, and the answer is the
/// minimum over the last row so it may end anywhere. It replaces a
/// `sparse_align` call that ran `lcskpp` with `k` set to the full pattern
/// length — which only ever scores when the pattern occurs verbatim, making the
/// nominally error-tolerant index rescan an exact search in practice.
pub fn approx_contains(text: &[u8], pattern: &[u8], k: usize) -> Option<usize> {
    let m = pattern.len();
    let n = text.len();
    if m == 0 {
        return Some(0);
    }
    if n == 0 {
        return if m <= k { Some(m) } else { None };
    }

    let cap = k + 1;
    // prev[j] = distance of pattern[..i-1] against the best substring ending at text[..j]
    let mut prev: Vec<usize> = vec![0; n + 1];
    let mut cur: Vec<usize> = vec![0; n + 1];

    for i in 1..=m {
        cur[0] = i.min(cap);
        let mut row_min = cur[0];
        for j in 1..=n {
            let sub = prev[j - 1] + usize::from(pattern[i - 1] != text[j - 1]);
            let del = prev[j] + 1;
            let ins = cur[j - 1] + 1;
            let v = sub.min(del).min(ins).min(cap);
            cur[j] = v;
            row_min = row_min.min(v);
        }
        if row_min > k {
            return None;
        }
        std::mem::swap(&mut prev, &mut cur);
    }

    let best = *prev.iter().min().unwrap();
    if best <= k {
        Some(best)
    } else {
        None
    }
}

/// Hamming distance for equal-length sequences, giving up past `k`.
#[inline]
pub fn bounded_hamming(a: &[u8], b: &[u8], k: usize) -> Option<usize> {
    if a.len() != b.len() {
        return None;
    }
    let mut d = 0usize;
    for (x, y) in a.iter().zip(b.iter()) {
        if x != y {
            d += 1;
            if d > k {
                return None;
            }
        }
    }
    Some(d)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn packs_and_rejects_ambiguous_bases() {
        assert_eq!(pack2bit(b"A"), Some(0));
        assert_eq!(pack2bit(b"T"), Some(3));
        assert_eq!(pack2bit(b"AC"), Some(1));
        assert_eq!(pack2bit(b"ACGTN"), None);
        assert!(pack2bit(&[b'A'; 33]).is_none());
    }

    #[test]
    fn edit_distance_matches_known_values() {
        assert_eq!(bounded_edit_distance(b"ACGT", b"ACGT", 2), Some(0));
        assert_eq!(bounded_edit_distance(b"ACGT", b"ACTT", 2), Some(1));
        // one deletion
        assert_eq!(bounded_edit_distance(b"ACGT", b"AGT", 2), Some(1));
        // one insertion
        assert_eq!(bounded_edit_distance(b"ACGT", b"ACCGT", 2), Some(1));
        // two substitutions
        assert_eq!(bounded_edit_distance(b"ACGT", b"AGGA", 2), Some(2));
        // beyond the cap
        assert_eq!(bounded_edit_distance(b"ACGT", b"TTTT", 2), None);
    }

    #[test]
    fn edit_distance_agrees_with_full_dp() {
        fn full(a: &[u8], b: &[u8]) -> usize {
            let mut d = vec![vec![0usize; b.len() + 1]; a.len() + 1];
            for i in 0..=a.len() {
                d[i][0] = i;
            }
            for j in 0..=b.len() {
                d[0][j] = j;
            }
            for i in 1..=a.len() {
                for j in 1..=b.len() {
                    d[i][j] = (d[i - 1][j - 1] + usize::from(a[i - 1] != b[j - 1]))
                        .min(d[i - 1][j] + 1)
                        .min(d[i][j - 1] + 1);
                }
            }
            d[a.len()][b.len()]
        }

        let alphabet = b"ACGT";
        let mut seed: u64 = 0x2545F491_4F6CDD1D;
        let mut rnd = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for _ in 0..2000 {
            let la = 4 + (rnd() % 13) as usize;
            let lb = 4 + (rnd() % 13) as usize;
            let a: Vec<u8> = (0..la).map(|_| alphabet[(rnd() % 4) as usize]).collect();
            let b: Vec<u8> = (0..lb).map(|_| alphabet[(rnd() % 4) as usize]).collect();
            for k in 0..4 {
                let expect = full(&a, &b);
                let got = bounded_edit_distance(&a, &b, k);
                if expect <= k {
                    assert_eq!(got, Some(expect), "a={:?} b={:?} k={}", a, b, k);
                } else {
                    assert_eq!(got, None, "a={:?} b={:?} k={}", a, b, k);
                }
            }
        }
    }

    #[test]
    fn approx_contains_finds_exact_and_tolerant_hits() {
        // exact occurrence
        assert_eq!(approx_contains(b"AACCGGTTAA", b"CCGG", 0), Some(0));
        // one substitution inside the text
        assert_eq!(approx_contains(b"AACCTGTTAA", b"CCGG", 1), Some(1));
        assert_eq!(approx_contains(b"AACCTGTTAA", b"CCGG", 0), None);
        // one deletion in the text relative to the pattern
        assert_eq!(approx_contains(b"AACGGTTAA", b"CCGG", 1), Some(1));
        // pattern longer than text
        assert_eq!(approx_contains(b"AC", b"ACGT", 2), Some(2));
        assert_eq!(approx_contains(b"AC", b"ACGT", 1), None);
        // empty pattern always matches
        assert_eq!(approx_contains(b"ACGT", b"", 0), Some(0));
    }

    #[test]
    fn approx_contains_agrees_with_brute_force() {
        // Reference: min over all substrings of the full edit distance.
        fn brute(text: &[u8], pat: &[u8]) -> usize {
            fn ed(a: &[u8], b: &[u8]) -> usize {
                let mut d = vec![vec![0usize; b.len() + 1]; a.len() + 1];
                for i in 0..=a.len() {
                    d[i][0] = i;
                }
                for j in 0..=b.len() {
                    d[0][j] = j;
                }
                for i in 1..=a.len() {
                    for j in 1..=b.len() {
                        d[i][j] = (d[i - 1][j - 1] + usize::from(a[i - 1] != b[j - 1]))
                            .min(d[i - 1][j] + 1)
                            .min(d[i][j - 1] + 1);
                    }
                }
                d[a.len()][b.len()]
            }
            let mut best = pat.len();
            for s in 0..=text.len() {
                for e in s..=text.len() {
                    best = best.min(ed(pat, &text[s..e]));
                }
            }
            best
        }

        let alphabet = b"ACGT";
        let mut seed: u64 = 0x5DEE_CE66_D1B2_84A7;
        let mut rnd = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for _ in 0..400 {
            let tl = (rnd() % 18) as usize;
            let pl = 1 + (rnd() % 7) as usize;
            let text: Vec<u8> = (0..tl).map(|_| alphabet[(rnd() % 4) as usize]).collect();
            let pat: Vec<u8> = (0..pl).map(|_| alphabet[(rnd() % 4) as usize]).collect();
            let expect = brute(&text, &pat);
            for k in 0..4usize {
                let got = approx_contains(&text, &pat, k);
                if expect <= k {
                    assert_eq!(got, Some(expect), "text={:?} pat={:?} k={}", text, pat, k);
                } else {
                    assert_eq!(got, None, "text={:?} pat={:?} k={}", text, pat, k);
                }
            }
        }
    }

    /// adapter id i carries label i, i.e. every adapter is its own library
    fn distinct_labels(n: usize) -> Vec<u16> {
        (0..n as u16).collect()
    }

    #[test]
    fn variant_index_resolves_near_matches() {
        let adapters = vec![
            (b"ACGTACGTACGTACGT".to_vec(), 1u16),
            (b"TTTTGGGGCCCCAAAA".to_vec(), 2u16),
        ];
        let labels = distinct_labels(4);
        let idx = VariantIndex::build(&adapters, &labels, 16, 1, 1 << 24).unwrap();
        // exact
        assert_eq!(idx.lookup(b"ACGTACGTACGTACGT"), Some((1, false)));
        assert_eq!(idx.lookup(b"TTTTGGGGCCCCAAAA"), Some((2, false)));
        // one substitution
        assert_eq!(idx.lookup(b"ACGTACGTACGTACGA"), Some((1, false)));
        assert_eq!(idx.lookup(b"TTTTGGGGCCCCAAAC"), Some((2, false)));
        // two substitutions is out of range
        assert_eq!(idx.lookup(b"ACGTACGTACGTACAA"), None);
        // an N cannot be packed
        assert_eq!(idx.lookup(b"ACGTACGTACGTACGN"), None);
    }

    #[test]
    fn variant_index_prefers_the_nearer_adapter() {
        // Two adapters one substitution apart: each exact form must win for itself.
        let adapters = vec![
            (b"AAAAAAAAAAAAAAAA".to_vec(), 1u16),
            (b"AAAAAAAAAAAAAAAC".to_vec(), 2u16),
        ];
        let labels = distinct_labels(4);
        let idx = VariantIndex::build(&adapters, &labels, 16, 1, 1 << 24).unwrap();
        // An exact hit is never ambiguous: distance 0 beats the other's distance 1.
        assert_eq!(idx.lookup(b"AAAAAAAAAAAAAAAA"), Some((1, false)));
        assert_eq!(idx.lookup(b"AAAAAAAAAAAAAAAC"), Some((2, false)));
        // Equidistant from both, and they carry different labels: the earlier adapter
        // wins, but the key is flagged.
        assert_eq!(idx.lookup(b"AAAAAAAAAAAAAAAG"), Some((1, true)));
    }

    #[test]
    fn adapters_sharing_a_label_are_not_ambiguous() {
        // Same library, two adapter spellings: a tie between them changes nothing.
        let adapters = vec![
            (b"AAAAAAAAAAAAAAAA".to_vec(), 1u16),
            (b"AAAAAAAAAAAAAAAC".to_vec(), 2u16),
        ];
        let mut labels = distinct_labels(4);
        labels[1] = 7;
        labels[2] = 7; // both adapters carry label 7
        let idx = VariantIndex::build(&adapters, &labels, 16, 1, 1 << 24).unwrap();
        assert_eq!(idx.lookup(b"AAAAAAAAAAAAAAAG"), Some((1, false)));
        assert_eq!(idx.ambiguous_entries(), 0);
    }

    #[test]
    fn ambiguity_needs_equal_distance() {
        // d(x, A) = 0 and d(x, B) = 1 is not a tie, even with different labels.
        let adapters = vec![
            (b"ACGTACGTACGTACGT".to_vec(), 1u16),
            (b"ACGTACGTACGTACGA".to_vec(), 2u16),
        ];
        let labels = distinct_labels(4);
        let idx = VariantIndex::build(&adapters, &labels, 16, 1, 1 << 24).unwrap();
        assert_eq!(idx.lookup(b"ACGTACGTACGTACGT"), Some((1, false)));
        assert_eq!(idx.lookup(b"ACGTACGTACGTACGA"), Some((2, false)));
        // equidistant from both -> tie
        assert_eq!(idx.lookup(b"ACGTACGTACGTACGC"), Some((1, true)));
    }

    #[test]
    fn variant_index_counts_are_exact() {
        let adapters = vec![(b"ACGTACGTACGTACGT".to_vec(), 1u16)];
        let labels = distinct_labels(4);
        let idx = VariantIndex::build(&adapters, &labels, 16, 1, 1 << 24).unwrap();
        // 1 exact + 16 positions * 3 alternatives
        assert_eq!(idx.entries(), 49);
        assert_eq!(idx.ambiguous_entries(), 0);
        let idx2 = VariantIndex::build(&adapters, &labels, 16, 2, 1 << 24).unwrap();
        // + C(16,2) * 9
        assert_eq!(idx2.entries(), 49 + 120 * 9);
    }

    #[test]
    fn variant_index_respects_the_budget() {
        let adapters = vec![(b"ACGTACGTACGTACGT".to_vec(), 1u16)];
        let labels = distinct_labels(4);
        assert!(VariantIndex::build(&adapters, &labels, 16, 3, 16).is_none());
    }
}
