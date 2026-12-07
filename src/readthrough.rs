//! Short 3' read-through inferred from both mates of one physical fragment.
fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => 0,
    }
}

fn supported_insert(a: &[u8], b: &[u8]) -> bool {
    // Two separated anchors avoid a full alignment at unrelated offsets.
    let anchor = |start: usize| {
        a[start..start + 12]
            .iter()
            .enumerate()
            .filter(|&(j, &x)| {
                complement(b[b.len() - 1 - start - j]) == x
                    && matches!(x, b'A' | b'C' | b'G' | b'T')
            })
            .count()
            >= 9
    };
    if !anchor(0) && !anchor(a.len() / 2) {
        return false;
    }
    let budget = (a.len() / 8).min(20);
    let mut errors = 0;
    let mut bases = 0u8;
    for (&x, &y) in a.iter().zip(b.iter().rev()) {
        if x != complement(y) || !matches!(x, b'A' | b'C' | b'G' | b'T') {
            errors += 1;
            if errors > budget {
                return false;
            }
        } else {
            bases |= 1 << ((x >> 1) & 3);
        }
    }
    bases.count_ones() >= 3
}

/// Require a unique insert length and adapter support on both visible tails.
/// A clean fully overlapping pair also supplies a candidate boundary.
pub fn boundary(
    a: &[u8],
    b: &[u8],
    max_tail: usize,
    adapters: &[Option<Vec<u8>>],
) -> Option<usize> {
    let short = a.len().min(b.len());
    let min_insert = a.len().max(b.len()).saturating_sub(max_tail).max(24);
    let mut found = None;
    for n in min_insert..=short {
        if !supported_insert(&a[..n], &b[..n]) {
            continue;
        }
        let mismatches = |tail: &[u8]| {
            if tail.is_empty() {
                return 0;
            }
            adapters
                .iter()
                .flatten()
                .filter_map(|adapter| adapter.get(..tail.len()))
                .map(|prefix| prefix.iter().zip(tail).filter(|(x, y)| x != y).count())
                .min()
                .unwrap_or(tail.len())
        };
        let visible = a.len() + b.len() - 2 * n;
        let allowed = if visible < 2 { 0 } else { 1 + visible / 8 };
        if mismatches(&a[n..]) + mismatches(&b[n..]) <= allowed {
            if found.is_some() {
                return None;
            }
            found = Some(n);
        }
    }
    found
}

#[cfg(test)]
mod tests {
    use super::*;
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
}
