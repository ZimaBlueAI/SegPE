use super::{substitutions::pack, HashMap, Sample};

/// Canonical I1/I2 pairs with fixed lengths and no inline sample barcodes.
pub(super) struct ExactPairs {
    widths: (usize, usize),
    rows: HashMap<(u64, u64), (usize, bool)>,
}

impl ExactPairs {
    pub(super) fn build(table: &[Sample]) -> Option<Self> {
        let first = table.first()?;
        let widths = (first.parts[4].len(), first.parts[5].len());
        if !(1..=32).contains(&widths.0) || !(1..=32).contains(&widths.1) {
            return None;
        }
        let mut rows = HashMap::with_capacity(table.len());
        for (i, sample) in table.iter().enumerate() {
            let (i1, i2) = (&sample.parts[4], &sample.parts[5]);
            if sample.parts[..4].iter().any(|part| !part.is_empty())
                || (i1.len(), i2.len()) != widths
            {
                return None;
            }
            let entry = rows.entry((pack(i1)?, pack(i2)?)).or_insert((i, false));
            entry.1 |= table[entry.0].name != sample.name;
        }
        Some(Self { widths, rows })
    }

    /// An outer None sends reduced-alphabet observations to the layout scorer.
    pub(super) fn lookup(&self, i1: &[u8], i2: &[u8]) -> Option<Option<(usize, bool)>> {
        if (i1.len(), i2.len()) != self.widths {
            return Some(None);
        }
        Some(self.rows.get(&(pack(i1)?, pack(i2)?)).copied())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample(name: &str, i1: &[u8], i2: &[u8]) -> Sample {
        let mut parts: [Vec<u8>; 6] = Default::default();
        parts[4] = i1.to_vec();
        parts[5] = i2.to_vec();
        Sample {
            name: name.to_string(),
            parts,
        }
    }

    #[test]
    fn resolves_complete_index_pairs_and_retains_ties() {
        let table = [
            sample("A", &[1, 2], &[4]),
            sample("A", &[1, 2], &[4]),
            sample("B", &[2, 2], &[1]),
            sample("C", &[2, 2], &[1]),
        ];
        let pairs = ExactPairs::build(&table).unwrap();
        assert_eq!(pairs.lookup(&[1, 2], &[4]), Some(Some((0, false))));
        assert_eq!(pairs.lookup(&[2, 2], &[1]), Some(Some((2, true))));
        assert_eq!(pairs.lookup(&[1, 2], &[1]), Some(None));
        assert_eq!(pairs.lookup(&[1], &[4]), Some(None));
        assert_eq!(pairs.lookup(&[5, 2], &[4]), None);
    }

    #[test]
    fn falls_back_for_mixed_or_nonliteral_panels() {
        for (i1, i2) in [(&[1u8, 2][..], &[1u8][..]), (&[5], &[1]), (&[1], &[])] {
            assert!(ExactPairs::build(&[sample("A", &[1], &[1]), sample("B", i1, i2)]).is_none());
        }
        let mut mixed = sample("A", &[1], &[1]);
        mixed.parts[1].push(1);
        assert!(ExactPairs::build(&[mixed]).is_none());
    }
}
