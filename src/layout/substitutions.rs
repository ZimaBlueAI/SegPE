//! Index all one-substitution neighbors of literal fixed-width R1 prefixes.
//! Keep every reference row, including ties needed by the likelihood scorer.
use super::Sample;

pub(super) struct Index {
    width: usize,
    rows: Vec<(u64, usize)>,
}

pub(super) fn pack(masks: &[u8]) -> Option<u64> {
    masks.iter().try_fold(0u64, |key, &base| {
        base.is_power_of_two()
            .then(|| (key << 2) | u64::from(base.trailing_zeros()))
    })
}

impl Index {
    pub fn build(width: usize, table: &[Sample]) -> Option<Self> {
        // A one-base prefix with one mismatch provides no evidence in layout.
        let count = table.len().checked_mul(width)?.checked_mul(3)?;
        if !(2..=32).contains(&width) || count > 262_144 {
            return None;
        }
        let mut rows = Vec::with_capacity(count);
        for (i, sample) in table.iter().enumerate() {
            let code = pack(&sample.parts[0])?;
            for pos in 0..width {
                for change in 1..=3 {
                    rows.push((code ^ (change << (2 * pos)), i));
                }
            }
        }
        rows.sort_unstable();
        Some(Self { width, rows })
    }

    pub fn lookup(&self, seq: &[u8]) -> Option<&[(u64, usize)]> {
        let key = pack(seq.get(..self.width)?)?;
        let start = self.rows.partition_point(|&(k, _)| k < key);
        let tail = &self.rows[start..];
        let n = tail.iter().take_while(|&&(k, _)| k == key).count();
        Some(&tail[..n])
    }

    /// A one-substitution correction sphere is safe from other sample labels
    /// when their centers are at least three bases apart. With four letters,
    /// centers at distance 0, 1 or 2 always have a common one-edit neighbor.
    pub fn retain_isolated(&mut self, table: &[Sample]) {
        let mut isolated = vec![true; table.len()];
        for group in self.rows.chunk_by(|a, b| a.0 == b.0) {
            let first = &table[group[0].1].name;
            if group.iter().skip(1).any(|&(_, i)| table[i].name != *first) {
                for &(_, i) in group {
                    isolated[i] = false;
                }
            }
        }
        self.rows.retain(|&(_, i)| isolated[i]);
    }

    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn local_radius_agrees_with_cross_sample_hamming_distance() {
        for step in [1, 2, 7, 13, 31, 63] {
            let table: Vec<_> = (0..64)
                .step_by(step)
                .enumerate()
                .map(|(i, key)| {
                    let mut parts: [Vec<u8>; 6] = Default::default();
                    parts[0] = (0..3).rev().map(|j| 1 << ((key >> (2 * j)) & 3)).collect();
                    Sample {
                        name: (i / 2).to_string(),
                        parts,
                    }
                })
                .collect();
            let mut ix = Index::build(3, &table).unwrap();
            ix.retain_isolated(&table);
            let distance = |a: &[u8], b: &[u8]| a.iter().zip(b).filter(|(x, y)| x != y).count();
            for key in 0..64 {
                let obs: Vec<_> = (0..3).rev().map(|j| 1 << ((key >> (2 * j)) & 3)).collect();
                let expected: Vec<_> = table
                    .iter()
                    .enumerate()
                    .filter(|(_, s)| {
                        distance(&obs, &s.parts[0]) == 1
                            && table.iter().all(|t| {
                                s.name == t.name || distance(&s.parts[0], &t.parts[0]) >= 3
                            })
                    })
                    .map(|(i, _)| i)
                    .collect();
                assert_eq!(
                    ix.lookup(&obs)
                        .unwrap()
                        .iter()
                        .map(|x| x.1)
                        .collect::<Vec<_>>(),
                    expected
                );
            }
        }
    }

    #[test]
    fn one_edit_returns_every_row_in_sample_order() {
        let table: Vec<_> = [[1, 1, 1], [1, 2, 2], [1, 1, 1], [8, 8, 8]]
            .iter()
            .enumerate()
            .map(|(i, p)| {
                let mut parts: [Vec<u8>; 6] = Default::default();
                parts[0] = p.to_vec();
                Sample {
                    name: i.to_string(),
                    parts,
                }
            })
            .collect();
        let ix = Index::build(3, &table).unwrap();
        for a in [1, 2, 4, 8] {
            for b in [1, 2, 4, 8] {
                for c in [1, 2, 4, 8] {
                    let query = [a, b, c];
                    let expected: Vec<_> = table
                        .iter()
                        .enumerate()
                        .filter(|(_, s)| {
                            s.parts[0]
                                .iter()
                                .zip(&query)
                                .filter(|(x, y)| x != y)
                                .count()
                                == 1
                        })
                        .map(|(i, _)| i)
                        .collect();
                    let actual: Vec<_> = ix.lookup(&query).unwrap().iter().map(|r| r.1).collect();
                    assert_eq!(actual, expected);
                }
            }
        }
        assert!(ix.lookup(&[1, 2]).is_none());
        assert!(ix.lookup(&[1, 15, 8]).is_none());
    }
}
