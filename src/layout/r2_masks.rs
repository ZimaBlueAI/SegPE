use super::{bad, Sample};
use std::collections::{HashMap, HashSet};
use std::io;

/// Compare only the registered R2s paired with an exactly matching R1.
pub(super) struct Index<'a> {
    r1_width: usize,
    r2_width: usize,
    masks: HashSet<u64>,
    by_r1: HashMap<&'a [u8], Vec<(usize, &'a [u8])>>,
    alternative_r2: Vec<&'a [u8]>,
}

impl<'a> Index<'a> {
    pub(super) fn build(
        table: &'a [Sample],
        contents: &str,
        reject_unused: bool,
    ) -> io::Result<Self> {
        let first = table.first().ok_or_else(|| bad("empty barcode table"))?;
        let r1_width = first.parts[0].len();
        let r2_width = first.parts[2].len();
        if r1_width == 0 || !(1..=64).contains(&r2_width) {
            return Err(bad(
                "R2 substitution masks need an R1 prefix and an R2 prefix of 1–64 bases",
            ));
        }
        let mut by_r1 = HashMap::<&[u8], Vec<(usize, &[u8])>>::new();
        for (row, sample) in table.iter().enumerate() {
            let p = &sample.parts;
            if p[0].len() != r1_width
                || p[2].len() != r2_width
                || [1, 3, 4, 5].iter().any(|&i| !p[i].is_empty())
                || !p[0].iter().chain(&p[2]).all(|b| b.is_power_of_two())
            {
                return Err(bad(
                    "R2 substitution masks require fixed-width literal R1/R2 prefixes only",
                ));
            }
            by_r1.entry(&p[0]).or_default().push((row, &p[2]));
        }
        let mut masks = HashSet::new();
        for line in contents
            .lines()
            .map(str::trim)
            .filter(|s| !s.is_empty() && !s.starts_with('#'))
        {
            if line.len() != r2_width || !line.bytes().all(|c| matches!(c, b'0' | b'1')) {
                return Err(bad(
                    "each R2 mask needs one 0 or 1 for every R2 barcode cycle",
                ));
            }
            masks.insert(
                line.bytes()
                    .fold(0, |bits, c| (bits << 1) | u64::from(c == b'1')),
            );
        }
        if !masks.contains(&0) {
            return Err(bad("include the all-zero R2 mask for exact observations"));
        }
        Ok(Self {
            alternative_r2: if reject_unused {
                table
                    .iter()
                    .map(|s| s.parts[2].as_slice())
                    .collect::<HashSet<_>>()
                    .into_iter()
                    .collect()
            } else {
                Vec::new()
            },
            r1_width,
            r2_width,
            by_r1,
            masks,
        })
    }

    pub(super) fn lookup(&self, r1: &[u8], r2: &[u8]) -> Option<(usize, bool)> {
        let rows = self.by_r1.get(r1.get(..self.r1_width)?)?;
        let seq = r2.get(..self.r2_width)?;
        if !seq.iter().all(|b| b.is_power_of_two()) {
            return None;
        }
        let compatible = |reference: &[u8]| {
            let diff = seq
                .iter()
                .zip(reference)
                .fold(0, |bits, (a, b)| (bits << 1) | u64::from(a != b));
            self.masks.contains(&diff)
        };
        let mut chosen = None;
        for &(row, reference) in rows {
            if compatible(reference) {
                if let Some((previous, _)) = chosen {
                    return Some((previous, true));
                }
                chosen = Some((row, reference));
            }
        }
        chosen.map(|(row, reference)| {
            let ambiguous = self
                .alternative_r2
                .iter()
                .any(|&other| other != reference && compatible(other));
            (row, ambiguous)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn sample(name: &str, second: Vec<u8>) -> Sample {
        let mut parts: [Vec<u8>; 6] = Default::default();
        parts[0] = vec![1, 2];
        parts[2] = second;
        Sample {
            name: name.into(),
            parts,
        }
    }
    #[test]
    fn observes_exact_anchor_shape_and_ambiguity() {
        let table = [sample("a", vec![1, 1, 1]), sample("b", vec![2, 2, 2])];
        let model = Index::build(&table, "000\n101\n010", false).unwrap();
        assert_eq!(model.lookup(&[1, 2], &[4, 1, 4]), Some((0, false)));
        assert_eq!(model.lookup(&[1, 2], &[2, 1, 2]), Some((0, true)));
        assert_eq!(model.lookup(&[1, 2], &[1, 1, 1]), Some((0, false)));
        assert_eq!(model.lookup(&[1, 2], &[1, 1, 3]), None);
        assert_eq!(model.lookup(&[2, 2], &[1, 1, 1]), None);
        assert_eq!(model.lookup(&[1, 2], &[1, 1]), None);
        assert!(Index::build(&table, "101", false).is_err());
        assert!(Index::build(&table, "000\n2", false).is_err());
    }
    #[test]
    fn accepts_exact_anchor_only_when_unused_pair_is_incompatible() {
        let mut table = [sample("A", vec![1, 1, 1]), sample("B", vec![2, 1, 1])];
        table[1].parts[0] = vec![2, 2];
        let plain = Index::build(&table, "000\n100", false).unwrap();
        let conservative = Index::build(&table, "000\n100", true).unwrap();
        assert_eq!(plain.lookup(&[1, 2], &[1, 1, 1]), Some((0, false)));
        assert_eq!(conservative.lookup(&[1, 2], &[1, 1, 1]), Some((0, true)));
    }
}
