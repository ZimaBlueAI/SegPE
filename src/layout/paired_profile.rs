//! Calibrated likelihoods of valid pairs versus unregistered pairs and unrelated ends.
use super::{bad, r1_profile::read_scores, Read, Sample, Stream};
use std::{
    collections::{HashMap, HashSet},
    io,
};

struct End {
    words: Vec<[u8; 8]>,
    emissions: [(f64, f64); 94],
    values: Vec<f64>,
}

impl End {
    fn update(&mut self, read: &Read) -> Option<()> {
        let bases = read.seq.get(..8)?;
        let quality = read.qual.get(..8)?;
        let mut increments = [0.0; 8];
        let mut exact = 0.0;
        for i in 0..8 {
            if !matches!(bases[i], 1 | 2 | 4 | 8) {
                return None;
            }
            let (matched, delta) = self
                .emissions
                .get(usize::from(quality[i].checked_sub(33)?))?;
            exact += matched;
            increments[i] = *delta;
        }
        for (word, value) in self.words.iter().zip(&mut self.values) {
            *value = exact;
            for i in 0..8 {
                if word[i] != bases[i] {
                    *value += increments[i];
                }
            }
        }
        Some(())
    }
}

pub(super) struct Panel {
    ends: [End; 2],
    rows: Vec<(usize, usize)>,
    allowed: HashSet<(usize, usize)>,
    right_order: Vec<usize>,
    threshold: f64,
}

impl Panel {
    pub(super) fn build(
        samples: &[Sample],
        streams: &[Stream],
        profiles: [&str; 2],
        cohort: &str,
        ratio: f64,
    ) -> io::Result<Self> {
        if !ratio.is_finite() || ratio <= 0.0 || samples.is_empty() {
            return Err(bad(
                "paired profiles require a positive finite ratio and a nonempty sample sheet",
            ));
        }
        for source in 0..2 {
            let mut matches = streams.iter().filter(|s| s.source == source);
            if !matches.next().is_some_and(|s| {
                b"ACGT"
                    .iter()
                    .enumerate()
                    .all(|(i, b)| s.alphabet[*b as usize] == 1 << if s.reverse { 3 - i } else { i })
            }) || matches.next().is_some()
            {
                return Err(bad(
                    "paired profiles require one four-base R1 stream and one four-base R2 stream",
                ));
            }
        }
        let make = |profile| -> io::Result<End> {
            Ok(End {
                words: Vec::new(),
                emissions: read_scores(profile, cohort)?,
                values: Vec::new(),
            })
        };
        let mut ends = [make(profiles[0])?, make(profiles[1])?];
        let mut labels = HashSet::new();
        let mut indices = [HashMap::new(), HashMap::new()];
        let mut rows = Vec::with_capacity(samples.len());
        let mut allowed = HashSet::new();
        for sample in samples {
            if !labels.insert(&sample.name)
                || [1, 3, 4, 5].iter().any(|&p| !sample.parts[p].is_empty())
            {
                return Err(bad(
                    "paired profiles require distinct samples with two 8-base prefixes only",
                ));
            }
            let mut pair = [0; 2];
            for (i, end) in ends.iter_mut().enumerate() {
                let word: [u8; 8] = sample.parts[i * 2]
                    .as_slice()
                    .try_into()
                    .map_err(|_| bad("paired profile prefix length must be eight"))?;
                if !word.iter().all(|b| matches!(b, 1 | 2 | 4 | 8)) {
                    return Err(bad("paired profiles require unambiguous reference bases"));
                }
                pair[i] = *indices[i].entry(word).or_insert_with(|| {
                    let index = end.words.len();
                    end.words.push(word);
                    end.values.push(0.0);
                    index
                });
            }
            let row = (pair[0], pair[1]);
            if !allowed.insert(row) {
                return Err(bad("duplicate index pair"));
            }
            rows.push(row);
        }
        let right_order = (0..ends[1].words.len()).collect();
        Ok(Self {
            ends,
            rows,
            allowed,
            right_order,
            threshold: ratio.ln(),
        })
    }

    pub(super) fn classify(&mut self, reads: &[Read; 4]) -> Option<(usize, bool)> {
        self.ends[0].update(&reads[0])?;
        self.ends[1].update(&reads[1])?;
        let left = &self.ends[0].values;
        let right = &self.ends[1].values;
        let mut best = f64::NEG_INFINITY;
        let mut second = f64::NEG_INFINITY;
        let mut winner = 0;
        for (i, &(a, b)) in self.rows.iter().enumerate() {
            let score = left[a] + right[b];
            if score > best {
                second = best;
                best = score;
                winner = i;
            } else {
                second = second.max(score);
            }
        }
        // A uniform unrelated end has log likelihood ratio zero. Also test any
        // unused combination. For each left word only its best unused partner is needed.
        let mut background = left.iter().chain(right).copied().fold(0.0, f64::max);
        self.right_order
            .sort_unstable_by(|&a, &b| right[b].total_cmp(&right[a]));
        for (a, &score) in left.iter().enumerate() {
            if score + right[self.right_order[0]] <= background {
                continue;
            }
            if let Some(&b) = self
                .right_order
                .iter()
                .find(|&&b| !self.allowed.contains(&(a, b)))
            {
                background = background.max(score + right[b]);
            }
        }
        (best - background >= self.threshold).then_some((winner, (best - second).abs() <= 1e-10))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn sample(name: &str, l: u8, r: u8) -> Sample {
        let mut parts: [Vec<u8>; 6] = Default::default();
        parts[0] = vec![l; 8];
        parts[2] = vec![r; 8];
        Sample {
            name: name.into(),
            parts,
        }
    }
    #[test]
    fn rejects_unregistered_pair_even_if_both_ends_are_exact() {
        let streams = [0, 1].map(|source| Stream {
            source,
            reverse: false,
            path: Default::default(),
            alphabet: super::super::symbol_map("IUPAC").unwrap(),
            map: None,
        });
        let profile = "segpe-r1-error-profile-v1\tcal\n30\t1\t1000";
        let mut panel = Panel::build(
            &[sample("a", 1, 1), sample("b", 2, 2)],
            &streams,
            [profile; 2],
            "cal",
            0.03,
        )
        .unwrap();
        let mut reads: [Read; 4] = Default::default();
        for read in &mut reads[..2] {
            read.seq = vec![1; 8];
            read.qual = b"????????".to_vec();
        }
        assert_eq!(panel.classify(&reads), Some((0, false)));
        reads[1].seq = vec![2; 8];
        assert_eq!(panel.classify(&reads), None);
        reads[1].seq = vec![15; 8];
        assert_eq!(panel.classify(&reads), None);
        assert!(Panel::build(
            &[sample("a", 1, 1), sample("b", 1, 1)],
            &streams,
            [profile; 2],
            "cal",
            0.03
        )
        .is_err());
    }
}
