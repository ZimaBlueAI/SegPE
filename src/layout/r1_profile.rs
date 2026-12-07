//! Exhaustive sample likelihoods for a single, calibrated eight-base R1 index.
use super::{bad, quality::error_probability, Sample, Stream};
use std::{collections::HashSet, io};

pub(super) struct Panel {
    count: usize,
    masks: [Vec<u8>; 2],
    // log P(observed|reference) relative to a uniform unknown, plus mismatch increment.
    scores: [(f64, f64); 94],
    background: f64,
    runner: f64,
}

fn word(seq: &[u8]) -> Option<u8> {
    let mut word = 0;
    for (i, &base) in seq.iter().enumerate() {
        if !matches!(base, 1 | 2 | 4 | 8) {
            return None;
        }
        word |= (base.trailing_zeros() as u8) << (2 * i);
    }
    Some(word)
}

pub(super) fn read_scores(text: &str, cohort: &str) -> io::Result<[(f64, f64); 94]> {
    let mut lines = text.lines();
    if cohort.is_empty()
        || lines.next().and_then(|s| s.split_once('\t'))
            != Some(("segpe-r1-error-profile-v1", cohort))
    {
        return Err(bad("R1 error profile format or cohort differs"));
    }
    let mut counts = [None; 94];
    for line in lines {
        let mut f = line.split('\t');
        let q = f
            .next()
            .and_then(|s| s.parse::<usize>().ok())
            .filter(|&q| q < 94);
        let errors = f.next().and_then(|s| s.parse::<u32>().ok());
        let trials = f.next().and_then(|s| s.parse::<u32>().ok());
        let (Some(q), Some(errors), Some(trials), None) = (q, errors, trials, f.next()) else {
            return Err(bad(
                "expected Phred, substitutions, total observations in R1 error profile",
            ));
        };
        if trials == 0 || errors > trials || counts[q].replace((errors, trials)).is_some() {
            return Err(bad("invalid or duplicate Phred counts in R1 error profile"));
        }
    }
    if counts.iter().all(Option::is_none) {
        return Err(bad("empty R1 error profile"));
    }
    Ok(std::array::from_fn(|q| {
        let prior = error_probability(q);
        let (errors, trials) = counts[q].unwrap_or((0, 0));
        let error = (f64::from(errors) + 32. * prior) / (f64::from(trials) + 32.);
        ((4. * (1. - error)).ln(), (error / (3. * (1. - error))).ln())
    }))
}

impl Panel {
    pub fn build(
        table: &[Sample],
        streams: &[Stream],
        text: &str,
        cohort: &str,
        background: f64,
        runner: f64,
    ) -> io::Result<Self> {
        if !background.is_finite() || !runner.is_finite() || background <= 1. || runner <= 1. {
            return Err(bad(
                "R1 background and runner-up likelihood ratios must exceed one",
            ));
        }
        let mut r1 = streams.iter().filter(|s| s.source == 0);
        let valid_stream = r1.next().is_some_and(|s| {
            b"ACGT"
                .iter()
                .enumerate()
                .all(|(i, b)| s.alphabet[*b as usize] == 1 << if s.reverse { 3 - i } else { i })
        });
        let mut labels = HashSet::new();
        let mut refs = HashSet::new();
        if !valid_stream
            || r1.next().is_some()
            || table.is_empty()
            || table.iter().any(|s| {
                s.parts[0].len() != 8
                    || !s.parts[0].iter().all(|b| b.is_power_of_two())
                    || s.parts[1..].iter().any(|p| !p.is_empty())
                    || !labels.insert(&s.name)
                    || !refs.insert(&s.parts[0])
            })
        {
            return Err(bad("R1 error profile requires one four-base R1 stream and distinct eight-base R1 prefixes, one per sample"));
        }
        let scores = read_scores(text, cohort)?;
        let count = table.len();
        // Each possible four-base word indexes a contiguous vector, one four-bit mismatch mask per sample.
        let masks = std::array::from_fn(|half| {
            let reference: Vec<u8> = table
                .iter()
                .map(|s| word(&s.parts[0][4 * half..4 * half + 4]).unwrap())
                .collect();
            let mut masks = Vec::with_capacity(256 * count);
            for observed in 0..=255u8 {
                for &r in &reference {
                    let diff = observed ^ r;
                    let mask = (0..4).fold(0, |bits, p| {
                        bits | (u8::from(diff >> (2 * p) & 3 != 0) << p)
                    });
                    masks.push(mask);
                }
            }
            masks
        });
        Ok(Self {
            count,
            masks,
            scores,
            background: background.ln(),
            runner: runner.ln(),
        })
    }

    pub fn classify(&self, seq: &[u8], qual: &[u8]) -> Option<usize> {
        let words = [word(seq.get(..4)?)?, word(seq.get(4..8)?)?];
        let mut sums = [[0.; 16]; 2];
        let mut exact = 0.;
        for (pos, &ascii) in qual.get(..8)?.iter().enumerate() {
            let &(matched, increment) = self.scores.get(usize::from(ascii.checked_sub(33)?))?;
            exact += matched;
            let first = 1 << (pos % 4);
            let sum = &mut sums[pos / 4];
            for i in 0..first {
                sum[first + i] = sum[i] + increment;
            }
        }
        let rows = |half: usize| {
            let start = usize::from(words[half]) * self.count;
            &self.masks[half][start..start + self.count]
        };
        let mut best = f64::NEG_INFINITY;
        let mut second = f64::NEG_INFINITY;
        let mut winner = 0;
        for (i, (&a, &b)) in rows(0).iter().zip(rows(1)).enumerate() {
            let value = sums[0][a as usize] + sums[1][b as usize];
            if value > best {
                second = best;
                best = value;
                winner = i;
            } else if value > second {
                second = value;
            }
        }
        (exact + best >= self.background && best - second >= self.runner).then_some(winner)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn calibrated_likelihood_can_outweigh_an_exact_but_unreliable_letter() {
        fn sample(name: &str, seq: &[u8]) -> Sample {
            let mut parts: [Vec<u8>; 6] = Default::default();
            parts[0] = seq.to_vec();
            Sample {
                name: name.to_owned(),
                parts,
            }
        }
        let streams = [Stream {
            source: 0,
            reverse: false,
            path: Default::default(),
            alphabet: super::super::symbol_map("IUPAC").unwrap(),
            map: None,
        }];
        let refs = [sample("A", &[1; 8]), sample("B", &[2, 1, 1, 1, 1, 1, 1, 1])];
        let panel = Panel::build(
            &refs,
            &streams,
            "segpe-r1-error-profile-v1\tt\n0\t3000\t3000",
            "t",
            64.,
            8.,
        )
        .unwrap();
        assert_eq!(panel.classify(&[1; 8], b"IIIIIIII"), Some(0));
        assert_eq!(panel.classify(&[1; 8], b"!IIIIIII"), Some(1));
        assert_eq!(panel.classify(&[4, 1, 1, 1, 1, 1, 1, 1], b"!IIIIIII"), None);
        assert_eq!(panel.classify(&[15; 8], b"IIIIIIII"), None);
        assert_eq!(panel.classify(&[1; 7], b"IIIIIII"), None);
        assert_eq!(panel.classify(&[1; 8], b"IIIIIII"), None);
    }
    #[test]
    fn empirical_counts_require_matching_controls() {
        let header = "segpe-r1-error-profile-v1\tfixture\n";
        for row in ["", "0\t3\t2", "94\t0\t1", "1\t0\t2\n1\t0\t3"] {
            assert!(read_scores(&format!("{header}{row}"), "fixture").is_err());
        }
        assert!(read_scores(&format!("{header}0\t3\t3"), "other").is_err());
        let profile = read_scores(&format!("{header}0\t3000\t3000"), "fixture").unwrap();
        assert!(profile[0].1 > 0.);
        assert!(profile[30].1 < 0.);
    }
}
