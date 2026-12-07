//! A local mixture of labelled reference haplotypes and negative controls.
//! Under independent Phred errors, the ratio of a one-substitution likelihood
//! to the exact likelihood is e / (3 * (1-e)) at the differing position.
use super::{bad, mask, quality::error_probability, substitutions::pack, Sample};
use std::{collections::HashMap, fs, io, path::Path};

#[derive(Default)]
struct Word {
    sources: Vec<(usize, usize, f64)>,
    negative: f64,
    neighbor_negative: Vec<f64>,
}

pub(super) struct Model {
    width: usize,
    words: HashMap<u64, Word>,
    odds: [f64; 94],
    threshold: f64,
}

impl Model {
    pub fn load(path: &Path, cohort: &str, table: &[Sample], threshold: f64) -> io::Result<Self> {
        let width = table[0].parts[0].len();
        if !(2..=32).contains(&width)
            || table.len() > 262144 / (3 * width)
            || !(0.5..=1.).contains(&threshold)
        {
            return Err(bad(
                "background model requires 2-32 nt indexed barcodes and a probability in [0.5,1]",
            ));
        }
        let mut refs: HashMap<u64, (usize, &str)> = HashMap::new();
        let mut labels = HashMap::new();
        for (i, s) in table.iter().enumerate() {
            let id = *labels.entry(s.name.as_str()).or_insert(i);
            refs.insert(pack(&s.parts[0]).unwrap(), (id, &s.name));
        }
        let raw = fs::read_to_string(path)?;
        let mut lines = raw.lines();
        if lines.next().and_then(|s| s.split_once('\t'))
            != Some(("segpe-barcode-background-v1", cohort))
        {
            return Err(bad("barcode background format or cohort differs"));
        }
        let mut words: HashMap<u64, Word> = HashMap::new();
        let mut negatives = HashMap::new();
        for line in lines {
            let mut f = line.split('\t');
            let (Some(kind), Some(name), Some(seq), Some(n), None) =
                (f.next(), f.next(), f.next(), f.next(), f.next())
            else {
                return Err(bad("invalid background row"));
            };
            if seq.len() != width || !seq.bytes().all(|b| b"ACGT".contains(&b)) {
                return Err(bad("invalid background sequence"));
            }
            let key = pack(&seq.bytes().map(mask).collect::<Vec<_>>()).unwrap();
            let count = n
                .parse::<u32>()
                .ok()
                .filter(|v| *v > 0)
                .ok_or_else(|| bad("invalid background count"))? as f64;
            match kind {
                "sample" => {
                    let (id, label) = refs
                        .remove(&key)
                        .ok_or_else(|| bad("unrecognized or duplicate background reference"))?;
                    if label != name {
                        return Err(bad("background sample mismatch"));
                    }
                    words
                        .entry(key)
                        .or_default()
                        .sources
                        .push((id, width, count));
                    for pos in 0..width {
                        for delta in 1..=3 {
                            let other = key ^ (delta << (2 * (width - 1 - pos)));
                            words
                                .entry(other)
                                .or_default()
                                .sources
                                .push((id, pos, count));
                        }
                    }
                }
                "unknown" if name == "." && negatives.insert(key, count).is_none() => {}
                _ => return Err(bad("invalid or duplicate background entry")),
            }
        }
        if !refs.is_empty() || negatives.is_empty() {
            return Err(bad("incomplete background model"));
        }
        for (&key, word) in &mut words {
            word.sources.sort_unstable_by_key(|v| v.0);
            word.negative = negatives.get(&key).copied().unwrap_or(0.) + 0.5;
            word.neighbor_negative = (0..width)
                .map(|pos| {
                    (1..=3)
                        .map(|delta| {
                            negatives
                                .get(&(key ^ (delta << (2 * (width - 1 - pos)))))
                                .copied()
                                .unwrap_or(0.)
                        })
                        .sum()
                })
                .collect();
        }
        let odds = std::array::from_fn(|q| {
            let e = error_probability(q);
            e / (3. * (1. - e))
        });
        Ok(Self {
            width,
            words,
            odds,
            threshold,
        })
    }

    pub fn classify(&self, seq: &[u8], qual: &[u8]) -> Option<usize> {
        let word = self.words.get(&pack(seq.get(..self.width)?)?)?;
        let mut ratio = [1.; 33]; // index width denotes the exact reference
        let mut total = word.negative;
        for (pos, &n) in word.neighbor_negative.iter().enumerate() {
            ratio[pos] = self.odds[(qual[pos] - 33) as usize];
            total += n * ratio[pos];
        }
        let mut best = 0.;
        let mut winner = None;
        for sample in word.sources.chunk_by(|a, b| a.0 == b.0) {
            let weight = sample
                .iter()
                .map(|&(_, pos, n)| n * ratio[pos])
                .sum::<f64>();
            total += weight;
            if weight > best {
                best = weight;
                winner = Some(sample[0].0);
            } else if weight == best {
                winner = None;
            }
        }
        winner.filter(|_| best >= self.threshold * total)
    }
}
