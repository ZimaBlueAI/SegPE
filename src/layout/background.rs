//! A local mixture of labelled reference haplotypes and negative controls.
//! Under independent Phred errors, the ratio of a one-substitution likelihood
//! to the exact likelihood is e / (3 * (1-e)) at the differing position.
use super::{bad, confirm, mask, quality::error_probability, substitutions::pack, Sample};
use std::{collections::HashMap, fs, io, io::BufRead, path::Path};

#[derive(Default)]
struct Word {
    sources: Vec<(usize, usize, f64)>,
    negative: f64,
    neighbor_negative: Vec<f64>,
}

pub(super) struct Model {
    width: usize,
    words: HashMap<u64, Word>,
    pooled: Option<super::pooled::Model>,
    odds: [f64; 94],
    threshold: f64,
}

impl Model {
    pub fn load(path: &Path, cohort: &str, table: &[Sample], threshold: f64, pooled_noise: Option<f64>, bound: bool) -> io::Result<Self> {
        let width = table[0].parts[0].len();
        if !(2..=32).contains(&width)
            || table.len() > 262144 / (3 * width)
            || !(0.5..=1.).contains(&threshold)
        {
            return Err(bad(
                "background model requires 2-32 nt indexed barcodes and a probability in [0.5,1]",
            ));
        }
        if pooled_noise.is_some_and(|p| width != 8 || !(p > 0. && p < 1.)) {
            return Err(bad("--pooled-noise requires 8 nt R1 barcodes and a noise fraction between 0 and 1"));
        }
        let mut counts = Vec::new();
        let mut refs: HashMap<u64, (usize, &str)> = HashMap::new();
        let mut labels = HashMap::new();
        for (i, s) in table.iter().enumerate() {
            let id = *labels.entry(s.name.as_str()).or_insert(i);
            refs.insert(pack(&s.parts[0]).unwrap(), (id, &s.name));
        }
        let raw = fs::read_to_string(path)?;
        let mut lines = raw.lines();
        let (version, group) = lines
            .next()
            .and_then(|s| s.split_once('\t'))
            .unwrap_or_default();
        if group != cohort
            || !matches!(
                version,
                "segpe-barcode-background-v1" | "segpe-barcode-background-v2"
            )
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
            let count = if version == "segpe-barcode-background-v1" {
                n.parse::<u32>().ok().map(f64::from)
            } else {
                n.parse::<f64>().ok()
            }
            .filter(|v| *v > 0.0 && *v <= u32::MAX as f64)
            .ok_or_else(|| bad("invalid background count"))?;
            match kind {
                "sample" => {
                    let (id, label) = refs
                        .remove(&key)
                        .ok_or_else(|| bad("unrecognized or duplicate background reference"))?;
                    if label != name {
                        return Err(bad("background sample mismatch"));
                    }
                    if pooled_noise.is_some() {
                        counts.push((id, key as u16, count));
                        continue;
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
            pooled: pooled_noise.map(|p| super::pooled::Model::new(counts, p, bound)),
        })
    }

    fn evidence(&self, seq: &[u8], qual: &[u8]) -> Option<(usize, f64, f64)> {
        if let Some(model) = &self.pooled {
            return model.evidence(seq, qual);
        }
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
        winner.map(|i| (i, best, total))
    }

    pub fn classify(&self, seq: &[u8], qual: &[u8]) -> Option<usize> {
        if let Some(model) = &self.pooled {
            if let Some(call) = model.certified(seq, qual, self.threshold) { return call; }
        }
        let (i, best, total) = self.evidence(seq, qual)?;
        (best >= self.threshold * total).then_some(i)
    }

    pub fn reviewed(&self, seq: &[u8], qual: &[u8], reviewer: &super::review::Reviewer) -> (Option<usize>, bool, bool) {
        let (evidence, reviewed, promoted) = reviewer.evaluate(seq, qual, self.evidence(seq, qual));
        let call = evidence.and_then(|(i,v,z)| (v >= self.threshold*z).then_some(i));
        (call, reviewed, promoted)
    }

    pub fn calibrate(
        &mut self,
        file: &Path,
        far: f64,
        confirmation: Option<&confirm::Index>,
        reviewer: Option<&super::review::Reviewer>,
    ) -> io::Result<String> {
        if !(far > 0.0 && far < 1.0) {
            return Err(bad("target FAR must be between zero and one"));
        }
        let mut scores = Vec::new();
        let mut paired = None;
        for line in io::BufReader::new(fs::File::open(file)?).lines() {
            let line = line?;
            let mut fields = line.split('\t');
            let (Some(label), Some(seq), Some(qual)) =
                (fields.next(), fields.next(), fields.next())
            else {
                return Err(bad(
                    "expected label, observed barcode and Phred+33 qualities",
                ));
            };
            let index = fields.next();
            if fields.next().is_some() || *paired.get_or_insert(index.is_some()) != index.is_some()
            {
                return Err(bad(
                    "expected a consistent three- or four-column control file",
                ));
            }
            if let Some(code) = index {
                let panel =
                    confirmation.ok_or_else(|| bad("paired controls require --confirm-index"))?;
                if code.len() != panel.width() || !code.bytes().all(|b| b"ACGTN".contains(&b)) {
                    return Err(bad("invalid oriented confirmation barcode in controls"));
                }
            }
            if label.is_empty()
                || seq.len() != self.width
                || qual.len() != self.width
                || !seq.bytes().all(|b| b"ACGTN".contains(&b))
                || !qual.bytes().all(|q| (33..=126).contains(&q))
            {
                return Err(bad("invalid calibration barcode or quality"));
            }
            if label == "UNKNOWN" {
                let seq: Vec<u8> = seq.bytes().map(mask).collect();
                let base = self.evidence(&seq, qual.as_bytes());
                scores.push(
                    reviewer.map_or(base, |r| r.evaluate(&seq, qual.as_bytes(), base).0)
                        .filter(|&(winner, _, _)| match (index, confirmation) {
                            (Some(code), Some(panel)) => {
                                let observed: Vec<u8> = code.bytes().map(mask).collect();
                                panel.matches(winner, &observed)
                            }
                            _ => true,
                        })
                        .map_or(0., |(_, v, z)| v / z),
                );
            }
        }
        let n = scores.len();
        let k = allowed_false_accepts(n, far).ok_or_else(|| {
            bad("too few independent negative controls for target FAR at 95% confidence")
        })?;
        let (_, boundary, _) = scores.select_nth_unstable_by(k, |x, y| y.total_cmp(x));
        // Two ULPs ensure a tied score is still excluded after multiplication by total.
        self.threshold = boundary.next_up().next_up().max(0.5);
        let accepted = scores.iter().filter(|&&v| v >= self.threshold).count();
        let (extra_header, extra_value) = if paired == Some(true) {
            ("\tcalibration_evidence", "\tR1+confirmation")
        } else {
            ("", "")
        };
        Ok(format!("target_far\tnegative_controls\tmax_accepted_rank\taccepted_controls\tmin_posterior{extra_header}\n{far}\t{n}\t{k}\t{accepted}\t{}{extra_value}\n", self.threshold))
    }
}

// Largest k with P[Binomial(n, far) <= k] <= 0.05. A strict cutoff at the
// (k+1)-th largest negative score gives a distribution-free tolerance limit.
fn allowed_false_accepts(n: usize, far: f64) -> Option<usize> {
    let log_q = (-far).ln_1p();
    let mut log_mass = n as f64 * log_q;
    let mut log_cdf = log_mass;
    let limit = 0.05_f64.ln();
    let mut last = None;
    for k in 0..n {
        if log_cdf > limit {
            break;
        }
        last = Some(k);
        log_mass += ((n - k) as f64).ln() - ((k + 1) as f64).ln() + far.ln() - log_q;
        let hi = log_mass.max(log_cdf);
        log_cdf = hi + (log_mass.min(log_cdf) - hi).exp().ln_1p();
    }
    last
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn negative_control_ranks() {
        assert_eq!(allowed_false_accepts(298, 0.01), None);
        assert_eq!(allowed_false_accepts(299, 0.01), Some(0));
        assert_eq!(allowed_false_accepts(1000, 0.01), Some(4));
        assert_eq!(allowed_false_accepts(0, 0.01), None);
    }
}
