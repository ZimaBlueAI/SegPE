//! All-reference sample likelihood for literal 8 nt R1 barcodes.
use super::{quality::error_probability, substitutions::pack};
pub(super) struct Model {
    samples: Vec<(usize, Vec<(u16, f64)>)>,
    near: Option<Vec<Vec<(usize, usize, f64)>>>,
    odds: [f64; 94],
    differences: [usize; 256],
    error: [f64; 94],
    noise: f64,
}

impl Model {
    pub fn new(mut counts: Vec<(usize, u16, f64)>, noise: f64, bound: bool) -> Self {
        counts.sort_unstable_by_key(|&(sample, word, _)| (sample, word));
        let total = counts.iter().map(|r| r.2).sum::<f64>();
        let near = bound.then(|| {
            let mut rows = vec![Vec::new(); 65536];
            for &(sample, word, count) in &counts {
                let prior = (1. - noise) * count / total;
                rows[word as usize].push((sample, 8, prior));
                for i in 0..8 {
                    for delta in 1..4 {
                        rows[(word as usize) ^ (delta << (2 * (7 - i)))].push((sample, i, prior));
                    }
                }
            }
            rows
        });
        let samples = counts
            .chunk_by(|a, b| a.0 == b.0)
            .map(|group| {
                (
                    group[0].0,
                    group
                        .iter()
                        .map(|&(_, word, count)| (word, (1. - noise) * count / total))
                        .collect(),
                )
            })
            .collect();
        // Four packed two-bit differences map to four mismatch flags.
        let differences = std::array::from_fn(|x| {
            (0..4).fold(0, |flags, i| {
                flags | (usize::from(x & (3 << (2 * i)) != 0) << i)
            })
        });
        Self {
            samples,
            near,
            odds: std::array::from_fn(|q| {
                let e = error_probability(q);
                e / (3. * (1. - e))
            }),
            differences,
            error: std::array::from_fn(error_probability),
            noise,
        }
    }

    /// Outer None requests the full scorer, inner None is a proven rejection.
    pub fn certified(&self, seq: &[u8], qual: &[u8], threshold: f64) -> Option<Option<usize>> {
        let rows = self.near.as_ref()?;
        let word = pack(seq.get(..8)?)?;
        let mut ratio = [1.; 9];
        let (mut first, mut second, mut exact) = (0., 0., 1.);
        for (i, &q) in qual.get(..8)?.iter().enumerate() {
            let q = (q - 33) as usize;
            exact *= 1. - self.error[q];
            let r = self.odds[q];
            ratio[i] = r;
            if r > first {
                second = first;
                first = r;
            } else if r > second {
                second = r;
            }
        }
        // Each omitted reference has >=2 mismatches. Additional odds are <=1.
        let null = 1. / 65536.;
        let mut denom = self.noise * null;
        let (mut best, mut winner, mut component, mut likelihood) = (0., 0, 0., 0.);
        for group in rows[word as usize].chunk_by(|a, b| a.0 == b.0) {
            let (mut sum, mut peak, mut ll) = (0., 0., 0.);
            for &(_, pos, prior) in group {
                let p = exact * ratio[pos];
                let weight = p * prior;
                sum += weight;
                if weight > peak {
                    peak = weight;
                    ll = p;
                }
            }
            denom += sum;
            if sum > best {
                best = sum;
                winner = group[0].0;
                component = peak;
                likelihood = ll;
            }
        }
        let upper = (1. - self.noise) * exact * first * second;
        // Leave rounding boundaries (including the component-level noise gate) to full scoring.
        const EPS: f64 = 1e-10;
        if best + upper < threshold * denom * (1. - EPS) {
            return Some(None);
        }
        if best > threshold * (denom + upper) * (1. + EPS)
            && component > upper * (1. + EPS)
            && likelihood > null * (1. + EPS)
        {
            // The strongest component could be tied with a different likelihood.
            // Prove *all* near components of this sample that could win pass the gate.
            if rows[word as usize].iter().all(|&(sample, pos, prior)| {
                sample != winner
                    || exact * ratio[pos] * prior < component * (1. - EPS)
                    || exact * ratio[pos] > null * (1. + EPS)
            }) {
                return Some(Some(winner));
            }
        }
        None
    }

    pub fn evidence(&self, seq: &[u8], qual: &[u8]) -> Option<(usize, f64, f64)> {
        let word = pack(seq.get(..8)?)? as u16;
        let quals = qual.get(..8)?;
        let mut halves = [[1.; 16]; 2];
        for (chunk, table) in quals.chunks_exact(4).zip(&mut halves) {
            for (i, &q) in chunk.iter().rev().enumerate() {
                let error = self.error[(q - 33) as usize];
                let n = 1 << i;
                for mask in 0..n {
                    let likelihood = table[mask];
                    table[mask + n] = likelihood * error / 3.;
                    table[mask] = likelihood * (1. - error);
                }
            }
        }
        let null = 1. / 65536.;
        let mut total = self.noise * null;
        let (mut winner, mut best, mut best_likelihood) = (None, 0., 0.);
        for (sample, refs) in &self.samples {
            let (mut sum, mut best_component, mut likelihood) = (0., 0., 0.);
            for &(reference, prior) in refs {
                let diff = word ^ reference;
                let p = halves[0][self.differences[(diff >> 8) as usize]]
                    * halves[1][self.differences[(diff & 255) as usize]];
                let w = prior * p;
                sum += w;
                if w > best_component {
                    best_component = w;
                    likelihood = p;
                }
            }
            total += sum;
            if sum > best {
                best = sum;
                best_likelihood = likelihood;
                winner = Some(*sample);
            } else if sum == best {
                winner = None;
            }
        }
        winner
            .filter(|_| best_likelihood > null)
            .map(|id| (id, best, total))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn conservative_decisions_agree_across_quality_profiles() {
        let model = Model::new(
            vec![(0, 0, 1.), (0, 1, 3.), (1, 4, 2.), (2, 15, 3.)],
            0.2,
            true,
        );
        let mut certified = 0;
        for word in 0..256u16 {
            let seq: [u8; 8] = std::array::from_fn(|i| 1 << ((word >> (2 * (7 - i))) & 3));
            for q in [b"IIIIIIII", b"55555555", b"!I5II5I!", b"~~~~~~~~"] {
                let evidence = model.evidence(&seq, q);
                for t in [0.5, 0.9, 0.99999, 1.] {
                    if let Some(call) = model.certified(&seq, q, t) {
                        certified += 1;
                        assert_eq!(
                            call,
                            evidence.and_then(|(id, b, z)| (b >= t * z).then_some(id))
                        );
                    }
                }
            }
        }
        assert!(certified > 100);
    }
    #[test]
    fn grouped_weight_matches_direct_phred_product() {
        let model = Model::new(vec![(0, 0, 1.), (0, 1, 2.), (1, 4, 1.)], 0.2, true);
        let quals = b"IIIIII5+";
        let seq = [1; 8];
        let (id, score, total) = model.evidence(&seq, quals).unwrap();
        let e0 = 0.0001f64;
        let common = (1. - e0).powi(6);
        let a = common * (1. - 0.01) * 0.9;
        let b = common * (1. - 0.01) * 0.1 / 3.;
        let c = common * 0.01 / 3. * 0.9;
        assert_eq!(id, 0);
        assert!((score - (0.2 * a + 0.4 * b)).abs() < 1e-10);
        assert!((total - score - 0.2 * c - 0.2 / 65536.).abs() < 1e-10);
    }
}
