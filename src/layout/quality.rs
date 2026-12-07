//! Likelihood-ratio test for minimum-distance substitution candidates.
use super::calibration::Calibration;
use super::{bad, score, Read, Sample, Stream};
use std::{io, path::PathBuf};

#[derive(Clone, Copy)]
pub(super) struct Evidence {
    uniform_log_ratio: f64,
    other_bases_ratio: f64,
}
impl Evidence {
    pub fn new(probability: f64, sum_over_reference_bases: f64) -> Self {
        let relative = sum_over_reference_bases / probability;
        Self {
            uniform_log_ratio: (4. / relative).ln(),
            other_bases_ratio: relative - 1.,
        }
    }
}

pub(super) fn error_probability(q: usize) -> f64 {
    10f64.powf(-(q as f64) / 10.).min(0.75)
}

pub(super) struct Model {
    variable: Vec<(usize, usize)>,
    emissions: [[Evidence; 2]; 94],
    threshold: f64,
    neighbor_odds: Option<f64>,
    calibration: [Option<Calibration>; 6],
}

pub(super) struct Decision {
    pub index: Option<usize>,
    pub tie: bool,
}

impl Model {
    pub fn new(
        table: &[Sample],
        streams: &[Stream],
        odds: f64,
        neighbor_odds: Option<f64>,
        models: &[PathBuf],
        cohort: Option<&str>,
    ) -> io::Result<Self> {
        if !odds.is_finite() || odds <= 1.0 {
            return Err(bad("--quality-odds must be finite and greater than one"));
        }
        let first = table
            .first()
            .ok_or_else(|| bad("quality scoring needs a sample sheet"))?;
        if neighbor_odds.is_some_and(|v| !v.is_finite() || v <= 0.) {
            return Err(bad("--neighbor-odds must be finite and positive"));
        }
        let mut variable = Vec::new();
        for (part, bases) in first.parts.iter().enumerate() {
            if table.iter().any(|s| s.parts[part].len() != bases.len()) {
                return Err(bad(
                    "quality scoring requires equal reference lengths for each segment",
                ));
            }
            for (pos, &base) in bases.iter().enumerate() {
                if table.iter().all(|s| s.parts[part][pos] == base) {
                    continue; // Shared flanks identify the adapter, not the sample.
                }
                if table.iter().any(|s| !s.parts[part][pos].is_power_of_two()) {
                    return Err(bad(
                        "quality scoring requires A/C/G/T at variable reference positions",
                    ));
                }
                variable.push((part, pos));
            }
        }
        for source in 0..4 {
            if !variable
                .iter()
                .any(|&(p, _)| [0, 0, 1, 1, 2, 3][p] == source)
            {
                continue;
            }
            let mut observed = streams.iter().filter(|s| s.source == source);
            let stream = observed
                .next()
                .ok_or_else(|| bad("missing barcode source"))?;
            if observed.next().is_some()
                || !b"ACGT"
                    .iter()
                    .all(|b| stream.alphabet[*b as usize].is_power_of_two())
            {
                return Err(bad(
                    "quality scoring needs one four-base FASTQ per informative source",
                ));
            }
        }
        let emissions = std::array::from_fn(|q| {
            let error = error_probability(q);
            [Evidence::new(1. - error, 1.), Evidence::new(error / 3., 1.)]
        });
        let mut calibration = std::array::from_fn(|_| None);
        let mut expected_conditions = None;
        for path in models {
            let model = Calibration::load(path, cohort.ok_or_else(|| bad("missing calibration cohort"))?, table)?;
            if expected_conditions.get_or_insert_with(|| model.conditions.clone()) != &model.conditions {
                return Err(bad("calibration models have different library or sequencing conditions"));
            }
            let segment = model.segment;
            if calibration[segment].replace(model).is_some() {
                return Err(bad("duplicate calibration for the same barcode segment"));
            }
        }
        Ok(Self {
            variable,
            emissions,
            threshold: odds.ln(),
            neighbor_odds,
            calibration,
        })
    }

    /// None preserves the edit-distance decision when the quality model does not apply.
    pub fn classify(
        &self,
        table: &[Sample],
        reads: &[Read; 4],
        nearest: &[(usize, [usize; 4], bool)],
        distance: usize,
        indels: bool,
    ) -> Option<Decision> {
        if self.variable.is_empty() || (indels && distance > 1) {
            return None;
        }
        // Group alternative reference rows by output identity: an alias is not a competitor.
        let mut winner: Option<(usize, f64)> = None;
        let mut runner_up = f64::NEG_INFINITY;
        let mut winner_neighbor_sum = 0_f64;
        for &(i, trim, tied) in nearest {
            let sample = &table[i];
            if indels {
                if tied
                    || (0..4).any(|p| trim[p] != sample.parts[p].len())
                    || score(sample, reads, distance) != Some(distance)
                {
                    return None; // Do not resolve an indel or a disputed trim boundary with a substitution model.
                }
            }
            let mut likelihood = 0.;
            let mut neighbor_sum = 0.;
            for &(part, pos) in &self.variable {
                let read = &reads[[0, 0, 1, 1, 2, 3][part]];
                let offset = match part {
                    1 | 3 => read.seq.len() - sample.parts[part].len(),
                    _ => 0,
                };
                let observed = read.seq[offset + pos];
                if !observed.is_power_of_two() {
                    return None;
                }
                let q = (read.qual[offset + pos] - 33) as usize;
                let reference = sample.parts[part][pos];
                let evidence = self
                    .calibration[part]
                    .as_ref()
                    .and_then(|m| m.get(part, pos, q, reference, observed))
                    .unwrap_or(self.emissions[q][usize::from(reference != observed)]);
                likelihood += evidence.uniform_log_ratio;
                neighbor_sum += evidence.other_bases_ratio;
            }
            match winner {
                None => {
                    winner = Some((i, likelihood));
                    winner_neighbor_sum = neighbor_sum;
                }
                Some((j, best)) if table[j].name == sample.name => {
                    if likelihood > best {
                        winner = Some((i, likelihood));
                        winner_neighbor_sum = neighbor_sum;
                    } else if likelihood == best {
                        winner_neighbor_sum = winner_neighbor_sum.max(neighbor_sum);
                    }
                }
                Some((_, best)) if likelihood > best => {
                    runner_up = best;
                    winner = Some((i, likelihood));
                    winner_neighbor_sum = neighbor_sum;
                }
                _ => runner_up = runner_up.max(likelihood),
            }
        }
        let (i, best) = winner?;
        // Test against other samples first so identical observations stay ambiguous.
        if best - runner_up < self.threshold {
            return Some(Decision {
                index: None,
                tie: true,
            });
        }
        // A uniformly drawn one-base change has likelihood L(winner) times the
        // summed alternate/winner per-base ratios, divided by 3 * barcode width.
        let passes_neighbor = self
            .neighbor_odds
            .is_none_or(|odds| odds * winner_neighbor_sum <= 3. * self.variable.len() as f64);
        Some(Decision {
            index: (best >= self.threshold && passes_neighbor).then_some(i),
            tie: false,
        })
    }
}
