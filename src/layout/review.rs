//! Compiled decisions of an offline model for ambiguous eight-base R1 prefixes.
use super::{bad, mask, substitutions::pack, Sample};
use std::{
    collections::{HashMap, HashSet},
    fs::File,
    io::{self, BufRead, BufReader},
    path::Path,
};

pub(super) type Evidence = Option<(usize, f64, f64)>;

pub(super) struct Reviewer {
    exact: HashSet<u16>,
    masks: [bool; 256],
    scores: HashMap<(u16, u8), (usize, f64)>,
}

fn word(s: &str) -> io::Result<u16> {
    if s.len() != 8 || !s.bytes().all(|c| b"ACGT".contains(&c)) {
        return Err(bad("review model requires 8-base A/C/G/T words"));
    }
    Ok(pack(&s.bytes().map(mask).collect::<Vec<_>>()).unwrap() as u16)
}

impl Reviewer {
    pub fn load(path: &Path, cohort: &str, table: &[Sample], canonical: usize) -> io::Result<Self> {
        let mut lines = BufReader::new(File::open(path)?).lines();
        if lines.next().transpose()?.as_deref() != Some(&format!("segpe-r1-review-v1\t{cohort}")) {
            return Err(bad("review model format or cohort mismatch"));
        }
        let mut panel = HashSet::new();
        let mut exact = HashSet::new();
        let mut labels = HashMap::new();
        for (i, s) in table.iter().enumerate() {
            if s.parts[0].len() != 8 {
                return Err(bad("review model requires eight-base R1 barcodes"));
            }
            let key = pack(&s.parts[0]).ok_or_else(|| bad("nonliteral review barcode"))? as u16;
            exact.insert(key);
            let kind = if i < canonical {
                labels.insert(s.name.as_str(), i);
                "barcode"
            } else {
                "alias"
            };
            panel.insert((kind.to_owned(), s.name.clone(), key));
        }
        let mut masks = [false; 256];
        let mut scores = HashMap::new();
        for line in lines {
            let line = line?;
            let fields: Vec<_> = line.split('\t').collect();
            match fields.as_slice() {
                [kind @ ("barcode" | "alias"), sample, seq]
                    if panel.remove(&(kind.to_string(), sample.to_string(), word(seq)?)) =>
                {
                    ()
                }
                ["mask", bits] => {
                    let bits = bits
                        .parse::<u8>()
                        .map_err(|_| bad("invalid quality mask"))?;
                    if bits == 0
                        || masks[bits as usize]
                        || masks.iter().filter(|&&v| v).count() >= 16
                    {
                        return Err(bad("invalid or duplicate review mask"));
                    }
                    masks[bits as usize] = true;
                }
                ["score", bits, seq, name, probability] => {
                    let bits = bits.parse::<u8>().map_err(|_| bad("invalid score mask"))?;
                    let key = word(seq)?;
                    let id = *labels
                        .get(name)
                        .ok_or_else(|| bad("invalid review sample"))?;
                    let p = probability
                        .parse::<f64>()
                        .map_err(|_| bad("invalid review score"))?;
                    if !masks[bits as usize]
                        || exact.contains(&key)
                        || !(0.9..=1.).contains(&p)
                        || scores.insert((key, bits), (id, p)).is_some()
                    {
                        return Err(bad("invalid or duplicate review score"));
                    }
                }
                _ => return Err(bad("unexpected review model row or barcode")),
            }
        }
        if !panel.is_empty() {
            return Err(bad("incomplete review barcode set"));
        }
        Ok(Self {
            exact,
            masks,
            scores,
        })
    }

    pub fn evaluate(&self, seq: &[u8], qual: &[u8], base: Evidence) -> (Evidence, bool, bool) {
        if base.is_some_and(|(_, v, z)| v >= 0.99 * z) || seq.len() < 8 || qual.len() < 8 {
            return (base, false, false);
        }
        let Some(key) = pack(&seq[..8]) else {
            return (base, false, false);
        };
        let key = key as u16;
        if self.exact.contains(&key) {
            return (base, false, false);
        }
        let bits = qual[..8]
            .iter()
            .enumerate()
            .fold(0u8, |mask, (i, &q)| mask | (u8::from(q <= 53) << i));
        if !self.masks[bits as usize] {
            return (base, false, false);
        }
        match self.scores.get(&(key, bits)) {
            Some(&(id, p)) if base.is_none_or(|(_, v, z)| p * z > v) => {
                (Some((id, p, 1.)), true, true)
            }
            _ => (base, true, false),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn gates_and_ties_preserve_the_first_stage() {
        let mut model = Reviewer {
            exact: HashSet::new(),
            masks: [false; 256],
            scores: HashMap::new(),
        };
        model.masks[1] = true;
        model.scores.insert((0, 1), (1, 0.97));
        let seq = [1; 8];
        let qual = b"5IIIIIII";
        assert_eq!(
            model.evaluate(&seq, qual, None),
            (Some((1, 0.97, 1.)), true, true)
        );
        assert_eq!(
            model.evaluate(&seq, qual, Some((0, 0.97, 1.))).0.unwrap().0,
            0
        );
        assert!(!model.evaluate(&seq, qual, Some((0, 0.99, 1.))).1);
        assert!(!model.evaluate(&seq, b"IIIIIIII", None).1);
        assert!(!model.evaluate(&[15; 8], qual, None).1);
        model.exact.insert(0);
        assert!(!model.evaluate(&seq, qual, None).1);
    }
}
