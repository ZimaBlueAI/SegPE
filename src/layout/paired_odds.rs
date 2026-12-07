use super::{bad, Read, Sample};
use std::collections::HashSet;
use std::io;

struct End {
    refs: Vec<Vec<u8>>,
    likelihood: Vec<f64>,
    width: usize,
    alphabet_size: f64,
    prior: Vec<f64>,
    calibrated: Vec<[f64; 4]>,
    outside: f64,
    by_pos: Vec<f64>,
}

impl End {
    fn new() -> Self {
        Self {
            refs: Vec::new(),
            likelihood: Vec::new(),
            width: 0,
            alphabet_size: 0.,
            prior: Vec::new(),
            calibrated: Vec::new(),
            outside: 1.,
            by_pos: Vec::new(),
        }
    }
    fn add(&mut self, barcode: &[u8]) -> io::Result<usize> {
        if !(1..=32).contains(&barcode.len())
            || self.width != 0 && self.width != barcode.len()
            || !barcode.iter().all(|x| x.is_power_of_two())
        {
            return Err(bad(
                "paired index odds require fixed literal prefixes of 1 to 32 bases",
            ));
        }
        if let Some(i) = self.refs.iter().position(|r| r == barcode) {
            return Ok(i);
        }
        self.width = barcode.len();
        self.alphabet_size = 4_f64.powi(self.width as i32);
        self.refs.push(barcode.to_vec());
        self.likelihood.push(0.);
        Ok(self.refs.len() - 1)
    }
    fn evaluate(&mut self, read: &Read, phred: &[[f64; 2]; 94]) -> Option<(f64, f64)> {
        let seq = read.seq.get(..self.width)?;
        let qualities = read.qual.get(..self.width)?;
        if !seq.iter().all(|code| code.is_power_of_two()) {
            return None;
        }
        if !self.calibrated.is_empty() {
            self.likelihood.fill(1.);
            if !self.by_pos.is_empty() {
                let n = self.refs.len();
                for (pos, (&obs, &q)) in seq.iter().zip(qualities).enumerate() {
                    let off =
                        ((pos * 94 + usize::from(q - 33)) * 4 + obs.trailing_zeros() as usize) * n;
                    for (v, c) in self.likelihood.iter_mut().zip(&self.by_pos[off..off + n]) {
                        *v *= c;
                    }
                }
            } else {
                for (pos, (&obs, &q)) in seq.iter().zip(qualities).enumerate() {
                    let coeff =
                        &self.calibrated[(q as usize - 33) * 4 + obs.trailing_zeros() as usize];
                    for (r, v) in self.refs.iter().zip(&mut self.likelihood) {
                        *v *= coeff[r[pos].trailing_zeros() as usize];
                    }
                }
            }
            let sum = self.likelihood.iter().sum::<f64>();
            let used = self
                .likelihood
                .iter()
                .zip(&self.prior)
                .map(|(a, b)| a * b)
                .sum::<f64>();
            return Some((
                sum / self.refs.len() as f64,
                (1. - used).max(0.) / self.outside,
            ));
        }
        self.likelihood.fill(1.);
        for (pos, (&obs, &q)) in seq.iter().zip(qualities).enumerate() {
            let factors = phred.get(usize::from(q.checked_sub(33)?))?;
            for (reference, value) in self.refs.iter().zip(&mut self.likelihood) {
                *value *= factors[usize::from(reference[pos] != obs)];
            }
        }
        let sum: f64 = self.likelihood.iter().sum();
        let n = self.refs.len() as f64;
        // Marginalize a uniformly selected barcode outside this end's whitelist.
        let external = (self.alphabet_size - sum).max(0.) / (self.alphabet_size - n);
        Some((sum / n, external))
    }
}

enum SecondSet {
    Registered(Vec<usize>),
    Unregistered(Vec<usize>),
}

pub(super) struct Model {
    first: End,
    second: End,
    legal: Vec<(usize, usize)>,
    unused_by_first: Vec<SecondSet>,
    num_unused: usize,
    minimum: f64,
    phred: [[f64; 2]; 94],
}

impl Model {
    pub(super) fn build(
        table: &[Sample],
        minimum: f64,
        profile: Option<&std::path::Path>,
    ) -> io::Result<Self> {
        if table.is_empty() || !minimum.is_finite() || minimum <= 0. {
            return Err(bad(
                "paired index odds must be finite and positive, with a nonempty sample sheet",
            ));
        }
        let (mut first, mut second) = (End::new(), End::new());
        let mut legal = Vec::new();
        let mut pairs = HashSet::new();
        for row in table {
            if [1, 3, 4, 5].iter().any(|&i| !row.parts[i].is_empty()) {
                return Err(bad("paired index odds support R1/R2 prefix barcodes only"));
            }
            let pair = (first.add(&row.parts[0])?, second.add(&row.parts[2])?);
            if !pairs.insert(pair) {
                return Err(bad("duplicate barcode pair in sample sheet"));
            }
            legal.push(pair);
        }
        if first.alphabet_size <= first.refs.len() as f64
            || second.alphabet_size <= second.refs.len() as f64
        {
            return Err(bad(
                "paired index odds require unregistered barcodes at both ends",
            ));
        }
        let mut unused_by_first = Vec::with_capacity(first.refs.len());
        // The table stores the smaller of the legal and unused sets per R1.
        // A dense unused set is scored by subtracting its legal mass instead.
        let mut grouped = vec![Vec::new(); first.refs.len()];
        for &(a, b) in &legal {
            grouped[a].push(b);
        }
        for (i, known) in grouped.into_iter().enumerate() {
            if known.len() <= second.refs.len() / 2 {
                unused_by_first.push(SecondSet::Registered(known));
            } else {
                unused_by_first.push(SecondSet::Unregistered(
                    (0..second.refs.len())
                        .filter(|&j| !pairs.contains(&(i, j)))
                        .collect(),
                ));
            }
        }
        let num_unused = first
            .refs
            .len()
            .checked_mul(second.refs.len())
            .ok_or_else(|| bad("barcode panel too large"))?
            - legal.len();
        let phred = std::array::from_fn(|q| {
            let e = 10_f64.powf(-(q as f64) / 10.).min(0.75);
            [4. * (1. - e), 4. * e / 3.]
        });
        if let Some(path) = profile {
            let bytes = std::fs::read(path)?;
            let bytes = bytes
                .strip_prefix(b"SegPE-Paired-Odds-v1\n")
                .ok_or_else(|| bad("unrecognized paired odds profile format"))?;
            if bytes.len() != (8 + 2 * 94 * 16) * 8 {
                return Err(bad("invalid experimental profile"));
            }
            let values: Vec<f64> = bytes
                .chunks_exact(8)
                .map(|b| f64::from_le_bytes(b.try_into().unwrap()))
                .collect();
            if values.iter().any(|v| !v.is_finite() || *v <= 0.) {
                return Err(bad("invalid paired odds profile value"));
            }
            for (e, end) in [&mut first, &mut second].into_iter().enumerate() {
                let freq = &values[e * 4..e * 4 + 4];
                if (freq.iter().sum::<f64>() - 1.).abs() > 1e-9 {
                    return Err(bad("background frequencies must sum to one"));
                }
                end.prior = end
                    .refs
                    .iter()
                    .map(|r| {
                        r.iter()
                            .map(|v| freq[v.trailing_zeros() as usize])
                            .product()
                    })
                    .collect();
                end.outside = 1. - end.prior.iter().sum::<f64>();
                if end.outside <= 0. {
                    return Err(bad(
                        "no representable probability outside the barcode panel",
                    ));
                }
                let start = 8 + e * 94 * 16;
                end.calibrated = values[start..start + 94 * 16]
                    .chunks_exact(4)
                    .map(|x| x.try_into().unwrap())
                    .collect();
                if end.calibrated.iter().any(|row| {
                    (row.iter().zip(freq).map(|(x, y)| x * y).sum::<f64>() - 1.).abs() > 1e-8
                }) {
                    return Err(bad("invalid normalized substitution factors"));
                }
                if end.width * end.refs.len() <= 128 {
                    for pos in 0..end.width {
                        for coeff in &end.calibrated {
                            for r in &end.refs {
                                end.by_pos.push(coeff[r[pos].trailing_zeros() as usize]);
                            }
                        }
                    }
                }
            }
        }
        Ok(Self {
            first,
            second,
            legal,
            unused_by_first,
            num_unused,
            minimum,
            phred,
        })
    }
    pub(super) fn call(&mut self, r1: &Read, r2: &Read) -> Option<usize> {
        let (ma, ea) = self.first.evaluate(r1, &self.phred)?;
        let (mb, eb) = self.second.evaluate(r2, &self.phred)?;
        let (a, b) = (&self.first.likelihood, &self.second.likelihood);
        let mut best = 0.;
        let mut alternatives = 0.;
        let mut index = 0;
        let mut tied = false;
        for (i, &(x, y)) in self.legal.iter().enumerate() {
            let value = a[x] * b[y];
            if value > best {
                alternatives += best;
                best = value;
                index = i;
                tied = false;
            } else {
                alternatives += value;
                tied |= value == best;
            }
        }
        if tied {
            return None;
        }
        let mut background = ma * eb + ea * mb + ea * eb;
        if self.num_unused != 0 {
            let total_b = mb * b.len() as f64;
            let mut mass = 0.;
            for (i, list) in self.unused_by_first.iter().enumerate() {
                let unused = match list {
                    SecondSet::Registered(legal) => {
                        (total_b - legal.iter().map(|&j| b[j]).sum::<f64>()).max(0.)
                    }
                    SecondSet::Unregistered(unused) => unused.iter().map(|&j| b[j]).sum(),
                };
                mass += a[i] * unused;
            }
            background = (background + mass / self.num_unused as f64) / 4.;
        } else {
            background /= 3.;
        }
        (best >= self.minimum * (alternatives + self.legal.len() as f64 * background))
            .then_some(index)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn read(seq: Vec<u8>, q: u8) -> Read {
        Read {
            qual: vec![33 + q; seq.len()],
            seq,
            ..Default::default()
        }
    }
    fn sample(name: &str, a: u8, b: u8) -> Sample {
        let mut parts: [Vec<u8>; 6] = Default::default();
        parts[0] = vec![a; 8];
        parts[2] = vec![b; 8];
        Sample {
            name: name.into(),
            parts,
        }
    }
    #[test]
    fn exact_pairs_and_decoys() {
        let rows = [sample("A", 1, 1), sample("B", 2, 2)];
        let mut m = Model::build(&rows, 16., None).unwrap();
        assert_eq!(
            m.call(&read(vec![1; 8], 30), &read(vec![1; 8], 30)),
            Some(0)
        );
        assert_eq!(m.call(&read(vec![1; 8], 30), &read(vec![2; 8], 30)), None);
        assert_eq!(m.call(&read(vec![1; 8], 30), &read(vec![4; 8], 30)), None);
        assert_eq!(m.call(&read(vec![1; 8], 30), &read(vec![1; 7], 30)), None);
        assert_eq!(m.call(&read(vec![1; 8], 0), &read(vec![1; 8], 0)), None);
        assert_eq!(m.call(&read(vec![15; 8], 30), &read(vec![1; 8], 30)), None);
        assert!(Model::build(&rows, f64::NAN, None).is_err());
    }
}
