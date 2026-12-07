//! Verify the proposed R1 sample against an independently sequenced index.
use super::{bad, mask, Read, Sample, Stream};
use std::{
    collections::{HashMap, HashSet},
    fs, io,
    path::Path,
};

pub(super) struct Index {
    source: usize,
    correct_one: bool,
    codes: Vec<Vec<u8>>,
}

impl Index {
    pub fn load(
        path: &Path,
        table: &[Sample],
        streams: &[Stream],
        correct_one: bool,
    ) -> io::Result<Self> {
        let text = fs::read_to_string(path)?;
        let mut lines = text.lines();
        let source = match lines.next() {
            Some("sample\tI1") => 2,
            Some("sample\tI2") => 3,
            _ => {
                return Err(bad(
                    "confirmation sheet must start with sample<TAB>I1 or sample<TAB>I2",
                ))
            }
        };
        let mut matches = streams.iter().filter(|s| s.source == source);
        let stream = matches
            .next()
            .ok_or_else(|| bad("confirmation index FASTQ missing"))?;
        let alphabet: HashSet<_> = b"ACGT"
            .iter()
            .map(|&b| stream.alphabet[b as usize])
            .collect();
        if matches.next().is_some()
            || alphabet.len() != 4
            || !alphabet.iter().all(|b| b.is_power_of_two())
        {
            return Err(bad("confirmation needs one four-base index FASTQ"));
        }
        let mut refs = HashMap::new();
        let mut unique = HashSet::new();
        let mut width = None;
        for line in lines {
            let (name, code) = line
                .split_once('\t')
                .ok_or_else(|| bad("invalid confirmation row"))?;
            if code.is_empty()
                || !code.bytes().all(|b| b"ACGT".contains(&b))
                || width.get_or_insert(code.len()) != &code.len()
                || !unique.insert(code)
                || refs.insert(name, code).is_some()
            {
                return Err(bad(
                    "confirmation barcodes must be unique, equal-width A/C/G/T sequences",
                ));
            }
        }
        if correct_one {
            let width = width.ok_or_else(|| bad("empty confirmation sheet"))?;
            if width > 32 || refs.len() > 262144 / (3 * width + 1) {
                return Err(bad(
                    "one-error confirmation needs at most 32 bases and 262144 indexed words",
                ));
            }
            // Disjoint radius-one neighborhoods prevent a corrupted valid index
            // from being corrected to the wrong sample after one substitution.
            let mut words = HashSet::new();
            for code in refs.values() {
                let bases: Vec<_> = code.bytes().map(mask).collect();
                let key = super::substitutions::pack(&bases).unwrap();
                if !words.insert(key)
                    || (0..width).any(|p| (1..=3).any(|d| !words.insert(key ^ (d << (2 * p)))))
                {
                    return Err(bad(
                        "one-error confirmation requires index distance of at least three",
                    ));
                }
            }
        }
        let mut used = HashSet::new();
        let mut codes = Vec::with_capacity(table.len());
        for row in table {
            let code = refs
                .get(row.name.as_str())
                .ok_or_else(|| bad("missing confirmation sample"))?;
            codes.push(code.bytes().map(mask).collect());
            used.insert(row.name.as_str());
        }
        if used.len() != refs.len() {
            return Err(bad("unknown sample in confirmation sheet"));
        }
        Ok(Self {
            source,
            codes,
            correct_one,
        })
    }
    pub fn agrees(&self, index: usize, reads: &[Read; 4]) -> bool {
        self.matches(index, &reads[self.source].seq)
    }

    pub fn width(&self) -> usize {
        self.codes[0].len()
    }

    pub fn matches(&self, index: usize, observed: &[u8]) -> bool {
        let expected = &self.codes[index];
        let Some(call) = observed.get(..expected.len()) else {
            return false;
        };
        if call == expected {
            return true;
        }
        if !self.correct_one {
            return false;
        }
        let mut mismatch = false;
        for (&base, &reference) in call.iter().zip(expected) {
            if base != reference {
                if mismatch || !base.is_power_of_two() {
                    return false;
                }
                mismatch = true;
            }
        }
        true
    }
}
