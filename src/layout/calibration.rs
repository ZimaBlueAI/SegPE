use super::quality::{error_probability, Evidence};
use super::{bad, mask, Sample};
use std::{
    collections::{HashMap, HashSet},
    fs, io,
    path::Path,
};

type Matrix = [[Evidence; 4]; 4];

pub(super) struct Calibration {
    pub(super) segment: usize,
    pub(super) conditions: Option<String>,
    matrices: Vec<Matrix>,
    // Direct offsets for the common short barcode case. Sparse, long segments
    // keep storage proportional to the number of observed calibration cells.
    offsets: Vec<[usize; 94]>,
    overflow: HashMap<(usize, usize), usize>,
}

impl Calibration {
    pub fn load(path: &Path, cohort: &str, table: &[Sample]) -> io::Result<Self> {
        let text = fs::read_to_string(path)?;
        let mut lines = text.lines();
        let header: Vec<_> = lines.next().unwrap_or("").split('\t').collect();
        if header.len() != 3 || header[0] != "segpe-substitutions-v1" || header[1] != cohort {
            return Err(bad("calibration format or cohort does not match"));
        }
        let segment = [
            "R1-prefix",
            "R1-suffix",
            "R2-prefix",
            "R2-suffix",
            "I1",
            "I2",
        ]
        .iter()
        .position(|s| *s == header[2])
        .ok_or_else(|| bad("invalid calibration segment"))?;
        let width = table[0].parts[segment].len();
        let mut panel = HashMap::new();
        let mut counts = HashMap::new();
        let mut conditions = None;
        for line in lines {
            let fields: Vec<_> = line.split('\t').collect();
            match fields.as_slice() {
                ["conditions", digest] if conditions.is_none() && digest.len() == 64
                    && digest.bytes().all(|b| b.is_ascii_hexdigit()) => {
                    conditions = Some(digest.to_string());
                }
                ["barcode", name, seq]
                    if !name.is_empty()
                        && seq.len() == width
                        && seq.bytes().all(|c| b"ACGT".contains(&c)) =>
                {
                    if panel
                        .insert(*name, seq.bytes().map(mask).collect::<Vec<_>>())
                        .is_some()
                    {
                        return Err(bad("duplicate barcode in calibration"));
                    }
                }
                ["count", position, base, bin, values @ ..] if values.len() == 4 => {
                    let pos: usize = position
                        .parse()
                        .map_err(|_| bad("invalid calibration position"))?;
                    let bin: usize = bin.parse().map_err(|_| bad("invalid calibration Q bin"))?;
                    let r = ["A", "C", "G", "T"]
                        .iter()
                        .position(|b| b == base)
                        .ok_or_else(|| bad("invalid reference base in calibration"))?;
                    if pos >= width || bin > 18 {
                        return Err(bad("calibration coordinate outside segment"));
                    }
                    let mut row = [0.; 4];
                    for (field, count) in values.iter().zip(&mut row) {
                        *count = field
                            .parse::<u64>()
                            .map_err(|_| bad("invalid calibration count"))?
                            as f64;
                    }
                    let rows = counts.entry((pos, bin)).or_insert([None; 4]);
                    if rows[r].replace(row).is_some() {
                        return Err(bad("duplicate calibration count row"));
                    }
                }
                _ => return Err(bad("invalid calibration TSV row")),
            }
        }
        let names: HashSet<_> = table.iter().map(|s| s.name.as_str()).collect();
        if counts.is_empty()
            || width == 0
            || names.len() != panel.len()
            || table
                .iter()
                .any(|s| panel.get(s.name.as_str()) != Some(&s.parts[segment]))
        {
            return Err(bad(
                "calibration barcodes or sample names do not match the sample sheet",
            ));
        }

        let mut matrices = Vec::new();
        let mut offsets = vec![[usize::MAX; 94]; width.min(32)];
        let mut overflow = HashMap::new();
        for ((pos, bin), rows) in counts {
            for q in bin * 5..=(bin * 5 + 4).min(93) {
                let error = error_probability(q);
                let probability: [[f64; 4]; 4] = std::array::from_fn(|r| {
                    let counts = rows[r].unwrap_or([0.; 4]);
                    let total = 32. + counts.iter().sum::<f64>();
                    std::array::from_fn(|b| {
                        let prior = if r == b { 1. - error } else { error / 3. };
                        (counts[b] + 32. * prior) / total
                    })
                });
                let matrix = std::array::from_fn(|r| {
                    std::array::from_fn(|b| {
                        let sum = probability.iter().map(|row| row[b]).sum::<f64>();
                        Evidence::new(probability[r][b], sum)
                    })
                });
                if let Some(row) = offsets.get_mut(pos) {
                    row[q] = matrices.len();
                } else {
                    overflow.insert((pos, q), matrices.len());
                }
                matrices.push(matrix);
            }
        }
        Ok(Self {
            segment,
            conditions,
            matrices,
            offsets,
            overflow,
        })
    }

    pub fn get(
        &self,
        part: usize,
        pos: usize,
        q: usize,
        reference: u8,
        obs: u8,
    ) -> Option<Evidence> {
        if part != self.segment {
            return None;
        }
        let index = match self.offsets.get(pos) {
            Some(row) => row[q],
            None => *self.overflow.get(&(pos, q))?,
        };
        let matrix = self.matrices.get(index)?;
        Some(matrix[reference.trailing_zeros() as usize][obs.trailing_zeros() as usize])
    }
}
