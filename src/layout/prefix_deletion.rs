use super::{bad, quality_boundary, Read, Sample};
use std::collections::HashMap;
use std::io;

struct Candidates {
    width: usize,
    rows: HashMap<Vec<u8>, (usize, bool)>,
}
impl Candidates {
    fn insert(&mut self, code: Vec<u8>, row: usize) {
        self.rows
            .entry(code)
            .and_modify(|entry| entry.1 = true)
            .or_insert((row, false));
    }
    fn find(&self, read: &[u8]) -> Option<(usize, usize, bool)> {
        self.rows
            .get(read.get(..self.width)?)
            .map(|&(row, tie)| (row, self.width, tie))
    }
}
/// Infer the one contiguous deletion consistent with independently bounded
/// control barcodes. A repetitive control may support several placements.
fn infer_deletion(reader: impl io::BufRead, width: usize) -> io::Result<(usize, usize)> {
    let mut compatible: Option<Vec<(usize, usize)>> = None;
    for (line_no, line) in reader.lines().enumerate() {
        let line = line?;
        let fields = line.trim_end();
        if fields.is_empty() || fields.starts_with('#') {
            continue;
        }
        let (reference, observed) = fields.split_once('\t').ok_or_else(|| {
            bad(format!(
                "expected reference and observed barcode at control line {}",
                line_no + 1
            ))
        })?;
        if reference.len() != width
            || observed.is_empty()
            || observed.len() > width
            || !reference
                .bytes()
                .chain(observed.bytes())
                .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
        {
            return Err(bad(format!(
                "invalid control barcode at line {}",
                line_no + 1
            )));
        }
        if reference == observed {
            continue;
        }
        let loss = width - observed.len();
        let matches =
            |i: usize| reference[..i] == observed[..i] && reference[i + loss..] == observed[i..];
        let candidates =
            compatible.get_or_insert_with(|| (0..=observed.len()).map(|i| (i, loss)).collect());
        candidates.retain(|&(i, n)| n == loss && loss > 0 && matches(i));
        if candidates.is_empty() {
            return Err(bad(
                "controls do not support a single reproducible deletion",
            ));
        }
    }
    match compatible.as_deref() {
        Some(&[event]) => Ok(event),
        _ => Err(bad(
            "controls must uniquely identify one deletion position and length",
        )),
    }
}
pub(super) struct Index {
    intact: Candidates,
    deleted: Candidates,
}
impl Index {
    pub(super) fn build(table: &[Sample], region: &str) -> io::Result<Self> {
        let invalid = || {
            bad("R1 deletion needs START:LENGTH inside the barcode, with one or more remaining bases")
        };
        let width = table.first().ok_or_else(invalid)?.parts[0].len();
        let (start, len) = if let Some((start, len)) = region
            .split_once(':')
            .filter(|(start, _)| start.bytes().all(|b| b.is_ascii_digit()))
        {
            let first = start.parse::<usize>().map_err(|_| invalid())?;
            (
                first.checked_sub(1).ok_or_else(invalid)?,
                len.parse().map_err(|_| invalid())?,
            )
        } else {
            let controls = std::fs::File::open(region)?;
            infer_deletion(std::io::BufReader::new(controls), width)?
        };
        let end = start.checked_add(len).ok_or_else(invalid)?;
        if len == 0 || end > width || len >= width {
            return Err(invalid());
        }
        let mut intact = Candidates {
            width,
            rows: HashMap::new(),
        };
        let mut deleted = Candidates {
            width: width - len,
            rows: HashMap::new(),
        };
        for (i, row) in table.iter().enumerate() {
            let code = &row.parts[0];
            if code.len() != width
                || row.parts[1..].iter().any(|p| !p.is_empty())
                || !code.iter().all(|c| c.is_power_of_two())
            {
                return Err(bad(
                    "R1 deletion requires fixed literal R1-prefix-only sample barcodes",
                ));
            }
            intact.insert(code.clone(), i);
            deleted.insert([&code[..start], &code[end..]].concat(), i);
        }
        Ok(Self { intact, deleted })
    }
    pub(super) fn call(&self, read: &Read, gap: Option<u8>) -> Option<(usize, usize, bool)> {
        let full = self.intact.find(&read.seq);
        let short = self.deleted.find(&read.seq);
        match (full, short) {
            (Some(full), Some(short)) => {
                if let Some(gap) = gap {
                    let f = quality_boundary(&read.qual, false, full.1, 0, gap).is_some();
                    let s = quality_boundary(&read.qual, false, short.1, 0, gap).is_some();
                    if f != s {
                        return Some(if f { full } else { short });
                    }
                }
                Some((full.0, full.1, true))
            }
            (full, short) => full.or(short),
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn calibration_requires_an_identifiable_shared_event() {
        let infer = |s: &str| infer_deletion(s.as_bytes(), 4);
        assert_eq!(infer("AAAA\tAAA\nACGT\tACT\n").unwrap(), (2, 1));
        for s in [
            "AAAA\tAAA",
            "ACGT\tACGT",
            "ACGT\tACT\nACGT\tAGT",
            "ACGT\tANG",
            "ACGT\tATGT",
        ] {
            assert!(infer(s).is_err());
        }
    }
    fn row(seq: Vec<u8>) -> Sample {
        let mut parts: [Vec<u8>; 6] = Default::default();
        parts[0] = seq;
        Sample {
            name: "a".into(),
            parts,
        }
    }
    #[test]
    fn collision_can_have_same_identity_and_different_boundary() {
        let rows = [row(vec![1; 8])];
        let ix = Index::build(&rows, "4:2").unwrap();
        let mut read = Read {
            seq: vec![1; 12],
            qual: vec![73; 12],
            ..Default::default()
        };
        assert_eq!(ix.call(&read, None), Some((0, 8, true)));
        assert_eq!(ix.call(&read, Some(10)), Some((0, 8, true)));
        read.qual[..6].fill(53);
        assert_eq!(ix.call(&read, Some(10)), Some((0, 6, false)));
        assert!(Index::build(&rows, "0:2").is_err());
        assert!(Index::build(&rows, "8:2").is_err());
        assert!(Index::build(&rows, "1:8").is_err());
    }
}
