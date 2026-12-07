use super::{bad, mask, Sample, Stream};
use std::{
    collections::{HashMap, HashSet},
    fs, io,
    path::Path,
};

/// Resolve and validate the entire model before extending the reference table.
pub(super) fn load(
    path: &Path,
    cohort: &str,
    table: &mut Vec<Sample>,
    streams: &[Stream],
) -> io::Result<()> {
    let mut observations = streams.iter().filter(|s| s.source == 0);
    let r1 = observations
        .next()
        .ok_or_else(|| bad("missing R1 stream"))?;
    let alphabet: HashSet<_> = b"ACGT".iter().map(|b| r1.alphabet[*b as usize]).collect();
    if observations.next().is_some()
        || alphabet.len() != 4
        || !alphabet.iter().all(|m| m.is_power_of_two())
    {
        return Err(bad(
            "barcode aliases require a single four-base R1 observation",
        ));
    }
    let width = table
        .first()
        .ok_or_else(|| bad("barcode aliases require a sample sheet"))?
        .parts[0]
        .len();
    let mut names = HashMap::new();
    let mut sequences = HashSet::new();
    for (i, s) in table.iter().enumerate() {
        let seq = &s.parts[0];
        if width == 0
            || seq.len() != width
            || seq.iter().any(|m| !m.is_power_of_two())
            || s.parts[1..].iter().any(|p| !p.is_empty())
            || names.insert(s.name.as_str(), i).is_some()
            || !sequences.insert(seq.clone())
        {
            return Err(bad(
                "barcode aliases require unique equal-length A/C/G/T R1 prefixes and sample names",
            ));
        }
    }
    let text = fs::read_to_string(path)?;
    let mut lines = text.lines();
    if cohort.is_empty()
        || lines.next().and_then(|s| s.split_once('\t'))
            != Some(("segpe-barcode-aliases-v1", cohort))
    {
        return Err(bad("barcode alias format or cohort differs"));
    }
    let mut declared = HashSet::new();
    let mut extra = Vec::new();
    for line in lines {
        let mut fields = line.split('\t');
        let (Some(kind), Some(name), Some(seq), None) =
            (fields.next(), fields.next(), fields.next(), fields.next())
        else {
            return Err(bad("invalid barcode alias row"));
        };
        let i = *names
            .get(name)
            .ok_or_else(|| bad("unknown sample in barcode aliases"))?;
        if seq.len() != width || !seq.bytes().all(|b| b"ACGT".contains(&b)) {
            return Err(bad("invalid sequence in barcode aliases"));
        }
        let bases: Vec<_> = seq.bytes().map(mask).collect();
        let reference = &table[i].parts[0];
        match kind {
            "barcode" if &bases == reference && declared.insert(i) => {}
            "alias"
                if bases.iter().zip(reference).filter(|(a, b)| a != b).count() == 1
                    && sequences.insert(bases.clone()) =>
            {
                let mut parts: [Vec<u8>; 6] = Default::default();
                parts[0] = bases;
                extra.push(Sample {
                    name: name.to_owned(),
                    parts,
                });
            }
            _ => {
                return Err(bad(
                    "duplicate, conflicting or mismatched barcode alias declaration",
                ))
            }
        }
    }
    if declared.len() != table.len() {
        return Err(bad("incomplete barcode alias panel"));
    }
    table.extend(extra);
    Ok(())
}
