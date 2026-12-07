use super::{bad, mask, Read, Sample};
use std::{collections::HashMap, fs, io, path::Path};

/// One explicitly positioned amplicon in oriented R1. Two high-quality SNP
/// contradictions can veto a corrected index call; no new calls are created.
pub(super) struct Panel {
    offset: usize,
    pattern: Vec<u8>,
    snps: [usize; 2],
    allowed: Vec<[u8; 2]>,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn requires_two_high_quality_contradictions_and_intact_flanks() {
        let panel = Panel {offset:1, pattern:vec![1,15,2,15,4], snps:[1,3],
                           allowed:vec![[1|4,2]]};
        let mut read = Read{name:vec![], seq:vec![8,1,8,2,4,4], qual:vec![63;6]};
        assert!(panel.excludes(0,&read));
        read.qual[2]=62;
        assert!(!panel.excludes(0,&read));
        read.qual[2]=63;
        for value in [1,4,15] {
            read.seq[2]=value;
            assert!(!panel.excludes(0,&read));
        }
        read.seq[2]=8;
        read.seq[3]=4;
        assert!(!panel.excludes(0,&read));
        read.seq.pop();
        assert!(!panel.excludes(0,&read));
    }
}

impl Panel {
    pub fn load(path: &Path, samples: &[Sample]) -> io::Result<Self> {
        let text = fs::read_to_string(path)?;
        let mut lines = text.lines();
        let header: Vec<_> = lines.next().unwrap_or("").split('\t').collect();
        let ["r1-two-snp-v1", offset, left, middle, right] = header.as_slice() else {
            return Err(bad("expected r1-two-snp-v1, offset, left, middle and right flanks"));
        };
        let offset: usize = offset.parse().map_err(|_| bad("invalid R1 fingerprint offset"))?;
        if left.len() < 8 || right.len() < 8 || middle.is_empty() ||
            ![left, middle, right].iter().all(|s| s.bytes().all(|b| b"ACGT".contains(&b))) {
            return Err(bad("expected literal fingerprint flanks and a nonempty spacer"));
        }
        let snps = [left.len(), left.len()+1+middle.len()];
        let pattern: Vec<_> = format!("{left}N{middle}N{right}").bytes().map(mask).collect();
        offset.checked_add(pattern.len()).ok_or_else(|| bad("fingerprint offset overflows"))?;
        let mut panel = HashMap::new();
        for line in lines {
            let row: Vec<_> = line.split('\t').collect();
            let [name, a, b] = row.as_slice() else { return Err(bad("invalid fingerprint sample row")); };
            let alleles = [mask(a.as_bytes().first().copied().unwrap_or(0)),mask(b.as_bytes().first().copied().unwrap_or(0))];
            if a.len()!=1 || b.len()!=1 || alleles.contains(&0) || panel.insert(*name,alleles).is_some() {
                return Err(bad("invalid or duplicate fingerprint genotype"));
            }
        }
        if panel.len()!=samples.len() {return Err(bad("fingerprint panel size differs from sample sheet"));}
        let allowed = samples.iter().map(|s| panel.get(s.name.as_str()).copied()
            .ok_or_else(||bad("fingerprint missing a sample"))).collect::<io::Result<_>>()?;
        Ok(Self {offset,pattern,snps,allowed})
    }

    pub fn excludes(&self, row: usize, read: &Read) -> bool {
        self.matches(row,read) == Some(0)
    }

    pub fn matches(&self, row: usize, read: &Read) -> Option<usize> {
        if self.allowed[row].contains(&15) {
            return None; // N supplies no independent evidence of identity.
        }
        let seq = read.seq.get(self.offset..self.offset+self.pattern.len())?;
        if !self.snps.iter().all(|&p| seq[p].is_power_of_two() && read.qual[self.offset+p]>=63)
            || !self.pattern.iter().zip(seq).all(|(&wanted,&observed)| wanted==15 || wanted==observed) {
            return None;
        }
        Some(self.snps.iter().enumerate().filter(|&(i,&p)| self.allowed[row][i]&seq[p]!=0).count())
    }
}
