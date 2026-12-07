use super::{bad, substitutions::pack, HashMap, Read, Sample};
use std::io;

struct EndIndex {
    #[cfg(feature="experimental-udi-neighbors")]
    pre: Option<precomputed_experiment::Neighbors>,
    width: usize,
    rows: HashMap<u64, usize>,
    halves: [HashMap<u64, Vec<(u64, usize)>>; 2],
}

impl EndIndex {
    fn build(table: &[Sample], part: usize) -> io::Result<Self> {
        let width = table.first().map_or(0, |s| s.parts[part].len());
        if !(1..=32).contains(&width) {
            return Err(bad("UDI indexes must contain 1 to 32 A/C/G/T bases"));
        }
        let mut rows = HashMap::with_capacity(table.len());
        for (i, sample) in table.iter().enumerate() {
            let seq = &sample.parts[part];
            let code = pack(seq).filter(|_| seq.len() == width).ok_or_else(|| {
                bad("UDI indexes on each end must have a fixed length and contain only A/C/G/T")
            })?;
            if rows.insert(code, i).is_some() {
                return Err(bad(
                    "UDI rescue requires each index on each end to identify a unique row",
                ));
            }
        }
        let mut halves: [HashMap<u64, Vec<(u64, usize)>>; 2] = Default::default();
        let shift = 2 * (width / 2);
        for (&code, &row) in &rows {
            halves[0].entry(code >> shift).or_default().push((code,row));
            halves[1].entry(code & ((1 << shift)-1)).or_default().push((code,row));
        }
        let end=Self {width,rows,halves,#[cfg(feature="experimental-udi-neighbors")] pre:None};
        #[cfg(feature="experimental-udi-neighbors")] let end={let mut e=end;e.pre=precomputed_experiment::Neighbors::build(&e);e};
        Ok(end)
    }

    fn candidate(&self, read: &Read, max_quality_byte: u8) -> Option<(usize, usize)> {
        #[cfg(feature="experimental-udi-neighbors")] if let Some(n)=&self.pre{return n.lookup(self,read,max_quality_byte);}
        if read.seq.len() != self.width {
            return None;
        }
        let code = pack(&read.seq)?;
        if let Some(&row) = self.rows.get(&code) {
            return Some((row, 0));
        }
        // If all bases are confident there can be no admissible correction.
        if read.qual.iter().all(|&q| q > max_quality_byte) {
            return None;
        }
        // A single substitution leaves exactly one half identical. For sparse
        // buckets, verify actual panel codes instead of probing every mutant.
        let shift = 2 * (self.width / 2);
        let hi = self.halves[0].get(&(code >> shift)).map(Vec::as_slice).unwrap_or(&[]);
        let lo = self.halves[1].get(&(code & ((1 << shift)-1))).map(Vec::as_slice).unwrap_or(&[]);
        if hi.len()+lo.len() < 3*self.width {
            let mut hit = None;
            for &(other,row) in hi.iter().chain(lo) {
                let xor = code ^ other;
                let mismatches = (xor | (xor >> 1)) & 0x5555_5555_5555_5555;
                if mismatches.count_ones() != 1 { continue; }
                let pos = self.width-1-(mismatches.trailing_zeros() as usize / 2);
                if hit.is_some() || read.qual.get(pos).is_none_or(|&q| q > max_quality_byte) { return None; }
                hit = Some((row,1));
            }
            return hit;
        }
        let mut candidate = None;
        for (pos, &quality) in read.qual.iter().enumerate() {
            let shift = 2 * (self.width - 1 - pos);
            for change in 1..=3u64 {
                if let Some(&row) = self.rows.get(&(code ^ (change << shift))) {
                    // A second one-edit neighbor makes this end ambiguous, even if
                    // one of the two candidate corrections has a better Phred score.
                    if candidate.is_some() || quality > max_quality_byte {
                        return None;
                    }
                    candidate = Some((row, 1));
                }
            }
        }
        candidate
    }
}

pub(super) struct Panel {
    i1: EndIndex,
    i2: EndIndex,
    budget: usize,
    max_quality_byte: u8,
}

impl Panel {
    pub(super) fn build(table: &[Sample], budget: usize, max_q: u8) -> io::Result<Self> {
        if !(1..=2).contains(&budget) || max_q > 93 {
            return Err(bad(
                "UDI rescue requires --errors 1 or 2 and a Phred cutoff from 0 to 93",
            ));
        }
        if table
            .iter()
            .any(|sample| sample.parts[..4].iter().any(|s| !s.is_empty()))
        {
            return Err(bad(
                "UDI rescue requires a panel of I1/I2 indexes without inline segments",
            ));
        }
        Ok(Self {
            i1: EndIndex::build(table, 4)?,
            i2: EndIndex::build(table, 5)?,
            budget,
            max_quality_byte: 33 + max_q,
        })
    }

    pub(super) fn lookup(&self, i1: &Read, i2: &Read) -> Option<usize> {
        let (left, edits1) = self.i1.candidate(i1, self.max_quality_byte)?;
        // If I1 spent the entire edit budget, an exact I2 is the only
        // admissible confirmation. Do not enumerate one-edit I2 neighbors.
        if edits1 == self.budget {
            if i2.seq.len() != self.i2.width { return None; }
            let right = *self.i2.rows.get(&pack(&i2.seq)?)?;
            return (left == right).then_some(left);
        }
        let (right, edits2) = self.i2.candidate(i2, self.max_quality_byte)?;
        (left == right && edits1 + edits2 <= self.budget).then_some(left)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample(i1: &[u8], i2: &[u8]) -> Sample {
        let mut parts: [Vec<u8>; 6] = Default::default();
        parts[4] = i1.to_vec();
        parts[5] = i2.to_vec();
        Sample {
            name: format!("{i1:?}"),
            parts,
        }
    }

    fn read(seq: &[u8], qual: &[u8]) -> Read {
        Read {
            name: Vec::new(),
            seq: seq.to_vec(),
            qual: qual.to_vec(),
        }
    }

    #[test]
    fn pairs_must_agree_and_respect_quality_and_budget() {
        let table = [
            sample(&[1, 1, 1], &[2, 2, 2]),
            sample(&[4, 4, 4], &[8, 8, 8]),
        ];
        let p = Panel::build(&table, 2, 10).unwrap();
        let edited = read(&[1, 2, 1], b"I+I");
        let other = read(&[2, 4, 2], b"I!I");
        assert_eq!(p.lookup(&edited, &other), Some(0));
        assert_eq!(
            Panel::build(&table, 1, 10).unwrap().lookup(&edited, &other),
            None
        );
        for (left, right) in [
            (read(&[1, 2, 1], b"I,I"), read(&[2, 2, 2], b"III")),
            (read(&[1, 1, 1], b"III"), read(&[8, 8, 8], b"III")),
            (read(&[1, 15, 1], b"I!I"), read(&[2, 2, 2], b"III")),
            (read(&[1, 1], b"II"), read(&[2, 2, 2], b"III")),
        ] {
            assert_eq!(p.lookup(&left, &right), None);
        }
        assert!(Panel::build(&[sample(&[1], &[1]), sample(&[1], &[2])], 1, 10).is_err());
    }

    #[test]
    fn split_index_matches_exhaustive_panel_oracle() {
        let bases = [1,2,4,8];
        for width in [1usize,3,4,32] {
            let seq = |n:usize| (0..width).map(|i| bases[(n >> (2*(i%3))) & 3]).collect::<Vec<_>>();
            let table:Vec<_>=(0..if width==1 {3} else {24}).map(|n|sample(&seq(n),&seq(n))).collect();
            let index=EndIndex::build(&table,4).unwrap();
            for n in 0..64 { for pos in 0..width {
                let mut obs=seq(n); obs[pos]=bases[(bases.iter().position(|b| *b==obs[pos]).unwrap()+1)%4];
                let mut qual=vec![b'I';width]; qual[pos]=b'!';
                let mut candidates=vec![]; let mut exact=None;
                for (row,s) in table.iter().enumerate() {
                    let diff:Vec<_>=obs.iter().zip(&s.parts[4]).enumerate().filter(|(_, (a,b))| a!=b).map(|(i,_)|i).collect();
                    if diff.is_empty(){exact=Some((row,0));} else if diff.len()==1 { candidates.push((row,diff[0])); }
                }
                let expected=exact.or_else(||match candidates.as_slice(){[(row,i)] if qual[*i]<=b'+' =>Some((*row,1)),_=>None});
                assert_eq!(index.candidate(&read(&obs,&qual),b'+'),expected);
            }}
        }
    }

    #[test]
    fn nearby_alternatives_remain_unassigned() {
        let table = [sample(&[1, 1], &[2, 2]), sample(&[2, 2], &[8, 8])];
        let p = Panel::build(&table, 1, 10).unwrap();
        assert_eq!(p.lookup(&read(&[1, 2], b"I!"), &read(&[2, 2], b"II")), None);
        assert_eq!(
            p.lookup(&read(&[1, 1], b"II"), &read(&[2, 2], b"II")),
            Some(0)
        );
    }
}

// Experimental alternative inspired by splitcode (Bioinformatics btae331).
// Allocated only in explicit experimental builds.
#[cfg(any(test,feature="experimental-udi-neighbors"))]
mod precomputed_experiment {
    use super::*;
    #[cfg(test)]
    use std::{hint::black_box, time::Instant};
    pub(super) struct Neighbors(HashMap<u64, Option<(usize, usize)>>);
    impl Neighbors {
        pub(super) fn build(end: &EndIndex) -> Option<Self> {
            let n=end.rows.len().checked_mul(3*end.width)?;
            if n>262144 {return None;}
            let mut map=HashMap::with_capacity(n);
            for (&key,&row) in &end.rows {for pos in 0..end.width {for x in 1..=3 {
                map.entry(key^(x<<(2*(end.width-1-pos)))).and_modify(|v|*v=None).or_insert(Some((row,pos)));
            }}}
            Some(Self(map))
        }
        pub(super) fn lookup(&self,end:&EndIndex,r:&Read,cut:u8)->Option<(usize,usize)> {
            if r.seq.len()!=end.width || r.qual.len()!=end.width{return None;}
            let key=pack(&r.seq)?;
            if let Some(&row)=end.rows.get(&key){return Some((row,0));}
            let (row,pos)=(*self.0.get(&key)?)?;
            (r.qual[pos]<=cut).then_some((row,1))
        }
    }
    #[test]
    fn compare_two_candidate_indexes() {
        for dense in [false,true] {for size in [96usize,384] {
            let table:Vec<_>=(0..size).map(|i|{let key=if dense{i}else{(i*40503+691)&65535};let seq:Vec<_>=(0..8).rev().map(|j|1<<((key>>(2*j))&3)).collect();let mut parts:[Vec<u8>;6]=Default::default();parts[4]=seq;Sample{name:i.to_string(),parts}}).collect();
            let start=Instant::now();let end=EndIndex::build(&table,4).unwrap();let split_build=start.elapsed();let start=Instant::now();let n=Neighbors::build(&end).unwrap();let extra_build=start.elapsed();
            let queries:Vec<_>=(0..32768).map(|k| {let mut seq=table[(k*17)%size].parts[4].clone();let mut qual=vec![b'I';8];let pos=(k/5)%8;if k%5!=0 {seq[pos]=1<<((seq[pos].trailing_zeros()+1+(k/40%3) as u32)%4);if k%5!=1{qual[pos]=b'!';}}Read{name:vec![],seq,qual}}).collect();
            for r in &queries {assert_eq!(n.lookup(&end,r,b'+'),end.candidate(r,b'+'));}
            let measure=|pre:bool| {let start=Instant::now();for _ in 0..8{for r in &queries {black_box(if pre{n.lookup(&end,black_box(r),b'+')}else{end.candidate(black_box(r),b'+')});}}start.elapsed().as_micros()};
            println!("size={size} dense={dense} entries={} split_build_us={} additional_build_us={} split_us=[{},{}] pre_us=[{},{}]",n.0.len(),split_build.as_micros(),extra_build.as_micros(),measure(false),{let a=measure(true);let b=measure(true);let c=measure(false);println!("reverse_order pre_us=[{a},{b}] split_us={c}");c},measure(true),measure(true));
        }}
    }
}
