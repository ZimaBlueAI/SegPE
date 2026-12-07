//! Word-isolated 8-base R1 Phred rescue and optional self-training from sequencing reads.
use super::{bad, mask, record, substitutions, Read, Sample, Stream};
use memchr::memmem;
use std::collections::{HashMap, HashSet};
use std::io;
use std::path::Path;

#[derive(Clone, Copy, Debug)]
pub(super) struct GateParams {
    pub tau: f64,
    pub gamma: f64,
    pub min_anchor: u8,
}

impl GateParams {
    pub const STRICT: Self = Self {
        tau: 0.048,
        gamma: 5.0,
        min_anchor: 0,
    };
    pub const ACC: Self = Self {
        tau: 0.01,
        gamma: 0.0,
        min_anchor: 0,
    };

    pub fn parse(spec: &str) -> io::Result<Self> {
        match spec {
            "strict" => Ok(Self::STRICT),
            "acc" | "balanced" => Ok(Self::ACC),
            _ => {
                let parts: Vec<&str> = spec.split(',').collect();
                if parts.len() != 3 {
                    return Err(bad("expected strict, acc, or TAU,GAMMA,MIN_ANCHOR"));
                }
                let tau: f64 = parts[0].parse().map_err(|_| bad("invalid tau"))?;
                let gamma: f64 = parts[1].parse().map_err(|_| bad("invalid gamma"))?;
                let min_anchor: u8 = parts[2].parse().map_err(|_| bad("invalid min_anchor"))?;
                if !tau.is_finite()
                    || tau <= 0.0
                    || !gamma.is_finite()
                    || gamma < 0.0
                    || min_anchor > 93
                {
                    return Err(bad("isolated Phred gate parameters out of range"));
                }
                Ok(Self {
                    tau,
                    gamma,
                    min_anchor,
                })
            }
        }
    }
}

pub(super) struct Scorer {
    exact: Box<[u16; 65536]>,
    isolated: Box<[(u16, u8); 65536]>,
    learned_alias: Box<[u16; 65536]>,
    direct_readthrough: Option<([u8; 8], u8)>,
    num: [f64; 94],
    pen: [f64; 94],
    params: GateParams,
}

fn pack_ascii_8(bytes: &[u8]) -> Option<usize> {
    if bytes.len() < 8 {
        return None;
    }
    let mut key = 0_usize;
    for &b in &bytes[..8] {
        let bits = match b.to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => return None,
        };
        key = (key << 2) | bits;
    }
    Some(key)
}

fn hamming_8(mut a: usize, mut b: usize) -> u32 {
    let mut d = 0;
    for _ in 0..8 {
        if (a & 3) != (b & 3) {
            d += 1;
        }
        a >>= 2;
        b >>= 2;
    }
    d
}

fn wilson_lower_z2(hits: u64, total: u64) -> f64 {
    if total == 0 {
        return 0.0;
    }
    let n = total as f64;
    let p = hits as f64 / n;
    (p + 2.0 / n - 2.0 * (p * (1.0 - p) / n + 1.0 / (n * n)).sqrt()) / (1.0 + 4.0 / n)
}

impl Scorer {
    pub fn build(
        table: &[Sample],
        params: GateParams,
        controls: Option<&Path>,
    ) -> io::Result<Self> {
        if table.is_empty() || table.len() >= usize::from(u16::MAX - 1) {
            return Err(bad("isolated Phred rescue requires 1..65534 samples"));
        }
        let mut exact = Box::new([u16::MAX; 65536]);
        let mut by_name: HashMap<&str, Vec<(usize, usize)>> = HashMap::new();
        let mut known_names: HashSet<&str> = HashSet::new();
        for (idx, s) in table.iter().enumerate() {
            if s.parts[0].len() != 8
                || !s.parts[0].iter().all(|b| b.is_power_of_two())
                || s.parts[1..].iter().any(|v| !v.is_empty())
            {
                return Err(bad(
                    "isolated Phred rescue requires literal 8-base R1 prefixes only",
                ));
            }
            let code = substitutions::pack(&s.parts[0]).unwrap() as usize;
            if exact[code] != u16::MAX && table[exact[code] as usize].name != s.name {
                return Err(bad("conflicting exact 8-base R1 prefixes in sample sheet"));
            }
            exact[code] = idx as u16;
            by_name.entry(&s.name).or_default().push((idx, code));
            known_names.insert(&s.name);
        }

        const EMPTY: u16 = u16::MAX;
        const COLLISION: u16 = u16::MAX - 1;
        let mut isolated = Box::new([(EMPTY, 0_u8); 65536]);
        for (idx, s) in table.iter().enumerate() {
            let code = substitutions::pack(&s.parts[0]).unwrap() as usize;
            for pos in 0..8_usize {
                let shift = 2 * (7 - pos);
                for delta in 1..=3_usize {
                    let nb = code ^ (delta << shift);
                    if exact[nb] != EMPTY {
                        continue;
                    }
                    let cur = isolated[nb].0;
                    if cur == EMPTY {
                        isolated[nb] = (idx as u16, pos as u8);
                    } else if cur != COLLISION && table[cur as usize].name != s.name {
                        isolated[nb] = (COLLISION, 0);
                    }
                }
            }
        }

        let mut learned_alias = Box::new([u16::MAX; 65536]);
        if let Some(path) = controls {
            let text = std::fs::read_to_string(path)?;
            let mut ctrl_obs: HashMap<usize, Vec<(u16, u32)>> = HashMap::new();
            for line in text.lines() {
                if line.is_empty() {
                    continue;
                }
                let mut parts = line.split('\t');
                let (Some(label), Some(word), Some(q), None) =
                    (parts.next(), parts.next(), parts.next(), parts.next())
                else {
                    return Err(bad("expected control label, barcode and Phred+33"));
                };
                if word.len() != 8
                    || q.len() != 8
                    || !word.bytes().all(|b| b"ACGTacgt".contains(&b))
                    || !q.bytes().all(|v| (33..=126).contains(&v))
                    || !(label == "UNKNOWN" || known_names.contains(label))
                {
                    return Err(bad("invalid control observation"));
                }
                if q.bytes().any(|v| v < 63) {
                    continue;
                }
                let obs_key = pack_ascii_8(word.as_bytes()).unwrap();
                if exact[obs_key] != EMPTY {
                    continue;
                }
                if label == "UNKNOWN" {
                    let bucket = ctrl_obs.entry(obs_key).or_default();
                    if let Some(entry) = bucket.iter_mut().find(|x| x.0 == u16::MAX) {
                        entry.1 += 1;
                    } else {
                        bucket.push((u16::MAX, 1));
                    }
                    continue;
                }
                if let Some(rows) = by_name.get(label) {
                    if let Some(&(sample_idx, _)) =
                        rows.iter().find(|&&(_, ref_code)| hamming_8(obs_key, ref_code) == 1)
                    {
                        let bucket = ctrl_obs.entry(obs_key).or_default();
                        if let Some(entry) = bucket.iter_mut().find(|x| x.0 == sample_idx as u16) {
                            entry.1 += 1;
                        } else {
                            bucket.push((sample_idx as u16, 1));
                        }
                    }
                }
            }
            for (obs_key, counts) in ctrl_obs {
                let total: u64 = counts.iter().map(|x| u64::from(x.1)).sum();
                if let Some(&(best_sample, best_cnt)) =
                    counts.iter().filter(|x| x.0 != u16::MAX).max_by_key(|x| x.1)
                {
                    if best_cnt >= 3 && wilson_lower_z2(u64::from(best_cnt), total) > 0.70 {
                        learned_alias[obs_key] = best_sample;
                    }
                }
            }
        }

        let num = std::array::from_fn(|q| {
            let e = (10_f64.powf(-(q as f64) / 10.0)).min(0.75);
            e / (3.0 * (1.0 - e))
        });
        let pen = std::array::from_fn(|q| {
            let e = (10_f64.powf(-(q as f64) / 10.0)).min(0.75);
            e / (1.0 - e)
        });

        Ok(Self {
            exact,
            isolated,
            learned_alias,
            direct_readthrough: None,
            num,
            pen,
            params,
        })
    }

    pub fn self_train(
        &mut self,
        stream: &Stream,
        table: &[Sample],
        adapter_seq: Option<&str>,
        satellite: bool,
    ) -> io::Result<()> {
        let mut reader = crate::utils::open_compressed(
            &stream.path.to_string_lossy(),
            stream.map.as_deref().unwrap_or(&[]),
        );
        self.self_train_from_reader(reader.as_mut(), table, adapter_seq, satellite)
    }

    fn self_train_from_reader(
        &mut self,
        reader: &mut dyn io::BufRead,
        table: &[Sample],
        adapter_seq: Option<&str>,
        satellite: bool,
    ) -> io::Result<()> {
        let suffix: Option<[u8; 8]> = match adapter_seq {
            Some(s) => {
                let clean: Vec<u8> = s.bytes().map(|b| b.to_ascii_uppercase()).collect();
                if clean.len() < 8 || !clean.iter().all(|b| b"ACGT".contains(b)) {
                    return Err(bad(
                        "--auto-readthrough-adapter requires at least 8 A/C/G/T bases",
                    ));
                }
                Some(clean[clean.len() - 8..].try_into().unwrap())
            }
            None => None,
        };
        let finder = suffix.as_ref().map(|s| memmem::Finder::new(s));

        let mut raw = Read::default();
        let mut plus = Vec::new();
        let sample_codes: Vec<usize> = table
            .iter()
            .map(|s| substitutions::pack(&s.parts[0]).unwrap() as usize)
            .collect();
        let mut exact_hq = vec![0_u64; table.len()];
        let mut iso_hq = vec![0_u32; 65536];
        let mut rt_obs: HashMap<usize, Vec<(u16, u32)>> = HashMap::new();

        while record(reader, &mut raw, &mut plus)? {
            if raw.seq.len() < 8 || raw.qual.len() < 8 {
                continue;
            }
            let Some(obs_key) = pack_ascii_8(&raw.seq[..8]) else {
                continue;
            };
            let hq_obs = raw.qual[..8].iter().all(|&q| q >= 63);
            if hq_obs {
                let ex = self.exact[obs_key];
                if ex != u16::MAX {
                    exact_hq[ex as usize] += 1;
                } else if satellite && self.isolated[obs_key].0 < u16::MAX - 1 {
                    iso_hq[obs_key] += 1;
                }
            }

            if let Some(f) = &finder {
                if raw.seq.len() >= 24 {
                    if let Some(pos) = f.find(&raw.seq[8..]) {
                        let idx_start = 8 + pos + 8;
                        if idx_start + 8 <= raw.seq.len()
                            && raw.qual[idx_start..idx_start + 8].iter().all(|&q| q >= 53)
                        {
                            if let Some(anchor_key) =
                                pack_ascii_8(&raw.seq[idx_start..idx_start + 8])
                            {
                                let true_sample = self.exact[anchor_key];
                                if true_sample != u16::MAX && obs_key != anchor_key && hq_obs {
                                    if hamming_8(obs_key, sample_codes[true_sample as usize]) == 1 {
                                        let bucket = rt_obs.entry(obs_key).or_default();
                                        if let Some(entry) =
                                            bucket.iter_mut().find(|x| x.0 == true_sample)
                                        {
                                            entry.1 += 1;
                                        } else {
                                            bucket.push((true_sample, 1));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        for (obs_key, counts) in rt_obs {
            let total: u64 = counts.iter().map(|x| u64::from(x.1)).sum();
            if let Some(&(best_sample, best_cnt)) = counts.iter().max_by_key(|x| x.1) {
                if best_cnt >= 4 && wilson_lower_z2(u64::from(best_cnt), total) > 0.70 {
                    self.learned_alias[obs_key] = best_sample;
                }
            }
        }
        if let Some(suf) = suffix {
            self.direct_readthrough = Some((suf.map(mask), 53));
        }

        if satellite {
            let mut bg_counts: Vec<u32> = (0..65536)
                .filter(|&k| self.isolated[k].0 < u16::MAX - 1)
                .map(|k| iso_hq[k])
                .collect();
            if !bg_counts.is_empty() {
                bg_counts.sort_unstable();
                let q75 = u64::from(bg_counts[(bg_counts.len() * 3) / 4]).max(2);
                for key in 0..65536 {
                    if self.learned_alias[key] != u16::MAX {
                        continue;
                    }
                    let owner = self.isolated[key].0;
                    if owner < u16::MAX - 1 {
                        let c = u64::from(iso_hq[key]);
                        if c >= 25 && c >= 5 * q75 && c * 20 >= exact_hq[owner as usize] {
                            self.learned_alias[key] = owner;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    #[inline]
    fn lookup_isolated(&self, key: usize, qual: &[u8]) -> Option<usize> {
        let (owner, pos_u8) = self.isolated[key];
        if owner >= u16::MAX - 1 {
            return None;
        }
        let pos = pos_u8 as usize;
        let q_slice = qual.get(..8)?;
        let mut pen_sum = 0.0_f64;
        for (j, &raw_q) in q_slice.iter().enumerate() {
            if j != pos {
                let qj = raw_q.checked_sub(33)?;
                if qj < self.params.min_anchor || usize::from(qj) >= 94 {
                    return None;
                }
                pen_sum += self.pen[usize::from(qj)];
            }
        }
        let q_pos = usize::from(q_slice[pos].checked_sub(33)?);
        if q_pos >= 94 {
            return None;
        }
        (self.num[q_pos] >= self.params.tau * (1.0 + self.params.gamma * pen_sum))
            .then_some(owner as usize)
    }

    #[inline]
    pub fn classify(&self, seq: &[u8], qual: &[u8]) -> Option<usize> {
        let key = substitutions::pack(seq.get(..8)?)? as usize;
        let ex = self.exact[key];
        if ex != u16::MAX {
            return Some(ex as usize);
        }
        if let Some((suf_masks, min_q)) = &self.direct_readthrough {
            if seq.len() >= 24 {
                if let Some(pos) = memmem::find(&seq[8..], suf_masks) {
                    let idx_start = 8 + pos + 8;
                    if idx_start + 8 <= seq.len()
                        && qual[idx_start..idx_start + 8].iter().all(|&q| q >= *min_q)
                    {
                        if let Some(anchor_key) =
                            substitutions::pack(&seq[idx_start..idx_start + 8])
                        {
                            let anchor_key = anchor_key as usize;
                            let true_sample = self.exact[anchor_key];
                            if true_sample != u16::MAX && hamming_8(key, anchor_key) <= 1 {
                                return Some(true_sample as usize);
                            }
                        }
                    }
                }
            }
        }
        let alias = self.learned_alias[key];
        if alias != u16::MAX && qual.get(..8).is_some_and(|qs| qs.iter().all(|&q| q >= 58)) {
            return Some(alias as usize);
        }
        self.lookup_isolated(key, qual)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample(name: &str, code: &[u8; 8]) -> Sample {
        let mut parts: [Vec<u8>; 6] = Default::default();
        parts[0] = code.iter().copied().map(mask).collect();
        Sample {
            name: name.to_string(),
            parts,
        }
    }

    fn masked(seq: &[u8]) -> Vec<u8> {
        seq.iter().copied().map(mask).collect()
    }

    #[test]
    fn word_isolation_keeps_non_bridge_neighbors_for_distance_two_pairs() {
        let table = vec![sample("s0", b"AAAAAAAA"), sample("s1", b"AAAAAATT")];
        let scorer = Scorer::build(&table, GateParams::STRICT, None).unwrap();
        // Bridge words AAAAAAAT and AAAAAATA are shared (degree 2) and must be rejected.
        assert_eq!(scorer.classify(&masked(b"AAAAAAAT"), b"IIIIIII)"), None);
        assert_eq!(scorer.classify(&masked(b"AAAAAATA"), b"IIIIII)I"), None);
        // Non-bridge 1-substitution neighbor CAAAAAAA is unique to s0 (degree 1) and rescued at low Q!
        assert_eq!(scorer.classify(&masked(b"CAAAAAAA"), b")IIIIIII"), Some(0));
        // High-Q mismatch at CAAAAAAA is rejected as likely unknown contaminant.
        assert_eq!(scorer.classify(&masked(b"CAAAAAAA"), b"IIIIIIII"), None);
    }

    #[test]
    fn phred_gate_prefers_single_low_quality_mismatch_over_noisy_anchors() {
        let table = vec![sample("s0", b"ACGTACGT")];
        let scorer = Scorer::build(&table, GateParams::STRICT, None).unwrap();
        // Q8 at mismatch position 0 with Q40 anchors passes strict gate.
        assert_eq!(scorer.classify(&masked(b"CCGTACGT"), b")IIIIIII"), Some(0));
        // Same Q8 at mismatch position 0 with noisy Q8 anchors is rejected by anchor penalty.
        assert_eq!(scorer.classify(&masked(b"CCGTACGT"), b"))))))))"), None);
    }

    #[test]
    fn self_training_extracts_readthrough_and_satellite_variants() {
        let table = vec![sample("s0", b"AAAAAAAA"), sample("s1", b"AAAAAATT")];
        let mut scorer = Scorer::build(&table, GateParams::STRICT, None).unwrap();
        let mut fastq = Vec::new();
        // 10 read-through observations confirming shifted bridge word AAAAAAAT belongs to s1
        for i in 0..10 {
            fastq.extend_from_slice(
                format!(
                    "@rt{i}\nAAAAAAATGGGGCCAGTCACAAAAAATT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"
                )
                .as_bytes(),
            );
        }
        // 100 exact matches of s0 + 30 high-Q occurrences of unique degree-1 variant GAAAAAAA
        for i in 0..100 {
            fastq.extend_from_slice(
                format!("@ex{i}\nAAAAAAAATTTTTTTT\n+\nIIIIIIIIIIIIIIII\n").as_bytes(),
            );
        }
        for i in 0..30 {
            fastq.extend_from_slice(
                format!("@sat{i}\nGAAAAAAATTTTTTTT\n+\nIIIIIIIIIIIIIIII\n").as_bytes(),
            );
        }
        let mut cursor = io::Cursor::new(fastq);
        scorer
            .self_train_from_reader(
                &mut cursor,
                &table,
                Some("GATCGGAAGAGCACACGTCTGAACTCCAGTCAC"),
                true,
            )
            .unwrap();
        // Bridge word AAAAAAAT is now assigned to s1 at high Q via read-through learning!
        assert_eq!(scorer.classify(&masked(b"AAAAAAAT"), b"IIIIIIII"), Some(1));
        // Satellite spike GAAAAAAA is assigned to s0 at high Q!
        assert_eq!(scorer.classify(&masked(b"GAAAAAAA"), b"IIIIIIII"), Some(0));
    }
}
