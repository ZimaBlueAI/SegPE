//! A fixed-width barcode between two invariant adapter segments.
use crate::{matcher::bounded_edit_distance, NameId};
use std::collections::{BTreeMap, HashMap};

pub struct Panel {
    accelerator: Option<Accelerator>,
    left: Vec<u8>,
    right: Vec<u8>,
    left_bits: Flank,
    right_bits: Flank,
    width: usize,
    labels: HashMap<Vec<u8>, NameId>,
    index_errors: usize,
}

enum Accelerator {
    #[cfg(feature = "cuda")]
    Cuda(crate::cuda_panel::CudaPanel),
    Ascend(crate::ascend::Ascend),
}

#[derive(Clone, Copy)]
pub struct Hit {
    pub label: NameId,
    pub trim: usize,
    pub ambiguous: bool,
}

// Myers' bit-vector recurrence computes a complete DP column in one word.
// Store the base masks with the panel so the rescue loop allocates no rows.
struct Flank(Option<Box<[u64; 256]>>);

impl Flank {
    fn new(reference: &[u8]) -> Self {
        if reference.len() > 64 {
            return Self(None);
        }
        let mut masks = Box::new([0; 256]);
        for (i, &base) in reference.iter().enumerate() {
            masks[base as usize] |= 1 << i;
        }
        Self(Some(masks))
    }

    fn distance(&self, reference: &[u8], read: &[u8], k: usize) -> Option<usize> {
        let m = reference.len();
        if m.abs_diff(read.len()) > k {
            return None;
        }
        if k == 0 || reference == read {
            return (reference == read).then_some(0);
        }
        if m == 0 {
            return Some(read.len());
        }
        let Some(masks) = &self.0 else {
            return bounded_edit_distance(reference, read, k);
        };
        let high = 1u64 << (m - 1);
        let (mut pos, mut neg, mut score) = (!0u64, 0u64, m);
        for &base in read {
            let eq = masks[base as usize];
            let x = eq | neg;
            let horizontal = ((eq & pos).wrapping_add(pos) ^ pos) | eq;
            let hp = neg | !(horizontal | pos);
            let hn = pos & horizontal;
            score += usize::from(hp & high != 0);
            score -= usize::from(hn & high != 0);
            let hp = (hp << 1) | 1;
            neg = hp & x;
            pos = (hn << 1) | !(x | hp);
        }
        (score <= k).then_some(score)
    }
}

impl Panel {
    pub fn length(&self) -> usize {
        self.left.len() + self.width + self.right.len()
    }
    pub fn enable_device(&mut self, device: &str) -> Result<(), Box<dyn std::error::Error>> {
        let mut codes = Vec::new();
        let mut labels = Vec::new();
        for (seq, label) in &self.labels {
            codes.push(
                pack_barcode(seq)
                    .ok_or("accelerator requires uppercase A/C/G/T barcodes up to 32 bases")?,
            );
            labels.push(u32::from(*label));
        }
        self.accelerator = Some(match device {
            #[cfg(feature = "cuda")]
            "cuda" => Accelerator::Cuda(crate::cuda_panel::CudaPanel::new(&codes, &labels)?),
            "npu" => Accelerator::Ascend(crate::ascend::Ascend::new(&codes, &labels, self.width)?),
            _ => return Err("CUDA requires a build with --features cuda".into()),
        });
        Ok(())
    }

    pub fn batch(&self, block: &crate::ReadBlock, unknown: NameId) -> Option<Vec<Option<Hit>>> {
        let accelerator = self.accelerator.as_ref()?;
        let mut positions = Vec::new();
        let mut keys = Vec::new();
        let l = self.left.len();
        let end = l + self.width + self.right.len();
        for (i, rec) in block.recs.iter().enumerate() {
            let read = block.get(rec.seq);
            if read.starts_with(&self.left) && read.get(l + self.width..end) == Some(&self.right) {
                if let Some(key) = pack_barcode(&read[l..l + self.width]) {
                    keys.push(key);
                    positions.push(i);
                }
            }
        }
        let radius = self.index_errors as u32;
        let raw = match accelerator {
            #[cfg(feature = "cuda")]
            Accelerator::Cuda(gpu) => gpu.resolve(&keys, radius, unknown.into()),
            Accelerator::Ascend(npu) => npu
                .resolve(&keys, radius, unknown.into())
                .map_err(Into::<Box<dyn std::error::Error>>::into),
        }
        .inspect_err(|e| {
            log::warn!("Barcode accelerator failed, replaying batch on CPU: {e}");
        })
        .ok()?;
        let mut hits = vec![None; block.recs.len()];
        for (i, value) in positions.into_iter().zip(raw) {
            hits[i] = Some(Hit {
                label: value as u16,
                ambiguous: value >> 16 != 0,
                trim: end,
            });
        }
        Some(hits)
    }
    pub fn infer(
        adapters: &BTreeMap<Vec<u8>, String>,
        indexes: &BTreeMap<Vec<u8>, String>,
        start: Option<usize>,
        errors: usize,
        index_errors: Option<usize>,
        intern: &mut crate::Interner,
    ) -> Option<Self> {
        let first = adapters.keys().next()?;
        let width = indexes.keys().next()?.len();
        if width == 0 || width > first.len() || indexes.keys().any(|s| s.len() != width) {
            return None;
        }
        let mut offsets = (0..=first.len() - width).filter(|&i| {
            start.is_none_or(|p| p == i + 1)
                && adapters.keys().all(|a| {
                    a.len() == first.len()
                        && a[..i] == first[..i]
                        && a[i + width..] == first[i + width..]
                        && indexes.contains_key(&a[i..i + width])
                })
        });
        let offset = offsets.next()?;
        if offsets.next().is_some() {
            return None;
        }
        let labels: HashMap<_, _> = adapters
            .keys()
            .map(|a| {
                let barcode = &a[offset..offset + width];
                (barcode.to_vec(), intern.intern(&indexes[barcode]))
            })
            .collect();
        let radius = index_errors.unwrap_or_else(|| {
            let entries: Vec<_> = labels.iter().collect();
            let mut limit = errors;
            for (i, (a, x)) in entries.iter().enumerate() {
                for (b, y) in &entries[..i] {
                    if x != y {
                        let d = a.iter().zip(b.iter()).filter(|(x, y)| x != y).count();
                        limit = limit.min(d.saturating_sub(1) / 2);
                        if limit == 0 {
                            return 0;
                        }
                    }
                }
            }
            limit
        });
        Some(Self {
            accelerator: None,
            left: first[..offset].to_vec(),
            right: first[offset + width..].to_vec(),
            left_bits: Flank::new(&first[..offset]),
            right_bits: Flank::new(&first[offset + width..]),
            width,
            labels,
            index_errors: radius.min(errors),
        })
    }

    fn barcode(&self, seq: &[u8], budget: usize, unknown: NameId) -> (NameId, usize, bool) {
        if let Some(&id) = self.labels.get(seq) {
            return (id, 0, false);
        }
        let mut best = budget.min(self.index_errors) + 1;
        let mut label = unknown;
        let mut tied = false;
        if best > 1 {
            for (barcode, &id) in &self.labels {
                if let Some(d) = crate::matcher::bounded_hamming(
                    seq,
                    barcode,
                    best.min(budget).min(self.index_errors),
                ) {
                    if d < best {
                        best = d;
                        label = id;
                        tied = false;
                    } else if id != label {
                        tied = true;
                        label = label.min(id);
                    }
                }
            }
        }
        (label, if label == unknown { 0 } else { best }, tied)
    }

    pub fn classify(&self, read: &[u8], errors: usize, unknown: NameId) -> Option<Hit> {
        let l = self.left.len();
        let r = self.right.len();
        let end = l + self.width + r;
        if read.starts_with(&self.left) && read.get(l + self.width..end) == Some(&self.right) {
            let (label, _, ambiguous) = self.barcode(&read[l..l + self.width], errors, unknown);
            return Some(Hit {
                label,
                trim: end,
                ambiguous,
            });
        }
        let mut winner: Option<Hit> = None;
        let mut best = (errors + 1, errors + 1);
        // A change in barcode length is identifiable when both intact flanks
        // locate it. Never spend this allowance on an unanchored substring.
        let radius = errors.min(self.index_errors);
        if radius > 0 && l > 0 && r > 0 && read.starts_with(&self.left) {
            for width in self.width.saturating_sub(radius).max(1)..=self.width + radius {
                if width == self.width || read.get(l + width..l + width + r) != Some(&self.right) {
                    continue;
                }
                for (barcode, &label) in &self.labels {
                    let Some(d) =
                        bounded_edit_distance(barcode, &read[l..l + width], radius.min(best.0))
                    else {
                        continue;
                    };
                    consider(
                        &mut winner,
                        &mut best,
                        (d, 0),
                        Hit {
                            label,
                            trim: l + width + r,
                            ambiguous: false,
                        },
                    );
                }
            }
        }
        for p in l.saturating_sub(errors)..=(l + errors).min(read.len().saturating_sub(self.width))
        {
            let Some(barcode) = read.get(p..p + self.width) else {
                continue;
            };
            let Some(dl) = self.left_bits.distance(&self.left, &read[..p], errors) else {
                continue;
            };
            let (label, db, tied) = self.barcode(barcode, errors - dl, unknown);
            let remaining = errors - dl - db;
            let tail = &read[p + self.width..];
            for n in r.saturating_sub(remaining)..=(r + remaining).min(tail.len()) {
                let Some(dr) = self.right_bits.distance(&self.right, &tail[..n], remaining) else {
                    continue;
                };
                let distance = dl + db + dr;
                consider(
                    &mut winner,
                    &mut best,
                    (distance, dl + dr),
                    Hit {
                        label,
                        trim: p + self.width + n,
                        ambiguous: tied,
                    },
                );
            }
        }
        winner
    }
}

// At the same total cost prefer the boundary supported by both intact flanks.
fn consider(
    winner: &mut Option<Hit>,
    best: &mut (usize, usize),
    distance: (usize, usize),
    candidate: Hit,
) {
    if distance < *best {
        *best = distance;
        *winner = Some(candidate);
    } else if distance == *best {
        let hit = winner.as_mut().unwrap();
        let tied = hit.ambiguous || candidate.ambiguous || hit.label != candidate.label;
        if (candidate.label, candidate.trim) < (hit.label, hit.trim) {
            *hit = candidate;
        }
        hit.ambiguous = tied;
    }
}

fn pack_barcode(seq: &[u8]) -> Option<u64> {
    if seq.iter().any(u8::is_ascii_lowercase) {
        return None;
    }
    crate::matcher::pack2bit(seq)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inferred_layout_separates_barcode_errors_from_flank_damage() {
        let idx = BTreeMap::from([(b"ACT".to_vec(), "A".into()), (b"ACG".to_vec(), "B".into())]);
        let adapters = BTreeMap::from([
            (b"GGACTTA".to_vec(), "other1".into()),
            (b"GGACGTA".to_vec(), "other2".into()),
        ]);
        let mut names = crate::Interner::new();
        let p = Panel::infer(&adapters, &idx, None, 2, None, &mut names).unwrap();
        for (read, label, trim) in [
            (b"GGACTTAAA".as_slice(), "A", 7),
            (b"GACGTAAA", "B", 6),
            (b"ACTTAAA", "A", 5),
        ] {
            let h = p.classify(read, 2, 99).unwrap();
            assert_eq!(
                (h.label, h.trim, h.ambiguous),
                (names.get(label).unwrap(), trim, false)
            );
        }
        assert_eq!(p.classify(b"GGACATA", 2, 99).unwrap().label, 99);
        let relaxed = Panel::infer(&adapters, &idx, Some(3), 2, Some(1), &mut names).unwrap();
        assert!(relaxed.classify(b"GGACATA", 2, 99).unwrap().ambiguous);
        assert!(Panel::infer(&adapters, &idx, Some(1), 2, None, &mut names).is_none());
    }

    #[test]
    fn sparse_panel_rescues_substitutions_and_flank_indels() {
        let idx = BTreeMap::from([
            (b"ATGC".to_vec(), "x".into()),
            (b"GCTA".to_vec(), "y".into()),
        ]);
        let adapters = BTreeMap::from([
            (b"CATATGCGGT".to_vec(), "a".into()),
            (b"CATGCTAGGT".to_vec(), "b".into()),
        ]);
        let mut names = crate::Interner::new();
        let p = Panel::infer(&adapters, &idx, None, 1, None, &mut names).unwrap();
        for (read, trim) in [
            (b"CATATGAGGTCCC".as_slice(), 10),
            (b"CGATATGCGGTCCC", 11),
            (b"CTATGCGGTCCC", 9),
        ] {
            let h = p.classify(read, 1, 99).unwrap();
            assert_eq!(
                (h.label, h.trim, h.ambiguous),
                (names.get("x").unwrap(), trim, false)
            );
        }
    }

    #[test]
    fn bit_vector_flanks_match_dynamic_programming() {
        let mut state = 12345u64;
        let mut seq = |n| {
            (0..n)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    b"ACGTN"[(state >> 32) as usize % 5]
                })
                .collect::<Vec<_>>()
        };
        for m in [0, 1, 4, 16, 63, 64, 65] {
            let reference = seq(m);
            let flank = Flank::new(&reference);
            for n in [0, 1, 4, 16, 63, 64, 65] {
                let read = seq(n);
                for k in [0, 1, 2, 8, 65] {
                    assert_eq!(
                        flank.distance(&reference, &read, k),
                        bounded_edit_distance(&reference, &read, k)
                    );
                }
            }
        }
    }
}
