use std::{
    collections::{BTreeMap, HashMap},
    fs::create_dir,
    fs::File,
    path::Path,
    sync::Arc,
    thread,
};
use clap::Parser;
use std::io::Write;
use std::sync::mpsc::SyncSender;
use memmap2::MmapOptions;
use log::{debug, error, info, warn};
use std::time::Instant;

mod bgzf;
#[cfg(feature = "gpu")]
mod gpu;
mod matcher;
mod readthrough;
mod panel;
mod layout;
mod ascend;
#[cfg(feature = "cuda")]
mod cuda_panel;
mod simd;
mod utils;
pub use utils::{InputConfig, TrimConfig};
use matcher::{approx_contains, bounded_edit_distance, VariantIndex};
use utils::*;

// The pipeline is allocation-bound rather than compute-bound: even after moving
// records into byte arenas, the output buffers and channel traffic keep the
// allocator busy. glibc malloc serialises those on its arena locks, which is
// what kept thread scaling flat past ~4 threads. mimalloc has per-thread heaps
// and is portable across Linux/macOS/Windows and x86_64/aarch64.
#[global_allocator]
#[cfg(feature = "mimalloc")]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

#[derive(Parser, Debug)]
#[command(
    author = "BENM",
    after_help = "For Hyper-seq inline layouts, external index reads, CygnusBio-style synchronized round FASTQs, or QC-only processing, run: segpe layout --help",
    version = concat!("version ", env!("CARGO_PKG_VERSION")),
    about = "SegPE: a simple program for classifing and separating PE/SE FASTQ after removing adapters via adapter-index seq",
    long_about = "Algorithmic ideas of SegPE:
    - Exact match search: This is a more direct method for finding exact matches of artificial sequences.
    Regular expression matching and Hamming distance:
    This is suitable for detecting and locating index sequences, especially when mismatches of a certain length are taken into account.

    - Process and classify PE/SE sequences: After removing the adapter and index sequences, classify the PE/SE sequences and create new PE/SE FASTQ files.

    - Remove low-quality reads: This is a common step in bioinformatics to ensure that the data used for analysis is of high quality.

    - Use Multi-threads, SIMD and AsyncIO to handle large amounts of data.
    "
)]
struct Args {
    /// Path of 5' artificial fasta file
    #[arg(long)]
    five_art_fa: String,

    /// Path of 3' artificial fasta file
    #[arg(long)]
    three_art_fa: String,

    /// Path of 5‘ index fasta file
    #[arg(long)]
    five_idx_fa: String,

    /// Path of 3’ index fasta file
    #[arg(long, default_value_t = String::from(""))]
    three_idx_fa: String,

    /// Location of index,
    /// 1: PE1
    /// 2: PE2
    /// 3: both
    #[arg(long, default_value_t = 1)]
    idx_loc: u8,

    /// Path of PE1 fastq file
    #[arg(long)]
    pe1_fastq: String,

    /// R2 FASTQ for paired-end input. Omit for single-end input.
    #[arg(long, default_value_t = String::from(""))]
    pe2_fastq: String,

    /// Number of seed length, not allow to longer than index length
    #[arg(short, long, default_value_t = 6)]
    seed_len: usize,

    /// Merge overlapping mates. Requires paired FASTQ.
    #[arg(long, default_value_t = false)]
    merge_pe: bool,

    /// Additional percent mismatches permitted in a mate overlap (0 keeps the absolute error limit).
    #[arg(long, default_value_t = 0, value_parser = clap::value_parser!(u8).range(0..=20))]
    merge_error_percent: u8,

    /// Require stronger evidence for short dovetail overlaps using a flank-composition collision model.
    #[arg(long, requires = "merge_pe")]
    merge_conservative: bool,

    /// Recover 6-23 bp inserts with two independently observed declared 3' adapter prefixes.
    #[arg(long, requires = "merge_pe")]
    merge_short_inserts: bool,

    /// Number of error tolerance
    #[arg(long, default_value_t = 1)]
    error_tolerance: u8,

    /// One-based barcode start in a shared fixed-width 5' layout.
    #[arg(long)]
    five_index_start: Option<usize>,

    /// Barcode error allowance for a shared layout (default: panel correction radius).
    #[arg(long)]
    index_errors: Option<usize>,

    /// Headerless TSV of 5' index name, 3' index name, sample. Both ends must match on a selected mate.
    #[arg(long)]
    barcode_pairs: Option<String>,

    /// Number of alignment macth score
    #[arg(short, long, default_value_t = 1)]
    match_score: i8,

    /// Number of alignment mismacth score
    #[arg(long, default_value_t = -1)]
    error_score: i8,

    /// Number of alignment gap open score
    #[arg(long, default_value_t = -5)]
    gap_open_score: i8,

    /// Number of alignment gap extend score
    #[arg(long, default_value_t = -1)]
    gap_extend_score: i8,

    /// Trim terminal bases below Q (both ends) or Q5,Q3 (separate ends). Zero leaves that end unchanged.
    #[arg(long, value_name = "Q or Q5,Q3", default_value = "0", value_parser = parse_terminal_quality, help_heading = "Read quality and filtering")]
    qual_trim: (u8, u8),

    /// Cut at the first low-Q base in the first failing mean-Phred window.
    #[arg(long = "qual-truncate-window", alias = "qual-window", default_value_t = 0, help_heading = "Read quality and filtering")]
    qual_window: usize,

    /// Mean Phred cutoff for the truncation window. Defaults to the 3' terminal cutoff.
    #[arg(long, value_parser = clap::value_parser!(u8).range(1..=93), help_heading = "Read quality and filtering")]
    qual_truncate_q: Option<u8>,

    /// Minimum mean Phred of the retained insert.
    #[arg(long, default_value_t = 0, help_heading = "Read quality and filtering")]
    min_mean_q: u8,

    /// Minimum dinucleotide entropy of the insert, in bits (zero disables).
    #[arg(long, default_value_t = 0.0, help_heading = "Read quality and filtering")]
    min_complexity: f64,

    /// Omit templates failing quality, complexity or enabled trimming checks.
    #[arg(long, help_heading = "Read quality and filtering")]
    discard_failed: bool,

    /// ASCII offset used to decode FASTQ Phred scores.
    #[arg(long, default_value_t = 33, help_heading = "Read quality and filtering")]
    quality_ascii_offset: u8,

    /// Trim non-ACGT bases from both ends.
    #[arg(long, help_heading = "Read quality and filtering")]
    n_trim: bool,

    /// Minimum matching bases in a terminal poly-A/C/G/T run. Zero disables poly trimming.
    #[arg(long, default_value_t = 0, help_heading = "Homopolymer tails")]
    poly_trim: usize,

    /// Legacy form of --poly-bridge aggressive.
    #[arg(long, hide = true)]
    poly_interrupted: bool,

    /// Which read ends to trim for poly-A/C/G/T.
    #[arg(long, value_enum, default_value_t = PolyEnd::Both, help_heading = "Homopolymer tails")]
    poly_end: PolyEnd,

    /// Bridge sparse interruptions in homopolymer tails: off (pure run), conservative (default when --poly-trim > 0), or aggressive.
    #[arg(long, value_enum, help_heading = "Homopolymer tails")]
    poly_bridge: Option<PolyBridge>,

    /// Use high-quality opposite-mate support to refine a 3' poly boundary on unmerged pairs.
    #[arg(long, requires = "pe2_fastq", help_heading = "Homopolymer tails")]
    poly_mate: bool,

    /// 3' trimming rule when mate evidence is absent or inconclusive. Quality policies apply only to long G tails.
    #[arg(long = "poly-3prime-fallback", alias = "poly-unresolved", value_enum, default_value_t = PolyUnresolved::Single, help_heading = "Homopolymer tails")]
    poly_unresolved: PolyUnresolved,

    /// Minimum number of bases retained after trimming.
    #[arg(long = "min-length", aliases = ["length-offset", "minimum-length"], default_value_t = 50, help_heading = "Read quality and filtering")]
    length_offset: usize,

    /// Number of worker threads in the adapter command.
    #[arg(short, long = "threads", aliases = ["num-threads", "thread"], default_value_t = 8)]
    num_threads: usize,

    /// batch size of reads, which every thread need to handle
    #[arg(short, long, default_value_t = 10_000)]
    batch: u32,

    /// pretrain size of reads
    #[arg(long, default_value_t = 0)]
    train: usize,

    /// add trim info in reads_name
    #[arg(long, default_value_t = false)]
    trim_name: bool,

    /// Path of output directory
    #[arg(short, long, default_value_t = String::from("./"))]
    outdir: String,

    /// What to do with a read whose 5' adapter is equally close to adapters carrying
    /// different index labels, so the assignment is a tie-break rather than evidence.
    /// `report` (default) keeps the current assignment and counts them, `separate`
    /// writes them to their own `_ambiguous` files, `unclassified` treats them as
    /// unmatched. All three log the totals.
    #[arg(long, default_value_t = String::from("report"))]
    ambiguous: String,

    /// Cap on RAM held in flight, in MiB. 0 derives a budget from what the OS
    /// reports as available, keeping half of it free for anything else running.
    #[arg(long, default_value_t = 0)]
    max_mem: usize,

    /// auto/cpu, wgpu (gpu), or fixed-layout barcode acceleration (cuda/npu).
    #[arg(long, default_value = "auto", value_parser = ["auto","cpu","gpu","cuda","npu"])]
    device: String,

    /// NPU execution backend when --device npu is enabled.
    #[arg(long, default_value = "auto", value_parser = ["auto","ascend-acl","ascend-torch","qnn","onnx-dml","cuda","onnx-cpu","cpu"])]
    npu_backend: String,

    /// Matrix precision for NPU GEMM (int8 recommended for quantized NPU backends).
    #[arg(long, default_value = "int8", value_parser = ["int8","fp16","fp32"])]
    npu_precision: String,
}

// ---------------------------------------------------------------------------
// String interning
//
// Classification labels and adapter ids used to be cloned as `String` on every
// candidate lookup inside the per-read loop. They are interned once at startup
// and passed around as `u16` from then on.
// ---------------------------------------------------------------------------

type NameId = u16;
/// Reserved id for "no classification", rendered as `unclassified` in filenames.
const NAME_NONE: NameId = 0;

/// How to handle an anchored match that was decided by a tie-break.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum AmbiguityPolicy {
    /// Keep the deterministic winner; only count the occurrences.
    Report,
    /// Send the read to its own `_ambiguous` output instead of guessing.
    Separate,
    /// Treat it as if nothing matched.
    Unclassified,
}

impl AmbiguityPolicy {
    fn parse(s: &str) -> AmbiguityPolicy {
        match s {
            "separate" => AmbiguityPolicy::Separate,
            "unclassified" => AmbiguityPolicy::Unclassified,
            "report" => AmbiguityPolicy::Report,
            other => {
                warn!("unknown --ambiguous '{}', using report", other);
                AmbiguityPolicy::Report
            }
        }
    }
}

#[derive(Default)]
struct Interner {
    names: Vec<String>,
    index: HashMap<String, NameId>,
}

impl Interner {
    fn new() -> Interner {
        let mut it = Interner::default();
        it.intern(""); // NAME_NONE
        it
    }

    fn intern(&mut self, s: &str) -> NameId {
        if let Some(&id) = self.index.get(s) {
            return id;
        }
        let id = NameId::try_from(self.names.len()).expect("too many distinct FASTA and sample names for 16-bit IDs");
        self.names.push(s.to_string());
        self.index.insert(s.to_string(), id);
        id
    }

    fn get(&self, s: &str) -> Option<NameId> {
        self.index.get(s).copied()
    }

    #[inline]
    fn name(&self, id: NameId) -> &str {
        &self.names[id as usize]
    }

    fn len(&self) -> usize {
        self.names.len()
    }
}

/// Which output stream a record belongs to.
const VAR_MATE1: usize = 0;
const VAR_MATE2: usize = 1;
const VAR_MERGED: usize = 2;
const VAR_COUNT: usize = 3;

/// Maps `(classification, variant)` to a dense output-file id so the hot loop
/// never formats a filename. Previously every read did two `format!` calls.
struct OutputFiles {
    stream_ids: Vec<u32>,
    paths: Vec<String>,
}

impl OutputFiles {
    fn build(interner: &Interner, prefix1: &str, prefix2: &str) -> OutputFiles {
        let mut paths = Vec::with_capacity(interner.len() * VAR_COUNT);
        for id in 0..interner.len() {
            let cls = &interner.names[id];
            let plain = if cls.is_empty() {
                "unclassified"
            } else {
                cls.as_str()
            };
            paths.push(format!("{}_{}.fastq", prefix1, plain));
            paths.push(if prefix2.is_empty() {
                String::new()
            } else {
                format!("{}_{}.fastq", prefix2, plain)
            });
            // A merged pair keeps the plain `unclassified` name when it has no
            // classification, matching the original suffix logic.
            let merged = if cls.is_empty() {
                "unclassified".to_string()
            } else {
                format!("{}_merged", cls)
            };
            paths.push(format!("{}_{}.fastq", prefix1, merged));
        }
        // Distinct stream roles may resolve to the same physical FASTQ.
        // All such chunks must share one writer, handle and output buffer.
        let mut unique = Vec::new();
        let mut by_path = HashMap::new();
        let stream_ids = paths
            .into_iter()
            .map(|path| {
                *by_path.entry(path.clone()).or_insert_with(|| {
                    let id = unique.len() as u32;
                    unique.push(path);
                    id
                })
            })
            .collect();
        OutputFiles {
            paths: unique,
            stream_ids,
        }
    }

    #[inline]
    fn id(&self, cls: NameId, variant: usize) -> u32 {
        self.stream_ids[cls as usize * VAR_COUNT + variant]
    }

    fn len(&self) -> usize {
        self.paths.len()
    }
}

/// Everything the classifier needs, resolved to interned ids and byte slices.
struct Refs {
    panel: Option<panel::Panel>,
    three_panel: Option<panel::Panel>,
    pairs: Option<HashMap<(NameId, NameId), NameId>>,
    /// Exact 5' adapter sequence -> classification. Covers adapters the variant
    /// index cannot hold (wrong length, or containing ambiguity codes).
    five_artificial_idx_map: BTreeMap<Vec<u8>, NameId>,
    /// Every sequence within `error_tolerance` substitutions of an anchored 5'
    /// adapter, mapped to that adapter's id.
    five_variant_index: Option<VariantIndex>,
    /// adapter id -> classification carried by that adapter.
    five_adapter_cls: Vec<NameId>,
    /// Anchored adapters as 2-bit packed words, and the adapter id for each,
    /// in the order the variant index and the GPU kernel both use.
    five_packed: Vec<u32>,
    five_packed_ids: Vec<NameId>,
    /// Iterated in key order, so it stays a sorted vector rather than a hash map.
    five_index_map: Vec<(Vec<u8>, NameId, SeqMatcher)>,
    three_index_map: Vec<(Vec<u8>, NameId, SeqMatcher)>,
    three_artificial_len: usize,
    /// seed -> [(adapter id, offset of the seed inside that adapter)]
    five_art_seed_map: BTreeMap<Vec<u8>, Vec<(NameId, usize)>>,
    three_art_seed_map: BTreeMap<Vec<u8>, Vec<(NameId, usize)>>,
    /// adapter id -> adapter sequence, indexed by interned id.
    five_seq_by_id: Vec<Option<Vec<u8>>>,
    three_seq_by_id: Vec<Option<Vec<u8>>>,
    /// Unique 5' prefixes (12..=20 bp) of 3' adapters for internal full-readthrough scanning.
    three_internal_prefixes: Vec<Vec<u8>>,
    five_art_length: usize,
    /// Label given to adapters that carry no recognisable index sequence.
    unknown_id: NameId,
    /// Label used when `--ambiguous separate` diverts a tie-broken read.
    ambiguous_id: NameId,
    /// What to do when the anchored match was a tie-break.
    ambiguity: AmbiguityPolicy,
}

/// Per-read classification outcome.
#[derive(Clone, Copy, Default)]
struct Cls {
    five: NameId,
    three: NameId,
}

// ---------------------------------------------------------------------------
// Output buffering
// ---------------------------------------------------------------------------

struct OutChunk {
    file_id: u32,
    bytes: Vec<u8>,
}

/// Per-worker output accumulation. Records are appended as raw bytes straight
/// out of the read arena, so nothing is re-encoded on the way to the writer.
///
/// Chunks are routed to one of several writer threads by file id, so no two
/// writers ever contend for the same file and none of them serialises the whole
/// output stream.
struct OutBufs {
    bufs: Vec<Vec<u8>>,
    total: usize,
    per_file_limit: usize,
    total_limit: usize,
    txs: Vec<SyncSender<OutChunk>>,
    paired_flush: Option<Arc<std::sync::Mutex<()>>>,
}

impl OutBufs {
    fn new(n_files: usize, txs: Vec<SyncSender<OutChunk>>, mem: &MemBudget,
           paired_flush: Option<Arc<std::sync::Mutex<()>>>) -> OutBufs {
        OutBufs {
            bufs: (0..n_files).map(|_| Vec::new()).collect(),
            total: 0,
            per_file_limit: mem.out_per_file,
            total_limit: mem.out_total,
            txs,
            paired_flush,
        }
    }

    #[inline]
    fn append_record(&mut self, file_id: u32, blk: &ReadBlock, rec: &Rec) -> bool {
        let buf = &mut self.bufs[file_id as usize];
        let before = buf.len();
        for span in [rec.name, rec.seq, rec.plus, rec.qual] {
            buf.extend_from_slice(blk.get(span));
            buf.push(b'\n');
        }
        self.total += buf.len() - before;
        buf.len() >= self.per_file_limit || self.total >= self.total_limit
    }

    fn push_record(&mut self, file_id: u32, blk: &ReadBlock, rec: &Rec) {
        if self.append_record(file_id, blk, rec) {
            if self.paired_flush.is_some() || self.total >= self.total_limit {
                self.flush_all();
            } else {
                self.flush_one(file_id as usize);
            }
        }
    }

    fn push_pair(&mut self, ids: [u32; 2], left: &ReadBlock, right: &ReadBlock, index: usize) {
        let full_left = self.append_record(ids[0], left, &left.recs[index]);
        let full_right = self.append_record(ids[1], right, &right.recs[index]);
        if full_left || full_right {
            self.flush_all();
        }
    }

    fn flush_one(&mut self, i: usize) {
        if self.bufs[i].is_empty() {
            return;
        }
        let bytes = std::mem::take(&mut self.bufs[i]);
        self.total -= bytes.len();
        let shard = i % self.txs.len();
        let _ = self.txs[shard].send(OutChunk {
            file_id: i as u32,
            bytes,
        });
    }

    fn flush_all(&mut self) {
        // Enqueue both halves before another worker can interleave a batch.
        // File writers still drain their own bounded queues concurrently.
        let lock = self.paired_flush.clone();
        let _guard = lock.as_ref().map(|lock| lock.lock().unwrap());
        for i in 0..self.bufs.len() {
            self.flush_one(i);
        }
        self.total = 0;
    }
}

// ---------------------------------------------------------------------------
// Merging overlapping pairs
// ---------------------------------------------------------------------------

/// Merge pairs whose mates overlap, keeping the higher-quality base per column.
///
/// Overlap acceptance is an edit-distance test now, so the alignment scoring
/// knobs (`--match-score` and friends) no longer take part here.
fn merge_pe(blk1: &mut ReadBlock, blk2: &mut ReadBlock, seed_length: usize, error_tolerance: u8,
            error_percent: u8, conservative: bool, adapters: &[Option<Vec<u8>>]) {
    let n = blk2.recs.len().min(blk1.recs.len());
    // Scratch reused across the whole block: the reverse complement, the
    // reversed quality string and the seed hit list used to allocate per read.
    let mut rc_buf: Vec<u8> = Vec::new();
    let mut qual_rev: Vec<u8> = Vec::new();
    let mut offsets = Vec::new();
    let short_adapters = readthrough::short_adapter_prefixes(adapters);
    for i in 0..n {
        let r1 = blk1.recs[i];
        let r2 = blk2.recs[i];
        simd::reverse_complement_into(blk2.get(r2.seq), &mut rc_buf);
        let a = blk1.get(r1.seq);
        let offset = merge_offset(a, &rc_buf, seed_length, error_tolerance, error_percent, conservative, &mut offsets);
        let Some(offset) = offset.or_else(|| {
            if short_adapters.is_empty() { return None; }
            let n = readthrough::short_insert(a, blk2.get(r2.seq), &rc_buf, &short_adapters, error_tolerance)?;
            Some(n as isize - rc_buf.len() as isize)
        })
        else {
            continue;
        };
        simd::reverse_into(blk2.get(r2.qual), &mut qual_rev);
        // R1 begins at fragment position zero; the last base of reversed
        // R2 marks the other end. Exclude adapter overhangs outside it.
        let start = offset.max(0) as usize;
        let skip = (-offset).max(0) as usize;
        let end = a.len().min((offset + rc_buf.len() as isize) as usize);
        let (seq, qual) = merge_pe_by_qual(
            &a[..end],
            &rc_buf[skip..],
            &blk1.get(r1.qual)[..end],
            &qual_rev[skip..],
            start,
        );
        let raw = blk1.get(r1.name);
        let mut name = raw[..trim_end_len(raw)].to_vec();
        name.extend_from_slice(b" merged");
        blk1.recs[i].name = blk1.intern(&name);
        blk1.recs[i].seq = blk1.intern(&seq);
        blk1.recs[i].qual = blk1.intern(&qual);
        blk2.recs[i] = Rec::default();
    }
}

/// Find the longest supported ungapped overlap. End seeds also detect
/// read-through where R2 begins to the left of R1 after reverse complementation.
pub(crate) fn merge_offset(
    a: &[u8],
    b: &[u8],
    seed: usize,
    tolerance: u8,
    error_percent: u8,
    conservative: bool,
    offsets: &mut Vec<isize>,
) -> Option<isize> {
    if seed == 0 || seed > a.len().min(b.len()) {
        return None;
    }
    offsets.clear();
    let end = b.len() - seed;
    for j in [0, 1, end, end.saturating_sub(1)] {
        if j + seed > b.len() {
            continue;
        }
        collect_merge_offsets(a, b, seed, j, offsets);
    }
    let (placement, retry) = assess_merge_offsets(a, b, seed, tolerance, error_percent, conservative, offsets);
    // In the noise-tolerant mode a substitution can spoil two adjacent end
    // seeds. Try independent internal seeds for long overlaps only. Preserve
    // ambiguity and repeat rejections from the first pass.
    if placement.is_some() || !retry || error_percent == 0 || a.len().min(b.len()) < 32 || end < 24 {
        return placement;
    }
    offsets.clear();
    for j in [12, end-12] {
        collect_merge_offsets(a, b, seed, j, offsets);
    }
    let (offset, _) = assess_merge_offsets(a, b, 32.max(seed), tolerance, error_percent, conservative, offsets);
    let offset = offset?;
    let left = offset.max(0) as usize;
    let right = (-offset).max(0) as usize;
    let n = (a.len()-left).min(b.len()-right);
    // Adapter overhangs can hide a tandem repeat in whole-read complexity
    // checks. Apply the same test to the proposed rescued overlap itself.
    let x = &a[left..left+n];
    let y = &b[right..right+n];
    (!(1..=6).any(|p| nearly_periodic(x,p) && nearly_periodic(y,p))).then_some(offset)
}

fn collect_merge_offsets(a: &[u8], b: &[u8], seed: usize, j: usize, offsets: &mut Vec<isize>) {
    let finder = memchr::memmem::Finder::new(&b[j..j + seed]);
    let mut start = 0;
    while let Some(relative) = finder.find(&a[start..]) {
        let pos = start + relative;
        offsets.push(pos as isize - j as isize);
        // A bordered seed can occur again before the previous hit ends.
        start = pos + 1;
    }
}

fn assess_merge_offsets(
    a: &[u8], b: &[u8], seed: usize, tolerance: u8, error_percent: u8,
    conservative: bool, offsets: &mut Vec<isize>,
) -> (Option<isize>, bool) {
    // A periodic mate can generate hundreds of redundant seed hits. Check
    // that case before verifying offsets, but defer the common sparse case.
    let many_hits = offsets.len() >= 32;
    let repetitive = || a.len().min(b.len()) >= 32 &&
        (1..=6).any(|p| nearly_periodic(a, p) && nearly_periodic(b, p));
    if many_hits && repetitive() {
        return (None, false);
    }
    offsets.sort_unstable();
    offsets.dedup();
    let mut best = None;
    let mut longest = 0;
    let mut runner = 0;
    for &offset in offsets.iter() {
        let left = offset.max(0) as usize;
        let right = (-offset).max(0) as usize;
        let len = (a.len() - left).min(b.len() - right);
        let overhang = right > 0 || left + b.len() < a.len();
        if len < seed || (overhang && len < 24) {
            continue;
        }
        let overlap = &a[left..left + len];
        let budget = (tolerance as usize).max(len * error_percent as usize / 100);
        let mate = &b[right..right + len]; // reverse_complement_into emits only A/C/G/T/N
        let mismatches = if overlap == mate && !mate.contains(&b'N') {
            0
        } else {
            overlap.iter().zip(mate).filter(|(x, y)| x != y || !b"ACGT".contains(x))
                .take(budget + 1).count()
        };
        if mismatches > budget || len.saturating_sub(3 * mismatches) < 8 {
            continue;
        }
        if conservative && !overhang && len < 24 &&
            !readthrough::unlikely_random_overlap(&a[..left], &b[right+len..], len, mismatches) {
            continue;
        }
        // A short-period tandem repeat alone cannot establish placement.
        let context = &a[left.saturating_sub(12)..(left + len + 12).min(a.len())];
        if (1..=4.min(len / 2)).any(|p| context[p..] == context[..context.len() - p]) {
            continue;
        }
        if len > longest {
            runner = longest;
            longest = len;
            best = Some(offset);
        } else {
            runner = runner.max(len);
        }
    }
    // Reject noisy tandem repeats only when a placement would otherwise be
    // accepted. Unrelated mates usually have no supported placement.
    if (runner > 0 && longest - runner <= tolerance as usize) ||
        (best.is_some() && !many_hits && repetitive()) {
        (None, false)
    } else {
        (best, best.is_none())
    }
}

fn nearly_periodic(seq: &[u8], period: usize) -> bool {
    let compared = seq.len() - period;
    let differs = |i: usize| seq[i] != seq[i + period];
    // Test two short windows before scanning an entire repetitive mate.
    let (left, right) = (&seq[..compared], &seq[period..]);
    if !readthrough::anchor_matches::<false>(left, right)
        && !readthrough::anchor_matches::<false>(&left[compared-12..], &right[compared-12..]) {
        return false;
    }
    (0..compared).filter(|&i| differs(i)).nth(compared / 8).is_none()
}

// ---------------------------------------------------------------------------
// Classification
// ---------------------------------------------------------------------------

/// Classify and trim one block in place.
///
/// `ext` is an overlay of adapter prefixes learned from earlier reads. It used
/// to be a full clone of the base map per batch; the overlay only holds the new
/// entries and is consulted before the base map, which is equivalent.
fn nearest_index(region: &[u8], indexes: &[(Vec<u8>, NameId, SeqMatcher)], budget: usize)
    -> Option<(NameId, bool)>
{
    let mut best = budget + 1;
    let mut winner = None;
    for (seq, id, _) in indexes {
        if let Some(d) = approx_contains(region, seq, budget.min(best)) {
            if d < best {
                best = d;
                winner = Some((*id, false));
            } else if let Some((label, tied)) = &mut winner {
                *tied |= *label != *id;
            }
        }
    }
    winner
}

#[derive(Clone, Copy)]
enum PairedTrim {
    Boundary(usize),
    NoSupport,
    Unavailable,
}

/// Scan `seq[left_bound..]` for an internal occurrence of a declared 3' adapter
/// prefix (12..=20 bp) within `et` edits, returning the leftmost valid start.
/// Uses pigeonhole disjoint seeds with SIMD `memmem` so reads with no adapter
/// incur minimal overhead.
fn find_internal_three_adapter(
    seq: &[u8],
    left_bound: usize,
    prefixes: &[Vec<u8>],
    et: usize,
) -> Option<usize> {
    let mut best: Option<usize> = None;
    for prefix in prefixes {
        let plen = prefix.len();
        if seq.len() < left_bound + plen {
            continue;
        }
        let parts = (et + 1).min(plen / 4).max(1);
        let seg = plen / parts;
        for p in 0..parts {
            let off = p * seg;
            let seed = &prefix[off..off + seg];
            let search_start = left_bound + off;
            let search_end = seq.len() - (plen - off - seg);
            if search_start >= search_end {
                continue;
            }
            for hit in memchr::memmem::find_iter(&seq[search_start..search_end], seed) {
                let start = search_start + hit - off;
                if let Some(cur) = best {
                    if start >= cur {
                        break;
                    }
                }
                if bounded_edit_distance(prefix, &seq[start..start + plen], et).is_some() {
                    best = Some(start);
                    break;
                }
            }
        }
    }
    best
}

/// Probe the 3' region around `exposed_end` (after 3' poly-G/quality trimming)
/// for a partial 3' adapter, including adapters whose G-rich 3' end merged into
/// the trimmed poly-G tail (e.g. `AGATC|GGAAG|GGGG...`).
fn find_suffix_three_adapter(
    full_seq: &[u8],
    exposed_end: usize,
    refs: &Refs,
    seed_len: usize,
    et: usize,
) -> Option<usize> {
    if refs.three_artificial_len == 0 || exposed_end == 0 {
        return None;
    }
    let mut best_pos = exposed_end;
    // 1. Standard suffix-anchored probe at `exposed_end`
    if exposed_end >= seed_len {
        let seq = &full_seq[..exposed_end];
        let mut best_d = usize::MAX;
        let mut done = false;
        for j in 0..1 + et {
            if exposed_end < seed_len + j {
                continue;
            }
            let seed = &seq[exposed_end - seed_len - j..exposed_end - j];
            let Some(candidates) = refs.three_art_seed_map.get(seed) else {
                continue;
            };
            for &(map_id3, pos) in candidates {
                let Some(art_seq) = refs.three_seq_by_id[map_id3 as usize].as_ref() else {
                    continue;
                };
                let pos = pos as usize;
                let overlapping_len = pos + seed_len + j;
                if overlapping_len >= seed_len
                    && overlapping_len <= art_seq.len()
                    && exposed_end > overlapping_len
                {
                    let cand = &seq[exposed_end - overlapping_len..];
                    if let Some(d) = bounded_edit_distance(&art_seq[0..overlapping_len], cand, et) {
                        let trim_pos = exposed_end - overlapping_len;
                        if d < best_d || (d == 0 && trim_pos < best_pos) {
                            best_d = d;
                            best_pos = trim_pos;
                            done = d == 0;
                        }
                    }
                }
            }
            if done {
                break;
            }
        }
    }
    // 2. Boundary-straddling check: a declared 3' adapter prefix (>= seed_len)
    //    starting before `exposed_end` whose G-rich tail was absorbed into poly-G.
    for art_seq in refs.three_seq_by_id.iter().flatten() {
        let min_ov = seed_len.max(6);
        if art_seq.len() < min_ov || full_seq.len() < min_ov {
            continue;
        }
        let max_back = art_seq.len().min(exposed_end);
        let start_lo = exposed_end - max_back;
        for start in start_lo..exposed_end {
            if start >= best_pos {
                break;
            }
            let avail = (full_seq.len() - start).min(art_seq.len());
            if avail < min_ov {
                continue;
            }
            // Match the longest prefix of `art_seq` that reaches at least `exposed_end`
            // (and at least `min_ov` bases), allowing up to `et` substitutions when >= 10 bp.
            let need = (exposed_end - start).max(min_ov).min(avail);
            let allowed = if need >= 10 { et } else { 0 };
            let mm = art_seq[..need]
                .iter()
                .zip(&full_seq[start..start + need])
                .filter(|(a, b)| a != b)
                .take(allowed + 1)
                .count();
            if mm <= allowed {
                best_pos = start;
                break;
            }
        }
    }
    (best_pos < exposed_end).then_some(best_pos)
}

fn classify_block(
    refs: &Refs,
    index_map_bool: bool,
    blk: &mut ReadBlock,
    align_config: &AlignConfig,
    trim_config: &TrimConfig,
    do_trim: bool,
    cls_out: &mut Vec<Cls>,
    ext: &mut HashMap<Vec<u8>, (NameId, u32)>,
    lowquality_id: NameId,
    ambiguous_hits: &mut u64,
    // Per-read anchored adapter ids resolved elsewhere (the GPU kernel), or
    // `None` to resolve them here.
    precomputed: Option<&[(NameId, bool)]>,
    pair_boundaries: &[PairedTrim],
    mate_poly_ends: &[Option<usize>],
) {
    cls_out.clear();
    cls_out.reserve(blk.recs.len());
    let five_art_length = refs.five_art_length;
    let seed_len = align_config.seed_len;
    let et = align_config.error_tolerance as usize;
    let mut reversed = Vec::new();

    let panel_hits = refs.panel.as_ref().and_then(|panel| panel.batch(blk, refs.unknown_id));
    for i in 0..blk.recs.len() {
        let rec = blk.recs[i];
        let read_len = rec.seq.len as usize;
        let mut cls5: NameId = NAME_NONE;
        let mut cls3: NameId = NAME_NONE;
        let mut left_trim_pos = 0usize;
        let mut right_trim_pos = read_len;
        let mut cls5_bool = false;

        // Anchored 5' adapter. The variant index resolves the adapter — exact or
        // within `error_tolerance` substitutions — in a single hash probe, which
        // is what the seed scan below used to attempt one candidate at a time.
        // Whether the anchored match was decided by a tie-break; needed again below,
        // where it keeps the guess out of the learned-prefix overlay.
        let mut tie_break = false;
        if let Some(panel) = &refs.panel {
            let hit = panel_hits.as_ref().and_then(|hits| hits[i])
                .or_else(|| panel.classify(blk.get(rec.seq), et, refs.unknown_id));
            if let Some(hit) = hit {
                cls5 = hit.label;
                left_trim_pos = hit.trim;
                if hit.ambiguous {
                    *ambiguous_hits += 1;
                    match if refs.pairs.is_some() { AmbiguityPolicy::Separate } else { refs.ambiguity } {
                        AmbiguityPolicy::Report => {}
                        AmbiguityPolicy::Separate => cls5 = refs.ambiguous_id,
                        AmbiguityPolicy::Unclassified => { cls5 = NAME_NONE; left_trim_pos = 0; }
                    }
                }
            }
        } else if read_len > five_art_length {
            let prefix = &blk.get(rec.seq)[..five_art_length];
            // The overlay carries the trim it was recorded with; an anchored
            // index hit always trims exactly `five_art_length`.
            let hit = ext.get(prefix).copied().or_else(|| {
                let cls = match precomputed {
                    Some(pre) if pre[i].0 != NAME_NONE => {
                        tie_break = pre[i].1;
                        Some(refs.five_adapter_cls[pre[i].0 as usize])
                    }
                    Some(_) => refs.five_artificial_idx_map.get(prefix).copied(),
                    None => match refs.five_variant_index.as_ref().and_then(|ix| ix.lookup(prefix)) {
                        Some((adapter, ambiguous)) => {
                            tie_break = ambiguous;
                            Some(refs.five_adapter_cls[adapter as usize])
                        }
                        None => refs.five_artificial_idx_map.get(prefix).copied(),
                    },
                };
                cls.map(|c| (c, five_art_length as u32))
            });
            if let Some((id, trim)) = hit {
                left_trim_pos = trim as usize;
                cls5 = id;
                cls5_bool = true;
                if tie_break {
                    *ambiguous_hits += 1;
                    match refs.ambiguity {
                        AmbiguityPolicy::Report => {}
                        AmbiguityPolicy::Separate => cls5 = refs.ambiguous_id,
                        AmbiguityPolicy::Unclassified => {
                            cls5 = NAME_NONE;
                            cls5_bool = false;
                            left_trim_pos = 0;
                        }
                    }
                }
            }
        }

        // Was the anchored prefix a question the variant index could answer? If
        // it was, and the probe still missed, then no equal-length adapter sits
        // within `et` substitutions of it.
        let anchored_settled = read_len > five_art_length
            && et < 2
            && matcher::pack2bit(&blk.get(rec.seq)[..five_art_length]).is_some()
            && (precomputed.is_some()
                || refs
                    .five_variant_index
                    .as_ref()
                    .is_some_and(|ix| ix.max_err >= et));

        // Fallback for adapters the index cannot cover: a different length, an
        // ambiguity code, or an indel rather than a substitution.
        if refs.panel.is_none() && !tie_break && !cls5_bool && read_len > seed_len && !refs.five_art_seed_map.is_empty() {
            let mut best_d = usize::MAX;
            let mut done = false;
            for j in 0..1 + et {
                if j + seed_len >= read_len {
                    continue;
                }
                let seed = &blk.get(rec.seq)[j..j + seed_len];
                let Some(candidates) = refs.five_art_seed_map.get(seed) else {
                    continue;
                };
                for &(map_id5, pos) in candidates {
                    let Some(art_seq) = refs.five_seq_by_id[map_id5 as usize].as_ref() else {
                        continue;
                    };
                    let pos = pos as usize;
                    let overlapping_len = art_seq.len() - pos + j;
                    // An equal-length candidate can only reach edit distance 1
                    // through substitutions, and those were already ruled out by
                    // the index probe. (At two or more errors an insertion and a
                    // deletion can cancel out, so the check has to run.)
                    if anchored_settled
                        && art_seq.len() == five_art_length
                        && overlapping_len == art_seq.len()
                    {
                        continue;
                    }
                    if overlapping_len < read_len && overlapping_len >= seed_len {
                        let cand = &blk.get(rec.seq)[..overlapping_len];
                        if let Some(d) = bounded_edit_distance(art_seq, cand, et) {
                            if d < best_d {
                                best_d = d;
                                cls5 = refs.five_adapter_cls[map_id5 as usize];
                                left_trim_pos = overlapping_len;
                                if d == 0 {
                                    done = true;
                                    break;
                                }
                            }
                        }
                    }
                }
                if done {
                    break;
                }
            }
        }

        // The adapter region was located but carries no recognisable index, so
        // read the index sequence straight out of it. The original guard here
        // was `!cls5_bool && max_score5 > 0`, which could never hold because the
        // two were only ever set together.
        if refs.panel.is_none() && index_map_bool
            && left_trim_pos > 0
            && (cls5 == NAME_NONE || cls5 == refs.unknown_id)
            && !refs.five_index_map.is_empty()
        {
            let map_artseq = &blk.get(rec.seq)[..left_trim_pos];
            if map_artseq.len() >= seed_len {
                if let Some((id, tied)) = nearest_index(map_artseq, &refs.five_index_map, et) {
                    cls5 = id;
                    if tied {
                        tie_break = true;
                        *ambiguous_hits += 1;
                        match refs.ambiguity {
                            AmbiguityPolicy::Report => {}
                            AmbiguityPolicy::Separate => cls5 = refs.ambiguous_id,
                            AmbiguityPolicy::Unclassified => { cls5 = NAME_NONE; left_trim_pos = 0; }
                        }
                    }
                }
            }
        }

        // 3' adapter
        let mut found3 = false;
        if let Some(&PairedTrim::Boundary(end)) = pair_boundaries.get(i) {
            right_trim_pos = end.min(read_len);
            found3 = end < read_len;
            // Even when PE overlap found a boundary (e.g. chimeric sequence downstream
            // of an adapter dimer), scan inside `left_trim_pos..right_trim_pos` for a
            // full 3' adapter prefix so internal/pos-0 adapter dimers are never missed.
            if refs.three_panel.is_none() && !refs.three_internal_prefixes.is_empty() {
                if let Some(int_pos) = find_internal_three_adapter(
                    &blk.get(rec.seq)[..right_trim_pos],
                    left_trim_pos,
                    &refs.three_internal_prefixes,
                    et,
                ) {
                    if int_pos < right_trim_pos {
                        found3 = true;
                        right_trim_pos = int_pos;
                    }
                }
            }
        } else if let Some(panel) = &refs.three_panel {
            let seq = blk.get(rec.seq);
            simd::reverse_into(&seq[read_len.saturating_sub(panel.length() + et)..], &mut reversed);
            if let Some(hit) = panel.classify(&reversed, et, refs.unknown_id) {
                right_trim_pos = read_len - hit.trim;
                if index_map_bool {
                    cls3 = hit.label;
                    if hit.ambiguous {
                        *ambiguous_hits += 1;
                        match if refs.pairs.is_some() { AmbiguityPolicy::Separate } else { refs.ambiguity } {
                            AmbiguityPolicy::Report => {}
                            AmbiguityPolicy::Separate => cls3 = refs.ambiguous_id,
                            AmbiguityPolicy::Unclassified => cls3 = NAME_NONE,
                        }
                    }
                }
            }
        } else if refs.three_artificial_len > 0 && read_len >= seed_len {
            let mut best_d = usize::MAX;
            let mut done = false;
            for j in 0..1 + et {
                if read_len < seed_len + j {
                    continue;
                }
                let seed = &blk.get(rec.seq)[read_len - seed_len - j..read_len - j];
                let Some(candidates) = refs.three_art_seed_map.get(seed) else {
                    continue;
                };
                for &(map_id3, pos) in candidates {
                    let Some(art_seq) = refs.three_seq_by_id[map_id3 as usize].as_ref() else {
                        continue;
                    };
                    let pos = pos as usize;
                    let overlapping_len = pos + seed_len + j;
                    if overlapping_len >= seed_len
                        && overlapping_len <= art_seq.len()
                        && read_len >= overlapping_len
                    {
                        // reference and query must both be `overlapping_len` long:
                        // `pos` is already counted inside overlapping_len, adding it again
                        // leaves a `pos`-base overhang that the alignment would pay for
                        let cand = &blk.get(rec.seq)[read_len - seed_len - j - pos..];
                        // Removing every base requires the entire declared adapter,
                        // matched exactly, without contradicting the mate evidence.
                        if overlapping_len == read_len
                            && (cand != art_seq.as_slice()
                                || matches!(pair_boundaries.get(i), Some(PairedTrim::NoSupport)))
                        {
                            continue;
                        }
                        // A very short terminal match is common in clean DNA.
                        // For comparable paired reads with declared adapters, accept it
                        // only on the mate-supported path above.
                        if matches!(pair_boundaries.get(i), Some(PairedTrim::NoSupport))
                            && overlapping_len < 8 && read_len >= 24 {
                            continue;
                        }
                        if let Some(d) = bounded_edit_distance(&art_seq[0..overlapping_len], cand, et)
                        {
                            #[cfg(feature="experimental-short-mismatch")]
                            if matches!(pair_boundaries.get(i), Some(PairedTrim::Unavailable))
                                && read_len >= 24 && overlapping_len < 8 && d > 0 { continue; }
                            if matches!(pair_boundaries.get(i), Some(PairedTrim::NoSupport))
                                && overlapping_len.saturating_sub(2*d) < 12 { continue; }
                            let trim_pos = read_len - overlapping_len;
                            // Repeated seeds can match several exact adapter prefixes.
                            // Keep the longest exact overlap at this seed offset.
                            if d < best_d || (d == 0 && trim_pos < right_trim_pos) {
                                best_d = d;
                                found3 = true;
                                right_trim_pos = trim_pos;
                                done = d == 0;
                            }
                        }
                    }
                }
                if done {
                    break;
                }
            }
            // Also scan internally for a full 3' adapter prefix (catches short inserts
            // where the read extends past the 3' adapter into poly-G or downstream bases).
            if !refs.three_internal_prefixes.is_empty() {
                if let Some(int_pos) = find_internal_three_adapter(
                    blk.get(rec.seq),
                    left_trim_pos,
                    &refs.three_internal_prefixes,
                    et,
                ) {
                    if int_pos < right_trim_pos {
                        found3 = true;
                        right_trim_pos = int_pos;
                    }
                }
            }
        }

        if index_map_bool && found3 && !refs.three_index_map.is_empty() {
            let map_artseq = &blk.get(rec.seq)[right_trim_pos..];
            if map_artseq.len() >= seed_len {
                if let Some((id, tied)) = nearest_index(map_artseq, &refs.three_index_map, et) {
                    cls3 = id;
                    if tied {
                        *ambiguous_hits += 1;
                        match refs.ambiguity {
                            AmbiguityPolicy::Report => {}
                            AmbiguityPolicy::Separate => cls3 = refs.ambiguous_id,
                            AmbiguityPolicy::Unclassified => cls3 = NAME_NONE,
                        }
                    }
                }
            }
        }

        if trim_config.trim_name {
            let raw = blk.get(rec.name);
            let keep = trim_end_len(raw);
            let mut buf = Vec::with_capacity(keep + 32);
            buf.extend_from_slice(&raw[..keep]);
            if left_trim_pos > 0 && right_trim_pos < read_len {
                buf.extend_from_slice(
                    format!(" |trimed:0..{},{}..end", left_trim_pos, right_trim_pos).as_bytes(),
                );
            } else if left_trim_pos > 0 {
                buf.extend_from_slice(format!(" |trimed:0..{}", left_trim_pos).as_bytes());
            } else if right_trim_pos < read_len {
                buf.extend_from_slice(format!(" |trimed:{}..end", right_trim_pos).as_bytes());
            }
            if buf.len() != raw.len() {
                let s = blk.intern(&buf);
                blk.recs[i].name = s;
            }
        }

        if refs.panel.is_none() && cls5 != NAME_NONE && read_len > five_art_length && !tie_break {
            let prefix = &blk.get(blk.recs[i].seq)[..five_art_length];
            if !refs.five_artificial_idx_map.contains_key(prefix) && !ext.contains_key(prefix) {
                ext.insert(prefix.to_vec(), (cls5, left_trim_pos as u32));
            }
        }

        // Trim the adapter by narrowing the spans; no bytes move.
        if refs.pairs.is_some() && right_trim_pos < left_trim_pos {
            cls5 = NAME_NONE;
            cls3 = NAME_NONE;
        }
        right_trim_pos = right_trim_pos.max(left_trim_pos);
        blk.recs[i].seq = blk.recs[i].seq.slice(left_trim_pos, right_trim_pos);
        blk.recs[i].qual = blk.recs[i].qual.slice(left_trim_pos, right_trim_pos);

        if do_trim {
            let rec_now = blk.recs[i];
            let trimmer = LowQualityControlTrimmer;
            let result = trimmer.trim_low_quality(
                blk.get(rec_now.seq),
                blk.get(rec_now.qual),
                trim_config,
                mate_poly_ends.get(i).copied().flatten()
                    .filter(|_| right_trim_pos == read_len).and_then(|e| e.checked_sub(left_trim_pos)),
            );
            match result {
                Some((ltrim, mut rtrim_end)) => {
                    // If 3' poly/quality trimming shortened the read and no 3' adapter was
                    // found yet, re-check the newly exposed 3' suffix for a partial 3' adapter
                    // (e.g. [INSERT][partial 3' adapter][poly-G tail]).
                    if !found3
                        && rtrim_end < rec_now.seq.len as usize
                        && refs.three_artificial_len > 0
                        && refs.three_panel.is_none()
                    {
                        let full_from_ltrim = &blk.get(rec_now.seq)[ltrim..];
                        if let Some(rel_cut) = find_suffix_three_adapter(
                            full_from_ltrim,
                            rtrim_end - ltrim,
                            refs,
                            seed_len,
                            et,
                        ) {
                            rtrim_end = ltrim + rel_cut;
                        }
                    }
                    if rtrim_end <= ltrim || (rtrim_end - ltrim) < trim_config.length_offset {
                        if rtrim_end <= ltrim
                            && trim_config.length_offset == 0
                            && trim_config.min_mean_q == 0
                            && trim_config.min_complexity == 0.0
                        {
                            blk.recs[i].seq = rec_now.seq.slice(0, 0);
                            blk.recs[i].qual = rec_now.qual.slice(0, 0);
                        }
                        cls_out.push(Cls {
                            five: lowquality_id,
                            three: lowquality_id,
                        });
                        continue;
                    }
                    blk.recs[i].seq = rec_now.seq.slice(ltrim, rtrim_end);
                    blk.recs[i].qual = rec_now.qual.slice(ltrim, rtrim_end);
                    if trim_config.trim_name {
                        let raw = blk.get(blk.recs[i].name);
                        let keep = trim_end_len(raw);
                        let mut buf = Vec::with_capacity(keep + 32);
                        buf.extend_from_slice(&raw[..keep]);
                        buf.extend_from_slice(
                            format!(" |lowqual_trim:{}..{}", ltrim, rtrim_end).as_bytes(),
                        );
                        let s = blk.intern(&buf);
                        blk.recs[i].name = s;
                    }
                    cls_out.push(Cls { five: cls5, three: cls3 });
                }
                None => {
                    // When --min-length 0 and no post-trim filter failed, a read trimmed
                    // completely (e.g. 56bp all-G tail under --poly-trim 10) must be
                    // truncated to empty rather than emitted untrimmed into output FASTQ.
                    if trim_config.length_offset == 0
                        && trim_config.min_mean_q == 0
                        && trim_config.min_complexity == 0.0
                    {
                        blk.recs[i].seq = rec_now.seq.slice(0, 0);
                        blk.recs[i].qual = rec_now.qual.slice(0, 0);
                    }
                    cls_out.push(Cls {
                        five: lowquality_id,
                        three: lowquality_id,
                    });
                }
            }
        } else {
            cls_out.push(Cls { five: cls5, three: cls3 });
        }
    }
}

#[inline]
fn pair_sample(refs: &Refs, first: Cls, second: Cls, selected: u8, low: NameId) -> NameId {
    let table = refs.pairs.as_ref().unwrap();
    let mut sample = NAME_NONE;
    for (mask, ends) in [(1, first), (2, second)] {
        if selected & mask == 0 { continue; }
        if ends.five == low { return low; }
        if ends.five == refs.ambiguous_id || ends.three == refs.ambiguous_id { return refs.ambiguous_id; }
        if let Some(&id) = table.get(&(ends.five, ends.three)) {
            if sample != NAME_NONE && sample != id { return refs.ambiguous_id; }
            sample = id;
        }
    }
    sample
}

#[inline]
fn get_classification(cls1: Cls, cls2: Cls, idx_loc: u8, is_merged: bool) -> NameId {
    if is_merged {
        if idx_loc & 0b1 == 0b1 && cls1.five != NAME_NONE {
            cls1.five
        } else if idx_loc & 0b1 == 0b1 && cls1.three != NAME_NONE {
            cls1.three
        } else {
            NAME_NONE
        }
    } else if cls1.five != NAME_NONE && cls2.five != NAME_NONE && (idx_loc & 0b01 == 0b01 || idx_loc & 0b10 == 0b10) {
        if idx_loc & 0b01 == 0b01 {
            cls1.five
        } else if idx_loc & 0b10 == 0b10 {
            cls2.five
        } else {
            NAME_NONE
        }
    } else if cls1.five != NAME_NONE && cls2.five == NAME_NONE && idx_loc & 0b01 == 0b01 {
        cls1.five
    } else if cls1.five == NAME_NONE && cls2.five != NAME_NONE && idx_loc & 0b10 == 0b10 {
        cls2.five
    } else {
        NAME_NONE
    }
}

/// The anchored-matcher device in use. Without `--features gpu` only the CPU
/// variant exists, so the call sites stay identical either way.
#[derive(Default)]
pub struct Device {
    #[cfg(feature = "gpu")]
    pub gpu: Option<std::sync::Arc<gpu::GpuMatcher>>,
}

impl Device {
    #[cfg(feature = "gpu")]
    fn is_gpu(&self) -> bool {
        self.gpu.is_some()
    }
    #[cfg(not(feature = "gpu"))]
    fn is_gpu(&self) -> bool {
        false
    }

    #[cfg(feature = "gpu")]
    fn clone_handle(&self) -> Device {
        Device {
            gpu: self.gpu.clone(),
        }
    }
    #[cfg(not(feature = "gpu"))]
    fn clone_handle(&self) -> Device {
        Device::default()
    }

    /// Pick a device from `--device` and what the machine actually offers.
    /// `auto` only reaches for the GPU when the CPU variant index was not
    /// built, which is the regime where brute-force matching is the fallback.
    fn select(choice: &str, refs: &Refs, max_err: u32) -> Device {
        if refs.panel.is_some() {
            info!("Using fixed-layout barcode lookup");
            return Device::default();
        }
        if refs.five_art_length > 16 {
            // The wgpu kernel packs two bits per base in a 32-bit word.
            return Device::default();
        }
        let want_gpu = match choice {
            "cpu" => false,
            "gpu" => true,
            "auto" => refs.five_variant_index.is_none() && !refs.five_packed.is_empty(),
            other => {
                warn!("unknown --device '{}', using cpu", other);
                false
            }
        };
        if !want_gpu {
            return Device::default();
        }

        #[cfg(feature = "gpu")]
        {
            let labels: Vec<_> = refs.five_packed_ids.iter().map(|id| refs.five_adapter_cls[*id as usize]).collect();
            match gpu::GpuMatcher::with_labels(&refs.five_packed, &labels, max_err) {
                Some(g) => {
                    info!(
                        "GPU anchored matcher active: {} ({} adapters, <= {} errors)",
                        g.info(),
                        refs.five_packed.len(),
                        max_err
                    );
                    return Device {
                        gpu: Some(std::sync::Arc::new(g)),
                    };
                }
                None => {
                    warn!("no usable GPU adapter found; falling back to the CPU");
                    return Device::default();
                }
            }
        }
        #[cfg(not(feature = "gpu"))]
        {
            let _ = max_err;
            warn!("--device {} requested but this build lacks --features gpu; using the CPU", choice);
            Device::default()
        }
    }
}

/// Resolve every read's anchored 5' adapter on the GPU, returning one adapter
/// id per record (`NAME_NONE` when nothing was within the error budget).
#[cfg(feature = "gpu")]
fn gpu_prefix_match(
    refs: &Refs,
    dev: &Device,
    blk: &ReadBlock,
    packed: &mut Vec<u32>,
    raw: &mut Vec<u32>,
    out: &mut Vec<(NameId, bool)>,
) {
    let Some(g) = dev.gpu.as_ref() else { return };
    let l = refs.five_art_length;
    packed.clear();
    packed.reserve(blk.recs.len());
    for rec in &blk.recs {
        let seq = blk.get(rec.seq);
        // Reads too short, or carrying an N in the prefix, get a key no adapter
        // can match; they fall through to the CPU paths as before.
        let key = if seq.len() > l {
            matcher::pack2bit(&seq[..l]).map(|k| k as u32)
        } else {
            None
        };
        packed.push(key.unwrap_or(u32::MAX));
    }
    g.match_batch(packed, raw);
    out.clear();
    out.reserve(blk.recs.len());
    for (i, &a) in raw.iter().enumerate() {
        let seq = blk.get(blk.recs[i].seq);
        let unusable = packed[i] == u32::MAX && (seq.len() <= l || matcher::pack2bit(&seq[..l]).is_none());
        if unusable || a == gpu::NO_MATCH {
            out.push((NAME_NONE, false));
        } else {
            out.push((refs.five_packed_ids[(a & 0x7fff_ffff) as usize], a >> 31 != 0));
        }
    }
}

/// Per-worker scratch, reused across blocks so the hot loop allocates nothing.
struct WorkerState {
    cls1: Vec<Cls>,
    cls2: Vec<Cls>,
    ext: HashMap<Vec<u8>, (NameId, u32)>,
    out: OutBufs,
    ambiguous_hits: u64,
    #[cfg(feature = "gpu")]
    gpu_packed: Vec<u32>,
    #[cfg(feature = "gpu")]
    gpu_raw: Vec<u32>,
    #[cfg(feature = "gpu")]
    gpu_pre1: Vec<(NameId, bool)>,
    #[cfg(feature = "gpu")]
    gpu_pre2: Vec<(NameId, bool)>,
}

fn process_pair(
    refs: &Refs,
    files: &OutputFiles,
    mut blk1: ReadBlock,
    mut blk2: ReadBlock,
    st: &mut WorkerState,
    input_config: &InputConfig,
    align_config: &AlignConfig,
    trim_config: &TrimConfig,
    lowquality_id: NameId,
    dev: &Device,
) {
    let start = Instant::now();
    let idx_loc = input_config.idx_loc;
    let pe = !blk2.recs.is_empty();

    if pe && input_config.merge_pe {
        merge_pe(
            &mut blk1,
            &mut blk2,
            align_config.seed_len,
            align_config.error_tolerance,
            input_config.merge_error_percent,
            input_config.merge_conservative,
            if input_config.merge_short_inserts && refs.three_panel.is_none() && refs.three_index_map.is_empty() {
                &refs.three_seq_by_id
            } else { &[] },
        );
    }
    let merged: Vec<bool> = if pe && input_config.merge_pe {
        blk2.recs.iter().map(|rec| rec.seq.is_empty()).collect()
    } else { Vec::new() };

    #[cfg(feature = "gpu")]
    if dev.is_gpu() {
        gpu_prefix_match(
            refs,
            dev,
            &blk1,
            &mut st.gpu_packed,
            &mut st.gpu_raw,
            &mut st.gpu_pre1,
        );
    }
    #[cfg(feature = "gpu")]
    let pre1: Option<&[(NameId, bool)]> = if dev.is_gpu() { Some(&st.gpu_pre1) } else { None };
    #[cfg(not(feature = "gpu"))]
    let pre1: Option<&[(NameId, bool)]> = None;

    let pair_boundaries: Vec<_> = if pe && refs.three_artificial_len > 0
        && refs.three_panel.is_none() && refs.three_index_map.is_empty() {
        blk1.recs.iter().zip(&blk2.recs).enumerate().map(|(i, (a, b))| {
            // The consensus already ends at the R2 5' coordinate. An unmerged
            // pair still supplies ordinary physical evidence for read-through.
            if merged.get(i) == Some(&true) {
                return PairedTrim::Boundary(a.seq.len as usize);
            }
            let (left,right) = (blk1.get(a.seq), blk2.get(b.seq));
            let max_tail = left.len().max(right.len());
            match readthrough::boundary(left,right,max_tail,&refs.three_seq_by_id) {
                Some(end) => PairedTrim::Boundary(end),
                // A tested pair with no supported boundary is not missing evidence
                // merely because the mates have different lengths.
                #[cfg(feature = "experimental-asymmetric-guard")]
                None if left.len().min(right.len()) >= 24 => PairedTrim::NoSupport,
                None if left.len() == right.len() && left.len() >= 24 => PairedTrim::NoSupport,
                None => PairedTrim::Unavailable,
            }
        }).collect()
    } else { Vec::new() };

    let (poly1, poly2): (Vec<_>, Vec<_>) = if pe && trim_config.poly_mate {
        blk1.recs.iter().zip(&blk2.recs).map(|(a,b)| {
            let (s1,q1) = (blk1.get(a.seq),blk1.get(a.qual));
            let (s2,q2) = (blk2.get(b.seq),blk2.get(b.qual));
            (mate_poly_end(s1,q1,s2,q2,trim_config),mate_poly_end(s2,q2,s1,q1,trim_config))
        }).unzip()
    } else { (Vec::new(), Vec::new()) };

    st.ext.clear();
    classify_block(
        refs,
        idx_loc & 0b1 == 0b1,
        &mut blk1,
        align_config,
        trim_config,
        trim_config.trim_bool,
        &mut st.cls1,
        &mut st.ext,
        lowquality_id,
        &mut st.ambiguous_hits,
        pre1,
        &pair_boundaries,
        &poly1,
    );

    if pe {
        #[cfg(feature = "gpu")]
        if dev.is_gpu() {
            gpu_prefix_match(
                refs,
                dev,
                &blk2,
                &mut st.gpu_packed,
                &mut st.gpu_raw,
                &mut st.gpu_pre2,
            );
        }
        #[cfg(feature = "gpu")]
        let pre2: Option<&[(NameId, bool)]> = if dev.is_gpu() { Some(&st.gpu_pre2) } else { None };
        #[cfg(not(feature = "gpu"))]
        let pre2: Option<&[(NameId, bool)]> = None;

        st.ext.clear();
        classify_block(
            refs,
            idx_loc & 0b10 == 0b10,
            &mut blk2,
            align_config,
            trim_config,
            trim_config.trim_bool,
            &mut st.cls2,
            &mut st.ext,
            lowquality_id,
            &mut st.ambiguous_hits,
            pre2,
            &pair_boundaries,
            &poly2,
        );

        for i in 0..st.cls1.len() {
            let is_merged = merged.get(i).copied().unwrap_or(false);
            if trim_config.discard_failed && (st.cls1[i].five == lowquality_id || (!is_merged && st.cls2[i].five == lowquality_id)) { continue; }
            let cls = if refs.pairs.is_some() {
                pair_sample(refs, st.cls1[i], st.cls2[i], idx_loc, lowquality_id)
            } else { get_classification(st.cls1[i], st.cls2[i], idx_loc, is_merged) };
            if is_merged {
                st.out
                    .push_record(files.id(cls, VAR_MERGED), &blk1, &blk1.recs[i]);
            } else {
                st.out.push_pair([files.id(cls, VAR_MATE1), files.id(cls, VAR_MATE2)], &blk1, &blk2, i);
            }
        }
    } else {
        for i in 0..st.cls1.len() {
            let c = st.cls1[i];
            if trim_config.discard_failed && c.five == lowquality_id { continue; }
            let cls = if refs.pairs.is_some() {
                pair_sample(refs, c, Cls::default(), idx_loc, lowquality_id)
            } else if idx_loc & 0b1 == 0b1 && c.five != NAME_NONE {
                c.five
            } else if idx_loc & 0b1 == 0b1 && c.three != NAME_NONE {
                c.three
            } else {
                NAME_NONE
            };
            st.out
                .push_record(files.id(cls, VAR_MATE1), &blk1, &blk1.recs[i]);
        }
    }

    debug!("Time elapsed in process_pair() is: {:?}", start.elapsed());
}

// ---------------------------------------------------------------------------
// Writer
// ---------------------------------------------------------------------------

/// One output shard. Unlike the previous version this reports write failures to
/// the caller instead of logging and continuing, which used to let a full disk
/// silently truncate the output while the run still reported success.
///
/// Chunks arrive already serialised, so the writer only opens files lazily and
/// pushes bytes; there is nothing here worth an async runtime.
fn writer_thread(
    rx: std::sync::mpsc::Receiver<OutChunk>,
    paths: Arc<Vec<String>>,
) -> std::io::Result<()> {
    let mut handles: HashMap<u32, std::fs::File> = HashMap::with_capacity(64);

    for chunk in rx.iter() {
        if chunk.bytes.is_empty() {
            continue;
        }
        let path = &paths[chunk.file_id as usize];
        if !handles.contains_key(&chunk.file_id) {
            let f = std::fs::OpenOptions::new()
                .create(true)
                .append(true)
                .open(path)
                .map_err(|e| {
                    std::io::Error::new(e.kind(), format!("failed to open {}: {}", path, e))
                })?;
            handles.insert(chunk.file_id, f);
        }
        let file = handles.get_mut(&chunk.file_id).unwrap();
        file.write_all(&chunk.bytes).map_err(|e| {
            std::io::Error::new(e.kind(), format!("failed to write {}: {}", path, e))
        })?;
    }

    for (id, mut file) in handles.drain() {
        file.flush().map_err(|e| {
            std::io::Error::new(
                e.kind(),
                format!("failed to flush {}: {}", paths[id as usize], e),
            )
        })?;
    }
    Ok(())
}

/// Decompress and split one mate into fixed-size blocks on its own thread.
///
/// Both mates used to be read from a single thread, which serialised the two
/// gzip streams; giving each its own thread lets them inflate concurrently.
/// Blocks hold exactly `reads_per_unit` records (bar the last), so block *i*
/// from each mate covers the same record range and the pair stays aligned
/// without any cross-thread coordination.
fn reader_thread(
    path: String,
    reads_per_unit: usize,
    est_bytes: usize,
    decode_threads: usize,
    tx: SyncSender<ReadBlock>,
) -> std::io::Result<()> {
    let file = File::open(&path)?;
    if file.metadata()?.len() == 0 { return Ok(()); }
    let mmap = Arc::new(unsafe { MmapOptions::new().map(&file)? });
    if detect_codec(&path, &mmap) == Codec::Plain {
        let mut cursor = 0;
        while cursor < mmap.len() {
            let blk = mapped_block(&mmap, &mut cursor, reads_per_unit)?;
            if blk.is_empty() || tx.send(blk).is_err() { break; }
        }
        return Ok(());
    }

    // BGZF records each member's compressed size in its header, so the members can be
    // located without inflating and then inflated concurrently. Plain gzip offers no
    // such index and stays on the single-threaded streaming decoder.
    let bgzf = bgzf::block_offsets(&mmap[..]);
    let mut reader: Box<dyn std::io::BufRead> = match bgzf {
        Some(offsets) => {
            info!(
                "{}: BGZF input, {} blocks, {} decode threads",
                path,
                offsets.len() - 1,
                decode_threads
            );
            Box::new(std::io::BufReader::with_capacity(
                262_144,
                bgzf::BgzfReader::new(Arc::clone(&mmap), offsets, decode_threads),
            ))
        }
        None => {
            info!("{}: {} input", path, detect_codec(&path, &mmap[..]).name());
            open_compressed(&path, &mmap[..])
        }
    };
    loop {
        let mut blk = ReadBlock::with_capacity(est_bytes, reads_per_unit);
        let n = read_block(&mut *reader, &mut blk, reads_per_unit)?;
        if n == 0 {
            break;
        }
        let short = n < reads_per_unit;
        if tx.send(blk).is_err() {
            break; // consumer went away
        }
        if short {
            break;
        }
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Reference preparation
// ---------------------------------------------------------------------------

fn fastmap_five_art_idx(
    five_artificial_map: &BTreeMap<Vec<u8>, String>,
    five_index_map: &BTreeMap<Vec<u8>, String>,
) -> (usize, BTreeMap<Vec<u8>, String>) {
    let mut five_artificial_idx_map: BTreeMap<Vec<u8>, String> = BTreeMap::new();
    let mut stat_artfical_length: HashMap<usize, i32> = HashMap::new();
    // Index sequences are literal nucleotide strings; compile the matchers once
    // instead of rebuilding a regex for each (adapter, index) pair.
    let idx_matchers: Vec<(SeqMatcher, &String)> = five_index_map
        .iter()
        .map(|(seq, id)| (SeqMatcher::new(seq), id))
        .collect();

    for fa_map in five_artificial_map.iter() {
        let art_seq = fa_map.0;
        let count = stat_artfical_length.entry(art_seq.len()).or_insert(1);
        *count += 1;
        let mut hits = idx_matchers.iter().filter(|(matcher, _)| matcher.is_match(art_seq))
            .map(|(_, label)| label.as_str());
        let label = match hits.next() {
            Some(first) if first == fa_map.1 || hits.clone().any(|name| name == fa_map.1) => fa_map.1.as_str(),
            Some(first) if hits.all(|name| name == first) => first,
            _ => "unknown",
        };
        five_artificial_idx_map.insert(art_seq.clone(), label.to_owned());
    }

    let mut max_count = 0;
    let mut max_length = 0;
    for (length, count) in stat_artfical_length.iter() {
        if *count > max_count {
            max_count = *count;
            max_length = *length;
        }
    }
    (max_length, five_artificial_idx_map)
}

fn fastmap_art_seed(
    artificial_map: &BTreeMap<Vec<u8>, String>,
    seed_len: usize,
    interner: &mut Interner,
) -> BTreeMap<Vec<u8>, Vec<(NameId, usize)>> {
    let mut art_seed_map: BTreeMap<Vec<u8>, Vec<(NameId, usize)>> = BTreeMap::new();
    for (art_seq, id) in artificial_map.iter() {
        let id = interner.intern(id);
        if art_seq.len() < seed_len || seed_len == 0 {
            continue;
        }
        for i in 0..=art_seq.len() - seed_len {
            let seed = &art_seq[i..i + seed_len];
            art_seed_map
                .entry(seed.to_vec())
                .or_default()
                .push((id, i));
        }
    }
    art_seed_map
}

fn proceed_artidx_map(
    five_art_fa: &str,
    three_art_fa: &str,
    five_idx_fa: &str,
    three_idx_fa: &str,
    seed_len: usize,
    error_tolerance: usize,
    ambiguity: AmbiguityPolicy,
    index_start: Option<usize>,
    index_errors: Option<usize>,
    pair_file: Option<&str>,
    interner: &mut Interner,
) -> Result<Refs, std::io::Error> {
    debug!("run proceed_artidx_map");
    let start = Instant::now();
    let five_artificial_map = readfa_to_btreemap(five_art_fa);
    let three_artificial_map = readfa_to_btreemap(three_art_fa);
    let five_artificial_id_map = readfa_to_id_btreemap(five_art_fa);
    let three_artificial_id_map = readfa_to_id_btreemap(three_art_fa);
    let five_index_raw = readfa_to_btreemap(five_idx_fa);
    let three_index_raw = readfa_to_btreemap(three_idx_fa);

    let panel = panel::Panel::infer(&five_artificial_map, &five_index_raw, index_start, error_tolerance, index_errors, interner);
    let reverse = |map: &BTreeMap<Vec<u8>, String>| map.iter()
        .map(|(seq,id)| (seq.iter().rev().copied().collect::<Vec<_>>(),id.clone()))
        .collect::<BTreeMap<_,_>>();
    let three_panel = panel::Panel::infer(&reverse(&three_artificial_map), &reverse(&three_index_raw),
        None, error_tolerance, index_errors, interner);
    let mut pairs = None;
    if let Some(path) = pair_file {
        if panel.is_none() || three_panel.is_none() {
            return Err(std::io::Error::other("barcode pairs require a fixed layout at each end"));
        }
        let mut table = HashMap::new();
        for line in std::fs::read_to_string(path)?.lines().filter(|s| !s.trim().is_empty()) {
            let fields: Vec<_> = line.split('\t').collect();
            if fields.len() != 3 || !five_index_raw.values().any(|v| v == fields[0])
                || !three_index_raw.values().any(|v| v == fields[1]) || fields[2].is_empty()
                || fields[2].contains(['/', '\\', ':']) {
                return Err(std::io::Error::other(format!("invalid barcode pair: {line}")));
            }
            let pair = (interner.intern(fields[0]), interner.intern(fields[1]));
            if table.insert(pair, interner.intern(fields[2])).is_some() {
                return Err(std::io::Error::other(format!("duplicate barcode pair: {line}")));
            }
        }
        if table.is_empty() { return Err(std::io::Error::other("empty barcode pair table")); }
        pairs = Some(table);
    }
    if panel.is_none() && (index_start.is_some() || index_errors.is_some()) {
        return Err(std::io::Error::new(std::io::ErrorKind::InvalidInput, "requested barcode settings require a common fixed-width 5-prime layout"));
    }
    let (five_art_length, five_artificial_idx_str) = if let Some(layout) = &panel {
        (layout.length(), BTreeMap::new())
    } else {
        fastmap_five_art_idx(&five_artificial_map, &five_index_raw)
    };

    // The 5' seed map has to be keyed by adapter ids, because the candidate loop
    // resolves each hit back to its adapter sequence. It used to be built from
    // `five_artificial_idx_str`, whose values are *index* ids from the index
    // FASTA, so the subsequent lookup into the adapter-id map never matched and
    // the whole error-tolerant branch was unreachable.
    let five_art_seed_map = if panel.is_none() {
        fastmap_art_seed(&five_artificial_map, seed_len, interner)
    } else { BTreeMap::new() };
    let three_art_seed_map = fastmap_art_seed(&three_artificial_map, seed_len, interner);

    let five_artificial_idx_map: BTreeMap<Vec<u8>, NameId> = five_artificial_idx_str
        .iter()
        .map(|(k, v)| (k.clone(), interner.intern(v)))
        .collect();

    let five_index_map: Vec<(Vec<u8>, NameId, SeqMatcher)> = five_index_raw
        .iter()
        .map(|(seq, id)| (seq.clone(), interner.intern(id), SeqMatcher::new(seq)))
        .collect();
    let three_index_map: Vec<(Vec<u8>, NameId, SeqMatcher)> = three_index_raw
        .iter()
        .map(|(seq, id)| (seq.clone(), interner.intern(id), SeqMatcher::new(seq)))
        .collect();

    // Adapter id -> the classification that adapter carries. The 5' FASTA maps
    // adapter sequence -> adapter id, and `fastmap_five_art_idx` maps adapter
    // sequence -> index id, so the two join through the sequence.
    let unknown_id = interner.intern("unknown");
    let ambiguous_id = interner.intern("ambiguous");
    let n = interner.len();
    let mut five_adapter_cls: Vec<NameId> = vec![NAME_NONE; n];
    let mut indexable: Vec<(Vec<u8>, NameId)> = Vec::new();
    for (seq, adapter_id) in five_artificial_map.iter() {
        let Some(aid) = interner.get(adapter_id) else {
            continue;
        };
        let cls = five_artificial_idx_str
            .get(seq)
            .and_then(|s| interner.get(s))
            .unwrap_or(unknown_id);
        five_adapter_cls[aid as usize] = cls;
        if seq.len() == five_art_length {
            indexable.push((seq.clone(), aid));
        }
    }

    // Roughly 8M variants keeps the table in the tens of megabytes; past that
    // the alignment fallback is the better trade, which is also why cutadapt
    // caps its own index at three errors.
    const VARIANT_BUDGET: u64 = 8_000_000;
    let five_variant_index = if panel.is_some() { None } else { VariantIndex::build(
        &indexable,
        &five_adapter_cls,
        five_art_length,
        error_tolerance,
        VARIANT_BUDGET,
    ) };

    // Same adapters, same order, packed for the brute-force kernel.
    let mut five_packed: Vec<u32> = Vec::with_capacity(indexable.len());
    let mut five_packed_ids: Vec<NameId> = Vec::with_capacity(indexable.len());
    for (seq, aid) in &indexable {
        if let Some(k) = matcher::pack2bit(seq) {
            five_packed.push(k as u32);
            five_packed_ids.push(*aid);
        }
    }
    match five_variant_index.as_ref() {
        Some(ix) => {
            info!(
                "Building index of {} anchored 5' adapters ({} bp, <= {} errors): {} variants",
                indexable.len(),
                ix.len,
                ix.max_err,
                ix.entries()
            );
            // Correcting `e` errors unambiguously needs the adapters to be at least
            // `2e + 1` apart. Where they are not, some read prefixes sit equally close
            // to adapters from different libraries and the assignment is a coin toss.
            if ix.ambiguous_entries() > 0 {
                warn!(
                    "{} of {} indexed variants ({:.2}%) are equally close to adapters \
                     carrying different index labels, so this adapter set cannot correct \
                     {} error(s) unambiguously; reads landing on them are resolved by \
                     tie-break. See --ambiguous.",
                    ix.ambiguous_entries(),
                    ix.entries(),
                    100.0 * ix.ambiguous_entries() as f64 / ix.entries().max(1) as f64,
                    error_tolerance
                );
            }
        }
        None if panel.is_some() => info!("Using inferred fixed-width 5' barcode layout"),
        None => info!(
            "No 5' adapter index built ({} anchored adapters, {} bp, {} errors): \
             falling back to alignment",
            indexable.len(),
            five_art_length,
            error_tolerance
        ),
    }

    // Resolve adapter id -> adapter sequence once, indexed by interned id.
    let mut five_seq_by_id: Vec<Option<Vec<u8>>> = vec![None; n];
    let mut three_seq_by_id: Vec<Option<Vec<u8>>> = vec![None; n];
    for (id, seq) in five_artificial_id_map.iter() {
        if let Some(nid) = interner.get(id) {
            five_seq_by_id[nid as usize] = Some(seq.clone());
        }
    }
    for (id, seq) in three_artificial_id_map.iter() {
        if let Some(nid) = interner.get(id) {
            three_seq_by_id[nid as usize] = Some(seq.clone());
        }
    }
    let mut three_internal_prefixes: Vec<Vec<u8>> = three_seq_by_id
        .iter()
        .flatten()
        .filter(|s| s.len() >= 12)
        .map(|s| s[..s.len().min(20)].to_vec())
        .collect();
    three_internal_prefixes.sort_unstable();
    three_internal_prefixes.dedup();

    info!("valid five_artificial_idx_map number: {}", five_artificial_idx_map.len());
    info!("valid five_index_map number: {}", five_index_map.len());
    info!("valid three_artificial_map number: {}", three_artificial_map.len());
    info!("valid three_index_map number: {}", three_index_map.len());
    info!("Time elapsed in proceed_artidx_map() is: {:?}", start.elapsed());

    Ok(Refs {
        panel,
        three_panel,
        pairs,
        five_artificial_idx_map,
        five_variant_index,
        five_adapter_cls,
        five_packed,
        five_packed_ids,
        five_index_map,
        three_index_map,
        three_artificial_len: three_artificial_map.len(),
        five_art_seed_map,
        three_art_seed_map,
        five_seq_by_id,
        three_seq_by_id,
        three_internal_prefixes,
        five_art_length,
        unknown_id,
        ambiguous_id,
        ambiguity,
    })
}

fn pretrain(
    pretrain_reads_number: usize,
    refs: &Refs,
    input_config: &InputConfig,
    align_config: &AlignConfig,
    trim_config: &TrimConfig,
    lowquality_id: NameId,
) -> HashMap<Vec<u8>, (NameId, u32)> {
    let mut learned: HashMap<Vec<u8>, (NameId, u32)> = HashMap::new();
    if pretrain_reads_number == 0 {
        return learned;
    }
    debug!("run pretrain");
    let start = Instant::now();
    let mut cls = Vec::new();

    let mut blk = read_fastq(&input_config.pe1_fastq, pretrain_reads_number);
    classify_block(
        refs,
        input_config.idx_loc & 0b1 == 0b1,
        &mut blk,
        align_config,
        trim_config,
        false,
        &mut cls,
        &mut learned,
        lowquality_id,
        &mut 0,
        None,
        &[],
        &[],
    );

    if !input_config.pe2_fastq.is_empty() && Path::new(&input_config.pe2_fastq).exists() {
        let mut blk2 = read_fastq(&input_config.pe2_fastq, pretrain_reads_number);
        classify_block(
            refs,
            input_config.idx_loc & 0b10 == 0b10,
            &mut blk2,
            align_config,
            trim_config,
            false,
            &mut cls,
            &mut learned,
            lowquality_id,
            &mut 0,
            None,
            &[],
            &[],
        );
    }

    info!(
        "pretrain art-idx-map number: {}",
        refs.five_artificial_idx_map.len() + learned.len()
    );
    info!("Time elapsed in pretrain() is: {:?}", start.elapsed());
    learned
}

fn seg_pe(
    refs: Refs,
    interner: &Interner,
    learned: HashMap<Vec<u8>, (NameId, u32)>,
    input_config: &InputConfig,
    align_config: &AlignConfig,
    trim_config: &TrimConfig,
    lowquality_id: NameId,
    dev: &Device,
) -> std::io::Result<()> {
    let num_threads = input_config.num_threads.max(1);
    let batch = input_config.batch;
    let outdir = &input_config.outdir;

    debug!("run seg_pe");
    let start = Instant::now();

    let out_path = Path::new(outdir);
    if !out_path.exists() {
        match create_dir(out_path) {
            Ok(_) => info!("Directory created {}", out_path.display()),
            Err(e) => error!("Error creating directory: {}", e),
        }
    }

    let reads_per_unit = batch as usize;
    let pe2_exists = !input_config.pe2_fastq.is_empty() && Path::new(&input_config.pe2_fastq).exists();

    let mem = MemBudget::plan(
        input_config.max_mem,
        num_threads,
        reads_per_unit,
        pe2_exists,
    );
    if mem.block_records != reads_per_unit {
        warn!(
            "--batch {} would exceed the {} MiB memory ceiling; using {} records per block",
            reads_per_unit,
            mem.total >> 20,
            mem.block_records
        );
    }
    // The budget may have reduced the block size, so everything downstream uses
    // its figure rather than --batch directly.
    let reads_per_unit = mem.block_records;
    info!(
        "memory budget {} MiB: reader depth {}, worker depth {}, block {} reads, \
         output staging {} MiB/thread (projected peak {} MiB)",
        mem.total >> 20,
        mem.reader_depth,
        mem.worker_depth,
        mem.block_records,
        mem.out_total >> 20,
        mem.projected_peak(num_threads, pe2_exists) >> 20
    );

    let prefix1 = outdir.to_string() + "/" + &get_fastq_prefix(&input_config.pe1_fastq);
    let prefix2 = if pe2_exists {
        outdir.to_string() + "/" + &get_fastq_prefix(&input_config.pe2_fastq)
    } else {
        String::new()
    };

    let files = Arc::new(OutputFiles::build(interner, &prefix1, &prefix2));
    let paths = Arc::new(files.paths.clone());
    let n_files = files.len();

    // Writers: enough to keep a fast NVMe busy without thrashing the page cache.
    let n_writers = num_threads.clamp(1, 4);
    let mut writer_txs: Vec<SyncSender<OutChunk>> = Vec::with_capacity(n_writers);
    let mut writer_handles = Vec::with_capacity(n_writers);
    for _ in 0..n_writers {
        let (tx, rx) = std::sync::mpsc::sync_channel::<OutChunk>(16);
        writer_txs.push(tx);
        let paths = Arc::clone(&paths);
        writer_handles.push(thread::spawn(move || writer_thread(rx, paths)));
    }

    let refs = Arc::new(refs);
    let learned = Arc::new(learned);
    let ambiguous_total = Arc::new(std::sync::atomic::AtomicU64::new(0));
    let est_bytes = reads_per_unit * 4 * 128;

    // Readers: one per mate so the two gzip streams inflate concurrently.
    // Bounded queues keep at most a few blocks in flight per mate.
    let (r1_tx, r1_rx) = std::sync::mpsc::sync_channel::<ReadBlock>(mem.reader_depth);
    let pe1_path = input_config.pe1_fastq.clone();
    // Split the decode budget between the two mates, which inflate concurrently.
    let decode_threads = if pe2_exists {
        (num_threads / 2).clamp(1, 4)
    } else {
        num_threads.clamp(1, 8)
    };
    let reader1_handle = thread::spawn(move || {
        reader_thread(pe1_path, reads_per_unit, est_bytes, decode_threads, r1_tx)
    });

    let (reader2_handle, r2_rx) = if pe2_exists {
        let (tx, rx) = std::sync::mpsc::sync_channel::<ReadBlock>(mem.reader_depth);
        let pe2_path = input_config.pe2_fastq.clone();
        (
            Some(thread::spawn(move || {
                reader_thread(pe2_path, reads_per_unit, est_bytes, decode_threads, tx)
            })),
            Some(rx),
        )
    } else {
        (None, None)
    };

    let mut channels = Vec::new();
    let mut handles = Vec::new();
    let paired_flush = pe2_exists.then(|| Arc::new(std::sync::Mutex::new(())));
    for _ in 0..num_threads {
        let refs = Arc::clone(&refs);
        let files = Arc::clone(&files);
        let learned = Arc::clone(&learned);
        let (tx, rx) = std::sync::mpsc::sync_channel::<(ReadBlock, ReadBlock)>(mem.worker_depth);
        channels.push(tx);

        let writer_txs = writer_txs.clone();
        let paired_flush = paired_flush.clone();
        let ambiguous_total = Arc::clone(&ambiguous_total);
        let dev = dev.clone_handle();
        let trim_config = trim_config.clone();
        let align_config = align_config.clone();
        let input_config = input_config.clone();

        handles.push(thread::spawn(move || {
            let mut st = WorkerState {
                cls1: Vec::with_capacity(reads_per_unit),
                cls2: Vec::with_capacity(reads_per_unit),
                ext: HashMap::new(),
                out: OutBufs::new(n_files, writer_txs, &mem, paired_flush),
                ambiguous_hits: 0,
                #[cfg(feature = "gpu")]
                gpu_packed: Vec::new(),
                #[cfg(feature = "gpu")]
                gpu_raw: Vec::new(),
                #[cfg(feature = "gpu")]
                gpu_pre1: Vec::new(),
                #[cfg(feature = "gpu")]
                gpu_pre2: Vec::new(),
            };
            for (blk1, blk2) in rx.iter() {
                if blk1.is_empty() && blk2.is_empty() {
                    break;
                }
                // Seed each block's overlay with what pretrain learned.
                st.ext.clear();
                for (k, v) in learned.iter() {
                    st.ext.insert(k.clone(), *v);
                }
                process_pair(
                    &refs,
                    &files,
                    blk1,
                    blk2,
                    &mut st,
                    &input_config,
                    &align_config,
                    &trim_config,
                    lowquality_id,
                    &dev,
                );
            }
            st.out.flush_all();
            ambiguous_total.fetch_add(st.ambiguous_hits, std::sync::atomic::Ordering::Relaxed);
        }));
    }
    drop(writer_txs);

    let mut total_reads: usize = 0;
    let mut thread_load = vec![0usize; num_threads];

    // Both readers emit blocks of the same size in order, so the nth block from
    // each mate covers the same record range.
    loop {
        let mut blk1 = match r1_rx.recv() {
            Ok(b) => b,
            Err(_) => break,
        };
        let mut blk2 = match r2_rx.as_ref() {
            Some(rx) => match rx.recv() {
                Ok(b) => b,
                Err(_) => break,
            },
            None => ReadBlock::new(),
        };

        if pe2_exists {
            // The old line-wise `zip` stopped at the shorter file; match that.
            let n = blk1.recs.len().min(blk2.recs.len());
            if n == 0 {
                break;
            }
            blk1.recs.truncate(n);
            blk2.recs.truncate(n);
            total_reads += n;
        } else {
            if blk1.recs.is_empty() {
                break;
            }
            total_reads += blk1.recs.len();
        }

        let t = thread_load
            .iter()
            .enumerate()
            .min_by_key(|&(_, load)| load)
            .map(|(idx, _)| idx)
            .unwrap_or(0);
        thread_load[t] += 1;
        if channels[t].send((blk1, blk2)).is_err() {
            break;
        }
    }

    let mates = if pe2_exists { 2 } else { 1 };
    if pe2_exists {
        info!("Total handle paired reads: {} x 2", total_reads);
    } else {
        info!("Total handled single-end reads: {}", total_reads);
    }

    for tx in &channels {
        let _ = tx.send((ReadBlock::new(), ReadBlock::new()));
    }
    drop(channels);

    let mut worker_panic = false;
    for handle in handles {
        if handle.join().is_err() {
            worker_panic = true;
        }
    }
    if worker_panic {
        return Err(std::io::Error::other("a worker thread panicked"));
    }

    for h in writer_handles {
        match h.join() {
            Ok(Ok(())) => {}
            Ok(Err(e)) => return Err(e),
            Err(_) => return Err(std::io::Error::other("a writer thread panicked")),
        }
    }

    match reader1_handle.join() {
        Ok(Ok(())) => {}
        Ok(Err(e)) => return Err(e),
        Err(_) => return Err(std::io::Error::other("the PE1 reader thread panicked")),
    }
    if let Some(h) = reader2_handle {
        match h.join() {
            Ok(Ok(())) => {}
            Ok(Err(e)) => return Err(e),
            Err(_) => return Err(std::io::Error::other("the PE2 reader thread panicked")),
        }
    }

    let ambiguous = ambiguous_total.load(std::sync::atomic::Ordering::Relaxed);
    if ambiguous > 0 {
        let pct = 100.0 * ambiguous as f64 / (total_reads.max(1) * mates) as f64;
        let action = match refs.ambiguity {
            AmbiguityPolicy::Report => "kept (first equally-close adapter wins)",
            AmbiguityPolicy::Separate => "written to the _ambiguous outputs",
            AmbiguityPolicy::Unclassified => "treated as unclassified",
        };
        warn!(
            "{} reads ({:.4}%) matched two or more adapters equally well but with \
             different index labels; {}. Use --ambiguous to change this.",
            ambiguous, pct, action
        );
    }

    info!("Time elapsed in seg_pe() is: {:?}", start.elapsed());
    Ok(())
}

// ---------------------------------------------------------------------------
// Sequence search
// ---------------------------------------------------------------------------

/// Non-overlapping occurrences of `needle` in `haystack`, latest first, written
/// into `out`.
///
/// This replaces a `Regex::new` per call: the needle is a plain nucleotide
/// seed, so `memchr`'s SIMD substring searcher does the same job without
/// compiling anything or allocating a result vector per read.
fn find_subseq_rev(haystack: &[u8], needle: &[u8], out: &mut Vec<i16>) {
    out.clear();
    if needle.is_empty() || needle.len() > haystack.len() {
        return;
    }
    let finder = memchr::memmem::Finder::new(needle);
    let mut base = 0usize;
    while base + needle.len() <= haystack.len() {
        match finder.find(&haystack[base..]) {
            Some(p) => {
                let at = base + p;
                out.push(at as i16);
                base = at + needle.len(); // non-overlapping
            }
            None => break,
        }
    }
    out.reverse();
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn short_accidental_overlap_and_substituted_periodic_mates_remain_paired() {
        let mut scratch = Vec::new();
        assert_eq!(merge_offset(b"TTCATCGACTCTGCA", b"TCTGCAGACGGTCAT", 6, 1, 0, false, &mut scratch), None);
        let repeat = b"ACGT".repeat(37);
        let mut a = repeat.clone();
        let mut b = repeat;
        a[16] = b'G';
        b[47] = b'A';
        assert_eq!(merge_offset(&a, &b, 6, 1, 5, false, &mut scratch), None);
    }

    #[test]
    fn rate_allowance_is_opt_in_and_scales_with_overlap_length() {
        let mut x = 1284567u32;
        let a: Vec<_> = (0..100).map(|_| {
            x = x.wrapping_mul(1664525).wrapping_add(1013904223);
            b"ACGT"[(x >> 30) as usize]
        }).collect();
        let mut b = a.clone();
        for i in [20, 40, 60] { b[i] = if a[i] == b'A' { b'C' } else { b'A' }; }
        assert_eq!(merge_offset(&a, &b, 6, 1, 0, false, &mut Vec::new()), None);
        assert_eq!(merge_offset(&a, &b, 6, 1, 5, false, &mut Vec::new()), Some(0));
    }

    #[test]
    fn internal_seeds_can_rescue_a_long_overlap_with_errors_in_both_end_seeds() {
        let a = b"GCATTAGTCAAGTGGAACATGTGATACCGATTTTCACGTGTCAGAGATGGAGCTTCTAGGCAAAGGATAC";
        let mut b = *a;
        for i in [3, b.len() - 4] {
            b[i] = if b[i] == b'A' { b'C' } else { b'A' };
        }
        let mut scratch = Vec::new();
        assert_eq!(merge_offset(a, &b, 6, 1, 0, false, &mut scratch), None);
        assert_eq!(merge_offset(a, &b, 6, 1, 5, false, &mut scratch), Some(0));
    }

    #[test]
    fn overlapping_seed_hits_include_the_terminal_placement() {
        let left = b"TCGCGTAATCTGATCTGATC";
        let right = b"ATCTGATCCGTAATCGGCGT";
        assert_eq!(merge_offset(left, right, 8, 0, 0, false, &mut Vec::new()), Some(12));
    }

    #[test]
    fn overlapping_mates_and_shared_output() {
        let refs=Interner::new();
        let files=OutputFiles::build(&refs,"R1","R2");
        assert_eq!(files.id(NAME_NONE, VAR_MATE1), files.id(NAME_NONE, VAR_MERGED));
        assert_ne!(files.id(NAME_NONE, VAR_MATE1), files.id(NAME_NONE, VAR_MATE2));
        let seq=b"ACGTCCTACTGAGCTAGGTCGCTAACTGCA";
        let mut scratch=Vec::new();
        assert_eq!(merge_offset(seq,seq,8,0,0,false,&mut scratch),Some(0));
        let left=[seq.as_slice(),b"AGAT"].concat();
        let right=[b"CCAA",seq.as_slice()].concat();
        assert_eq!(merge_offset(&left,&right,8,0,0,false,&mut scratch),Some(-4));
        assert_eq!(merge_offset(b"ACGTACGTACGTACGT",b"ACGTACGTACGTACGT",8,0,0,false,&mut scratch),None);
        let (s,q)=merge_pe_by_qual(b"AC",b"GT",b"!I",b"I!",0);
        assert_eq!((s,q),(b"GC".to_vec(),b"II".to_vec()));
    }

    /// `find_subseq_rev` replaced a per-call `Regex`; it has to agree with the
    /// matcher it replaced, including the non-overlapping and reversed-order
    /// conventions the callers rely on.
    #[test]
    fn subseq_search_agrees_with_the_matcher_it_replaced() {
        let alphabet = b"ACGT";
        let mut seed: u64 = 0xDEAD_BEEF_CAFE_1234;
        let mut rnd = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let mut got = Vec::new();
        for _ in 0..3000 {
            let hl = (rnd() % 60) as usize;
            let nl = 1 + (rnd() % 6) as usize;
            let hay: Vec<u8> = (0..hl).map(|_| alphabet[(rnd() % 4) as usize]).collect();
            let ndl: Vec<u8> = (0..nl).map(|_| alphabet[(rnd() % 4) as usize]).collect();
            find_subseq_rev(&hay, &ndl, &mut got);
            let want = SeqMatcher::new(&ndl).find_all_rev(&hay);
            assert_eq!(got, want, "hay={:?} needle={:?}", hay, ndl);
        }
    }
}

fn parse_terminal_quality(value: &str) -> Result<(u8, u8), String> {
    let parse = |part: &str| {
        part.parse::<u8>()
            .ok()
            .filter(|&q| q <= 93)
            .ok_or_else(|| String::from("expected Q or Q5,Q3 with each Phred cutoff in 0..=93"))
    };
    match value.split_once(',') {
        Some((five, three)) => Ok((parse(five)?, parse(three)?)),
        None => parse(value).map(|q| (q, q)),
    }
}

impl Args {
    fn effective_poly_bridge(&self) -> PolyBridge {
        if self.poly_interrupted {
            PolyBridge::Aggressive
        } else if let Some(b) = self.poly_bridge {
            b
        } else if self.poly_trim > 0 {
            PolyBridge::Conservative
        } else {
            PolyBridge::Off
        }
    }

    fn validate(&self) -> Result<(), String> {
        if (self.poly_unresolved != PolyUnresolved::Single && self.poly_trim == 0)
            || (matches!(self.poly_unresolved, PolyUnresolved::Keep | PolyUnresolved::QualityPrefix | PolyUnresolved::QualityTransition) && !self.poly_mate) {
            return Err("--poly-3prime-fallback requires a positive --poly-trim; keep and quality policies also require --poly-mate".into());
        }
        if self.poly_mate && (self.poly_trim == 0 || self.pe2_fastq.is_empty()) {
            return Err("--poly-mate requires a positive --poly-trim and paired FASTQ".into());
        }
        if self.poly_interrupted && self.poly_bridge.is_some() {
            return Err("--poly-interrupted conflicts with --poly-bridge".into());
        }
        if self.qual_truncate_q.is_some() && self.qual_window == 0 {
            return Err("--qual-truncate-q requires a positive --qual-truncate-window".into());
        }
        if self.qual_window > 0 && self.qual_truncate_q.unwrap_or(self.qual_trim.1) == 0 {
            return Err("--qual-truncate-window requires a positive 3-prime quality cutoff in --qual-trim or --qual-truncate-q".into());
        }
        if self.poly_trim == 0 && (self.poly_bridge.is_some() || self.poly_interrupted || self.poly_end != PolyEnd::Both) {
            return Err("--poly-bridge and --poly-end require a positive --poly-trim".into());
        }
        if self.poly_end == PolyEnd::FivePrime && (self.poly_mate || self.poly_unresolved != PolyUnresolved::Single) {
            return Err("--poly-mate and --poly-3prime-fallback apply to 3-prime trimming".into());
        }
        if !(0.0..=8.0).contains(&self.min_complexity) || self.min_mean_q > 93 {
            return Err("invalid QC threshold".into());
        }

        if !Path::new(&self.pe1_fastq).exists() {
            return Err(format!("PE1 FASTQ file not found: {}", self.pe1_fastq));
        }

        if self.merge_error_percent > 0 && !self.merge_pe {
            return Err("--merge-error-percent requires --merge-pe".into());
        }
        if self.merge_pe && self.pe2_fastq.is_empty() {
            return Err("--merge-pe requires paired FASTQ".into());
        }
        if !self.pe2_fastq.is_empty() && !Path::new(&self.pe2_fastq).exists() {
            return Err(format!("R2 FASTQ file not found: {}", self.pe2_fastq));
        }
        Ok(())
    }
}

fn main() {
    env_logger::init();
    if std::env::args_os().nth(1).as_deref()==Some(std::ffi::OsStr::new("inspect")){
        if let Err(e)=layout::inspect(){eprintln!("segpe inspect: {e}");std::process::exit(1);}
        return;
    }
    if std::env::args_os().nth(1).as_deref() == Some(std::ffi::OsStr::new("layout")) {
        if let Err(e) = layout::run() {
            eprintln!("segpe layout: {e}");
            std::process::exit(1);
        }
        return;
    }

    let args = Args::parse();
    if let Err(message) = args.validate() {
        eprintln!("{message}");
        std::process::exit(1);
    }
    if args.pe2_fastq.is_empty() {
        info!("Running in single-end mode with R1 only");
    }
    let poly_bridge = args.effective_poly_bridge();

    let input_config = InputConfig {
        five_art_fa: args.five_art_fa.clone(),
        three_art_fa: args.three_art_fa.clone(),
        five_idx_fa: args.five_idx_fa.clone(),
        three_idx_fa: args.three_idx_fa.clone(),
        idx_loc: args.idx_loc,
        pe1_fastq: args.pe1_fastq.clone(),
        pe2_fastq: args.pe2_fastq.clone(),
        outdir: args.outdir.clone(),
        num_threads: args.num_threads,
        batch: args.batch,
        train: args.train,
        merge_pe: args.merge_pe,
        merge_error_percent: args.merge_error_percent,
        merge_conservative: args.merge_conservative,
        merge_short_inserts: args.merge_short_inserts,
        max_mem: args.max_mem,
    };

    let mut interner = Interner::new();
    let lowquality_id = interner.intern("lowquality");

    let mut refs = match proceed_artidx_map(
        &input_config.five_art_fa,
        &input_config.three_art_fa,
        &input_config.five_idx_fa,
        &input_config.three_idx_fa,
        args.seed_len,
        args.error_tolerance as usize,
        AmbiguityPolicy::parse(&args.ambiguous),
        args.five_index_start,
        args.index_errors,
        args.barcode_pairs.as_deref(),
        &mut interner,
    ) {
        Ok(r) => r,
        Err(e) => {
            error!("Error during map initialization: {:?}", e);
            std::process::exit(1);
        }
    };

    if matches!(args.device.as_str(), "cuda" | "npu") {
        if args.device == "npu" {
            if args.npu_backend != "auto" {
                std::env::set_var("SEGPE_NPU_BACKEND", &args.npu_backend);
            }
            std::env::set_var("SEGPE_NPU_PRECISION", &args.npu_precision);
        }
        let result = refs.panel.as_mut().ok_or_else(|| "accelerator requires a shared barcode layout".into())
            .and_then(|panel| panel.enable_device(&args.device));
        if let Err(e) = result {
            eprintln!("{} initialization failed: {e}", args.device);
            std::process::exit(1);
        }
        info!("{} barcode matching enabled", args.device);
    }
    let trim_config = TrimConfig {
        qual_trim: args.qual_trim,
        qual_window: args.qual_window,
        qual_window_cutoff: args.qual_truncate_q.unwrap_or(args.qual_trim.1),
        poly_bridge,
        poly_end: args.poly_end,
        poly_mate: args.poly_mate,
        poly_unresolved: args.poly_unresolved,
        n_trim: args.n_trim,
        length_offset: args.length_offset,
        ascii_offset: args.quality_ascii_offset,
        poly_trim: if args.poly_trim > 0 { Some(args.poly_trim) } else { None },
        trim_name: args.trim_name,
        min_mean_q: args.min_mean_q,
        min_complexity: args.min_complexity,
        discard_failed: args.discard_failed,
        trim_bool: args.qual_trim != (0, 0) || args.qual_window > 0 || args.n_trim || args.poly_trim > 0 || args.min_mean_q > 0 || args.min_complexity > 0.0 || args.discard_failed,
    };

    let align_config = AlignConfig {
        seed_len: args.seed_len,
        error_tolerance: args.error_tolerance,
        match_score: args.match_score,
        error_score: args.error_score,
        gap_open_score: args.gap_open_score,
        gap_extend_score: args.gap_extend_score,
    };

    let learned = pretrain(
        args.train,
        &refs,
        &input_config,
        &align_config,
        &trim_config,
        lowquality_id,
    );

    let dev = Device::select(&args.device, &refs, args.error_tolerance as u32);

    match seg_pe(
        refs,
        &interner,
        learned,
        &input_config,
        &align_config,
        &trim_config,
        lowquality_id,
        &dev,
    ) {
        Ok(_) => info!("Processing completed successfully"),
        Err(err) => {
            error!("Error during processing: {}", err);
            std::process::exit(1);
        }
    }
}
