//! Demultiplex structured short/long reads and synchronized reduced-alphabet observations.
use clap::Parser;
use memmap2::Mmap;
use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{self, BufRead, Write};
use std::path::{Path, PathBuf};
mod aliases;
mod background;
mod calibration;
mod fingerprint;
mod confirm;
mod dual_index;
mod inspect;
mod pooled;
mod quality;
mod isolated_phred;
mod r1_profile;
mod paired_profile;
mod r2_masks;
mod paired_odds;
mod prefix_deletion;
mod review;
mod substitutions;
mod udi_rescue;
pub use inspect::run as inspect;

#[derive(Parser)]
#[command(
    name = "segpe layout",
    about = "Demultiplex synchronized FASTQ streams using an explicit library layout"
)]
struct Args {
    /// Reuse full slow-path decisions in this run; zero disables the cache.
    #[arg(long, default_value_t = 0)]
    online_cache: usize,
    /// TSV: source (R1/R2/I1/I2, optional :rc), FASTQ path, symbol map (IUPAC or X=AG,Y=CT).
    #[arg(long)]
    inputs: PathBuf,
    /// TSV: sample, R1-prefix, R1-suffix, R2-prefix, R2-suffix, I1, I2. Omit for QC-only.
    #[arg(long)]
    samples: Option<PathBuf>,
    /// New output directory, published after all streams pass synchronization checks.
    #[arg(short, long)]
    outdir: PathBuf,
    /// Keep matched inline barcodes in R1/R2 output while applying QC to the payload.
    /// Cannot be combined with terminal quality trimming.
    #[arg(long, requires = "samples", conflicts_with = "trim_q")]
    keep_inline_barcodes: bool,
    /// Extract this many UMI bases from the assigned R1 payload prefix, before QC.
    /// Write per-template sequence and Phred+33 quality to umi.tsv.
    #[arg(long, requires = "samples")]
    r1_umi_length: Option<std::num::NonZeroUsize>,
    /// Total substitutions allowed across required segments.
    #[arg(long, default_value_t = 0)]
    errors: usize,
    /// For a validated burst-error protocol, require all substitutions in one
    /// barcode segment to fit in this many consecutive cycles.
    #[arg(long, requires = "samples", conflicts_with_all = ["indels", "barcode_aliases", "udi_max_mismatch_q", "quality_odds"])]
    substitution_window: Option<std::num::NonZeroUsize>,
    /// Fixed paired 5' barcodes: require exact R1 and unique R2 compatibility with
    /// an independently validated set of substitution masks (one 0/1 string per
    /// line, 1 = mismatch at that cycle; include the all-zero exact mask).
    #[arg(long, requires = "samples", conflicts_with_all = ["errors", "substitution_window", "indels", "barcode_aliases", "quality_odds", "udi_max_mismatch_q", "local_radius", "online_cache"])]
    r2_substitution_masks: Option<PathBuf>,
    /// Also reject a compatible R2 that the panel registers only against another R1.
    #[arg(long, requires="r2_substitution_masks")]
    r2_mask_reject_unused: bool,
    /// Minimum joint likelihood odds against competing samples and alternative
    /// barcode pairs. For two fixed literal R1/R2 prefixes with calibrated Phred.
    #[arg(long, requires = "samples", conflicts_with_all = ["paired_error_profiles", "errors", "indels", "substitution_window", "r2_substitution_masks", "udi_max_mismatch_q", "barcode_aliases", "quality_odds", "local_radius", "online_cache"])]
    paired_index_odds: Option<f64>,
    /// Use a substitution and background profile fitted on independent paired controls.
    #[arg(long, requires = "paired_index_odds")]
    paired_odds_profile: Option<PathBuf>,
    /// Allow an intact R1 barcode or one reproducible deletion at START:LENGTH
    /// (one-based reference coordinates), or supply a control TSV of reference and
    /// observed barcode sequences with independently known boundaries. Conflicting trim boundaries
    /// are ambiguous unless --boundary-quality-gap distinguishes them.
    #[arg(long, requires = "samples", conflicts_with_all = ["errors", "indels", "paired_error_profiles", "r1_error_profile", "paired_index_odds", "r2_substitution_masks", "quality_odds", "local_radius", "barcode_aliases", "online_cache", "substitution_window", "udi_max_mismatch_q"])]
    r1_barcode_deletion: Option<String>,
    /// For unique dual indexes, rescue one literal substitution per index only when
    /// its Phred is at most Q and both indexes identify the same sample row.
    #[arg(long, requires = "samples", conflicts_with_all = ["indels", "quality_odds", "local_radius", "barcode_aliases", "online_cache"])]
    udi_max_mismatch_q: Option<u8>,
    /// Optional forward R1 two-SNP fingerprint for checking corrected UDI assignments.
    #[arg(long, requires = "udi_max_mismatch_q")]
    r1_fingerprint: Option<PathBuf>,
    /// Require two compatible high-quality SNPs when both UDI ends need correction.
    #[arg(long, requires = "r1_fingerprint")]
    confirm_double_rescue: bool,
    /// TSV of recurrent one-base observations learned from labelled R1 controls.
    /// Default to exact lookup. Use --errors 1 with --quality-odds for quality-based rescue.
    #[arg(long, requires_all = ["samples","alias_cohort"], conflicts_with_all = ["indels","quality_model","local_radius"])]
    barcode_aliases: Option<PathBuf>,
    /// Accept learned aliases exactly; restrict quality-based correction to the original barcodes.
    #[arg(long, requires_all = ["barcode_aliases", "quality_odds"])]
    canonical_only_correction: bool,
    /// Known and negative observation counts from learn_barcode_background.py.
    #[arg(long, requires="barcode_aliases", conflicts_with_all=["quality_odds","canonical_only_correction"])]
    barcode_background: Option<PathBuf>,
    /// Optional compiled neural review table for eight-base R1 barcodes.
    #[arg(long, requires="barcode_background", conflicts_with="confirm_index")]
    r1_review: Option<PathBuf>,
    /// Write the read names and decisions for prefixes sent for review.
    #[arg(long, requires="r1_review")]
    review_audit: bool,
    /// Score all eight-base references and pool by sample, with this prior fraction of uniform noise.
    #[arg(long, requires="barcode_background", conflicts_with="r1_review")]
    pooled_noise: Option<f64>,
    /// Use a likelihood bound for early decisions at the calibrated threshold.
    #[arg(long, requires="pooled_noise")]
    pooled_bound: bool,
    /// Minimum estimated sample probability under the labelled background model (default 0.9).
    #[arg(long, requires="barcode_background")]
    min_posterior: Option<f64>,
    /// Independent controls: label, R1 barcode, Phred+33 qualities, optional oriented confirmation barcode (TSV).
    #[arg(long, requires_all=["barcode_background","target_far"], conflicts_with="min_posterior")]
    negative_controls: Option<PathBuf>,
    /// Target unknown false acceptance rate calibrated at one-sided 95% confidence.
    #[arg(long, requires="negative_controls")]
    target_far: Option<f64>,
    /// Confirm the R1 sample by an exact, independent I1 or I2 barcode prefix.
    #[arg(long, requires="barcode_background")]
    confirm_index: Option<PathBuf>,
    /// Allow one substitution in a confirmation index set with minimum distance three.
    #[arg(long, requires="confirm_index")]
    confirm_one_substitution: bool,
    /// Expected library protocol / sequencer / chemistry group for barcode aliases.
    #[arg(long, requires = "barcode_aliases")]
    alias_cohort: Option<String>,
    /// Rescue unique 1-substitution 8-nt R1 neighbors using 8-base Phred odds (strict, acc, or TAU,GAMMA,MIN_ANCHOR).
    #[arg(long, requires = "samples", conflicts_with_all = ["indels", "r1_error_profile", "paired_index_odds", "paired_error_profiles", "r2_substitution_masks", "r1_barcode_deletion"])]
    isolated_phred_rescue: Option<String>,
    /// Optional labelled directional control TSV (label, 8-nt R1 barcode, Phred+33) to learn batch-confirmed 1-base aliases.
    #[arg(long, requires = "isolated_phred_rescue")]
    directional_controls: Option<PathBuf>,
    /// Extract high-confidence barcode training labels from 3' adapter read-through in R1 before demultiplexing.
    #[arg(long, requires = "isolated_phred_rescue")]
    auto_readthrough_adapter: Option<String>,
    /// Self-train recurrent high-Q barcode variants on unique degree-1 neighbors directly from unlabelled R1 counts.
    #[arg(long, requires = "isolated_phred_rescue")]
    auto_satellite: bool,
    /// Correct one substitution only for R1 prefix barcodes at least three
    /// bases from every other sample. Requires --errors 1 and A/C/G/T prefixes.
    #[arg(long, conflicts_with = "indels")]
    local_radius: bool,
    /// Re-evaluate non-exact substitution matches using Phred likelihoods.
    /// Minimum likelihood ratio over the unknown background and competing sample (>1).
    #[arg(long, requires = "samples")]
    quality_odds: Option<f64>,
    /// Score all distinct 8-base R1 sample barcodes against uniform background with a labelled Phred error profile.
    #[arg(long, requires_all = ["quality_odds", "r1_profile_cohort"], conflicts_with_all = ["errors", "r2_substitution_masks", "substitution_window", "quality_model", "neighbor_odds", "barcode_aliases", "udi_max_mismatch_q", "local_radius", "indels", "online_cache"])]
    r1_error_profile: Option<PathBuf>,
    /// Expected library/sequencer cohort for the R1 Phred error profile.
    #[arg(long, requires = "r1_error_profile")]
    r1_profile_cohort: Option<String>,
    /// Minimum winner/runner-up ratio for exhaustive R1 likelihoods (default: --quality-odds).
    #[arg(long, requires = "r1_error_profile")]
    r1_runner_odds: Option<f64>,
    /// Quality profiles from labelled R1 and R2 controls for paired 8-base prefixes.
    #[arg(long, num_args=2, requires_all=["samples", "paired_profile_cohort", "paired_background_ratio"], conflicts_with_all=["errors","indels","quality_odds","r2_substitution_masks","barcode_aliases","udi_max_mismatch_q","substitution_window","local_radius","online_cache"])]
    paired_error_profiles: Vec<PathBuf>,
    #[arg(long, requires="paired_error_profiles")]
    paired_profile_cohort: Option<String>,
    /// Minimum likelihood ratio of the winning pair to the strongest background explanation.
    #[arg(long, requires="paired_error_profiles")]
    paired_background_ratio: Option<f64>,
    /// Minimum likelihood ratio against a barcode one substitution from the winner.
    #[arg(long, requires = "quality_odds")]
    neighbor_odds: Option<f64>,
    /// Calibration TSV from labelled controls. Repeat for different barcode segments.
    #[arg(long, requires_all = ["quality_odds", "quality_cohort"])]
    quality_model: Vec<PathBuf>,
    /// Expected library protocol / sequencer / chemistry group of the model.
    #[arg(long, requires = "quality_model")]
    quality_cohort: Option<String>,
    /// Count insertions and deletions as edits; tied trim boundaries are ambiguous.
    #[arg(long)]
    indels: bool,
    /// Require a unique Phred increase between each inline barcode and its
    /// insert, supported by the next four insert bases (protocol-specific).
    #[arg(long, requires = "samples", conflicts_with_all = ["online_cache", "quality_odds"], value_parser = clap::value_parser!(u8).range(1..=93))]
    boundary_quality_gap: Option<u8>,
    /// Trim terminal payload bases with Phred below this value.
    #[arg(long, default_value_t = 0)]
    trim_q: u8,
    /// Minimum mean payload Phred score (Phred+33 FASTQ).
    #[arg(long, default_value_t = 0)]
    min_mean_q: u8,
    /// Minimum empirical dinucleotide entropy in bits. Zero disables the filter.
    #[arg(long, default_value_t = 0.0)]
    min_complexity: f64,
    #[arg(long, alias = "minimum-length", default_value_t = 1)]
    min_length: usize,
    /// Omit failed QC records from FASTQ; counts are retained in counts.tsv.
    #[arg(long)]
    discard_failed: bool,
    /// Trim terminal homopolymer tails (A/C/G/T) of at least this length from payload ends. Zero disables.
    #[arg(long, default_value_t = 0)]
    poly_trim: usize,
    /// Which end(s) to trim homopolymer tails from (3prime, 5prime, both).
    #[arg(long, value_enum, default_value_t = crate::utils::PolyEnd::Both)]
    poly_end: crate::utils::PolyEnd,
    /// Sparse-error bridging mode for homopolymer trimming (off, conservative, aggressive).
    #[arg(long, value_enum)]
    poly_bridge: Option<crate::utils::PolyBridge>,
    /// Merge overlapping paired-end payloads into a single consensus read (<label>_merged.fastq).
    #[arg(long)]
    merge_pe: bool,
    /// Maximum mismatch percentage (0..=100) allowed in the PE overlap when --merge-pe is set.
    #[arg(long, default_value_t = 10)]
    merge_error_percent: u8,
    /// Require a stricter PE overlap statistical threshold when --merge-pe is set.
    #[arg(long)]
    merge_conservative: bool,
}

const SYMBOLS: &[u8; 16] = b"-ACMGRSVTWYHKDBN";
const SOURCES: [&str; 4] = ["R1", "R2", "I1", "I2"];
fn bad(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}
fn mask(c: u8) -> u8 {
    SYMBOLS
        .iter()
        .position(|x| *x == c.to_ascii_uppercase())
        .unwrap_or(0) as u8
}
fn symbol_map(spec: &str) -> io::Result<[u8; 256]> {
    let mut map = [0; 256];
    if spec == "IUPAC" {
        for (i, &s) in SYMBOLS.iter().enumerate().skip(1) {
            map[s as usize] = i as u8;
        }
    } else {
        for item in spec.split(',') {
            let (key, value) = item
                .split_once('=')
                .ok_or_else(|| bad("expected symbol=ACGT-set"))?;
            if key.len() != 1
                || !key.as_bytes()[0].is_ascii_graphic()
                || key == "N"
                || value.is_empty()
                || !value.bytes().all(|b| b"ACGT".contains(&b))
            {
                return Err(bad(format!("invalid observation mapping {item}")));
            }
            let entry = &mut map[key.as_bytes()[0].to_ascii_uppercase() as usize];
            if *entry != 0 {
                return Err(bad("duplicate observation symbol"));
            }
            *entry = value.bytes().fold(0, |m, b| m | mask(b));
        }
    }
    map[b'N' as usize] = 15;
    Ok(map)
}

struct Stream {
    source: usize,
    reverse: bool,
    path: PathBuf,
    alphabet: [u8; 256],
    map: Option<Mmap>,
}
fn inputs(file: &Path, open_fastq: bool) -> io::Result<Vec<Stream>> {
    let mut streams = Vec::new();
    for line in fs::read_to_string(file)?
        .lines()
        .filter(|s| !s.trim().is_empty() && !s.starts_with('#'))
    {
        let fields: Vec<_> = line.split('\t').collect();
        let [name, path, alphabet] = fields[..] else {
            return Err(bad("inputs.tsv requires three columns"));
        };
        let reverse = name.ends_with(":rc");
        let name = name.strip_suffix(":rc").unwrap_or(name);
        let source = SOURCES
            .iter()
            .position(|s| *s == name)
            .ok_or_else(|| bad("unknown stream name"))?;
        let path = file.parent().unwrap_or(Path::new(".")).join(path);
        let map = if open_fastq {
            let fd = File::open(&path).map_err(|e| bad(format!("{}: {e}", path.display())))?;
            if fd.metadata()?.len() > 0 {
                Some(unsafe { Mmap::map(&fd)? })
            } else {
                None
            }
        } else {
            None
        };
        let mut mapping = symbol_map(alphabet)?;
        if reverse {
            for m in &mut mapping {
                *m = m.reverse_bits() >> 4;
            }
        }
        streams.push(Stream {
            source,
            reverse,
            path,
            alphabet: mapping,
            map,
        });
    }
    if !streams.iter().any(|s| s.source == 0) {
        return Err(bad("R1 is required"));
    }
    Ok(streams)
}

struct Sample {
    name: String,
    parts: [Vec<u8>; 6],
}

/// Fixed-length literal 5' panels can resolve canonical observations in one lookup.
struct ExactPrefix<'a> {
    width: usize,
    entries: PrefixEntries<'a>,
}
enum PrefixEntries<'a> {
    Packed(Vec<u32>),
    Sparse(HashMap<&'a [u8], (usize, bool)>),
}
impl<'a> ExactPrefix<'a> {
    fn build(table: &'a [Sample]) -> Option<Self> {
        let width = table.first()?.parts[0].len();
        if width == 0
            || !table.iter().all(|s| {
                s.parts[0].len() == width
                    && s.parts[0].iter().all(|m| m.is_power_of_two())
                    && s.parts[1..].iter().all(Vec::is_empty)
            })
        {
            return None;
        }
        let mut entries = HashMap::<&[u8], (usize, bool)>::new();
        for (i, s) in table.iter().enumerate() {
            let e = entries.entry(&s.parts[0]).or_insert((i, false));
            e.1 |= table[e.0].name != s.name;
        }
        let entries = if width <= 8 && table.len() <= (u32::MAX >> 1) as usize {
            // At most 256 KiB. Zero marks a miss, bit zero marks a tied label.
            let mut slots = vec![0; 1 << (2 * width)];
            for (seq, (i, tied)) in entries {
                let key = substitutions::pack(seq).expect("validated canonical reference");
                slots[key as usize] = ((i as u32 + 1) << 1) | u32::from(tied);
            }
            PrefixEntries::Packed(slots)
        } else {
            PrefixEntries::Sparse(entries)
        };
        Some(Self { width, entries })
    }

    /// Outer None denotes an incomplete or noncanonical observation.
    fn lookup(&self, read: &[u8]) -> Option<Option<(usize, bool)>> {
        let seq = read.get(..self.width)?;
        match &self.entries {
            PrefixEntries::Packed(slots) => {
                let value = slots[substitutions::pack(seq)? as usize];
                Some((value != 0).then(|| (((value >> 1) - 1) as usize, value & 1 != 0)))
            }
            PrefixEntries::Sparse(entries) => seq
                .iter()
                .all(|m| m.is_power_of_two())
                .then(|| entries.get(seq).copied()),
        }
    }
}
fn samples(file: &Path, streams: &[Stream]) -> io::Result<Vec<Sample>> {
    let mut result = Vec::new();
    for line in fs::read_to_string(file)?
        .lines()
        .filter(|s| !s.trim().is_empty() && !s.starts_with('#'))
    {
        let f: Vec<_> = line.split('\t').collect();
        if f.len() != 7
            || f[0].is_empty()
            || !f[0]
                .bytes()
                .all(|c| c.is_ascii_alphanumeric() || b"_-".contains(&c))
            || [
                "unclassified",
                "ambiguous",
                "conflict",
                "lowquality",
                "lowcomplexity",
            ]
            .iter()
            .any(|s| s.eq_ignore_ascii_case(f[0]))
        {
            return Err(bad(format!("invalid sample row {line}")));
        }
        if result
            .iter()
            .any(|s: &Sample| s.name.eq_ignore_ascii_case(f[0]) && s.name != f[0])
        {
            return Err(bad("sample names collide on case-insensitive filesystems"));
        }
        let mut parts: [Vec<u8>; 6] = Default::default();
        for (i, p) in f[1..].iter().enumerate() {
            if *p == "." {
                continue;
            }
            if p.is_empty() || !streams.iter().any(|s| s.source == [0, 0, 1, 1, 2, 3][i]) {
                return Err(bad("empty segment or required stream absent"));
            }
            parts[i] = p.bytes().map(mask).collect();
            if parts[i].contains(&0) {
                return Err(bad("invalid IUPAC reference"));
            }
        }
        if !parts.iter().flatten().any(|m| *m != 15) {
            return Err(bad("sample requires informative bases"));
        }
        result.push(Sample {
            name: f[0].to_owned(),
            parts,
        });
    }
    if result.is_empty() {
        return Err(bad("empty sample table"));
    }
    Ok(result)
}

#[derive(Default)]
struct Read {
    name: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
}
fn line(r: &mut dyn BufRead, b: &mut Vec<u8>) -> io::Result<bool> {
    b.clear();
    if r.read_until(b'\n', b)? == 0 {
        return Ok(false);
    }
    if b.last() == Some(&b'\n') {
        b.pop();
    }
    if b.last() == Some(&b'\r') {
        b.pop();
    }
    Ok(true)
}
fn record(r: &mut dyn BufRead, out: &mut Read, plus: &mut Vec<u8>) -> io::Result<bool> {
    if !line(r, &mut out.name)? {
        return Ok(false);
    }
    if !line(r, &mut out.seq)?
        || !line(r, plus)?
        || !line(r, &mut out.qual)?
        || !out.name.starts_with(b"@")
        || !plus.starts_with(b"+")
        || out.seq.len() != out.qual.len()
        || !out.qual.iter().all(|b| (33..=126).contains(b))
    {
        return Err(bad("invalid or truncated Phred+33 FASTQ"));
    }
    Ok(true)
}
fn id(name: &[u8]) -> &[u8] {
    let word = name
        .split(|b| b.is_ascii_whitespace())
        .next()
        .unwrap_or_default();
    word.strip_suffix(b"/1")
        .or_else(|| word.strip_suffix(b"/2"))
        .unwrap_or(word)
}
fn observe(acc: &mut Read, raw: &Read, map: &[u8; 256], first: bool) -> io::Result<bool> {
    if first {
        acc.name.clone_from(&raw.name);
        acc.seq.clear();
        acc.qual.clone_from(&raw.qual);
    } else if raw.seq.len() != acc.seq.len() {
        return Err(bad(
            "round lengths differ; aligned cycle coordinates required",
        ));
    }
    let mut conflict = false;
    for (i, &b) in raw.seq.iter().enumerate() {
        let value = map[b.to_ascii_uppercase() as usize];
        if value == 0 {
            return Err(bad(format!("unmapped FASTQ symbol {}", char::from(b))));
        }
        if first {
            acc.seq.push(value);
        } else {
            acc.seq[i] &= value;
            acc.qual[i] = acc.qual[i].min(raw.qual[i]);
        }
        conflict |= acc.seq[i] == 0;
        if acc.seq[i] == 0 {
            acc.qual[i] = b'!';
        }
    }
    Ok(conflict)
}

fn score(s: &Sample, reads: &[Read; 4], limit: usize) -> Option<usize> {
    if (0..2).any(|i| s.parts[2 * i].len() + s.parts[2 * i + 1].len() > reads[i].seq.len()) {
        return None;
    }
    let mut errors = 0;
    let mut evidence = false;
    for (i, p) in s.parts.iter().enumerate().filter(|(_, p)| !p.is_empty()) {
        let seq = &reads[[0, 0, 1, 1, 2, 3][i]].seq;
        if seq.len() < p.len() || (i >= 4 && seq.len() != p.len()) {
            return None;
        }
        let start = if i == 1 || i == 3 {
            seq.len() - p.len()
        } else {
            0
        };
        for (&reference, &obs) in p.iter().zip(&seq[start..]) {
            if reference == 15 {
                continue;
            }
            if obs == 15 {
                return None;
            }
            evidence |= reference & obs != 0;
            errors += usize::from(reference & obs == 0);
            if errors > limit {
                return None;
            }
        }
    }
    evidence.then_some(errors)
}

fn entropy(seq: &[u8]) -> f64 {
    entropy_of(seq.iter().copied(), seq.len())
}

fn read_id_fingerprint(bytes: &[u8]) -> u128 {
    const OFFSET: u128 = 0x6c62_272e_07bb_0142_62b8_2175_6295_c58d;
    const PRIME: u128 = 0x0000_0000_0100_0000_0000_0000_0000_013b;
    let mut hash = OFFSET;
    for &b in bytes {
        hash ^= u128::from(b);
        hash = hash.wrapping_mul(PRIME);
    }
    hash
}

// Called only after the normal scorer has validated the segment lengths and
// observed symbols. Positions do not run across two physically separate ends.
fn within_substitution_window(sample: &Sample, reads: &[Read; 4], width: usize) -> bool {
    let mut first = None;
    for (part, reference) in sample.parts.iter().enumerate().filter(|(_, r)| !r.is_empty()) {
        let seq = &reads[[0,0,1,1,2,3][part]].seq;
        let start = if part == 1 || part == 3 { seq.len()-reference.len() } else { 0 };
        for (pos, (&r,&observed)) in reference.iter().zip(&seq[start..]).enumerate() {
            if r & observed == 0 {
                let (first_part,first_pos) = *first.get_or_insert((part,pos));
                if part != first_part || pos-first_pos >= width { return false; }
            }
        }
    }
    true
}

// Compare IUPAC sets directly. Scores are capped outside the edit band.
fn edit(p: &[u8], q: &[u8], k: usize) -> Option<usize> {
    if p.len().abs_diff(q.len()) > k {
        return None;
    }
    let cap = k + 1;
    let mut prev: Vec<_> = (0..=q.len()).map(|j| j.min(cap)).collect();
    let mut next = vec![cap; q.len() + 1];
    for (ix, &reference) in p.iter().enumerate() {
        let i = ix + 1;
        let lo = i.saturating_sub(k).max(1);
        let hi = (i + k).min(q.len());
        next[0] = i.min(cap);
        if lo > 1 {
            next[lo - 1] = cap;
        }
        for j in lo..=hi {
            let obs = q[j - 1];
            let cost = usize::from(reference != 15 && (obs == 15 || obs & reference == 0));
            next[j] = (prev[j - 1] + cost)
                .min(prev[j] + 1)
                .min(next[j - 1] + 1)
                .min(cap);
        }
        if hi < q.len() {
            next[hi + 1] = cap;
        }
        std::mem::swap(&mut prev, &mut next);
    }
    (prev[q.len()] <= k).then_some(prev[q.len()])
}

fn alignment(
    s: &Sample,
    reads: &[Read; 4],
    k: usize,
    indels: bool,
    fixed_trim: Option<[usize; 4]>,
) -> Option<(usize, [usize; 4], bool)> {
    if !indels || (k == 0 && fixed_trim.is_none()) {
        return score(s, reads, k).map(|d| (d, std::array::from_fn(|i| s.parts[i].len()), false));
    }
    let mut trim = [0; 4];
    let mut total = 0;
    let mut tied = false;
    for (i, p) in s.parts.iter().enumerate().filter(|(_, p)| !p.is_empty()) {
        let seq = &reads[[0, 0, 1, 1, 2, 3][i]].seq;
        let budget = k - total;
        let mut best = budget + 1;
        let mut used = 0;
        let mut tie = false;
        let lengths = if i >= 4 {
            seq.len()..=seq.len()
        } else if let Some(ends) = fixed_trim {
            ends[i]..=ends[i]
        } else {
            p.len().saturating_sub(budget).max(1)..=(p.len() + budget).min(seq.len())
        };
        for n in lengths {
            let q = if i == 1 || i == 3 {
                &seq[seq.len() - n..]
            } else {
                &seq[..n]
            };
            let Some(d) = edit(p, q, budget.min(best)) else {
                continue;
            };
            let info = p.iter().filter(|b| **b != 15).count();
            if info > 0 && d >= info {
                continue;
            }
            if d < best {
                best = d;
                used = n;
                tie = false;
            } else if d == best {
                tie = true;
            }
        }
        if best > budget {
            return None;
        }
        total += best;
        tied |= tie;
        if i < 4 {
            trim[i] = used;
        }
    }
    if (0..2).any(|i| trim[2 * i] + trim[2 * i + 1] > reads[i].seq.len()) {
        return None;
    }
    Some((total, trim, tied))
}

/// Scan from the sequenced end toward the insert. Uniform quality does not
/// specify a boundary. An independently established protocol contrast is required.
fn quality_boundary(qual: &[u8], reverse: bool, width: usize, budget: usize, gap: u8) -> Option<usize> {
    const FLANK: usize = 4;
    let last = qual.len().checked_sub(FLANK)?.min(width.saturating_add(budget));
    let at = |i: usize| if reverse { qual[qual.len() - 1 - i] } else { qual[i] };
    let first = width.saturating_sub(budget).max(1);
    let mut boundary = None;
    for n in first..=last {
        let barcode_max = (0..n).map(at).max()?;
        let payload_min = (n..n+FLANK).map(at).min()?;
        if payload_min.saturating_sub(barcode_max) >= gap {
            if boundary.is_some() { return None; }
            boundary = Some(n);
        }
    }
    boundary
}

#[cfg(test)]
mod quality_boundary_tests {
    use super::quality_boundary;
    #[test]
    fn burst_window_is_local_to_one_sequenced_segment() {
        let mut s = super::Sample { name: "A".to_string(), parts: Default::default() };
        s.parts[0]=vec![1;5]; s.parts[2]=vec![2;3];
        let mut reads: [super::Read;4]=Default::default();
        reads[0].seq=vec![1,2,1,2,1]; reads[1].seq=vec![2;3];
        assert!(super::within_substitution_window(&s,&reads,3));
        assert!(!super::within_substitution_window(&s,&reads,2));
        reads[1].seq[0]=1;
        assert!(!super::within_substitution_window(&s,&reads,10));
    }
    #[test]
    fn read_id_fingerprint_distinguishes_distinct_ids() {
        assert_eq!(
            super::read_id_fingerprint(b"@READ_1"),
            super::read_id_fingerprint(b"@READ_1")
        );
        assert_ne!(
            super::read_id_fingerprint(b"@READ_1"),
            super::read_id_fingerprint(b"@READ_2")
        );
    }
    #[test]
    fn uses_the_observed_transition_on_either_end() {
        assert_eq!(quality_boundary(b"555555IIIIII", false, 8, 2, 10), Some(6));
        assert_eq!(quality_boundary(b"IIIIII555555", true, 8, 2, 10), Some(6));
        assert_eq!(quality_boundary(b"5555555555IIIIII", false, 8, 2, 10), Some(10));
        assert_eq!(quality_boundary(b"IIIIIIIIIIII", false, 8, 2, 10), None);
        assert_eq!(quality_boundary(b"555555II", false, 8, 2, 10), None);
        assert_eq!(quality_boundary(b"!!!!!!5555IIIIII", false, 8, 2, 10), None);
    }
}
pub fn base_entropy(seq: &[u8]) -> f64 {
    entropy_of(seq.iter().map(|b| mask(*b)), seq.len())
}
fn entropy_of(values: impl Iterator<Item = u8>, len: usize) -> f64 {
    if len < 2 {
        return 0.;
    }
    let mut counts = [0usize; 256];
    let mut n = 0;
    let mut prev = 0;
    for curr in values {
        if (1..15).contains(&prev) && (1..15).contains(&curr) {
            counts[(prev * 16 + curr) as usize] += 1;
            n += 1;
        }
        prev = curr;
    }
    if n == 0 {
        return 0.;
    }
    counts
        .iter()
        .filter(|x| **x > 0)
        .map(|x| {
            let p = *x as f64 / n as f64;
            -p * p.log2()
        })
        .sum::<f64>()
        * n as f64
        / (len - 1) as f64
}

fn flush_chunk(stage: &Path, label: &str, mate: usize, buffer: &mut Vec<u8>) -> io::Result<()> {
    if !buffer.is_empty() {
        let tag = if mate == 2 { "merged" } else { SOURCES[mate] };
        let path = stage.join(format!("{}_{}.fastq", label, tag));
        File::options()
            .create(true)
            .append(true)
            .open(path)?
            .write_all(buffer)?;
        buffer.clear();
    }
    Ok(())
}

/// Each entry owns one destination. Join all writes before reusing a buffer
/// or publishing the staging directory, preserving per-file record order.
fn flush_outputs(
    stage: &Path,
    buffers: &mut HashMap<(&str, usize), Vec<u8>>,
    buffered: usize,
) -> io::Result<()> {
    if buffers.len() < 4 || buffered < 256 * 1024 {
        for ((label, mate), mut buf) in buffers.drain() {
            flush_chunk(stage, label, mate, &mut buf)?;
        }
        return Ok(());
    }
    let mut pending: Vec<_> = buffers.drain().filter(|(_, b)| !b.is_empty()).collect();
    if pending.is_empty() {
        return Ok(());
    }
    let batch = pending.len().div_ceil(4);
    std::thread::scope(|scope| {
        let mut writers = Vec::new();
        for group in pending.chunks_mut(batch) {
            writers.push(scope.spawn(move || -> io::Result<()> {
                for ((label, mate), buf) in group {
                    flush_chunk(stage, label, *mate, buf)?;
                }
                Ok(())
            }));
        }
        for writer in writers {
            writer
                .join()
                .map_err(|_| io::Error::other("layout writer panicked"))??;
        }
        Ok(())
    })
}

pub fn run() -> io::Result<()> {
    let a = Args::parse_from(std::env::args_os().skip(1));
    if a.indels && a.errors > 32 {
        return Err(bad("layout indel budget must be <= 32"));
    }
    if !a.min_complexity.is_finite()
        || !(0.0..=8.0).contains(&a.min_complexity)
        || a.min_mean_q > 93
        || a.trim_q > 93
    {
        return Err(bad("invalid QC threshold"));
    }
    let streams = inputs(&a.inputs, true)?;
    let mut table = a
        .samples
        .as_ref()
        .map(|file| samples(file, &streams))
        .transpose()?
        .unwrap_or_default();
    let canonical_count = table.len();
    if a.canonical_only_correction && a.errors != 1 {
        return Err(bad("--canonical-only-correction requires --errors 1"));
    }
    if let Some((path, cohort)) = a.barcode_aliases.as_deref().zip(a.alias_cohort.as_deref()) {
        if a.errors > 1 || (a.errors == 1 && a.quality_odds.is_none() && a.barcode_background.is_none()) {
            return Err(bad(
                "--barcode-aliases supports exact lookup or --errors 1 with --quality-odds",
            ));
        }
        aliases::load(path, cohort, &mut table, &streams)?;
    }
    let r2_masks = a.r2_substitution_masks.as_deref()
        .map(|path| r2_masks::Index::build(&table, &fs::read_to_string(path)?, a.r2_mask_reject_unused))
        .transpose()?;
    let mut paired_odds = a.paired_index_odds
        .map(|minimum| paired_odds::Model::build(&table, minimum, a.paired_odds_profile.as_deref()))
        .transpose()?;
    let deletion = a.r1_barcode_deletion.as_deref()
        .map(|region| prefix_deletion::Index::build(&table, region))
        .transpose()?;
    let r1_profile = a.r1_error_profile.as_deref().map(|path| {
        let odds = a.quality_odds.unwrap();
        r1_profile::Panel::build(&table, &streams, &fs::read_to_string(path)?,
            a.r1_profile_cohort.as_deref().unwrap(), odds, a.r1_runner_odds.unwrap_or(odds))
    }).transpose()?;
    let mut paired_profile = if let [r1,r2] = a.paired_error_profiles.as_slice() {
        Some(paired_profile::Panel::build(&table, &streams,
            [&fs::read_to_string(r1)?, &fs::read_to_string(r2)?],
            a.paired_profile_cohort.as_deref().unwrap(), a.paired_background_ratio.unwrap())?)
    } else { None };
    let mut background = if let Some(path) = &a.barcode_background {
        if a.errors != 1 { return Err(bad("--barcode-background requires --errors 1")); }
        Some(background::Model::load(path, a.alias_cohort.as_deref().unwrap(), &table,
            a.min_posterior.unwrap_or(0.9), a.pooled_noise, a.pooled_bound)?)
    } else { None };
    let confirm = a.confirm_index.as_deref().map(|p| confirm::Index::load(p, &table, &streams, a.confirm_one_substitution)).transpose()?;
    let reviewer = a.r1_review.as_deref().map(|path| review::Reviewer::load(path,
        a.alias_cohort.as_deref().unwrap(), &table, canonical_count)).transpose()?;
    if reviewer.is_some() && a.negative_controls.is_none() && a.min_posterior.is_none() {
        return Err(bad("specify negative controls or an independently calibrated --min-posterior for review"));
    }
    let calibration = match (&mut background, &a.negative_controls, a.target_far) {
        (Some(model), Some(file), Some(far)) => Some(model.calibrate(file, far, confirm.as_ref(), reviewer.as_ref())?),
        _ => None,
    };
    let quality = a
        .quality_odds
        .filter(|_| r1_profile.is_none())
        .map(|odds| {
            quality::Model::new(
                &table,
                &streams,
                odds,
                a.neighbor_odds,
                &a.quality_model,
                a.quality_cohort.as_deref(),
            )
        })
        .transpose()?;
    let fixed_widths = if a.boundary_quality_gap.is_some() && deletion.is_none() {
        if !a.indels { return Err(bad("--boundary-quality-gap requires --indels or --r1-barcode-deletion")); }
        let first = table.first().ok_or_else(|| bad("--boundary-quality-gap requires a sample sheet"))?;
        let widths: [usize; 4] = std::array::from_fn(|i| first.parts[i].len());
        if widths == [0; 4] || a.errors == 0 || table.iter().any(|s|
            (0..4).any(|i| s.parts[i].len() != widths[i])) {
            return Err(bad("--boundary-quality-gap needs an inline fixed-width panel and a positive edit budget"));
        }
        Some(widths)
    } else { None };
    let iso_scorer = if let Some(spec) = &a.isolated_phred_rescue {
        if streams.len() != 1 || streams[0].source != 0 || a.errors > 1 {
            return Err(bad(
                "--isolated-phred-rescue requires a single R1 stream and --errors 0 or 1",
            ));
        }
        let params = isolated_phred::GateParams::parse(spec)?;
        let mut scorer =
            isolated_phred::Scorer::build(&table, params, a.directional_controls.as_deref())?;
        if a.auto_readthrough_adapter.is_some() || a.auto_satellite {
            scorer.self_train(
                &streams[0],
                &table,
                a.auto_readthrough_adapter.as_deref(),
                a.auto_satellite,
            )?;
        }
        Some(scorer)
    } else {
        None
    };
    let exact = if iso_scorer.is_none() && deletion.is_none() && fixed_widths.is_none() && r1_profile.is_none() { ExactPrefix::build(&table) } else { None };
    let fingerprint = a.r1_fingerprint.as_deref()
        .map(|path| fingerprint::Panel::load(path, &table)).transpose()?;
    let udi_rescue = a.udi_max_mismatch_q
        .map(|max_q| udi_rescue::Panel::build(&table, a.errors, max_q))
        .transpose()?;
    // Quality scoring only changes non-exact matches. Resolve ordinary literal
    // index pairs directly, and send misses to the existing candidate scorer.
    let dual = if (a.errors == 0 || quality.is_some()) && !a.indels && a.online_cache == 0 {
        dual_index::ExactPairs::build(&table)
    } else {
        None
    };
    let correction_rows = if a.canonical_only_correction { canonical_count } else { table.len() };
    let mut substitutions = exact.as_ref().and_then(|ix| {
        if a.errors == 1 && !a.indels && background.is_none() {
            substitutions::Index::build(ix.width, &table[..correction_rows])
        } else {
            None
        }
    });
    if a.local_radius {
        substitutions.as_mut().ok_or_else(|| bad(
            "--local-radius needs --errors 1 and an indexable fixed A/C/G/T R1-prefix panel (2–32 bases, up to 262144 one-edit entries)"
        ))?.retain_isolated(&table);
    }
    let approximate = a.errors != 0
        && !(a.local_radius && substitutions.as_ref().is_some_and(|ix| ix.is_empty()));
    if a.outdir.exists() {
        return Err(bad("output directory already exists"));
    }
    let mut partial = a.outdir.as_os_str().to_owned();
    partial.push(".partial");
    let stage = PathBuf::from(partial);
    fs::create_dir(&stage)?;
    let mut umi_audit = if a.r1_umi_length.is_some() {
        let mut out = io::BufWriter::new(File::create(stage.join("umi.tsv"))?);
        writeln!(out, "template\tread_id\tsample\tstatus\tumi\tqual\toutput_label\temitted")?;
        Some(out)
    } else { None };
    let mut ordinal = 0u64;
    let mut review_counts = [0u64; 4];
    let mut audit = if a.review_audit {
        let mut f = io::BufWriter::new(File::create(stage.join("review-audit.tsv"))?);
        writeln!(f,"read\tused_review_score\taccepted_sample")?;
        Some(f)
    } else { None };
    if let Some(summary) = calibration {
        fs::write(stage.join("far-calibration.tsv"), summary)?;
    }
    let mut readers: Vec<_> = streams
        .iter()
        .map(|s| {
            crate::utils::open_compressed(
                &s.path.to_string_lossy(),
                s.map.as_deref().unwrap_or(&[]),
            )
        })
        .collect();
    let mut raw = Read::default();
    let mut plus = Vec::new();
    let mut key = Vec::new();
    let mut reads: [Read; 4] = Default::default();
    let mut counts = BTreeMap::<&str, u64>::new();
    let mut buffers = HashMap::<(&str, usize), Vec<u8>>::new();
    let mut buffered = 0usize;
    // Let multiple samples accumulate into the parallel flush. Bound the
    // working set separately for a single dominant sample and for all files.
    let chunk_size = 4 * 1024 * 1024;
    let widths: [usize; 6] =
        std::array::from_fn(|i| table.iter().map(|s| s.parts[i].len()).max().unwrap_or(0));
    let mut decisions = HashMap::<Vec<u8>, (Option<usize>, [usize; 4], bool)>::new();
    let mut seen_ids = std::collections::HashSet::<u128>::new();
    let mut signature = Vec::new();
    let mut nearest = Vec::new();
    let (mut hits, mut misses) = (0u64, 0u64);
    let burst_event = a.substitution_window.is_some() && quality.is_none();
    loop {
        let mut seen = [false; 4];
        let mut ended = 0;
        let mut conflict = false;
        for (j, (r, s)) in readers.iter_mut().zip(&streams).enumerate() {
            if !record(r.as_mut(), &mut raw, &mut plus)? {
                ended += 1;
                continue;
            }
            if streams.len() == 1 {
                // An R1-only stream has no other round or mate to reconcile.
                if s.reverse {
                    raw.seq.reverse();
                    raw.qual.reverse();
                }
                for base in &mut raw.seq {
                    let mask = s.alphabet[base.to_ascii_uppercase() as usize];
                    if mask == 0 {
                        return Err(bad(format!("unmapped FASTQ symbol {}", char::from(*base))));
                    }
                    *base = mask;
                }
                std::mem::swap(&mut raw, &mut reads[0]);
                seen[0] = true;
                continue;
            }
            if j == 0 {
                key.clear();
                key.extend_from_slice(id(&raw.name));
            } else if key != id(&raw.name) {
                return Err(bad(format!(
                    "unsynchronized read ID at {}",
                    String::from_utf8_lossy(&raw.name)
                )));
            }
            if s.reverse {
                raw.seq.reverse();
                raw.qual.reverse();
            }
            conflict |= observe(&mut reads[s.source], &raw, &s.alphabet, !seen[s.source])?;
            seen[s.source] = true;
        }
        if ended == streams.len() {
            break;
        }
        if ended != 0 {
            return Err(bad("stream lengths differ"));
        }
        let read_id = if streams.len() == 1 {
            id(&reads[0].name)
        } else {
            &key
        };
        if !seen_ids.insert(read_id_fingerprint(read_id)) {
            return Err(bad(format!(
                "duplicate read ID at {}",
                String::from_utf8_lossy(read_id)
            )));
        }
        ordinal += 1;
        let mut best = if burst_event {
            usize::from(a.errors > 0)
        } else {
            a.errors
        };
        let mut chosen: Option<&Sample> = None;
        let mut boundaries = [0; 4];
        let mut tie = false;
        let fixed_trim = fixed_widths.zip(a.boundary_quality_gap).and_then(|(widths,gap)| {
            let mut trim = [0; 4];
            for (i,&w) in widths.iter().enumerate() {
                if w != 0 {
                    trim[i] = quality_boundary(&reads[i/2].qual, i%2 == 1, w, a.errors, gap)?;
                }
            }
            Some(trim)
        });
        let literal = exact.as_ref().and_then(|ix| ix.lookup(&reads[0].seq))
            .or_else(|| dual.as_ref()?.lookup(&reads[2].seq, &reads[3].seq));
        if let Some(model) = &deletion {
            if !conflict {
                if let Some((row, width, ambiguous)) = model.call(&reads[0], a.boundary_quality_gap) {
                    chosen = Some(&table[row]);
                    tie = ambiguous;
                    boundaries[0] = width;
                }
            }
        } else if let Some(model) = &mut paired_odds {
            if !conflict {
                if let Some(row) = model.call(&reads[0], &reads[1]) {
                    chosen = Some(&table[row]);
                    boundaries = [table[row].parts[0].len(), 0, table[row].parts[2].len(), 0];
                }
            }
        } else if let Some(model) = &mut paired_profile {
            if !conflict {
                if let Some((row, ambiguous)) = model.classify(&reads) {
                    chosen = Some(&table[row]);
                    tie = ambiguous;
                    boundaries = [8, 0, 8, 0];
                }
            }
        } else if let Some(model) = &r2_masks {
            if !conflict {
                if let Some((row, ambiguous)) = model.lookup(&reads[0].seq, &reads[1].seq) {
                    chosen = Some(&table[row]);
                    tie = ambiguous;
                    boundaries = [table[row].parts[0].len(), 0, table[row].parts[2].len(), 0];
                }
            }
        } else if let Some(model) = &r1_profile {
            if !conflict {
                chosen = model.classify(&reads[0].seq, &reads[0].qual).map(|i| &table[i]);
                if chosen.is_some() { boundaries[0] = 8; }
            }
        } else if let Some(model) = &background {
            if reviewer.is_some() { review_counts[0] += 1; }
            if !conflict {
                let accepted = if let Some(r) = &reviewer {
                    let (call, reviewed, promoted) = model.reviewed(&reads[0].seq, &reads[0].qual, r);
                    review_counts[1] += u64::from(reviewed);
                    review_counts[2] += u64::from(promoted);
                    review_counts[3] += u64::from(promoted && call.is_some());
                    if reviewed {
                        if let Some(f) = &mut audit {
                            writeln!(f,"{}\t{}\t{}", String::from_utf8_lossy(&reads[0].name),
                                promoted, call.map_or(".", |i| table[i].name.as_str()))?;
                        }
                    }
                    call
                } else { model.classify(&reads[0].seq, &reads[0].qual) };
                if let Some(i) = accepted
                    .filter(|&i| confirm.as_ref().is_none_or(|idx| idx.agrees(i, &reads))) {
                    chosen = Some(&table[i]);
                    boundaries[0] = table[i].parts[0].len();
                }
            }
        } else if let Some(panel) = &udi_rescue {
            if !conflict {
                chosen = panel.lookup(&reads[2], &reads[3]).filter(|&row| {
                    fingerprint.as_ref().is_none_or(|fp| {
                        match (table[row].parts[4] == reads[2].seq, table[row].parts[5] == reads[3].seq) {
                            (true,true) => true,
                            (false,false) if a.confirm_double_rescue => fp.matches(row, &reads[0]) == Some(2),
                            _ => !fp.excludes(row, &reads[0]),
                        }
                    })
                }).map(|row| &table[row]);
            }
        } else if let Some(scorer) = &iso_scorer {
            if !conflict {
                if let Some(i) = scorer.classify(&reads[0].seq, &reads[0].qual) {
                    chosen = Some(&table[i]);
                    boundaries[0] = scorer.width();
                }
            }
        } else if let Some(Some((i, ambiguous))) = literal.filter(|_| !conflict) {
            chosen = Some(&table[i]);
            tie = ambiguous;
            boundaries[0] = table[i].parts[0].len();
        } else if !conflict && (fixed_widths.is_none() || fixed_trim.is_some())
            && (literal.is_none() && !a.local_radius && a.barcode_aliases.is_none()
                || literal.is_some() && approximate)
        {
            let cacheable = a.online_cache > 0 && !table.is_empty();
            if cacheable {
                signature.clear();
                for (i, &w) in widths.iter().enumerate().filter(|(_, w)| **w > 0) {
                    let rd = &reads[[0, 0, 1, 1, 2, 3][i]];
                    let seq = &rd.seq;
                    let span = w.saturating_add(if a.indels { a.errors } else { 0 });
                    // Length also determines whether opposite-end windows overlap.
                    signature.extend_from_slice(&seq.len().to_le_bytes());
                    let n = seq.len().min(span);
                    let start = if i == 1 || i == 3 { seq.len() - n } else { 0 };
                    signature.extend_from_slice(&seq[start..start + n]);
                    if quality.is_some() {
                        signature.extend_from_slice(&rd.qual[start..start + n]);
                    }
                }
            }
            if let Some(&(index, trim, ambiguous)) =
                cacheable.then(|| decisions.get(&signature)).flatten()
            {
                hits += 1;
                chosen = index.map(|i| &table[i]);
                boundaries = trim;
                tie = ambiguous;
            } else {
                let mut index = None;
                nearest.clear();
                let shortlist = substitutions
                    .as_ref()
                    .and_then(|ix| ix.lookup(&reads[0].seq));
                for row in 0..shortlist.map_or(correction_rows, |rows| rows.len()) {
                    let i = shortlist.map_or(row, |rows| rows[row].1);
                    let s = &table[i];
                    let limit = if burst_event && best > 0 { a.errors } else { best };
                    let candidate = if shortlist.is_some() {
                        Some((1, [s.parts[0].len(), 0, 0, 0], false))
                    } else {
                        alignment(s, &reads, limit, a.indels, fixed_trim)
                    };
                    let candidate = candidate.filter(|&(d, _, _)| d < 2 ||
                        a.substitution_window.is_none_or(|w| within_substitution_window(s, &reads, w.get())));
                    if let Some((d, trim, uncertain)) = candidate {
                        let rank = if burst_event { usize::from(d > 0) } else { d };
                        if chosen.is_none() || rank < best {
                            nearest.clear();
                            chosen = Some(s);
                            index = Some(i);
                            best = rank;
                            boundaries = trim;
                            tie = uncertain;
                        } else if let Some(old) = chosen {
                            tie |= uncertain || old.name != s.name || boundaries != trim;
                        }
                        if quality.is_some() && d > 0 {
                            nearest.push((i, trim, uncertain));
                        }
                    }
                }
                if best > 0 && index.is_some() {
                    if let Some(model) = &quality {
                        if let Some(result) =
                            model.classify(&table, &reads, &nearest, best, a.indels)
                        {
                            index = result.index;
                            chosen = index.map(|i| &table[i]);
                            tie = result.tie;
                            boundaries = chosen
                                .map_or([0; 4], |s| std::array::from_fn(|i| s.parts[i].len()));
                        }
                    }
                }
                if cacheable {
                    misses += 1;
                    if decisions.len() >= a.online_cache {
                        decisions.clear();
                    }
                    decisions.insert(signature.clone(), (index, boundaries, tie));
                }
            }
        }
        let mut label = if conflict {
            "conflict"
        } else if tie {
            "ambiguous"
        } else if table.is_empty() {
            "reads"
        } else {
            chosen.map_or("unclassified", |s| &s.name)
        };
        let mut ranges = [(0, 0); 2];
        let assigned = chosen.filter(|_| !conflict && !tie);
        // Only a unique assignment establishes where the R1 payload starts.
        let umi = assigned.and(a.r1_umi_length).map(|len| {
            let start = boundaries[0];
            let available = reads[0].seq.len() - boundaries[1] - start;
            (start, (len.get() <= available).then(|| start + len.get()))
        });
        let short_umi = matches!(umi, Some((_, None)));
        let mut poor = short_umi;
        let mut simple = false;
        for i in 0..2 {
            if seen[i] {
                let rd = &reads[i];
                let (mut l, mut r) = (0, rd.seq.len());
                if chosen.is_some() && !tie {
                    l = boundaries[2 * i];
                    r -= boundaries[2 * i + 1];
                }
                if short_umi {
                    ranges[i] = (0, rd.seq.len());
                    continue;
                }
                if i == 0 {
                    if let Some((_, Some(end))) = umi { l = end; }
                }
                while l < r && rd.qual[l] - 33 < a.trim_q {
                    l += 1;
                }
                while r > l && rd.qual[r - 1] - 33 < a.trim_q {
                    r -= 1;
                }
                if a.poly_trim > 0 && r > l {
                    let bridge = a.poly_bridge.unwrap_or(crate::utils::PolyBridge::Conservative);
                    let ascii: Vec<u8> = rd.seq[l..r]
                        .iter()
                        .map(|&m| b"NACMGRSVTWYHKDBN"[(m & 15) as usize])
                        .collect();
                    let mut pl = 0usize;
                    let mut pr = ascii.len();
                    if a.poly_end != crate::utils::PolyEnd::FivePrime {
                        pr -= crate::utils::terminal_poly_slice(&ascii[pl..pr], true, a.poly_trim, bridge);
                    }
                    if a.poly_end != crate::utils::PolyEnd::ThreePrime {
                        pl += crate::utils::terminal_poly_slice(&ascii[pl..pr], false, a.poly_trim, bridge);
                    }
                    l += pl;
                    r = l + (pr - pl);
                }
                poor |= r - l < a.min_length
                    || (a.min_mean_q > 0
                        && rd.qual[l..r]
                            .iter()
                            .map(|q| u64::from(*q - 33))
                            .sum::<u64>()
                            < (r - l) as u64 * u64::from(a.min_mean_q));
                simple |= a.min_complexity > 0.0 && entropy(&rd.seq[l..r]) < a.min_complexity;
                ranges[i] = if a.keep_inline_barcodes {
                    (0, rd.seq.len())
                } else {
                    (l, r)
                };
            }
        }
        if !conflict {
            if poor {
                label = "lowquality"
            } else if simple {
                label = "lowcomplexity"
            }
        }
        *counts.entry(label).or_default() += 1;
        let emitted = !(a.discard_failed && (poor || simple) && !conflict);
        if let (Some(out), Some(sample), Some((start, end))) = (&mut umi_audit, assigned, umi) {
            write!(out, "{ordinal}\t")?;
            out.write_all(id(&reads[0].name))?;
            write!(out, "\t{}\t", sample.name)?;
            if let Some(end) = end {
                out.write_all(b"ok\t")?;
                for &m in &reads[0].seq[start..end] { out.write_all(&[SYMBOLS[m as usize]])?; }
                out.write_all(b"\t")?;
                out.write_all(&reads[0].qual[start..end])?;
            } else {
                out.write_all(b"short\t\t")?;
            }
            writeln!(out, "\t{label}\t{emitted}")?;
        }
        if !emitted {
            continue;
        }
        let mut did_merge = false;
        if a.merge_pe && seen[0] && seen[1] && !a.keep_inline_barcodes && !poor && !simple && !conflict {
            let (l1, r1) = ranges[0];
            let (l2, r2) = ranges[1];
            let s1: Vec<u8> = reads[0].seq[l1..r1]
                .iter()
                .map(|&m| b"NACMGRSVTWYHKDBN"[(m & 15) as usize])
                .collect();
            let s2: Vec<u8> = reads[1].seq[l2..r2]
                .iter()
                .map(|&m| b"NACMGRSVTWYHKDBN"[(m & 15) as usize])
                .collect();
            let q1 = &reads[0].qual[l1..r1];
            let q2 = &reads[1].qual[l2..r2];
            let mut rc_buf = Vec::with_capacity(s2.len());
            let mut offsets = Vec::new();
            crate::simd::reverse_complement_into(&s2, &mut rc_buf);
            if let Some(offset) = crate::merge_offset(
                &s1,
                &rc_buf,
                6,
                1,
                a.merge_error_percent,
                a.merge_conservative,
                &mut offsets,
            ) {
                let mut qual_rev = Vec::with_capacity(q2.len());
                crate::simd::reverse_into(q2, &mut qual_rev);
                let start = offset.max(0) as usize;
                let skip = (-offset).max(0) as usize;
                let end = s1.len().min((offset + rc_buf.len() as isize) as usize);
                if start <= end && skip <= rc_buf.len() {
                    let (mseq, mqual) = crate::utils::merge_pe_by_qual(
                        &s1[..end],
                        &rc_buf[skip..],
                        &q1[..end],
                        &qual_rev[skip..],
                        start,
                    );
                    let w = buffers.entry((label, 2)).or_default();
                    let before = w.len();
                    w.extend_from_slice(&reads[0].name);
                    w.extend_from_slice(b" merged\n");
                    w.extend_from_slice(&mseq);
                    w.extend_from_slice(b"\n+\n");
                    w.extend_from_slice(&mqual);
                    w.push(b'\n');
                    buffered += w.len() - before;
                    if w.len() >= chunk_size {
                        buffered -= w.len();
                        flush_chunk(&stage, label, 2, w)?;
                        *w = Vec::new();
                    }
                    did_merge = true;
                }
            }
        }
        if !did_merge {
            for i in 0..2 {
                if seen[i] {
                    let w = buffers.entry((label, i)).or_default();
                    let before = w.len();
                    let (l, r) = ranges[i];
                    let rd = &reads[i];
                    w.extend_from_slice(&rd.name);
                    w.push(b'\n');
                    w.extend(
                        rd.seq[l..r].iter().map(|&m| b"NACMGRSVTWYHKDBN"[(m & 15) as usize]),
                    );
                    w.extend_from_slice(b"\n+\n");
                    w.extend_from_slice(&rd.qual[l..r]);
                    w.push(b'\n');
                    buffered += w.len() - before;
                    if w.len() >= chunk_size {
                        buffered -= w.len();
                        flush_chunk(&stage, label, i, w)?;
                        *w = Vec::new();
                    }
                }
            }
        }
        if buffered >= 16 * 1024 * 1024 {
            flush_outputs(&stage, &mut buffers, buffered)?;
            buffered = 0;
        }
    }
    flush_outputs(&stage, &mut buffers, buffered)?;
    if let Some(mut out) = umi_audit { out.flush()?; }
    if reviewer.is_some() {
        let [n, reviewed, promoted, accepted] = review_counts;
        fs::write(stage.join("review-summary.tsv"), format!("templates\treviewed\tused_review_score\taccepted_with_review_score\n{n}\t{reviewed}\t{promoted}\t{accepted}\n"))?;
    }
    if let Some(mut f) = audit { f.flush()?; }
    let mut summary = io::BufWriter::new(File::create(stage.join("counts.tsv"))?);
    writeln!(summary, "sample_or_status\ttemplates")?;
    for (name, count) in counts {
        writeln!(summary, "{name}\t{count}")?;
    }
    summary.flush()?;
    drop(summary);
    if a.online_cache > 0 {
        fs::write(
            stage.join("online.tsv"),
            format!(
                "hits\tmisses\tentry_limit\n{hits}\t{misses}\t{}\n",
                a.online_cache
            ),
        )?;
    }
    fs::rename(stage, &a.outdir)
}
