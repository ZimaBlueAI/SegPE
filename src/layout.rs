//! Demultiplex structured short/long reads and synchronized reduced-alphabet observations.
use clap::Parser;
use memmap2::Mmap;
use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{self, BufRead, Write};
use std::path::{Path, PathBuf};
mod inspect;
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
    /// Total substitutions allowed across required segments.
    #[arg(long, default_value_t = 0)]
    errors: usize,
    /// Count insertions and deletions as edits; tied trim boundaries are ambiguous.
    #[arg(long)]
    indels: bool,
    /// Trim terminal payload bases with Phred below this value.
    #[arg(long, default_value_t = 0)]
    trim_q: u8,
    /// Minimum mean payload Phred score (Phred+33 FASTQ).
    #[arg(long, default_value_t = 0)]
    min_mean_q: u8,
    /// Minimum empirical dinucleotide entropy in bits. Zero disables the filter.
    #[arg(long, default_value_t = 0.0)]
    min_complexity: f64,
    #[arg(long, default_value_t = 1)]
    min_length: usize,
    /// Omit failed QC records from FASTQ; counts are retained in counts.tsv.
    #[arg(long)]
    discard_failed: bool,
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
    entries: HashMap<&'a [u8], (usize, bool)>,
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
        Some(Self { width, entries })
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
) -> Option<(usize, [usize; 4], bool)> {
    if !indels || k == 0 {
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
        let path = stage.join(format!("{}_{}.fastq", label, SOURCES[mate]));
        File::options()
            .create(true)
            .append(true)
            .open(path)?
            .write_all(buffer)?;
        buffer.clear();
    }
    Ok(())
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
    let table = a
        .samples
        .as_ref()
        .map(|file| samples(file, &streams))
        .transpose()?
        .unwrap_or_default();
    if a.outdir.exists() {
        return Err(bad("output directory already exists"));
    }
    let mut partial = a.outdir.as_os_str().to_owned();
    partial.push(".partial");
    let stage = PathBuf::from(partial);
    fs::create_dir(&stage)?;
    let mut readers: Vec<_> = streams
        .iter()
        .map(|s| {
            crate::utils::open_compressed(
                &s.path.to_string_lossy(),
                s.map.as_deref().unwrap_or(&[]),
            )
        })
        .collect();
    let exact = ExactPrefix::build(&table);
    let mut raw = Read::default();
    let mut plus = Vec::new();
    let mut key = Vec::new();
    let mut reads: [Read; 4] = Default::default();
    let mut counts = BTreeMap::<String, u64>::new();
    let mut buffers = HashMap::<(&str, usize), Vec<u8>>::new();
    let mut buffered = 0usize;
    let widths: [usize; 6] =
        std::array::from_fn(|i| table.iter().map(|s| s.parts[i].len()).max().unwrap_or(0));
    let mut decisions = HashMap::<Vec<u8>, (Option<usize>, [usize; 4], bool)>::new();
    let mut signature = Vec::new();
    let (mut hits, mut misses) = (0u64, 0u64);
    loop {
        let mut seen = [false; 4];
        let mut ended = 0;
        let mut conflict = false;
        for (j, (r, s)) in readers.iter_mut().zip(&streams).enumerate() {
            if !record(r.as_mut(), &mut raw, &mut plus)? {
                ended += 1;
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
        let mut best = a.errors;
        let mut chosen: Option<&Sample> = None;
        let mut boundaries = [0; 4];
        let mut tie = false;
        let literal = exact.as_ref().and_then(|ix| {
            let seq = reads[0].seq.get(..ix.width)?;
            seq.iter()
                .all(|m| m.is_power_of_two())
                .then(|| ix.entries.get(seq).copied())
        });
        if let Some(Some((i, ambiguous))) = literal.filter(|_| !conflict) {
            chosen = Some(&table[i]);
            tie = ambiguous;
            boundaries[0] = table[i].parts[0].len();
        } else if !conflict && (literal.is_none() || a.errors != 0) {
            let cacheable = a.online_cache > 0 && !table.is_empty();
            if cacheable {
                signature.clear();
                for (i, &w) in widths.iter().enumerate().filter(|(_, w)| **w > 0) {
                    let seq = &reads[[0, 0, 1, 1, 2, 3][i]].seq;
                    let span = w.saturating_add(if a.indels { a.errors } else { 0 });
                    // Length also determines whether opposite-end windows overlap.
                    signature.extend_from_slice(&seq.len().to_le_bytes());
                    let n = seq.len().min(span);
                    let slice = if i == 1 || i == 3 {
                        &seq[seq.len() - n..]
                    } else {
                        &seq[..n]
                    };
                    signature.extend_from_slice(slice);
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
                for (i, s) in table.iter().enumerate() {
                    if let Some((d, trim, uncertain)) = alignment(s, &reads, best, a.indels) {
                        if chosen.is_none() || d < best {
                            chosen = Some(s);
                            index = Some(i);
                            best = d;
                            boundaries = trim;
                            tie = uncertain;
                        } else if let Some(old) = chosen {
                            tie |= uncertain || old.name != s.name || boundaries != trim;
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
        let mut poor = false;
        let mut simple = false;
        for i in 0..2 {
            if seen[i] {
                let rd = &reads[i];
                let (mut l, mut r) = (0, rd.seq.len());
                if chosen.is_some() && !tie {
                    l = boundaries[2 * i];
                    r -= boundaries[2 * i + 1];
                }
                while l < r && rd.qual[l] - 33 < a.trim_q {
                    l += 1;
                }
                while r > l && rd.qual[r - 1] - 33 < a.trim_q {
                    r -= 1;
                }
                poor |= r - l < a.min_length
                    || (a.min_mean_q > 0
                        && rd.qual[l..r]
                            .iter()
                            .map(|q| u64::from(*q - 33))
                            .sum::<u64>()
                            < (r - l) as u64 * u64::from(a.min_mean_q));
                simple |= a.min_complexity > 0.0 && entropy(&rd.seq[l..r]) < a.min_complexity;
                ranges[i] = (l, r);
            }
        }
        if !conflict {
            if poor {
                label = "lowquality"
            } else if simple {
                label = "lowcomplexity"
            }
        }
        *counts.entry(label.to_owned()).or_default() += 1;
        if a.discard_failed && (poor || simple) && !conflict {
            continue;
        }
        for i in 0..2 {
            if seen[i] {
                let w = buffers.entry((label, i)).or_default();
                let before = w.len();
                let (l, r) = ranges[i];
                let rd = &reads[i];
                w.extend_from_slice(&rd.name);
                w.push(b'\n');
                w.extend(
                    rd.seq[l..r]
                        .iter()
                        .map(|&m| if m == 0 { b'N' } else { SYMBOLS[m as usize] }),
                );
                w.extend_from_slice(b"\n+\n");
                w.extend_from_slice(&rd.qual[l..r]);
                w.push(b'\n');
                buffered += w.len() - before;
                if w.len() >= 64 * 1024 {
                    buffered -= w.len();
                    flush_chunk(&stage, label, i, w)?;
                    *w = Vec::new();
                }
            }
        }
        if buffered >= 16 * 1024 * 1024 {
            for ((label, i), mut buf) in buffers.drain() {
                flush_chunk(&stage, label, i, &mut buf)?;
            }
            buffered = 0;
        }
    }
    for ((label, i), mut buf) in buffers {
        flush_chunk(&stage, label, i, &mut buf)?;
    }
    let mut summary = File::create(stage.join("counts.tsv"))?;
    writeln!(summary, "sample_or_status\ttemplates")?;
    for (name, count) in counts {
        writeln!(summary, "{name}\t{count}")?;
    }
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
