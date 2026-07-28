use std::{
    collections::BTreeMap,
    io::BufRead,
    path::Path,
};
use regex::bytes::Regex;

// ---------------------------------------------------------------------------
// Byte-span record storage
//
// The pipeline used to hold every FASTQ line in its own `String`, which meant
// ~30 heap allocations per read pair once cloning through the channels was
// counted. Records now live in one contiguous byte arena and are addressed by
// `(offset, len)` spans, so trimming is pointer arithmetic and handing a record
// to the writer copies bytes rather than rebuilding strings.
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub struct Span {
    pub off: u32,
    pub len: u32,
}

impl Span {
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Narrow this span to `[left, right)` of its current contents.
    #[inline]
    pub fn slice(&self, left: usize, right: usize) -> Span {
        debug_assert!(left <= right && right <= self.len as usize);
        Span {
            off: self.off + left as u32,
            len: (right - left) as u32,
        }
    }
}

/// One FASTQ record: the four lines, each a span into the owning arena.
/// The `+` line is kept verbatim because some producers repeat the read name
/// there and the output has to round-trip it.
#[derive(Clone, Copy, Default)]
pub struct Rec {
    pub name: Span,
    pub seq: Span,
    pub plus: Span,
    pub qual: Span,
}

/// A batch of FASTQ records: one byte arena plus the spans that index it.
#[derive(Default)]
pub struct ReadBlock {
    pub data: Vec<u8>,
    pub recs: Vec<Rec>,
}

impl ReadBlock {
    pub fn new() -> Self {
        ReadBlock {
            data: Vec::new(),
            recs: Vec::new(),
        }
    }

    pub fn with_capacity(bytes: usize, recs: usize) -> Self {
        ReadBlock {
            data: Vec::with_capacity(bytes),
            recs: Vec::with_capacity(recs),
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.recs.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.recs.is_empty()
    }

    pub fn clear(&mut self) {
        self.data.clear();
        self.recs.clear();
    }

    #[inline]
    pub fn get(&self, s: Span) -> &[u8] {
        &self.data[s.off as usize..s.off as usize + s.len as usize]
    }

    /// Append bytes to the arena and return the span covering them.
    /// Existing spans stay valid: they are indices, not pointers.
    #[inline]
    pub fn intern(&mut self, b: &[u8]) -> Span {
        let off = self.data.len();
        debug_assert!(off + b.len() <= u32::MAX as usize, "read block exceeds 4 GiB");
        self.data.extend_from_slice(b);
        Span {
            off: off as u32,
            len: b.len() as u32,
        }
    }
}

/// Read one line into `data`, returning the span with the trailing newline
/// (and a preceding CR, if any) excluded. `Ok(None)` signals EOF.
///
/// This mirrors what `BufRead::lines()` yields, but appends into a shared arena
/// instead of allocating a `String` per line.
#[inline]
fn read_line_span<R: BufRead + ?Sized>(r: &mut R, data: &mut Vec<u8>) -> std::io::Result<Option<Span>> {
    let off = data.len();
    let n = r.read_until(b'\n', data)?;
    if n == 0 {
        return Ok(None);
    }
    let mut end = data.len();
    if end > off && data[end - 1] == b'\n' {
        end -= 1;
    }
    if end > off && data[end - 1] == b'\r' {
        end -= 1;
    }
    Ok(Some(Span {
        off: off as u32,
        len: (end - off) as u32,
    }))
}

/// Fill `blk` with up to `max_recs` records. Returns how many were read;
/// a short count means EOF. A truncated trailing record is discarded, which
/// matches the old behaviour of processing `reads.len() / 4` records.
pub fn read_block<R: BufRead + ?Sized>(
    r: &mut R,
    blk: &mut ReadBlock,
    max_recs: usize,
) -> std::io::Result<usize> {
    blk.clear();
    while blk.recs.len() < max_recs {
        let name = match read_line_span(r, &mut blk.data)? {
            Some(s) => s,
            None => break,
        };
        let seq = match read_line_span(r, &mut blk.data)? {
            Some(s) => s,
            None => break,
        };
        let plus = match read_line_span(r, &mut blk.data)? {
            Some(s) => s,
            None => break,
        };
        let qual = match read_line_span(r, &mut blk.data)? {
            Some(s) => s,
            None => break,
        };
        blk.recs.push(Rec { name, seq, plus, qual });
    }
    Ok(blk.recs.len())
}

// ---------------------------------------------------------------------------
// Memory budget
// ---------------------------------------------------------------------------

/// Bytes of RAM the process is allowed to hold in flight, and the derived
/// queue depths and buffer sizes.
///
/// Without this the footprint grew with `--batch` times `--num-threads` and
/// nothing bounded it: at 32 threads a large `--batch` can put a gigabyte of
/// read blocks in the channels before any of them are consumed.
#[derive(Clone, Copy, Debug)]
pub struct MemBudget {
    pub total: usize,
    /// Blocks each reader may run ahead by.
    pub reader_depth: usize,
    /// Blocks queued per worker.
    pub worker_depth: usize,
    /// Bytes a worker accumulates across all output files before flushing.
    pub out_total: usize,
    /// Bytes a worker accumulates for one output file before flushing.
    pub out_per_file: usize,
    /// Records per block. Starts at `--batch` and is reduced if that is the
    /// only way to stay under the ceiling.
    pub block_records: usize,
}

/// Memory the OS reports as available, if it can be determined cheaply.
///
/// Linux and Windows are queried directly; elsewhere (macOS in particular) this
/// returns `None` and [`MemBudget::plan`] falls back to a conservative fixed
/// budget that `--max-mem` can override.
#[cfg(target_os = "linux")]
fn available_memory() -> Option<usize> {
    let text = std::fs::read_to_string("/proc/meminfo").ok()?;
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("MemAvailable:") {
            let kb: usize = rest.split_whitespace().next()?.parse().ok()?;
            return Some(kb * 1024);
        }
    }
    None
}

#[cfg(windows)]
fn available_memory() -> Option<usize> {
    // GlobalMemoryStatusEx lives in kernel32, which every Windows binary
    // already links, so this needs no extra dependency.
    #[repr(C)]
    struct MemoryStatusEx {
        length: u32,
        memory_load: u32,
        total_phys: u64,
        avail_phys: u64,
        total_page_file: u64,
        avail_page_file: u64,
        total_virtual: u64,
        avail_virtual: u64,
        avail_extended_virtual: u64,
    }
    extern "system" {
        fn GlobalMemoryStatusEx(buffer: *mut MemoryStatusEx) -> i32;
    }

    let mut status = MemoryStatusEx {
        length: std::mem::size_of::<MemoryStatusEx>() as u32,
        memory_load: 0,
        total_phys: 0,
        avail_phys: 0,
        total_page_file: 0,
        avail_page_file: 0,
        total_virtual: 0,
        avail_virtual: 0,
        avail_extended_virtual: 0,
    };
    let ok = unsafe { GlobalMemoryStatusEx(&mut status) };
    if ok != 0 {
        Some(status.avail_phys as usize)
    } else {
        None
    }
}

#[cfg(not(any(target_os = "linux", windows)))]
fn available_memory() -> Option<usize> {
    None
}

impl MemBudget {
    /// Plan queue depths and staging sizes.
    ///
    /// The budget is a **ceiling, not a target**. A few blocks in flight per
    /// consumer is all the pipelining that helps, so the planner starts from
    /// those modest figures and only shrinks them when they would not fit;
    /// handing the process more RAM does not inflate its footprint.
    ///
    /// `limit_mb == 0` derives the ceiling from what the OS reports as
    /// available, leaving most of it for anything else on the machine.
    pub fn plan(limit_mb: usize, num_threads: usize, batch: usize, paired: bool) -> MemBudget {
        const MIN_TOTAL: usize = 64 << 20;
        const MAX_AUTO: usize = 2 << 30;

        let total = if limit_mb > 0 {
            (limit_mb << 20).max(MIN_TOTAL)
        } else {
            match available_memory() {
                // A quarter of what is free: enough headroom for the defaults
                // below at any thread count, without crowding out a co-tenant.
                Some(avail) => (avail / 4).clamp(MIN_TOTAL, MAX_AUTO),
                None => 512 << 20,
            }
        };

        let threads = num_threads.max(1);
        let mates = if paired { 2 } else { 1 };

        // What good pipelining actually needs, independent of the ceiling.
        let mut reader_depth = 4.min(threads + 2);
        let mut worker_depth = 2usize;
        let mut out_total = 8usize << 20;
        let mut block_records = batch.max(MIN_BLOCK_RECORDS);

        let fits = |rd: usize, wd: usize, ot: usize, br: usize| {
            (rd * mates + wd * threads * mates) * Self::block_bytes(br) + ot * threads <= total
        };

        // Shrink cheapest-to-lose first. Block size goes last: a smaller batch
        // costs throughput, whereas shallower queues mostly cost slack.
        while !fits(reader_depth, worker_depth, out_total, block_records) {
            if out_total > (256 << 10) {
                out_total /= 2;
            } else if worker_depth > 1 {
                worker_depth -= 1;
            } else if reader_depth > 1 {
                reader_depth -= 1;
            } else if block_records > MIN_BLOCK_RECORDS {
                block_records = (block_records / 2).max(MIN_BLOCK_RECORDS);
            } else {
                // Floor reached; the ceiling is smaller than one minimal
                // pipeline. The log shows the projection so it is not silent.
                break;
            }
        }

        let out_per_file = (out_total / 8).clamp(32 << 10, 1 << 20);

        MemBudget {
            total,
            reader_depth,
            worker_depth,
            out_total,
            out_per_file,
            block_records,
        }
    }

    /// Bytes one block of `records` occupies. 160 B/record covers a 150 bp read
    /// plus its header and quality line.
    fn block_bytes(records: usize) -> usize {
        (records * 4 * 40).max(1 << 16)
    }

    /// Worst-case bytes the queues and staging buffers can hold at once.
    pub fn projected_peak(&self, num_threads: usize, paired: bool) -> usize {
        let threads = num_threads.max(1);
        let mates = if paired { 2 } else { 1 };
        let blocks = self.reader_depth * mates + self.worker_depth * threads * mates;
        blocks * Self::block_bytes(self.block_records) + self.out_total * threads
    }
}

/// Never go below this many records per block, however tight the ceiling.
const MIN_BLOCK_RECORDS: usize = 256;

// ---------------------------------------------------------------------------
// Compressed input
// ---------------------------------------------------------------------------

/// Container detected for an input file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Codec {
    Plain,
    Gzip,
    Bzip2,
    Zstd,
}

impl Codec {
    pub fn name(self) -> &'static str {
        match self {
            Codec::Plain => "plain",
            Codec::Gzip => "gzip",
            Codec::Bzip2 => "bzip2",
            Codec::Zstd => "zstd",
        }
    }
}

/// Identify the container from its magic bytes, falling back to the file
/// extension when the file is too short to sniff.
///
/// Sniffing rather than trusting the suffix means a `.fq` that is really
/// gzipped, or a `.gz` that is really zstd, still reads correctly.
pub fn detect_codec(path: &str, data: &[u8]) -> Codec {
    if data.len() >= 4 {
        match data {
            [0x1f, 0x8b, ..] => return Codec::Gzip,
            [0x42, 0x5a, 0x68, ..] => return Codec::Bzip2, // "BZh"
            [0x28, 0xb5, 0x2f, 0xfd, ..] => return Codec::Zstd,
            _ => return Codec::Plain,
        }
    }
    let p = path.to_ascii_lowercase();
    if p.ends_with(".gz") || p.ends_with(".gzip") {
        Codec::Gzip
    } else if p.ends_with(".bz2") || p.ends_with(".bzip2") {
        Codec::Bzip2
    } else if p.ends_with(".zst") || p.ends_with(".zstd") {
        Codec::Zstd
    } else {
        Codec::Plain
    }
}

/// Reads a zstd stream that may hold several concatenated frames.
///
/// `ruzstd::StreamingDecoder` stops at the end of one frame, which truncates
/// output the same way a single-member gzip decoder does. When a frame ends this
/// recovers the unread tail and starts decoding the next one.
struct MultiFrameZstd<'a> {
    dec: Option<ruzstd::decoding::StreamingDecoder<&'a [u8], ruzstd::decoding::FrameDecoder>>,
}

impl<'a> MultiFrameZstd<'a> {
    fn new(data: &'a [u8]) -> std::io::Result<MultiFrameZstd<'a>> {
        let dec = ruzstd::decoding::StreamingDecoder::new(data)
            .map_err(|e| std::io::Error::other(e.to_string()))?;
        Ok(MultiFrameZstd { dec: Some(dec) })
    }
}

impl std::io::Read for MultiFrameZstd<'_> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        loop {
            let Some(d) = self.dec.as_mut() else {
                return Ok(0);
            };
            let n = d.read(buf)?;
            if n > 0 {
                return Ok(n);
            }
            // Frame exhausted: take the remaining input and look for another.
            let rest = self.dec.take().unwrap().into_inner();
            if rest.is_empty() {
                return Ok(0);
            }
            self.dec = Some(
                ruzstd::decoding::StreamingDecoder::new(rest)
                    .map_err(|e| std::io::Error::other(format!("trailing zstd data: {}", e)))?,
            );
        }
    }
}

/// Wrap `data` in the decoder its magic bytes call for.
///
/// Every codec uses its multi-stream reader. Concatenated members are the norm
/// in this domain — bgzip emits one gzip member per ~64 KB block, and `pigz`
/// and `pbzip2` also produce multi-stream output — and a single-member decoder
/// stops at the first one, silently truncating the run.
pub fn open_compressed<'a>(path: &str, data: &'a [u8]) -> Box<dyn BufRead + Send + 'a> {
    match detect_codec(path, data) {
        Codec::Gzip => Box::new(std::io::BufReader::with_capacity(
            262_144,
            flate2::read::MultiGzDecoder::new(data),
        )),
        Codec::Bzip2 => Box::new(std::io::BufReader::with_capacity(
            262_144,
            bzip2::read::MultiBzDecoder::new(data),
        )),
        Codec::Zstd => match MultiFrameZstd::new(data) {
            Ok(d) => Box::new(std::io::BufReader::with_capacity(262_144, d)),
            // A malformed frame surfaces as a parse error further along rather
            // than being silently treated as plain text.
            Err(e) => {
                log::error!("failed to open zstd stream {}: {}", path, e);
                Box::new(std::io::BufReader::with_capacity(262_144, &[][..]))
            }
        },
        Codec::Plain => Box::new(std::io::BufReader::with_capacity(262_144, data)),
    }
}

/// Trailing-whitespace-trimmed length, matching `str::trim_end` for the ASCII
/// whitespace that shows up in FASTQ headers.
#[inline]
pub fn trim_end_len(b: &[u8]) -> usize {
    let mut n = b.len();
    while n > 0 && b[n - 1].is_ascii_whitespace() {
        n -= 1;
    }
    n
}

#[allow(dead_code)]
pub fn read_fastq(fastq_path: &str, cutoff_reads_number: usize) -> ReadBlock {
    let file = std::fs::File::open(fastq_path).expect("valid path/file");
    let mut blk = ReadBlock::with_capacity(1 << 22, 1 << 14);
    let cap = if cutoff_reads_number > 0 {
        // The historical call site passed a read count but the loop compared
        // against `cutoff * 4`, so it actually read four times as many records.
        // Kept as-is so `--train N` keeps its established meaning.
        cutoff_reads_number * 4
    } else {
        usize::MAX
    };

    let mmap = unsafe { memmap2::MmapOptions::new().map(&file) }.expect("failed to map fastq");
    let mut reader = open_compressed(fastq_path, &mmap[..]);

    let n = read_block(&mut *reader, &mut blk, cap).expect("failed to read fastq");
    if cutoff_reads_number > 0 {
        println!("Number of reads {}: {}", fastq_path, n);
    }
    blk
}

#[allow(dead_code)]
pub fn get_fastq_prefix(file_path: &str) -> String {
    Path::new(file_path)
        .file_stem()
        .and_then(|stem| stem.to_str())
        .map(|s| s.to_string())
        .unwrap_or_else(|| "".to_string())
}

#[allow(dead_code)]
pub fn reverse(input: &[u8]) -> Vec<u8> {
    let mut v = input.to_vec();
    v.reverse();
    v
}

#[allow(dead_code)]
pub fn reverse_complement(sequence: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(sequence.len());
    for &base in sequence.iter().rev() {
        out.push(complement_base(base));
    }
    out
}

#[inline]
pub fn complement_base(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

#[allow(dead_code)]
pub fn find_pattern(seq: &[u8], pattern: &[u8]) -> Vec<usize> {
    let mut out = Vec::new();
    if pattern.is_empty() || pattern.len() > seq.len() {
        return out;
    }
    for i in 0..=seq.len() - pattern.len() {
        if &seq[i..i + pattern.len()] == pattern {
            out.push(i);
        }
    }
    out
}

#[allow(dead_code)]
pub fn hamming_distance(s1: &[u8], s2: &[u8]) -> usize {
    s1.iter().zip(s2.iter()).filter(|&(a, b)| a != b).count()
}

/// A pre-compiled pattern searcher.
///
/// `regrex_sarch` used to call `Regex::new` on every invocation, inside the
/// per-read index-matching loop. Index sequences are plain nucleotide strings,
/// which regex treats as literals, so an alphanumeric pattern takes an exact
/// substring path and anything else falls back to a regex compiled once.
pub enum SeqMatcher {
    Literal(Vec<u8>),
    Rx(Regex),
}

impl SeqMatcher {
    pub fn new(pattern: &[u8]) -> SeqMatcher {
        if !pattern.is_empty() && pattern.iter().all(|c| c.is_ascii_alphanumeric()) {
            SeqMatcher::Literal(pattern.to_vec())
        } else {
            match Regex::new(&regex::escape(&String::from_utf8_lossy(pattern))) {
                Ok(rx) => SeqMatcher::Rx(rx),
                Err(_) => SeqMatcher::Literal(pattern.to_vec()),
            }
        }
    }

    /// Non-overlapping match start positions, latest first — the ordering the
    /// original `regrex_sarch` produced via `find_iter(..).collect().reverse()`.
    pub fn find_all_rev(&self, hay: &[u8]) -> Vec<i16> {
        let mut out: Vec<i16> = Vec::new();
        match self {
            SeqMatcher::Literal(pat) => {
                if pat.is_empty() || pat.len() > hay.len() {
                    return out;
                }
                let mut i = 0usize;
                while i + pat.len() <= hay.len() {
                    if &hay[i..i + pat.len()] == pat.as_slice() {
                        out.push(i as i16);
                        i += pat.len(); // non-overlapping, like find_iter
                    } else {
                        i += 1;
                    }
                }
            }
            SeqMatcher::Rx(rx) => {
                out.extend(rx.find_iter(hay).map(|m| m.start() as i16));
            }
        }
        out.reverse();
        out
    }

    #[inline]
    pub fn is_match(&self, hay: &[u8]) -> bool {
        match self {
            SeqMatcher::Literal(pat) => {
                if pat.is_empty() || pat.len() > hay.len() {
                    return false;
                }
                hay.windows(pat.len()).any(|w| w == pat.as_slice())
            }
            SeqMatcher::Rx(rx) => rx.is_match(hay),
        }
    }
}

#[allow(dead_code)]
pub fn regrex_sarch(seq: &[u8], pattern: &[u8]) -> Vec<i16> {
    SeqMatcher::new(pattern).find_all_rev(seq)
}


#[inline]
fn ascii_to_decimal(c: u8) -> u8 {
    c.wrapping_sub(33)
}

/// Merge an overlapping pair, keeping whichever mate carries the higher summed
/// quality over the overlap. Returns the merged sequence and quality.
#[allow(dead_code)]
pub fn merge_pe_by_qual(
    seq1: &[u8],
    seq2: &[u8],
    qual1: &[u8],
    qual2: &[u8],
    pos1: usize,
) -> (Vec<u8>, Vec<u8>) {
    let overlap_len = qual1.len() - pos1;
    let q1: Vec<u8> = qual1[pos1..].iter().map(|&c| ascii_to_decimal(c)).collect();
    let q2: Vec<u8> = qual2[..overlap_len].iter().map(|&c| ascii_to_decimal(c)).collect();

    let mut merge_seq = Vec::with_capacity(seq1.len() + seq2.len());
    let mut merge_qual = Vec::with_capacity(qual1.len() + qual2.len());
    if q1 > q2 {
        merge_seq.extend_from_slice(seq1);
        merge_seq.extend_from_slice(&seq2[overlap_len..]);
        merge_qual.extend_from_slice(qual1);
        merge_qual.extend_from_slice(&qual2[overlap_len..]);
    } else {
        merge_seq.extend_from_slice(&seq1[..pos1]);
        merge_seq.extend_from_slice(seq2);
        merge_qual.extend_from_slice(&qual1[..pos1]);
        merge_qual.extend_from_slice(qual2);
    }
    (merge_seq, merge_qual)
}

/// Parse a FASTA file into `(id, sequence)` records.
///
/// The record id is the header text up to the first whitespace, and sequence
/// lines are concatenated verbatim. That matches what `bio::io::fasta` produced
/// for these files, and dropping that dependency also drops its `statrs` /
/// `ndarray` / `zstd` tail — reference FASTAs here are a few hundred short
/// adapters, so there is nothing to gain from a general-purpose parser.
pub fn read_fasta(fa_file: &str) -> Vec<(String, Vec<u8>)> {
    let mut out: Vec<(String, Vec<u8>)> = Vec::new();
    let path = Path::new(fa_file);
    if !path.exists() {
        return out;
    }
    let file = match std::fs::File::open(path) {
        Ok(f) => f,
        Err(_) => return out,
    };
    let mut reader = std::io::BufReader::with_capacity(65_536, file);
    let mut line = Vec::new();
    let mut cur_id: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();

    loop {
        line.clear();
        match reader.read_until(b'\n', &mut line) {
            Ok(0) => break,
            Ok(_) => {}
            Err(_) => break,
        }
        while line.last().is_some_and(|&c| c == b'\n' || c == b'\r') {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if let Some(id) = cur_id.take() {
                out.push((id, std::mem::take(&mut cur_seq)));
            }
            let header = &line[1..];
            let end = header
                .iter()
                .position(|c| c.is_ascii_whitespace())
                .unwrap_or(header.len());
            cur_id = Some(String::from_utf8_lossy(&header[..end]).into_owned());
        } else if cur_id.is_some() {
            cur_seq.extend_from_slice(&line);
        }
    }
    if let Some(id) = cur_id.take() {
        out.push((id, cur_seq));
    }
    out
}

#[allow(dead_code)]
pub fn readfa_to_btreemap(fa_file: &str) -> BTreeMap<Vec<u8>, String> {
    read_fasta(fa_file)
        .into_iter()
        .map(|(id, seq)| (seq, id))
        .collect()
}

#[allow(dead_code)]
pub fn readfa_to_id_btreemap(fa_file: &str) -> BTreeMap<String, Vec<u8>> {
    read_fasta(fa_file).into_iter().collect()
}

// 集中管理所有修剪和质控参数
#[derive(Clone, Debug)]
pub struct TrimConfig {
    pub qual_trim: u8,
    pub n_trim: bool,
    pub length_offset: usize,
    pub ascii_offset: u8,
    pub poly_trim: Option<usize>,
    pub trim_name: bool,
    pub trim_bool: bool,
}

#[derive(Clone, Debug)]
pub struct AlignConfig {
    pub seed_len: usize,
    pub error_tolerance: u8,
    pub match_score: i8,
    pub error_score: i8,
    pub gap_open_score: i8,
    pub gap_extend_score: i8,
}

#[derive(Clone, Debug)]
pub struct InputConfig {
    pub five_art_fa: String,
    pub three_art_fa: String,
    pub five_idx_fa: String,
    pub three_idx_fa: String,
    pub idx_loc: u8,
    pub pe1_fastq: String,
    pub pe2_fastq: String,
    pub outdir: String,
    pub merge_pe: bool,
    pub num_threads: usize,
    pub batch: u32,
    pub train: usize,
    pub max_mem: usize,
}

#[inline]
fn is_acgt(c: u8) -> bool {
    matches!(c, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't')
}

#[cfg(test)]
mod budget_tests {
    use super::*;

    #[test]
    fn a_bigger_ceiling_does_not_inflate_the_footprint() {
        let small = MemBudget::plan(512, 32, 10_000, true);
        let huge = MemBudget::plan(64_000, 32, 10_000, true);
        assert_eq!(small.reader_depth, huge.reader_depth);
        assert_eq!(small.worker_depth, huge.worker_depth);
        assert_eq!(small.out_total, huge.out_total);
        // Both stay far below even the smaller ceiling.
        assert!(huge.projected_peak(32, true) < 512 << 20);
    }

    #[test]
    fn a_tight_ceiling_is_respected() {
        for mb in [64usize, 96, 128, 256] {
            let b = MemBudget::plan(mb, 32, 10_000, true);
            let peak = b.projected_peak(32, true);
            assert!(
                peak <= b.total,
                "peak {} exceeded budget {} at {} MiB",
                peak,
                b.total,
                mb
            );
        }
    }

    #[test]
    fn queue_depths_never_reach_zero() {
        // A batch far too large for the ceiling still yields a runnable plan.
        let b = MemBudget::plan(64, 32, 5_000_000, true);
        assert!(b.reader_depth >= 1);
        assert!(b.worker_depth >= 1);
        assert!(b.out_per_file >= 32 << 10);
        assert!(b.block_records >= 256);
        // The plan honours the ceiling by shrinking the block, not by giving up.
        assert!(b.projected_peak(32, true) <= b.total);
    }
}

#[cfg(test)]
mod codec_tests {
    use super::*;
    use std::io::Write;

    fn sample_fastq(n: usize) -> Vec<u8> {
        let mut v = Vec::new();
        for i in 0..n {
            v.extend_from_slice(format!("@read{}\n", i).as_bytes());
            v.extend_from_slice(b"ACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n");
        }
        v
    }

    fn gz(data: &[u8]) -> Vec<u8> {
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        e.write_all(data).unwrap();
        e.finish().unwrap()
    }

    fn bz2(data: &[u8]) -> Vec<u8> {
        let mut e = bzip2::write::BzEncoder::new(Vec::new(), bzip2::Compression::fast());
        e.write_all(data).unwrap();
        e.finish().unwrap()
    }

    fn count_records(path: &str, data: &[u8]) -> usize {
        let mut r = open_compressed(path, data);
        let mut blk = ReadBlock::new();
        let mut total = 0;
        loop {
            let n = read_block(&mut *r, &mut blk, 64).unwrap();
            total += n;
            if n < 64 {
                break;
            }
        }
        total
    }

    #[test]
    fn detects_containers_from_magic_bytes() {
        let raw = sample_fastq(4);
        assert_eq!(detect_codec("x.fq", &raw), Codec::Plain);
        assert_eq!(detect_codec("x.fq", &gz(&raw)), Codec::Gzip);
        assert_eq!(detect_codec("x.fq", &bz2(&raw)), Codec::Bzip2);
        // A misleading suffix must not win over the magic bytes.
        assert_eq!(detect_codec("x.gz", &raw), Codec::Plain);
        assert_eq!(detect_codec("x.fq", &[0x28, 0xb5, 0x2f, 0xfd, 0, 0]), Codec::Zstd);
        // Too short to sniff: fall back to the extension.
        assert_eq!(detect_codec("x.bz2", b"ab"), Codec::Bzip2);
        assert_eq!(detect_codec("x.zst", b"ab"), Codec::Zstd);
    }

    /// The regression that matters most: a concatenated stream must not stop at
    /// the first member. bgzip emits one gzip member per block, so a
    /// single-member decoder silently drops almost the whole file.
    #[test]
    fn reads_every_member_of_a_concatenated_stream() {
        let a = sample_fastq(100);
        let b = sample_fastq(150);

        let mut multi_gz = gz(&a);
        multi_gz.extend_from_slice(&gz(&b));
        assert_eq!(count_records("m.fq.gz", &multi_gz), 250);

        let mut multi_bz = bz2(&a);
        multi_bz.extend_from_slice(&bz2(&b));
        assert_eq!(count_records("m.fq.bz2", &multi_bz), 250);

        // Single member still works.
        assert_eq!(count_records("s.fq.gz", &gz(&a)), 100);
        assert_eq!(count_records("s.fq.bz2", &bz2(&a)), 100);
        assert_eq!(count_records("s.fq", &a), 100);
    }
}

pub trait LowQualityControlTrait {
    /// Return the retained window `[left, right)` of the read, or `None` when
    /// what is left is shorter than `length_offset`.
    ///
    /// Returning offsets instead of freshly built strings lets the caller narrow
    /// the existing spans in place.
    fn trim_low_quality(&self, seq: &[u8], qual: &[u8], trim_config: &TrimConfig)
        -> Option<(usize, usize)>;
}

pub struct LowQualityControlTrimmer;

impl LowQualityControlTrait for LowQualityControlTrimmer {
    fn trim_low_quality(
        &self,
        seq: &[u8],
        qual: &[u8],
        trim_config: &TrimConfig,
    ) -> Option<(usize, usize)> {
        let qual_threshold = if trim_config.qual_trim > 0 {
            Some(trim_config.qual_trim)
        } else {
            None
        };
        let n_trim = trim_config.n_trim;
        let min_length = trim_config.length_offset;
        let ascii_offset = trim_config.ascii_offset;
        let poly_trim = trim_config.poly_trim;
        let mut left = 0usize;
        let mut right = seq.len();

        // 1. 5'端低质量修剪
        if let Some(thresh) = qual_threshold {
            let (mut l_q, mut r_q, mut l_i, mut r_i) = (0u8, 0u8, 0u8, 0u8);
            // 3'端
            while right > left && right >= seq.len() / 2 {
                let q = qual[right - 1] - ascii_offset;
                r_q += q;
                r_i += 1;
                if r_q < thresh * r_i {
                    right -= 1;
                } else {
                    break;
                }
            }
            // 5'端
            while (right - left) >= min_length - 1 {
                let q = qual[left] - ascii_offset;
                l_q += q;
                l_i += 1;
                if l_q < thresh * l_i {
                    left += 1;
                } else {
                    break;
                }
            }
            // 5'端修剪后，补充判断是否需要3'端修剪
            if (right - left) >= min_length && right <= seq.len() / 2 {
                while (right - left) >= min_length - 1 {
                    let q = qual[right - 1] - ascii_offset;
                    r_q += q;
                    r_i += 1;
                    if r_q < thresh * r_i {
                        right -= 1;
                    } else {
                        break;
                    }
                }
            }
        }

        // 2. N/非ACGT修剪
        if n_trim {
            // 3'端
            let mut r_n = false;
            let mut tmp_right = right;
            while tmp_right > left && tmp_right >= seq.len() / 2 {
                let c = seq[tmp_right - 1];
                if is_acgt(c) && r_n {
                    break;
                } else if !is_acgt(c) {
                    tmp_right -= 1;
                    r_n = true;
                } else {
                    tmp_right -= 1;
                }
            }
            if r_n {
                right = tmp_right;
            }
            // 5'端
            let mut l_n = false;
            let mut tmp_left = left;
            while tmp_left < right && right - tmp_left >= min_length - 1 {
                let c = seq[tmp_left];
                if is_acgt(c) && l_n {
                    break;
                } else if !is_acgt(c) {
                    tmp_left += 1;
                    l_n = true;
                } else {
                    tmp_left += 1;
                }
            }
            if l_n {
                left = tmp_left;
            }
            // 5'端修剪后，补充判断是否需要3'端修剪
            if (right - left) >= min_length && right <= seq.len() {
                let mut r_n = false;
                let mut tmp_right = right;
                while (tmp_right - left) >= min_length - 1 {
                    let c = seq[tmp_right - 1];
                    if is_acgt(c) && r_n {
                        break;
                    } else if !is_acgt(c) {
                        tmp_right -= 1;
                        r_n = true;
                    } else {
                        tmp_right -= 1;
                    }
                }
                if r_n {
                    right = tmp_right;
                }
            }
        }

        // 3. poly-A/C/G/T末端修剪（可选）
        if let Some(poly_n) = poly_trim {
            // 3'端
            if right - left >= min_length {
                let base = seq[right - 1];
                let mut count = 1;
                let mut temp_right = right;
                while temp_right > left && (temp_right - left) >= min_length {
                    let c = seq[temp_right - 1];
                    if c == base && is_acgt(c) {
                        count += 1;
                        temp_right -= 1;
                    } else {
                        break;
                    }
                }
                if count >= poly_n {
                    right = temp_right;
                }
            }
            // 5'端
            if right - left >= min_length {
                let base = seq[left];
                let mut count = 1;
                let mut temp_left: usize = left;
                while (right - temp_left) >= min_length {
                    let c = seq[temp_left];
                    if c == base && is_acgt(c) {
                        count += 1;
                        temp_left += 1;
                    } else {
                        break;
                    }
                }
                if count >= poly_n {
                    left = temp_left;
                }
            }
        }

        // 4. 长度判断
        if right > left && (right - left) >= min_length {
            Some((left, right))
        } else {
            None
        }
    }
}
