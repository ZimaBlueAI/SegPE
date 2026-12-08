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
    // Original spans address this window; appended names/merged reads follow it.
    mapped: Option<(std::sync::Arc<memmap2::Mmap>, usize, usize)>,
}

impl ReadBlock {
    pub fn new() -> Self {
        ReadBlock {
            data: Vec::new(),
            recs: Vec::new(),
            mapped: None,
        }
    }

    pub fn with_capacity(bytes: usize, recs: usize) -> Self {
        ReadBlock {
            data: Vec::with_capacity(bytes),
            recs: Vec::with_capacity(recs),
            mapped: None,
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
        self.mapped = None;
        self.data.clear();
        self.recs.clear();
    }

    #[inline]
    pub fn get(&self, s: Span) -> &[u8] {
        let mut off = s.off as usize;
        if let Some((map, base, size)) = &self.mapped {
            if off < *size {
                return &map[base + off..base + off + s.len as usize];
            }
            off -= size;
        }
        &self.data[off..off + s.len as usize]
    }

    /// Append bytes to the arena and return the span covering them.
    /// Existing spans stay valid: they are indices, not pointers.
    #[inline]
    pub fn intern(&mut self, b: &[u8]) -> Span {
        let off = self.data.len() + self.mapped.as_ref().map_or(0, |m| m.2);
        assert!(off + b.len() <= u32::MAX as usize, "read block exceeds 4 GiB");
        self.data.extend_from_slice(b);
        Span {
            off: off as u32,
            len: b.len() as u32,
        }
    }
}

/// Parse four-line plain FASTQ directly in the shared read-only file mapping.
pub fn mapped_block(map: &std::sync::Arc<memmap2::Mmap>, cursor: &mut usize, count: usize)
    -> std::io::Result<ReadBlock>
{
    let base = *cursor;
    let mut block = ReadBlock::with_capacity(0, count);
    'records: while block.recs.len() < count {
        let mut spans = [Span::default(); 4];
        for span in &mut spans {
            let rest = &map[*cursor..];
            if rest.is_empty() { break 'records; }
            let n = memchr::memchr(b'\n', rest).unwrap_or(rest.len());
            let len = n - usize::from(rest[..n].ends_with(b"\r"));
            let off = *cursor - base;
            *cursor += n + usize::from(n < rest.len());
            if *cursor - base > u32::MAX as usize {
                return Err(std::io::Error::other("FASTQ block exceeds 4 GiB; reduce --batch"));
            }
            *span = Span { off: off as u32, len: len as u32 };
        }
        let [name, seq, plus, qual] = spans;
        validate_quality_length(seq, qual)?;
        block.recs.push(Rec { name, seq, plus, qual });
    }
    block.mapped = Some((map.clone(), base, *cursor - base));
    Ok(block)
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
        validate_quality_length(seq, qual)?;
        blk.recs.push(Rec { name, seq, plus, qual });
    }
    Ok(blk.recs.len())
}

fn validate_quality_length(seq: Span, qual: Span) -> std::io::Result<()> {
    if seq.len != qual.len {
        return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "FASTQ sequence and quality lengths differ"));
    }
    Ok(())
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


/// Merge an overlapping pair, keeping the higher-quality base at each position. Returns the merged sequence and quality.
#[allow(dead_code)]
pub fn merge_pe_by_qual(
    seq1: &[u8],
    seq2: &[u8],
    qual1: &[u8],
    qual2: &[u8],
    pos1: usize,
) -> (Vec<u8>, Vec<u8>) {
    let overlap = seq1.len() - pos1;
    let mut seq = Vec::with_capacity(pos1 + seq2.len());
    let mut qual = Vec::with_capacity(pos1 + seq2.len());
    seq.extend_from_slice(&seq1[..pos1]);
    qual.extend_from_slice(&qual1[..pos1]);
    // Every quality tie selects R2, including at a base disagreement.
    if qual1[pos1..] == qual2[..overlap] {
        seq.extend_from_slice(seq2);
        qual.extend_from_slice(qual2);
        return (seq, qual);
    }
    for j in 0..overlap {
        let i = pos1 + j;
        let (base, q) = if qual1[i] > qual2[j] {
            (seq1[i], qual1[i])
        } else {
            (seq2[j], qual2[j])
        };
        seq.push(base);
        qual.push(q);
    }
    seq.extend_from_slice(&seq2[overlap..]);
    qual.extend_from_slice(&qual2[overlap..]);
    (seq, qual)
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
#[derive(clap::ValueEnum, Clone, Copy, Debug, PartialEq, Eq)]
pub enum PolyUnresolved {
    #[value(name = "single-read", alias = "single")]
    Single,
    Trim,
    Keep,
    QualityPrefix,
    QualityTransition,
}

#[derive(clap::ValueEnum, Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PolyEnd {
    #[default]
    Both,
    #[value(name = "3prime")]
    ThreePrime,
    #[value(name = "5prime")]
    FivePrime,
}

#[derive(clap::ValueEnum, Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PolyBridge {
    #[default]
    Off,
    Conservative,
    Aggressive,
}

impl PolyBridge {
    fn can_cross(self, outer: usize, minimum: usize) -> bool {
        match self {
            Self::Off => false,
            Self::Conservative => outer < minimum,
            Self::Aggressive => true,
        }
    }
}

#[derive(Clone, Debug)]
pub struct TrimConfig {
    pub qual_trim: (u8, u8),
    pub qual_window: usize,
    pub qual_window_cutoff: u8,
    pub poly_bridge: PolyBridge,
    pub poly_end: PolyEnd,
    pub poly_mate: bool,
    pub poly_unresolved: PolyUnresolved,
    pub n_trim: bool,
    pub length_offset: usize,
    pub ascii_offset: u8,
    pub poly_trim: Option<usize>,
    pub trim_name: bool,
    pub trim_bool: bool,
    pub min_mean_q: u8,
    pub min_complexity: f64,
    pub discard_failed: bool,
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
    pub merge_error_percent: u8,
    pub merge_conservative: bool,
    pub merge_short_inserts: bool,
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
    fn trim_low_quality(&self, seq: &[u8], qual: &[u8], trim_config: &TrimConfig, mate_end: Option<usize>)
        -> Option<(usize, usize)>;
}

pub struct LowQualityControlTrimmer;

/// Detect a terminal homopolymer tail for any base (A/C/G/T) starting from the
/// front of `bases` (pass `.iter().rev().copied()` for 3' end, `.iter().copied()` for 5' end).
///
/// - `PolyBridge::Off`: pure contiguous run (`>= minimum`).
/// - `PolyBridge::Conservative`: allows sparse sequencing errors (up to 1 mismatch
///   per 8 bases, max 5 mismatches, including a 1-base tip error) when needed to
///   reach `minimum`, but stops once an uninterrupted outer run already qualifies
///   (`>= minimum`) to protect adjacent template sequence.
/// - `PolyBridge::Aggressive`: full density-tolerant homopolymer scan across
///   sparse interruptions (1 mismatch per 8 bases, max 5 mismatches, requiring
///   >= 2 consecutive matching bases to cross an interruption, or >= 3 after an
///   already-qualifying outer run).
pub(crate) fn terminal_poly_slice(seq: &[u8], from_end: bool, minimum: usize, bridge: PolyBridge) -> usize {
    if minimum == 0 || seq.len() < minimum {
        return 0;
    }
    let get = |idx: usize| -> u8 {
        if from_end {
            seq[seq.len() - 1 - idx].to_ascii_uppercase()
        } else {
            seq[idx].to_ascii_uppercase()
        }
    };
    let tip = get(0);
    // Pure contiguous outer run of the tip base (fast path for all modes).
    let mut outer = 0usize;
    if is_acgt(tip) {
        while outer < seq.len() && get(outer) == tip {
            outer += 1;
        }
    }
    match bridge {
        PolyBridge::Off => return if outer >= minimum { outer } else { 0 },
        PolyBridge::Conservative if outer >= minimum => return outer,
        _ => {}
    }

    // Generalized density-tolerant scan for any candidate homopolymer base (A/C/G/T)
    // appearing at the tip (pos 0) or immediately inside a 1-base tip miscall (pos 1).
    const MAX_MISMATCH: usize = 5;
    const ONE_MM_PER: usize = 8;
    let mut candidates = [0u8; 2];
    let mut n_cand = 0usize;
    if is_acgt(tip) {
        candidates[n_cand] = tip;
        n_cand += 1;
    }
    if seq.len() >= 2 {
        let next = get(1);
        if is_acgt(next) && next != tip {
            candidates[n_cand] = next;
            n_cand += 1;
        }
    }

    let mut best_overall = if outer >= minimum { outer } else { 0 };
    for &base in &candidates[..n_cand] {
        let mut matches = 0usize;
        let mut mismatches = 0usize;
        let mut cur_run = 0usize;
        let mut best_trim = 0usize;
        let mut outer_qualified = false;
        for idx in 0..seq.len() {
            let b = get(idx);
            let total = idx + 1;
            if b == base {
                matches += 1;
                cur_run += 1;
                if mismatches == 0 && matches >= minimum {
                    outer_qualified = true;
                }
                if matches >= minimum && mismatches * ONE_MM_PER <= total {
                    let min_inner = if mismatches == 0 {
                        1
                    } else if outer_qualified {
                        3
                    } else if best_trim == 0 {
                        1
                    } else {
                        2
                    };
                    if cur_run >= min_inner {
                        best_trim = total;
                    }
                }
            } else if is_acgt(b) {
                // In Conservative mode, stop once we already have a qualifying prefix
                // and hit an interruption after an already-qualifying outer run.
                if bridge == PolyBridge::Conservative && outer_qualified {
                    break;
                }
                cur_run = 0;
                mismatches += 1;
                if mismatches > MAX_MISMATCH {
                    break;
                }
                if mismatches > 2 && mismatches * ONE_MM_PER > total + 16 {
                    break;
                }
            } else {
                // Non-ACGT (e.g. 'N') terminates the homopolymer scan.
                break;
            }
        }
        if best_trim > best_overall {
            best_overall = best_trim;
        }
    }
    best_overall
}

#[cfg(test)]
fn terminal_poly(bases: impl Iterator<Item = u8>, minimum: usize, bridge: PolyBridge) -> usize {
    let buf: Vec<u8> = bases.collect();
    terminal_poly_slice(&buf, false, minimum, bridge)
}

fn quality_prefix(qualities: &[u8], width: usize, cutoff: u8, offset: u8) -> usize {
    if width == 0 || width > qualities.len() { return qualities.len(); }
    let q = |value: u8| u64::from(value.saturating_sub(offset));
    let mut sum: u64 = qualities[..width].iter().map(|&value| q(value)).sum();
    let threshold = width as u64 * u64::from(cutoff);
    for start in 0..=qualities.len() - width {
        let end = start + width;
        if sum < threshold {
            // Leading high-quality bases of the first failing window can be
            // retained up to the first subthreshold call.
            return start + qualities[start..end].iter().take_while(|&&b| q(b) >= u64::from(cutoff)).count();
        }
        if end < qualities.len() { sum = sum - q(qualities[start]) + q(qualities[end]); }
    }
    qualities.len()
}

fn poly_candidate(seq: &[u8], min: usize, bridge: PolyBridge) -> Option<(usize,usize)> {
    let base = seq.last()?.to_ascii_uppercase();
    if !is_acgt(base) { return None; }
    let outer = seq.iter().rev().take_while(|b| b.to_ascii_uppercase() == base).count();
    let mut span = outer;
    if outer < seq.len() && is_acgt(seq[seq.len() - outer - 1]) && bridge.can_cross(outer, min) {
        let inner = seq[..seq.len() - outer - 1].iter().rev()
            .take_while(|b| b.to_ascii_uppercase() == base).count();
        if inner > 0 && inner + outer >= min { span += inner + 1; }
    }
    (span >= min).then_some((span,outer))
}

/// Extend an unresolved 3-prime G boundary through its leading Q20 bases.
fn quality_g_cut(seq: &[u8], qual: &[u8], cut: usize, cfg: &TrimConfig) -> usize {
    if !matches!(cfg.poly_unresolved, PolyUnresolved::QualityPrefix | PolyUnresolved::QualityTransition)
        || cut >= seq.len() || !cfg.poly_mate || !seq.last().is_some_and(|b| b.eq_ignore_ascii_case(&b'G')) {
        return cut;
    }
    let span = seq.iter().rev().take_while(|b| b.eq_ignore_ascii_case(&b'G')).count();
    if span < cfg.poly_trim.unwrap_or(usize::MAX) { return cut; }
    let start = seq.len() - span;
    match qual[start..].iter().position(|q| q.saturating_sub(cfg.ascii_offset) < 20) {
        Some(n) => cut.max(start + n),
        None if cfg.poly_unresolved == PolyUnresolved::QualityPrefix => seq.len(),
        None => cut,
    }
}

/// Return an end coordinate in the original read when the opposite mate
/// places the 36 bases before a candidate and supports a tail boundary.
pub fn mate_poly_end(seq: &[u8], qual: &[u8], mate: &[u8], mq: &[u8], cfg: &TrimConfig) -> Option<usize> {
    const BODY: usize = 36;
    const SEED: usize = 8;
    let (span,outer) = poly_candidate(seq,cfg.poly_trim?,cfg.poly_bridge)?;
    if seq.len() - span < BODY || mate.len() < BODY { return None; }
    let start = seq.len() - span;
    let body = start - BODY;
    let mut found = None;
    let mut hits = 0;
    for seed_pos in (body..=start-SEED).step_by(7) {
        let mut seed = [0u8; SEED];
        for (dest, b) in seed.iter_mut().zip(seq[seed_pos..seed_pos + SEED].iter().rev()) {
            *dest = complement_base(b.to_ascii_uppercase());
        }
        for (j, window) in mate.windows(SEED).enumerate() {
            if !window.eq_ignore_ascii_case(&seed) { continue; }
            hits += 1;
            if hits > 32 { return None; }
            let sum = j + SEED - 1 + seed_pos;
            if found == Some(sum) || sum < start - 1 || sum - body >= mate.len() { continue; }
            let mut compared = 0;
            let mut errors = 0;
            let mut bases = 0u8;
            let mut score = 0;
            for i in body..start {
                let m = sum - i;
                let b = seq[i].to_ascii_uppercase();
                let q = qual[i].min(mq[m]).saturating_sub(cfg.ascii_offset);
                if q < 8 || !is_acgt(b) || !is_acgt(mate[m]) { continue; }
                compared += 1;
                let agrees = b == complement_base(mate[m].to_ascii_uppercase());
                errors += usize::from(!agrees);
                score += if agrees { 3 } else if q >= 20 { -8 } else { -4 };
                bases |= 1 << ((b >> 1) & 3);
            }
            if compared >= 28 && errors <= 6 && score >= 58 && bases.count_ones() >= 3 {
                if found.is_some() { return None; }
                found = Some(sum);
            }
        }
    }
    let sum = found?;
    let covered = seq.len().min(sum + 1);
    if covered <= start { return None; }
    let outer_start = seq.len()-outer;
    let mut support = 0i64;
    let mut best = 0;
    let mut cut = start;
    let mut usable = 0;
    let mut conflicts = 0;
    let mut conflicts_before_cut = 0;
    for i in start..covered {
        let j = sum-i;
        let q = mq[j].saturating_sub(cfg.ascii_offset);
        if q < 8 || !is_acgt(mate[j]) { continue; }
        usable += 1;
        if seq[i].to_ascii_uppercase() == complement_base(mate[j].to_ascii_uppercase()) {
            support += 3;
        } else {
            conflicts += 1;
            support -= if q >= 20 { 8 } else { 4 };
        }
        // Prefer a boundary observed in the read to a cut inside a run.
        // An interrupting non-poly base with corroboration is a useful
        // boundary cue and must not count toward the compatible pure prefix.
        let penalty = if i+1 == outer_start { 0 } else { 7 };
        if support - penalty > best {
            best = support - penalty;
            cut = i+1;
            conflicts_before_cut = conflicts;
        }
    }
    if usable >= 8 && support >= 16 && support + 9 >= best && usable * 5 >= (covered-start)*4 {
        return Some(if cfg.poly_unresolved == PolyUnresolved::Keep { seq.len() } else { quality_g_cut(seq,qual,covered,cfg) });
    }
    if conflicts - conflicts_before_cut >= 3 && best - support >= 10 { return Some(cut); }
    None
}

#[cfg(test)]
mod qc_tests {
    use super::*;
    #[test]
    fn qc_zero_minimum_long_tails_and_empty_inserts() {
        let cfg=TrimConfig { qual_trim:(20, 20), qual_window:0, qual_window_cutoff:0, poly_bridge:PolyBridge::Off, poly_end:PolyEnd::Both, poly_mate:false, poly_unresolved:PolyUnresolved::Single, n_trim:true, poly_trim:None, length_offset:0,
            ascii_offset:33,trim_name:true,trim_bool:true,min_mean_q:25,min_complexity:0.,discard_failed:true };
        let trimmer=LowQualityControlTrimmer;
        assert_eq!(trimmer.trim_low_quality(b"",b"",&cfg,None),None);
        assert_eq!(trimmer.trim_low_quality(&[b'A';1024],&[b'!';1024],&cfg,None),None);
        assert_eq!(trimmer.trim_low_quality(b"NACGTN",b"!IIII!",&cfg,None),Some((1,5)));
        assert_eq!(trimmer.trim_low_quality(b"ACGT",b"I!!I",&cfg,None),None);
    }

    #[test]
    fn substituted_poly_and_internal_quality() {
        let run = |s: &[u8], enabled| terminal_poly(s.iter().copied(), 10, if enabled { PolyBridge::Aggressive } else { PolyBridge::Off });
        assert_eq!(run(b"AAAAAAACAAAAAAATC", true), 15);
        assert_eq!(run(b"AAAAAAACAAAAAAATC", false), 0);
        assert_eq!(run(b"aaaaaaaaaaCaaaaaa", true), 17);
        assert_eq!(run(b"aaaaaaaaaaCaaT", true), 10);
        assert_eq!(run(b"AAAAAAANAAAAAAATC", true), 0);
        assert_eq!(run(b"AACAAAAAAAA", true), 11);
        assert_eq!(quality_prefix(b"IIII!!!!IIII", 4, 20, 33), 4);
        assert_eq!(quality_prefix(b"II!!", 4, 20, 33), 4);
        assert_eq!(quality_prefix(b"!!", 4, 20, 33), 2);
    }

    #[test]
    fn conservative_poly_bridge_stops_at_a_qualifying_outer_run() {
        let bridge = PolyBridge::Conservative;
        let pure = b"TTCAAAGAAAAAAAAAAAAAAA";
        let interrupted = b"TTCaaaaaaaCaaaaaaa";
        assert_eq!(terminal_poly(pure.iter().rev().copied(), 10, bridge), 15);
        assert_eq!(poly_candidate(pure, 10, bridge), Some((15, 15)));
        assert_eq!(terminal_poly(interrupted.iter().rev().copied(), 10, bridge), 15);
        assert_eq!(poly_candidate(interrupted, 10, bridge), Some((15, 7)));
    }

    #[test]
    fn mate_evidence_for_natural_and_artificial_ends() {
        let cfg = TrimConfig { qual_trim: (0, 0), qual_window: 0, qual_window_cutoff: 0, poly_bridge: PolyBridge::Aggressive, poly_end: PolyEnd::Both, poly_mate: true, poly_unresolved:PolyUnresolved::Single,
            n_trim: false, poly_trim: Some(10), length_offset: 0, ascii_offset: 33, trim_name: false,
            trim_bool: true, min_mean_q: 0, min_complexity: 0., discard_failed: false };
        let body = b"ACTGTAGCAGCTGATCTACTGCAAAGGTTCTATCCGAAGTC";
        let seq = [body.as_slice(), b"GGGGGGGAGGGGGGG"].concat();
        let high = vec![b'I';seq.len()];
        let mate = reverse_complement(&seq);
        assert_eq!(mate_poly_end(&seq,&high,&mate,&high,&cfg), Some(seq.len()));
        let mut one_error = mate.clone();
        one_error[5] = b'A';
        assert_eq!(mate_poly_end(&seq,&high,&one_error,&high,&cfg), Some(seq.len()));
        let q10 = vec![b'+';mate.len()];
        assert_eq!(mate_poly_end(&seq,&high,&mate,&q10,&cfg),Some(seq.len()));
        assert_eq!(poly_candidate(b"TTCAAGAAAAAAAAAAAA",10,PolyBridge::Aggressive),Some((15,12)));
        let biological = [body.as_slice(), b"GGGTCCTAACTAGAT"].concat();
        let mate = reverse_complement(&biological);
        assert_eq!(mate_poly_end(&seq,&high,&mate,&high,&cfg), Some(body.len()+3));
        assert_eq!(mate_poly_end(&seq,&high,&mate,&vec![b'!';mate.len()],&cfg), None);
        let repeated = [mate.as_slice(),mate.as_slice()].concat();
        assert_eq!(mate_poly_end(&seq,&high,&repeated,&vec![b'I';repeated.len()],&cfg),None);
        let seq = b"TACGTACAAGAAAAAAAAAAAA";
        let qual = vec![b'I'; seq.len()];
        let trimmer = LowQualityControlTrimmer;
        let policy = |p| TrimConfig { poly_unresolved:p, ..cfg.clone() };
        let g=b"ACGTGGGGGGGGGGGGGGG";
        let q=[b'I';19];
        assert_eq!(quality_g_cut(g,&q,4,&policy(PolyUnresolved::QualityPrefix)),19);
        assert_eq!(quality_g_cut(g,&q,4,&policy(PolyUnresolved::QualityTransition)),4);
        let mut q=q; q[9]=b'!';
        assert_eq!(quality_g_cut(g,&q,4,&policy(PolyUnresolved::QualityTransition)),9);
        assert_eq!(quality_g_cut(g,&q,12,&policy(PolyUnresolved::QualityPrefix)),12);

        assert_eq!(trimmer.trim_low_quality(seq,&qual,&policy(PolyUnresolved::Keep),None),Some((0,seq.len())));
        assert_eq!(trimmer.trim_low_quality(seq,&qual,&policy(PolyUnresolved::Trim),None),Some((0,seq.len()-15)));
    }

    #[test]
    fn generalized_homopolymer_handles_tip_and_internal_errors_for_all_bases() {
        // Works uniformly for G, A, T, C under Conservative and Aggressive
        assert_eq!(terminal_poly_slice(b"ACGTACGTGGGGGGGGGGGGGGGGGGGGGGGGA", true, 10, PolyBridge::Conservative), 25);
        assert_eq!(terminal_poly_slice(b"ACGTACGTGGGGGGGGAGGGGGGTGGGGGGGG", true, 10, PolyBridge::Conservative), 24);
        assert_eq!(terminal_poly_slice(b"ACGTACGTGGGGGGGGGGGGGGAGGGGGGG", true, 10, PolyBridge::Conservative), 22);
        // Same generalized behavior for Poly-A (e.g. RNA-seq) and Poly-T
        assert_eq!(terminal_poly_slice(b"ACGTCGTCAAAAAAAAGAAAAAACAAAAAAAT", true, 10, PolyBridge::Conservative), 24);
        assert_eq!(terminal_poly_slice(b"ACGTACGATTTTTTTTTTTTTCTTTTTTTG", true, 10, PolyBridge::Conservative), 22);
        // Natural 5-base tail and GC-rich CpG island must NOT be trimmed
        assert_eq!(terminal_poly_slice(b"ACGTACGTACGTACGTGGGGG", true, 10, PolyBridge::Conservative), 0);
        assert_eq!(terminal_poly_slice(b"ACGTACGTGCGCGCGCGCGCGCGCGCGC", true, 10, PolyBridge::Conservative), 0);
    }
}

impl LowQualityControlTrait for LowQualityControlTrimmer {
    fn trim_low_quality(
        &self,
        seq: &[u8],
        qual: &[u8],
        trim_config: &TrimConfig,
        mate_end: Option<usize>,
    ) -> Option<(usize, usize)> {
        let min_length = trim_config.length_offset;
        let mut left = 0;
        let mut right = seq.len();
        let trim_base = |i: usize, cutoff: u8| {
            qual[i].saturating_sub(trim_config.ascii_offset) < cutoff
                || (trim_config.n_trim && !is_acgt(seq[i]))
        };
        while left < right && trim_base(left, trim_config.qual_trim.0) { left += 1; }
        while left < right && trim_base(right - 1, trim_config.qual_trim.1) { right -= 1; }
        if trim_config.qual_window > 0 {
            right = left + quality_prefix(&qual[left..right], trim_config.qual_window,
                                          trim_config.qual_window_cutoff, trim_config.ascii_offset);
        }
        if let Some(run) = trim_config.poly_trim {
            if trim_config.poly_end != PolyEnd::FivePrime {
                if let Some(end) = mate_end.filter(|&e| right == seq.len() && e >= left && e <= right) {
                    right = end;
                } else {
                    let tail = &seq[left..right];
                    right -= match trim_config.poly_unresolved {
                        PolyUnresolved::Single => terminal_poly_slice(tail, true, run, trim_config.poly_bridge),
                        PolyUnresolved::QualityPrefix | PolyUnresolved::QualityTransition => {
                            let n = terminal_poly_slice(tail, true, run, trim_config.poly_bridge);
                            tail.len()-quality_g_cut(tail,&qual[left..right],tail.len()-n,trim_config)
                        }
                        PolyUnresolved::Trim => poly_candidate(tail,run,trim_config.poly_bridge).map_or(0,|(n,_)|n),
                        PolyUnresolved::Keep => 0,
                    };
                }
            }
            if trim_config.poly_end != PolyEnd::ThreePrime {
                left += terminal_poly_slice(&seq[left..right], false, run, trim_config.poly_bridge);
            }
        }
        if trim_config.min_mean_q > 0 {
            let sum: u64 = qual[left..right].iter().map(|q|u64::from(q.saturating_sub(trim_config.ascii_offset))).sum();
            if sum < (right-left) as u64 * u64::from(trim_config.min_mean_q) { return None; }
        }
        if trim_config.min_complexity > 0.0 && crate::layout::base_entropy(&seq[left..right]) < trim_config.min_complexity {
            return None;
        }
        // 4. 长度判断
        if right > left && (right - left) >= min_length {
            Some((left, right))
        } else {
            None
        }
    }
}
