//! Block-parallel decompression for BGZF files.
//!
//! BGZF — what `bgzip` writes, and the container under BAM/VCF.gz/tabix — is a gzip
//! stream cut into independent members of at most 64 KiB, each carrying its own
//! compressed size in an `BC` extra subfield. That size field means member boundaries
//! can be found by walking the headers, without inflating anything, so the members can
//! then be inflated concurrently.
//!
//! Ordinary gzip has no such field: its members (usually just one) can only be located
//! by decompressing, which is why the generic path stays single-threaded per file.

use std::io::Read;
use std::sync::mpsc::{sync_channel, Receiver};
use std::sync::Arc;
use std::thread::{self, JoinHandle};

/// Byte offsets of every BGZF member, plus a final sentinel at end-of-file.
///
/// Returns `None` unless the whole file parses as a chain of BGZF members, so a plain
/// gzip file, a truncated file or one with trailing bytes falls back to the streaming
/// decoder rather than being read incorrectly.
pub fn block_offsets(data: &[u8]) -> Option<Vec<usize>> {
    let mut offsets: Vec<usize> = Vec::new();
    let mut p = 0usize;

    while p < data.len() {
        // Smallest legal member is the 28-byte EOF marker.
        if p + 18 > data.len() {
            return None;
        }
        if data[p] != 0x1f || data[p + 1] != 0x8b || data[p + 2] != 8 {
            return None;
        }
        if data[p + 3] & 0x04 == 0 {
            return None; // no FEXTRA, so not BGZF
        }
        let xlen = u16::from_le_bytes([data[p + 10], data[p + 11]]) as usize;
        let extra_start = p + 12;
        if extra_start + xlen > data.len() {
            return None;
        }
        let extra = &data[extra_start..extra_start + xlen];

        let mut bsize: Option<usize> = None;
        let mut q = 0usize;
        while q + 4 <= extra.len() {
            let slen = u16::from_le_bytes([extra[q + 2], extra[q + 3]]) as usize;
            if q + 4 + slen > extra.len() {
                break;
            }
            if extra[q] == b'B' && extra[q + 1] == b'C' && slen == 2 {
                // BSIZE is the total member size minus one.
                bsize = Some(u16::from_le_bytes([extra[q + 4], extra[q + 5]]) as usize + 1);
                break;
            }
            q += 4 + slen;
        }

        let size = bsize?;
        if size < 18 || p + size > data.len() {
            return None;
        }
        offsets.push(p);
        p += size;
    }

    if offsets.is_empty() {
        return None;
    }
    offsets.push(data.len());
    Some(offsets)
}

/// A `Read` over a BGZF file that inflates members on a pool of threads.
///
/// Member *i* is handed to worker `i % workers`, and the reader drains the workers
/// round-robin in the same order, so blocks reassemble in sequence without a reorder
/// buffer. Each worker's queue is bounded, which caps memory and applies backpressure
/// when the consumer falls behind.
pub struct BgzfReader {
    receivers: Vec<Receiver<std::io::Result<Vec<u8>>>>,
    handles: Vec<JoinHandle<()>>,
    next: usize,
    remaining: usize,
    cur: Vec<u8>,
    pos: usize,
}

impl BgzfReader {
    /// `data` is anything shareable that dereferences to the file's bytes — a memory
    /// map in production, a plain `Vec<u8>` in the tests.
    pub fn new<T>(data: Arc<T>, offsets: Vec<usize>, workers: usize) -> BgzfReader
    where
        T: AsRef<[u8]> + Send + Sync + 'static,
    {
        let n_blocks = offsets.len() - 1;
        let workers = workers.clamp(1, 8).min(n_blocks.max(1));
        let offsets = Arc::new(offsets);

        let mut receivers = Vec::with_capacity(workers);
        let mut handles = Vec::with_capacity(workers);
        for w in 0..workers {
            let (tx, rx) = sync_channel::<std::io::Result<Vec<u8>>>(4);
            let data = Arc::clone(&data);
            let offsets = Arc::clone(&offsets);
            receivers.push(rx);
            handles.push(thread::spawn(move || {
                let bytes = data.as_ref().as_ref();
                let mut i = w;
                let mut buf = Vec::with_capacity(1 << 16);
                while i < n_blocks {
                    let member = &bytes[offsets[i]..offsets[i + 1]];
                    buf.clear();
                    let res = flate2::read::GzDecoder::new(member)
                        .read_to_end(&mut buf)
                        .map(|_| std::mem::take(&mut buf));
                    if tx.send(res).is_err() {
                        return; // consumer went away
                    }
                    buf = Vec::with_capacity(1 << 16);
                    i += workers;
                }
            }));
        }

        BgzfReader {
            receivers,
            handles,
            next: 0,
            remaining: n_blocks,
            cur: Vec::new(),
            pos: 0,
        }
    }
}

impl Read for BgzfReader {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        loop {
            if self.pos < self.cur.len() {
                let n = (self.cur.len() - self.pos).min(out.len());
                out[..n].copy_from_slice(&self.cur[self.pos..self.pos + n]);
                self.pos += n;
                return Ok(n);
            }
            if self.remaining == 0 {
                return Ok(0);
            }
            let w = self.next % self.receivers.len();
            self.next += 1;
            self.remaining -= 1;
            match self.receivers[w].recv() {
                Ok(Ok(block)) => {
                    self.cur = block;
                    self.pos = 0;
                    // The BGZF EOF marker inflates to nothing; keep going.
                }
                Ok(Err(e)) => return Err(e),
                Err(_) => {
                    return Err(std::io::Error::other(
                        "BGZF decoder thread stopped before the end of the file",
                    ))
                }
            }
        }
    }
}

impl Drop for BgzfReader {
    fn drop(&mut self) {
        // Dropping the receivers makes the workers' sends fail, so they exit.
        self.receivers.clear();
        for h in self.handles.drain(..) {
            let _ = h.join();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    /// Build a BGZF stream by hand: gzip members carrying the `BC` extra subfield.
    fn make_bgzf(chunks: &[&[u8]]) -> Vec<u8> {
        let mut out = Vec::new();
        for chunk in chunks {
            let mut deflated = Vec::new();
            {
                let mut e = flate2::write::DeflateEncoder::new(
                    &mut deflated,
                    flate2::Compression::fast(),
                );
                e.write_all(chunk).unwrap();
                e.finish().unwrap();
            }
            let bsize = 12 + 6 + deflated.len() + 8; // header + extra + payload + trailer
            out.extend_from_slice(&[0x1f, 0x8b, 8, 0x04, 0, 0, 0, 0, 0, 0xff]);
            out.extend_from_slice(&(6u16).to_le_bytes()); // XLEN
            out.extend_from_slice(b"BC");
            out.extend_from_slice(&(2u16).to_le_bytes());
            out.extend_from_slice(&((bsize - 1) as u16).to_le_bytes());
            out.extend_from_slice(&deflated);
            let mut crc = flate2::Crc::new();
            crc.update(chunk);
            out.extend_from_slice(&crc.sum().to_le_bytes());
            out.extend_from_slice(&(chunk.len() as u32).to_le_bytes());
        }
        out
    }

    #[test]
    fn finds_every_member() {
        let data = make_bgzf(&[b"hello ", b"bgzf ", b"world"]);
        let offs = block_offsets(&data).expect("should parse");
        assert_eq!(offs.len(), 4); // three members plus the end sentinel
        assert_eq!(*offs.last().unwrap(), data.len());
    }

    #[test]
    fn rejects_non_bgzf() {
        // plain gzip has no BC subfield
        let mut plain = Vec::new();
        let mut e = flate2::write::GzEncoder::new(&mut plain, flate2::Compression::fast());
        e.write_all(b"not bgzf").unwrap();
        e.finish().unwrap();
        assert!(block_offsets(&plain).is_none());

        assert!(block_offsets(b"").is_none());
        assert!(block_offsets(b"random bytes that are not gzip at all").is_none());

        // a truncated final member must not be accepted
        let mut data = make_bgzf(&[b"aaaa", b"bbbb"]);
        data.truncate(data.len() - 5);
        assert!(block_offsets(&data).is_none());
    }

    #[test]
    fn round_trips_through_the_parallel_reader() {
        use std::io::Read as _;
        let chunks: Vec<Vec<u8>> = (0..64)
            .map(|i| format!("block {} payload {}\n", i, "x".repeat(i * 7)).into_bytes())
            .collect();
        let refs: Vec<&[u8]> = chunks.iter().map(|c| c.as_slice()).collect();
        let data = make_bgzf(&refs);
        let expect: Vec<u8> = chunks.concat();
        let offs = block_offsets(&data).unwrap();
        let shared = Arc::new(data);

        // Worker count must not change the bytes, only who inflates what.
        for workers in [1usize, 2, 3, 8, 16] {
            let mut r = BgzfReader::new(Arc::clone(&shared), offs.clone(), workers);
            let mut got = Vec::new();
            r.read_to_end(&mut got).unwrap();
            assert_eq!(got, expect, "workers={}", workers);
        }
    }

    #[test]
    fn handles_an_empty_trailing_member() {
        use std::io::Read as _;
        // The 28-byte BGZF EOF marker inflates to nothing and must not end the stream
        // early or be mistaken for a short read.
        let data = make_bgzf(&[b"payload", b""]);
        let offs = block_offsets(&data).unwrap();
        let shared = Arc::new(data);
        let mut r = BgzfReader::new(shared, offs, 4);
        let mut got = Vec::new();
        r.read_to_end(&mut got).unwrap();
        assert_eq!(got, b"payload");
    }
}
