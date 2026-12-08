# SegPE

SegPE is a command-line tool written in Rust for FASTQ adapter trimming, homopolymer/quality filtering, and barcode demultiplexing for paired-end (PE) and single-end (SE) sequencing data.

---

## Features

- **5′ and 3′ adapter trimming**: Anchored 5′ adapter demultiplexing and 3′ adapter read-through trimming combining PE overlap inference, internal 3′ adapter scanning (including short inserts and adapter dimers), and post-poly-trim suffix checks.
- **Homopolymer and quality filtering**: Terminal `A/C/G/T` homopolymer trimming (`--poly-trim`, `--poly-end`, `--poly-bridge`, and optional mate-assisted `--poly-mate`), 5′/3′/window Phred trimming (`--qual-trim`, `--qual-truncate-window`), N-trimming, mean-quality, and dinucleotide complexity filters.
- **Sample-sheet demultiplexing (`segpe layout` and `segpe inspect`)**: Supports inline R1/R2 prefixes/suffixes, external I1/I2 (UDI) reads, multi-round degenerate alphabets, fixed-length R1 UMI extraction (`--r1-umi-length`, written to `umi.tsv`), poly-tail trimming (`--poly-trim`), and PE consensus merging (`--merge-pe`).
- **Quality-aware barcode rescue (`layout`)**: Word-isolated (`degree == 1`) Phred rescue (`--isolated-phred-rescue strict|acc`) for uniform `4..=10 nt` literal R1 prefixes, optional read-through self-training (`--auto-readthrough-adapter <SEQ|file:PATH>`), and unlabelled satellite promotion (`--auto-satellite`).
- **Compressed input and bounded memory**: Detects plain, gzip, BGZF (block-parallel inflation), bzip2, and zstd multi-member streams from magic bytes, with a configurable memory budget (`--max-mem`) and batch-independent output.
- **Optional hardware backends (`--device`)**: Runtime-dispatched x86_64 AVX2 / ARM64 NEON SIMD on CPU, plus optional NVIDIA CUDA, cross-platform `wgpu` (Vulkan / Metal / DX12), and native C++ CANN ACL NPU backends designed to match CPU results.

---

## Installation

SegPE requires a Rust toolchain (see `rust-version` in [`Cargo.toml`](Cargo.toml)) and a C compiler (`gcc`/`clang` on Linux, Xcode Command Line Tools on macOS, or MSVC Build Tools on Windows) for `mimalloc`. Compression codecs (gzip/BGZF, bzip2, zstd) are pure Rust. Additional build notes are in [`INSTALL`](INSTALL).

```bash
# Standard Release build (AVX2 / NEON selected automatically at runtime)
cargo build --release --locked

# Optional GPU backends
cargo build --release --locked --features cuda   # Native NVIDIA CUDA
cargo build --release --locked --features gpu    # wgpu (Vulkan / Metal / DX12)

# Optional native Ascend NPU ACL shared library (produces libsegpe_ascend_acl.so)
bash native/build_ascend_acl.sh

# Run unit tests and paired-end regression checks
cargo test --locked
python3 scripts/check_pe.py ./target/release/segpe /tmp/segpe_check
```

> **macOS (Apple Silicon)**: Build natively for `aarch64-apple-darwin` so NEON is enabled, and pass `--max-mem` explicitly.

---

## Quick Start

SegPE has two entry points:
- **`segpe`**: Classic FASTA-based 5′/3′ adapter trimming, demultiplexing, and PE merging.
- **`segpe layout`** (with **`segpe inspect`**): Sample-sheet demultiplexing for multi-segment, UDI, UMI, and Phred-rescued workflows.

### 1. Adapter Trimming, Demultiplexing, and PE Merging (`segpe`)

```bash
# Paired-end 3' adapter and poly-tail trimming
segpe --five-art-fa data/5_art.fa --three-art-fa data/3_art.fa --five-idx-fa data/idx.fa \
  --pe1-fastq data/R1.fq.gz --pe2-fastq data/R2.fq.gz \
  --seed-len 6 --error-tolerance 1 --poly-trim 10 --poly-end 3prime \
  --device auto -n 16 -o ./output-pe

# Paired-end with quality trimming and consensus merging
segpe --five-art-fa data/5_art.fa --three-art-fa data/3_art.fa --five-idx-fa data/idx.fa \
  --pe1-fastq data/R1.fq.gz --pe2-fastq data/R2.fq.gz \
  --merge-pe --qual-trim 8 --n-trim --poly-trim 6 --min-length 50 \
  -n 16 -o ./output-merged

# Single-end
segpe --five-art-fa data/5_art.fa --three-art-fa data/3_art.fa --five-idx-fa data/idx.fa \
  --pe1-fastq data/reads.fq.gz -n 16 -o ./output-se
```

### 2. Sample-Sheet Demultiplexing (`segpe layout` and `segpe inspect`)

`layout` reads two headerless, tab-separated files (`inputs.tsv` and `samples.tsv`). FASTQ paths in `inputs.tsv` are resolved relative to `inputs.tsv`.

**`inputs.tsv`** (`source<TAB>path<TAB>alphabet`, e.g. `R1`, `R2`, `I1`, `I2`, or `I2:rc`):

```tsv
R1	read1.fq.gz	IUPAC
R2	read2.fq.gz	IUPAC
I1	index1.fq.gz	IUPAC
I2	index2.fq.gz	IUPAC
```

**`samples.tsv`** (`sample<TAB>R1-prefix<TAB>R1-suffix<TAB>R2-prefix<TAB>R2-suffix<TAB>I1<TAB>I2`; `.` skips a field):

```tsv
sample_A	.	.	.	.	AACCGGTT	ACGTACGT
sample_B	.	.	.	.	TTGGCCAA	TGCATGCA
```

```bash
# Check barcode collisions before running
segpe inspect --inputs inputs.tsv --samples samples.tsv --errors 0

# Exact UDI demultiplexing (fast path for fixed-width 1–32 bp A/C/G/T indexes)
segpe layout --inputs inputs.tsv --samples samples.tsv --errors 0 -o output-udi

# Quality-gated UDI rescue (at most 1 mismatch per index at Phred <= 10; validate on controls)
segpe layout --inputs inputs.tsv --samples samples.tsv --errors 1 --udi-max-mismatch-q 10 -o output-udi-rescue

# Uniform 4–10 nt inline R1 barcodes + isolated Phred rescue + read-through anchor (literal or file:anchor.fa)
segpe layout --inputs inputs_SE.tsv --samples samples.tsv --errors 0 \
  --isolated-phred-rescue strict --auto-readthrough-adapter file:anchor.fa -o output-rt

# Inline barcodes + R1 UMI extraction + poly-tail trimming + PE merging
segpe layout --inputs inputs.tsv --samples samples.tsv --errors 0 \
  --r1-umi-length 8 --poly-trim 10 --merge-pe -o output-umi-pe
```

#### `layout` Barcode Rescue Modes

| Mode | CLI Flag | Summary |
|---|---|---|
| `exact` | `--errors 0` | Exact canonical barcode match only. |
| `strict` | `--isolated-phred-rescue strict` | Conservative control-free default (`tau=0.048, gamma=5.0`). Rescues 1-substitution reads only at panel-isolated (`degree == 1`) neighbors for uniform `4..=10 nt` literal R1 prefixes while blocking distance-2 bridge words. |
| `acc` | `--isolated-phred-rescue acc` | Higher-recall preset (`tau=0.010, gamma=0.0`) on `degree == 1` words; trades a higher unknown false-acceptance rate for recall. |
| Custom | `--isolated-phred-rescue TAU,GAMMA,MIN_ANCHOR` | User-chosen likelihood ratio (`TAU`), anchor-vs-mismatch margin (`GAMMA`), and anchor Phred floor (`MIN_ANCHOR`). |
| `auto-RT` | `--auto-readthrough-adapter <SEQ\|file:PATH>` | Self-trains 1-base substitution aliases from high-quality read-through copies adjacent to the 3′ adapter; falls back to `strict` when read-through reads are absent. |
| `auto-satellite` | `--auto-satellite` | Promotes high-confidence unlabelled `degree == 1` variant spikes; intended for wide-distance panels (`d_min >= 3`) without read-through. |
| Controls | `--directional-controls <TSV>` | Learns batch-confirmed 1-base substitution aliases from an external labelled control TSV (`sample<TAB>observed<TAB>qual`). |

> **Scope note**: `--isolated-phred-rescue` requires uniform literal `4..=10 nt` R1 prefixes. Mixed-length or longer panels are supported by standard `segpe layout` matching without `--isolated-phred-rescue`. Always validate rescue thresholds on controls matching your library and sequencing chemistry.

---

## Common Options and Output

### Key Options

| Option | Description |
|---|---|
| `-n` / `--threads` / `--thread` | Worker thread count for `segpe` (`layout` scores reads serially and can flush outputs in parallel). |
| `--error-tolerance` / `--errors` | Maximum edit or substitution distance allowed when matching adapters or barcodes. |
| `--poly-trim N`, `--poly-end`, `--poly-bridge` | Trim terminal `A/C/G/T` homopolymers of length `>= N` from `3prime`, `5prime`, or `both` ends (`off`, `conservative`, `aggressive`). |
| `--qual-trim Q` / `--trim-q Q` | Phred quality trimming (supports `5',3'` syntax such as `--qual-trim 0,20` and sliding-window `--qual-truncate-window W`). |
| `--min-length N` (`--minimum-length`) | Minimum retained insert length (defaults: `50` in `segpe`, `1` in `layout`; `0` truncates fully trimmed reads cleanly to 0 bp). |
| `--min-mean-q`, `--min-complexity`, `--discard-failed` | Filter by average Phred quality or dinucleotide entropy; `--discard-failed` omits failed templates from FASTQ. |
| `--merge-pe`, `--merge-error-percent`, `--merge-conservative` | Merge overlapping paired-end reads into consensus sequences (`*_merged.fastq`). |
| `--r1-umi-length N` (`layout`) | Extract a fixed-length R1 UMI immediately after the matched R1 prefix and record assigned templates in `umi.tsv`. |
| `--keep-inline-barcodes` (`layout`) | Keep matched R1/R2 inline barcodes (and UMI) in FASTQ while still applying payload QC. |
| `--ambiguous report\|separate\|unclassified` | Policy for tied barcode matches (`layout` writes tied assignments to `ambiguous`). |
| `--max-mem <MiB>` | Memory budget for reads in flight in `segpe`. |
| `--device auto\|cpu\|gpu\|cuda\|npu` | Execution backend for `segpe`. |

### Output Files

- **`segpe`**: Writes `{prefix}_{index-name}.fastq` (`_merged` for merged pairs, `unclassified` for unmatched reads; `--trim-name` appends trim coordinates). Use a fresh `--outdir` for each run.
- **`segpe layout`**: Requires a new `--outdir`. Writes `{sample}_R1.fastq`, `{sample}_R2.fastq`, `{sample}_merged.fastq` (when `--merge-pe` is enabled), `counts.tsv`, and `umi.tsv` (when `--r1-umi-length` is enabled).

---

## Hardware Acceleration (`--device`)

- **CPU SIMD (default)**: Start with `--device cpu` (or `--device auto`). For small-to-medium barcode panels (`M <= 256`), CPU AVX2/NEON lookup is typically faster end-to-end than offloading because of device transfer overhead.
- **CUDA / wgpu GPU**: Build with `--features cuda` (`--device cuda`) or `--features gpu` (`--device gpu`) for large-panel 5′ barcode matching (up to 32 A/C/G/T bases). Reads with damaged flanking sequences fall back to CPU.
- **Ascend NPU (`--device npu`)**: Build `libsegpe_ascend_acl.so` via `bash native/build_ascend_acl.sh`. SegPE loads it dynamically at runtime via `dlopen/dlsym` without a compile-time CANN dependency, and falls back to Python/ONNX or CPU when unavailable.

---

## Benchmarks

All timings below are single-machine measurements on specific test fixtures and depend on storage I/O, thread count, and panel size. We encourage timing on your own representative data before choosing threads or accelerator backends.

### 1. Cross-Platform End-to-End CPU Timings (v0.2.5)

Median wall-clock seconds across repeated runs using identical inputs and default exact settings:

| Platform | BMC PE 1T (100K pairs) | BMC SE 1T (100K reads) | 128-plex 1T (100K reads) | Real PE 250K (1T) | Real PE 250K (8T) | Real PE 250K (Full Cores) |
|---|---:|---:|---:|---:|---:|---:|
| Apple M5 (10c) | 0.0331 s (3,021 K/s) | 0.0465 s (2,151 K/s) | 0.0187 s (5,348 K/s) | 2.200 s | 0.474 s | 0.431 s (10T) |
| NVIDIA DGX Spark (Cortex-X925 20c) | 0.0343 s (2,915 K/s) | 0.0527 s (1,898 K/s) | 0.0551 s (1,815 K/s) | 2.657 s | 0.440 s | 0.295 s (20T) |
| Intel i9-13900KF (32T) | 0.0929 s (1,076 K/s) | 0.0910 s (1,099 K/s) | 0.1169 s (855 K/s) | 3.064 s | 0.853 s | 0.434 s (32T) |

### 2. Large-Panel Exact Kernel Latency (`N = 65,536, W = 16 bp, r = 1, Exact = YES`)

Median batch latency (ms) for exact Hamming nearest-neighbor matching with `d = 2` tie verification:

| Panel Size (`M`) | Ascend 910B2 NPU (ACL INT8 Cube) | NVIDIA RTX 4090 (CUDA) | DGX Spark GB10 (CUDA) | i9-13900KF CPU (FP32) |
|---:|---:|---:|---:|---:|
| 256 | 0.71 ms *(min 0.63 ms)* | 0.69 ms | 2.28 ms | 5.12 ms |
| 1,024 | 0.83 ms | 1.15 ms | 3.57 ms | 22.03 ms |
| 2,048 | 0.96 ms | 1.87 ms | 4.71 ms | 41.05 ms |
| 4,096 | 1.26 ms | 2.82 ms | 7.90 ms | 205.98 ms |
| 16,384 | 4.20 ms *(min 4.13 ms)* | 6.33 ms | 23.73 ms | 758.68 ms |

### 3. Adapter and Poly-G Trimming Checks on Public Paired-End Subsets

50,000 read pairs (100,000 ends) per dataset, `--min-length 0`, 4 CPU threads:

| Dataset | Metric | Raw | Cutadapt | fastp | SegPE 0.2.5 |
|---|---|---:|---:|---:|---:|
| `ERR1036368` (PE158) | 3′ TruSeq adapter (`adapter20`) | 39,173 | 2 | 10 *(97,840 ends kept)* | 0 *(100,000 ends kept)* |
| `ERR4695159` (PE150) | 3′ TruSeq adapter (`adapter20`) | 12,508 | 21 | 5 *(99,803 ends kept)* | 0 *(100,000 ends kept)* |
| `SRR24155174` (PE56) | 3′ poly-G tail (`G_tail10`) | 201 | 0 | 0 *(99,889 ends kept)* | 0 *(100,000 ends kept)* |

### 4. Single-End Barcode Rescue and Self-Training Checks

Single-core Linux runs with thresholds frozen on validation splits (`strict`: `tau=0.048, gamma=5.0`; `acc`: `tau=0.010, gamma=0.0`):

| Workload (Single-Core) | SegPE (`layout`) | Reference Tool | Notes |
|---|---|---|---|
| 100k gzip→FASTQ (`new_shifted`, control-free) | `strict`: 26.6 ms, W=34, FAR=1.33% | Pheniqs 2.1.0 PAMLD `strict`: 125.3 ms, W=66, FAR=1.41% | Lower runtime and fewer cross-sample wrong calls (`W`) |
| 300k gzip→FASTQ (`archive300k`, high-recall) | `acc`: 80.4 ms, W=232, FAR=6.09% | Pheniqs 2.1.0 PAMLD `acc`: 282.9 ms, W=2,842, FAR=8.40% | Distance-2 bridge masking keeps `W` bounded |
| 100k 3%-RT self-training (`new_shifted_rt`) | `auto-RT`: 57.7 ms, ACC=89.46%, FAR=3.79% | Bayexer default: 587.3 ms, ACC=82.57%, FAR=83.42% | Includes unknown rejection and `0% RT` fallback |
| 100k unseen `d_min>=3` panel (`heldout_panel_d3`, 0% RT) | `auto-satellite`: 40.2 ms, ACC=91.69%, W=0 | Pheniqs PAMLD `strict`: 121.3 ms, ACC=88.56%, W=0 | Bayexer exits on `0% RT` inputs |

---

## Documentation

- **User and Developer Guide (HTML, `v0.2.5` / `v0.2.4` / `v0.2.3`, ZH / EN)**: [`docs/developer-docs.html`](docs/developer-docs.html) *(download and open locally in a browser to use the in-page version/language switcher and inline SVG figures)*
- **Library layouts and sequencing rounds (Chinese)**: [`docs/library-layouts.zh.md`](docs/library-layouts.zh.md)
- **Barcode checks, caching, and cross-batch calibration (Chinese)**: [`docs/breeding-online.zh.md`](docs/breeding-online.zh.md)
- **Quality scoring and model comparison (Chinese)**: [`docs/quality-scoring.zh.md`](docs/quality-scoring.zh.md)
- **Protocol calibration and independent validation (Chinese)**: [`docs/protocol-calibration.zh.md`](docs/protocol-calibration.zh.md)
- **Application and spatial roadmaps (Chinese)**: [`docs/application-roadmap.zh.md`](docs/application-roadmap.zh.md), [`docs/spatial-roadmap.zh.md`](docs/spatial-roadmap.zh.md)
- **Historical benchmark notes**: [`docs/benchmarks/README.md`](docs/benchmarks/README.md)
- **Build and platform notes**: [`INSTALL`](INSTALL)
- **Online usage guide (Feishu, Chinese)**: https://zimablueai.feishu.cn/wiki/MFyEw1nmAi6W6BkHJOBcBCP3nLc

---

## Version

`0.2.5`

## License

Dual-licensed under either the [Apache License, Version 2.0](LICENSE) or the [MIT License](LICENSE) at your option. Unless you explicitly state otherwise, any contribution intentionally submitted for inclusion in this crate by you, as defined in the Apache-2.0 license, shall be dual licensed as above, without any additional terms or conditions.
