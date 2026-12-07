# SegPE

A fast program for classifying and separating paired-end (PE) and single-end (SE) FASTQ
after removing adapters via adapter-index sequences.

## What it does

- **Anchored 5' adapter demultiplexing.** SegPE indexes adapter sequences and their allowed substitutions for fast lookup. When the 5' adapters share the same flanking sequences, it can identify the barcode position from the index FASTA.

- **3' adapter trimming** with an indel-tolerant fallback (banded edit distance).
- **Index-sequence rescan** inside the located adapter region, error tolerant.
- **PE merging** for pairs that read through into each other.
- **Quality control** — low-quality, N/non-ACGT and poly-A/C/G/T end trimming.
- **Compressed input** — plain, gzip, bzip2 and zstd, detected from magic bytes and read
  as multi-member/multi-frame streams. **BGZF** (what `bgzip` writes) is recognised from
  its per-member size field and inflated block-parallel, which brings compressed input
  to within a hair of plain-file speed.
- Multi-threaded, SIMD-accelerated (AVX2 / NEON), with a bounded memory budget.
- **Sample sheets.** Combine barcodes from R1, R2, I1 and I2, or read synchronized FASTQ from multiple sequencing rounds. Use `segpe inspect` to check which samples are distinguishable with the available reads.

### What changed in 0.2.4

- Trim homopolymers only at the 3′ end with `--poly-trim 10 --poly-end 3prime`. Use `5prime` for the other end or `both` for the default. Mate evidence applies to the 3′ end.
- Add `--poly-bridge conservative` to cross one substituted base only when the uninterrupted outer run is shorter than the minimum. When the outer run meets the minimum, trimming stops at the interruption. `--poly-bridge aggressive` preserves the behavior of `--poly-interrupted`. Choose the threshold using controls from the same library.
- `--qual-trim 20` uses Q20 at both ends. Use `--qual-trim 0,20` to trim only the 3′ end. Add `--qual-truncate-window 4` to cut at the first low-quality base in the first failing window. The window uses the 3′ cutoff unless you set `--qual-truncate-q` explicitly. For window-only trimming, use `--qual-truncate-window 4 --qual-truncate-q 20`. `--qual-window` remains an alias.

- Use `--min-length N` for the minimum retained length in either command. The adapter command defaults to 50 bases and `layout` defaults to 1. In the adapter command, `--length-offset` still works.
- Use `--poly-3prime-fallback single-read` for the standard 3′ trimming rule when mate evidence is unavailable. The previous spelling `--poly-unresolved single` still works. An explicitly supplied R2 must exist. Merging requires paired input and `--merge-error-percent` requires merging to be enabled.

- `--threads N` sets the adapter command worker count. Existing `-n`, `--num-threads` and fastp-style `--thread` are accepted. Both commands accept Cutadapt-style `--minimum-length` as an alias for `--min-length`.
- For literal 8-base R1 prefix panels in `layout`, `--isolated-phred-rescue strict` (or `acc`, or `TAU,GAMMA,MIN_ANCHOR`) rescues single-substitution reads at word-isolated (`degree == 1`) neighbors using all eight Phred qualities while rejecting ambiguous distance-2 bridge words. Add `--directional-controls controls.tsv` to learn batch-confirmed 1-base aliases from labelled controls, `--auto-readthrough-adapter <ADAPTER>` to self-train directional aliases from 3′ adapter read-through copies in R1 without external controls, or `--auto-satellite` to promote high-confidence unlabelled `degree == 1` variant spikes:

```bash
# Control-free word-isolated Phred rescue (recommended default)
segpe layout --inputs inputs.tsv --samples samples.tsv --errors 0 \
    --isolated-phred-rescue strict -o assigned

# Zero-control read-through self-training (falls back cleanly to strict if 0% RT)
segpe layout --inputs inputs.tsv --samples samples.tsv --errors 0 \
    --isolated-phred-rescue strict --auto-readthrough-adapter AGATCGGAAGAGC -o assigned_rt
```

  **Mode and term glossary (0.2.4 `layout`):**

  | Mode / Term | CLI Flag | What it means & when to use it |
  |---|---|---|
  | `strict` | `--isolated-phred-rescue strict` | **Conservative default (`tau=0.048, gamma=5.0, min_anchor=0`).** Rescues 1-substitution reads only at *panel-isolated* (`deg==1`) words using all 8 Phred scores, blocking distance-2 bridge words (words at Hamming distance 1 from ≥2 barcodes). Keeps cross-sample misclassification (`W`) and unknown false acceptance (`FAR`) tightly bounded (~1.3% FAR) without needing any control TSV. |
  | `acc` | `--isolated-phred-rescue acc` | **High-recall preset (`tau=0.010, gamma=0.0, min_anchor=0`).** Relaxes the Phred cutoff on `deg==1` words to maximize overall template accuracy while still masking distance-2 bridge words (holding `W` 12× lower than Pheniqs PAMLD `acc`). Suitable when higher recall is preferred over a ~6% unknown FAR. |
  | `TAU,GAMMA,MIN_ANCHOR` | `--isolated-phred-rescue TAU,GAMMA,MIN_ANCHOR` | **Custom operating point.** `TAU` is the minimum quality-weighted mismatch likelihood ratio; `GAMMA` is the minimum anchor-vs-mismatch quality margin; `MIN_ANCHOR` is the minimum Phred score required on the 7 matching bases. |
  | `auto-RT` | `--auto-readthrough-adapter <SEQ>` | **Zero-control read-through self-training.** Scans R1 for fragments that read through into the 3′ adapter `<SEQ>`, extracts high-quality barcode copies to learn batch-specific 1-base substitution aliases (Wilson lower-bound + 1-edit chimera guard), and runs a 2nd pass with unknown rejection. Automatically falls back to `strict` when read-through fragments are absent (`0% RT`). |
  | `auto-satellite` | `--auto-satellite` | **Zero-control unlabelled satellite self-training.** Promotes high-confidence `deg==1` variant spikes without external controls or read-through; best for wide-distance panels (`d_min ≥ 3`) with `0% RT`. Falls back cleanly to `strict` on dense `d_min = 2` panels. |
  | `directional-controls` | `--directional-controls <TSV>` | **Control-guided directional aliases.** Learns batch-confirmed 1-base substitution aliases from an external labelled control TSV (`sample<TAB>observed_barcode<TAB>quality`) from the same run/chemistry. |
  | `exact` | `--errors 0` | **Exact-match baseline.** Accepts only exact canonical barcode matches; zero error correction. |
  | `confirmed` | SegPE 0.2.4 baseline (without Phred rescue) | **Prior confirmed-alias baseline.** Exact lookup plus optional batch-confirmed directional control table (`--directional-controls`), without `deg==1` continuous Phred rescue. Without controls (`confirmed (no ctrl)`), it behaves as exact + basic quality check. |
  | `prev MLP` | Legacy fixed-panel baseline | **Previous fixed 24-plex MLP model.** Trained offline on a single 24-sample panel; cannot run on unseen panels and suffers high cross-sample misclassification (`W`) under directional chemistry drift. |
  | `PAMLD strict` / `PAMLD acc` | `pheniqs mux` (competitor) | Validation-matched operating points of Pheniqs 2.1.0 PAMLD used in benchmarks (`strict`: `noise=0.80, conf=0.99`; `acc`: `noise=0.20, conf=0.80`). |
  | `Bayexer default` / `tuned` | `bayexer.pl` (competitor) | Read-through Naive Bayes Perl classifier (`default`: `-c 0.95 -l 20`; `tuned`: `-c 0.99 -l 50`, or `-l 2` on 1k T7). Lacks an unknown/noise class and exits on `0% RT` data. |

- See the [User and Developer Guide](docs/developer-0.2.4.html) (BMC / Oxford Bioinformatics publication style, ZH/EN) for worked examples, validation-frozen parameter selection, embedded SVG/300-DPI PNG benchmark figures, and source-level algorithm and architecture comparisons.

### What changed in 0.2.3 (development)

- **Exact dual-index lookup.** `layout --errors 0` automatically uses a direct lookup for eligible fixed-length I1/I2 panels. The full index pair must occur in the sample sheet; two individually valid indexes do not make an unlisted pair valid.
- **Opt-in UDI rescue with index qualities.** `--udi-max-mismatch-q Q` allows at most one substitution per index, only at Phred ≤ Q and only when both indexes independently identify the same sample. Start with exact matching and validate rescue on held-out controls before using it in production.
- **Keep inline sample barcodes.** `layout --keep-inline-barcodes` demultiplexes without removing the matched R1/R2 prefix or suffix from the output. Use it when downstream tools still need the original inline segment and its quality values.
- **Paired-end readthrough fixes.** The adapter command can use an informative mate overlap to avoid clipping adapter-like sequence inside the insert and better handle short adapter tails and certain two-base inserts. Supply the observed 3′ adapter sequences and validate on known short-insert and no-trim controls. Enable `--merge-pe` only if the downstream workflow wants merged reads.
- **Paired FASTQ output.** In multi-threaded runs, mates in the two output files for a sample are now written in the same order. The order of whole batches can still differ between runs.
- **Mate overlap.** Merging checks that the overlap has enough informative bases and protects a merged template from a second standalone 3′ adapter trim. For noisy data, `--merge-pe --merge-error-percent 5` permits additional mismatches proportional to the overlap length. Check both true merges and accidental merges before enabling it.
- **Optional tail trimming.** Add `--poly-interrupted` to `--poly-trim N` for terminal homopolymers interrupted by one substituted base. Genuine homopolymers can look identical. With `--qual-trim Q`, the optional `--qual-window W` also examines internal windows, so a low-quality stretch can cause high-quality sequence downstream to be discarded.
- **Mate-supported poly trimming.** For unmerged paired reads, add `--poly-mate` to `--poly-trim N`. SegPE checks the 36 bases upstream of a candidate for a unique overlap, then weights agreement and disagreement with the opposite mate by its Phred scores. Strong support can protect a natural 3′ tail. Add `--poly-interrupted` to consider one substitution. When the origin is unresolved, `--poly-3prime-fallback single-read` (default) applies the single-read rule, `trim` removes the entire candidate, and `keep` retains it. `keep` requires `--poly-mate`; `trim` can also be used with single-end input. These policies apply to the 3′ end.
- **Protocol-specific barcode correction.** In `layout`, `--substitution-window W` restricts a group of substitutions to a window of W cycles in one barcode segment. Use it only for a validated burst-error profile. For fixed-width inline barcodes with a reproducible rise in quality at the insert, `--indels --errors 2 --boundary-quality-gap 10` requires a unique supported boundary. Uniform qualities provide no boundary evidence in this mode.
- For paired 5′ inline barcodes with a reliable R1 anchor, `layout --r2-substitution-masks masks.txt` accepts a sample only when R1 matches exactly and a single registered R2 is compatible with the observed substitutions. Each line describes one allowed R2 pattern from 5′ to 3′. For an eight-base barcode, `00000000` allows an exact match and `01110000` allows substitutions at cycles 2–4 together. Include the all-zero line and validate the other patterns on independent controls from the same protocol. Unlisted patterns can lose genuine reads.
- Add `--r2-mask-reject-unused` when an R2 compatible with a different registered R1 also counts as evidence of an unregistered pair. The stricter rule can reject genuine reads that are indistinguishable from unused combinations.
- For fixed paired 5′ barcodes with calibrated Phred scores, `layout --paired-index-odds 256` compares the winning sample with all competing samples and background combinations, including a foreign barcode on either or both ends. The model gives equal prior mass to registered samples collectively and the background collectively. Set the threshold with independent controls that include your expected unknowns. An odds threshold does not specify a false-acceptance rate.
- For a recurrent deletion confirmed by library controls, `layout --r1-barcode-deletion 4:2` tests both the intact R1 prefix and its sequence after deleting two bases starting at reference cycle 4. It trims only a uniquely supported boundary. Add `--boundary-quality-gap 10` when the protocol also supplies a validated quality increase from barcode to insert. The quality evidence can distinguish two otherwise compatible lengths. Alternatively, pass a control file to the same option, e.g. `--r1-barcode-deletion controls.tsv`. Each tab-separated row contains the expected barcode and the observed barcode (uppercase A/C/G/T, without a header). The observed boundary must be known independently. Use controls from the same library preparation with the same reference barcode length. Intact controls are accepted alongside deletion controls. If the observations cannot establish one common deletion unambiguously, SegPE reports an error before processing reads.

#### Paired barcode calibration

For fixed R1/R2 inline prefixes, `layout --paired-index-odds` can use a profile
fitted on independent controls from the same library preparation and sequencing
conditions. SegPE learns substitution probabilities for each end and Phred score,
and base frequencies for foreign barcodes. It keeps the nominal model where the
controls give insufficient evidence for a change.

```sh
python scripts/learn_paired_odds_profile.py controls.tsv.gz paired.profile
segpe layout --inputs inputs.tsv --samples samples.tsv --paired-index-odds 4 --paired-odds-profile paired.profile -o classified
```

The fitting script uses Python 3 and its standard library. Supply a tab-separated
file (plain or gzip) with the header below and one row per control barcode end.
Both R1 and R2 need known and foreign examples. `reference` is the independently
known barcode before sequencing, including the true external barcode for a
foreign end. `observed` is the sequenced barcode and `quality` is its Phred+33
string. All three fields must have the same length. A foreign end can be paired
with a known end. Use independent libraries or read sets for evaluation.

```text
end	role	reference	observed	quality
R1	known	ACGTTGCA	ACGTCGCA	III5IIII
R2	foreign	GTACCTGA	GTACCTGA	IIIIIIII
```

The two rows illustrate the format. Fit once, then reuse the profile with Rust
`layout`. The odds value of 4 is an example operating point. Measure known
recall and unknown acceptance on your own controls before selecting it.

#### Experimental quality policies for long G tails

For paired-end QC with `--poly-trim 10 --poly-interrupted --poly-mate`, select
one of the following policies with the `--poly-3prime-fallback` option.

| Policy | Handling of the unresolved 3′ G tail |
|---|---|
| `single` (default) | Apply the existing single-read trimming rule. |
| `quality-prefix` | Preserve the consecutive Q20-or-higher bases at the start of a qualifying terminal G run. This can retain an entire high-quality artificial tail. |
| `quality-transition` | Preserve that prefix only when a base below Q20 occurs inside the run. An entirely high-quality unresolved tail follows the existing rule. |

Both quality policies use mate evidence first and apply only to a terminal G
run meeting the configured minimum length. On SRR9091899 they preserved more
independently supported G bases; the prefix policy also retained more artificial
sequence in controls lacking mate coverage. Use known natural and artificial
tails to evaluate the tradeoff.

**Threading.** The main preprocessing command uses `--num-threads` for compute
workers and has separate reader and writer threads. Choose a worker count by
timing representative input on the intended storage. The `layout` barcode
classifier currently scores reads serially and can flush multiple outputs in
parallel. It does not automatically select a worker count from measured I/O.

### What changed in 0.2.2

- **Paired-end readthrough.** SegPE checks the overlap between the two mates to locate the insert boundary. This helps trim very short adapter remnants and merge fully overlapping reads.
- **Barcode correction.** The layout decoder can use base qualities, substitution counts learned from labelled controls, and observed background barcodes to score competing samples. An independent index can confirm an assignment. Negative controls can calibrate the acceptance threshold to a target unknown false acceptance rate.
- **Across sequencing runs.** Update a calibration snapshot with a labelled batch, evaluate it on a held-out batch, then load the selected model for the next run. Within a run, `--online-cache` reuses previous decisions. Adapter-trimming settings are supplied by the user.

## Install

```bash
# install Rust
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
# or update; SegPE needs the toolchain named in Cargo.toml's rust-version
rustup update stable

# From the extracted source directory
cargo build --release --locked
```

There are no feature flags to pick per CPU — AVX2 and NEON kernels are chosen at runtime.

A C compiler is needed, because mimalloc compiles its own C sources: `gcc`/`clang` on
Linux, `xcode-select --install` on macOS, the MSVC build tools on Windows. Nothing else
does — gzip, bzip2 and zstd all use pure-Rust backends, and cmake is not involved.

On Apple Silicon, build natively for `aarch64-apple-darwin` (an x86-64 build under
Rosetta loses the vector path) and pass `--max-mem` explicitly, since the
available-memory query is implemented for Linux and Windows only. See INSTALL section
0x03.

The source archive builds `target/release/segpe` on Linux and macOS, or `target/release/segpe.exe` on Windows. Add the release directory to your PATH to use the commands below.

### Optional GPU backend

```bash
cargo build --release --locked --features gpu    # wgpu
cargo build --release --locked --features cuda   # native NVIDIA CUDA
```

wgpu supports Vulkan on Linux and Windows, DX12 on Windows, and Metal on macOS. Choose the backend at runtime with `--device`. See [Do I want the GPU?](#do-i-want-the-gpu).

## Usage

Prepare separate FASTA files for the 5' adapters, 3' adapters and sample indexes. Write the adapter sequences in the orientation in which they appear in the reads. In the examples below, the 5' index is on R1. Set `--idx-loc 2` to look on R2, or `--idx-loc 3` to look on both mates.

```bash
# paired-end
RUST_LOG=INFO segpe --five-art-fa data/5_art.fa --three-art-fa data/3_art.fa \
    --five-idx-fa data/idx.fa \
    --pe1-fastq data/read1.fq.gz --pe2-fastq data/read2.fq.gz \
    -n 16 -o ./output-pe

# single-end
RUST_LOG=INFO segpe --five-art-fa data/5_art.fa --three-art-fa data/3_art.fa \
    --five-idx-fa data/idx.fa --pe1-fastq data/reads.fastq \
    -n 16 -o ./output-se

# with quality control and PE merging
RUST_LOG=INFO segpe --five-art-fa data/5_art.fa --three-art-fa data/3_art.fa \
    --five-idx-fa data/idx.fa \
    --pe1-fastq data/read1.fq.gz --pe2-fastq data/read2.fq.gz \
    --merge-pe --qual-trim 8 --n-trim --poly-trim 6 --min-length 50 \
    -n 16 -o ./output-merged
```

Run `segpe --help` for the full option list.

| Option | Meaning |
|---|---|
| `--error-tolerance` | Maximum number of edits allowed when matching an adapter. For adapters with shared flanking sequences, the distance between sample barcodes also limits barcode correction. |
| `--five-index-start 7` | Set the first barcode base to position 7 in the 5' adapter (counting from 1). SegPE takes the barcode length from the index FASTA. |
| `--index-errors` | Set the allowed barcode errors within the adapter's total error budget. Increasing this value may assign an unknown barcode to a nearby sample. |
| `--barcode-pairs pairs.tsv` | Match both ends of the same read. Supply both index FASTAs, including `--three-idx-fa`, and list one allowed combination per line: 5' index ID, 3' index ID and sample name, separated by tabs. |
| `--ambiguous` | Choose how to handle equally good matches to different sample indexes. See [Ambiguous demultiplexing](#ambiguous-demultiplexing). |
| `--min-mean-q`, `--min-complexity` | Filter the retained insert by average Phred quality or dinucleotide entropy. Use `--discard-failed` to omit templates that fail filtering. |
| `--max-mem` | Set the memory budget for reads in flight, in MiB. SegPE adjusts the queue depth and block size to fit. |
| `--device` | Select `auto`, `cpu`, `gpu` (wgpu), `cuda`, or `npu` for the adapter command. |

### Sample barcodes in R1, R2, I1 or I2

Use `segpe layout` when identifying a sample requires several read segments or separate index reads. It reads two tab-separated files without headers. FASTQ paths are relative to the directory containing `inputs.tsv`.

**inputs.tsv** lists the read source, FASTQ path and observed alphabet. For example, a single-end run with two index reads uses three rows:

```tsv
R1	reads.fastq	IUPAC
I1	index1.fastq	IUPAC
I2	index2.fastq	IUPAC
```

**samples.tsv** lists the sample name, R1 prefix, R1 suffix, R2 prefix, R2 suffix, I1 and I2, in that order. A dot skips a field. Here both samples have the same I1 barcode, so the I2 read determines which sample receives the read:

```tsv
sample_A	.	.	.	.	ACGT	GCTA
sample_B	.	.	.	.	ACGT	TAGC
```

```bash
segpe inspect --inputs inputs.tsv --samples samples.tsv --errors 1
segpe layout --inputs inputs.tsv --samples samples.tsv --errors 1 -o output-indexed
```

**Library and sequencing support.** HyperSeq uses the inline barcode and primer layout declared in the sample sheet. CygnusBio base-called FASTQ can be processed in one round or as synchronized degenerate rounds. For EM-seq or bisulfite libraries, supply the adapter sequences actually observed in FASTQ. Adapter trimming is supported at the sequence level; kit-specific validation and downstream methylation calling are separate. Registered I1/I2 pairs support UDI demultiplexing, and a fixed-length R1 UMI can be extracted to `umi.tsv`. See the [User and Developer Guide](docs/developer-0.2.4.html#methods).

#### Recommended: exact UDI first, rescue only after validation

For PE, add a row such as `R2<TAB>read2.fastq<TAB>IUPAC` to `inputs.tsv` (use literal tabs). If the sequencer exports I2 reverse-complemented relative to the sample sheet, declare the source as `I2:rc` after checking against known controls. Start with:

```bash
segpe inspect --inputs inputs.tsv --samples samples.tsv --errors 0
segpe layout --inputs inputs.tsv --samples samples.tsv --errors 0 -o output-udi-exact
```

The exact fast path applies to fixed-width A/C/G/T indexes (1–32 bases per end), without inline sample segments, indels or an explicit online cache. The sample sheet above demonstrates dual-index matching but **is not a UDI rescue panel**: it reuses I1. For rescue, each end must identify a unique row. For example:

```tsv
sample_A	.	.	.	.	AACCGGTT	ACGTACGT
sample_B	.	.	.	.	TTGGCCAA	TGCATGCA
```

When index FASTQs carry native Phred+33 scores, compare exact matching with this conservative starting configuration in a new directory:

```bash
segpe layout --inputs inputs.tsv --samples udi.tsv --errors 1 --udi-max-mismatch-q 10 -o output-udi-rescue
```

`--errors 1` allows one correction across the pair; `--errors 2` allows one on each end, never two on one end. Non-ACGT, wrong-length, ambiguous and discordant indexes are not rescued. Check `counts.tsv` and score per-read assignments on independently labelled known and unknown controls. Low-quality unknowns can still be accepted. Do not use synthetic or missing index quality as evidence for rescue.

#### Recommended: preserve inline barcodes when downstream needs them

Use a sample sheet describing the intended inline sample prefix/suffix and retain it only when another tool needs it (for example, a spatial pipeline consuming the original barcode segment):

```bash
segpe layout --inputs inputs.tsv --samples inline-samples.tsv --errors 0 --keep-inline-barcodes -o output-inline
```

Without this flag, assigned inline segments are removed. With it, matched R1/R2 inline segments and their qualities remain in output; length, mean quality and complexity filters still inspect only the payload. Do not combine it with `--trim-q`. Output still follows declared orientation and multi-round decoding, so this is not a byte-for-byte passthrough mode. It does not infer spatial coordinates or deduplicate UMIs. Use the separate R1 UMI option to extract a declared tag.

`inspect` checks the declared barcodes for possible collisions. In `layout`, the error allowance applies to all required segments combined. Add `--indels` to allow insertions and deletions. Omit `--samples` to run quality control alone, for example with `--trim-q 15 --min-length 30`. For repeated barcode observations, `--online-cache` can reuse decisions within a run.

**Per-barcode correction radius.** For fixed-length A/C/G/T barcodes at the start of R1, use `segpe layout --errors 1 --local-radius` with your input and sample sheets. SegPE allows a substitution for a barcode whose Hamming distance to every other sample’s barcode is at least three. Closely spaced barcodes require an exact match. This lets an isolated barcode retain its correction radius when other samples share a close pair. A near match from an unknown source can still enter a sample. Include nearby unknowns when validating thresholds and use `--quality-odds` and `--neighbor-odds` if quality evidence is available.

**Recurrent barcode errors.** For a fixed-length A/C/G/T barcode at the start of R1, SegPE can assign a recurring one-base substitution by exact lookup. Train on two or more independently labelled control batches from the same library protocol and sequencing chemistry. Each control TSV contains the true sample name (or `UNKNOWN`), observed barcode and Phred+33 quality. Include nearby unknown barcodes at a representative frequency. An observation must meet the minimum support and Wilson lower confidence bound for the same sample in every control batch.

```sh
python scripts/learn_barcode_aliases.py --panel barcodes.tsv --controls plate1.tsv plate2.tsv --cohort library-A/chemistry-A/R1 --min-precision 0.85 --out aliases.tsv
segpe layout --inputs inputs.tsv --samples samples.tsv --barcode-aliases aliases.tsv --alias-cohort library-A/chemistry-A/R1 -o results
```

`barcodes.tsv` has two tab-separated columns, sample and barcode. The Rust classifier checks the panel and cohort, then looks up each canonical or accepted observed barcode. By default other observations are rejected. To evaluate a further substitution against the expanded reference using Phred qualities, add `--errors 1 --quality-odds 64`. This can admit reads two substitutions from the original barcode. The training cutoff describes control data. Measure both correct recovery and unknown acceptance on an independent batch and revalidate the table when the protocol or chemistry changes.

**HyperSeq library preparation.** Enter the sample barcode and adjacent primer sequences from the library design in the corresponding prefix or suffix columns of `samples.tsv`. Use the primer orientation observed in the FASTQ.

**CygnusBio sequencing.** Enter one row in `inputs.tsv` per base-called FASTQ and sequencing round. Specify the symbols used by that round, for example `M=AC,K=GT` if that is how the FASTQ was exported. SegPE can use a single round or combine observations from the same molecule at the same base positions across multiple rounds. See the [library and sequencing guide](docs/library-layouts.zh.md) for examples.

**Experimental Phred scoring.** On this development branch, add `--quality-odds 64` to `segpe layout --errors 1` to use base qualities when comparing non-exact substitution matches. Choose the threshold on independently labelled controls that include nearby unknown barcodes. Exact matches keep their existing behavior. The model supports fixed-length segments and four-base observations; see [scoring, limitations, and the model comparison](docs/quality-scoring.zh.md).

**Training on library and sequencing controls.** Learn position-specific substitutions from independently labelled reads, export the counts with `learn_panel.py export`, and load them in Rust with `--quality-model` and `--quality-cohort`. The optional `--neighbor-odds` threshold tests a competing barcode one substitution away. See [input formats, training and independent validation](docs/protocol-calibration.zh.md).

## Benchmarks

**SegPE on different machines.** The original v0.2 benchmark used 2.5 million read pairs (1.67 GB of plain FASTQ), 384 anchored 16 bp adapters and 196 index sequences. Wall times include I/O and reflect each machine's storage and thread count.

![SegPE elapsed time: Windows 0.68 s, WSL2 0.41 s, DGX Spark 0.34 s, MacBook Air M5 0.33 s](docs/benchmarks/architecture.png)

The 0.2.2 CPU checks used the same fixtures on both machines. Values below are median seconds from three measured runs on M5 and five on DGX Spark.

| SegPE workload | MacBook Air M5 CPU | DGX Spark CPU |
|---|---:|---:|
| Barcode classification, 300,000 templates | **0.05494** | 0.07068 |
| Fixed barcode, 20,000 templates | 0.00436 | **0.00423** |
| Anchored barcode, 20,000 templates | **0.00446** | 0.00451 |

On the 20,000-template fixed-barcode fixture, DGX Spark CUDA took 0.28680 s including startup. Both CPU and CUDA produced 20,000 correct calls.

**0.2.4 single-end barcode & self-training benchmarks.** Evaluated single-core on Linux with all thresholds frozen strictly on validation splits (`strict`: `tau=0.048, gamma=5.0`; `acc`: `tau=0.010, gamma=0.0`) across 9 SE datasets (including ONT PromethION, DNBSEQ-T7, and 4 unseen held-out panels) plus 3 read-through self-training suites:

| Workload (Single-Core) | SegPE 0.2.4 | Competitor | Key Advantage |
|---|---|---|---|
| 100k gzip→FASTQ (`new_shifted`, control-free) | `strict`: **26.6 ms** (3.76 M/s), W=34, FAR=1.33% | Pheniqs 2.1.0 PAMLD `strict`: 125.3 ms (0.80 M/s), W=66, FAR=1.41% | **4.7× faster**, 1.9× fewer wrong calls |
| 300k gzip→FASTQ (`archive300k`, high-recall `acc`) | `acc`: **80.4 ms**, W=232, FAR=6.09% | Pheniqs 2.1.0 PAMLD `acc`: 282.9 ms, W=2,842, FAR=8.40% | **3.5× faster**, **12× fewer** cross-sample wrong calls |
| 100k 3%-RT self-training (`new_shifted_rt`, zero controls) | `auto-RT`: **57.7 ms**, ACC=89.46%, FAR=**3.79%** | HaisiYi/Bayexer default: 587.3 ms, ACC=82.57%, FAR=83.42% | **10.2× faster**, **22× lower** unknown FAR (0%-RT safe fallback) |
| 100k unseen `d_min>=3` panel (`heldout_panel_d3`, 0% RT) | `auto-satellite`: **40.2 ms**, ACC=**91.69%**, W=0 | Pheniqs PAMLD `strict`: 121.3 ms, ACC=88.56%, W=0; Bayexer: crashes (`rc=255`) | **+3.1 pp ACC**, **3.0× faster**, zero external controls |

Full benchmark tables, validation Pareto curves, and downloadable SVG / 300-DPI PNG figures are included in the [User and Developer Guide](docs/developer-0.2.4.html#benchmarks).

**0.2.3 development results.** On DGX Spark, a 96-sample synthetic panel of 48,000 PE templates with separate I1 and I2 FASTQs tested the exact lookup end to end. Both builds assigned 32,000 valid pairs and rejected 16,000 negative pairs; all 194 output FASTQs matched the truth set. The single-core median fell from 67.91 to 47.05 ms. A separate 24,000-pair synthetic stress test compares exact matching, Hamming correction and quality-gated UDI rescue; rescue reduced wrong-sample assignments in this fixture but still accepted some low-quality unknown indexes.

**Historical competitor results.** SegPE 0.2.2 tied Cutadapt and Pheniqs MDD on Cetus header-derived demultiplexing (39,556/40,000 source-file matches under a one-substitution rule). On a separate synthetic readthrough fixture built from Cetus templates, SegPE 0.2.2, fastp and Cutadapt correctly trimmed 2,000, 1,993 and 1,568 of 2,000 ends, respectively. These are not 0.2.3 competitor runs.

See the [benchmark report](docs/benchmarks/README.md) for dataset sizes and types, evaluation rules, parameter and result tables, archive paths and the remaining release comparisons.

[Original v0.2 benchmark, including compressed FASTQ and Cutadapt timings](https://github.com/ZimaBlueAI/SegPE/blob/ab6d14c5161712ff98de63198cd510698df62ee4/README.md#benchmarks)

## Correctness fixes in v0.2

| Issue | Before | After |
|---|---|---|
| Multi-member gzip (bgzip, `pigz`, concatenated `.gz`) | Only the first member was read — a 250k-read two-member file yielded 125k reads, silently | All members read |
| 5' error-tolerant matching | Unreachable: the seed map was keyed by index ids but looked up in the adapter-id map, so the branch never ran. `--error-tolerance` and `--seed-len` had no effect on 5' classification | Works; 7,198 more reads per 250k are classified |
| `--error-tolerance` semantics | A score cutoff of `len - e`, which with match +1 / mismatch −1 admits fewer than `e/2` mismatches — at the default `e = 1`, only exact matches | Edit distance ≤ `e`, matching what the flag name says and what cutadapt means by `-e` |
| Write failures | Logged at `error!` but the run still reported success and exited 0, so a full disk truncated output silently | Propagated to the exit code |
| Output vs `--batch` | Varied with batch size | Identical for any `--batch` |
| Memory | Grew with `--batch` × `--num-threads`, unbounded | Bounded by `--max-mem` |
| Ambiguous demultiplexing | Resolved silently by tie-break | Counted and warned about; `--ambiguous` can divert or reject them |

The original v0.2 checks compared output across Windows x86-64, Linux x86-64, Linux ARM64 and macOS ARM64.

## Ambiguous demultiplexing

If two sample barcodes differ at one position, a read with a substitution at that position can match both equally well. To correct up to `e` substitutions unambiguously, the minimum distance between barcodes from different samples must be at least `2e + 1`.

The adapter command defaults to `--ambiguous report`: it keeps the assignment selected by the tie-break and reports the number of ties. Use `--ambiguous separate` to write those reads to their own files, or `--ambiguous unclassified` to group them with unmatched reads. With a sample sheet, `segpe layout` writes tied assignments to the `ambiguous` output.

## Do I want the GPU?

For a small set of adapters, start with the default CPU lookup. If the adapter variants are too numerous to index, a build with `--features gpu` can use wgpu for the 5' search. Compare elapsed time for a full run, including FASTQ reading and writing.

For 5' adapters with identical sequences on either side of the barcode, `--device cuda` supports barcodes of up to 32 A/C/G/T bases. The CPU handles reads with damaged flanking sequences. The experimental Huawei Ascend path (`--device npu`) requires Python and `torch-npu`. The `layout` command uses a single CPU thread.

## Output

With the adapter command, files are named `{prefix}_{index-name}.fastq`, with `_merged` appended for merged pairs
and `unclassified` for reads that matched nothing. With `--trim-name`, trimming offsets
are appended to the read name.

Use a new directory for each run of the adapter command. It appends reads to existing FASTQ files in `--outdir`.

`segpe layout` requires a new output directory. It writes `{sample}_R1.fastq` and, for paired-end data, `{sample}_R2.fastq`. The `counts.tsv` summary counts each template once, including reads assigned to `unclassified`, `ambiguous`, `conflict`, or a quality-filter category.

For quality-based barcode correction, add `--canonical-only-correction` to the learned-alias configuration with `--errors 1 --quality-odds`. This accepts trained aliases exactly and restricts further substitutions to the original barcode sequences. Use negative controls to choose `--neighbor-odds` for the required false acceptance rate.

For libraries with independently labelled negative controls, `scripts/learn_barcode_background.py --barcode-aliases aliases.tsv --controls batch1.tsv batch2.tsv --out background.tsv` estimates the frequencies of known and unknown observations. Run layout with the matching alias file and cohort, `--errors 1 --barcode-background background.tsv --min-posterior 0.9`. This estimates the most likely sample against both negative controls and competing samples using Phred scores. Select the probability threshold on a separate validation batch with a representative unknown fraction.

To set an unknown false acceptance target, replace `--min-posterior` with `--negative-controls heldout.tsv --target-far 0.01`. Supply three tab-separated fields per row (label, observed R1 barcode, Phred+33 quality string). The calibration uses rows labelled `UNKNOWN` and writes the cutoff and control counts to `far-calibration.tsv`. Freeze that cutoff with `--min-posterior` for subsequent batches. Use independent negative controls representative of the intended library and run conditions. The one-sided 95% tolerance bound assumes exchangeable observations. A 1% target requires at least 299 independent negative observations. Monitor both unknown acceptance and known-sample recall when the chemistry or barcode set changes.

For a library with an independently sequenced sample index, add its FASTQ to the input manifest (`I1`, `I2` or the corresponding `:rc` orientation). With the background model, `--confirm-index indexes.tsv` requires an exact index prefix matching the proposed R1 sample. The sheet starts with `sample<TAB>I1` or `sample<TAB>I2` and contains one unique equal-length A/C/G/T index per sample. A discordant, ambiguous or short index leaves the read unclassified. With `--confirm-one-substitution`, SegPE can recover one substituted A/C/G/T base when the minimum Hamming distance between confirmation indexes is at least three (up to 32 bases). Optional `--negative-pooling` in the background trainer shares a fraction of negative counts among comparable barcode neighborhoods. Its default is zero.

To calibrate the false acceptance rate of the complete two-index decision, supply an optional fourth control column with the observed confirmation barcode from the same molecule. Use the fixed-width prefix in the orientation of the confirmation sheet, after reverse complementation if needed. Every row must use the same format. Mismatching indexes count as rejections, including in the denominator. Three-column controls continue to calibrate the R1 decision alone. Match the negative controls to the expected index swapping and contamination patterns.

In paired-end trimming with declared 3′ adapters, SegPE checks short adapter prefixes against the reverse-complement overlap of both mates. A uniquely supported insert boundary can resolve read-through shorter than the seed. This check runs on unmerged pairs with unindexed 3′ adapters.

For eight-base R1 barcodes, `--pooled-noise FRACTION` scores every registered barcode using base quality and its labelled abundance, then sums the evidence by sample. Supply the expected fraction of unknown reads and calibrate with independent negative controls. Use this option with `--barcode-background` and `--errors 1`. The pooled scorer considers substitutions at all eight positions. Add `--pooled-bound` to check the nearest candidates first and fall back to full scoring whenever the decision is uncertain. Calibration still uses full scores. The default background scorer uses a local one-substitution neighborhood.

An experimental eight-base R1 reviewer is available on this branch. Train a lookup table from labelled controls with `scripts/train_r1_review.py`, then pass `--r1-review TABLE` to `segpe layout` with the matching sample sheet, barcode aliases and background. Set the decision threshold using separate negative controls (`--negative-controls FILE --target-far RATE`). The reviewer uses Rust lookups at run time. `--review-audit` records each reviewed read and its decision.

## Documentation

- [User and Developer Guide (HTML, ZH / EN, with publication figures & benchmarks)](docs/developer-0.2.4.html)
- [Library layouts and sequencing rounds (Chinese)](docs/library-layouts.zh.md)
- [Barcode checks, caching and cross-batch calibration (Chinese)](docs/breeding-online.zh.md)
- [Original Feishu usage guide (Chinese)](https://zimablueai.feishu.cn/wiki/MFyEw1nmAi6W6BkHJOBcBCP3nLc?fromScene=spaceOverview)
- [Notion guide (Chinese)](https://past-midnight-b4b.notion.site/SegPE-299c19073d5c4f1b95452cbc04f7e650)
- [Notion Usage](https://past-midnight-b4b.notion.site/SegPE-Usage-Documentation-675058e883314ea38ef6e9e90193a476)

## Version

0.2.4, build-261205

## License

Licensed under either of [Apache License, Version 2.0](./LICENSE) or
[MIT license](./LICENSE) at your option. Unless you explicitly state otherwise, any
contribution intentionally submitted for inclusion in this crate by you, as defined in
the Apache-2.0 license, shall be dual licensed as above, without any additional terms or
conditions.

### Declared inline R1 UMI (`layout`)

Use `--r1-umi-length N` only when the library specifies a positive, fixed-length
UMI immediately after the matched R1 prefix (at cycle 1 for external-index-only
layouts), before any matched suffix. Nothing is inferred from similarity. Sample
assignment happens first, using the existing sample sheet and matching options.
For example, for paired payload reads with external UDI reads:

```text
# inputs.tsv (tab-separated)
R1	r1.fq	IUPAC
R2	r2.fq	IUPAC
I1	i1.fq	IUPAC
I2	i2.fq	IUPAC
```
```text
# samples.tsv: sample R1-prefix R1-suffix R2-prefix R2-suffix I1 I2
well_A	.	.	.	.	AAAA	CCCC
well_B	.	.	.	.	TTTT	GGGG
```
```sh
segpe layout --inputs inputs.tsv --samples samples.tsv --r1-umi-length 4 --outdir assigned
```

For SE with a declared spatial prefix, supply only R1 and a seven-column row
such as `spot_A  ACGT  .  .  .  .  .` (use tabs). `ACGT` + `TGCA` + `GATT`
yields UMI `TGCA` and payload `GATT` with the above length.

* Default FASTQ output excludes the matched inline barcode(s) and the declared
  UMI. Terminal trimming, length, mean quality and complexity see only the
  remaining payload. `--keep-inline-barcodes` preserves the whole read including
  the UMI but still applies the same payload QC; it still conflicts with `--trim-q`.
* An assigned R1 too short to contain the complete UMI is `lowquality`: neither
  mate is cut and no partial UMI is called. A complete UMI with no insert is
  recorded, then subject to normal minimum length. Failed templates follow
  `--discard-failed` as pairs. Unknown, ambiguous or conflicting assignments
  never undergo UMI extraction; independently requested ordinary QC still applies.
* `umi.tsv` has one row per uniquely assigned template in input order, even if
  discarded: 1-based input ordinal, normalized read ID (including `@`), assigned
  sample, `ok`/`short`, UMI sequence, Phred+33 quality, final output label and
  `emitted`. Empty sequence/quality denote `short`. The ordinal distinguishes
  duplicate IDs. Sequence and qualities are oriented layout observations (IUPAC
  consensus and minimum quality for synchronized rounds), not raw round bytes.
  Headers are unchanged. Without the option no sidecar is created.


For paired 8-base inline indexes, `layout --paired-error-profiles R1.tsv R2.tsv --paired-profile-cohort LOT --paired-background-ratio 0.03` scores both ends using substitution counts from labelled controls. Generate one profile per end with `learn_r1_error_profile.py` and the same cohort value. The decoder checks registered pairs against unused pairings, one unrelated end, and two unrelated ends. A ratio of 0.03 is an experimental operating point. Choose the ratio on matched controls before testing a new batch. This mode expects unambiguous A/C/G/T indexes and distinct registered pairs.
