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
    --merge-pe --qual-trim 8 --n-trim --poly-trim 6 --length-offset 50 \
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

The [original v0.2 README](https://github.com/ZimaBlueAI/SegPE/blob/ab6d14c5161712ff98de63198cd510698df62ee4/README.md#benchmarks) records the input sizes, thread counts, plain FASTQ and BGZF timings, and the Cutadapt comparison. The 0.2.1 source archive includes the follow-up results under `docs/feedback-1125/`.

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

In paired-end trimming with declared 3′ adapters, SegPE checks short adapter prefixes against the reverse-complement overlap of both mates. A uniquely supported insert boundary can resolve read-through shorter than the seed. This check runs on unmerged pairs with unindexed 3′ adapters.

## Documentation

- [SegPE 0.2.1 feature guide on Feishu (Chinese)](https://zimablueai.feishu.cn/wiki/KS27w6a9NiWT2TkYagCcczJzn2f)
- [Library layouts and sequencing rounds (Chinese)](docs/library-layouts.zh.md)
- [Barcode checks, caching and cross-batch calibration (Chinese)](docs/breeding-online.zh.md)
- [Original Feishu usage guide (Chinese)](https://zimablueai.feishu.cn/wiki/MFyEw1nmAi6W6BkHJOBcBCP3nLc?from=from_copylink)
- [Notion guide (Chinese)](https://past-midnight-b4b.notion.site/SegPE-299c19073d5c4f1b95452cbc04f7e650)
- [Notion Usage](https://past-midnight-b4b.notion.site/SegPE-Usage-Documentation-675058e883314ea38ef6e9e90193a476)

## Version

0.2.2, build-261126

## License

Licensed under either of [Apache License, Version 2.0](./LICENSE) or
[MIT license](./LICENSE) at your option. Unless you explicitly state otherwise, any
contribution intentionally submitted for inclusion in this crate by you, as defined in
the Apache-2.0 license, shall be dual licensed as above, without any additional terms or
conditions.
