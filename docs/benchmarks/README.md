# SegPE benchmarks

Status: 2026-11-27. The 0.2.3 measurements below are development-build checks. Historical comparisons used SegPE 0.2.2 or the indicated 0.2.1 candidate. Accuracy, throughput and memory comparisons of the final 0.2.3 build against competitors are not yet available.

## Data and evaluation

| Dataset | Input and volume | Truth and evaluation |
|---|---|---|
| Exact dual-index lookup (0.2.3) | Synthetic PE, 48,000 templates across 96 samples; distinct 8 bp I1 and 8 bp I2, with I2 exported reverse-complemented; four plain FASTQs. Includes 32,000 valid pairs, 8,000 unlisted combinations of valid indexes and 8,000 I1 observations with `N`. | Compare sample counts and SHA-256 of 194 output FASTQs against independently generated expected files, covering R1/R2 IDs, order, sequence and quality. Does not test sample swapping that yields an otherwise valid pair. |
| UDI rescue stress test (0.2.3 development snapshot) | Synthetic PE with I1/I2; 24,000 templates (14,000 known, 10,000 unknown), 12 equally sized strata, seed 281123. Includes Q10/Q11 substitutions, damage on both ends or twice on one end, ambiguous neighbors, swapped indexes, low-/high-quality unknown neighbors and `N`. | Compare classifications with generator labels; report recall, wrong-sample rate and unknown false acceptance rate (FAR) separately. The deliberately enriched strata are not production frequencies. |
| Cetus header demultiplexing (0.2.2) | 40,000 records from four delivered sample FASTQs, 10,000 per sample (records 32,001–42,000); first 2,000 per sample for inference/calibration. Two 8 bp indexes extracted from FASTQ headers. | Count matching source-file labels. No independent sample labels or native index qualities: not a true recall/FAR test or an end-to-end four-FASTQ UDI throughput benchmark. |
| Cetus-derived PE trimming (0.2.2) | Synthetic Q40 PE75, 1,000 pairs from four Cetus files. 250 pairs each with 55/74/75/90 bp inserts: 20 bp, 1 bp or no visible adapter. | Match each end by ID against expected retained sequence **and** quality string. Missing or incorrectly clipped ends are not correct. This does not score native Cetus adapter boundaries. |
| Shared-panel inline demultiplexing (0.2.1 candidate `7511818`) | 300,000 independent synthetic gzip SE reads (240,033 known, 59,967 near-neighbor unknown); 8 nt R1 prefix barcode + 8 nt payload. 24 samples, 36 shared reference sequences including 12 learned aliases. Two 15,000-record labelled control batches and a separate 18,000-record validation set. | Match per-ID sample, retained sequence and quality. Select settings on validation ACC, breaking ties by lower FAR, then higher recall. For PAMLD, QC-failed output records count as rejected even if written to a sample file. |

For labelled demultiplexing, **recall** = correct known / all known; **wrong-sample rate** = known assigned to the wrong sample / all known; **FAR** = unknown assigned to any sample / all unknown; **ACC** = (correct known + rejected unknown) / all records. Unknown rejection does not count as known-sample recovery. Trimming uses ends (two per pair), not pairs, as the denominator.

## 0.2.3 exact UDI and rescue

Exact lookup: both builds used `layout --errors 0`, the same sample and input sheets, no indels or explicit online cache, and full uncompressed PE output. The only comparison is before vs. after adding the exact lookup. Timing includes startup, FASTQ reading, classification and output; median of five measured runs after one warm-up, alternating build order. Repeated reads may use the file cache.

| CPU and scheduling | Before, ms | After, ms | Before / after |
|---|---:|---:|---:|
| DGX Spark, pinned to CPU 19 | 67.91 | 47.05 | 1.443× |
| Windows x86-64, pinned to CPU 0 | 238.53 | 179.77 | 1.327× |
| Windows x86-64, default scheduling | 156.55 | 187.01 | 0.837× |

All runs assigned 32,000 known templates correctly, rejected all 16,000 negatives and matched all 194 FASTQ hashes. Windows default scheduling showed high variance; it did not show a speed-up in this run.

Rescue parameter comparison (same synthetic PE input, no indels):

| Mode | `layout` options | Acceptance rule |
|---|---|---|
| Exact | `--errors 0` | Listed pair only |
| Hamming 1 | `--errors 1` | At most one substitution across the required segments |
| Hamming 2 | `--errors 2` | At most two substitutions across the required segments |
| UDI Q10 | `--errors 2 --udi-max-mismatch-q 10` | At most one unique substitution per index and only at Q ≤ 10; both ends must identify the same row |
| UDI Q20 | `--errors 2 --udi-max-mismatch-q 20` | Same rule, with Q ≤ 20 |

| Mode | Correct / 14,000 known | Wrong sample / 14,000 known | False accepts / 10,000 unknown | Archived median, ms |
|---|---:|---:|---:|---:|
| Exact | 2,000 (14.29%) | 0 | 0 (0%) | 19.46 |
| Hamming 1 | 8,000 (57.14%) | 2,000 | 4,000 (40%) | 37.40 |
| Hamming 2 | 12,000 (85.71%) | 2,000 | 4,000 (40%) | 43.51 |
| UDI Q10 | 6,000 (42.86%) | 0 | 2,000 (20%) | 22.13 |
| UDI Q20 | 8,000 (57.14%) | 0 | 2,000 (20%) | 22.85 |

These timings are from a separate Linux AArch64 run, not comparable to the 48,000-pair timing above. Q10 was fixed in advance; Q20 is a comparison, not a recommendation. Both rescue settings accepted the deliberately constructed Q10 unknown neighbor. The results do not establish a safe threshold for real libraries.

## Historical competitor parameters

| Benchmark | Tool (version) | Settings used for the result below |
|---|---|---|
| Cetus demux | SegPE (0.2.2) | `layout --errors 1` on the extracted 16 bp prefix |
| Cetus demux | Cutadapt (5.2) | `-g ^file:ref.fa --no-indels -O 16 -e 0.0625 -j 1` |
| Cetus demux | Pheniqs MDD (2.1.0) | `mux`, token `0:0:16`, distance tolerance `[1]`, one thread |
| PE75 trimming | SegPE (0.2.2) | Explicit 3′ adapter, empty 5′ adapter/index FASTAs, `--device cpu --length-offset 0 -n 1` |
| PE75 trimming | fastp (1.4.0) | Explicit `--adapter_sequence` and `--adapter_sequence_r2`, `-w 1 -Q -L -G` |
| PE75 trimming | Cutadapt (5.2) | Explicit `-a` and `-A`, `-j 1`; tested `-O 1/2/3`, best result shown (`-O 1`) |
| Shared-panel SE demux | SegPE (0.2.1 candidate) | `layout --errors 1 --quality-odds 64` with the expanded sample sheet |
| Shared-panel SE demux | Pheniqs PAMLD (2.1.0) | Token `0:0:8`, uniform prior, noise `0.20`, confidence `0.70`, one thread |
| Shared-panel SE demux | Pheniqs MDD (2.1.0) | Token `0:0:8`, distance tolerance `[0]`, one thread |
| Shared-panel SE demux | Cutadapt (5.2) | Anchored `-g ^file:refs.fa --no-indels -e 0 -j 1`, retain unmatched |
| Shared-panel SE demux | fastq-multx (1.4.3) | `-B refs.tsv -b -m 0 -d 1` |
| Shared-panel SE demux | Flexbar (3.5.0) | `-bt LTAIL -bn 8 -bo 8 -be 0 -bu -m 1 -n 1` |
| Shared-panel SE demux | Ultraplex (1.2.10) | `-m5 0 -t 1 -q 0 -l 1 -ig`; 26-C adapter used to avoid clipping the short synthetic payload |

For Cetus, the optional second pass tests only unassigned records for exact matches to calibration-derived index variants. It is the same benchmark workflow for all three tools, not a claim that all three CLIs implement native UDI rescue. PE tools received the same adapter; the Cutadapt overlap sweep is exploratory on this fixture, not independent tuning.

## Historical competitor results

| Cetus demultiplexer | Source-file matches (one pass) | Source-file matches (with second pass) |
|---|---:|---:|
| SegPE 0.2.2 | 39,556 / 40,000 (98.89%) | 39,778 / 40,000 (99.45%) |
| Cutadapt 5.2 | 39,556 / 40,000 (98.89%) | 39,778 / 40,000 (99.45%) |
| Pheniqs MDD 2.1.0 | 39,556 / 40,000 (98.89%) | 39,778 / 40,000 (99.45%) |

| PE75 trimmer | Exactly correct ends (sequence and quality) |
|---|---:|
| SegPE 0.2.2 | 2,000 / 2,000 (100%) |
| fastp 1.4.0 | 1,993 / 2,000 (99.65%) |
| Cutadapt 5.2 (`-O 1`) | 1,568 / 2,000 (78.40%) |

| Shared-panel SE demultiplexer | ACC | Known recall | Known wrong sample, count | Unknown FAR |
|---|---:|---:|---:|---:|
| SegPE 0.2.1 candidate | 96.83% | 99.36% | 345 | 13.28% |
| Pheniqs PAMLD 2.1.0 | 96.75% | 99.25% | 347 | 13.27% |
| Pheniqs MDD 2.1.0 | 94.89% | 95.16% | 328 | 6.18% |
| Cutadapt 5.2 | 94.89% | 95.16% | 328 | 6.18% |
| fastq-multx 1.4.3 | 94.89% | 95.16% | 328 | 6.18% |
| Flexbar 3.5.0 | 94.89% | 95.16% | 328 | 6.18% |
| Ultraplex 1.2.10 | 94.89% | 95.16% | 328 | 6.18% |

The shared-panel exact callers traded recall for fewer false accepts. Higher ACC here does not imply lower contamination risk; the test's unknown fraction and error spectrum affect ACC. No speed ranking is shown for these rows: the archived per-condition timings here are single runs and output formats differ.

## Artifacts and release rerun

Paths below are relative to the local `test_archive` root, not files shipped in a source checkout. Use the project archive or its SegPE mirror.

- Exact UDI: `20261127_layout023/README.md`, `benchmark.py`, `spark-report.json`, and `spark-evidence.tgz` in the same directory. The benchmark script takes the two release binaries; the archive README records how to rebuild them.
- UDI rescue: `20261127_segpe_v023_development/historical-udi-rescue.json` (seed, input hashes, flags, per-stratum outcomes and raw timings). Inline retention has separate CLI integration coverage in [`scripts/check_layout.py`](../../scripts/check_layout.py); it is not a performance result.
- Cetus and PE75: `20261127_cygnus_cetus_opt/public-guide-022.md`, `bench.py`, `trim.py`, and `trim_grid.py` in the same directory. The scripts record normalization and the commands; the published guide summarizes the separate two-pass workflow.
- Shared-panel SE: `20261126_acc90/datasets.tsv`, `all-conditions.tsv`, `method.md`, `competitors.py`, and `pamld_best.py` in the same directory. The TSV also records the 150,000-, 900,000- and 120,000-record drift/scale conditions. Tool versions are recorded in `20261126_competitors/runtime.json`.

For the release rerun, pin the final source revision and binary digest, competitor versions and complete commands. On one DGX Spark CPU, use the same input bytes, thread budget, compression and output requirements for each tool in a task; report any unavoidable differences. Keep training, threshold selection and test labels separate. Add verified native PE/index FASTQs with independently labelled samples and negatives alongside the synthetic fixtures. Benchmark a production-sized compressed input as well as the small correctness cases. Use warmed, interleaved repeated runs and report median plus spread, pairs or reads per second, peak memory and the same accuracy metrics above. Report native per-sample output end to end; do not substitute header-only classification timings. Until then, the historical tables are baselines, not a 0.2.3 ranking.

## Matched gzip-input harness

[`scripts/bench_matched.py`](../../scripts/bench_matched.py) runs two separate synthetic workloads on Linux (including WSL) with Python 3.10+, GNU time and `taskset`. It does not train or tune on the test truth.

- `se`: 75-base reads with a known 8-base inline barcode or a one-substitution observation; the independent truth includes both known substitutions and unknown neighbors. SegPE, Cutadapt and Pheniqs MDD use exact matching; Pheniqs PAMLD uses the archived uniform-prior operating point (noise `0.20`, confidence `0.70`). All tools must write full-length reads with barcode and qualities intact. Unmatched reads are retained; a PAMLD QC-failed read is scored as rejected even if the tool writes it to a sample bin. The report counts those physical bin differences separately.
- `pe`: 75-base paired reads simulated from 55-, 74-, 75- and 90-base inserts, with a common explicit 3′ adapter on both ends. SegPE, Cutadapt and fastp must emit both synchronized mates without merging or filtering. Cutadapt uses overlap `1` and error rate `0.10`; fastp uses its native overlap-based PE trimming with quality/length/poly-G/poly-X filters and duplication estimation disabled. Each end is compared with the expected sequence **and** quality.

Supply SegPE 0.2.3, Cutadapt 5.2, and Pheniqs 2.1.0 (`se`) or fastp 1.4.0 (`pe`). Use new output directories and an idle CPU; coordinate the Spark slot so it does not overlap other jobs such as OSH benchmarks. Set the executable paths, archive root, source revision and CPU for the run host:

```sh
python3 scripts/bench_matched.py se "$RUN_ROOT/se" --revision "$SEGPE_REV" \
  --segpe "$SEGPE" --cutadapt "$CUTADAPT" --pheniqs "$PHENIQS" --cpu "$CPU"
python3 scripts/bench_matched.py pe "$RUN_ROOT/pe" --revision "$SEGPE_REV" \
  --segpe "$SEGPE" --cutadapt "$CUTADAPT" --fastp "$FASTP" --cpu "$CPU"
```

Use `--cutadapt-python /path/to/venv/bin/python` instead of `--cutadapt` if the archived script's shebang points to an old location. Use `--records 1000 --repeats 2` for smoke testing or `--plan-only` to generate fixtures and commands without timing the jobs. Default: 1,000,000 reads or pairs, one warm-up and five measured rounds with tool order rotated. Keep the synthetic and any separately collected, independently labelled native workload separate; this script generates synthetic truth only.

Every tool reads the same `.fastq.gz` files and writes full native, **uncompressed** FASTQ on one pinned logical CPU (where supported, one configured worker; tools may have I/O helper threads). Timing includes startup, decompression and native output, but excludes fixture preparation, scoring and explicit disk sync. `manifest.json` captures input/truth hashes, tool versions and executable digests, CLI arguments and paths to retained configs. `results.json` reports raw trials, median/min/max elapsed time, reads or pairs per second, compressed input MiB/s, GNU time peak RSS (not aggregate concurrent process-tree RSS), and per-stratum accuracy. Output may use the filesystem cache. Small smoke timings are not release results.

## DGX Spark development snapshot: matched gzip inputs

Run on 2026-11-27 on DGX Spark ARM64 (logical CPU 4) with a locked release build of the dirty `ea542bb` development tree under Rust 1.100.0. SegPE executable SHA-256: `85088c41a93209426a9540b2fb7e62bf046d272573d99fad22fa5fcdb60a0040`. Results below are medians of five timed trials after one warm-up. Elapsed ranges are min–max; memory is the median GNU time peak RSS, in MiB. All trials retained the expected record count and produced stable accuracy scores.

**SE demultiplexing:** 1,000,000 synthetic 75-base reads, 65.31 MiB gzip input, 800,000 known and 200,000 unknown. The exact modes all correctly assigned 600,000 known reads and accepted no unknowns. PAMLD correctly assigned 800,000 known reads and accepted 100,000 unknowns; that is a different accuracy trade-off, not an equivalent classifier setting.

- SegPE: 0.841 s (0.840–0.851), 1.189M reads/s, 131.0 MiB.
- Cutadapt 5.2: 3.635 s (3.629–3.667), 0.275M reads/s, 19.9 MiB.
- Pheniqs 2.1.0 MDD: 1.637 s (1.632–1.653), 0.611M reads/s, 70.8 MiB.
- Pheniqs 2.1.0 PAMLD: 2.389 s (2.385–2.409), 0.419M reads/s, 69.4 MiB.

**PE adapter trimming:** 1,000,000 synthetic pairs of 75-base reads, 135.70 MiB gzip input across both mates. Exact ends match both the expected sequence and its quality string.

- SegPE: 2.149 s (2.149–2.150), 0.465M pairs/s, 245.2 MiB; 2,000,000/2,000,000 exact ends.
- fastp 1.4.0: 6.763 s (6.760–6.774), 0.148M pairs/s, 81.8 MiB; 1,998,107/2,000,000 exact ends, 1,893 overtrimmed.
- Cutadapt 5.2: 9.296 s (9.266–9.335), 0.108M pairs/s, 20.6 MiB; 1,650,827/2,000,000 exact ends, 349,173 overtrimmed.

These are measurements of the commands above on controlled synthetic inputs. In particular, Cutadapt's configured one-base minimum overlap is sensitive to one-base readthrough but can trim coincidental terminal matches. The results do not establish a ranking on independently labelled production libraries, which were not tested here, and are not a tagged release result. See `J:/SegPE.archive/20261127_v023_matched_benchmark/spark-benchmark-evidence.tgz` for both manifests, raw trials, command logs and competitor build logs.

## Independently labelled UDI checks

Run `python scripts/check_udi_truth.py /path/to/segpe new-output --inputs inputs.tsv --samples samples.tsv --truth truth.tsv` with synchronized native R1/I1/I2 reads and fixed, unique indexes on each end. `truth.tsv` has a `read_id` and `sample` header; use the normalized R1 name (first token without `@` or `/1`), the independently known sample name, or `UNKNOWN` for a negative control. Do not label reads from the same indexes you are testing. This audit requires one R1 output per truth row, reports wrong-sample assignments and false acceptance separately, and compares exact against quality-gated UDI rescue. Omit all three input options for a synthetic boundary test. An unknown with identical sequence and quality evidence can be accepted; the synthetic fixture deliberately includes one such case.
