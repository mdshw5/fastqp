# fastqp Analysis Modules & Library API

This document describes each quality-control analysis module in `fastqp`,
including the exact metric definitions, output formats (figure PNGs, tidy TSV
rows, and JSON fields), and the Python library API.

---

## Pipeline Overview

For each input file (`FASTQ`, `FASTQ.GZ`, `SAM`, or `BAM`), `fastqp.cli.analyze`
performs a single streaming pass over reads and accumulates per-cycle and
per-read metrics into an `AnalysisResult`:

1. **Downsampling:** By default, `fastqp` estimates total reads and selects a
   stride (`-s/--binsize`) to sample roughly `-n/--nreads` (default `2,000,000`)
   reads across the file. Passing `-d/--count-duplicates` disables sampling and
   forces a full-file scan (`n = 1`) so duplication rates are not biased.
2. **Alignment & QC filters (SAM/BAM only):**
   - `--aligned-only` retains mapped reads (`not (flag & 0x4)`).
   - `--unaligned-only` retains unmapped reads (`flag & 0x4`).
   - `--ignore-qcfail` skips vendor QC-fail reads (`flag & 0x200`).
   These flags are ignored (with a warning unless `-q`) for FASTQ input.
3. **Orientation & cycle limits (`-ll/--leftlimit`, `-rl/--rightlimit`):**
   - For SAM/BAM reads aligned to the reverse strand (`FLAG 0x10`), SAM stores
     `SEQ` reverse-complemented and `QUAL` reversed relative to the original
     sequenced read. `fastqp` reverse-complements `SEQ` and reverses `QUAL`
     back into **original-read cycle order** before applying `-ll`/`-rl` and
     tabulating base, quality, GC, and k-mer statistics.
   - Reference mismatch analysis compares reference-oriented bases from the
     `MD` tag while mapping mismatch positions back to original-read cycles.

---

## Analysis Modules

### 1. Read Length Distribution (`depthplot`)
- **Figure:** `read_length_distribution.png`
- **TSV:** `observation = read_len`, `cycle = <length>`, `value = <read count>`
- **JSON:** `read_lengths["<length>"] = <read count>`
- **Method:** Counts the length of each analysed read after applying
  `-ll/--leftlimit` and `-rl/--rightlimit`. Useful for verifying uniform read
  lengths or inspecting post-trimming length distributions.

### 2. Per-Cycle Quality Score Quantiles (`qualplot`)
- **Figure:** `quality_score_quantiles.png`
- **TSV:** `observation ∈ {q05, q25, q50, q75, q95}`, `cycle = <1-based cycle>`
- **JSON:** `quality["<cycle>"] = {"q05", "q25", "q50", "q75", "q95"}`
- **Method:** Decodes ASCII Phred+33 quality characters (`ord(q) - 33`) at each
  cycle and computes the 5th, 25th, 50th (median), 75th, and 95th percentiles
  using `fastqp.percentile()` with standard Tukey outlier clamping
  (`[Q1 - 1.5 * IQR, Q3 + 1.5 * IQR]`).

### 3. Cumulative Quality Distribution, Median Quality & Q30 Rate (`qualdist`)
- **Figure:** `quality_score_distribution.png`
- **JSON:** `summary.median_qual`, `summary.q30_rate`, `qc.checks.median_qual`,
  and optionally `qc.checks.min_q30_rate`
- **Method:** Aggregates Phred score frequencies across all analysed cycles and
  computes:
  - **Median quality:** exact weighted median computed directly from the Phred
    score histogram (`fastqp.weighted_median()`), avoiding large in-memory
    expansions.
  - **Q30 rate:** fraction of all analysed base calls with Phred score ≥ 30.
  - Emits `QualityWarning` when `median_qual < --median-qual` (default `30`).

### 4. Per-Cycle Quality Score Heatmap (`qualmap`)
- **Figure:** `quality_score_heatmap.png`
- **Method:** Plots a 2D density heatmap (`cycle` on the x-axis, Phred score on
  the y-axis, color intensity = base count using the perceptually uniform
  viridis colormap) with horizontal reference guides at Phred 10, 20, and 30.

### 5. Per-Cycle Base Composition (`nucplot`)
- **Figure:** `cycle_specific_base_composition.png`
- **TSV:** `observation = <base>`, `cycle = <1-based cycle>`, `value = <count>`
- **JSON:** `bases["<cycle>"]["<base>"] = <count>`
- **Method:** Counts every observed base call per cycle, including all IUPAC
  ambiguity codes (`A, T, C, G, N, M, R, W, S, Y, K, V, H, D, B`), and plots
  per-cycle percentages. Non-uniform early cycles often reflect random-hexamer
  priming bias (RNA-seq) or barcode/adapter contamination.

### 6. Per-Cycle GC Content (`gcplot`)
- **Figure:** `cycle_specific_gc.png`
- **TSV:** `observation = pos_gc`, `cycle = <1-based cycle>`, `value = <GC%>`
- **JSON:** `gc.per_cycle["<cycle>"] = <GC%>`
- **Method:** At each cycle `i`, computes:
  `pos_gc(i) = 100 * (C_i + G_i) / (A_i + T_i + C_i + G_i)`
  (reporting `0` if `A + T + C + G == 0`).

### 7. Per-Read GC Content Distribution (`gcdist`)
- **Figure:** `gc_distribution.png`
- **TSV:** `observation = read_gc`, `cycle = <0..100>`, `value = <read count>`
- **JSON:** `gc.read_gc["<0..100>"] = <read count>`, `summary.mean_gc`
- **Method:** Computes integer percent GC per read (`fastqp.gc()`) and plots
  the empirical read-count distribution alongside a theoretical Normal density
  parameterized by the sample mean and standard deviation (omitted when
  variance is zero). Multimodal distributions can indicate library
  contamination or mixed-species inputs.

### 8. K-mer Content & Non-Uniformity Detection (`kmerplot`)
- **Figure:** `cycle_specific_kmers.png` (omitted if reads are shorter than `-k`)
- **TSV:** `observation = <kmer>`, `cycle = None`, `value = <obs/exp>`
- **JSON:** `kmers["<kmer>"] = {"obs_exp": <float>}`, `qc.checks.kmers`
- **Method:** Slides a window of length `-k/--kmer` (default `5`, allowed
  `2..7`) across each read:
  - **Observed / Expected ratio:** Given base priors `(p_A, p_T, p_C, p_G, p_N)`
    from `-p/--base-probs` (default `0.25,0.25,0.25,0.25,0.1`), the expected
    count is `sequenced_bases * prod(p_b ** count(b in kmer))`.
  - **Positional uniformity test:** When at least 2 k-mer cycles exist, fits an
    ordinary least-squares linear regression (`scipy.stats.linregress`) of k-mer
    count vs. cycle. K-mers with `|slope| > --kmer-slope` (default `2.0`) and
    `p_value < --kmer-pvalue` (default `0.05`) are flagged (`KmerWarning`), and
    up to the 10 most significant k-mers are highlighted in the plot.

### 9. Potential Adapter K-mers (`adaptermerplot`)
- **Figure:** `cycle_specific_potiential_adapter_kmers.png` (omitted if no
  known adapter k-mers are observed)
- **Method:** Intersects observed k-mers with k-mers extracted from the built-in
  Illumina adapter catalog in `fastqp.adapters` (TruSeq Stranded HT i5/i7,
  TruSeq Universal, TruSeq v1/v2/LT, and Nextera DNA/transposase sequences)
  and highlights the top 9 most abundant adapter k-mers across cycles.

### 10. Reference Mismatches by Cycle (`mismatchplot`, SAM/BAM only)
- **Figure:** `cycle_specific_base_mismatches.png`
- **Method:** For mapped SAM/BAM alignments carrying an `MD` tag, reconstructs
  reference bases via `simplesam.Sam.parse_md()`, tallies all 12 substitution
  types (`ref > alt` for `A, C, G, T`) in original-read cycle coordinates, and
  plots per-cycle mismatch fractions (guarded against zero-depth positions).

### 11. Sequence Duplication Rate (`-d/--count-duplicates`)
- **TSV:** `observation = duplicate`, `cycle = None`, `value = <fraction>`
- **JSON:** `duplicates = {"enabled", "rate", "count", "method"}`,
  `summary.pct_duplicates`
- **Method:** Uses a `ScalableBloomFilter` (`pybloom-live`, installed via
  `pip install 'fastqp[duplicates]'`) over a full-file scan (`n = 1`) to measure
  the fraction of reads whose (cycle-limited) sequence was previously observed.
  Mutually exclusive with `-s/--binsize` and `-n/--nreads`.

### 12. Cytosine Methylation & Conversion (`--methylation`, SAM/BAM only)
- **Figures:**
  - `cycle_specific_methylation_bias.png` (`mbiasplot`): per-cycle CpG and
    non-CpG cytosine methylation percentages (M-bias).
  - `cycle_specific_cytosine_conversion.png` (`convplot`): per-cycle non-CpG
    and all-C cytosine conversion percentages.
  - `methylation_distribution.png` (`methdist`): per-read methyl-C content
    percentage histogram (`0..100%`).
- **TSV:** `cpg_meth` (cycle `<pos>`), `non_cpg_conv` (cycle `<pos>`),
  `cytosine_conv` (cycle `<pos>`), and `read_meth` (cycle `0..100`).
- **JSON:** `methylation` block containing `enabled`, `format`, `threshold`,
  `reads_with_calls`, `detected_formats`, `summary` (`cpg_methylation_pct`,
  `non_cpg_methylation_pct`, `non_cpg_conversion_pct`, `all_c_conversion_pct`,
  `mean_read_methyl_pct`, `cpg_calls`, `non_cpg_calls`, `total_calls`),
  `per_cycle`, and `read_methyl_pct`.
- **Supported tag formats (`--methylation-format {auto,samtags,bismark}`):**
  - **SAMtags (`MM`/`ML`/`MN`, plus legacy lowercase `Mm`/`Ml`):** decodes
    5-methylcytosine calls in original-read orientation, supporting both
    single-strand (`C+m` / `C+27551`, e.g., ONT Dorado and PacBio) and
    dual-strand hairpin bisulfite callers such as
    [`mdshw5/bobbypin`](https://github.com/mdshw5/bobbypin) (`C+m` top-strand
    and `G-m` bottom-strand calls in both implicit `.` mode and explicit `?`
    mode with `ML=0` for called unmodified bases, including unaligned
    `consensus.sam` and aligned `aligned.bam`). Records whose `MN` tag does not
    match `len(SEQ)` are skipped. Listed sites with `ML` are called methylated
    when `ML > 0` and `ML / 255 >= --meth-threshold` (default `0.5`).
  - **Bismark (`XM:Z`):** decodes `Z`/`z` (CpG), `X`/`x` (CHG), `H`/`h` (CHH),
    and `U`/`u` (unknown context), reversing the string on reverse-strand
    (`FLAG 0x10`) alignments to match original-read cycles.
- **Note:** `fastqp`'s SAM tag parser handles `B`-type numeric arrays
  (`ML:B:C,...`) natively even when `--methylation` is not passed, so SAM/BAM
  files carrying `MM`/`ML` tags work without error across all modes.

### 13. Configurable QC Thresholds & Pipeline Gating
- **Flags:** `-mq/--median-qual`, `--kmer-slope`, `--kmer-pvalue`,
  `--max-dup-rate`, `--min-reads`, `--min-q30-rate`, `--qc-config FILE`,
  `--fail-on-qc`.
- **Precedence:** Explicit CLI flags override values from `--qc-config`, which
  override built-in defaults.
- **Exit codes:** `0` pass (or warning without `--fail-on-qc`), `1` runtime /
  input / config error, `2` CLI argument error, `3` QC failure with
  `--fail-on-qc` (all outputs are still written before exiting).

---

## Python Library API

### High-level analysis (`fastqp.cli`)

```python
from fastqp.cli import analyze, result_to_dict, write_figures, write_json, write_tsv

result = analyze({
    'input': 'sample.fastq.gz',
    'name': 'sample1',
    'quiet': True,
    'base_probs': '0.25,0.25,0.25,0.25,0.1',
    'kmer': 5,
    'output': 'sample1_figures',
    'type': None,
    'leftlimit': 1,
    'rightlimit': -1,
    'aligned_only': False,
    'unaligned_only': False,
    'count_duplicates': False,
    'binsize': None,
    'nreads': 2000000,
})

print(result.reads, result.median_qual, result.q30_rate, result.qc_status)
payload = result_to_dict(result)
write_figures(result, 'sample1_figures')
```

### Core helpers (`fastqp`)

| Symbol | Purpose |
|--------|---------|
| `Fastq` | Lightweight record container (`name`, `seq`, `strand`, `qual`) with slicing and `.gc()`. |
| `FastqReader` | Context-managed streaming FASTQ / `.gz` reader with `.subsample(n)`. |
| `Gzip` | System `gzip` subprocess wrapper implementing a file-like context manager. |
| `gc(seq)` | Integer GC percentage (`0..100`) of a nucleotide sequence. |
| `reverse_complement(seq)` | Reverse complement supporting IUPAC ambiguity codes (`ACGTUNMRWSYKVHDB`). |
| `window(seq, n=2)` | Sliding k-mer window generator. |
| `percentile(counts, percent)` | Tukey-clamped percentile from a `{value: count}` histogram. |
| `weighted_median(counts)` | Exact median from a `{value: count}` histogram in $O(K \log K)$ time. |
| `mean(values)` | Arithmetic mean of a sequence of numbers. |
| `encode_tag` / `decode_tag` / `parse_sam_tags` | SAM optional tag helpers (`A`, `i`, `f`, `Z`, `H`, and numeric `B` arrays such as `ML:B:C,...`). |
| `fastqp.methylation` | SAMtags `MM`/`ML`/`MN` (including `bobbypin`) and Bismark `XM` decoders plus `MethylationStats`. |

### Plotting & Adapter Catalog (`fastqp.plots`, `fastqp.adapters`)

All plotting functions in `fastqp.plots` (`qualplot`, `qualdist`, `qualmap`,
`nucplot`, `depthplot`, `gcplot`, `gcdist`, `kmerplot`, `adaptermerplot`,
`mismatchplot`, `mbiasplot`, `convplot`, `methdist`) render PNG figures directly
into an open `zipfile.ZipFile` using matplotlib's headless `Agg` backend (unless
`MPLBACKEND` is set) and close each figure after archiving.

`fastqp.adapters.all_adapter_sequences` exposes the tuple of expanded Illumina
TruSeq and Nextera adapter oligonucleotide sequences constructed via
`IndexedAdapter`.
