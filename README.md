fastqp
======
[![CI](https://github.com/mdshw5/fastqp/actions/workflows/ci.yml/badge.svg)](https://github.com/mdshw5/fastqp/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/fastqp.svg?)](https://pypi.python.org/pypi/fastqp)

Simple FASTQ, SAM and BAM read quality assessment and plotting using Python.

Features
--------

- Requires only Python with Numpy, Scipy, and Matplotlib libraries
- Works with (gzipped) FASTQ, SAM, and BAM formatted reads
- Tabular tidy TSV and versioned JSON output (with a MultiQC-friendly contract)
- Batch processing across multiple files or a sample manifest
- Configurable QC fail thresholds (`--qc-config`) and pipeline gating (`--fail-on-qc`)
- A useful set of default graphics rivaling comparable QC packages
- Counts *all* IUPAC ambiguous nucleotide codes (NMWSKRYVHDB) if present in sequences
- Downsamples input files to around 2,000,000 reads (user adjustable)
- Allows a 5′ and 3′ (left and right) cycle limit for statistics and graphics
- Tracks kmers for the entire input file and reports over-represented kmers
- Optional sequence duplication rate over the entire input file (Bloom filters)
- Plots base call reference mismatches for aligned reads
- Summarizes cytosine methylation and conversion from SAM/BAM tags (SAMtags `MM`/`ML`/`MN`, including [bobbypin](https://github.com/mdshw5/bobbypin), and Bismark `XM`)
- Optionally ignores reads flagged as vendor QC-fail in SAM/BAM input

Requirements
------------

- Python 3.10 or newer
- numpy 1.23.5+, scipy 1.9.3+, matplotlib 3.5.3+, cycler,
  simplesam 0.1.4.2+
- BAM file support requires [samtools](https://github.com/samtools/samtools)

Installation
------------

    pip install [--user] fastqp

The optional sequence duplication calculation (`-d/--count-duplicates`) needs
the `pybloom-live` package:

    pip install [--user] 'fastqp[duplicates]'

Usage
-----

```
usage: fastqp [-h] [-m FILE] [-q] [-a NAME] [-p BASE_PROBS]
              [-k {2,3,4,5,6,7}] [-o OUTPUT] [-e TEXT] [-j JSON]
              [--combined FILE] [--header] [-t {fastq,gz,sam,bam}]
              [-ll LEFTLIMIT] [-rl RIGHTLIMIT] [-mq MEDIAN_QUAL]
              [--kmer-slope KMER_SLOPE] [--kmer-pvalue KMER_PVALUE]
              [--max-dup-rate MAX_DUP_RATE] [--min-reads MIN_READS]
              [--min-q30-rate MIN_Q30_RATE] [--qc-config FILE] [--fail-on-qc]
              [-s BINSIZE | -n NREADS | -d]
              [--aligned-only | --unaligned-only] [--ignore-qcfail]
              [--methylation] [--methylation-format {auto,samtags,bismark}]
              [--meth-threshold METH_THRESHOLD]
              [input ...]

simple NGS read quality assessment using Python

positional arguments:
  input                 input file(s) (.sam, .bam, .fq, or .fastq(.gz)) or
                        stdin (-)

options:
  -h, --help            show this help message and exit
  -m FILE, --manifest FILE
                        file listing input paths for batch processing (one per
                        line, optional path<TAB>sample_name; ignores blank
                        lines and # comments)
  -q, --quiet           do not print any messages (default: False)
  -a NAME, --name NAME  sample name identifier for text and graphics output
                        (single-input mode only; default: input file name)
  -p BASE_PROBS, --base-probs BASE_PROBS
                        probabilities for observing A,T,C,G,N in reads
                        (default: 0.25,0.25,0.25,0.25,0.1)
  -k {2,3,4,5,6,7}, --kmer {2,3,4,5,6,7}
                        length of kmer for over-represented kmer counts
                        (default: 5)
  -o OUTPUT, --output OUTPUT
                        base name for the output ZIP of figures, or output
                        directory in batch mode (default: fastqp_figures)
  -e TEXT, --text TEXT  file name for tidy text output (or - for stdout), or
                        output directory in batch mode (default: - unless
                        --json is specified)
  -j JSON, --json JSON  file name for versioned JSON output
                        (<sample>.fastqp.json, or - for stdout), or output
                        directory in batch mode (default: None)
  --combined FILE       write a concatenated tidy TSV table across all
                        analysed samples (or - for stdout) (default: None)
  --header              prepend a column header row to tidy TSV output
                        (default: False)
  -t {fastq,gz,sam,bam}, --type {fastq,gz,sam,bam}
                        file type (default: auto)
  -ll LEFTLIMIT, --leftlimit LEFTLIMIT
                        leftmost cycle limit (default: 1)
  -rl RIGHTLIMIT, --rightlimit RIGHTLIMIT
                        rightmost cycle limit (-1 for none) (default: -1)
  -mq MEDIAN_QUAL, --median-qual MEDIAN_QUAL
                        median quality threshold for failing QC (default: 30)
  --kmer-slope KMER_SLOPE
                        minimum absolute slope for flagging non-uniform k-mers
                        (default: 2.0)
  --kmer-pvalue KMER_PVALUE
                        maximum p-value for flagging non-uniform k-mers
                        (default: 0.05)
  --max-dup-rate MAX_DUP_RATE
                        maximum allowed duplication rate in [0, 1] when -d is
                        enabled (default: None)
  --min-reads MIN_READS
                        minimum analysed read count required to pass QC
                        (default: None)
  --min-q30-rate MIN_Q30_RATE
                        minimum fraction of bases with Phred score >= 30 in
                        [0, 1] (default: None)
  --qc-config FILE      JSON file of QC thresholds (explicit CLI flags take
                        precedence)
  --fail-on-qc          exit with status 3 if any enabled QC check fails
                        (default: False)
  -s BINSIZE, --binsize BINSIZE
                        number of reads to bin for sampling (default: auto)
  -n NREADS, --nreads NREADS
                        number of reads sample from input (default: 2000000)
  -d, --count-duplicates
                        calculate sequence duplication rate; disables sampling
                        and scans the whole file (default: False)
  --aligned-only        only aligned reads (default: False)
  --unaligned-only      only unaligned reads (default: False)
  --ignore-qcfail       skip reads flagged as vendor QC fail (SAM/BAM FLAG
                        0x200; no effect on FASTQ) (default: False)
  --methylation         summarize cytosine methylation and conversion
                        statistics from SAM/BAM tags (SAMtags MM/ML/MN
                        including bobbypin, or Bismark XM) (default: False)
  --methylation-format {auto,samtags,bismark}
                        methylation tag format to decode when --methylation is
                        enabled (default: auto)
  --meth-threshold METH_THRESHOLD
                        minimum ML/255 probability in [0, 1] to call a SAMtags
                        MM/ML site methylated (default: 0.5)
```

Output
------

`fastqp` writes up to three kinds of output:

* **Figures**: a ZIP archive named `<--output>.zip` (default
  `fastqp_figures.zip`) containing PNG files such as
  `quality_score_quantiles.png`, `quality_score_distribution.png`,
  `quality_score_heatmap.png`, `read_length_distribution.png`,
  `cycle_specific_gc.png`, `gc_distribution.png`,
  `cycle_specific_base_composition.png`, `cycle_specific_kmers.png` and
  `cycle_specific_potiential_adapter_kmers.png`. SAM/BAM input also produces
  `cycle_specific_base_mismatches.png`, and `--methylation` adds
  `cycle_specific_methylation_bias.png`,
  `cycle_specific_cytosine_conversion.png`, and `methylation_distribution.png`.
* **Tidy statistics (`-e/--text`)**: a headerless, tab-separated, four-column
  table written to `--text` (default: standard output unless `--json` is
  specified; use `-e FILE` for a file):

  | sample | observation | cycle | value |
  |--------|-------------|-------|-------|
  | sample name | `reads`, `read_len`, `q05`–`q95`, `A`/`C`/`G`/`T`/..., `pos_gc`, `read_gc`, kmer, `duplicate`, `cpg_meth`, `non_cpg_conv`, `cytosine_conv`, `read_meth` | cycle number or `None` | numeric value |

  Rows from multiple runs can be concatenated (the sample name is the first
  column), which makes it easy to load them into R, Spotfire or similar tools:

  ```r
  stats <- read.delim("fastqp_stats.tsv", header = FALSE,
                      col.names = c("sample", "observation", "cycle", "value"))
  ```

* **Structured JSON & MultiQC contract (`-j/--json`)**: a versioned JSON
  document (`schema_version: 1`) containing run metadata, MultiQC-ready
  summary metrics, per-cycle quality quantiles and base counts, GC
  distributions, k-mer observed/expected ratios, duplication stats, and QC
  warnings:

  ```json
  {
    "schema_version": 1,
    "fastqp_version": "0.3.6",
    "sample": "sample1",
    "reads": 1000,
    "params": { "...": "..." },
    "summary": {
      "total_reads": 1000,
      "median_qual": 39.0,
      "mean_gc": 50.12,
      "q30_rate": 0.9125,
      "pct_duplicates": null,
      "kmer_warnings": 0
    },
    "read_lengths": { "100": 1000 },
    "quality": { "1": { "q05": 20, "q25": 30, "q50": 37, "q75": 40, "q95": 41 } },
    "bases": { "1": { "A": 250, "C": 250, "G": 250, "T": 250 } },
    "gc": { "per_cycle": { "1": 50.0 }, "read_gc": { "50": 120 } },
    "kmers": { "ACGTA": { "obs_exp": 1.02 } },
    "duplicates": { "enabled": false, "rate": null, "count": null, "method": null },
    "qc": { "status": "pass", "warnings": [], "checks": { "...": "..." } }
  }
  ```

  For downstream discovery (such as a MultiQC module), write JSON reports using
  the `<sample>.fastqp.json` naming convention, e.g.:

  ```bash
  fastqp sample1.fastq.gz -a sample1 -j sample1.fastqp.json -o sample1_figures
  ```

QC thresholds and exit codes
----------------------------

QC thresholds can be passed on the command line or via `--qc-config FILE`
(a JSON object; explicit CLI flags override values from the config file):

```json
{
  "median_qual": 30,
  "kmer_slope": 2.0,
  "kmer_pvalue": 0.05,
  "max_dup_rate": 0.3,
  "min_reads": 1000,
  "min_q30_rate": 0.8
}
```

By default, QC threshold violations emit warnings to stderr and record
`"status": "fail"` in the JSON `qc` block while exiting `0`. Pass
`--fail-on-qc` to gate pipelines on QC status (all outputs are still written
before exiting):

| Exit code | Meaning |
|-----------|---------|
| `0` | Success (or QC warning without `--fail-on-qc`) |
| `1` | Input, configuration, or runtime error |
| `2` | Invalid command-line arguments |
| `3` | QC threshold failure with `--fail-on-qc` |

Batch mode
----------

Pass multiple input files or a `--manifest` file to run a batch where each
input produces its own `<sample>.zip` figure archive and per-sample data table
inside `-o/--output` (treated as an output directory):

```bash
fastqp sample1.fastq.gz sample2.fastq.gz -o qc_out \
  -j qc_out --combined qc_out/all_samples.tsv --header
```

Manifest files list one input path per line (blank lines and `#` comments are
ignored) and optionally accept a second tab-separated column to set custom
sample names:

```tsv
# path	sample_name
lane1/R1.fastq.gz	control_1
lane2/R1.fastq.gz	treated_1
```

Documentation & Library API
---------------------------

See [docs/analysis_modules.md](docs/analysis_modules.md) for detailed
descriptions of every analysis module, metric formula, output schema, and the
Python library API (`fastqp.cli.analyze`, `fastqp.FastqReader`, `fastqp.plots`,
and `fastqp.adapters`).

`-d/--count-duplicates` scans the entire input file (sampling is disabled) and
requires the `duplicates` extra described above. Note that the
`--aligned-only`, `--unaligned-only` and `--ignore-qcfail` filters only apply
to SAM/BAM input, which carries alignment and QC flags; they are ignored for
FASTQ. For SAM/BAM input, per-cycle base, quality and kmer statistics are
reported in the original read orientation (reverse-strand reads are
reverse-complemented), while the mismatch plot compares reads against the
reference orientation.

Changes
-------

See [releases page](https://github.com/mdshw5/fastqp/releases) for details.

Examples
--------

![quality heatmap](https://raw.github.com/mdshw5/fastqp/master/examples/example_qualmap.png)

![gc plot](https://raw.github.com/mdshw5/fastqp/master/examples/example_gc.png)

![gc distribution](https://raw.github.com/mdshw5/fastqp/master/examples/example_gcdist.png)

![nucleotide plot](https://raw.github.com/mdshw5/fastqp/master/examples/example_nucs.png)

![nucleotide mismatch plot](https://raw.github.com/mdshw5/fastqp/master/examples/example_mismatch.png)

![kmer distribution](https://raw.github.com/mdshw5/fastqp/master/examples/example_kmers.png)

![depth plot](https://raw.github.com/mdshw5/fastqp/master/examples/example_depth.png)

![quality percentiles](https://raw.github.com/mdshw5/fastqp/master/examples/example_quals.png)

![quality distribution](https://raw.github.com/mdshw5/fastqp/master/examples/example_qualdist.png)

![adapter kmer distribution](https://raw.github.com/mdshw5/fastqp/master/examples/example_adapters.png)


Acknowledgements
----------------
This project is freely licensed by the author, [Matthew Shirley](http://mattshirley.com), and
was completed under the mentorship financial support of Drs. [Sarah Wheelan](http://sjwheelan.som.jhmi.edu)
and [Vasan Yegnasubramanian](http://yegnalab.onc.jhmi.edu) at the Sidney Kimmel Comprehensive
Cancer Center in the Department of Oncology.
