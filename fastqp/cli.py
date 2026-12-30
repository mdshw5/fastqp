#!/usr/bin/python
# pylint: disable=bad-builtin

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from functools import reduce
import itertools
import json
import math
from operator import mul
import os
from subprocess import Popen, PIPE
import sys
import time
from zipfile import ZipFile

from scipy import stats
from simplesam import Reader, Sam

from fastqp import (FastqReader, __version__, bam_read_count, gc, mean,
                    padbases, percentile, reverse_complement, weighted_median,
                    window)
from fastqp.adapters import all_adapter_sequences
from fastqp.methylation import (MethylationStats, extract_read_methylation,
                                parse_sam_tags_safe)
from fastqp.plots import (adaptermerplot, convplot, depthplot, gcdist, gcplot,
                          kmerplot, mbiasplot, methdist, mismatchplot, nucplot,
                          qualdist, qualmap, qualplot)

JSON_SCHEMA_VERSION = 1
QC_FAIL_EXIT_CODE = 3

DEFAULT_QC_THRESHOLDS = {
    'median_qual': 30.0,
    'kmer_slope': 2.0,
    'kmer_pvalue': 0.05,
    'max_dup_rate': None,
    'min_reads': None,
    'min_q30_rate': None,
}


class Bunch:

    def __init__(self, adict):
        self.__dict__.update(adict)


@dataclass
class AnalysisResult:
    """Container for metrics computed from a single FASTQ/SAM/BAM input."""
    sample: str
    reads: int
    params: dict
    positions: list
    read_len: dict
    quantiles: list
    bases: list
    cycle_nuc: dict
    cycle_qual: dict
    pos_gc: list
    cycle_gc: dict
    cycle_kmers: dict
    observed_expected: dict
    bad_kmers: list
    adapter_kmers: set
    cycle_mismatch: dict
    is_aligned: bool
    duplicates: int
    count_duplicates: bool
    median_qual: float
    mean_gc: float
    q30_rate: float
    median_qual_threshold: float
    elapsed: float
    qc_checks: dict = field(default_factory=dict)
    qc_warnings: list = field(default_factory=list)
    methylation: object = None

    @property
    def duplicate_rate(self):
        if not self.count_duplicates or self.reads == 0:
            return None
        return self.duplicates / self.reads

    @property
    def qc_status(self):
        if any(check.get('status') == 'fail' for check in self.qc_checks.values()):
            return 'fail'
        return 'pass'


def _parse_base_probs(raw):
    """Parse and validate five comma-separated base probabilities for A,T,C,G,N."""
    parts = [part.strip() for part in str(raw).split(',')]
    if len(parts) != 5:
        sys.exit("--base-probs must specify 5 comma-separated probabilities for A,T,C,G,N.\n")
    try:
        probs = tuple(float(part) for part in parts)
    except ValueError:
        sys.exit("--base-probs must contain numeric probabilities for A,T,C,G,N.\n")
    if any(not math.isfinite(p) or p <= 0 or p > 1 for p in probs):
        sys.exit("--base-probs values must be finite numbers in (0, 1].\n")
    return probs


def _mismatch_events(stored_seq, ref, reverse, start, stop, leftlimit):
    """ Yield (cycle, ref_base, alt_base) mismatches in original-read cycles.

    ``stored_seq`` and ``ref`` are in the SAM/reference orientation. For
    reverse-strand reads the stored sequence is reverse-complemented relative
    to the original read, so a window of original-read cycles maps to the
    opposite end of the stored sequence.
    """
    length = len(stored_seq)
    if reverse:
        window_start = 0 if stop is None else length - stop
        window_stop = length - start
        stored = stored_seq[window_start:window_stop][::-1]
        ref_window = ref[window_start:window_stop][::-1]
    else:
        stored = stored_seq[start:stop]
        ref_window = ref[start:stop]
    for i, (base, ref_base) in enumerate(zip(stored, ref_window)):
        if base != ref_base:
            yield leftlimit + i, ref_base, base


def _is_real_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def resolve_qc_thresholds(args):
    """Resolve and validate QC thresholds (CLI flag > --qc-config > default)."""
    thresholds = dict(DEFAULT_QC_THRESHOLDS)
    qc_config_path = getattr(args, 'qc_config', None)
    if qc_config_path is not None:
        try:
            with open(qc_config_path, 'r') as fh:
                loaded = json.load(fh)
        except OSError as exc:
            sys.exit("Unable to read --qc-config file: %s\n" % exc)
        except ValueError as exc:
            sys.exit("Invalid JSON in --qc-config file %s: %s\n" % (qc_config_path, exc))
        if not isinstance(loaded, dict):
            sys.exit("--qc-config must contain a JSON object mapping threshold names to values.\n")
        unknown = sorted(set(loaded.keys()) - set(DEFAULT_QC_THRESHOLDS.keys()))
        if unknown:
            sys.exit("Unknown key(s) in --qc-config: %s. Valid keys: %s.\n" % (
                ', '.join(unknown), ', '.join(sorted(DEFAULT_QC_THRESHOLDS.keys()))))
        thresholds.update(loaded)

    for key in DEFAULT_QC_THRESHOLDS:
        cli_val = getattr(args, key, None)
        if cli_val is not None:
            thresholds[key] = cli_val

    if not _is_real_number(thresholds['median_qual']) or thresholds['median_qual'] < 0:
        sys.exit("QC threshold 'median_qual' must be a non-negative number.\n")
    thresholds['median_qual'] = float(thresholds['median_qual'])

    if not _is_real_number(thresholds['kmer_slope']) or thresholds['kmer_slope'] < 0:
        sys.exit("QC threshold 'kmer_slope' must be a non-negative number.\n")
    thresholds['kmer_slope'] = float(thresholds['kmer_slope'])

    if not _is_real_number(thresholds['kmer_pvalue']) or not (0 < thresholds['kmer_pvalue'] <= 1):
        sys.exit("QC threshold 'kmer_pvalue' must be a number in (0, 1].\n")
    thresholds['kmer_pvalue'] = float(thresholds['kmer_pvalue'])

    for rate_key in ('max_dup_rate', 'min_q30_rate'):
        val = thresholds[rate_key]
        if val is not None:
            if not _is_real_number(val) or not (0 <= val <= 1):
                sys.exit("QC threshold '%s' must be a number in [0, 1].\n" % rate_key)
            thresholds[rate_key] = float(val)

    min_reads = thresholds['min_reads']
    if min_reads is not None:
        if isinstance(min_reads, bool) or not isinstance(min_reads, int) or min_reads < 0:
            sys.exit("QC threshold 'min_reads' must be a non-negative integer.\n")

    return thresholds


def _normalize_args(arguments):
    """Copy a CLI argument dictionary and apply backwards-compatible defaults."""
    data = dict(arguments)
    data.setdefault('ignore_qcfail', False)
    data.setdefault('json', None)
    data.setdefault('text', None)
    data.setdefault('qc_config', None)
    data.setdefault('fail_on_qc', False)
    data.setdefault('manifest', None)
    data.setdefault('combined', None)
    data.setdefault('header', False)
    data.setdefault('methylation', False)
    data.setdefault('methylation_format', 'auto')
    data.setdefault('meth_threshold', 0.5)
    for key in DEFAULT_QC_THRESHOLDS:
        data.setdefault(key, None)
    return Bunch(data)


def _validate_meth_threshold(value):
    if not _is_real_number(value) or not (0 <= value <= 1):
        sys.exit("--meth-threshold must be a finite number in [0, 1].\n")
    return float(value)


_SAMPLE_EXTENSIONS = ('.fastq.gz', '.fq.gz', '.fastq', '.fq', '.sam', '.bam', '.gz')


def _derive_sample_name(path):
    """Derive a clean sample identifier from an input file path."""
    base = os.path.basename(os.fspath(path))
    lower = base.lower()
    for ext in _SAMPLE_EXTENSIONS:
        if lower.endswith(ext) and len(base) > len(ext):
            return base[:-len(ext)]
    stem, _ = os.path.splitext(base)
    return stem or base


def _read_manifest(manifest_path):
    """Read a batch manifest file of ``path`` or ``path<TAB>sample_name`` lines."""
    entries = []
    try:
        with open(manifest_path, 'r') as fh:
            for line_num, raw_line in enumerate(fh, start=1):
                line = raw_line.strip()
                if not line or line.startswith('#'):
                    continue
                parts = line.split('\t')
                if len(parts) == 1:
                    entries.append((parts[0].strip(), None))
                elif len(parts) == 2:
                    path_str, sample = parts[0].strip(), parts[1].strip()
                    if not path_str or not sample:
                        sys.exit("Invalid entry on line %d of manifest %s.\n" % (
                            line_num, manifest_path))
                    entries.append((path_str, sample))
                else:
                    sys.exit("Manifest line %d in %s has too many columns "
                             "(expected path or path<TAB>sample).\n" % (
                                 line_num, manifest_path))
    except OSError as exc:
        sys.exit("Unable to read --manifest file: %s\n" % exc)
    if not entries:
        sys.exit("Manifest file %s contains no input entries.\n" % manifest_path)
    return entries


def _collect_inputs(args):
    """Return ``(entries, is_batch)`` where each entry is ``(path, explicit_name)``."""
    raw_inputs = args.input
    if raw_inputs is None:
        positional = []
    elif isinstance(raw_inputs, (str, os.PathLike)):
        positional = [os.fspath(raw_inputs)]
    else:
        positional = [os.fspath(p) for p in raw_inputs]

    entries = [(path, None) for path in positional]
    if args.manifest:
        entries.extend(_read_manifest(args.manifest))

    if not entries:
        sys.exit("At least one input file or --manifest is required.\n")

    is_batch = len(entries) > 1 or bool(args.manifest)
    return entries, is_batch


def analyze(arguments):
    """Analyze a single FASTQ/SAM/BAM input and return an ``AnalysisResult``."""
    args = _normalize_args(arguments)
    priors = _parse_base_probs(args.base_probs)
    qc_thresholds = resolve_qc_thresholds(args)
    meth_threshold = _validate_meth_threshold(args.meth_threshold)

    if (args.leftlimit > 0) and (args.rightlimit > 0):
        if args.rightlimit < args.leftlimit:
            sys.exit("Left limit must be less than right limit.\n")

    owns_input = False
    if args.input == '-':
        input_fh = sys.stdin
    elif isinstance(args.input, (str, os.PathLike)):
        try:
            input_fh = open(args.input, 'r')
            owns_input = True
        except OSError as exc:
            sys.exit("%s\n" % exc)
    else:
        input_fh = args.input

    time_start = time.time()
    try:
        return _analyze_stream(input_fh, args, priors, qc_thresholds, meth_threshold, time_start)
    finally:
        if owns_input and not input_fh.closed:
            input_fh.close()


def _sam_line_length(read):
    """Estimate serialized SAM line length in bytes without parsing aux tags."""
    core = (
        read.qname, str(read.flag), read.rname, str(read.pos), str(read.mapq),
        read.cigar, read.rnext, str(read.pnext), str(read.tlen),
        read.seq, read.qual,
    )
    raw_tags = getattr(read, '_tags', ())
    n_fields = len(core) + len(raw_tags)
    return sum(len(f) for f in core) + sum(len(t) for t in raw_tags) + n_fields


def _analyze_stream(input_fh, args, priors, qc_thresholds, meth_threshold, time_start):
    if input_fh.name != '<stdin>':
        bsize = os.path.getsize(input_fh.name)

    est_counter = 0
    sample_lengths = []
    sample_binsizes = []
    act_nlines = 0
    name, ext = os.path.splitext(input_fh.name)
    if args.type:
        ext = '.' + args.type
    else:
        ext = ext.lower()
    if ext not in ['.fq', '.fastq', '.sam', '.bam', '.gz'] and input_fh.name != '<stdin>':
        sys.exit("Input file must end in either .sam, .bam, .fastq, or .fastq.gz\n")

    sample_name = args.name if args.name else input_fh.name

    # estimate the number of lines in input_fh if we can
    if ext in ['.fastq', '.fq']:
        with FastqReader(open(input_fh.name)) as fh:
            for read in fh:
                sample_lengths.append(len(read))
                sample_binsizes.append(len(str(read)))
                est_counter += 1
                if est_counter == 10000:
                    break
            if not sample_binsizes:
                sys.exit("The input file appears empty. Please check the file for data.")
            mean_bentry = mean(sample_binsizes)
            mean_len = mean(sample_lengths)
            est_nlines = int(bsize / mean_bentry)
            if not args.quiet:
                sys.stderr.write(
                    "At {bytes:.0f} bytes per read of {len:.0f} length "
                    "we estimate {est:,} reads in input file.\n".format(
                        bytes=mean_bentry, len=mean_len, est=est_nlines))
    elif ext == '.sam':
        with Reader(open(input_fh.name)) as fh:
            for read in fh:
                sample_lengths.append(len(read.seq) if read.seq != '*' else len(read))
                sample_binsizes.append(_sam_line_length(read))
                est_counter += 1
                if est_counter == 10000:
                    break
            if not sample_binsizes:
                sys.exit("The input file appears empty. Please check the file for data.")
            mean_bentry = mean(sample_binsizes)
            mean_len = mean(sample_lengths)
            est_nlines = int(bsize / mean_bentry)
            if not args.quiet:
                sys.stderr.write(
                    "At {bytes:.0f} bytes per read of {len:.0f} length "
                    "we estimate {est:,} reads in input file.\n".format(
                        bytes=mean_bentry, len=mean_len, est=est_nlines))
    elif ext == '.bam':
        try:
            est_nlines = sum(bam_read_count(input_fh.name))
        except OSError:
            sys.exit("BAM support requires 'samtools' to be installed and "
                     "available on PATH.\n")
        if not args.quiet:
            sys.stderr.write("{est:,} reads in input file.\n".format(est=est_nlines))
    elif ext == '.gz':
        if args.binsize:
            n = args.binsize
            est_nlines = None
            if not args.quiet:
                sys.stderr.write(
                    "Reading from gzipped file, bin size (-s) set to {binsize:n}.\n".format(
                        binsize=n))
        else:
            sys.stderr.write(
                "Gzipped file detected. Reading file to determine bin size (-s).\n")
            p1 = Popen(['gzip', '-dc', input_fh.name], stdout=PIPE)
            p2 = Popen(['wc', '-l'], stdin=p1.stdout, stdout=PIPE)
            p1.stdout.close()
            est_nlines, _ = p2.communicate()
            p1.wait()
            est_nlines = int(est_nlines) // 4
            if not args.quiet:
                sys.stderr.write(
                    "{est:,} reads in input file.\n".format(est=est_nlines))
    elif name == '<stdin>':
        n = args.binsize if args.binsize else 1
        if not args.quiet:
            sys.stderr.write(
                "Reading from <stdin>, bin size (-s) set to {binsize:n}.\n".format(
                    binsize=n))
        est_nlines = None

    if est_nlines == 0:
        sys.exit("The input file appears empty. Please check the file for data.")
    elif est_nlines is not None:
        if args.binsize:
            n = args.binsize
        else:
            nf = math.floor(est_nlines / args.nreads)
            n = int(nf) if nf >= 1 else 1
        if not args.quiet:
            sys.stderr.write("Bin size (-s) set to {binsize:n}.\n".format(binsize=n))

    if ext in ['.sam', '.bam']:
        infile = Reader(input_fh)
    else:
        infile = FastqReader(input_fh, ext=ext)

    read_len = defaultdict(int)
    cycle_nuc = defaultdict(lambda: defaultdict(int))
    cycle_qual = defaultdict(lambda: defaultdict(int))
    cycle_gc = defaultdict(int)
    cycle_kmers = defaultdict(lambda: defaultdict(int))
    cycle_mismatch = {'C': defaultdict(lambda: defaultdict(int)),
                      'G': defaultdict(lambda: defaultdict(int)),
                      'A': defaultdict(lambda: defaultdict(int)),
                      'T': defaultdict(lambda: defaultdict(int))}

    if args.count_duplicates:
        n = 1
        if not args.quiet:
            sys.stderr.write("--count-duplicates requires a full-file scan; "
                             "sampling disabled.\n")
        try:
            from pybloom_live import ScalableBloomFilter
        except ImportError:
            try:
                from pybloom import ScalableBloomFilter
            except ImportError:
                sys.exit("--count-duplicates requires the optional 'pybloom-live' "
                         "package:\n    pip install 'fastqp[duplicates]'\n")
        bloom_filter = ScalableBloomFilter(
            mode=ScalableBloomFilter.SMALL_SET_GROWTH)

    duplicates = 0
    percent_complete = 10
    start = args.leftlimit - 1
    stop = args.rightlimit if args.rightlimit > 0 else None
    is_aligned = isinstance(infile, Reader)
    meth_stats = (
        MethylationStats(fmt=args.methylation_format, threshold=meth_threshold)
        if args.methylation and is_aligned else None
    )
    if (args.aligned_only or args.unaligned_only or args.ignore_qcfail) and not is_aligned:
        if not args.quiet:
            sys.stderr.write("--aligned-only, --unaligned-only and --ignore-qcfail "
                             "only apply to SAM/BAM input; ignoring for FASTQ.\n")
    if args.methylation and not is_aligned and not args.quiet:
        sys.stderr.write("--methylation only applies to SAM/BAM input; ignoring for FASTQ.\n")
    try:
        reads = itertools.islice(infile, 0, None, n)

        for read in reads:
            stored_seq = None
            orig_seq = None
            if isinstance(read, Sam):
                if args.ignore_qcfail and not read.passing:
                    continue
                if args.aligned_only and not read.mapped:
                    continue
                elif args.unaligned_only and read.mapped:
                    continue
                # Populate read._cache['tags'] with B-array-aware parser so
                # ML:B:C tags never break simplesam's read.parse_md().
                parse_sam_tags_safe(read)
                stored_seq = read.seq
                if read.reverse:
                    orig_seq = reverse_complement(stored_seq)
                    qual = read.qual[::-1]
                else:
                    orig_seq = stored_seq
                    qual = read.qual
                seq = orig_seq
            else:
                seq = read.seq
                qual = read.qual

            # Apply the left/right cycle limits in original-read orientation
            seq = seq[start:stop]
            qual = qual[start:stop]
            if len(seq) == 0:
                act_nlines += n
                continue
            cycle_gc[gc(seq)] += 1

            if meth_stats is not None and isinstance(read, Sam):
                detected_fmt, meth_calls = extract_read_methylation(
                    read, stored_seq, orig_seq,
                    fmt=args.methylation_format, threshold=meth_threshold)
                if meth_calls is not None:
                    meth_stats.add_read(detected_fmt, meth_calls, start, stop)

            if args.count_duplicates:
                if seq in bloom_filter:
                    duplicates += 1
                else:
                    bloom_filter.add(seq)

            for i, (s, q) in enumerate(zip(seq, qual)):
                cycle_nuc[args.leftlimit + i][s] += 1
                cycle_qual[args.leftlimit + i][q] += 1
            read_len[len(qual)] += 1

            for i, kmer in enumerate(window(seq, n=args.kmer)):
                cycle_kmers[args.leftlimit + i][kmer] += 1

            if isinstance(read, Sam) and read.mapped:
                try:
                    ref = read.parse_md()
                    for cycle, ref_base, alt_base in _mismatch_events(
                            stored_seq, ref, read.reverse, start, stop,
                            args.leftlimit):
                        try:
                            cycle_mismatch[ref_base][cycle][alt_base] += 1
                        except KeyError:
                            pass
                except KeyError:
                    pass

            if est_nlines is not None:
                if (act_nlines / est_nlines) * 100 >= percent_complete:
                    sys.stderr.write(
                        "Approximately {0:n}% complete at read {1:,} in {2}\n".format(
                            percent_complete,
                            act_nlines,
                            time.strftime('%H:%M:%S', time.gmtime(time.time() - time_start))))
                    percent_complete += 10
            act_nlines += n
    finally:
        if ext == '.gz':
            infile.file.close()
        elif is_aligned and hasattr(infile, 'close'):
            infile.close()

    if act_nlines == 0:
        sys.exit("No reads were analysed (empty input or all reads filtered). "
                 "Please check the input and filters.\n")

    positions = sorted(cycle_qual.keys())
    if not positions:
        sys.exit("No cycles remained after applying the left/right cycle "
                 "limits. Check the input read lengths and -ll/-rl.\n")

    basecalls = [cycle_nuc[k].keys() for k in sorted(cycle_nuc.keys())]
    bases = sorted(set(itertools.chain.from_iterable(basecalls)))
    pad = padbases(bases)
    for counts in cycle_nuc.values():
        pad(counts)

    quantile_values = [0.05, 0.25, 0.5, 0.75, 0.95]
    quantiles = []
    all_qual_counts = Counter()
    # replace ASCII quality with integer
    for _, v in sorted(cycle_qual.items()):
        for q in tuple(v.keys()):
            v[ord(str(q)) - 33] = v.pop(q)
        all_qual_counts.update(v)
        quantiles.append([percentile(v, p) for p in quantile_values])

    median_qual = weighted_median(all_qual_counts)
    total_bases = sum(all_qual_counts.values())
    q30_bases = sum(count for score, count in all_qual_counts.items() if score >= 30)
    q30_rate = q30_bases / total_bases if total_bases > 0 else 0.0

    total_gc_reads = sum(cycle_gc.values())
    mean_gc = (
        sum(gc_val * count for gc_val, count in cycle_gc.items()) / total_gc_reads
        if total_gc_reads > 0 else 0.0
    )

    # build kmer set of known adapter sequences
    adapter_kmers = set()
    for adapter in all_adapter_sequences:
        for kmer in window(adapter, n=args.kmer):
            adapter_kmers.add(kmer)

    # test for nonuniform kmer profiles and calculate obs/exp
    observed_expected = {}
    all_kmers = [cycle_kmers[k].keys() for k in sorted(cycle_kmers.keys())]
    kmers = set(itertools.chain.from_iterable(all_kmers))
    bad_kmers = []
    sequenced_bases = sum(l * count for l, count in read_len.items())
    for kmer in kmers:
        kmer_counts = [(i, cycle_kmers[i][kmer])
                       for i in sorted(cycle_kmers.keys())]
        expected_fraction = reduce(
            mul, (p ** kmer.count(b) for b, p in zip(('A', 'T', 'C', 'G', 'N'), priors)), 1)
        expected = expected_fraction * sequenced_bases
        observed_expected[kmer] = (
            sum(count for _, count in kmer_counts) / expected if expected > 0 else 0.0
        )
        if len(kmer_counts) >= 2:
            slope, _, _, p_value, _ = stats.linregress(*zip(*kmer_counts))
            if abs(slope) > qc_thresholds['kmer_slope'] and p_value < qc_thresholds['kmer_pvalue']:
                bad_kmers.append((kmer, slope, p_value))
    bad_kmers = sorted(bad_kmers, key=lambda x: x[2])[:10]

    pos_gc = []
    for i in positions:
        try:
            pg = sum([cycle_nuc[i]['C'], cycle_nuc[i]['G']]) / sum([
                cycle_nuc[i]['C'],
                cycle_nuc[i]['G'],
                cycle_nuc[i]['A'],
                cycle_nuc[i]['T'],
            ]) * 100
        except ZeroDivisionError:
            pg = 0  # https://github.com/mdshw5/fastqp/issues/26
        pos_gc.append(pg)

    detected_type = ext.lstrip('.') if ext else 'stdin'
    params = {
        'nreads': args.nreads,
        'binsize': args.binsize,
        'kmer': args.kmer,
        'leftlimit': args.leftlimit,
        'rightlimit': args.rightlimit,
        'type': detected_type,
        'base_probs': list(priors),
        'count_duplicates': bool(args.count_duplicates),
        'aligned_only': bool(args.aligned_only),
        'unaligned_only': bool(args.unaligned_only),
        'ignore_qcfail': bool(args.ignore_qcfail),
        'methylation': bool(args.methylation),
        'methylation_format': args.methylation_format,
        'meth_threshold': meth_threshold,
        'qc_thresholds': dict(qc_thresholds),
    }

    qc_checks = {
        'median_qual': {
            'value': median_qual,
            'threshold': qc_thresholds['median_qual'],
            'status': 'fail' if median_qual < qc_thresholds['median_qual'] else 'pass',
        },
        'kmers': {
            'count': len(bad_kmers),
            'slope_threshold': qc_thresholds['kmer_slope'],
            'pvalue_threshold': qc_thresholds['kmer_pvalue'],
            'flagged': [
                {'kmer': kmer, 'slope': float(slope), 'p_value': float(p_value)}
                for kmer, slope, p_value in bad_kmers
            ],
            'status': 'fail' if bad_kmers else 'pass',
        },
    }
    qc_warnings = []
    for kmer in bad_kmers:
        qc_warnings.append(
            "KmerWarning: kmer %s has a non-uniform profile (slope = %s, p = %s)." % kmer
        )
    if median_qual < qc_thresholds['median_qual']:
        qc_warnings.append(
            "QualityWarning: median base quality score is %s." % median_qual
        )

    if qc_thresholds['min_reads'] is not None:
        min_reads = qc_thresholds['min_reads']
        passed = act_nlines >= min_reads
        qc_checks['min_reads'] = {
            'value': act_nlines,
            'threshold': min_reads,
            'status': 'pass' if passed else 'fail',
        }
        if not passed:
            qc_warnings.append(
                "ReadsWarning: analysed read count %d is below threshold %d." % (
                    act_nlines, min_reads)
            )

    if qc_thresholds['min_q30_rate'] is not None:
        min_q30 = qc_thresholds['min_q30_rate']
        passed = q30_rate >= min_q30
        qc_checks['min_q30_rate'] = {
            'value': round(q30_rate, 6),
            'threshold': min_q30,
            'status': 'pass' if passed else 'fail',
        }
        if not passed:
            qc_warnings.append(
                "Q30Warning: Q30 base fraction %.4f is below threshold %.4f." % (
                    q30_rate, min_q30)
            )

    if qc_thresholds['max_dup_rate'] is not None:
        max_dup = qc_thresholds['max_dup_rate']
        if args.count_duplicates:
            dup_rate = duplicates / act_nlines
            passed = dup_rate <= max_dup
            qc_checks['max_dup_rate'] = {
                'value': dup_rate,
                'threshold': max_dup,
                'status': 'pass' if passed else 'fail',
            }
            if not passed:
                qc_warnings.append(
                    "DuplicateWarning: duplication rate %.4f exceeds threshold %.4f." % (
                        dup_rate, max_dup)
                )
        else:
            qc_checks['max_dup_rate'] = {
                'value': None,
                'threshold': max_dup,
                'status': 'skipped',
            }
            if not args.quiet:
                sys.stderr.write(
                    "Note: --max-dup-rate requires -d/--count-duplicates; check skipped.\n"
                )

    if meth_stats is not None and not meth_stats.has_data and not args.quiet:
        sys.stderr.write(
            "Note: --methylation enabled, but no matching methylation tags "
            "(MM/ML or XM) were found.\n"
        )

    elapsed = time.time() - time_start
    return AnalysisResult(
        sample=sample_name,
        reads=act_nlines,
        params=params,
        positions=positions,
        read_len=read_len,
        quantiles=quantiles,
        bases=bases,
        cycle_nuc=cycle_nuc,
        cycle_qual=cycle_qual,
        pos_gc=pos_gc,
        cycle_gc=cycle_gc,
        cycle_kmers=cycle_kmers,
        observed_expected=observed_expected,
        bad_kmers=bad_kmers,
        adapter_kmers=adapter_kmers,
        cycle_mismatch=cycle_mismatch,
        is_aligned=is_aligned,
        duplicates=duplicates,
        count_duplicates=bool(args.count_duplicates),
        median_qual=median_qual,
        mean_gc=mean_gc,
        q30_rate=q30_rate,
        median_qual_threshold=qc_thresholds['median_qual'],
        elapsed=elapsed,
        qc_checks=qc_checks,
        qc_warnings=qc_warnings,
        methylation=meth_stats,
    )


TSV_HEADER = "sample\tobservation\tcycle\tvalue\n"


def write_tsv(result, stream, include_header=False):
    """Write tidy 4-column TSV rows for ``result`` to ``stream``."""
    if include_header:
        stream.write(TSV_HEADER)
    sample_name = result.sample
    stream.write("{row}\t{column}\t{pos}\t{value:n}\n".format(
        row=sample_name, column='reads', pos='None', value=result.reads))

    for cycle, count in result.read_len.items():
        stream.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(
            row=sample_name, column='read_len', pos=cycle, value=count))

    for i, position in enumerate(result.positions):
        for col, q_val in zip(('q05', 'q25', 'q50', 'q75', 'q95'), result.quantiles[i]):
            stream.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(
                row=sample_name, column=col, pos=position, value=q_val))

    for base in result.bases:
        for position in result.positions:
            stream.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(
                row=sample_name, column=base, pos=position,
                value=result.cycle_nuc[position][base]))

    for i, position in enumerate(result.positions):
        stream.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(
            row=sample_name, column='pos_gc', pos=position, value=result.pos_gc[i]))

    for i in range(101):
        stream.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(
            row=sample_name, column='read_gc', pos=i, value=result.cycle_gc[i]))

    for kmer, obs_exp in sorted(result.observed_expected.items(), key=lambda x: x[1]):
        stream.write("{row}\t{column}\t{pos}\t{value:n}\n".format(
            row=sample_name, column=kmer, pos='None', value=obs_exp))

    if result.count_duplicates:
        stream.write("{row}\t{column}\t{pos}\t{value:n}\n".format(
            row=sample_name, column='duplicate', pos='None',
            value=result.duplicate_rate))

    if result.methylation is not None and result.methylation.has_data:
        for position in result.positions:
            metrics = result.methylation.cycle_metrics(position)
            if metrics is None:
                continue
            if metrics['cpg_meth_pct'] is not None:
                stream.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(
                    row=sample_name, column='cpg_meth', pos=position,
                    value=metrics['cpg_meth_pct']))
            if metrics['non_cpg_conv_pct'] is not None:
                stream.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(
                    row=sample_name, column='non_cpg_conv', pos=position,
                    value=metrics['non_cpg_conv_pct']))
            stream.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(
                row=sample_name, column='cytosine_conv', pos=position,
                value=metrics['all_c_conv_pct']))
        for pct in range(101):
            stream.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(
                row=sample_name, column='read_meth', pos=pct,
                value=result.methylation.read_methyl_pct[pct]))


def result_to_dict(result):
    """Serialize ``AnalysisResult`` into the versioned JSON / MultiQC schema."""
    dup_rate = result.duplicate_rate
    pct_duplicates = round(dup_rate * 100.0, 4) if dup_rate is not None else None
    return {
        'schema_version': JSON_SCHEMA_VERSION,
        'fastqp_version': __version__,
        'sample': result.sample,
        'reads': result.reads,
        'params': result.params,
        'summary': {
            'total_reads': result.reads,
            'median_qual': result.median_qual,
            'mean_gc': round(result.mean_gc, 4),
            'q30_rate': round(result.q30_rate, 6),
            'pct_duplicates': pct_duplicates,
            'kmer_warnings': len(result.bad_kmers),
        },
        'read_lengths': {
            str(cycle): int(count)
            for cycle, count in sorted(result.read_len.items())
        },
        'quality': {
            str(position): {
                'q05': result.quantiles[i][0],
                'q25': result.quantiles[i][1],
                'q50': result.quantiles[i][2],
                'q75': result.quantiles[i][3],
                'q95': result.quantiles[i][4],
            }
            for i, position in enumerate(result.positions)
        },
        'bases': {
            str(position): {
                base: int(result.cycle_nuc[position][base])
                for base in result.bases
            }
            for position in result.positions
        },
        'gc': {
            'per_cycle': {
                str(position): round(float(result.pos_gc[i]), 4)
                for i, position in enumerate(result.positions)
            },
            'read_gc': {
                str(i): int(result.cycle_gc[i])
                for i in range(101)
            },
        },
        'kmers': {
            kmer: {'obs_exp': float(obs_exp)}
            for kmer, obs_exp in sorted(result.observed_expected.items(), key=lambda x: x[1])
        },
        'duplicates': {
            'enabled': result.count_duplicates,
            'rate': dup_rate,
            'count': result.duplicates if result.count_duplicates else None,
            'method': 'bloom' if result.count_duplicates else None,
        },
        'methylation': (
            result.methylation.to_dict(result.positions)
            if result.methylation is not None else {'enabled': False}
        ),
        'qc': {
            'status': result.qc_status,
            'warnings': list(result.qc_warnings),
            'checks': result.qc_checks,
        },
    }


def write_json(result, stream):
    """Write ``result`` as formatted JSON to ``stream``."""
    json.dump(result_to_dict(result), stream, indent=2)
    stream.write('\n')


def write_figures(result, output_base):
    """Render all plots for ``result`` into ``<output_base>.zip``."""
    with ZipFile(output_base + '.zip', mode='w') as zip_archive:
        fig_kw = {'figsize': (8, 6)}
        qualplot(result.positions, result.quantiles, zip_archive, fig_kw)
        qualdist(result.cycle_qual.values(), zip_archive, fig_kw)
        qualmap(result.cycle_qual, zip_archive, fig_kw)
        depthplot(result.read_len, zip_archive, fig_kw)
        gcplot(result.positions, result.pos_gc, zip_archive, fig_kw)
        gcdist(result.cycle_gc, zip_archive, fig_kw)
        nucplot(result.positions, set(result.bases), result.cycle_nuc, zip_archive, fig_kw)
        kmerplot(result.positions, result.cycle_kmers, zip_archive,
                 [fields[0] for fields in result.bad_kmers], fig_kw)
        adaptermerplot(result.positions, result.cycle_kmers,
                       result.adapter_kmers, zip_archive, fig_kw)
        if result.is_aligned:
            mismatchplot(result.positions, result.cycle_mismatch, zip_archive, fig_kw)
        if result.methylation is not None and result.methylation.has_data:
            mbiasplot(result.positions, result.methylation, zip_archive, fig_kw)
            convplot(result.positions, result.methylation, zip_archive, fig_kw)
            methdist(result.methylation.read_methyl_pct, zip_archive, fig_kw)


def emit_summary(result, quiet=False):
    """Write run summary and QC warnings to stderr unless ``quiet`` is set."""
    if quiet:
        return
    sys.stderr.write(
        "There were {counts:,} reads in the file. Analysis finished in {sec}.\n".format(
            counts=result.reads,
            sec=time.strftime('%H:%M:%S', time.gmtime(result.elapsed))))
    for warning in result.qc_warnings:
        sys.stderr.write(warning + '\n')


def _write_output(path, writer, result, **kwargs):
    if path == '-':
        writer(result, sys.stdout, **kwargs)
    else:
        with open(path, 'w') as fh:
            writer(result, fh, **kwargs)


def write_combined_tsv(results, path, include_header=False):
    """Write concatenated tidy TSV rows for multiple ``AnalysisResult`` objects."""
    if path == '-':
        stream = sys.stdout
        owns = False
    else:
        stream = open(path, 'w')
        owns = True
    try:
        if include_header:
            stream.write(TSV_HEADER)
        for result in results:
            write_tsv(result, stream, include_header=False)
    finally:
        if owns:
            stream.close()


def _run_batch(arguments, args, entries):
    if any(path == '-' for path, _ in entries):
        sys.exit("Standard input (-) cannot be used in batch mode.\n")
    if args.name:
        sys.exit("-a/--name cannot be used in batch mode; use a two-column "
                 "--manifest (path<TAB>name) to assign custom sample names.\n")
    if args.text == '-':
        sys.exit("Cannot write per-sample --text to stdout (-) in batch mode; "
                 "use --combined - instead.\n")
    if args.json == '-':
        sys.exit("Cannot write per-sample --json to stdout (-) in batch mode; "
                 "specify an output directory for --json.\n")

    # Validate global options and input existence before creating output directories
    _parse_base_probs(args.base_probs)
    resolve_qc_thresholds(args)
    _validate_meth_threshold(args.meth_threshold)

    resolved_entries = []
    seen_names = set()
    duplicates = []
    for path, explicit_name in entries:
        sample_name = explicit_name if explicit_name else _derive_sample_name(path)
        if sample_name in seen_names:
            duplicates.append(sample_name)
        seen_names.add(sample_name)
        resolved_entries.append((path, sample_name))
    if duplicates:
        sys.exit("Duplicate sample name(s) in batch: %s. Use a two-column "
                 "--manifest (path<TAB>name) to assign unique names.\n" % (
                     ', '.join(sorted(set(duplicates)))))

    for path, _ in resolved_entries:
        if not os.path.exists(path):
            sys.exit("Input file not found: %s\n" % path)

    out_dir = args.output
    os.makedirs(out_dir, exist_ok=True)
    text_dir = args.text
    json_dir = args.json
    if text_dir is None and json_dir is None:
        text_dir = out_dir
    if text_dir is not None:
        os.makedirs(text_dir, exist_ok=True)
    if json_dir is not None:
        os.makedirs(json_dir, exist_ok=True)

    results = []
    for path, sample_name in resolved_entries:
        sample_args = dict(arguments)
        sample_args['input'] = path
        sample_args['name'] = sample_name
        sample_args['manifest'] = None

        time_start = time.time()
        result = analyze(sample_args)
        if text_dir is not None:
            _write_output(os.path.join(text_dir, sample_name + '.tsv'),
                          write_tsv, result, include_header=args.header)
        if json_dir is not None:
            _write_output(os.path.join(json_dir, sample_name + '.fastqp.json'),
                          write_json, result)
        write_figures(result, os.path.join(out_dir, sample_name))
        result.elapsed = time.time() - time_start
        emit_summary(result, quiet=args.quiet)
        results.append(result)

    if args.combined is not None:
        write_combined_tsv(results, args.combined, include_header=args.header)

    if args.fail_on_qc and any(res.qc_status == 'fail' for res in results):
        sys.exit(QC_FAIL_EXIT_CODE)
    return results


def run(arguments):
    """Read FASTQ or SAM/BAM input(s), tabulate metrics, and write outputs.

    ``arguments`` is a dictionary so callers can invoke this programmatically.
    Returns an ``AnalysisResult`` for single-file runs, or a list of
    ``AnalysisResult`` objects in batch mode.
    """
    args = _normalize_args(arguments)
    entries, is_batch = _collect_inputs(args)
    if is_batch:
        return _run_batch(arguments, args, entries)

    single_path, _ = entries[0]
    single_args = dict(arguments)
    single_args['input'] = single_path

    text_target = args.text
    json_target = args.json
    if text_target is None and json_target is None and args.combined is None:
        text_target = '-'
    stdout_targets = [
        name for name, val in (('--text', text_target), ('--json', json_target),
                               ('--combined', args.combined))
        if val == '-'
    ]
    if len(stdout_targets) > 1:
        sys.exit("Cannot write multiple outputs (%s) to stdout (-).\n" % (
            ', '.join(stdout_targets)))

    time_start = time.time()
    result = analyze(single_args)

    if text_target is not None:
        _write_output(text_target, write_tsv, result, include_header=args.header)
    if json_target is not None:
        _write_output(json_target, write_json, result)
    if args.combined is not None:
        write_combined_tsv([result], args.combined, include_header=args.header)

    write_figures(result, args.output)
    result.elapsed = time.time() - time_start
    emit_summary(result, quiet=args.quiet)
    if args.fail_on_qc and result.qc_status == 'fail':
        sys.exit(QC_FAIL_EXIT_CODE)
    return result


def build_parser():
    parser = argparse.ArgumentParser(
        prog='fastqp', description="simple NGS read quality assessment using Python")
    parser.add_argument(
        'input', nargs='*', type=str,
        help="input file(s) (.sam, .bam, .fq, or .fastq(.gz)) or stdin (-)")
    parser.add_argument('-m', '--manifest', type=str, default=None, metavar='FILE',
                        help="file listing input paths for batch processing (one per line, "
                             "optional path<TAB>sample_name; ignores blank lines and # comments)")
    parser.add_argument('-q', '--quiet', action="store_true", default=False,
                        help="do not print any messages (default: %(default)s)")
    parser.add_argument('-a', '--name', type=str,
                        help='sample name identifier for text and graphics output '
                             '(single-input mode only; default: input file name)')
    parser.add_argument('-p', '--base-probs', type=str, default='0.25,0.25,0.25,0.25,0.1',
                        help='probabilities for observing A,T,C,G,N in reads (default: %(default)s)')
    parser.add_argument('-k', '--kmer', type=int, default=5, choices=range(2, 8),
                        help='length of kmer for over-represented kmer counts (default: %(default)s)')
    parser.add_argument('-o', '--output', type=str, default='fastqp_figures',
                        help="base name for the output ZIP of figures, or output directory in "
                             "batch mode (default: %(default)s)")
    parser.add_argument('-e', '--text', type=str, default=None,
                        help="file name for tidy text output (or - for stdout), or output "
                             "directory in batch mode (default: - unless --json is specified)")
    parser.add_argument('-j', '--json', type=str, default=None,
                        help="file name for versioned JSON output (<sample>.fastqp.json, or - for "
                             "stdout), or output directory in batch mode (default: %(default)s)")
    parser.add_argument('--combined', type=str, default=None, metavar='FILE',
                        help="write a concatenated tidy TSV table across all analysed samples "
                             "(or - for stdout) (default: %(default)s)")
    parser.add_argument('--header', action="store_true", default=False,
                        help="prepend a column header row to tidy TSV output (default: %(default)s)")
    parser.add_argument('-t', '--type', type=str, default=None,
                        choices=['fastq', 'gz', 'sam', 'bam'], help="file type (default: auto)")
    parser.add_argument('-ll', '--leftlimit', type=int, default=1,
                        help="leftmost cycle limit (default: %(default)s)")
    parser.add_argument('-rl', '--rightlimit', type=int, default=-1,
                        help="rightmost cycle limit (-1 for none) (default: %(default)s)")
    parser.add_argument('-mq', '--median-qual', type=float, default=None,
                        help="median quality threshold for failing QC (default: 30)")
    parser.add_argument('--kmer-slope', type=float, default=None,
                        help="minimum absolute slope for flagging non-uniform k-mers (default: 2.0)")
    parser.add_argument('--kmer-pvalue', type=float, default=None,
                        help="maximum p-value for flagging non-uniform k-mers (default: 0.05)")
    parser.add_argument('--max-dup-rate', type=float, default=None,
                        help="maximum allowed duplication rate in [0, 1] when -d is enabled (default: None)")
    parser.add_argument('--min-reads', type=int, default=None,
                        help="minimum analysed read count required to pass QC (default: None)")
    parser.add_argument('--min-q30-rate', type=float, default=None,
                        help="minimum fraction of bases with Phred score >= 30 in [0, 1] (default: None)")
    parser.add_argument('--qc-config', type=str, default=None, metavar='FILE',
                        help="JSON file of QC thresholds (explicit CLI flags take precedence)")
    parser.add_argument('--fail-on-qc', action="store_true", default=False,
                        help="exit with status 3 if any enabled QC check fails (default: %(default)s)")

    sampling_group = parser.add_mutually_exclusive_group()
    sampling_group.add_argument('-s', '--binsize', type=int,
                                help='number of reads to bin for sampling (default: auto)')
    sampling_group.add_argument('-n', '--nreads', type=int, default=2000000,
                                help='number of reads sample from input (default: %(default)s)')
    sampling_group.add_argument('-d', '--count-duplicates', action="store_true", default=False,
                                help="calculate sequence duplication rate; disables sampling and "
                                     "scans the whole file (default: %(default)s)")

    align_group = parser.add_mutually_exclusive_group()
    align_group.add_argument('--aligned-only', action="store_true",
                             default=False, help="only aligned reads (default: %(default)s)")
    align_group.add_argument('--unaligned-only', action="store_true",
                             default=False, help="only unaligned reads (default: %(default)s)")
    parser.add_argument('--ignore-qcfail', action="store_true", default=False,
                        help="skip reads flagged as vendor QC fail (SAM/BAM FLAG 0x200; "
                             "no effect on FASTQ) (default: %(default)s)")
    parser.add_argument('--methylation', action="store_true", default=False,
                        help="summarize cytosine methylation and conversion statistics from "
                             "SAM/BAM tags (SAMtags MM/ML/MN including bobbypin, or Bismark XM) "
                             "(default: %(default)s)")
    parser.add_argument('--methylation-format', type=str, default='auto',
                        choices=['auto', 'samtags', 'bismark'],
                        help="methylation tag format to decode when --methylation is enabled "
                             "(default: %(default)s)")
    parser.add_argument('--meth-threshold', type=float, default=0.5,
                        help="minimum ML/255 probability in [0, 1] to call a SAMtags MM/ML "
                             "site methylated (default: %(default)s)")
    return parser


def main(ext_args=None):
    parser = build_parser()
    if ext_args is not None:
        args = parser.parse_args(ext_args)
    else:
        args = parser.parse_args()
    arguments = vars(args)
    run(arguments)


if __name__ == "__main__":
    main()
