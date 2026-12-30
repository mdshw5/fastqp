#!/usr/bin/python
# pylint: disable=bad-builtin

import os
import sys
import argparse
import itertools
import math
import time
from fastqp import (FastqReader, padbases, percentile, mean, bam_read_count,
                    gc, window, reverse_complement)
from fastqp.plots import qualplot, qualdist, qualmap, nucplot, depthplot, gcplot, gcdist, kmerplot, mismatchplot, adaptermerplot
from fastqp.adapters import all_adapter_sequences
from collections import defaultdict
from simplesam import Reader, Sam
from subprocess import Popen, PIPE
from scipy import stats
from operator import mul
from functools import reduce


class Bunch:

    def __init__(self, adict):
        self.__dict__.update(adict)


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


def run(arguments):
    """ read FASTQ or SAM and tabulate basic metrics
    arguments is a dictionary so that we can call this as a function """
    arguments = dict(arguments)
    priors = _parse_base_probs(arguments['base_probs'])
    owns_input = False
    if arguments['input'] == '-':
        arguments['input'] = sys.stdin
    else:
        try:
            arguments['input'] = open(arguments['input'], 'r')
            owns_input = True
        except OSError as exc:
            sys.exit("%s\n" % exc)
    args = Bunch(arguments)  # convert back to an argparse namespace
    # keep programmatic run({...}) callers working when new options are added
    if not hasattr(args, 'ignore_qcfail'):
        args.ignore_qcfail = False
    time_start = time.time()
    try:
        _run_analysis(args, priors, time_start)
    finally:
        if owns_input and not args.input.closed:
            args.input.close()


def _run_analysis(args, priors, time_start):
    if args.input.name != '<stdin>':
        bsize = os.path.getsize(args.input.name)

    est_counter = int()
    sample_lengths = list()
    sample_binsizes = list()
    act_nlines = int()
    name, ext = os.path.splitext(args.input.name)
    if (args.leftlimit > 0) and (args.rightlimit > 0):
        if args.rightlimit < args.leftlimit:
            sys.exit("Left limit must be less than right limit.\n")
    if args.type:
        ext = '.' + args.type
    else:
        ext = ext.lower()
    if ext not in ['.fq', '.fastq', '.sam', '.bam', '.gz'] and args.input.name != '<stdin>':
        sys.exit("Input file must end in either .sam, .bam, .fastq, or .fastq.gz\n")

    if args.name:
        sample_name = args.name
    else:
        sample_name = args.input.name

    # estimate the number of lines in args.input if we can
    if ext in ['.fastq', '.fq']:
        with FastqReader(open(args.input.name)) as fh:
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
                sys.stderr.write("At {bytes:.0f} bytes per read of {len:.0f} length "
                                 "we estimate {est:,} reads in input file.\n".format(bytes=mean_bentry,
                                                                                     len=mean_len,
                                                                                     est=est_nlines))
    elif ext == '.sam':
        with Reader(open(args.input.name)) as fh:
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
                sys.stderr.write("At {bytes:.0f} bytes per read of {len:.0f} length "
                                 "we estimate {est:,} reads in input file.\n".format(bytes=mean_bentry,
                                                                                     len=mean_len,
                                                                                     est=est_nlines))
    elif ext == '.bam':
        try:
            est_nlines = sum(bam_read_count(args.input.name))
        except OSError:
            sys.exit("BAM support requires 'samtools' to be installed and "
                     "available on PATH.\n")
        if not args.quiet:
            sys.stderr.write(
                "{est:,} reads in input file.\n".format(est=est_nlines))
    elif ext == '.gz':
        if args.binsize:
            n = args.binsize
            est_nlines = None
            if not args.quiet:
                sys.stderr.write(
                    "Reading from gzipped file, bin size (-s) set to {binsize:n}.\n".format(binsize=n))
        else:
            sys.stderr.write(
                "Gzipped file detected. Reading file to determine bin size (-s).\n")
            p1 = Popen(['gzip', '-dc', args.input.name], stdout=PIPE)
            p2 = Popen(['wc', '-l'], stdin=p1.stdout, stdout=PIPE)
            p1.stdout.close()
            est_nlines, _ = p2.communicate()
            p1.wait()
            est_nlines = int(est_nlines) // 4
            if not args.quiet:
                sys.stderr.write(
                    "{est:,} reads in input file.\n".format(est=est_nlines))
    elif name == '<stdin>':
        if args.binsize:
            n = args.binsize
        else:
            n = 1
        if not args.quiet:
            sys.stderr.write(
                "Reading from <stdin>, bin size (-s) set to {binsize:n}.\n".format(binsize=n))
        est_nlines = None
    if est_nlines == 0:
        sys.exit("The input file appears empty. Please check the file for data.")
    elif est_nlines is not None:
        # set up factor for sampling bin size
        if args.binsize:
            n = args.binsize
        else:
            nf = math.floor(est_nlines / args.nreads)
            if nf >= 1:
                n = int(nf)
            else:
                n = 1
        if not args.quiet:
            sys.stderr.write(
                "Bin size (-s) set to {binsize:n}.\n".format(binsize=n))

    if ext in ['.sam', '.bam']:
        infile = Reader(args.input)
    else:
        infile = FastqReader(args.input, ext=ext)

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
    if (args.aligned_only or args.unaligned_only or args.ignore_qcfail) \
            and not isinstance(infile, Reader):
        if not args.quiet:
            sys.stderr.write("--aligned-only, --unaligned-only and --ignore-qcfail "
                             "only apply to SAM/BAM input; ignoring for FASTQ.\n")
    try:
        reads = itertools.islice(infile, 0, None, n)

        for read in reads:
            stored_seq = None
            if isinstance(read, Sam):
                if args.ignore_qcfail and not read.passing:
                    continue
                if args.aligned_only and not read.mapped:
                    continue
                elif args.unaligned_only and read.mapped:
                    continue
                stored_seq = read.seq
                if read.reverse:
                    seq = reverse_complement(stored_seq)
                    qual = read.qual[::-1]
                else:
                    seq = stored_seq
                    qual = read.qual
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
                    sys.stderr.write("Approximately {0:n}% complete at "
                                     "read {1:,} in {2}\n".format(percent_complete,
                                                                  act_nlines,
                                                                  time.strftime('%H:%M:%S',
                                                                                time.gmtime(time.time() - time_start))))
                    percent_complete += 10
            act_nlines += n
    finally:
        if ext == '.gz':
            infile.file.close()
        elif isinstance(infile, Reader) and hasattr(infile, 'close'):
            infile.close()

    if act_nlines == 0:
        sys.exit("No reads were analysed (empty input or all reads filtered). "
                 "Please check the input and filters.\n")

    positions = [k for k in sorted(cycle_qual.keys())]
    if not positions:
        sys.exit("No cycles remained after applying the left/right cycle "
                 "limits. Check the input read lengths and -ll/-rl.\n")

    basecalls = [cycle_nuc[k].keys() for k in sorted(cycle_nuc.keys())]
    bases = set(itertools.chain.from_iterable(basecalls))
    pad = padbases(bases)
    for counts in cycle_nuc.values():
        pad(counts)

    quantile_values = [0.05, 0.25, 0.5, 0.75, 0.95]
    quantiles = []
    # replace ASCII quality with integer
    for _, v in sorted(cycle_qual.items()):
        for q in tuple(v.keys()):  # py3 keys are iterator, so build a tuple to avoid recursion
            v[ord(str(q)) - 33] = v.pop(q)
        line = [percentile(v, p) for p in quantile_values]
        quantiles.append(line)

    # build kmer set of known adapter sequences
    adapter_kmers = set()
    for adapter in all_adapter_sequences:
        for kmer in window(adapter, n=args.kmer):
            adapter_kmers.add(kmer)

    # test for nonuniform kmer profiles and calculate obs/exp
    observed_expected = dict()
    all_kmers = [cycle_kmers[k].keys() for k in sorted(cycle_kmers.keys())]
    kmers = set(itertools.chain.from_iterable(all_kmers))
    bad_kmers = []
    sequenced_bases = sum((l * count for l, count in read_len.items()))
    for kmer in kmers:
        kmer_counts = [(i, cycle_kmers[i][kmer])
                       for i in sorted(cycle_kmers.keys())]
        expected_fraction = reduce(
            mul, (p ** kmer.count(b) for b, p in zip(('A', 'T', 'C', 'G', 'N'), priors)), 1)
        expected = expected_fraction * sequenced_bases
        observed_expected[kmer] = (
            sum((count for _, count in kmer_counts)) / expected if expected > 0 else 0.0
        )
        if len(kmer_counts) >= 2:
            slope, _, _, p_value, _ = stats.linregress(*zip(*kmer_counts))
            if abs(slope) > 2 and p_value < 0.05:
                bad_kmers.append((kmer, slope, p_value))
    bad_kmers = sorted(bad_kmers, key=lambda x: x[2])[:10]

    pos_gc = []
    for i in positions:
        try:
            pg = sum([cycle_nuc[i]['C'], cycle_nuc[i]['G']]) / sum([cycle_nuc[i]['C'],
                                                                    cycle_nuc[i]['G'],
                                                                    cycle_nuc[i]['A'],
                                                                    cycle_nuc[i]['T']]) * 100
        except ZeroDivisionError:
            pg = 0  # https://github.com/mdshw5/fastqp/issues/26
        pos_gc.append(pg)

    # Open the text output only after the analysis succeeded, so an invalid or
    # empty input cannot truncate an existing output file.
    owns_text = False
    if args.text == '-':
        text_fh = sys.stdout
    else:
        text_fh = open(args.text, 'w')
        owns_text = True

    try:
        # see http://vita.had.co.nz/papers/tidy-data.pdf
        text_fh.write("{row}\t{column}\t{pos}\t{value:n}\n".format(
            row=sample_name, column='reads', pos='None', value=act_nlines))

        for cycle, count in read_len.items():
            text_fh.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(row=sample_name, column='read_len', pos=cycle,
                                                                         value=count))

        for i, position in enumerate(positions):
            text_fh.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(row=sample_name,
                                                                         column='q05', pos=position,
                                                                         value=quantiles[i][0]))
            text_fh.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(row=sample_name,
                                                                         column='q25', pos=position,
                                                                         value=quantiles[i][1]))
            text_fh.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(row=sample_name,
                                                                         column='q50', pos=position,
                                                                         value=quantiles[i][2]))
            text_fh.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(row=sample_name,
                                                                         column='q75', pos=position,
                                                                         value=quantiles[i][3]))
            text_fh.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(row=sample_name,
                                                                         column='q95', pos=position,
                                                                         value=quantiles[i][4]))
        for base in bases:
            for position in positions:
                text_fh.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(row=sample_name,
                                                                             column=base, pos=position,
                                                                             value=cycle_nuc[position][base]))
        for i, position in enumerate(positions):
            text_fh.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(row=sample_name,
                                                                         column='pos_gc', pos=position,
                                                                         value=pos_gc[i]))
        for i in range(101):
            text_fh.write("{row}\t{column}\t{pos:n}\t{value:n}\n".format(row=sample_name,
                                                                         column='read_gc', pos=i,
                                                                         value=cycle_gc[i]))

        for kmer, obs_exp in sorted(observed_expected.items(), key=lambda x: x[1]):
            text_fh.write("{row}\t{column}\t{pos}\t{value:n}\n".format(row=sample_name,
                                                                       column=kmer, pos='None',
                                                                       value=obs_exp))

        if args.count_duplicates:
            text_fh.write("{row}\t{column}\t{pos}\t{value:n}\n".format(
                row=sample_name, column='duplicate', pos='None', value=duplicates / act_nlines))
    finally:
        if owns_text:
            text_fh.close()

    from zipfile import ZipFile
    with ZipFile(args.output + '.zip', mode='w') as zip_archive:
        fig_kw = {'figsize': (8, 6)}
        qualplot(positions, quantiles, zip_archive, fig_kw)
        median_qual = qualdist(cycle_qual.values(), zip_archive, fig_kw)
        qualmap(cycle_qual, zip_archive, fig_kw)
        depthplot(read_len, zip_archive, fig_kw)
        gcplot(positions, pos_gc, zip_archive, fig_kw)
        gcdist(cycle_gc, zip_archive, fig_kw)
        nucplot(positions, bases, cycle_nuc, zip_archive, fig_kw)
        kmerplot(positions, cycle_kmers, zip_archive, [fields[0] for fields in bad_kmers], fig_kw)
        adaptermerplot(positions, cycle_kmers,
                       adapter_kmers, zip_archive, fig_kw)
        if isinstance(infile, Reader):
            mismatchplot(positions, cycle_mismatch, zip_archive, fig_kw)
    time_finish = time.time()
    elapsed = time_finish - time_start
    if not args.quiet:
        sys.stderr.write("There were {counts:,} reads in the file. Analysis finished in {sec}.\n".format(counts=act_nlines,
                                                                                                         sec=time.strftime('%H:%M:%S',
                                                                                                                           time.gmtime(elapsed))
                                                                                                         ))
        if len(bad_kmers) > 0:
            for kmer in bad_kmers:
                sys.stderr.write(
                    "KmerWarning: kmer %s has a non-uniform profile (slope = %s, p = %s).\n" % (kmer))
        if median_qual < args.median_qual:
            sys.stderr.write(
                "QualityWarning: median base quality score is %s.\n" % median_qual)


def main(ext_args=None):
    parser = argparse.ArgumentParser(
        prog='fastqp', description="simple NGS read quality assessment using Python")
    parser.add_argument(
        'input', type=str, help="input file (one of .sam, .bam, .fq, or .fastq(.gz) or stdin (-))")
    parser.add_argument('-q', '--quiet', action="store_true", default=False,
                        help="do not print any messages (default: %(default)s)")
    parser.add_argument('-a', '--name', type=str,
                        help='sample name identifier for text and graphics output (default: input file name)')
    parser.add_argument('-p', '--base-probs', type=str, default='0.25,0.25,0.25,0.25,0.1',
                        help='probabilities for observing A,T,C,G,N in reads (default: %(default)s)')
    parser.add_argument('-k', '--kmer', type=int, default=5, choices=range(2, 8),
                        help='length of kmer for over-represented kmer counts (default: %(default)s)')
    parser.add_argument('-o', '--output', type=str, default='fastqp_figures',
                        help="base name for the output ZIP of figures (default: %(default)s)")
    parser.add_argument('-e', '--text', type=str, default='-',
                        help="file name for tidy text output, or - for stdout (default: %(default)s)")
    parser.add_argument('-t', '--type', type=str, default=None,
                        choices=['fastq', 'gz', 'sam', 'bam'], help="file type (default: auto)")
    parser.add_argument('-ll', '--leftlimit', type=int, default=1,
                        help="leftmost cycle limit (default: %(default)s)")
    parser.add_argument('-rl', '--rightlimit', type=int, default=-1,
                        help="rightmost cycle limit (-1 for none) (default: %(default)s)")
    parser.add_argument('-mq', '--median-qual', type=int, default=30,
                        help="median quality threshold for failing QC (default: %(default)s)")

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

    if ext_args:
        args = parser.parse_args(ext_args)
    else:
        args = parser.parse_args()
    arguments = vars(args)
    run(arguments)

if __name__ == "__main__":
    main()
