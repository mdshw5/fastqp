"""Unit tests for the core fastqp helpers."""

import gzip
import re
import shutil

import pytest

import fastqp
from fastqp import (Fastq, FastqReader, Gzip, Sam, cpg_map, decode_tag,
                    encode_tag, gc, mean, parse_sam_tags, percentile,
                    reverse_complement, weighted_median, window)


def test_fastq_roundtrip_and_gc():
    read = Fastq(name='r1', seq='ACGTACGTAC', strand='+', qual='IIIIIIIIII')
    assert len(read) == 10
    assert read.gc() == 50
    assert str(read) == '@r1\nACGTACGTAC\n+\nIIIIIIIIII\n'
    # __getitem__ slices all fields consistently
    sliced = read[2:5]
    assert sliced.seq == 'GTA'
    assert sliced.qual == 'III'
    assert sliced.gc() == 33


def test_gc_helper():
    assert gc(tuple('TTTTTATGGAGGTATTGAGAACGTAAGATGTTTGGATAT')) == 30


def test_reverse_complement():
    assert reverse_complement('ACGT') == 'ACGT'
    assert reverse_complement('AACCGGTTAACC') == 'GGTTAACCGGTT'
    assert reverse_complement('ACGTNMRWSYKVHDB') == 'VHDBMRSWYKNACGT'
    iupac = 'ACGTNMRWSYKVHDBacgtnmrwsykvhdb'
    assert reverse_complement(reverse_complement(iupac)) == iupac


def test_window_and_statistics():
    assert list(window('ACGTACG', n=3)) == ['ACG', 'CGT', 'GTA', 'TAC', 'ACG']
    assert mean([1, 2, 3]) == 2
    counts = {1: 2, 2: 3, 3: 5}
    assert percentile(counts, 0.5) in (2, 3)
    assert percentile(counts, 0.95) == 3
    # Zero values must not be treated as falsy and replaced with N[-1]
    assert percentile({0: 10, 30: 2}, 0.25) == 0
    assert percentile({0: 10, 30: 2}, 0.5) == 0
    assert percentile({}, 0.5) is None
    assert percentile({0: 0}, 0.5) is None


def test_weighted_median():
    assert weighted_median({}) == 0.0
    assert weighted_median({0: 5}) == 0.0
    assert weighted_median({10: 2, 20: 1}) == 10.0
    assert weighted_median({10: 3, 20: 2, 30: 5}) == 25.0
    assert weighted_median({10: 1, 20: 1}) == 15.0
    # Huge counts stay O(distinct keys) in memory and time
    assert weighted_median({20: 100_000_000, 40: 200_000_000}) == 40.0
    assert weighted_median({20: 150_000_000, 40: 150_000_000}) == 30.0


def test_cpg_map():
    assert cpg_map('CGCGTAGCCG') == 'CGCGNNNNCG'


def test_sam_tag_helpers_and_cigar():
    assert encode_tag('MM', 'Z', 'C+m,0;') == 'MM:Z:C+m,0;'
    assert decode_tag('MM:Z:C+m,0;') == ('MM', 'Z', 'C+m,0;')
    assert decode_tag('ML:B:C,204,51') == ('ML', 'B', [204, 51])
    assert decode_tag('ML:B:C') == ('ML', 'B', [])
    assert decode_tag('XF:B:f,0.25,0.75') == ('XF', 'B', [0.25, 0.75])
    assert decode_tag('XH:H:01AB') == ('XH', 'H', '01AB')
    assert decode_tag('XS:i:5') == ('XS', 'i', 5)
    assert parse_sam_tags(['XS:i:5', 'MD:Z:10', 'ML:B:C,255,0']) == {
        'XS': ('i', 5),
        'MD': ('Z', '10'),
        'ML': ('B', [255, 0]),
    }
    unmapped = Sam(('r1', '4', '*', '0', '0', '*', '*', '0', '0', 'ACGT', 'IIII'))
    assert list(unmapped.cigar_split()) == [(0, None)]


def test_proprietary_remnants_removed():
    import fastqp as fq
    assert not hasattr(fq, 'Stats')
    read = Fastq(name='r1', seq='ACGT', strand='+', qual='IIII')
    assert not hasattr(read, 'conv')
    sam = Sam(('r1', '0', 'chr1', '1', '60', '4M', '*', '0', '0', 'ACGT', 'IIII'))
    assert not hasattr(sam, 'conv')


def test_fastqreader_iteration_and_subsample(example_fastq):
    with FastqReader(open(str(example_fastq))) as reader:
        reads = list(reader)
    assert len(reads) == 200
    assert all(len(read) == 50 for read in reads)

    with FastqReader(open(str(example_fastq))) as reader:
        every_second = list(reader.subsample(2))
    # islice-style sampling: reads 0, 2, 4, ...
    assert len(every_second) == 100


@pytest.mark.skipif(shutil.which('gzip') is None, reason='gzip executable required')
def test_gzip_read_and_write_roundtrip(tmp_path):
    path = tmp_path / 'example.txt.gz'
    with Gzip(str(path), 'w') as gz:
        gz.write('hello gzip world')
    with Gzip(str(path), 'r') as gz:
        assert gz.read(5) == 'hello'
        assert gz.read() == ' gzip world'


def test_version_string():
    assert re.match(r'^\d+\.\d+\.\d+$', fastqp.__version__)
