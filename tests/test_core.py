"""Unit tests for the core fastqp helpers."""

import gzip
import re
import shutil

import pytest

import fastqp
from fastqp import (Fastq, FastqReader, Gzip, cpg_map, decode_tag, encode_tag,
                    gc, mean, parse_sam_tags, percentile, reverse_complement,
                    window)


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


def test_cpg_map():
    assert cpg_map('CGCGTAGCCG') == 'CGCGNNNNCG'


def test_sam_tag_helpers():
    assert encode_tag('YM', 'Z', '#""9O"1@!J') == 'YM:Z:#""9O"1@!J'
    assert decode_tag('YM:Z:#""9O"1@!J') == ('YM', 'Z', '#""9O"1@!J')
    assert decode_tag('XS:i:5') == ('XS', 'i', 5)
    assert parse_sam_tags(['XS:i:5', 'MD:Z:10']) == {
        'XS': ('i', 5),
        'MD': ('Z', '10'),
    }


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
def test_gzip_read_returns_data(tmp_path):
    path = tmp_path / 'example.txt.gz'
    with gzip.open(str(path), 'wt') as fh:
        fh.write('hello gzip world')
    with Gzip(str(path), 'r') as gz:
        assert gz.read(5) == 'hello'


def test_version_string():
    assert re.match(r'^\d+\.\d+\.\d+$', fastqp.__version__)
