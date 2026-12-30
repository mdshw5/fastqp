"""Unit and end-to-end tests for Bismark, SAMtags (MM/ML/MN), and bobbypin methylation."""

import io
import json
import zipfile

import pytest
from simplesam import Sam

from fastqp import plots
from fastqp.cli import main
from fastqp.methylation import (MethylationStats, decode_bismark_methylation,
                                decode_samtags_methylation,
                                extract_read_methylation, parse_sam_tags_safe)


def test_decode_samtags_bobbypin_implicit_and_explicit_modes():
    # Sequence: C(0) A(1) C(2) G(3) T(4) C(5) G(6)
    # C positions: 0 (CHH), 2 (CpG), 5 (CpG)
    # G positions: 3 (CpG), 6 (CpG)
    calls = decode_samtags_methylation('CACGTCG', 'C+m,0,1;G-m,1;')
    assert calls == [
        (0, 'CHH', True),
        (2, 'CpG', False),
        (3, 'CpG', False),
        (5, 'CpG', True),
        (6, 'CpG', True),
    ]

    # bobbypin '?' mode: unlisted C/G positions are indeterminate (omitted);
    # listed ML=0 is called unmodified; listed ML=128 (DEFAULT_ML) and 255 are modified.
    q_calls = decode_samtags_methylation(
        'CACGTCG', 'C+m?,0,1;G-m?,0;', ml=[255, 0, 128], mn=7
    )
    assert q_calls == [
        (0, 'CHH', True),
        (3, 'CpG', True),
        (5, 'CpG', False),
    ]

    # Empty '?' groups -> all positions indeterminate
    assert decode_samtags_methylation('CG', 'C+m?;G-m?;', ml=[]) == []
    # Empty implicit group -> all C positions unmethylated
    assert decode_samtags_methylation('CACG', 'C+m;', ml=[]) == [
        (0, 'CHH', False),
        (2, 'CpG', False),
    ]


def test_decode_samtags_ont_multicode_and_threshold():
    # Multi-code C+hm with interleaved ML (h, m) and trailing A+a ignored
    # Sequence: C(0) G(1) C(2) G(3) A(4)
    # C#0 (idx 0): h=10, m=240 (>=0.5 -> meth)
    # C#1 (idx 2): h=200, m=20 (<0.5 -> unmeth)
    calls = decode_samtags_methylation(
        'CGCGA', 'C+hm.,0,0;A+a,0;', ml=[10, 240, 200, 20, 250], threshold=0.5
    )
    assert calls == [
        (0, 'CpG', True),
        (2, 'CpG', False),
    ]

    # ChEBI 27551 (5mC) and legacy Mm/Ml handled via extract_read_methylation
    assert decode_samtags_methylation('CG', 'C+27551,0;', ml=[230]) == [
        (0, 'CpG', True)
    ]

    # MN mismatch (e.g. hard-clipped alignment) returns None safely
    assert decode_samtags_methylation('CGCG', 'C+m,0;', ml=[255], mn=10) is None
    # ML length mismatch returns None safely
    assert decode_samtags_methylation('CGCG', 'C+m,0;', ml=[255, 10]) is None
    # Non-5mC modification only returns None
    assert decode_samtags_methylation('ACGT', 'A+a,0;', ml=[255]) is None


def test_decode_bismark_forward_and_reverse():
    # Forward read: Z=meth CpG, z=unmeth CpG, x=unmeth CHG, h=unmeth CHH, U=meth other
    fwd = decode_bismark_methylation('CGTACGTAC', False, 'Z.x.z.h.U')
    assert fwd == [
        (0, 'CpG', True),
        (2, 'CHG', False),
        (4, 'CpG', False),
        (6, 'CHH', False),
        (8, 'other', True),
    ]
    # Reverse read (FLAG 0x10): XM is in stored SEQ orientation, so reversed into original cycles
    rev = decode_bismark_methylation('ACGTACGT', True, '......zZ')
    assert rev == [
        (0, 'CpG', True),
        (1, 'CpG', False),
    ]


def test_parse_sam_tags_safe_handles_ml_and_parse_md():
    read = Sam(
        qname='bp1', flag=0, rname='chr1', pos=1, mapq=60, cigar='7M',
        rnext='*', pnext=0, tlen=0, seq='CACGTCG', qual='IIIIIII',
        tags=[
            'MD:Z:7',
            'MM:Z:C+m?,0,1;G-m?,0;',
            'ML:B:C,255,0,128',
            'MN:i:7',
            'YR:Z:CACGTCG',
            'ZM:i:1',
            'ZU:i:1',
            'ZN:i:1',
            'ZV:i:0',
        ],
    )
    tags = parse_sam_tags_safe(read)
    assert tags['ML'] == [255, 0, 128]
    assert tags['MN'] == 7
    assert read.parse_md() == list('CACGTCG')
    fmt, calls = extract_read_methylation(read, read.seq, read.seq)
    assert fmt == 'samtags'
    assert calls == [(0, 'CHH', True), (3, 'CpG', True), (5, 'CpG', False)]


def test_bobbypin_sam_end_to_end_with_and_without_methylation_flag(tmp_path, monkeypatch):
    # Includes:
    # 1. bobbypin consensus unaligned record (FLAG 4) with MM/ML/MN/YR/ZM..ZV
    # 2. bobbypin aligned forward record (FLAG 0) with MD + MM/ML/MN
    # 3. bobbypin aligned reverse record (FLAG 16): stored SEQ is revcomp of orig 'CACGTCGTAC'
    #    revcomp('CACGTCGTAC') = 'GTACGACGTG'
    sam_path = tmp_path / 'bobbypin.sam'
    sam_path.write_text('\n'.join([
        '@HD\tVN:1.6',
        '@SQ\tSN:chr1\tLN:1000',
        '@CO\tbobbypin-tags\tv1',
        'unaligned_bp\t4\t*\t0\t0\t*\t*\t0\t0\tCACGTCGTAC\tIIIIIIIIII\t'
        'MM:Z:C+m,1,0;G-m,0,0;\tML:B:C,255,255,255,255\tMN:i:10\tYR:Z:CACGTCGTAC\tZM:i:4\tZU:i:0',
        'aligned_fw\t0\tchr1\t1\t60\t10M\t*\t0\t0\tCACGTCGTAC\tIIIIIIIIII\t'
        'MD:Z:10\tMM:Z:C+m?,0,0,0;G-m?,0,0;\tML:B:C,0,255,255,255,255\tMN:i:10',
        'aligned_rv\t16\tchr1\t1\t60\t10M\t*\t0\t0\tGTACGACGTG\tIIIIIIIIII\t'
        'MD:Z:10\tMM:Z:C+m,1,0;G-m,0,0;\tML:B:C,255,255,255,255\tMN:i:10',
    ]) + '\n')

    monkeypatch.chdir(tmp_path)
    # Without --methylation: must NOT crash on ML:B:C tags (and produces standard 10 SAM PNGs)
    main([str(sam_path), '-o', 'plain_figs', '-e', 'plain.tsv', '-q'])
    with zipfile.ZipFile(str(tmp_path / 'plain_figs.zip')) as zf:
        assert len(zf.namelist()) == 10

    # With --methylation: produces 13 PNGs (10 SAM + 3 methylation) and accurate metrics
    main([str(sam_path), '-o', 'meth_figs', '-e', 'meth.tsv',
          '-j', 'meth.fastqp.json', '--methylation', '-q'])
    with zipfile.ZipFile(str(tmp_path / 'meth_figs.zip')) as zf:
        names = set(zf.namelist())
    assert len(names) == 13
    assert 'cycle_specific_methylation_bias.png' in names
    assert 'cycle_specific_cytosine_conversion.png' in names
    assert 'methylation_distribution.png' in names

    payload = json.loads((tmp_path / 'meth.fastqp.json').read_text())
    meth = payload['methylation']
    assert meth['enabled'] is True
    assert meth['reads_with_calls'] == 3
    assert meth['detected_formats'] == ['samtags']
    # Every CpG site across all 3 reads (indices 2,3,5,6 -> 4 CpG calls/read * 3 = 12) is methylated!
    assert meth['summary']['cpg_calls'] == 12
    assert meth['summary']['cpg_methylation_pct'] == 100.0
    # Non-CpG C sites (idx 0 CHH, idx 9 other on 2 implicit reads; idx 0 on explicit read) are all unmethylated!
    assert meth['summary']['non_cpg_methylation_pct'] == 0.0
    assert meth['summary']['non_cpg_conversion_pct'] == 100.0

    tsv_text = (tmp_path / 'meth.tsv').read_text()
    assert '\tcpg_meth\t3\t100' in tsv_text
    assert '\tnon_cpg_conv\t1\t100' in tsv_text
    assert '\tread_meth\t' in tsv_text


def test_bismark_sam_end_to_end(tmp_path, monkeypatch):
    sam_path = tmp_path / 'bismark.sam'
    sam_path.write_text('\n'.join([
        '@HD\tVN:1.6',
        '@SQ\tSN:chr1\tLN:1000',
        # Forward read: cycles 1=Z(CpG meth), 3=h(CHH unmeth), 5=z(CpG unmeth), 8=x(CHG unmeth)
        'bm1\t0\tchr1\t1\t42\t10M\t*\t0\t0\tCGTACGTACG\tIIIIIIIIII\t'
        'MD:Z:10\tXM:Z:Z.h.z..x..\tXR:Z:CT\tXG:Z:CT',
        # Reverse read (FLAG 16): reversed XM puts Z at cycle 1, h at cycle 3, Z at cycle 5, x at cycle 8
        'bm2\t16\tchr1\t1\t42\t10M\t*\t0\t0\tCGTACGTACG\tIIIIIIIIII\t'
        'MD:Z:10\tXM:Z:..x..Z.h.Z\tXR:Z:GA\tXG:Z:CT',
    ]) + '\n')

    monkeypatch.chdir(tmp_path)
    main([str(sam_path), '-o', 'bm_figs', '-j', 'bm.fastqp.json',
          '--methylation', '--methylation-format', 'bismark', '-q'])
    with zipfile.ZipFile(str(tmp_path / 'bm_figs.zip')) as zf:
        names = set(zf.namelist())
    assert 'cycle_specific_methylation_bias.png' in names
    assert 'cycle_specific_cytosine_conversion.png' in names
    assert 'methylation_distribution.png' in names

    payload = json.loads((tmp_path / 'bm.fastqp.json').read_text())
    meth = payload['methylation']
    assert meth['detected_formats'] == ['bismark']
    assert meth['reads_with_calls'] == 2
    # Cycle 1: 2/2 Z -> 100% CpG meth; Cycle 5: 1 Z, 1 z -> 50% CpG meth
    assert meth['per_cycle']['1']['cpg_meth_pct'] == 100.0
    assert meth['per_cycle']['5']['cpg_meth_pct'] == 50.0
    # Overall CpG: 3 Z / 4 total = 75.0%; non-CpG: 0 meth / 4 unmeth -> 100% conversion
    assert meth['summary']['cpg_methylation_pct'] == 75.0
    assert meth['summary']['non_cpg_conversion_pct'] == 100.0
    # Per-read methyl-C %: bm1 has 1/4 = 25%, bm2 has 2/4 = 50%
    assert meth['read_methyl_pct']['25'] == 1
    assert meth['read_methyl_pct']['50'] == 1
    assert meth['summary']['mean_read_methyl_pct'] == 37.5


def test_methylation_on_fastq_warns_and_no_tags_sam_notes(example_fastq, tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    main([str(example_fastq), '-o', 'fq_figs', '-e', 'fq.tsv', '--methylation'])
    assert 'only applies to SAM/BAM' in capsys.readouterr().err

    sam = tmp_path / 'plain.sam'
    sam.write_text(
        '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n'
        'r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tMD:Z:10\n'
    )
    main([str(sam), '-o', 'sam_figs', '-j', 'sam.fastqp.json', '--methylation'])
    assert 'no matching methylation tags' in capsys.readouterr().err.lower()
    with zipfile.ZipFile(str(tmp_path / 'sam_figs.zip')) as zf:
        assert len(zf.namelist()) == 10
    payload = json.loads((tmp_path / 'sam.fastqp.json').read_text())
    assert payload['methylation']['reads_with_calls'] == 0


def test_methylation_plot_helpers():
    stats = MethylationStats()
    stats.add_read('bismark', [(0, 'CpG', True), (1, 'CHH', False), (2, 'CpG', False)], 0, None)
    archive = zipfile.ZipFile(io.BytesIO(), mode='w')
    fig_kw = {'figsize': (4, 3)}
    plots.mbiasplot([1, 2, 3], stats, archive, fig_kw)
    plots.convplot([1, 2, 3], stats, archive, fig_kw)
    plots.methdist(stats.read_methyl_pct, archive, fig_kw)
    assert set(archive.namelist()) == {
        'cycle_specific_methylation_bias.png',
        'cycle_specific_cytosine_conversion.png',
        'methylation_distribution.png',
    }


def test_methylation_respects_cycle_limits_and_validates_threshold(tmp_path, monkeypatch):
    sam_path = tmp_path / 'limits.sam'
    sam_path.write_text('\n'.join([
        '@HD\tVN:1.6',
        '@SQ\tSN:chr1\tLN:1000',
        'r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tCGTACGTACG\tIIIIIIIIII\t'
        'MD:Z:10\tXM:Z:Z...z...Z.',
    ]) + '\n')
    monkeypatch.chdir(tmp_path)
    # Only cycles 3..8 keep index 4 ('z', cycle 5); cycles 1 and 9 are excluded
    main([str(sam_path), '-o', 'lim_figs', '-j', 'lim.fastqp.json',
          '--methylation', '-ll', '3', '-rl', '8', '-q'])
    payload = json.loads((tmp_path / 'lim.fastqp.json').read_text())
    meth = payload['methylation']
    assert list(meth['per_cycle'].keys()) == ['5']
    assert meth['summary']['cpg_calls'] == 1
    assert meth['summary']['cpg_methylation_pct'] == 0.0

    for bad in ('-0.1', '1.5'):
        with pytest.raises(SystemExit) as excinfo:
            main([str(sam_path), '-o', 'x', '--methylation',
                  '--meth-threshold=' + bad, '-q'])
        assert 'meth-threshold' in str(excinfo.value.code).lower()
