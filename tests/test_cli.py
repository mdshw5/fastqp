"""End-to-end tests for the fastqp command line interface."""

import gzip
import os
import random
import shutil
import subprocess
import sys
import zipfile

import pytest

from fastqp.cli import _mismatch_events, main, run

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _run(args, cwd, monkeypatch):
    monkeypatch.chdir(cwd)
    main(args)


def _subprocess_run(args, cwd):
    env = os.environ.copy()
    env['MPLBACKEND'] = 'Agg'
    env.setdefault('MPLCONFIGDIR', os.path.join(cwd, '.mplconfig'))
    os.makedirs(env['MPLCONFIGDIR'], exist_ok=True)
    env['PYTHONPATH'] = os.pathsep.join(
        [ROOT] + ([env['PYTHONPATH']] if env.get('PYTHONPATH') else []))
    return subprocess.run(
        [sys.executable, '-m', 'fastqp.cli'] + args,
        cwd=str(cwd), env=env, capture_output=True, text=True)


def _tsv_rows(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip('\n').split('\t')
            if len(fields) == 4:
                rows.append(fields)
    return rows


def _write_sam(path):
    lines = [
        '@HD\tVN:1.6',
        '@SQ\tSN:chr1\tLN:1000',
        # mapped forward, reference/read orientation identical
        'fw\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tMD:Z:10',
        # mapped reverse: SEQ is stored reverse-complemented (SAMv1 spec)
        'rv\t16\tchr1\t1\t60\t10M\t*\t0\t0\tTTTTAAAACC\tIIIIIIIIII\tMD:Z:10',
        # unmapped
        'un\t4\t*\t0\t0\t*\t*\t0\t0\tGGGG\tIIII',
        # vendor QC-fail (FLAG 0x200)
        'qf\t512\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tMD:Z:10',
    ]
    path.write_text('\n'.join(lines) + '\n')
    return path


def _write_duplicate_fastq(path):
    rng = random.Random(7)
    sequences = [
        ''.join(rng.choice('ACGT') for _ in range(20)) for _ in range(100)
    ]
    with open(str(path), 'w') as fh:
        for i, seq in enumerate(sequences):
            for _ in range(2):
                fh.write('@%s\n%s\n+\n%s\n' % (i, seq, 'I' * len(seq)))
    return path


def test_cli_smoke_subprocess(example_fastq, tmp_path):
    result = _subprocess_run(
        [example_fastq.name, '-o', 'figs', '-e', 'out.tsv', '-q'], tmp_path)
    assert result.returncode == 0, result.stderr
    with zipfile.ZipFile(str(tmp_path / 'figs.zip')) as archive:
        names = set(archive.namelist())
    assert 'quality_score_quantiles.png' in names
    assert 'cycle_specific_potiential_adapter_kmers.png' in names
    rows = _tsv_rows(tmp_path / 'out.tsv')
    assert ['example.fastq', 'reads', 'None', '200'] in rows


def test_cli_default_run_in_process(example_fastq, tmp_path, monkeypatch):
    _run([str(example_fastq), '-o', 'figs', '-e', 'out.tsv', '-q'],
         tmp_path, monkeypatch)
    with zipfile.ZipFile(str(tmp_path / 'figs.zip')) as archive:
        assert len(archive.namelist()) == 9


def test_short_cycles_are_not_plotted(example_fastq, tmp_path, monkeypatch):
    """Regression test: -rl shorter than --kmer must not crash (kmer/adapter plots)."""
    _run([str(example_fastq), '-o', 'figs', '-e', 'out.tsv', '-q',
          '-rl', '4'], tmp_path, monkeypatch)
    with zipfile.ZipFile(str(tmp_path / 'figs.zip')) as archive:
        names = archive.namelist()
    assert 'quality_score_quantiles.png' in names
    assert 'cycle_specific_kmers.png' not in names


def test_leftlimit_pos_gc_alignment(example_fastq, tmp_path, monkeypatch):
    """Regression test: -ll N>1 used to crash and write misaligned pos_gc rows."""
    _run([str(example_fastq), '-o', 'figs', '-e', 'out.tsv', '-q',
          '-ll', '5'], tmp_path, monkeypatch)
    rows = _tsv_rows(tmp_path / 'out.tsv')

    base_counts = {}
    pos_gc = []
    for sample, column, pos, value in rows:
        if column in ('A', 'C', 'G', 'T'):
            base_counts.setdefault(int(pos), {})[column] = float(value)
        elif column == 'pos_gc':
            pos_gc.append((int(pos), float(value)))

    assert pos_gc[0][0] == 5
    assert pos_gc[-1][0] == 50
    for pos, value in pos_gc:
        counts = base_counts[pos]
        total = sum(counts.get(base, 0) for base in 'ACGT')
        expected = 100.0 * (counts.get('C', 0) + counts.get('G', 0)) / total
        assert value == pytest.approx(expected, abs=0.01), pos


def test_empty_fastq_gives_clear_error(tmp_path, monkeypatch):
    empty = tmp_path / 'empty.fastq'
    empty.write_text('')
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as excinfo:
        main([str(empty), '-o', 'figs', '-e', 'out.tsv', '-q'])
    assert 'empty' in str(excinfo.value.code).lower()


def test_gzip_input(tmp_path, monkeypatch, example_fastq):
    if shutil.which('gzip') is None:
        pytest.skip('gzip executable required')
    gz_path = tmp_path / 'example.fastq.gz'
    with gzip.open(str(gz_path), 'wt') as fh:
        fh.write(example_fastq.read_text())
    _run([str(gz_path), '-o', 'figs', '-e', 'out.tsv', '-q'],
         tmp_path, monkeypatch)
    with zipfile.ZipFile(str(tmp_path / 'figs.zip')) as archive:
        assert len(archive.namelist()) == 9


def test_gzip_filename_with_spaces(tmp_path, monkeypatch, example_fastq):
    if shutil.which('gzip') is None:
        pytest.skip('gzip executable required')
    gz_path = tmp_path / 'example copy.fastq.gz'
    with gzip.open(str(gz_path), 'wt') as fh:
        fh.write(example_fastq.read_text())
    _run([str(gz_path), '-o', 'figs', '-e', 'out.tsv', '-q'],
         tmp_path, monkeypatch)
    with zipfile.ZipFile(str(tmp_path / 'figs.zip')) as archive:
        assert len(archive.namelist()) == 9


def test_sam_input_and_ignore_qcfail(tmp_path, monkeypatch):
    sam_path = _write_sam(tmp_path / 'tiny.sam')

    _run([str(sam_path), '-o', 'figs', '-e', 'out.tsv', '-q',
          '--ignore-qcfail'], tmp_path, monkeypatch)
    rows = _tsv_rows(tmp_path / 'out.tsv')
    reads = [int(value) for _, column, _, value in rows if column == 'reads']
    assert reads == [3]
    with zipfile.ZipFile(str(tmp_path / 'figs.zip')) as archive:
        names = archive.namelist()
    assert len(names) == 10
    assert 'cycle_specific_base_mismatches.png' in names

    # FLAG 0x10 SEQ is stored reverse-complemented, so the original first base
    # of 'TTTTAAAACC' is G (revcomp); unmapped GGGG also starts with G.
    base_at_one = {
        column: int(value)
        for _, column, pos, value in rows
        if pos == '1' and column in ('A', 'C', 'G', 'T')
    }
    assert base_at_one == {'A': 1, 'C': 0, 'G': 2, 'T': 0}


def test_sam_input_without_qcfail_filter(tmp_path, monkeypatch):
    sam_path = _write_sam(tmp_path / 'tiny.sam')
    _run([str(sam_path), '-o', 'figs', '-e', 'out.tsv', '-q'],
         tmp_path, monkeypatch)
    rows = _tsv_rows(tmp_path / 'out.tsv')
    reads = [int(value) for _, column, _, value in rows if column == 'reads']
    assert reads == [4]


def test_sam_all_reads_filtered_gives_clear_error(tmp_path, monkeypatch):
    sam_path = tmp_path / 'only_qcfail.sam'
    sam_path.write_text(
        '@HD\tVN:1.6\n'
        '@SQ\tSN:chr1\tLN:1000\n'
        'qf\t512\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tMD:Z:10\n')
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as excinfo:
        main([str(sam_path), '-o', 'figs', '-e', 'out.tsv', '-q',
              '--ignore-qcfail'])
    assert 'no reads' in str(excinfo.value.code).lower()


def test_duplicate_and_sampling_flags_are_mutually_exclusive(tmp_path):
    with pytest.raises(SystemExit) as excinfo:
        main([str(tmp_path / 'example.fastq'), '-d', '-n', '10'])
    assert excinfo.value.code == 2


def test_duplicate_rate_uses_full_file(tmp_path, monkeypatch):
    pytest.importorskip('pybloom_live')
    fastq = _write_duplicate_fastq(tmp_path / 'dup.fastq')

    _run([str(fastq), '-o', 'figs', '-e', 'out.tsv', '-q', '-d'],
         tmp_path, monkeypatch)
    rows = _tsv_rows(tmp_path / 'out.tsv')
    reads = [int(v) for _, column, _, v in rows if column == 'reads']
    rates = [float(v) for _, column, _, v in rows if column == 'duplicate']
    assert reads == [200]
    # 100 sequences appear twice -> 100 duplicate copies / 200 reads
    assert rates[0] == pytest.approx(0.5, abs=0.02)


def test_duplicate_rate_ignores_requested_sampling(tmp_path, monkeypatch):
    """Regression for #21: -d must not report a rate from a subsample."""
    pytest.importorskip('pybloom_live')
    fastq = _write_duplicate_fastq(tmp_path / 'dup.fastq')
    monkeypatch.chdir(tmp_path)
    run({
        'input': str(fastq),
        'text': str(tmp_path / 'out.tsv'),
        'quiet': True,
        'name': None,
        'base_probs': '0.25,0.25,0.25,0.25,0.1',
        'kmer': 5,
        'output': str(tmp_path / 'figs'),
        'type': None,
        'leftlimit': 1,
        'rightlimit': -1,
        'median_qual': 30,
        'aligned_only': False,
        'unaligned_only': False,
        'count_duplicates': True,
        'binsize': None,
        'nreads': 10,          # would sample every 20th read without the full scan
        'ignore_qcfail': False,
    })
    rows = _tsv_rows(tmp_path / 'out.tsv')
    reads = [int(v) for _, column, _, v in rows if column == 'reads']
    rates = [float(v) for _, column, _, v in rows if column == 'duplicate']
    assert reads == [200]
    assert rates[0] == pytest.approx(0.5, abs=0.02)


def test_sampling_flags_are_mutually_exclusive(tmp_path):
    for combo in (['-d', '-n', '10'], ['-d', '-s', '5'],
                  ['-n', '10', '-s', '5']):
        with pytest.raises(SystemExit) as excinfo:
            main([str(tmp_path / 'example.fastq')] + combo)
        assert excinfo.value.code == 2


def test_mismatch_events_map_reverse_read_cycles():
    stored = 'GGTTAACCGGTT'   # stored orientation of original AACCGGTTAACC
    ref = 'GGTTAACCGGTA'      # one mismatch at stored index 11
    assert list(_mismatch_events(stored, ref, False, 0, None, 1)) == [
        (12, 'A', 'T')]
    # reversed read: stored index 11 is original cycle 1
    assert list(_mismatch_events(stored, ref, True, 0, None, 1)) == [
        (1, 'A', 'T')]
    # -rl 5 keeps original cycles 1-5 (stored indices 11-7)
    assert list(_mismatch_events(stored, ref, True, 0, 5, 1)) == [
        (1, 'A', 'T')]
    # -ll 3 drops stored index 11 (original cycle 1)
    assert list(_mismatch_events(stored, ref, True, 2, None, 3)) == []


def test_text_output_to_stdout(tmp_path, monkeypatch, example_fastq, capsys):
    _run([str(example_fastq), '-o', 'figs', '-q'], tmp_path, monkeypatch)
    captured = capsys.readouterr()
    assert captured.out.startswith('%s\treads\tNone\t200' % example_fastq)


def test_header_only_sam_gives_clear_error(tmp_path, monkeypatch):
    sam = tmp_path / 'empty.sam'
    sam.write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:10\n')
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as excinfo:
        main([str(sam), '-o', 'figs', '-e', 'out.tsv', '-q'])
    assert 'empty' in str(excinfo.value.code).lower()


def test_fastq_aligned_only_warns(tmp_path, monkeypatch, example_fastq, capsys):
    _run([str(example_fastq), '-o', 'figs', '-e', 'out.tsv',
          '--aligned-only'], tmp_path, monkeypatch)
    captured = capsys.readouterr()
    assert 'only apply to SAM/BAM' in captured.err


def test_bad_input_does_not_truncate_text_output(tmp_path, monkeypatch):
    """The -e file is opened only after the input has been validated."""
    output = tmp_path / 'out.tsv'
    output.write_text('keep me')
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit):
        main([str(tmp_path / 'missing.fastq'), '-e', str(output), '-o', 'figs'])
    assert output.read_text() == 'keep me'


def test_leftlimit_beyond_read_length_gives_clear_error(example_fastq, tmp_path,
                                                        monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as excinfo:
        main([str(example_fastq), '-o', 'figs', '-e', 'out.tsv', '-q',
              '-ll', '60'])
    assert 'cycle' in str(excinfo.value.code).lower()


@pytest.mark.skipif(shutil.which('samtools') is not None,
                    reason='samtools is installed, cannot exercise the missing-binary path')
def test_bam_without_samtools_gives_clear_error(tmp_path, monkeypatch):
    bam = tmp_path / 'example.bam'
    bam.write_bytes(b'')
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as excinfo:
        main([str(bam), '-o', 'figs', '-e', 'out.tsv', '-q'])
    assert 'samtools' in str(excinfo.value.code).lower()


def test_fastq_qcfail_warns(tmp_path, monkeypatch, example_fastq, capsys):
    _run([str(example_fastq), '-o', 'figs', '-e', 'out.tsv',
          '--ignore-qcfail'], tmp_path, monkeypatch)
    captured = capsys.readouterr()
    assert 'only apply to SAM/BAM' in captured.err


@pytest.mark.parametrize('bad_probs', [
    '0.25',
    '0.25,0.25,0.25,0.25,0.1,0.1',
    'a,b,c,d,e',
    '0.25,0.25,0.25,0.25,0',
    '-0.1,0.25,0.25,0.25,0.1',
    '1.5,0.25,0.25,0.25,0.1',
])
def test_invalid_base_probs_gives_clear_error(example_fastq, tmp_path, monkeypatch, bad_probs):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as excinfo:
        main([str(example_fastq), '-o', 'figs', '-e', 'out.tsv', '-q',
              '--base-probs=' + bad_probs])
    assert 'base-probs' in str(excinfo.value.code).lower()


def test_single_kmer_cycle_runs_cleanly(example_fastq, tmp_path, monkeypatch):
    """Read length equal to --kmer leaves a single kmer cycle; linregress must not fail."""
    _run([str(example_fastq), '-o', 'figs', '-e', 'out.tsv', '-q',
          '-rl', '5', '-k', '5'], tmp_path, monkeypatch)
    with zipfile.ZipFile(str(tmp_path / 'figs.zip')) as archive:
        assert 'cycle_specific_kmers.png' in archive.namelist()


def test_all_zero_quality_fastq(tmp_path, monkeypatch):
    fq = tmp_path / 'zero_qual.fastq'
    fq.write_text(''.join(
        '@r%d\nACGTACGTAC\n+\n!!!!!!!!!!\n' % i for i in range(10)
    ))
    _run([str(fq), '-o', 'figs', '-e', 'out.tsv', '-q'], tmp_path, monkeypatch)
    rows = _tsv_rows(tmp_path / 'out.tsv')
    q50_rows = [int(v) for _, col, _, v in rows if col == 'q50']
    assert q50_rows and all(v == 0 for v in q50_rows)


def test_run_does_not_mutate_arguments_dict(example_fastq, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    arguments = {
        'input': str(example_fastq),
        'text': str(tmp_path / 'out.tsv'),
        'quiet': True,
        'name': None,
        'base_probs': '0.25,0.25,0.25,0.25,0.1',
        'kmer': 5,
        'output': str(tmp_path / 'figs'),
        'type': None,
        'leftlimit': 1,
        'rightlimit': -1,
        'median_qual': 30,
        'aligned_only': False,
        'unaligned_only': False,
        'count_duplicates': False,
        'binsize': None,
        'nreads': 2000000,
        'ignore_qcfail': False,
    }
    original = dict(arguments)
    run(arguments)
    assert arguments == original
