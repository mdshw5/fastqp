"""End-to-end tests for the fastqp command line interface."""

import gzip
import json
import os
import random
import shutil
import subprocess
import sys
import zipfile

import pytest

from generate_test_data import write_fastq
from fastqp import __version__
from fastqp.cli import (JSON_SCHEMA_VERSION, QC_FAIL_EXIT_CODE,
                        _mismatch_events, analyze, main, run)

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


def test_json_output_schema_and_values(example_fastq, tmp_path, monkeypatch, capsys):
    json_path = tmp_path / 'sample1.fastqp.json'
    _run([str(example_fastq), '-a', 'sample1', '-o', 'figs',
          '--json', str(json_path), '-q'], tmp_path, monkeypatch)
    # Using --json without -e must not dump TSV to stdout
    assert capsys.readouterr().out == ''

    payload = json.loads(json_path.read_text())
    assert payload['schema_version'] == JSON_SCHEMA_VERSION
    assert payload['fastqp_version'] == __version__
    assert payload['sample'] == 'sample1'
    assert payload['reads'] == 200
    assert payload['params']['type'] == 'fastq'
    assert payload['params']['kmer'] == 5

    summary = payload['summary']
    assert summary['total_reads'] == 200
    assert isinstance(summary['median_qual'], float)
    assert 0.0 <= summary['mean_gc'] <= 100.0
    assert 0.0 <= summary['q30_rate'] <= 1.0
    assert summary['pct_duplicates'] is None
    assert isinstance(summary['kmer_warnings'], int)

    assert payload['read_lengths'] == {'50': 200}
    assert set(payload['quality']['1'].keys()) == {'q05', 'q25', 'q50', 'q75', 'q95'}
    assert sum(payload['bases']['1'].values()) == 200
    assert '1' in payload['gc']['per_cycle']
    assert len(payload['gc']['read_gc']) == 101
    assert payload['kmers']
    assert payload['duplicates'] == {
        'enabled': False, 'rate': None, 'count': None, 'method': None,
    }
    assert payload['qc']['status'] in ('pass', 'fail')
    assert 'median_qual' in payload['qc']['checks']
    assert 'kmers' in payload['qc']['checks']


def test_json_output_to_stdout(example_fastq, tmp_path, monkeypatch, capsys):
    _run([str(example_fastq), '-o', 'figs', '--json', '-', '-q'],
         tmp_path, monkeypatch)
    payload = json.loads(capsys.readouterr().out)
    assert payload['schema_version'] == JSON_SCHEMA_VERSION
    assert payload['reads'] == 200


def test_json_and_text_outputs_together(example_fastq, tmp_path, monkeypatch):
    tsv_path = tmp_path / 'out.tsv'
    json_path = tmp_path / 'out.fastqp.json'
    _run([str(example_fastq), '-o', 'figs', '-e', str(tsv_path),
          '-j', str(json_path), '-q'], tmp_path, monkeypatch)
    assert _tsv_rows(tsv_path)
    payload = json.loads(json_path.read_text())
    assert payload['reads'] == 200


def test_json_and_text_both_stdout_rejected(example_fastq, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as excinfo:
        main([str(example_fastq), '-e', '-', '-j', '-', '-q'])
    assert 'stdout' in str(excinfo.value.code).lower()


def test_json_output_with_duplicates(tmp_path, monkeypatch):
    pytest.importorskip('pybloom_live')
    fastq = _write_duplicate_fastq(tmp_path / 'dup.fastq')
    json_path = tmp_path / 'dup.fastqp.json'
    _run([str(fastq), '-o', 'figs', '-j', str(json_path), '-d', '-q'],
         tmp_path, monkeypatch)
    payload = json.loads(json_path.read_text())
    assert payload['duplicates']['enabled'] is True
    assert payload['duplicates']['method'] == 'bloom'
    assert payload['duplicates']['rate'] == pytest.approx(0.5, abs=0.02)
    assert payload['summary']['pct_duplicates'] == pytest.approx(50.0, abs=2.0)


def test_bad_input_does_not_truncate_json_output(tmp_path, monkeypatch):
    json_path = tmp_path / 'existing.fastqp.json'
    json_path.write_text('{"keep": true}')
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit):
        main([str(tmp_path / 'missing.fastq'), '-j', str(json_path), '-o', 'figs'])
    assert json_path.read_text() == '{"keep": true}'


def test_analyze_programmatic_api(example_fastq):
    result = analyze({
        'input': str(example_fastq),
        'quiet': True,
        'name': 'prog_sample',
        'base_probs': '0.25,0.25,0.25,0.25,0.1',
        'kmer': 5,
        'output': 'unused',
        'type': None,
        'leftlimit': 1,
        'rightlimit': -1,
        'median_qual': 30,
        'aligned_only': False,
        'unaligned_only': False,
        'count_duplicates': False,
        'binsize': None,
        'nreads': 2000000,
    })
    assert result.sample == 'prog_sample'
    assert result.reads == 200
    assert result.positions == list(range(1, 51))
    assert 0.0 <= result.q30_rate <= 1.0


def test_qc_config_and_cli_override_precedence(example_fastq, tmp_path, monkeypatch):
    config_path = tmp_path / 'qc.json'
    config_path.write_text(json.dumps({
        'median_qual': 99,
        'min_reads': 500,
        'min_q30_rate': 0.99,
        'kmer_slope': 1000.0,
        'kmer_pvalue': 0.01,
    }))
    json_path = tmp_path / 'qc_out.fastqp.json'
    # CLI overrides median_qual down to 0, while min_reads=500 from config still fails
    _run([str(example_fastq), '-o', 'figs', '-j', str(json_path),
          '--qc-config', str(config_path), '-mq', '0', '-q'],
         tmp_path, monkeypatch)
    payload = json.loads(json_path.read_text())
    assert payload['qc']['status'] == 'fail'
    assert payload['qc']['checks']['median_qual']['status'] == 'pass'
    assert payload['qc']['checks']['median_qual']['threshold'] == 0.0
    assert payload['qc']['checks']['min_reads']['status'] == 'fail'
    assert payload['qc']['checks']['min_reads']['value'] == 200
    assert payload['qc']['checks']['min_reads']['threshold'] == 500
    assert payload['qc']['checks']['min_q30_rate']['status'] == 'fail'
    assert payload['qc']['checks']['kmers']['slope_threshold'] == 1000.0
    assert payload['qc']['checks']['kmers']['pvalue_threshold'] == 0.01
    assert any('ReadsWarning' in w for w in payload['qc']['warnings'])
    assert any('Q30Warning' in w for w in payload['qc']['warnings'])


def test_fail_on_qc_exits_with_code_3_and_writes_outputs(example_fastq, tmp_path):
    json_path = tmp_path / 'fail.fastqp.json'
    result = _subprocess_run([
        example_fastq.name, '-o', 'figs', '-j', json_path.name,
        '--min-reads', '500', '--fail-on-qc',
    ], tmp_path)
    assert result.returncode == QC_FAIL_EXIT_CODE
    assert 'ReadsWarning' in result.stderr
    assert (tmp_path / 'figs.zip').exists()
    payload = json.loads(json_path.read_text())
    assert payload['qc']['status'] == 'fail'


def test_fail_on_qc_passes_exits_0(example_fastq, tmp_path, monkeypatch):
    json_path = tmp_path / 'pass.fastqp.json'
    _run([str(example_fastq), '-o', 'figs', '-j', str(json_path),
          '-mq', '0', '--kmer-slope', '1000', '--min-reads', '100',
          '--min-q30-rate', '0', '--fail-on-qc', '-q'],
         tmp_path, monkeypatch)
    payload = json.loads(json_path.read_text())
    assert payload['qc']['status'] == 'pass'


def test_max_dup_rate_with_and_without_duplicates_flag(tmp_path, monkeypatch, capsys):
    pytest.importorskip('pybloom_live')
    fastq = _write_duplicate_fastq(tmp_path / 'dup.fastq')

    # Without -d: check is recorded as skipped with a note on stderr
    json_skipped = tmp_path / 'skipped.fastqp.json'
    _run([str(fastq), '-o', 'figs1', '-j', str(json_skipped),
          '--max-dup-rate', '0.2'], tmp_path, monkeypatch)
    assert 'skipped' in capsys.readouterr().err.lower()
    skipped_payload = json.loads(json_skipped.read_text())
    assert skipped_payload['qc']['checks']['max_dup_rate']['status'] == 'skipped'

    # With -d: duplicate rate ~0.5 exceeds 0.2 -> fail with exit code 3
    json_fail = tmp_path / 'fail.fastqp.json'
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as excinfo:
        main([str(fastq), '-o', 'figs2', '-j', str(json_fail),
              '-d', '--max-dup-rate', '0.2', '--fail-on-qc', '-q'])
    assert excinfo.value.code == QC_FAIL_EXIT_CODE
    fail_payload = json.loads(json_fail.read_text())
    assert fail_payload['qc']['checks']['max_dup_rate']['status'] == 'fail'
    assert any('DuplicateWarning' in w for w in fail_payload['qc']['warnings'])


@pytest.mark.parametrize('content,expected', [
    ('not-json', 'invalid json'),
    ('[1, 2, 3]', 'json object'),
    ('{"unknown_key": 1}', 'unknown key'),
    ('{"median_qual": -5}', 'median_qual'),
    ('{"kmer_pvalue": 0}', 'kmer_pvalue'),
    ('{"max_dup_rate": 1.5}', 'max_dup_rate'),
    ('{"min_reads": true}', 'min_reads'),
    ('{"min_q30_rate": -0.1}', 'min_q30_rate'),
])
def test_invalid_qc_config_rejected(example_fastq, tmp_path, monkeypatch, content, expected):
    cfg = tmp_path / 'bad.json'
    cfg.write_text(content)
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as excinfo:
        main([str(example_fastq), '-o', 'figs', '-e', 'out.tsv',
              '--qc-config', str(cfg), '-q'])
    assert expected in str(excinfo.value.code).lower()


def test_single_file_header_option(example_fastq, tmp_path, monkeypatch):
    tsv_path = tmp_path / 'out.tsv'
    _run([str(example_fastq), '-o', 'figs', '-e', str(tsv_path),
          '--header', '-q'], tmp_path, monkeypatch)
    lines = tsv_path.read_text().splitlines()
    assert lines[0] == 'sample\tobservation\tcycle\tvalue'
    assert lines[1].startswith('%s\treads\tNone\t200' % example_fastq)


def test_batch_multiple_inputs_and_combined_tsv(tmp_path, monkeypatch):
    fq1 = tmp_path / 'sample_a.fastq'
    fq2 = tmp_path / 'sample_b.fastq'
    sam = _write_sam(tmp_path / 'sample_c.sam')
    write_fastq(str(fq1), n=40, read_len=30, seed=1)
    write_fastq(str(fq2), n=60, read_len=30, seed=2)

    out_dir = tmp_path / 'batch_out'
    combined = tmp_path / 'combined.tsv'
    _run([str(fq1), str(fq2), str(sam), '-o', str(out_dir),
          '-e', str(out_dir), '-j', str(out_dir),
          '--combined', str(combined), '--header', '-q'],
         tmp_path, monkeypatch)

    for sample, expected_pngs, expected_reads in (
        ('sample_a', 9, 40),
        ('sample_b', 9, 60),
        ('sample_c', 10, 4),
    ):
        with zipfile.ZipFile(str(out_dir / (sample + '.zip'))) as archive:
            assert len(archive.namelist()) == expected_pngs
        tsv_lines = (out_dir / (sample + '.tsv')).read_text().splitlines()
        assert tsv_lines[0] == 'sample\tobservation\tcycle\tvalue'
        assert tsv_lines[1] == '%s\treads\tNone\t%d' % (sample, expected_reads)
        payload = json.loads((out_dir / (sample + '.fastqp.json')).read_text())
        assert payload['sample'] == sample
        assert payload['reads'] == expected_reads

    combined_lines = combined.read_text().splitlines()
    assert combined_lines[0] == 'sample\tobservation\tcycle\tvalue'
    reads_rows = [
        line.split('\t') for line in combined_lines[1:]
        if line.split('\t')[1] == 'reads'
    ]
    assert reads_rows == [
        ['sample_a', 'reads', 'None', '40'],
        ['sample_b', 'reads', 'None', '60'],
        ['sample_c', 'reads', 'None', '4'],
    ]


def test_batch_manifest_with_custom_names_and_comments(tmp_path, monkeypatch):
    dir1 = tmp_path / 'lane1'
    dir2 = tmp_path / 'lane2'
    dir1.mkdir()
    dir2.mkdir()
    fq1 = dir1 / 'reads.fastq'
    fq2 = dir2 / 'reads.fastq'
    write_fastq(str(fq1), n=25, read_len=25, seed=3)
    write_fastq(str(fq2), n=35, read_len=25, seed=4)

    manifest = tmp_path / 'samples.tsv'
    manifest.write_text(
        '# comment line\n'
        '\n'
        '%s\tctrl_1\n'
        '%s\ttrt_1\n' % (fq1, fq2)
    )
    out_dir = tmp_path / 'manifest_out'
    _run(['--manifest', str(manifest), '-o', str(out_dir), '-q'],
         tmp_path, monkeypatch)

    assert (out_dir / 'ctrl_1.zip').exists()
    assert (out_dir / 'trt_1.zip').exists()
    assert (out_dir / 'ctrl_1.tsv').exists()
    assert (out_dir / 'trt_1.tsv').exists()


def test_batch_validation_errors(tmp_path, monkeypatch):
    fq1 = tmp_path / 'a.fastq'
    fq2 = tmp_path / 'b.fastq'
    write_fastq(str(fq1), n=10, read_len=20, seed=1)
    write_fastq(str(fq2), n=10, read_len=20, seed=2)
    monkeypatch.chdir(tmp_path)

    # No inputs at all
    with pytest.raises(SystemExit) as excinfo:
        main(['-q'])
    assert 'input' in str(excinfo.value.code).lower()

    # Stdin in batch
    with pytest.raises(SystemExit) as excinfo:
        main([str(fq1), '-', '-q'])
    assert 'batch' in str(excinfo.value.code).lower()

    # -a/--name in batch
    with pytest.raises(SystemExit) as excinfo:
        main([str(fq1), str(fq2), '-a', 'shared', '-q'])
    assert 'batch' in str(excinfo.value.code).lower()

    # Duplicate sample names from different directories
    sub = tmp_path / 'sub'
    sub.mkdir()
    dup = sub / 'a.fastq'
    write_fastq(str(dup), n=10, read_len=20, seed=5)
    with pytest.raises(SystemExit) as excinfo:
        main([str(fq1), str(dup), '-o', str(tmp_path / 'out'), '-q'])
    assert 'duplicate' in str(excinfo.value.code).lower()

    # Stdout per-sample text/json rejected in batch
    with pytest.raises(SystemExit) as excinfo:
        main([str(fq1), str(fq2), '-e', '-', '-q'])
    assert 'combined' in str(excinfo.value.code).lower()
    with pytest.raises(SystemExit) as excinfo:
        main([str(fq1), str(fq2), '-j', '-', '-q'])
    assert 'directory' in str(excinfo.value.code).lower()


def test_batch_fail_on_qc_processes_all_samples_before_exiting(tmp_path, monkeypatch):
    fq_small = tmp_path / 'small.fastq'
    fq_large = tmp_path / 'large.fastq'
    write_fastq(str(fq_small), n=20, read_len=20, seed=1)
    write_fastq(str(fq_large), n=80, read_len=20, seed=2)

    out_dir = tmp_path / 'qc_batch'
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit) as excinfo:
        main([str(fq_small), str(fq_large), '-o', str(out_dir),
              '-j', str(out_dir), '--min-reads', '50', '-mq', '0',
              '--kmer-slope', '1000', '--fail-on-qc', '-q'])
    assert excinfo.value.code == QC_FAIL_EXIT_CODE
    # Both samples were fully processed and written
    small_json = json.loads((out_dir / 'small.fastqp.json').read_text())
    large_json = json.loads((out_dir / 'large.fastqp.json').read_text())
    assert small_json['qc']['status'] == 'fail'
    assert large_json['qc']['status'] == 'pass'
    assert (out_dir / 'large.zip').exists()
