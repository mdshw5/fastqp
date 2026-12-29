"""Smoke tests for every plotting function (headless Agg backend)."""

import io
import zipfile
from collections import defaultdict

import matplotlib
import matplotlib.pyplot as plt
import pytest
import warnings

from fastqp import plots


def _archive():
    return zipfile.ZipFile(io.BytesIO(), mode='w')


POSITIONS = [1, 2, 3, 4, 5]
QUANTILES = [
    [10, 20, 30, 35, 40],
    [11, 21, 31, 36, 41],
    [12, 22, 32, 37, 42],
    [13, 23, 33, 38, 43],
    [14, 24, 34, 39, 44],
]
FIG_KW = {'figsize': (4, 3)}


def test_backend_is_headless():
    assert matplotlib.get_backend().lower() == 'agg'


def test_qualplot():
    archive = _archive()
    plots.qualplot(POSITIONS, QUANTILES, archive, FIG_KW)
    assert 'quality_score_quantiles.png' in archive.namelist()


def test_qualdist():
    archive = _archive()
    qualities = [
        defaultdict(int, {10: 3, 30: 5}),
        defaultdict(int, {20: 2}),
    ]
    median = plots.qualdist(qualities, archive, FIG_KW)
    assert median >= 10
    assert 'quality_score_distribution.png' in archive.namelist()


def test_qualmap():
    archive = _archive()
    qualities = defaultdict(lambda: defaultdict(int))
    qualities[1] = {10: 3, 20: 2}
    qualities[2] = {10: 1, 30: 4}
    plots.qualmap(qualities, archive, FIG_KW)
    assert 'quality_score_heatmap.png' in archive.namelist()


def test_depthplot():
    archive = _archive()
    plots.depthplot(defaultdict(int, {50: 10, 51: 20, 52: 5}),
                     archive, FIG_KW)
    assert 'read_length_distribution.png' in archive.namelist()


def test_gcplot_and_gcdist():
    archive = _archive()
    plots.gcplot(POSITIONS, [40, 45, 50, 55, 60], archive, FIG_KW)
    plots.gcdist({40: 5, 50: 10, 60: 3}, archive, FIG_KW)
    names = archive.namelist()
    assert 'cycle_specific_gc.png' in names
    assert 'gc_distribution.png' in names


def test_nucplot():
    archive = _archive()
    counts = defaultdict(lambda: defaultdict(int))
    for pos in POSITIONS:
        counts[pos].update({'A': 10, 'C': 5, 'G': 4, 'T': 1})
    plots.nucplot(POSITIONS, {'A', 'C', 'G', 'T'}, counts, archive, FIG_KW)
    assert 'cycle_specific_base_composition.png' in archive.namelist()


def test_kmerplot():
    archive = _archive()
    counts = defaultdict(lambda: defaultdict(int))
    for pos in POSITIONS:
        counts[pos].update({'ACGTA': 5, 'CGTAC': 2})
    plots.kmerplot(POSITIONS, counts, archive, ['ACGTA'], FIG_KW)
    assert 'cycle_specific_kmers.png' in archive.namelist()


def test_kmerplot_without_kmers_is_a_noop():
    archive = _archive()
    plots.kmerplot(POSITIONS, defaultdict(lambda: defaultdict(int)),
                   archive, [], FIG_KW)
    assert archive.namelist() == []


def test_adaptermerplot():
    archive = _archive()
    counts = defaultdict(lambda: defaultdict(int))
    for pos in POSITIONS:
        counts[pos].update({'ACGTA': 5, 'CGTAC': 2})
    plots.adaptermerplot(POSITIONS, counts, {'ACGTA', 'CGTAC'},
                         archive, FIG_KW)
    assert ('cycle_specific_potiential_adapter_kmers.png'
            in archive.namelist())


def test_adaptermerplot_without_adapter_kmers_is_a_noop():
    archive = _archive()
    counts = defaultdict(lambda: defaultdict(int))
    for pos in POSITIONS:
        counts[pos].update({'ACGTA': 5})
    plots.adaptermerplot(POSITIONS, counts, {'TTTTT'}, archive, FIG_KW)
    assert archive.namelist() == []


def test_mismatchplot_handles_zero_depth():
    """Regression test for #33: empty per-position counts must not divide by zero."""
    archive = _archive()
    counts = {
        ref: defaultdict(lambda: defaultdict(int))
        for ref in ('A', 'C', 'G', 'T')
    }
    # One position has observations, the rest are empty
    counts['C'][1]['G'] = 1
    plots.mismatchplot(POSITIONS, counts, archive, FIG_KW)
    assert 'cycle_specific_base_mismatches.png' in archive.namelist()


def test_plots_close_figures_after_archiving():
    plt.close('all')
    archive = _archive()
    plots.qualplot(POSITIONS, QUANTILES, archive, FIG_KW)
    assert plt.get_fignums() == []


def test_zero_quality_plots_do_not_crash():
    archive = _archive()
    zero_quantiles = [[0, 0, 0, 0, 0] for _ in POSITIONS]
    plots.qualplot(POSITIONS, zero_quantiles, archive, FIG_KW)
    qualities = defaultdict(lambda: defaultdict(int))
    for pos in POSITIONS:
        qualities[pos][0] = 5
    median = plots.qualdist(qualities.values(), archive, FIG_KW)
    assert median == 0.0
    plots.qualmap(qualities, archive, FIG_KW)
    names = archive.namelist()
    assert 'quality_score_quantiles.png' in names
    assert 'quality_score_distribution.png' in names
    assert 'quality_score_heatmap.png' in names


def test_gcdist_zero_variance_no_runtime_warning():
    archive = _archive()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        plots.gcdist({50: 100}, archive, FIG_KW)
    runtime_warnings = [w for w in caught if issubclass(w.category, RuntimeWarning)]
    assert runtime_warnings == []
    assert 'gc_distribution.png' in archive.namelist()


def test_nucplot_does_not_mutate_counts_for_leftlimit():
    archive = _archive()
    positions = [5, 6, 7]
    counts = defaultdict(lambda: defaultdict(int))
    for pos in positions:
        counts[pos].update({'A': 5, 'C': 5, 'G': 5, 'T': 5})
    plots.nucplot(positions, {'A', 'C', 'G', 'T'}, counts, archive, FIG_KW)
    assert 1 not in counts
    assert 'cycle_specific_base_composition.png' in archive.namelist()
