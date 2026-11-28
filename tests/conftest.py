"""Shared pytest configuration and fixtures for the fastqp test suite."""

import os
import sys
import tempfile

# Must be set before fastqp.plots imports matplotlib
os.environ.setdefault('MPLBACKEND', 'Agg')
if 'MPLCONFIGDIR' not in os.environ:
    os.environ['MPLCONFIGDIR'] = tempfile.mkdtemp(prefix='fastqp-mpl-')

# Allow the test modules to import the generator/helpers in this directory
sys.path.insert(0, os.path.dirname(__file__))

import pytest

from generate_test_data import write_fastq


@pytest.fixture(autouse=True)
def close_figures():
    """Close matplotlib figures after every test to keep memory bounded."""
    yield
    import matplotlib.pyplot as plt
    plt.close('all')


@pytest.fixture
def example_fastq(tmp_path):
    """A small random FASTQ file with a matching path."""
    path = tmp_path / 'example.fastq'
    write_fastq(str(path), n=200, read_len=50)
    return path
