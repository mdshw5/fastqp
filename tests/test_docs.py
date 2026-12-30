"""Consistency tests ensuring documentation stays aligned with code and CLI."""

import inspect
import os
import re

from fastqp import plots
from fastqp.cli import build_parser

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_all_public_plot_functions_have_docstrings():
    public_funcs = [
        (name, obj) for name, obj in inspect.getmembers(plots, inspect.isfunction)
        if not name.startswith('_')
    ]
    assert public_funcs
    missing = [name for name, fn in public_funcs if not inspect.getdoc(fn)]
    assert missing == [], 'Missing docstrings in fastqp.plots: %s' % missing


def test_readme_documents_all_cli_options():
    with open(os.path.join(ROOT, 'README.md'), encoding='utf-8') as fh:
        readme = fh.read()
    parser = build_parser()
    missing = []
    for action in parser._actions:
        for opt in action.option_strings:
            if opt not in readme:
                missing.append(opt)
    assert missing == [], 'CLI options missing from README.md: %s' % missing


def test_analysis_modules_doc_covers_all_plot_outputs():
    doc_path = os.path.join(ROOT, 'docs', 'analysis_modules.md')
    with open(doc_path, encoding='utf-8') as fh:
        doc_text = fh.read()
    plots_source = inspect.getsource(plots)
    png_names = sorted(set(re.findall(r"'([a-z0-9_]+\.png)'", plots_source)))
    # mbiasplot is a legacy bisulfite helper not wired into the CLI
    expected_pngs = [
        name for name in png_names
        if name != 'cycle_specific_methylation_bias.png'
    ]
    assert expected_pngs
    missing = [name for name in expected_pngs if name not in doc_text]
    assert missing == [], 'Plot PNGs missing from docs/analysis_modules.md: %s' % missing
