import os
import re

from setuptools import setup

HERE = os.path.abspath(os.path.dirname(__file__))
with open(os.path.join(HERE, 'README.md'), encoding='utf-8') as fh:
    LONG_DESCRIPTION = fh.read()
with open(os.path.join(HERE, 'fastqp', '__init__.py'), encoding='utf-8') as fh:
    VERSION = re.search(r'^__version__ = ["\']([^"\']+)["\']',
                        fh.read(), re.MULTILINE).group(1)

setup(
    name='fastqp',
    version=VERSION,
    author='Matthew Shirley',
    author_email='mdshw5@gmail.com',
    url='https://github.com/mdshw5/fastqp',
    description='Simple NGS read quality assessment using Python',
    long_description=LONG_DESCRIPTION,
    long_description_content_type='text/markdown',
    license='MIT',
    packages=['fastqp', 'fastqp.backports'],
    python_requires='>=3.10',
    install_requires=[
        'six',
        'matplotlib>=3.5.3',
        'numpy>=1.23.5',
        'simplesam>=0.1.4.2',
        'scipy>=1.9.3',
        'cycler',
    ],
    extras_require={
        'duplicates': ['pybloom-live>=4'],
    },
    entry_points={'console_scripts': ['fastqp = fastqp.cli:main']},
    classifiers=[
        "Development Status :: 5 - Production/Stable",
        "License :: OSI Approved :: MIT License",
        "Environment :: Console",
        "Intended Audience :: Science/Research",
        "Natural Language :: English",
        "Operating System :: Unix",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3 :: Only",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
        "Programming Language :: Python :: 3.13",
        "Programming Language :: Python :: 3.14",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
    ],
    project_urls={
        'Source': 'https://github.com/mdshw5/fastqp',
        'Tracker': 'https://github.com/mdshw5/fastqp/issues',
    })
