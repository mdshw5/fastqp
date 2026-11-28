"""Generate a small random FASTQ file for tests and smoke checks.

Importable as a module (the file is not written unless ``write_fastq`` is
called or this file is executed as a script); pytest imports it while
collecting doctests, so module-level side effects must be avoided.
"""

import random
from math import log


def qual_to_prob(Q):
    return 10**(Q / -10)


def prob_to_qual(p):
    return -10 * log(p, 10)


def write_fastq(path, n=1000, read_len=100, seed=42):
    """Write ``n`` random reads of length ``read_len`` to ``path``."""
    rng = random.Random(seed)
    nucs = ('A', 'C', 'T', 'G')
    with open(path, 'w') as fastq:
        for i in range(n):
            fastq.write("@%s\n" % i)
            seq = [
                rng.choice(nucs) if rng.random() < 0.99 else 'N'
                for _ in range(read_len)
            ]
            fastq.write("".join(seq) + "\n")
            fastq.write("+\n")
            qual = [
                chr(int(prob_to_qual(1.0 - rng.random()) + 33))
                if base in nucs else '!' for base in seq
            ]
            fastq.write("".join(qual) + "\n")


if __name__ == '__main__':
    write_fastq('example.fastq')
