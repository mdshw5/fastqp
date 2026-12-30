"""SAM/BAM cytosine methylation decoding for Bismark and SAMtags (MM/ML/MN).

Supports:
- Standard SAMtags base-modification tags (``MM``/``ML``/``MN`` and legacy
  lowercase ``Mm``/``Ml``), including both single-strand callers (ONT Dorado,
  PacBio) and dual-strand hairpin bisulfite callers such as ``mdshw5/bobbypin``
  (``C+m`` top-strand and ``G-m`` bottom-strand 5mC in implicit ``.`` and
  explicit ``?`` modes).
- Bismark methylation call strings (``XM:Z``) with CpG (``Z``/``z``), CHG
  (``X``/``x``), CHH (``H``/``h``), and unknown-context (``U``/``u``) calls.
"""

from collections import defaultdict

from fastqp import decode_tag

_BISMARK_MAP = {
    'Z': ('CpG', True),
    'z': ('CpG', False),
    'X': ('CHG', True),
    'x': ('CHG', False),
    'H': ('CHH', True),
    'h': ('CHH', False),
    'U': ('other', True),
    'u': ('other', False),
}

_CHEBI_5MC = '27551'


def parse_sam_tags_safe(read):
    """Parse SAM optional tags on a ``simplesam.Sam`` record, including ``B`` arrays.

    ``simplesam`` raises ``NotImplementedError`` on ``B`` (numeric array) and
    ``H`` (hex array) tags such as ``ML:B:C,...``. Parsing into
    ``read._cache['tags']`` here allows ``read.tags``, ``read['MD']``, and
    ``read.parse_md()`` to work seamlessly on files carrying ``ML`` tags.
    """
    cache = getattr(read, '_cache', None)
    if cache is not None and 'tags' in cache:
        return cache['tags']
    raw_tags = getattr(read, '_tags', ())
    parsed = {}
    for field in raw_tags:
        if not field:
            continue
        try:
            tag, _, value = decode_tag(field)
            parsed[tag] = value
        except (ValueError, IndexError, NotImplementedError):
            continue
    if cache is not None:
        cache['tags'] = parsed
    return parsed


def _parse_mm_group(group):
    """Parse a single ``MM`` group (without trailing semicolon).

    Returns ``(canonical, strand, codes, chebi, implicit, deltas)`` or ``None``
    for an empty group.
    """
    if not group:
        return None
    canonical = group[0].upper()
    if canonical not in 'ACGTUN':
        raise ValueError("Invalid MM canonical base %r in group %r" % (group[0], group))
    if len(group) < 2 or group[1] not in '+-':
        raise ValueError("Invalid MM strand in group %r" % (group,))
    strand = group[1]
    pos = 2
    codes = []
    chebi = None
    if pos < len(group) and group[pos].isdigit():
        start = pos
        while pos < len(group) and group[pos].isdigit():
            pos += 1
        chebi = group[start:pos]
    else:
        while pos < len(group) and group[pos].isalpha():
            codes.append(group[pos])
            pos += 1
    implicit = True
    if pos < len(group) and group[pos] in '.?':
        implicit = group[pos] != '?'
        pos += 1
    deltas = []
    if pos < len(group):
        if group[pos] != ',':
            raise ValueError("Malformed MM group %r" % (group,))
        for raw_delta in group[pos + 1:].split(','):
            delta = int(raw_delta)
            if delta < 0:
                raise ValueError("Negative MM delta in group %r" % (group,))
            deltas.append(delta)
    return canonical, strand, codes, chebi, implicit, deltas


def _context_for_position(orig_seq, index, strand):
    """Classify a cytosine call at ``index`` in ``orig_seq`` into CpG/CHG/CHH/other."""
    length = len(orig_seq)
    if strand == '+':
        if index + 1 < length and orig_seq[index + 1] == 'G':
            return 'CpG'
        if index + 2 < length and orig_seq[index + 1] in 'ACT':
            if orig_seq[index + 2] == 'G':
                return 'CHG'
            if orig_seq[index + 2] in 'ACT':
                return 'CHH'
        return 'other'
    # Bottom-strand cytosine opposite a 'G' at ``index`` (e.g. bobbypin G-m)
    if index - 1 >= 0 and orig_seq[index - 1] == 'C':
        return 'CpG'
    if index - 2 >= 0 and orig_seq[index - 1] in 'AGT':
        if orig_seq[index - 2] == 'C':
            return 'CHG'
        if orig_seq[index - 2] in 'AGT':
            return 'CHH'
    return 'other'


def decode_samtags_methylation(orig_seq, mm, ml=None, mn=None, threshold=0.5):
    """Decode SAMtags ``MM``/``ML``/``MN`` into 5mC calls in original-read coordinates.

    Parameters
    ----------
    orig_seq : str
        Read sequence in the original as-sequenced molecule orientation (i.e.
        reverse-complemented when SAM ``FLAG 0x10`` is set).
    mm : str
        Value of the ``MM:Z`` (or legacy ``Mm:Z``) tag.
    ml : sequence of int or None
        Optional ``ML:B:C`` (or legacy ``Ml:B:C``) modification likelihood
        bytes in ``0..255``.
    mn : int or None
        Optional ``MN:i`` expected ``SEQ`` length. Records whose sequence
        length does not match ``mn`` return ``None``.
    threshold : float
        Minimum ``ML / 255.0`` probability to call a listed site methylated
        (default ``0.5``; ``ML == 0`` is always called unmethylated).

    Returns
    -------
    list of tuple or None
        List of ``(index, context, is_methylated)`` tuples sorted by 0-based
        ``orig_seq`` index, or ``None`` if no 5mC groups are present or tags
        are inconsistent with the sequence.
    """
    if not isinstance(mm, str):
        return None
    seq = orig_seq.upper()
    if mn is not None and int(mn) != len(seq):
        return None
    ml_values = list(ml) if ml is not None else None

    calls = []
    has_5mc_group = False
    value_index = 0
    for group in mm.split(';'):
        if not group:
            continue
        try:
            canonical, strand, codes, chebi, implicit, deltas = _parse_mm_group(group)
        except ValueError:
            return None

        step = max(len(codes), 1)
        is_5mc_top = (
            canonical == 'C' and strand == '+'
            and ('m' in codes or chebi == _CHEBI_5MC)
        )
        is_5mc_bottom = (
            canonical == 'G' and strand == '-'
            and ('m' in codes or chebi == _CHEBI_5MC)
        )
        if not (is_5mc_top or is_5mc_bottom):
            value_index += len(deltas) * step
            continue

        has_5mc_group = True
        code_offset = codes.index('m') if 'm' in codes else 0
        positions = [i for i, base in enumerate(seq) if base == canonical]
        listed_indices = set()
        location = None
        for delta in deltas:
            location = delta if location is None else location + delta + 1
            if location >= len(positions):
                return None
            seq_idx = positions[location]
            ml_idx = value_index + code_offset
            value_index += step
            listed_indices.add((seq_idx, ml_idx))

        listed_pos_set = {seq_idx for seq_idx, _ in listed_indices}
        calls.append((positions, strand, implicit, listed_indices, listed_pos_set))

    if not has_5mc_group:
        return None
    if ml_values is not None and len(ml_values) != value_index:
        return None

    decoded = []
    for positions, strand, implicit, listed_indices, listed_pos_set in calls:
        for seq_idx, ml_idx in listed_indices:
            if ml_values is None:
                is_meth = True
            else:
                ml_val = ml_values[ml_idx]
                is_meth = (ml_val > 0) and (ml_val / 255.0 >= threshold)
            ctx = _context_for_position(seq, seq_idx, strand)
            decoded.append((seq_idx, ctx, is_meth))
        if implicit:
            for seq_idx in positions:
                if seq_idx not in listed_pos_set:
                    ctx = _context_for_position(seq, seq_idx, strand)
                    decoded.append((seq_idx, ctx, False))

    decoded.sort(key=lambda item: item[0])
    return decoded


def decode_bismark_methylation(stored_seq, reverse, xm):
    """Decode a Bismark ``XM:Z`` tag into calls in original-read coordinates.

    ``XM`` is co-linear with SAM ``SEQ``; when ``reverse`` (``FLAG 0x10``) is
    True, the call string is reversed to align with original-read cycles.
    """
    if not isinstance(xm, str) or len(xm) != len(stored_seq):
        return None
    orig_xm = xm[::-1] if reverse else xm
    decoded = []
    for index, ch in enumerate(orig_xm):
        entry = _BISMARK_MAP.get(ch)
        if entry is not None:
            ctx, is_meth = entry
            decoded.append((index, ctx, is_meth))
    return decoded


def extract_read_methylation(read, stored_seq, orig_seq, fmt='auto', threshold=0.5):
    """Extract methylation calls from a ``simplesam.Sam`` record.

    Returns ``(detected_format, calls)`` where ``calls`` is a list of
    ``(orig_index, context, is_methylated)`` tuples or ``None`` if no matching
    methylation tags are present.
    """
    tags = parse_sam_tags_safe(read)

    if fmt in ('auto', 'samtags'):
        mm = tags.get('MM')
        if mm is None:
            mm = tags.get('Mm')
        if mm is not None:
            ml = tags.get('ML')
            if ml is None:
                ml = tags.get('Ml')
            mn = tags.get('MN')
            calls = decode_samtags_methylation(
                orig_seq, mm, ml=ml, mn=mn, threshold=threshold)
            if calls is not None:
                return 'samtags', calls
            if fmt == 'samtags':
                return None, None

    if fmt in ('auto', 'bismark'):
        xm = tags.get('XM')
        if xm is not None:
            calls = decode_bismark_methylation(stored_seq, read.reverse, xm)
            if calls is not None:
                return 'bismark', calls

    return None, None


class MethylationStats:
    """Accumulator for per-cycle and per-read cytosine methylation metrics."""

    def __init__(self, fmt='auto', threshold=0.5):
        self.format = fmt
        self.threshold = threshold
        self.reads_with_calls = 0
        self.detected_formats = set()
        self.cycle = defaultdict(lambda: {
            'cpg_meth': 0,
            'cpg_unmeth': 0,
            'chg_meth': 0,
            'chg_unmeth': 0,
            'chh_meth': 0,
            'chh_unmeth': 0,
            'other_meth': 0,
            'other_unmeth': 0,
        })
        self.read_methyl_pct = defaultdict(int)

    def add_read(self, detected_fmt, calls, start, stop):
        """Record decoded calls for one read, applying 0-based ``[start:stop]`` limits."""
        if not calls:
            return
        read_meth = 0
        read_unmeth = 0
        for index, ctx, is_meth in calls:
            if index < start or (stop is not None and index >= stop):
                continue
            cycle_num = index + 1
            bucket = self.cycle[cycle_num]
            prefix = ctx.lower()
            key = prefix + ('_meth' if is_meth else '_unmeth')
            bucket[key] += 1
            if is_meth:
                read_meth += 1
            else:
                read_unmeth += 1

        total = read_meth + read_unmeth
        if total > 0:
            self.reads_with_calls += 1
            self.detected_formats.add(detected_fmt)
            pct = int(round(100.0 * read_meth / total))
            pct = max(0, min(100, pct))
            self.read_methyl_pct[pct] += 1

    @property
    def has_data(self):
        return self.reads_with_calls > 0

    def cycle_metrics(self, pos):
        """Return summary counts and percentages for a 1-based cycle ``pos``."""
        bucket = self.cycle.get(pos)
        if not bucket:
            return None
        cpg_m = bucket['cpg_meth']
        cpg_u = bucket['cpg_unmeth']
        non_cpg_m = bucket['chg_meth'] + bucket['chh_meth'] + bucket['other_meth']
        non_cpg_u = bucket['chg_unmeth'] + bucket['chh_unmeth'] + bucket['other_unmeth']
        all_m = cpg_m + non_cpg_m
        all_u = cpg_u + non_cpg_u
        cpg_tot = cpg_m + cpg_u
        non_cpg_tot = non_cpg_m + non_cpg_u
        all_tot = all_m + all_u
        if all_tot == 0:
            return None
        return {
            'cpg_meth': cpg_m,
            'cpg_unmeth': cpg_u,
            'cpg_meth_pct': round(100.0 * cpg_m / cpg_tot, 4) if cpg_tot else None,
            'non_cpg_meth': non_cpg_m,
            'non_cpg_unmeth': non_cpg_u,
            'non_cpg_meth_pct': round(100.0 * non_cpg_m / non_cpg_tot, 4) if non_cpg_tot else None,
            'non_cpg_conv_pct': round(100.0 * non_cpg_u / non_cpg_tot, 4) if non_cpg_tot else None,
            'all_c_conv_pct': round(100.0 * all_u / all_tot, 4),
        }

    def summary(self):
        """Return aggregate methylation and conversion percentages across the file."""
        cpg_m = sum(b['cpg_meth'] for b in self.cycle.values())
        cpg_u = sum(b['cpg_unmeth'] for b in self.cycle.values())
        non_cpg_m = sum(
            b['chg_meth'] + b['chh_meth'] + b['other_meth']
            for b in self.cycle.values()
        )
        non_cpg_u = sum(
            b['chg_unmeth'] + b['chh_unmeth'] + b['other_unmeth']
            for b in self.cycle.values()
        )
        cpg_tot = cpg_m + cpg_u
        non_cpg_tot = non_cpg_m + non_cpg_u
        all_tot = cpg_tot + non_cpg_tot
        all_u = cpg_u + non_cpg_u

        total_reads = sum(self.read_methyl_pct.values())
        mean_read_meth = (
            round(sum(pct * cnt for pct, cnt in self.read_methyl_pct.items()) / total_reads, 4)
            if total_reads > 0 else None
        )
        return {
            'cpg_methylation_pct': round(100.0 * cpg_m / cpg_tot, 4) if cpg_tot else None,
            'non_cpg_methylation_pct': (
                round(100.0 * non_cpg_m / non_cpg_tot, 4) if non_cpg_tot else None
            ),
            'non_cpg_conversion_pct': (
                round(100.0 * non_cpg_u / non_cpg_tot, 4) if non_cpg_tot else None
            ),
            'all_c_conversion_pct': round(100.0 * all_u / all_tot, 4) if all_tot else None,
            'mean_read_methyl_pct': mean_read_meth,
            'cpg_calls': cpg_tot,
            'non_cpg_calls': non_cpg_tot,
            'total_calls': all_tot,
        }

    def to_dict(self, positions):
        """Serialize methylation statistics for the versioned JSON output."""
        per_cycle = {}
        for pos in positions:
            metrics = self.cycle_metrics(pos)
            if metrics is not None:
                per_cycle[str(pos)] = metrics
        return {
            'enabled': True,
            'format': self.format,
            'threshold': self.threshold,
            'reads_with_calls': self.reads_with_calls,
            'detected_formats': sorted(self.detected_formats),
            'summary': self.summary(),
            'per_cycle': per_cycle,
            'read_methyl_pct': {
                str(pct): int(self.read_methyl_pct[pct])
                for pct in range(101)
            },
        }
