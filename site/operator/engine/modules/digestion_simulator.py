"""Restriction-enzyme digestion simulation with REBASE cut notation.

The original cfREISD implementation treated every motif without ``^`` as if
it were cut at the right edge of the recognition sequence.  That loses the
meaning of REBASE annotations such as ``GGTCTC(1/5)`` and
``(8/13)GAGNNNNNCTC(13/8)``.  This module keeps the first-strand cut
coordinates, which are sufficient for the genomic fragment boundaries used by
cfREISD.
"""

import re
from functools import lru_cache


IUPAC = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "[AG]",
    "Y": "[CT]",
    "M": "[AC]",
    "K": "[GT]",
    "S": "[GC]",
    "W": "[AT]",
    "B": "[CGT]",
    "D": "[AGT]",
    "H": "[ACT]",
    "V": "[ACG]",
    "N": "[ACGT]",
}

_PARENTHETICAL_CUT = re.compile(r"\(\s*(-?\d+)\s*/\s*(-?\d+)\s*\)")


def _normalise_modifications(value):
    """Convert REBASE base-modification tokens to DNA letters."""

    value = re.sub(r"6mA", "A", value, flags=re.IGNORECASE)
    value = re.sub(r"5mC", "C", value, flags=re.IGNORECASE)
    value = re.sub(r"4mC", "C", value, flags=re.IGNORECASE)
    return value


@lru_cache(maxsize=2048)
def parse_recognition_sequence(motif):
    """Return ``(recognition, regex, cut_positions)``.

    ``cut_positions`` contains zero-based offsets on the strand written by
    REBASE.  A negative offset is upstream of the motif and an offset larger
    than the motif length is downstream.  For a symmetric ``^`` cut there is
    one offset.  For Type IIB notation with parentheses on both sides there
    are two offsets.  ``None`` means that the cut position was not specified.
    """

    raw = _normalise_modifications(str(motif).upper().strip())

    prefix = None
    match = _PARENTHETICAL_CUT.match(raw)
    if match:
        prefix = (int(match.group(1)), int(match.group(2)))
        raw = raw[match.end():]

    suffix = None
    match = _PARENTHETICAL_CUT.search(raw)
    if match and match.end() == len(raw):
        suffix = (int(match.group(1)), int(match.group(2)))
        raw = raw[:match.start()]

    recognition_chars = []
    regex_parts = []
    caret_position = None
    for base in raw.replace("^", "^" + "\x00").split("\x00"):
        # The split above lets us process the caret while preserving all
        # sequence characters.  There is at most one caret in valid REBASE
        # notation.
        if "^" in base:
            before, after = base.split("^", 1)
            for letter in before:
                if letter not in IUPAC:
                    raise ValueError(
                        f"Unsupported IUPAC base: {letter} in motif {motif}"
                    )
                recognition_chars.append(letter)
                regex_parts.append(IUPAC[letter])
            if caret_position is not None:
                raise ValueError(f"Multiple cut markers in motif {motif}")
            caret_position = len(recognition_chars)
            for letter in after:
                if letter not in IUPAC:
                    raise ValueError(
                        f"Unsupported IUPAC base: {letter} in motif {motif}"
                    )
                recognition_chars.append(letter)
                regex_parts.append(IUPAC[letter])
        else:
            for letter in base:
                if letter not in IUPAC:
                    raise ValueError(
                        f"Unsupported IUPAC base: {letter} in motif {motif}"
                    )
                recognition_chars.append(letter)
                regex_parts.append(IUPAC[letter])

    recognition = "".join(recognition_chars)
    if not recognition:
        raise ValueError(f"Empty recognition sequence in motif {motif}")

    if caret_position is not None:
        cut_positions = [caret_position]
    else:
        cut_positions = []
        if prefix is not None:
            # In REBASE, the first value in a leading (a/b) pair is the
            # distance upstream of the written strand's recognition sequence.
            cut_positions.append(-prefix[0])
        if suffix is not None:
            # In a trailing (a/b) pair, the first value is the distance from
            # the right edge on the written strand.
            cut_positions.append(len(recognition) + suffix[0])
        if not cut_positions:
            cut_positions = None

    return recognition, "".join(regex_parts), cut_positions


def find_cut_sites(sequence, motif):
    """Find all first-strand cut coordinates relative to ``sequence``."""

    sequence = sequence.upper()
    recognition, regex, cut_positions = parse_recognition_sequence(motif)
    if cut_positions is None:
        # Preserve legacy behavior for an explicitly enabled enzyme whose
        # source record lacks a cut coordinate. Such enzymes should normally
        # be disabled during input generation.
        cut_positions = [len(recognition)]

    pattern = re.compile(f"(?=({regex}))")
    sites = []
    for match in pattern.finditer(sequence):
        start = match.start()
        sites.extend(start + offset for offset in cut_positions)
    return sorted(set(sites))


def _build_subfragments(fragment, genomic_cuts, enzyme_name):
    start, end = int(fragment["start"]), int(fragment["end"])
    cuts = {c for c in genomic_cuts if start <= c <= end}
    if not cuts:
        return []
    bounds = sorted(cuts | {start, end})
    return [dict(chrom=fragment["chrom"], start=a, end=b, length=b-a, enzyme=enzyme_name,
                 left_boundary_type="enzyme" if a in cuts else "original",
                 right_boundary_type="enzyme" if b in cuts else "original")
            for a, b in zip(bounds, bounds[1:])]


@lru_cache(maxsize=2048)
def padding(motif):
    recognition, _, offsets = parse_recognition_sequence(motif)
    return len(recognition) + max((abs(i) for i in (offsets or [])), default=0)


def contextual_cuts(fragment, motif, fasta):
    """Interior cuts need a motif on the molecule. Test original endpoints against reference cut coordinates."""
    start, end = int(fragment["start"]), int(fragment["end"])
    chrom = fragment["chrom"]
    flank = padding(motif)
    left = max(0, start-flank)
    seq = fasta.fetch(chrom, left, end+flank).upper()
    offset = start-left
    internal = {start+i for i in find_cut_sites(seq[offset:offset+end-start], motif) if 0<i<end-start}
    internal.update(left+i for i in find_cut_sites(seq, motif) if left+i in (start,end))
    return internal


def simulate_digest(fragment, enzyme, fasta):
    cuts=contextual_cuts(fragment, enzyme["recognition_sequence"], fasta)
    return _build_subfragments(fragment, cuts, enzyme["enzyme_name"])
