import random

import pysam


def _parse_fragment(line):
    fields = line.rstrip("\n").split("\t")
    return {
        "chrom": fields[0],
        "start": int(fields[1]),
        "end": int(fields[2]),
    }


def _iter_all_fragments(path):
    tabix = pysam.TabixFile(path)
    try:
        for chrom in tabix.contigs:
            for line in tabix.fetch(chrom):
                yield _parse_fragment(line)
    finally:
        tabix.close()


def stream_fragments(
    path,
    max_fragments=None,
    sampling_mode="reservoir",
    seed=20260901,
    allowed_contigs=None,
):
    """Stream all fragments or return a reproducible bounded sample.

    With ``max_fragments=None`` this keeps the original fully streaming
    behavior.  With a limit, ``reservoir`` scans the whole BGZF file and
    produces an unbiased sample using O(max_fragments) memory.  ``head`` is
    retained only for backwards-compatible debugging and is coordinate
    biased for sorted files.
    """

    allowed = (
        set(allowed_contigs)
        if allowed_contigs is not None
        else None
    )

    def accepted_fragments():
        for fragment in _iter_all_fragments(path):
            if allowed is None or fragment["chrom"] in allowed:
                yield fragment

    if max_fragments is None:
        yield from accepted_fragments()
        return

    if max_fragments <= 0:
        return

    if sampling_mode == "head":
        for index, fragment in enumerate(accepted_fragments()):
            if index >= max_fragments:
                break
            yield fragment
        return

    if sampling_mode != "reservoir":
        raise ValueError(
            "Unknown sampling_mode: " + str(sampling_mode)
        )

    rng = random.Random(seed)
    reservoir = []

    for seen, fragment in enumerate(accepted_fragments(), start=1):
        if seen <= max_fragments:
            reservoir.append(fragment)
            continue

        replacement = rng.randrange(seen)
        if replacement < max_fragments:
            reservoir[replacement] = fragment

    # Stable output makes repeated tests easier to compare and inspect.
    reservoir.sort(
        key=lambda fragment: (
            fragment["chrom"],
            fragment["start"],
            fragment["end"],
        )
    )

    yield from reservoir
