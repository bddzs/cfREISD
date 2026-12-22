import csv
from bisect import bisect_left
from collections import defaultdict

import pysam


def load_targets(target_file):
    targets = []
    with open(target_file) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if row["target_type"] == "CpG":
                targets.append({
                    "chrom": row["chrom"],
                    "start": int(row["start"]),
                    "end": int(row["end"]),
                })
    return targets


def build_interval_index(intervals):
    grouped = defaultdict(list)
    for index, interval in enumerate(intervals):
        grouped[interval["chrom"]].append((
            interval["start"],
            interval["end"],
            index,
        ))

    result = {}
    for chrom, entries in grouped.items():
        entries.sort()
        result[chrom] = {
            "entries": entries,
            "starts": [entry[0] for entry in entries],
            "max_length": max(entry[1] - entry[0] for entry in entries),
        }
    return result


def query_interval_index(index, chrom, start, end):
    chrom_index = index.get(chrom)
    if chrom_index is None:
        return []

    entries = chrom_index["entries"]
    starts = chrom_index["starts"]
    max_length = chrom_index["max_length"]

    first = bisect_left(starts, start - max_length + 1)
    last = bisect_left(starts, end)

    return [
        target_index
        for target_start, target_end, target_index in entries[first:last]
        if target_end > start and target_start < end
    ]


def calculate_tes_cpg(valid_file, reference, target_file, output_file):
    targets = load_targets(target_file)
    target_index = build_interval_index(targets)
    fasta = pysam.FastaFile(reference)

    enzymes = defaultdict(lambda: {
        "target_hit": set(),
        "target_fragments": 0,
        "target_cpg": 0,
        "target_length": 0,
    })

    total_cpg = 0
    total_length = 0
    total_fragments = 0

    try:
        with open(valid_file) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for fragment in reader:
                chrom = fragment["chrom"]
                start = int(fragment["start"])
                end = int(fragment["end"])
                length = end - start
                name = fragment["enzyme"]

                sequence = fasta.fetch(chrom, start, end).upper()
                cpg = sequence.count("CG")

                total_fragments += 1
                total_cpg += cpg
                total_length += length

                # Touch the entry so enzymes without target hits still appear.
                data = enzymes[name]
                hits = query_interval_index(
                    target_index,
                    chrom,
                    start,
                    end,
                )

                if hits:
                    data["target_hit"].update(hits)
                    data["target_fragments"] += 1
                    data["target_cpg"] += cpg
                    data["target_length"] += length
    finally:
        fasta.close()

    background_density = (
        total_cpg / total_length
        if total_length > 0
        else 0
    )

    with open(output_file, "w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "enzyme",
            "TES_CpG_recovery",
            "TES_CpG_enrichment",
            "TES_CpG",
            "FU_TES_CpG",
        ])

        for name, data in enzymes.items():
            recovery = (
                len(data["target_hit"]) / len(targets)
                if targets
                else 0
            )
            density = (
                data["target_cpg"] / data["target_length"]
                if data["target_length"] > 0
                else 0
            )
            enrichment = (
                density / background_density
                if background_density > 0
                else 0
            )
            score = recovery * enrichment
            utilization = (
                data["target_fragments"] / total_fragments
                if total_fragments > 0
                else 0
            )

            writer.writerow([
                name,
                recovery,
                enrichment,
                score,
                utilization,
            ])
