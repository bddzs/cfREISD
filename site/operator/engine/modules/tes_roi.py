import csv
from collections import defaultdict

from modules.tes_cpg import build_interval_index, query_interval_index


HG38_SIZE = 3088286401


def load_roi(target_file):
    rois = []
    with open(target_file) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if row["target_type"] != "CpG":
                rois.append({
                    "chrom": row["chrom"],
                    "start": int(row["start"]),
                    "end": int(row["end"]),
                })
    return rois


def calculate_tes_roi(valid_file, reference, target_file, output_file):
    del reference  # Retained in the public API for backwards compatibility.

    rois = load_roi(target_file)
    roi_index = build_interval_index(rois)
    roi_length = sum(roi["end"] - roi["start"] for roi in rois)

    enzymes = defaultdict(lambda: {
        "roi_hit": set(),
        "roi_fragments": 0,
    })
    total_fragments = 0

    with open(valid_file) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for fragment in reader:
            chrom = fragment["chrom"]
            start = int(fragment["start"])
            end = int(fragment["end"])
            name = fragment["enzyme"]

            total_fragments += 1
            data = enzymes[name]
            hits = query_interval_index(
                roi_index,
                chrom,
                start,
                end,
            )
            if hits:
                data["roi_hit"].update(hits)
                data["roi_fragments"] += 1

    background_roi_ratio = (
        roi_length / HG38_SIZE
        if roi_length > 0
        else 0
    )

    with open(output_file, "w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "enzyme",
            "TES_ROI_recovery",
            "TES_ROI_enrichment",
            "TES_ROI",
            "FU_TES_ROI",
        ])

        for name, data in enzymes.items():
            recovery = (
                len(data["roi_hit"]) / len(rois)
                if rois
                else 0
            )
            observed_ratio = (
                data["roi_fragments"] / total_fragments
                if total_fragments > 0
                else 0
            )
            enrichment = (
                observed_ratio / background_roi_ratio
                if background_roi_ratio > 0
                else 0
            )
            score = recovery * enrichment

            writer.writerow([
                name,
                recovery,
                enrichment,
                score,
                observed_ratio,
            ])
