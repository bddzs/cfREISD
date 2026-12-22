"""Memory-safe cfREISD scoring with long-ROI tiling support.

The scorer keeps the four-input interface used by cfREISD and writes the
legacy column names alongside the revised names.  It reads the valid-fragment
TSV once, keeps only target-hit dictionaries and ROI bins in memory, and uses
positive log2 enrichment for all efficiency scores.
"""

from __future__ import annotations

import csv
import json
import math
import os
from bisect import bisect_left, bisect_right
from collections import defaultdict

import pysam


EPS = 1.0e-9
DEFAULT_ROI_BIN_SIZE = 100
DEFAULT_READ_LENGTH = 150
DEFAULT_PROXIMITY_TAU = 50.0
DEFAULT_CUT_DENSITY_REFERENCE = 1.0e-6
from modules.contig_policy import CANONICAL_CONTIGS


def _float(value, default=0.0):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _read_targets(path):
    cpg = []
    rois = []
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            chrom = row.get("chrom", "")
            if not chrom or not row.get("start") or not row.get("end"):
                continue
            start = int(row["start"])
            end = int(row["end"])
            if end <= start:
                continue
            kind = row.get("target_type", "CpG").strip().lower()
            if kind == "cpg":
                cpg.append(
                    {
                        "id": len(cpg),
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "weight": _float(row.get("weight"), 1.0),
                    }
                )
            else:
                rois.append((chrom, start, end))
    return cpg, rois


def _merge_intervals(intervals):
    merged = {}
    by_chrom = defaultdict(list)
    for chrom, start, end in intervals:
        by_chrom[chrom].append((start, end))
    for chrom, values in by_chrom.items():
        values.sort()
        output = []
        for start, end in values:
            if not output or start > output[-1][1]:
                output.append([start, end])
            else:
                output[-1][1] = max(output[-1][1], end)
        merged[chrom] = [(x[0], x[1]) for x in output]
    return merged


def _build_roi_bins(roi_by_chrom, bin_size):
    bin_lengths = {}
    total_bins = 0
    total_bp = 0
    for chrom, intervals in roi_by_chrom.items():
        for interval_index, (start, end) in enumerate(intervals):
            total_bp += end - start
            first = (start // bin_size) * bin_size
            cursor = first
            while cursor < end:
                overlap_start = max(start, cursor)
                overlap_end = min(end, cursor + bin_size)
                if overlap_end > overlap_start:
                    key = (chrom, cursor, interval_index)
                    bin_lengths[key] = bin_lengths.get(key, 0) + (
                        overlap_end - overlap_start
                    )
                cursor += bin_size
    total_bins = len(bin_lengths)
    return bin_lengths, total_bins, total_bp


def _build_indexes(cpg, roi_by_chrom):
    cpg_by_chrom = defaultdict(list)
    for item in cpg:
        cpg_by_chrom[item["chrom"]].append(item)
    cpg_starts = {}
    for chrom, values in cpg_by_chrom.items():
        values.sort(key=lambda x: (x["start"], x["end"], x["id"]))
        cpg_starts[chrom] = [x["start"] for x in values]
    roi_starts = {
        chrom: [x[0] for x in values]
        for chrom, values in roi_by_chrom.items()
    }
    return cpg_by_chrom, cpg_starts, roi_starts


def _overlapping_roi_segments(chrom, start, end, roi_by_chrom, roi_starts):
    intervals = roi_by_chrom.get(chrom, [])
    starts = roi_starts.get(chrom, [])
    if not intervals:
        return
    index = bisect_right(starts, start) - 1
    if index < 0:
        index = 0
    while index < len(intervals) and intervals[index][1] <= start:
        index += 1
    while index < len(intervals) and intervals[index][0] < end:
        roi_start, roi_end = intervals[index]
        left = max(start, roi_start)
        right = min(end, roi_end)
        if right > left:
            yield index, left, right
        index += 1


def _find_cpg_hits(chrom, start, end, cpg_by_chrom, cpg_starts):
    values = cpg_by_chrom.get(chrom, [])
    starts = cpg_starts.get(chrom, [])
    if not values:
        return
    index = max(0, bisect_left(starts, start) - 1)
    while index < len(values) and values[index]["start"] < end:
        item = values[index]
        if item["end"] > start:
            yield item
        index += 1


def _genome_cpg_density(reference, cache_file=None):
    if cache_file and os.path.exists(cache_file):
        with open(cache_file) as handle:
            cached = json.load(handle)
        return float(cached["density"]), int(cached["length"])

    fasta = pysam.FastaFile(reference)
    total_length = 0
    total_cpg = 0
    try:
        for chrom in fasta.references:
            if chrom not in CANONICAL_CONTIGS:
                continue
            chrom_length = fasta.get_reference_length(chrom)
            for start in range(0, chrom_length, 10_000_000):
                end = min(chrom_length, start + 10_000_000)
                sequence = fasta.fetch(chrom, start, end).upper()
                total_length += len(sequence)
                total_cpg += sequence.count("CG")
    finally:
        fasta.close()

    density = total_cpg / total_length if total_length else 0.0
    if cache_file:
        with open(cache_file, "w") as handle:
            json.dump(
                {
                    "length": total_length,
                    "cpg": total_cpg,
                    "density": density,
                },
                handle,
                indent=2,
            )
    return density, total_length


def _load_summary(path):
    result = {}
    if not path or not os.path.exists(path):
        return result
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            result[row["enzyme"]] = row
    return result


def _new_accumulator():
    return {
        "count": 0,
        "length": 0,
        "cpg": 0,
        "cpg_positive": 0,
        "roi_overlap": 0,
        "target_access": {},
        "roi_bins": set(),
    }


def _log2_enrichment(numerator, denominator):
    return math.log2((numerator + EPS) / (denominator + EPS))


def _bounded_ratio(value, reference):
    if value <= 0:
        return 0.0
    return value / (value + max(reference, EPS))


def _efficiency_scale(value):
    # A zero enrichment is 0.5; increasing positive enrichment approaches 1.
    return 1.0 / (1.0 + (2.0 ** (-value)))


def _write_tsv(path, fieldnames, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def calculate_all_scores(
    valid_file,
    reference,
    target_file,
    summary_file,
    output_dir,
    protocol=None,
):
    """Calculate revised single- or double-enzyme scores in one TSV pass."""

    os.makedirs(output_dir, exist_ok=True)
    protocol = protocol or {}
    library = protocol.get("library", {})
    scores_config = protocol.get("scores", {})
    read_length = int(
        protocol.get(
            "read_length",
            library.get("read_length", DEFAULT_READ_LENGTH),
        )
    )
    bin_size = int(
        scores_config.get(
            "roi_bin_size",
            protocol.get("roi_bin_size", DEFAULT_ROI_BIN_SIZE),
        )
    )
    tau = float(
        scores_config.get(
            "proximity_tau",
            protocol.get("proximity_tau", DEFAULT_PROXIMITY_TAU),
        )
    )
    cut_density_reference = float(
        scores_config.get(
            "cut_density_reference",
            DEFAULT_CUT_DENSITY_REFERENCE,
        )
    )

    cpg, raw_rois = _read_targets(target_file)
    roi_by_chrom = _merge_intervals(raw_rois)
    bin_lengths, total_roi_bins, total_roi_bp = _build_roi_bins(
        roi_by_chrom, max(1, bin_size)
    )
    cpg_by_chrom, cpg_starts, roi_starts = _build_indexes(cpg, roi_by_chrom)
    target_weights = {item["id"]: item["weight"] for item in cpg}
    target_total_weight = sum(target_weights.values())
    roi_cpg_ids = {
        item["id"]
        for item in cpg
        if any(
            right > item["start"] and left < item["end"]
            for _index, left, right in _overlapping_roi_segments(
                item["chrom"],
                item["start"],
                item["end"],
                roi_by_chrom,
                roi_starts,
            )
        )
    }
    roi_target_weight = sum(target_weights[i] for i in roi_cpg_ids)

    summary = _load_summary(summary_file)
    accumulators = {name: _new_accumulator() for name in summary}
    fasta = pysam.FastaFile(reference)
    try:
        with open(valid_file, newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                enzyme = row["enzyme"]
                acc = accumulators.setdefault(enzyme, _new_accumulator())
                chrom = row["chrom"]
                start = int(row["start"])
                end = int(row["end"])
                if (end <= start or chrom not in CANONICAL_CONTIGS or chrom not in fasta.references):
                    continue
                length = end - start
                sequence = fasta.fetch(chrom, start, end).upper()
                cpg_count = sequence.count("CG")
                acc["count"] += 1
                acc["length"] += length
                acc["cpg"] += cpg_count
                if cpg_count:
                    acc["cpg_positive"] += 1

                for target in _find_cpg_hits(
                    chrom, start, end, cpg_by_chrom, cpg_starts
                ):
                    left_distance = max(0, target["start"] - start)
                    right_distance = max(0, end - target["end"])
                    distance = min(left_distance, right_distance)
                    if distance >= read_length:
                        continue
                    proximity = math.exp(-distance / max(tau, EPS))
                    previous = acc["target_access"].get(target["id"], 0.0)
                    acc["target_access"][target["id"]] = max(
                        previous, proximity
                    )

                for interval_index, overlap_start, overlap_end in _overlapping_roi_segments(
                    chrom,
                    start,
                    end,
                    roi_by_chrom,
                    roi_starts,
                ):
                    acc["roi_overlap"] += overlap_end - overlap_start
                    first_bin = (overlap_start // max(1, bin_size)) * max(
                        1, bin_size
                    )
                    last_bin = ((overlap_end - 1) // max(1, bin_size)) * max(
                        1, bin_size
                    )
                    for cursor in range(
                        first_bin,
                        last_bin + max(1, bin_size),
                        max(1, bin_size),
                    ):
                        key = (chrom, cursor, interval_index)
                        if key in bin_lengths:
                            acc["roi_bins"].add(key)
    finally:
        fasta.close()

    cache_file = os.path.join(output_dir, "reference_background.json")
    genome_cpg_density, genome_length = _genome_cpg_density(
        reference, cache_file
    )

    metrics = {}
    for enzyme in sorted(accumulators):
        acc = accumulators[enzyme]
        meta = summary.get(enzyme, {})
        n_sel = acc["count"]
        selected_length = acc["length"]
        n_total = int(_float(meta.get("generated_subfragments"), n_sel))
        generated_length = _float(meta.get("generated_length"), selected_length)
        cut_events = _float(meta.get("cut_events"), 0.0)
        if n_total <= 0:
            n_total = n_sel
        if generated_length <= 0:
            generated_length = selected_length

        cpg_density = acc["cpg"] / selected_length if selected_length else 0.0
        cpg_enrichment = (
            (cpg_density + EPS) / (genome_cpg_density + EPS)
            if genome_cpg_density
            else 0.0
        )
        cut_density = cut_events / genome_length if genome_length else 0.0
        size_pass = n_sel / n_total if n_total else 0.0
        bs = 100.0 * (
            0.60 * _bounded_ratio(cpg_enrichment, 1.0)
            + 0.25 * _bounded_ratio(cut_density, cut_density_reference)
            + 0.15 * size_pass
        )

        background_cpg_per_fragment = (
            genome_cpg_density * generated_length / n_total
            if n_total
            else 0.0
        )
        bes = _log2_enrichment(
            acc["cpg"] / n_sel if n_sel else 0.0,
            background_cpg_per_fragment,
        )

        target_access = acc["target_access"]
        target_covered_weight = sum(
            target_weights[i] for i, value in target_access.items() if value > 0
        )
        target_score = sum(
            target_weights[i] * value for i, value in target_access.items()
        )
        target_cov = (
            target_covered_weight / target_total_weight
            if target_total_weight
            else 0.0
        )
        target_prox = (
            target_score / target_total_weight if target_total_weight else 0.0
        )
        ces = 100.0 * (0.70 * target_cov + 0.30 * target_prox)
        target_background = (
            target_total_weight / n_total if n_total else 0.0
        )
        cees = _log2_enrichment(
            target_score / n_sel if n_sel else 0.0,
            target_background,
        )

        covered_roi_bp = sum(
            bin_lengths[key] for key in acc["roi_bins"]
        )
        roi_base_cov = covered_roi_bp / total_roi_bp if total_roi_bp else 0.0
        roi_covered_weight = sum(
            target_weights[i]
            for i in roi_cpg_ids
            if target_access.get(i, 0.0) > 0
        )
        roi_cpg_cov = (
            roi_covered_weight / roi_target_weight
            if roi_target_weight
            else 0.0
        )
        roi_uniformity = (
            len(acc["roi_bins"]) / total_roi_bins
            if total_roi_bins
            else 0.0
        )
        res = 100.0 * (
            0.60 * roi_base_cov
            + 0.25 * roi_cpg_cov
            + 0.15 * roi_uniformity
        )
        expected_roi_overlap = (
            total_roi_bp * generated_length / genome_length
            if genome_length
            else 0.0
        )
        rees = _log2_enrichment(
            acc["roi_overlap"] / n_sel if n_sel else 0.0,
            expected_roi_overlap / n_total if n_total else 0.0,
        )

        metrics[enzyme] = {
            "enzyme": enzyme,
            "fragment_number": n_sel,
            "mean_length": selected_length / n_sel if n_sel else 0.0,
            "CpG_density_enrichment": cpg_enrichment,
            "cut_density": cut_density,
            "size_pass_rate": size_pass,
            "BS": bs,
            "BES": bes,
            "FU_BS": size_pass,
            "CpG_hits": sum(v>0 for v in target_access.values()),
            "CpG_total": len(cpg),
            "CpG_target_coverage": target_cov,
            "CpG_proximity": target_prox,
            "CES": ces,
            "CEES": cees,
            "TES_CpG": ces,
            "FU_TES_CpG": 2.0 ** cees,
            "ROI_hits": len({(key[0],key[2]) for key in acc["roi_bins"]}),
            "ROI_total": sum(map(len,roi_by_chrom.values())),
            "ROI_base_coverage": roi_base_cov,
            "ROI_CpG_coverage": roi_cpg_cov,
            "ROI_uniformity": roi_uniformity,
            "RES": res,
            "REES": rees,
            "TES_ROI": res,
            "FU_TES_ROI": 2.0 ** rees,
        }

    for item in metrics.values():
        global_group = 0.70 * item["BS"] / 100.0 + 0.30 * _efficiency_scale(
            item["BES"]
        )
        cpg_group = 0.70 * item["CES"] / 100.0 + 0.30 * _efficiency_scale(
            item["CEES"]
        )
        roi_group = 0.70 * item["RES"] / 100.0 + 0.30 * _efficiency_scale(
            item["REES"]
        )
        item["FINAL_SCORE"] = 100.0 * (
            0.30 * global_group + 0.40 * cpg_group + 0.30 * roi_group
        )

    rows = list(metrics.values())
    bs_fields = [
        "enzyme", "fragment_number", "mean_length",
        "CpG_density_enrichment", "cut_density", "size_pass_rate",
        "BS", "BES", "FU_BS",
    ]
    cpg_fields = [
        "CpG_hits", "CpG_total",
        "enzyme", "fragment_number", "CpG_target_coverage",
        "CpG_proximity", "CES", "CEES", "TES_CpG", "FU_TES_CpG",
    ]
    roi_fields = [
        "ROI_hits", "ROI_total",
        "enzyme", "fragment_number", "ROI_base_coverage",
        "ROI_CpG_coverage", "ROI_uniformity", "RES", "REES",
        "TES_ROI", "FU_TES_ROI",
    ]
    ranking_fields = [
        "enzyme", "fragment_number", "mean_length", "BS", "BES",
        "CES", "CEES", "RES", "REES", "TES_CpG", "TES_ROI",
        "FU_BS", "FU_TES_CpG", "FU_TES_ROI", "FINAL_SCORE",
    ]
    _write_tsv(
        os.path.join(output_dir, "BS_results.tsv"),
        bs_fields,
        [{key: row[key] for key in bs_fields} for row in rows],
    )
    _write_tsv(
        os.path.join(output_dir, "TES_CpG_results.tsv"),
        cpg_fields,
        [{key: row[key] for key in cpg_fields} for row in rows],
    )
    _write_tsv(
        os.path.join(output_dir, "TES_ROI_results.tsv"),
        roi_fields,
        [{key: row[key] for key in roi_fields} for row in rows],
    )
    rows.sort(key=lambda row: row["FINAL_SCORE"], reverse=True)
    _write_tsv(
        os.path.join(output_dir, "enzyme_ranking.tsv"),
        ranking_fields,
        [{key: row[key] for key in ranking_fields} for row in rows],
    )
    return rows
