#!/usr/bin/env python3
"""Config-driven V5 score-weight application. Does not change raw V5 features."""
from __future__ import annotations
import csv
import math
from pathlib import Path

DEFAULT_WEIGHTS = {
    "BS": {"cpg_density_enrichment": 0.60, "cut_density": 0.25, "size_pass_rate": 0.15},
    "CES": {"target_cpg_coverage": 0.70, "target_cpg_proximity": 0.30},
    "RES": {"roi_base_coverage": 0.60, "roi_cpg_coverage": 0.25, "roi_uniformity": 0.15},
    "group": {"base_score": 0.70, "efficiency_score": 0.30},
    "final": {"global_cpg": 0.30, "target_cpg": 0.40, "roi": 0.30},
}


def _number(value, field):
    try:
        x = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"权重 {field} 必须是数字")
    if not math.isfinite(x) or x < 0 or x > 1:
        raise ValueError(f"权重 {field} 必须位于 [0, 1]")
    return x


def load_weights(protocol: dict) -> dict:
    scores = protocol.get("scores", {}) or {}
    supplied = scores.get("weights", {}) or {}
    merged = {}
    for group, defaults in DEFAULT_WEIGHTS.items():
        merged[group] = {}
        source = supplied.get(group, {}) or {}
        for key, default in defaults.items():
            merged[group][key] = _number(source.get(key, default), f"{group}.{key}")
        total = sum(merged[group].values())
        if not math.isclose(total, 1.0, rel_tol=0, abs_tol=1e-6):
            raise ValueError(f"权重组 scores.weights.{group} 合计必须为 1.000，目前为 {total:.6f}")
    return merged


def _f(row, key, default=0.0):
    try:
        return float(row.get(key, default) or default)
    except (TypeError, ValueError):
        return float(default)


def bounded_ratio(value: float, reference: float) -> float:
    if value <= 0:
        return 0.0
    return value / (value + max(reference, 1e-9))


def efficiency_scale(value: float) -> float:
    # Same V5 logistic scaling: zero enrichment maps to 0.5.
    value = max(-1020.0, min(1020.0, float(value)))
    return 1.0 / (1.0 + (2.0 ** (-value)))


def _read_tsv(path: Path):
    if not path.exists():
        return [], []
    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = list(reader.fieldnames or [])
        rows = list(reader)
    return fields, rows


def _write_tsv(path: Path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def apply_weights(output_dir: str | Path, protocol: dict) -> list[dict]:
    """Recalculate V5 weighted scores from V5's unweighted component columns."""
    out = Path(output_dir)
    weights = load_weights(protocol)
    scores_cfg = protocol.get("scores", {}) or {}
    cut_ref = float(scores_cfg.get("cut_density_reference", 1.0e-6))

    bs_path = out / "BS_results.tsv"
    cpg_path = out / "TES_CpG_results.tsv"
    roi_path = out / "TES_ROI_results.tsv"
    rank_path = out / "enzyme_ranking.tsv"

    bs_fields, bs_rows = _read_tsv(bs_path)
    cpg_fields, cpg_rows = _read_tsv(cpg_path)
    roi_fields, roi_rows = _read_tsv(roi_path)
    rank_fields, rank_rows = _read_tsv(rank_path)
    required = {
        "BS_results.tsv": {"enzyme", "CpG_density_enrichment", "cut_density", "size_pass_rate", "BS"},
        "TES_CpG_results.tsv": {"enzyme", "CpG_target_coverage", "CpG_proximity", "CES", "CEES"},
        "TES_ROI_results.tsv": {"enzyme", "ROI_base_coverage", "ROI_CpG_coverage", "ROI_uniformity", "RES", "REES"},
        "enzyme_ranking.tsv": {"enzyme", "BS", "BES", "CES", "CEES", "RES", "REES", "FINAL_SCORE"},
    }
    for filename, fields in (("BS_results.tsv", bs_fields), ("TES_CpG_results.tsv", cpg_fields),
                             ("TES_ROI_results.tsv", roi_fields), ("enzyme_ranking.tsv", rank_fields)):
        missing = sorted(required[filename] - set(fields))
        if missing:
            raise ValueError(f"当前 V5 输出 {filename} 缺少权重重算所需列：{', '.join(missing)}。请核对 V5 源码/输出版本，未进行静默默认计算。")
    if cut_ref <= 0:
        raise ValueError("scores.cut_density_reference 必须大于 0")

    bs_map, cpg_map, roi_map = {}, {}, {}
    for row in bs_rows:
        w = weights["BS"]
        row["BS"] = str(100.0 * (
            w["cpg_density_enrichment"] * bounded_ratio(_f(row, "CpG_density_enrichment"), 1.0)
            + w["cut_density"] * bounded_ratio(_f(row, "cut_density"), cut_ref)
            + w["size_pass_rate"] * _f(row, "size_pass_rate")
        ))
        bs_map[row.get("enzyme", "")] = row
    for row in cpg_rows:
        w = weights["CES"]
        score = 100.0 * (w["target_cpg_coverage"] * _f(row, "CpG_target_coverage")
                         + w["target_cpg_proximity"] * _f(row, "CpG_proximity"))
        row["CES"] = str(score)
        row["TES_CpG"] = str(score)
        cpg_map[row.get("enzyme", "")] = row
    for row in roi_rows:
        w = weights["RES"]
        score = 100.0 * (w["roi_base_coverage"] * _f(row, "ROI_base_coverage")
                         + w["roi_cpg_coverage"] * _f(row, "ROI_CpG_coverage")
                         + w["roi_uniformity"] * _f(row, "ROI_uniformity"))
        row["RES"] = str(score)
        row["TES_ROI"] = str(score)
        roi_map[row.get("enzyme", "")] = row

    group_w = weights["group"]
    final_w = weights["final"]
    for row in rank_rows:
        enzyme = row.get("enzyme", "")
        if enzyme in bs_map:
            row["BS"] = bs_map[enzyme]["BS"]
        if enzyme in cpg_map:
            row["CES"] = cpg_map[enzyme]["CES"]
            row["TES_CpG"] = cpg_map[enzyme]["TES_CpG"]
        if enzyme in roi_map:
            row["RES"] = roi_map[enzyme]["RES"]
            row["TES_ROI"] = roi_map[enzyme]["TES_ROI"]
        global_group = group_w["base_score"] * _f(row, "BS") / 100.0 + group_w["efficiency_score"] * efficiency_scale(_f(row, "BES"))
        cpg_group = group_w["base_score"] * _f(row, "CES") / 100.0 + group_w["efficiency_score"] * efficiency_scale(_f(row, "CEES"))
        roi_group = group_w["base_score"] * _f(row, "RES") / 100.0 + group_w["efficiency_score"] * efficiency_scale(_f(row, "REES"))
        final_score = 100.0 * (final_w["global_cpg"] * global_group
                               + final_w["target_cpg"] * cpg_group
                               + final_w["roi"] * roi_group)
        row["FINAL_SCORE"] = str(final_score)

    rank_rows.sort(key=lambda r: _f(r, "FINAL_SCORE"), reverse=True)
    _write_tsv(bs_path, bs_fields, bs_rows)
    _write_tsv(cpg_path, cpg_fields, cpg_rows)
    _write_tsv(roi_path, roi_fields, roi_rows)
    _write_tsv(rank_path, rank_fields, rank_rows)
    return rank_rows
