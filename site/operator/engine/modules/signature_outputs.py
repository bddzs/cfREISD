#!/usr/bin/env python3
"""Create audit and unique-ranking tables for equivalent restriction enzymes."""

from __future__ import annotations

import argparse
import csv
import math
import os
from collections import defaultdict

from modules.digestion_simulator import parse_recognition_sequence


def _enabled(value: str) -> bool:
    return str(value or "").strip().upper() == "TRUE"


def _signature(motif: str):
    recognition, _regex, cuts = parse_recognition_sequence(motif)
    if cuts is None:
        cuts = (len(recognition),)
    return recognition, tuple(sorted(int(x) for x in cuts))


def _cuts_text(cuts):
    return ",".join(str(x) for x in cuts)


def _read_enzyme_signatures(path):
    by_name = {}
    groups = defaultdict(list)
    input_order = []
    with open(path, newline="") as handle:
        for row_number, row in enumerate(csv.DictReader(handle, delimiter="\t"), 2):
            if not _enabled(row.get("enabled", "TRUE")):
                continue
            name = str(row.get("enzyme_name", "")).strip()
            motif = str(row.get("recognition_sequence", "")).strip()
            if not name:
                raise ValueError(f"enzyme_input.tsv 第 {row_number} 行缺少 enzyme_name")
            if name in by_name:
                raise ValueError(f"enzyme_input.tsv 中 enzyme_name 重复: {name}")
            try:
                sig = _signature(motif)
            except Exception as exc:
                raise ValueError(
                    f"无法解析 {name} 的 recognition_sequence={motif!r}: {exc}"
                ) from exc
            by_name[name] = {
                "enzyme": name,
                "motif": motif,
                "recognition": sig[0],
                "cut_positions": sig[1],
            }
            groups[sig].append(name)
            input_order.append(name)

    ordered_signatures = sorted(groups, key=lambda x: (x[0], x[1]))
    metadata = {}
    aliases = []
    for index, sig in enumerate(ordered_signatures, 1):
        names = sorted(groups[sig])
        signature_id = f"SIG_{index:03d}"
        representative = names[0]
        alias_text = ",".join(names)
        for name in names:
            metadata[name] = {
                "signature_id": signature_id,
                "recognition": sig[0],
                "cut_positions": _cuts_text(sig[1]),
                "representative_enzyme": representative,
                "equivalent_enzymes": alias_text,
                "signature_count": len(names),
                "signature_status": "DUPLICATE_SIGNATURE" if len(names) > 1 else "UNIQUE_SIGNATURE",
            }
        aliases.append({
            "signature_id": signature_id,
            "recognition": sig[0],
            "cut_positions": _cuts_text(sig[1]),
            "representative_enzyme": representative,
            "equivalent_enzymes": alias_text,
            "enzyme_count": len(names),
            "signature_status": "DUPLICATE_SIGNATURE" if len(names) > 1 else "UNIQUE_SIGNATURE",
        })
    return by_name, groups, metadata, aliases, input_order


def _numeric_equal(a, b):
    try:
        x = float(a)
        y = float(b)
    except (TypeError, ValueError):
        return str(a) == str(b)
    if not (math.isfinite(x) and math.isfinite(y)):
        return str(a) == str(b)
    return math.isclose(x, y, rel_tol=1e-10, abs_tol=1e-10)


def _rows_consistent(rows):
    if len(rows) < 2:
        return True
    fields = [field for field in rows[0] if field != "enzyme"]
    first = rows[0]
    return all(
        _numeric_equal(first.get(field, ""), row.get(field, ""))
        for row in rows[1:]
        for field in fields
    )


def _safe_score(row):
    try:
        value = float(row.get("FINAL_SCORE", "nan"))
        return value if math.isfinite(value) else float("-inf")
    except (TypeError, ValueError):
        return float("-inf")


def _write(path, fields, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def write_signature_outputs(enzyme_file, ranking_file, output_dir):
    by_name, groups, metadata, aliases, _input_order = _read_enzyme_signatures(enzyme_file)
    with open(ranking_file, newline="") as handle:
        ranking_rows = list(csv.DictReader(handle, delimiter="\t"))
    ranking_fields = list(ranking_rows[0]) if ranking_rows else ["enzyme"]
    seen_result_names = set()
    result_groups = defaultdict(list)
    for row in ranking_rows:
        name = str(row.get("enzyme", "")).strip()
        if name in seen_result_names:
            raise ValueError(f"结果文件中 enzyme 重复: {name}")
        seen_result_names.add(name)
        if name not in by_name:
            raise ValueError(f"结果文件中的酶不在启用酶表: {name}")
        result_groups[(by_name[name]["recognition"], by_name[name]["cut_positions"])].append(row)

    annotation_fields = ranking_fields + [
        "signature_id", "recognition", "cut_positions", "representative_enzyme",
        "equivalent_enzymes", "signature_count", "signature_status",
    ]
    annotated = []
    for row in ranking_rows:
        item = dict(row)
        item.update(metadata[row["enzyme"]])
        annotated.append(item)
    _write(os.path.join(output_dir, "enzyme_ranking_annotated.tsv"), annotation_fields, annotated)

    audit_fields = [
        "signature_id", "recognition", "cut_positions", "representative_enzyme",
        "equivalent_enzymes", "enzyme_count", "result_row_count",
        "score_consistent", "audit_status",
    ]
    audit = []
    unique_rows = []
    for alias in aliases:
        sig = (alias["recognition"], tuple(int(x) for x in alias["cut_positions"].split(",") if x != ""))
        rows = result_groups.get(sig, [])
        consistent = _rows_consistent(rows)
        status = "OK" if consistent and len(rows) == alias["enzyme_count"] else "REVIEW"
        audit.append({
            **alias,
            "result_row_count": len(rows),
            "score_consistent": "TRUE" if consistent else "FALSE",
            "audit_status": status,
        })
        if rows:
            selected = sorted(rows, key=lambda r: (-_safe_score(r), r["enzyme"]))[0]
            item = dict(selected)
            item.update(alias)
            item["collapsed_from_enzyme_count"] = alias["enzyme_count"]
            item["collapse_status"] = status
            unique_rows.append(item)

    unique_fields = [
        "signature_id", "recognition", "cut_positions", "representative_enzyme",
        "equivalent_enzymes", "enzyme_count", "collapsed_from_enzyme_count",
        "collapse_status",
    ] + ranking_fields
    _write(os.path.join(output_dir, "enzyme_signature_ranking.tsv"), unique_fields, unique_rows)
    alias_fields = [
        "signature_id", "recognition", "cut_positions", "representative_enzyme",
        "equivalent_enzymes", "enzyme_count", "signature_status",
    ]
    _write(os.path.join(output_dir, "enzyme_signature_aliases.tsv"), alias_fields, aliases)
    _write(os.path.join(output_dir, "enzyme_signature_audit.tsv"), audit_fields, audit)

    summary_path = os.path.join(output_dir, "enzyme_signature_summary.txt")
    duplicate_groups = sum(1 for names in groups.values() if len(names) > 1)
    duplicate_excess = sum(max(len(names) - 1, 0) for names in groups.values())
    with open(summary_path, "w") as handle:
        handle.write(f"enabled_enzymes\t{len(by_name)}\n")
        handle.write(f"unique_signatures\t{len(groups)}\n")
        handle.write(f"duplicate_signature_groups\t{duplicate_groups}\n")
        handle.write(f"duplicate_excess_rows\t{duplicate_excess}\n")
        handle.write(f"ranking_rows\t{len(ranking_rows)}\n")
        handle.write(f"unique_ranking_rows\t{len(unique_rows)}\n")
        handle.write("\nDuplicate groups:\n")
        for alias in aliases:
            if alias["enzyme_count"] > 1:
                handle.write(
                    f"{alias['signature_id']}\t{alias['recognition']}\t"
                    f"{alias['cut_positions']}\t{alias['equivalent_enzymes']}\n"
                )
    return {
        "enabled_enzymes": len(by_name),
        "unique_signatures": len(groups),
        "duplicate_signature_groups": duplicate_groups,
        "duplicate_excess_rows": duplicate_excess,
        "ranking_rows": len(ranking_rows),
        "unique_ranking_rows": len(unique_rows),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--enzyme_file", required=True)
    parser.add_argument("--ranking_file", required=True)
    parser.add_argument("--output_dir", required=True)
    args = parser.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)
    result = write_signature_outputs(args.enzyme_file, args.ranking_file, args.output_dir)
    for key, value in result.items():
        print(f"{key}: {value}")


if __name__ == "__main__":
    main()
