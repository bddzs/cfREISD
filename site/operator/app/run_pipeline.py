#!/usr/bin/env python3
"""Unified one-click cfREISD V5 pipeline: all single enzymes + all enzyme pairs."""
from __future__ import annotations
import argparse
import csv
import hashlib
import itertools
import json
import os
import shutil
import sys
import tempfile
import time
import traceback
import zipfile
from datetime import datetime
from pathlib import Path

APP_DIR = Path(__file__).resolve().parent
BASE_DIR = APP_DIR.parent
ENGINE_DIR = BASE_DIR / "engine"
sys.path.insert(0, str(ENGINE_DIR))

try:
    import pysam
    import yaml
    from modules.cfdna_stream import stream_fragments
    from modules.enzyme_engine import run_single_enzyme_screening
    from modules.double_enzyme_engine import run_double_enzyme_screening
    from modules.input_check import check_inputs
    from modules.scoring_v5 import calculate_all_scores
except Exception as exc:  # pragma: no cover - evaluated on target server
    raise SystemExit(
        "无法导入原始 V5 引擎。请先运行 install.sh，确认 engine/modules 下存在原始模块。\n"
        f"详细错误：{exc}"
    )

from config_weights import apply_weights, load_weights
from plot_results import generate_report

SUMMARY_FIELDS = ["enzyme", "input_fragments", "digested_fragments", "generated_subfragments",
                  "generated_length", "cut_events", "valid_subfragments"]
VALID_FIELDS = ["sample_id", "enzyme", "chrom", "start", "end", "length"]
RANK_FIELDS = ["enzyme", "fragment_number", "mean_length", "BS", "BES", "CES", "CEES", "RES", "REES",
               "TES_CpG", "TES_ROI", "FU_BS", "FU_TES_CpG", "FU_TES_ROI", "FINAL_SCORE"]
from modules.contig_policy import CANONICAL_CONTIGS
from live32 import Meter


def status_write(path: Path, state: str, progress: int, message: str, **extra):
    payload = {"status": state, "progress": progress, "message": message,
               "updated_at": datetime.now().astimezone().isoformat()}
    payload.update(extra)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(".next")
    temp.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(temp,path)


def read_tsv(path: Path):
    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def add_stats(total: dict, current: dict):
    for enzyme, values in current.items():
        dest = total.setdefault(enzyme, {})
        for key, value in values.items():
            if isinstance(value, (int, float)):
                dest[key] = dest.get(key, 0) + value


def load_protocol(input_dir: Path):
    with (input_dir / "library_protocol.yaml").open("r", encoding="utf-8") as handle:
        protocol = yaml.safe_load(handle) or {}
    if not isinstance(protocol, dict):
        raise ValueError("library_protocol.yaml 顶层必须是 YAML 字典")
    # Validate all user-editable score weights before expensive digestion starts.
    weights = load_weights(protocol)
    return protocol, weights


def load_samples_and_enzymes(input_dir: Path):
    samples = read_tsv(input_dir / "samples.tsv")
    enzymes_all = read_tsv(input_dir / "enzyme_input.tsv")
    if not samples:
        raise ValueError("samples.tsv 没有样本记录")
    for col in ("sample_id", "fragment_file"):
        if col not in samples[0]:
            raise ValueError(f"samples.tsv 缺少必需列：{col}")
    for col in ("enzyme_name", "recognition_sequence"):
        if col not in (enzymes_all[0] if enzymes_all else {}):
            raise ValueError(f"enzyme_input.tsv 缺少必需列：{col}")
    enzymes = [r for r in enzymes_all if str(r.get("enabled", "TRUE")).strip().upper() in {"TRUE", "1", "YES", "Y"}]
    if not enzymes:
        raise ValueError("enzyme_input.tsv 中没有 enabled=TRUE 的候选酶")
    names = [r["enzyme_name"].strip() for r in enzymes]
    if any(not n or "+" in n for n in names):
        raise ValueError("enzyme_name 不能为空且不能包含 + 号（双酶组合名称使用 + 连接）")
    if len(set(names)) != len(names):
        raise ValueError("enzyme_input.tsv 中 enzyme_name 存在重复值")
    return samples, enzymes


def validate_fragment_paths(samples):
    roots_raw = os.environ.get("CFREISD_ALLOWED_FRAGMENT_ROOTS", "/data/projects")
    roots = [os.path.realpath(x) for x in roots_raw.split(os.pathsep) if x.strip()]
    resolved = []
    for row in samples:
        raw = str(row.get("fragment_file", "")).strip()
        if not raw:
            raise ValueError(f"样本 {row.get('sample_id','?')} 的 fragment_file 为空")
        if not os.path.isabs(raw):
            raise ValueError(f"样本 {row.get('sample_id','?')} 的 fragment_file 必须是服务器绝对路径：{raw}")
        path = os.path.realpath(raw)
        if not os.path.isfile(path):
            raise FileNotFoundError(f"样本 {row.get('sample_id','?')} 的片段文件不存在：{path}")
        if roots and not any(os.path.commonpath([path, root]) == root for root in roots):
            raise PermissionError(
                f"片段文件路径不在网站允许读取的目录内：{path}\n"
                f"当前允许目录：{roots_raw}\n可在 config.env 中调整 CFREISD_ALLOWED_FRAGMENT_ROOTS。"
            )
        resolved.append(path)
    for row, path in zip(samples, resolved):
        row["fragment_file"] = path


def write_summary(path: Path, stats: dict):
    rows = []
    for enzyme in sorted(stats):
        row = {"enzyme": enzyme}
        row.update({key: stats[enzyme].get(key, 0) for key in SUMMARY_FIELDS[1:]})
        rows.append(row)
    write_tsv(path, SUMMARY_FIELDS, rows)


def append_single(meter, sample, sample_index, enzymes, protocol, fasta, valid_writer, max_fragments, sampling_mode, seed, aggregate):
    fragments = meter.fragments(sample, sample_index, "single")
    sample_id = sample["sample_id"]
    def write_valid(record, current_sample=sample_id):
        valid_writer.writerow({
            "sample_id": current_sample,
            "enzyme": record["enzyme"],
            "chrom": record["chrom"],
            "start": record["start"],
            "end": record["end"],
            "length": record["length"],
        })
    stats, _records = run_single_enzyme_screening(
        fragments, enzymes, protocol, fasta,
        record_callback=write_valid, collect_records=False,
    )
    add_stats(aggregate, stats)
    return sum(int(x.get("valid_subfragments", 0)) for x in stats.values())


def append_double(meter, sample, sample_index, pairs, protocol, fasta, output_writer,
                  max_fragments, sampling_mode, seed, aggregate, temp_dir):
    fragments = meter.fragments(sample, sample_index, "double")
    tmp = Path(temp_dir) / f"double_sample_{sample_index:04d}.tsv"
    total_input, total_valid, stats = run_double_enzyme_screening(
        fragments, pairs, protocol, fasta, str(tmp),
        max_fragments=None, return_stats=True,
    )
    add_stats(aggregate, stats)
    with tmp.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            output_writer.writerow({
                "sample_id": sample["sample_id"],
                "enzyme": row["enzyme"],
                "chrom": row["chrom"],
                "start": row["start"],
                "end": row["end"],
                "length": row["length"],
            })
    tmp.unlink(missing_ok=True)
    return total_input, total_valid


def copy_if_exists(src: Path, dst: Path):
    if src.exists():
        dst.parent.mkdir(parents=True, exist_ok=True)
        try:os.link(src,dst)
        except OSError:shutil.copy2(src, dst)


def merge_metric_tables(root: Path, modes):
    for filename in ("BS_results.tsv", "TES_CpG_results.tsv", "TES_ROI_results.tsv"):
        combined = []
        fields = None
        for mode, folder in modes:
            path = folder / filename
            if not path.exists():
                continue
            rows = read_tsv(path)
            if rows and fields is None:
                fields = list(rows[0].keys())
            for row in rows:
                combined.append({"mode": mode, **row})
        if fields is None:
            fields = ["enzyme"]
        write_tsv(root / filename, ["mode"] + fields, combined)


def make_combined_ranking(root: Path, single_dir: Path, double_dir: Path):
    rows = []
    for mode, path in (("SINGLE", single_dir / "enzyme_ranking.tsv"),
                       ("DOUBLE", double_dir / "enzyme_ranking.tsv")):
        if path.exists():
            for row in read_tsv(path):
                rows.append({"mode": mode, **row})
    rows.sort(key=lambda r: float(r.get("FINAL_SCORE", 0) or 0), reverse=True)
    for i, row in enumerate(rows, 1):
        row["rank"] = i
    fields = ["rank", "mode"] + [f for f in RANK_FIELDS if any(f in r for r in rows)]
    write_tsv(root / "combined_ranking.tsv", fields, rows)
    return rows


def make_empty_double(double_dir: Path, reason: str = "无可运行的双酶组合。"):
    double_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(double_dir / "double_valid_fragments.tsv", VALID_FIELDS, [])
    write_tsv(double_dir / "double_screening_summary.tsv", SUMMARY_FIELDS, [])
    for filename, fields in {
        "BS_results.tsv": ["enzyme", "fragment_number", "mean_length", "CpG_density_enrichment", "cut_density", "size_pass_rate", "BS", "BES", "FU_BS"],
        "TES_CpG_results.tsv": ["enzyme", "fragment_number", "CpG_target_coverage", "CpG_proximity", "CES", "CEES", "TES_CpG", "FU_TES_CpG"],
        "TES_ROI_results.tsv": ["enzyme", "fragment_number", "ROI_base_coverage", "ROI_CpG_coverage", "ROI_uniformity", "RES", "REES", "TES_ROI", "FU_TES_ROI"],
        "enzyme_ranking.tsv": RANK_FIELDS,
    }.items():
        write_tsv(double_dir / filename, fields, [])
    (double_dir / "double_skipped_reason.txt").write_text(reason + "\n", encoding="utf-8")


def sha256_file(path: Path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def zip_results(root: Path):
    archive = root / "results_bundle.zip"
    with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for path in root.rglob("*"):
            rel = path.relative_to(root)
            if not path.is_file() or path == archive or ".tmp" in path.name:
                continue
            if rel.parts[0] == "tmp" or path.name in {"status.json", "job.json", "process.json"}:
                continue
            z.write(path, rel)
    return archive


def run(args):
    input_dir = Path(args.input_dir).resolve()
    results_dir = Path(args.results_dir).resolve()
    reference = Path(args.reference).resolve()
    results_dir.mkdir(parents=True, exist_ok=True)
    status_path = results_dir / "status.json"
    lock_path = results_dir / ".pipeline.lock"
    lock_handle = lock_path.open("w")
    try:
        try:
            import fcntl
            fcntl.flock(lock_handle.fileno(), fcntl.LOCK_EX)
        except ImportError:
            pass

        status_write(status_path, "running", 2, "正在检查四个输入文件")
        required = ["samples.tsv", "enzyme_input.tsv", "library_protocol.yaml", "targets.tsv"]
        missing = [x for x in required if not (input_dir / x).is_file()]
        if missing:
            raise FileNotFoundError("输入目录缺少文件：" + ", ".join(missing))
        if not reference.is_file():
            raise FileNotFoundError(f"参考基因组 FASTA 不存在：{reference}")
        if not Path(str(reference) + ".fai").is_file():
            raise FileNotFoundError(f"缺少 FASTA 索引：{reference}.fai。请先在服务器运行 pysam.faidx('{reference}')。")

        protocol, weights = load_protocol(input_dir)
        samples, enzymes = load_samples_and_enzymes(input_dir)
        validate_fragment_paths(samples)
        # Keep the original V5 input validator in the execution path.
        check_inputs(str(input_dir))

        pipeline_cfg = protocol.get("pipeline", {}) or {}
        max_fragments = pipeline_cfg.get("max_fragments", None)
        if max_fragments in ("", "null", "None"):
            max_fragments = None
        elif max_fragments is not None:
            max_fragments = int(max_fragments)
            if max_fragments <= 0:
                raise ValueError("pipeline.max_fragments 必须为正整数或 null")
        sampling_mode = str(pipeline_cfg.get("sampling_mode", "reservoir")).lower()
        if sampling_mode not in {"uniform", "reservoir", "head"}:
            raise ValueError("pipeline.sampling_mode must be uniform, reservoir or head")
        random_seed = int(pipeline_cfg.get("random_seed", 20260901))
        run_single = bool(pipeline_cfg.get("run_single", True))
        run_double = bool(pipeline_cfg.get("run_double", True))
        if not run_single and not run_double:
            raise ValueError("pipeline.run_single 和 pipeline.run_double 不能同时为 false")

        status_write(status_path, "running", 4, f"输入检查通过：{len(samples)} 个样本、{len(enzymes)} 种启用酶")
        single_dir = results_dir / "single"
        double_dir = results_dir / "double"
        single_dir.mkdir(parents=True, exist_ok=True)
        double_dir.mkdir(parents=True, exist_ok=True)
        tmp_dir = results_dir / "tmp"
        tmp_dir.mkdir(exist_ok=True)

        np = min(len(enzymes),int(pipeline_cfg.get('max_double_enzymes') or len(enzymes)))
        pair_count = min(np*(np-1)//2,int(pipeline_cfg.get('max_double_pairs') or np*np)) if run_double else 0
        meter = Meter(status_path,status_write,samples,max_fragments,sampling_mode,random_seed,
                      len(enzymes) if run_single else 0,pair_count)
        meter.prepare(samples)
        fasta = pysam.FastaFile(str(reference))
        try:
            missing_canonical = sorted(CANONICAL_CONTIGS - set(fasta.references))
            if missing_canonical:
                raise ValueError("hg38 参考缺少标准染色体 contig：" + ", ".join(missing_canonical))
            if run_single:

                aggregate = {}
                valid_path = single_dir / "valid_fragments.tsv"
                with valid_path.open("w", newline="", encoding="utf-8") as handle:
                    writer = csv.DictWriter(handle, fieldnames=VALID_FIELDS, delimiter="\t", lineterminator="\n")
                    writer.writeheader()
                    for i, sample in enumerate(samples):
                        print(f"[SINGLE {i+1}/{len(samples)}] {sample['sample_id']}", flush=True)
                        n = append_single(meter, sample, i, enzymes, protocol, fasta, writer,
                                          max_fragments, sampling_mode, random_seed, aggregate)
                        print(f"  valid single fragments: {n:,}", flush=True)

                write_summary(single_dir / "single_screening_summary.tsv", aggregate)

                meter.score("single", aggregate, str(valid_path), str(reference), str(input_dir / "targets.tsv"),
                                     str(single_dir / "single_screening_summary.tsv"), str(single_dir), protocol=protocol)
                apply_weights(single_dir, protocol)
            else:
                # Make a structurally complete empty single result set if user explicitly disables it.
                single_dir.mkdir(exist_ok=True)
                for fn, fields in {"valid_fragments.tsv": VALID_FIELDS, "single_screening_summary.tsv": SUMMARY_FIELDS,
                                   "BS_results.tsv": ["enzyme"], "TES_CpG_results.tsv": ["enzyme"],
                                   "TES_ROI_results.tsv": ["enzyme"], "enzyme_ranking.tsv": RANK_FIELDS}.items():
                    write_tsv(single_dir / fn, fields, [])

            if run_double:
                enzyme_pool = list(enzymes)
                max_double_enzymes = pipeline_cfg.get("max_double_enzymes", None)
                if max_double_enzymes not in (None, "", "null", "None"):
                    max_double_enzymes = int(max_double_enzymes)
                    if max_double_enzymes < 1:
                        raise ValueError("pipeline.max_double_enzymes 必须为正整数或 null")
                    enzyme_pool = enzyme_pool[:max_double_enzymes]
                pairs = list(itertools.combinations(enzyme_pool, 2))
                max_double_pairs = pipeline_cfg.get("max_double_pairs", None)
                if max_double_pairs not in (None, "", "null", "None"):
                    max_double_pairs = int(max_double_pairs)
                    if max_double_pairs < 0:
                        raise ValueError("pipeline.max_double_pairs 必须为非负整数或 null")
                    pairs = pairs[:max_double_pairs]
                if len(pairs) == 0:
                    make_empty_double(double_dir, "没有可运行的双酶组合：启用酶少于 2 种，或 pipeline 限制后组合数为 0。")
                    print("[DOUBLE] skipped: no enzyme pairs available", flush=True)
                else:

                    aggregate = {}
                    valid_path = double_dir / "double_valid_fragments.tsv"
                    with valid_path.open("w", newline="", encoding="utf-8") as handle:
                        writer = csv.DictWriter(handle, fieldnames=VALID_FIELDS, delimiter="\t", lineterminator="\n")
                        writer.writeheader()
                        for i, sample in enumerate(samples):
                            print(f"[DOUBLE {i+1}/{len(samples)}] {sample['sample_id']}", flush=True)
                            total_input, total_valid = append_double(meter, sample, i, pairs, protocol, fasta,
                                writer, max_fragments, sampling_mode, random_seed, aggregate, tmp_dir)
                            print(f"  input fragments: {total_input:,}; valid pair fragments: {total_valid:,}", flush=True)

                    write_summary(double_dir / "double_screening_summary.tsv", aggregate)

                    meter.score("double", aggregate, str(valid_path), str(reference), str(input_dir / "targets.tsv"),
                                         str(double_dir / "double_screening_summary.tsv"), str(double_dir), protocol=protocol)
                    apply_weights(double_dir, protocol)
            else:
                make_empty_double(double_dir, "library_protocol.yaml 中 pipeline.run_double=false，已按配置跳过双酶流程。")
        finally:
            fasta.close()

        meter.emit("tables",94,94,force=True)
        # Preserve the established top-level result names while also keeping mode-specific subfolders.
        for name in ("valid_fragments.tsv", "single_screening_summary.tsv", "BS_results.tsv", "TES_CpG_results.tsv", "TES_ROI_results.tsv", "enzyme_ranking.tsv", "reference_background.json"):
            copy_if_exists(single_dir / name, results_dir / name)
        if not (results_dir / "reference_background.json").exists():
            copy_if_exists(double_dir / "reference_background.json", results_dir / "reference_background.json")
        copy_if_exists(double_dir / "double_valid_fragments.tsv", results_dir / "double_valid_fragments.tsv")
        copy_if_exists(double_dir / "double_screening_summary.tsv", results_dir / "double_screening_summary.tsv")
        copy_if_exists(double_dir / "enzyme_ranking.tsv", results_dir / "double_enzyme_final.tsv")
        merge_metric_tables(results_dir, [("SINGLE", single_dir), ("DOUBLE", double_dir)])
        combined = make_combined_ranking(results_dir, single_dir, double_dir)

        actual_double_pair_count = 0
        if run_double:
            pool_for_meta = list(enzymes)
            if pipeline_cfg.get("max_double_enzymes") not in (None, "", "null", "None"):
                pool_for_meta = pool_for_meta[:int(pipeline_cfg["max_double_enzymes"])]
            actual_double_pair_count = len(list(itertools.combinations(pool_for_meta, 2)))
            if pipeline_cfg.get("max_double_pairs") not in (None, "", "null", "None"):
                actual_double_pair_count = min(actual_double_pair_count, int(pipeline_cfg["max_double_pairs"]))
        metadata = {
            "job_id": results_dir.name,
            "created_at": datetime.now().astimezone().isoformat(),
            "algorithm": "cfREISD V5 source copy",
            "engine_source": str(ENGINE_DIR),
            "reference": str(reference),
            "sample_count": len(samples),
            "enabled_enzyme_count": len(enzymes),
            "double_pair_count": actual_double_pair_count,
            "combined_candidate_count": len(combined),
            "sampling": {"per_sample":meter.report(), "max_fragments_per_sample": max_fragments, "sampling_mode": sampling_mode, "random_seed": random_seed},
            "weights": weights,
            "source_hashes": {
                name: sha256_file(ENGINE_DIR / "modules" / name)
                for name in ("scoring_v5.py", "enzyme_engine.py", "double_enzyme_engine.py", "digestion_simulator.py", "fragment_filter.py", "cfdna_stream.py")
                if (ENGINE_DIR / "modules" / name).is_file()
            },
            "notes": ["评分权重从本次 library_protocol.yaml 读取并在 V5 原始分项特征基础上重新计算。",
                      "双酶组合由 enabled=TRUE 的候选酶两两组合产生。",
                      "样本片段文件路径由 samples.tsv 提供，数据本身需已存在于服务器允许读取的目录。"],
        }
        (results_dir / "run_metadata.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8")
        meter.emit("report",95,95,force=True)
        shutil.rmtree(tmp_dir, ignore_errors=True)
        if not os.getenv("CFREISD_PACKAGE_ONCE"):
            generate_report(results_dir)
            zip_results(results_dir)
        completion_message = "单酶与双酶流程全部完成" if (run_single and run_double) else ("单酶流程完成" if run_single else "双酶流程完成")
        if os.getenv("CFREISD_PACKAGE_ONCE"):
            meter.emit("report",96,96,force=True)
        else:
            status_write(status_path, "completed", 100, completion_message, candidate_count=len(combined),
                     download="results_bundle.zip", report="report.html")
        print("="*68, flush=True)
        print("cfREISD ONE-CLICK COMPLETE", flush=True)
        print("Combined ranking:", results_dir / "combined_ranking.tsv", flush=True)
        print("Report:", results_dir / "report.html", flush=True)
        print("Bundle:", results_dir / "results_bundle.zip", flush=True)
        print("="*68, flush=True)
    finally:
        try:
            lock_handle.close()
        except Exception:
            pass


def main():
    parser = argparse.ArgumentParser(description="cfREISD unified single + double enzyme pipeline")
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--results-dir", required=True)
    parser.add_argument("--reference", default=os.environ.get("CFREISD_REFERENCE_FASTA"), required=not bool(os.environ.get("CFREISD_REFERENCE_FASTA")))
    args = parser.parse_args()
    results_dir = Path(args.results_dir).resolve()
    results_dir.mkdir(parents=True, exist_ok=True)
    status_path = results_dir / "status.json"
    try:
        run(args)
    except Exception as exc:
        traceback.print_exc()
        status_write(status_path, "failed", 0, str(exc), error=repr(exc))
        raise


if __name__ == "__main__":
    main()
