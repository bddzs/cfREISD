#!/usr/bin/env python3
"""Dependency-free SVG plots and a compact HTML report for cfREISD results."""
from __future__ import annotations
import csv
import html
import json
from pathlib import Path

METRICS = ["BS", "BES", "CES", "CEES", "RES", "REES", "FINAL_SCORE"]


def read_tsv(path):
    with Path(path).open("r", newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def num(row, key):
    try:
        return float(row.get(key, 0) or 0)
    except (TypeError, ValueError):
        return 0.0


def esc(x):
    return html.escape(str(x))


def svg_header(width, height, title):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
            '<rect width="100%" height="100%" fill="#ffffff"/>',
            f'<text x="28" y="34" font-size="22" font-family="Arial,sans-serif" font-weight="bold" fill="#1f2937">{esc(title)}</text>']


def plot_rank(rows, path):
    data = rows[:25]
    width, row_h, top = 1120, 34, 62
    height = top + max(1, len(data)) * row_h + 30
    s = svg_header(width, height, "cfREISD single / paired enzyme ranking")
    for i, r in enumerate(data):
        y = top + i * row_h
        label = f"{r.get('mode','')} | {r.get('enzyme','')}"
        score = max(0.0, min(100.0, num(r, "FINAL_SCORE")))
        s.append(f'<text x="28" y="{y+21}" font-size="14" font-family="Arial,sans-serif" fill="#374151">{esc(label[:48])}</text>')
        s.append(f'<rect x="420" y="{y+5}" width="560" height="20" rx="4" fill="#e5e7eb"/>')
        s.append(f'<rect x="420" y="{y+5}" width="{score*5.6:.2f}" height="20" rx="4" fill="#2878b5"/>')
        s.append(f'<text x="995" y="{y+21}" font-size="14" font-family="Arial,sans-serif" fill="#111827">{score:.2f}</text>')
    s.append('</svg>')
    Path(path).write_text('\n'.join(s), encoding='utf-8')


def color(v, lo, hi):
    t = 0.5 if hi <= lo else max(0.0, min(1.0, (v-lo)/(hi-lo)))
    # Blue -> near-white -> red diverging palette.
    if t < 0.5:
        q = t * 2
        a, b = (49, 105, 160), (245, 247, 250)
    else:
        q = (t - 0.5) * 2
        a, b = (245, 247, 250), (190, 70, 55)
    c = tuple(int(a[i] + (b[i]-a[i])*q) for i in range(3))
    return '#%02x%02x%02x' % c


def plot_heatmap(rows, path):
    data = rows[:25]
    width, left, top, cell_w, row_h = 1180, 330, 80, 112, 30
    height = top + max(1, len(data)) * row_h + 45
    ranges = {}
    for m in METRICS:
        vals = [num(r, m) for r in data]
        ranges[m] = (min(vals or [0]), max(vals or [0]))
    s = svg_header(width, height, "Score heatmap (column-relative colors)")
    for j, m in enumerate(METRICS):
        x = left + j*cell_w
        s.append(f'<text x="{x+cell_w/2}" y="{top-18}" text-anchor="middle" font-size="14" font-family="Arial,sans-serif" fill="#374151">{m}</text>')
    for i, r in enumerate(data):
        y = top + i*row_h
        label = f"{r.get('mode','')} | {r.get('enzyme','')}"
        s.append(f'<text x="20" y="{y+20}" font-size="13" font-family="Arial,sans-serif" fill="#374151">{esc(label[:45])}</text>')
        for j, m in enumerate(METRICS):
            v = num(r, m)
            x = left + j*cell_w
            fill = color(v, *ranges[m])
            s.append(f'<rect x="{x+3}" y="{y+2}" width="{cell_w-6}" height="{row_h-4}" rx="3" fill="{fill}" stroke="#ffffff"/>')
            s.append(f'<text x="{x+cell_w/2}" y="{y+20}" text-anchor="middle" font-size="11" font-family="Arial,sans-serif" fill="#111827">{v:.2f}</text>')
    s.append('</svg>')
    Path(path).write_text('\n'.join(s), encoding='utf-8')


def plot_components(rows, path):
    data = rows[:18]
    width, row_h, top = 1120, 34, 62
    height = top + max(1, len(data))*row_h + 35
    s = svg_header(width, height, "FINAL_SCORE contributions")
    colors = ["#2878b5", "#d18b28", "#4a956c"]
    for i, r in enumerate(data):
        y = top + i*row_h
        label = f"{r.get('mode','')} | {r.get('enzyme','')}"
        s.append(f'<text x="20" y="{y+21}" font-size="13" font-family="Arial,sans-serif" fill="#374151">{esc(label[:42])}</text>')
        vals = [num(r,"global_contribution"), num(r,"cpg_contribution"), num(r,"roi_contribution")]
        x = 380
        for val, col in zip(vals, colors):
            w = max(0, min(100, val))*5.5
            s.append(f'<rect x="{x}" y="{y+5}" width="{w:.2f}" height="20" fill="{col}"/>')
            x += w
        s.append(f'<text x="950" y="{y+21}" font-size="13" font-family="Arial,sans-serif" fill="#111827">{num(r,"FINAL_SCORE"):.2f}</text>')
    legend = [("Global/BS", colors[0]), ("Target CpG", colors[1]), ("ROI", colors[2])]
    x = 380
    for label, col in legend:
        s.append(f'<rect x="{x}" y="{height-22}" width="12" height="12" fill="{col}"/>')
        s.append(f'<text x="{x+18}" y="{height-11}" font-size="11" font-family="Arial,sans-serif" fill="#374151">{label}</text>')
        x += 130
    s.append('</svg>')
    Path(path).write_text('\n'.join(s), encoding='utf-8')


def generate_report(results_dir: str | Path):
    root = Path(results_dir)
    plots = root / "plots"
    plots.mkdir(parents=True, exist_ok=True)
    ranking_path = root / "combined_ranking.tsv"
    rows = read_tsv(ranking_path) if ranking_path.exists() else []
    # Contribution values use the actual V5 defaults unless metadata provides adjusted weights.
    meta_path = root / "run_metadata.json"
    meta = json.loads(meta_path.read_text(encoding="utf-8")) if meta_path.exists() else {}
    w = meta.get("weights", {}).get("final", {"global_cpg":0.30,"target_cpg":0.40,"roi":0.30})
    gw = meta.get("weights", {}).get("group", {"base_score":0.70,"efficiency_score":0.30})
    from config_weights import efficiency_scale
    for r in rows:
        gg = gw["base_score"]*num(r,"BS")/100 + gw["efficiency_score"]*efficiency_scale(num(r,"BES"))
        cg = gw["base_score"]*num(r,"CES")/100 + gw["efficiency_score"]*efficiency_scale(num(r,"CEES"))
        rg = gw["base_score"]*num(r,"RES")/100 + gw["efficiency_score"]*efficiency_scale(num(r,"REES"))
        r["global_contribution"] = str(100*w["global_cpg"]*gg)
        r["cpg_contribution"] = str(100*w["target_cpg"]*cg)
        r["roi_contribution"] = str(100*w["roi"]*rg)
    plot_rank(rows, plots/"FINAL_SCORE_ranking.svg")
    plot_heatmap(rows, plots/"score_heatmap.svg")
    plot_components(rows, plots/"score_contributions.svg")

    top_rows = rows[:20]
    table = []
    for i, r in enumerate(top_rows, 1):
        table.append("<tr>" + "".join(f"<td>{esc(v)}</td>" for v in [i, r.get("mode",""), r.get("enzyme",""), f'{num(r,"FINAL_SCORE"):.3f}', f'{num(r,"BS"):.3f}', f'{num(r,"CES"):.3f}', f'{num(r,"RES"):.3f}']) + "</tr>")
    html_doc = f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>cfREISD analysis report</title>
<style>body{{font-family:Arial,"Microsoft YaHei",sans-serif;margin:28px;color:#202124}}h1{{font-size:25px}}h2{{font-size:19px;margin-top:30px}}table{{border-collapse:collapse;width:100%;font-size:13px}}td,th{{border:1px solid #ddd;padding:8px;text-align:left}}th{{background:#f3f4f6}}img{{max-width:100%;height:auto;border:1px solid #eee;margin:8px 0 18px}}.note{{color:#555;font-size:13px}}</style></head><body>
<h1>cfREISD single and paired enzyme analysis</h1><p class="note">Job ID: {esc(meta.get('job_id',''))}; engine version: V5; weights from this run's library_protocol.yaml.</p>
<h2>Combined ranking (top 20)</h2><table><thead><tr><th>Rank</th><th>Mode</th><th>Enzyme / pair</th><th>FINAL_SCORE</th><th>BS</th><th>CES</th><th>RES</th></tr></thead><tbody>{''.join(table)}</tbody></table>
<h2>FINAL_SCORE ranking</h2><img src="plots/FINAL_SCORE_ranking.svg" alt="FINAL_SCORE_ranking">
<h2>Score heatmap</h2><img src="plots/score_heatmap.svg" alt="Score heatmap">
<h2>score_contributions</h2><img src="plots/score_contributions.svg" alt="score_contributions">
<h2>Output files</h2><ul><li>enzyme_ranking.tsv: single-enzyme ranking</li><li>double_enzyme_final.tsv: paired-enzyme ranking</li><li>combined_ranking.tsv: combined ranking</li><li>BS_results.tsv, TES_CpG_results.tsv, TES_ROI_results.tsv: merged component metrics</li><li>valid_fragments.tsv, double_valid_fragments.tsv: valid fragment coordinates</li></ul>
<p class="note">Single and paired modes use the same V5 definitions and selected weights. Pairs are formed only from enabled enzymes.</p></body></html>'''
    (root/"report.html").write_text(html_doc, encoding="utf-8")
