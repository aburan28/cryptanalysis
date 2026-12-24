#!/usr/bin/env python3
"""Tabulate frozen Rust outputs and render their source-linked SVG."""
from __future__ import annotations

import html
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ARMS = ("full_shift_f4", "tropical_shift_f4", "null_valuation_f4")


def integer(value, default=0):
    return value if isinstance(value, int) else default


def main() -> None:
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "results-all-r1.json"
    run_id = sys.argv[2] if len(sys.argv) > 2 else "r1"
    data = json.loads(source.read_text())
    rows = []
    for cell in data["cells"]:
        arms = cell["arms"]
        row = {
            "cell": cell["cell"],
            "direct_relations": len(arms["direct_grid"]["relations"]),
            "screen_exact": cell["exact"].get("tropical_cell_screen", False),
            "screen_relations": len(arms["tropical_cell_screen"]["relations"]),
            "direct_cells": integer(arms["tropical_cell_screen"]["stats"]["direct_cells"]),
            "direct_evaluations": integer(arms["tropical_cell_screen"]["stats"]["direct_evaluations"]),
            "screen_skips": integer(arms["tropical_cell_screen"]["stats"]["tropical_screen_skips"]),
            "replay_clean": not cell["independent_replay_errors"],
            "tropical_null_selections_equal": cell.get("tropical_null_selections_equal"),
        }
        for arm in ARMS:
            if arm not in arms:
                continue
            output = arms[arm]
            stats = output["stats"]
            row[f"{arm}_exact"] = cell["exact"].get(arm, False)
            row[f"{arm}_complete"] = output["complete"]
            row[f"{arm}_work"] = integer(output["complete_work"])
            row[f"{arm}_tropical_ops"] = integer(output["tropical_integer_ops"])
            row[f"{arm}_memory"] = integer(output["logical_retained_bytes"])
            row[f"{arm}_selected"] = integer(stats["retained_shift_nodes"])
            row[f"{arm}_pre_rows"] = integer(stats["pre_elimination_rows"])
            row[f"{arm}_pre_elements"] = integer(stats["max_pre_elimination_elements"])
            row[f"{arm}_matrix_elements"] = integer(stats["max_f4_matrix_elements"])
            row[f"{arm}_saturation_checks"] = integer(stats["saturation_checks"])
            row[f"{arm}_saturation_rejections"] = integer(stats["saturation_rejections"])
            row[f"{arm}_f4_candidates"] = integer(output["work"]["f4_candidates"])
            row[f"{arm}_f4_runs"] = integer(output["work"]["f4_runs"])
        row["nonconvex_cells"] = integer(
            arms.get("tropical_shift_f4", {}).get("stats", {}).get("nonconvex_cells")
        )
        row["matrix_gate_compared"] = cell["matrix_gate"]["compared"]
        row["matrix_gate_pass"] = cell["matrix_gate"]["pass"]
        rows.append(row)

    f4_rows = [row for row in rows if "full_shift_f4_work" in row]
    summary = {
        "schema": "semaev.tropical-shift.analysis/v1",
        "run_id": run_id,
        "source": source.name,
        "source_sha256": __import__("hashlib").sha256(source.read_bytes()).hexdigest(),
        "standing": "[pcc:unverified]",
        "cells": len(rows),
        "f4_cells": len(f4_rows),
        "screen_exact_cells": sum(row["screen_exact"] for row in rows),
        "screen_missing_relations": sum(
            row["direct_relations"] - row["screen_relations"] for row in rows
        ),
        "screen_skips": sum(row["screen_skips"] for row in rows),
        "direct_evaluations": sum(row["direct_evaluations"] for row in rows),
        "nonconvex_cells": sum(row["nonconvex_cells"] for row in rows),
        "tropical_null_selection_mismatch_cells": sum(
            row["tropical_null_selections_equal"] is False for row in f4_rows
        ),
        "matrix_gate_compared_cells": sum(row["matrix_gate_compared"] for row in rows),
        "matrix_gate_pass_cells": sum(row["matrix_gate_pass"] for row in rows),
        "controls": data["controls"],
        "rust_summary": data["summary"],
        "rows": rows,
    }
    for arm in ARMS:
        summary[f"{arm}_exact_cells"] = sum(row.get(f"{arm}_exact", False) for row in f4_rows)
        summary[f"{arm}_complete_cells"] = sum(row.get(f"{arm}_complete", False) for row in f4_rows)
        summary[f"{arm}_work_total"] = sum(row.get(f"{arm}_work", 0) for row in f4_rows)
        summary[f"{arm}_tropical_ops_total"] = sum(
            row.get(f"{arm}_tropical_ops", 0) for row in f4_rows
        )
        summary[f"{arm}_selected_total"] = sum(row.get(f"{arm}_selected", 0) for row in f4_rows)
        summary[f"{arm}_pre_elements_max"] = max(
            (row.get(f"{arm}_pre_elements", 0) for row in f4_rows), default=0
        )
        summary[f"{arm}_matrix_elements_max"] = max(
            (row.get(f"{arm}_matrix_elements", 0) for row in f4_rows), default=0
        )
        summary[f"{arm}_memory_range"] = [
            min((row.get(f"{arm}_memory", 0) for row in f4_rows), default=0),
            max((row.get(f"{arm}_memory", 0) for row in f4_rows), default=0),
        ]
        stat_fields = (
            "graph_nodes", "graph_edges", "retained_shift_nodes", "lifted_terms",
            "shifted_polynomial_terms", "pre_elimination_rows", "pre_elimination_cols",
            "pre_elimination_nonzeros", "saturation_checks", "saturation_rejections",
            "nonconvex_cells",
        )
        work_fields = (
            "field_adds", "field_muls", "field_inversions", "key_inserts", "key_lookups",
            "f4_runs", "f4_candidates", "f4_candidate_rejections", "f4_matrix_rows",
            "sign_trials", "group_adds", "point_lifts", "relation_verifications",
            "root_gcds", "root_field_scans",
        )
        summary[f"{arm}_accounting"] = {
            "r5_charged_work": sum(
                integer(cell["arms"][arm]["r5_charged_work"])
                for cell in data["cells"] if arm in cell["arms"]
            ),
            "relations": sum(
                len(cell["arms"][arm]["relations"])
                for cell in data["cells"] if arm in cell["arms"]
            ),
            **{
                field: sum(
                    integer(cell["arms"][arm]["stats"][field])
                    for cell in data["cells"] if arm in cell["arms"]
                )
                for field in stat_fields
            },
            **{
                field: sum(
                    integer(cell["arms"][arm]["work"][field])
                    for cell in data["cells"] if arm in cell["arms"]
                )
                for field in work_fields
            },
        }
    summary["direct_accounting"] = {
        "charged_work": sum(integer(cell["arms"]["direct_grid"]["charged_work"]) for cell in data["cells"]),
        "relations": sum(len(cell["arms"]["direct_grid"]["relations"]) for cell in data["cells"]),
        "grid_cells": sum(integer(cell["arms"]["direct_grid"]["work"]["grid_cells"]) for cell in data["cells"]),
        "relation_verifications": sum(integer(cell["arms"]["direct_grid"]["work"]["relation_verifications"]) for cell in data["cells"]),
    }
    summary["screen_accounting"] = {
        "complete_work": sum(integer(cell["arms"]["tropical_cell_screen"]["complete_work"]) for cell in data["cells"]),
        "tropical_integer_ops": sum(integer(cell["arms"]["tropical_cell_screen"]["tropical_integer_ops"]) for cell in data["cells"]),
        "relations": sum(len(cell["arms"]["tropical_cell_screen"]["relations"]) for cell in data["cells"]),
        "memory_range": [
            min(integer(cell["arms"]["tropical_cell_screen"]["logical_retained_bytes"]) for cell in data["cells"]),
            max(integer(cell["arms"]["tropical_cell_screen"]["logical_retained_bytes"]) for cell in data["cells"]),
        ],
    }
    analysis = ROOT / f"analysis-summary-{run_id}.json"
    analysis.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")

    headers = [
        "Cell", "Screen exact", "Missing relations", "Skips", "Nonconvex",
        "Full work", "Tropical work", "Null work", "Full pre-elements",
        "Tropical pre-elements", "Full matrix", "Tropical matrix", "Tropical memory",
    ]
    lines = ["# Frozen per-cell outcomes (`TROPICAL-SEMAEV-20261223`)", "",
             "All values are public-toy `[pcc:unverified]` operation-count diagnostics.", "",
             "| " + " | ".join(headers) + " |", "|" + "---|" * len(headers)]
    for row in rows:
        values = [
            row["cell"], str(row["screen_exact"]),
            str(row["direct_relations"] - row["screen_relations"]),
            str(row["screen_skips"]), str(row["nonconvex_cells"]),
            str(row.get("full_shift_f4_work", "—")),
            str(row.get("tropical_shift_f4_work", "—")),
            str(row.get("null_valuation_f4_work", "—")),
            str(row.get("full_shift_f4_pre_elements", "—")),
            str(row.get("tropical_shift_f4_pre_elements", "—")),
            str(row.get("full_shift_f4_matrix_elements", "—")),
            str(row.get("tropical_shift_f4_matrix_elements", "—")),
            str(row.get("tropical_shift_f4_memory", "—")),
        ]
        lines.append("| " + " | ".join(values) + " |")
    (ROOT / "TABLES.md").write_text("\n".join(lines) + "\n")

    width, height = 1200, 690
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<style>text{font-family:DejaVu Sans,Arial,sans-serif;fill:#172033}.title{font-size:25px;font-weight:bold}.subtitle{font-size:14px;fill:#475569}.label{font-size:12px}.value{font-size:13px;font-weight:bold}</style>',
        '<text x="40" y="42" class="title">Target-dependent tropical Semaev shifts</text>',
        f'<text x="40" y="67" class="subtitle">Source: {html.escape(source.name)} · frozen {html.escape(run_id)} · [pcc:unverified]</text>',
        '<text x="40" y="105" class="value">Selected shift nodes by left-pair total (42 pairs across 7 F4 cells)</text>',
    ]
    max_selected = max((summary[f"{arm}_selected_total"] for arm in ARMS), default=1)
    x0, y0, bar_h, gap = 330, 135, 28, 42
    for index, arm in enumerate(ARMS):
        value = summary[f"{arm}_selected_total"]
        bar_width = 500 * value / max_selected if max_selected else 0
        y = y0 + index * gap
        color = {"full_shift_f4": "#475569", "tropical_shift_f4": "#0e7490", "null_valuation_f4": "#a855f7"}[arm]
        parts.extend([
            f'<text x="40" y="{y + 19}" class="label">{html.escape(arm)}</text>',
            f'<rect x="{x0}" y="{y}" width="{bar_width:.2f}" height="{bar_h}" rx="4" fill="{color}"/>',
            f'<text x="{x0 + bar_width + 12:.2f}" y="{y + 19}" class="value">{value}</text>',
        ])
    parts.extend([
        '<text x="40" y="290" class="value">Complete charged work (log-scaled bar lengths)</text>',
    ])
    import math
    work_values = [summary[f"{arm}_work_total"] for arm in ARMS]
    max_log = max((math.log10(max(value, 1)) for value in work_values), default=1)
    for index, arm in enumerate(ARMS):
        value = summary[f"{arm}_work_total"]
        bar_width = 500 * math.log10(max(value, 1)) / max_log if max_log else 0
        y = 320 + index * gap
        color = {"full_shift_f4": "#475569", "tropical_shift_f4": "#0e7490", "null_valuation_f4": "#a855f7"}[arm]
        parts.extend([
            f'<text x="40" y="{y + 19}" class="label">{html.escape(arm)}</text>',
            f'<rect x="{x0}" y="{y}" width="{bar_width:.2f}" height="{bar_h}" rx="4" fill="{color}"/>',
            f'<text x="{x0 + bar_width + 12:.2f}" y="{y + 19}" class="value">{value:,}</text>',
        ])
    exact_cells = summary["tropical_shift_f4_exact_cells"]
    compared = summary["matrix_gate_compared_cells"]
    screen_missing = summary["screen_missing_relations"]
    parts.extend([
        '<rect x="40" y="480" width="1120" height="150" rx="8" fill="#e2e8f0"/>',
        f'<text x="65" y="515" class="value">Exact tropical F4 cells: {exact_cells}/{len(f4_rows)}</text>',
        f'<text x="65" y="545" class="value">Nonconvex left-pair selections: {summary["nonconvex_cells"]}</text>',
        f'<text x="65" y="575" class="value">Realized-matrix comparisons: {compared}; screen missing relations: {screen_missing}</text>',
        f'<text x="65" y="605" class="value">Escalate: {data["summary"]["escalate"]}; target selection changed: {data["controls"].get("target_selection_changed")}</text>',
        '<text x="40" y="665" class="subtitle">Operation counts only · public synthetic toys · no wall/RSS or general speedup claim</text>',
        '</svg>',
    ])
    (ROOT / "REPORT.svg").write_text("\n".join(parts) + "\n")
    print(json.dumps({key: value for key, value in summary.items() if key not in {"rows", "controls"}}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
