use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::fs;

fn panel_of(cell: &str) -> &'static str {
    if cell.starts_with("dev-") {
        "development"
    } else if cell.starts_with("heldout-r1-") {
        "held_out_r1"
    } else {
        "held_out_r2"
    }
}

fn work(cell: &Value, arm: &str) -> u64 {
    cell["arms"][arm]["charged_work"].as_u64().unwrap_or(0)
}

fn ratio(numerator: u64, denominator: u64) -> Value {
    if denominator == 0 {
        Value::Null
    } else {
        json!(numerator as f64 / denominator as f64)
    }
}

fn main() {
    let mut args = std::env::args().skip(1);
    let input = args
        .next()
        .expect("usage: semaev_cp_evaluator_analysis RESULTS SUMMARY SVG");
    let summary_path = args.next().expect("missing summary path");
    let svg_path = args.next().expect("missing SVG path");
    let tables_path = args.next().expect("missing TABLES.md path");
    assert!(args.next().is_none());
    let bytes = fs::read(&input).unwrap();
    let source_sha256 = format!("{:x}", Sha256::digest(&bytes));
    let raw: Value = serde_json::from_slice(&bytes).unwrap();
    let cells = raw["cells"].as_array().unwrap();
    let mut rows = Vec::new();
    let mut panels: BTreeMap<&str, BTreeMap<&str, u64>> = BTreeMap::new();
    let arms = ["direct_grid", "cp_split", "secant_join", "expanded_f4"];
    for cell in cells {
        let name = cell["cell"].as_str().unwrap();
        let direct = work(cell, "direct_grid");
        let cp = work(cell, "cp_split");
        let secant = work(cell, "secant_join");
        let f4 = work(cell, "expanded_f4");
        let fast_exact = cell["arms"]["direct_grid"]["relations"]
            == cell["arms"]["cp_split"]["relations"]
            && cell["arms"]["direct_grid"]["relations"] == cell["arms"]["secant_join"]["relations"]
            && cell["independent_replay_errors"]
                .as_array()
                .is_some_and(Vec::is_empty);
        let f4_complete = cell["arms"]["expanded_f4"]["complete"]
            .as_bool()
            .unwrap_or(false);
        let f4_exact = f4_complete
            && cell["arms"]["direct_grid"]["relations"] == cell["arms"]["expanded_f4"]["relations"];
        let cp_grid = cell["arms"]["cp_split"]["work"]["grid_cells"]
            .as_u64()
            .unwrap_or(0);
        let direct_grid = cell["arms"]["direct_grid"]["work"]["grid_cells"]
            .as_u64()
            .unwrap_or(0);
        let row = json!({
            "cell": name,
            "panel": panel_of(name),
            "charged_work": {
                "direct_grid": direct,
                "cp_split": cp,
                "secant_join": secant,
                "expanded_f4": f4,
            },
            "ratios": {
                "cp_over_direct": ratio(cp, direct),
                "cp_over_secant": ratio(cp, secant),
                "cp_over_f4": ratio(cp, f4),
                "direct_over_secant": ratio(direct, secant),
            },
            "logical_retained_bytes": {
                "direct_grid": cell["arms"]["direct_grid"]["logical_retained_bytes"],
                "cp_split": cell["arms"]["cp_split"]["logical_retained_bytes"],
                "secant_join": cell["arms"]["secant_join"]["logical_retained_bytes"],
                "expanded_f4": cell["arms"]["expanded_f4"]["logical_retained_bytes"],
            },
            "fast_exact": fast_exact,
            "f4_complete": f4_complete,
            "f4_exact": f4_exact,
            "f4_errors": cell["arms"]["expanded_f4"]["errors"],
            "cp_grid_cells": cp_grid,
            "direct_grid_cells": direct_grid,
            "enumeration_reduced": cp_grid < direct_grid,
        });
        let panel = panels.entry(panel_of(name)).or_default();
        for arm in arms {
            *panel.entry(arm).or_insert(0) += work(cell, arm);
        }
        rows.push(row);
    }
    let fast_exact = rows.iter().all(|row| row["fast_exact"] == true);
    let enumeration_reduced = rows.iter().any(|row| row["enumeration_reduced"] == true);
    let every_ratio_below = rows.iter().all(|row| {
        row["ratios"]["cp_over_direct"]
            .as_f64()
            .is_some_and(|value| value < 0.90)
    });
    let all_arm_exact = fast_exact && rows.iter().all(|row| row["f4_exact"] == true);
    let escalate = all_arm_exact && every_ratio_below && enumeration_reduced;
    let summary = json!({
        "schema": "semaev.cp-evaluator.analysis/v1",
        "study_id": raw["study_id"],
        "standing": "[pcc:unverified]",
        "source_results": input,
        "source_results_sha256": source_sha256,
        "rows": rows,
        "panel_charged_work_totals": panels,
        "summary": {
            "fast_exact": fast_exact,
            "all_arm_exact": all_arm_exact,
            "f4_complete_cells": rows.iter().filter(|row| row["f4_complete"] == true).count(),
            "f4_exact_cells": rows.iter().filter(|row| row["f4_exact"] == true).count(),
            "every_cp_direct_ratio_below_0_90": every_ratio_below,
            "enumeration_reduced_on_any_cell": enumeration_reduced,
            "escalate": escalate,
            "kill": !escalate,
        }
    });
    fs::write(
        &summary_path,
        serde_json::to_string_pretty(&summary).unwrap() + "\n",
    )
    .unwrap();

    let mut tables = String::from(
        "# Per-cell charged work and exactness\n\nAll values are cold charged work units from the frozen protocol. Ratios are candidate/baseline. [pcc:unverified]\n\n| Cell | Direct | CP | Secant | F4 | CP/direct | CP/secant | CP/F4 | CP/direct grid | Fast exact | F4 exact |\n|---|---:|---:|---:|---:|---:|---:|---:|---:|:---:|:---:|\n",
    );
    for row in &rows {
        let cell = row["cell"].as_str().unwrap();
        let work = &row["charged_work"];
        let ratios = &row["ratios"];
        let fmt = |value: &Value| {
            value
                .as_f64()
                .map_or("n/a".to_string(), |v| format!("{v:.6}"))
        };
        tables.push_str(&format!(
            "| {cell} | {} | {} | {} | {} | {} | {} | {} | {}/{} | {} | {} |\n",
            work["direct_grid"].as_u64().unwrap(),
            work["cp_split"].as_u64().unwrap(),
            work["secant_join"].as_u64().unwrap(),
            work["expanded_f4"].as_u64().unwrap(),
            fmt(&ratios["cp_over_direct"]),
            fmt(&ratios["cp_over_secant"]),
            fmt(&ratios["cp_over_f4"]),
            row["cp_grid_cells"].as_u64().unwrap(),
            row["direct_grid_cells"].as_u64().unwrap(),
            row["fast_exact"].as_bool().unwrap(),
            row["f4_exact"].as_bool().unwrap(),
        ));
    }
    tables.push_str("\n# Logical retained memory\n\nThe frozen logical payload model is not process RSS. [pcc:unverified]\n\n| Cell | Direct bytes | CP bytes | Secant bytes | F4 bytes |\n|---|---:|---:|---:|---:|\n");
    for row in &rows {
        let memory = &row["logical_retained_bytes"];
        tables.push_str(&format!(
            "| {} | {} | {} | {} | {} |\n",
            row["cell"].as_str().unwrap(),
            memory["direct_grid"].as_u64().unwrap(),
            memory["cp_split"].as_u64().unwrap(),
            memory["secant_join"].as_u64().unwrap(),
            memory["expanded_f4"].as_u64().unwrap(),
        ));
    }
    tables.push_str("\n# Panel charged-work totals\n\n| Panel | Direct | CP | Secant | F4 |\n|---|---:|---:|---:|---:|\n");
    for (panel, totals) in &panels {
        tables.push_str(&format!(
            "| {panel} | {} | {} | {} | {} |\n",
            totals["direct_grid"], totals["cp_split"], totals["secant_join"], totals["expanded_f4"]
        ));
    }
    fs::write(&tables_path, tables).unwrap();

    let width = 1200;
    let row_height = 30;
    let height = 100 + rows.len() * row_height + 50;
    let mut svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width}\" height=\"{height}\" viewBox=\"0 0 {width} {height}\"><rect width=\"100%\" height=\"100%\" fill=\"white\"/><style>text{{font-family:monospace;fill:#172033}}.title{{font-size:20px;font-weight:bold}}.label{{font-size:11px}}.value{{font-size:11px;text-anchor:end}}</style><text x=\"20\" y=\"30\" class=\"title\">Charged work ratio: CP split / direct grid [pcc:unverified]</text><text x=\"20\" y=\"52\" class=\"label\">0.90 escalation threshold shown; every cell visits the same full grid, so the enumeration gate fails.</text><line x1=\"735\" y1=\"70\" x2=\"735\" y2=\"{}\" stroke=\"#b91c1c\" stroke-dasharray=\"5,4\"/><text x=\"735\" y=\"66\" class=\"label\" text-anchor=\"middle\">0.90</text>",
        height - 35
    );
    for (index, row) in rows.iter().enumerate() {
        let y = 85 + index * row_height;
        let value = row["ratios"]["cp_over_direct"].as_f64().unwrap_or(0.0);
        let bar = (value.min(2.0) * 350.0) as usize;
        let color = if value < 0.90 { "#15803d" } else { "#b91c1c" };
        let label = row["cell"].as_str().unwrap();
        svg.push_str(&format!(
            "<text x=\"20\" y=\"{}\" class=\"label\">{}</text><rect x=\"420\" y=\"{}\" width=\"{}\" height=\"16\" fill=\"{}\"/><text x=\"1140\" y=\"{}\" class=\"value\">{:.6}</text>",
            y + 13,
            label,
            y,
            bar,
            color,
            y + 13,
            value
        ));
    }
    svg.push_str("</svg>\n");
    fs::write(&svg_path, svg).unwrap();
}
