use serde_json::{json, Map, Value};
use sha2::{Digest, Sha256};
use std::fmt::Write as _;
use std::io::Write as _;

pub const ARMS: [&str; 4] = [
    "unshifted_f4",
    "full_shift_f4",
    "tropical_shift_f4",
    "null_valuation_f4",
];

fn integer(value: &Value) -> u64 {
    value.as_u64().unwrap_or(0)
}

fn truth(value: &Value) -> bool {
    value.as_bool().unwrap_or(false)
}

fn selected_count(output: &Value) -> usize {
    output["selections"]
        .as_array()
        .map(|selections| {
            selections
                .iter()
                .map(|selection| selection["selected"].as_array().map_or(0, Vec::len))
                .sum()
        })
        .unwrap_or(0)
}

fn sha256(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn insert(map: &mut Map<String, Value>, key: &str, value: impl Into<Value>) {
    map.insert(key.to_string(), value.into());
}

fn sum_row(rows: &[Value], key: &str) -> u64 {
    rows.iter().map(|row| integer(&row[key])).sum()
}

pub fn analyze_bytes(bytes: &[u8], source: &str, run_id: &str) -> Result<Value, String> {
    let data: Value = serde_json::from_slice(bytes).map_err(|error| error.to_string())?;
    let cells = data["cells"].as_array().ok_or("cells must be an array")?;
    let mut rows = Vec::new();
    for cell in cells {
        let arms = &cell["arms"];
        let direct = &arms["direct_grid"];
        let screen = &arms["tropical_cell_screen"];
        let mut row = Map::new();
        insert(&mut row, "cell", cell["cell"].clone());
        insert(
            &mut row,
            "direct_relations",
            direct["relations"].as_array().map_or(0, Vec::len),
        );
        insert(
            &mut row,
            "screen_exact",
            cell["exact"]["tropical_cell_screen"].clone(),
        );
        insert(
            &mut row,
            "screen_relations",
            screen["relations"].as_array().map_or(0, Vec::len),
        );
        insert(
            &mut row,
            "direct_cells",
            integer(&screen["stats"]["direct_cells"]),
        );
        insert(
            &mut row,
            "direct_evaluations",
            integer(&screen["stats"]["direct_evaluations"]),
        );
        insert(
            &mut row,
            "screen_skips",
            integer(&screen["stats"]["tropical_screen_skips"]),
        );
        insert(
            &mut row,
            "replay_clean",
            cell["independent_replay_errors"]
                .as_array()
                .is_some_and(Vec::is_empty),
        );
        insert(
            &mut row,
            "tropical_null_selections_equal",
            cell["tropical_null_selections_equal"].clone(),
        );
        for arm in ARMS {
            let output = &arms[arm];
            if output.is_null() {
                continue;
            }
            let stats = &output["stats"];
            for (suffix, value) in [
                ("exact", cell["exact"][arm].clone()),
                ("complete", output["complete"].clone()),
                ("work", integer(&output["complete_work"]).into()),
                (
                    "tropical_ops",
                    integer(&output["tropical_integer_ops"]).into(),
                ),
                ("memory", integer(&output["logical_retained_bytes"]).into()),
                ("selected", selected_count(output).into()),
                ("pre_rows", integer(&stats["pre_elimination_rows"]).into()),
                (
                    "pre_elements",
                    integer(&stats["max_pre_elimination_elements"]).into(),
                ),
                (
                    "matrix_elements",
                    integer(&stats["max_f4_matrix_elements"]).into(),
                ),
                (
                    "saturation_checks",
                    integer(&stats["saturation_checks"]).into(),
                ),
                (
                    "saturation_rejections",
                    integer(&stats["saturation_rejections"]).into(),
                ),
                (
                    "f4_candidates",
                    integer(&output["work"]["f4_candidates"]).into(),
                ),
                ("f4_runs", integer(&output["work"]["f4_runs"]).into()),
            ] {
                insert(&mut row, &format!("{arm}_{suffix}"), value);
            }
        }
        insert(
            &mut row,
            "nonconvex_cells",
            integer(&arms["tropical_shift_f4"]["stats"]["nonconvex_cells"]),
        );
        insert(
            &mut row,
            "matrix_gate_compared",
            cell["matrix_gate"]["compared"].clone(),
        );
        insert(
            &mut row,
            "matrix_gate_pass",
            cell["matrix_gate"]["pass"].clone(),
        );
        insert(
            &mut row,
            "matrix_gate_one_sided",
            cell["matrix_gate"]["one_sided"].clone(),
        );
        rows.push(Value::Object(row));
    }
    let f4_rows: Vec<Value> = rows
        .iter()
        .filter(|row| row["full_shift_f4_work"].as_u64().is_some())
        .cloned()
        .collect();
    let mut summary = Map::new();
    insert(&mut summary, "schema", "semaev.tropical-shift.analysis/v2");
    insert(&mut summary, "run_id", run_id);
    insert(&mut summary, "source", source);
    insert(&mut summary, "source_sha256", sha256(bytes));
    insert(&mut summary, "standing", "[pcc:unverified]");
    insert(&mut summary, "cells", rows.len());
    insert(&mut summary, "f4_cells", f4_rows.len());
    insert(
        &mut summary,
        "screen_exact_cells",
        rows.iter()
            .filter(|row| truth(&row["screen_exact"]))
            .count(),
    );
    insert(
        &mut summary,
        "screen_missing_relations",
        rows.iter()
            .map(|row| integer(&row["direct_relations"]) - integer(&row["screen_relations"]))
            .sum::<u64>(),
    );
    insert(&mut summary, "screen_skips", sum_row(&rows, "screen_skips"));
    insert(
        &mut summary,
        "direct_evaluations",
        sum_row(&rows, "direct_evaluations"),
    );
    insert(
        &mut summary,
        "nonconvex_cells",
        sum_row(&rows, "nonconvex_cells"),
    );
    insert(
        &mut summary,
        "tropical_null_selection_mismatch_cells",
        f4_rows
            .iter()
            .filter(|row| row["tropical_null_selections_equal"] == Value::Bool(false))
            .count(),
    );
    insert(
        &mut summary,
        "matrix_gate_compared_cells",
        rows.iter()
            .filter(|row| truth(&row["matrix_gate_compared"]))
            .count(),
    );
    insert(
        &mut summary,
        "matrix_gate_pass_cells",
        rows.iter()
            .filter(|row| truth(&row["matrix_gate_pass"]))
            .count(),
    );
    insert(
        &mut summary,
        "one_sided_matrix_cells",
        rows.iter()
            .filter(|row| truth(&row["matrix_gate_one_sided"]))
            .count(),
    );
    insert(&mut summary, "controls", data["controls"].clone());
    insert(&mut summary, "rust_summary", data["summary"].clone());
    insert(&mut summary, "rows", rows.clone());

    let stat_fields = [
        "graph_nodes",
        "graph_edges",
        "retained_shift_nodes",
        "lifted_terms",
        "shifted_polynomial_terms",
        "pre_elimination_rows",
        "pre_elimination_cols",
        "pre_elimination_nonzeros",
        "saturation_checks",
        "saturation_rejections",
        "nonconvex_cells",
    ];
    let work_fields = [
        "field_adds",
        "field_muls",
        "field_inversions",
        "key_inserts",
        "key_lookups",
        "f4_runs",
        "f4_candidates",
        "f4_candidate_rejections",
        "f4_matrix_rows",
        "sign_trials",
        "group_adds",
        "point_lifts",
        "relation_verifications",
        "root_gcds",
        "root_field_scans",
    ];
    for arm in ARMS {
        let arm_rows: Vec<Value> = f4_rows
            .iter()
            .filter(|row| row[format!("{arm}_work")].as_u64().is_some())
            .cloned()
            .collect();
        insert(
            &mut summary,
            &format!("{arm}_exact_cells"),
            arm_rows
                .iter()
                .filter(|row| truth(&row[format!("{arm}_exact")]))
                .count(),
        );
        insert(
            &mut summary,
            &format!("{arm}_complete_cells"),
            arm_rows
                .iter()
                .filter(|row| truth(&row[format!("{arm}_complete")]))
                .count(),
        );
        insert(
            &mut summary,
            &format!("{arm}_work_total"),
            sum_row(&arm_rows, &format!("{arm}_work")),
        );
        insert(
            &mut summary,
            &format!("{arm}_tropical_ops_total"),
            sum_row(&arm_rows, &format!("{arm}_tropical_ops")),
        );
        insert(
            &mut summary,
            &format!("{arm}_selected_total"),
            sum_row(&arm_rows, &format!("{arm}_selected")),
        );
        insert(
            &mut summary,
            &format!("{arm}_pre_elements_max"),
            arm_rows
                .iter()
                .map(|row| integer(&row[format!("{arm}_pre_elements")]))
                .max()
                .unwrap_or(0),
        );
        insert(
            &mut summary,
            &format!("{arm}_matrix_elements_max"),
            arm_rows
                .iter()
                .map(|row| integer(&row[format!("{arm}_matrix_elements")]))
                .max()
                .unwrap_or(0),
        );
        insert(
            &mut summary,
            &format!("{arm}_memory_range"),
            Value::Array(vec![
                json!(arm_rows
                    .iter()
                    .map(|row| integer(&row[format!("{arm}_memory")]))
                    .min()
                    .unwrap_or(0)),
                json!(arm_rows
                    .iter()
                    .map(|row| integer(&row[format!("{arm}_memory")]))
                    .max()
                    .unwrap_or(0)),
            ]),
        );
        let mut accounting = Map::new();
        insert(
            &mut accounting,
            "r5_charged_work",
            cells
                .iter()
                .filter(|cell| !cell["arms"][arm].is_null())
                .map(|cell| integer(&cell["arms"][arm]["r5_charged_work"]))
                .sum::<u64>(),
        );
        insert(
            &mut accounting,
            "relations",
            cells
                .iter()
                .filter(|cell| !cell["arms"][arm].is_null())
                .map(|cell| {
                    cell["arms"][arm]["relations"]
                        .as_array()
                        .map_or(0, Vec::len)
                })
                .sum::<usize>(),
        );
        for field in stat_fields {
            insert(
                &mut accounting,
                field,
                cells
                    .iter()
                    .filter(|cell| !cell["arms"][arm].is_null())
                    .map(|cell| integer(&cell["arms"][arm]["stats"][field]))
                    .sum::<u64>(),
            );
        }
        for field in work_fields {
            insert(
                &mut accounting,
                field,
                cells
                    .iter()
                    .filter(|cell| !cell["arms"][arm].is_null())
                    .map(|cell| integer(&cell["arms"][arm]["work"][field]))
                    .sum::<u64>(),
            );
        }
        insert(
            &mut summary,
            &format!("{arm}_accounting"),
            Value::Object(accounting),
        );
    }
    insert(
        &mut summary,
        "direct_accounting",
        json!({
            "charged_work": cells.iter().map(|cell| integer(&cell["arms"]["direct_grid"]["charged_work"])).sum::<u64>(),
            "relations": cells.iter().map(|cell| cell["arms"]["direct_grid"]["relations"].as_array().map_or(0, Vec::len)).sum::<usize>(),
            "grid_cells": cells.iter().map(|cell| integer(&cell["arms"]["direct_grid"]["work"]["grid_cells"])).sum::<u64>(),
            "relation_verifications": cells.iter().map(|cell| integer(&cell["arms"]["direct_grid"]["work"]["relation_verifications"])).sum::<u64>(),
        }),
    );
    insert(
        &mut summary,
        "screen_accounting",
        json!({
            "complete_work": cells.iter().map(|cell| integer(&cell["arms"]["tropical_cell_screen"]["complete_work"])).sum::<u64>(),
            "tropical_integer_ops": cells.iter().map(|cell| integer(&cell["arms"]["tropical_cell_screen"]["tropical_integer_ops"])).sum::<u64>(),
            "relations": cells.iter().map(|cell| cell["arms"]["tropical_cell_screen"]["relations"].as_array().map_or(0, Vec::len)).sum::<usize>(),
            "memory_range": [
                cells.iter().map(|cell| integer(&cell["arms"]["tropical_cell_screen"]["logical_retained_bytes"])).min().unwrap_or(0),
                cells.iter().map(|cell| integer(&cell["arms"]["tropical_cell_screen"]["logical_retained_bytes"])).max().unwrap_or(0),
            ],
        }),
    );
    Ok(Value::Object(summary))
}

pub fn compare_replay_bytes(
    first_bytes: &[u8],
    second_bytes: &[u8],
    first_name: &str,
    second_name: &str,
) -> Result<Value, String> {
    let first: Value = serde_json::from_slice(first_bytes).map_err(|error| error.to_string())?;
    let second: Value = serde_json::from_slice(second_bytes).map_err(|error| error.to_string())?;
    let first_cells = first["cells"]
        .as_array()
        .ok_or("first cells must be an array")?;
    let second_cells = second["cells"]
        .as_array()
        .ok_or("second cells must be an array")?;
    let mut mismatches = Vec::new();
    if first_cells.len() != second_cells.len() {
        mismatches.push(json!({"cell_count": [first_cells.len(), second_cells.len()]}));
    }
    for (left, right) in first_cells.iter().zip(second_cells) {
        if left["cell"] != right["cell"] {
            mismatches.push(json!({"cell_identity": [left["cell"], right["cell"]]}));
            continue;
        }
        for key in [
            "instance",
            "arms",
            "exact",
            "matrix_gate",
            "independent_replay_errors",
        ] {
            if left[key] != right[key] {
                mismatches.push(json!({"cell": left["cell"], "field": key}));
            }
        }
    }
    Ok(json!({
        "schema": "semaev.tropical-shift.replay/v2",
        "standing": "[pcc:unverified]",
        "first": {"path": first_name, "sha256": sha256(first_bytes)},
        "second": {"path": second_name, "sha256": sha256(second_bytes)},
        "cells_compared": second_cells.len(),
        "mathematical_outputs_and_non_timing_counters_equal": mismatches.is_empty(),
        "mismatches": mismatches,
        "control_repaired": truth(&second["controls"]["pass"]),
        "target_selection_changed": second["controls"]["target_selection_changed"],
        "tropical_null_selection_mismatch_cells": second["summary"]["tropical_null_selection_mismatch_cells"],
        "one_sided_matrix_cells": second["summary"]["one_sided_matrix_cells"],
        "escalate": second["summary"]["escalate"],
    }))
}

pub fn tables(analysis: &Value) -> String {
    let mut out = String::from(
        "# Frozen per-cell outcomes (`TROPICAL-SEMAEV-20261223`)\n\n\
         All values are public-toy `[pcc:unverified]` declared-counter diagnostics. “Input array” is input generators times their monomial-union cardinality, not an F4 matrix.\n\n\
         | Cell | Screen exact | Missing relations | Skips | Nonconvex | Unshifted work | Full work | Tropical work | Null work | Full input array | Tropical input array | Full matrix | Tropical matrix | Tropical memory |\n\
         |---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n",
    );
    for row in analysis["rows"].as_array().into_iter().flatten() {
        let optional = |key: &str| {
            row[key]
                .as_u64()
                .map_or("—".to_string(), |value| value.to_string())
        };
        let line = format!(
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |\n",
            row["cell"].as_str().unwrap_or("?"),
            row["screen_exact"].as_bool().unwrap_or(false),
            integer(&row["direct_relations"]) - integer(&row["screen_relations"]),
            integer(&row["screen_skips"]),
            integer(&row["nonconvex_cells"]),
            optional("unshifted_f4_work"),
            optional("full_shift_f4_work"),
            optional("tropical_shift_f4_work"),
            optional("null_valuation_f4_work"),
            optional("full_shift_f4_pre_elements"),
            optional("tropical_shift_f4_pre_elements"),
            optional("full_shift_f4_matrix_elements"),
            optional("tropical_shift_f4_matrix_elements"),
            optional("tropical_shift_f4_memory"),
        );
        out.push_str(&line);
    }
    out
}

fn xml_escape(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

pub fn svg(analysis: &Value) -> String {
    let mut out = String::from(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1200\" height=\"730\" viewBox=\"0 0 1200 730\">\n\
         <rect width=\"100%\" height=\"100%\" fill=\"#f8fafc\"/>\n\
         <style>text{font-family:DejaVu Sans,Arial,sans-serif;fill:#172033}.title{font-size:25px;font-weight:bold}.subtitle{font-size:14px;fill:#475569}.label{font-size:12px}.value{font-size:13px;font-weight:bold}</style>\n\
         <text x=\"40\" y=\"42\" class=\"title\">Nonconvex Semaev input shifts</text>\n",
    );
    writeln!(out, "<text x=\"40\" y=\"67\" class=\"subtitle\">Source: {} · frozen {} · [pcc:unverified]</text>", xml_escape(analysis["source"].as_str().unwrap_or("?")), xml_escape(analysis["run_id"].as_str().unwrap_or("?"))).unwrap();
    out.push_str("<text x=\"40\" y=\"105\" class=\"value\">Selected input shift nodes (42 left pairs)</text>\n");
    let colors = ["#0f766e", "#475569", "#0e7490", "#a855f7"];
    let max_selected = ARMS
        .iter()
        .map(|arm| integer(&analysis[format!("{arm}_selected_total")]))
        .max()
        .unwrap_or(1)
        .max(1);
    for (index, arm) in ARMS.iter().enumerate() {
        let value = integer(&analysis[format!("{arm}_selected_total")]);
        let width = 500.0 * value as f64 / max_selected as f64;
        let y = 135 + index * 42;
        writeln!(out, "<text x=\"40\" y=\"{}\" class=\"label\">{arm}</text><rect x=\"330\" y=\"{y}\" width=\"{width:.2}\" height=\"28\" rx=\"4\" fill=\"{}\"/><text x=\"{:.2}\" y=\"{}\" class=\"value\">{value}</text>", y + 19, colors[index], 342.0 + width, y + 19).unwrap();
    }
    out.push_str("<text x=\"40\" y=\"332\" class=\"value\">Declared charged work (log-scaled bars; excludes generic solver FxSet/FxMap/HashSet operations)</text>\n");
    let logs: Vec<f64> = ARMS
        .iter()
        .map(|arm| (integer(&analysis[format!("{arm}_work_total")]).max(1) as f64).log10())
        .collect();
    let max_log = logs.iter().copied().fold(1.0, f64::max);
    for (index, arm) in ARMS.iter().enumerate() {
        let value = integer(&analysis[format!("{arm}_work_total")]);
        let width = 500.0 * logs[index] / max_log;
        let y = 362 + index * 42;
        writeln!(out, "<text x=\"40\" y=\"{}\" class=\"label\">{arm}</text><rect x=\"330\" y=\"{y}\" width=\"{width:.2}\" height=\"28\" rx=\"4\" fill=\"{}\"/><text x=\"{:.2}\" y=\"{}\" class=\"value\">{value}</text>", y + 19, colors[index], 342.0 + width, y + 19).unwrap();
    }
    writeln!(out, "<rect x=\"40\" y=\"555\" width=\"1120\" height=\"120\" rx=\"8\" fill=\"#e2e8f0\"/><text x=\"65\" y=\"590\" class=\"value\">Exact tropical F4 cells: {}/{}</text><text x=\"65\" y=\"620\" class=\"value\">Both-nonzero matrix cells: {}; one-sided cells: {}</text><text x=\"65\" y=\"650\" class=\"value\">Escalate: {}; target selection changed: {}</text>",
        integer(&analysis["tropical_shift_f4_exact_cells"]), integer(&analysis["f4_cells"]),
        integer(&analysis["matrix_gate_compared_cells"]), integer(&analysis["one_sided_matrix_cells"]),
        analysis["rust_summary"]["escalate"].as_bool().unwrap_or(false), analysis["controls"]["target_selection_changed"].as_bool().unwrap_or(false)).unwrap();
    out.push_str("<text x=\"40\" y=\"705\" class=\"subtitle\">Input/preprocessing diagnostics only · public toys · no Macaulay, valuation-specific, wall/RSS, or E2E claim</text>\n</svg>\n");
    out
}

#[derive(Clone)]
struct PdfLine {
    text: String,
    size: u32,
    font: u8,
}

fn ascii(text: &str) -> String {
    let mut out = String::new();
    for ch in text.chars() {
        match ch {
            '–' | '—' | '−' => out.push('-'),
            '‘' | '’' => out.push('\''),
            '“' | '”' => out.push('"'),
            '…' => out.push_str("..."),
            '×' => out.push('x'),
            '≤' => out.push_str("<="),
            '≥' => out.push_str(">="),
            '∈' => out.push_str(" in "),
            '→' => out.push_str(" -> "),
            ch if ch.is_ascii() => out.push(ch),
            _ => out.push('?'),
        }
    }
    out
}

fn wrap_text(text: &str, width: usize) -> Vec<String> {
    let mut lines = vec![String::new()];
    for word in text.split_whitespace() {
        let current = lines.last_mut().unwrap();
        if !current.is_empty() && current.len() + word.len() + 1 > width {
            lines.push(String::new());
        }
        let current = lines.last_mut().unwrap();
        if !current.is_empty() {
            current.push(' ');
        }
        current.push_str(word);
    }
    lines
}

fn markdown_lines(markdown: &str) -> Vec<PdfLine> {
    let mut out = Vec::new();
    for raw in markdown.lines() {
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            out.push(PdfLine {
                text: String::new(),
                size: 8,
                font: 1,
            });
            continue;
        }
        let (size, font, text) = if trimmed.starts_with("# ") {
            (15, 1, trimmed.trim_start_matches("# "))
        } else if trimmed.starts_with("## ") {
            (12, 1, trimmed.trim_start_matches("## "))
        } else if trimmed.starts_with('|') {
            (6, 2, trimmed)
        } else {
            (8, 1, trimmed)
        };
        let cleaned = ascii(&text.replace('`', "").replace("**", ""));
        for line in wrap_text(&cleaned, if size > 10 { 75 } else { 112 }) {
            out.push(PdfLine {
                text: line,
                size,
                font,
            });
        }
    }
    out
}

fn pdf_escape(text: &str) -> String {
    text.replace('\\', "\\\\")
        .replace('(', "\\(")
        .replace(')', "\\)")
}

fn text_page(lines: &[PdfLine], page_number: usize) -> Vec<u8> {
    let mut content = String::new();
    for (index, line) in lines.iter().enumerate() {
        if line.text.is_empty() {
            continue;
        }
        let y = 800 - (index * 15) as i32;
        writeln!(
            content,
            "BT /F{} {} Tf 40 {} Td ({}) Tj ET",
            line.font,
            line.size,
            y,
            pdf_escape(&line.text)
        )
        .unwrap();
    }
    writeln!(content, "BT /F1 7 Tf 40 22 Td (TROPICAL-SEMAEV-20261223 | PR #3422 | [pcc:unverified] | page {}) Tj ET", page_number + 1).unwrap();
    content.into_bytes()
}

fn chart_page(analysis: &Value, page_number: usize) -> Vec<u8> {
    let mut content =
        String::from("BT /F1 16 Tf 40 800 Td (Selected shifts and declared charged work) Tj ET\n");
    content.push_str("BT /F1 8 Tf 40 780 Td (Input/preprocessing diagnostics only; no Macaulay or valuation-specific claim [pcc:unverified]) Tj ET\n");
    let max_selected = ARMS
        .iter()
        .map(|arm| integer(&analysis[format!("{arm}_selected_total")]))
        .max()
        .unwrap_or(1)
        .max(1);
    let max_work = ARMS
        .iter()
        .map(|arm| integer(&analysis[format!("{arm}_work_total")]))
        .max()
        .unwrap_or(1)
        .max(1);
    for (index, arm) in ARMS.iter().enumerate() {
        let y = 700 - index * 90;
        let selected = integer(&analysis[format!("{arm}_selected_total")]);
        let work = integer(&analysis[format!("{arm}_work_total")]);
        let selected_width = 300 * selected / max_selected;
        let work_width = 300 * work / max_work;
        write!(content, "BT /F1 9 Tf 40 {y} Td ({arm}) Tj ET\n0.1 0.3 0.4 rg 250 {y} {selected_width} 14 re f\n0.3 0.5 0.6 rg 250 {} {work_width} 14 re f\nBT /F1 8 Tf 40 {} Td (selected={selected}; declared work={work}) Tj ET\n", y - 30, y - 50).unwrap();
    }
    writeln!(content, "BT /F1 9 Tf 40 300 Td (Both-nonzero matrix cells: {}; one-sided cells: {}; escalate: {}) Tj ET", integer(&analysis["matrix_gate_compared_cells"]), integer(&analysis["one_sided_matrix_cells"]), analysis["rust_summary"]["escalate"].as_bool().unwrap_or(false)).unwrap();
    writeln!(content, "BT /F1 7 Tf 40 22 Td (TROPICAL-SEMAEV-20261223 | PR #3422 | [pcc:unverified] | page {}) Tj ET", page_number + 1).unwrap();
    content.into_bytes()
}

fn write_pdf(pages: Vec<Vec<u8>>) -> Vec<u8> {
    let page_count = pages.len();
    let font_regular = 3 + 2 * page_count;
    let font_mono = font_regular + 1;
    let mut objects: Vec<(usize, Vec<u8>)> = vec![
        (1, b"<< /Type /Catalog /Pages 2 0 R >>".to_vec()),
        (
            2,
            format!(
                "<< /Type /Pages /Count {} /Kids [{}] >>",
                page_count,
                (0..page_count)
                    .map(|index| format!("{} 0 R", 3 + 2 * index))
                    .collect::<Vec<_>>()
                    .join(" ")
            )
            .into_bytes(),
        ),
    ];
    for (index, content) in pages.into_iter().enumerate() {
        let page_id = 3 + 2 * index;
        let content_id = page_id + 1;
        objects.push((page_id, format!("<< /Type /Page /Parent 2 0 R /MediaBox [0 0 595 842] /Resources << /Font << /F1 {} 0 R /F2 {} 0 R >> >> /Contents {} 0 R >>", font_regular, font_mono, content_id).into_bytes()));
        let mut stream = format!("<< /Length {} >>\nstream\n", content.len()).into_bytes();
        stream.extend(content);
        stream.extend(b"\nendstream");
        objects.push((content_id, stream));
    }
    objects.push((
        font_regular,
        b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>".to_vec(),
    ));
    objects.push((
        font_mono,
        b"<< /Type /Font /Subtype /Type1 /BaseFont /Courier >>".to_vec(),
    ));
    objects.sort_by_key(|(id, _)| *id);
    let mut pdf = b"%PDF-1.4\n".to_vec();
    let mut offsets = vec![0];
    for (id, object) in objects {
        offsets.resize(id + 1, 0);
        offsets[id] = pdf.len();
        writeln!(&mut pdf, "{} 0 obj", id).unwrap();
        pdf.extend(object);
        pdf.extend(b"\nendobj\n");
    }
    let xref = pdf.len();
    write!(&mut pdf, "xref\n0 {}\n0000000000 65535 f \n", offsets.len()).unwrap();
    for offset in offsets.iter().skip(1) {
        writeln!(&mut pdf, "{:010} 00000 n ", offset).unwrap();
    }
    write!(
        &mut pdf,
        "trailer\n<< /Size {} /Root 1 0 R >>\nstartxref\n{}\n%%EOF\n",
        offsets.len(),
        xref
    )
    .unwrap();
    pdf
}

pub fn pdf(report: &str, tables_markdown: &str, analysis: &Value) -> Vec<u8> {
    let mut lines = markdown_lines(report);
    lines.extend(markdown_lines(tables_markdown));
    let mut pages: Vec<Vec<u8>> = lines
        .chunks(49)
        .enumerate()
        .map(|(index, lines)| text_page(lines, index))
        .collect();
    let page_number = pages.len();
    pages.push(chart_page(analysis, page_number));
    write_pdf(pages)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mock_output() -> Value {
        let mut stats = Map::new();
        for field in [
            "direct_cells",
            "direct_evaluations",
            "tropical_screen_skips",
            "retained_shift_nodes",
            "nonconvex_cells",
            "pre_elimination_rows",
            "max_pre_elimination_elements",
            "max_f4_matrix_elements",
            "saturation_checks",
            "saturation_rejections",
        ] {
            stats.insert(field.into(), 0.into());
        }
        json!({"relations": [], "charged_work": 10, "r5_charged_work": 10, "complete_work": 10,
            "logical_retained_bytes": 20, "tropical_integer_ops": 0, "complete": true,
            "work": {"grid_cells": 0, "relation_verifications": 0, "f4_candidates": 0, "f4_runs": 0}, "stats": stats})
    }

    #[test]
    fn analysis_tables_and_svg_are_generated_in_rust() {
        let cell = json!({"cell": "toy", "instance": {}, "arms": {"direct_grid": mock_output(), "tropical_cell_screen": mock_output()},
            "exact": {"tropical_cell_screen": true}, "matrix_gate": {"compared": false, "pass": false, "one_sided": false},
            "independent_replay_errors": [], "tropical_null_selections_equal": true});
        let raw = json!({"cells": [cell], "controls": {"pass": true, "target_selection_changed": false}, "summary": {"escalate": false}});
        let bytes = serde_json::to_vec(&raw).unwrap();
        let analysis = analyze_bytes(&bytes, "toy.json", "test").unwrap();
        assert_eq!(analysis["cells"], 1);
        assert_eq!(analysis["screen_exact_cells"], 1);
        assert!(tables(&analysis).contains("toy"));
        assert!(svg(&analysis).contains("Input/preprocessing diagnostics only"));
    }

    #[test]
    fn replay_comparison_accepts_identical_counters() {
        let cell = json!({"cell": "toy", "instance": {"p": 103}, "arms": {"x": 1}, "exact": {}, "matrix_gate": {}, "independent_replay_errors": []});
        let first = serde_json::to_vec(
            &json!({"cells": [cell.clone()], "controls": {"pass": true}, "summary": {}}),
        )
        .unwrap();
        let second = serde_json::to_vec(
            &json!({"cells": [cell], "controls": {"pass": true}, "summary": {}}),
        )
        .unwrap();
        let replay = compare_replay_bytes(&first, &second, "a", "b").unwrap();
        assert_eq!(
            replay["mathematical_outputs_and_non_timing_counters_equal"],
            true
        );
    }

    #[test]
    fn replay_comparison_detects_a_real_cell_mutation() {
        let cell = json!({"cell": "toy", "instance": {}, "arms": {"x": 1}, "exact": {}, "matrix_gate": {}, "independent_replay_errors": []});
        let first = serde_json::to_vec(
            &json!({"cells": [cell.clone()], "controls": {"pass": true}, "summary": {}}),
        )
        .unwrap();
        let second = serde_json::to_vec(
            &json!({"cells": [cell], "controls": {"pass": true}, "summary": {}}),
        )
        .unwrap();
        let mut changed: Value = serde_json::from_slice(&second).unwrap();
        changed["cells"][0]["arms"]["x"] = 2.into();
        let changed = serde_json::to_vec(&changed).unwrap();
        let replay = compare_replay_bytes(&first, &changed, "a", "b").unwrap();
        assert_eq!(
            replay["mathematical_outputs_and_non_timing_counters_equal"],
            false
        );
        assert_eq!(replay["mismatches"][0]["field"], "arms");
    }

    #[test]
    fn selection_count_sums_nodes_across_left_pairs() {
        let output = json!({"selections": [
            {"selected": [[0, 0]]},
            {"selected": [[0, 0], [1, 0], [0, 1]]}
        ]});
        assert_eq!(selected_count(&output), 4);
    }

    #[test]
    fn pdf_has_pages_and_valid_xref_offsets() {
        let bytes = pdf(
            "# Toy report\n\nExact result [pcc:unverified]",
            "",
            &json!({"rust_summary": {"escalate": false}}),
        );
        assert!(bytes.starts_with(b"%PDF-1.4"));
        assert!(bytes.ends_with(b"%%EOF\n"));
        assert!(String::from_utf8_lossy(&bytes).contains("/Type /Catalog"));
        let text = String::from_utf8_lossy(&bytes);
        assert!(text.contains("/Kids [3 0 R 5 0 R]"));
        let start = text.rfind("startxref\n").unwrap() + "startxref\n".len();
        let offset: usize = text[start..].lines().next().unwrap().parse().unwrap();
        assert_eq!(&bytes[offset..offset + 4], b"xref");
    }
}
