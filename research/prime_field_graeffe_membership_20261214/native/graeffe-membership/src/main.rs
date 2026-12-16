//! CLI for the frozen panel (`PROTOCOL.md`).
//!
//! `all` runs every stage and writes `data/`, `results-summary.json`, `report.svg`, `report.pdf`.

use graeffe_membership::{json::J, msolve, pdf, run, svg, tables};
use std::path::PathBuf;

fn usage() -> ! {
    eprintln!(
        "usage: graeffe-membership <stage> [--out DIR] [--max-level K]\n\
         stages: run | replay-check | symbolic | msolve | all"
    );
    std::process::exit(2);
}

fn main() -> std::io::Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        usage();
    }
    let stage = args[0].clone();
    let mut out = PathBuf::from("data");
    let mut max_level = 5u32;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out = PathBuf::from(args.get(i).unwrap_or_else(|| usage()));
            }
            "--max-level" => {
                i += 1;
                max_level = args
                    .get(i)
                    .and_then(|v| v.parse().ok())
                    .unwrap_or_else(|| usage());
            }
            other => {
                eprintln!("unknown flag {other}");
                usage();
            }
        }
        i += 1;
    }
    std::fs::create_dir_all(&out)?;
    let study = out
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(std::path::Path::new("."))
        .to_path_buf();

    let all = stage == "all";
    if !matches!(stage.as_str(), "run" | "replay-check" | "symbolic" | "msolve" | "all") {
        usage();
    }

    let mut summary: Vec<(&str, J)> = Vec::new();

    let mut cells = Vec::new();
    if all || stage == "run" {
        eprintln!("[run] measured panel ...");
        let (panel, c) = run::run_panel(&out)?;
        cells = c;
        eprintln!("[run] A/A replay ...");
        let aa = run::run_aa_replay();
        eprintln!("[run] ordering null ...");
        let null = run::run_ordering_null();
        eprintln!("[run] matched same-target negation-map rho reference ...");
        let rho = run::run_rho(&out)?;
        summary.push(("panel", panel));
        summary.push(("aa_replay", aa));
        summary.push(("ordering_null", null));
        summary.push(("rho_reference", rho));
    }

    if stage == "replay-check" {
        eprintln!("[replay-check] re-running the panel from the frozen streams ...");
        let j = run::replay_check(&out)?;
        std::fs::write(out.join("replay-check.json"), j.to_pretty())?;
        eprintln!("[replay-check] wrote {}", out.join("replay-check.json").display());
        return Ok(());
    }

    let mut growths = Vec::new();
    if all || stage == "symbolic" {
        eprintln!("[symbolic] expanding both towers to level {max_level} ...");
        let (j, g) = run::run_symbolic(max_level);
        growths = g;
        summary.push(("symbolic_growth", j));
    }

    if all || stage == "msolve" {
        eprintln!("[msolve] secondary Groebner cells ...");
        let j = msolve::run_cells(&out)?;
        summary.push(("msolve_secondary", j));
    }

    if all {
        eprintln!("[report] figure and summary ...");
        let canvas = svg::build_canvas(&cells, &growths);
        std::fs::write(study.join("report.svg"), canvas.to_svg())?;
        pdf::write(&study, &canvas)?;

        summary.insert(
            0,
            (
                "study",
                J::obj(vec![
                    ("id", J::s("prime_field_graeffe_membership_20261214")),
                    ("protocol", J::s("PROTOCOL.md")),
                    ("seeds", J::s("SEEDS.json")),
                    ("seed_root", J::s(run::ROOT_HEX)),
                    (
                        "standing",
                        J::s("every number here is an unverified assertion [pcc:unverified]; no PCC-* id is minted (no coordinate-input evaluator is built)"),
                    ),
                    (
                        "cost_accounting",
                        J::obj(vec![
                            ("unit", J::s("F_p multiplications, inversions and additions, counted exactly inside the membership call, cold per call")),
                            ("C_witness", J::s("measured: the membership witness check")),
                            ("C_base", J::Null),
                            ("C_setup", J::Null),
                            ("C_locate", J::Null),
                            ("C_miss", J::Null),
                            ("C_rank", J::Null),
                            ("C_LA", J::Null),
                            ("C_descent", J::Null),
                            ("C_recovery", J::Null),
                            ("C_check", J::Null),
                            ("C_cold_total", J::Null),
                            ("note", J::s("null means unknown, never zero: this lead instantiates only C_witness, so the cold single-target total is unknown")),
                        ]),
                    ),
                    (
                        "source_sha256",
                        run::source_hashes(std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/src")))?,
                    ),
                ]),
            ),
        );
        let tree = J::O(summary.into_iter().map(|(k, v)| (k.to_string(), v)).collect());
        std::fs::write(study.join("results-summary.json"), tree.to_pretty())?;
        // Every table of REPORT.md, produced from the same in-memory results.
        std::fs::write(out.join("tables.md"), tables::render(&tree))?;
        eprintln!(
            "[report] wrote {}, {}, {}, {}",
            study.join("results-summary.json").display(),
            study.join("report.svg").display(),
            study.join("report.pdf").display(),
            out.join("tables.md").display()
        );
    } else {
        std::fs::write(
            out.join(format!("{stage}.json")),
            J::O(summary.into_iter().map(|(k, v)| (k.to_string(), v)).collect()).to_pretty(),
        )?;
    }
    Ok(())
}
