use cryptanalysis_suite::cryptanalysis::semaev_cp_evaluator::tropical::analysis::{
    analyze_bytes, compare_replay_bytes, pdf, svg, tables,
};
use serde_json::Value;
use std::error::Error;
use std::fs;
use std::path::{Path, PathBuf};

fn read(path: &str) -> Result<Vec<u8>, Box<dyn Error>> {
    Ok(fs::read(path)?)
}

fn write(path: PathBuf, bytes: impl AsRef<[u8]>) -> Result<(), Box<dyn Error>> {
    fs::write(path, bytes)?;
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.as_slice() {
        [command, input, run_id, out_dir] if command == "analyze" => {
            let bytes = read(input)?;
            let analysis = analyze_bytes(
                &bytes,
                Path::new(input)
                    .file_name()
                    .unwrap()
                    .to_string_lossy()
                    .as_ref(),
                run_id,
            )?;
            let out = Path::new(out_dir);
            write(
                out.join(format!("analysis-summary-{run_id}.json")),
                format!("{}\n", serde_json::to_string_pretty(&analysis)?),
            )?;
            write(out.join("TABLES.md"), tables(&analysis))?;
            write(out.join("REPORT.svg"), svg(&analysis))?;
            println!("{}", serde_json::to_string_pretty(&analysis)?);
        }
        [command, first, second, output] if command == "replay" => {
            let first_bytes = read(first)?;
            let second_bytes = read(second)?;
            let replay = compare_replay_bytes(
                &first_bytes,
                &second_bytes,
                Path::new(first)
                    .file_name()
                    .unwrap()
                    .to_string_lossy()
                    .as_ref(),
                Path::new(second)
                    .file_name()
                    .unwrap()
                    .to_string_lossy()
                    .as_ref(),
            )?;
            write(
                output.into(),
                format!("{}\n", serde_json::to_string_pretty(&replay)?),
            )?;
            println!("{}", serde_json::to_string_pretty(&replay)?);
            if replay["mathematical_outputs_and_non_timing_counters_equal"] != true
                || replay["control_repaired"] != true
            {
                return Err("replay comparison failed".into());
            }
        }
        [command, report, tables_path, analysis_path, output] if command == "render" => {
            let report = fs::read_to_string(report)?;
            let tables_markdown = fs::read_to_string(tables_path)?;
            let analysis: Value = serde_json::from_slice(&read(analysis_path)?)?;
            let bytes = pdf(&report, &tables_markdown, &analysis);
            write(output.into(), &bytes)?;
            println!("{output}: {} bytes", bytes.len());
        }
        _ => {
            return Err("usage: tropical_semaev_analysis analyze INPUT RUN_ID OUT_DIR | replay FIRST SECOND OUTPUT | render REPORT.md TABLES.md ANALYSIS.json REPORT.pdf".into());
        }
    }
    Ok(())
}
