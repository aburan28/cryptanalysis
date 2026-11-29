//! Shared prime-field ECDLP index-calculus panel harness.
//!
//! Reads the JSON reports emitted by the Rust `ic bench` binary for a list of
//! subgroup sizes, extracts the counted IC cost `s` (IC cost / sqrt(r)) and
//! `log2_r`, fits `log2 s = (alpha - 1/2) log2 r + c`, and writes RESULTS.md.
//!
//! `s` is the index-calculus work in group-addition equivalents divided by
//! sqrt(r). If IC work is ~r^alpha then s ~ r^(alpha - 1/2), so the fitted
//! slope is alpha - 0.5. A win requires alpha < 0.5 on >= 4 sizes.

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

#[derive(Clone, Debug)]
struct Row {
    bits: u32,
    log2_r: f64,
    s: f64,
    s_over_rho: Option<f64>,
    label: String,
    verified: bool,
    status: String,
}

fn usage() -> ! {
    eprintln!(
        "usage: prime-field-ic-lab [--bits 20,24,28,32] [--json-dir DIR] \
         [--out RESULTS.md] [--ic /path/to/ic] [--rerun]"
    );
    std::process::exit(2)
}

fn parse_bits(value: &str) -> Vec<u32> {
    value
        .split(',')
        .filter(|v| !v.trim().is_empty())
        .map(|v| v.trim().parse().expect("bad --bits value"))
        .collect()
}

fn read_row(bits: u32, path: &Path) -> Result<Row, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let doc: serde_json::Value =
        serde_json::from_str(&text).map_err(|e| format!("{}: {e}", path.display()))?;
    let status = doc
        .get("status")
        .and_then(|v| v.as_str())
        .unwrap_or("unknown")
        .to_string();
    let rows = doc
        .get("rows")
        .and_then(|v| v.as_array())
        .ok_or_else(|| format!("{}: no rows", path.display()))?;
    let row = rows
        .iter()
        .find(|r| r.get("s").and_then(|v| v.as_f64()).is_some())
        .ok_or_else(|| format!("{}: no row with a counted s", path.display()))?;
    let s = row["s"].as_f64().unwrap();
    let log2_r = row["log2_r"]
        .as_f64()
        .ok_or_else(|| format!("{}: row missing log2_r", path.display()))?;
    let s_over_rho = row.get("s_over_rho").and_then(|v| v.as_f64());
    let label = row
        .get("label")
        .and_then(|v| v.as_str())
        .unwrap_or("unknown")
        .to_string();
    let verified = row
        .get("verified")
        .and_then(|v| v.as_bool())
        .unwrap_or(false);
    Ok(Row {
        bits,
        log2_r,
        s,
        s_over_rho,
        label,
        verified,
        status,
    })
}

fn run_ic(ic: &str, bits: u32, out: &Path) -> Result<(), String> {
    let log = out.with_extension("log");
    let stdout = fs::File::create(&log).map_err(|e| format!("{}: {e}", log.display()))?;
    let stderr = stdout.try_clone().map_err(|e| e.to_string())?;
    let status = Command::new(ic)
        .args([
            "bench",
            "--auto",
            "--bits",
            &bits.to_string(),
            "--max-table-gib",
            "8",
            "--out",
        ])
        .arg(out)
        .stdout(stdout)
        .stderr(stderr)
        .status()
        .map_err(|e| format!("running {ic}: {e}"))?;
    if !status.success() {
        return Err(format!("{ic} exited {status} for bits {bits}"));
    }
    Ok(())
}

fn fit(rows: &[Row]) -> (f64, f64, f64) {
    // y = a x + b with x = log2_r, y = log2(s); alpha = 0.5 + a.
    let n = rows.len() as f64;
    let xs: Vec<f64> = rows.iter().map(|r| r.log2_r).collect();
    let ys: Vec<f64> = rows.iter().map(|r| r.s.log2()).collect();
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let sxx: f64 = xs.iter().map(|x| (x - mx) * (x - mx)).sum();
    let sxy: f64 = xs
        .iter()
        .zip(&ys)
        .map(|(x, y)| (x - mx) * (y - my))
        .sum();
    let a = if sxx == 0.0 { f64::NAN } else { sxy / sxx };
    let b = my - a * mx;
    let ss_res: f64 = xs
        .iter()
        .zip(&ys)
        .map(|(x, y)| {
            let e = y - (a * x + b);
            e * e
        })
        .sum();
    let ss_tot: f64 = ys.iter().map(|y| (y - my) * (y - my)).sum();
    let r2 = if ss_tot == 0.0 { 1.0 } else { 1.0 - ss_res / ss_tot };
    (0.5 + a, b, r2)
}

fn main() {
    let mut bits = vec![20, 24, 28, 32];
    let mut json_dir = PathBuf::from("/tmp");
    let mut out = PathBuf::from("RESULTS.md");
    let mut ic: Option<String> = None;
    let mut rerun = false;
    let args: Vec<String> = env::args().skip(1).collect();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--bits" => {
                i += 1;
                bits = parse_bits(args.get(i).expect("--bits needs a value"));
            }
            "--json-dir" => {
                i += 1;
                json_dir = PathBuf::from(args.get(i).expect("--json-dir needs a value"));
            }
            "--out" => {
                i += 1;
                out = PathBuf::from(args.get(i).expect("--out needs a value"));
            }
            "--ic" => {
                i += 1;
                ic = Some(args.get(i).expect("--ic needs a value").clone());
            }
            "--rerun" => rerun = true,
            "-h" | "--help" => usage(),
            other => {
                eprintln!("unknown argument: {other}");
                usage();
            }
        }
        i += 1;
    }

    let mut rows = Vec::new();
    for &b in &bits {
        let path = json_dir.join(format!("auto{b}.json"));
        if rerun || !path.exists() {
            let Some(ic) = ic.as_deref() else {
                eprintln!(
                    "missing {}; pass --ic /path/to/ic or run the panel first",
                    path.display()
                );
                std::process::exit(1);
            };
            if let Err(e) = run_ic(ic, b, &path) {
                eprintln!("{e}");
                std::process::exit(1);
            }
        }
        match read_row(b, &path) {
            Ok(r) => rows.push(r),
            Err(e) => eprintln!("skip bits {b}: {e}"),
        }
    }
    if rows.len() < 2 {
        eprintln!("need at least two counted rows; got {}", rows.len());
        std::process::exit(1);
    }

    let (alpha, intercept, r2) = fit(&rows);
    let win = alpha < 0.5 && rows.len() >= 4 && rows.iter().all(|r| r.verified);

    let mut md = String::new();
    md.push_str("# Prime-field ECDLP index-calculus panel\n\n");
    md.push_str(
        "Harness: the Rust `ic bench` binary, counted group-addition equivalents. \
         `s` is IC work divided by sqrt(r); `s_over_rho` is the matched rho ratio. \
         Fitted `log2 s = (alpha - 1/2) log2 r + c`; a win needs `alpha < 0.5` \
         on at least four sizes with every row verified.\n\n",
    );
    md.push_str("| bits | log2 r | s | s/rho | verified | configuration |\n");
    md.push_str("|---:|---:|---:|---:|:---:|---|\n");
    for r in &rows {
        let ratio = r
            .s_over_rho
            .map(|v| format!("{v:.3}"))
            .unwrap_or_else(|| "—".into());
        md.push_str(&format!(
            "| {} | {:.4} | {:.4} | {} | {} | `{}` |\n",
            r.bits, r.log2_r, r.s, ratio, r.verified, r.label
        ));
    }
    md.push_str(&format!(
        "\n**Fit:** alpha = **{alpha:.4}**, intercept {intercept:.4}, R^2 = {r2:.4} \
         over {} sizes. **Verdict: {}**\n\n",
        rows.len(),
        if win { "WIN (meets stated criteria)" } else { "no win" }
    ));
    if !win {
        md.push_str(
            "Reasons: `alpha >= 0.5` or fewer than four sizes or a row failed verification. \
             This candidate is not a sub-rho win under the frozen criteria.\n",
        );
    }
    md.push_str(
        "\nRun: `cargo run --release -- --bits 20,24,28,32 --json-dir /tmp \
         --ic /path/to/ic --rerun --out RESULTS.md`\n",
    );

    fs::write(&out, md).expect("write RESULTS.md");
    println!(
        "alpha={alpha:.4} r2={r2:.4} rows={} win={win}",
        rows.len()
    );
    println!("wrote {}", out.display());
}
