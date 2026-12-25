#![forbid(unsafe_code)]

use std::fs;
use std::path::Path;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::thread;
use std::time::{Duration, Instant};

use crate::semaev_poly::MPoly;

static MSOLVE_COUNTER: AtomicU64 = AtomicU64::new(1);

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MsolveVerdict {
    Sat,
    Unsat,
    Timeout,
}

#[derive(Clone, Debug)]
pub struct MsolveMetrics {
    pub verdict: MsolveVerdict,
    pub input_max_deg: usize,
    pub f4_rounds: usize,
    pub max_step_deg: usize,
    pub d_solv: usize,
    pub first_zero_red_deg: usize,
    pub max_rows: usize,
    pub max_cols: usize,
    pub zero_reductions: usize,
    pub wall_ns: u64,
}

pub fn locate_msolve_binary() -> String {
    let candidates = [
        "/home/adamburan/.local/bin/msolve",
        "/usr/local/bin/msolve",
        "/usr/bin/msolve",
    ];
    for c in candidates {
        if Path::new(c).is_file() {
            return c.to_string();
        }
    }
    "msolve".to_string()
}

fn cleanup_temp(paths: &[&Path]) {
    for p in paths {
        let _ = fs::remove_file(p);
    }
}

pub fn run_msolve_f4(
    msolve_bin: &str,
    polys: &[MPoly],
    m: usize,
    p: u64,
    timeout_ms: u64,
) -> MsolveMetrics {
    let input_max_deg = polys.iter().map(|f| f.total_deg()).max().unwrap_or(0);
    let tag = MSOLVE_COUNTER.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let tmp = std::env::temp_dir();
    let in_path = tmp.join(format!("semaev_sdeg_{pid}_{tag}_in.ms"));
    let out_path = tmp.join(format!("semaev_sdeg_{pid}_{tag}_out.ms"));
    let log_path = tmp.join(format!("semaev_sdeg_{pid}_{tag}_log.txt"));

    let vars_header = (1..=m)
        .map(|i| format!("z{i}"))
        .collect::<Vec<_>>()
        .join(", ");
    let mut body = String::with_capacity(polys.len() * 128 + 64);
    body.push_str(&vars_header);
    body.push('\n');
    body.push_str(&p.to_string());
    body.push('\n');
    for (idx, poly) in polys.iter().enumerate() {
        body.push_str(&poly.to_msolve_string("z"));
        if idx + 1 < polys.len() {
            body.push_str(",\n");
        } else {
            body.push('\n');
        }
    }
    fs::write(&in_path, body).expect("write msolve input");
    let log_file = fs::File::create(&log_path).expect("create msolve log");
    let log_err = log_file.try_clone().expect("clone msolve log");

    let t0 = Instant::now();
    let mut child = Command::new(msolve_bin)
        .args([
            "-f",
            in_path.to_str().unwrap(),
            "-o",
            out_path.to_str().unwrap(),
            "-v",
            "2",
            "--signature-f4",
            "0",
        ])
        .stdout(Stdio::from(log_file))
        .stderr(Stdio::from(log_err))
        .spawn()
        .expect("spawn msolve");

    let deadline = Duration::from_millis(timeout_ms);
    let mut timed_out = false;
    loop {
        if child.try_wait().expect("try_wait msolve").is_some() {
            break;
        }
        if t0.elapsed() >= deadline {
            let _ = child.kill();
            let _ = child.wait();
            timed_out = true;
            break;
        }
        thread::sleep(Duration::from_micros(250));
    }
    let wall_ns = t0.elapsed().as_nanos() as u64;

    if timed_out {
        cleanup_temp(&[&in_path, &out_path, &log_path]);
        return MsolveMetrics {
            verdict: MsolveVerdict::Timeout,
            input_max_deg,
            f4_rounds: 0,
            max_step_deg: 0,
            d_solv: input_max_deg,
            first_zero_red_deg: 0,
            max_rows: 0,
            max_cols: 0,
            zero_reductions: 0,
            wall_ns,
        };
    }

    let log_txt = fs::read_to_string(&log_path).unwrap_or_default();
    let out_txt = fs::read_to_string(&out_path).unwrap_or_default();
    cleanup_temp(&[&in_path, &out_path, &log_path]);

    let verdict = if out_txt.trim_start().starts_with("[-1]") || log_txt.contains("No solution") {
        MsolveVerdict::Unsat
    } else {
        MsolveVerdict::Sat
    };

    let mut f4_rounds = 0usize;
    let mut max_step_deg = 0usize;
    let mut first_zero_red_deg = 0usize;
    let mut max_rows = 0usize;
    let mut max_cols = 0usize;
    let mut zero_reductions = 0usize;
    let mut in_table = false;

    for line in log_txt.lines() {
        let tr = line.trim();
        if tr.starts_with("input in echelon form") {
            let toks: Vec<&str> = tr.split_whitespace().collect();
            // `input in echelon form <rows> x <cols> ...`
            if toks.len() >= 7 && toks[5] == "x" {
                if let (Ok(r), Ok(c)) = (toks[4].parse::<usize>(), toks[6].parse::<usize>()) {
                    max_rows = max_rows.max(r);
                    max_cols = max_cols.max(c);
                }
            }
            continue;
        }
        if tr.starts_with("deg") && tr.contains("pairs") && tr.contains("mat") {
            in_table = true;
            continue;
        }
        if in_table {
            if tr.starts_with("---------------- TIMINGS") || tr.starts_with("reduce final") {
                in_table = false;
                continue;
            }
            let toks: Vec<&str> = tr.split_whitespace().collect();
            if toks.len() >= 11 && toks[4] == "x" {
                if let (Ok(deg), Ok(rows), Ok(cols), Ok(zred)) = (
                    toks[0].parse::<usize>(),
                    toks[3].parse::<usize>(),
                    toks[5].parse::<usize>(),
                    toks[9].parse::<usize>(),
                ) {
                    f4_rounds += 1;
                    max_step_deg = max_step_deg.max(deg);
                    max_rows = max_rows.max(rows);
                    max_cols = max_cols.max(cols);
                    zero_reductions += zred;
                    if zred > 0 && first_zero_red_deg == 0 {
                        first_zero_red_deg = deg;
                    }
                }
            }
        }
        if let Some(rest) = tr.strip_prefix("max. matrix data") {
            let toks: Vec<&str> = rest.split_whitespace().collect();
            if toks.len() >= 3 && toks[1] == "x" {
                if let (Ok(r), Ok(c)) = (toks[0].parse::<usize>(), toks[2].parse::<usize>()) {
                    max_rows = max_rows.max(r);
                    max_cols = max_cols.max(c);
                }
            }
        }
    }

    let d_solv = if max_step_deg > 0 {
        max_step_deg
    } else {
        input_max_deg
    };
    let first_zero = if first_zero_red_deg > 0 {
        first_zero_red_deg
    } else {
        d_solv
    };

    MsolveMetrics {
        verdict,
        input_max_deg,
        f4_rounds,
        max_step_deg,
        d_solv,
        first_zero_red_deg: first_zero,
        max_rows,
        max_cols,
        zero_reductions,
        wall_ns,
    }
}
