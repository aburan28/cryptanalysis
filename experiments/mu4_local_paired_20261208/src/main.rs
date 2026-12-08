use serde_json::{json, Value};
use std::{env, fs, path::Path, process::Command, time::Instant};

const EXPECTED_SHA256: &str = "91eec5390c342a9dac477b3754dae00549764b3f2203ddf7332d3acf1a5e5813";

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    let mid = values.len() / 2;
    if values.len() % 2 == 0 {
        (values[mid - 1] + values[mid]) / 2.0
    } else {
        values[mid]
    }
}

fn checked_report(data: &[u8]) -> Result<Value, String> {
    let v: Value = serde_json::from_slice(data).map_err(|e| e.to_string())?;
    if v["status"] != "complete"
        || v["result"]["verified"] != true
        || v["result"]["recovered"] != "3"
        || v["result"]["expected"] != "3"
        || v["parameters"]["point"]["x"] != "0x6e"
        || v["parameters"]["point"]["y"] != "0x12f"
        || v["counts"]["inconsistent_relations"] != 0
        || v["counts"]["verification_failures"] != 0
    {
        return Err("the public known-answer or relation checks failed".into());
    }
    Ok(v)
}

fn run(binary: &Path, out: &Path, round: usize, arm: &str, solver: &str) -> Result<Value, String> {
    let start = Instant::now();
    let output = Command::new("timeout")
        .args(["--signal=TERM", "--kill-after=2s", "30s"])
        .arg(binary)
        .args([
            "run",
            "--json",
            "--degree",
            "9",
            "--curve-a",
            "0",
            "--subfield",
            "1",
            "--curve-b",
            "1",
            "--known-log",
            "3",
            "--seed",
            "42",
            "--factor-index",
            "0",
            "--summands",
            "2",
            "--max-trials",
            "5000",
            "--solver",
            solver,
            "--batch",
            "1",
        ])
        .env("RAYON_NUM_THREADS", "1")
        .output()
        .map_err(|e| e.to_string())?;
    let wall_s = start.elapsed().as_secs_f64();
    let stem = format!("round-{round:02}-{arm}");
    fs::write(out.join(format!("{stem}.stdout.json")), &output.stdout)
        .map_err(|e| e.to_string())?;
    fs::write(out.join(format!("{stem}.stderr.txt")), &output.stderr).map_err(|e| e.to_string())?;
    fs::write(
        out.join(format!("{stem}.exit")),
        format!("{:?}\n", output.status.code()),
    )
    .map_err(|e| e.to_string())?;
    if !output.status.success() {
        return Err(format!("{stem} failed: {}", output.status));
    }
    let v = checked_report(&output.stdout)?;
    Ok(json!({"round":round,"arm":arm,"wall_s":wall_s,
        "cpu_s":v["resources"]["cpu_seconds"],"relation_s":v["timing_seconds"]["relation_collection"],
        "trials":v["counts"]["trials"],"relations":v["counts"]["relations"],
        "factor_base_points":v["counts"]["factor_base_points"],"columns":v["counts"]["columns"]}))
}

fn main() -> Result<(), String> {
    let args: Vec<_> = env::args_os().collect();
    if args.len() != 3 {
        return Err("usage: mu4-local-paired-diagnostic BINARY NEW_OUTPUT_DIRECTORY".into());
    }
    let binary = Path::new(&args[1]);
    let out = Path::new(&args[2]);
    let hash = Command::new("sha256sum")
        .arg(binary)
        .output()
        .map_err(|e| e.to_string())?;
    let hash_text = String::from_utf8(hash.stdout).map_err(|e| e.to_string())?;
    if !hash.status.success() || hash_text.split_whitespace().next() != Some(EXPECTED_SHA256) {
        return Err("binary hash differs from the frozen executable".into());
    }
    fs::create_dir(out).map_err(|e| e.to_string())?;
    let mut observations = Vec::new();
    for round in 0..=5 {
        let arms = if round % 2 == 0 {
            [
                ("native-a", "enumerate"),
                ("mu4", "mu4-enumerate"),
                ("native-b", "enumerate"),
            ]
        } else {
            [
                ("native-b", "enumerate"),
                ("mu4", "mu4-enumerate"),
                ("native-a", "enumerate"),
            ]
        };
        for (arm, solver) in arms {
            observations.push(run(binary, out, round, arm, solver)?);
        }
    }
    let arm_median = |arm: &str, metric: &str| {
        median(
            observations
                .iter()
                .filter(|r| r["round"] != 0 && r["arm"] == arm)
                .map(|r| r[metric].as_f64().expect("the CLI supplies this metric"))
                .collect(),
        )
    };
    let a = arm_median("native-a", "wall_s");
    let b = arm_median("native-b", "wall_s");
    let mu4 = arm_median("mu4", "wall_s");
    let summary = json!({"schema":"mu4.local-paired/v1","binary_sha256":EXPECTED_SHA256,
        "isolation":"uncontrolled local diagnostic","warmup_rounds":1,"measured_rounds":5,
        "native_a_wall_median_s":a,"native_b_wall_median_s":b,"mu4_wall_median_s":mu4,
        "native_a_cpu_median_s":arm_median("native-a", "cpu_s"),"native_b_cpu_median_s":arm_median("native-b", "cpu_s"),"mu4_cpu_median_s":arm_median("mu4", "cpu_s"),
        "native_a_relation_median_s":arm_median("native-a", "relation_s"),"native_b_relation_median_s":arm_median("native-b", "relation_s"),"mu4_relation_median_s":arm_median("mu4", "relation_s"),
        "native_a_over_mu4":a/mu4,"native_a_over_native_b":a/b,"observations":observations});
    fs::write(
        out.join("summary.json"),
        serde_json::to_vec_pretty(&summary).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    println!(
        "{}",
        serde_json::to_string_pretty(&summary).map_err(|e| e.to_string())?
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn median_handles_odd_and_even_samples() {
        assert_eq!(median(vec![3.0, 1.0, 2.0]), 2.0);
        assert_eq!(median(vec![4.0, 1.0, 3.0, 2.0]), 2.5);
    }
    #[test]
    fn rejects_bad_or_unverified_report() {
        assert!(checked_report(br#"{"status":"complete","result":{"verified":false}}"#).is_err());
        assert!(checked_report(b"not json").is_err());
    }
}
