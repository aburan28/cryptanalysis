use serde_json::{json, Value};
use std::path::PathBuf;
use std::process::{Command, Output};
use std::time::{SystemTime, UNIX_EPOCH};

fn temporary(label: &str) -> PathBuf {
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    std::env::temp_dir().join(format!(
        "hashed-ecdl-coordinate-{}-{nonce}-{label}.json",
        std::process::id()
    ))
}

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_hashed-ecdl"))
        .args(args)
        .output()
        .unwrap()
}

fn success(output: Output) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn coordinate_cli_replays_every_target_and_rejects_a_tampered_report() {
    let input = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("examples/fixture.json");
    let report_path = temporary("report");
    success(run(&[
        "coordinate-control",
        input.to_str().unwrap(),
        report_path.to_str().unwrap(),
    ]));
    let bytes = std::fs::read(&report_path).unwrap();
    let report: Value = serde_json::from_slice(&bytes).unwrap();
    assert_eq!(report["schema"], "hashed-ecdl-coordinate-receipt/v1");
    assert_eq!(report["problem"]["target"], Value::Null);
    assert_eq!(report["report"]["expected_targets"], 6);
    assert_eq!(report["report"]["targets_evaluated"], 6);
    assert_eq!(report["report"]["verified_recoveries"], 6);
    assert_eq!(report["report"]["error_calls"], 0);
    assert_eq!(report["report"]["verification_failures"], 0);
    assert_eq!(report["report"]["all_verified"], true);
    assert_eq!(report["report"]["work_complete"], true);
    assert_eq!(
        report["report"]["rows"]
            .as_array()
            .unwrap()
            .iter()
            .map(|row| row["expected_scalar"].as_str().unwrap())
            .collect::<Vec<_>>(),
        ["1", "2", "3", "4", "5", "6"]
    );
    success(run(&["verify-coordinate", report_path.to_str().unwrap()]));

    let mut forged = report;
    forged["report"]["rows"][0]["certificate"]["scalar"] = json!([]);
    let forged_path = temporary("forged");
    std::fs::write(&forged_path, serde_json::to_vec(&forged).unwrap()).unwrap();
    let rejection = run(&["verify-coordinate", forged_path.to_str().unwrap()]);
    assert!(!rejection.status.success());
    assert!(String::from_utf8_lossy(&rejection.stderr).contains("scalar mismatch"));

    std::fs::remove_file(report_path).unwrap();
    std::fs::remove_file(forged_path).unwrap();
}
