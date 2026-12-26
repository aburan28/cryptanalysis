//! Integration tests for the `icx` binary: they run the actual executable
//! across the whole standardized-curve catalog, which is the completion
//! criterion for the engine ("you can run this against every curve").

use std::process::Command;

fn icx() -> Command {
    Command::new(env!("CARGO_BIN_EXE_ca-icx"))
}

/// Parse the top-level JSON object printed by an `icx --json` invocation.
fn run_json(args: &[&str]) -> serde_json::Value {
    let out = icx().args(args).arg("--json").output().expect("run icx");
    assert!(
        out.status.success(),
        "icx {:?} exited with failure: {}",
        args,
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout)
        .unwrap_or_else(|e| panic!("icx {args:?} did not print valid JSON: {e}"))
}

#[test]
fn list_reports_every_family() {
    let v = run_json(&["list"]);
    assert_eq!(v["operation"], "list");
    let curves = v["curves"].as_array().expect("curves array");
    assert!(
        curves.len() >= 35,
        "catalog unexpectedly small: {}",
        curves.len()
    );
    // Every named field family is represented.
    let families: std::collections::HashSet<&str> =
        curves.iter().filter_map(|c| c["family"].as_str()).collect();
    for fam in ["prime", "binary", "koblitz"] {
        assert!(families.contains(fam), "family {fam} missing from listing");
    }
    // A provenance block records the dispatched field backend.
    assert!(v["software"]["field_backend"].is_string());
}

#[test]
fn inspect_verifies_every_catalog_curve() {
    // The load-bearing gate: run `icx inspect` on EVERY curve the catalog
    // lists, and require each to verify. This is what "run icx against every
    // standardized curve" means for the inspect front door.
    let list = run_json(&["list"]);
    let curves = list["curves"].as_array().unwrap().clone();
    assert!(!curves.is_empty());
    let mut checked = 0;
    for c in &curves {
        let name = c["name"].as_str().unwrap();
        let rep = run_json(&["inspect", name]);
        assert_eq!(
            rep["status"], "checks_passed",
            "curve {name} failed inspect"
        );
        assert_eq!(rep["verified"], true, "curve {name} not verified");
        checked += 1;
    }
    assert!(checked >= 35, "only {checked} curves checked");
}

#[test]
fn estimate_labels_prime_as_not_ic_relevant() {
    let v = run_json(&["estimate", "p256"]);
    assert_eq!(v["index_calculus"]["relevant"], false);
    // ~128-bit generic security.
    let sec = v["generic_attack"]["security_bits"].as_f64().unwrap();
    assert!((120.0..132.0).contains(&sec), "p256 security {sec}");
}

#[test]
fn estimate_labels_koblitz_as_ic_relevant() {
    let v = run_json(&["estimate", "sect163k1"]);
    assert_eq!(v["index_calculus"]["relevant"], true);
    assert_eq!(v["family"], "koblitz");
}

#[test]
fn xedni_audit_distinguishes_prime_and_binary_lift_domains() {
    let prime = run_json(&["xedni", "p256"]);
    assert_eq!(prime["operation"], "xedni");
    assert_eq!(prime["count"], 1);
    assert_eq!(prime["assessments"][0]["original_rational_lift"], true);
    assert_eq!(prime["assessments"][0]["minimum_global_field_degree"], 1);

    for (curve, family) in [("sect163r1", "binary"), ("sect163k1", "koblitz")] {
        let binary = run_json(&["xedni", curve]);
        assert_eq!(binary["assessments"][0]["family"], family);
        assert_eq!(binary["assessments"][0]["residue_degree"], 163);
        assert_eq!(binary["assessments"][0]["minimum_global_field_degree"], 163);
        assert_eq!(
            binary["assessments"][0]["evidence_status"],
            "primary-source-gated"
        );
    }
}

#[test]
fn xedni_koblitz_family_audit_preserves_each_extension_degree() {
    let report = run_json(&["xedni", "--family", "koblitz"]);
    let rows = report["assessments"].as_array().expect("assessments");
    assert!(!rows.is_empty());
    for row in rows {
        assert_eq!(row["family"], "koblitz");
        assert_eq!(row["minimum_global_field_degree"], row["residue_degree"]);
        assert_eq!(row["original_rational_lift"], false);
    }
}

#[test]
fn xedni_lift_cli_preserves_the_certified_affine_coset() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/xedni_lift_toy.json"
    );
    let v = run_json(&[
        "xedni-lift",
        "--input",
        fixture,
        "--radius",
        "1",
        "--max-candidates",
        "100",
    ]);
    assert_eq!(v["operation"], "xedni-lift");
    assert_eq!(v["result"]["exact_constraints_preserved"], true);
    assert_eq!(v["result"]["congruence_preserved"], true);
    assert_eq!(v["result"]["optimized_score"]["nonsingular"], true);
    assert!(
        v["result"]["optimized_score"]["discriminant_bits"]
            .as_u64()
            .unwrap()
            < v["result"]["baseline_score"]["discriminant_bits"]
                .as_u64()
                .unwrap()
    );
}

#[test]
fn xedni_lift_cli_supports_nine_point_general_cubic_mode() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/xedni_lift_nine_points.json"
    );
    let v = run_json(&[
        "xedni-lift",
        "--model",
        "plane-cubic",
        "--input",
        fixture,
        "--radius",
        "0",
        "--max-candidates",
        "1",
    ]);
    assert_eq!(v["operation"], "xedni-lift");
    assert_eq!(v["model"], "plane-cubic");
    assert_eq!(v["result"]["exact_constraints_preserved"], true);
    assert_eq!(v["result"]["congruence_preserved"], true);
    assert_eq!(v["result"]["discriminant_evaluated"], true);
    assert_eq!(v["result"]["optimized_score"]["nonsingular"], true);
    assert_eq!(v["result"]["optimized_score"]["discriminant"], "635904");
    assert_eq!(
        v["result"]["optimized_coefficients"],
        serde_json::json!(["1", "0", "0", "0", "0", "0", "-1", "-1", "0", "1"])
    );
}

#[test]
fn xedni_lift_cli_supports_jksst_projective_frame_mode() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/xedni_lift_jksst_p67.json"
    );
    let v = run_json(&[
        "xedni-lift",
        "--model",
        "jksst-plane-cubic",
        "--input",
        fixture,
        "--radius",
        "1",
        "--max-candidates",
        "32",
    ]);
    assert_eq!(v["operation"], "xedni-lift");
    assert_eq!(v["model"], "jksst-plane-cubic");
    assert_eq!(v["result"]["incidence_preserved"], true);
    assert_eq!(v["result"]["projective_congruence_preserved"], true);
    assert_eq!(v["result"]["discriminant_evaluated"], true);
    assert_eq!(v["result"]["optimized_score"]["nonsingular"], true);
    // On y^2 = x^3 - x + 1 mod 67, ord((0,1)) = 18, so 3G + 7G + 8G = O is collinear mod 67.
    assert!(!v["result"]["pre_lift_collinear_triples"]
        .as_array()
        .unwrap()
        .is_empty());
}

#[test]
fn prime_relation_hilbert_cli_has_membership_positive_controls() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/prime_relation_hilbert.json"
    );
    let v = run_json(&["prime-relation-hilbert", "--input", fixture]);
    assert_eq!(v["operation"], "prime-relation-hilbert");
    assert_eq!(v["result"]["cells"].as_array().unwrap().len(), 3);
    assert_eq!(v["result"]["all_positive_controls_pass"], true);
    assert!(v["result"]["cells"]
        .as_array()
        .unwrap()
        .iter()
        .all(|cell| cell["relation_rows"] == cell["control_rows"]));
}

#[test]
fn lie_coleman_gauge_cli_has_formal_controls_and_complete_gauge() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/lie_coleman_p7.json"
    );
    let v = run_json(&["lie-coleman-gauge", "--input", fixture]);
    assert_eq!(v["operation"], "lie-coleman-gauge");
    assert_eq!(v["result"]["targets_evaluated"], 12);
    assert_eq!(v["result"]["all_formal_controls_pass"], true);
    assert_eq!(v["result"]["all_gauge_checks_pass"], true);
    assert_eq!(v["result"]["gauge_wrong_fits_total"], 132);
}

#[test]
fn torsion_miller_gauge_cli_certifies_sections_and_exact_identities() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/torsion_miller_p7.json"
    );
    let v = run_json(&["torsion-miller-gauge", "--input", fixture]);
    assert_eq!(v["operation"], "torsion-miller-gauge");
    assert_eq!(v["result"]["targets_evaluated"], 12);
    assert_eq!(v["result"]["section_rows"], 24);
    assert_eq!(v["result"]["all_section_controls_pass"], true);
    assert_eq!(v["result"]["higher_precision_reduction_pass"], true);
    assert_eq!(v["result"]["all_k1_pass"], true);
    assert_eq!(v["result"]["additive_ratio_candidates"], 0);
    assert_eq!(v["result"]["free_gauge_wrong_total"], 220);
}

#[test]
fn periodic_eds_gauge_cli_checks_coordinate_identity() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/torsion_miller_p7.json"
    );
    let v = run_json(&["periodic-eds-gauge", "--input", fixture]);
    assert_eq!(v["operation"], "periodic-eds-gauge");
    assert_eq!(v["result"]["targets_evaluated"], 12);
    assert_eq!(v["result"]["all_finite_identities_pass"], true);
    assert_eq!(v["result"]["cold_control_match"], true);
    assert_eq!(v["result"]["sub_rho_gate_pass"], false);
}

#[test]
fn deformation_eds_gauge_cli_has_exact_controls() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/deformation_eds_p67.json"
    );
    let v = run_json(&["deformation-eds-gauge", "--input", fixture]);
    assert_eq!(v["operation"], "deformation-eds-gauge");
    assert_eq!(v["result"]["screen_admitted"], true);
    assert_eq!(v["result"]["targets_evaluated"], 51);
    assert_eq!(v["result"]["all_controls_pass"], true);
    assert_eq!(v["result"]["sub_rho_gate_pass"], false);
}

#[test]
fn xedni_coordinate_control_cli_visits_every_nonzero_target() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/xedni_coordinate_control_p67.json"
    );
    let v = run_json(&["xedni-coordinate-control", "--input", fixture]);
    assert_eq!(v["operation"], "xedni-coordinate-control");
    assert_eq!(v["result"]["coordinate_input_only"], true);
    assert_eq!(v["result"]["planted_scalar_excluded_from_solver_input"], true);
    assert_eq!(v["result"]["targets_evaluated"], 52);
    assert_eq!(v["result"]["all_verified"], false);
    assert_eq!(v["result"]["rows"][0]["target"], serde_json::json!(["1", "3"]));
    assert_eq!(v["result"]["rows"][51]["target"], serde_json::json!(["1", "64"]));
}

#[test]
fn xedni_solve_cli_recovers_non_collinear_discrete_log_and_reports_rho_gap() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/xedni_solve_p67_ord53.json"
    );
    let v = run_json(&["xedni-solve", "--input", fixture]);
    assert_eq!(v["operation"], "xedni-solve");
    assert_eq!(v["result"]["verified"], true);
    assert_eq!(v["result"]["recovered_discrete_log"], "29");
    assert!(
        v["result"]["non_collinear_relations_found"]
            .as_u64()
            .unwrap()
            >= 1
    );
    assert!(v["result"]["work_over_rho"].as_f64().unwrap() > 0.0);
}

#[test]
fn xedni_relations_cli_exports_certified_source_rows_and_recovers_coordinate_target() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/xedni_relations_p67.json"
    );
    let v = run_json(&["xedni-relations", "--input", fixture]);
    assert_eq!(v["operation"], "xedni-relations");
    assert_eq!(v["result"]["lifts_processed"], 2);
    assert_eq!(v["result"]["relation_rank"], 1);
    assert_eq!(v["result"]["verified"], true);
    assert_eq!(v["result"]["recovered_discrete_log"], "3");
    let rows = v["result"]["relations"].as_array().expect("relation rows");
    let target_row = rows
        .iter()
        .find(|row| row["scalars"] == serde_json::json!([1, -2, 1]))
        .expect("target-bearing relation");
    assert_eq!(target_row["generator_coefficient"], "50");
    assert_eq!(target_row["target_coefficient"], "1");
    assert_eq!(target_row["right_hand_side"], "3");
    assert_eq!(target_row["independent"], true);
    assert!(rows.iter().any(|row| row["duplicate"] == true));
}

#[test]
fn xedni_rank_control_cli_separates_availability_from_exact_relation_yield() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/xedni_rank_control.json"
    );
    let v = run_json(&["xedni-rank-control", "--input", fixture]);
    assert_eq!(v["operation"], "xedni-rank-control");
    let rows = v["result"]["rows"].as_array().expect("rank rows");
    assert_eq!(rows.len(), 4);
    let counts: Vec<u64> = rows
        .iter()
        .map(|row| row["integral_points_in_box"].as_u64().unwrap())
        .collect();
    assert_eq!(counts, [3, 6, 8, 11]);
    assert_eq!(rows[0]["rational_torsion_order"], 4);
    assert_eq!(rows[0]["selected_point_orders"], serde_json::json!([2, 2]));
    assert_eq!(rows[0]["certified_relations_found"], 0);
    assert!(rows[1]["non_collinear_relations_found"].as_u64().unwrap() > 0);
    let certificate = rows[1]["certified_relations"]
        .as_array()
        .unwrap()
        .iter()
        .find(|relation| relation["scalars"] == serde_json::json!([1, -2, 1]))
        .expect("known non-collinear rank-1 certificate");
    assert_eq!(certificate["is_collinear_alias"], false);
    assert_eq!(
        certificate["fixed_flex_scalars"],
        serde_json::json!([1, -2, 1])
    );
    assert_eq!(rows[2]["certified_relations_found"], 0);
    assert_eq!(rows[3]["certified_relations_found"], 0);
}

#[test]
fn xedni_auxiliary_control_cli_verifies_isogeny_transport_and_relation_parity() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/xedni_auxiliary_control.json"
    );
    let v = run_json(&["xedni-auxiliary-control", "--input", fixture]);
    assert_eq!(v["operation"], "xedni-auxiliary-control");
    let r = &v["result"];
    assert_eq!(r["homomorphism_checks"], 9);
    assert_eq!(r["origin_transport_verified"], true);
    assert_eq!(r["source_aux_primes_used"], r["auxiliary_aux_primes_used"]);
    assert_eq!(r["source_coefficient_bits"], 12);
    assert_eq!(r["auxiliary_coefficient_bits"], 15);
    assert_eq!(r["source_certified_relations_found"], 4);
    assert_eq!(r["auxiliary_certified_relations_found"], 4);
    assert_eq!(r["source_non_collinear_relations_found"], 4);
    assert_eq!(r["auxiliary_non_collinear_relations_found"], 4);
    assert_eq!(r["source_to_auxiliary_relation_checks"], 4);
    assert_eq!(r["auxiliary_to_source_relation_checks"], 4);
    assert_eq!(r["source_rational_cert_checks"], 4);
    assert_eq!(r["auxiliary_rational_cert_checks"], 4);
    assert_eq!(r["source_aux_curve_group_ops"], 520);
    assert_eq!(r["auxiliary_aux_curve_group_ops"], 431);
    assert_eq!(
        r["source_certified_relations"],
        r["auxiliary_certified_relations"]
    );
    assert_eq!(
        r["transported_points"][0],
        serde_json::json!(["3", "216", "1"])
    );
    assert_eq!(
        r["transported_points"][1],
        serde_json::json!(["138", "-1836", "1"])
    );
}

#[test]
fn aliases_resolve() {
    // NIST/SEC aliases must map to the canonical curve.
    for (alias, canonical) in [("nistp256", "p256"), ("k-163", "sect163k1")] {
        let v = run_json(&["inspect", alias]);
        assert_eq!(v["curve"]["name"], canonical, "alias {alias}");
    }
}

#[test]
fn unknown_curve_errors_cleanly() {
    let out = icx().args(["inspect", "no-such-curve"]).output().unwrap();
    assert!(!out.status.success());
}

#[test]
fn fes_cpu_backend_solves() {
    // The in-process CPU FES backend recovers the planted solution.
    let v = run_json(&[
        "fes",
        "--n",
        "16",
        "--m",
        "20",
        "--seed",
        "1",
        "--backend",
        "cpu",
    ]);
    assert_eq!(v["operation"], "fes");
    assert_eq!(v["backend"], "cpu");
    assert_eq!(
        v["planted_found"], true,
        "cpu FES missed the planted solution"
    );
}

#[test]
fn fes_worker_path_when_available() {
    // When a worker executable is provided (CI builds the host-emulation worker
    // and sets ICX_FES_WORKER; a GPU machine would point this at fes_cuda /
    // fes_metal), the binary drives it as a subprocess, re-verifies, and finds
    // the planted solution. Skipped where no worker is configured.
    let worker = match std::env::var("ICX_FES_WORKER") {
        Ok(w) if std::path::Path::new(&w).is_file() => w,
        _ => {
            eprintln!("no ICX_FES_WORKER configured; skipping worker-path test");
            return;
        }
    };
    let v = run_json(&[
        "fes",
        "--n",
        "18",
        "--m",
        "20",
        "--seed",
        "1",
        "--backend",
        "gpu",
    ]);
    assert_eq!(
        v["planted_found"], true,
        "worker FES missed the planted solution"
    );
    assert_ne!(v["backend"], "cpu", "expected the worker backend, got cpu");
    assert!(v["backend"].as_str().unwrap().contains(
        std::path::Path::new(&worker)
            .file_name()
            .unwrap()
            .to_str()
            .unwrap()
    ));
    // The worker's proposals must all verify (a worker can only propose).
    assert_eq!(v["verified"], v["solutions"]);
}

#[test]
fn run_koblitz_analogue_recovers_a_logarithm() {
    // `icx run` on a Koblitz curve executes a small same-family analogue and
    // must recover a verified logarithm, labelled as scaled.
    let v = run_json(&["run", "sect163k1", "--degree", "13", "--rho-runs", "0"]);
    assert_eq!(v["operation"], "run");
    assert_eq!(v["verified"], true, "koblitz analogue did not verify");
    assert_eq!(v["result"]["analogue"]["family"], "koblitz");
    assert_eq!(v["result"]["analogue"]["is_named_curve"], false);
    assert!(v["result"]["extrapolation_note"].is_string());
}

#[test]
fn run_prime_analogue_recovers_a_logarithm() {
    let v = run_json(&["run", "p256", "--bits", "14", "--rho-runs", "0"]);
    assert_eq!(v["verified"], true, "prime analogue did not verify");
    assert_eq!(v["result"]["ic_relevant"], false);
}

#[test]
fn char3_curves_are_present_and_verify() {
    // Characteristic-three coverage: the catalog carries verified F_3^m curves.
    let list = run_json(&["list", "--family", "char3"]);
    let curves = list["curves"].as_array().expect("curves");
    assert!(
        !curves.is_empty(),
        "no characteristic-three curves in catalog"
    );
    let name = curves[0]["name"].as_str().unwrap();
    let rep = run_json(&["inspect", name]);
    assert_eq!(
        rep["status"], "checks_passed",
        "char3 curve {name} failed inspect"
    );
    assert_eq!(rep["verified"], true);
    assert_eq!(rep["curve"]["family"], "char3");
    // Estimate works; the runnable pipeline is not available for char-3 yet.
    let est = run_json(&["estimate", name]);
    assert_eq!(est["family"], "char3");
}

#[test]
fn run_with_gray_code_fes_solver() {
    // The Gray-code FES solver plugs into the descent-algebraic oracle.
    let v = run_json(&[
        "run",
        "sect163k1",
        "--degree",
        "11",
        "--oracle",
        "descent-algebraic",
        "--solver",
        "fes-f2",
        "--rho-runs",
        "0",
    ]);
    assert_eq!(v["verified"], true, "FES-solved analogue did not verify");
}

#[test]
fn split_graph_cli_exposes_frozen_input_contract() {
    let help = icx().args(["split-graph", "--help"]).output().unwrap();
    assert!(help.status.success());
    let text = String::from_utf8_lossy(&help.stdout);
    for flag in ["--run-root", "--protocol", "--seed-manifest", "--output"] {
        assert!(text.contains(flag), "split-graph help lacks {flag}");
    }
    let missing = icx().arg("split-graph").output().unwrap();
    assert!(!missing.status.success());
}

#[test]
fn split_graph_fresh_and_verify_cli_expose_frozen_contracts() {
    let fresh = icx()
        .args(["split-graph-fresh", "--help"])
        .output()
        .unwrap();
    assert!(fresh.status.success());
    let fresh_text = String::from_utf8_lossy(&fresh.stdout);
    for flag in ["--protocol", "--seed-manifest", "--output"] {
        assert!(
            fresh_text.contains(flag),
            "split-graph-fresh help lacks {flag}"
        );
    }
    assert!(!icx()
        .arg("split-graph-fresh")
        .output()
        .unwrap()
        .status
        .success());

    let verify = icx()
        .args(["split-graph-verify", "--help"])
        .output()
        .unwrap();
    assert!(verify.status.success());
    let verify_text = String::from_utf8_lossy(&verify.stdout);
    for flag in ["--replay-protocol", "--output"] {
        assert!(
            verify_text.contains(flag),
            "split-graph-verify help lacks {flag}"
        );
    }
    assert!(!icx()
        .arg("split-graph-verify")
        .output()
        .unwrap()
        .status
        .success());
}

#[test]
fn mw_basis_completion_cli_preserves_coordinate_custody_and_replay() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/mw_basis_control_p7.json"
    );
    let v = run_json(&["mw-basis-completion", "--input", fixture]);
    assert_eq!(v["operation"], "mw-basis-completion");
    assert_eq!(v["result"]["coordinate_input_only"], true);
    assert_eq!(v["result"]["targets_evaluated"], 12);
    assert_eq!(v["result"]["forced_targets"], 2);
    assert_eq!(v["result"]["errors"], 0, "{v}");
    assert_eq!(v["result"]["complete"], true);
    assert_eq!(v["result"]["all_recoveries_replayed"], true);
    assert!(v["result"]["targets"]
        .as_array()
        .unwrap()
        .iter()
        .all(|row| row["evaluator_scalar"].is_string()));
}

#[test]
fn quadratic_chabauty_cli_constructs_and_independently_replays_rank_one_lifts() {
    let fixture = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/quadratic_chabauty_p11.json"
    );
    let v = run_json(&["quadratic-chabauty", "--input", fixture]);
    assert_eq!(v["operation"], "quadratic-chabauty");
    assert_eq!(v["result"]["certified_mordell_weil_rank"], 1);
    assert_eq!(v["result"]["source_point_count"], 17);
    assert_eq!(v["result"]["targets_evaluated"], 16);
    assert_eq!(v["result"]["certified_global_lifts"], 16);
    assert_eq!(v["result"]["certified_modular_relations"], 16);
    assert_eq!(v["result"]["quadratic_chabauty_status"], "blocked");
    assert_eq!(v["result"]["quadratic_chabauty_recoveries"], 0);

    let path = std::env::temp_dir().join(format!(
        "quadratic-chabauty-replay-{}.json",
        std::process::id()
    ));
    std::fs::write(&path, serde_json::to_vec(&v).unwrap()).unwrap();
    let replay = run_json(&[
        "quadratic-chabauty-verify",
        "--input",
        path.to_str().unwrap(),
    ]);
    assert_eq!(replay["result"]["all_replayed"], true);
    assert_eq!(replay["result"]["targets_replayed"], 16);

    let mut mutated = v;
    mutated["result"]["targets"][0]["lifted_target"][1] = "5".into();
    std::fs::write(&path, serde_json::to_vec(&mutated).unwrap()).unwrap();
    let rejected = icx()
        .args([
            "quadratic-chabauty-verify",
            "--input",
            path.to_str().unwrap(),
            "--json",
        ])
        .output()
        .unwrap();
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stdout).contains("mutated lifted target"));
    std::fs::remove_file(path).unwrap();
}
