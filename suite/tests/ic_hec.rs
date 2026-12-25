//! End-to-end checks of `ca-ic hec`: hyperelliptic index calculus at genus
//! 2–32 and plane quartics (Picard `y³ = f₄`, `y⁴ = f₃`, `c34`, and any
//! smooth plane quartic `F(X, Y, Z) = 0`), every logarithm
//! verified against the planted one. Known-answer instances only.
use serde_json::Value;
use std::process::Command;

fn hec(args: &[&str]) -> (Option<i32>, Value) {
    let output = Command::new(env!("CARGO_BIN_EXE_ca-ic"))
        .arg("hec")
        .args(args)
        .arg("--json")
        .output()
        .unwrap();
    let value = serde_json::from_slice(&output.stdout).unwrap_or_else(|_| {
        panic!(
            "not JSON: {} {}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        )
    });
    (output.status.code(), value)
}

fn solved(v: &Value) {
    assert_eq!(v["status"], "complete", "{v:#}");
    assert_eq!(v["index_calculus"]["verified"], true, "{v:#}");
    assert_eq!(v["index_calculus"]["matches_planted"], true, "{v:#}");
    assert_eq!(v["relations"]["replay_failures"], 0);
    assert_eq!(v["pcc"], "unverified");
}

#[test]
fn every_model_is_listed() {
    let (code, v) = hec(&["models"]);
    assert_eq!(code, Some(0));
    let names: Vec<&str> = v["models"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| m["model"].as_str().unwrap())
        .collect();
    for want in [
        "hyperelliptic",
        "picard",
        "quartic-y4",
        "superelliptic",
        "trigonal",
        "three-point",
        "c34",
        "plane-quartic",
    ] {
        assert!(names.contains(&want), "{want}");
    }
}

#[test]
fn hyperelliptic_small_genus_with_the_rho_reference() {
    for g in ["2", "3", "4"] {
        let (code, v) = hec(&["run", "--genus", g, "--n-bits", "12,24", "--rho"]);
        assert_eq!(code, Some(0), "g = {g}");
        solved(&v);
        assert_eq!(v["rho"]["verified"], true);
        assert_eq!(v["group"]["order_source"], "jacobi-sum (exact #Jac)");
    }
}

#[test]
fn hyperelliptic_genus_eight_sixteen_and_thirty_two() {
    // Genus 8: Jacobi-sum family, B = 2 (thousands of places, sparse solve).
    let (code, v) = hec(&["run", "--genus", "8", "--n-bits", "16,40"]);
    assert_eq!(code, Some(0));
    solved(&v);
    assert_eq!(v["plan"]["bound"], 2);
    // Genus 16 and 32: random curves over F_3, the order from the relation
    // lattice, certified on every factor-base place.
    for g in ["16", "32"] {
        let (code, v) = hec(&["run", "--genus", g, "--n-bits", "8,40"]);
        assert_eq!(code, Some(0), "g = {g}");
        solved(&v);
        assert_eq!(v["shape"]["p"], 3);
        assert!(v["group"]["order_source"]
            .as_str()
            .unwrap()
            .starts_with("relation lattice"));
    }
}

#[test]
fn plane_quartics_use_line_relations() {
    for model in ["picard", "quartic-y4"] {
        let (code, v) = hec(&["run", "--model", model, "--rho"]);
        assert_eq!(code, Some(0), "{model}");
        solved(&v);
        assert_eq!(v["shape"]["plane_quartic"], true);
        assert_eq!(v["plan"]["relation_source"], "lines");
        assert_eq!(v["plan"]["line_residual_degree"], 2);
        assert_eq!(v["shape"]["genus"], 3);
        // Lines through two places leave two points: about half split.
        assert!(v["relations"]["line_smooth_rate"].as_f64().unwrap() > 0.3);
        assert_eq!(v["rho"]["verified"], true);
    }
    // Over F_37 only about 57 lines meet the curve in four rational points,
    // too few to fill the base: the plan takes the walk there.
    let (code, v) = hec(&[
        "run", "--model", "picard", "--min-p", "37", "--n-bits", "8,30",
    ]);
    assert_eq!(code, Some(0));
    solved(&v);
    assert_eq!(v["shape"]["p"], 37);
    assert_eq!(v["plan"]["relation_source"], "walk", "{:#}", v["plan"]);
    // A random Picard curve: exact order from the L-polynomial.
    let (code, v) = hec(&[
        "run", "--model", "picard", "--source", "random", "--p", "97",
    ]);
    assert_eq!(code, Some(0));
    solved(&v);
    assert!(v["group"]["order_source"]
        .as_str()
        .unwrap()
        .starts_with("L-polynomial"));
}

#[test]
fn custom_curves_take_f_and_count_their_order() {
    // y^2 = x^5 + 3x^3 + 2x^2 + x + 1 over F_1009, genus 2.
    let (code, v) = hec(&["run", "--p", "1009", "--f", "1,1,2,3,0,1"]);
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    assert_eq!(v["shape"]["source"], "custom");
    assert_eq!(v["shape"]["genus"], 2);
    // A Picard curve y^3 = x^4 + 2x + 5 over F_103.
    let (code, v) = hec(&["run", "--model", "picard", "--p", "103", "--f", "5,2,0,0,1"]);
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
}

#[test]
fn inspect_plans_genus_thirty_two_and_instance_prints_the_target() {
    let (code, v) = hec(&["inspect", "--genus", "32"]);
    assert_eq!(code, Some(0));
    assert_eq!(v["shape"]["genus"], 32);
    assert_eq!(v["line_relations"]["residual_degree"], 32);
    assert!(v["bound_walk"].as_u64().unwrap() >= 5);
    let (code, v) = hec(&["instance", "--model", "picard", "--n-bits", "12,30"]);
    assert_eq!(code, Some(0));
    assert!(v["instance"]["planted_k"].is_string());
    assert!(v["instance"]["d1"]["ideal_hnf"].is_array());
}

#[test]
fn a_small_sweep_and_usage_errors() {
    let (code, v) = hec(&[
        "sweep",
        "--models",
        "hyperelliptic,picard,superelliptic",
        "--genera",
        "2..4",
        "--n-bits",
        "12,24",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["all_verified"], true);
    // hyperelliptic 2,3,4 + picard 3 + superelliptic 2 (y^5 = x^2 + a), 3
    // (Picard) and 4 (y^3 = x^5 + a) run; picard 2 and 4 are skipped.
    assert_eq!(v["cells_run"], 7, "{v:#}");
    assert_eq!(v["cells_skipped"], 2, "{v:#}");
    let (code, v) = hec(&["run", "--model", "picard", "--genus", "4"]);
    assert_eq!(code, Some(2), "{v:#}");
    assert_eq!(v["status"], "error");
}

#[test]
fn a_given_field_is_used_or_refused_never_ignored() {
    // Without --source, genus 2 defaults to the Jacobi-sum family; a field
    // given on the command line switches the default to a random curve over
    // that field instead of being dropped.
    for (field, name) in [("2^7", "F_2^7"), ("3^5", "F_3^5"), ("1009", "F_1009")] {
        let (code, v) = hec(&["run", "--field", field, "--genus", "2", "--n-bits", "10,14"]);
        assert_eq!(code, Some(0), "{v:#}");
        assert_eq!(v["shape"]["field"], name, "{v:#}");
        assert_eq!(v["shape"]["source"], "random", "{v:#}");
        solved(&v);
    }
    // An explicit Jacobi source with a field is a usage error.
    let (code, v) = hec(&[
        "run", "--field", "1009", "--genus", "2", "--source", "jacobi",
    ]);
    assert_eq!(code, Some(2), "{v:#}");
    assert!(
        v["message"]
            .as_str()
            .unwrap_or("")
            .contains("chooses its own prime"),
        "{v:#}"
    );
    // In a sweep, --p does the same: Picard turns random over F_103, and
    // the three-point model (Jacobi only) keeps its own prime. Picard 5 is
    // not a shape (usage) and three-point 3, the Klein quartic, is refused
    // for its field size: both are skipped, not failed.
    let (code, v) = hec(&[
        "sweep",
        "--models",
        "picard,three-point",
        "--genera",
        "3,5",
        "--n-bits",
        "10,14",
        "--p",
        "103",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["all_verified"], true, "{v:#}");
    assert_eq!(v["cells_run"], 2, "{v:#}");
    assert_eq!(v["cells_skipped"], 2, "{v:#}");
    let rows = v["rows"].as_array().unwrap();
    let cell = |m: &str, g: u64| {
        rows.iter()
            .find(|r| r["model"] == m && r["genus"] == g)
            .unwrap()
    };
    assert_eq!(cell("picard", 3)["field"], "F_103", "{v:#}");
    assert_eq!(cell("picard", 3)["source"], "random", "{v:#}");
    assert_eq!(cell("three-point", 5)["source"], "jacobi", "{v:#}");
    assert_ne!(cell("three-point", 5)["field"], "F_103", "{v:#}");
    assert!(cell("three-point", 3)["reason"]
        .as_str()
        .unwrap()
        .starts_with("refused:"));
}

#[test]
fn supplied_targets_on_superelliptic_and_c34_curves() {
    // `instance` prints each target's (u, v) when its ideal is (u, y - v);
    // feeding them back recovers the planted logarithm without it.
    let pair = |d: &Value| {
        let c = |a: &Value| {
            a.as_array()
                .unwrap()
                .iter()
                .map(|x| x.to_string())
                .collect::<Vec<_>>()
                .join(",")
        };
        assert!(d["mumford"].is_object(), "not a (u, y - v) ideal: {d:#}");
        format!("{}:{}", c(&d["mumford"]["u"]), c(&d["mumford"]["v"]))
    };
    for curve in [
        &["--model", "picard", "--p", "103", "--f", "5,2,0,0,1"][..],
        &[
            "--model", "trigonal", "--genus", "4", "--p", "61", "--seed", "3",
        ][..],
        &[
            "--model",
            "c34",
            "--p",
            "31",
            "--c34",
            "1,2:3,0,1:5,1,0,2,1",
        ][..],
    ] {
        let mut args = vec!["instance", "--n-bits", "8,20"];
        args.extend_from_slice(curve);
        let (code, inst) = hec(&args);
        assert_eq!(code, Some(0), "{inst:#}");
        let d1 = pair(&inst["instance"]["d1"]);
        let d2 = pair(&inst["instance"]["d2"]);
        let mut args = vec!["run", "--n-bits", "8,20", "--d1", &d1, "--d2", &d2];
        args.extend_from_slice(curve);
        let (code, v) = hec(&args);
        assert_eq!(code, Some(0), "{curve:?}: {v:#}");
        assert_eq!(v["index_calculus"]["verified"], true, "{v:#}");
        assert!(v["instance"]["planted_k"].is_null());
        assert_eq!(
            v["index_calculus"]["recovered"], inst["instance"]["planted_k"],
            "{curve:?}"
        );
        // A pair off the curve is a usage error.
        let mut args = vec!["run", "--d1", "0,1:5", "--d2", &d2];
        args.extend_from_slice(curve);
        let (code, v) = hec(&args);
        assert_eq!(code, Some(2), "{v:#}");
    }
}

#[test]
fn plane_quartic_targets_at_a_base_point() {
    // `instance` prints the base point P0 and each target's (u, v), the
    // class [D - deg u·P0] on the input model. A run with another seed (so
    // another working model and default P0) recovers the planted logarithm
    // once it is given the same base point.
    let pair = target_arg;
    let curve = [
        "--model",
        "plane-quartic",
        "--field",
        "103",
        "--quartic",
        "9,78,59,29,73,97,20,49,7,64,96,15,8,43,27",
    ];
    let mut args = vec!["instance"];
    args.extend_from_slice(&curve);
    let (code, inst) = hec(&args);
    assert_eq!(code, Some(0), "{inst:#}");
    let bp = inst["shape"]["base_point"]["arg"]
        .as_str()
        .unwrap()
        .to_string();
    let d1 = pair(&inst["instance"]["d1"]);
    let d2 = pair(&inst["instance"]["d2"]);
    for seed in ["1", "9"] {
        let mut args = vec![
            "run",
            "--seed",
            seed,
            "--d1",
            &d1,
            "--d2",
            &d2,
            "--base-point",
            &bp,
        ];
        args.extend_from_slice(&curve);
        let (code, v) = hec(&args);
        assert_eq!(code, Some(0), "seed {seed}: {v:#}");
        assert_eq!(v["index_calculus"]["verified"], true, "{v:#}");
        assert!(v["instance"]["planted_k"].is_null());
        assert_eq!(v["shape"]["base_point"]["arg"], bp.as_str());
        assert_eq!(
            v["index_calculus"]["recovered"], inst["instance"]["planted_k"],
            "seed {seed}"
        );
    }
    // The Klein quartic over F_23 (its default base point (1:0:0) lies on the
    // input line Z = 0), solved by Pohlig-Hellman, and a random curve.
    for (instance, run) in [
        (
            &[
                "--model",
                "plane-quartic",
                "--field",
                "23",
                "--quartic",
                "0,1,0,0,0,0,0,0,0,1,0,1,0,0,0",
                "--subgroup",
                "full",
            ][..],
            6usize,
        ),
        (
            &[
                "--model",
                "plane-quartic",
                "--field",
                "31",
                "--n-bits",
                "8,20",
            ][..],
            6,
        ),
    ] {
        let mut args = vec!["instance"];
        args.extend_from_slice(instance);
        let (code, inst) = hec(&args);
        assert_eq!(code, Some(0), "{inst:#}");
        let bp = inst["shape"]["base_point"]["arg"]
            .as_str()
            .unwrap()
            .to_string();
        let d1 = pair(&inst["instance"]["d1"]);
        let d2 = pair(&inst["instance"]["d2"]);
        // --subgroup full plants its own target, so the run leaves it out.
        let mut args = vec!["run", "--d1", &d1, "--d2", &d2, "--base-point", &bp];
        args.extend_from_slice(&instance[..run]);
        let (code, v) = hec(&args);
        assert_eq!(code, Some(0), "{instance:?}: {v:#}");
        assert_eq!(v["index_calculus"]["verified"], true, "{v:#}");
        assert_eq!(
            v["index_calculus"]["recovered"], inst["instance"]["planted_k"],
            "{instance:?}"
        );
    }
    // A pair off the curve, a base point off the curve, and --base-point on
    // another model are usage errors.
    for bad in [
        &["run", "--d1", "0,1:5", "--d2", &d2][..],
        &["run", "--d1", &d1, "--d2", &d2, "--base-point", "1:1:1:1"][..],
    ] {
        let mut args = bad.to_vec();
        args.extend_from_slice(&curve);
        let (code, v) = hec(&args);
        assert_eq!(code, Some(2), "{bad:?}: {v:#}");
    }
    let (code, v) = hec(&["run", "--genus", "2", "--base-point", "1:2"]);
    assert_eq!(code, Some(2), "{v:#}");
}

/// `(u, v)` of a target as `--d1`/`--d2` take it (wide fields print their
/// coefficients as strings).
fn target_arg(d: &Value) -> String {
    let c = |a: &Value| {
        a.as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_str().map_or_else(|| x.to_string(), String::from))
            .collect::<Vec<_>>()
            .join(",")
    };
    assert!(d["mumford"].is_object(), "no (u, v): {d:#}");
    format!("{}:{}", c(&d["mumford"]["u"]), c(&d["mumford"]["v"]))
}

#[test]
fn superelliptic_n2_shapes_run_on_the_hyperelliptic_engine() {
    // Genus 8's only superelliptic shape is y^17 = x^2 + a (Jacobi sums by
    // default): on the ideal engine (17 x 17 Hermite forms) its index
    // calculus was refused at a predicted 7.6 days; it runs on X^2 = Y^17 - a.
    let (code, v) = hec(&[
        "run",
        "--model",
        "superelliptic",
        "--genus",
        "8",
        "--n-bits",
        "12,20",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    assert_eq!(v["shape"]["m"], 17, "{v:#}");
    assert!(v["shape"]["engine"].is_string(), "{v:#}");
    // A random y^11 = x^2 + b x + c: `instance` prints the targets on the
    // hyperelliptic model, as (u(Y), v(Y)), and `run` takes them back.
    let curve = [
        "--model",
        "superelliptic",
        "--genus",
        "5",
        "--field",
        "13",
        "--seed",
        "4",
    ];
    let mut args = vec!["instance", "--n-bits", "10,20"];
    args.extend_from_slice(&curve);
    let (code, inst) = hec(&args);
    assert_eq!(code, Some(0), "{inst:#}");
    let d1 = target_arg(&inst["instance"]["d1"]);
    let d2 = target_arg(&inst["instance"]["d2"]);
    let mut args = vec!["run", "--n-bits", "10,20", "--d1", &d1, "--d2", &d2];
    args.extend_from_slice(&curve);
    let (code, v) = hec(&args);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["index_calculus"]["verified"], true, "{v:#}");
    assert_eq!(
        v["index_calculus"]["recovered"], inst["instance"]["planted_k"],
        "{v:#}"
    );
}

#[test]
fn supplied_targets_with_a_relation_lattice_order() {
    // With --order-from lattice no group order is known before relations
    // are collected. Supplied targets are held, checked against the
    // lattice's multiple h of the exponent of <FB> (h·D1 = 0, N = ord D1,
    // N·D2 = 0), then solved; Pohlig-Hellman when N is composite.
    let g2 = [
        "--p",
        "211",
        "--f",
        "1,1,2,3,0,1",
        "--order-from",
        "lattice",
    ];
    let mut args = vec!["run"];
    args.extend_from_slice(&g2);
    let (code, planted) = hec(&args);
    assert_eq!(code, Some(0), "{planted:#}");
    solved(&planted);
    let d1 = target_arg(&planted["instance"]["d1"]);
    let d2 = target_arg(&planted["instance"]["d2"]);
    // `instance` checks the pairs on the curve and prints them, with no N.
    let mut args = vec!["instance", "--d1", &d1, "--d2", &d2];
    args.extend_from_slice(&g2);
    let (code, inst) = hec(&args);
    assert_eq!(code, Some(0), "{inst:#}");
    assert_eq!(inst["status"], "stopped", "{inst:#}");
    assert!(inst["instance"]["n"].is_null(), "{inst:#}");
    assert_eq!(target_arg(&inst["instance"]["d1"]), d1);
    // Index calculus, and rho alone, each after the lattice.
    for (cmd, method) in [("run", "index_calculus"), ("rho", "rho")] {
        let mut args = vec![cmd, "--d1", &d1, "--d2", &d2, "--seed", "3"];
        args.extend_from_slice(&g2);
        let (code, v) = hec(&args);
        assert_eq!(code, Some(0), "{cmd}: {v:#}");
        assert_eq!(v["status"], "complete", "{cmd}: {v:#}");
        assert_eq!(v[method]["verified"], true, "{cmd}: {v:#}");
        assert!(v["instance"]["planted_k"].is_null());
        assert_eq!(v["group"]["n"], planted["group"]["n"], "{cmd}: {v:#}");
        assert!(
            v["group"]["order_source"]
                .as_str()
                .is_some_and(|s| s.starts_with("relation lattice")),
            "{v:#}"
        );
        assert_eq!(
            v[method]["recovered"], planted["instance"]["planted_k"],
            "{cmd}"
        );
    }
    // D1 of composite order (the full order, planted against the counted
    // #Jac), then solved with only the lattice's h: Pohlig-Hellman.
    let (code, full) = hec(&[
        "instance",
        "--p",
        "211",
        "--f",
        "1,1,2,3,0,1",
        "--subgroup",
        "full",
    ]);
    assert_eq!(code, Some(0), "{full:#}");
    let f1 = target_arg(&full["instance"]["d1"]);
    let f2 = target_arg(&full["instance"]["d2"]);
    let mut args = vec!["run", "--d1", &f1, "--d2", &f2];
    args.extend_from_slice(&g2);
    let (code, v) = hec(&args);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["status"], "complete", "{v:#}");
    assert!(v["pohlig_hellman"]["subproblems"].is_array(), "{v:#}");
    assert!(v["group"]["order_phase"].is_object(), "{v:#}");
    assert_eq!(v["group"]["n"], full["instance"]["n"], "{v:#}");
    assert_eq!(
        v["index_calculus"]["recovered"],
        full["instance"]["planted_k"]
    );
    // A random C3,4 curve: a run redraws (seed + i) while the subgroup is
    // below --n-bits, so the targets are read back at the report's seed.
    let c34 = [
        "--model",
        "c34",
        "--source",
        "random",
        "--order-from",
        "lattice",
    ];
    let mut args = vec!["run"];
    args.extend_from_slice(&c34);
    let (code, planted) = hec(&args);
    assert_eq!(code, Some(0), "{planted:#}");
    solved(&planted);
    let seed = planted["seed"].to_string();
    let d1 = target_arg(&planted["instance"]["d1"]);
    let d2 = target_arg(&planted["instance"]["d2"]);
    let mut args = vec![
        "run",
        "--seed",
        &seed,
        "--run-seed",
        "7",
        "--d1",
        &d1,
        "--d2",
        &d2,
    ];
    args.extend_from_slice(&c34);
    let (code, v) = hec(&args);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["index_calculus"]["verified"], true, "{v:#}");
    assert_eq!(
        v["index_calculus"]["recovered"],
        planted["instance"]["planted_k"]
    );
    // A plane quartic: the targets and base point of a lattice run, read
    // back by a run at another seed (another working model).
    let pq = [
        "--model",
        "plane-quartic",
        "--field",
        "103",
        "--quartic",
        "9,78,59,29,73,97,20,49,7,64,96,15,8,43,27",
        "--order-from",
        "lattice",
    ];
    let mut args = vec!["run"];
    args.extend_from_slice(&pq);
    let (code, planted) = hec(&args);
    assert_eq!(code, Some(0), "{planted:#}");
    solved(&planted);
    let bp = planted["shape"]["base_point"]["arg"]
        .as_str()
        .unwrap()
        .to_string();
    let d1 = target_arg(&planted["instance"]["d1"]);
    let d2 = target_arg(&planted["instance"]["d2"]);
    let mut args = vec![
        "run",
        "--seed",
        "9",
        "--d1",
        &d1,
        "--d2",
        &d2,
        "--base-point",
        &bp,
    ];
    args.extend_from_slice(&pq);
    let (code, v) = hec(&args);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["index_calculus"]["verified"], true, "{v:#}");
    assert_eq!(
        v["index_calculus"]["recovered"],
        planted["instance"]["planted_k"]
    );
}

#[test]
fn supplied_targets_on_every_source_and_verify() {
    // instance -> its targets (and base point) as --d1/--d2.
    let targets = |args: &[&str]| -> (Value, Vec<String>) {
        let mut a = vec!["instance"];
        a.extend_from_slice(args);
        let (code, inst) = hec(&a);
        assert_eq!(code, Some(0), "{inst:#}");
        let mut t = vec![
            "--d1".to_string(),
            target_arg(&inst["instance"]["d1"]),
            "--d2".to_string(),
            target_arg(&inst["instance"]["d2"]),
        ];
        if let Some(bp) = inst["shape"]["base_point"]["arg"].as_str() {
            t.extend(["--base-point".to_string(), bp.to_string()]);
        }
        (inst, t)
    };
    let with = |cmd: &str, args: &[&str], t: &[String], extra: &[&str]| -> (Option<i32>, Value) {
        let mut a = vec![cmd];
        a.extend_from_slice(args);
        a.extend(t.iter().map(String::as_str));
        a.extend_from_slice(extra);
        hec(&a)
    };
    // The default Jacobi-sum source used to ignore --d1/--d2 and solve its
    // own instance; a pair off the curve is now a usage error.
    let (code, v) = hec(&["run", "--genus", "2", "--d1", "1,1:5", "--d2", "1,1:5"]);
    assert_eq!(code, Some(2), "{v:#}");
    // Jacobi-sum genus 3: the run solves the supplied targets.
    let g3 = ["--genus", "3"];
    let (inst, t) = targets(&g3);
    let k = inst["instance"]["planted_k"].as_str().unwrap().to_string();
    let n: u64 = inst["instance"]["n"].as_str().unwrap().parse().unwrap();
    let (code, v) = with("run", &g3, &t, &[]);
    assert_eq!(code, Some(0), "{v:#}");
    assert!(v["instance"]["planted_k"].is_null(), "{v:#}");
    assert_eq!(v["index_calculus"]["recovered"], k.as_str(), "{v:#}");
    // verify: k holds, k + 1 does not (exit 1), k + N holds modulo N.
    let (code, v) = with("verify", &g3, &t, &["--k", &k]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["verified"], true, "{v:#}");
    assert_eq!(v["n"], inst["instance"]["n"]);
    let k1 = (k.parse::<u64>().unwrap() + 1).to_string();
    let (code, v) = with("verify", &g3, &t, &["--k", &k1]);
    assert_eq!(code, Some(1), "{v:#}");
    assert_eq!(v["verified"], false, "{v:#}");
    assert_eq!(v["status"], "failed");
    let kn = format!("{:#x}", k.parse::<u64>().unwrap() + n);
    let (code, v) = with("verify", &g3, &t, &["--k", &kn]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["k_mod_n"], k.as_str(), "{v:#}");
    // verify needs the targets.
    let (code, v) = hec(&["verify", "--genus", "3", "--k", "5"]);
    assert_eq!(code, Some(2), "{v:#}");
    // Supersingular over a 256-bit field: the source's prime N kills D1.
    let ss = [
        "--source",
        "supersingular",
        "--genus",
        "5",
        "--p-bits",
        "256",
        "--n-bits",
        "20,22",
    ];
    let (inst, t) = targets(&ss);
    let k = inst["instance"]["planted_k"].as_str().unwrap();
    let (code, v) = with("verify", &ss, &t, &["--k", k]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["n"], inst["instance"]["n"], "{v:#}");
    // Subfield: rho on Frobenius classes is kept for supplied targets.
    let sub = [
        "--source", "subfield", "--field", "3^61", "--genus", "2", "--n-bits", "20,24",
    ];
    let (inst, t) = targets(&sub);
    let (code, v) = with("rho", &sub, &t, &[]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(
        v["rho"]["recovered"], inst["instance"]["planted_k"],
        "{v:#}"
    );
    assert_eq!(v["rho"]["automorphism"]["frobenius_order"], 61, "{v:#}");
    // A plane quartic, at its base point, and a relation-lattice curve
    // (no N before relations: the equation alone).
    let pq = [
        "--model",
        "plane-quartic",
        "--field",
        "103",
        "--quartic",
        "9,78,59,29,73,97,20,49,7,64,96,15,8,43,27",
    ];
    let (inst, t) = targets(&pq);
    let k = inst["instance"]["planted_k"].as_str().unwrap();
    let (code, v) = with("verify", &pq, &t, &["--k", k]);
    assert_eq!(code, Some(0), "{v:#}");
    let lattice = [
        "--p",
        "211",
        "--f",
        "1,1,2,3,0,1",
        "--order-from",
        "lattice",
    ];
    let t: Vec<String> = ["--d1", "35,201,1:19,156", "--d2", "134,35,1:11,12"]
        .map(String::from)
        .to_vec();
    let (code, v) = with("verify", &lattice, &t, &["--k", "3"]);
    assert_eq!(code, Some(0), "{v:#}");
    assert!(v["n"].is_null(), "{v:#}");
    let (code, _) = with("verify", &lattice, &t, &["--k", "4"]);
    assert_eq!(code, Some(1));
}

#[test]
fn full_subgroup_on_relation_lattice_curves() {
    // The order comes from the relation lattice: the run draws D1 inside
    // the subgroup the factor base generates, at its full order N (from
    // h), and solves it by Pohlig-Hellman.
    let g2 = [
        "--p",
        "211",
        "--f",
        "1,1,2,3,0,1",
        "--order-from",
        "lattice",
        "--subgroup",
        "full",
    ];
    for cmd in ["run", "rho"] {
        let mut args = vec![cmd];
        args.extend_from_slice(&g2);
        let (code, v) = hec(&args);
        assert_eq!(code, Some(0), "{cmd}: {v:#}");
        assert_eq!(v["status"], "complete", "{v:#}");
        let method = if cmd == "run" {
            "index_calculus"
        } else {
            "rho"
        };
        assert_eq!(v[method]["via"], "pohlig-hellman", "{v:#}");
        assert_eq!(v[method]["matches_planted"], true, "{v:#}");
        assert!(v["group"]["order_phase"].is_object(), "{v:#}");
        assert!(
            v["group"]["factorization"].as_array().unwrap().len() >= 2,
            "{v:#}"
        );
    }
    let mut args = vec!["instance"];
    args.extend_from_slice(&g2);
    let (code, v) = hec(&args);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["status"], "stopped", "{v:#}");
    assert!(
        v["note"].as_str().unwrap().contains("--subgroup full"),
        "{v:#}"
    );
    // A random Picard curve: the run's targets (which print as --d1/--d2
    // pairs) go back into a run without the logarithm, at the report's seed.
    let picard = [
        "--model",
        "picard",
        "--field",
        "103",
        "--order-from",
        "lattice",
    ];
    let mut args = vec!["run", "--subgroup", "full"];
    args.extend_from_slice(&picard);
    let (code, v) = hec(&args);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["index_calculus"]["matches_planted"], true, "{v:#}");
    let seed = v["seed"].to_string();
    let d1 = target_arg(&v["instance"]["d1"]);
    let d2 = target_arg(&v["instance"]["d2"]);
    let mut args = vec!["run", "--seed", &seed, "--d1", &d1, "--d2", &d2];
    args.extend_from_slice(&picard);
    let (code, w) = hec(&args);
    assert_eq!(code, Some(0), "{w:#}");
    assert_eq!(w["instance"]["planted_k"], Value::Null);
    assert_eq!(w["group"]["n"], v["group"]["n"], "{w:#}");
    assert_eq!(
        w["index_calculus"]["recovered"], v["instance"]["planted_k"],
        "{w:#}"
    );
    // Over the C3,4 counting cap, --order-from count falls back to the
    // lattice, which --subgroup full now accepts.
    let (code, v) = hec(&[
        "run",
        "--model",
        "c34",
        "--field",
        "47",
        "--c34",
        "0:0:5,0,0,0,1",
        "--order-from",
        "count",
        "--subgroup",
        "full",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["index_calculus"]["matches_planted"], true, "{v:#}");
}

#[test]
fn supersingular_plane_quartics_in_the_forms_and_c34_engines() {
    // The Picard curve y^3 = x^4 + a, p = 11 mod 12, is supersingular with
    // #Jac = (p + 1)^3. The forms engine's own point count agrees on the
    // plane quartic Y^3 Z = X^4 + a Z^4 at small p.
    for (p, a) in [(23u64, 2u64), (47, 5)] {
        let q = format!("{},0,0,0,0,0,0,0,0,0,0,1,0,0,{}", p - 1, p - a);
        let (code, v) = hec(&[
            "instance",
            "--model",
            "plane-quartic",
            "--field",
            &p.to_string(),
            "--quartic",
            &q,
            "--order-from",
            "count",
            "--subgroup",
            "full",
        ]);
        assert_eq!(code, Some(0), "{v:#}");
        assert_eq!(v["order"], ((p + 1).pow(3)).to_string(), "p = {p}: {v:#}");
    }
    // Index calculus at p = 563 (N = 47, N^3 | #Jac) in both engines.
    for model in ["plane-quartic", "c34"] {
        let (code, v) = hec(&[
            "run",
            "--model",
            model,
            "--source",
            "supersingular",
            "--p",
            "563",
            "--n-bits",
            "4,12",
        ]);
        assert_eq!(code, Some(0), "{model}: {v:#}");
        solved(&v);
        assert_eq!(v["group"]["order"], (564u64.pow(3)).to_string(), "{v:#}");
    }
    // Rho over a 64-bit field, with the instance's targets and base point
    // read back by a run.
    let ss = [
        "--model",
        "plane-quartic",
        "--source",
        "supersingular",
        "--p-bits",
        "64",
        "--n-bits",
        "16,20",
    ];
    let mut args = vec!["instance"];
    args.extend_from_slice(&ss);
    let (code, inst) = hec(&args);
    assert_eq!(code, Some(0), "{inst:#}");
    assert_eq!(inst["shape"]["source"], "supersingular");
    let bp = inst["shape"]["base_point"]["arg"]
        .as_str()
        .unwrap()
        .to_string();
    let d1 = target_arg(&inst["instance"]["d1"]);
    let d2 = target_arg(&inst["instance"]["d2"]);
    let mut args = vec!["rho", "--base-point", &bp, "--d1", &d1, "--d2", &d2];
    args.extend_from_slice(&ss);
    let (code, v) = hec(&args);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["rho"]["verified"], true, "{v:#}");
    assert_eq!(v["rho"]["recovered"], inst["instance"]["planted_k"]);
    // An extension field is refused, not read as its prime (it was run
    // over F_11 before).
    for model in ["plane-quartic", "picard", "hyperelliptic"] {
        let (code, v) = hec(&[
            "instance",
            "--model",
            model,
            "--genus",
            "3",
            "--source",
            "supersingular",
            "--field",
            "11^3",
        ]);
        assert_eq!(code, Some(2), "{model}: {v:#}");
    }
}

#[test]
fn reduced_factor_base_with_double_large_primes() {
    let (code, v) = hec(&[
        "run",
        "--genus",
        "3",
        "--n-bits",
        "24,40",
        "--bound",
        "1",
        "--fb-limit",
        "150",
        "--large-primes",
        "2",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    assert_eq!(v["factor_base"]["size"], 150);
    assert!(v["large_primes"]["columns"].as_u64().unwrap() > 0);
    // Relations with two large places were kept.
    assert!(v["large_primes"]["accepted_by_count"][2].as_u64().unwrap() > 0);
}

#[test]
fn folded_point_decomposition_solves_the_same_instance_and_the_rho_model_runs_alone() {
    // The hyperelliptic ± fold keeps one column per conjugate pair of places and solves
    // the same instance; the rho cost model alone runs no walk and exits 0.
    let instance = [
        "--genus",
        "3",
        "--source",
        "jacobi",
        "--n-bits",
        "28,56",
        "--seed",
        "1",
        "--no-fold",
        "--force",
    ];
    let decomposition = [
        "run",
        "--relations",
        "decomposition",
        "--decomp-fb-alpha",
        "0.75",
        "--large-primes",
        "2",
    ];
    let plain: Vec<&str> = decomposition.iter().chain(&instance).copied().collect();
    let folded: Vec<&str> = decomposition
        .iter()
        .copied()
        .chain(["--decomp-fold"])
        .chain(instance.iter().copied())
        .collect();
    let (code, u) = hec(&plain);
    assert_eq!(code, Some(0), "{u:#}");
    solved(&u);
    let (code, f) = hec(&folded);
    assert_eq!(code, Some(0), "{f:#}");
    solved(&f);
    assert_eq!(u["decomposition"]["fold"], false, "{u:#}");
    assert_eq!(f["decomposition"]["fold"], true, "{f:#}");
    // Same instance, same planted logarithm, same recovered logarithm.
    assert_eq!(u["group"]["n"], f["group"]["n"]);
    assert_eq!(u["instance"]["planted_k"], f["instance"]["planted_k"]);
    assert_eq!(
        f["index_calculus"]["recovered"],
        u["index_calculus"]["recovered"]
    );
    // One column per conjugate pair: about half the places of the unfolded base.
    let full = f["decomposition"]["factor_base_full"].as_u64().unwrap();
    let unfolded = f["decomposition"]["factor_base_unfolded_places"]
        .as_u64()
        .unwrap();
    assert_eq!(unfolded, u["decomposition"]["factor_base_full"].as_u64().unwrap());
    assert!(full < unfolded && 2 * full >= unfolded, "{full} vs {unfolded}");

    let mut rho = vec!["rho", "--rho-predict-only"];
    rho.extend_from_slice(&instance);
    let (code, r) = hec(&rho);
    assert_eq!(code, Some(0), "{r:#}");
    assert_eq!(r["status"], "predicted", "{r:#}");
    assert_eq!(r["rho"]["predict_only"], true);
    assert!(r["rho"]["prediction"]["expected_group_ops"].as_f64().unwrap() > 0.0);
    assert!(r["field_ops"]["c_j"]["add_mul"].as_f64().unwrap() > 0.0);
    assert!(r["rho"].get("verified").is_none(), "{r:#}");
}

#[test]
fn a_supplied_target_is_solved_without_its_logarithm() {
    let (code, inst) = hec(&["instance", "--p", "1009", "--f", "1,1,2,3,0,1"]);
    assert_eq!(code, Some(0));
    let mumford = |d: &Value| {
        let c = |a: &Value| {
            a.as_array()
                .unwrap()
                .iter()
                .map(|x| x.to_string())
                .collect::<Vec<_>>()
                .join(",")
        };
        format!("{}:{}", c(&d["mumford"]["u"]), c(&d["mumford"]["v"]))
    };
    let d1 = mumford(&inst["instance"]["d1"]);
    let d2 = mumford(&inst["instance"]["d2"]);
    let (code, v) = hec(&[
        "run",
        "--p",
        "1009",
        "--f",
        "1,1,2,3,0,1",
        "--d1",
        &d1,
        "--d2",
        &d2,
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["index_calculus"]["verified"], true);
    assert!(v["instance"]["planted_k"].is_null());
    assert_eq!(
        v["index_calculus"]["recovered"],
        inst["instance"]["planted_k"]
    );
    // A pair that is not a divisor of the curve is a usage error.
    let (code, v) = hec(&[
        "run",
        "--p",
        "1009",
        "--f",
        "1,1,2,3,0,1",
        "--d1",
        "1,1:5",
        "--d2",
        &d2,
    ]);
    assert_eq!(code, Some(2), "{v:#}");
}

fn bits_of(v: &Value) -> u64 {
    let text = match v {
        Value::String(s) => s.clone(),
        other => other.to_string(),
    };
    num_bigint::BigUint::parse_bytes(text.as_bytes(), 10)
        .unwrap_or_else(|| panic!("not an integer: {v}"))
        .bits()
}

/// A prime subgroup above 2^64: the sparse solve runs modulo a 65-bit N.
#[test]
fn index_calculus_modulo_a_subgroup_above_2p64() {
    let (code, v) = hec(&["run", "--genus", "6", "--n-bits", "64,160"]);
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    let bits = v["group"]["n_bits"].as_u64().unwrap();
    assert!(bits > 64, "{bits}");
    assert_eq!(v["linear_algebra"]["stats"]["modulus_bits"], bits);
}

/// Supersingular closed-form orders over 64-, 128- and 256-bit fields:
/// rho finishes on a small N, inspect plants a 240-bit N, and index
/// calculus runs where p is small enough.
#[test]
fn supersingular_instances_from_64_to_256_bit_fields() {
    for args in [
        ["--genus", "2", "--p-bits", "128", "--n-bits", "24,28"],
        ["--genus", "5", "--p-bits", "256", "--n-bits", "20,22"],
        [
            "--model",
            "quartic-y4",
            "--p-bits",
            "64",
            "--n-bits",
            "14,16",
        ],
    ] {
        let mut a = vec!["rho", "--source", "supersingular"];
        a.extend(args);
        let (code, v) = hec(&a);
        assert_eq!(code, Some(0), "{args:?}: {v:#}");
        assert_eq!(v["status"], "complete", "{v:#}");
        assert_eq!(v["rho"]["verified"], true, "{v:#}");
        assert!(v["index_calculus"].is_null());
        assert_eq!(bits_of(&v["shape"]["p"]), args[3].parse::<u64>().unwrap());
        assert!(
            v["rho"]["prediction"]["expected_group_ops"]
                .as_f64()
                .unwrap()
                > 1.0
        );
    }
    // Genus 30 over a 256-bit field also works but takes minutes (each
    // group operation on its 7654-bit order costs milliseconds).
    for (args, p_bits, n_bits) in [
        (
            [
                "--model", "picard", "--p-bits", "128", "--n-bits", "100,112",
            ],
            128,
            112,
        ),
        (
            ["--genus", "8", "--p-bits", "256", "--n-bits", "200,240"],
            256,
            240,
        ),
    ] {
        let mut a = vec!["inspect", "--source", "supersingular"];
        a.extend(args);
        let (code, v) = hec(&a);
        assert_eq!(code, Some(0), "{args:?}: {v:#}");
        assert_eq!(bits_of(&v["shape"]["p"]), p_bits);
        assert_eq!(v["subgroup"]["n_bits"], n_bits);
        assert!(v["order_source"].as_str().unwrap().contains("closed form"));
        // About N^(1/2) group operations.
        let log2_ops = v["rho"]["log2_expected_group_ops"].as_f64().unwrap();
        assert!((log2_ops - n_bits as f64 / 2.0).abs() < 2.0, "{log2_ops}");
    }
    for args in [
        ["--genus", "2", "--p-bits", "13", "--n-bits", "12,25"],
        ["--model", "picard", "--p-bits", "12", "--n-bits", "8,13"],
    ] {
        let mut a = vec!["run", "--source", "supersingular", "--rho"];
        a.extend(args);
        let (code, v) = hec(&a);
        assert_eq!(code, Some(0), "{args:?}: {v:#}");
        solved(&v);
        assert_eq!(v["rho"]["verified"], true);
    }
    // Outside the closed form: 2g + 1 = 9 is not prime.
    let (code, v) = hec(&["inspect", "--source", "supersingular", "--genus", "4"]);
    assert_eq!(code, Some(2), "{v:#}");
}

/// Runs that cannot finish are refused up front with their predicted cost;
/// --force overrides the rho limit.
#[test]
fn infeasible_runs_are_refused_with_their_predicted_cost() {
    let refused = |args: &[&str], want: &str| {
        let (code, v) = hec(args);
        // Exit 1: a run error, not a usage error (2).
        assert_eq!(code, Some(1), "{args:?}: {v:#}");
        let msg = v["message"].as_str().unwrap();
        assert!(msg.starts_with("refused:"), "{msg}");
        assert!(msg.contains(want), "{msg}");
    };
    refused(
        &[
            "run",
            "--source",
            "supersingular",
            "--genus",
            "2",
            "--p-bits",
            "128",
            "--n-bits",
            "24,28",
        ],
        "smallest factor base",
    );
    refused(
        &[
            "rho",
            "--source",
            "supersingular",
            "--genus",
            "3",
            "--p-bits",
            "128",
            "--n-bits",
            "90,100",
        ],
        "group operations",
    );
    refused(
        &[
            "run",
            "--source",
            "supersingular",
            "--genus",
            "2",
            "--p-bits",
            "64",
            "--n-bits",
            "30,40",
            "--bound",
            "1",
        ],
        "monic polynomials",
    );
    let small = [
        "rho",
        "--source",
        "supersingular",
        "--genus",
        "2",
        "--p-bits",
        "80",
        "--n-bits",
        "20,22",
        "--max-seconds",
        "0.000001",
    ];
    refused(&small, "--max-seconds");
    let mut forced = small.to_vec();
    forced.push("--force");
    let (code, v) = hec(&forced);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["rho"]["verified"], true);
    assert_eq!(v["rho"]["prediction"]["forced"], true);
}

/// Characteristic 2 and extension fields: random and custom curves over
/// F_{2^k} and F_{3^4} solved by index calculus and rho; the subfield
/// source over F_{2^127}, F_{2^61} (Picard) and F_{7^5} (y^4 = x^3 + a)
/// solved by rho, with a 200+-bit N planted over F_{2^127}.
#[test]
fn characteristic_two_and_extension_fields() {
    for args in [
        vec!["--source", "random", "--genus", "2", "--field", "2^7"],
        vec!["--source", "random", "--genus", "3", "--field", "2^5"],
        vec!["--source", "random", "--genus", "2", "--field", "3^4"],
        vec!["--source", "random", "--model", "picard", "--field", "2^5"],
        vec!["--field", "2^7", "--f", "1,0,0,1,0,1", "--h", "0,1,1"],
    ] {
        let mut a = vec!["run", "--rho"];
        a.extend(args.iter().copied());
        let (code, v) = hec(&a);
        assert_eq!(code, Some(0), "{args:?}: {v:#}");
        solved(&v);
        assert_eq!(v["rho"]["verified"], true, "{args:?}");
        assert!(v["shape"]["ext_degree"].as_u64().unwrap() >= 2);
        assert!(v["group"]["order_source"]
            .as_str()
            .unwrap()
            .contains("point counting"));
    }
    // Characteristic 2 needs h.
    let (code, v) = hec(&["run", "--field", "2^7", "--f", "1,0,0,1,0,1"]);
    assert_ne!(code, Some(0), "{v:#}");
    assert!(v["message"].as_str().unwrap().contains("h nonzero"));
    for args in [
        vec!["--genus", "2", "--field", "2^127", "--n-bits", "20,32"],
        vec!["--model", "picard", "--field", "2^61", "--n-bits", "16,24"],
        vec![
            "--model",
            "quartic-y4",
            "--field",
            "7^5",
            "--n-bits",
            "12,20",
        ],
    ] {
        let mut a = vec!["rho", "--source", "subfield"];
        a.extend(args.iter().copied());
        let (code, v) = hec(&a);
        assert_eq!(code, Some(0), "{args:?}: {v:#}");
        assert_eq!(v["rho"]["verified"], true, "{args:?}: {v:#}");
        assert!(v["group"]["order_source"]
            .as_str()
            .unwrap()
            .starts_with("subfield"));
    }
    let (code, v) = hec(&[
        "inspect", "--source", "subfield", "--genus", "2", "--field", "2^127", "--n-bits",
        "200,256",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert!(v["subgroup"]["n_bits"].as_u64().unwrap() >= 200);
    assert_eq!(v["shape"]["q"], "170141183460469231731687303715884105728");
    // Index calculus over F_{2^127} is refused with its predicted cost.
    let (code, v) = hec(&[
        "run", "--source", "subfield", "--genus", "2", "--field", "2^127", "--n-bits", "20,32",
    ]);
    assert_eq!(code, Some(1), "{v:#}");
    assert!(v["message"]
        .as_str()
        .unwrap()
        .starts_with("refused: index calculus over F_2^127"));
}

/// Pohlig-Hellman: a planted D1 of composite order (a 31-bit prime factor
/// by an index-calculus sub-run, the small factors by baby-step giant-step),
/// rho alone over a composite order, and a supplied target of composite
/// order.
#[test]
fn pohlig_hellman_on_composite_orders() {
    let (code, v) = hec(&[
        "run",
        "--genus",
        "3",
        "--n-bits",
        "30,40",
        "--subgroup",
        "full",
        "--rho",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["status"], "complete", "{v:#}");
    assert_eq!(v["index_calculus"]["verified"], true);
    assert_eq!(v["index_calculus"]["matches_planted"], true);
    assert_eq!(v["rho"]["matches_planted"], true);
    let subs = v["pohlig_hellman"]["subproblems"].as_array().unwrap();
    assert!(
        subs.iter().any(|s| s["solver"] == "index_calculus"),
        "{v:#}"
    );
    assert!(subs.iter().any(|s| s["solver"] == "bsgs"), "{v:#}");
    assert!(v["group"]["factorization"].as_array().unwrap().len() >= 2);
    // A sub-run's group operations are counted (they run on a copy of the
    // curve, and were missing before).
    let mut per_method = std::collections::HashMap::new();
    for s in subs {
        let here = s["group_ops_here"].as_u64().unwrap();
        if let Some(sub) = s["sub_run"]["group_ops"].as_u64() {
            assert!(sub > 0 && here >= sub, "{s:#}");
        }
        *per_method.entry(s["for"].as_str().unwrap()).or_insert(0u64) += here;
    }
    for m in ["index_calculus", "rho"] {
        assert_eq!(
            v[m]["group_ops"].as_u64(),
            per_method.get(m).copied(),
            "{m}"
        );
    }
    let total = v["group_ops_total"].as_u64().unwrap();
    assert!(total >= per_method.values().sum::<u64>(), "{v:#}");
    // Field operations: each method is the sum of its digits, a digit
    // covers its sub-run, and c_J puts both in additions.
    let f = &v["field_ops"];
    let mut fo_method = std::collections::HashMap::new();
    for s in subs {
        let here = s["field_ops_here"]["mul"].as_u64().unwrap();
        if let Some(sub) = s["sub_run"]["field_ops"]["mul"].as_u64() {
            assert!(sub > 0 && here >= sub, "{s:#}");
        }
        *fo_method.entry(s["for"].as_str().unwrap()).or_insert(0u64) += here;
    }
    for m in ["index_calculus", "rho"] {
        assert_eq!(f[m]["mul"].as_u64(), fo_method.get(m).copied(), "{m}");
        assert!(
            f[format!("{m}_in_additions")].as_f64().unwrap() > 0.0,
            "{f:#}"
        );
    }
    assert!(f["total"]["mul"].as_u64().unwrap() >= fo_method.values().sum::<u64>());
    assert!(f["c_j"]["add_mul"].as_f64().unwrap() > 0.0, "{f:#}");
    let mulmods: u64 = subs
        .iter()
        .filter_map(|s| s["sub_run"]["linear_algebra_mulmods"].as_u64())
        .sum();
    assert!(mulmods > 0, "{v:#}");
    assert_eq!(
        v["index_calculus"]["linear_algebra_mulmods"].as_u64(),
        Some(mulmods)
    );

    let (code, v) = hec(&[
        "rho",
        "--source",
        "random",
        "--genus",
        "3",
        "--p",
        "101",
        "--subgroup",
        "full",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["rho"]["matches_planted"], true, "{v:#}");

    let (code, inst) = hec(&[
        "instance",
        "--p",
        "1009",
        "--f",
        "1,1,2,3,0,1",
        "--subgroup",
        "full",
    ]);
    assert_eq!(code, Some(0));
    let n = inst["instance"]["n"]
        .as_str()
        .unwrap()
        .parse::<u64>()
        .unwrap();
    assert!(
        !(2..n).take_while(|d| d * d <= n).all(|d| n % d != 0) || n < 4,
        "composite N = {n}"
    );
    let mumford = |d: &Value| {
        let c = |a: &Value| {
            a.as_array()
                .unwrap()
                .iter()
                .map(|x| x.to_string())
                .collect::<Vec<_>>()
                .join(",")
        };
        format!("{}:{}", c(&d["mumford"]["u"]), c(&d["mumford"]["v"]))
    };
    let (d1, d2) = (
        mumford(&inst["instance"]["d1"]),
        mumford(&inst["instance"]["d2"]),
    );
    let (code, v) = hec(&[
        "run",
        "--p",
        "1009",
        "--f",
        "1,1,2,3,0,1",
        "--d1",
        &d1,
        "--d2",
        &d2,
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["index_calculus"]["verified"], true);
    assert_eq!(
        v["index_calculus"]["recovered"],
        inst["instance"]["planted_k"]
    );
}

/// Rho on Frobenius classes for a subfield curve (genus 2 over F_{2^31}):
/// verified, with far fewer group operations than the plain negation walk
/// on the same instance and run seed.
#[test]
fn frobenius_classes_cut_rho_operations() {
    let base = [
        "rho",
        "--source",
        "subfield",
        "--genus",
        "2",
        "--field",
        "2^31",
        "--n-bits",
        "30,40",
        "--run-seed",
        "1",
    ];
    let (code, fast) = hec(&base);
    assert_eq!(code, Some(0), "{fast:#}");
    assert_eq!(fast["rho"]["verified"], true);
    assert_eq!(fast["rho"]["automorphism"]["frobenius_order"], 31);
    let mut plain_args = base.to_vec();
    plain_args.push("--no-frobenius");
    let (code, plain) = hec(&plain_args);
    assert_eq!(code, Some(0), "{plain:#}");
    assert_eq!(plain["rho"]["verified"], true);
    assert!(plain["rho"]["automorphism"].is_null());
    let (f, p) = (
        fast["rho"]["walk_group_ops"].as_u64().unwrap(),
        plain["rho"]["walk_group_ops"].as_u64().unwrap(),
    );
    assert!(3 * f < p, "Frobenius walk {f} ops vs plain {p}");
}

/// Jacobi-sum curves at large p: #Jac from the Jacobi sums recovered by
/// lattice reduction (cm_jacobi), checked by h·R = 0; rho over a 128-bit
/// field and a 200+-bit N planted over a 120-bit field.
#[test]
fn jacobi_sum_orders_at_large_p() {
    let (code, v) = hec(&[
        "rho", "--source", "jacobi", "--genus", "2", "--p-bits", "128", "--n-bits", "20,32",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["rho"]["verified"], true);
    assert!(v["group"]["order_source"]
        .as_str()
        .unwrap()
        .contains("Stickelberger"));
    assert_eq!(bits_of(&v["shape"]["p"]), 128);
    let (code, v) = hec(&[
        "inspect", "--source", "jacobi", "--genus", "2", "--p-bits", "120", "--n-bits", "200,240",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert!(v["subgroup"]["n_bits"].as_u64().unwrap() >= 200);
}

/// General plane quartics with a rational hyperflex (c34 model): Diem line
/// relations through two factor-base places with the residual of degree
/// g - 1 = 2, index calculus and rho verified; a custom curve; the subfield
/// source over F_{2^61}.
#[test]
fn c34_quartics_with_a_rational_hyperflex() {
    let (code, v) = hec(&[
        "run", "--model", "c34", "--source", "random", "--p", "101", "--rho",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    assert_eq!(v["rho"]["verified"], true);
    assert_eq!(v["plan"]["relation_source"], "lines");
    let lines = &v["relations"]["lines"];
    let rate = lines["smooth"].as_f64().unwrap() / lines["trials"].as_f64().unwrap();
    assert!(rate > 0.3, "line split rate {rate}");
    assert_eq!(v["shape"]["line_residual_degree"], 2);
    let (code, v) = hec(&[
        "run",
        "--model",
        "c34",
        "--p",
        "31",
        "--c34",
        "1,2:3,0,1:5,1,0,2,1",
        "--n-bits",
        "8,20",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    let (code, v) = hec(&[
        "rho", "--model", "c34", "--source", "subfield", "--field", "2^61", "--n-bits", "16,24",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["rho"]["verified"], true);
}

/// Any smooth plane quartic `F(X, Y, Z) = 0`, no hyperflex needed: line
/// relations with residual degree 2 and the hyperplane class as one extra
/// column, the group order from point counts or from the relation lattice,
/// the Klein quartic (no hyperflex) as a custom curve solved by
/// Pohlig-Hellman, characteristic 2, and the subfield source with Frobenius
/// classes in rho.
#[test]
fn general_plane_quartics_without_a_hyperflex() {
    // Counted order, lines, rho.
    let (code, v) = hec(&[
        "run",
        "--model",
        "plane-quartic",
        "--field",
        "31",
        "--n-bits",
        "8,20",
        "--rho",
        "--relations",
        "lines",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    assert_eq!(v["rho"]["verified"], true);
    assert_eq!(v["plan"]["relation_source"], "lines");
    assert_eq!(v["shape"]["line_residual_degree"], 2);
    assert_eq!(v["shape"]["plane_quartic"], true);
    // q = 103 is above the counting cap: by default the order comes from
    // baby-step giant-step in the Hasse-Weil interval narrowed by the
    // counts over F_q and F_{q^2}; --order-from lattice takes it from the
    // relation lattice instead.
    let (code, v) = hec(&["run", "--model", "quartic", "--seed", "5"]);
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    assert!(
        v["group"]["order_source"]
            .as_str()
            .is_some_and(|s| s.starts_with("baby-step giant-step")),
        "{v:#}"
    );
    // Inside the Hasse-Weil interval [(sqrt q - 1)^6, (sqrt q + 1)^6]; the
    // exact value is cross-checked on a fixed curve below.
    let order: f64 = v["group"]["order"].as_str().unwrap().parse().unwrap();
    let sq = 103f64.sqrt();
    assert!(
        ((sq - 1.0).powi(6)..=(sq + 1.0).powi(6)).contains(&order),
        "{v:#}"
    );
    let (code, v) = hec(&[
        "run",
        "--model",
        "quartic",
        "--seed",
        "5",
        "--order-from",
        "lattice",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    assert!(
        v["group"]["order_source"]
            .as_str()
            .is_some_and(|s| s.contains("lattice")),
        "{v:#}"
    );
    // A fixed custom quartic over F_103: the lattice and BSGS agree.
    let seed5 = "9,78,59,29,73,97,20,49,7,64,96,15,8,43,27";
    for method in ["bsgs", "lattice"] {
        let (code, v) = hec(&[
            "run",
            "--model",
            "plane-quartic",
            "--field",
            "103",
            "--quartic",
            seed5,
            "--order-from",
            method,
        ]);
        assert_eq!(code, Some(0), "{v:#}");
        solved(&v);
        assert_eq!(v["group"]["order"], "1052631", "{method}: {v:#}");
    }
    // The Klein quartic X^3 Y + Y^3 Z + Z^3 X over F_23 (#Jac = 2^4 7 109).
    let (code, v) = hec(&[
        "run",
        "--model",
        "plane-quartic",
        "--field",
        "23",
        "--quartic",
        "0,1,0,0,0,0,0,0,0,1,0,1,0,0,0",
        "--subgroup",
        "full",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["status"], "complete", "{v:#}");
    assert_eq!(v["index_calculus"]["matches_planted"], true, "{v:#}");
    // Characteristic 2.
    let (code, v) = hec(&[
        "run",
        "--model",
        "plane-quartic",
        "--field",
        "2^5",
        "--n-bits",
        "8,20",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    // Subfield source: counted over F_5, run over F_{5^29}.
    let (code, v) = hec(&[
        "rho",
        "--model",
        "plane-quartic",
        "--source",
        "subfield",
        "--field",
        "5^29",
        "--n-bits",
        "16,24",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["rho"]["verified"], true);
    // No working model exists when 4 | n.
    let (code, v) = hec(&[
        "instance",
        "--model",
        "plane-quartic",
        "--source",
        "subfield",
        "--field",
        "3^8",
    ]);
    assert_ne!(code, Some(0), "{v:#}");
}

/// Exact `#Jac` by baby-step giant-step when full point counting is over
/// the cap: the counts over `F_{q^d}`, `d < g`, narrow the Hasse-Weil
/// interval, and the only multiple of the sampled classes' order lcm in it
/// is `#Jac`. It agrees with point counting where both run and is a divisor
/// of the relation-lattice multiple.
#[test]
fn exact_orders_by_baby_step_giant_step() {
    for genus in ["2", "3"] {
        let mut orders = Vec::new();
        for method in ["bsgs", "count"] {
            let (code, v) = hec(&[
                "run",
                "--source",
                "random",
                "--genus",
                genus,
                "--p",
                "101",
                "--n-bits",
                "8,20",
                "--order-from",
                method,
            ]);
            assert_eq!(code, Some(0), "{v:#}");
            solved(&v);
            orders.push(v["group"]["order"].as_str().unwrap().to_string());
        }
        assert_eq!(orders[0], orders[1], "genus {genus}");
    }
    // Genus 5 over F_101: counting is over the cap; the lattice gives a
    // multiple of the exponent, BSGS the exact order.
    let mut orders = Vec::new();
    for method in ["bsgs", "lattice"] {
        let (code, v) = hec(&[
            "run",
            "--source",
            "random",
            "--genus",
            "5",
            "--p",
            "101",
            "--n-bits",
            "8,20",
            "--order-from",
            method,
        ]);
        assert_eq!(code, Some(0), "{v:#}");
        solved(&v);
        orders.push(
            v["group"]["order"]
                .as_str()
                .unwrap()
                .parse::<u128>()
                .unwrap(),
        );
    }
    assert_eq!(orders[1] % orders[0], 0, "{orders:?}");
    // Genus 2 at p = 10^6 + 3 and a C3,4 quartic at p = 307, by default.
    for args in [
        &[
            "rho", "--source", "random", "--genus", "2", "--p", "1000003", "--n-bits", "8,30",
        ][..],
        &[
            "rho", "--model", "c34", "--source", "random", "--p", "307", "--n-bits", "8,30",
        ][..],
    ] {
        let (code, v) = hec(args);
        assert_eq!(code, Some(0), "{v:#}");
        assert_eq!(v["rho"]["verified"], true, "{v:#}");
        assert!(
            v["group"]["order_source"]
                .as_str()
                .is_some_and(|s| s.starts_with("baby-step giant-step")),
            "{v:#}"
        );
    }
    let (code, v) = hec(&["run", "--order-from", "foo"]);
    assert_eq!(code, Some(2), "{v:#}");
}

/// `--order-from auto` skips BSGS when the interval is predicted wider than
/// `2·q^g` (a unique order needs a class order above half the width), and
/// `--order-from bsgs` still runs it; either skips it above `2^31` predicted
/// field products; a random run reports the draws it refused and the time
/// it spent preparing (workspace goal item 31).
#[test]
fn hopeless_bsgs_is_skipped_and_refused_draws_are_reported() {
    // Genus 13 over F_3: the interval is about 10^5·q^g wide.
    let g13 = [
        "--genus", "13", "--p", "3", "--source", "random", "--seed", "1",
    ];
    let (code, v) = hec(&[&["inspect"][..], &g13[..]].concat());
    assert_eq!(code, Some(0), "{v:#}");
    let curve = v["shape"]["curve"].as_str().unwrap();
    assert!(curve.contains("BSGS skipped"), "{curve}");
    assert!(v["order_source"].is_null(), "{v:#}");
    assert!(v["plan_lattice"].is_object(), "{v:#}");
    // Genus 7 over F_17: about 3·q^g wide; auto skips it, and the search
    // `--order-from bsgs` asks for ends with 32 candidates.
    let g7 = [
        "--genus", "7", "--p", "17", "--source", "random", "--seed", "1",
    ];
    for (of, said) in [("auto", "above 2*q^g"), ("bsgs", "BSGS order not unique")] {
        let (code, v) = hec(&[&["inspect"][..], &g7[..], &["--order-from", of][..]].concat());
        assert_eq!(code, Some(0), "{v:#}");
        let curve = v["shape"]["curve"].as_str().unwrap();
        assert!(
            curve.contains(said) && curve.contains("interval"),
            "{of}: {curve}"
        );
    }
    // A trigonal genus-5 curve over F_211: a small width, but about 390 000
    // group operations of about 47 000 products each, above 2^31 products
    // whichever source is asked for.
    for of in ["auto", "bsgs"] {
        let (code, v) = hec(&[
            "inspect",
            "--model",
            "trigonal",
            "--genus",
            "5",
            "--field",
            "211",
            "--seed",
            "1",
            "--order-from",
            of,
        ]);
        assert_eq!(code, Some(0), "{v:#}");
        let curve = v["shape"]["curve"].as_str().unwrap();
        assert!(
            curve.contains("BSGS skipped") && curve.contains("above 2^31"),
            "{of}: {curve}"
        );
    }
    // A small width still gets its exact order by BSGS.
    let (code, v) = hec(&["inspect", "--genus", "4", "--p", "31"]);
    assert_eq!(code, Some(0), "{v:#}");
    assert!(
        v["order_source"]
            .as_str()
            .is_some_and(|s| s.starts_with("baby-step giant-step")),
        "{v:#}"
    );
    // No draw of the genus-13 curve reaches 16 bits: six refused draws,
    // then the largest is run again.
    let (code, v) = hec(&[&["run"][..], &g13[..]].concat());
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    assert_eq!(v["curve_draws"], 7, "{v:#}");
    let d = v["discarded_draws"].as_array().unwrap();
    assert_eq!(d.len(), 6, "{v:#}");
    for (i, x) in d.iter().enumerate() {
        assert_eq!(x["seed"], 1 + i as u64, "{x}");
        assert!(
            x["reason"]
                .as_str()
                .is_some_and(|r| r.starts_with("subgroup too small")),
            "{x}"
        );
        assert!(x["seconds"].as_f64().is_some(), "{x}");
    }
    let total = v["seconds_total"].as_f64().unwrap();
    let prepare = v["seconds_prepare"].as_f64().unwrap();
    assert!(
        v["seconds_with_draws"].as_f64().unwrap() >= total + prepare,
        "{v:#}"
    );
    // A draw accepted at once refuses none.
    let (code, v) = hec(&["run", "--genus", "4", "--p", "31", "--source", "random"]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(
        v["discarded_draws"].as_array().map(|a| a.len()),
        Some(0),
        "{v:#}"
    );
    // With a counted order the curve is drawn again before the run, and
    // its description says how often: seed 1 takes the third draw, seed 2
    // the first; no genus-2 order over F_101 has a 15-bit prime factor, so
    // all 32 draws are made and the largest subgroup taken.
    let draws = |seed: &str, bits: &str| -> String {
        let (code, v) = hec(&[
            "instance", "--genus", "2", "--p", "101", "--source", "random", "--seed", seed,
            "--n-bits", bits,
        ]);
        assert_eq!(code, Some(0), "{v:#}");
        v["shape"]["curve"].as_str().unwrap().to_string()
    };
    assert!(draws("1", "12,20").contains("[the last of 3 curve draws:"));
    assert!(!draws("2", "12,20").contains("curve draws"));
    let all = draws("1", "15,20");
    assert!(
        all.contains("(the largest subgroup) of 32 curve draws:") && all.contains("15 bits"),
        "{all}"
    );
}

/// F_q products and inversions per phase, `c_J` from 64 additions and 64
/// doublings, and the index calculus and rho in additions-equivalent; the
/// counts are the same with one rayon thread and with four.
#[test]
fn field_operations_are_counted_per_phase() {
    let run = |threads: &str, args: &[&str]| -> Value {
        let output = Command::new(env!("CARGO_BIN_EXE_ca-ic"))
            .env("RAYON_NUM_THREADS", threads)
            .arg("hec")
            .args(args)
            .arg("--json")
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(0));
        serde_json::from_slice(&output.stdout).unwrap()
    };
    for args in [
        &["run", "--genus", "3", "--n-bits", "20,30", "--rho"][..],
        &[
            "run",
            "--model",
            "plane-quartic",
            "--field",
            "31",
            "--n-bits",
            "8,20",
            "--rho",
            "--relations",
            "lines",
        ][..],
    ] {
        let one = run("1", args);
        let four = run("4", args);
        solved(&one);
        let f = &one["field_ops"];
        // Every count is deterministic; only the calibration's wall times
        // (c_j.seconds and c_j.seconds_per_add) may differ.
        let counts = |v: &Value| {
            let mut v = v.clone();
            for key in ["seconds", "seconds_per_add"] {
                let secs = v["c_j"].as_object_mut().unwrap().remove(key);
                assert!(secs.is_some_and(|s| s.as_f64().is_some()), "{v:#}");
            }
            v
        };
        assert_eq!(counts(f), counts(&four["field_ops"]), "{args:?}");
        assert_eq!(one["rho"]["field_ops"], four["rho"]["field_ops"]);
        assert_eq!(f["rho"], one["rho"]["field_ops"]);
        let cj = f["c_j"]["add_mul"].as_f64().unwrap();
        assert!(cj > 10.0, "{f:#}");
        assert!(f["c_j"]["double_mul"].as_f64().unwrap() > 0.0);
        let ic = &f["index_calculus"];
        assert_eq!(
            ic["mul"].as_u64(),
            Some(
                f["factor_base"]["mul"].as_u64().unwrap() + f["relations"]["mul"].as_u64().unwrap()
            )
        );
        // Rho is almost all group operations: its products over c_J are
        // close to its operation count.
        let rho_ops = one["rho"]["group_ops"].as_u64().unwrap() as f64;
        let rho_adds = f["rho_in_additions"].as_f64().unwrap();
        assert!(
            rho_adds > 0.5 * rho_ops && rho_adds < 2.0 * rho_ops,
            "{rho_adds} vs {rho_ops}"
        );
        assert!(f["index_calculus_in_additions"].as_f64().unwrap() > 0.0);
    }
}

#[test]
fn pohlig_hellman_sub_runs_reuse_relations() {
    // A relation-lattice curve with three index-calculus sub-runs (23, 67
    // and 225601 above 2^4): each starts from the relations kept so far,
    // the first from the order phase's.
    let (code, v) = hec(&[
        "run",
        "--genus",
        "4",
        "--p",
        "211",
        "--order-from",
        "lattice",
        "--subgroup",
        "full",
        "--bsgs-below-bits",
        "4",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["status"], "complete", "{v:#}");
    assert_eq!(v["index_calculus"]["matches_planted"], true, "{v:#}");
    let subs: Vec<&Value> = v["pohlig_hellman"]["subproblems"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|s| s["solver"] == "index_calculus")
        .collect();
    assert!(subs.len() >= 3, "{v:#}");
    let columns = v["group"]["order_phase"]["relations"].as_u64().unwrap();
    for s in &subs {
        let reused = s["sub_run"]["reused_relations"].as_u64().unwrap();
        assert!(reused >= columns, "{s:#}");
    }
    // The order phase is charged to the index calculus, whose sub-runs
    // used its relations, and to the total.
    let charged = v["index_calculus"]["order_phase_group_ops"]
        .as_u64()
        .unwrap();
    assert!(charged > 0, "{v:#}");
    let here: u64 = v["pohlig_hellman"]["subproblems"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|s| s["for"] == "index_calculus")
        .map(|s| s["group_ops_here"].as_u64().unwrap())
        .sum();
    assert_eq!(
        v["index_calculus"]["group_ops"].as_u64(),
        Some(here + charged),
        "{v:#}"
    );
    assert!(v["group_ops_total"].as_u64().unwrap() >= here + charged);
    // Field operations likewise: the digits plus the order phase.
    let f = &v["field_ops"];
    let here_fo: u64 = v["pohlig_hellman"]["subproblems"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|s| s["for"] == "index_calculus")
        .map(|s| s["field_ops_here"]["mul"].as_u64().unwrap())
        .sum();
    let order_fo = f["order_phase"]["mul"].as_u64().unwrap();
    assert!(order_fo > 0, "{f:#}");
    assert_eq!(
        f["index_calculus"]["mul"].as_u64(),
        Some(here_fo + order_fo),
        "{f:#}"
    );
    assert!(f["total"]["mul"].as_u64().unwrap() >= here_fo + order_fo);

    // A known-order curve with two index-calculus sub-runs: the first
    // builds its factor base, the second starts from the first's.
    let (code, v) = hec(&[
        "run",
        "--genus",
        "3",
        "--seed",
        "1",
        "--subgroup",
        "full",
        "--bsgs-below-bits",
        "7",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["index_calculus"]["matches_planted"], true, "{v:#}");
    let subs: Vec<&Value> = v["pohlig_hellman"]["subproblems"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|s| s["solver"] == "index_calculus")
        .collect();
    assert_eq!(subs.len(), 2, "{v:#}");
    assert!(subs[0]["sub_run"]["reused_relations"].is_null(), "{v:#}");
    assert!(
        subs[1]["sub_run"]["reused_relations"].as_u64().unwrap() > 0,
        "{v:#}"
    );
    assert_eq!(
        subs[0]["sub_run"]["factor_base"],
        subs[1]["sub_run"]["factor_base"]
    );
    assert!(v["index_calculus"]["order_phase_group_ops"].is_null());
}

#[test]
fn relation_lattice_order_phase_is_counted() {
    // Genus 12 over F_5, order from the relation lattice: the order phase
    // reports its multiplications modulo the CRT primes, its time and group
    // operations by part, and the plan its place counts and lattice cost.
    let args = [
        "run", "--genus", "12", "--p", "5", "--source", "random", "--seed", "1",
    ];
    let (code, v) = hec(&args);
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    let op = &v["group"]["order_phase"];
    let mm = &op["mulmods"];
    let total = mm["total"].as_u64().unwrap();
    assert!(mm["determinants"].as_u64().unwrap() > 0, "{op:#}");
    assert_eq!(
        mm["rank_checks"].as_u64().unwrap() + mm["determinants"].as_u64().unwrap(),
        total
    );
    assert_eq!(
        v["index_calculus"]["order_phase_mulmods"].as_u64(),
        Some(total)
    );
    assert!(mm["residues"].as_u64().unwrap() >= op["crt_primes"].as_u64().unwrap());
    assert_eq!(
        op["minor_bits"].as_array().unwrap().len() as u64,
        op["minors"].as_u64().unwrap()
    );
    // Conjugate places are certified by negation, the rest multiplied by h.
    let checks = op["annihilation_checks"].as_u64().unwrap();
    let negated = op["annihilation_by_negation"].as_u64().unwrap();
    assert_eq!(checks + negated, op["columns"].as_u64().unwrap(), "{op:#}");
    assert!(negated > 0 && negated <= checks, "{op:#}");
    let parts = op["group_ops_by_part"].as_object().unwrap();
    let ops: u64 = parts.values().map(|x| x.as_u64().unwrap()).sum();
    assert_eq!(ops, op["group_ops"].as_u64().unwrap(), "{op:#}");
    let secs: f64 = op["seconds_by_part"]
        .as_object()
        .unwrap()
        .values()
        .map(|x| x.as_f64().unwrap())
        .sum();
    assert!(
        secs <= op["seconds"].as_f64().unwrap() * 1.01 + 1e-3,
        "{op:#}"
    );
    let lattice = &v["plan"]["lattice"];
    let by_degree = lattice["places_by_degree"].as_array().unwrap();
    let bound = v["plan"]["bound"].as_u64().unwrap() as usize;
    assert!(by_degree.len() > bound, "{lattice:#}");
    let counted: u64 = by_degree[..=bound]
        .iter()
        .map(|x| x.as_u64().unwrap())
        .sum();
    assert_eq!(
        counted,
        v["factor_base"]["size_before_limit"].as_u64().unwrap()
    );
    let chosen = v["plan"]["candidates"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["bound"].as_u64() == Some(bound as u64))
        .unwrap();
    assert!(
        chosen["lattice"]["mulmods"].as_f64().unwrap() > 0.0,
        "{chosen:#}"
    );

    // Pohlig–Hellman charges the same order phase to the index calculus.
    let mut full = args.to_vec();
    full.extend(["--subgroup", "full"]);
    let (code, w) = hec(&full);
    assert_eq!(code, Some(0), "{w:#}");
    assert_eq!(w["index_calculus"]["matches_planted"], true, "{w:#}");
    assert_eq!(
        w["index_calculus"]["order_phase_mulmods"], w["group"]["order_phase"]["mulmods"]["total"],
        "{w:#}"
    );

    // A known order has no order phase and no lattice plan.
    let (code, k) = hec(&["run", "--genus", "3", "--source", "jacobi", "--seed", "1"]);
    assert_eq!(code, Some(0), "{k:#}");
    assert!(
        k["index_calculus"]["order_phase_mulmods"].is_null(),
        "{k:#}"
    );
    assert!(k["plan"]["lattice"].is_null(), "{k:#}");
}

#[test]
fn a_sweep_takes_the_run_options_and_prices_its_rows() {
    // --subgroup full on a relation-lattice curve, with rho: a
    // Pohlig–Hellman row with the order phase and the §5a band.
    let (code, v) = hec(&[
        "sweep",
        "--models",
        "hyperelliptic",
        "--genera",
        "12",
        "--p",
        "5",
        "--subgroup",
        "full",
        "--rho",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["all_verified"], true, "{v:#}");
    assert_eq!(v["subgroup"], "full");
    let r = &v["rows"][0];
    assert_eq!(r["solver"], "pohlig-hellman", "{r:#}");
    assert_eq!(r["ic_matches_planted"], true, "{r:#}");
    assert!(r["ph_ic_sub_runs"].as_u64().unwrap() >= 1, "{r:#}");
    assert!(r["factor_base"].as_u64().unwrap() > 0, "{r:#}");
    // A random curve: its refused draws and the wall time with them.
    assert!(r["discarded_draws"].as_u64().is_some(), "{r:#}");
    assert!(r["seconds_prepare"].as_f64().is_some(), "{r:#}");
    assert!(
        r["seconds_with_draws"].as_f64().unwrap() >= r["seconds_total"].as_f64().unwrap(),
        "{r:#}"
    );
    assert!(r["order_phase_mulmods"].as_u64().unwrap() > 0, "{r:#}");
    assert_eq!(
        r["ic_order_phase_mulmods"], r["order_phase_mulmods"],
        "{r:#}"
    );
    assert_eq!(
        r["ic_native_mulmods"].as_u64().unwrap(),
        r["ic_order_phase_mulmods"].as_u64().unwrap()
            + r["ic_linear_algebra_mulmods"].as_u64().unwrap(),
        "{r:#}"
    );
    let band: Vec<f64> = r["ic_over_rho_at_0_01_1_gae"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_f64().unwrap())
        .collect();
    assert_eq!(band.len(), 3, "{r:#}");
    assert!(band[0] < band[1] && band[1] < band[2], "{r:#}");
    let at_zero = r["ic_in_additions"].as_f64().unwrap() / r["rho_in_additions"].as_f64().unwrap();
    assert!((band[0] - at_zero).abs() < 1e-9, "{r:#}");
    let order = if band.iter().all(|&x| x > 1.0) {
        "IC above rho"
    } else if band.iter().all(|&x| x < 1.0) {
        "IC below rho"
    } else {
        "not ranked"
    };
    assert_eq!(r["band_order"], order, "{r:#}");
    let counted: u64 = ["rows_ic_above_rho", "rows_ic_below_rho", "rows_not_ranked"]
        .iter()
        .map(|k| v["band"][k].as_u64().unwrap())
        .sum();
    assert_eq!(counted, 1, "{v:#}");

    // --order-from lattice on a small field: a direct row with its order phase.
    let (code, v) = hec(&[
        "sweep",
        "--models",
        "hyperelliptic",
        "--genera",
        "4",
        "--p",
        "31",
        "--order-from",
        "lattice",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["order_from"], "lattice");
    let r = &v["rows"][0];
    assert_eq!(r["solver"], "direct", "{r:#}");
    assert_eq!(r["ic_matches_planted"], true, "{r:#}");
    assert!(
        r["order_source"]
            .as_str()
            .unwrap()
            .starts_with("relation lattice"),
        "{r:#}"
    );
    assert!(r["order_phase_seconds"].as_f64().is_some(), "{r:#}");
    assert!(r["order_phase_mulmods"].as_u64().unwrap() > 0, "{r:#}");
    assert!(r["band_order"].is_null(), "{r:#}");

    // --m on the superelliptic cells only; a genus with no shape for it is
    // skipped with the reason.
    let (code, v) = hec(&[
        "sweep",
        "--models",
        "superelliptic,hyperelliptic",
        "--genera",
        "3,4",
        "--m",
        "4",
        "--n-bits",
        "12,20",
    ]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["cells_run"], 3, "{v:#}");
    assert_eq!(v["cells_skipped"], 1, "{v:#}");
    let rows = v["rows"].as_array().unwrap();
    assert_eq!(rows[0]["m"], 4, "{v:#}");
    assert_eq!(rows[0]["status"], "complete", "{v:#}");
    assert!(
        rows[1]["reason"].as_str().unwrap().contains("m = 4"),
        "{v:#}"
    );
    assert_eq!(rows[2]["m"], 2, "{v:#}");

    // Usage errors: --m without superelliptic cells or on another model, and
    // bad --subgroup or --order-from values.
    for args in [
        &[
            "sweep",
            "--models",
            "hyperelliptic",
            "--genera",
            "3",
            "--m",
            "3",
        ][..],
        &[
            "run",
            "--model",
            "hyperelliptic",
            "--genus",
            "3",
            "--m",
            "3",
        ][..],
        &["run", "--model", "picard", "--deg-f", "5"][..],
        &["sweep", "--genera", "3", "--subgroup", "half"][..],
        &["sweep", "--genera", "3", "--order-from", "magic"][..],
    ] {
        let (code, e) = hec(args);
        assert_eq!(code, Some(2), "{args:?}: {e:#}");
        assert_eq!(e["status"], "error", "{args:?}: {e:#}");
    }
}

#[test]
fn a_rank_deficient_relation_lattice_is_closed_with_walk_relations() {
    // Genus 5 over F_13, seed 5 (item 31): the lines and sums of vertical
    // relations at bound 1 (14 places) span a lattice one short of full
    // rank. The order phase now closes the deficit with walk relations
    // instead of failing; a plan counting the places prefers bound 2.
    let args = [
        "run",
        "--genus",
        "5",
        "--p",
        "13",
        "--order-from",
        "lattice",
        "--n-bits",
        "8,16",
        "--seed",
        "5",
    ];
    let (code, v) = hec(&args);
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    // Counted places (14 of degree 1, in conjugate pairs) make bound 1
    // walk-heavy, so the automatic bound is 2, chosen outright.
    assert_eq!(v["plan"]["bound"], 2, "{v:#}");
    assert_eq!(v["plan"]["bound_source"], "auto", "{v:#}");
    // At bound 1 the lattice is one place short until the walk fills it.
    let mut given = args.to_vec();
    given.extend(["--bound", "1"]);
    let (code, b1) = hec(&given);
    assert_eq!(code, Some(0), "{b1:#}");
    solved(&b1);
    let o = &b1["group"]["order_phase"];
    let deficits = o["rank_deficits"].as_array().unwrap();
    assert!(deficits.len() >= 2, "{b1:#}");
    assert!(
        deficits[..deficits.len() - 1]
            .iter()
            .any(|d| d.as_u64().is_some_and(|d| d > 0)),
        "{b1:#}"
    );
    assert!(deficits.last().unwrap().is_null(), "{b1:#}");
    assert!(o["deficit_walk_relations"].as_u64().unwrap() > 0, "{b1:#}");
    // `inspect` scores bound 1 with the order phase.
    let mut ins = args.to_vec();
    ins[0] = "inspect";
    let (code, i) = hec(&ins);
    assert_eq!(code, Some(0), "{i:#}");
    assert_eq!(i["bound_walk"], 1, "{i:#}");
    assert!(i["plan_lattice"]["places_by_degree"].is_array(), "{i:#}");
    assert!(i["plan_walk"][0]["lattice"].is_object(), "{i:#}");
    // A known order (baby-step giant-step) is planned without it.
    let (code, k) = hec(&["inspect", "--genus", "4", "--p", "31"]);
    assert_eq!(code, Some(0), "{k:#}");
    assert!(k["order"].is_string(), "{k:#}");
    assert!(k["plan_lattice"].is_null(), "{k:#}");
    // The fallback remains for a budget too small to close the deficit:
    // the run retries at larger bounds and names them when the base grows
    // past the lattice cap.
    let mut tight = args.to_vec();
    tight.extend(["--max-trials", "200"]);
    let (code, e) = hec(&tight);
    assert_ne!(code, Some(0), "{e:#}");
    assert!(
        e["message"]
            .as_str()
            .unwrap()
            .contains("the relation lattice failed at automatic bound"),
        "{e:#}"
    );
}

#[test]
fn picard_jacobi_instances_reach_a_subgroup_range_beyond_the_first_primes() {
    // y^3 = x^4 + a and y^4 = x^3 + a split off an elliptic curve, so N
    // grows like p^2: the first 64 primes from 2^(26/3) give no 24..32-bit
    // subgroup, and the search starts again from 2^13.
    for model in ["picard", "quartic-y4"] {
        let (code, v) = hec(&["run", "--model", model, "--n-bits", "24,32"]);
        assert_eq!(code, Some(0), "{v:#}");
        solved(&v);
        let bits = v["group"]["n_bits"].as_u64().unwrap();
        assert!((24..=32).contains(&bits), "{v:#}");
        assert!(v["shape"]["p"].as_u64().unwrap() >= 8192, "{v:#}");
    }
    // The default range is found among the first primes, as before.
    let (code, v) = hec(&["run", "--model", "picard"]);
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["shape"]["p"], 313, "{v:#}");
}

/// Index calculus refuses an automatic bound whose predicted time (the
/// plan's trials and order phase priced with the curve's measured `c_J` and
/// time per addition) is above `--max-seconds`, as rho does; `--force` runs
/// it; `run` and `inspect` report the prediction; a sweep skips the cell
/// with the reason (workspace goal item 31: trigonal sweeps above genus 22
/// ran for hours instead).
#[test]
fn index_calculus_refuses_a_bound_predicted_above_the_limit() {
    let g3 = [
        "--genus", "3", "--p", "101", "--source", "random", "--seed", "1",
    ];
    let (code, v) = hec(&[&["run"][..], &g3[..]].concat());
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    let pred = &v["plan"]["predicted"];
    assert!(
        pred["predicted_seconds"].as_f64().unwrap() > 0.0,
        "{pred:#}"
    );
    assert_eq!(pred["bound"], v["plan"]["bound"], "{v:#}");
    assert!(pred["c_j"].as_f64().unwrap() > 1.0, "{pred:#}");
    assert!(pred["seconds_per_add"].as_f64().unwrap() > 0.0, "{pred:#}");
    assert!(v["field_ops"]["c_j"]["seconds_per_add"].as_f64().unwrap() > 0.0);
    let limit = ["--max-seconds", "1e-9"];
    let (code, v) = hec(&[&["run"][..], &g3[..], &limit[..]].concat());
    assert_eq!(code, Some(1), "{v:#}");
    let msg = v["message"].as_str().unwrap();
    assert!(
        msg.starts_with("refused: index calculus at the automatic bound")
            && msg.contains("--max-seconds"),
        "{msg}"
    );
    let (code, v) = hec(&[&["run"][..], &g3[..], &limit[..], &["--force"][..]].concat());
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    // A given bound is the caller's choice: no prediction, no refusal.
    let (code, v) = hec(&[&["run"][..], &g3[..], &limit[..], &["--bound", "1"][..]].concat());
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    assert!(v["plan"]["predicted"].is_null(), "{v:#}");
    let (code, v) = hec(&[&["inspect"][..], &g3[..], &limit[..]].concat());
    assert_eq!(code, Some(0), "{v:#}");
    assert_eq!(v["ic_prediction"]["run_refuses"], true, "{v:#}");
    // Trigonal genus 20 over F_5, order from the relation lattice: about
    // 1.4·10^5 group operations of about 650 000 products, predicted in
    // minutes; under a 5-second limit the sweep skips it.
    let (code, v) = hec(&[
        "sweep",
        "--models",
        "trigonal",
        "--genera",
        "20",
        "--max-seconds",
        "5",
    ]);
    assert!(code.is_some(), "{v:#}");
    let row = &v["rows"][0];
    assert_eq!(row["status"], "skipped", "{row:#}");
    let reason = row["reason"].as_str().unwrap();
    assert!(
        reason.contains("with the order phase of the relation lattice")
            && reason.contains("--max-seconds"),
        "{reason}"
    );
    assert_eq!(v["cells_skipped"], 1, "{v:#}");
}

/// The fast walk over `F_{2^k}`: the engine is reported, a relation file
/// resumes the same run without new trials, a file from another instance is
/// refused, a `--challenge` target is solved from the reused relations, and
/// `--no-fast` keeps the generic walk.
#[test]
fn binary_fast_walk_resumes_from_a_relation_file() {
    let path = std::env::temp_dir().join(format!(
        "ic-hec-rel-{}-{}.jsonl",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let file = path.to_str().unwrap();
    let base = [
        "run",
        "--source",
        "random",
        "--genus",
        "3",
        "--field",
        "2^5",
        "--relations",
        "walk",
    ];
    let mut first = base.to_vec();
    first.extend(["--threads", "2", "--relations-file", file]);
    let (code, v) = hec(&first);
    assert_eq!(code, Some(0), "{v:#}");
    solved(&v);
    let engine = v["relations"]["walk_engine"].as_str().unwrap();
    assert!(engine.starts_with("binfast"), "{engine}");
    assert_eq!(v["relations"]["walk_threads"], 2);
    assert_eq!(v["relations"]["resumed_from_file"], 0);
    let anchored = v["relations"]["anchored"].as_u64().unwrap();
    let lines = std::fs::read_to_string(&path).unwrap().lines().count() as u64;
    assert!(lines > anchored, "header plus one line per relation");

    let (code, again) = hec(&first);
    assert_eq!(code, Some(0), "{again:#}");
    solved(&again);
    assert!(again["relations"]["resumed_from_file"].as_u64().unwrap() >= anchored);
    assert_eq!(again["relations"]["walk"]["trials"], 0, "{again:#}");
    assert_eq!(
        again["index_calculus"]["recovered"],
        v["index_calculus"]["recovered"]
    );

    let mut other = first.clone();
    other.extend(["--seed", "2"]);
    let (code, refused) = hec(&other);
    assert_ne!(code, Some(0), "{refused:#}");
    assert!(
        refused["message"]
            .as_str()
            .unwrap()
            .contains("belongs to another run"),
        "{refused:#}"
    );

    // An unknown-logarithm target from a public label, solved with the
    // relations above reused as rows in D1 alone.
    let k = v["instance"]["planted_k"].as_str().unwrap().to_string();
    let mut challenge = base.to_vec();
    challenge.extend([
        "--challenge",
        "ic_hec test label",
        "--reuse-relations",
        file,
        "--reuse-log",
        k.as_str(),
    ]);
    let (code, c) = hec(&challenge);
    assert_eq!(code, Some(0), "{c:#}");
    assert_eq!(c["status"], "complete", "{c:#}");
    assert_eq!(c["index_calculus"]["verified"], true, "{c:#}");
    assert_eq!(c["index_calculus"]["matches_planted"], Value::Null);
    assert_eq!(c["instance"]["planted_k"], Value::Null);
    assert_eq!(c["instance"]["d1"], v["instance"]["d1"]);
    assert_ne!(c["instance"]["d2"], v["instance"]["d2"]);
    assert_eq!(c["instance"]["challenge"]["label"], "ic_hec test label");
    assert_eq!(c["relations"]["replay_failures"], 0);
    assert!(c["relations"]["reused_from_file"].as_u64().unwrap() >= anchored);
    assert!(
        c["relations"]["walk"]["trials"].as_u64().unwrap()
            < v["relations"]["walk"]["trials"].as_u64().unwrap(),
        "{c:#}"
    );
    // The same label gives the same target; a wrong logarithm is refused.
    let (_, again) = hec(&challenge);
    assert_eq!(again["instance"]["d2"], c["instance"]["d2"]);
    let wrong = (k.parse::<u128>().unwrap() + 1).to_string();
    let mut bad = challenge.clone();
    let at = bad.iter().position(|a| *a == k.as_str()).unwrap();
    bad[at] = wrong.as_str();
    let (code, refused) = hec(&bad);
    assert_ne!(code, Some(0), "{refused:#}");
    assert!(
        refused["message"]
            .as_str()
            .unwrap()
            .contains("does not give the D2"),
        "{refused:#}"
    );
    std::fs::remove_file(&path).ok();

    let mut generic = base.to_vec();
    generic.push("--no-fast");
    let (code, g) = hec(&generic);
    assert_eq!(code, Some(0), "{g:#}");
    solved(&g);
    assert_eq!(g["relations"]["walk_engine"], "generic (single thread)");
    assert_eq!(
        g["index_calculus"]["recovered"],
        v["index_calculus"]["recovered"]
    );
}

#[test]
fn folded_relation_target_shrinks_rows_and_solves_the_same_picard_instance() {
    let common = [
        "run", "--model", "picard", "--source", "jacobi", "--n-bits", "21,56",
        "--seed", "1",
    ];
    let (code, baseline) = hec(&common);
    assert_eq!(code, Some(0), "{baseline:#}");
    solved(&baseline);
    let mut folded = common.to_vec();
    folded.push("--fold-relations");
    let (code, reduced) = hec(&folded);
    assert_eq!(code, Some(0), "{reduced:#}");
    solved(&reduced);
    assert_eq!(reduced["group"]["n"], baseline["group"]["n"]);
    assert_eq!(reduced["instance"], baseline["instance"]);
    let reduced_cols = reduced["linear_algebra"]["stats"]["columns_in"].as_u64().unwrap();
    let baseline_cols = baseline["linear_algebra"]["stats"]["columns_in"].as_u64().unwrap();
    assert!(reduced_cols > 0 && reduced_cols <= baseline_cols);
    assert!(
        reduced["relations"]["total"].as_u64().unwrap()
            < baseline["relations"]["total"].as_u64().unwrap(),
        "baseline={} reduced={}",
        baseline["relations"]["total"],
        reduced["relations"]["total"]
    );
    assert_eq!(
        reduced["index_calculus"]["recovered"], baseline["index_calculus"]["recovered"]
    );
}
