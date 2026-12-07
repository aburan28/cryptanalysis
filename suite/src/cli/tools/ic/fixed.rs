//! Fixed-parameter wide-field workflow.
//!
//! The `preflight` stage is entirely native Rust and reconstructs the exact
//! ECC2K-130 curve, published target, Frobenius eigenvalue, and fixed factor
//! base. Persistent relation collection remains in the existing Python ONB
//! engine; every ECC2K-130 invocation carries the native preflight result.
use clap::{Args, ValueEnum};
use serde_json::{json, Value};
use std::{
    env, fs,
    path::{Path, PathBuf},
    process::{Command, Stdio},
};

use crate::cryptanalysis::ecc2k130_index_calculus;

#[derive(Clone, Copy, ValueEnum)]
enum FixedCurve {
    #[value(name = "ecc2k130", alias = "ecc2k-130")]
    Ecc2k130,
}

#[derive(Args, Clone)]
pub struct FixedArgs {
    /// Built-in profile to run by name.
    #[arg(value_enum, ignore_case = true, conflicts_with = "params")]
    curve: Option<FixedCurve>,
    /// Fixed K_0 parameters and target coordinates. Defaults to the checked-in ECC2K-130 profile.
    #[arg(long)]
    pub params: Option<PathBuf>,
    /// Durable run directory. The named ECC2K-130 profile defaults to $HOME/runs/ecc2k130.
    #[arg(long, required_unless_present = "curve")]
    dir: Option<PathBuf>,
    #[command(flatten)]
    options: CampaignOptions,
}

#[derive(Args, Clone)]
pub struct NamedArgs {
    /// Durable run directory. Defaults to $HOME/runs/ecc2k130.
    #[arg(long)]
    dir: Option<PathBuf>,
    #[command(flatten)]
    options: CampaignOptions,
}

#[derive(Args, Clone)]
struct CampaignOptions {
    /// Use status to check subgroup membership and candidate scalars. The all stage
    /// also attempts target-specific relations when base logs are incomplete.
    #[arg(long, default_value = "all", value_parser = ["preflight", "select", "pairs", "collect", "logs", "solve", "all", "status"])]
    pub stage: String,
    /// Exact pair table, bounded SAT, or an opt-in learned policy with pair fallback.
    #[arg(long, default_value = "pairs", value_parser = ["pairs", "sat", "learned"])]
    pub solver: String,
    /// JSON selector trained with indexcalc_selector.py; required for learned.
    #[arg(long)]
    pub selector_model: Option<PathBuf>,
    /// Maximum additional probes per collection stream or target. Omit for continuous collection.
    #[arg(long)]
    pub attempts: Option<u32>,
    /// Maximum new pair candidates built in this invocation. Omit to build the full table.
    #[arg(long)]
    pub pair_budget: Option<u64>,
    /// Time limit per decomposition query in seconds. Omit for complete pair searches.
    #[arg(long)]
    pub query_seconds: Option<f64>,
    /// Seconds between progress updates on stderr during a run. Use 0 for silence.
    #[arg(long, default_value_t = 5)]
    pub progress_every: u32,
    /// Number of CPU worker processes used to build pair tables.
    #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u32).range(1..=256))]
    pub workers: u32,
    /// Python interpreter; python-sat and pycryptosat are needed only for SAT.
    #[arg(long, default_value = "python3")]
    pub python: PathBuf,
}

fn exact_ecc2k130_document(path: &Path) -> Result<bool, String> {
    let supplied: Value = serde_json::from_slice(
        &fs::read(path).map_err(|error| format!("could not read {}: {error}", path.display()))?,
    )
    .map_err(|error| format!("could not parse {}: {error}", path.display()))?;
    let expected: Value = serde_json::from_str(include_str!(
        "../../../../docs/ic/params/ecc2k130-fixed.json"
    ))
    .expect("checked-in ECC2K-130 parameters are valid JSON");
    Ok(supplied == expected)
}

fn native_preflight() -> Result<Value, String> {
    let (curve, target, factor_base) = ecc2k130_index_calculus::validated_profile()?;
    Ok(json!({
        "schema_version": 1,
        "operation": "fixed",
        "stage": "preflight",
        "status": "complete",
        "engine": "rust-native",
        "degree": curve.n,
        "curve_a": curve.a,
        "subgroup_order": curve.subgroup_order.to_string(),
        "cofactor": curve.cofactor.to_string(),
        "generator_on_curve": curve.curve.is_on_curve(curve.generator()),
        "generator_in_subgroup": curve.mul(curve.generator(), &curve.subgroup_order) == crate::binary_ecc::BinaryPoint::Infinity,
        "target_on_curve": curve.curve.is_on_curve(&target),
        "target_in_subgroup": curve.mul(&target, &curve.subgroup_order) == crate::binary_ecc::BinaryPoint::Infinity,
        "frobenius_eigenvalue": curve.lambda.to_string(),
        "factor_base": {
            "kind": "hamming-weight",
            "weight": 2,
            "orbit_columns": factor_base.unknowns(),
            "signed_points": factor_base.points.len(),
            "native_orbit_transport_checked": true
        },
        "base_point": "known",
        "targets": {"ecc2k-130": {"scalar_known": false, "scalar_source": Value::Null}},
        "ready_for_persistent_collection": true,
        "claim_boundary": "Native validation and factor-base construction only; no relation yield, recovered scalar, or challenge solve is claimed"
    }))
}

pub fn run_named(args: NamedArgs) -> Result<Value, String> {
    run(FixedArgs {
        curve: Some(FixedCurve::Ecc2k130),
        params: None,
        dir: args.dir,
        options: args.options,
    })
}

pub fn run(args: FixedArgs) -> Result<Value, String> {
    let options = args.options;
    if options.stage == "preflight" {
        if let Some(params) = &args.params {
            if !exact_ecc2k130_document(params)? {
                return Err(
                    "native preflight currently accepts the checked-in exact ECC2K-130 profile; use the persistent engine for other fixed profiles"
                        .into(),
                );
            }
        }
        return native_preflight();
    }
    let named_curve = args.curve.is_some();
    let dir = match (args.dir, args.curve) {
        (Some(dir), _) => dir,
        (None, Some(FixedCurve::Ecc2k130)) => {
            let home = env::var_os("HOME")
                .map(PathBuf::from)
                .filter(|path| path.is_absolute())
                .ok_or("cannot locate the home directory; supply --dir")?;
            home.join("runs/ecc2k130")
        }
        (None, None) => return Err("supply a curve name or --dir".into()),
    };
    let suite_dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    let using_default = args.params.is_none();
    let params = args
        .params
        .unwrap_or_else(|| suite_dir.join("docs/ic/params/ecc2k130-fixed.json"));
    let exact_profile = if using_default {
        if !exact_ecc2k130_document(&params)? {
            return Err(format!(
                "default ECC2K-130 parameters do not match the built-in profile: {}",
                params.display()
            ));
        }
        true
    } else {
        exact_ecc2k130_document(&params).unwrap_or(false)
    };
    let rust_preflight = exact_profile.then(native_preflight).transpose()?;
    let script = suite_dir.join("python/indexcalc/indexcalc_fixed.py");
    if !script.is_file() {
        return Err(format!(
            "fixed workflow engine is missing: {}",
            script.display()
        ));
    }
    let mut command = Command::new(&options.python);
    command.arg(script);
    if let Some(model) = &options.selector_model {
        command.arg("--selector-model").arg(model);
    }
    if let Some(budget) = options.pair_budget {
        command.arg("--pair-budget").arg(budget.to_string());
    }
    if let Some(attempts) = options.attempts {
        command.arg("--attempts").arg(attempts.to_string());
    }
    if let Some(seconds) = options.query_seconds {
        command.arg("--query-seconds").arg(seconds.to_string());
    }
    let result = command
        .arg("--params")
        .arg(&params)
        .arg("--dir")
        .arg(&dir)
        .arg("--stage")
        .arg(&options.stage)
        .arg("--solver")
        .arg(&options.solver)
        .arg("--progress-every")
        .arg(options.progress_every.to_string())
        .arg("--workers")
        .arg(options.workers.to_string())
        .stdin(Stdio::null())
        .stderr(Stdio::inherit())
        .output()
        .map_err(|e| {
            format!(
                "could not run fixed workflow with {}: {e}",
                options.python.display()
            )
        })?;
    let mut report: Value = serde_json::from_slice(&result.stdout).map_err(|e| {
        format!(
            "fixed workflow exited {} without a valid JSON report: {e}",
            result.status
        )
    })?;
    if report["operation"] != "fixed" {
        return Err("fixed workflow returned an unexpected report".into());
    }
    if !result.status.success() && matches!(report["status"].as_str(), Some("complete" | "stopped"))
    {
        return Err(format!(
            "fixed workflow reported success but exited {}",
            result.status
        ));
    }
    if let Some(preflight) = rust_preflight {
        report["rust_native_preflight"] = preflight;
    }
    if named_curve {
        report["state_dir"] = json!(dir.to_string_lossy());
    }
    Ok(report)
}
