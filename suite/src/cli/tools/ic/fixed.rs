//! Fixed-parameter wide-field workflow.
//!
//! The `preflight` stage is entirely native Rust and reconstructs the exact
//! ECC2K-130 curve, published target, Frobenius eigenvalue, and fixed factor
//! base. An existing complete ECC2K-130 pair checkpoint can use the native
//! continuous collector; other fixed workflows use the Python engine.
use clap::{Args, ValueEnum};
use serde_json::{json, Value};
use std::{
    env, fs,
    path::{Path, PathBuf},
    process::{Command, Stdio},
    sync::atomic::{AtomicBool, Ordering},
    time::{Duration, Instant},
};

use crate::cryptanalysis::ecc2k130_index_calculus;

static INTERRUPTED: AtomicBool = AtomicBool::new(false);

#[cfg(unix)]
extern "C" fn signal_interrupt(_: libc::c_int) {
    INTERRUPTED.store(true, Ordering::Relaxed);
}

#[cfg(unix)]
struct InterruptGuard(libc::sigaction);

#[cfg(unix)]
impl InterruptGuard {
    fn install() -> Result<Self, String> {
        INTERRUPTED.store(false, Ordering::Relaxed);
        // The handler only stores an atomic flag; restore the original handler
        // when this command returns.
        unsafe {
            let mut action: libc::sigaction = std::mem::zeroed();
            let mut previous: libc::sigaction = std::mem::zeroed();
            action.sa_sigaction = signal_interrupt as *const () as usize;
            action.sa_flags = libc::SA_RESTART;
            if libc::sigemptyset(&mut action.sa_mask) != 0
                || libc::sigaction(libc::SIGINT, &action, &mut previous) != 0
            {
                return Err(format!(
                    "could not install interrupt handler: {}",
                    std::io::Error::last_os_error()
                ));
            }
            Ok(Self(previous))
        }
    }
}

#[cfg(unix)]
impl Drop for InterruptGuard {
    fn drop(&mut self) {
        unsafe {
            libc::sigaction(libc::SIGINT, &self.0, std::ptr::null_mut());
        }
    }
}

#[cfg(not(unix))]
struct InterruptGuard;
#[cfg(not(unix))]
impl InterruptGuard {
    fn install() -> Result<Self, String> {
        INTERRUPTED.store(false, Ordering::Relaxed);
        Ok(Self)
    }
}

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
    /// Campaign engine. Auto uses Rust for ECC2K-130 pair-based collection.
    #[arg(long, default_value = "auto", value_parser = ["auto", "native", "python"])]
    pub engine: String,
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
    /// Number of CPU workers used for pair building or native relation search.
    #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u32).range(1..=256))]
    pub workers: u32,
    /// Python interpreter; python-sat and pycryptosat are needed only for SAT.
    #[arg(long, default_value = "python3")]
    pub python: PathBuf,
}

fn run_native(dir: &Path, options: &CampaignOptions) -> Result<Value, String> {
    use crate::cryptanalysis::ecc2k130_campaign::{NativeCampaign, PrepareOutcome, RunOutcome};
    use crate::cryptanalysis::ecc2k130_search::ProbeStream;
    if options.stage != "all"
        || options.solver != "pairs"
        || options.selector_model.is_some()
        || options.query_seconds.is_some()
    {
        return Err(
            "native collection requires --stage all and --solver pairs without a query budget"
                .into(),
        );
    }
    let _interrupt_guard = InterruptGuard::install()?;
    if options.progress_every != 0 {
        eprintln!("[ic fixed] native: checking pair checkpoint and saved relations");
    }
    let pair_started = Instant::now();
    let interval = Duration::from_secs(u64::from(options.progress_every));
    let mut last_pair = pair_started;
    let mut first_pair = true;
    let prepared = NativeCampaign::prepare(
        dir,
        options.workers as usize,
        options.pair_budget,
        |p| {
            let now = Instant::now();
            if options.progress_every != 0
                && (first_pair
                    || now.duration_since(last_pair) >= interval
                    || p.considered == p.total)
            {
                let seconds = pair_started.elapsed().as_secs_f64();
                let percent = 100.0 * p.considered as f64 / p.total as f64;
                eprintln!("[ic fixed] {seconds:7.1}s | native building pairs ({percent:.2}% of pair candidates) | pairs={} | {:.1} candidates/s | workers={}", p.stored, p.candidates_per_second, options.workers);
                last_pair = now;
                first_pair = false;
            }
            !INTERRUPTED.load(Ordering::Relaxed)
        },
    )?;
    let mut campaign = match prepared {
        PrepareOutcome::Ready(campaign) => campaign,
        PrepareOutcome::Stopped(p) => {
            let reason = if INTERRUPTED.load(Ordering::Relaxed) {
                "interrupted"
            } else {
                "pair_budget"
            };
            return Ok(
                json!({"schema_version":1,"operation":"fixed","stage":"all","status":"stopped","stop_reason":reason,"engine":"rust-native","state_dir":dir.to_string_lossy(),"pair_table":{"considered":p.considered,"total":p.total,"stored":p.stored}}),
            );
        }
    };
    let (mut attempts, mut relations, rank) = campaign.counts()?;
    let started = Instant::now();
    let mut last = started;
    if options.progress_every != 0 {
        eprintln!("[ic fixed] native: collecting | attempts={attempts} relations={relations} rank={rank}/15 workers={}", options.workers);
    }
    let mut counts = [0u64; 2];
    let outcome = if options.attempts == Some(0) || INTERRUPTED.load(Ordering::Relaxed) {
        campaign
            .solution()
            .cloned()
            .map(RunOutcome::Solved)
            .unwrap_or(RunOutcome::Interrupted)
    } else {
        campaign.run_with_workers(options.workers as usize, |stream, report| {
            let index = match stream { ProbeStream::Precompute => 0, ProbeStream::Target => 1 };
            counts[index] += 1;
            attempts += 1;
            relations += u64::from(report.relation);
            let now = Instant::now();
            if options.progress_every != 0 && (now.duration_since(last) >= interval || report.relation || report.solution.is_some()) {
                let seconds = started.elapsed().as_secs_f64();
                let rate = (counts[0] + counts[1]) as f64 / seconds.max(0.001);
                eprintln!("[ic fixed] {seconds:7.1}s | native collecting | attempts={attempts} relations={relations} rank={}/15 | {rate:.2} attempts/s | workers={}", report.rank, options.workers);
                last = now;
            }
            !INTERRUPTED.load(Ordering::Relaxed) && options.attempts.is_none_or(|limit| counts[0] < u64::from(limit) || counts[1] < u64::from(limit))
        })?
    };
    let (attempts, relations, rank) = campaign.counts()?;
    let (status, solution, stop_reason) = match outcome {
        RunOutcome::Solved(value) => ("complete", Some(value.to_string()), None),
        RunOutcome::Interrupted => (
            "stopped",
            None,
            Some(if INTERRUPTED.load(Ordering::Relaxed) {
                "interrupted"
            } else {
                "attempt_budget"
            }),
        ),
    };
    Ok(
        json!({"schema_version":1,"operation":"fixed","stage":"all","status":status,"stop_reason":stop_reason,"engine":"rust-native","state_dir":dir.to_string_lossy(),"attempts_saved":attempts,"relations_saved":relations,"rank":rank,"targets":{"ecc2k-130":{"verified":solution.is_some(),"scalar":solution}}}),
    )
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
        true
    } else {
        exact_ecc2k130_document(&params).unwrap_or(false)
    };
    let auto_native = options.engine == "auto"
        && exact_profile
        && options.stage == "all"
        && options.solver == "pairs"
        && options.selector_model.is_none()
        && options.query_seconds.is_none();
    if options.engine == "native" || auto_native {
        if !exact_profile {
            return Err("native collection supports the built-in ECC2K-130 profile only".into());
        }
        return run_native(&dir, &options);
    }
    if using_default && !exact_ecc2k130_document(&params)? {
        return Err(format!(
            "default ECC2K-130 parameters do not match the built-in profile: {}",
            params.display()
        ));
    }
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
