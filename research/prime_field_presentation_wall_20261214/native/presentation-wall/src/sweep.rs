//! Freeze, run and self-test the sweep defined by `PROTOCOL.md`.

use crate::bases::{aux_kernel, flat, kummer, random, BaseKind, FactorBase};
use crate::curve::{Curve, Point};
use crate::field::{Field, SplitMix64};
use crate::json as j;
use crate::msolve;
use crate::poly::vanishing_poly;
use crate::present::{self, oracle, Presentation};
use crate::rho;
use crate::setup::{derive_instance, frozen_primes, Instance};
use crate::sha256::{hex, sha256, stream_seed};

pub const STUDY_ID: &str = "PRIME-FIELD-PRESENTATION-WALL-20261214";
pub const SIZES: [usize; 3] = [4, 8, 16];
pub const ARITIES: [usize; 2] = [2, 3];
pub const REPLICATES: usize = 3;
pub const R_MIN: u64 = 10_000;
pub const PM1_FACTORS: [u64; 2] = [2, 3];
/// Draws attempted for one planted target before the cell is censored.
pub const PLANTED_DRAWS: usize = 4000;
const MSOLVE_BIN: &str = "/usr/bin/msolve";

fn now_utc() -> String {
    // No chrono: read the wall clock through `date -u`, or fall back to the
    // epoch seconds, so the receipt always carries something checkable.
    match std::process::Command::new("date")
        .args(["-u", "+%Y-%m-%dT%H:%M:%SZ"])
        .output()
    {
        Ok(o) if o.status.success() => String::from_utf8_lossy(&o.stdout).trim().to_string(),
        _ => format!(
            "epoch:{}",
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_secs())
                .unwrap_or(0)
        ),
    }
}

// ---------------------------------------------------------------------------
// freeze
// ---------------------------------------------------------------------------

pub fn seeds_json(root_hex: &str, created: &str) -> String {
    let primes = frozen_primes(2);
    let mut instances = Vec::new();
    for &p in &primes {
        let inst = derive_instance(p, root_hex, &SIZES, R_MIN);
        let aux: Vec<String> = inst
            .aux
            .iter()
            .map(|&(n, a, b, tx, ty)| {
                j::obj(&[
                    j::n("n", n),
                    j::n("a", a),
                    j::n("b", b),
                    j::n("order", 2 * n as u64 + 1),
                    format!("\"T\":{}", j::arr_u64(&[tx, ty])),
                ])
            })
            .collect();
        instances.push(j::obj(&[
            j::n("p", inst.p),
            j::n("a", inst.a),
            j::n("b", inst.b),
            j::n("r", inst.r),
            j::n("point_order", inst.point_order),
            j::n("j_invariant", inst.j),
            format!("\"generator\":{}", j::arr_u64(&[inst.gx, inst.gy])),
            j::s("fixture", "public-synthetic"),
            format!("\"aux_curves\":{}", j::arr(&aux)),
        ]));
    }
    let streams = j::obj(&[
        j::s("curve", "SHA256(\"curve:<p>\" || root) -> splitmix64; draw (a,b) until smooth, j != 0, 1728, and a prime-order point r > 10^4 exists"),
        j::s("aux_curve", "SHA256(\"aux_curve:<p>:<N>\" || root) -> splitmix64; draw (a,b) and points until one has exact order 2N+1"),
        j::s("factor_base", "SHA256(\"factor_base:<p>:<N>:<rep>\" || root) -> splitmix64; N distinct uniform elements of F_p"),
        j::s("targets", "SHA256(\"targets:<p>:<N>:<m>:<kind>:<rep>\" || root) -> splitmix64; planted summands from the on-curve part of V, and independent random target points"),
        j::s("null_permutations", "SHA256(\"null_permutations:<p>:<N>:<rep>\" || root) -> splitmix64; re-draw of the random base at the same N"),
        j::s("rho", "SHA256(\"rho:<p>\" || root) -> splitmix64; branch table and walk starts for the matched reference arm"),
    ]);
    let body = j::obj(&[
        j::s("created", created),
        j::s("study_id", STUDY_ID),
        j::s("protocol", "PROTOCOL.md"),
        format!("\"prng\":{}", j::obj(&[j::s("name", "splitmix64"), j::s("version", "1")])),
        j::s("root", root_hex),
        j::s("derivation", "every child stream is seeded by the first 8 bytes, big-endian, of SHA256(\"<stream-name>\" || root)"),
        format!("\"streams\":{streams}"),
        format!("\"sizes\":{}", j::arr_u64(&SIZES.iter().map(|&x| x as u64).collect::<Vec<_>>())),
        format!("\"arities\":{}", j::arr_u64(&ARITIES.iter().map(|&x| x as u64).collect::<Vec<_>>())),
        j::n("replicates", REPLICATES),
        format!("\"instances\":{}", j::arr(&instances)),
        format!(
            "\"held_out\":{}",
            j::obj(&[j::b("reserved", true), j::b("derived_only_after_freeze", true)])
        ),
    ]);
    j::pretty(&j::obj(&[format!("\"experiment-seeds/v1\":{body}")]))
}

pub fn freeze(root_hex: &str, out: &str) {
    assert_eq!(root_hex.len(), 64, "the seed root must be 32 bytes of hex");
    assert!(root_hex.chars().all(|c| c.is_ascii_hexdigit()));
    let text = seeds_json(root_hex, &now_utc());
    std::fs::write(out, &text).expect("writing SEEDS.json");
    eprintln!("froze {} ({} bytes)", out, text.len());
}

// ---------------------------------------------------------------------------
// cells
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct Cell {
    pub p: u64,
    pub m: usize,
    pub n: usize,
    pub set: BaseKind,
    pub pres: Presentation,
    pub target_kind: &'static str,
    pub rep: usize,
}

impl Cell {
    pub fn id(&self) -> String {
        format!(
            "p{}-m{}-N{}-{}-{}-{}-r{}",
            self.p,
            self.m,
            self.n,
            self.set.tag(),
            self.pres.tag(),
            self.target_kind,
            self.rep
        )
    }
}

fn build_base(
    inst: &Instance,
    f: &Field,
    c: &Curve,
    kind: BaseKind,
    n: usize,
    rep: usize,
    root: &str,
) -> Option<FactorBase> {
    match kind {
        BaseKind::Flat => Some(flat(c, n)),
        BaseKind::Kummer => Some(kummer(c, n, &PM1_FACTORS)),
        BaseKind::Random => {
            let mut rng = SplitMix64::new(stream_seed(
                &format!("factor_base:{}:{}:{}", inst.p, n, rep),
                root,
            ));
            Some(random(c, n, &mut rng))
        }
        BaseKind::AuxKernel => {
            let &(_, aa, bb, tx, ty) = inst.aux.iter().find(|a| a.0 == n)?;
            let aux = Curve::new(f, aa, bb);
            Some(aux_kernel(c, &aux, &Point::Affine { x: tx, y: ty }, n))
        }
    }
}

/// `x_R` for one cell. Planted targets use only the on-curve part of `V`.
fn target_abscissa(
    inst: &Instance,
    c: &Curve,
    fb: &FactorBase,
    m: usize,
    kind: &str,
    rep: usize,
    root: &str,
) -> Option<(u64, Vec<u64>)> {
    let mut rng = SplitMix64::new(stream_seed(
        &format!("targets:{}:{}:{}:{}:{}", inst.p, fb.n(), m, kind, rep),
        root,
    ));
    if kind == "planted" {
        if fb.on_curve.len() < 2 {
            return None;
        }
        for _ in 0..PLANTED_DRAWS {
            let mut chosen = Vec::with_capacity(m);
            let mut acc = Point::Infinity;
            for _ in 0..m {
                let x = fb.on_curve[rng.below(fb.on_curve.len() as u64) as usize];
                let mut pt = c.lift_x(x).expect("on_curve element must lift");
                if rng.next_u64() & 1 == 1 {
                    pt = c.neg(&pt);
                }
                chosen.push(x);
                acc = c.add(&acc, &pt);
            }
            if let Point::Affine { x, .. } = c.neg(&acc) {
                return Some((x, chosen));
            }
        }
        None
    } else {
        let g = Point::Affine { x: inst.gx, y: inst.gy };
        for _ in 0..1000 {
            let d = 1 + rng.below(inst.r - 1);
            if let Point::Affine { x, .. } = c.mul(d, &g) {
                return Some((x, Vec::new()));
            }
        }
        None
    }
}

/// Why a cell could not be constructed, stated precisely enough to be
/// checked against the receipts of its sibling cells.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CensorReason {
    /// `V ∩ E(F_p)` has fewer than 2 abscissae, so no planted target whose
    /// summands lie in `V` can be drawn (PROTOCOL.md §5).
    PlantedNeedsTwoOnCurve { on_curve: usize, n: usize },
    /// Enough on-curve abscissae, but every draw summed to `O`.
    PlantedDrawExhausted { draws: usize },
    /// The frozen `targets` stream produced no affine point.
    RandomTargetDrawExhausted,
    /// No auxiliary curve with a point of order `2N+1` was frozen at this `N`.
    NoAuxiliaryCurve { n: usize },
    /// The base builder returned the wrong size.
    WrongBaseSize { got: usize, want: usize },
    MsolveLaunch(String),
}

impl std::fmt::Display for CensorReason {
    fn fmt(&self, out: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            CensorReason::PlantedNeedsTwoOnCurve { on_curve, n } => write!(
                out,
                "the on-curve part of V has {on_curve} of {n} abscissae (< 2), so no planted target with summands in V exists; kept as a censored row"
            ),
            CensorReason::PlantedDrawExhausted { draws } => write!(
                out,
                "{draws} planted draws all summed to O; kept as a censored row"
            ),
            CensorReason::RandomTargetDrawExhausted => write!(
                out,
                "the targets stream produced no affine random target; kept as a censored row"
            ),
            CensorReason::NoAuxiliaryCurve { n } => write!(
                out,
                "no auxiliary curve with a point of order {} was frozen at N = {n}; kept as a censored row",
                2 * n + 1
            ),
            CensorReason::WrongBaseSize { got, want } => {
                write!(out, "the base has {got} elements, expected {want}; kept as a censored row")
            }
            CensorReason::MsolveLaunch(e) => write!(out, "msolve could not be launched: {e}; kept as a censored row"),
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn run_cell(
    cell: &Cell,
    inst: &Instance,
    f: &Field,
    c: &Curve,
    root: &str,
    workdir: &std::path::Path,
    timeout_s: u64,
    mem_kb: u64,
) -> Result<String, CensorReason> {
    let fb = build_base(inst, f, c, cell.set, cell.n, cell.rep, root)
        .ok_or(CensorReason::NoAuxiliaryCurve { n: cell.n })?;
    assert_eq!(fb.kind, cell.set, "the built base does not match the cell's set");
    if fb.n() != cell.n {
        return Err(CensorReason::WrongBaseSize { got: fb.n(), want: cell.n });
    }
    let (xr, planted) = target_abscissa(inst, c, &fb, cell.m, cell.target_kind, cell.rep, root)
        .ok_or({
            if cell.target_kind == "planted" {
                if fb.on_curve.len() < 2 {
                    CensorReason::PlantedNeedsTwoOnCurve { on_curve: fb.on_curve.len(), n: fb.n() }
                } else {
                    CensorReason::PlantedDrawExhausted { draws: PLANTED_DRAWS }
                }
            } else {
                CensorReason::RandomTargetDrawExhausted
            }
        })?;

    // Presentation-equivalence control: both presentations must describe V.
    let equivalence_ok = present::membership_agrees(&fb.v, f);
    // On-curve control: every abscissa counted as on-curve must really lift to
    // a rational point of the measured curve.
    let on_curve_ok = fb
        .on_curve
        .iter()
        .all(|&x| c.lift_x(x).map(|pt| c.is_on_curve(&pt)).unwrap_or(false));

    let sys = present::build(cell.m, &fb.v, cell.pres, inst.a, inst.b, xr, f);
    let input = sys.to_msolve_input(inst.p);
    let input_sha = hex(&sha256(input.as_bytes()));

    // Charged construction cost for this arm, measured before msolve runs.
    let before = f.c.snapshot();
    let gb = c.group_ops.get();
    let orc = oracle(cell.m, &fb.v, inst.a, inst.b, xr, f);
    let after = f.c.snapshot();
    let oracle_ops = (after.0 - before.0, after.1 - before.1, after.2 - before.2);
    let oracle_group_ops = c.group_ops.get() - gb;

    let rep = msolve::run_cell(
        MSOLVE_BIN,
        &input,
        workdir,
        &cell.id(),
        timeout_s,
        mem_kb,
    )
    .map_err(|e| CensorReason::MsolveLaunch(e.to_string()))?;

    // The planted decomposition must be in the oracle's answer set.
    let planted_found = if cell.target_kind == "planted" {
        orc.rational > 0
    } else {
        true
    };

    // Cross-check msolve against the exact oracle. msolve's `degree of ideal`
    // is the number of closure solutions with multiplicity and is reported for
    // every solved cell, so it is the primary comparison; the parametrisation
    // degree from the `-o` file is used only when msolve left that field out.
    let msolve_count = rep.degree_of_ideal.or(rep.parametrisation_degree);
    let agreement = if rep.status == "ok" {
        match msolve_count {
            Some(d) if d == orc.closure => "agree",
            Some(_) => "disagree",
            None if orc.closure == 0 => "agree",
            None => "no_msolve_count",
        }
    } else if rep.fglm_complete {
        // F4 and FGLM both finished and msolve printed its closure count; only
        // the rational parametrisation (and with it the cost) was cut off.
        match msolve_count {
            Some(d) if d == orc.closure => "agree_cost_censored",
            Some(_) => "disagree_cost_censored",
            None => "censored",
        }
    } else if orc.closure == u64::MAX {
        "oracle_positive_dimension"
    } else {
        "censored"
    };

    let log_path = workdir.join(format!("{}.log", cell.id()));
    let _ = std::fs::write(&log_path, &rep.raw_log);

    Ok(j::obj(&[
        j::s("cell", &cell.id()),
        j::n("p", inst.p),
        j::n("m", cell.m),
        j::n("N", cell.n),
        j::s("set", cell.set.tag()),
        j::s("presentation", cell.pres.tag()),
        j::s("target_kind", cell.target_kind),
        j::n("replicate", cell.rep),
        j::n("x_R", xr),
        format!("\"planted_summand_abscissae\":{}", j::arr_u64(&planted)),
        j::n("on_curve_count", fb.on_curve.len()),
        j::f("on_curve_fraction", fb.on_curve_fraction()),
        j::s("base_note", &fb.note),
        format!("\"V\":{}", j::arr_u64(&fb.v)),
        j::s("V_sha256", &hex(&sha256(format!("{:?}", fb.v).as_bytes()))),
        j::n("nvars", sys.nvars),
        j::n("n_summand_vars", sys.x_idx.len()),
        j::n("n_equations", sys.eqs.len()),
        j::n("system_max_total_degree", sys.max_total_degree),
        j::n("system_n_terms", sys.n_terms),
        j::s("input_sha256", &input_sha),
        // msolve measurements
        j::s("msolve_status", &rep.status),
        j::n("msolve_exit_code", rep.exit_code),
        j::n("f4_rounds", rep.rounds),
        j::n("solving_degree", rep.solving_degree),
        j::b("solving_degree_is_lower_bound", rep.solving_degree_is_lower_bound),
        j::b("f4_complete", rep.f4_complete),
        j::b("fglm_complete", rep.fglm_complete),
        j::n("macaulay_width", rep.macaulay_width),
        j::n("max_matrix_rows", rep.max_matrix_rows),
        j::n("max_matrix_cols", rep.max_matrix_cols),
        j::n("basis_size", rep.basis_size),
        j::n("basis_terms", rep.basis_terms),
        j::n("pairs_reduced", rep.pairs_reduced),
        j::n("rows_reduced", rep.rows_reduced),
        j::n("zero_reductions", rep.zero_reductions),
        j::f("msolve_elapsed_s", rep.elapsed_s),
        j::f("msolve_cpu_s", rep.cpu_s),
        j::opt_u64("msolve_parametrisation_degree", rep.parametrisation_degree),
        j::opt_u64("msolve_degree_of_ideal", rep.degree_of_ideal),
        j::opt_u64("msolve_squarefree_elim_degree", rep.squarefree_elim_degree),
        j::s("msolve_output_kind", &rep.output_kind),
        // oracle and controls
        j::n("oracle_rational_solutions", orc.rational),
        j::opt_u64(
            "oracle_closure_solutions",
            if orc.closure == u64::MAX { None } else { Some(orc.closure) },
        ),
        j::n("oracle_x_tuples", orc.x_tuples),
        j::s("oracle_vs_msolve", agreement),
        j::b("planted_found_by_oracle", planted_found),
        j::b("presentation_equivalence_ok", equivalence_ok),
        j::b("on_curve_control_ok", on_curve_ok),
        // charged index-calculus-side operations (msolve internals excluded)
        j::n("ic_field_add", oracle_ops.0),
        j::n("ic_field_mul", oracle_ops.1),
        j::n("ic_field_inv", oracle_ops.2),
        j::n("ic_group_ops", oracle_group_ops),
        j::s(
            "ic_total_note",
            "msolve's internal field operations are not instrumented; any end-to-end total that includes the Groebner stage is unknown, never zero",
        ),
    ]))
}

// ---------------------------------------------------------------------------
// run
// ---------------------------------------------------------------------------

/// Run the sweep. `only` restricts the sweep to the named cell ids (a censor
/// audit re-run of specific cells); `None` runs the whole frozen panel.
pub fn run(seeds_path: &str, out_dir: &str, timeout_s: u64, mem_kb: u64, only: Option<&std::collections::HashSet<String>>) {
    let seeds = std::fs::read_to_string(seeds_path).expect("reading SEEDS.json");
    let root = j::field_of(&seeds, "root").expect("SEEDS.json must carry the root");
    let seeds_sha = hex(&sha256(seeds.as_bytes()));
    let out = std::path::Path::new(out_dir);
    let workdir = out.join("msolve");
    std::fs::create_dir_all(&workdir).expect("creating the output directory");

    let started = now_utc();
    // Rows are appended to cells.jsonl as they complete, and a cell already in
    // that file is skipped, so a long sweep survives an interruption and can be
    // continued without re-running finished cells. msolve is deterministic at
    // fixed input and one thread, so a continued sweep is the same experiment.
    let jsonl_path = out.join("cells.jsonl");
    let existing = std::fs::read_to_string(&jsonl_path).unwrap_or_default();
    let mut rows: Vec<String> = existing
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| l.to_string())
        .collect();
    let done: std::collections::HashSet<String> = rows
        .iter()
        .filter_map(|r| j::field_of(r, "cell"))
        .collect();
    if !done.is_empty() {
        eprintln!("continuing: {} cells already recorded", done.len());
    }
    let mut jsonl = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(&jsonl_path)
        .expect("opening cells.jsonl");
    let mut rho_rows: Vec<String> = Vec::new();

    for &p in frozen_primes(2).iter() {
        let f = Field::new(p);
        let inst = derive_instance(p, &root, &SIZES, R_MIN);
        let c = Curve::new(&f, inst.a, inst.b);

        // ---- matched same-target Pollard rho reference, once per instance ----
        let g = Point::Affine { x: inst.gx, y: inst.gy };
        let mut trng = SplitMix64::new(stream_seed(&format!("rho:{p}"), &root));
        let d_true = 1 + trng.below(inst.r - 1);
        let q = c.mul(d_true, &g);
        let res = rho::solve(
            &c,
            &g,
            &q,
            inst.r,
            6,
            32,
            200_000_000,
            stream_seed(&format!("rho:{p}"), &root),
        );
        rho_rows.push(j::obj(&[
            j::n("p", p),
            j::n("r", inst.r),
            j::n("target_x", q.x().unwrap_or(0)),
            j::b("solved", res.solved),
            j::b("scalar_verified", res.verified),
            j::b("scalar_matches_fixture", res.d == d_true),
            j::n("group_ops", res.group_ops),
            j::n("field_add", res.field_add),
            j::n("field_mul", res.field_mul),
            j::n("field_inv", res.field_inv),
            j::n("walk_steps", res.walk_steps),
            j::n("distinguished_points", res.distinguished_points),
            j::n("fruitless_escapes", res.fruitless_escapes),
            j::f("wall_s", res.wall_s),
            j::s("arm", "negation-map Pollard rho, same binary, same affine arithmetic, same counters"),
        ]));

        for &m in ARITIES.iter() {
            for &n in SIZES.iter() {
                for set in BaseKind::all() {
                    for pres in Presentation::all() {
                        for target_kind in ["planted", "random"] {
                            let reps = if set == BaseKind::Random { REPLICATES } else { 1 };
                            for rep in 0..reps {
                                let cell = Cell { p, m, n, set, pres, target_kind, rep };
                                if done.contains(&cell.id()) {
                                    continue;
                                }
                                if let Some(only) = only {
                                    if !only.contains(&cell.id()) {
                                        continue;
                                    }
                                }
                                let t_cell = std::time::Instant::now();
                                let row = match run_cell(
                                    &cell, &inst, &f, &c, &root, &workdir, timeout_s, mem_kb,
                                ) {
                                    Ok(row) => row,
                                    Err(reason) => j::obj(&[
                                        j::s("cell", &cell.id()),
                                        j::n("p", cell.p),
                                        j::n("m", cell.m),
                                        j::n("N", cell.n),
                                        j::s("set", cell.set.tag()),
                                        j::s("presentation", cell.pres.tag()),
                                        j::s("target_kind", cell.target_kind),
                                        j::n("replicate", cell.rep),
                                        j::s("msolve_status", "not_constructed"),
                                        j::s("note", &reason.to_string()),
                                    ]),
                                };
                                eprintln!(
                                    "cell {} -> D={} width={} status={} ({:.1}s)",
                                    cell.id(),
                                    j::field_of(&row, "solving_degree").unwrap_or_else(|| "NA".into()),
                                    j::field_of(&row, "macaulay_width").unwrap_or_else(|| "NA".into()),
                                    j::field_of(&row, "msolve_status").unwrap_or_else(|| "NA".into()),
                                    t_cell.elapsed().as_secs_f64()
                                );
                                {
                                    use std::io::Write as _;
                                    writeln!(jsonl, "{row}").expect("appending to cells.jsonl");
                                    jsonl.flush().ok();
                                }
                                rows.push(row);
                            }
                        }
                    }
                }
            }
        }
    }

    let summary = j::pretty(&j::obj(&[
        j::s("schema", "isogeny-labs/presentation-wall-results/v1"),
        j::s("study_id", STUDY_ID),
        j::s("started", &started),
        j::s("finished", &now_utc()),
        j::s("seeds_file", seeds_path),
        j::s("seeds_sha256", &seeds_sha),
        j::s("msolve_binary", MSOLVE_BIN),
        j::s("msolve_version", &msolve_version()),
        j::n("timeout_s", timeout_s),
        j::n("mem_kb", mem_kb),
        j::s("monomial_order", "degrevlex (msolve DRL default, identical in every arm)"),
        j::n("cells", rows.len()),
        format!("\"reference_rho\":{}", j::arr(&rho_rows)),
        format!("\"rows\":{}", j::arr(&rows)),
    ]));
    std::fs::write(out.join("results-summary.json"), &summary).expect("writing the summary");
    write_csv(out, &rows);
    eprintln!("wrote {} cells to {}", rows.len(), out_dir);
}

fn msolve_version() -> String {
    match std::process::Command::new(MSOLVE_BIN).arg("-h").output() {
        Ok(o) => {
            let s = String::from_utf8_lossy(&o.stdout);
            s.lines()
                .find(|l| l.contains("version"))
                .unwrap_or("unknown")
                .trim()
                .to_string()
        }
        Err(_) => "unavailable".into(),
    }
}

const CSV_COLS: [&str; 18] = [
    "cell",
    "p",
    "m",
    "N",
    "set",
    "presentation",
    "target_kind",
    "replicate",
    "nvars",
    "n_equations",
    "system_max_total_degree",
    "msolve_status",
    "solving_degree",
    "solving_degree_is_lower_bound",
    "macaulay_width",
    "max_matrix_cols",
    "msolve_elapsed_s",
    "oracle_vs_msolve",
];

fn write_csv(out: &std::path::Path, rows: &[String]) {
    let mut s = String::new();
    s.push_str(&CSV_COLS.join(","));
    s.push('\n');
    for row in rows {
        let vals: Vec<String> = CSV_COLS
            .iter()
            .map(|k| j::field_of(row, k).unwrap_or_else(|| "NA".into()))
            .collect();
        s.push_str(&vals.join(","));
        s.push('\n');
    }
    std::fs::write(out.join("cells.csv"), s).expect("writing cells.csv");
}

// ---------------------------------------------------------------------------
// selftest
// ---------------------------------------------------------------------------

pub fn selftest() {
    let f = Field::new(786433);
    let c = Curve::new(&f, 3, 5);
    let mut checks: Vec<(String, bool)> = Vec::new();

    // 1. The Kummer collapse: qrs on mu_N is the PKM tower (all-quadratic).
    for n in SIZES {
        let fb = kummer(&c, n, &PM1_FACTORS);
        let sys = present::build(2, &fb.v, Presentation::Qrs, 3, 5, 12345, &f);
        let all_quadratic = sys.eqs.iter().skip(1).all(|e| e.total_degree() == 2);
        checks.push((format!("kummer-qrs is all-quadratic at N={n}"), all_quadratic));
        let cs = vanishing_poly(&fb.v, &f);
        let is_binomial = cs[0] == f.p - 1 && cs[1..n].iter().all(|&x| x == 0);
        checks.push((format!("f_V = x^{n} - 1"), is_binomial));
    }

    // 2. dense and qrs accept the same x-assignments.
    let fb = flat(&c, 8);
    let dense = present::build(2, &fb.v, Presentation::Dense, 3, 5, 4242, &f);
    let qrs = present::build(2, &fb.v, Presentation::Qrs, 3, 5, 4242, &f);
    let aux_each = (qrs.nvars - 2) / 2;
    let mut same = true;
    for &x1 in &fb.v {
        for &x2 in &fb.v {
            let mut xs = vec![x1, x2];
            for x in [x1, x2] {
                let mut cur = f.mul(x, x);
                for _ in 0..aux_each {
                    xs.push(cur);
                    cur = f.mul(cur, cur);
                }
            }
            same &= present::check_assignment(&dense, &[x1, x2], &f)
                == present::check_assignment(&qrs, &xs, &f);
        }
    }
    checks.push(("dense and qrs accept the same x-assignments".into(), same));

    // 3. Determinism of the frozen derivation.
    let root = "9f1c0b7a5e3d2648a1b4c7d0e9f28356473a1c5b9d0e2f4860a7b3c5d9e1f024";
    let a = seeds_json(root, "FIXED");
    let b = seeds_json(root, "FIXED");
    checks.push(("freeze is byte-reproducible from the root".into(), a == b));

    // 4. msolve is reachable.
    let v = msolve_version();
    checks.push((format!("msolve present: {v}"), v.contains("0.9")));

    let ok = checks.iter().all(|(_, v)| *v);
    for (name, v) in &checks {
        println!("{} {}", if *v { "PASS" } else { "FAIL" }, name);
    }
    println!("selftest: {}", if ok { "PASS" } else { "FAIL" });
    if !ok {
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const ROOT: &str = "9f1c0b7a5e3d2648a1b4c7d0e9f28356473a1c5b9d0e2f4860a7b3c5d9e1f024";

    #[test]
    fn seeds_json_is_reproducible_and_well_formed() {
        let a = seeds_json(ROOT, "2026-12-14T00:00:00Z");
        let b = seeds_json(ROOT, "2026-12-14T00:00:00Z");
        assert_eq!(a, b, "freeze must be a function of the root alone");
        assert!(a.contains("experiment-seeds/v1"));
        assert!(a.contains("splitmix64"));
        assert_eq!(j::field_of(&a, "root").as_deref(), Some(ROOT));
        assert_eq!(j::field_of(&a, "fixture").as_deref(), Some("public-synthetic"));
        // Braces must balance.
        let open = a.chars().filter(|&c| c == '{').count();
        let close = a.chars().filter(|&c| c == '}').count();
        assert_eq!(open, close);
    }

    #[test]
    fn cell_ids_are_unique() {
        let mut ids = std::collections::HashSet::new();
        for &m in ARITIES.iter() {
            for &n in SIZES.iter() {
                for set in BaseKind::all() {
                    for pres in Presentation::all() {
                        for tk in ["planted", "random"] {
                            for rep in 0..REPLICATES {
                                let c = Cell { p: 786433, m, n, set, pres, target_kind: tk, rep };
                                assert!(ids.insert(c.id()), "duplicate cell id {}", c.id());
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn planted_targets_really_decompose() {
        let f = Field::new(786433);
        let inst = derive_instance(786433, ROOT, &[8], R_MIN);
        let c = Curve::new(&f, inst.a, inst.b);
        let fb = flat(&c, 8);
        let (xr, chosen) =
            target_abscissa(&inst, &c, &fb, 2, "planted", 0, ROOT).expect("a planted target");
        assert_eq!(chosen.len(), 2);
        for x in &chosen {
            assert!(fb.on_curve.contains(x));
        }
        let o = oracle(2, &fb.v, inst.a, inst.b, xr, &f);
        assert!(o.rational > 0, "the planted decomposition must be in the oracle set");
    }

    #[test]
    fn censor_reasons_are_stated_precisely() {
        // The three committed cells of the first sweep that could not be built
        // all have a base with ZERO on-curve abscissae on the measured curve;
        // the reason must name that number, not a generic "no usable target".
        let r = CensorReason::PlantedNeedsTwoOnCurve { on_curve: 0, n: 4 };
        let text = r.to_string();
        assert!(text.contains("0 of 4 abscissae"), "{text}");
        assert!(text.contains("censored"));
        assert!(!text.contains("auxiliary curve"));
        assert!(CensorReason::NoAuxiliaryCurve { n: 4 }.to_string().contains("order 9"));
        assert!(CensorReason::PlantedDrawExhausted { draws: 4000 }.to_string().contains("4000"));
    }

    #[test]
    fn csv_columns_exist_in_a_real_row() {
        // A row built by the same code path the CSV reads from.
        let row = j::obj(&[
            j::s("cell", "x"),
            j::n("p", 7u64),
            j::n("m", 2u64),
            j::n("N", 4u64),
            j::s("set", "flat"),
            j::s("presentation", "qrs"),
            j::s("target_kind", "planted"),
            j::n("replicate", 0u64),
            j::n("nvars", 4u64),
            j::n("n_equations", 5u64),
            j::n("system_max_total_degree", 4u64),
            j::s("msolve_status", "ok"),
            j::n("solving_degree", 5u64),
            j::b("solving_degree_is_lower_bound", false),
            j::n("macaulay_width", 10u64),
            j::n("max_matrix_cols", 10u64),
            j::f("msolve_elapsed_s", 0.1),
            j::s("oracle_vs_msolve", "agree"),
        ]);
        for k in CSV_COLS {
            assert!(j::field_of(&row, k).is_some(), "column {k} missing");
        }
    }
}
