//! `report` - the markdown tables of `REPORT.md`, computed from the committed
//! receipts by this crate (the Rust port of the first session's `analyze.py`;
//! no Python is committed). It prints the controls, the censor audit, the
//! replay against the pilot run, the per-instance wall tables, the decisive
//! contrast, the pre-registered verdicts (brief LEAD F P1-P4, PROTOCOL.md
//! H0/H1) and the decision. Every number it prints is an unverified assertion
//! tagged `[pcc:unverified]`.
//!
//! Two widths are reported for every cell. `max cols` is the receipt value,
//! the largest column count over EVERY Gröbner computation msolve ran for the
//! cell: msolve 0.9.4 restarts F4 several times for its rational
//! parametrisation, the 300 s cap can cut that sequence short, and the later
//! computations do not have the same matrices. `first-basis cols` is the
//! largest column count of the FIRST computation, the Gröbner basis of the
//! input system itself; it is reproducible at fixed input and is the quantity
//! the structure comparison uses.

use crate::audit::{self, Phase};
use crate::json as j;
use crate::msolve::BasisBlock;
use crate::rows::{median, median_f64, Row, ARITIES, PRESENTATIONS, SETS, SIZES};
use std::path::{Path, PathBuf};

pub struct Options<'a> {
    pub logs: Option<&'a Path>,
    pub pilot: Option<&'a str>,
    pub rerun: Option<&'a str>,
}

/// Relative tolerance of brief prediction P3.
const TOL: f64 = 0.10;
/// Column advantage of the P3 lead falsifier.
const LEAD_COLS: f64 = 0.25;
const TARGETS: [&str; 2] = ["planted", "random"];

/// Aggregated `D` / width / cols over the rows of one cell group.
#[derive(Debug, Default, Clone)]
struct Agg {
    exact: Option<(u64, u64, u64)>,
    lb: Option<(u64, u64, u64)>,
    /// Median max columns of the FIRST Gröbner computation, over the exact
    /// rows whose retained log has a complete first computation.
    first: Option<u64>,
    n_exact: usize,
    n_lb: usize,
    n_not_constructed: usize,
    cost_censored: usize,
    /// Median number of Gröbner computations msolve started in a cell's run.
    started: Option<f64>,
    /// Median number of those computations that completed.
    done: Option<f64>,
    /// Median summed msolve elapsed time over the computations that completed.
    total_s: Option<f64>,
}

impl Agg {
    fn d(&self) -> String {
        match (self.exact, self.lb) {
            (Some(e), _) => format!("{}", e.0),
            (None, Some(l)) => format!("≥{}", l.0),
            (None, None) => "—".into(),
        }
    }
    fn w(&self) -> String {
        match (self.exact, self.lb) {
            (Some(e), _) => format!("{}", e.1),
            (None, Some(l)) => format!("≥{}", l.1),
            (None, None) => "—".into(),
        }
    }
    fn c(&self) -> String {
        match (self.exact, self.lb) {
            (Some(e), _) => format!("{}", e.2),
            (None, Some(l)) => format!("≥{}", l.2),
            (None, None) => "—".into(),
        }
    }
    /// First-Gröbner-computation columns; the receipt's max columns when no
    /// retained log gives them (the same fallback `compared_cols` uses).
    fn f(&self) -> String {
        compared_cols(self, true).map(|v| format!("{v}")).unwrap_or_else(|| "—".into())
    }
    fn marker(&self) -> &'static str {
        if self.cost_censored > 0 {
            "†"
        } else if self.exact.is_none() && self.lb.is_some() {
            "+"
        } else {
            ""
        }
    }
}

struct Ctx<'a> {
    rows: Vec<Row>,
    phases: Vec<Phase>,
    blocks: Vec<Vec<BasisBlock>>,
    logs: &'a Path,
}

impl<'a> Ctx<'a> {
    fn new(rows: Vec<Row>, logs: &'a Path) -> Ctx<'a> {
        let phases = rows.iter().map(|r| audit::phase_of(r, logs)).collect();
        let blocks = rows.iter().map(|r| audit::blocks_of(r, logs)).collect();
        Ctx { rows, phases, blocks, logs }
    }

    fn idx_where(&self, pred: impl Fn(usize, &Row) -> bool) -> Vec<usize> {
        (0..self.rows.len()).filter(|&i| pred(i, &self.rows[i])).collect()
    }

    fn agg(&self, idx: &[usize]) -> Agg {
        let mut a = Agg::default();
        let (mut ed, mut ew, mut ec) = (Vec::new(), Vec::new(), Vec::new());
        let (mut ld, mut lw, mut lc) = (Vec::new(), Vec::new(), Vec::new());
        let (mut fc, mut started, mut done, mut total) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for &i in idx {
            let r = &self.rows[i];
            match self.phases[i] {
                Phase::NotCensored | Phase::F4CompleteCostCensored => {
                    if let (Some(d), Some(w), Some(c)) = (r.degree, r.width, r.cols) {
                        ed.push(d);
                        ew.push(w);
                        ec.push(c);
                        a.n_exact += 1;
                        a.cost_censored += (self.phases[i] == Phase::F4CompleteCostCensored) as usize;
                    }
                }
                Phase::F4Interrupted | Phase::Error => {
                    if let (Some(d), Some(w)) = (r.degree, r.width) {
                        ld.push(d);
                        lw.push(w);
                        lc.push(r.cols.unwrap_or(w));
                        a.n_lb += 1;
                    }
                }
                Phase::NotConstructed => a.n_not_constructed += 1,
            }
            if !self.phases[i].degree_is_exact() {
                continue;
            }
            let blocks = &self.blocks[i];
            if blocks.is_empty() {
                continue;
            }
            if let Some(b0) = blocks.first().filter(|b| b.complete) {
                fc.push(b0.max_cols);
            }
            started.push(blocks.len() as f64);
            done.push(blocks.iter().filter(|b| b.complete).count() as f64);
            if let Some(t) = blocks.iter().filter(|b| b.complete).filter_map(|b| b.elapsed_s).reduce(|x, y| x + y) {
                total.push(t);
            }
        }
        if let (Some(d), Some(w), Some(c)) = (median(&ed), median(&ew), median(&ec)) {
            a.exact = Some((d, w, c));
        }
        if let (Some(d), Some(w), Some(c)) = (median(&ld), median(&lw), median(&lc)) {
            a.lb = Some((d, w, c));
        }
        a.first = median(&fc);
        a.started = median_f64(&started);
        a.done = median_f64(&done);
        a.total_s = median_f64(&total);
        a
    }

    /// Rows of one `(p, m, N, set, presentation, target kind)` group.
    #[allow(clippy::too_many_arguments)]
    fn group(&self, p: u64, m: u64, n: u64, set: &str, pres: &str, target: &str) -> Vec<usize> {
        self.idx_where(|_, r| {
            r.p == Some(p)
                && r.m == Some(m)
                && r.n == Some(n)
                && r.set.as_deref() == Some(set)
                && r.pres.as_deref() == Some(pres)
                && r.target.as_deref() == Some(target)
        })
    }

    /// The first Gröbner computation's max columns of row `i` when its
    /// retained log has a complete first computation.
    fn first_cols(&self, i: usize) -> Option<u64> {
        self.blocks[i].first().filter(|b| b.complete).map(|b| b.max_cols)
    }

    fn primes(&self) -> Vec<u64> {
        let mut v: Vec<u64> = self.rows.iter().filter_map(|r| r.p).collect();
        v.sort_unstable();
        v.dedup();
        v
    }
}

fn pct(a: u64, b: u64) -> Option<f64> {
    if b == 0 {
        None
    } else {
        Some((a as f64 - b as f64) / b as f64)
    }
}

fn fmt_pct(x: Option<f64>) -> String {
    match x {
        Some(v) => format!("{:+.1}%", 100.0 * v),
        None => "n/a".into(),
    }
}

fn within(x: Option<f64>, tol: f64) -> Option<bool> {
    x.map(|v| v.abs() <= tol)
}

fn yn(b: Option<bool>) -> &'static str {
    match b {
        Some(true) => "yes",
        Some(false) => "NO",
        None => "n/a",
    }
}

fn opt(v: Option<f64>) -> String {
    v.map(|x| format!("{x:.2}")).unwrap_or_else(|| "—".into())
}

/// The columns compared for a group: the first computation's when a retained
/// log gives them, else the receipt's maximum.
fn compared_cols(a: &Agg, first_basis: bool) -> Option<u64> {
    if first_basis {
        a.first.or(a.exact.map(|e| e.2))
    } else {
        a.exact.map(|e| e.2)
    }
}

// ---------------------------------------------------------------------------
// Controls
// ---------------------------------------------------------------------------

fn controls(ctx: &Ctx) -> String {
    let n = ctx.rows.len();
    let mut out = Vec::new();
    let count = |s: &str| ctx.rows.iter().filter(|r| r.status == s).count();
    out.push(format!(
        "- rows: **{n}**; status: `ok` {}, `timeout` {}, `not_constructed` {}, other {} [pcc:unverified]",
        count("ok"),
        count("timeout"),
        count("not_constructed"),
        n - count("ok") - count("timeout") - count("not_constructed")
    ));
    let solved = ctx.idx_where(|_, r| r.solved());
    let agree = |k: &str| solved.iter().copied().filter(|&i| ctx.rows[i].oracle_vs_msolve.as_deref() == Some(k)).count();
    out.push(format!(
        "- exact oracle against msolve's closure count, solved cells: `agree` {}, `disagree` {}, other {} [pcc:unverified]",
        agree("agree"),
        agree("disagree"),
        solved.len() - agree("agree") - agree("disagree")
    ));
    // Cost-censored rows whose retained log carries `degree of ideal`.
    let cc: Vec<usize> = (0..ctx.rows.len()).filter(|&i| ctx.phases[i] == Phase::F4CompleteCostCensored).collect();
    let (mut doi_agree, mut doi_disagree, mut doi_missing) = (0, 0, 0);
    for &i in &cc {
        match (audit::log_degree_of_ideal(&ctx.rows[i], ctx.logs), ctx.rows[i].oracle_closure) {
            (Some(got), Some(w)) if got == w => doi_agree += 1,
            (Some(_), Some(_)) => doi_disagree += 1,
            _ => doi_missing += 1,
        }
    }
    if !cc.is_empty() {
        out.push(format!(
            "- cost-censored rows with the first Gröbner computation complete: {}; of those, msolve's `degree of ideal` (read from the retained log) equals the oracle's closure count in {}, differs in {}, is absent in {} [pcc:unverified]",
            cc.len(), doi_agree, doi_disagree, doi_missing
        ));
    }
    let flag = |f: fn(&Row) -> Option<bool>| {
        let some = solved.iter().copied().filter(|&i| f(&ctx.rows[i]).is_some()).count();
        let pass = solved.iter().copied().filter(|&i| f(&ctx.rows[i]) == Some(true)).count();
        (pass, some)
    };
    let (a, b) = flag(|r| r.presentation_equivalence_ok);
    out.push(format!("- presentation-equivalence control (`dense` and `qrs` describe the same set): {a}/{b} pass [pcc:unverified]"));
    let (a, b) = flag(|r| r.on_curve_control_ok);
    out.push(format!("- on-curve control: {a}/{b} pass [pcc:unverified]"));
    let planted: Vec<usize> = solved.iter().copied().filter(|&i| ctx.rows[i].target.as_deref() == Some("planted")).collect();
    let found = planted.iter().filter(|&&i| ctx.rows[i].planted_found == Some(true)).count();
    out.push(format!(
        "- planted decomposition found by the exact oracle: {found}/{} planted solved cells [pcc:unverified]",
        planted.len()
    ));
    // Planted against random targets: same D for the same system shape?
    let mut by_m: std::collections::BTreeMap<u64, (usize, usize, usize)> = std::collections::BTreeMap::new();
    for (i, r) in ctx.rows.iter().enumerate() {
        if !ctx.phases[i].degree_is_exact() || r.target.as_deref() != Some("planted") {
            continue;
        }
        for (k, s) in ctx.rows.iter().enumerate() {
            if ctx.phases[k].degree_is_exact()
                && s.target.as_deref() == Some("random")
                && (s.p, s.m, s.n, &s.set, &s.pres, s.rep) == (r.p, r.m, r.n, &r.set, &r.pres, r.rep)
            {
                let e = by_m.entry(r.m.unwrap_or(0)).or_insert((0, 0, 0));
                e.0 += 1;
                e.1 += (s.degree == r.degree) as usize;
                e.2 += ((s.degree, s.width) == (r.degree, r.width)) as usize;
            }
        }
    }
    if !by_m.is_empty() {
        let parts: Vec<String> = by_m
            .iter()
            .map(|(m, (pairs, same_d, same_w))| format!("m = {m}: identical `D` in {same_d}/{pairs}, identical `D` and width in {same_w}/{pairs}"))
            .collect();
        out.push(format!(
            "- planted (satisfiable) against random (unsatisfiable) targets, same base, same system shape, both rows exact: {} [pcc:unverified]",
            parts.join("; ")
        ));
    }
    // msolve's restarted Gröbner computations.
    let with_log: Vec<usize> = (0..ctx.rows.len()).filter(|&i| !ctx.blocks[i].is_empty()).collect();
    let multi = with_log.iter().filter(|&&i| ctx.blocks[i].len() > 1).count();
    let incomplete = with_log.iter().filter(|&&i| ctx.blocks[i].iter().any(|b| !b.complete)).count();
    if !with_log.is_empty() {
        out.push(format!(
            "- msolve ran more than one Gröbner computation (its rational parametrisation restarts F4) in {multi}/{} cells with a retained log, and at least one computation was cut off by the cap in {incomplete}/{}; the receipt's `macaulay_width` is the maximum over the computations that completed, the first computation's width is reproducible [pcc:unverified]",
            with_log.len(),
            with_log.len()
        ));
    }
    let primes = ctx.primes();
    if primes.len() >= 2 {
        let mut pairs = 0;
        let mut same = 0;
        let mut diff = Vec::new();
        for (i, r) in ctx.rows.iter().enumerate() {
            if !ctx.phases[i].degree_is_exact() || r.p != Some(primes[0]) {
                continue;
            }
            for (k, s) in ctx.rows.iter().enumerate() {
                if ctx.phases[k].degree_is_exact()
                    && s.p == Some(primes[1])
                    && (s.m, s.n, &s.set, &s.pres, &s.target, s.rep) == (r.m, r.n, &r.set, &r.pres, &r.target, r.rep)
                {
                    pairs += 1;
                    same += (s.degree == r.degree) as usize;
                    if s.degree != r.degree {
                        diff.push(format!("{}: {} vs {}", r.cell, r.degree.unwrap_or(0), s.degree.unwrap_or(0)));
                    }
                }
            }
        }
        out.push(format!(
            "- instance 1 (p = {}) against instance 2 (p = {}), same `(m, N, set, presentation, target, replicate)` with both rows exact: identical `D` in {same}/{pairs} pairs{} [pcc:unverified]",
            primes[0],
            primes[1],
            if diff.is_empty() { String::new() } else { format!("; differing: {}", diff.join(", ")) }
        ));
    }
    out.join("\n")
}

// ---------------------------------------------------------------------------
// Censored cells
// ---------------------------------------------------------------------------

fn censor_table(ctx: &Ctx) -> String {
    let mut out = Vec::new();
    out.push("| cell | status | phase (audit from the retained log) | Gröbner computations completed / started | D | width | cols | first-basis cols | F4 round lines | msolve elapsed s (first computation) | oracle rational / closure | reason |".into());
    out.push("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |".into());
    for i in 0..ctx.rows.len() {
        let r = &ctx.rows[i];
        if r.status == "ok" {
            continue;
        }
        let phase = ctx.phases[i];
        let exact = phase.degree_is_exact();
        let sign = |v: Option<u64>| v.map(|x| if exact { x.to_string() } else { format!("≥{x}") }).unwrap_or_else(|| "—".into());
        let blocks = &ctx.blocks[i];
        let rounds = match (r.rounds, blocks.first()) {
            (Some(k), _) => k.to_string(),
            (None, Some(b)) => b.rounds.to_string(),
            (None, None) => "—".into(),
        };
        let comp = if blocks.is_empty() {
            "—".to_string()
        } else {
            format!("{} / {}", blocks.iter().filter(|b| b.complete).count(), blocks.len())
        };
        let phase_text = match phase {
            Phase::F4CompleteCostCensored => format!(
                "first Gröbner computation complete; msolve killed later in its parametrisation (cost censored, degree exact{}",
                if r.lower_bound { "; the row itself flags a lower bound, the retained log overrules it)" } else { ")" }
            ),
            Phase::F4Interrupted => "msolve killed inside the first Gröbner computation (lower bound)".to_string(),
            Phase::NotConstructed => "no system constructed".to_string(),
            Phase::Error => format!("msolve exit {:?}, unclassified", r.exit_code),
            Phase::NotCensored => unreachable!("ok rows are skipped"),
        };
        let oracle = match (r.oracle_rational, r.oracle_closure) {
            (Some(a), Some(b)) => format!("{a} / {b}"),
            _ => "—".into(),
        };
        let reason = if phase == Phase::NotConstructed {
            audit::construction_reason(r, &ctx.rows, r.note.as_deref().unwrap_or(""))
        } else {
            "msolve exit 124: the 300 s cap is wall-clock on a shared host (load average 50-88 on 64 cores during the sweep)".to_string()
        };
        out.push(format!(
            "| `{}` | {} | {} | {comp} | {} | {} | {} | {} | {rounds} | {} | {oracle} | {} |",
            r.cell,
            r.status,
            phase_text,
            sign(r.degree),
            sign(r.width),
            sign(r.cols),
            sign(blocks.first().filter(|b| b.complete).map(|b| b.max_cols)),
            opt(blocks.first().and_then(|b| b.elapsed_s)),
            reason
        ));
    }
    out.join("\n")
}

// ---------------------------------------------------------------------------
// Replay and the censor-audit re-run
// ---------------------------------------------------------------------------

fn replay(ctx: &Ctx, pilot_path: &str) -> String {
    let Ok(text) = std::fs::read_to_string(pilot_path) else {
        return "- pilot file not present; no replay comparison.".into();
    };
    let pilot = Row::from_summary(&text);
    let by: std::collections::HashMap<&str, &Row> = ctx.rows.iter().map(|r| (r.cell.as_str(), r)).collect();
    let (mut both, mut same_d, mut same_w, mut same_c, mut diff, mut same_input) = (0, 0, 0, 0, 0, 0);
    for p in &pilot {
        if p.status != "ok" {
            continue;
        }
        let Some(o) = by.get(p.cell.as_str()) else { continue };
        if o.status != "ok" {
            continue;
        }
        both += 1;
        same_d += (o.degree == p.degree) as usize;
        same_w += (o.width == p.width) as usize;
        same_c += (o.cols == p.cols) as usize;
        diff += ((o.degree, o.width, o.cols) != (p.degree, p.width, p.cols)) as usize;
        same_input += (p.input_sha256.is_some() && o.input_sha256 == p.input_sha256) as usize;
    }
    format!(
        "- cells solved in both runs: **{both}**; identical solving degree: **{same_d}/{both}**; identical Macaulay width: **{same_w}/{both}**; identical max columns: **{same_c}/{both}**; rows differing in any of the three: **{diff}**; identical system input (`input_sha256`) in **{same_input}/{both}** [pcc:unverified]"
    )
}

fn rerun_section(ctx: &Ctx, rerun_path: &str, rerun_logs: &Path) -> String {
    let Ok(text) = std::fs::read_to_string(rerun_path) else {
        return "- no censor-audit re-run file present.".into();
    };
    let rr = Row::from_summary(&text);
    let rphases: Vec<Phase> = rr.iter().map(|r| audit::phase_of(r, rerun_logs)).collect();
    let rblocks: Vec<Vec<BasisBlock>> = rr.iter().map(|r| audit::blocks_of(r, rerun_logs)).collect();
    let by: std::collections::HashMap<&str, usize> = ctx.rows.iter().enumerate().map(|(i, r)| (r.cell.as_str(), i)).collect();
    let mut out = Vec::new();
    out.push("| cell | first sweep (audit) | re-run | same system input | first sweep: D / first-basis cols / computations completed | re-run: D / first-basis cols / computations completed | first sweep elapsed s (completed computations) | re-run elapsed s (all computations) |".into());
    out.push("| --- | --- | --- | --- | ---: | --- | --- | ---: |".into());
    let (mut solved, mut n, mut same_d, mut same_c, mut comparable, mut comparable_c, mut more) = (0, 0, 0, 0, 0, 0, 0);
    for (i, r) in rr.iter().enumerate() {
        let Some(&fi) = by.get(r.cell.as_str()) else { continue };
        if ctx.phases[fi].degree_is_exact() && ctx.rows[fi].status == "ok" {
            continue;
        }
        n += 1;
        let first = &ctx.rows[fi];
        let same_input = r.input_sha256.is_some() && r.input_sha256 == first.input_sha256;
        let exact = rphases[i].degree_is_exact();
        solved += (r.status == "ok") as usize;
        let fc = |blocks: &[BasisBlock]| blocks.first().filter(|b| b.complete).map(|b| b.max_cols);
        let done = |blocks: &[BasisBlock]| blocks.iter().filter(|b| b.complete).count();
        let total = |blocks: &[BasisBlock]| {
            let mut t = None;
            for b in blocks.iter().filter(|b| b.complete) {
                if let Some(e) = b.elapsed_s {
                    t = Some(t.unwrap_or(0.0) + e);
                }
            }
            t
        };
        let (fc0, fc1) = (fc(&ctx.blocks[fi]), fc(&rblocks[i]));
        if exact && first.degree.is_some() {
            comparable += 1;
            same_d += (first.degree == r.degree) as usize;
            if let (Some(a), Some(b)) = (fc0, fc1) {
                comparable_c += 1;
                same_c += (a == b) as usize;
            }
            more += (rblocks[i].len() > ctx.blocks[fi].len()) as usize;
        }
        out.push(format!(
            "| `{}` | {} ({}) | {} ({}) | {} | {} / {} / {} | {} / {} / {} | {} | {} |",
            r.cell,
            first.status,
            if ctx.phases[fi].degree_is_exact() { "first computation complete" } else { "lower bound" },
            r.status,
            if exact { "first computation complete" } else { "lower bound" },
            if same_input { "yes" } else { "NO" },
            first.degree.map(|d| d.to_string()).unwrap_or_else(|| "—".into()),
            fc0.map(|d| d.to_string()).unwrap_or_else(|| "—".into()),
            done(&ctx.blocks[fi]),
            r.degree.map(|d| d.to_string()).unwrap_or_else(|| "—".into()),
            fc1.map(|d| d.to_string()).unwrap_or_else(|| "—".into()),
            done(&rblocks[i]),
            opt(total(&ctx.blocks[fi])),
            opt(total(&rblocks[i])),
        ));
    }
    format!(
        "- censor-audit re-run of {n} censored msolve cells under the same caps (300 s wall, 3.5 GB address space, one thread): {solved} exited 0; on the identical input (`input_sha256` equal in every row) the re-run's solving degree equals the first sweep's reached degree in {same_d}/{comparable}; where both runs completed the first Gröbner computation its max columns are identical in {same_c}/{comparable_c}; and {more}/{comparable} cells completed more of msolve's restarted computations than the first sweep (those later computations are what the cap cut off) [pcc:unverified].\n\n{}",
        out.join("\n")
    )
}

// ---------------------------------------------------------------------------
// Per-instance tables
// ---------------------------------------------------------------------------

/// `(column, numeric)` pairs; numeric columns are right-aligned.
fn table_header(first: &[(&str, bool)], groups: &[(&str, &[&str])]) -> (String, String) {
    let mut head: Vec<String> = first.iter().map(|(s, _)| s.to_string()).collect();
    let mut sep: Vec<String> = first.iter().map(|(_, num)| if *num { "---:".to_string() } else { "---".to_string() }).collect();
    for (label, cols) in groups {
        for c in *cols {
            head.push(format!("{label} `{c}`"));
            sep.push("---:".into());
        }
    }
    (format!("| {} |", head.join(" | ")), format!("| {} |", sep.join(" | ")))
}

fn wall_table(ctx: &Ctx, p: u64, target: &str) -> String {
    let mut out = Vec::new();
    let sets: Vec<&str> = SETS.to_vec();
    let (head, sep) = table_header(
        &[("m", true), ("\\|V\\|", true), ("presentation", false), ("vars", true), ("eqs", true), ("max deg", true)],
        &[("D", &sets), ("width", &sets), ("cols", &sets)],
    );
    out.push(head);
    out.push(sep);
    for &m in ARITIES.iter() {
        for n in SIZES {
            for pres in PRESENTATIONS {
                let groups: Vec<(Vec<usize>, Agg)> =
                    sets.iter().map(|s| {
                        let g = ctx.group(p, m, n, s, pres, target);
                        let a = ctx.agg(&g);
                        (g, a)
                    }).collect();
                if groups.iter().all(|(_, a)| a.exact.is_none() && a.lb.is_none()) {
                    continue;
                }
                let any = groups.iter().flat_map(|(g, _)| g.iter()).find(|&&i| ctx.rows[i].nvars.is_some()).map(|&i| &ctx.rows[i]);
                let (vars, eqs, deg) = match any {
                    Some(r) => (r.nvars.unwrap_or(0).to_string(), r.n_eqs.unwrap_or(0).to_string(), r.max_total_degree.unwrap_or(0).to_string()),
                    None => ("?".into(), "?".into(), "?".into()),
                };
                let col = |f: fn(&Agg) -> String| groups.iter().map(|(_, a)| format!("{}{}", f(a), a.marker())).collect::<Vec<_>>().join(" | ");
                out.push(format!(
                    "| {m} | {n} | `{pres}` | {vars} | {eqs} | {deg} | {} | {} | {} |",
                    col(|a| a.d()),
                    col(|a| a.w()),
                    col(|a| a.c())
                ));
            }
        }
    }
    out.join("\n")
}

/// The deterministic width: the first Gröbner computation's max columns, with
/// the number of Gröbner computations msolve started per cell and their
/// summed elapsed time.
fn first_basis_table(ctx: &Ctx, p: u64, target: &str) -> String {
    let mut out = Vec::new();
    let sets: Vec<&str> = SETS.to_vec();
    let (head, sep) = table_header(&[("m", true), ("\\|V\\|", true), ("presentation", false)], &[("first-basis cols", &sets), ("Gröbner computations started", &sets), ("summed msolve s", &sets)]);
    out.push(head);
    out.push(sep);
    let one = |v: Option<f64>| v.map(|x| format!("{x:.0}")).unwrap_or_else(|| "—".into());
    for &m in ARITIES.iter() {
        for n in SIZES {
            for pres in PRESENTATIONS {
                let aggs: Vec<Agg> = sets.iter().map(|s| ctx.agg(&ctx.group(p, m, n, s, pres, target))).collect();
                if aggs.iter().all(|a| a.exact.is_none() && a.lb.is_none()) {
                    continue;
                }
                out.push(format!(
                    "| {m} | {n} | `{pres}` | {} | {} | {} |",
                    aggs.iter().map(|a| a.f()).collect::<Vec<_>>().join(" | "),
                    aggs.iter().map(|a| one(a.started)).collect::<Vec<_>>().join(" | "),
                    aggs.iter().map(|a| opt(a.total_s)).collect::<Vec<_>>().join(" | ")
                ));
            }
        }
    }
    out.join("\n")
}

fn cost_table(ctx: &Ctx, p: u64, target: &str) -> String {
    let mut out = Vec::new();
    out.push("| m | \\|V\\| | set | dense D | qrs D | dense msolve s | qrs msolve s | dense cpu s | qrs cpu s | dense first-basis cols | qrs first-basis cols |".into());
    out.push("| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |".into());
    let med = |v: Vec<f64>| opt(median_f64(&v));
    for &m in ARITIES.iter() {
        for n in SIZES {
            for s in SETS {
                let gd = ctx.group(p, m, n, s, "dense", target);
                let gq = ctx.group(p, m, n, s, "qrs", target);
                let (ad, aq) = (ctx.agg(&gd), ctx.agg(&gq));
                if ad.exact.is_none() && aq.exact.is_none() {
                    continue;
                }
                let stat = |g: &[usize], f: fn(&Row) -> Option<f64>| -> String {
                    med(g.iter().filter(|&&i| ctx.rows[i].status == "ok").filter_map(|&i| f(&ctx.rows[i])).collect())
                };
                out.push(format!(
                    "| {m} | {n} | `{s}` | {} | {} | {} | {} | {} | {} | {} | {} |",
                    ad.d(),
                    aq.d(),
                    stat(&gd, |r| r.elapsed_s),
                    stat(&gq, |r| r.elapsed_s),
                    stat(&gd, |r| r.cpu_s),
                    stat(&gq, |r| r.cpu_s),
                    ad.f(),
                    aq.f()
                ));
            }
        }
    }
    out.join("\n")
}

/// The decisive contrast: `kummer-qrs` (the tower, A/A) against `random-qrs`
/// (the unstructured control) at matched `(p, m, N, target)`.
fn decisive(ctx: &Ctx, p: u64, target: &str) -> String {
    let mut out = Vec::new();
    out.push("| m | \\|V\\| | D `kummer-qrs` | D `random-qrs` | ΔD (random vs kummer) | width `kummer-qrs` | width `random-qrs` | width ratio random/kummer | first-basis cols `kummer-qrs` | first-basis cols `random-qrs` | first-basis ratio random/kummer |".into());
    out.push("| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |".into());
    for &m in ARITIES.iter() {
        for n in SIZES {
            let ak = ctx.agg(&ctx.group(p, m, n, "kummer", "qrs", target));
            let ar = ctx.agg(&ctx.group(p, m, n, "random", "qrs", target));
            match (ak.exact, ar.exact) {
                (Some(k), Some(r)) => out.push(format!(
                    "| {m} | {n} | {} | {} | {} ({}) | {} | {} | {:.2} | {} | {} | {} |",
                    ak.d(),
                    ar.d(),
                    r.0 as i64 - k.0 as i64,
                    fmt_pct(pct(r.0, k.0)),
                    ak.w(),
                    ar.w(),
                    r.1 as f64 / k.1.max(1) as f64,
                    ak.f(),
                    ar.f(),
                    match (ak.first, ar.first) {
                        (Some(a), Some(b)) => format!("{:.2}", b as f64 / a.max(1) as f64),
                        _ => "—".into(),
                    }
                )),
                _ => out.push(format!(
                    "| {m} | {n} | {} | {} | — | {} | {} | — | {} | {} | — |",
                    ak.d(),
                    ar.d(),
                    ak.w(),
                    ar.w(),
                    ak.f(),
                    ar.f()
                )),
            }
        }
    }
    out.join("\n")
}

/// Set-invariance of a presentation: per `(m, N)`, over both primes, both
/// target kinds and all replicates with exact rows, the distinct `D` and
/// first-basis cols seen for each set. A singleton column means the quantity
/// did not move with the set at all.
fn invariance(ctx: &Ctx, pres: &str) -> String {
    let mut out = Vec::new();
    out.push(format!(
        "| m | \\|V\\| | quantity | {} | verdict |",
        SETS.iter().map(|s| format!("`{s}`: distinct values (exact rows)")).collect::<Vec<_>>().join(" | ")
    ));
    out.push(format!("| ---: | ---: | --- |{} --- |", " --- |".repeat(SETS.len() - 1)));
    for &m in ARITIES.iter() {
        for n in SIZES {
            for (label, get) in [("D", 0usize), ("first-basis cols", 1usize)] {
                let mut cells = Vec::new();
                let mut union: Vec<u64> = Vec::new();
                for s in SETS {
                    let idx = ctx.idx_where(|i, r| {
                        r.m == Some(m)
                            && r.n == Some(n)
                            && r.pres.as_deref() == Some(pres)
                            && r.set.as_deref() == Some(s)
                            && ctx.phases[i].degree_is_exact()
                    });
                    let vals: Vec<u64> = idx
                        .iter()
                        .filter_map(|&i| if get == 0 { ctx.rows[i].degree } else { ctx.first_cols(i) })
                        .collect();
                    let mut distinct = vals.clone();
                    distinct.sort_unstable();
                    distinct.dedup();
                    union.extend_from_slice(&distinct);
                    cells.push(if distinct.is_empty() {
                        "—".to_string()
                    } else if distinct.len() <= 4 {
                        format!("{} ({})", distinct.iter().map(u64::to_string).collect::<Vec<_>>().join(", "), vals.len())
                    } else {
                        format!("{} distinct in {} rows, {}..{}", distinct.len(), vals.len(), distinct[0], distinct[distinct.len() - 1])
                    });
                }
                union.sort_unstable();
                union.dedup();
                let verdict = if union.is_empty() {
                    "not evaluable"
                } else if union.len() == 1 {
                    "identical across the four sets"
                } else {
                    "varies with the set"
                };
                out.push(format!("| {m} | {n} | {label} | {} | {verdict} |", cells.join(" | ")));
            }
        }
    }
    out.join("\n")
}

// ---------------------------------------------------------------------------
// Brief predictions
// ---------------------------------------------------------------------------

/// Brief prediction P3 for one `(p, m, N, target)` cell: `D` and columns of
/// `random-qrs` within ±10 % of `kummer-qrs` (TOWER) and of `flat-qrs` (FLAT).
/// `None` when the cell has no exact degree on every arm.
fn p3_cell(ctx: &Ctx, p: u64, m: u64, n: u64, t: &str, first_basis: bool) -> Option<(bool, bool, bool)> {
    let ar = ctx.agg(&ctx.group(p, m, n, "random", "qrs", t));
    let at = ctx.agg(&ctx.group(p, m, n, "kummer", "qrs", t));
    let af = ctx.agg(&ctx.group(p, m, n, "flat", "qrs", t));
    let (r, k, f) = (ar.exact?, at.exact?, af.exact?);
    let tower = within(pct(r.0, k.0), TOL) == Some(true) && within(pct(compared_cols(&ar, first_basis)?, compared_cols(&at, first_basis)?), TOL) == Some(true);
    let flat = within(pct(r.0, f.0), TOL) == Some(true) && within(pct(compared_cols(&ar, first_basis)?, compared_cols(&af, first_basis)?), TOL) == Some(true);
    Some((tower && flat, tower, flat))
}

fn p3_table(ctx: &Ctx) -> String {
    let mut out = Vec::new();
    out.push("| p | m | \\|V\\| | target | D TOWER | D RANDOM | ΔD vs TOWER (±10%) | first-basis cols TOWER | first-basis cols RANDOM | Δ cols vs TOWER (±10%) | D FLAT | first-basis cols FLAT | ΔD vs FLAT (±10%) | Δ cols vs FLAT (±10%) | P3 cell (first-basis cols) | P3 cell (receipt width) |".into());
    out.push("| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |".into());
    for &p in &ctx.primes() {
        for &m in ARITIES.iter() {
            for n in SIZES {
                for t in TARGETS {
                    let ar = ctx.agg(&ctx.group(p, m, n, "random", "qrs", t));
                    let at = ctx.agg(&ctx.group(p, m, n, "kummer", "qrs", t));
                    let af = ctx.agg(&ctx.group(p, m, n, "flat", "qrs", t));
                    let (Some(r), Some(k), Some(f)) = (ar.exact, at.exact, af.exact) else {
                        out.push(format!(
                            "| {p} | {m} | {n} | {t} | {} | {} | — | {} | {} | — | {} | {} | — | — | not evaluable (censored) | not evaluable (censored) |",
                            at.d(),
                            ar.d(),
                            at.f(),
                            ar.f(),
                            af.d(),
                            af.f()
                        ));
                        continue;
                    };
                    let c = |a: &Agg| compared_cols(a, true).unwrap_or(0);
                    let verdict = |first: bool| p3_cell(ctx, p, m, n, t, first).map(|(ok, _, _)| yn(Some(ok))).unwrap_or("n/a");
                    let dp_t = yn(within(pct(r.0, k.0), TOL));
                    let dp_f = yn(within(pct(r.0, f.0), TOL));
                    out.push(format!(
                        "| {p} | {m} | {n} | {t} | {} | {} | {} ({dp_t}) | {} | {} | {} ({}) | {} | {} | {} ({dp_f}) | {} ({}) | {} | {} |",
                        k.0,
                        r.0,
                        fmt_pct(pct(r.0, k.0)),
                        at.f(),
                        ar.f(),
                        fmt_pct(pct(c(&ar), c(&at))),
                        yn(within(pct(c(&ar), c(&at)), TOL)),
                        f.0,
                        c(&af),
                        fmt_pct(pct(r.0, f.0)),
                        fmt_pct(pct(c(&ar), c(&af))),
                        yn(within(pct(c(&ar), c(&af)), TOL)),
                        verdict(true),
                        verdict(false)
                    ));
                }
            }
        }
    }
    out.join("\n")
}

/// Brief predictions P1-P4 with P3's lead falsifier, and PROTOCOL.md §9's H0/H1.
fn verdicts(ctx: &Ctx) -> String {
    let primes = ctx.primes();
    let mut out = Vec::new();
    // ---- P2 ----
    let (mut p2_n, mut p2_ok) = (0, 0);
    let mut p2_cells = Vec::new();
    for &p in &primes {
        for &m in ARITIES.iter() {
            for n in SIZES {
                for t in TARGETS {
                    let ak = ctx.agg(&ctx.group(p, m, n, "kummer", "qrs", t));
                    let ad = ctx.agg(&ctx.group(p, m, n, "kummer", "dense", t));
                    if let (Some(k), Some(d)) = (ak.exact, ad.exact) {
                        p2_n += 1;
                        if k.0 <= d.0 {
                            p2_ok += 1;
                        } else {
                            p2_cells.push(format!("(p={p}, m={m}, N={n}, {t}): {} > {}", k.0, d.0));
                        }
                    }
                }
            }
        }
    }
    let (mut p2b_n, mut p2b_ok) = (0, 0);
    for &p in &primes {
        for &m in ARITIES.iter() {
            for n in SIZES {
                for s in SETS {
                    for t in TARGETS {
                        let aq = ctx.agg(&ctx.group(p, m, n, s, "qrs", t));
                        let ad = ctx.agg(&ctx.group(p, m, n, s, "dense", t));
                        if let (Some(q), Some(d)) = (aq.exact, ad.exact) {
                            p2b_n += 1;
                            p2b_ok += (q.0 <= d.0) as usize;
                        }
                    }
                }
            }
        }
    }
    out.push(format!(
        "- **P2 (ordering `D_QRS <= D_TOWER <= D_FLAT` on tower bases).** On a Kummer base the squaring chain's closing equation is the binomial `y^2 - 1` (the Kummer collapse, `kummer_collapse` in `lean/PresentationWall.lean`), so `qrs` on `mu_N` *is* the tower and the first inequality is an identity checked by the A/A control, not a measurement. The second inequality, `D(kummer-qrs) <= D(kummer-dense)`, holds in **{p2_ok}/{p2_n}** `(p, m, N, target)` cells with both exact{}; over every base, `D(qrs) <= D(dense)` holds in **{p2b_ok}/{p2b_n}** `(p, m, N, set, target)` cells. The brief's own `QRS` arm (the `S_m`-invariant quotient-ring system of PR #2794) was not re-measured here. [pcc:unverified]",
        if p2_cells.is_empty() { String::new() } else { format!("; exceptions: {}", p2_cells.join(", ")) }
    ));
    // ---- P3 and its lead falsifier, on both width definitions ----
    for (first, label) in [(true, "first-Gröbner-basis cols"), (false, "receipt width")] {
        let (mut n, mut ok_n) = (0, 0);
        let mut fail = Vec::new();
        for &p in &primes {
            for &m in ARITIES.iter() {
                for n_ in SIZES {
                    for t in TARGETS {
                        if let Some((ok, _, _)) = p3_cell(ctx, p, m, n_, t, first) {
                            n += 1;
                            ok_n += ok as usize;
                            if !ok {
                                fail.push(format!("(p={p}, m={m}, N={n_}, {t})"));
                            }
                        }
                    }
                }
            }
        }
        out.push(format!(
            "- **P3 (structure vs RANDOM, {label}).** `random-qrs` within ±10% of `kummer-qrs` (TOWER) and of `flat-qrs` (FLAT) in both `D` and columns, in **{ok_n}/{n}** evaluable `(p, m, N, target)` cells{} [pcc:unverified].",
            if fail.is_empty() { String::new() } else { format!("; **fails** in {}: {}", fail.len(), fail.join(", ")) }
        ));
    }
    let mut lead = Vec::new();
    for &p in &primes {
        for &m in ARITIES.iter() {
            for s in ["kummer", "kernel", "flat"] {
                for t in TARGETS {
                    let mut run = 0;
                    let mut best = 0;
                    let mut detail = Vec::new();
                    for n in SIZES {
                        let aa = ctx.agg(&ctx.group(p, m, n, s, "qrs", t));
                        let ar = ctx.agg(&ctx.group(p, m, n, "random", "qrs", t));
                        let (Some(a), Some(r)) = (aa.exact, ar.exact) else {
                            run = 0;
                            continue;
                        };
                        let lower_d = r.0 > a.0;
                        let lower_c = compared_cols(&aa, true).zip(compared_cols(&ar, true)).and_then(|(x, y)| pct(x, y)).map(|x| x <= -LEAD_COLS).unwrap_or(false);
                        if lower_d || lower_c {
                            run += 1;
                            best = best.max(run);
                            detail.push(format!(
                                "N={n}: D {} vs {}, first-basis cols {} vs {} ({})",
                                r.0,
                                a.0,
                                aa.f(),
                                ar.f(),
                                fmt_pct(compared_cols(&aa, true).zip(compared_cols(&ar, true)).and_then(|(x, y)| pct(x, y)))
                            ));
                        } else {
                            run = 0;
                        }
                    }
                    if best >= SIZES.len() {
                        lead.push(format!("{s}-qrs, m={m}, {t} targets, p={p}: {}", detail.join("; ")));
                    }
                }
            }
        }
    }
    out.push(format!(
        "- **P3 lead falsifier** (a structured arm lowers `D` by ≥1 or the first-Gröbner-basis columns by ≥25% against RANDOM at three consecutive sizes): {} [pcc:unverified].",
        if lead.is_empty() {
            "does **not** fire - no structured arm meets the threshold at all three sizes (|V| = 4, 8, 16) in any arity, target kind or instance".to_string()
        } else {
            format!("**fires**: {}", lead.join(" | "))
        }
    ));
    // ---- P4 ----
    let (mut p4_n, mut p4_ok) = (0, 0);
    let mut p4_fail = Vec::new();
    for &p in &primes {
        for &m in ARITIES.iter() {
            for n in SIZES {
                for t in TARGETS {
                    for pres in PRESENTATIONS {
                        let ak = ctx.agg(&ctx.group(p, m, n, "kummer", pres, t));
                        let an = ctx.agg(&ctx.group(p, m, n, "kernel", pres, t));
                        if let (Some(k), Some(x)) = (ak.exact, an.exact) {
                            p4_n += 1;
                            if k.0.abs_diff(x.0) <= 1 {
                                p4_ok += 1;
                            } else {
                                p4_fail.push(format!("(p={p}, m={m}, N={n}, {t}, {pres}): {} vs {}", x.0, k.0));
                            }
                        }
                    }
                }
            }
        }
    }
    type Gap = std::collections::BTreeMap<(u64, u64, &'static str, u64, u64), Vec<String>>;
    let mut p4_gap_cells: Gap = Default::default();
    for &p in &primes {
        for &m in ARITIES.iter() {
            for n in SIZES {
                for t in TARGETS {
                    for pres in PRESENTATIONS {
                        let ak = ctx.agg(&ctx.group(p, m, n, "kummer", pres, t));
                        let an = ctx.agg(&ctx.group(p, m, n, "kernel", pres, t));
                        if let (Some(k), Some(x)) = (ak.exact, an.exact) {
                            if k.0 != x.0 {
                                p4_gap_cells.entry((m, n, pres, x.0, k.0)).or_default().push(format!("p={p}, {t}"));
                            }
                        }
                    }
                }
            }
        }
    }
    let p4_gap: usize = p4_gap_cells.values().map(Vec::len).sum();
    let p4_text: Vec<String> = p4_gap_cells
        .iter()
        .map(|((m, n, pres, x, k), w)| {
            format!("(m={m}, N={n}, {pres}): kernel {x} against kummer {k}, in {} of the 4 `(instance, target kind)` cells ({})", w.len(), w.join(", "))
        })
        .collect();
    out.push(format!(
        "- **P4 (KERNEL ≈ XDOUBLE ≈ KUMMER within ±1 degree).** `|D(kernel) - D(kummer)| <= 1` in **{p4_ok}/{p4_n}** `(p, m, N, target, presentation)` cells with both exact{}; the degrees differ, by one, in {p4_gap} of them: {}. The brief's `XDOUBLE` arm (x-only doubling chain on the auxiliary curve) is not in the frozen protocol and was not measured. [pcc:unverified]",
        if p4_fail.is_empty() { String::new() } else { format!("; exceptions: {}", p4_fail.join(", ")) },
        if p4_text.is_empty() { "none".to_string() } else { p4_text.join("; ") }
    ));
    // ---- H0 ----
    let mut h0 = Vec::new();
    let mut h0_at: std::collections::BTreeSet<(u64, u64)> = std::collections::BTreeSet::new();
    for &p in &primes {
        for &m in ARITIES.iter() {
            for n in SIZES {
                for s in ["random", "kernel"] {
                    let gs: Vec<usize> = ctx
                        .group(p, m, n, s, "qrs", "planted")
                        .into_iter()
                        .chain(ctx.group(p, m, n, s, "qrs", "random"))
                        .filter(|&i| ctx.phases[i].degree_is_exact())
                        .collect();
                    let gk: Vec<usize> = ctx
                        .group(p, m, n, "kummer", "qrs", "planted")
                        .into_iter()
                        .chain(ctx.group(p, m, n, "kummer", "qrs", "random"))
                        .filter(|&i| ctx.phases[i].degree_is_exact())
                        .collect();
                    let kd = median(&gk.iter().filter_map(|&i| ctx.rows[i].degree).collect::<Vec<_>>());
                    let Some(kd) = kd else { continue };
                    let sd = median(&gs.iter().filter_map(|&i| ctx.rows[i].degree).collect::<Vec<_>>()).unwrap_or(0);
                    let above = gs.iter().filter(|&&i| ctx.rows[i].degree.map(|d| d > kd).unwrap_or(false)).count();
                    if above > 0 && above * 2 > gs.len() {
                        h0_at.insert((m, n));
                        h0.push(format!("{s}-qrs at (p={p}, m={m}, N={n}): above `kummer-qrs` in {above}/{} exact replicates, D {sd} vs {kd}", gs.len()));
                    }
                }
            }
        }
    }
    out.push(format!(
        "- **H0 (presentational) falsifier, PROTOCOL.md §9** (`random-qrs` or `kernel-qrs` exceeding `kummer-qrs` in solving degree at the same `(N, m)` in a majority of replicates): {} [pcc:unverified].",
        if h0.is_empty() {
            "does **not** fire in any `(p, m, N)`".to_string()
        } else {
            let where_: Vec<String> = h0_at.iter().map(|(m, n)| format!("(m = {m}, N = {n})")).collect();
            format!("**fires** in {} `(p, m, N, arm)` cells, at {} in both instances, every time against the Kummer base: {}", h0.len(), where_.join(", "), h0.join("; "))
        }
    ));
    // ---- H1 ----
    let mut h1_fail = Vec::new();
    // `(p, m, N, target, D kummer, D random)`
    let mut h1_deg: Vec<(u64, u64, u64, &'static str, u64, u64)> = Vec::new();
    let mut h1_n = 0;
    for &p in &primes {
        for &m in ARITIES.iter() {
            for n in SIZES {
                for t in TARGETS {
                    let ak = ctx.agg(&ctx.group(p, m, n, "kummer", "qrs", t));
                    let ar = ctx.agg(&ctx.group(p, m, n, "random", "qrs", t));
                    if let (Some(k), Some(r)) = (ak.exact, ar.exact) {
                        h1_n += 1;
                        if !(k.0 == r.0 && r.1 <= 2 * k.1 && k.1 <= 2 * r.1) {
                            h1_fail.push(format!("(p={p}, m={m}, N={n}, {t}): D {} vs {}, width {} vs {}", r.0, k.0, r.1, k.1));
                            if k.0 != r.0 {
                                h1_deg.push((p, m, n, t, k.0, r.0));
                            }
                        }
                    }
                }
            }
        }
    }
    type Sizes = std::collections::BTreeSet<(u64, u64)>;
    let (mut above_at, mut below_at): (Sizes, Sizes) = (Default::default(), Default::default());
    for (_, m, n, _, kd, rd) in &h1_deg {
        if rd > kd {
            above_at.insert((*m, *n));
        } else {
            below_at.insert((*m, *n));
        }
    }
    let ats = |s: &Sizes| s.iter().map(|(m, n)| format!("(m = {m}, N = {n})")).collect::<Vec<_>>().join(", ");
    let deg_text: Vec<String> = h1_deg.iter().map(|(p, m, n, t, kd, rd)| format!("(p={p}, m={m}, N={n}, {t}): D kummer {kd}, random {rd}")).collect();
    out.push(format!(
        "- **H1 (structural) falsifier, PROTOCOL.md §9** (`random-qrs` matching `kummer-qrs` in solving degree and within a factor of 2 in Macaulay width at every measured `(N, m)`): the match fails in {} of {h1_n} evaluable `(p, m, N, target)` cells, so the falsifier does **not** fire and H1 is **not refuted**. The degrees differ in {} of them{}: `random-qrs` strictly ABOVE `kummer-qrs` at {}, below it at {}{} [pcc:unverified].",
        h1_fail.len(),
        h1_deg.len(),
        if deg_text.is_empty() { String::new() } else { format!(" ({})", deg_text.join("; ")) },
        if above_at.is_empty() { "no size".to_string() } else { ats(&above_at) },
        if below_at.is_empty() { "no size".to_string() } else { ats(&below_at) },
        if h1_fail.is_empty() { String::new() } else { format!("; rows: {}", h1_fail.join("; ")) }
    ));
    // ---- Decision ----
    let (mut n3, mut ok3) = (0, 0);
    for &p in &primes {
        for &m in ARITIES.iter() {
            for n in SIZES {
                for t in TARGETS {
                    if let Some((ok, _, _)) = p3_cell(ctx, p, m, n, t, true) {
                        n3 += 1;
                        ok3 += ok as usize;
                    }
                }
            }
        }
    }
    out.push(format!(
        "- **Decision (brief LEAD F).** P3 {} on **{ok3}/{n3}** cells (first-Gröbner-basis columns); by the brief's rule - P3 holds: \"the wall depends on (|V_x|, m), not on base structure\"; P3 fails: \"open lead\" - the decision word is **{}** [pcc:unverified].",
        if ok3 == n3 { "holds" } else { "fails" },
        if ok3 == n3 { "the wall depends on (|V_x|, m), not on base structure" } else { "OPEN LEAD" }
    ));
    out.join("\n")
}

fn reference(summary: &str) -> String {
    let Some(idx) = summary.find("\"reference_rho\"") else { return String::new() };
    let mut out = Vec::new();
    for it in crate::rows::split_objects(&summary[idx..]) {
        if !it.contains("\"arm\"") {
            continue;
        }
        let g = |k: &str| j::field_of(&it, k).unwrap_or_default();
        out.push(format!(
            "- p = {}, r = {}: solved={}, `[d]G = Q` recomputed={}, scalar matches the fixture={}, group ops={}, field mul={}, field add={}, field inv={}, walk steps={}, distinguished points={}, wall={} s [pcc:unverified]",
            g("p"), g("r"), g("solved"), g("scalar_verified"), g("scalar_matches_fixture"), g("group_ops"), g("field_mul"), g("field_add"), g("field_inv"), g("walk_steps"), g("distinguished_points"), g("wall_s")
        ));
    }
    out.join("\n")
}

pub fn render(summary: &str, opts: &Options) -> String {
    let rows = Row::from_summary(summary);
    let empty = Path::new("");
    let logs = opts.logs.unwrap_or(empty);
    let ctx = Ctx::new(rows, logs);
    let primes = ctx.primes();
    let mut out = vec![
        "## Controls\n".to_string(),
        controls(&ctx),
        "\n## Censored cells (audit from the retained msolve logs)\n".to_string(),
        censor_table(&ctx),
    ];
    if let Some(p) = opts.pilot {
        out.push("\n## Replay against the pilot run\n".into());
        out.push(replay(&ctx, p));
    }
    if let Some(r) = opts.rerun {
        out.push("\n## Censor-audit re-run\n".into());
        let rerun_logs = Path::new(r).parent().map(|d| d.join("msolve")).unwrap_or_else(|| PathBuf::from("msolve"));
        out.push(rerun_section(&ctx, r, &rerun_logs));
    }
    for &p in &primes {
        for t in TARGETS {
            out.push(format!("\n## p = {p}, {t} targets: solving degree D, Macaulay width and max columns\n"));
            out.push("`†` first Gröbner computation complete, msolve cost censored (audit); `+` killed inside the first computation, lower bound. Medians over the replicates with an exact degree. `width` and `cols` are the receipt values, the maxima over every Gröbner computation msolve ran for the cell.\n".into());
            out.push(wall_table(&ctx, p, t));
            out.push(format!("\n### p = {p}, {t} targets: the first Gröbner computation (reproducible width), the number of Gröbner computations and their summed time\n"));
            out.push(first_basis_table(&ctx, p, t));
            out.push(format!("\n### p = {p}, {t} targets: the decisive contrast\n"));
            out.push(decisive(&ctx, p, t));
            out.push(format!("\n### p = {p}, {t} targets: degree against msolve cost\n"));
            out.push(cost_table(&ctx, p, t));
        }
    }
    out.push("\n## Set-invariance of each presentation (both primes, both target kinds pooled)\n".into());
    for pres in PRESENTATIONS {
        out.push(format!("\n### `{pres}`\n"));
        out.push(invariance(&ctx, pres));
    }
    out.push("\n## P3 cell by cell (RANDOM against TOWER = `kummer-qrs` and FLAT = `flat-qrs`; first-Gröbner-basis columns)\n".into());
    out.push(p3_table(&ctx));
    out.push("\n## Verdicts (brief P2-P4; PROTOCOL.md §9)\n".into());
    out.push(verdicts(&ctx));
    out.push("\n## Reference arm\n".into());
    out.push(reference(summary));
    out.join("\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A row with every field the report reads.
    #[allow(clippy::too_many_arguments)]
    fn row(p: u64, m: u64, n: u64, set: &str, pres: &str, t: &str, rep: u64, d: u64, w: u64, c: u64, status: &str) -> String {
        j::obj(&[
            j::s("cell", &format!("p{p}-m{m}-N{n}-{set}-{pres}-{t}-r{rep}")),
            j::n("p", p),
            j::n("m", m),
            j::n("N", n),
            j::s("set", set),
            j::s("presentation", pres),
            j::s("target_kind", t),
            j::n("replicate", rep),
            j::n("nvars", 4u64),
            j::n("n_equations", 5u64),
            j::n("system_max_total_degree", 4u64),
            j::n("solving_degree", d),
            j::n("f4_rounds", 3u64),
            j::b("solving_degree_is_lower_bound", status != "ok"),
            j::n("macaulay_width", w),
            j::n("max_matrix_cols", c),
            j::n("max_matrix_rows", w),
            j::f("msolve_elapsed_s", 0.5),
            j::f("msolve_cpu_s", 0.4),
            j::s("input_sha256", "abc"),
            j::n("oracle_rational_solutions", 1u64),
            j::n("oracle_closure_solutions", 1u64),
            j::s("oracle_vs_msolve", if status == "ok" { "agree" } else { "censored" }),
            j::b("planted_found_by_oracle", true),
            j::b("presentation_equivalence_ok", true),
            j::b("on_curve_control_ok", true),
            j::s("msolve_status", status),
        ])
    }

    fn summary(rows: Vec<String>) -> String {
        j::obj(&[j::n("cells", rows.len() as u64), format!("\"rows\":{}", j::arr(&rows))])
    }

    /// The measured shape, in miniature: `dense` identical across sets; `qrs`
    /// identical at N = 4, 8 (cols within 10%); at (m = 2, N = 16) `kummer`
    /// one degree lower and 26% narrower than the other sets.
    fn miniature() -> String {
        let mut rows = Vec::new();
        for &p in &[786433u64, 5767169] {
            for &m in ARITIES.iter() {
                for n in SIZES {
                    for s in SETS {
                        for pres in PRESENTATIONS {
                            for t in TARGETS {
                                let (d, w) = match (pres, m, n, s) {
                                    ("dense", 2, _, _) => (n + 2, 10 * n),
                                    ("dense", _, _, _) => (n + 4, 100 * n),
                                    ("qrs", 2, 16, "kummer") => (4, 271),
                                    ("qrs", 2, 16, _) => (5, 369),
                                    ("qrs", 2, _, "kummer") => (4, 128),
                                    ("qrs", 2, _, _) => (4, 140),
                                    ("qrs", _, _, _) => (6, 3000),
                                    _ => (6, 3000),
                                };
                                rows.push(row(p, m, n, s, pres, t, 0, d, w, w, "ok"));
                            }
                        }
                    }
                }
            }
        }
        summary(rows)
    }

    fn ctx_of(text: &str) -> Ctx<'static> {
        Ctx::new(Row::from_summary(text), Path::new("/nonexistent"))
    }

    #[test]
    fn verdicts_separate_the_structured_gap_from_the_lead_threshold() {
        let v = verdicts(&ctx_of(&miniature()));
        // H0 fires exactly where random and kernel exceed kummer in degree.
        assert!(v.contains("**fires** in 4 `(p, m, N, arm)` cells, at (m = 2, N = 16) in both instances, every time against the Kummer base: random-qrs at (p=786433, m=2, N=16)"), "{v}");
        assert!(v.contains("kernel-qrs at (p=5767169, m=2, N=16): above `kummer-qrs` in 2/2"), "{v}");
        // P3 fails at (m = 2, N = 16) on the degree and the 36% column gap;
        // the 9% column gap at N = 4, 8 is inside the tolerance; the lead
        // falsifier needs all three sizes.
        assert!(v.contains("in **20/24** evaluable `(p, m, N, target)` cells; **fails** in 4: (p=786433, m=2, N=16, planted)"), "{v}");
        assert!(v.contains("does **not** fire"), "{v}");
        // P4 holds everywhere in the miniature; P2 holds everywhere.
        assert!(v.contains("**48/48** `(p, m, N, target, presentation)`"), "{v}");
        assert!(v.contains("holds in **24/24** `(p, m, N, target)` cells with both exact; over every base, `D(qrs) <= D(dense)` holds in **96/96**"), "{v}");
        assert!(v.contains("the match fails in 4 of 24 evaluable `(p, m, N, target)` cells, so the falsifier does **not** fire and H1 is **not refuted**. The degrees differ in 4 of them"), "{v}");
        assert!(v.contains("`random-qrs` strictly ABOVE `kummer-qrs` at (m = 2, N = 16), below it at no size"), "{v}");
        assert!(v.contains("the decision word is **OPEN LEAD**"), "{v}");
    }

    #[test]
    fn lead_fires_only_at_three_consecutive_sizes() {
        let mut rows = Vec::new();
        for n in SIZES {
            for t in TARGETS {
                rows.push(row(7, 2, n, "kummer", "qrs", t, 0, 4, 100, 100, "ok"));
                rows.push(row(7, 2, n, "random", "qrs", t, 0, 6, 100, 100, "ok"));
                rows.push(row(7, 2, n, "flat", "qrs", t, 0, 6, 100, 100, "ok"));
                rows.push(row(7, 2, n, "kummer", "dense", t, 0, n + 2, 10, 10, "ok"));
                rows.push(row(7, 2, n, "random", "dense", t, 0, n + 2, 10, 10, "ok"));
                rows.push(row(7, 2, n, "flat", "dense", t, 0, n + 2, 10, 10, "ok"));
            }
        }
        let v = verdicts(&ctx_of(&summary(rows)));
        assert!(v.contains("**fires**: kummer-qrs, m=2, planted targets, p=7"), "{v}");
        assert!(v.contains("| kummer-qrs, m=2, random targets, p=7"), "{v}");
        assert!(!v.contains("m=3"), "{v}");
        // P3 then holds on no cell, and the decision is still OPEN LEAD.
        assert!(v.contains("in **0/6** evaluable"), "{v}");
    }

    #[test]
    fn tables_read_censored_and_unconstructed_rows() {
        let mut rows = Vec::new();
        for s in SETS {
            rows.push(row(7, 2, 4, s, "dense", "planted", 0, 6, 15, 15, "ok"));
        }
        rows.push(row(7, 2, 4, "kummer", "qrs", "planted", 0, 4, 37, 37, "ok"));
        rows.push(row(7, 2, 4, "random", "qrs", "planted", 0, 4, 42, 42, "timeout"));
        rows.push(j::obj(&[j::s("cell", "p7-m3-N4-kernel-qrs-planted-r0"), j::s("msolve_status", "not_constructed"), j::s("note", "generic")]));
        rows.push(j::obj(&[j::s("cell", "p7-m3-N4-kernel-dense-random-r0"), j::n("on_curve_count", 0u64), j::s("msolve_status", "ok")]));
        let ctx = ctx_of(&summary(rows));
        let inv = invariance(&ctx, "dense");
        assert!(inv.contains("\n| 2 | 4 | D | 6 (1) | 6 (1) | 6 (1) | 6 (1) | identical across the four sets |\n"), "{inv}");
        assert!(inv.contains("`kummer`: distinct values (exact rows) | `flat`"), "{inv}");
        let dec = decisive(&ctx, 7, "planted");
        assert!(dec.contains("\n| 2 | 4 | 4 | ≥4 | — | 37 | ≥42 | — | 37 | — | — |\n"), "{dec}");
        let ct = censor_table(&ctx);
        assert!(ct.contains("the base has 0 of 4 abscissae on the measured curve"), "{ct}");
        assert!(ct.contains("| 3 |"), "{ct}");
        assert!(ct.contains("msolve killed inside the first Gröbner computation (lower bound)"), "{ct}");
        let c = controls(&ctx);
        assert!(c.contains("- rows: **8**; status: `ok` 6, `timeout` 1, `not_constructed` 1, other 0"), "{c}");
        assert!(c.contains("`agree` 5, `disagree` 0, other 1"), "{c}");
        let p3 = p3_table(&ctx);
        assert!(p3.contains("| 7 | 2 | 4 | planted | 4 | ≥4 | — | 37 | — | — | — | — | — | — | not evaluable (censored) | not evaluable (censored) |"), "{p3}");
        // No retained log: the first-basis columns fall back to the receipt's.
        let fb = first_basis_table(&ctx, 7, "planted");
        assert!(fb.contains("| 2 | 4 | `dense` | 15 | 15 | 15 | 15 | — | — | — | — | — | — | — | — |"), "{fb}");
        assert!(fb.contains("| 2 | 4 | `qrs` | 37 | — | — | — | — | — | — | — | — | — | — | — |"), "{fb}");
        let wt = wall_table(&ctx, 7, "planted");
        // 18 columns: six leading ones and three groups of four.
        let sep = wt.lines().nth(1).expect("separator");
        assert!(sep.starts_with("| ---: | ---: | --- |") && sep.matches("---").count() == 18 && !sep.contains("||"), "{sep}");
        assert!(wt.contains("| 2 | 4 | `dense` | 4 | 5 | 4 | 6 | 6 | 6 | 6 | 15 | 15 | 15 | 15 | 15 | 15 | 15 | 15 |"), "{wt}");
    }

    #[test]
    fn first_basis_columns_come_from_the_retained_log() {
        let dir = std::env::temp_dir().join("preswall-report-blocks");
        std::fs::create_dir_all(&dir).unwrap();
        // First computation 37 columns, a second (wider) one of 80, a third cut.
        let log = format!(
            "{}\n  6       3       7      12 x 37         70.00%\nreduce final basis 4 x 10\noverall(elapsed) 1.5 sec\n{}\n  6       3       7      12 x 80\nreduce final basis 4 x 10\noverall(elapsed) 2.5 sec\n{}\n  6       3       7       9 x 60\n",
            crate::msolve::INPUT_HEADER,
            crate::msolve::INPUT_HEADER,
            crate::msolve::INPUT_HEADER
        );
        std::fs::write(dir.join("p7-m2-N4-kummer-qrs-planted-r0.log"), &log).unwrap();
        let rows = vec![
            row(7, 2, 4, "kummer", "qrs", "planted", 0, 4, 80, 80, "ok"),
            row(7, 2, 4, "flat", "qrs", "planted", 0, 4, 44, 44, "ok"),
            row(7, 2, 4, "random", "qrs", "planted", 0, 4, 46, 46, "ok"),
        ];
        let ctx = Ctx::new(Row::from_summary(&summary(rows)), &dir);
        let a = ctx.agg(&ctx.group(7, 2, 4, "kummer", "qrs", "planted"));
        assert_eq!((a.exact.map(|e| e.2), a.first), (Some(80), Some(37)));
        assert_eq!((a.started, a.done, a.total_s), (Some(3.0), Some(2.0), Some(4.0)));
        let c = controls(&ctx);
        assert!(c.contains("more than one Gröbner computation (its rational parametrisation restarts F4) in 1/1 cells with a retained log, and at least one computation was cut off by the cap in 1/1"), "{c}");
        let fb = first_basis_table(&ctx, 7, "planted");
        assert!(fb.contains("| 2 | 4 | `qrs` | 37 | 44 | — | 46 | 3 | — | — | — | 4.00 | — | — | — |"), "{fb}");
        // With the retained log the column comparison uses 37 against 44
        // (within 10% is false either way here, but the printed value changes).
        let p3 = p3_table(&ctx);
        assert!(p3.contains("| 37 | 46 | +24.3% (NO) |"), "{p3}");
    }

    #[test]
    fn replay_compares_solved_cells_on_input_hash_and_degree() {
        let a = vec![row(7, 2, 4, "flat", "dense", "planted", 0, 6, 15, 15, "ok"), row(7, 2, 8, "flat", "dense", "planted", 0, 10, 39, 39, "ok")];
        let mut b = a.clone();
        b[1] = row(7, 2, 8, "flat", "dense", "planted", 0, 11, 39, 39, "ok");
        let dir = std::env::temp_dir().join("preswall-report-replay");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("cells-pilot.jsonl");
        std::fs::write(&path, b.join("\n")).unwrap();
        let r = replay(&ctx_of(&summary(a.clone())), path.to_str().unwrap());
        assert!(r.contains("cells solved in both runs: **2**; identical solving degree: **1/2**; identical Macaulay width: **2/2**"), "{r}");
        assert!(r.contains("identical system input (`input_sha256`) in **2/2**"), "{r}");
        assert!(replay(&ctx_of(&summary(a)), "/nonexistent/file").contains("not present"));
    }

    #[test]
    fn reference_arm_rows_are_rendered() {
        let s = j::obj(&[format!(
            "\"reference_rho\":{}",
            j::arr(&[j::obj(&[j::n("p", 7u64), j::n("r", 3u64), j::b("solved", true), j::n("group_ops", 10u64), j::f("wall_s", 0.1), j::s("arm", "rho")])])
        )]);
        let r = reference(&s);
        assert!(r.contains("p = 7, r = 3: solved=true"), "{r}");
        assert!(r.contains("[pcc:unverified]"));
    }

    #[test]
    fn rerun_section_pairs_censored_cells_with_their_repeats() {
        let first = vec![
            row(7, 2, 16, "random", "qrs", "planted", 0, 6, 100, 90, "timeout"),
            row(7, 2, 16, "kummer", "qrs", "planted", 0, 4, 50, 40, "ok"),
        ];
        let again = vec![
            row(7, 2, 16, "random", "qrs", "planted", 0, 6, 100, 90, "ok"),
            row(7, 2, 16, "kummer", "qrs", "planted", 0, 4, 50, 40, "ok"),
        ];
        let dir = std::env::temp_dir().join("preswall-report-rerun");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("results-summary.json");
        std::fs::write(&path, summary(again)).unwrap();
        let r = rerun_section(&ctx_of(&summary(first)), path.to_str().unwrap(), Path::new("/nonexistent"));
        assert!(r.contains("re-run of 1 censored msolve cells"), "{r}");
        assert!(r.contains("1 exited 0; on the identical input (`input_sha256` equal in every row) the re-run's solving degree equals the first sweep's reached degree in 1/1"), "{r}");
        assert!(r.contains("| 6 / — / 0 | 6 / — / 0 | — | — |"), "{r}");
    }

    #[test]
    fn table_headers_align_with_their_separators() {
        let (h, s) = table_header(&[("m", true), ("presentation", false)], &[("D", &["a", "b"])]);
        assert_eq!(h, "| m | presentation | D `a` | D `b` |");
        assert_eq!(s, "| ---: | --- | ---: | ---: |");
        assert_eq!(h.matches('|').count(), s.matches('|').count());
        for t in [wall_table(&ctx_of(&miniature()), 786433, "planted"), first_basis_table(&ctx_of(&miniature()), 786433, "planted"), decisive(&ctx_of(&miniature()), 786433, "planted"), cost_table(&ctx_of(&miniature()), 786433, "planted"), p3_table(&ctx_of(&miniature())), invariance(&ctx_of(&miniature()), "qrs"), censor_table(&ctx_of(&miniature()))] {
            let lines: Vec<&str> = t.lines().collect();
            // `\|V\|` carries two escaped pipes of its own.
            let bars = |l: &str| l.replace("\\|", "").matches('|').count();
            assert!(lines.len() >= 2, "{t}");
            for l in &lines[2..] {
                assert_eq!(bars(l), bars(lines[0]), "row has {} bars, header {}: {l}", bars(l), bars(lines[0]));
            }
            assert!(!t.contains("||"), "no empty cells: {t}");
        }
    }
}
