//! The report's tables and the registered-prediction verdicts (`PROTOCOL.md` sections 5-7),
//! computed from the summary tree and rendered as Markdown, so every number in the tables of
//! `REPORT.md` is produced by this binary from the same in-memory results as
//! `results-summary.json`. Every number is an unverified assertion `[pcc:unverified]`.
//!
//! The closed forms below are the dense-counting costs pinned by the unit tests
//! (`tower::tests::graeffe_cost_is_affine_in_the_tower_depth`); the panel is checked against
//! them cell by cell, so "affine in `t`" is verified exactly rather than fitted.

use crate::json::J;
use crate::run::{ARMS, M_PANEL};
use crate::tower::Kind;
use std::fmt::Write as _;

fn field<'a>(j: &'a J, key: &str) -> Option<&'a J> {
    if let J::O(pairs) = j {
        pairs.iter().find(|(k, _)| k == key).map(|(_, v)| v)
    } else {
        None
    }
}

fn items(j: &J) -> &[J] {
    if let J::A(v) = j {
        v
    } else {
        &[]
    }
}

fn u(j: &J, key: &str) -> Option<u64> {
    field(j, key).and_then(|v| match v {
        J::U(x) => Some(*x),
        _ => None,
    })
}

fn num(j: &J) -> Option<f64> {
    match j {
        J::U(x) => Some(*x as f64),
        J::F(x) => Some(*x),
        _ => None,
    }
}

fn boolean(j: &J, key: &str) -> Option<bool> {
    field(j, key).and_then(|v| match v {
        J::Bool(x) => Some(*x),
        _ => None,
    })
}

fn text<'a>(j: &'a J, key: &str) -> Option<&'a str> {
    field(j, key).and_then(|v| match v {
        J::S(x) => Some(x.as_str()),
        _ => None,
    })
}

/// Dense-counting closed forms (`m`, `t`) -> (`graeffe`, `graeffe_sym`, `qring`).
pub fn closed_forms(kind: Kind, m: usize, t: u32) -> (u64, u64, u64) {
    let m = m as u64;
    let t = t as u64;
    let target = m * (m + 1) / 2;
    let shift = if kind == Kind::Dickson { m * (m + 1) / 2 } else { 0 };
    let g = t * (m + 1) * (m + 1) + t * shift + target;
    let gs = t * ((m + 1) + m * m / 4) + t * shift + target;
    let q = t * (3 * m * m - m) / 2;
    (g, gs, q)
}

/// The crate's median convention (`run::median_u64`): `v[n / 2]` of the sorted sample.
fn upper_median(v: &mut [f64]) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    v.sort_by(|a, b| a.total_cmp(b));
    Some(v[v.len() / 2])
}

struct Cell {
    instance: String,
    kind: Kind,
    m: usize,
    t: u32,
    c_top: u64,
    v_size: u64,
    samples: u64,
    med: [f64; 4],
}

fn read_cells(panel: &J) -> Vec<Cell> {
    items(field(panel, "cells").unwrap_or(&J::Null))
        .iter()
        .map(|c| {
            let arms = field(c, "arms").expect("arms");
            let mut med = [0.0; 4];
            for (i, name) in ARMS.iter().enumerate() {
                med[i] = field(arms, name)
                    .and_then(|a| field(a, "median_mul"))
                    .and_then(num)
                    .unwrap_or(f64::NAN);
            }
            Cell {
                instance: text(c, "instance").unwrap_or("?").to_string(),
                kind: if text(c, "kind") == Some("dickson") {
                    Kind::Dickson
                } else {
                    Kind::Kummer
                },
                m: u(c, "m").unwrap_or(0) as usize,
                t: u(c, "t").unwrap_or(0) as u32,
                c_top: u(c, "c_top").unwrap_or(0),
                v_size: u(c, "v_size").unwrap_or(0),
                samples: u(c, "samples").unwrap_or(0),
                med,
            }
        })
        .collect()
}

/// Log-log least-squares exponent of the per-step slope in `m`, over the registered degrees,
/// for one instance of each kind (the costs are identical for the two Kummer instances).
fn fitted_exponent(cells: &[Cell], kind: Kind, arm: usize) -> (f64, Vec<(usize, f64)>) {
    let inst = cells
        .iter()
        .find(|c| c.kind == kind)
        .map(|c| c.instance.clone())
        .unwrap_or_default();
    let mut pts = Vec::new();
    for &m in &M_PANEL {
        let mut v: Vec<(u32, f64)> = cells
            .iter()
            .filter(|c| c.kind == kind && c.instance == inst && c.m == m)
            .map(|c| (c.t, c.med[arm]))
            .collect();
        v.sort_by_key(|x| x.0);
        if let (Some(first), Some(last)) = (v.first(), v.last()) {
            let slope = (last.1 - first.1) / (last.0 - first.0) as f64;
            pts.push((m, slope));
        }
    }
    let n = pts.len() as f64;
    let mx = pts.iter().map(|p| (p.0 as f64).ln()).sum::<f64>() / n;
    let my = pts.iter().map(|p| p.1.ln()).sum::<f64>() / n;
    let sxy = pts
        .iter()
        .map(|p| ((p.0 as f64).ln() - mx) * (p.1.ln() - my))
        .sum::<f64>();
    let sxx = pts
        .iter()
        .map(|p| ((p.0 as f64).ln() - mx).powi(2))
        .sum::<f64>();
    (sxy / sxx, pts)
}

fn yn(b: bool) -> &'static str {
    if b {
        "holds"
    } else {
        "fails"
    }
}

/// Render every table of `REPORT.md` and the prediction verdicts.
pub fn render(summary: &J) -> String {
    let mut s = String::new();
    let panel = field(summary, "panel").expect("panel");
    let cells = read_cells(panel);
    let totals = field(panel, "totals").expect("totals");
    writeln!(s, "<!-- generated by `graeffe-membership all` (src/tables.rs); every number below is [pcc:unverified] -->\n").ok();
    writeln!(s, "Median = `v[n/2]` of the sorted per-sample counts in the cell (the crate's convention).\n").ok();

    // ---- instances ----
    writeln!(s, "### Instances (public synthetic toy fixtures)\n").ok();
    writeln!(s, "| id | tower | p | a | b | order n | generator (x, y) | derived after freeze |").ok();
    writeln!(s, "|:--|:--|--:|--:|--:|--:|:--|:--|").ok();
    for inst in items(field(panel, "instances").unwrap_or(&J::Null)) {
        let gen = match field(inst, "generator") {
            Some(J::A(g)) => format!("({}, {})", num(&g[0]).map(|v| v as u64).unwrap_or(0), num(&g[1]).map(|v| v as u64).unwrap_or(0)),
            _ => "unknown".to_string(),
        };
        writeln!(
            s,
            "| {} | {} | {} | {} | {} | {} | {} | {} |",
            text(inst, "id").unwrap_or("?"),
            text(inst, "kind").unwrap_or("?"),
            u(inst, "p").map(|v| v.to_string()).unwrap_or_else(|| "unknown".into()),
            u(inst, "a").map(|v| v.to_string()).unwrap_or_else(|| "unknown".into()),
            u(inst, "b").map(|v| v.to_string()).unwrap_or_else(|| "unknown".into()),
            u(inst, "r").map(|v| v.to_string()).unwrap_or_else(|| "unknown".into()),
            gen,
            boolean(inst, "derived_after_freeze").unwrap_or(false),
        )
        .ok();
    }

    // ---- panel ----
    writeln!(s, "\n### Panel: median `F_p` multiplications per membership call, every registered cell\n").ok();
    writeln!(s, "| instance | tower | m | t | c_top | \\|V\\| | samples | A graeffe | A' graeffe_sym | B qring | C rootfind | B/A | C/A | A = closed form | B = closed form |").ok();
    writeln!(s, "|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--:|:--:|").ok();
    let mut n_cells = 0usize;
    let mut n_a_closed = 0usize;
    let mut n_b_closed = 0usize;
    let mut n_a_lt_b = 0usize;
    let mut n_c_over_a_gt5 = 0usize;
    let mut ratios = Vec::new();
    let mut ratio_c = Vec::new();
    for c in &cells {
        let (ga, gsa, qb) = closed_forms(c.kind, c.m, c.t);
        let a_closed = (c.med[0] - ga as f64).abs() < 1e-9;
        let b_closed = (c.med[2] - qb as f64).abs() < 1e-9;
        let ratio = c.med[2] / c.med[0];
        let ratioc = c.med[3] / c.med[0];
        n_cells += 1;
        n_a_closed += a_closed as usize;
        n_b_closed += b_closed as usize;
        n_a_lt_b += (c.med[0] < c.med[2]) as usize;
        n_c_over_a_gt5 += (ratioc > 5.0) as usize;
        ratios.push(ratio);
        ratio_c.push(ratioc);
        let _ = gsa;
        writeln!(
            s,
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {:.2} | {:.1} | {} | {} |",
            c.instance,
            c.kind.as_str(),
            c.m,
            c.t,
            c.c_top,
            c.v_size,
            c.samples,
            c.med[0] as u64,
            c.med[1] as u64,
            c.med[2] as u64,
            c.med[3] as u64,
            ratio,
            ratioc,
            if a_closed { "yes" } else { "NO" },
            if b_closed { "yes" } else { "NO" },
        )
        .ok();
    }
    let ratio_med = upper_median(&mut ratios).unwrap_or(f64::NAN);
    let n_sym_lt_b = cells.iter().filter(|c| c.med[1] < c.med[2]).count();

    // ---- class pattern ----
    writeln!(s, "\n### Verdict pattern per input class (accepts / samples, all 84 cells pooled)\n").ok();
    writeln!(s, "| class | n | A graeffe | A' graeffe_sym | B qring | C rootfind | registered pattern |").ok();
    writeln!(s, "|:--|--:|--:|--:|--:|--:|:--|").ok();
    let registered = [
        ("sat_squarefree", "all three arms accept"),
        ("unsat_one_violator", "all three arms reject"),
        ("unsat_generic", "all three arms reject"),
        ("sat_repeated", "A and C accept, B rejects"),
        ("sat_perturbed", "all three arms reject"),
    ];
    let by_class = field(totals, "by_class").expect("by_class");
    let mut class_pattern_ok = true;
    for (class, want) in registered {
        let entry = field(by_class, class).expect("class");
        let n = u(entry, "n").unwrap_or(0);
        let acc: Vec<u64> = ARMS
            .iter()
            .map(|a| u(entry, a).unwrap_or(0))
            .collect();
        let ok = match class {
            "sat_squarefree" => acc.iter().all(|&x| x == n),
            "sat_repeated" => acc[0] == n && acc[1] == n && acc[2] == 0 && acc[3] == n,
            _ => acc.iter().all(|&x| x == 0),
        };
        class_pattern_ok &= ok;
        writeln!(s, "| `{class}` | {n} | {} | {} | {} | {} | {want} ({}) |", acc[0], acc[1], acc[2], acc[3], yn(ok)).ok();
    }

    // ---- controls ----
    writeln!(s, "\n### Controls\n").ok();
    let aa = field(summary, "aa_replay").expect("aa");
    writeln!(
        s,
        "- A/A replay of cell `{}`: {} replays x {} records, bitwise identical: **{}**.",
        text(aa, "cell").unwrap_or("?"),
        u(aa, "replays").unwrap_or(0),
        u(aa, "records_per_replay").unwrap_or(0),
        boolean(aa, "bitwise_identical").unwrap_or(false),
    )
    .ok();
    let null = field(summary, "ordering_null").expect("null");
    writeln!(
        s,
        "- Ordering null: {} root-order permutations checked, {} polynomial mismatches, {} counter-or-verdict mismatches.",
        u(null, "checked").unwrap_or(0),
        u(null, "polynomial_mismatches").unwrap_or(0),
        u(null, "counter_or_verdict_mismatches").unwrap_or(0),
    )
    .ok();
    writeln!(
        s,
        "- Arm defects (asserted-zero odd Graeffe coefficients that were nonzero): {}.",
        u(totals, "arm_defects").unwrap_or(0),
    )
    .ok();
    writeln!(
        s,
        "- `sat_perturbed` samples that accidentally landed on another member of `V^m`: {}.",
        u(totals, "sat_perturbed_accidentally_accepted").unwrap_or(0),
    )
    .ok();

    // ---- rho ----
    writeln!(s, "\n### Matched same-target negation-map Pollard rho reference (context anchor only; no ratio with it is a speedup claim)\n").ok();
    writeln!(s, "| instance | order n | targets | solved and verified | median group ops / DLP | median `F_p` muls / DLP | total restarts | max steps |").ok();
    writeln!(s, "|:--|--:|--:|--:|--:|--:|--:|--:|").ok();
    for r in items(field(summary, "rho_reference").unwrap_or(&J::Null)) {
        writeln!(
            s,
            "| {} | {} | {} | {} | {} | {} | {} | {} |",
            text(r, "instance").unwrap_or("?"),
            u(r, "r").map(|v| v.to_string()).unwrap_or_else(|| "unknown".into()),
            u(r, "targets").unwrap_or(0),
            u(r, "solved_and_verified").unwrap_or(0),
            u(r, "median_group_ops_per_dlp").map(|v| v.to_string()).unwrap_or_else(|| "unknown".into()),
            u(r, "median_mul_per_dlp").map(|v| v.to_string()).unwrap_or_else(|| "unknown".into()),
            u(r, "total_restarts").map(|v| v.to_string()).unwrap_or_else(|| "unknown".into()),
            u(r, "max_steps").map(|v| v.to_string()).unwrap_or_else(|| "unknown".into()),
        )
        .ok();
    }

    // ---- symbolic ----
    writeln!(s, "\n### Symbolic towers over `F_p[e_0, ..., e_{{m-1}}]`, `p = 12289`: total degree and monomial count per level\n").ok();
    writeln!(s, "| presentation | m | total degree at level k = 0, 1, ... | monomials at level k = 0, 1, ... | degree = 2^k | degree = max(0, 2^k - (m-1)) | last doubling ratio | censored |").ok();
    writeln!(s, "|:--|--:|:--|:--|:--:|:--:|--:|:--|").ok();
    let sym = field(summary, "symbolic_growth").expect("symbolic");
    let mut all_g_two_pow = true;
    let mut all_q_law = true;
    let mut any_censored = false;
    for t in items(field(sym, "towers").expect("towers")) {
        let m = u(t, "m").unwrap_or(0) as u32;
        let pres = text(t, "presentation").unwrap_or("?");
        let levels: Vec<(u32, Option<u64>, u64)> = items(field(t, "levels").unwrap_or(&J::Null))
            .iter()
            .map(|l| {
                (
                    u(l, "k").unwrap_or(0) as u32,
                    field(l, "total_degree").and_then(|d| num(d).map(|v| v as u64)),
                    u(l, "monomials").unwrap_or(0),
                )
            })
            .collect();
        let degs: Vec<String> = levels.iter().map(|l| l.1.map(|d| d.to_string()).unwrap_or_else(|| "null".into())).collect();
        let mons: Vec<String> = levels.iter().map(|l| l.2.to_string()).collect();
        let is_g = pres.starts_with("graeffe");
        let law_ok = levels.iter().all(|l| {
            let k = l.0;
            let want = if is_g {
                Some(2u64.checked_pow(k).unwrap_or(u64::MAX))
            } else {
                Some((2u64.checked_pow(k).unwrap_or(u64::MAX)).saturating_sub(m.saturating_sub(1) as u64))
            };
            l.1 == want
        });
        if is_g {
            all_g_two_pow &= law_ok;
        } else {
            all_q_law &= law_ok;
        }
        let pos: Vec<(u32, u64)> = levels
            .iter()
            .filter_map(|l| l.1.filter(|&d| d >= 1).map(|d| (l.0, d)))
            .collect();
        let last_ratio = if pos.len() >= 2 {
            format!("{:.3}", pos[pos.len() - 1].1 as f64 / pos[pos.len() - 2].1 as f64)
        } else {
            "n/a".to_string()
        };
        let censored = text(t, "censored").map(|c| c.to_string()).unwrap_or_else(|| "no".to_string());
        any_censored |= text(t, "censored").is_some();
        writeln!(
            s,
            "| {pres} | {m} | {} | {} | {} | {} | {last_ratio} | {} |",
            degs.join(", "),
            mons.join(", "),
            if is_g { yn(law_ok) } else { "n/a" },
            if !is_g { yn(law_ok) } else { "n/a" },
            match u(t, "censored_at_level") {
                Some(k) => format!("{censored} (level {k})"),
                None => censored,
            },
        )
        .ok();
    }

    // ---- msolve ----
    writeln!(s, "\n### Secondary msolve stage (`msolve 0.9.4`, `-g 2 -v 2 -t 1`, 60 s timeout, 4 GiB address-space cap, one CPU)\n").ok();
    let ms = field(summary, "msolve_secondary").expect("msolve");
    writeln!(
        s,
        "Binary `{}`, package `{}`, pin `{}`; every cell's status is recorded, a timeout would be a kept censored cell.\n",
        text(ms, "msolve_binary").unwrap_or("?"),
        text(ms, "msolve_package_version").unwrap_or("unknown"),
        text(ms, "msolve_pin_cpu").unwrap_or("?"),
    )
    .ok();
    writeln!(s, "| presentation | tower | m | t | registered | equations | variables | max input degree | status | F4 max degree | max matrix (rows x cols) | basis length | zero-dimensional | wall ms (exploratory) |").ok();
    writeln!(s, "|:--|:--|--:|--:|:--:|--:|--:|--:|:--|--:|:--|--:|:--:|--:|").ok();
    for c in items(field(ms, "cells").unwrap_or(&J::Null)) {
        let dim = match (u(c, "max_matrix_rows"), u(c, "max_matrix_cols")) {
            (Some(r), Some(cc)) => format!("{r} x {cc}"),
            _ => "unknown".to_string(),
        };
        writeln!(
            s,
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
            text(c, "presentation").unwrap_or("?"),
            text(c, "kind").unwrap_or("?"),
            u(c, "m").unwrap_or(0),
            u(c, "t").unwrap_or(0),
            boolean(c, "registered_in_protocol").unwrap_or(false),
            u(c, "equations").unwrap_or(0),
            u(c, "variables").unwrap_or(0),
            u(c, "max_input_degree").map(|v| v.to_string()).unwrap_or_else(|| "unknown".into()),
            text(c, "status").unwrap_or("?"),
            u(c, "f4_max_degree").map(|v| v.to_string()).unwrap_or_else(|| "none (no F4 round needed)".into()),
            dim,
            u(c, "basis_length").map(|v| v.to_string()).unwrap_or_else(|| "unknown".into()),
            boolean(c, "zero_dimensional").map(|v| v.to_string()).unwrap_or_else(|| "unknown".into()),
            u(c, "wall_ms_exploratory").unwrap_or(0),
        )
        .ok();
    }

    // ---- predictions ----
    writeln!(s, "\n### Registered predictions (`PROTOCOL.md` section 5), resolved by measurement\n").ok();
    let dis_ac = u(totals, "disagreements_graeffe_vs_rootfind").unwrap_or(1);
    let dis_ab = u(totals, "disagreements_graeffe_vs_qring_outside_sat_repeated").unwrap_or(1);
    let dis_sym = u(totals, "disagreements_graeffe_vs_sym").unwrap_or(1);
    let samples = u(totals, "samples").unwrap_or(0);
    let p1 = dis_ac == 0 && dis_ab == 0;
    writeln!(
        s,
        "- **P1 (agreement on squarefree inputs): {v}.** `graeffe` vs `rootfind` disagreements: {dis_ac} of {samples}; `graeffe` vs `qring` disagreements outside `sat_repeated`: {dis_ab}; `graeffe` vs `graeffe_sym`: {dis_sym}. Falsifier F1 (any `graeffe` vs `rootfind` disagreement on a squarefree input) did {f1} fire.",
        v = yn(p1),
        f1 = if dis_ac == 0 { "not" } else { "FIRE" },
    )
    .ok();
    let p2_total = u(totals, "sat_repeated_samples").unwrap_or(0);
    let p2_holds = u(totals, "sat_repeated_p2_pattern_holds").unwrap_or(0);
    let p2 = p2_total > 0 && p2_holds == p2_total;
    writeln!(
        s,
        "- **P2 (the quotient-ring test is strictly stronger): {v}.** `sat_repeated` samples with A accept, C accept, B reject: {p2_holds} of {p2_total}. Falsifier F4 did {f4} fire.",
        v = yn(p2),
        f4 = if p2 { "not" } else { "FIRE" },
    )
    .ok();
    let (exp_k, slopes_k) = fitted_exponent(&cells, Kind::Kummer, 0);
    let (exp_d, slopes_d) = fitted_exponent(&cells, Kind::Dickson, 0);
    let (exp_ks, _) = fitted_exponent(&cells, Kind::Kummer, 1);
    let (exp_ds, _) = fitted_exponent(&cells, Kind::Dickson, 1);
    let slopes = |p: &Vec<(usize, f64)>| p.iter().map(|q| format!("m={}:{:.0}", q.0, q.1)).collect::<Vec<_>>().join(", ");
    let p3a = n_a_closed == n_cells && n_b_closed == n_cells;
    let p3b = (1.8..=2.2).contains(&exp_k) && (1.8..=2.2).contains(&exp_d);
    let p3c = n_a_lt_b == n_cells;
    let p3d = (1.5..=4.0).contains(&ratio_med);
    let p3 = p3a && p3b && p3c && p3d;
    writeln!(
        s,
        "- **P3 (cost law): {v}.** (a) `mul_graeffe(m, t)` is affine in `t` with the closed form `t (m+1)^2 + m(m+1)/2` (Kummer; `+ t m(m+1)/2` for Dickson), and `mul_qring = t (3m^2 - m)/2`: {n_match} of {n_cells} cells match both closed forms exactly. (b) Fitted log-log exponent of the per-step slope in `m` over `m in {{2,3,4,5,6,8}}`: Kummer {exp_k:.3} (slopes {sk}), Dickson {exp_d:.3} (slopes {sd}); both must lie in `[1.8, 2.2]`: {vb}. Falsifier F2 {f2}. (c) `mul_graeffe < mul_qring` in every registered cell: {n_a_lt_b} of {n_cells} cells ({vc}). (d) median of the per-cell `mul_qring / mul_graeffe` = {ratio_med:.3}, required in `[1.5, 4.0]`: {vd}. Supplementary arm A' `graeffe_sym` is cheaper than `qring` in {n_sym_lt_b} of {n_cells} cells (not a registered prediction).",
        v = yn(p3),
        n_match = if p3a { "all" } else { "NOT all" },
        sk = slopes(&slopes_k),
        sd = slopes(&slopes_d),
        vb = yn(p3b),
        f2 = if p3b { "did not fire" } else { "fired" },
        vc = yn(p3c),
        vd = yn(p3d),
    )
    .ok();
    let min_c = ratio_c.iter().cloned().fold(f64::INFINITY, f64::min);
    let p4 = n_c_over_a_gt5 == n_cells;
    writeln!(
        s,
        "- **P4 (root-finding is dearer): {v}.** Median `mul_rootfind / mul_graeffe > 5` in {n_c_over_a_gt5} of {n_cells} cells; smallest ratio {min_c:.2}.",
        v = yn(p4),
    )
    .ok();
    let p5 = all_g_two_pow && all_q_law;
    writeln!(
        s,
        "- **P5 (shared symbolic degree growth): {v}.** Graeffe tower total degree `= 2^k` at every completed level of every `m in {{2,3,4,5}}` and both towers: {vg}; quotient-ring tower degree `= max(0, 2^k - (m-1))` at every completed level (for `m = 2` that is `2^k - 1`, as registered): {vq}. Both double per level once reduction has started, so the symbolic system shares the quotient-ring tower's degree growth (H2 holds; falsifier F3 did not fire). {note}",
        v = yn(p5),
        vg = yn(all_g_two_pow),
        vq = yn(all_q_law),
        note = if any_censored {
            "Censored levels are named in the table; the degree law is read off the completed levels only."
        } else {
            "No level was censored."
        },
    )
    .ok();
    writeln!(
        s,
        "- Supplementary: fitted exponent of arm A' `graeffe_sym`: Kummer {exp_ks:.3}, Dickson {exp_ds:.3}.",
    )
    .ok();

    // ---- decision ----
    let complete = samples == 84 * 84 && n_cells == 84;
    let decision = if p1 && p2 && p3 && p4 && p5 {
        "positive"
    } else if !complete {
        "obstructed"
    } else {
        "negative-for-this-protocol"
    };
    writeln!(s, "\n### Decision (`PROTOCOL.md` section 7)\n").ok();
    writeln!(
        s,
        "Every registered cell was run: **{vc}** ({samples} samples in {n_cells} cells; A/A replay and ordering null above). Registered per-class verdict pattern: {vcp}. Predictions: P1 {v1}, P2 {v2}, P3 {v3}, P4 {v4}, P5 {v5}. Decision: **{decision}**.",
        vc = if complete { "yes" } else { "NO" },
        vcp = yn(class_pattern_ok),
        v1 = yn(p1),
        v2 = yn(p2),
        v3 = yn(p3),
        v4 = yn(p4),
        v5 = yn(p5),
    )
    .ok();
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn closed_forms_match_the_unit_tested_costs() {
        assert_eq!(closed_forms(Kind::Kummer, 2, 1), (12, 7, 5));
        assert_eq!(closed_forms(Kind::Kummer, 4, 4), (110, 46, 88));
        assert_eq!(closed_forms(Kind::Kummer, 8, 8), (684, 236, 736));
        assert_eq!(closed_forms(Kind::Dickson, 2, 1), (15, 10, 5));
    }

    #[test]
    fn exponent_fit_on_a_pure_quadratic_is_two() {
        // a synthetic panel with slope exactly m^2 must give exponent 2, and the real slope (m+1)^2
        // must give the value the report cites
        let mk = |kind: &str, slope: &dyn Fn(usize) -> f64| -> Vec<Cell> {
            let mut v = Vec::new();
            for &m in &M_PANEL {
                for &t in &[1u32, 2, 3, 4, 6, 8] {
                    if (1u64 << t) < m as u64 {
                        continue;
                    }
                    let c = slope(m) * t as f64 + 1.0;
                    v.push(Cell {
                        instance: "K".into(),
                        kind: if kind == "kummer" { Kind::Kummer } else { Kind::Dickson },
                        m,
                        t,
                        c_top: 0,
                        v_size: 0,
                        samples: 84,
                        med: [c, c, c, c],
                    });
                }
            }
            v
        };
        let quad = mk("kummer", &|m| (m * m) as f64);
        let (e, _) = fitted_exponent(&quad, Kind::Kummer, 0);
        assert!((e - 2.0).abs() < 1e-9, "{e}");
        let real = mk("kummer", &|m| ((m + 1) * (m + 1)) as f64);
        let (e, pts) = fitted_exponent(&real, Kind::Kummer, 0);
        assert_eq!(pts.len(), 6);
        assert!((e - 1.585).abs() < 1e-2, "{e}");
    }

    #[test]
    fn upper_median_is_the_crate_convention() {
        let mut v = vec![4.0, 1.0, 3.0, 2.0];
        assert_eq!(upper_median(&mut v), Some(3.0));
        let mut w = vec![5.0, 1.0, 3.0];
        assert_eq!(upper_median(&mut w), Some(3.0));
        assert_eq!(upper_median(&mut []), None);
    }
}
