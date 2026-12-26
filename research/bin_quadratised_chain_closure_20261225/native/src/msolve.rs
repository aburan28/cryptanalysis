//! Native `msolve 0.11.0 -g 2 -v 2 -t 1` Boolean F4 (`boolean` ring, x^2 = x)
//! driver, F4 matrix telemetry parser, reduced Boolean Groebner basis parser,
//! and exact unit-propagation + backtracking Boolean witness enumerator.

use crate::anf::{Anf, BuiltSystem};
use std::collections::BTreeSet;
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);

struct TempDirGuard {
    dir: PathBuf,
}

impl TempDirGuard {
    fn create() -> Self {
        let seq = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
        let pid = std::process::id();
        let dir = std::env::temp_dir().join(format!("bin-quad-msolve-{pid}-{seq}"));
        fs::create_dir_all(&dir).expect("create temp msolve dir");
        Self { dir }
    }
}

impl Drop for TempDirGuard {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

#[derive(Clone, Debug)]
pub struct MsolveRun {
    pub unsat: bool,
    pub max_f4_degree: u32,
    pub peak_rows: u64,
    pub peak_cols: u64,
    pub peak_f4_cells: u64,
    pub total_f4_cells: u64,
    pub f4_rounds: u64,
    pub peak_density_pct: f64,
    pub basis_size: usize,
    pub wall_ms: f64,
    pub planted_residuals_zero: bool,
    pub gb_exhausted: bool,
    pub outer_solutions: BTreeSet<Vec<u64>>,
    pub planted_recovered: bool,
}

fn format_boolean_msolve(sys: &BuiltSystem) -> String {
    let mut out = String::with_capacity(sys.polys.len() * 64);
    for v in 0..sys.nvars {
        if v > 0 {
            out.push_str(", ");
        }
        out.push('v');
        out.push_str(&v.to_string());
    }
    out.push_str("\nboolean\n");
    for (pi, poly) in sys.polys.iter().enumerate() {
        if pi > 0 {
            out.push_str(",\n");
        }
        if poly.0.is_empty() {
            out.push('0');
            continue;
        }
        for (ti, &m) in poly.0.iter().enumerate() {
            if ti > 0 {
                out.push_str(" + ");
            }
            if m == 0 {
                out.push('1');
            } else {
                let mut first = true;
                for v in 0..sys.nvars {
                    if (m >> v) & 1 == 1 {
                        if !first {
                            out.push('*');
                        }
                        first = false;
                        out.push('v');
                        out.push_str(&v.to_string());
                    }
                }
            }
        }
    }
    out.push('\n');
    out
}

fn parse_msolve_gb(text: &str) -> Vec<Anf> {
    let mut body = String::new();
    for line in text.lines() {
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        body.push_str(t);
    }
    let trimmed = body
        .trim()
        .trim_start_matches('[')
        .trim_end_matches(':')
        .trim_end_matches(']');
    if trimmed.is_empty() {
        return Vec::new();
    }
    let mut out = Vec::new();
    for poly_str in trimmed.split(',') {
        let pstr = poly_str.trim();
        if pstr.is_empty() || pstr == "0" {
            continue;
        }
        let mut monos = Vec::new();
        for term in pstr.split('+') {
            let t = term.trim();
            if t.is_empty() || t == "0" {
                continue;
            }
            if t == "1" {
                monos.push(0u128);
                continue;
            }
            let mut m = 0u128;
            for factor in t.split('*') {
                let f = factor.trim();
                if f == "1" || f.is_empty() {
                    continue;
                }
                let var_part = f.split('^').next().unwrap_or(f);
                if let Some(num) = var_part.strip_prefix('v') {
                    let v: usize = num.parse().expect("valid msolve variable index");
                    m |= 1u128 << v;
                }
            }
            monos.push(m);
        }
        monos.sort_unstable();
        // Deduplicate mod 2
        let mut dedup = Vec::with_capacity(monos.len());
        let mut i = 0;
        while i < monos.len() {
            let cur = monos[i];
            let mut cnt = 1;
            while i + cnt < monos.len() && monos[i + cnt] == cur {
                cnt += 1;
            }
            if cnt % 2 == 1 {
                dedup.push(cur);
            }
            i += cnt;
        }
        if !dedup.is_empty() {
            out.push(Anf(dedup));
        }
    }
    out
}

fn parse_msolve_telemetry(log: &str) -> (u32, u64, u64, u64, u64, u64, f64) {
    let mut max_deg = 0u32;
    let mut peak_rows = 0u64;
    let mut peak_cols = 0u64;
    let mut peak_cells = 0u64;
    let mut total_cells = 0u64;
    let mut f4_rounds = 0u64;
    let mut peak_density_pct = 0.0f64;

    for line in log.lines() {
        let t = line.trim();
        if let Some(rest) = t.strip_prefix("max. matrix data") {
            // e.g. "max. matrix data               608 x 564 (1.511%)"
            let tokens: Vec<&str> = rest.split_whitespace().collect();
            if tokens.len() >= 3 && tokens[1] == "x" {
                if let (Ok(r), Ok(c)) = (tokens[0].parse::<u64>(), tokens[2].parse::<u64>()) {
                    let cells = r.saturating_mul(c);
                    if cells >= peak_cells {
                        peak_cells = cells;
                        peak_rows = r;
                        peak_cols = c;
                        if let Some(pct_tok) = tokens.get(3) {
                            let clean = pct_tok.trim_matches(|ch| ch == '(' || ch == ')' || ch == '%');
                            if let Ok(pct) = clean.parse::<f64>() {
                                peak_density_pct = pct;
                            }
                        }
                    }
                }
            }
            continue;
        }
        // F4 round row: "<deg> <sel> <pairs> <rows> x <cols> <density>% ..."
        let tokens: Vec<&str> = t.split_whitespace().collect();
        if tokens.len() >= 7 && tokens[4] == "x" {
            if let (Ok(deg), Ok(rows), Ok(cols)) = (
                tokens[0].parse::<u32>(),
                tokens[3].parse::<u64>(),
                tokens[5].parse::<u64>(),
            ) {
                f4_rounds += 1;
                max_deg = max_deg.max(deg);
                let cells = rows.saturating_mul(cols);
                total_cells = total_cells.saturating_add(cells);
                if cells >= peak_cells {
                    peak_cells = cells;
                    peak_rows = rows;
                    peak_cols = cols;
                    let pct_clean = tokens[6].trim_end_matches('%');
                    if let Ok(pct) = pct_clean.parse::<f64>() {
                        peak_density_pct = pct;
                    }
                }
            }
        }
    }
    (
        max_deg,
        peak_rows,
        peak_cols,
        peak_cells,
        total_cells,
        f4_rounds,
        peak_density_pct,
    )
}

/// Exact bounded DPLL + unit propagation enumerator for Boolean Groebner bases.
/// Prefers branching on the `outer_vars` (`0..m*l`) factor-base bits first so internal
/// wires and quadratisation auxiliaries collapse immediately by unit propagation.
fn enumerate_boolean_gb_solutions(
    gb: &[Anf],
    nvars: usize,
    outer_vars: usize,
    max_nodes: usize,
) -> (Vec<u128>, bool) {
    let mut solutions = Vec::new();
    let mut nodes = 0usize;
    let mut exhausted = true;
    dpll_gb(
        gb,
        nvars,
        outer_vars,
        0u128,
        0u128,
        &mut solutions,
        &mut nodes,
        max_nodes,
        &mut exhausted,
    );
    (solutions, exhausted)
}

#[allow(clippy::too_many_arguments)]
fn dpll_gb(
    gb: &[Anf],
    nvars: usize,
    outer_vars: usize,
    mut assigned: u128,
    mut values: u128,
    solutions: &mut Vec<u128>,
    nodes: &mut usize,
    max_nodes: usize,
    exhausted: &mut bool,
) {
    if *nodes >= max_nodes {
        *exhausted = false;
        return;
    }
    *nodes += 1;

    // Unit propagation loop (bounded by nvars + 1).
    let mut reduced_polys: Vec<Vec<u128>> = Vec::with_capacity(gb.len());
    for _ in 0..=nvars {
        reduced_polys.clear();
        let mut changed = false;
        for poly in gb {
            let mut rem: Vec<u128> = Vec::with_capacity(poly.0.len());
            for &m in &poly.0 {
                // If any assigned variable in m is 0, the monomial vanishes.
                if (m & assigned & !values) != 0 {
                    continue;
                }
                rem.push(m & !assigned);
            }
            if rem.is_empty() {
                continue;
            }
            rem.sort_unstable();
            let mut simp = Vec::with_capacity(rem.len());
            let mut i = 0;
            while i < rem.len() {
                let cur = rem[i];
                let mut cnt = 1usize;
                while i + cnt < rem.len() && rem[i + cnt] == cur {
                    cnt += 1;
                }
                if cnt % 2 == 1 {
                    simp.push(cur);
                }
                i += cnt;
            }
            if simp.is_empty() {
                continue;
            }
            // Constant 1 => conflict!
            if simp.len() == 1 && simp[0] == 0 {
                return;
            }
            // Unit polynomial: single variable v (with optional constant 1)
            if simp.len() == 1 && simp[0].count_ones() == 1 {
                let vbit = simp[0];
                if (assigned & vbit) != 0 {
                    if (values & vbit) != 0 {
                        return;
                    }
                } else {
                    assigned |= vbit;
                    changed = true;
                }
                continue;
            }
            if simp.len() == 2 && simp[0] == 0 && simp[1].count_ones() == 1 {
                let vbit = simp[1];
                if (assigned & vbit) != 0 {
                    if (values & vbit) == 0 {
                        return;
                    }
                } else {
                    assigned |= vbit;
                    values |= vbit;
                    changed = true;
                }
                continue;
            }
            reduced_polys.push(simp);
        }
        if !changed {
            break;
        }
    }

    if reduced_polys.is_empty() {
        // Check if any variables are still unassigned.
        let all_mask = if nvars == 128 {
            u128::MAX
        } else {
            (1u128 << nvars) - 1
        };
        let free = all_mask & !assigned;
        if free == 0 {
            solutions.push(values);
            return;
        }
        let v = free.trailing_zeros() as usize;
        let vbit = 1u128 << v;
        dpll_gb(
            gb,
            nvars,
            outer_vars,
            assigned | vbit,
            values,
            solutions,
            nodes,
            max_nodes,
            exhausted,
        );
        dpll_gb(
            gb,
            nvars,
            outer_vars,
            assigned | vbit,
            values | vbit,
            solutions,
            nodes,
            max_nodes,
            exhausted,
        );
        return;
    }

    // Prefer branching on an unassigned outer factor-base variable (0..outer_vars) that
    // appears in the remaining polynomials; fall back to shortest remaining polynomial.
    let outer_mask = if outer_vars >= 128 {
        u128::MAX
    } else {
        (1u128 << outer_vars) - 1
    };
    let free_outer = outer_mask & !assigned;
    let v = if free_outer != 0 {
        free_outer.trailing_zeros() as usize
    } else {
        let best_poly = reduced_polys
            .iter()
            .min_by_key(|p| {
                let max_d = p.iter().map(|m| m.count_ones()).max().unwrap_or(0);
                (max_d, p.len())
            })
            .expect("non-empty reduced_polys");
        let branch_mask = best_poly.iter().copied().find(|&m| m != 0).expect("nonzero mono");
        branch_mask.trailing_zeros() as usize
    };
    let vbit = 1u128 << v;

    dpll_gb(
        gb,
        nvars,
        outer_vars,
        assigned | vbit,
        values,
        solutions,
        nodes,
        max_nodes,
        exhausted,
    );
    dpll_gb(
        gb,
        nvars,
        outer_vars,
        assigned | vbit,
        values | vbit,
        solutions,
        nodes,
        max_nodes,
        exhausted,
    );
}

pub fn solve_with_msolve(sys: &BuiltSystem) -> MsolveRun {
    let guard = TempDirGuard::create();
    let in_path = guard.dir.join("in.ms");
    let out_path = guard.dir.join("out.ms");
    fs::write(&in_path, format_boolean_msolve(sys)).expect("write msolve input");

    let t0 = Instant::now();
    let output = Command::new("msolve")
        .args(["-g", "2", "-v", "2", "-t", "4", "-f"])
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .output()
        .expect("failed to invoke msolve binary");
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

    assert!(
        output.status.success(),
        "msolve exited with {:?}: {}",
        output.status,
        String::from_utf8_lossy(&output.stderr)
    );

    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    let (
        max_f4_degree,
        peak_rows,
        peak_cols,
        peak_f4_cells,
        total_f4_cells,
        f4_rounds,
        peak_density_pct,
    ) = parse_msolve_telemetry(&log);

    let out_text = fs::read_to_string(&out_path).expect("read msolve output");
    let gb = parse_msolve_gb(&out_text);
    let basis_size = gb.len();
    let unsat = gb.len() == 1 && gb[0].0.len() == 1 && gb[0].0[0] == 0;

    let mut planted_residuals_zero = true;
    let mut gb_exhausted = true;
    let mut outer_solutions = BTreeSet::new();
    let mut planted_recovered = false;

    if !unsat {
        if let Some(bits) = &sys.planted {
            planted_residuals_zero = gb.iter().all(|p| !p.eval(bits));
            let planted_outer = sys.outer_abscissas(bits);
            let (sol_masks, ex) =
                enumerate_boolean_gb_solutions(&gb, sys.nvars, sys.m * sys.l, 200_000);
            gb_exhausted = ex;
            for mask in sol_masks {
                let bvec: Vec<bool> = (0..sys.nvars).map(|i| (mask >> i) & 1 == 1).collect();
                assert!(
                    sys.eval_holds(&bvec),
                    "recovered GB root failed original system verification"
                );
                outer_solutions.insert(sys.outer_abscissas(&bvec));
            }
            planted_recovered = outer_solutions.contains(&planted_outer);
        }
    } else if sys.planted.is_some() {
        planted_residuals_zero = false;
        planted_recovered = false;
    }

    MsolveRun {
        unsat,
        max_f4_degree,
        peak_rows,
        peak_cols,
        peak_f4_cells,
        total_f4_cells,
        f4_rounds,
        peak_density_pct,
        basis_size,
        wall_ms,
        planted_residuals_zero,
        gb_exhausted,
        outer_solutions,
        planted_recovered,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::anf::{Arm, build_planted, build_target, decomposable, plant, random_basis, verify_outer_tuple_lifts};
    use crate::curve::{Curve, Pt};
    use crate::gf2n::{Rng, field};

    #[test]
    fn msolve_boolean_agrees_across_all_four_arms_on_sat_and_unsat() {
        let f = field(9);
        let c = Curve { f, a: 0, b: 1 };
        let mut rng = Rng(12345);
        let p = plant(&c, 2, 3, &mut rng);
        let mut sat_sets = Vec::new();
        for arm in Arm::ALL {
            let b = build_planted(&c, arm, &p);
            let r = solve_with_msolve(&b);
            assert!(!r.unsat);
            assert!(r.planted_residuals_zero);
            assert!(r.gb_exhausted);
            assert!(r.planted_recovered);
            for tup in &r.outer_solutions {
                assert!(verify_outer_tuple_lifts(&c, tup, b.xr));
            }
            sat_sets.push(r.outer_solutions);
        }
        for s in &sat_sets[1..] {
            assert_eq!(s, &sat_sets[0], "4-arm outer solution sets must match identically");
        }

        let basis = random_basis(&f, 2, &mut rng);
        let mut target_xr = None;
        for _ in 0..256 {
            let r = c.random_point(&mut rng);
            if !decomposable(&c, &basis, 3, r) {
                if let Pt::A(x, _) = r {
                    target_xr = Some(x);
                    break;
                }
            }
        }
        let xr = target_xr.expect("unsat target");
        for arm in Arm::ALL {
            let b = build_target(&c, arm, &basis, 3, xr);
            let r = solve_with_msolve(&b);
            assert!(r.unsat, "msolve should refute UNSAT draw in {}", arm.name());
            assert_eq!(r.basis_size, 1);
        }
    }
}
