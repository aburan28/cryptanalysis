#![forbid(unsafe_code)]

//! Wave 80C: PRIME-SPARSE-LA-SGE-WIEDEMANN-LANCZOS-FLOOR-20261225 (EXP-PSLA-001).
//! Zero-dependency exact Rust harness for:
//! - Panel 1: 5-solver exact Z/NZ LA benchmark (Dense Gauss, SGE, Scalar/Block Wiedemann, Lanczos)
//! - Panel 2: Live F_p^* L[1/2] smooth power-law matrices (20b..28b) vs E(F_p) uniform m=2, m=3 contrast
//! - Panel 3: Cold 24-curve prime-field E(F_p) ECDLP audit (12b..18b) & Impossible-O(|B|)-LA Harvest Floor

mod ec;
mod field;
mod sparse_la;

use crate::ec::{generate_prime_order_curves, pollard_rho_w16, run_ec_ic_m2, run_ec_ic_m3};
use crate::field::{
    first_k_primes, is_prime_u64, mean_f64, median_f64, mod_add, mod_inv, mod_mul, mod_neg,
    mod_pow, ols_log2, OlsFit, Rng64,
};
use crate::sparse_la::{
    generate_synthetic_corank1_matrix, normalize_kernel, solve_block_wiedemann_4,
    solve_dense_gauss, solve_lanczos_mod_n, solve_scalar_wiedemann, solve_sge_peel,
    MatrixStructureStats, SolveStats, SparseMatrix,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

struct SeedsConfig {
    p1_modulus: u64,
    p1_dims: Vec<usize>,
    p1_matrices_per_dim: usize,
    p1_row_weight: usize,
    p1_matrix_seed: u64,
    p1_solver_seed: u64,
    p2_rungs_bits: Vec<u32>,
    p2_primes_per_rung: usize,
    p2_fb_sizes: Vec<usize>,
    p2_excess_rows: usize,
    p2_prime_seed: u64,
    p2_harvest_seed: u64,
    p2_solver_seed: u64,
    p3_rungs_bits: Vec<u32>,
    p3_curves_per_rung: usize,
    p3_curve_seed: u64,
    p3_target_seed: u64,
    p3_rho_primary_seed: u64,
    p3_rho_aa_seed: u64,
    p3_ic_m2_seed: u64,
    p3_ic_m3_seed: u64,
    p3_solver_seed: u64,
}

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[(pos + needle.len())..];
    let colon = after.find(':').expect("colon");
    let rest = after[(colon + 1)..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().expect("parse u64")
}

fn extract_vec_u64(json: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[(pos + needle.len())..];
    let lb = after.find('[').expect("lbracket");
    let rb = after.find(']').expect("rbracket");
    after[(lb + 1)..rb]
        .split(',')
        .map(|s| s.trim().parse::<u64>().expect("parse array u64"))
        .collect()
}

fn parse_seeds(path: &Path) -> SeedsConfig {
    let raw = fs::read_to_string(path).expect("read SEEDS.json");
    let p1_sec = &raw[raw.find("\"panel1_synthetic_la\"").expect("p1")..raw.find("\"panel2_fp_star_smooth\"").expect("p2")];
    let p2_sec = &raw[raw.find("\"panel2_fp_star_smooth\"").expect("p2")..raw.find("\"panel3_prime_ecdlp_floor\"").expect("p3")];
    let p3_sec = &raw[raw.find("\"panel3_prime_ecdlp_floor\"").expect("p3")..];
    SeedsConfig {
        p1_modulus: extract_u64(p1_sec, "modulus_prime"),
        p1_dims: extract_vec_u64(p1_sec, "dims").into_iter().map(|x| x as usize).collect(),
        p1_matrices_per_dim: extract_u64(p1_sec, "matrices_per_dim") as usize,
        p1_row_weight: extract_u64(p1_sec, "row_weight") as usize,
        p1_matrix_seed: extract_u64(p1_sec, "matrix_seed"),
        p1_solver_seed: extract_u64(p1_sec, "solver_seed"),
        p2_rungs_bits: extract_vec_u64(p2_sec, "rungs_bits").into_iter().map(|x| x as u32).collect(),
        p2_primes_per_rung: extract_u64(p2_sec, "primes_per_rung") as usize,
        p2_fb_sizes: extract_vec_u64(p2_sec, "fb_sizes").into_iter().map(|x| x as usize).collect(),
        p2_excess_rows: extract_u64(p2_sec, "excess_rows") as usize,
        p2_prime_seed: extract_u64(p2_sec, "prime_seed"),
        p2_harvest_seed: extract_u64(p2_sec, "harvest_seed"),
        p2_solver_seed: extract_u64(p2_sec, "solver_seed"),
        p3_rungs_bits: extract_vec_u64(p3_sec, "rungs_bits").into_iter().map(|x| x as u32).collect(),
        p3_curves_per_rung: extract_u64(p3_sec, "curves_per_rung") as usize,
        p3_curve_seed: extract_u64(p3_sec, "curve_seed"),
        p3_target_seed: extract_u64(p3_sec, "target_seed"),
        p3_rho_primary_seed: extract_u64(p3_sec, "rho_primary_seed"),
        p3_rho_aa_seed: extract_u64(p3_sec, "rho_aa_seed"),
        p3_ic_m2_seed: extract_u64(p3_sec, "ic_m2_seed"),
        p3_ic_m3_seed: extract_u64(p3_sec, "ic_m3_seed"),
        p3_solver_seed: extract_u64(p3_sec, "solver_seed"),
    }
}

/// Factor `val` completely over `fb_primes`. Returns exponent vector `(idx, exp)` if smooth.
fn factor_over_fb(mut val: u64, fb_primes: &[u64]) -> Option<Vec<(usize, u64)>> {
    if val <= 1 {
        return None;
    }
    let mut factors = Vec::new();
    for (idx, &pr) in fb_primes.iter().enumerate() {
        if val.is_multiple_of(pr) {
            let mut e = 0u64;
            while val.is_multiple_of(pr) {
                val /= pr;
                e += 1;
            }
            factors.push((idx, e));
            if val == 1 {
                return Some(factors);
            }
        }
        if pr * pr > val {
            break;
        }
    }
    if val == 1 {
        return Some(factors);
    }
    // Check if remaining prime factor is inside fb_primes via binary search
    if let Ok(idx) = fb_primes.binary_search(&val) {
        factors.push((idx, 1));
        return Some(factors);
    }
    None
}

fn generate_safe_prime(bits: u32, rng: &mut Rng64, used: &mut Vec<u64>) -> (u64, u64) {
    let lo_q = 1u64 << (bits - 2);
    let hi_q = (1u64 << (bits - 1)) - 1;
    loop {
        let q = lo_q + (rng.gen_range(hi_q - lo_q) | 1);
        let p = 2 * q + 1;
        if p < (1u64 << (bits - 1)) || used.contains(&p) {
            continue;
        }
        if is_prime_u64(q) && is_prime_u64(p) {
            used.push(p);
            return (p, q);
        }
    }
}

fn find_order_q_generator(p: u64, q: u64) -> u64 {
    for base in 2..p {
        let g = mod_mul(base, base, p);
        if g > 1 && mod_pow(g, q, p) == 1 {
            return g;
        }
    }
    panic!("no order-q generator")
}

struct FpStarRun {
    bits: u32,
    p: u64,
    q: u64,
    fb_size: usize,
    nrows: usize,
    harvest_trials: u64,
    structure: MatrixStructureStats,
    solvers: Vec<(SolveStats, u64, bool)>,
    sge_dim_compression: f64,
    sge_mul_reduction: f64,
}

fn run_fp_star_instance(
    bits: u32,
    p: u64,
    q: u64,
    fb_size: usize,
    excess_rows: usize,
    harvest_seed: u64,
    solver_seed: u64,
) -> FpStarRun {
    let mut rng = Rng64::new(harvest_seed ^ p);
    let g = find_order_q_generator(p, q);
    let x_true = 2 + rng.gen_range(q - 3);
    let h = mod_pow(g, x_true, p);
    let fb_primes = first_k_primes(fb_size);

    let target_rows = fb_size + excess_rows;
    let mut rel_rows: Vec<Vec<(usize, u64)>> = Vec::with_capacity(target_rows);
    let mut rel_a: Vec<u64> = Vec::with_capacity(target_rows);
    let mut rel_b: Vec<u64> = Vec::with_capacity(target_rows);
    let mut trials = 0u64;

    let mut cur_a = rng.gen_nonzero(q);
    let mut cur_b = rng.gen_nonzero(q);
    let mut cur_val = mod_mul(mod_pow(g, cur_a, p), mod_pow(h, cur_b, p), p);
    let mut step_a = [0u64; 8];
    let mut step_b = [0u64; 8];
    let mut step_val = [0u64; 8];
    for j in 0..8 {
        step_a[j] = rng.gen_nonzero(q);
        step_b[j] = rng.gen_nonzero(q);
        step_val[j] = mod_mul(mod_pow(g, step_a[j], p), mod_pow(h, step_b[j], p), p);
    }

    while rel_rows.len() < target_rows {
        let sidx = (rng.next_u64() & 7) as usize;
        cur_val = mod_mul(cur_val, step_val[sidx], p);
        cur_a = mod_add(cur_a, step_a[sidx], q);
        cur_b = mod_add(cur_b, step_b[sidx], q);
        trials += 1;
        if let Some(factors) = factor_over_fb(cur_val, &fb_primes) {
            rel_rows.push(factors);
            rel_a.push(cur_a);
            rel_b.push(cur_b);
        }
    }

    let rel_mat = SparseMatrix::new(rel_rows.len(), fb_size, q, rel_rows);
    let structure = rel_mat.structure_stats();
    let at = rel_mat.transpose();

    let s1 = solve_dense_gauss(&at);
    let s2 = solve_sge_peel(&at, solver_seed ^ p);
    let s3 = solve_scalar_wiedemann(&at, solver_seed ^ p);
    let s4 = solve_block_wiedemann_4(&at, solver_seed ^ p);
    let s5 = solve_lanczos_mod_n(&at, solver_seed ^ p);

    let sge_dim_compression = (at.ncols as f64) / (s2.sge_core_cols.max(1) as f64);
    let sge_mul_reduction = (s1.mul_mod_n as f64) / (s2.mul_mod_n.max(1) as f64);

    let mut solvers = Vec::with_capacity(5);
    for st in [s1, s2, s3, s4, s5] {
        let mut sum_a = 0u64;
        let mut sum_b = 0u64;
        for i in 0..st.kernel.len() {
            let wi = st.kernel[i] % q;
            if wi == 0 {
                continue;
            }
            sum_a = mod_add(sum_a, mod_mul(wi, rel_a[i], q), q);
            sum_b = mod_add(sum_b, mod_mul(wi, rel_b[i], q), q);
        }
        let (x_rec, ok) = if sum_b != 0 {
            if let Some(inv_b) = mod_inv(sum_b, q) {
                let xr = mod_neg(mod_mul(sum_a, inv_b, q), q);
                (xr, mod_pow(g, xr, p) == h)
            } else {
                (0, false)
            }
        } else {
            (0, false)
        };
        solvers.push((st, x_rec, ok));
    }

    FpStarRun {
        bits,
        p,
        q,
        fb_size,
        nrows: rel_mat.nrows,
        harvest_trials: trials,
        structure,
        solvers,
        sge_dim_compression,
        sge_mul_reduction,
    }
}

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6},\"n\":{}}}",
        f.slope, f.intercept, f.r2, f.ci95_low, f.ci95_high, f.n
    )
}

fn fmt_solve(s: &SolveStats) -> String {
    format!(
        "{{\"solver\":\"{}\",\"verified\":{},\"mul_mod_n\":{},\"matvecs\":{},\"seq_krylov_depth\":{},\"wall_us\":{},\"peak_bytes\":{},\"sge_core_cols\":{},\"sge_core_rows\":{},\"restarts\":{}}}",
        s.solver,
        s.verified,
        s.mul_mod_n,
        s.matvecs,
        s.seq_krylov_depth,
        s.wall_us,
        s.peak_bytes,
        s.sge_core_cols,
        s.sge_core_rows,
        s.restarts
    )
}

fn fmt_struct(st: &MatrixStructureStats) -> String {
    format!(
        "{{\"nrows\":{},\"ncols\":{},\"nnz\":{},\"mean_row_weight\":{:.4},\"mean_col_deg\":{:.4},\"max_col_deg\":{},\"top_col_frac\":{:.6},\"top3_col_mean_frac\":{:.6},\"col_deg_cv\":{:.6},\"tail_le2_frac\":{:.6},\"two_core_cols\":{},\"two_core_frac\":{:.6}}}",
        st.nrows,
        st.ncols,
        st.nnz,
        st.mean_row_weight,
        st.mean_col_deg,
        st.max_col_deg,
        st.top_col_frac,
        st.top3_col_mean_frac,
        st.col_deg_cv,
        st.tail_le2_frac,
        st.two_core_cols,
        st.two_core_frac
    )
}

fn main() {
    let t_total = Instant::now();
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = Some(args[i + 1].clone());
                i += 2;
            }
            "--out" => {
                out_path = Some(args[i + 1].clone());
                i += 2;
            }
            _ => i += 1,
        }
    }
    let seeds_path = seeds_path.expect("usage: --seeds SEEDS.json --out results.json");
    let out_path = out_path.expect("usage: --seeds SEEDS.json --out results.json");
    let cfg = parse_seeds(Path::new(&seeds_path));

    // ===================== PANEL 1: 5-SOLVER SYNTHETIC BENCHMARK =====================
    let mut p1_rng = Rng64::new(cfg.p1_matrix_seed);
    let mut p1_records_json = Vec::new();
    let mut p1_total_runs = 0usize;
    let mut p1_verified_runs = 0usize;
    let mut p1_exact_parity_matrices = 0usize;
    let mut p1_total_matrices = 0usize;

    let mut xs_dim = Vec::new();
    let mut ys_dense = Vec::new();
    let mut ys_sge = Vec::new();
    let mut ys_swied = Vec::new();
    let mut ys_bwied = Vec::new();
    let mut ys_lanc = Vec::new();

    let mut d512_dense_muls = Vec::new();
    let mut d512_lanc_muls = Vec::new();
    let mut d512_swied_muls = Vec::new();
    let mut d512_bwied_muls = Vec::new();
    let mut d512_dense_us = Vec::new();
    let mut d512_lanc_us = Vec::new();
    let mut d512_swied_depth = Vec::new();
    let mut d512_bwied_depth = Vec::new();
    let mut d512_swied_mv = Vec::new();
    let mut d512_lanc_mv = Vec::new();
    let mut d512_lanc_bytes = Vec::new();

    for &d in &cfg.p1_dims {
        for idx in 0..cfg.p1_matrices_per_dim {
            p1_total_matrices += 1;
            let (mat, k_true) =
                generate_synthetic_corank1_matrix(d, cfg.p1_row_weight, cfg.p1_modulus, &mut p1_rng);
            let k_true_norm = normalize_kernel(&k_true, cfg.p1_modulus);
            let s_seed = cfg.p1_solver_seed ^ ((d as u64) << 16) ^ (idx as u64);

            let r_dense = solve_dense_gauss(&mat);
            let r_sge = solve_sge_peel(&mat, s_seed);
            let r_swied = solve_scalar_wiedemann(&mat, s_seed);
            let r_bwied = solve_block_wiedemann_4(&mat, s_seed);
            let r_lanc = solve_lanczos_mod_n(&mat, s_seed);

            let all_runs = [&r_dense, &r_sge, &r_swied, &r_bwied, &r_lanc];
            let mut all_parity = true;
            for r in &all_runs {
                p1_total_runs += 1;
                if r.verified {
                    p1_verified_runs += 1;
                }
                if !r.verified || normalize_kernel(&r.kernel, cfg.p1_modulus) != k_true_norm {
                    all_parity = false;
                }
            }
            if all_parity {
                p1_exact_parity_matrices += 1;
            }

            xs_dim.push((d as f64).log2());
            ys_dense.push((r_dense.mul_mod_n.max(1) as f64).log2());
            ys_sge.push((r_sge.mul_mod_n.max(1) as f64).log2());
            ys_swied.push((r_swied.mul_mod_n.max(1) as f64).log2());
            ys_bwied.push((r_bwied.mul_mod_n.max(1) as f64).log2());
            ys_lanc.push((r_lanc.mul_mod_n.max(1) as f64).log2());

            if d == 512 {
                d512_dense_muls.push(r_dense.mul_mod_n as f64);
                d512_lanc_muls.push(r_lanc.mul_mod_n as f64);
                d512_swied_muls.push(r_swied.mul_mod_n as f64);
                d512_bwied_muls.push(r_bwied.mul_mod_n as f64);
                d512_dense_us.push(r_dense.wall_us.max(1) as f64);
                d512_lanc_us.push(r_lanc.wall_us.max(1) as f64);
                d512_swied_depth.push(r_swied.seq_krylov_depth as f64);
                d512_bwied_depth.push(r_bwied.seq_krylov_depth as f64);
                d512_swied_mv.push(r_swied.matvecs as f64);
                d512_lanc_mv.push(r_lanc.matvecs as f64);
                d512_lanc_bytes.push(r_lanc.peak_bytes as f64);
            }

            let solvers_json: Vec<String> = all_runs.iter().map(|r| fmt_solve(r)).collect();
            p1_records_json.push(format!(
                "{{\"dim\":{},\"instance\":{},\"nnz\":{},\"exact_5way_parity\":{},\"solvers\":[{}]}}",
                d,
                idx,
                mat.nnz(),
                all_parity,
                solvers_json.join(",")
            ));
        }
    }

    let p1_ols_dense = ols_log2(&xs_dim, &ys_dense);
    let p1_ols_sge = ols_log2(&xs_dim, &ys_sge);
    let p1_ols_swied = ols_log2(&xs_dim, &ys_swied);
    let p1_ols_bwied = ols_log2(&xs_dim, &ys_bwied);
    let p1_ols_lanc = ols_log2(&xs_dim, &ys_lanc);
    let d512_lanc_mul_speedup = mean_f64(&d512_dense_muls) / mean_f64(&d512_lanc_muls);
    let d512_swied_mul_speedup = mean_f64(&d512_dense_muls) / mean_f64(&d512_swied_muls);
    let d512_bwied_mul_speedup = mean_f64(&d512_dense_muls) / mean_f64(&d512_bwied_muls);
    let d512_lanc_wall_speedup = mean_f64(&d512_dense_us) / mean_f64(&d512_lanc_us);
    let d512_block_depth_reduction = mean_f64(&d512_swied_depth) / mean_f64(&d512_bwied_depth);
    let d512_lanc_matvec_reduction = mean_f64(&d512_swied_mv) / mean_f64(&d512_lanc_mv);
    let d512_lanc_max_bytes = d512_lanc_bytes
        .iter()
        .copied()
        .fold(0.0_f64, f64::max) as usize;

    // ===================== PANEL 2: F_p^* POWER-LAW SMOOTH CONTROL =====================
    let mut p2_prime_rng = Rng64::new(cfg.p2_prime_seed);
    let mut used_safe_p = Vec::new();
    let mut p2_runs = Vec::new();
    let mut p2_total_solves = 0usize;
    let mut p2_verified_solves = 0usize;

    for (r_idx, &bits) in cfg.p2_rungs_bits.iter().enumerate() {
        let fb_size = cfg.p2_fb_sizes[r_idx];
        for inst in 0..cfg.p2_primes_per_rung {
            let (p, q) = generate_safe_prime(bits, &mut p2_prime_rng, &mut used_safe_p);
            let run = run_fp_star_instance(
                bits,
                p,
                q,
                fb_size,
                cfg.p2_excess_rows,
                cfg.p2_harvest_seed ^ ((r_idx as u64) << 8) ^ (inst as u64),
                cfg.p2_solver_seed ^ ((r_idx as u64) << 8) ^ (inst as u64),
            );
            for (st, _, dlp_ok) in &run.solvers {
                p2_total_solves += 1;
                if st.verified && *dlp_ok {
                    p2_verified_solves += 1;
                }
            }
            p2_runs.push(run);
        }
    }

    let fp_star_mean_top_col: f64 =
        mean_f64(&p2_runs.iter().map(|r| r.structure.top_col_frac).collect::<Vec<_>>());
    let fp_star_mean_cv: f64 =
        mean_f64(&p2_runs.iter().map(|r| r.structure.col_deg_cv).collect::<Vec<_>>());
    let fp_star_mean_sge_dim: f64 =
        mean_f64(&p2_runs.iter().map(|r| r.sge_dim_compression).collect::<Vec<_>>());
    let fp_star_min_sge_dim: f64 = p2_runs
        .iter()
        .map(|r| r.sge_dim_compression)
        .fold(f64::INFINITY, f64::min);
    let fp_star_mean_sge_mul: f64 =
        mean_f64(&p2_runs.iter().map(|r| r.sge_mul_reduction).collect::<Vec<_>>());
    let fp_star_mean_2core: f64 =
        mean_f64(&p2_runs.iter().map(|r| r.structure.two_core_frac).collect::<Vec<_>>());

    let p2_records_json: Vec<String> = p2_runs
        .iter()
        .map(|r| {
            let sv: Vec<String> = r
                .solvers
                .iter()
                .map(|(st, xr, ok)| {
                    format!(
                        "{{\"stats\":{},\"x_rec\":{},\"dlp_verified\":{}}}",
                        fmt_solve(st),
                        xr,
                        ok
                    )
                })
                .collect();
            format!(
                "{{\"bits\":{},\"p\":{},\"q\":{},\"fb_size\":{},\"nrows\":{},\"harvest_trials\":{},\"sge_dim_compression\":{:.4},\"sge_mul_reduction\":{:.4},\"structure\":{},\"solvers\":[{}]}}",
                r.bits,
                r.p,
                r.q,
                r.fb_size,
                r.nrows,
                r.harvest_trials,
                r.sge_dim_compression,
                r.sge_mul_reduction,
                fmt_struct(&r.structure),
                sv.join(",")
            )
        })
        .collect();

    // ===================== PANEL 3: COLD 24-CURVE PRIME-FIELD E(F_p) AUDIT =====================
    let mut curve_rng = Rng64::new(cfg.p3_curve_seed);
    let mut target_rng = Rng64::new(cfg.p3_target_seed);

    let mut p3_records_json = Vec::new();
    let mut p3_rung_summaries_json = Vec::new();
    let mut p3_total_curves = 0usize;
    let mut p3_total_solves = 0usize;
    let mut p3_verified_solves = 0usize;
    let mut p3_max_rho_bytes = 0usize;
    let mut p3_m2_zero_la_loses_count = 0usize;
    let mut p3_m3_zero_la_loses_count = 0usize;
    let mut p3_m2_oracle_loses_count = 0usize;

    let mut xs_p = Vec::new();
    let mut ys_rho = Vec::new();
    let mut ys_rho_aa = Vec::new();
    let mut ys_m2_harvest = Vec::new();
    let mut ys_m2_oracle = Vec::new();
    let mut ys_m3_harvest = Vec::new();

    let mut ec_m2_cvs = Vec::new();
    let mut ec_m3_cvs = Vec::new();
    let mut ec_m2_top_cols = Vec::new();
    let mut ec_m3_top_cols = Vec::new();
    let mut ec_m2_sge_core_rows = Vec::new();
    let mut ec_m3_2core_fracs = Vec::new();
    let mut ec_m2_2core_fracs = Vec::new();
    let mut ec_m2_la_speedups_18b = Vec::new();
    let mut ec_m3_la_speedups_18b = Vec::new();
    let mut rung_18b_m2_zero_la_vs_rho = 0.0;
    let mut rung_18b_m3_zero_la_vs_rho = 0.0;
    let mut rung_18b_m2_oracle_vs_rho = 0.0;

    for (r_idx, &bits) in cfg.p3_rungs_bits.iter().enumerate() {
        let curves = generate_prime_order_curves(bits, cfg.p3_curves_per_rung, &mut curve_rng);
        let mut r_rho_ops = Vec::new();
        let mut r_rho_aa_ops = Vec::new();
        let mut r_m2_h = Vec::new();
        let mut r_m2_oracle = Vec::new();
        let mut r_m2_dense = Vec::new();
        let mut r_m2_sge = Vec::new();
        let mut r_m2_lanc = Vec::new();
        let mut r_m3_h = Vec::new();
        let mut r_m3_dense = Vec::new();
        let mut r_m3_sge = Vec::new();
        let mut r_m3_lanc = Vec::new();

        for (c_idx, curve) in curves.iter().enumerate() {
            p3_total_curves += 1;
            let k_true = 2 + target_rng.gen_range(curve.order - 3);
            let q_pt = curve.mul(k_true, curve.gen);
            let tag = ((r_idx as u64) << 12) ^ (c_idx as u64) ^ curve.p;

            let rho = pollard_rho_w16(curve, q_pt, cfg.p3_rho_primary_seed ^ tag);
            let rho_aa = pollard_rho_w16(curve, q_pt, cfg.p3_rho_aa_seed ^ tag);
            p3_max_rho_bytes = p3_max_rho_bytes.max(rho.peak_bytes).max(rho_aa.peak_bytes);

            let m2 = run_ec_ic_m2(
                curve,
                q_pt,
                cfg.p3_ic_m2_seed ^ tag,
                cfg.p3_solver_seed ^ tag ^ 2,
            );
            let m3 = run_ec_ic_m3(
                curve,
                q_pt,
                cfg.p3_ic_m3_seed ^ tag,
                cfg.p3_solver_seed ^ tag ^ 3,
            );

            // Tally verification across all 12 solves per curve (2 rho + 5 m2 + 5 m3)
            p3_total_solves += 2;
            if rho.verified && rho.recovered_k == k_true {
                p3_verified_solves += 1;
            }
            if rho_aa.verified && rho_aa.recovered_k == k_true {
                p3_verified_solves += 1;
            }
            for (st, kr, ok) in &m2.solver_runs {
                p3_total_solves += 1;
                if st.verified && *ok && *kr == k_true {
                    p3_verified_solves += 1;
                }
            }
            for (st, kr, ok) in &m3.solver_runs {
                p3_total_solves += 1;
                if st.verified && *ok && *kr == k_true {
                    p3_verified_solves += 1;
                }
            }

            if m2.harvest_ops > rho.ec_ops {
                p3_m2_zero_la_loses_count += 1;
            }
            if m3.harvest_ops > rho.ec_ops {
                p3_m3_zero_la_loses_count += 1;
            }
            if m2.oracle_harvest_floor_ops > rho.ec_ops {
                p3_m2_oracle_loses_count += 1;
            }

            xs_p.push((curve.p as f64).log2());
            ys_rho.push((rho.ec_ops.max(1) as f64).log2());
            ys_rho_aa.push((rho_aa.ec_ops.max(1) as f64).log2());
            ys_m2_harvest.push((m2.harvest_ops.max(1) as f64).log2());
            ys_m2_oracle.push((m2.oracle_harvest_floor_ops.max(1) as f64).log2());
            ys_m3_harvest.push((m3.harvest_ops.max(1) as f64).log2());

            ec_m2_cvs.push(m2.structure.col_deg_cv);
            ec_m3_cvs.push(m3.structure.col_deg_cv);
            ec_m2_top_cols.push(m2.structure.top_col_frac);
            ec_m3_top_cols.push(m3.structure.top_col_frac);
            ec_m2_sge_core_rows.push(m2.solver_runs[1].0.sge_core_rows as f64);
            ec_m2_2core_fracs.push(m2.structure.two_core_frac);
            ec_m3_2core_fracs.push(m3.structure.two_core_frac);

            let m2_dense_m = m2.solver_runs[0].0.mul_mod_n;
            let m2_sge_m = m2.solver_runs[1].0.mul_mod_n;
            let m2_lanc_m = m2.solver_runs[4].0.mul_mod_n;
            let m3_dense_m = m3.solver_runs[0].0.mul_mod_n;
            let m3_sge_m = m3.solver_runs[1].0.mul_mod_n;
            let m3_lanc_m = m3.solver_runs[4].0.mul_mod_n;

            if bits == 18 {
                ec_m2_la_speedups_18b.push((m2_dense_m as f64) / (m2_sge_m.max(1) as f64));
                ec_m3_la_speedups_18b.push((m3_dense_m as f64) / (m3_sge_m.max(1) as f64));
            }

            r_rho_ops.push(rho.ec_ops as f64);
            r_rho_aa_ops.push(rho_aa.ec_ops as f64);
            r_m2_h.push(m2.harvest_ops as f64);
            r_m2_oracle.push(m2.oracle_harvest_floor_ops as f64);
            r_m2_dense.push(m2_dense_m as f64);
            r_m2_sge.push(m2_sge_m as f64);
            r_m2_lanc.push(m2_lanc_m as f64);
            r_m3_h.push(m3.harvest_ops as f64);
            r_m3_dense.push(m3_dense_m as f64);
            r_m3_sge.push(m3_sge_m as f64);
            r_m3_lanc.push(m3_lanc_m as f64);

            let m2_sv: Vec<String> = m2
                .solver_runs
                .iter()
                .map(|(st, kr, ok)| {
                    format!(
                        "{{\"stats\":{},\"k_rec\":{},\"dlp_verified\":{}}}",
                        fmt_solve(st),
                        kr,
                        ok
                    )
                })
                .collect();
            let m3_sv: Vec<String> = m3
                .solver_runs
                .iter()
                .map(|(st, kr, ok)| {
                    format!(
                        "{{\"stats\":{},\"k_rec\":{},\"dlp_verified\":{}}}",
                        fmt_solve(st),
                        kr,
                        ok
                    )
                })
                .collect();
            let amgm_floor = 2.0 * (2.0 * (curve.p as f64)).sqrt();
            p3_records_json.push(format!(
                "{{\"bits\":{},\"curve_idx\":{},\"p\":{},\"order\":{},\"k_true\":{},\"amgm_2sqrt2p\":{:.2},\"rho\":{{\"verified\":{},\"ec_ops\":{},\"wall_us\":{},\"peak_bytes\":{},\"restarts\":{}}},\"rho_aa\":{{\"verified\":{},\"ec_ops\":{},\"wall_us\":{},\"restarts\":{}}},\"m2\":{{\"arity\":{},\"fb_size\":{},\"nrows\":{},\"harvest_trials\":{},\"harvest_ops\":{},\"oracle_harvest_floor_ops\":{},\"harvest_wall_us\":{},\"structure\":{},\"solvers\":[{}]}},\"m3\":{{\"arity\":{},\"fb_size\":{},\"nrows\":{},\"harvest_trials\":{},\"harvest_ops\":{},\"oracle_harvest_floor_ops\":{},\"harvest_wall_us\":{},\"structure\":{},\"solvers\":[{}]}}}}",
                bits,
                c_idx,
                curve.p,
                curve.order,
                k_true,
                amgm_floor,
                rho.verified,
                rho.ec_ops,
                rho.wall_us,
                rho.peak_bytes,
                rho.restarts,
                rho_aa.verified,
                rho_aa.ec_ops,
                rho_aa.wall_us,
                rho_aa.restarts,
                m2.arity,
                m2.fb_size,
                m2.nrows,
                m2.harvest_trials,
                m2.harvest_ops,
                m2.oracle_harvest_floor_ops,
                m2.harvest_wall_us,
                fmt_struct(&m2.structure),
                m2_sv.join(","),
                m3.arity,
                m3.fb_size,
                m3.nrows,
                m3.harvest_trials,
                m3.harvest_ops,
                m3.oracle_harvest_floor_ops,
                m3.harvest_wall_us,
                fmt_struct(&m3.structure),
                m3_sv.join(",")
            ));
        }

        let med_rho = median_f64(&r_rho_ops);
        let med_rho_aa = median_f64(&r_rho_aa_ops);
        let med_m2_h = median_f64(&r_m2_h);
        let med_m2_oracle = median_f64(&r_m2_oracle);
        let med_m3_h = median_f64(&r_m3_h);
        if bits == 18 {
            rung_18b_m2_zero_la_vs_rho = med_m2_h / med_rho;
            rung_18b_m3_zero_la_vs_rho = med_m3_h / med_rho;
            rung_18b_m2_oracle_vs_rho = med_m2_oracle / med_rho;
        }
        p3_rung_summaries_json.push(format!(
            "{{\"bits\":{},\"median_rho_ops\":{:.2},\"median_rho_aa_ops\":{:.2},\"aa_ratio\":{:.4},\"median_m2_harvest_ops\":{:.2},\"median_m2_oracle_floor_ops\":{:.2},\"median_m2_dense_la_muls\":{:.2},\"median_m2_sge_la_muls\":{:.2},\"median_m2_lanczos_la_muls\":{:.2},\"median_m3_harvest_ops\":{:.2},\"median_m3_dense_la_muls\":{:.2},\"median_m3_sge_la_muls\":{:.2},\"median_m3_lanczos_la_muls\":{:.2},\"m2_zero_la_vs_rho\":{:.4},\"m2_oracle_vs_rho\":{:.4},\"m3_zero_la_vs_rho\":{:.4}}}",
            bits,
            med_rho,
            med_rho_aa,
            med_rho_aa / med_rho,
            med_m2_h,
            med_m2_oracle,
            median_f64(&r_m2_dense),
            median_f64(&r_m2_sge),
            median_f64(&r_m2_lanc),
            med_m3_h,
            median_f64(&r_m3_dense),
            median_f64(&r_m3_sge),
            median_f64(&r_m3_lanc),
            med_m2_h / med_rho,
            med_m2_oracle / med_rho,
            med_m3_h / med_rho
        ));
    }

    let p3_ols_rho = ols_log2(&xs_p, &ys_rho);
    let p3_ols_rho_aa = ols_log2(&xs_p, &ys_rho_aa);
    let p3_ols_m2_harvest = ols_log2(&xs_p, &ys_m2_harvest);
    let p3_ols_m2_oracle = ols_log2(&xs_p, &ys_m2_oracle);
    let p3_ols_m3_harvest = ols_log2(&xs_p, &ys_m3_harvest);

    let total_wall_ms = t_total.elapsed().as_millis() as u64;
    let ec_m2_mean_cv = mean_f64(&ec_m2_cvs);
    let ec_m3_mean_cv = mean_f64(&ec_m3_cvs);
    let ec_m2_mean_top_col = mean_f64(&ec_m2_top_cols);
    let ec_m3_mean_top_col = mean_f64(&ec_m3_top_cols);
    let ec_m2_max_sge_core_rows = ec_m2_sge_core_rows
        .iter()
        .copied()
        .fold(0.0_f64, f64::max) as usize;
    let ec_m2_mean_2core = mean_f64(&ec_m2_2core_fracs);
    let ec_m3_mean_2core = mean_f64(&ec_m3_2core_fracs);
    let ec_m2_18b_la_speedup = mean_f64(&ec_m2_la_speedups_18b);
    let ec_m3_18b_la_speedup = mean_f64(&ec_m3_la_speedups_18b);

    let falsifier_triggered = p1_verified_runs != p1_total_runs
        || p1_exact_parity_matrices != p1_total_matrices
        || d512_lanc_mul_speedup < 10.0
        || p2_verified_solves != p2_total_solves
        || fp_star_mean_sge_dim < 2.0
        || p3_verified_solves != p3_total_solves
        || p3_m2_zero_la_loses_count != p3_total_curves
        || p3_m3_zero_la_loses_count != p3_total_curves
        || rung_18b_m2_zero_la_vs_rho <= 1.0
        || rung_18b_m3_zero_la_vs_rho <= 1.0;

    let out_json = format!(
        "{{\n\
        \"study_id\":\"EXP-PSLA-001\",\n\
        \"total_wall_ms\":{},\n\
        \"falsifier_triggered\":{},\n\
        \"transfers_to_prime_field_fp\":false,\n\
        \"panel1_summary\":{{\n\
          \"total_matrices\":{},\n\
          \"exact_5way_parity_matrices\":{},\n\
          \"total_solver_runs\":{},\n\
          \"verified_solver_runs\":{},\n\
          \"d512_lanczos_vs_dense_mul_speedup\":{:.4},\n\
          \"d512_scalar_wiedemann_vs_dense_mul_speedup\":{:.4},\n\
          \"d512_block_wiedemann_vs_dense_mul_speedup\":{:.4},\n\
          \"d512_lanczos_vs_dense_wall_speedup\":{:.4},\n\
          \"d512_block_vs_scalar_krylov_depth_reduction\":{:.4},\n\
          \"d512_lanczos_vs_scalar_matvec_reduction\":{:.4},\n\
          \"d512_lanczos_max_peak_bytes\":{},\n\
          \"ols_mul_mod_n\":{{\n\
            \"dense_gauss\":{},\n\
            \"sge_peel\":{},\n\
            \"scalar_wiedemann\":{},\n\
            \"block_wiedemann_4\":{},\n\
            \"lanczos_mod_n\":{}\n\
          }}\n\
        }},\n\
        \"panel2_summary\":{{\n\
          \"fp_star_instances\":{},\n\
          \"fp_star_total_solves\":{},\n\
          \"fp_star_verified_solves\":{},\n\
          \"fp_star_mean_top_col_frac\":{:.6},\n\
          \"fp_star_mean_col_deg_cv\":{:.6},\n\
          \"fp_star_mean_sge_dim_compression\":{:.4},\n\
          \"fp_star_min_sge_dim_compression\":{:.4},\n\
          \"fp_star_mean_sge_mul_reduction\":{:.4},\n\
          \"fp_star_mean_two_core_frac\":{:.6},\n\
          \"ec_m2_mean_top_col_frac\":{:.6},\n\
          \"ec_m2_mean_col_deg_cv\":{:.6},\n\
          \"ec_m2_max_sge_core_rows\":{},\n\
          \"ec_m2_mean_two_core_frac\":{:.6},\n\
          \"ec_m3_mean_top_col_frac\":{:.6},\n\
          \"ec_m3_mean_col_deg_cv\":{:.6},\n\
          \"ec_m3_mean_two_core_frac\":{:.6}\n\
        }},\n\
        \"panel3_summary\":{{\n\
          \"total_curves\":{},\n\
          \"total_solves\":{},\n\
          \"verified_solves\":{},\n\
          \"max_rho_peak_bytes\":{},\n\
          \"m2_zero_la_loses_to_rho_curves\":{},\n\
          \"m3_zero_la_loses_to_rho_curves\":{},\n\
          \"m2_oracle_zero_la_loses_to_rho_curves\":{},\n\
          \"rung_18b_m2_zero_la_vs_rho\":{:.4},\n\
          \"rung_18b_m3_zero_la_vs_rho\":{:.4},\n\
          \"rung_18b_m2_oracle_vs_rho\":{:.4},\n\
          \"rung_18b_m2_sge_vs_dense_la_speedup\":{:.4},\n\
          \"rung_18b_m3_sge_vs_dense_la_speedup\":{:.4},\n\
          \"ols_ops\":{{\n\
            \"pollard_rho_w16\":{},\n\
            \"pollard_rho_w16_aa\":{},\n\
            \"ec_ic_m2_harvest_zero_la\":{},\n\
            \"ec_ic_m2_oracle_zero_la\":{},\n\
            \"ec_ic_m3_harvest_zero_la\":{}\n\
          }},\n\
          \"rungs\":[{}]\n\
        }},\n\
        \"panel1_records\":[{}],\n\
        \"panel2_records\":[{}],\n\
        \"panel3_records\":[{}]\n\
        }}\n",
        total_wall_ms,
        falsifier_triggered,
        p1_total_matrices,
        p1_exact_parity_matrices,
        p1_total_runs,
        p1_verified_runs,
        d512_lanc_mul_speedup,
        d512_swied_mul_speedup,
        d512_bwied_mul_speedup,
        d512_lanc_wall_speedup,
        d512_block_depth_reduction,
        d512_lanc_matvec_reduction,
        d512_lanc_max_bytes,
        fmt_ols(&p1_ols_dense),
        fmt_ols(&p1_ols_sge),
        fmt_ols(&p1_ols_swied),
        fmt_ols(&p1_ols_bwied),
        fmt_ols(&p1_ols_lanc),
        p2_runs.len(),
        p2_total_solves,
        p2_verified_solves,
        fp_star_mean_top_col,
        fp_star_mean_cv,
        fp_star_mean_sge_dim,
        fp_star_min_sge_dim,
        fp_star_mean_sge_mul,
        fp_star_mean_2core,
        ec_m2_mean_top_col,
        ec_m2_mean_cv,
        ec_m2_max_sge_core_rows,
        ec_m2_mean_2core,
        ec_m3_mean_top_col,
        ec_m3_mean_cv,
        ec_m3_mean_2core,
        p3_total_curves,
        p3_total_solves,
        p3_verified_solves,
        p3_max_rho_bytes,
        p3_m2_zero_la_loses_count,
        p3_m3_zero_la_loses_count,
        p3_m2_oracle_loses_count,
        rung_18b_m2_zero_la_vs_rho,
        rung_18b_m3_zero_la_vs_rho,
        rung_18b_m2_oracle_vs_rho,
        ec_m2_18b_la_speedup,
        ec_m3_18b_la_speedup,
        fmt_ols(&p3_ols_rho),
        fmt_ols(&p3_ols_rho_aa),
        fmt_ols(&p3_ols_m2_harvest),
        fmt_ols(&p3_ols_m2_oracle),
        fmt_ols(&p3_ols_m3_harvest),
        p3_rung_summaries_json.join(","),
        p1_records_json.join(","),
        p2_records_json.join(","),
        p3_records_json.join(",")
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, out_json).expect("write results.json");
    eprintln!(
        "Wave 80C complete in {} ms | P1 parity={}/{} d512_lanc={:.1}x depth={:.2}x | P2 Fp* SGE={:.2}x ({:.1}x ops) | P3 verified={}/{} m2_0LA_18b={:.1}x m3_0LA_18b={:.1}x oracle_18b={:.2}x | falsifier={}",
        total_wall_ms,
        p1_exact_parity_matrices,
        p1_total_matrices,
        d512_lanc_mul_speedup,
        d512_block_depth_reduction,
        fp_star_mean_sge_dim,
        fp_star_mean_sge_mul,
        p3_verified_solves,
        p3_total_solves,
        rung_18b_m2_zero_la_vs_rho,
        rung_18b_m3_zero_la_vs_rho,
        rung_18b_m2_oracle_vs_rho,
        falsifier_triggered
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_all_five_solvers_exact_parity_d64_d128() {
        let mut rng = Rng64::new(424242);
        let modulus = 2147483647u64;
        for d in [32usize, 64, 128] {
            let (mat, k_true) = generate_synthetic_corank1_matrix(d, 4, modulus, &mut rng);
            let k_norm = normalize_kernel(&k_true, modulus);
            let s1 = solve_dense_gauss(&mat);
            let s2 = solve_sge_peel(&mat, 1001);
            let s3 = solve_scalar_wiedemann(&mat, 1002);
            let s4 = solve_block_wiedemann_4(&mat, 1003);
            let s5 = solve_lanczos_mod_n(&mat, 1004);
            for st in [&s1, &s2, &s3, &s4, &s5] {
                assert!(st.verified, "solver {} failed verification at d={}", st.solver, d);
                assert_eq!(
                    normalize_kernel(&st.kernel, modulus),
                    k_norm,
                    "solver {} kernel mismatch at d={}",
                    st.solver,
                    d
                );
            }
            assert!(
                s4.seq_krylov_depth * 3 < s3.seq_krylov_depth * 2,
                "block wiedemann depth {} should be much smaller than scalar {}",
                s4.seq_krylov_depth,
                s3.seq_krylov_depth
            );
            assert!(
                s5.matvecs < s3.matvecs,
                "lanczos matvecs {} should beat scalar wiedemann {}",
                s5.matvecs,
                s3.matvecs
            );
        }
    }

    #[test]
    fn test_fp_star_smooth_dlp_all_five_solvers() {
        let mut rng = Rng64::new(90909);
        let mut used = Vec::new();
        let (p, q) = generate_safe_prime(20, &mut rng, &mut used);
        let run = run_fp_star_instance(20, p, q, 64, 14, 12345, 54321);
        assert!(run.structure.col_deg_cv > 1.0);
        assert!(run.sge_dim_compression >= 1.5);
        for (st, xr, ok) in &run.solvers {
            assert!(
                st.verified && *ok,
                "F_p^* solver {} failed: verified={}, dlp_ok={}, x_rec={}, sge_core=({},{}), w_nnz={}",
                st.solver,
                st.verified,
                ok,
                xr,
                st.sge_core_rows,
                st.sge_core_cols,
                st.kernel.iter().filter(|&&z| z != 0).count()
            );
        }
    }

    #[test]
    fn test_ec_rho_and_ic_m2_m3_all_five_solvers() {
        let mut rng = Rng64::new(77777);
        let curves = generate_prime_order_curves(12, 2, &mut rng);
        for (idx, c) in curves.iter().enumerate() {
            assert!(c.is_on_curve(c.gen));
            let k_true = 17 + (idx as u64) * 53;
            let q = c.mul(k_true, c.gen);
            let rho = pollard_rho_w16(c, q, 111 + idx as u64);
            assert!(rho.verified && rho.recovered_k == k_true);
            assert!(rho.peak_bytes < 2048);

            let m2 = run_ec_ic_m2(c, q, 222 + idx as u64, 333 + idx as u64);
            for (st, kr, ok) in &m2.solver_runs {
                assert!(
                    st.verified && *ok && *kr == k_true,
                    "m2 {} failed: verified={}, ok={}, k_rec={}, k_true={}, sge_core=({},{})",
                    st.solver,
                    st.verified,
                    ok,
                    kr,
                    k_true,
                    st.sge_core_rows,
                    st.sge_core_cols
                );
            }

            let m3 = run_ec_ic_m3(c, q, 444 + idx as u64, 555 + idx as u64);
            for (st, kr, ok) in &m3.solver_runs {
                assert!(st.verified && *ok && *kr == k_true, "m3 {} failed", st.solver);
            }
            assert!(m3.structure.two_core_frac > 0.45);
        }
    }
}
