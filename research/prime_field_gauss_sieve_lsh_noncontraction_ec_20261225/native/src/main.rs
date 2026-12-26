#![forbid(unsafe_code)]

mod curve;
mod lattice;
mod stats;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use crate::curve::{run_panel2, run_panels_3_and_4, Panel2Params, Panel34Params, Panel34Seeds};
use crate::lattice::{run_panel1, Panel1Params};
use crate::stats::{mean_std, ols_fit, welch_z};

struct SeedsConfig {
    seed_p1_lat: u64,
    seed_p1_klein: u64,
    seed_p1_lsh: u64,
    seed_p2_primes: u64,
    seed_p2_inst: u64,
    seed_p2_pool: u64,
    seed_p3_curves: u64,
    seed_p3_targets: u64,
    seed_p3_bucket: u64,
    seed_p3_random: u64,
    seed_p3_sieve: u64,
    seed_p4_rho_targets: u64,
    seed_p4_rho_walks: u64,
    p1_dims: Vec<usize>,
    p1_params: Panel1Params,
    p2_bits: Vec<u32>,
    p2_k: usize,
    p2_pool: usize,
    p2_slack: usize,
    p2_nc_div: u64,
    p2_nc_pairs: usize,
    p3_bits: Vec<u32>,
    p34_params: Panel34Params,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("colon after key");
    let tail = rest[colon + 1..].trim_start();
    let end = tail
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(tail.len());
    tail[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("failed to parse u64 for {key}: {e}"))
}

fn extract_f64(text: &str, key: &str) -> f64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("colon after key");
    let tail = rest[colon + 1..].trim_start();
    let end = tail
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(tail.len());
    tail[..end]
        .parse::<f64>()
        .unwrap_or_else(|e| panic!("failed to parse f64 for {key}: {e}"))
}

fn extract_u64_array(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("array [");
    let rb = rest[lb + 1..].find(']').expect("array ]");
    let inner = &rest[lb + 1..lb + 1 + rb];
    inner
        .split(',')
        .filter_map(|tok| {
            let s = tok.trim();
            if s.is_empty() {
                None
            } else {
                Some(s.parse::<u64>().expect("valid u64 element"))
            }
        })
        .collect()
}

fn parse_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    let p1_dims: Vec<usize> = extract_u64_array(&text, "panel1_lattice_dims")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let p2_bits: Vec<u32> = extract_u64_array(&text, "panel2_fp_add_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let p3_bits: Vec<u32> = extract_u64_array(&text, "panel3_ec_curve_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();

    SeedsConfig {
        seed_p1_lat: extract_u64(&text, "panel1_lattice_gen"),
        seed_p1_klein: extract_u64(&text, "panel1_klein_sample"),
        seed_p1_lsh: extract_u64(&text, "panel1_lsh_hyperplanes"),
        seed_p2_primes: extract_u64(&text, "panel2_fp_add_primes"),
        seed_p2_inst: extract_u64(&text, "panel2_fp_add_instances"),
        seed_p2_pool: extract_u64(&text, "panel2_fp_add_pool"),
        seed_p3_curves: extract_u64(&text, "panel3_ec_curve_gen"),
        seed_p3_targets: extract_u64(&text, "panel3_ec_targets"),
        seed_p3_bucket: extract_u64(&text, "panel3_ec_bucket_pairs"),
        seed_p3_random: extract_u64(&text, "panel3_ec_random_pairs"),
        seed_p3_sieve: extract_u64(&text, "panel3_ec_gauss_sieve"),
        seed_p4_rho_targets: extract_u64(&text, "panel4_rho_targets"),
        seed_p4_rho_walks: extract_u64(&text, "panel4_rho_walks"),
        p1_dims,
        p1_params: Panel1Params {
            det_bits_per_dim: extract_u64(&text, "det_bits_per_dim") as u32,
            mix_steps: extract_u64(&text, "unimodular_mix_steps") as usize,
            lsh_num_tables: extract_u64(&text, "lsh_num_tables") as usize,
            lsh_bits_per_table: extract_u64(&text, "lsh_bits_per_table") as usize,
            max_collisions: extract_u64(&text, "max_collisions") as usize,
            max_list_size: extract_u64(&text, "max_list_size") as usize,
            max_iters: extract_u64(&text, "max_iters"),
            gh_quality_threshold: extract_f64(&text, "gh_quality_threshold"),
        },
        p2_bits,
        p2_k: extract_u64(&text, "num_buckets_k") as usize,
        p2_pool: extract_u64(&text, "pool_size") as usize,
        p2_slack: extract_u64(&text, "max_rounds_slack") as usize,
        p2_nc_div: extract_u64(&text, "near_collision_bucket_div"),
        p2_nc_pairs: extract_u64(&text, "near_collision_pairs_per_prime") as usize,
        p3_bits,
        p34_params: Panel34Params {
            bucket_divisor: extract_u64(&text, "bucket_divisor"),
            pairs_per_curve: extract_u64(&text, "pairs_per_curve") as usize,
            ec_sieve_buckets_k: extract_u64(&text, "ec_sieve_buckets_k") as usize,
            ec_sieve_pool_size: extract_u64(&text, "ec_sieve_pool_size") as usize,
            ec_sieve_rounds_slack: extract_u64(&text, "ec_sieve_rounds_slack") as usize,
            mi_bins_x: extract_u64(&text, "mi_bins_x") as usize,
            mi_bins_y: extract_u64(&text, "mi_bins_y") as usize,
            rho_targets_per_curve: extract_u64(&text, "rho_targets_per_curve") as usize,
        },
    }
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.0".to_string()
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t_total = Instant::now();
    let cfg = parse_seeds(Path::new(&seeds_path));

    // Panel 1: Z^d GaussSieve + Angular LSH
    let t1 = Instant::now();
    let p1_rows = run_panel1(
        &cfg.p1_dims,
        &cfg.p1_params,
        cfg.seed_p1_lat,
        cfg.seed_p1_klein,
        cfg.seed_p1_lsh,
    );
    let p1_ms = t1.elapsed().as_secs_f64() * 1e3;

    // Panel 2: F_p^+ Interval-Bucket GaussSieve
    let t2 = Instant::now();
    let p2_params = Panel2Params {
        k_buckets: cfg.p2_k,
        pool_size: cfg.p2_pool,
        rounds_slack: cfg.p2_slack,
        nc_bucket_div: cfg.p2_nc_div,
        nc_pairs_per_prime: cfg.p2_nc_pairs,
        seed_primes: cfg.seed_p2_primes,
        seed_inst: cfg.seed_p2_inst,
        seed_pool: cfg.seed_p2_pool,
    };
    let p2_rows = run_panel2(&cfg.p2_bits, &p2_params);
    let p2_ms = t2.elapsed().as_secs_f64() * 1e3;

    // Panels 3A, 3B, 4: Cold Prime-Order E(F_p)
    let t34 = Instant::now();
    let p34_seeds = Panel34Seeds {
        curves: cfg.seed_p3_curves,
        targets: cfg.seed_p3_targets,
        bucket: cfg.seed_p3_bucket,
        random: cfg.seed_p3_random,
        sieve: cfg.seed_p3_sieve,
        rho_targets: cfg.seed_p4_rho_targets,
        rho_walks: cfg.seed_p4_rho_walks,
    };
    let p34 = run_panels_3_and_4(&cfg.p3_bits, &cfg.p34_params, &p34_seeds);
    let p34_ms = t34.elapsed().as_secs_f64() * 1e3;
    let total_ms = t_total.elapsed().as_secs_f64() * 1e3;

    // Panel 1 summaries
    let p1_total = p1_rows.len();
    let p1_exact_solved = p1_rows.iter().filter(|r| r.exact_svp_ok).count();
    let p1_lsh_solved = p1_rows.iter().filter(|r| r.lsh_svp_ok).count();
    let p1_exact_lambda1_solved = p1_rows.iter().filter(|r| r.exact_lambda1_ok).count();
    let p1_lsh_lambda1_solved = p1_rows.iter().filter(|r| r.lsh_lambda1_ok).count();
    let p1_exact_reduced = p1_rows.iter().filter(|r| r.exact.pairwise_reduced_ok).count();
    let p1_total_pairs_checked: u64 = p1_rows.iter().map(|r| r.exact.pairwise_pairs_checked).sum();
    let p1_total_contractions: u64 = p1_rows.iter().map(|r| r.exact.contractions).sum();
    let p1_exact_gh_ratios: Vec<f64> = p1_rows.iter().map(|r| r.exact.gh_ratio).collect();
    let p1_lsh_gh_ratios: Vec<f64> = p1_rows.iter().map(|r| r.lsh.gh_ratio).collect();
    let p1_init_gh_ratios: Vec<f64> = p1_rows.iter().map(|r| r.exact.init_gh_ratio).collect();
    let p1_speedups: Vec<f64> = p1_rows.iter().map(|r| r.comparison_speedup).collect();
    let (p1_mean_exact_gh, _) = mean_std(&p1_exact_gh_ratios);
    let (p1_mean_lsh_gh, _) = mean_std(&p1_lsh_gh_ratios);
    let (p1_mean_init_gh, _) = mean_std(&p1_init_gh_ratios);
    let (p1_mean_speedup, _) = mean_std(&p1_speedups);
    let p1_max_exact_gh = p1_exact_gh_ratios.iter().copied().fold(0.0f64, f64::max);
    let p1_max_lsh_gh = p1_lsh_gh_ratios.iter().copied().fold(0.0f64, f64::max);
    let p1_d14_speedups: Vec<f64> = p1_rows
        .iter()
        .filter(|r| r.dim == 14)
        .map(|r| r.comparison_speedup)
        .collect();
    let (p1_d14_mean_speedup, _) = mean_std(&p1_d14_speedups);

    // Panel 2 summaries
    let p2_total = p2_rows.len();
    let p2_solved = p2_rows.iter().filter(|r| r.solved).count();
    let p2_within_bound = p2_rows
        .iter()
        .filter(|r| r.solved && r.rounds_used <= r.rounds_bound)
        .count();
    let p2_pairs_tested: u64 = p2_rows.iter().map(|r| r.bucket_pairs_tested).sum();
    let p2_pairs_contracted: u64 = p2_rows.iter().map(|r| r.bucket_pairs_contracted).sum();
    let p2_contraction_rate = (p2_pairs_contracted as f64) / (p2_pairs_tested.max(1) as f64);
    let p2_xs: Vec<f64> = p2_rows.iter().map(|r| (r.p as f64).log2()).collect();
    let p2_ys: Vec<f64> = p2_rows.iter().map(|r| (r.total_ops as f64).log2()).collect();
    let p2_ols = ols_fit(&p2_xs, &p2_ys);
    let p2_nc_z_vals: Vec<f64> = p2_rows.iter().map(|r| r.nc_z_prox.abs()).collect();
    let p2_nc_mi_vals: Vec<f64> = p2_rows.iter().map(|r| r.nc_mi_bc).collect();
    let (p2_nc_mean_abs_z, _) = mean_std(&p2_nc_z_vals);
    let (p2_nc_mean_mi_bc, _) = mean_std(&p2_nc_mi_vals);
    let p2_nc_min_abs_z = p2_nc_z_vals.iter().copied().fold(f64::INFINITY, f64::min);

    // Panel 3A summaries
    let p3_total = p34.rows.len();
    let p3_total_pairs: usize = p34.rows.iter().map(|r| r.pairs_tested).sum();
    let p3_total_pole_ok: usize = p34.rows.iter().map(|r| r.pole_identities_verified).sum();
    let (p3_pooled_mean_u, p3_pooled_std_u) = mean_std(&p34.pooled_tight_u);
    let (p3_pooled_rand_u, _) = mean_std(&p34.pooled_rand_u);
    let p3_pooled_welch_z = welch_z(&p34.pooled_tight_u, &p34.pooled_rand_u);
    let p3_sym_means: Vec<f64> = p34.rows.iter().map(|r| r.tight_sym_norm_mean).collect();
    let (p3_mean_sym_norm, _) = mean_std(&p3_sym_means);
    let p3_frac64_vals: Vec<f64> = p34.rows.iter().map(|r| r.tight_frac_in_64).collect();
    let (p3_mean_frac64, _) = mean_std(&p3_frac64_vals);
    let p3_obs_exp_vals: Vec<f64> = p34.rows.iter().map(|r| r.tight_obs_exp_64).collect();
    let (p3_mean_obs_exp_64, _) = mean_std(&p3_obs_exp_vals);
    let p3_inv_dx_vals: Vec<f64> = p34.rows.iter().map(|r| r.tight_inv_dx_norm_mean).collect();
    let (p3_mean_inv_dx_norm, _) = mean_std(&p3_inv_dx_vals);
    let p3_contracting_curves = p34.rows.iter().filter(|r| r.contracts_flag).count();
    let p3_ec_sieve_solved = p34.rows.iter().filter(|r| r.ec_sieve_solved).count();

    // Panel 3B summaries
    let p3b_aucs: Vec<f64> = p34.rows.iter().map(|r| r.nc_auc_lsb).collect();
    let p3b_mi_bcs: Vec<f64> = p34.rows.iter().map(|r| r.nc_mi_bc).collect();
    let p3b_proxs: Vec<f64> = p34.rows.iter().map(|r| r.nc_prox_mean).collect();
    let (p3b_mean_auc, p3b_std_auc) = mean_std(&p3b_aucs);
    let (p3b_mean_mi_bc, _) = mean_std(&p3b_mi_bcs);
    let (p3b_mean_prox, _) = mean_std(&p3b_proxs);
    let p3b_max_abs_z = p34
        .rows
        .iter()
        .map(|r| r.nc_max_abs_z)
        .fold(0.0f64, f64::max);
    let p3b_leaking_curves = p34.rows.iter().filter(|r| r.nc_leaks_flag).count();

    // Panel 4 summaries
    let p4_total_targets: usize = p34.rows.iter().map(|r| r.rho_targets).sum();
    let p4_total_solved: usize = p34.rows.iter().map(|r| r.rho_solved).sum();
    let p4_total_restarts: u64 = p34.rows.iter().map(|r| r.rho_restarts).sum();
    let p4_max_ram_bytes: usize = p34.rows.iter().map(|r| r.rho_ram_bytes).max().unwrap_or(0);
    let p4_xs: Vec<f64> = p34.rows.iter().map(|r| (r.order as f64).log2()).collect();
    let p4_ys: Vec<f64> = p34.rows.iter().map(|r| r.rho_mean_ops.log2()).collect();
    let p4_rho_ols = ols_fit(&p4_xs, &p4_ys);

    // Serialize JSON manually (zero dependencies)
    let mut js = String::with_capacity(65536);
    js.push_str("{\n");
    js.push_str("  \"study_id\": \"PRIME-GAUSS-SIEVE-LSH-TRIANGLE-NONCONTRACTION-EC-WALL-20261225\",\n");
    js.push_str("  \"experiment_id\": \"EXP-PGSN-001\",\n");
    js.push_str(&format!("  \"wall_ms\": {{\"panel1\": {}, \"panel2\": {}, \"panels34\": {}, \"total\": {}}},\n",
        fmt_f64(p1_ms), fmt_f64(p2_ms), fmt_f64(p34_ms), fmt_f64(total_ms)));

    // panel1_summary
    js.push_str("  \"panel1_summary\": {\n");
    js.push_str(&format!("    \"total_lattices\": {p1_total},\n"));
    js.push_str(&format!("    \"exact_svp_solved\": {p1_exact_solved},\n"));
    js.push_str(&format!("    \"lsh_svp_solved\": {p1_lsh_solved},\n"));
    js.push_str(&format!("    \"exact_lambda1_solved\": {p1_exact_lambda1_solved},\n"));
    js.push_str(&format!("    \"lsh_lambda1_solved\": {p1_lsh_lambda1_solved},\n"));
    js.push_str(&format!("    \"exact_pairwise_reduced_certified\": {p1_exact_reduced},\n"));
    js.push_str(&format!("    \"total_pairwise_pairs_checked\": {p1_total_pairs_checked},\n"));
    js.push_str(&format!("    \"total_strict_contractions\": {p1_total_contractions},\n"));
    js.push_str(&format!("    \"mean_init_gh_ratio\": {},\n", fmt_f64(p1_mean_init_gh)));
    js.push_str(&format!("    \"mean_exact_gh_ratio\": {},\n", fmt_f64(p1_mean_exact_gh)));
    js.push_str(&format!("    \"max_exact_gh_ratio\": {},\n", fmt_f64(p1_max_exact_gh)));
    js.push_str(&format!("    \"mean_lsh_gh_ratio\": {},\n", fmt_f64(p1_mean_lsh_gh)));
    js.push_str(&format!("    \"max_lsh_gh_ratio\": {},\n", fmt_f64(p1_max_lsh_gh)));
    js.push_str(&format!("    \"mean_lsh_comparison_speedup\": {},\n", fmt_f64(p1_mean_speedup)));
    js.push_str(&format!("    \"d14_mean_lsh_comparison_speedup\": {}\n", fmt_f64(p1_d14_mean_speedup)));
    js.push_str("  },\n");

    // panel2_summary
    js.push_str("  \"panel2_summary\": {\n");
    js.push_str(&format!("    \"total_primes\": {p2_total},\n"));
    js.push_str(&format!("    \"exact_solves\": {p2_solved},\n"));
    js.push_str(&format!("    \"within_log_k_bound\": {p2_within_bound},\n"));
    js.push_str(&format!("    \"bucket_pairs_tested\": {p2_pairs_tested},\n"));
    js.push_str(&format!("    \"bucket_pairs_contracted\": {p2_pairs_contracted},\n"));
    js.push_str(&format!("    \"contraction_rate\": {},\n", fmt_f64(p2_contraction_rate)));
    js.push_str(&format!(
        "    \"ops_ols\": {{\"slope\": {}, \"intercept\": {}, \"r2\": {}, \"ci_lo\": {}, \"ci_hi\": {}}},\n",
        fmt_f64(p2_ols.slope), fmt_f64(p2_ols.intercept), fmt_f64(p2_ols.r2), fmt_f64(p2_ols.slope_ci_lo), fmt_f64(p2_ols.slope_ci_hi)
    ));
    js.push_str(&format!("    \"nc_pos_ctrl_mean_abs_z\": {},\n", fmt_f64(p2_nc_mean_abs_z)));
    js.push_str(&format!("    \"nc_pos_ctrl_min_abs_z\": {},\n", fmt_f64(p2_nc_min_abs_z)));
    js.push_str(&format!("    \"nc_pos_ctrl_mean_mi_bc\": {}\n", fmt_f64(p2_nc_mean_mi_bc)));
    js.push_str("  },\n");

    // panel3a_summary
    js.push_str("  \"panel3a_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {p3_total},\n"));
    js.push_str(&format!("    \"total_tight_pairs\": {p3_total_pairs},\n"));
    js.push_str(&format!("    \"pole_identities_verified\": {p3_total_pole_ok},\n"));
    js.push_str(&format!("    \"pooled_tight_x_norm_mean\": {},\n", fmt_f64(p3_pooled_mean_u)));
    js.push_str(&format!("    \"pooled_tight_x_norm_std\": {},\n", fmt_f64(p3_pooled_std_u)));
    js.push_str(&format!("    \"pooled_random_x_norm_mean\": {},\n", fmt_f64(p3_pooled_rand_u)));
    js.push_str(&format!("    \"pooled_welch_z\": {},\n", fmt_f64(p3_pooled_welch_z)));
    js.push_str(&format!("    \"mean_sym_norm\": {},\n", fmt_f64(p3_mean_sym_norm)));
    js.push_str(&format!("    \"mean_frac_in_64\": {},\n", fmt_f64(p3_mean_frac64)));
    js.push_str(&format!("    \"mean_obs_exp_64\": {},\n", fmt_f64(p3_mean_obs_exp_64)));
    js.push_str(&format!("    \"mean_inv_dx_norm\": {},\n", fmt_f64(p3_mean_inv_dx_norm)));
    js.push_str(&format!("    \"contracting_curves\": {p3_contracting_curves},\n"));
    js.push_str(&format!("    \"ec_lsh_gauss_sieve_solves\": {p3_ec_sieve_solved}\n"));
    js.push_str("  },\n");

    // panel3b_summary
    js.push_str("  \"panel3b_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {p3_total},\n"));
    js.push_str(&format!("    \"total_pairs\": {p3_total_pairs},\n"));
    js.push_str(&format!("    \"leaking_curves\": {p3b_leaking_curves},\n"));
    js.push_str(&format!("    \"mean_auc_lsb\": {},\n", fmt_f64(p3b_mean_auc)));
    js.push_str(&format!("    \"std_auc_lsb\": {},\n", fmt_f64(p3b_std_auc)));
    js.push_str(&format!("    \"mean_mi_bc_bits\": {},\n", fmt_f64(p3b_mean_mi_bc)));
    js.push_str(&format!("    \"mean_prox\": {},\n", fmt_f64(p3b_mean_prox)));
    js.push_str(&format!("    \"max_abs_z\": {}\n", fmt_f64(p3b_max_abs_z)));
    js.push_str("  },\n");

    // panel4_summary
    js.push_str("  \"panel4_summary\": {\n");
    js.push_str(&format!("    \"rho_total_targets\": {p4_total_targets},\n"));
    js.push_str(&format!("    \"rho_verified_solves\": {p4_total_solved},\n"));
    js.push_str(&format!("    \"rho_restarts\": {p4_total_restarts},\n"));
    js.push_str(&format!("    \"rho_ram_bytes\": {p4_max_ram_bytes},\n"));
    js.push_str(&format!(
        "    \"rho_ops_ols\": {{\"slope\": {}, \"intercept\": {}, \"r2\": {}, \"ci_lo\": {}, \"ci_hi\": {}}},\n",
        fmt_f64(p4_rho_ols.slope), fmt_f64(p4_rho_ols.intercept), fmt_f64(p4_rho_ols.r2), fmt_f64(p4_rho_ols.slope_ci_lo), fmt_f64(p4_rho_ols.slope_ci_hi)
    ));
    js.push_str(&format!("    \"fp_add_solves\": {p2_solved},\n"));
    js.push_str(&format!("    \"zd_svp_solves\": {p1_exact_lambda1_solved},\n"));
    js.push_str(&format!("    \"ec_lsh_sieve_solves\": {p3_ec_sieve_solved}\n"));
    js.push_str("  },\n");

    // panel1_rows
    js.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"id\": {}, \"dim\": {}, \"q\": {}, \"gh\": {}, \"true_lambda1\": {}, \"init_gh_ratio\": {}, \"exact_gh_ratio\": {}, \"lsh_gh_ratio\": {}, \"exact_list\": {}, \"lsh_list\": {}, \"exact_contractions\": {}, \"exact_comparisons\": {}, \"lsh_comparisons\": {}, \"comparison_speedup\": {}, \"pairwise_reduced_ok\": {}, \"exact_svp_ok\": {}, \"lsh_svp_ok\": {}, \"exact_lambda1_ok\": {}, \"lsh_lambda1_ok\": {}}}{comma}\n",
            r.id, r.dim, r.q, fmt_f64(r.gh), fmt_f64(r.true_lambda1), fmt_f64(r.exact.init_gh_ratio), fmt_f64(r.exact.gh_ratio), fmt_f64(r.lsh.gh_ratio),
            r.exact.list_size, r.lsh.list_size, r.exact.contractions, r.exact.comparisons, r.lsh.comparisons,
            fmt_f64(r.comparison_speedup), r.exact.pairwise_reduced_ok, r.exact_svp_ok, r.lsh_svp_ok, r.exact_lambda1_ok, r.lsh_lambda1_ok
        ));
    }
    js.push_str("  ],\n");

    // panel2_rows
    js.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"id\": {}, \"bits\": {}, \"p\": {}, \"solved\": {}, \"rounds_used\": {}, \"rounds_bound\": {}, \"bucket_pairs_tested\": {}, \"bucket_pairs_contracted\": {}, \"contraction_rate\": {}, \"total_ops\": {}, \"wall_us\": {}, \"nc_prox_mean\": {}, \"nc_z_prox\": {}, \"nc_mi_bc\": {}}}{comma}\n",
            r.id, r.bits, r.p, r.solved, r.rounds_used, r.rounds_bound, r.bucket_pairs_tested, r.bucket_pairs_contracted,
            fmt_f64(r.contraction_rate), r.total_ops, fmt_f64(r.wall_us), fmt_f64(r.nc_prox_mean), fmt_f64(r.nc_z_prox), fmt_f64(r.nc_mi_bc)
        ));
    }
    js.push_str("  ],\n");

    // panel34_rows
    js.push_str("  \"panel34_rows\": [\n");
    for (idx, r) in p34.rows.iter().enumerate() {
        let comma = if idx + 1 < p34.rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"id\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"pairs_tested\": {}, \"pole_identities_verified\": {}, \"tight_x_norm_mean\": {}, \"tight_x_norm_std\": {}, \"tight_sym_norm_mean\": {}, \"tight_frac_in_64\": {}, \"tight_obs_exp_64\": {}, \"tight_inv_dx_norm_mean\": {}, \"random_x_norm_mean\": {}, \"welch_z_vs_random\": {}, \"contracts_flag\": {}, \"ec_sieve_solved\": {}, \"ec_sieve_ops\": {}, \"ec_sieve_rounds\": {}, \"ec_sieve_init_min_norm\": {}, \"ec_sieve_final_min_norm\": {}, \"ec_sieve_contractions\": {}, \"nc_auc_lsb\": {}, \"nc_lsb_hit_rate\": {}, \"nc_z_lsb\": {}, \"nc_prox_mean\": {}, \"nc_z_prox\": {}, \"nc_mi_raw\": {}, \"nc_mi_bc\": {}, \"nc_max_abs_z\": {}, \"nc_leaks_flag\": {}, \"rho_targets\": {}, \"rho_solved\": {}, \"rho_mean_ops\": {}, \"rho_mean_wall_us\": {}, \"rho_ram_bytes\": {}, \"rho_restarts\": {}}}{comma}\n",
            r.id, r.bits, r.p, r.a, r.b, r.order, r.pairs_tested, r.pole_identities_verified,
            fmt_f64(r.tight_x_norm_mean), fmt_f64(r.tight_x_norm_std), fmt_f64(r.tight_sym_norm_mean),
            fmt_f64(r.tight_frac_in_64), fmt_f64(r.tight_obs_exp_64), fmt_f64(r.tight_inv_dx_norm_mean),
            fmt_f64(r.random_x_norm_mean), fmt_f64(r.welch_z_vs_random), r.contracts_flag,
            r.ec_sieve_solved, r.ec_sieve_ops, r.ec_sieve_rounds,
            fmt_f64(r.ec_sieve_init_min_norm), fmt_f64(r.ec_sieve_final_min_norm), r.ec_sieve_contractions,
            fmt_f64(r.nc_auc_lsb), fmt_f64(r.nc_lsb_hit_rate), fmt_f64(r.nc_z_lsb),
            fmt_f64(r.nc_prox_mean), fmt_f64(r.nc_z_prox), fmt_f64(r.nc_mi_raw), fmt_f64(r.nc_mi_bc),
            fmt_f64(r.nc_max_abs_z), r.nc_leaks_flag,
            r.rho_targets, r.rho_solved, fmt_f64(r.rho_mean_ops), fmt_f64(r.rho_mean_wall_us),
            r.rho_ram_bytes, r.rho_restarts
        ));
    }
    js.push_str("  ]\n");
    js.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    fs::write(&out_path, js).expect("write results.json");

    println!(
        "Wave 105B DONE in {:.1} ms | P1: {}/{} exact, {}/{} LSH ({:.2}x speedup) | P2: {}/{} ({:.2}% contract, slope {:.4}) | P3A: {}/{} poles, mean_u={:.4}, Z={:+.2}, {}/{} EC-sieve | P3B: {}/{} leak (AUC={:.4}, MI={:.5}, max|Z|={:.2}) | P4: {}/{} rho (slope {:.4}, {} B)",
        total_ms,
        p1_exact_solved, p1_total, p1_lsh_solved, p1_total, p1_mean_speedup,
        p2_solved, p2_total, p2_contraction_rate * 100.0, p2_ols.slope,
        p3_total_pole_ok, p3_total_pairs, p3_pooled_mean_u, p3_pooled_welch_z, p3_ec_sieve_solved, p3_total,
        p3b_leaking_curves, p3_total, p3b_mean_auc, p3b_mean_mi_bc, p3b_max_abs_z,
        p4_total_solved, p4_total_targets, p4_rho_ols.slope, p4_max_ram_bytes
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::{generate_cold_prime_order_curve, solve_pollard_rho_w16, EcPoint};
    use crate::stats::{mod_inv, mod_mul, SplitMix64};

    #[test]
    fn test_panel1_gauss_sieve_and_lsh_invariants() {
        let dims = [8, 10, 12];
        let params = Panel1Params {
            det_bits_per_dim: 3,
            mix_steps: 24,
            lsh_num_tables: 4,
            lsh_bits_per_table: 6,
            max_collisions: 80,
            max_list_size: 800,
            max_iters: 20_000,
            gh_quality_threshold: 1.15,
        };
        let rows = run_panel1(&dims, &params, 101, 202, 303);
        for r in &rows {
            assert!(r.exact.membership_ok);
            assert!(r.exact.pairwise_reduced_ok);
            assert!(r.exact.contractions > 0);
            assert!(r.exact_lambda1_ok, "exact SVP missed lambda_1 dim {}: gh={}", r.dim, r.exact.gh_ratio);
            assert!(r.lsh_lambda1_ok, "LSH SVP missed lambda_1 dim {}: gh={}", r.dim, r.lsh.gh_ratio);
        }
    }

    #[test]
    fn test_panel2_fp_add_contraction_and_solve() {
        let bits = [12, 15, 18];
        let params = Panel2Params {
            k_buckets: 16,
            pool_size: 48,
            rounds_slack: 2,
            nc_bucket_div: 64,
            nc_pairs_per_prime: 200,
            seed_primes: 404,
            seed_inst: 505,
            seed_pool: 606,
        };
        let rows = run_panel2(&bits, &params);
        for r in &rows {
            assert!(r.solved);
            assert_eq!(r.bucket_pairs_contracted, r.bucket_pairs_tested);
            assert!(r.rounds_used <= r.rounds_bound);
            assert!(r.nc_z_prox.abs() > 8.0);
        }
    }

    #[test]
    fn test_ec_chord_pole_identity_and_rho() {
        let mut rng = SplitMix64::new(7777);
        let curve = generate_cold_prime_order_curve(13, &mut rng);
        let p = curve.p;
        let k = 1 + rng.gen_range(curve.order - 1);
        let q = curve.mul(curve.gen, k);
        let p1 = curve.mul(curve.gen, 17);
        let p2 = curve.mul(curve.gen, 53);
        let diff = curve.sub(p1, p2);
        if let (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2), EcPoint::Aff(xr, _)) = (p1, p2, diff) {
            let dx = (x1 + p - x2) % p;
            let lhs = mod_mul(mod_mul(dx, dx, p), (xr + x1 + x2) % p, p);
            let sy = (y1 + y2) % p;
            let rhs = mod_mul(sy, sy, p);
            assert_eq!(lhs, rhs);
            let inv = mod_inv(dx, p).unwrap();
            assert_eq!(mod_mul(dx, inv, p), 1);
        } else {
            panic!("expected affine points");
        }
        let (rec, _, ram, _) = solve_pollard_rho_w16(&curve, q, 8888);
        assert_eq!(rec, Some(k));
        assert!(ram < 2048);
    }
}
