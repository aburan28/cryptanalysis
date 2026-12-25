#![forbid(unsafe_code)]

mod covers;
mod ec;
mod field;
mod fpm;
mod profiles;
mod rng;

use std::fs;
use std::path::PathBuf;

use ec::{enumerate_j0_twists, enumerate_j1728_twists, Curve};
use field::ExtField;
use rng::SplitMix64;

const SAMPLE_SEED: u64 = 2_317_583_987_465_193_541;
const SAMPLE_SIZE: usize = 512;
const EXACT_THRESHOLD: u64 = 2500;
const RHO_SEED: u64 = 1_442_695_040_888_963_407;

#[derive(Clone, Debug)]
struct CensusRow {
    d: u64,
    n: usize,
    q: u64,
    qn: u64,
    g_min: u64,
    e_ic: f64,
    rho_exp: f64,
    beats_rho_exp: bool,
    kummer_mu_d: bool,
    mode: &'static str,
    total_ordinary: usize,
    with_d_tors: usize,
    frac_d_tors: f64,
    frac_admissible: f64,
    frac_exponent_win: f64,
    j0_total: usize,
    j0_d_tors: usize,
    j1728_total: usize,
    j1728_d_tors: usize,
}

fn fmt_u64_vec(v: &[u64]) -> String {
    let parts: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", parts.join(", "))
}

fn fmt_i64_vec(v: &[i64]) -> String {
    let parts: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", parts.join(", "))
}

fn run_census(
    degrees: &[u64],
    ext_degrees: &[usize],
    base_primes: &[u64],
    min_genus_map: &[(u64, u64)],
) -> Vec<CensusRow> {
    let mut rows = Vec::new();
    for &n in ext_degrees {
        for &q in base_primes {
            let f = ExtField::new(q, n);
            let qn = f.order;
            let mut rng = SplitMix64::new(SAMPLE_SEED ^ (q << 16) ^ (n as u64));

            // Collect ordinary non-special curve orders ONCE per (q, n)
            let (mode, ord_orders): (&'static str, Vec<u64>) = if qn <= EXACT_THRESHOLD {
                // Exact enumeration over representative (a, b) with a != 0, b != 0, Delta != 0
                // Wait: for q^n <= 2500, iterate j not in {0, 1728} using standard curve
                // E_j: y^2 = x^3 + c*x - c (where c = 27*j / (4*(1728 - j))) and its quadratic twist.
                // This visits EVERY F_{q^n}-isomorphism class of ordinary non-special curves exactly once!
                let mut orders = Vec::new();
                let mut d_ns = f.embed_fp(1);
                for idx in 2..qn {
                    let cand = f.elem_from_index(idx);
                    if f.legendre(cand) == -1 {
                        d_ns = cand;
                        break;
                    }
                }
                let j1728 = f.embed_fp(1728 % q);
                for j_idx in 1..qn {
                    let j = f.elem_from_index(j_idx);
                    if j == j1728 {
                        continue;
                    }
                    let num = f.mul(f.embed_fp(27 % q), j);
                    let den = f.mul(f.embed_fp(4 % q), f.sub(j1728, j));
                    if den.is_zero() {
                        continue;
                    }
                    let c_val = f.mul(num, f.inv(den));
                    let e = Curve {
                        a: c_val,
                        b: f.neg(c_val),
                    };
                    if !e.is_nonsingular(&f) {
                        continue;
                    }
                    let n_e = e.count_points_exact(&f);
                    let trace = (qn as i64) + 1 - (n_e as i64);
                    if trace % (q as i64) == 0 {
                        continue; // skip supersingular
                    }
                    // Include curve and its quadratic twist (exact 2 twists per j not in {0, 1728})
                    orders.push(n_e);
                    let _ = d_ns;
                    orders.push(2 * (qn + 1) - n_e);
                }
                ("exact", orders)
            } else {
                let mut orders = Vec::with_capacity(SAMPLE_SIZE);
                while orders.len() < SAMPLE_SIZE {
                    let a = f.random_nonzero(&mut rng);
                    let b = f.random_nonzero(&mut rng);
                    let e = Curve { a, b };
                    if !e.is_nonsingular(&f) || e.is_j0() || e.is_j1728() {
                        continue;
                    }
                    let n_e = e.count_points(&f, &mut rng);
                    let trace = (qn as i64) + 1 - (n_e as i64);
                    if trace % (q as i64) == 0 {
                        continue;
                    }
                    orders.push(n_e);
                }
                ("sampled", orders)
            };

            // Special j = 0 and j = 1728 twist families (always exact)
            let j0_orders: Vec<u64> = enumerate_j0_twists(&f)
                .into_iter()
                .map(|c| c.count_points(&f, &mut rng))
                .collect();
            let j1728_orders: Vec<u64> = enumerate_j1728_twists(&f)
                .into_iter()
                .map(|c| c.count_points(&f, &mut rng))
                .collect();

            let rho_exp = (n as f64) / 2.0;
            for &d in degrees {
                let g_min = min_genus_map
                    .iter()
                    .find(|&&(deg, _)| deg == d)
                    .unwrap()
                    .1;
                let e_ic = 2.0 - 2.0 / (g_min as f64);
                let beats_rho_exp = e_ic < rho_exp;
                let kummer_mu_d = (qn - 1).is_multiple_of(d);
                let with_d_tors = ord_orders.iter().filter(|&&m| m % d == 0).count();
                let frac_d_tors = (with_d_tors as f64) / (ord_orders.len() as f64);
                let frac_admissible = if kummer_mu_d { frac_d_tors } else { 0.0 };
                let frac_exponent_win = if beats_rho_exp { frac_admissible } else { 0.0 };
                let j0_d_tors = j0_orders.iter().filter(|&&m| m % d == 0).count();
                let j1728_d_tors = j1728_orders.iter().filter(|&&m| m % d == 0).count();

                rows.push(CensusRow {
                    d,
                    n,
                    q,
                    qn,
                    g_min,
                    e_ic,
                    rho_exp,
                    beats_rho_exp,
                    kummer_mu_d,
                    mode,
                    total_ordinary: ord_orders.len(),
                    with_d_tors,
                    frac_d_tors,
                    frac_admissible,
                    frac_exponent_win,
                    j0_total: j0_orders.len(),
                    j0_d_tors,
                    j1728_total: j1728_orders.len(),
                    j1728_d_tors,
                });
            }
        }
    }
    rows
}

fn main() {
    let mut out_dir = PathBuf::from("data");
    let args: Vec<String> = std::env::args().collect();
    if let Some(pos) = args.iter().position(|s| s == "--out-dir") {
        if let Some(val) = args.get(pos + 1) {
            out_dir = PathBuf::from(val);
        }
    }
    fs::create_dir_all(&out_dir).expect("create out_dir");

    let degrees = [2u64, 3, 4, 5];
    let ext_degrees = [2usize, 3, 4, 5];
    let base_primes = [7u64, 11, 13, 17, 19];
    let fpm_primes = [7u64, 11, 13, 17, 19, 31, 61, 103];

    // Part (a): exact tame ramification profiles
    let mut all_profiles = Vec::new();
    let mut min_genus_map = Vec::new();
    for &d in &degrees {
        let profs = profiles::enumerate_cyclic_profiles(d, 8);
        let g_min = profs.iter().map(|p| p.genus).min().unwrap();
        min_genus_map.push((d, g_min));
        all_profiles.extend(profs);
    }
    let biq_profiles = profiles::enumerate_biquadratic_profiles(8);
    all_profiles.extend(biq_profiles);

    let mut prof_json = String::from("[\n");
    for (i, p) in all_profiles.iter().enumerate() {
        let comma = if i + 1 == all_profiles.len() { "" } else { "," };
        prof_json.push_str(&format!(
            "  {{\"degree\": {}, \"group\": \"{}\", \"mults\": {}, \"ram_indices\": {}, \"num_branch\": {}, \"two_g_minus_2\": {}, \"genus\": {}, \"e_ic\": {:.6}}}{comma}\n",
            p.degree,
            p.group,
            fmt_u64_vec(&p.mults),
            fmt_u64_vec(&p.ram_indices),
            p.num_branch,
            p.two_g_minus_2,
            p.genus,
            p.e_ic
        ));
    }
    prof_json.push_str("]\n");
    fs::write(out_dir.join("profiles.json"), prof_json).expect("write profiles.json");

    // Part (b): exact/sampled F_{q^n} census
    let census = run_census(&degrees, &ext_degrees, &base_primes, &min_genus_map);
    let mut census_json = String::from("[\n");
    for (i, r) in census.iter().enumerate() {
        let comma = if i + 1 == census.len() { "" } else { "," };
        census_json.push_str(&format!(
            "  {{\"d\": {}, \"n\": {}, \"q\": {}, \"qn\": {}, \"g_min\": {}, \"e_ic\": {:.6}, \"rho_exp\": {:.2}, \"beats_rho_exp\": {}, \"kummer_mu_d\": {}, \"mode\": \"{}\", \"total_ordinary\": {}, \"with_d_tors\": {}, \"frac_d_tors\": {:.6}, \"frac_admissible\": {:.6}, \"frac_exponent_win\": {:.6}, \"j0_total\": {}, \"j0_d_tors\": {}, \"j1728_total\": {}, \"j1728_d_tors\": {}}}{comma}\n",
            r.d,
            r.n,
            r.q,
            r.qn,
            r.g_min,
            r.e_ic,
            r.rho_exp,
            r.beats_rho_exp,
            r.kummer_mu_d,
            r.mode,
            r.total_ordinary,
            r.with_d_tors,
            r.frac_d_tors,
            r.frac_admissible,
            r.frac_exponent_win,
            r.j0_total,
            r.j0_d_tors,
            r.j1728_total,
            r.j1728_d_tors
        ));
    }
    census_json.push_str("]\n");
    fs::write(out_dir.join("census.json"), census_json).expect("write census.json");

    // Part (c1): explicit d = 3 cyclic covers and L-polynomial factorization
    let mut cover_results = Vec::new();
    for &q in &[7u64, 13, 19] {
        cover_results.extend(covers::run_d3_cover_family(q));
    }
    let mut cov_json = String::from("[\n");
    for (i, c) in cover_results.iter().enumerate() {
        let comma = if i + 1 == cover_results.len() { "" } else { "," };
        cov_json.push_str(&format!(
            "  {{\"label\": \"{}\", \"q\": {}, \"genus\": {}, \"ram_count\": {}, \"curve_a\": {}, \"curve_b\": {}, \"line_lam\": {}, \"line_c0\": {}, \"p_e\": {}, \"point_counts\": {}, \"l_poly\": {}, \"pe_divides_pc\": {}, \"quotient\": {}, \"max_root_err\": {:.3e}, \"weil_ok\": {}}}{comma}\n",
            c.label,
            c.q,
            c.genus,
            c.ram_count,
            c.curve_a,
            c.curve_b,
            c.line_lam,
            c.line_c0,
            fmt_i64_vec(&c.p_e),
            fmt_u64_vec(&c.point_counts),
            fmt_i64_vec(&c.l_poly),
            c.pe_divides_pc,
            fmt_i64_vec(&c.quotient),
            c.max_root_err,
            c.weil_ok
        ));
    }
    cov_json.push_str("]\n");
    fs::write(out_dir.join("covers.json"), cov_json).expect("write covers.json");

    // Part (c2): cold F_q FPM vs cyclefree_pollard_rho
    let fpm_results = fpm::run_fpm_benchmark(&fpm_primes, RHO_SEED);
    let mut fpm_json = String::from("[\n");
    for (i, r) in fpm_results.iter().enumerate() {
        let comma = if i + 1 == fpm_results.len() { "" } else { "," };
        fpm_json.push_str(&format!(
            "  {{\"q\": {}, \"kummer_mu3\": {}, \"curve_a\": {}, \"curve_b\": {}, \"group_order\": {}, \"rho_fpm\": {}, \"rho_steps\": {}, \"rho_solved\": {}, \"cover_fpm\": {}, \"cover_evals\": {}, \"cover_relations\": {}, \"cover_factor_base\": {}, \"cover_beats_rho\": {}}}{comma}\n",
            r.q,
            r.kummer_mu3,
            r.curve_a,
            r.curve_b,
            r.group_order,
            r.rho_fpm,
            r.rho_steps,
            r.rho_solved,
            r.cover_fpm,
            r.cover_evals,
            r.cover_relations,
            r.cover_factor_base,
            r.cover_beats_rho
        ));
    }
    fpm_json.push_str("]\n");
    fs::write(out_dir.join("fpm.json"), fpm_json).expect("write fpm.json");

    // Evaluate pre-registered falsifier verbatim
    let branch1_cells: Vec<&CensusRow> = census
        .iter()
        .filter(|r| r.d >= 3 && r.n >= 3 && r.frac_exponent_win >= 0.10)
        .collect();
    let branch1_n3_cells: Vec<&CensusRow> = census
        .iter()
        .filter(|r| r.d >= 3 && r.n == 3 && r.frac_exponent_win >= 0.10)
        .collect();
    let branch2_cells: Vec<&fpm::FpmBenchmark> = fpm_results
        .iter()
        .filter(|r| r.q >= 13 && r.cover_beats_rho)
        .collect();

    let all_covers_div_ok = cover_results.iter().all(|c| c.pe_divides_pc && c.weil_ok);
    let max_d3_n3_frac = census
        .iter()
        .filter(|r| r.d == 3 && r.n == 3)
        .map(|r| r.frac_exponent_win)
        .fold(0.0f64, f64::max);
    let max_d4_n3_frac = census
        .iter()
        .filter(|r| r.d == 4 && r.n == 3)
        .map(|r| r.frac_exponent_win)
        .fold(0.0f64, f64::max);
    let max_d5_n3_frac = census
        .iter()
        .filter(|r| r.d == 5 && r.n == 3)
        .map(|r| r.frac_exponent_win)
        .fold(0.0f64, f64::max);

    let summary_json = format!(
        "{{\n\
  \"experiment\": \"CYCLIC-COVER-GENUS-SWEEP-20261222\",\n\
  \"profile_count_g_le_8\": {},\n\
  \"census_cells\": {},\n\
  \"cover_constructions\": {},\n\
  \"all_covers_pe_div_pc_and_weil_ok\": {},\n\
  \"fpm_primes_tested\": {},\n\
  \"min_genus_d2\": {},\n\
  \"min_genus_d3\": {},\n\
  \"min_genus_d4_cyclic\": {},\n\
  \"min_genus_d5\": {},\n\
  \"max_d3_n3_exponent_win_frac\": {:.6},\n\
  \"max_d4_n3_exponent_win_frac\": {:.6},\n\
  \"max_d5_n3_exponent_win_frac\": {:.6},\n\
  \"falsifier_branch1_triggered\": {},\n\
  \"falsifier_branch1_cell_count\": {},\n\
  \"falsifier_branch1_n3_cell_count\": {},\n\
  \"falsifier_branch2_triggered\": {},\n\
  \"falsifier_branch2_cell_count\": {},\n\
  \"falsifier_overall_triggered\": {}\n\
}}\n",
        all_profiles.len(),
        census.len(),
        cover_results.len(),
        all_covers_div_ok,
        fpm_results.len(),
        min_genus_map[0].1,
        min_genus_map[1].1,
        min_genus_map[2].1,
        min_genus_map[3].1,
        max_d3_n3_frac,
        max_d4_n3_frac,
        max_d5_n3_frac,
        !branch1_cells.is_empty(),
        branch1_cells.len(),
        branch1_n3_cells.len(),
        !branch2_cells.is_empty(),
        branch2_cells.len(),
        !branch1_cells.is_empty() || !branch2_cells.is_empty()
    );
    fs::write(out_dir.join("summary.json"), summary_json).expect("write summary.json");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_minimal_genera() {
        let g2 = profiles::enumerate_cyclic_profiles(2, 6)
            .iter()
            .map(|p| p.genus)
            .min()
            .unwrap();
        let g3 = profiles::enumerate_cyclic_profiles(3, 6)
            .iter()
            .map(|p| p.genus)
            .min()
            .unwrap();
        let g4 = profiles::enumerate_cyclic_profiles(4, 6)
            .iter()
            .map(|p| p.genus)
            .min()
            .unwrap();
        let g5 = profiles::enumerate_cyclic_profiles(5, 6)
            .iter()
            .map(|p| p.genus)
            .min()
            .unwrap();
        assert_eq!((g2, g3, g4, g5), (2, 3, 4, 5));
    }

    #[test]
    fn test_biquadratic_minimal_genus() {
        let biq = profiles::enumerate_biquadratic_profiles(6);
        let g_min = biq.iter().map(|p| p.genus).min().unwrap();
        assert_eq!(g_min, 4);
    }

    #[test]
    fn test_extfield_mul_inv() {
        for &p in &[7u64, 11, 13] {
            for n in 1..=4 {
                let f = ExtField::new(p, n);
                let mut rng = SplitMix64::new(42 ^ p ^ (n as u64));
                for _ in 0..10 {
                    let a = f.random_nonzero(&mut rng);
                    let inv = f.inv(a);
                    assert_eq!(f.mul(a, inv), field::Fpn::one());
                }
            }
        }
    }

    #[test]
    fn test_exact_vs_bsgs_point_count() {
        let f = ExtField::new(11, 3); // 1331
        let c = Curve {
            a: f.embed_fp(2),
            b: f.embed_fp(5),
        };
        let mut rng = SplitMix64::new(999);
        assert_eq!(c.count_points_exact(&f), c.count_points(&f, &mut rng));
    }

    #[test]
    fn test_d3_cover_factorization_q7_q13() {
        for &q in &[7u64, 13] {
            let res = covers::run_d3_cover_family(q);
            assert!(res.len() >= 2);
            for cov in res {
                assert!(cov.pe_divides_pc, "P_E failed to divide P_C for {} q={q}", cov.label);
                assert!(cov.weil_ok, "Weil check failed for {} q={q}", cov.label);
            }
        }
    }
}
