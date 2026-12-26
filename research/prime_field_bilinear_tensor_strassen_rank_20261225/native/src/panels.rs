//! Panels 1 through 4 execution engines, deterministic SEEDS.json parser, OLS + bootstrap 95% CI,
//! and zero-dependency JSON serializer.

use std::collections::HashMap;
use std::time::Instant;

use crate::curve::{
    find_first_point, sample_cold_prime_order_curve, solve_affine_rho_w16,
    solve_montgomery_batch_rho_w16, tate_pairing_k2_c, AffinePoint, Curve,
};
use crate::field::{
    add_mod, batch_inv_c, det3_fp, gauss_rat_recon, gcd_u64, inv_mod, inv_mod_c, is_irreducible_fp,
    is_prime_u64, legendre, matmul_rect4_strassen, matmul_schoolbook, matmul_strassen_pow2,
    matrix_rank_fp, mul_mod, mul_mod_c, neg_mod, poly_mul, poly_rem, pow_mod, pow_mod_c,
    solve_quadratic_cz, solve_sparse_fn_for_k, sqr_mod_c, sub_mod, tonelli_shanks, FieldStats,
    Fp2, IncrementalEchelon, SparseRel, SplitMix64,
};

#[derive(Clone, Debug)]
pub struct SeedConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub streams: HashMap<String, u64>,
    pub p1_prime_bits: Vec<u32>,
    pub p1_random_pairs: usize,
    pub p1_strassen_sizes: Vec<usize>,
    pub p1_chudnovsky_degrees: Vec<usize>,
    pub p2_prime_bits: Vec<u32>,
    pub p2_bilinearity_checks: usize,
    pub p2_rho_w: usize,
    pub p2_rho_lanes: usize,
    pub p34_curve_bits: Vec<u32>,
    pub p3_coord_scalars: usize,
    pub p3_s3_triples: usize,
    pub p3_sweep_mults: Vec<f64>,
    pub p4_rho_w: usize,
    pub p4_rho_lanes: usize,
    pub p4_rho_seeds: usize,
    pub p4_s3_b_mult: f64,
    pub finv_cost: u64,
    pub bootstrap_resamples: usize,
}

fn extract_u64_field(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let idx = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &text[idx + pat.len()..];
    let colon = after.find(':').unwrap();
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().unwrap()
}

fn extract_f64_field(text: &str, key: &str) -> f64 {
    let pat = format!("\"{key}\"");
    let idx = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &text[idx + pat.len()..];
    let colon = after.find(':').unwrap();
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))
        .unwrap_or(rest.len());
    rest[..end].parse::<f64>().unwrap()
}

fn extract_string_field(text: &str, key: &str) -> String {
    let pat = format!("\"{key}\"");
    let idx = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &text[idx + pat.len()..];
    let q1 = after.find('"').unwrap();
    let rest = &after[q1 + 1..];
    let q2 = rest.find('"').unwrap();
    rest[..q2].to_string()
}

fn extract_u32_array(text: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{key}\"");
    let idx = text.find(&pat).unwrap_or_else(|| panic!("missing array {key}"));
    let after = &text[idx + pat.len()..];
    let lb = after.find('[').unwrap();
    let rb = after[lb..].find(']').unwrap();
    after[lb + 1..lb + rb]
        .split(',')
        .filter_map(|s| s.trim().parse::<u32>().ok())
        .collect()
}

fn extract_f64_array(text: &str, key: &str) -> Vec<f64> {
    let pat = format!("\"{key}\"");
    let idx = text.find(&pat).unwrap_or_else(|| panic!("missing array {key}"));
    let after = &text[idx + pat.len()..];
    let lb = after.find('[').unwrap();
    let rb = after[lb..].find(']').unwrap();
    after[lb + 1..lb + rb]
        .split(',')
        .filter_map(|s| s.trim().parse::<f64>().ok())
        .collect()
}

impl SeedConfig {
    pub fn from_json(text: &str) -> Self {
        let mut streams = HashMap::new();
        for name in [
            "panel1_tensor_primes",
            "panel1_random_pairs",
            "panel1_chudnovsky",
            "panel2_supersingular",
            "panel2_tate_bilinearity",
            "panel2_dlp_targets",
            "panel3_cold_curves",
            "panel3_coord_parity",
            "panel3_s3_tensor",
            "panel4_ecdlp_targets",
            "panel4_rho_walks",
            "panel4_s3_ic",
            "bootstrap_ci",
        ] {
            streams.insert(name.to_string(), extract_u64_field(text, name));
        }
        let p1_pos = text.find("\"panel1_params\"").unwrap();
        let p2_pos = text.find("\"panel2_params\"").unwrap();
        let p3_pos = text.find("\"panel3_params\"").unwrap();
        let p4_pos = text.find("\"panel4_params\"").unwrap();
        let p1_slice = &text[p1_pos..p2_pos];
        let p2_slice = &text[p2_pos..p3_pos];
        let p3_slice = &text[p3_pos..p4_pos];
        let p4_slice = &text[p4_pos..];

        Self {
            study_id: extract_string_field(text, "study_id"),
            master_seed: extract_u64_field(text, "master_seed"),
            streams,
            p1_prime_bits: extract_u32_array(p1_slice, "prime_bits"),
            p1_random_pairs: extract_u64_field(p1_slice, "random_pairs_per_prime") as usize,
            p1_strassen_sizes: extract_u32_array(p1_slice, "strassen_sizes")
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            p1_chudnovsky_degrees: extract_u32_array(p1_slice, "chudnovsky_degrees")
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            p2_prime_bits: extract_u32_array(p2_slice, "prime_bits"),
            p2_bilinearity_checks: extract_u64_field(p2_slice, "bilinearity_checks_per_curve")
                as usize,
            p2_rho_w: extract_u64_field(p2_slice, "rho_walk_width") as usize,
            p2_rho_lanes: extract_u64_field(p2_slice, "rho_lanes") as usize,
            p34_curve_bits: extract_u32_array(text, "panel3_4_curve_bits"),
            p3_coord_scalars: extract_u64_field(p3_slice, "coord_scalars_per_curve") as usize,
            p3_s3_triples: extract_u64_field(p3_slice, "s3_random_triples_per_curve") as usize,
            p3_sweep_mults: extract_f64_array(p3_slice, "sweep_b_multipliers"),
            p4_rho_w: extract_u64_field(p4_slice, "rho_walk_width") as usize,
            p4_rho_lanes: extract_u64_field(p4_slice, "rho_batch_lanes") as usize,
            p4_rho_seeds: extract_u64_field(p4_slice, "rho_seeds_per_curve") as usize,
            p4_s3_b_mult: extract_f64_field(p4_slice, "s3_ic_b_multiplier"),
            finv_cost: extract_u64_field(p4_slice, "finv_cost_in_fmul"),
            bootstrap_resamples: extract_u64_field(p4_slice, "bootstrap_resamples") as usize,
        }
    }

    pub fn stream(&self, key: &str) -> u64 {
        *self.streams.get(key).unwrap_or(&self.master_seed)
    }
}

// ---------------------------------------------------------------------------
// OLS & Bootstrap 95% Confidence Intervals
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_low: f64,
    pub ci_high: f64,
}

fn ols_raw(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let r2 = if sxx > 0.0 && syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        1.0
    };
    (slope, intercept, r2)
}

pub fn ols_with_bootstrap(
    xs: &[f64],
    ys: &[f64],
    resamples: usize,
    seed: u64,
) -> OlsFit {
    let (slope, intercept, r2) = ols_raw(xs, ys);
    let n = xs.len();
    let mut rng = SplitMix64::new(seed);
    let mut slopes = Vec::with_capacity(resamples);
    let mut bx = vec![0.0; n];
    let mut by = vec![0.0; n];
    for _ in 0..resamples {
        for i in 0..n {
            let idx = rng.gen_range(n as u64) as usize;
            bx[i] = xs[idx];
            by[i] = ys[idx];
        }
        let (s, _, _) = ols_raw(&bx, &by);
        slopes.push(s);
    }
    slopes.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = ((resamples as f64) * 0.025).floor() as usize;
    let hi_idx = (((resamples as f64) * 0.975).ceil() as usize).min(resamples - 1);
    OlsFit {
        slope,
        intercept,
        r2,
        ci_low: slopes[lo_idx],
        ci_high: slopes[hi_idx],
    }
}

fn ols_json(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6}}}",
        o.slope, o.intercept, o.r2, o.ci_low, o.ci_high
    )
}

// ---------------------------------------------------------------------------
// Panel 1: Exact Bilinear Tensor Rank Compression Positive Controls
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct StrassenRecRow {
    pub n: usize,
    pub strassen_fmul: u64,
    pub schoolbook_fmul: u64,
    pub ratio: f64,
    pub n_pow_28074: f64,
    pub parity_exact: bool,
}

#[derive(Clone, Debug)]
pub struct ChudnovskyRow {
    pub degree: usize,
    pub rank: usize,
    pub schoolbook_rank: usize,
    pub ratio: f64,
    pub tensor_entries_verified: usize,
    pub tensor_entries_total: usize,
    pub pairs_verified: usize,
    pub pairs_total: usize,
    pub curve_points_verified: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1Result {
    pub primes: Vec<u64>,
    pub strassen2x2_tensor_ok: usize,
    pub strassen2x2_tensor_total: usize,
    pub strassen2x2_pairs_ok: usize,
    pub strassen2x2_pairs_total: usize,
    pub strassen_rec_rows: Vec<StrassenRecRow>,
    pub fp2_tensor_ok: usize,
    pub fp2_tensor_total: usize,
    pub fp2_pairs_ok: usize,
    pub fp2_pairs_total: usize,
    pub fp3_tensor_ok: usize,
    pub fp3_tensor_total: usize,
    pub fp3_pairs_ok: usize,
    pub fp3_pairs_total: usize,
    pub chudnovsky_rows: Vec<ChudnovskyRow>,
}

fn sample_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << bits) - 1;
    for _ in 0..200_000 {
        let cand = ((rng.next_u64() & mask) | lo) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
    panic!("failed to sample prime");
}

fn find_irreducible_poly(d: usize, p: u64, rng: &mut SplitMix64) -> Vec<u64> {
    for _ in 0..50_000 {
        let mut f = vec![0u64; d + 1];
        f[d] = 1;
        f[0] = 1 + rng.gen_range(p - 1);
        for c in f.iter_mut().take(d).skip(1) {
            *c = rng.gen_range(p);
        }
        if is_irreducible_fp(&f, p) {
            return f;
        }
    }
    panic!("failed to find irreducible poly of deg {d} mod {p}");
}

type CpFactors = (Vec<Vec<u64>>, Vec<Vec<u64>>, Vec<Vec<u64>>);

/// Build exact rank-(2d-1) CP decomposition (U, V, W) for multiplication in F_p[X]/(f(X))
/// using Lagrange interpolation at 2d-1 distinct abscissas xs[0..2d-1].
fn build_interp_cp_tensor(xs: &[u64], f_mod: &[u64], p: u64) -> CpFactors {
    let d = f_mod.len() - 1;
    let r = 2 * d - 1;
    assert_eq!(xs.len(), r);
    // U[m][j] = V[m][j] = xs[m]^j
    let mut u_mat = vec![vec![0u64; d]; r];
    for (row, &xm) in u_mat.iter_mut().zip(xs.iter()) {
        let mut pw = 1u64;
        for cell in row.iter_mut() {
            *cell = pw;
            pw = mul_mod(pw, xm, p);
        }
    }
    let v_mat = u_mat.clone();
    // Lagrange basis polynomials L_m(X) of degree r-1 = 2d-2, reduced mod f(X)
    let mut w_mat = vec![vec![0u64; d]; r];
    let mut st = FieldStats::default();
    for m in 0..r {
        let mut num = vec![1u64];
        let mut den = 1u64;
        for k in 0..r {
            if k == m {
                continue;
            }
            let factor = vec![neg_mod(xs[k], p), 1u64];
            num = poly_mul(&num, &factor, p, &mut st);
            den = mul_mod(den, sub_mod(xs[m], xs[k], p), p);
        }
        let inv_den = inv_mod(den, p).expect("distinct nodes");
        for c in &mut num {
            *c = mul_mod(*c, inv_den, p);
        }
        let red = poly_rem(&num, f_mod, p, &mut st);
        for (k, &val) in red.iter().enumerate() {
            w_mat[m][k] = val;
        }
    }
    (u_mat, v_mat, w_mat)
}

fn contract_cp(
    u: &[Vec<u64>],
    v: &[Vec<u64>],
    w: &[Vec<u64>],
    a: &[u64],
    b: &[u64],
    p: u64,
    st: &mut FieldStats,
) -> Vec<u64> {
    let r = u.len();
    let d_out = w[0].len();
    let mut out = vec![0u64; d_out];
    for m in 0..r {
        let mut ua = 0u64;
        let mut vb = 0u64;
        for (j, &aj) in a.iter().enumerate() {
            ua = add_mod(ua, mul_mod(u[m][j], aj, p), p);
        }
        for (j, &bj) in b.iter().enumerate() {
            vb = add_mod(vb, mul_mod(v[m][j], bj, p), p);
        }
        let prod = mul_mod_c(ua, vb, p, st);
        for (k, o_k) in out.iter_mut().enumerate() {
            *o_k = add_mod(*o_k, mul_mod(w[m][k], prod, p), p);
        }
    }
    out
}

pub fn run_panel1(cfg: &SeedConfig) -> Panel1Result {
    let mut rng_p = SplitMix64::new(cfg.stream("panel1_tensor_primes"));
    let mut rng_pair = SplitMix64::new(cfg.stream("panel1_random_pairs"));
    let mut rng_ch = SplitMix64::new(cfg.stream("panel1_chudnovsky"));

    let primes: Vec<u64> = cfg
        .p1_prime_bits
        .iter()
        .map(|&b| sample_prime_bits(b, &mut rng_p))
        .collect();

    // 1A. Strassen 2x2 (4 x 4 x 4 tensor, rank 7 < 8)
    let mut s2_t_ok = 0usize;
    let mut s2_t_tot = 0usize;
    let mut s2_p_ok = 0usize;
    let mut s2_p_tot = 0usize;

    // 1B. Karatsuba F_{p^2} (rank 3 < 4) & Toom-3 F_{p^3} (rank 5 < 9)
    let mut fp2_t_ok = 0usize;
    let mut fp2_t_tot = 0usize;
    let mut fp2_p_ok = 0usize;
    let mut fp2_p_tot = 0usize;
    let mut fp3_t_ok = 0usize;
    let mut fp3_t_tot = 0usize;
    let mut fp3_p_ok = 0usize;
    let mut fp3_p_tot = 0usize;

    // 1C. Chudnovsky-Chudnovsky E(F_p) interpolation for d in {2, 3, 4}
    let mut ch_rows: Vec<ChudnovskyRow> = cfg
        .p1_chudnovsky_degrees
        .iter()
        .map(|&d| ChudnovskyRow {
            degree: d,
            rank: 2 * d - 1,
            schoolbook_rank: d * d,
            ratio: (2 * d - 1) as f64 / (d * d) as f64,
            tensor_entries_verified: 0,
            tensor_entries_total: 0,
            pairs_verified: 0,
            pairs_total: 0,
            curve_points_verified: 0,
        })
        .collect();

    for &p in &primes {
        let pm1 = p - 1;
        // Strassen 2x2 CP factors U, V, W (7 x 4)
        // Vec layout: [a00, a01, a10, a11]
        let u_s: Vec<Vec<u64>> = vec![
            vec![1, 0, 0, 1],
            vec![0, 0, 1, 1],
            vec![1, 0, 0, 0],
            vec![0, 0, 0, 1],
            vec![1, 1, 0, 0],
            vec![pm1, 0, 1, 0],
            vec![0, 1, 0, pm1],
        ];
        let v_s: Vec<Vec<u64>> = vec![
            vec![1, 0, 0, 1],
            vec![1, 0, 0, 0],
            vec![0, 1, 0, pm1],
            vec![pm1, 0, 1, 0],
            vec![0, 0, 0, 1],
            vec![1, 1, 0, 0],
            vec![0, 0, 1, 1],
        ];
        let w_s: Vec<Vec<u64>> = vec![
            vec![1, 0, 0, 1],
            vec![0, 0, 1, pm1],
            vec![0, 1, 0, 1],
            vec![1, 0, 1, 0],
            vec![pm1, 1, 0, 0],
            vec![0, 0, 0, 1],
            vec![1, 0, 0, 0],
        ];
        // Exact 4x4x4 MM2 tensor
        let mut t_mm2 = [[[0u64; 4]; 4]; 4];
        for r_i in 0..2 {
            for c_j in 0..2 {
                for k_m in 0..2 {
                    t_mm2[r_i * 2 + k_m][k_m * 2 + c_j][r_i * 2 + c_j] = 1;
                }
            }
        }
        for i in 0..4 {
            for j in 0..4 {
                for k in 0..4 {
                    let mut acc = 0u64;
                    for r in 0..7 {
                        let term = mul_mod(mul_mod(u_s[r][i], v_s[r][j], p), w_s[r][k], p);
                        acc = add_mod(acc, term, p);
                    }
                    s2_t_tot += 1;
                    if acc == t_mm2[i][j][k] {
                        s2_t_ok += 1;
                    }
                }
            }
        }
        for _ in 0..cfg.p1_random_pairs {
            let a = [
                rng_pair.gen_range(p),
                rng_pair.gen_range(p),
                rng_pair.gen_range(p),
                rng_pair.gen_range(p),
            ];
            let b = [
                rng_pair.gen_range(p),
                rng_pair.gen_range(p),
                rng_pair.gen_range(p),
                rng_pair.gen_range(p),
            ];
            let mut st_cp = FieldStats::default();
            let c_cp = contract_cp(&u_s, &v_s, &w_s, &a, &b, p, &mut st_cp);
            let mut st_sb = FieldStats::default();
            let c_sb = matmul_schoolbook(&a, &b, 2, p, &mut st_sb);
            s2_p_tot += 1;
            if c_cp == c_sb && st_cp.fmul == 7 && st_sb.fmul == 8 {
                s2_p_ok += 1;
            }
        }

        // Karatsuba F_{p^2} = F_p[u]/(u^2 - eta)
        let mut eta = 2u64;
        while legendre(eta, p) != -1 {
            eta += 1;
        }
        let u_k = vec![vec![1, 0], vec![0, 1], vec![1, 1]];
        let v_k = vec![vec![1, 0], vec![0, 1], vec![1, 1]];
        let w_k = vec![vec![1, pm1], vec![eta, pm1], vec![0, 1]];
        let mut t_fp2 = [[[0u64; 2]; 2]; 2];
        t_fp2[0][0][0] = 1;
        t_fp2[1][1][0] = eta;
        t_fp2[0][1][1] = 1;
        t_fp2[1][0][1] = 1;
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    let mut acc = 0u64;
                    for r in 0..3 {
                        acc = add_mod(acc, mul_mod(mul_mod(u_k[r][i], v_k[r][j], p), w_k[r][k], p), p);
                    }
                    fp2_t_tot += 1;
                    if acc == t_fp2[i][j][k] {
                        fp2_t_ok += 1;
                    }
                }
            }
        }
        for _ in 0..cfg.p1_random_pairs {
            let a = [rng_pair.gen_range(p), rng_pair.gen_range(p)];
            let b = [rng_pair.gen_range(p), rng_pair.gen_range(p)];
            let mut st_cp = FieldStats::default();
            let c_cp = contract_cp(&u_k, &v_k, &w_k, &a, &b, p, &mut st_cp);
            let c0 = add_mod(mul_mod(a[0], b[0], p), mul_mod(eta, mul_mod(a[1], b[1], p), p), p);
            let c1 = add_mod(mul_mod(a[0], b[1], p), mul_mod(a[1], b[0], p), p);
            fp2_p_tot += 1;
            if c_cp == vec![c0, c1] && st_cp.fmul == 3 {
                fp2_p_ok += 1;
            }
        }

        // Toom-3 F_{p^3} = F_p[u]/(f3(u)) via 5-point interpolation {0, 1, -1, 2, -2}
        let f3 = find_irreducible_poly(3, p, &mut rng_ch);
        let nodes5 = [0u64, 1u64, pm1, 2u64, sub_mod(p, 2, p)];
        let (u_t3, v_t3, w_t3) = build_interp_cp_tensor(&nodes5, &f3, p);
        let mut st_tmp = FieldStats::default();
        for i in 0..3 {
            for j in 0..3 {
                let mut e_i = vec![0u64; 3];
                let mut e_j = vec![0u64; 3];
                e_i[i] = 1;
                e_j[j] = 1;
                let prod = poly_rem(&poly_mul(&e_i, &e_j, p, &mut st_tmp), &f3, p, &mut st_tmp);
                for k in 0..3 {
                    let exact = if k < prod.len() { prod[k] } else { 0 };
                    let mut acc = 0u64;
                    for r in 0..5 {
                        acc = add_mod(acc, mul_mod(mul_mod(u_t3[r][i], v_t3[r][j], p), w_t3[r][k], p), p);
                    }
                    fp3_t_tot += 1;
                    if acc == exact {
                        fp3_t_ok += 1;
                    }
                }
            }
        }
        for _ in 0..cfg.p1_random_pairs {
            let a = vec![rng_pair.gen_range(p), rng_pair.gen_range(p), rng_pair.gen_range(p)];
            let b = vec![rng_pair.gen_range(p), rng_pair.gen_range(p), rng_pair.gen_range(p)];
            let mut st_cp = FieldStats::default();
            let c_cp = contract_cp(&u_t3, &v_t3, &w_t3, &a, &b, p, &mut st_cp);
            let mut prod = poly_rem(&poly_mul(&a, &b, p, &mut st_tmp), &f3, p, &mut st_tmp);
            prod.resize(3, 0);
            fp3_p_tot += 1;
            if c_cp == prod && st_cp.fmul == 5 {
                fp3_p_ok += 1;
            }
        }

        // Chudnovsky-Chudnovsky E(F_p) rational-point interpolation for d in {2, 3, 4}
        let a_ec = 1 + rng_ch.gen_range(p - 1);
        let b_ec = 1 + rng_ch.gen_range(p - 1);
        let mut ec_xs = Vec::new();
        let mut ec_pts = Vec::new();
        for x in 1..p {
            let x2 = mul_mod(x, x, p);
            let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a_ec, x, p), p), b_ec, p);
            if let Some(y) = tonelli_shanks(rhs, p) {
                if y != 0 {
                    ec_xs.push(x);
                    ec_pts.push((x, y));
                    if ec_xs.len() >= 10 {
                        break;
                    }
                }
            }
        }
        for row in &mut ch_rows {
            let d = row.degree;
            let r = 2 * d - 1;
            let f_d = find_irreducible_poly(d, p, &mut rng_ch);
            // Verify all r points lie on E(F_p)
            for &(x, y) in &ec_pts[..r] {
                let lhs = mul_mod(y, y, p);
                let rhs = add_mod(
                    add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a_ec, x, p), p),
                    b_ec,
                    p,
                );
                if lhs == rhs {
                    row.curve_points_verified += 1;
                }
            }
            let (u_c, v_c, w_c) = build_interp_cp_tensor(&ec_xs[..r], &f_d, p);
            for i in 0..d {
                for j in 0..d {
                    let mut ei = vec![0u64; d];
                    let mut ej = vec![0u64; d];
                    ei[i] = 1;
                    ej[j] = 1;
                    let prod = poly_rem(&poly_mul(&ei, &ej, p, &mut st_tmp), &f_d, p, &mut st_tmp);
                    for k in 0..d {
                        let exact = if k < prod.len() { prod[k] } else { 0 };
                        let mut acc = 0u64;
                        for m in 0..r {
                            acc = add_mod(
                                acc,
                                mul_mod(mul_mod(u_c[m][i], v_c[m][j], p), w_c[m][k], p),
                                p,
                            );
                        }
                        row.tensor_entries_total += 1;
                        if acc == exact {
                            row.tensor_entries_verified += 1;
                        }
                    }
                }
            }
            for _ in 0..cfg.p1_random_pairs {
                let a: Vec<u64> = (0..d).map(|_| rng_pair.gen_range(p)).collect();
                let b: Vec<u64> = (0..d).map(|_| rng_pair.gen_range(p)).collect();
                let mut st_cp = FieldStats::default();
                let c_cp = contract_cp(&u_c, &v_c, &w_c, &a, &b, p, &mut st_cp);
                let mut prod = poly_rem(&poly_mul(&a, &b, p, &mut st_tmp), &f_d, p, &mut st_tmp);
                prod.resize(d, 0);
                row.pairs_total += 1;
                if c_cp == prod && st_cp.fmul == (r as u64) {
                    row.pairs_verified += 1;
                }
            }
        }
    }

    // Recursive Strassen N x N (N in {16, 32, 64, 128}) over the 20-bit prime
    let p_rec = *primes.last().unwrap();
    let mut strassen_rec_rows = Vec::new();
    for &n in &cfg.p1_strassen_sizes {
        let a: Vec<u64> = (0..n * n).map(|_| rng_pair.gen_range(p_rec)).collect();
        let b: Vec<u64> = (0..n * n).map(|_| rng_pair.gen_range(p_rec)).collect();
        let mut st_str = FieldStats::default();
        let c_str = matmul_strassen_pow2(&a, &b, n, p_rec, &mut st_str);
        let mut st_sb = FieldStats::default();
        let c_sb = matmul_schoolbook(&a, &b, n, p_rec, &mut st_sb);
        strassen_rec_rows.push(StrassenRecRow {
            n,
            strassen_fmul: st_str.fmul,
            schoolbook_fmul: st_sb.fmul,
            ratio: (st_str.fmul as f64) / (st_sb.fmul as f64),
            n_pow_28074: (n as f64).powf(2.8074),
            parity_exact: c_str == c_sb,
        });
    }

    Panel1Result {
        primes,
        strassen2x2_tensor_ok: s2_t_ok,
        strassen2x2_tensor_total: s2_t_tot,
        strassen2x2_pairs_ok: s2_p_ok,
        strassen2x2_pairs_total: s2_p_tot,
        strassen_rec_rows,
        fp2_tensor_ok: fp2_t_ok,
        fp2_tensor_total: fp2_t_tot,
        fp2_pairs_ok: fp2_p_ok,
        fp2_pairs_total: fp2_p_tot,
        fp3_tensor_ok: fp3_t_ok,
        fp3_tensor_total: fp3_t_tot,
        fp3_pairs_ok: fp3_p_ok,
        fp3_pairs_total: fp3_p_tot,
        chudnovsky_rows: ch_rows,
    }
}

// ---------------------------------------------------------------------------
// Panel 2: Bilinear-Structure DLP Collapse (F_p^+, F_p^*, k=2 Tate Pairing)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub bits: u32,
    pub p: u64,
    pub n_mul: u64,
    pub n_ss: u64,
    pub fp_add_verified: bool,
    pub fp_add_fmul_search: u64,
    pub fp_mul_ic_verified: bool,
    pub fp_mul_ic_fmul_eq: u64,
    pub fp_mul_ic_wall_ms: f64,
    pub tate_bilin_ok: usize,
    pub tate_bilin_total: usize,
    pub tate_ic_verified: bool,
    pub tate_ic_fmul_eq: u64,
    pub tate_ic_wall_ms: f64,
    pub ss_rho_verified: bool,
    pub ss_rho_mean_fmul_eq: f64,
    pub ss_rho_mean_wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub rows: Vec<Panel2Row>,
    pub fp_add_all_ok: bool,
    pub fp_mul_ic_all_ok: bool,
    pub tate_bilin_ok_total: usize,
    pub tate_bilin_total: usize,
    pub tate_ic_all_ok: bool,
    pub ss_rho_all_ok: bool,
    pub ols_fp_mul_ic: OlsFit,
    pub ols_tate_ic: OlsFit,
    pub ols_ss_rho: OlsFit,
}

fn sample_dual_subgroup_prime(
    bits: u32,
    used: &[u64],
    rng: &mut SplitMix64,
) -> (u64, u64, u64, u64, u64) {
    // Returns distinct (p, c1, n_mul, c2, n_ss) with p == 3 mod 4, p-1 = 2*c1*n_mul, p+1 = 4*c2*n_ss,
    // preferring c2 == 1 (p+1 = 4*n_ss) and c1 in {1, 3} so subgroup orders scale tightly with 2^bits.
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << bits) - 1;
    let c1_list = [1u64, 3, 5];
    let c2_list = [1u64];
    for _ in 0..4_000_000 {
        let cand = (((rng.next_u64() & mask) | lo) & !3u64) | 3u64;
        if used.contains(&cand) || !is_prime_u64(cand) {
            continue;
        }
        let pm1_half = (cand - 1) / 2;
        let pp1_qtr = (cand + 1) / 4;
        let mut mul_hit = None;
        for &c1 in &c1_list {
            if pm1_half.is_multiple_of(c1) {
                let q = pm1_half / c1;
                if q > 250 && is_prime_u64(q) {
                    mul_hit = Some((c1, q));
                    break;
                }
            }
        }
        let Some((c1, n_mul)) = mul_hit else {
            continue;
        };
        let mut ss_hit = None;
        for &c2 in &c2_list {
            if pp1_qtr.is_multiple_of(c2) {
                let q = pp1_qtr / c2;
                if q > 250 && is_prime_u64(q) {
                    ss_hit = Some((c2, q));
                    break;
                }
            }
        }
        if let Some((c2, n_ss)) = ss_hit {
            return (cand, c1, n_mul, c2, n_ss);
        }
    }
    panic!("failed to sample dual-subgroup prime for {bits} bits");
}

fn first_primes(count: usize) -> Vec<u64> {
    let mut out = Vec::with_capacity(count);
    let mut c = 2u64;
    while out.len() < count {
        if is_prime_u64(c) {
            out.push(c);
        }
        c += 1;
    }
    out
}

fn first_split_gaussian_primes(count: usize) -> Vec<(u64, u64)> {
    // Primes q == 1 (mod 4) with sqrt(-1) mod q
    let mut out = Vec::with_capacity(count);
    let mut c = 5u64;
    while out.len() < count {
        if c % 4 == 1 && is_prime_u64(c) {
            let s = tonelli_shanks(c - 1, c).expect("sqrt(-1) exists");
            out.push((c, s));
        }
        c += 4;
    }
    out
}

fn factor_over_fb(mut x: u64, fb: &[u64], st: &mut FieldStats) -> Option<Vec<u32>> {
    if x == 0 {
        return None;
    }
    let mut exps = vec![0u32; fb.len()];
    for (i, &q) in fb.iter().enumerate() {
        st.fmul += 1;
        while x.is_multiple_of(q) {
            x /= q;
            exps[i] += 1;
        }
        if x == 1 {
            return Some(exps);
        }
    }
    if x == 1 {
        Some(exps)
    } else {
        None
    }
}

/// Live smooth-integer rational-reconstruction index calculus in order-N_mul subgroup of F_p^*.
#[allow(clippy::too_many_arguments)]
fn solve_fp_mul_ic(
    p: u64,
    c1: u64,
    n_mul: u64,
    g: u64,
    h: u64,
    bits: u32,
    inv_w: u64,
    rng: &mut SplitMix64,
) -> (u64, bool, u64, f64) {
    let t0 = Instant::now();
    let mut st = FieldStats::default();
    let fb_len = match bits {
        0..=12 => 5,
        13..=14 => 6,
        15..=16 => 8,
        17..=18 => 10,
        19..=20 => 12,
        _ => 14,
    };
    let fb = first_primes(fb_len);
    let scale = (2 * c1) % n_mul;
    let scale_inv = inv_mod(scale, n_mul).expect("gcd(2*c1, n_mul) = 1");

    let mut ech = IncrementalEchelon::new(fb_len, n_mul);
    // Cofactor generator zeta of order dividing 2*c1: zeta^{2*c1} == 1 so multiplying g^r by zeta^s
    // visits all cosets of <g> in F_p^* without changing psi(x) = x^{2*c1}.
    let mut zeta = 1u64;
    for cand in 2..p {
        let z = pow_mod(cand, n_mul, p);
        if z != 1 && pow_mod(z, 2 * c1, p) == 1 {
            // Check maximal order 2*c1 (for c1 in {1,3,5})
            let mut maximal = true;
            for &d in &[2u64, c1] {
                if d < 2 * c1 && pow_mod(z, d, p) == 1 {
                    maximal = false;
                }
            }
            if maximal {
                zeta = z;
                break;
            }
        }
    }
    let r0 = 1 + rng.gen_range(n_mul - 1);
    let mut cur = pow_mod_c(g, r0, p, &mut st);
    let mut r = r0;
    let mut z_pow = 1u64;
    let mut sol_logs: Option<Vec<u64>> = None;

    for _ in 0..40_000 {
        let probe = mul_mod_c(cur, z_pow, p, &mut st);
        let (a_s, b_s) = gauss_rat_recon(probe, p, &mut st);
        let a_abs = a_s.unsigned_abs();
        let b_abs = b_s.unsigned_abs();
        if a_abs > 0 && b_abs > 0 {
            if let Some(ea) = factor_over_fb(a_abs, &fb, &mut st) {
                if let Some(eb) = factor_over_fb(b_abs, &fb, &mut st) {
                    let mut row = vec![0u64; fb_len];
                    for i in 0..fb_len {
                        let diff = (ea[i] as i64) - (eb[i] as i64);
                        row[i] = if diff >= 0 {
                            (diff as u64) % n_mul
                        } else {
                            neg_mod((-diff as u64) % n_mul, n_mul)
                        };
                    }
                    ech.add_row(row, mul_mod(scale, r, n_mul), &mut st);
                    if ech.rank() == fb_len {
                        sol_logs = ech.back_substitute(&mut st);
                        break;
                    }
                }
            }
        }
        cur = mul_mod_c(cur, g, p, &mut st);
        r = add_mod(r, 1, n_mul);
        z_pow = mul_mod_c(z_pow, zeta, p, &mut st);
    }

    let Some(logs) = sol_logs else {
        return (0, false, st.fmul_eq(inv_w), t0.elapsed().as_secs_f64() * 1000.0);
    };

    // Individual log phase: find smooth h * g^t
    let t_start = 1 + rng.gen_range(n_mul - 1);
    let mut q_cur = mul_mod_c(h, pow_mod_c(g, t_start, p, &mut st), p, &mut st);
    let mut t_val = t_start;
    for _ in 0..20_000 {
        let (a_s, b_s) = gauss_rat_recon(q_cur, p, &mut st);
        let a_abs = a_s.unsigned_abs();
        let b_abs = b_s.unsigned_abs();
        if a_abs > 0 && b_abs > 0 {
            if let Some(ea) = factor_over_fb(a_abs, &fb, &mut st) {
                if let Some(eb) = factor_over_fb(b_abs, &fb, &mut st) {
                    let mut sum = 0u64;
                    for i in 0..fb_len {
                        let diff = (ea[i] as i64) - (eb[i] as i64);
                        let coeff = if diff >= 0 {
                            (diff as u64) % n_mul
                        } else {
                            neg_mod((-diff as u64) % n_mul, n_mul)
                        };
                        sum = add_mod(sum, mul_mod(coeff, logs[i], n_mul), n_mul);
                    }
                    let k_plus_t = mul_mod(sum, scale_inv, n_mul);
                    let k_rec = sub_mod(k_plus_t, t_val, n_mul);
                    let ok = pow_mod(g, k_rec, p) == h;
                    return (
                        k_rec,
                        ok,
                        st.fmul_eq(inv_w),
                        t0.elapsed().as_secs_f64() * 1000.0,
                    );
                }
            }
        }
        q_cur = mul_mod_c(q_cur, g, p, &mut st);
        t_val = add_mod(t_val, 1, n_mul);
    }
    (0, false, st.fmul_eq(inv_w), t0.elapsed().as_secs_f64() * 1000.0)
}

/// Live Z[i] Gaussian-integer rational-reconstruction index calculus in mu_{N_ss} subset F_{p^2}^*
/// after k=2 Tate pairing transfer from supersingular E: y^2 = x^3 + x (p == 3 mod 4).
#[allow(clippy::too_many_arguments)]
fn solve_tate_zi_ic(
    curve: &Curve,
    c2: u64,
    n_ss: u64,
    p_pt: AffinePoint,
    q_pt: AffinePoint,
    bits: u32,
    inv_w: u64,
    rng: &mut SplitMix64,
) -> (u64, bool, u64, f64) {
    let t0 = Instant::now();
    let p = curve.p;
    let mut st = FieldStats::default();
    let g = tate_pairing_k2_c(curve, n_ss, p_pt, p_pt, &mut st);
    let h = tate_pairing_k2_c(curve, n_ss, p_pt, q_pt, &mut st);

    let fb_len = match bits {
        0..=12 => 4,
        13..=14 => 6,
        15..=16 => 8,
        17..=18 => 10,
        19..=20 => 13,
        _ => 16,
    };
    let fb = first_split_gaussian_primes(fb_len);
    // Final exp E = (p^2 - 1)/n_ss = 4*c2*(p - 1) == -8*c2 (mod n_ss)
    let e_mod_n = (((p as u128 * p as u128 - 1) / (n_ss as u128)) % (n_ss as u128)) as u64;
    let e_inv = inv_mod(e_mod_n, n_ss).expect("gcd(E, n_ss) = 1");

    let mut ech = IncrementalEchelon::new(fb_len, n_ss);
    // Cofactor element zeta2 in F_{p^2}^* with zeta2^E == 1 (order dividing (p^2-1)/n_ss),
    // ensuring g^r * zeta2^s visits all cosets of mu_{n_ss} in F_{p^2}^*/F_p^*.
    let mut zeta2 = Fp2::ONE;
    for cand in 2..200u64 {
        let z = Fp2::new(cand, 1).pow_c(n_ss as u128, p, &mut st);
        if z.c1 != 0 && z != Fp2::ONE {
            // Check z^{p-1} != 1 so z is nontrivial in F_{p^2}^*/F_p^*
            if z.pow_c((p - 1) as u128, p, &mut st) != Fp2::ONE {
                zeta2 = z;
                break;
            }
        }
    }
    let r0 = 1 + rng.gen_range(n_ss - 1);
    let mut cur = g.pow_c(r0 as u128, p, &mut st);
    let mut z2_pow = Fp2::ONE;
    let mut r = r0;
    let mut sol_logs: Option<Vec<u64>> = None;

    // Batch 16 steps at a time to amortize v^{-1} mod p via Montgomery simultaneous inversion
    const BATCH: usize = 16;
    let max_batches = ((n_ss as usize).min(40_000) / BATCH).max(80);
    'outer: for _ in 0..max_batches {
        let mut pts = Vec::with_capacity(BATCH);
        let mut rs = Vec::with_capacity(BATCH);
        let mut vs = Vec::with_capacity(BATCH);
        for _ in 0..BATCH {
            let probe = cur.mul_c(z2_pow, p, &mut st);
            if probe.c1 != 0 {
                pts.push(probe);
                rs.push(r);
                vs.push(probe.c1);
            }
            cur = cur.mul_c(g, p, &mut st);
            z2_pow = z2_pow.mul_c(zeta2, p, &mut st);
            r = add_mod(r, 1, n_ss);
        }
        if vs.is_empty() {
            continue;
        }
        let Some(invs) = batch_inv_c(&vs, p, &mut st) else {
            continue;
        };
        for ((alpha, r_i), v_inv) in pts.into_iter().zip(rs).zip(invs) {
            let beta = mul_mod_c(alpha.c0, v_inv, p, &mut st);
            let (a_s, b_s) = gauss_rat_recon(beta, p, &mut st);
            let a_i128 = a_s as i128;
            let b_i128 = b_s as i128;
            let mut norm = (a_i128 * a_i128 + b_i128 * b_i128) as u64;
            if norm == 0 || gcd_u64(a_s.unsigned_abs(), b_s.unsigned_abs()) != 1 {
                continue;
            }
            // Strip powers of 2 (1+i has log == 0 mod n_ss)
            while norm.is_multiple_of(2) {
                norm /= 2;
            }
            let mut row = vec![0u64; fb_len];
            for (idx, &(q, s_q)) in fb.iter().enumerate() {
                st.fmul += 1;
                if norm.is_multiple_of(q) {
                    let mut exp = 0u64;
                    while norm.is_multiple_of(q) {
                        norm /= q;
                        exp += 1;
                    }
                    let a_mod_q = ((a_i128.rem_euclid(q as i128)) as u64) % q;
                    let b_mod_q = ((b_i128.rem_euclid(q as i128)) as u64) % q;
                    let plus_check = mul_mod(s_q, b_mod_q, q);
                    row[idx] = if a_mod_q == plus_check {
                        exp % n_ss
                    } else {
                        neg_mod(exp % n_ss, n_ss)
                    };
                }
                if norm == 1 {
                    break;
                }
            }
            if norm == 1 {
                ech.add_row(row, mul_mod(e_mod_n, r_i, n_ss), &mut st);
                if ech.rank() == fb_len {
                    sol_logs = ech.back_substitute(&mut st);
                    break 'outer;
                }
            }
        }
    }

    let _ = c2;
    let Some(logs) = sol_logs else {
        return (0, false, st.fmul_eq(inv_w), t0.elapsed().as_secs_f64() * 1000.0);
    };

    // Individual log phase for h = g^k
    let t_start = 1 + rng.gen_range(n_ss - 1);
    let mut q_cur = h.mul_c(g.pow_c(t_start as u128, p, &mut st), p, &mut st);
    let mut t_val = t_start;
    for _ in 0..20_000 {
        if q_cur.c1 != 0 {
            if let Some(v_inv) = inv_mod_c(q_cur.c1, p, &mut st) {
                let beta = mul_mod_c(q_cur.c0, v_inv, p, &mut st);
                let (a_s, b_s) = gauss_rat_recon(beta, p, &mut st);
                let a_i128 = a_s as i128;
                let b_i128 = b_s as i128;
                let mut norm = (a_i128 * a_i128 + b_i128 * b_i128) as u64;
                if norm > 0 && gcd_u64(a_s.unsigned_abs(), b_s.unsigned_abs()) == 1 {
                    while norm.is_multiple_of(2) {
                        norm /= 2;
                    }
                    let mut sum = 0u64;
                    for (idx, &(q, s_q)) in fb.iter().enumerate() {
                        st.fmul += 1;
                        if norm.is_multiple_of(q) {
                            let mut exp = 0u64;
                            while norm.is_multiple_of(q) {
                                norm /= q;
                                exp += 1;
                            }
                            let a_mod_q = ((a_i128.rem_euclid(q as i128)) as u64) % q;
                            let b_mod_q = ((b_i128.rem_euclid(q as i128)) as u64) % q;
                            let plus_check = mul_mod(s_q, b_mod_q, q);
                            let coeff = if a_mod_q == plus_check {
                                exp % n_ss
                            } else {
                                neg_mod(exp % n_ss, n_ss)
                            };
                            sum = add_mod(sum, mul_mod(coeff, logs[idx], n_ss), n_ss);
                        }
                        if norm == 1 {
                            break;
                        }
                    }
                    if norm == 1 {
                        let k_plus_t = mul_mod(sum, e_inv, n_ss);
                        let k_rec = sub_mod(k_plus_t, t_val, n_ss);
                        let ok = curve.scalar_mul_affine(p_pt, k_rec) == q_pt;
                        return (
                            k_rec,
                            ok,
                            st.fmul_eq(inv_w),
                            t0.elapsed().as_secs_f64() * 1000.0,
                        );
                    }
                }
            }
        }
        q_cur = q_cur.mul_c(g, p, &mut st);
        t_val = add_mod(t_val, 1, n_ss);
    }
    (0, false, st.fmul_eq(inv_w), t0.elapsed().as_secs_f64() * 1000.0)
}

pub fn run_panel2(cfg: &SeedConfig) -> Panel2Result {
    let mut rng_ss = SplitMix64::new(cfg.stream("panel2_supersingular"));
    let mut rng_bilin = SplitMix64::new(cfg.stream("panel2_tate_bilinearity"));
    let mut rng_tgt = SplitMix64::new(cfg.stream("panel2_dlp_targets"));

    let mut rows = Vec::new();
    let mut xs_mul = Vec::new();
    let mut ys_mul = Vec::new();
    let mut xs_ss = Vec::new();
    let mut ys_tate = Vec::new();
    let mut ys_rho = Vec::new();

    let mut used_primes = Vec::new();
    for &bits in &cfg.p2_prime_bits {
        let (p, c1, n_mul, c2, n_ss) = sample_dual_subgroup_prime(bits, &used_primes, &mut rng_ss);
        used_primes.push(p);

        // 1. F_p^+ rank-0 linear additive DLP
        let g_add = 1 + rng_tgt.gen_range(p - 1);
        let k_add = 1 + rng_tgt.gen_range(p - 1);
        let q_add = mul_mod(k_add, g_add, p);
        let k_add_rec = mul_mod(q_add, inv_mod(g_add, p).unwrap(), p);
        let fp_add_ok = mul_mod(k_add_rec, g_add, p) == q_add && k_add_rec == k_add;

        // 2. F_p^* rank-1 bilinear multiplicative DLP
        let mut g_mul = 0u64;
        for cand in 2..p {
            let h = pow_mod(cand, 2 * c1, p);
            if h != 1 && pow_mod(h, n_mul, p) == 1 {
                g_mul = h;
                break;
            }
        }
        let k_mul = 2 + rng_tgt.gen_range(n_mul - 3);
        let h_mul = pow_mod(g_mul, k_mul, p);
        let (_, mul_ok, mul_fmul_eq, mul_ms) =
            solve_fp_mul_ic(p, c1, n_mul, g_mul, h_mul, bits, cfg.finv_cost, &mut rng_tgt);

        // 3. k=2 supersingular E: y^2 = x^3 + x over F_p (order p+1 = 4*c2*n_ss)
        let mut p_pt = AffinePoint::Infinity;
        for step in 1..p {
            let cand_pt = find_first_point(p, 1, 0, step);
            let tmp_curve = Curve {
                p,
                a: 1,
                b: 0,
                n: n_ss,
                g: cand_pt,
            };
            let proj = tmp_curve.scalar_mul_affine(cand_pt, 4 * c2);
            if proj != AffinePoint::Infinity
                && tmp_curve.scalar_mul_affine(proj, n_ss) == AffinePoint::Infinity
            {
                p_pt = proj;
                break;
            }
        }
        let ss_curve = Curve {
            p,
            a: 1,
            b: 0,
            n: n_ss,
            g: p_pt,
        };
        let mut st_b = FieldStats::default();
        let e_pp = tate_pairing_k2_c(&ss_curve, n_ss, p_pt, p_pt, &mut st_b);
        assert!(e_pp != Fp2::ONE, "Tate pairing must be non-degenerate");
        assert!(e_pp.pow_c(n_ss as u128, p, &mut st_b) == Fp2::ONE);

        // Verify 100% exact bilinearity e_N([a]P, [b]P) == e_N(P, P)^{a*b mod N}
        let mut bilin_ok = 0usize;
        for _ in 0..cfg.p2_bilinearity_checks {
            let a = 1 + rng_bilin.gen_range(n_ss - 1);
            let b = 1 + rng_bilin.gen_range(n_ss - 1);
            let ap = ss_curve.scalar_mul_affine(p_pt, a);
            let bp = ss_curve.scalar_mul_affine(p_pt, b);
            let lhs = tate_pairing_k2_c(&ss_curve, n_ss, ap, bp, &mut st_b);
            let ab = mul_mod(a, b, n_ss);
            let rhs = e_pp.pow_c(ab as u128, p, &mut st_b);
            if lhs == rhs {
                bilin_ok += 1;
            }
        }

        let k_ss = 2 + rng_tgt.gen_range(n_ss - 3);
        let q_ss = ss_curve.scalar_mul_affine(p_pt, k_ss);
        let (_, tate_ok, tate_fmul_eq, tate_ms) = solve_tate_zi_ic(
            &ss_curve,
            c2,
            n_ss,
            p_pt,
            q_ss,
            bits,
            cfg.finv_cost,
            &mut rng_tgt,
        );

        // Matched W=16 <-1>-rho (4 seeds averaged for low-variance slope) on identical supersingular instance
        let mut rho_ok = true;
        let mut rho_fmul_sum = 0.0;
        let mut rho_ms_sum = 0.0;
        for s_i in 0..4u64 {
            let res = solve_montgomery_batch_rho_w16(
                &ss_curve,
                q_ss,
                cfg.p2_rho_w,
                cfg.p2_rho_lanes,
                rng_tgt.next_u64() ^ s_i,
            );
            if !res.verified {
                rho_ok = false;
            }
            rho_fmul_sum += res.stats.fmul_eq(cfg.finv_cost) as f64;
            rho_ms_sum += res.wall_ms;
        }
        let rho_mean_fmul = rho_fmul_sum / 4.0;
        let rho_mean_ms = rho_ms_sum / 4.0;

        xs_mul.push((n_mul as f64).log2());
        ys_mul.push((mul_fmul_eq as f64).log2());
        xs_ss.push((n_ss as f64).log2());
        ys_tate.push((tate_fmul_eq as f64).log2());
        ys_rho.push(rho_mean_fmul.log2());

        rows.push(Panel2Row {
            bits,
            p,
            n_mul,
            n_ss,
            fp_add_verified: fp_add_ok,
            fp_add_fmul_search: 0,
            fp_mul_ic_verified: mul_ok,
            fp_mul_ic_fmul_eq: mul_fmul_eq,
            fp_mul_ic_wall_ms: mul_ms,
            tate_bilin_ok: bilin_ok,
            tate_bilin_total: cfg.p2_bilinearity_checks,
            tate_ic_verified: tate_ok,
            tate_ic_fmul_eq: tate_fmul_eq,
            tate_ic_wall_ms: tate_ms,
            ss_rho_verified: rho_ok,
            ss_rho_mean_fmul_eq: rho_mean_fmul,
            ss_rho_mean_wall_ms: rho_mean_ms,
        });
    }

    let bseed = cfg.stream("bootstrap_ci");
    let ols_fp_mul_ic = ols_with_bootstrap(&xs_mul, &ys_mul, cfg.bootstrap_resamples, bseed + 1);
    let ols_tate_ic = ols_with_bootstrap(&xs_ss, &ys_tate, cfg.bootstrap_resamples, bseed + 2);
    let ols_ss_rho = ols_with_bootstrap(&xs_ss, &ys_rho, cfg.bootstrap_resamples, bseed + 3);

    Panel2Result {
        fp_add_all_ok: rows.iter().all(|r| r.fp_add_verified),
        fp_mul_ic_all_ok: rows.iter().all(|r| r.fp_mul_ic_verified),
        tate_bilin_ok_total: rows.iter().map(|r| r.tate_bilin_ok).sum(),
        tate_bilin_total: rows.iter().map(|r| r.tate_bilin_total).sum(),
        tate_ic_all_ok: rows.iter().all(|r| r.tate_ic_verified),
        ss_rho_all_ok: rows.iter().all(|r| r.ss_rho_verified),
        ols_fp_mul_ic,
        ols_tate_ic,
        ols_ss_rho,
        rows,
    }
}

// ---------------------------------------------------------------------------
// Panel 3: Core Cold Prime-Field E(F_p) Tensor & Multiplicative-Complexity Audit
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub coord_parity_ok: usize,
    pub coord_parity_total: usize,
    pub affine_add_fmul_eq: u64,
    pub jac_mixed_add_fmul_eq: u64,
    pub xz_add_fmul_eq: u64,
    pub affine_scalar_mean_fmul_eq: f64,
    pub jac_scalar_mean_fmul_eq: f64,
    pub xz_scalar_mean_fmul_eq: f64,
    pub s3_sym_exact: bool,
    pub s3_contraction_ok: usize,
    pub s3_contraction_total: usize,
    pub s3_rank6_cp_ok: usize,
    pub mode_ranks: [usize; 3],
    pub slice_ranks: [usize; 3],
    pub slice_span_rank: usize,
    pub det_m2_is_2: bool,
    pub det_m1_matches_16b: bool,
    pub det_m0_matches_formula: bool,
    pub batch_b_size: usize,
    pub batch_strassen_parity_exact: bool,
    pub batch_strassen_fmul: u64,
    pub batch_direct_fmul: u64,
}

#[derive(Clone, Debug)]
pub struct Panel3SweepRow {
    pub bits: u32,
    pub mult: f64,
    pub mean_b: f64,
    pub mean_pairs: f64,
    pub mean_hits_in_b: f64,
    pub mean_expected_hits: f64,
    pub mean_density_ratio: f64,
    pub mean_work_omega_2807: f64,
    pub mean_work_omega_2000: f64,
    pub mean_floor_ratio: f64, // (B^2 + p/B)^3 / (27 p^2 / 4) >= 1.0
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub curves: Vec<Curve>,
    pub curve_rows: Vec<Panel3CurveRow>,
    pub sweep_rows: Vec<Panel3SweepRow>,
    pub total_coord_parity_ok: usize,
    pub total_coord_parity_total: usize,
    pub all_s3_sym_exact: bool,
    pub total_s3_contraction_ok: usize,
    pub total_s3_contraction_total: usize,
    pub all_mode_ranks_333: bool,
    pub all_slice_m2_rank3: bool,
    pub all_slice_m1_rank3: bool,
    pub all_slice_span_rank3: bool,
    pub all_batch_strassen_parity: bool,
    pub min_floor_ratio: f64,
    pub ols_sweep_omega_2000: OlsFit,
    pub ols_sweep_omega_2807: OlsFit,
}

pub fn build_cold_factor_base(curve: &Curve, target_size: usize) -> Vec<AffinePoint> {
    let p = curve.p;
    let mut fb = Vec::with_capacity(target_size);
    for x in 1..p {
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(
            add_mod(mul_mod(x2, x, p), mul_mod(curve.a, x, p), p),
            curve.b,
            p,
        );
        if let Some(y) = tonelli_shanks(rhs, p) {
            if y != 0 {
                let yc = if y > (p >> 1) { p - y } else { y };
                fb.push(AffinePoint::Point(x, yc));
                if fb.len() >= target_size {
                    break;
                }
            }
        }
    }
    fb
}

/// Evaluate all |B| x |B| quadratic S_3 coefficient matrices (C2, C1, C0) via Strassen-tiled
/// (|B| x 4) * (4 x |B|) multiplication of U_k = U * M_k and U^T.
pub fn eval_s3_batch_strassen(
    curve: &Curve,
    xs: &[u64],
    st: &mut FieldStats,
) -> (Vec<u64>, Vec<u64>, Vec<u64>) {
    let p = curve.p;
    let m = xs.len();
    let mut u_rows = vec![[0u64; 4]; m];
    for (i, &x) in xs.iter().enumerate() {
        u_rows[i] = [1, x, sqr_mod_c(x, p, st), 0];
    }
    let mut mats = Vec::with_capacity(3);
    for k in [2usize, 1, 0] {
        let mk = curve.tensor_s3_slice(k);
        let mut um = vec![[0u64; 4]; m];
        for i in 0..m {
            for c in 0..3 {
                let mut acc = 0u64;
                for r in 0..3 {
                    if mk[r][c] != 0 {
                        acc = add_mod(acc, mul_mod_c(u_rows[i][r], mk[r][c], p, st), p);
                    }
                }
                um[i][c] = acc;
            }
        }
        let ck = matmul_rect4_strassen(&um, &u_rows, p, st);
        mats.push(ck);
    }
    let c0 = mats.pop().unwrap();
    let c1 = mats.pop().unwrap();
    let c2 = mats.pop().unwrap();
    (c2, c1, c0)
}

pub fn run_panel3(cfg: &SeedConfig) -> Panel3Result {
    let mut rng_c = SplitMix64::new(cfg.stream("panel3_cold_curves"));
    let mut rng_coord = SplitMix64::new(cfg.stream("panel3_coord_parity"));
    let mut rng_s3 = SplitMix64::new(cfg.stream("panel3_s3_tensor"));

    let curves: Vec<Curve> = cfg
        .p34_curve_bits
        .iter()
        .map(|&b| sample_cold_prime_order_curve(b, &mut rng_c))
        .collect();

    let mut curve_rows = Vec::with_capacity(curves.len());
    // Sweep accumulators by (bits, mult_idx)
    type SweepSample = (f64, f64, f64, f64, f64, f64, f64);
    let mut sweep_map: HashMap<(u32, usize), Vec<SweepSample>> = HashMap::new();
    let mut min_floor_ratio = f64::INFINITY;

    for (c_idx, &curve) in curves.iter().enumerate() {
        let bits = cfg.p34_curve_bits[c_idx];
        let p = curve.p;

        // 3A. Coordinate multiplicative complexity & parity audit
        let mut st_aff_one = FieldStats::default();
        let p2 = curve.add_affine(curve.g, curve.g);
        let _ = curve.add_affine_c(curve.g, p2, &mut st_aff_one);
        let mut st_jac_one = FieldStats::default();
        let _ = curve.jac_add_mixed_c(curve.to_jac(p2), curve.g, &mut st_jac_one);
        let mut st_xz_one = FieldStats::default();
        let AffinePoint::Point(xg, _) = curve.g else {
            unreachable!()
        };
        let AffinePoint::Point(x2g, _) = p2 else {
            unreachable!()
        };
        let _ = curve.xz_add_c(
            crate::curve::XzPoint { x: x2g, z: 1 },
            crate::curve::XzPoint { x: xg, z: 1 },
            xg,
            &mut st_xz_one,
        );

        let mut coord_ok = 0usize;
        let mut aff_sum = 0.0;
        let mut jac_sum = 0.0;
        let mut xz_sum = 0.0;
        for _ in 0..cfg.p3_coord_scalars {
            let k = 2 + rng_coord.gen_range(curve.n - 3);
            let mut st_a = FieldStats::default();
            let pa = curve.scalar_mul_affine_c(curve.g, k, &mut st_a);
            let mut st_j = FieldStats::default();
            let pj = curve.scalar_mul_jac_c(curve.g, k, &mut st_j);
            let mut st_x = FieldStats::default();
            let x_mont = curve.scalar_mul_montgomery_x_c(curve.g, k, &mut st_x);
            if let AffinePoint::Point(xa, _) = pa {
                if pa == pj && x_mont == Some(xa) {
                    coord_ok += 1;
                }
            }
            aff_sum += st_a.fmul_eq(cfg.finv_cost) as f64;
            jac_sum += st_j.fmul_eq(cfg.finv_cost) as f64;
            xz_sum += st_x.fmul_eq(cfg.finv_cost) as f64;
        }
        let nc = cfg.p3_coord_scalars as f64;

        // 3B. Exact 3 x 3 x 3 Semaev S_3 tensor audit
        let t = curve.tensor_s3();
        let mut sym_exact = true;
        #[allow(clippy::needless_range_loop)]
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    let v = t[i][j][k];
                    if t[i][k][j] != v
                        || t[j][i][k] != v
                        || t[j][k][i] != v
                        || t[k][i][j] != v
                        || t[k][j][i] != v
                    {
                        sym_exact = false;
                    }
                }
            }
        }

        // Exact 3 x 9 mode-1, 2, 3 flattenings
        let mut f1 = vec![vec![0u64; 9]; 3];
        let mut f2 = vec![vec![0u64; 9]; 3];
        let mut f3 = vec![vec![0u64; 9]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    f1[i][j * 3 + k] = t[i][j][k];
                    f2[j][i * 3 + k] = t[i][j][k];
                    f3[k][i * 3 + j] = t[i][j][k];
                }
            }
        }
        let mode_ranks = [
            matrix_rank_fp(f1, p),
            matrix_rank_fp(f2, p),
            matrix_rank_fp(f3, p),
        ];

        let m0 = curve.tensor_s3_slice(0);
        let m1 = curve.tensor_s3_slice(1);
        let m2 = curve.tensor_s3_slice(2);
        let to_vec = |m: &[[u64; 3]; 3]| -> Vec<Vec<u64>> { m.iter().map(|r| r.to_vec()).collect() };
        let slice_ranks = [
            matrix_rank_fp(to_vec(&m0), p),
            matrix_rank_fp(to_vec(&m1), p),
            matrix_rank_fp(to_vec(&m2), p),
        ];
        // Linear independence of {M0, M1, M2} as vectors in F_p^9
        let mut span_mat = vec![vec![0u64; 9]; 3];
        for (s_idx, m) in [&m0, &m1, &m2].iter().enumerate() {
            for i in 0..3 {
                for j in 0..3 {
                    span_mat[s_idx][i * 3 + j] = m[i][j];
                }
            }
        }
        let slice_span_rank = matrix_rank_fp(span_mat, p);

        let det_m2 = det3_fp(&m2, p);
        let det_m1 = det3_fp(&m1, p);
        let det_m0 = det3_fp(&m0, p);
        let expected_det_m1 = mul_mod(16 % p, curve.b, p);
        let a3 = mul_mod(mul_mod(curve.a, curve.a, p), curve.a, p);
        let b2 = mul_mod(curve.b, curve.b, p);
        let expected_det_m0 = neg_mod(
            mul_mod(2 % p, add_mod(a3, mul_mod(8 % p, b2, p), p), p),
            p,
        );

        let mut s3_ok = 0usize;
        let mut cp6_ok = 0usize;
        for _ in 0..cfg.p3_s3_triples {
            let x1 = rng_s3.gen_range(p);
            let x2 = rng_s3.gen_range(p);
            let x3 = rng_s3.gen_range(p);
            let direct = curve.eval_s3_direct(x1, x2, x3);
            let contracted = curve.contract_tensor_s3(x1, x2, x3);
            if direct == contracted {
                s3_ok += 1;
            }
            let u = [1, x1, mul_mod(x1, x1, p)];
            let v = [1, x2, mul_mod(x2, x2, p)];
            let mut st_tmp = FieldStats::default();
            let c_dir = curve.s3_coeffs_direct_c(x1, x2, &mut st_tmp);
            let c_cp6 = curve.s3_coeffs_rank6_cp(u, v, &mut st_tmp);
            if c_dir == c_cp6 {
                cp6_ok += 1;
            }
        }

        // Batched |B| x |B| Strassen vs direct parity
        let b_batch = ((cfg.p4_s3_b_mult * (p as f64).cbrt()).ceil() as usize).max(8);
        let fb_batch = build_cold_factor_base(&curve, b_batch);
        let xs_batch: Vec<u64> = fb_batch
            .iter()
            .map(|pt| match *pt {
                AffinePoint::Point(x, _) => x,
                AffinePoint::Infinity => 0,
            })
            .collect();
        let mut st_str = FieldStats::default();
        let (sc2, sc1, sc0) = eval_s3_batch_strassen(&curve, &xs_batch, &mut st_str);
        let mut st_dir = FieldStats::default();
        let mut batch_parity = true;
        let m_len = xs_batch.len();
        for i in 0..m_len {
            for j in 0..m_len {
                let (dc2, dc1, dc0) =
                    curve.s3_coeffs_direct_c(xs_batch[i], xs_batch[j], &mut st_dir);
                if sc2[i * m_len + j] != dc2
                    || sc1[i * m_len + j] != dc1
                    || sc0[i * m_len + j] != dc0
                {
                    batch_parity = false;
                }
            }
        }

        // 3C. |B| sweep for relation density vs 1/p & omega=2.807 / omega=2.0 Omega(p^{2/3}) floor
        let p_f = p as f64;
        let max_b = ((1.5 * p_f.cbrt()).ceil() as usize).max(12);
        let fb_full = build_cold_factor_base(&curve, max_b);
        for (m_idx, &mult) in cfg.p3_sweep_mults.iter().enumerate() {
            let b_sz = ((mult * p_f.cbrt()).ceil() as usize)
                .clamp(6, fb_full.len());
            let fb_sub = &fb_full[..b_sz];
            let x_set: HashMap<u64, usize> = fb_sub
                .iter()
                .enumerate()
                .map(|(idx, pt)| {
                    let AffinePoint::Point(x, _) = *pt else {
                        unreachable!()
                    };
                    (x, idx)
                })
                .collect();
            let mut pairs = 0usize;
            let mut hits = 0usize;
            for i in 0..b_sz {
                for j in (i + 1)..b_sz {
                    pairs += 1;
                    let sum_p = curve.add_affine(fb_sub[i], fb_sub[j]);
                    let diff_p = curve.add_affine(fb_sub[i], curve.neg(fb_sub[j]));
                    if let AffinePoint::Point(xs, _) = sum_p {
                        if x_set.contains_key(&xs) {
                            hits += 1;
                        }
                    }
                    if let AffinePoint::Point(xd, _) = diff_p {
                        if x_set.contains_key(&xd) {
                            hits += 1;
                        }
                    }
                }
            }
            let b_f = b_sz as f64;
            let pairs_f = pairs as f64;
            // Each unordered pair has 2 sums P_i +/- P_j, each hitting B with prob ~ 2*B/p
            let expected_hits = pairs_f * (4.0 * b_f / p_f);
            let dens_ratio = if expected_hits > 0.0 {
                (hits as f64) / expected_hits
            } else {
                1.0
            };
            // Harvest work to get B relations at density 2*B^2/p is p/(2*B)
            // Total work under omega=2.8074 vs idealized omega=2.0
            let harvest_work = p_f / b_f;
            let work_2807 = b_f.powf(2.807_355) + harvest_work;
            let work_2000 = b_f * b_f + harvest_work;
            let floor_ratio = work_2000.powi(3) / (27.0 * p_f * p_f / 4.0);
            if floor_ratio < min_floor_ratio {
                min_floor_ratio = floor_ratio;
            }
            sweep_map.entry((bits, m_idx)).or_default().push((
                b_f,
                pairs_f,
                hits as f64,
                expected_hits,
                dens_ratio,
                work_2807,
                work_2000,
            ));
        }

        curve_rows.push(Panel3CurveRow {
            bits,
            p,
            a: curve.a,
            b: curve.b,
            n: curve.n,
            coord_parity_ok: coord_ok,
            coord_parity_total: cfg.p3_coord_scalars,
            affine_add_fmul_eq: st_aff_one.fmul_eq(cfg.finv_cost),
            jac_mixed_add_fmul_eq: st_jac_one.fmul_eq(cfg.finv_cost),
            xz_add_fmul_eq: st_xz_one.fmul_eq(cfg.finv_cost),
            affine_scalar_mean_fmul_eq: aff_sum / nc,
            jac_scalar_mean_fmul_eq: jac_sum / nc,
            xz_scalar_mean_fmul_eq: xz_sum / nc,
            s3_sym_exact: sym_exact,
            s3_contraction_ok: s3_ok,
            s3_contraction_total: cfg.p3_s3_triples,
            s3_rank6_cp_ok: cp6_ok,
            mode_ranks,
            slice_ranks,
            slice_span_rank,
            det_m2_is_2: det_m2 == (2 % p),
            det_m1_matches_16b: det_m1 == expected_det_m1,
            det_m0_matches_formula: det_m0 == expected_det_m0,
            batch_b_size: m_len,
            batch_strassen_parity_exact: batch_parity,
            batch_strassen_fmul: st_str.fmul + st_str.fsqr,
            batch_direct_fmul: st_dir.fmul + st_dir.fsqr,
        });
    }

    let mut sweep_rows = Vec::new();
    let mut xs_sw = Vec::new();
    let mut ys_w20 = Vec::new();
    let mut ys_w28 = Vec::new();
    let mut unique_bits: Vec<u32> = cfg.p34_curve_bits.clone();
    unique_bits.sort_unstable();
    unique_bits.dedup();
    for &bits in &unique_bits {
        for (m_idx, &mult) in cfg.p3_sweep_mults.iter().enumerate() {
            let entries = &sweep_map[&(bits, m_idx)];
            let k = entries.len() as f64;
            let mean_b = entries.iter().map(|e| e.0).sum::<f64>() / k;
            let mean_pairs = entries.iter().map(|e| e.1).sum::<f64>() / k;
            let mean_hits = entries.iter().map(|e| e.2).sum::<f64>() / k;
            let mean_exp = entries.iter().map(|e| e.3).sum::<f64>() / k;
            let mean_dr = entries.iter().map(|e| e.4).sum::<f64>() / k;
            let mean_w28 = entries.iter().map(|e| e.5).sum::<f64>() / k;
            let mean_w20 = entries.iter().map(|e| e.6).sum::<f64>() / k;
            let p_approx = (1u64 << bits) as f64 * 0.75;
            let floor_r = mean_w20.powi(3) / (27.0 * p_approx * p_approx / 4.0);
            if (mult - 1.0).abs() < 1e-9 {
                xs_sw.push(bits as f64);
                ys_w20.push(mean_w20.log2());
                ys_w28.push(mean_w28.log2());
            }
            sweep_rows.push(Panel3SweepRow {
                bits,
                mult,
                mean_b,
                mean_pairs,
                mean_hits_in_b: mean_hits,
                mean_expected_hits: mean_exp,
                mean_density_ratio: mean_dr,
                mean_work_omega_2807: mean_w28,
                mean_work_omega_2000: mean_w20,
                mean_floor_ratio: floor_r,
            });
        }
    }

    let bseed = cfg.stream("bootstrap_ci");
    let ols_sweep_omega_2000 = ols_with_bootstrap(&xs_sw, &ys_w20, cfg.bootstrap_resamples, bseed + 10);
    let ols_sweep_omega_2807 = ols_with_bootstrap(&xs_sw, &ys_w28, cfg.bootstrap_resamples, bseed + 11);

    Panel3Result {
        curves,
        total_coord_parity_ok: curve_rows.iter().map(|r| r.coord_parity_ok).sum(),
        total_coord_parity_total: curve_rows.iter().map(|r| r.coord_parity_total).sum(),
        all_s3_sym_exact: curve_rows.iter().all(|r| r.s3_sym_exact),
        total_s3_contraction_ok: curve_rows.iter().map(|r| r.s3_contraction_ok).sum(),
        total_s3_contraction_total: curve_rows.iter().map(|r| r.s3_contraction_total).sum(),
        all_mode_ranks_333: curve_rows.iter().all(|r| r.mode_ranks == [3, 3, 3]),
        all_slice_m2_rank3: curve_rows.iter().all(|r| r.slice_ranks[2] == 3),
        all_slice_m1_rank3: curve_rows.iter().all(|r| r.slice_ranks[1] == 3),
        all_slice_span_rank3: curve_rows.iter().all(|r| r.slice_span_rank == 3),
        all_batch_strassen_parity: curve_rows.iter().all(|r| r.batch_strassen_parity_exact),
        min_floor_ratio,
        ols_sweep_omega_2000,
        ols_sweep_omega_2807,
        curve_rows,
        sweep_rows,
    }
}

// ---------------------------------------------------------------------------
// Panel 4: End-to-End Live ECDLP Benchmarks on 28 Cold Prime-Order Curves
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct S3IcOutcome {
    pub k_rec: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub pairs_evaluated: usize,
    pub roots_verified: usize,
    pub harvest_steps: u64,
    pub rels_collected: usize,
    pub strassen_total_fmul_eq: u64,
    pub strassen_wall_ms: f64,
    pub direct_total_fmul_eq: u64,
    pub direct_wall_ms: f64,
    pub oracle_total_fmul_eq: u64,
    pub oracle_wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub mont_rho_verified: usize,
    pub mont_rho_mean_fmul_eq: f64,
    pub mont_rho_mean_wall_ms: f64,
    pub mont_rho_mean_steps: f64,
    pub aff_rho_verified: usize,
    pub aff_rho_mean_fmul_eq: f64,
    pub aff_rho_mean_wall_ms: f64,
    pub aff_rho_mean_steps: f64,
    pub s3_ic: S3IcOutcome,
}

#[derive(Clone, Debug)]
pub struct Panel4Result {
    pub rows: Vec<Panel4CurveRow>,
    pub total_solves: usize,
    pub total_verified: usize,
    pub total_s3_roots_verified: usize,
    pub mont_beats_aff_count: usize,
    pub mont_beats_strassen_s3_count: usize,
    pub mont_beats_direct_s3_count: usize,
    pub mont_beats_oracle_s3_count: usize,
    pub mont_beats_all_s3_at_16_18b: usize,
    pub total_16_18b_curves: usize,
    pub ols_mont_rho_fmul: OlsFit,
    pub ols_aff_rho_fmul: OlsFit,
    pub ols_strassen_s3_fmul: OlsFit,
    pub ols_direct_s3_fmul: OlsFit,
    pub ols_oracle_s3_fmul: OlsFit,
    pub ols_mont_rho_wall: OlsFit,
    pub ols_strassen_s3_wall: OlsFit,
}

fn run_s3_ic_matched(
    curve: &Curve,
    q: AffinePoint,
    b_mult: f64,
    inv_w: u64,
    seed: u64,
) -> S3IcOutcome {
    let p = curve.p;
    let n = curve.n;
    let mut rng = SplitMix64::new(seed);
    let fb_size = ((b_mult * (p as f64).cbrt()).ceil() as usize).max(12);
    let fb = build_cold_factor_base(curve, fb_size);
    let m = fb.len();
    let xs: Vec<u64> = fb
        .iter()
        .map(|pt| match *pt {
            AffinePoint::Point(x, _) => x,
            AffinePoint::Infinity => 0,
        })
        .collect();

    // 1A. Strassen-batched S_3 tensor evaluation
    let t_str = Instant::now();
    let mut st_str_eval = FieldStats::default();
    let (sc2, sc1, sc0) = eval_s3_batch_strassen(curve, &xs, &mut st_str_eval);
    let str_eval_ms = t_str.elapsed().as_secs_f64() * 1000.0;

    // 1B. Direct scalar S_3 evaluation (verify 100% bit-exact parity)
    let t_dir = Instant::now();
    let mut st_dir_eval = FieldStats::default();
    let mut pairs_evaluated = 0usize;
    for i in 0..m {
        for j in (i + 1)..m {
            pairs_evaluated += 1;
            let (dc2, dc1, dc0) = curve.s3_coeffs_direct_c(xs[i], xs[j], &mut st_dir_eval);
            debug_assert_eq!(sc2[i * m + j], dc2);
            debug_assert_eq!(sc1[i * m + j], dc1);
            debug_assert_eq!(sc0[i * m + j], dc0);
        }
    }
    let dir_eval_ms = t_dir.elapsed().as_secs_f64() * 1000.0;

    // 2. Cantor-Zassenhaus root extraction for all (i < j) pairs
    let t_cz = Instant::now();
    let mut st_cz = FieldStats::default();
    let mut root_map: HashMap<u64, (usize, usize)> = HashMap::with_capacity(pairs_evaluated * 2);
    let mut roots_verified = 0usize;
    for i in 0..m {
        for j in (i + 1)..m {
            let idx = i * m + j;
            let roots = solve_quadratic_cz(sc2[idx], sc1[idx], sc0[idx], p, &mut rng, &mut st_cz);
            for r in roots {
                if curve.eval_s3_direct(xs[i], xs[j], r) == 0 {
                    roots_verified += 1;
                    root_map.entry(r).or_insert((i, j));
                }
            }
        }
    }
    let cz_ms = t_cz.elapsed().as_secs_f64() * 1000.0;

    // 3. Exact relation harvest (8-lane Montgomery batch-inverted stepping so harvest is maximally fast!)
    // + Exact sparse F_N linear algebra
    let t_harv = Instant::now();
    let mut st_harv = FieldStats::default();
    let mut st_la = FieldStats::default();
    let lanes = 8usize;
    let w = 16usize;
    let mut step_pts = Vec::with_capacity(w);
    let mut step_a = Vec::with_capacity(w);
    let mut step_b = Vec::with_capacity(w);
    for _ in 0..w {
        let ua = 1 + rng.gen_range(n - 1);
        let ub = 1 + rng.gen_range(n - 1);
        step_pts.push(curve.add_affine(
            curve.scalar_mul_affine(curve.g, ua),
            curve.scalar_mul_affine(q, ub),
        ));
        step_a.push(ua);
        step_b.push(ub);
    }

    let mut cur_pts = Vec::with_capacity(lanes);
    let mut cur_a = Vec::with_capacity(lanes);
    let mut cur_b = Vec::with_capacity(lanes);
    for _ in 0..lanes {
        let a = 1 + rng.gen_range(n - 1);
        let b = 1 + rng.gen_range(n - 1);
        cur_pts.push(curve.add_affine(
            curve.scalar_mul_affine(curve.g, a),
            curve.scalar_mul_affine(q, b),
        ));
        cur_a.push(a);
        cur_b.push(b);
    }

    let mut rels: Vec<SparseRel> = Vec::with_capacity(m + 32);
    let mut harvest_steps = 0u64;
    let mut k_rec = 0u64;
    let mut verified = false;
    let salt = rng.next_u64();
    let max_ticks = (12 * p).max(20_000) / (lanes as u64);
    let min_rels_check = (m / 2).max(8);

    'harvest: for _ in 0..max_ticks {
        let mut chosen = vec![0usize; lanes];
        let mut dxs = Vec::with_capacity(lanes);
        let mut active = Vec::with_capacity(lanes);

        for lane in 0..lanes {
            let AffinePoint::Point(rx, _) = cur_pts[lane] else {
                let a = 1 + rng.gen_range(n - 1);
                let b = 1 + rng.gen_range(n - 1);
                cur_pts[lane] = curve.add_affine(
                    curve.scalar_mul_affine(curve.g, a),
                    curve.scalar_mul_affine(q, b),
                );
                cur_a[lane] = a;
                cur_b[lane] = b;
                continue;
            };
            if let Some(&(i, j)) = root_map.get(&rx) {
                let pi = fb[i];
                let pj = fb[j];
                let npi = curve.neg(pi);
                let npj = curve.neg(pj);
                let cands = [
                    (1u64, 1u64, curve.add_affine(pi, pj)),
                    (1u64, n - 1, curve.add_affine(pi, npj)),
                    (n - 1, 1u64, curve.add_affine(npi, pj)),
                    (n - 1, n - 1, curve.add_affine(npi, npj)),
                ];
                for &(si, sj, sum_pt) in &cands {
                    if sum_pt == cur_pts[lane] {
                        // si*log(Pi) + sj*log(Pj) - b*log(Q) == a (mod n)
                        rels.push(SparseRel {
                            terms: vec![(i, si), (j, sj)],
                            q_coeff: neg_mod(cur_b[lane], n),
                            rhs: cur_a[lane],
                        });
                        if rels.len() >= min_rels_check && rels.len().is_multiple_of(8) {
                            let mut st_try = FieldStats::default();
                            if let Some(k) = solve_sparse_fn_for_k(&rels, m, n, &mut st_try) {
                                if curve.scalar_mul_affine(curve.g, k) == q {
                                    st_la = st_try;
                                    k_rec = k;
                                    verified = true;
                                    break 'harvest;
                                }
                            }
                        }
                        break;
                    }
                }
            }
            let z = rx.wrapping_mul(0x9e37_79b9_7f4a_7c15).wrapping_add(salt ^ (lane as u64));
            let idx = ((z ^ (z >> 29)) as usize) % w;
            chosen[lane] = idx;
            if let AffinePoint::Point(sx, _) = step_pts[idx] {
                if rx != sx {
                    dxs.push(sub_mod(sx, rx, p));
                    active.push(lane);
                } else {
                    cur_pts[lane] = curve.add_affine_c(cur_pts[lane], step_pts[idx], &mut st_harv);
                    cur_a[lane] = add_mod(cur_a[lane], step_a[idx], n);
                    cur_b[lane] = add_mod(cur_b[lane], step_b[idx], n);
                    harvest_steps += 1;
                }
            }
        }
        if !active.is_empty() {
            if let Some(invs) = batch_inv_c(&dxs, p, &mut st_harv) {
                for (&lane, inv_dx) in active.iter().zip(invs) {
                    let idx = chosen[lane];
                    if let (AffinePoint::Point(x1, y1), AffinePoint::Point(x2, y2)) =
                        (cur_pts[lane], step_pts[idx])
                    {
                        let dy = sub_mod(y2, y1, p);
                        let lam = mul_mod_c(dy, inv_dx, p, &mut st_harv);
                        let lam_sq = sqr_mod_c(lam, p, &mut st_harv);
                        let x3 = sub_mod(sub_mod(lam_sq, x1, p), x2, p);
                        let y3 =
                            sub_mod(mul_mod_c(lam, sub_mod(x1, x3, p), p, &mut st_harv), y1, p);
                        cur_pts[lane] = AffinePoint::Point(x3, y3);
                        cur_a[lane] = add_mod(cur_a[lane], step_a[idx], n);
                        cur_b[lane] = add_mod(cur_b[lane], step_b[idx], n);
                        harvest_steps += 1;
                    }
                }
            }
        }
    }
    let harv_la_ms = t_harv.elapsed().as_secs_f64() * 1000.0;

    let cz_eq = st_cz.fmul_eq(inv_w);
    let harv_eq = st_harv.fmul_eq(inv_w);
    let la_eq = st_la.fmul_eq(inv_w);

    let strassen_total_fmul_eq = st_str_eval.fmul_eq(inv_w) + cz_eq + harv_eq + la_eq;
    let direct_total_fmul_eq = st_dir_eval.fmul_eq(inv_w) + cz_eq + harv_eq + la_eq;
    // Idealized rank-1 oracle: 1 idealized fmul per S_3 slice (3 slices/pair, 0 CZ cost!) + exact harvest + exact sparse LA
    let oracle_total_fmul_eq = (3 * pairs_evaluated as u64) + harv_eq + la_eq;

    S3IcOutcome {
        k_rec,
        verified,
        fb_size: m,
        pairs_evaluated,
        roots_verified,
        harvest_steps,
        rels_collected: rels.len(),
        strassen_total_fmul_eq,
        strassen_wall_ms: str_eval_ms + cz_ms + harv_la_ms,
        direct_total_fmul_eq,
        direct_wall_ms: dir_eval_ms + cz_ms + harv_la_ms,
        oracle_total_fmul_eq,
        oracle_wall_ms: harv_la_ms,
    }
}

pub fn run_panel4(cfg: &SeedConfig, curves: &[Curve]) -> Panel4Result {
    let mut rng_tgt = SplitMix64::new(cfg.stream("panel4_ecdlp_targets"));
    let mut rng_rho = SplitMix64::new(cfg.stream("panel4_rho_walks"));
    let mut rng_s3 = SplitMix64::new(cfg.stream("panel4_s3_ic"));

    let mut rows = Vec::with_capacity(curves.len());
    let mut xs_n = Vec::with_capacity(curves.len());
    let mut ys_mont = Vec::new();
    let mut ys_aff = Vec::new();
    let mut ys_str_s3 = Vec::new();
    let mut ys_dir_s3 = Vec::new();
    let mut ys_ora_s3 = Vec::new();
    let mut ys_mont_wall = Vec::new();
    let mut ys_str_wall = Vec::new();

    for (c_idx, &curve) in curves.iter().enumerate() {
        let bits = cfg.p34_curve_bits[c_idx];
        let primary_k = 2 + rng_tgt.gen_range(curve.n - 3);
        let primary_q = curve.scalar_mul_affine(curve.g, primary_k);

        let mut mont_ok = 0usize;
        let mut mont_fmul_sum = 0.0;
        let mut mont_ms_sum = 0.0;
        let mut mont_steps_sum = 0.0;

        let mut aff_ok = 0usize;
        let mut aff_fmul_sum = 0.0;
        let mut aff_ms_sum = 0.0;
        let mut aff_steps_sum = 0.0;

        for s_i in 0..cfg.p4_rho_seeds {
            let q_i = if s_i == 0 {
                primary_q
            } else {
                let ki = 2 + rng_tgt.gen_range(curve.n - 3);
                curve.scalar_mul_affine(curve.g, ki)
            };
            let s_seed = rng_rho.next_u64();
            let mr = solve_montgomery_batch_rho_w16(
                &curve,
                q_i,
                cfg.p4_rho_w,
                cfg.p4_rho_lanes,
                s_seed,
            );
            if mr.verified {
                mont_ok += 1;
            }
            mont_fmul_sum += mr.stats.fmul_eq(cfg.finv_cost) as f64;
            mont_ms_sum += mr.wall_ms;
            mont_steps_sum += mr.steps as f64;

            let ar = solve_affine_rho_w16(&curve, q_i, cfg.p4_rho_w, s_seed ^ 0x55aa_55aa);
            if ar.verified {
                aff_ok += 1;
            }
            aff_fmul_sum += ar.stats.fmul_eq(cfg.finv_cost) as f64;
            aff_ms_sum += ar.wall_ms;
            aff_steps_sum += ar.steps as f64;
        }
        let ns = cfg.p4_rho_seeds as f64;
        let mont_mean_f = mont_fmul_sum / ns;
        let mont_mean_ms = mont_ms_sum / ns;
        let aff_mean_f = aff_fmul_sum / ns;
        let aff_mean_ms = aff_ms_sum / ns;

        let s3_ic = run_s3_ic_matched(
            &curve,
            primary_q,
            cfg.p4_s3_b_mult,
            cfg.finv_cost,
            rng_s3.next_u64(),
        );

        xs_n.push((curve.n as f64).log2());
        ys_mont.push(mont_mean_f.log2());
        ys_aff.push(aff_mean_f.log2());
        ys_str_s3.push((s3_ic.strassen_total_fmul_eq as f64).log2());
        ys_dir_s3.push((s3_ic.direct_total_fmul_eq as f64).log2());
        ys_ora_s3.push((s3_ic.oracle_total_fmul_eq as f64).log2());
        ys_mont_wall.push(mont_mean_ms.max(1e-4).log2());
        ys_str_wall.push(s3_ic.strassen_wall_ms.max(1e-4).log2());

        rows.push(Panel4CurveRow {
            bits,
            p: curve.p,
            n: curve.n,
            mont_rho_verified: mont_ok,
            mont_rho_mean_fmul_eq: mont_mean_f,
            mont_rho_mean_wall_ms: mont_mean_ms,
            mont_rho_mean_steps: mont_steps_sum / ns,
            aff_rho_verified: aff_ok,
            aff_rho_mean_fmul_eq: aff_mean_f,
            aff_rho_mean_wall_ms: aff_mean_ms,
            aff_rho_mean_steps: aff_steps_sum / ns,
            s3_ic,
        });
    }

    let bseed = cfg.stream("bootstrap_ci");
    let ols_mont_rho_fmul =
        ols_with_bootstrap(&xs_n, &ys_mont, cfg.bootstrap_resamples, bseed + 21);
    let ols_aff_rho_fmul = ols_with_bootstrap(&xs_n, &ys_aff, cfg.bootstrap_resamples, bseed + 22);
    let ols_strassen_s3_fmul =
        ols_with_bootstrap(&xs_n, &ys_str_s3, cfg.bootstrap_resamples, bseed + 23);
    let ols_direct_s3_fmul =
        ols_with_bootstrap(&xs_n, &ys_dir_s3, cfg.bootstrap_resamples, bseed + 24);
    let ols_oracle_s3_fmul =
        ols_with_bootstrap(&xs_n, &ys_ora_s3, cfg.bootstrap_resamples, bseed + 25);
    let ols_mont_rho_wall =
        ols_with_bootstrap(&xs_n, &ys_mont_wall, cfg.bootstrap_resamples, bseed + 26);
    let ols_strassen_s3_wall =
        ols_with_bootstrap(&xs_n, &ys_str_wall, cfg.bootstrap_resamples, bseed + 27);

    let total_solves = rows.len() * (2 * cfg.p4_rho_seeds + 3);
    let total_verified: usize = rows
        .iter()
        .map(|r| r.mont_rho_verified + r.aff_rho_verified + if r.s3_ic.verified { 3 } else { 0 })
        .sum();
    let total_s3_roots_verified: usize = rows.iter().map(|r| r.s3_ic.roots_verified).sum();
    let mont_beats_aff_count = rows
        .iter()
        .filter(|r| r.mont_rho_mean_fmul_eq < r.aff_rho_mean_fmul_eq)
        .count();
    let mont_beats_strassen_s3_count = rows
        .iter()
        .filter(|r| r.mont_rho_mean_fmul_eq < r.s3_ic.strassen_total_fmul_eq as f64)
        .count();
    let mont_beats_direct_s3_count = rows
        .iter()
        .filter(|r| r.mont_rho_mean_fmul_eq < r.s3_ic.direct_total_fmul_eq as f64)
        .count();
    let mont_beats_oracle_s3_count = rows
        .iter()
        .filter(|r| r.mont_rho_mean_fmul_eq < r.s3_ic.oracle_total_fmul_eq as f64)
        .count();
    let total_16_18b_curves = rows.iter().filter(|r| r.bits >= 16).count();
    let mont_beats_all_s3_at_16_18b = rows
        .iter()
        .filter(|r| {
            r.bits >= 16
                && r.mont_rho_mean_fmul_eq < r.s3_ic.strassen_total_fmul_eq as f64
                && r.mont_rho_mean_fmul_eq < r.s3_ic.direct_total_fmul_eq as f64
                && r.mont_rho_mean_fmul_eq < r.s3_ic.oracle_total_fmul_eq as f64
        })
        .count();

    Panel4Result {
        rows,
        total_solves,
        total_verified,
        total_s3_roots_verified,
        mont_beats_aff_count,
        mont_beats_strassen_s3_count,
        mont_beats_direct_s3_count,
        mont_beats_oracle_s3_count,
        mont_beats_all_s3_at_16_18b,
        total_16_18b_curves,
        ols_mont_rho_fmul,
        ols_aff_rho_fmul,
        ols_strassen_s3_fmul,
        ols_direct_s3_fmul,
        ols_oracle_s3_fmul,
        ols_mont_rho_wall,
        ols_strassen_s3_wall,
    }
}

// ---------------------------------------------------------------------------
// JSON Serialization
// ---------------------------------------------------------------------------

pub fn serialize_results_json(
    cfg: &SeedConfig,
    p1: &Panel1Result,
    p2: &Panel2Result,
    p3: &Panel3Result,
    p4: &Panel4Result,
    total_wall_s: f64,
) -> String {
    let mut s = String::with_capacity(64 * 1024);
    s.push_str("{\n");
    s.push_str(&format!("  \"study_id\": \"{}\",\n", cfg.study_id));
    s.push_str(&format!("  \"total_wall_s\": {:.6},\n", total_wall_s));

    // Panel 1
    s.push_str("  \"panel1\": {\n");
    s.push_str(&format!("    \"primes\": {:?},\n", p1.primes));
    s.push_str(&format!(
        "    \"strassen2x2_tensor_ok\": {}, \"strassen2x2_tensor_total\": {},\n",
        p1.strassen2x2_tensor_ok, p1.strassen2x2_tensor_total
    ));
    s.push_str(&format!(
        "    \"strassen2x2_pairs_ok\": {}, \"strassen2x2_pairs_total\": {},\n",
        p1.strassen2x2_pairs_ok, p1.strassen2x2_pairs_total
    ));
    s.push_str(&format!(
        "    \"fp2_tensor_ok\": {}, \"fp2_tensor_total\": {}, \"fp2_pairs_ok\": {}, \"fp2_pairs_total\": {},\n",
        p1.fp2_tensor_ok, p1.fp2_tensor_total, p1.fp2_pairs_ok, p1.fp2_pairs_total
    ));
    s.push_str(&format!(
        "    \"fp3_tensor_ok\": {}, \"fp3_tensor_total\": {}, \"fp3_pairs_ok\": {}, \"fp3_pairs_total\": {},\n",
        p1.fp3_tensor_ok, p1.fp3_tensor_total, p1.fp3_pairs_ok, p1.fp3_pairs_total
    ));
    s.push_str("    \"strassen_recursive\": [\n");
    for (i, r) in p1.strassen_rec_rows.iter().enumerate() {
        let comma = if i + 1 < p1.strassen_rec_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"n\":{},\"strassen_fmul\":{},\"schoolbook_fmul\":{},\"ratio\":{:.6},\"n_pow_28074\":{:.2},\"parity_exact\":{}}}{}\n",
            r.n, r.strassen_fmul, r.schoolbook_fmul, r.ratio, r.n_pow_28074, r.parity_exact, comma
        ));
    }
    s.push_str("    ],\n    \"chudnovsky\": [\n");
    for (i, r) in p1.chudnovsky_rows.iter().enumerate() {
        let comma = if i + 1 < p1.chudnovsky_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"degree\":{},\"rank\":{},\"schoolbook_rank\":{},\"ratio\":{:.6},\"tensor_entries_verified\":{},\"tensor_entries_total\":{},\"pairs_verified\":{},\"pairs_total\":{},\"curve_points_verified\":{}}}{}\n",
            r.degree, r.rank, r.schoolbook_rank, r.ratio, r.tensor_entries_verified, r.tensor_entries_total, r.pairs_verified, r.pairs_total, r.curve_points_verified, comma
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 2
    s.push_str("  \"panel2\": {\n");
    s.push_str(&format!(
        "    \"fp_add_all_ok\": {}, \"fp_mul_ic_all_ok\": {}, \"tate_bilin_ok_total\": {}, \"tate_bilin_total\": {}, \"tate_ic_all_ok\": {}, \"ss_rho_all_ok\": {},\n",
        p2.fp_add_all_ok, p2.fp_mul_ic_all_ok, p2.tate_bilin_ok_total, p2.tate_bilin_total, p2.tate_ic_all_ok, p2.ss_rho_all_ok
    ));
    s.push_str(&format!("    \"ols_fp_mul_ic\": {},\n", ols_json(&p2.ols_fp_mul_ic)));
    s.push_str(&format!("    \"ols_tate_ic\": {},\n", ols_json(&p2.ols_tate_ic)));
    s.push_str(&format!("    \"ols_ss_rho\": {},\n", ols_json(&p2.ols_ss_rho)));
    s.push_str("    \"rows\": [\n");
    for (i, r) in p2.rows.iter().enumerate() {
        let comma = if i + 1 < p2.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\":{},\"p\":{},\"n_mul\":{},\"n_ss\":{},\"fp_add_ok\":{},\"fp_add_fmul\":{},\"fp_mul_ic_ok\":{},\"fp_mul_ic_fmul_eq\":{},\"fp_mul_ic_ms\":{:.4},\"tate_bilin_ok\":{},\"tate_bilin_total\":{},\"tate_ic_ok\":{},\"tate_ic_fmul_eq\":{},\"tate_ic_ms\":{:.4},\"ss_rho_ok\":{},\"ss_rho_mean_fmul_eq\":{:.2},\"ss_rho_mean_ms\":{:.4}}}{}\n",
            r.bits, r.p, r.n_mul, r.n_ss, r.fp_add_verified, r.fp_add_fmul_search, r.fp_mul_ic_verified, r.fp_mul_ic_fmul_eq, r.fp_mul_ic_wall_ms, r.tate_bilin_ok, r.tate_bilin_total, r.tate_ic_verified, r.tate_ic_fmul_eq, r.tate_ic_wall_ms, r.ss_rho_verified, r.ss_rho_mean_fmul_eq, r.ss_rho_mean_wall_ms, comma
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 3
    s.push_str("  \"panel3\": {\n");
    s.push_str(&format!(
        "    \"total_curves\": {}, \"total_coord_parity_ok\": {}, \"total_coord_parity_total\": {},\n",
        p3.curve_rows.len(), p3.total_coord_parity_ok, p3.total_coord_parity_total
    ));
    s.push_str(&format!(
        "    \"all_s3_sym_exact\": {}, \"total_s3_contraction_ok\": {}, \"total_s3_contraction_total\": {},\n",
        p3.all_s3_sym_exact, p3.total_s3_contraction_ok, p3.total_s3_contraction_total
    ));
    s.push_str(&format!(
        "    \"all_mode_ranks_333\": {}, \"all_slice_m2_rank3\": {}, \"all_slice_m1_rank3\": {}, \"all_slice_span_rank3\": {}, \"all_batch_strassen_parity\": {},\n",
        p3.all_mode_ranks_333, p3.all_slice_m2_rank3, p3.all_slice_m1_rank3, p3.all_slice_span_rank3, p3.all_batch_strassen_parity
    ));
    s.push_str(&format!("    \"min_floor_ratio\": {:.6},\n", p3.min_floor_ratio));
    s.push_str(&format!("    \"ols_sweep_omega_2000\": {},\n", ols_json(&p3.ols_sweep_omega_2000)));
    s.push_str(&format!("    \"ols_sweep_omega_2807\": {},\n", ols_json(&p3.ols_sweep_omega_2807)));
    s.push_str("    \"curve_rows\": [\n");
    for (i, r) in p3.curve_rows.iter().enumerate() {
        let comma = if i + 1 < p3.curve_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"n\":{},\"coord_ok\":{},\"coord_tot\":{},\"aff_add_eq\":{},\"jac_add_eq\":{},\"xz_add_eq\":{},\"aff_smul_eq\":{:.2},\"jac_smul_eq\":{:.2},\"xz_smul_eq\":{:.2},\"s3_sym\":{},\"s3_ok\":{},\"cp6_ok\":{},\"mode_ranks\":{:?},\"slice_ranks\":{:?},\"span_rank\":{},\"det_m2_ok\":{},\"det_m1_ok\":{},\"det_m0_ok\":{},\"batch_b\":{},\"batch_parity\":{},\"batch_str_fmul\":{},\"batch_dir_fmul\":{}}}{}\n",
            r.bits, r.p, r.a, r.b, r.n, r.coord_parity_ok, r.coord_parity_total, r.affine_add_fmul_eq, r.jac_mixed_add_fmul_eq, r.xz_add_fmul_eq, r.affine_scalar_mean_fmul_eq, r.jac_scalar_mean_fmul_eq, r.xz_scalar_mean_fmul_eq, r.s3_sym_exact, r.s3_contraction_ok, r.s3_rank6_cp_ok, r.mode_ranks, r.slice_ranks, r.slice_span_rank, r.det_m2_is_2, r.det_m1_matches_16b, r.det_m0_matches_formula, r.batch_b_size, r.batch_strassen_parity_exact, r.batch_strassen_fmul, r.batch_direct_fmul, comma
        ));
    }
    s.push_str("    ],\n    \"sweep_rows\": [\n");
    for (i, r) in p3.sweep_rows.iter().enumerate() {
        let comma = if i + 1 < p3.sweep_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\":{},\"mult\":{:.2},\"mean_b\":{:.2},\"mean_pairs\":{:.2},\"mean_hits\":{:.3},\"mean_exp_hits\":{:.3},\"density_ratio\":{:.4},\"work_2807\":{:.2},\"work_2000\":{:.2},\"floor_ratio\":{:.4}}}{}\n",
            r.bits, r.mult, r.mean_b, r.mean_pairs, r.mean_hits_in_b, r.mean_expected_hits, r.mean_density_ratio, r.mean_work_omega_2807, r.mean_work_omega_2000, r.mean_floor_ratio, comma
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 4
    let r18: Vec<&Panel4CurveRow> = p4.rows.iter().filter(|r| r.bits == 18).collect();
    let mean18_mont = r18.iter().map(|r| r.mont_rho_mean_fmul_eq).sum::<f64>() / r18.len() as f64;
    let mean18_aff = r18.iter().map(|r| r.aff_rho_mean_fmul_eq).sum::<f64>() / r18.len() as f64;
    let mean18_str = r18.iter().map(|r| r.s3_ic.strassen_total_fmul_eq as f64).sum::<f64>() / r18.len() as f64;
    let mean18_dir = r18.iter().map(|r| r.s3_ic.direct_total_fmul_eq as f64).sum::<f64>() / r18.len() as f64;
    let mean18_ora = r18.iter().map(|r| r.s3_ic.oracle_total_fmul_eq as f64).sum::<f64>() / r18.len() as f64;

    s.push_str("  \"panel4\": {\n");
    s.push_str(&format!(
        "    \"total_solves\": {}, \"total_verified\": {}, \"total_s3_roots_verified\": {},\n",
        p4.total_solves, p4.total_verified, p4.total_s3_roots_verified
    ));
    s.push_str(&format!(
        "    \"mont_beats_aff_count\": {}, \"mont_beats_strassen_s3_count\": {}, \"mont_beats_direct_s3_count\": {}, \"mont_beats_oracle_s3_count\": {}, \"mont_beats_all_s3_at_16_18b\": {}, \"total_16_18b_curves\": {},\n",
        p4.mont_beats_aff_count, p4.mont_beats_strassen_s3_count, p4.mont_beats_direct_s3_count, p4.mont_beats_oracle_s3_count, p4.mont_beats_all_s3_at_16_18b, p4.total_16_18b_curves
    ));
    s.push_str(&format!(
        "    \"bits18_mean_fmul_eq\": {{\"mont_rho\":{:.2},\"aff_rho\":{:.2},\"strassen_s3_ic\":{:.2},\"direct_s3_ic\":{:.2},\"oracle_s3_ic\":{:.2},\"aff_over_mont\":{:.4},\"strassen_over_mont\":{:.4},\"direct_over_mont\":{:.4},\"oracle_over_mont\":{:.4}}},\n",
        mean18_mont, mean18_aff, mean18_str, mean18_dir, mean18_ora,
        mean18_aff / mean18_mont, mean18_str / mean18_mont, mean18_dir / mean18_mont, mean18_ora / mean18_mont
    ));
    s.push_str(&format!("    \"ols_mont_rho_fmul\": {},\n", ols_json(&p4.ols_mont_rho_fmul)));
    s.push_str(&format!("    \"ols_aff_rho_fmul\": {},\n", ols_json(&p4.ols_aff_rho_fmul)));
    s.push_str(&format!("    \"ols_strassen_s3_fmul\": {},\n", ols_json(&p4.ols_strassen_s3_fmul)));
    s.push_str(&format!("    \"ols_direct_s3_fmul\": {},\n", ols_json(&p4.ols_direct_s3_fmul)));
    s.push_str(&format!("    \"ols_oracle_s3_fmul\": {},\n", ols_json(&p4.ols_oracle_s3_fmul)));
    s.push_str(&format!("    \"ols_mont_rho_wall\": {},\n", ols_json(&p4.ols_mont_rho_wall)));
    s.push_str(&format!("    \"ols_strassen_s3_wall\": {},\n", ols_json(&p4.ols_strassen_s3_wall)));
    s.push_str("    \"rows\": [\n");
    for (i, r) in p4.rows.iter().enumerate() {
        let comma = if i + 1 < p4.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\":{},\"p\":{},\"n\":{},\"mont_ok\":{},\"mont_fmul_eq\":{:.2},\"mont_ms\":{:.4},\"mont_steps\":{:.2},\"aff_ok\":{},\"aff_fmul_eq\":{:.2},\"aff_ms\":{:.4},\"aff_steps\":{:.2},\"s3_ok\":{},\"s3_fb\":{},\"s3_pairs\":{},\"s3_roots\":{},\"s3_harv_steps\":{},\"s3_rels\":{},\"strassen_s3_fmul_eq\":{},\"strassen_s3_ms\":{:.4},\"direct_s3_fmul_eq\":{},\"direct_s3_ms\":{:.4},\"oracle_s3_fmul_eq\":{},\"oracle_s3_ms\":{:.4}}}{}\n",
            r.bits, r.p, r.n, r.mont_rho_verified, r.mont_rho_mean_fmul_eq, r.mont_rho_mean_wall_ms, r.mont_rho_mean_steps,
            r.aff_rho_verified, r.aff_rho_mean_fmul_eq, r.aff_rho_mean_wall_ms, r.aff_rho_mean_steps,
            r.s3_ic.verified, r.s3_ic.fb_size, r.s3_ic.pairs_evaluated, r.s3_ic.roots_verified, r.s3_ic.harvest_steps, r.s3_ic.rels_collected,
            r.s3_ic.strassen_total_fmul_eq, r.s3_ic.strassen_wall_ms,
            r.s3_ic.direct_total_fmul_eq, r.s3_ic.direct_wall_ms,
            r.s3_ic.oracle_total_fmul_eq, r.s3_ic.oracle_wall_ms, comma
        ));
    }
    s.push_str("    ]\n  }\n}\n");
    s
}
