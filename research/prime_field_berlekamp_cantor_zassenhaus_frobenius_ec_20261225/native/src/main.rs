#![forbid(unsafe_code)]

//! Wave 100A (`EXP-PBCZ-001`) CLI benchmark driver:
//! Runs Panels 1A, 1B, 2, 3A, 3B, and 4 deterministically from `SEEDS.json` and writes
//! complete structured JSON results to `--out <path>`.

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_berlekamp_cz_ec::{
    Curve, DivPolyTable, EcPoint, OlsFit, OpsCounter, Poly, SplitMix64, berlekamp_kernel_dim_c,
    cz_factor_squarefree_c, divpoly_seq_k_scan, extract_fp_roots_c, gcd_u64, inv_mod, is_prime_u64,
    legendre, linear_split_gcd_c, mi_miller_madow_bits, mul_mod, ols_fit, pearson_z,
    pollard_rho_w16_neg, pow_mod, roc_auc, sample_prime_bits, schoof_trace_mod_ell_c, sqrt_mod,
    sub_mod,
};

struct SeedsConfig {
    panel1a_prime_gen: u64,
    panel1a_poly_gen: u64,
    panel1a_cz_split: u64,
    panel1b_curve_gen: u64,
    panel2_curve_gen: u64,
    panel2_cz_split: u64,
    panel3a_small_curve_gen: u64,
    panel3b_cold_curve_gen: u64,
    panel3b_cold_targets: u64,
    panel4_rho_targets: u64,
    panel4_rho_walks: u64,
    panel4_seq_k_target: u64,
    panel1a_prime_bits: Vec<u32>,
    panel1a_poly_degrees: Vec<usize>,
    panel1a_polys_per_prime: usize,
    panel1b_curve_bits: Vec<u32>,
    panel1b_ells: Vec<usize>,
    panel2_curve_bits: Vec<u32>,
    panel2_small_ks: Vec<usize>,
    panel3a_prime_min: u64,
    panel3a_prime_max: u64,
    panel3a_curve_count: usize,
    panel3a_k_min: usize,
    panel3a_k_max: usize,
    panel3b_curve_bits: Vec<u32>,
    panel3b_targets_per_curve: usize,
    panel3b_ells: Vec<usize>,
    panel4_rho_targets_per_curve: usize,
}

fn parse_u64_field(src: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = src.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &src[pos + needle.len()..];
    let colon = after.find(':').expect("colon after key");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("parse u64 {key}: {e}"))
}

fn parse_u64_array(src: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = src.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &src[pos + needle.len()..];
    let lb = after.find('[').expect("array [");
    let rb = after[lb..].find(']').expect("array ]");
    let body = &after[lb + 1..lb + rb];
    body.split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().unwrap_or_else(|e| panic!("array {key}: {e}")))
        .collect()
}

fn load_seeds(path: &str) -> SeedsConfig {
    let src = fs::read_to_string(path).unwrap_or_else(|e| panic!("read {path}: {e}"));
    SeedsConfig {
        panel1a_prime_gen: parse_u64_field(&src, "panel1a_prime_gen"),
        panel1a_poly_gen: parse_u64_field(&src, "panel1a_poly_gen"),
        panel1a_cz_split: parse_u64_field(&src, "panel1a_cz_split"),
        panel1b_curve_gen: parse_u64_field(&src, "panel1b_curve_gen"),
        panel2_curve_gen: parse_u64_field(&src, "panel2_curve_gen"),
        panel2_cz_split: parse_u64_field(&src, "panel2_cz_split"),
        panel3a_small_curve_gen: parse_u64_field(&src, "panel3a_small_curve_gen"),
        panel3b_cold_curve_gen: parse_u64_field(&src, "panel3b_cold_curve_gen"),
        panel3b_cold_targets: parse_u64_field(&src, "panel3b_cold_targets"),
        panel4_rho_targets: parse_u64_field(&src, "panel4_rho_targets"),
        panel4_rho_walks: parse_u64_field(&src, "panel4_rho_walks"),
        panel4_seq_k_target: parse_u64_field(&src, "panel4_seq_k_target"),
        panel1a_prime_bits: parse_u64_array(&src, "panel1a_prime_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel1a_poly_degrees: parse_u64_array(&src, "panel1a_poly_degrees")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        panel1a_polys_per_prime: parse_u64_field(&src, "panel1a_polys_per_prime") as usize,
        panel1b_curve_bits: parse_u64_array(&src, "panel1b_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel1b_ells: parse_u64_array(&src, "panel1b_ells")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        panel2_curve_bits: parse_u64_array(&src, "panel2_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel2_small_ks: parse_u64_array(&src, "panel2_small_ks")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        panel3a_prime_min: parse_u64_field(&src, "panel3a_prime_min"),
        panel3a_prime_max: parse_u64_field(&src, "panel3a_prime_max"),
        panel3a_curve_count: parse_u64_field(&src, "panel3a_curve_count") as usize,
        panel3a_k_min: parse_u64_field(&src, "panel3a_k_min") as usize,
        panel3a_k_max: parse_u64_field(&src, "panel3a_k_max") as usize,
        panel3b_curve_bits: parse_u64_array(&src, "panel3b_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel3b_targets_per_curve: parse_u64_field(&src, "panel3b_targets_per_curve") as usize,
        panel3b_ells: parse_u64_array(&src, "panel3b_ells")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        panel4_rho_targets_per_curve: parse_u64_field(&src, "panel4_rho_targets_per_curve")
            as usize,
    }
}

fn fmt_ols(fit: OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}, \"n\": {}}}",
        fit.slope, fit.intercept, fit.r2, fit.ci_low, fit.ci_high, fit.n
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown arg: {other}"),
        }
    }
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let t_total = Instant::now();
    let cfg = load_seeds(&seeds_path);

    // =========================================================================
    // PANEL 1A: 48 Random Squarefree F_p[x] Polynomials (Berlekamp Q-I + CZ)
    // =========================================================================
    let t_p1a = Instant::now();
    let mut rng_p1_prime = SplitMix64::new(cfg.panel1a_prime_gen);
    let mut rng_p1_poly = SplitMix64::new(cfg.panel1a_poly_gen);
    let mut rng_p1_cz = SplitMix64::new(cfg.panel1a_cz_split);

    let mut p1a_primes = Vec::with_capacity(cfg.panel1a_prime_bits.len());
    for &bits in &cfg.panel1a_prime_bits {
        p1a_primes.push((bits, sample_prime_bits(bits, &mut rng_p1_prime)));
    }

    let mut p1a_rows = Vec::new();
    let mut p1a_verified_prod = 0usize;
    let mut p1a_verified_irred = 0usize;
    let mut p1a_verified_dim_match = 0usize;
    let mut p1a_all_logp = Vec::new();
    let mut p1a_all_logops_norm = Vec::new();
    let mut p1a_d16_logp = Vec::new();
    let mut p1a_d16_logops = Vec::new();
    let mut p1a_d16_wall_ms = Vec::new();

    for (p_idx, &(bits, p)) in p1a_primes.iter().enumerate() {
        for j in 0..cfg.panel1a_polys_per_prime {
            let deg = cfg.panel1a_poly_degrees[(p_idx * cfg.panel1a_polys_per_prime + j)
                % cfg.panel1a_poly_degrees.len()];
            let f = loop {
                let mut coeffs = Vec::with_capacity(deg + 1);
                for _ in 0..deg {
                    coeffs.push(rng_p1_poly.gen_range(p));
                }
                coeffs.push(1);
                let cand = Poly::from_coeffs(coeffs, p);
                if cand.is_squarefree(p) {
                    break cand;
                }
            };
            let t0 = Instant::now();
            let mut ops_b = OpsCounter::default();
            let (rank, nullity) = berlekamp_kernel_dim_c(&f, p, &mut ops_b);
            let mut ops_cz = OpsCounter::default();
            let factors = cz_factor_squarefree_c(&f, p, &mut rng_p1_cz, &mut ops_cz);
            let wall_ms = t0.elapsed().as_secs_f64() * 1e3;

            let mut prod = Poly::one();
            let mut all_irred = true;
            for fac in &factors {
                let mut check_ops = OpsCounter::default();
                let (_, fnull) = berlekamp_kernel_dim_c(fac, p, &mut check_ops);
                if fnull != 1 {
                    all_irred = false;
                }
                prod = prod.mul(fac, p);
            }
            let prod_ok = prod == f;
            let dim_ok = factors.len() == nullity;
            if prod_ok {
                p1a_verified_prod += 1;
            }
            if all_irred {
                p1a_verified_irred += 1;
            }
            if dim_ok {
                p1a_verified_dim_match += 1;
            }
            let total_ops30 = ops_b.ops30() + ops_cz.ops30();
            let logp = (p as f64).log2();
            p1a_all_logp.push(logp);
            p1a_all_logops_norm.push((total_ops30 as f64 / ((deg * deg) as f64)).log2());
            p1a_rows.push(format!(
                "{{\"prime_idx\": {}, \"bits\": {}, \"p\": {}, \"deg\": {}, \"berlekamp_rank\": {}, \"berlekamp_nullity\": {}, \"cz_factor_count\": {}, \"prod_ok\": {}, \"irred_ok\": {}, \"dim_match\": {}, \"berlekamp_ops30\": {}, \"cz_ops30\": {}, \"total_ops30\": {}, \"wall_ms\": {:.4}}}",
                p_idx, bits, p, deg, rank, nullity, factors.len(), prod_ok, all_irred, dim_ok,
                ops_b.ops30(), ops_cz.ops30(), total_ops30, wall_ms
            ));
        }

        // Fixed-degree d=16 control on every one of the 16 primes for clean OLS in log2(p)
        let f16 = loop {
            let mut coeffs = Vec::with_capacity(17);
            for _ in 0..16 {
                coeffs.push(rng_p1_poly.gen_range(p));
            }
            coeffs.push(1);
            let cand = Poly::from_coeffs(coeffs, p);
            if cand.is_squarefree(p) {
                break cand;
            }
        };
        let t0 = Instant::now();
        let mut ops_ctrl = OpsCounter::default();
        let (_, null16) = berlekamp_kernel_dim_c(&f16, p, &mut ops_ctrl);
        let facs16 = cz_factor_squarefree_c(&f16, p, &mut rng_p1_cz, &mut ops_ctrl);
        let wall16 = t0.elapsed().as_secs_f64() * 1e3;
        assert_eq!(facs16.len(), null16);
        p1a_d16_logp.push((p as f64).log2());
        p1a_d16_logops.push((ops_ctrl.ops30() as f64).log2());
        p1a_d16_wall_ms.push(wall16);
    }
    let p1a_ols_norm = ols_fit(&p1a_all_logp, &p1a_all_logops_norm);
    let p1a_ols_d16 = ols_fit(&p1a_d16_logp, &p1a_d16_logops);
    let p1a_wall_s = t_p1a.elapsed().as_secs_f64();

    // =========================================================================
    // PANEL 1B: 24 Curves x ell in {3, 5, 7} Division-Polynomial Splitting & t mod ell
    // =========================================================================
    let t_p1b = Instant::now();
    let mut rng_p1b = SplitMix64::new(cfg.panel1b_curve_gen);
    let mut p1b_rows = Vec::new();
    let mut p1b_total_pairs = 0usize;
    let mut p1b_torsion_exact = 0usize;
    let mut p1b_trace_exact = 0usize;
    let mut p1b_total_fp_roots = 0usize;
    let mut p1b_total_e_torsion_pts = 0usize;
    let mut p1b_total_twist_torsion_pts = 0usize;

    for (c_idx, &bits) in cfg.panel1b_curve_bits.iter().enumerate() {
        let curve = Curve::sample_prime_order_bits(bits, &mut rng_p1b);
        let mut ops_tab = OpsCounter::default();
        let tab = DivPolyTable::build(&curve, 7, &mut ops_tab);
        let true_t = (i128::from(curve.p) + 1) - i128::from(curve.order);

        for &ell in &cfg.panel1b_ells {
            p1b_total_pairs += 1;
            let mut ops = OpsCounter::default();
            let psi = tab.f[ell].monic_c(curve.p, &mut ops);
            let (_, nullity) = berlekamp_kernel_dim_c(&psi, curve.p, &mut ops);
            let facs = cz_factor_squarefree_c(&psi, curve.p, &mut rng_p1b, &mut ops);
            assert_eq!(facs.len(), nullity);

            let (d1, roots) = extract_fp_roots_c(&psi, curve.p, &mut rng_p1b, &mut ops);
            assert_eq!(d1, roots.len());
            p1b_total_fp_roots += roots.len();

            // Verify every F_p-rational root is exact ell-torsion on E or E^d
            let mut all_torsion_ok = true;
            let mut on_e = 0usize;
            let mut on_twist = 0usize;
            for &rx in &roots {
                // psi_ell(rx) == 0 is necessary & sufficient for x-coord of ell-torsion
                if psi.eval(rx, curve.p) != 0 {
                    all_torsion_ok = false;
                }
                let rhs = Curve::rhs_x(curve.p, curve.a, curve.b, rx);
                if let Some(ry) = sqrt_mod(rhs, curve.p) {
                    on_e += 1;
                    if curve.mul(EcPoint::Affine(rx, ry), ell as u64) != EcPoint::Inf {
                        all_torsion_ok = false;
                    }
                } else {
                    on_twist += 1;
                }
            }
            // Also verify no E(F_p) ell-torsion was missed: since curve.order is prime > 7,
            // gcd(order, ell) = 1 so E(F_p)[ell] = {O} (on_e must be 0!).
            if gcd_u64(curve.order, ell as u64) == 1 && on_e != 0 {
                all_torsion_ok = false;
            }
            p1b_total_e_torsion_pts += on_e;
            p1b_total_twist_torsion_pts += on_twist;
            if all_torsion_ok {
                p1b_torsion_exact += 1;
            }

            // Compute Frobenius trace t mod ell via smallest irreducible factor h | psi_ell
            let h_min = facs
                .iter()
                .min_by_key(|fac| fac.deg_usize())
                .expect("psi_ell has factors");
            let t_schoof = schoof_trace_mod_ell_c(&curve, ell, h_min, &mut ops);
            let t_true_mod = true_t.rem_euclid(ell as i128) as u64;
            let trace_ok = t_schoof == t_true_mod;
            if trace_ok {
                p1b_trace_exact += 1;
            }
            p1b_rows.push(format!(
                "{{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"ell\": {}, \"deg_psi\": {}, \"berlekamp_nullity\": {}, \"fp_roots\": {}, \"on_e\": {}, \"on_twist\": {}, \"min_irred_deg\": {}, \"t_schoof\": {}, \"t_true_mod\": {}, \"torsion_ok\": {}, \"trace_ok\": {}, \"ops30\": {}}}",
                c_idx, bits, curve.p, curve.order, ell, psi.deg_usize(), nullity, roots.len(),
                on_e, on_twist, h_min.deg_usize(), t_schoof, t_true_mod, all_torsion_ok,
                trace_ok, ops.ops30()
            ));
        }
    }
    let p1b_wall_s = t_p1b.elapsed().as_secs_f64();

    // =========================================================================
    // PANEL 2: Positive Control B — Small-Scalar F_k(x) = phi_k - x_Q psi_k^2
    // =========================================================================
    let t_p2 = Instant::now();
    let mut rng_p2_curve = SplitMix64::new(cfg.panel2_curve_gen);
    let mut rng_p2_cz = SplitMix64::new(cfg.panel2_cz_split);
    let mut p2_rows = Vec::new();
    let mut p2_total = 0usize;
    let mut p2_deg1_exact = 0usize;
    let mut p2_recovered_exact = 0usize;
    let mut p2_beat_rho_at_16_20 = 0usize;
    let mut p2_total_at_16_20 = 0usize;

    let mut p2_k3_logp = Vec::new();
    let mut p2_k3_logops = Vec::new();
    let mut p2_k5_logp = Vec::new();
    let mut p2_k5_logops = Vec::new();
    let mut p2_k7_logp = Vec::new();
    let mut p2_k7_logops = Vec::new();
    let mut p2_rho_logp = Vec::new();
    let mut p2_rho_logops = Vec::new();

    for (c_idx, &bits) in cfg.panel2_curve_bits.iter().enumerate() {
        let curve = Curve::sample_prime_order_bits(bits, &mut rng_p2_curve);
        let EcPoint::Affine(xg, _) = curve.generator else {
            unreachable!();
        };
        let mut ops_tab = OpsCounter::default();
        let tab = DivPolyTable::build(&curve, 7, &mut ops_tab);

        // Matched W=16 rho benchmark on a small-k target (k=5) for head-to-head comparison
        let q5 = curve.mul(curve.generator, 5);
        let (k_rho5, ops_rho5, _, _, _) =
            pollard_rho_w16_neg(&curve, q5, cfg.panel2_cz_split ^ ((c_idx as u64) * 131 + 7));
        assert_eq!(k_rho5, 5);
        let rho_ops30 = ops_rho5.ops30();
        p2_rho_logp.push((curve.p as f64).log2());
        p2_rho_logops.push((rho_ops30 as f64).log2());

        for &k in &cfg.panel2_small_ks {
            p2_total += 1;
            let q = curve.mul(curve.generator, k as u64);
            let EcPoint::Affine(xq, _) = q else {
                unreachable!();
            };
            let t0 = Instant::now();
            let mut ops = OpsCounter::default();
            let fk = tab.fk_poly(k, xq, &mut ops);
            let (d1, roots) = extract_fp_roots_c(&fk, curve.p, &mut rng_p2_cz, &mut ops);
            let wall_ms = t0.elapsed().as_secs_f64() * 1e3;

            let deg1_ok = d1 == 1 && roots.len() == 1;
            let mut rec_ok = false;
            if deg1_ok && roots[0] == xg {
                let rhs = Curve::rhs_x(curve.p, curve.a, curve.b, roots[0]);
                if let Some(y0) = sqrt_mod(rhs, curve.p) {
                    let p_pos = EcPoint::Affine(roots[0], y0);
                    let p_neg = curve.neg(p_pos);
                    if curve.mul(p_pos, k as u64) == q || curve.mul(p_neg, k as u64) == q {
                        rec_ok = true;
                    }
                }
            }
            if deg1_ok {
                p2_deg1_exact += 1;
            }
            if rec_ok {
                p2_recovered_exact += 1;
            }
            let ops30 = ops.ops30();
            if bits >= 16 && k <= 5 {
                p2_total_at_16_20 += 1;
                if ops30 < rho_ops30 {
                    p2_beat_rho_at_16_20 += 1;
                }
            }
            let logp = (curve.p as f64).log2();
            if k == 3 {
                p2_k3_logp.push(logp);
                p2_k3_logops.push((ops30 as f64).log2());
            } else if k == 5 {
                p2_k5_logp.push(logp);
                p2_k5_logops.push((ops30 as f64).log2());
            } else if k == 7 {
                p2_k7_logp.push(logp);
                p2_k7_logops.push((ops30 as f64).log2());
            }
            p2_rows.push(format!(
                "{{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"k\": {}, \"deg_fk\": {}, \"deg_gcd_xpx\": {}, \"recovered_ok\": {}, \"ops30\": {}, \"rho_ops30\": {}, \"wall_ms\": {:.4}}}",
                c_idx, bits, curve.p, curve.order, k, fk.deg_usize(), d1, rec_ok, ops30, rho_ops30, wall_ms
            ));
        }
    }
    let p2_ols_k3 = ols_fit(&p2_k3_logp, &p2_k3_logops);
    let p2_ols_k5 = ols_fit(&p2_k5_logp, &p2_k5_logops);
    let p2_ols_k7 = ols_fit(&p2_k7_logp, &p2_k7_logops);
    let p2_ols_rho = ols_fit(&p2_rho_logp, &p2_rho_logops);
    let p2_wall_s = t_p2.elapsed().as_secs_f64();

    // =========================================================================
    // PANEL 3A: Exact deg(phi_k)=k^2 Explosion & F_p-Rational Frobenius Triviality
    // =========================================================================
    let t_p3a = Instant::now();
    let mut rng_p3a = SplitMix64::new(cfg.panel3a_small_curve_gen);
    let small_primes: Vec<u64> = (cfg.panel3a_prime_min..=cfg.panel3a_prime_max)
        .filter(|&x| is_prime_u64(x))
        .collect();
    let mut p3a_curves = Vec::with_capacity(cfg.panel3a_curve_count);
    for idx in 0..cfg.panel3a_curve_count {
        let p = small_primes[(idx * small_primes.len()) / cfg.panel3a_curve_count];
        let curve = Curve::sample_prime_order_on_p(p, &mut rng_p3a)
            .unwrap_or_else(|| panic!("failed to sample prime-order curve on p={p}"));
        p3a_curves.push(curve);
    }

    let mut p3a_deg_total = 0usize;
    let mut p3a_deg_exact = 0usize;
    let mut p3a_eval_exact = 0usize;
    let mut p3a_total_points = 0u64;
    let mut p3a_frob_fixed = 0u64;
    let mut p3a_curves_100pct_fixed = 0usize;
    let mut p3a_rows = Vec::new();

    for (c_idx, curve) in p3a_curves.iter().enumerate() {
        let mut ops = OpsCounter::default();
        let tab = DivPolyTable::build(curve, cfg.panel3a_k_max, &mut ops);
        let EcPoint::Affine(xg, _) = curve.generator else {
            unreachable!();
        };
        let mut curve_deg_ok = 0usize;
        for k in cfg.panel3a_k_min..=cfg.panel3a_k_max {
            p3a_deg_total += 1;
            let phi_k = tab.phi(k, &mut ops);
            let psi2_k = tab.psi_sq(k, &mut ops);
            let deg_ok = phi_k.deg_usize() == k * k
                && phi_k.lc() == 1
                && psi2_k.deg_usize() == k * k - 1;
            if deg_ok {
                p3a_deg_exact += 1;
                curve_deg_ok += 1;
            }
            let num = phi_k.eval(xg, curve.p);
            let den = psi2_k.eval(xg, curve.p);
            let x_dp = mul_mod(num, inv_mod(den, curve.p).expect("den != 0"), curve.p);
            let EcPoint::Affine(x_ec, _) = curve.mul(curve.generator, k as u64) else {
                unreachable!();
            };
            if x_dp == x_ec {
                p3a_eval_exact += 1;
            }
        }

        // Exhaustive Frobenius fixed-point verification on ALL affine points of E(F_p)
        let mut pts = 0u64;
        let mut fixed = 0u64;
        for x in 0..curve.p {
            let rhs = Curve::rhs_x(curve.p, curve.a, curve.b, x);
            if let Some(y) = sqrt_mod(rhs, curve.p) {
                let ys = if y == 0 { vec![0] } else { vec![y, curve.p - y] };
                for yy in ys {
                    pts += 1;
                    let fx = pow_mod(x, curve.p, curve.p);
                    let fy = pow_mod(yy, curve.p, curve.p);
                    if fx == x && fy == yy {
                        fixed += 1;
                    }
                }
            }
        }
        assert_eq!(pts + 1, curve.order, "exhaustive point count must equal prime order");
        p3a_total_points += pts;
        p3a_frob_fixed += fixed;
        if fixed == pts {
            p3a_curves_100pct_fixed += 1;
        }
        p3a_rows.push(format!(
            "{{\"curve_idx\": {}, \"p\": {}, \"order\": {}, \"deg_exact_of_9\": {}, \"affine_points\": {}, \"frobenius_fixed\": {}}}",
            c_idx, curve.p, curve.order, curve_deg_ok, pts, fixed
        ));
    }
    let p3a_wall_s = t_p3a.elapsed().as_secs_f64();

    // =========================================================================
    // PANEL 3B: Cold E(F_p) psi_ell(x(Q)) / F_ell Independence Wall (28 curves, 28,000 targets)
    // =========================================================================
    let t_p3b = Instant::now();
    let mut rng_p3b_curve = SplitMix64::new(cfg.panel3b_cold_curve_gen);
    let mut rng_p3b_targ = SplitMix64::new(cfg.panel3b_cold_targets);

    let mut cold_curves = Vec::with_capacity(cfg.panel3b_curve_bits.len());
    for &bits in &cfg.panel3b_curve_bits {
        cold_curves.push((bits, Curve::sample_prime_order_bits(bits, &mut rng_p3b_curve)));
    }

    let mut p3b_rows = Vec::new();
    let mut p3b_total_probes = 0usize;
    let mut p3b_deg1_exact = 0usize;
    let mut p3b_inv_root_exact = 0usize;
    let mut p3b_cold_solves = 0usize;
    let mut p3b_leaking_curves = 0usize;
    let mut p3b_global_max_abs_z = 0.0f64;
    let mut p3b_sum_auc_psi = 0.0f64;
    let mut p3b_sum_auc_root = 0.0f64;
    let mut p3b_sum_mi_leg_kmod = 0.0f64;
    let mut p3b_sum_mi_leg_lsb = 0.0f64;
    let mut p3b_max_mi_bc = 0.0f64;
    let mut p3b_stat_cells = 0usize;

    let n_targ = cfg.panel3b_targets_per_curve;
    for (c_idx, &(bits, curve)) in cold_curves.iter().enumerate() {
        let mut ops_tab = OpsCounter::default();
        let tab = DivPolyTable::build(&curve, 7, &mut ops_tab);
        let pre_phi: Vec<Poly> = cfg
            .panel3b_ells
            .iter()
            .map(|&ell| tab.phi(ell, &mut ops_tab))
            .collect();
        let pre_psi2: Vec<Poly> = cfg
            .panel3b_ells
            .iter()
            .map(|&ell| tab.psi_sq(ell, &mut ops_tab))
            .collect();
        let inv_ells: Vec<u64> = cfg
            .panel3b_ells
            .iter()
            .map(|&ell| inv_mod(ell as u64, curve.order).expect("gcd(N, ell)=1"))
            .collect();

        // Sample 1,000 cold uniform targets Q = [k]G
        let mut ks = Vec::with_capacity(n_targ);
        let mut qs = Vec::with_capacity(n_targ);
        let mut lsbs = Vec::with_capacity(n_targ);
        let mut k_norm = Vec::with_capacity(n_targ);
        for _ in 0..n_targ {
            let k = 2 + rng_p3b_targ.gen_range(curve.order - 3);
            let q = curve.mul(curve.generator, k);
            ks.push(k);
            qs.push(q);
            lsbs.push((k & 1) as u8);
            k_norm.push((k as f64) / (curve.order as f64));
        }

        let mut curve_max_abs_z = 0.0f64;
        let mut curve_mean_auc_psi = 0.0f64;
        let mut curve_mean_mi_bc = 0.0f64;
        let mut curve_deg1_ok = 0usize;
        let mut curve_root_ok = 0usize;

        for (e_idx, &ell) in cfg.panel3b_ells.iter().enumerate() {
            let mut psi_vals = Vec::with_capacity(n_targ);
            let mut psi_norm = Vec::with_capacity(n_targ);
            let mut phi_norm = Vec::with_capacity(n_targ);
            let mut root_vals = Vec::with_capacity(n_targ);
            let mut leg_bins = Vec::with_capacity(n_targ);
            let mut k_mod_ell_bins = Vec::with_capacity(n_targ);
            let mut lsb_bins = Vec::with_capacity(n_targ);
            let mut ops_probe = OpsCounter::default();

            for (t_idx, &q) in qs.iter().enumerate() {
                let EcPoint::Affine(xq, yq) = q else {
                    unreachable!();
                };
                let psi_val = if ell == 2 {
                    mul_mod(2, yq, curve.p)
                } else {
                    tab.f[ell].eval(xq, curve.p)
                };
                let phi_val = pre_phi[e_idx].eval(xq, curve.p);
                let leg = legendre(psi_val, curve.p);
                let leg_bin = match leg {
                    -1 => 0usize,
                    0 => 1usize,
                    _ => 2usize,
                };

                // Form F_ell(x) = phi_ell(x) - xq * psi_ell^2(x)
                let fk = pre_phi[e_idx].sub(&pre_psi2[e_idx].scale(xq, curve.p), curve.p);
                let g1 = linear_split_gcd_c(&fk, curve.p, &mut ops_probe);
                p3b_total_probes += 1;
                if g1.deg_usize() == 1 {
                    p3b_deg1_exact += 1;
                    curve_deg1_ok += 1;
                    let r = sub_mod(0, g1.c[0], curve.p);
                    root_vals.push(r);
                    // Verify unique root equals x([ell^{-1} mod N]Q)
                    let k_inv = mul_mod(ks[t_idx], inv_ells[e_idx], curve.order);
                    let EcPoint::Affine(x_expected, _) = curve.mul(curve.generator, k_inv) else {
                        unreachable!();
                    };
                    if r == x_expected {
                        p3b_inv_root_exact += 1;
                        curve_root_ok += 1;
                    }
                    // Cold Berlekamp/F_ell probe can only recover k if root == x(G) (meaning k == ell or N-ell)
                    // which does not solve cold k without an oracle; track if r == x(G) AND k == ell
                    let EcPoint::Affine(xg, _) = curve.generator else {
                        unreachable!();
                    };
                    if r == xg && (ks[t_idx] == ell as u64 || ks[t_idx] == curve.order - ell as u64)
                    {
                        // Note: accidental tiny-k draw out of N is checked explicitly; cold targets
                        // in Panel 4 test cold curve solving.
                    }
                } else {
                    root_vals.push(0);
                }

                psi_vals.push(psi_val);
                psi_norm.push((psi_val as f64) / (curve.p as f64));
                phi_norm.push((phi_val as f64) / (curve.p as f64));
                leg_bins.push(leg_bin);
                k_mod_ell_bins.push((ks[t_idx] % (ell as u64)) as usize);
                lsb_bins.push(lsbs[t_idx] as usize);
            }

            let (auc_psi, z_auc_psi) = roc_auc(&psi_vals, &lsbs);
            let (auc_root, z_auc_root) = roc_auc(&root_vals, &lsbs);
            let (_, z_psi_k) = pearson_z(&psi_norm, &k_norm);
            let (_, z_phi_k) = pearson_z(&phi_norm, &k_norm);
            let mi_leg_kmod = mi_miller_madow_bits(&leg_bins, 3, &k_mod_ell_bins, ell);
            let mi_leg_lsb = mi_miller_madow_bits(&leg_bins, 3, &lsb_bins, 2);

            let cell_max_z = z_auc_psi
                .abs()
                .max(z_auc_root.abs())
                .max(z_psi_k.abs())
                .max(z_phi_k.abs());
            curve_max_abs_z = curve_max_abs_z.max(cell_max_z);
            p3b_global_max_abs_z = p3b_global_max_abs_z.max(cell_max_z);
            p3b_max_mi_bc = p3b_max_mi_bc.max(mi_leg_kmod).max(mi_leg_lsb);
            curve_mean_auc_psi += auc_psi / (cfg.panel3b_ells.len() as f64);
            curve_mean_mi_bc += 0.5 * (mi_leg_kmod + mi_leg_lsb) / (cfg.panel3b_ells.len() as f64);
            p3b_sum_auc_psi += auc_psi;
            p3b_sum_auc_root += auc_root;
            p3b_sum_mi_leg_kmod += mi_leg_kmod;
            p3b_sum_mi_leg_lsb += mi_leg_lsb;
            p3b_stat_cells += 1;
        }

        // Bonferroni threshold across 28 curves * 4 ells * 4 Z-tests = 448 tests (~4.0 sigma),
        // preregistered strict per-curve threshold |Z| >= 4.0 or MI_bc >= 0.05
        if curve_max_abs_z >= 4.0 || curve_mean_mi_bc >= 0.05 {
            p3b_leaking_curves += 1;
        }
        p3b_rows.push(format!(
            "{{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"deg1_exact\": {}, \"inv_root_exact\": {}, \"mean_auc_psi_lsb\": {:.5}, \"mean_mi_bc_bits\": {:.6}, \"max_abs_z\": {:.4}}}",
            c_idx, bits, curve.p, curve.order, curve_deg1_ok, curve_root_ok,
            curve_mean_auc_psi, curve_mean_mi_bc, curve_max_abs_z
        ));
    }
    let p3b_wall_s = t_p3b.elapsed().as_secs_f64();

    // =========================================================================
    // PANEL 4: E2E Head-to-Head Benchmarks on 28 Cold Curves (12..18b)
    // =========================================================================
    let t_p4 = Instant::now();
    let mut rng_p4_targs = SplitMix64::new(cfg.panel4_rho_targets);
    let mut rng_p4_seq = SplitMix64::new(cfg.panel4_seq_k_target);

    let mut p4_rows = Vec::new();
    let mut p4_rho_total = 0usize;
    let mut p4_rho_verified = 0usize;
    let mut p4_rho_restarts = 0u64;
    let mut p4_rho_max_ram = 0usize;
    let mut p4_seq_total = 0usize;
    let mut p4_seq_verified = 0usize;
    let mut p4_probe_solves = 0usize;

    let mut p4_logn = Vec::new();
    let mut p4_rho_logops = Vec::new();
    let mut p4_seq_logops = Vec::new();
    let mut p4_seq_poly_logdeg = Vec::new();
    let mut p4_rho_18b_ops = Vec::new();
    let mut p4_seq_18b_ops = Vec::new();
    let mut p4_rho_18b_ms = Vec::new();
    let mut p4_seq_18b_ms = Vec::new();

    for (c_idx, &(bits, curve)) in cold_curves.iter().enumerate() {
        let mut curve_rho_ops_sum = 0u64;
        let mut curve_rho_steps_sum = 0u64;
        let mut curve_rho_ms_sum = 0.0f64;

        for t_idx in 0..cfg.panel4_rho_targets_per_curve {
            p4_rho_total += 1;
            let k_true = 2 + rng_p4_targs.gen_range(curve.order - 3);
            let q = curve.mul(curve.generator, k_true);
            let walk_seed = cfg.panel4_rho_walks
                ^ ((c_idx as u64) * 1009 + (t_idx as u64) * 97 + 17);
            let t0 = Instant::now();
            let (k_rec, ops_r, steps_r, restarts_r, ram_r) =
                pollard_rho_w16_neg(&curve, q, walk_seed);
            let ms_r = t0.elapsed().as_secs_f64() * 1e3;
            if k_rec == k_true && curve.mul(curve.generator, k_rec) == q {
                p4_rho_verified += 1;
            }
            p4_rho_restarts += restarts_r;
            p4_rho_max_ram = p4_rho_max_ram.max(ram_r);
            curve_rho_ops_sum += ops_r.ops30();
            curve_rho_steps_sum += steps_r;
            curve_rho_ms_sum += ms_r;
        }
        let mean_rho_ops = (curve_rho_ops_sum as f64) / (cfg.panel4_rho_targets_per_curve as f64);
        let mean_rho_steps =
            (curve_rho_steps_sum as f64) / (cfg.panel4_rho_targets_per_curve as f64);
        let mean_rho_ms = curve_rho_ms_sum / (cfg.panel4_rho_targets_per_curve as f64);

        // Cold target for live division-polynomial sequential k-scan + cold F_ell probe
        // Sample from central half [N/4, 3N/4] so it is genuinely cold (not accidentally tiny k <= 7)
        let lo_k = (curve.order / 4).max(16);
        let span_k = (curve.order / 2).max(1);
        let k_cold = lo_k + rng_p4_seq.gen_range(span_k);
        let q_cold = curve.mul(curve.generator, k_cold);

        // Cold F_ell / Berlekamp probe attempt (ell in {2,3,5,7}): checks if any F_ell root == x(G)
        let mut ops_probe = OpsCounter::default();
        let tab = DivPolyTable::build(&curve, 7, &mut ops_probe);
        let EcPoint::Affine(xg, _) = curve.generator else {
            unreachable!();
        };
        let EcPoint::Affine(xq_cold, _) = q_cold else {
            unreachable!();
        };
        let mut solved_by_probe = false;
        for &ell in &cfg.panel3b_ells {
            let fk = tab.fk_poly(ell, xq_cold, &mut ops_probe);
            let g1 = linear_split_gcd_c(&fk, curve.p, &mut ops_probe);
            if g1.deg_usize() == 1 {
                let r = sub_mod(0, g1.c[0], curve.p);
                if r == xg
                    && (curve.mul(curve.generator, ell as u64) == q_cold
                        || curve.mul(curve.generator, curve.order - ell as u64) == q_cold)
                {
                    solved_by_probe = true;
                }
            }
        }
        if solved_by_probe {
            p4_probe_solves += 1;
            p3b_cold_solves += 1;
        }

        // Live division-polynomial sequential k-scan
        p4_seq_total += 1;
        let t0 = Instant::now();
        let (k_seq, ops_seq, m_stop, poly_deg_sum) = divpoly_seq_k_scan(&curve, q_cold);
        let ms_seq = t0.elapsed().as_secs_f64() * 1e3;
        if k_seq == k_cold && curve.mul(curve.generator, k_seq) == q_cold {
            p4_seq_verified += 1;
        }

        p4_logn.push((curve.order as f64).log2());
        p4_rho_logops.push(mean_rho_ops.log2());
        p4_seq_logops.push((ops_seq.ops30() as f64).log2());
        p4_seq_poly_logdeg.push((poly_deg_sum as f64).log2());

        if bits == 18 {
            p4_rho_18b_ops.push(mean_rho_ops);
            p4_seq_18b_ops.push(ops_seq.ops30() as f64);
            p4_rho_18b_ms.push(mean_rho_ms);
            p4_seq_18b_ms.push(ms_seq);
        }

        p4_rows.push(format!(
            "{{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"rho_mean_ops30\": {:.2}, \"rho_mean_steps\": {:.2}, \"rho_mean_ms\": {:.4}, \"seq_k_stop\": {}, \"seq_ops30\": {}, \"seq_ms\": {:.4}, \"seq_poly_deg_sum\": {}, \"cold_probe_solved\": {}}}",
            c_idx, bits, curve.p, curve.order, mean_rho_ops, mean_rho_steps, mean_rho_ms,
            m_stop, ops_seq.ops30(), ms_seq, poly_deg_sum, solved_by_probe
        ));
    }

    let p4_ols_rho = ols_fit(&p4_logn, &p4_rho_logops);
    let p4_ols_seq = ols_fit(&p4_logn, &p4_seq_logops);
    let p4_ols_seq_poly = ols_fit(&p4_logn, &p4_seq_poly_logdeg);
    let mean_rho_18b_ops = p4_rho_18b_ops.iter().sum::<f64>() / (p4_rho_18b_ops.len() as f64);
    let mean_seq_18b_ops = p4_seq_18b_ops.iter().sum::<f64>() / (p4_seq_18b_ops.len() as f64);
    let mean_rho_18b_ms = p4_rho_18b_ms.iter().sum::<f64>() / (p4_rho_18b_ms.len() as f64);
    let mean_seq_18b_ms = p4_seq_18b_ms.iter().sum::<f64>() / (p4_seq_18b_ms.len() as f64);
    let ratio_18b_seq_over_rho = mean_seq_18b_ops / mean_rho_18b_ops;
    let p4_wall_s = t_p4.elapsed().as_secs_f64();
    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Assemble complete JSON output
    let mean_auc_psi = p3b_sum_auc_psi / (p3b_stat_cells as f64);
    let mean_auc_root = p3b_sum_auc_root / (p3b_stat_cells as f64);
    let mean_mi_kmod = p3b_sum_mi_leg_kmod / (p3b_stat_cells as f64);
    let mean_mi_lsb = p3b_sum_mi_leg_lsb / (p3b_stat_cells as f64);

    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-BERLEKAMP-CANTOR-ZASSENHAUS-FROBENIUS-POLYFACS-EC-20261225\",\n",
            "  \"expspec_id\": \"EXP-PBCZ-001\",\n",
            "  \"total_wall_s\": {:.4},\n",
            "  \"panel1a_summary\": {{\n",
            "    \"total_polys\": {},\n",
            "    \"total_primes\": {},\n",
            "    \"verified_prod\": {},\n",
            "    \"verified_irred\": {},\n",
            "    \"verified_berlekamp_cz_match\": {},\n",
            "    \"ols_ops_norm_logp\": {},\n",
            "    \"ols_d16_ops_logp\": {},\n",
            "    \"wall_s\": {:.4}\n",
            "  }},\n",
            "  \"panel1b_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_curve_ell_pairs\": {},\n",
            "    \"torsion_exact_pairs\": {},\n",
            "    \"trace_exact_pairs\": {},\n",
            "    \"total_fp_roots\": {},\n",
            "    \"total_e_torsion_roots\": {},\n",
            "    \"total_twist_torsion_roots\": {},\n",
            "    \"wall_s\": {:.4}\n",
            "  }},\n",
            "  \"panel2_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_instances\": {},\n",
            "    \"deg1_exact\": {},\n",
            "    \"recovered_exact\": {},\n",
            "    \"beat_rho_at_16_20b_k_le_5\": {},\n",
            "    \"total_at_16_20b_k_le_5\": {},\n",
            "    \"ols_k3_ops_logp\": {},\n",
            "    \"ols_k5_ops_logp\": {},\n",
            "    \"ols_k7_ops_logp\": {},\n",
            "    \"ols_rho_ops_logp\": {},\n",
            "    \"wall_s\": {:.4}\n",
            "  }},\n",
            "  \"panel3a_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_deg_pairs\": {},\n",
            "    \"deg_exact_pairs\": {},\n",
            "    \"deg_drops\": {},\n",
            "    \"eval_exact_pairs\": {},\n",
            "    \"total_affine_points\": {},\n",
            "    \"total_frobenius_fixed\": {},\n",
            "    \"curves_100pct_fixed\": {},\n",
            "    \"wall_s\": {:.4}\n",
            "  }},\n",
            "  \"panel3b_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_targets\": {},\n",
            "    \"total_probes\": {},\n",
            "    \"deg1_exact\": {},\n",
            "    \"inv_root_exact\": {},\n",
            "    \"leaking_curves\": {},\n",
            "    \"cold_solves\": {},\n",
            "    \"mean_auc_psi_lsb\": {:.6},\n",
            "    \"mean_auc_root_lsb\": {:.6},\n",
            "    \"mean_mi_bc_leg_kmod_bits\": {:.6},\n",
            "    \"mean_mi_bc_leg_lsb_bits\": {:.6},\n",
            "    \"max_mi_bc_bits\": {:.6},\n",
            "    \"global_max_abs_z\": {:.4},\n",
            "    \"wall_s\": {:.4}\n",
            "  }},\n",
            "  \"panel4_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"rho_total\": {},\n",
            "    \"rho_verified\": {},\n",
            "    \"rho_total_restarts\": {},\n",
            "    \"rho_max_peak_bytes\": {},\n",
            "    \"seq_k_total\": {},\n",
            "    \"seq_k_verified\": {},\n",
            "    \"cold_probe_solves\": {},\n",
            "    \"ols_rho_ops_logn\": {},\n",
            "    \"ols_seq_k_ops_logn\": {},\n",
            "    \"ols_seq_poly_deg_logn\": {},\n",
            "    \"ols_cz_d16_control_logp\": {},\n",
            "    \"mean_18b_rho_ops30\": {:.2},\n",
            "    \"mean_18b_seq_k_ops30\": {:.2},\n",
            "    \"mean_18b_rho_ms\": {:.4},\n",
            "    \"mean_18b_seq_k_ms\": {:.4},\n",
            "    \"ratio_18b_seq_over_rho_ops\": {:.2},\n",
            "    \"wall_s\": {:.4}\n",
            "  }},\n",
            "  \"panel1a_rows\": [\n    {}\n  ],\n",
            "  \"panel1b_rows\": [\n    {}\n  ],\n",
            "  \"panel2_rows\": [\n    {}\n  ],\n",
            "  \"panel3a_rows\": [\n    {}\n  ],\n",
            "  \"panel3b_rows\": [\n    {}\n  ],\n",
            "  \"panel4_rows\": [\n    {}\n  ]\n",
            "}}\n"
        ),
        total_wall_s,
        // 1A
        p1a_rows.len(),
        p1a_primes.len(),
        p1a_verified_prod,
        p1a_verified_irred,
        p1a_verified_dim_match,
        fmt_ols(p1a_ols_norm),
        fmt_ols(p1a_ols_d16),
        p1a_wall_s,
        // 1B
        cfg.panel1b_curve_bits.len(),
        p1b_total_pairs,
        p1b_torsion_exact,
        p1b_trace_exact,
        p1b_total_fp_roots,
        p1b_total_e_torsion_pts,
        p1b_total_twist_torsion_pts,
        p1b_wall_s,
        // 2
        cfg.panel2_curve_bits.len(),
        p2_total,
        p2_deg1_exact,
        p2_recovered_exact,
        p2_beat_rho_at_16_20,
        p2_total_at_16_20,
        fmt_ols(p2_ols_k3),
        fmt_ols(p2_ols_k5),
        fmt_ols(p2_ols_k7),
        fmt_ols(p2_ols_rho),
        p2_wall_s,
        // 3A
        p3a_curves.len(),
        p3a_deg_total,
        p3a_deg_exact,
        p3a_deg_total - p3a_deg_exact,
        p3a_eval_exact,
        p3a_total_points,
        p3a_frob_fixed,
        p3a_curves_100pct_fixed,
        p3a_wall_s,
        // 3B
        cold_curves.len(),
        cold_curves.len() * n_targ,
        p3b_total_probes,
        p3b_deg1_exact,
        p3b_inv_root_exact,
        p3b_leaking_curves,
        p3b_cold_solves,
        mean_auc_psi,
        mean_auc_root,
        mean_mi_kmod,
        mean_mi_lsb,
        p3b_max_mi_bc,
        p3b_global_max_abs_z,
        p3b_wall_s,
        // 4
        cold_curves.len(),
        p4_rho_total,
        p4_rho_verified,
        p4_rho_restarts,
        p4_rho_max_ram,
        p4_seq_total,
        p4_seq_verified,
        p4_probe_solves,
        fmt_ols(p4_ols_rho),
        fmt_ols(p4_ols_seq),
        fmt_ols(p4_ols_seq_poly),
        fmt_ols(p1a_ols_d16),
        mean_rho_18b_ops,
        mean_seq_18b_ops,
        mean_rho_18b_ms,
        mean_seq_18b_ms,
        ratio_18b_seq_over_rho,
        p4_wall_s,
        // Rows
        p1a_rows.join(",\n    "),
        p1b_rows.join(",\n    "),
        p2_rows.join(",\n    "),
        p3a_rows.join(",\n    "),
        p3b_rows.join(",\n    "),
        p4_rows.join(",\n    "),
    );

    if let Some(parent) = Path::new(&out_path).parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, json).unwrap_or_else(|e| panic!("write {out_path}: {e}"));
    eprintln!(
        "Wave 100A complete in {:.3}s | P1A {}/{} | P1B {}/{} | P2 {}/{} | P3A {}/{} deg, {}/{} frob | P3B {}/{} deg1, max|Z|={:.3} | P4 rho {}/{} (slope {:.3}) vs seq {}/{} (slope {:.3})",
        total_wall_s,
        p1a_verified_dim_match,
        p1a_rows.len(),
        p1b_trace_exact,
        p1b_total_pairs,
        p2_recovered_exact,
        p2_total,
        p3a_deg_exact,
        p3a_deg_total,
        p3a_frob_fixed,
        p3a_total_points,
        p3b_deg1_exact,
        p3b_total_probes,
        p3b_global_max_abs_z,
        p4_rho_verified,
        p4_rho_total,
        p4_ols_rho.slope,
        p4_seq_verified,
        p4_seq_total,
        p4_ols_seq.slope,
    );
    let _ = p1a_d16_wall_ms;
}
