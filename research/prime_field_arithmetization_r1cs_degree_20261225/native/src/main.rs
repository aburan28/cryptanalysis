#![forbid(unsafe_code)]

//! Wave 57B (`PRIME-ARITHMETIZATION-R1CS-DEGREE-20261225`):
//! Prime-field E(F_p) algebraic arithmetization, R1CS/PlonK circuit inversion (msolve F4),
//! Lange-Winterhof interpolation degree, and multilinear extension (MLE) barrier.

mod arith;
mod curve;
mod poly;
mod r1cs_msolve;

use std::collections::HashMap;
use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::time::Instant;

use arith::{
    mod_add, mod_inv, mod_mul, mod_neg, mod_sub, ols_slope_intercept, sample_prime_bits,
    SplitMix64,
};
use curve::{bsgs_solve, pollard_rho_solve, sample_prime_order_curve, Curve, Point};
use poly::{newton_interpolate_multi, PolyFp};
use r1cs_msolve::{
    build_mimc_msolve_input, build_r1cs_msolve_input, run_msolve_system,
    verify_shifted_r1cs_known_witness,
};

#[derive(Clone, Debug)]
struct SeedsConfig {
    study_id: String,
    streams: HashMap<String, u64>,
    mimc_prime_bits: Vec<u32>,
    mimc_primes_per_bit: usize,
    mimc_rounds: Vec<usize>,
    r1cs_verify_bits: Vec<u32>,
    r1cs_verify_curves_per_bit: usize,
    lw_bits: Vec<u32>,
    lw_generic_per_bit: usize,
    lw_j0_per_bit: usize,
    mle_bits: Vec<u32>,
    mle_generic_per_bit: usize,
    mle_j0_per_bit: usize,
    mle_perm_null_replicates: usize,
    r1cs_msolve_bits: Vec<u32>,
    r1cs_baseline_extra_bits: Vec<u32>,
    r1cs_curves_per_bit: usize,
    msolve_timeout_ms: u64,
    msolve_hash_bits: u32,
    rho_walk_width: usize,
}

fn extract_json_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let idx = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let after = &text[idx + needle.len()..];
    let colon = after.find(':').expect("colon after key");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for {key}"))
}

fn extract_json_string(text: &str, key: &str) -> String {
    let needle = format!("\"{key}\"");
    let idx = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let after = &text[idx + needle.len()..];
    let colon = after.find(':').expect("colon after key");
    let rest = after[colon + 1..].trim_start();
    let rest = rest.strip_prefix('"').expect("opening quote");
    let end = rest.find('"').expect("closing quote");
    rest[..end].to_string()
}

fn extract_json_u32_array(text: &str, section: &str, key: &str) -> Vec<u32> {
    let sec_needle = format!("\"{section}\"");
    let sec_idx = text
        .find(&sec_needle)
        .unwrap_or_else(|| panic!("missing section {section}"));
    let sub = &text[sec_idx..];
    let key_needle = format!("\"{key}\"");
    let key_idx = sub
        .find(&key_needle)
        .unwrap_or_else(|| panic!("missing key {key} in {section}"));
    let after = &sub[key_idx + key_needle.len()..];
    let lbr = after.find('[').expect("array [");
    let rbr = after[lbr..].find(']').expect("array ]");
    let body = &after[lbr + 1..lbr + rbr];
    body.split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("u32 in array"))
            }
        })
        .collect()
}

fn extract_section_u64(text: &str, section: &str, key: &str) -> u64 {
    let sec_needle = format!("\"{section}\"");
    let sec_idx = text
        .find(&sec_needle)
        .unwrap_or_else(|| panic!("missing section {section}"));
    extract_json_u64(&text[sec_idx..], key)
}

fn parse_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    let stream_names = [
        "panel1a_mimc_primes",
        "panel1a_mimc_keys",
        "panel1a_mimc_consts",
        "panel1c_r1cs_curves",
        "panel1c_r1cs_scalars",
        "panel2_lw_curves_generic",
        "panel2_lw_curves_j0",
        "panel3a_mle_curves",
        "panel3a_mle_perm_null",
        "panel3a_mle_lin_ctrl",
        "panel3b_r1cs_curves",
        "panel3b_r1cs_targets",
        "panel3b_rho_walks",
    ];
    let mut streams = HashMap::new();
    for &name in &stream_names {
        streams.insert(name.to_string(), extract_section_u64(&text, "streams", name));
    }
    SeedsConfig {
        study_id: extract_json_string(&text, "study_id"),
        streams,
        mimc_prime_bits: extract_json_u32_array(&text, "panel1a_mimc", "prime_bits"),
        mimc_primes_per_bit: extract_section_u64(&text, "panel1a_mimc", "primes_per_bit") as usize,
        mimc_rounds: extract_json_u32_array(&text, "panel1a_mimc", "rounds")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        r1cs_verify_bits: extract_json_u32_array(&text, "panel1c_r1cs_verify", "bits"),
        r1cs_verify_curves_per_bit: extract_section_u64(
            &text,
            "panel1c_r1cs_verify",
            "curves_per_bit",
        ) as usize,
        lw_bits: extract_json_u32_array(&text, "panel2_lw", "bits"),
        lw_generic_per_bit: extract_section_u64(&text, "panel2_lw", "generic_per_bit") as usize,
        lw_j0_per_bit: extract_section_u64(&text, "panel2_lw", "j0_per_bit") as usize,
        mle_bits: extract_json_u32_array(&text, "panel3a_mle", "bits"),
        mle_generic_per_bit: extract_section_u64(&text, "panel3a_mle", "generic_per_bit") as usize,
        mle_j0_per_bit: extract_section_u64(&text, "panel3a_mle", "j0_per_bit") as usize,
        mle_perm_null_replicates: extract_section_u64(
            &text,
            "panel3a_mle",
            "perm_null_replicates",
        ) as usize,
        r1cs_msolve_bits: extract_json_u32_array(&text, "panel3b_r1cs_invert", "msolve_bits"),
        r1cs_baseline_extra_bits: extract_json_u32_array(
            &text,
            "panel3b_r1cs_invert",
            "baseline_extra_bits",
        ),
        r1cs_curves_per_bit: extract_section_u64(&text, "panel3b_r1cs_invert", "curves_per_bit")
            as usize,
        msolve_timeout_ms: extract_section_u64(&text, "panel3b_r1cs_invert", "msolve_timeout_ms"),
        msolve_hash_bits: extract_section_u64(&text, "panel3b_r1cs_invert", "msolve_hash_bits")
            as u32,
        rho_walk_width: extract_section_u64(&text, "panel3b_r1cs_invert", "rho_walk_width")
            as usize,
    }
}

/// Evaluate r-round MiMC-p/p: s_0 = x; s_{i+1} = (s_i + k + c_i)^3 mod p; y = s_r + k mod p.
fn mimc_eval(x: u64, k: u64, consts: &[u64], p: u64) -> u64 {
    let mut s = x % p;
    for &ci in consts {
        let t = mod_add(mod_add(s, k, p), ci, p);
        s = mod_mul(mod_mul(t, t, p), t, p);
    }
    mod_add(s, k, p)
}

/// Construct the exact univariate polynomial E_K(x) - y in F_p[K] of degree 3^r.
fn mimc_poly_in_k(x: u64, y: u64, consts: &[u64], p: u64) -> PolyFp {
    let k_poly = PolyFp::x(p);
    let mut s = PolyFp::constant(x, p);
    for &ci in consts {
        let t = s.add(&k_poly).add(&PolyFp::constant(ci, p));
        let t2 = t.mul(&t);
        s = t2.mul(&t);
    }
    s.add(&k_poly).sub(&PolyFp::constant(y, p))
}

/// Exact b-dimensional fast Mobius transform over F_p.
/// Forward: c[mask] = sum_{sub subset mask} (-1)^{|mask| - |sub|} T[sub] mod p.
fn mobius_fp_forward(table: &[u64], bits: u32, p: u64) -> Vec<u64> {
    let n = 1usize << bits;
    assert_eq!(table.len(), n);
    let mut c: Vec<u64> = table.iter().map(|&v| v % p).collect();
    for i in 0..bits {
        let step = 1usize << i;
        for mask in 0..n {
            if (mask & step) != 0 {
                c[mask] = mod_sub(c[mask], c[mask ^ step], p);
            }
        }
    }
    c
}

/// Exact inverse fast Mobius transform over F_p (recovers T from MLE coefficients).
fn mobius_fp_inverse(coeffs: &[u64], bits: u32, p: u64) -> Vec<u64> {
    let n = 1usize << bits;
    assert_eq!(coeffs.len(), n);
    let mut t: Vec<u64> = coeffs.iter().map(|&v| v % p).collect();
    for i in 0..bits {
        let step = 1usize << i;
        for mask in 0..n {
            if (mask & step) != 0 {
                t[mask] = mod_add(t[mask], t[mask ^ step], p);
            }
        }
    }
    t
}

/// Exact b-dimensional fast Mobius transform (ANF) over F_2. Self-inverse!
fn mobius_f2(table: &[u8], bits: u32) -> Vec<u8> {
    let n = 1usize << bits;
    assert_eq!(table.len(), n);
    let mut c: Vec<u8> = table.iter().map(|&v| v & 1).collect();
    for i in 0..bits {
        let step = 1usize << i;
        for mask in 0..n {
            if (mask & step) != 0 {
                c[mask] ^= c[mask ^ step];
            }
        }
    }
    c
}

fn mle_fp_stats(coeffs: &[u64], bits: u32) -> (u32, bool, usize, usize, usize) {
    let half_deg = bits.div_ceil(2);
    let mut max_deg = 0u32;
    let mut nnz_all = 0usize;
    let mut nnz_high = 0usize;
    let mut total_high = 0usize;
    for (mask, &c) in coeffs.iter().enumerate() {
        let d = (mask as u32).count_ones();
        if d >= half_deg {
            total_high += 1;
        }
        if c != 0 {
            nnz_all += 1;
            if d > max_deg {
                max_deg = d;
            }
            if d >= half_deg {
                nnz_high += 1;
            }
        }
    }
    let top_nz = *coeffs.last().unwrap_or(&0) != 0;
    (max_deg, top_nz, nnz_all, nnz_high, total_high)
}

fn mle_f2_stats(coeffs: &[u8], bits: u32) -> (u32, bool, usize, usize, usize) {
    let half_deg = bits.div_ceil(2);
    let mut max_deg = 0u32;
    let mut nnz_all = 0usize;
    let mut nnz_high = 0usize;
    let mut total_high = 0usize;
    for (mask, &c) in coeffs.iter().enumerate() {
        let d = (mask as u32).count_ones();
        if d >= half_deg {
            total_high += 1;
        }
        if c != 0 {
            nnz_all += 1;
            if d > max_deg {
                max_deg = d;
            }
            if d >= half_deg {
                nnz_high += 1;
            }
        }
    }
    let top_nz = *coeffs.last().unwrap_or(&0) != 0;
    (max_deg, top_nz, nnz_all, nnz_high, total_high)
}

fn json_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.0".to_string()
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(args[i].clone());
            }
            "--out" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            other => panic!("unknown flag: {other}"),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("usage: prime_arith_r1cs --seeds <path> --out <path>");
    let out_path = out_path.expect("usage: prime_arith_r1cs --seeds <path> --out <path>");

    let cfg = parse_seeds(Path::new(&seeds_path));
    let total_start = Instant::now();

    // =========================================================================
    // PANEL 1A: Low-Round MiMC Algebraic Attack (Univariate CZ + Live msolve F4)
    // =========================================================================
    let p1a_start = Instant::now();
    let mut rng_mimc_p = SplitMix64::new(cfg.streams["panel1a_mimc_primes"]);
    let mut rng_mimc_k = SplitMix64::new(cfg.streams["panel1a_mimc_keys"]);
    let mut rng_mimc_c = SplitMix64::new(cfg.streams["panel1a_mimc_consts"]);

    let mut mimc_rows_json = Vec::new();
    let mut mimc_total = 0usize;
    let mut mimc_poly_recovered = 0usize;
    let mut mimc_msolve_recovered = 0usize;
    let mut mimc_exact_deg_ok = 0usize;
    let mut mimc_min_sqrt_ratio = f64::INFINITY;
    let mut mimc_max_msolve_ms = 0.0f64;

    for &pbits in &cfg.mimc_prime_bits {
        for pidx in 0..cfg.mimc_primes_per_bit {
            let p = sample_prime_bits(&mut rng_mimc_p, pbits, true, false);
            for &r in &cfg.mimc_rounds {
                let expected_deg = 3usize.pow(r as u32);
                let mut consts = vec![0u64; r];
                for c in consts.iter_mut().skip(1) {
                    *c = 1 + rng_mimc_c.gen_range(p - 1);
                }
                let secret_k = 1 + rng_mimc_k.gen_range(p - 1);
                let x1 = 1 + rng_mimc_k.gen_range(p - 1);
                let mut x2 = 1 + rng_mimc_k.gen_range(p - 1);
                if x2 == x1 {
                    x2 = mod_add(x1, 1, p);
                }
                let y1 = mimc_eval(x1, secret_k, &consts, p);
                let y2 = mimc_eval(x2, secret_k, &consts, p);

                // Method 1: Exact univariate polynomial + Cantor-Zassenhaus
                let poly = mimc_poly_in_k(x1, y1, &consts, p);
                let deg = poly.degree();
                if deg == expected_deg {
                    mimc_exact_deg_ok += 1;
                }
                let (roots, _cz_ops) = poly.find_roots_fp(&mut rng_mimc_k);
                let poly_rec = roots
                    .iter()
                    .copied()
                    .find(|&cand| mimc_eval(x2, cand, &consts, p) == y2);
                let poly_ok = poly_rec == Some(secret_k);
                if poly_ok {
                    mimc_poly_recovered += 1;
                }

                // Method 2: Live msolve F4 on quadratic MiMC R1CS (2 pairs)
                let (ms_inp, nvars, neqs) =
                    build_mimc_msolve_input(p, &consts, &[(x1, y1), (x2, y2)]);
                let ms_tag = format!("mimc_{pbits}_{pidx}_r{r}");
                let ms_res = run_msolve_system(
                    &ms_inp,
                    p,
                    cfg.msolve_hash_bits,
                    cfg.msolve_timeout_ms,
                    &ms_tag,
                );
                let ms_k = ms_res.var_values.get("k").copied();
                let ms_ok = ms_res.solved && ms_k == Some(secret_k);
                if ms_ok {
                    mimc_msolve_recovered += 1;
                }
                if ms_res.wall_ms > mimc_max_msolve_ms {
                    mimc_max_msolve_ms = ms_res.wall_ms;
                }

                let sqrt_p = (p as f64).sqrt();
                let sqrt_over_deg = sqrt_p / (deg as f64);
                if pbits >= 20 && sqrt_over_deg < mimc_min_sqrt_ratio {
                    mimc_min_sqrt_ratio = sqrt_over_deg;
                }
                mimc_total += 1;

                mimc_rows_json.push(format!(
                    "{{\"prime_bits\":{},\"p\":{},\"rounds\":{},\"expected_deg\":{},\"measured_deg\":{},\"sqrt_p\":{},\"sqrt_over_deg\":{},\"poly_recovered\":{},\"msolve_recovered\":{},\"msolve_wall_ms\":{},\"msolve_nvars\":{},\"msolve_neqs\":{},\"msolve_max_deg\":{},\"msolve_mat_rows\":{},\"msolve_mat_cols\":{}}}",
                    pbits,
                    p,
                    r,
                    expected_deg,
                    deg,
                    json_f64(sqrt_p),
                    json_f64(sqrt_over_deg),
                    poly_ok,
                    ms_ok,
                    json_f64(ms_res.wall_ms),
                    nvars,
                    neqs,
                    ms_res.max_f4_deg,
                    ms_res.max_mat_rows,
                    ms_res.max_mat_cols
                ));
            }
        }
    }
    let p1a_ms = p1a_start.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 2 + PANEL 1B (Cuspidal Cubic Control on the exact same 28 primes)
    // =========================================================================
    let p2_start = Instant::now();
    let mut rng_lw_gen = SplitMix64::new(cfg.streams["panel2_lw_curves_generic"]);
    let mut rng_lw_j0 = SplitMix64::new(cfg.streams["panel2_lw_curves_j0"]);

    let mut lw_curves: Vec<Curve> = Vec::new();
    let mut lw_bits_list: Vec<u32> = Vec::new();
    for &b in &cfg.lw_bits {
        for _ in 0..cfg.lw_generic_per_bit {
            lw_curves.push(sample_prime_order_curve(&mut rng_lw_gen, b, 10, false));
            lw_bits_list.push(b);
        }
        for _ in 0..cfg.lw_j0_per_bit {
            lw_curves.push(sample_prime_order_curve(&mut rng_lw_j0, b, 10, true));
            lw_bits_list.push(b);
        }
    }

    // Panel 1B: Cuspidal cubic y^2 = x^3 on all 28 primes
    let mut cuspidal_rows_json = Vec::new();
    let mut cuspidal_all_deg1 = true;
    let mut cuspidal_all_verified = true;
    let mut cuspidal_min_ratio = f64::INFINITY;
    let mut cuspidal_max_ratio = 0.0f64;

    for (&b, &curve) in lw_bits_list.iter().zip(lw_curves.iter()) {
        let p = curve.p;
        let m_cusp = (p - 1) as usize;
        let mut us = Vec::with_capacity(m_cusp);
        let mut ks = Vec::with_capacity(m_cusp);
        for k in 1..p {
            // [k]P = (k^{-2}, k^{-3}) on y^2 = x^3; psi(x, y) = x / y = k mod p
            let k_inv = mod_inv(k, p).expect("nonzero k mod p");
            let k_inv2 = mod_mul(k_inv, k_inv, p);
            let k_inv3 = mod_mul(k_inv2, k_inv, p);
            // Verify point lies on y^2 = x^3
            assert_eq!(
                mod_mul(k_inv3, k_inv3, p),
                mod_mul(mod_mul(k_inv2, k_inv2, p), k_inv2, p)
            );
            let u = mod_mul(k_inv2, mod_inv(k_inv3, p).expect("nonzero y"), p);
            us.push(u);
            ks.push(k);
        }
        let poly = newton_interpolate_multi(&us, &[ks.clone()], p)
            .pop()
            .expect("cuspidal poly");
        let deg = poly.degree();
        let all_ok = us
            .iter()
            .zip(ks.iter())
            .all(|(&u, &k)| poly.eval(u) == k % p);
        if deg != 1 {
            cuspidal_all_deg1 = false;
        }
        if !all_ok {
            cuspidal_all_verified = false;
        }
        let ratio = (deg as f64) / ((m_cusp - 1) as f64);
        cuspidal_min_ratio = cuspidal_min_ratio.min(ratio);
        cuspidal_max_ratio = cuspidal_max_ratio.max(ratio);
        cuspidal_rows_json.push(format!(
            "{{\"bits\":{},\"p\":{},\"num_points\":{},\"interp_deg\":{},\"deg_ratio\":{},\"all_verified\":{}}}",
            b,
            p,
            m_cusp,
            deg,
            json_f64(ratio),
            all_ok
        ));
    }

    // Panel 2: Exact Lange-Winterhof univariate & bivariate interpolation on all 28 prime-order curves
    let mut lw_rows_json = Vec::new();
    let mut lw_all_eval_ok = true;
    let mut lw_all_above_bound = true;
    let mut lw_all_h0_deg0 = true;
    let mut sum_ratio_f = 0.0f64;
    let mut sum_ratio_g = 0.0f64;
    let mut sum_ratio_h1 = 0.0f64;
    let mut sum_ratio_hsq0 = 0.0f64;
    let mut sum_ratio_hsq1 = 0.0f64;
    let mut min_ratio_f = f64::INFINITY;
    let mut min_ratio_h1 = f64::INFINITY;
    let mut sum_density_f = 0.0f64;
    let mut sum_expected_density = 0.0f64;

    for (&b, &curve) in lw_bits_list.iter().zip(lw_curves.iter()) {
        let p = curve.p;
        let n = curve.order;
        let m = ((n - 1) / 2) as usize;
        let inv2 = mod_inv(2, p).expect("odd prime");

        let mut xs = Vec::with_capacity(m);
        let mut ys_coord = Vec::with_capacity(m);
        let mut y_fmin = Vec::with_capacity(m);
        let mut y_gk2 = Vec::with_capacity(m);
        let mut y_h0 = Vec::with_capacity(m);
        let mut y_h1 = Vec::with_capacity(m);
        let mut y_hsq0 = Vec::with_capacity(m);
        let mut y_hsq1 = Vec::with_capacity(m);

        let mut cur = curve.gen;
        for k in 1..=(m as u64) {
            let (xk, yk) = match cur {
                Point::Affine(x, y) => (x, y),
                Point::Inf => panic!("unexpected Inf at k={k}"),
            };
            xs.push(xk);
            ys_coord.push(yk);

            let k_mod_p = k % p;
            let nk_mod_p = (n - k) % p;
            let k2_mod_n = ((u128::from(k) * u128::from(k)) % u128::from(n)) as u64;
            let inv_2y = mod_inv(mod_mul(2, yk, p), p).expect("nonzero 2y");

            // f(x_k) = min(k, N-k) mod p = k mod p (for k <= M)
            y_fmin.push(k_mod_p);
            // g(x_k) = (k^2 mod N) mod p (strictly single-valued on {k, N-k})
            y_gk2.push(k2_mod_n % p);
            // Bivariate h(x, y) = h0(x) + y*h1(x) = k mod p on all N-1 points
            let h0_val = mod_mul(mod_add(k_mod_p, nk_mod_p, p), inv2, p);
            let h1_val = mod_mul(mod_sub(k_mod_p, nk_mod_p, p), inv_2y, p);
            y_h0.push(h0_val);
            y_h1.push(h1_val);
            // Non-symmetric bivariate h_sq(x, y) = k^2 mod p on all N-1 points
            let k_sq = mod_mul(k_mod_p, k_mod_p, p);
            let nk_sq = mod_mul(nk_mod_p, nk_mod_p, p);
            let hsq0_val = mod_mul(mod_add(k_sq, nk_sq, p), inv2, p);
            let hsq1_val = mod_mul(mod_sub(k_sq, nk_sq, p), inv_2y, p);
            y_hsq0.push(hsq0_val);
            y_hsq1.push(hsq1_val);

            cur = curve.add(cur, curve.gen);
        }

        let polys = newton_interpolate_multi(
            &xs,
            &[y_fmin, y_gk2, y_h0, y_h1, y_hsq0, y_hsq1],
            p,
        );
        let p_f = &polys[0];
        let p_g = &polys[1];
        let p_h0 = &polys[2];
        let p_h1 = &polys[3];
        let p_hsq0 = &polys[4];
        let p_hsq1 = &polys[5];

        // Verify 100% of all N-1 affine points!
        let mut eval_ok = true;
        for idx in 0..m {
            let k = (idx as u64) + 1;
            let xk = xs[idx];
            let yk = ys_coord[idx];
            let neg_yk = mod_neg(yk, p);
            let k_mod_p = k % p;
            let nk_mod_p = (n - k) % p;
            let k2_mod_n = (((u128::from(k) * u128::from(k)) % u128::from(n)) as u64) % p;

            if p_f.eval(xk) != k_mod_p || p_g.eval(xk) != k2_mod_n {
                eval_ok = false;
                break;
            }
            let h0v = p_h0.eval(xk);
            let h1v = p_h1.eval(xk);
            let pos_val = mod_add(h0v, mod_mul(yk, h1v, p), p);
            let neg_val = mod_add(h0v, mod_mul(neg_yk, h1v, p), p);
            if pos_val != k_mod_p || neg_val != nk_mod_p {
                eval_ok = false;
                break;
            }
            let sq0v = p_hsq0.eval(xk);
            let sq1v = p_hsq1.eval(xk);
            let pos_sq = mod_add(sq0v, mod_mul(yk, sq1v, p), p);
            let neg_sq = mod_add(sq0v, mod_mul(neg_yk, sq1v, p), p);
            if pos_sq != mod_mul(k_mod_p, k_mod_p, p)
                || neg_sq != mod_mul(nk_mod_p, nk_mod_p, p)
            {
                eval_ok = false;
                break;
            }
        }
        if !eval_ok {
            lw_all_eval_ok = false;
        }

        let max_deg = m - 1;
        let lw_lb = ((n - 1) / 8) as usize;
        if p_f.degree() < lw_lb || p_g.degree() < lw_lb || p_h1.degree() < lw_lb {
            lw_all_above_bound = false;
        }
        if p_h0.degree() != 0 {
            lw_all_h0_deg0 = false;
        }

        let rf = (p_f.degree() as f64) / (max_deg as f64);
        let rg = (p_g.degree() as f64) / (max_deg as f64);
        let rh1 = (p_h1.degree() as f64) / (max_deg as f64);
        let rhsq0 = (p_hsq0.degree() as f64) / (max_deg as f64);
        let rhsq1 = (p_hsq1.degree() as f64) / (max_deg as f64);
        let dens_f = (p_f.nnz() as f64) / (m as f64);
        let dens_h1 = (p_h1.nnz() as f64) / (m as f64);
        let exp_dens = 1.0 - 1.0 / (p as f64);

        sum_ratio_f += rf;
        sum_ratio_g += rg;
        sum_ratio_h1 += rh1;
        sum_ratio_hsq0 += rhsq0;
        sum_ratio_hsq1 += rhsq1;
        min_ratio_f = min_ratio_f.min(rf);
        min_ratio_h1 = min_ratio_h1.min(rh1);
        sum_density_f += dens_f;
        sum_expected_density += exp_dens;

        lw_rows_json.push(format!(
            "{{\"bits\":{},\"class\":\"{}\",\"p\":{},\"n\":{},\"m\":{},\"max_deg\":{},\"lw_lb\":{},\"deg_f\":{},\"deg_g\":{},\"deg_h0\":{},\"deg_h1\":{},\"deg_hsq0\":{},\"deg_hsq1\":{},\"ratio_f\":{},\"ratio_g\":{},\"ratio_h1\":{},\"ratio_hsq0\":{},\"ratio_hsq1\":{},\"density_f\":{},\"density_h1\":{},\"expected_null_density\":{},\"all_eval_ok\":{}}}",
            b,
            if curve.is_j0 { "j0" } else { "generic" },
            p,
            n,
            m,
            max_deg,
            lw_lb,
            p_f.degree(),
            p_g.degree(),
            p_h0.degree(),
            p_h1.degree(),
            p_hsq0.degree(),
            p_hsq1.degree(),
            json_f64(rf),
            json_f64(rg),
            json_f64(rh1),
            json_f64(rhsq0),
            json_f64(rhsq1),
            json_f64(dens_f),
            json_f64(dens_h1),
            json_f64(exp_dens),
            eval_ok
        ));
    }
    let lw_count = lw_curves.len() as f64;
    let p2_ms = p2_start.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 1C: Known-Witness O(b) Shifted Double-and-Add R1CS Verification
    // =========================================================================
    let p1c_start = Instant::now();
    let mut rng_v_c = SplitMix64::new(cfg.streams["panel1c_r1cs_curves"]);
    let mut rng_v_k = SplitMix64::new(cfg.streams["panel1c_r1cs_scalars"]);

    let mut p1c_rows_json = Vec::new();
    let mut p1c_total = 0usize;
    let mut p1c_verified = 0usize;
    let mut p1c_log_b = Vec::new();
    let mut p1c_log_c = Vec::new();
    let mut p1c_log_muls = Vec::new();

    for &b in &cfg.r1cs_verify_bits {
        let min_order = 3 * (1u64 << (b - 1));
        let pbits = b + 2;
        for _ in 0..cfg.r1cs_verify_curves_per_bit {
            let curve = sample_prime_order_curve(&mut rng_v_c, pbits, min_order, false);
            let scalar = 1 + rng_v_k.gen_range((1u64 << b) - 1);
            let rep = verify_shifted_r1cs_known_witness(&curve, b, scalar);
            p1c_total += 1;
            if rep.all_satisfied {
                p1c_verified += 1;
            }
            p1c_log_b.push((b as f64).ln());
            p1c_log_c.push((rep.num_constraints as f64).ln());
            p1c_log_muls.push((rep.field_muls as f64).ln());
            p1c_rows_json.push(format!(
                "{{\"bits\":{},\"p\":{},\"n\":{},\"scalar\":{},\"constraints\":{},\"witness_vars\":{},\"satisfied\":{},\"field_muls\":{},\"field_adds\":{},\"all_satisfied\":{}}}",
                rep.bits,
                rep.prime,
                rep.order,
                rep.scalar,
                rep.num_constraints,
                rep.num_witness_vars,
                rep.satisfied,
                rep.field_muls,
                rep.field_adds,
                rep.all_satisfied
            ));
        }
    }
    let (p1c_alpha_constraints, _, p1c_r2_c) = ols_slope_intercept(&p1c_log_b, &p1c_log_c);
    let (p1c_alpha_muls, _, _) = ols_slope_intercept(&p1c_log_b, &p1c_log_muls);
    let p1c_ms = p1c_start.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 3A: Exact F_p & F_2 Multilinear Extension (MLE / Sumcheck) Mobius
    // =========================================================================
    let p3a_start = Instant::now();
    let mut rng_mle_c = SplitMix64::new(cfg.streams["panel3a_mle_curves"]);
    let mut rng_mle_null = SplitMix64::new(cfg.streams["panel3a_mle_perm_null"]);
    let mut rng_mle_lin = SplitMix64::new(cfg.streams["panel3a_mle_lin_ctrl"]);

    let mut mle_rows_json = Vec::new();
    let mut mle_total = 0usize;
    let mut mle_fp_full_deg_count = 0usize;
    let mut mle_all_roundtrip_ok = true;
    let mut mle_all_lin_deg1 = true;
    let mut mle_fp_z_sum = 0.0f64;
    let mut mle_f2_lsb_dens_sum = 0.0f64;
    let mut mle_f2_msb_dens_sum = 0.0f64;
    let mut mle_fp_high_dens_sum = 0.0f64;
    let mut mle_fp_null_high_dens_sum = 0.0f64;

    for &b in &cfg.mle_bits {
        let min_order = 1u64 << b;
        let pbits = b + 1;
        let mut classes = vec![false; cfg.mle_generic_per_bit];
        classes.extend(std::iter::repeat_n(true, cfg.mle_j0_per_bit));
        for j0 in classes {
            let curve = sample_prime_order_curve(&mut rng_mle_c, pbits, min_order, j0);
            let p = curve.p;
            let n_entries = 1usize << b;

            let mut t_fp = Vec::with_capacity(n_entries);
            let mut t_lsb = Vec::with_capacity(n_entries);
            let mut t_msb = Vec::with_capacity(n_entries);
            let half_p = p / 2;

            let mut cur = curve.gen;
            for _ in 0..n_entries {
                let x = match cur {
                    Point::Affine(xv, _) => xv,
                    Point::Inf => panic!("Inf inside 1..=2^b"),
                };
                t_fp.push(x);
                t_lsb.push((x & 1) as u8);
                t_msb.push(u8::from(x >= half_p));
                cur = curve.add(cur, curve.gen);
            }

            // Positive control: affine T_lin(k) = (a*k + c) mod p
            let a_lin = 1 + rng_mle_lin.gen_range(p - 1);
            let c_lin = rng_mle_lin.gen_range(p);
            let t_lin: Vec<u64> = (0..n_entries)
                .map(|k| mod_add(mod_mul(a_lin, k as u64, p), c_lin, p))
                .collect();
            let c_lin_mle = mobius_fp_forward(&t_lin, b, p);
            let (lin_deg, _, lin_nnz, _, _) = mle_fp_stats(&c_lin_mle, b);
            if lin_deg != 1 {
                mle_all_lin_deg1 = false;
            }

            // Exact F_p MLE + round-trip check
            let c_fp = mobius_fp_forward(&t_fp, b, p);
            let rt_fp = mobius_fp_inverse(&c_fp, b, p);
            let rt_fp_ok = rt_fp == t_fp;
            let (deg_fp, top_fp, nnz_fp, high_fp, total_high) = mle_fp_stats(&c_fp, b);

            // Exact F_2 ANF (LSB and MSB) + round-trip check
            let c_lsb = mobius_f2(&t_lsb, b);
            let rt_lsb_ok = mobius_f2(&c_lsb, b) == t_lsb;
            let (deg_lsb, top_lsb, nnz_lsb, high_lsb, _) = mle_f2_stats(&c_lsb, b);

            let c_msb = mobius_f2(&t_msb, b);
            let rt_msb_ok = mobius_f2(&c_msb, b) == t_msb;
            let (deg_msb, top_msb, nnz_msb, high_msb, _) = mle_f2_stats(&c_msb, b);

            if !(rt_fp_ok && rt_lsb_ok && rt_msb_ok) {
                mle_all_roundtrip_ok = false;
            }
            if deg_fp == b {
                mle_fp_full_deg_count += 1;
            }

            // Permutation null replicates for F_p high-degree density & F_2 LSB density
            let mut null_fp_high_fracs = Vec::with_capacity(cfg.mle_perm_null_replicates);
            let mut null_lsb_fracs = Vec::with_capacity(cfg.mle_perm_null_replicates);
            let mut perm_fp = t_fp.clone();
            let mut perm_lsb = t_lsb.clone();
            for _ in 0..cfg.mle_perm_null_replicates {
                rng_mle_null.shuffle(&mut perm_fp);
                let nc_fp = mobius_fp_forward(&perm_fp, b, p);
                let (_, _, _, nh, th) = mle_fp_stats(&nc_fp, b);
                null_fp_high_fracs.push((nh as f64) / (th as f64));

                rng_mle_null.shuffle(&mut perm_lsb);
                let nc_lsb = mobius_f2(&perm_lsb, b);
                let (_, _, nl, _, _) = mle_f2_stats(&nc_lsb, b);
                null_lsb_fracs.push((nl as f64) / (n_entries as f64));
            }
            let obs_fp_high = (high_fp as f64) / (total_high as f64);
            let null_fp_mean =
                null_fp_high_fracs.iter().sum::<f64>() / (null_fp_high_fracs.len() as f64);
            let null_fp_var = null_fp_high_fracs
                .iter()
                .map(|&v| (v - null_fp_mean).powi(2))
                .sum::<f64>()
                / ((null_fp_high_fracs.len().saturating_sub(1)).max(1) as f64);
            // Theoretical binomial std for uniform F_p null: sqrt((1-1/p)*(1/p)/total_high)
            let q_p = 1.0 / (p as f64);
            let theo_std_fp = ((1.0 - q_p) * q_p / (total_high as f64)).sqrt();
            let denom_std = null_fp_var.sqrt().max(theo_std_fp).max(1e-9);
            let z_fp_high = (obs_fp_high - (1.0 - q_p)) / denom_std;

            let obs_lsb_dens = (nnz_lsb as f64) / (n_entries as f64);
            let obs_msb_dens = (nnz_msb as f64) / (n_entries as f64);
            let null_lsb_mean =
                null_lsb_fracs.iter().sum::<f64>() / (null_lsb_fracs.len() as f64);
            let chi2_lsb = ((nnz_lsb as f64) - 0.5 * (n_entries as f64)).powi(2)
                / (0.25 * (n_entries as f64));

            mle_total += 1;
            mle_fp_z_sum += z_fp_high;
            mle_f2_lsb_dens_sum += obs_lsb_dens;
            mle_f2_msb_dens_sum += obs_msb_dens;
            mle_fp_high_dens_sum += obs_fp_high;
            mle_fp_null_high_dens_sum += null_fp_mean;

            mle_rows_json.push(format!(
                "{{\"bits\":{},\"class\":\"{}\",\"p\":{},\"n\":{},\"entries\":{},\"lin_ctrl_deg\":{},\"lin_ctrl_nnz\":{},\"fp_mle_deg\":{},\"fp_top_nz\":{},\"fp_density\":{},\"fp_high_density\":{},\"fp_null_high_density\":{},\"fp_expected_density\":{},\"fp_z_score\":{},\"f2_lsb_deg\":{},\"f2_lsb_top_nz\":{},\"f2_lsb_density\":{},\"f2_lsb_high_density\":{},\"f2_lsb_null_density\":{},\"f2_lsb_chi2\":{},\"f2_msb_deg\":{},\"f2_msb_top_nz\":{},\"f2_msb_density\":{},\"f2_msb_high_density\":{},\"roundtrip_ok\":{}}}",
                b,
                if j0 { "j0" } else { "generic" },
                p,
                curve.order,
                n_entries,
                lin_deg,
                lin_nnz,
                deg_fp,
                top_fp,
                json_f64((nnz_fp as f64) / (n_entries as f64)),
                json_f64(obs_fp_high),
                json_f64(null_fp_mean),
                json_f64(1.0 - q_p),
                json_f64(z_fp_high),
                deg_lsb,
                top_lsb,
                json_f64(obs_lsb_dens),
                json_f64((high_lsb as f64) / (total_high as f64)),
                json_f64(null_lsb_mean),
                json_f64(chi2_lsb),
                deg_msb,
                top_msb,
                json_f64(obs_msb_dens),
                json_f64((high_msb as f64) / (total_high as f64)),
                rt_fp_ok && rt_lsb_ok && rt_msb_ok
            ));
        }
    }
    let p3a_ms = p3a_start.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 3B: Live msolve F4 R1CS Inversion (b=3..8) + Matched BSGS/Rho (b=3..18)
    // =========================================================================
    let p3b_start = Instant::now();
    let mut rng_3b_c = SplitMix64::new(cfg.streams["panel3b_r1cs_curves"]);
    let mut rng_3b_t = SplitMix64::new(cfg.streams["panel3b_r1cs_targets"]);
    let mut rng_3b_rho = SplitMix64::new(cfg.streams["panel3b_rho_walks"]);

    let mut r1cs_inv_rows_json = Vec::new();
    let mut baseline_rows_json = Vec::new();
    let mut msolve_attempted = 0usize;
    let mut msolve_solved = 0usize;
    let mut msolve_verified = 0usize;
    let mut msolve_censored = 0usize;
    let mut bsgs_total = 0usize;
    let mut bsgs_verified = 0usize;
    let mut rho_total = 0usize;
    let mut rho_verified = 0usize;

    // Collect bit-level summaries for OLS fits
    let mut r1cs_solved_bits = Vec::new();
    let mut r1cs_solved_log2_ms = Vec::new();
    let mut r1cs_solved_log2_mat = Vec::new();
    let mut r1cs_solved_log2_rows = Vec::new();
    let mut r1cs_all_bits_including_censored = Vec::new();
    let mut r1cs_all_log2_ms = Vec::new();

    let mut base_bits_log2 = Vec::new();
    let mut base_bsgs_log2_ops = Vec::new();
    let mut base_rho_log2_ops = Vec::new();

    let mut all_bits = cfg.r1cs_msolve_bits.clone();
    all_bits.extend_from_slice(&cfg.r1cs_baseline_extra_bits);

    for &b in &all_bits {
        let is_msolve_bit = cfg.r1cs_msolve_bits.contains(&b);
        let min_order = 3 * (1u64 << (b - 1));
        let pbits = b + 2;
        let scalar_bound = 1u64 << b;

        let mut bit_ms_ms = Vec::new();
        let mut bit_ms_mat = Vec::new();
        let mut bit_ms_rows = Vec::new();
        let mut bit_ms_solved = 0usize;
        let mut bit_ms_censored = 0usize;
        let mut bit_bsgs_ops = Vec::new();
        let mut bit_rho_ops = Vec::new();

        for idx in 0..cfg.r1cs_curves_per_bit {
            let curve = sample_prime_order_curve(&mut rng_3b_c, pbits, min_order, false);
            let secret_k = 1 + rng_3b_t.gen_range(scalar_bound - 1);
            let target_q = curve.mul(secret_k, curve.gen);

            // Matched BSGS on exact b-bit scalar range [0, 2^b) (and full curve order for b >= 9)
            let bsgs_start = Instant::now();
            let (k_bsgs, ops_bsgs) = bsgs_solve(&curve, target_q, scalar_bound);
            let bsgs_ms = bsgs_start.elapsed().as_secs_f64() * 1000.0;
            let bsgs_ok = k_bsgs == secret_k && curve.mul(k_bsgs, curve.gen) == target_q;
            bsgs_total += 1;
            if bsgs_ok {
                bsgs_verified += 1;
            }
            bit_bsgs_ops.push(ops_bsgs as f64);

            // Matched cycle-free Teske W=16 Pollard rho on full prime-order curve E(F_p)
            let rho_start = Instant::now();
            let (k_rho, ops_rho, restarts) =
                pollard_rho_solve(&curve, target_q, cfg.rho_walk_width, &mut rng_3b_rho);
            let rho_ms = rho_start.elapsed().as_secs_f64() * 1000.0;
            let rho_ok = k_rho == secret_k && curve.mul(k_rho, curve.gen) == target_q;
            rho_total += 1;
            if rho_ok {
                rho_verified += 1;
            }
            bit_rho_ops.push(ops_rho as f64);

            baseline_rows_json.push(format!(
                "{{\"bits\":{},\"idx\":{},\"p\":{},\"n\":{},\"bsgs_ops\":{},\"bsgs_ms\":{},\"bsgs_ok\":{},\"rho_ops\":{},\"rho_ms\":{},\"rho_restarts\":{},\"rho_ok\":{},\"s_rho\":{}}}",
                b,
                idx,
                curve.p,
                curve.order,
                ops_bsgs,
                json_f64(bsgs_ms),
                bsgs_ok,
                ops_rho,
                json_f64(rho_ms),
                restarts,
                rho_ok,
                json_f64((ops_rho as f64) / (curve.order as f64).sqrt())
            ));

            if is_msolve_bit {
                msolve_attempted += 1;
                let (ms_inp, nvars, neqs) = build_r1cs_msolve_input(&curve, b, target_q);
                let tag = format!("r1cs_b{b}_{idx}");
                let ms_res = run_msolve_system(
                    &ms_inp,
                    curve.p,
                    cfg.msolve_hash_bits,
                    cfg.msolve_timeout_ms,
                    &tag,
                );
                let mut rec_k = 0u64;
                let mut bits_ok = ms_res.solved;
                if ms_res.solved {
                    for j in 0..b {
                        if let Some(&val) = ms_res.var_values.get(&format!("k{j}")) {
                            if val <= 1 {
                                rec_k |= val << j;
                            } else {
                                bits_ok = false;
                            }
                        } else {
                            bits_ok = false;
                        }
                    }
                }
                let ver_ok = bits_ok && rec_k == secret_k && curve.mul(rec_k, curve.gen) == target_q;
                let status_str = if ms_res.timed_out {
                    msolve_censored += 1;
                    bit_ms_censored += 1;
                    "timeout_censored"
                } else if ver_ok {
                    msolve_solved += 1;
                    msolve_verified += 1;
                    bit_ms_solved += 1;
                    bit_ms_ms.push(ms_res.wall_ms);
                    bit_ms_mat.push((ms_res.max_mat_rows as f64) * (ms_res.max_mat_cols as f64));
                    bit_ms_rows.push(ms_res.rows_reduced as f64);
                    "solved"
                } else {
                    "unsolved"
                };

                r1cs_inv_rows_json.push(format!(
                    "{{\"bits\":{},\"idx\":{},\"p\":{},\"n\":{},\"nvars\":{},\"neqs\":{},\"status\":\"{}\",\"verified\":{},\"wall_ms\":{},\"cpu_ms\":{},\"la_ms\":{},\"max_f4_deg\":{},\"max_mat_rows\":{},\"max_mat_cols\":{},\"rows_reduced\":{},\"basis_size\":{},\"bsgs_ops\":{},\"bsgs_ms\":{},\"rho_ops\":{},\"rho_ms\":{}}}",
                    b,
                    idx,
                    curve.p,
                    curve.order,
                    nvars,
                    neqs,
                    status_str,
                    ver_ok,
                    json_f64(ms_res.wall_ms),
                    json_f64(ms_res.cpu_ms),
                    json_f64(ms_res.la_ms),
                    ms_res.max_f4_deg,
                    ms_res.max_mat_rows,
                    ms_res.max_mat_cols,
                    ms_res.rows_reduced,
                    ms_res.basis_size,
                    ops_bsgs,
                    json_f64(bsgs_ms),
                    ops_rho,
                    json_f64(rho_ms)
                ));
            }
        }

        let mean_bsgs = bit_bsgs_ops.iter().sum::<f64>() / (bit_bsgs_ops.len() as f64);
        let mean_rho = bit_rho_ops.iter().sum::<f64>() / (bit_rho_ops.len() as f64);
        if b >= 8 {
            // Fit asymptotic scaling on b >= 8 (avoids small-b 2*W precomp constant dominating rho)
            base_bits_log2.push(b as f64);
            base_bsgs_log2_ops.push(mean_bsgs.log2());
            base_rho_log2_ops.push(mean_rho.log2());
        }

        if is_msolve_bit {
            if bit_ms_solved > 0 {
                let mean_ms = bit_ms_ms.iter().sum::<f64>() / (bit_ms_ms.len() as f64);
                let mean_mat = bit_ms_mat.iter().sum::<f64>() / (bit_ms_mat.len() as f64);
                let mean_rows = bit_ms_rows.iter().sum::<f64>() / (bit_ms_rows.len() as f64);
                r1cs_solved_bits.push(b as f64);
                r1cs_solved_log2_ms.push(mean_ms.max(0.01).log2());
                r1cs_solved_log2_mat.push(mean_mat.max(1.0).log2());
                r1cs_solved_log2_rows.push(mean_rows.max(1.0).log2());
                r1cs_all_bits_including_censored.push(b as f64);
                r1cs_all_log2_ms.push(mean_ms.max(0.01).log2());
            } else if bit_ms_censored > 0 {
                r1cs_all_bits_including_censored.push(b as f64);
                r1cs_all_log2_ms.push((cfg.msolve_timeout_ms as f64).log2());
            }
        }
    }

    let (alpha_r1cs_wall_solved, _, r2_r1cs_wall) =
        ols_slope_intercept(&r1cs_solved_bits, &r1cs_solved_log2_ms);
    let (alpha_r1cs_mat_solved, _, r2_r1cs_mat) =
        ols_slope_intercept(&r1cs_solved_bits, &r1cs_solved_log2_mat);
    let (alpha_r1cs_rows_solved, _, r2_r1cs_rows) =
        ols_slope_intercept(&r1cs_solved_bits, &r1cs_solved_log2_rows);
    let (alpha_r1cs_wall_with_censor_lb, _, _) =
        ols_slope_intercept(&r1cs_all_bits_including_censored, &r1cs_all_log2_ms);
    let (alpha_bsgs, _, r2_bsgs) = ols_slope_intercept(&base_bits_log2, &base_bsgs_log2_ops);
    let (alpha_rho, _, r2_rho) = ols_slope_intercept(&base_bits_log2, &base_rho_log2_ops);

    let p3b_ms = p3b_start.elapsed().as_secs_f64() * 1000.0;
    let total_wall_s = total_start.elapsed().as_secs_f64();

    // Assemble final JSON output
    let mut json = String::with_capacity(1 << 17);
    let _ = writeln!(json, "{{");
    let _ = writeln!(json, "  \"study_id\": \"{}\",", cfg.study_id);
    let _ = writeln!(json, "  \"total_wall_s\": {},", json_f64(total_wall_s));
    let _ = writeln!(json, "  \"panel_wall_ms\": {{");
    let _ = writeln!(json, "    \"panel1a_mimc_ms\": {},", json_f64(p1a_ms));
    let _ = writeln!(json, "    \"panel1b_and_2_lw_ms\": {},", json_f64(p2_ms));
    let _ = writeln!(json, "    \"panel1c_r1cs_verify_ms\": {},", json_f64(p1c_ms));
    let _ = writeln!(json, "    \"panel3a_mle_ms\": {},", json_f64(p3a_ms));
    let _ = writeln!(json, "    \"panel3b_r1cs_msolve_ms\": {}", json_f64(p3b_ms));
    let _ = writeln!(json, "  }},");

    // Summaries
    let _ = writeln!(json, "  \"panel1a_summary\": {{");
    let _ = writeln!(json, "    \"total_instances\": {},", mimc_total);
    let _ = writeln!(json, "    \"poly_recovered\": {},", mimc_poly_recovered);
    let _ = writeln!(json, "    \"msolve_recovered\": {},", mimc_msolve_recovered);
    let _ = writeln!(json, "    \"exact_deg_ok\": {},", mimc_exact_deg_ok);
    let _ = writeln!(
        json,
        "    \"min_sqrt_p_over_deg_20b_plus\": {},",
        json_f64(mimc_min_sqrt_ratio)
    );
    let _ = writeln!(
        json,
        "    \"max_msolve_wall_ms\": {}",
        json_f64(mimc_max_msolve_ms)
    );
    let _ = writeln!(json, "  }},");

    let _ = writeln!(json, "  \"panel1b_summary\": {{");
    let _ = writeln!(json, "    \"total_primes\": {},", lw_curves.len());
    let _ = writeln!(json, "    \"all_deg_eq_1\": {},", cuspidal_all_deg1);
    let _ = writeln!(json, "    \"all_verified\": {},", cuspidal_all_verified);
    let _ = writeln!(
        json,
        "    \"min_deg_ratio\": {},",
        json_f64(cuspidal_min_ratio)
    );
    let _ = writeln!(
        json,
        "    \"max_deg_ratio\": {}",
        json_f64(cuspidal_max_ratio)
    );
    let _ = writeln!(json, "  }},");

    let _ = writeln!(json, "  \"panel1c_summary\": {{");
    let _ = writeln!(json, "    \"total_instances\": {},", p1c_total);
    let _ = writeln!(json, "    \"all_verified_count\": {},", p1c_verified);
    let _ = writeln!(
        json,
        "    \"alpha_constraints\": {},",
        json_f64(p1c_alpha_constraints)
    );
    let _ = writeln!(json, "    \"alpha_field_muls\": {},", json_f64(p1c_alpha_muls));
    let _ = writeln!(json, "    \"r2_constraints\": {}", json_f64(p1c_r2_c));
    let _ = writeln!(json, "  }},");

    let _ = writeln!(json, "  \"panel2_summary\": {{");
    let _ = writeln!(json, "    \"total_curves\": {},", lw_curves.len());
    let _ = writeln!(json, "    \"all_eval_ok\": {},", lw_all_eval_ok);
    let _ = writeln!(
        json,
        "    \"all_above_lw_bound\": {},",
        lw_all_above_bound
    );
    let _ = writeln!(
        json,
        "    \"all_h0_deg_zero\": {},",
        lw_all_h0_deg0
    );
    let _ = writeln!(
        json,
        "    \"mean_ratio_f\": {},",
        json_f64(sum_ratio_f / lw_count)
    );
    let _ = writeln!(
        json,
        "    \"mean_ratio_g\": {},",
        json_f64(sum_ratio_g / lw_count)
    );
    let _ = writeln!(
        json,
        "    \"mean_ratio_h1\": {},",
        json_f64(sum_ratio_h1 / lw_count)
    );
    let _ = writeln!(
        json,
        "    \"mean_ratio_hsq0\": {},",
        json_f64(sum_ratio_hsq0 / lw_count)
    );
    let _ = writeln!(
        json,
        "    \"mean_ratio_hsq1\": {},",
        json_f64(sum_ratio_hsq1 / lw_count)
    );
    let _ = writeln!(json, "    \"min_ratio_f\": {},", json_f64(min_ratio_f));
    let _ = writeln!(json, "    \"min_ratio_h1\": {},", json_f64(min_ratio_h1));
    let _ = writeln!(
        json,
        "    \"mean_density_f\": {},",
        json_f64(sum_density_f / lw_count)
    );
    let _ = writeln!(
        json,
        "    \"mean_expected_null_density\": {}",
        json_f64(sum_expected_density / lw_count)
    );
    let _ = writeln!(json, "  }},");

    let mle_cnt_f = mle_total as f64;
    let _ = writeln!(json, "  \"panel3a_summary\": {{");
    let _ = writeln!(json, "    \"total_curves\": {},", mle_total);
    let _ = writeln!(
        json,
        "    \"fp_full_deg_b_count\": {},",
        mle_fp_full_deg_count
    );
    let _ = writeln!(
        json,
        "    \"all_roundtrip_ok\": {},",
        mle_all_roundtrip_ok
    );
    let _ = writeln!(
        json,
        "    \"all_linear_ctrl_deg_1\": {},",
        mle_all_lin_deg1
    );
    let _ = writeln!(
        json,
        "    \"mean_fp_high_density\": {},",
        json_f64(mle_fp_high_dens_sum / mle_cnt_f)
    );
    let _ = writeln!(
        json,
        "    \"mean_fp_null_high_density\": {},",
        json_f64(mle_fp_null_high_dens_sum / mle_cnt_f)
    );
    let _ = writeln!(
        json,
        "    \"mean_fp_z_score\": {},",
        json_f64(mle_fp_z_sum / mle_cnt_f)
    );
    let _ = writeln!(
        json,
        "    \"mean_f2_lsb_density\": {},",
        json_f64(mle_f2_lsb_dens_sum / mle_cnt_f)
    );
    let _ = writeln!(
        json,
        "    \"mean_f2_msb_density\": {}",
        json_f64(mle_f2_msb_dens_sum / mle_cnt_f)
    );
    let _ = writeln!(json, "  }},");

    let _ = writeln!(json, "  \"panel3b_summary\": {{");
    let _ = writeln!(json, "    \"msolve_attempted\": {},", msolve_attempted);
    let _ = writeln!(json, "    \"msolve_solved\": {},", msolve_solved);
    let _ = writeln!(json, "    \"msolve_verified\": {},", msolve_verified);
    let _ = writeln!(json, "    \"msolve_censored\": {},", msolve_censored);
    let _ = writeln!(json, "    \"msolve_timeout_ms\": {},", cfg.msolve_timeout_ms);
    let _ = writeln!(
        json,
        "    \"alpha_r1cs_wall_solved\": {},",
        json_f64(alpha_r1cs_wall_solved)
    );
    let _ = writeln!(
        json,
        "    \"r2_r1cs_wall_solved\": {},",
        json_f64(r2_r1cs_wall)
    );
    let _ = writeln!(
        json,
        "    \"alpha_r1cs_mat_solved\": {},",
        json_f64(alpha_r1cs_mat_solved)
    );
    let _ = writeln!(
        json,
        "    \"r2_r1cs_mat_solved\": {},",
        json_f64(r2_r1cs_mat)
    );
    let _ = writeln!(
        json,
        "    \"alpha_r1cs_rows_solved\": {},",
        json_f64(alpha_r1cs_rows_solved)
    );
    let _ = writeln!(
        json,
        "    \"r2_r1cs_rows_solved\": {},",
        json_f64(r2_r1cs_rows)
    );
    let _ = writeln!(
        json,
        "    \"alpha_r1cs_wall_with_censor_lb\": {},",
        json_f64(alpha_r1cs_wall_with_censor_lb)
    );
    let _ = writeln!(json, "    \"bsgs_total\": {},", bsgs_total);
    let _ = writeln!(json, "    \"bsgs_verified\": {},", bsgs_verified);
    let _ = writeln!(json, "    \"alpha_bsgs\": {},", json_f64(alpha_bsgs));
    let _ = writeln!(json, "    \"r2_bsgs\": {},", json_f64(r2_bsgs));
    let _ = writeln!(json, "    \"rho_total\": {},", rho_total);
    let _ = writeln!(json, "    \"rho_verified\": {},", rho_verified);
    let _ = writeln!(json, "    \"alpha_rho\": {},", json_f64(alpha_rho));
    let _ = writeln!(json, "    \"r2_rho\": {}", json_f64(r2_rho));
    let _ = writeln!(json, "  }},");

    let _ = writeln!(json, "  \"panel1a_rows\": [");
    let _ = writeln!(json, "    {}", mimc_rows_json.join(",\n    "));
    let _ = writeln!(json, "  ],");
    let _ = writeln!(json, "  \"panel1b_rows\": [");
    let _ = writeln!(json, "    {}", cuspidal_rows_json.join(",\n    "));
    let _ = writeln!(json, "  ],");
    let _ = writeln!(json, "  \"panel1c_rows\": [");
    let _ = writeln!(json, "    {}", p1c_rows_json.join(",\n    "));
    let _ = writeln!(json, "  ],");
    let _ = writeln!(json, "  \"panel2_rows\": [");
    let _ = writeln!(json, "    {}", lw_rows_json.join(",\n    "));
    let _ = writeln!(json, "  ],");
    let _ = writeln!(json, "  \"panel3a_rows\": [");
    let _ = writeln!(json, "    {}", mle_rows_json.join(",\n    "));
    let _ = writeln!(json, "  ],");
    let _ = writeln!(json, "  \"panel3b_r1cs_rows\": [");
    let _ = writeln!(json, "    {}", r1cs_inv_rows_json.join(",\n    "));
    let _ = writeln!(json, "  ],");
    let _ = writeln!(json, "  \"panel3b_baseline_rows\": [");
    let _ = writeln!(json, "    {}", baseline_rows_json.join(",\n    "));
    let _ = writeln!(json, "  ]");
    let _ = writeln!(json, "}}");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, json).expect("write results.json");

    eprintln!(
        "Wave 57B complete in {:.2}s: MiMC {}/{} (msolve {}/{}), Cuspidal deg1={}, R1CS-verify {}/{}, LW 28 eval_ok={}, MLE full_deg={}/{}, msolve-R1CS solved={}/{} (censored={}), BSGS {}/{}, Rho {}/{}",
        total_wall_s,
        mimc_poly_recovered,
        mimc_total,
        mimc_msolve_recovered,
        mimc_total,
        cuspidal_all_deg1,
        p1c_verified,
        p1c_total,
        lw_all_eval_ok,
        mle_fp_full_deg_count,
        mle_total,
        msolve_solved,
        msolve_attempted,
        msolve_censored,
        bsgs_verified,
        bsgs_total,
        rho_verified,
        rho_total
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fast_prime_order_matches_exact_count() {
        let mut rng = SplitMix64::new(98765);
        for _ in 0..8 {
            let p = sample_prime_bits(&mut rng, 15, false, false);
            for _ in 0..5 {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                let disc = mod_add(
                    mod_mul(4, mod_mul(mod_mul(a, a, p), a, p), p),
                    mod_mul(27, mod_mul(b, b, p), p),
                    p,
                );
                if disc == 0 {
                    continue;
                }
                if let Some(gen) = curve::find_first_point(p, a, b) {
                    let exact = curve::count_points_exact(p, a, b);
                    let fast = curve::fast_prime_order_check(p, a, b, gen);
                    if arith::is_prime_u64(exact) {
                        assert_eq!(fast, Some(exact));
                    } else {
                        assert_eq!(fast, None);
                    }
                }
            }
        }
    }

    #[test]
    fn test_jacobi_matches_euler_legendre() {
        for p in [101u64, 1009, 65537] {
            for a in 0..p.min(200) {
                let expected = if a == 0 {
                    0
                } else if arith::mod_pow(a, (p - 1) / 2, p) == 1 {
                    1
                } else {
                    -1
                };
                assert_eq!(arith::legendre(a, p), expected);
            }
        }
    }

    #[test]
    fn test_mimc_poly_and_msolve_recovery() {
        let p = 65537u64; // gcd(3, 65536) == 1
        let consts = [0u64, 17, 42];
        let k = 12345u64;
        let x1 = 100u64;
        let x2 = 200u64;
        let y1 = mimc_eval(x1, k, &consts, p);
        let y2 = mimc_eval(x2, k, &consts, p);

        let poly = mimc_poly_in_k(x1, y1, &consts, p);
        assert_eq!(poly.degree(), 27);
        let mut rng = SplitMix64::new(42);
        let (roots, _) = poly.find_roots_fp(&mut rng);
        assert!(roots.contains(&k));

        let (inp, _, _) = build_mimc_msolve_input(p, &consts, &[(x1, y1), (x2, y2)]);
        let res = run_msolve_system(&inp, p, 12, 2000, "ut_mimc");
        assert!(res.solved);
        assert_eq!(res.var_values.get("k"), Some(&k));
    }

    #[test]
    fn test_newton_interpolation_cuspidal_and_curve() {
        let p = 101u64;
        let mut us = Vec::new();
        let mut ks = Vec::new();
        for k in 1..p {
            let ki = mod_inv(k, p).unwrap();
            let x = mod_mul(ki, ki, p);
            let y = mod_mul(x, ki, p);
            us.push(mod_mul(x, mod_inv(y, p).unwrap(), p));
            ks.push(k);
        }
        let poly = newton_interpolate_multi(&us, &[ks.clone()], p)
            .pop()
            .unwrap();
        assert_eq!(poly.degree(), 1);
        for (&u, &k) in us.iter().zip(ks.iter()) {
            assert_eq!(poly.eval(u), k);
        }
    }

    #[test]
    fn test_mobius_fp_and_f2_roundtrip_and_linear_control() {
        let p = 257u64;
        let b = 6u32;
        let n = 1usize << b;
        let mut rng = SplitMix64::new(77);
        let tbl: Vec<u64> = (0..n).map(|_| rng.gen_range(p)).collect();
        let c = mobius_fp_forward(&tbl, b, p);
        assert_eq!(mobius_fp_inverse(&c, b, p), tbl);

        let lin: Vec<u64> = (0..n).map(|k| mod_add(mod_mul(13, k as u64, p), 5, p)).collect();
        let c_lin = mobius_fp_forward(&lin, b, p);
        let (deg, _, _, _, _) = mle_fp_stats(&c_lin, b);
        assert_eq!(deg, 1);

        let f2: Vec<u8> = tbl.iter().map(|&v| (v & 1) as u8).collect();
        let anf = mobius_f2(&f2, b);
        assert_eq!(mobius_f2(&anf, b), f2);
    }

    #[test]
    fn test_shifted_r1cs_verify_and_msolve_b3() {
        let mut rng = SplitMix64::new(1234);
        let b = 3u32;
        let curve = sample_prime_order_curve(&mut rng, b + 2, 3 * (1u64 << (b - 1)), false);
        let k = 5u64;
        let rep = verify_shifted_r1cs_known_witness(&curve, b, k);
        assert!(rep.all_satisfied);
        assert_eq!(rep.num_constraints, 21);

        let q = curve.mul(k, curve.gen);
        let (inp, _, _) = build_r1cs_msolve_input(&curve, b, q);
        let res = run_msolve_system(&inp, curve.p, 12, 2000, "ut_r1cs_b3");
        assert!(res.solved);
        let mut rec = 0u64;
        for j in 0..b {
            rec |= res.var_values[&format!("k{j}")] << j;
        }
        assert_eq!(rec, k);
        assert_eq!(curve.mul(rec, curve.gen), q);

        let (k_bsgs, _) = bsgs_solve(&curve, q, 1 << b);
        assert_eq!(k_bsgs, k);
        let (k_rho, _, _) = pollard_rho_solve(&curve, q, 16, &mut rng);
        assert_eq!(k_rho, k);
    }
}
