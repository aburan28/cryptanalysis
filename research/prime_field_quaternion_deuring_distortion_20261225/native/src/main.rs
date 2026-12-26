#![forbid(unsafe_code)]

mod curve;
mod field;
mod klpt;
mod mov_ic;
mod pairing;
mod rho;
mod semaev_ic;
mod stats;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use curve::{EcFp, EcFp2, EcFp3E0, PtFp, PtFp2};
use field::{
    canonical_qnr, find_irred_cubic_c, fundamental_discriminant, is_prime_u64, mul_mod, Fp2,
    SplitMix64,
};
use klpt::{solve_klpt_quat_norm, solve_ord_rank2_norm};
use mov_ic::solve_e0_mov_ic;
use pairing::weil_pairing;
use rho::solve_rho_neg_w16;
use semaev_ic::solve_ord_semaev_s3_ic;
use stats::{ols_fit, ols_to_json};

struct SeedsConfig {
    ss_curve_gen: u64,
    ss_quat_audit: u64,
    ss_fp3_audit: u64,
    ss_pairing_audit: u64,
    ss_mov_targets: u64,
    ss_mov_ic: u64,
    ss_rho_walks: u64,
    klpt_prime_gen: u64,
    klpt_cornacchia: u64,
    klpt_verify_pts: u64,
    ord_curve_gen: u64,
    ord_frob_pairing: u64,
    ord_rho_targets: u64,
    ord_rho_walks: u64,
    ord_ic_targets: u64,
    ord_ic_relations: u64,
    ss_bit_rungs: Vec<u32>,
    ss_curves_per_rung: usize,
    quat_points_per_curve: usize,
    fp3_points_per_curve: usize,
    pairing_points_per_curve: usize,
    mov_targets_per_curve: usize,
    rho_walk_width: usize,
    klpt_bit_rungs: Vec<u32>,
    klpt_primes_per_rung: usize,
    klpt_pow2_targets_per_prime: usize,
    klpt_smooth_targets_per_prime: usize,
    klpt_verify_points_per_sol: usize,
    klpt_max_trials: usize,
    ord_bit_rungs: Vec<u32>,
    ord_curves_per_rung: usize,
    ord_frob_points_per_curve: usize,
    ord_pairing_checks_per_curve: usize,
    ord_rho_targets_per_curve: usize,
    ord_ic_curves_per_rung: usize,
    ord_ic_targets_per_curve: usize,
}

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{}\":", key);
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {}", key));
    let rest = json[pos + needle.len()..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("bad u64 for {}", key))
}

fn extract_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{}\":", key);
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest.find(']').expect("missing ]");
    rest[lb + 1..rb]
        .split(',')
        .map(|s| s.trim().parse::<u32>().expect("bad array int"))
        .collect()
}

fn parse_seeds(path: &str) -> SeedsConfig {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("read {}: {}", path, e));
    SeedsConfig {
        ss_curve_gen: extract_u64(&text, "ss_curve_gen"),
        ss_quat_audit: extract_u64(&text, "ss_quat_audit"),
        ss_fp3_audit: extract_u64(&text, "ss_fp3_audit"),
        ss_pairing_audit: extract_u64(&text, "ss_pairing_audit"),
        ss_mov_targets: extract_u64(&text, "ss_mov_targets"),
        ss_mov_ic: extract_u64(&text, "ss_mov_ic"),
        ss_rho_walks: extract_u64(&text, "ss_rho_walks"),
        klpt_prime_gen: extract_u64(&text, "klpt_prime_gen"),
        klpt_cornacchia: extract_u64(&text, "klpt_cornacchia"),
        klpt_verify_pts: extract_u64(&text, "klpt_verify_pts"),
        ord_curve_gen: extract_u64(&text, "ord_curve_gen"),
        ord_frob_pairing: extract_u64(&text, "ord_frob_pairing"),
        ord_rho_targets: extract_u64(&text, "ord_rho_targets"),
        ord_rho_walks: extract_u64(&text, "ord_rho_walks"),
        ord_ic_targets: extract_u64(&text, "ord_ic_targets"),
        ord_ic_relations: extract_u64(&text, "ord_ic_relations"),
        ss_bit_rungs: extract_u32_array(&text, "ss_bit_rungs"),
        ss_curves_per_rung: extract_u64(&text, "ss_curves_per_rung") as usize,
        quat_points_per_curve: extract_u64(&text, "quat_points_per_curve") as usize,
        fp3_points_per_curve: extract_u64(&text, "fp3_points_per_curve") as usize,
        pairing_points_per_curve: extract_u64(&text, "pairing_points_per_curve") as usize,
        mov_targets_per_curve: extract_u64(&text, "mov_targets_per_curve") as usize,
        rho_walk_width: extract_u64(&text, "rho_walk_width") as usize,
        klpt_bit_rungs: extract_u32_array(&text, "klpt_bit_rungs"),
        klpt_primes_per_rung: extract_u64(&text, "klpt_primes_per_rung") as usize,
        klpt_pow2_targets_per_prime: extract_u64(&text, "klpt_pow2_targets_per_prime") as usize,
        klpt_smooth_targets_per_prime: extract_u64(&text, "klpt_smooth_targets_per_prime") as usize,
        klpt_verify_points_per_sol: extract_u64(&text, "klpt_verify_points_per_sol") as usize,
        klpt_max_trials: extract_u64(&text, "klpt_max_trials") as usize,
        ord_bit_rungs: extract_u32_array(&text, "ord_bit_rungs"),
        ord_curves_per_rung: extract_u64(&text, "ord_curves_per_rung") as usize,
        ord_frob_points_per_curve: extract_u64(&text, "ord_frob_points_per_curve") as usize,
        ord_pairing_checks_per_curve: extract_u64(&text, "ord_pairing_checks_per_curve") as usize,
        ord_rho_targets_per_curve: extract_u64(&text, "ord_rho_targets_per_curve") as usize,
        ord_ic_curves_per_rung: extract_u64(&text, "ord_ic_curves_per_rung") as usize,
        ord_ic_targets_per_curve: extract_u64(&text, "ord_ic_targets_per_curve") as usize,
    }
}

/// Generate a random exact bit-length prime p (with optional p % 4 == 3).
fn sample_prime(bit_len: u32, mod4_eq3: bool, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bit_len - 1);
    let mask = (1u64 << (bit_len - 1)) - 1;
    loop {
        let mut cand = lo | (rng.next_u64() & mask) | 1;
        if mod4_eq3 {
            cand |= 3;
        }
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Generate a supersingular E_0: y^2 = x^3 + x instance with exact b-bit prime subgroup order N
/// and p = 4 * k * N - 1 prime (p == 3 mod 4), minimal k >= 1.
fn gen_supersingular_e0(bit_len: u32, rng: &mut SplitMix64, used_p: &[u64]) -> (u64, u64, u64, PtFp) {
    loop {
        let n = sample_prime(bit_len, false, rng);
        let mut found_p = None;
        for k in 1u64..=6 {
            let p = 4 * k * n - 1;
            if is_prime_u64(p) && !used_p.contains(&p) {
                found_p = Some((p, 4 * k));
                break;
            }
        }
        if let Some((p, cof)) = found_p {
            let curve = EcFp::new(p, 1, 0);
            loop {
                let r = curve.random_point(rng);
                let g = curve.mul(r, cof);
                if g != PtFp::Inf && curve.mul(g, n) == PtFp::Inf {
                    return (p, n, cof, g);
                }
            }
        }
    }
}

/// Check that embedding degree k > 6 (i.e., p^k != 1 mod n for k = 1..=6).
fn has_embedding_deg_gt_6(p: u64, n: u64) -> bool {
    let mut cur = p % n;
    for _ in 1..=6 {
        if cur == 1 {
            return false;
        }
        cur = mul_mod(cur, p % n, n);
    }
    true
}

/// Generate an unfiltered cold ordinary prime-order E(F_p) curve at exact bit-length b.
fn gen_ordinary_curve(bit_len: u32, rng: &mut SplitMix64, used_p: &[u64]) -> (EcFp, u64, i64, PtFp) {
    loop {
        let p = sample_prime(bit_len, false, rng);
        if used_p.contains(&p) {
            continue;
        }
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let curve = EcFp::new(p, a, b);
            if !curve.discriminant_nonzero() {
                continue;
            }
            let j = curve.j_invariant();
            if j == 0 || j == 1728 % p {
                continue;
            }
            let n = curve.exact_order(rng);
            if n == p || !is_prime_u64(n) {
                continue;
            }
            let t = (p as i64 + 1) - (n as i64);
            if t == 0 || !has_embedding_deg_gt_6(p, n) {
                continue;
            }
            loop {
                let g = curve.random_point(rng);
                if g != PtFp::Inf && curve.mul(g, n) == PtFp::Inf {
                    return (curve, n, t, g);
                }
            }
        }
    }
}

fn run_study(cfg: &SeedsConfig) -> String {
    let wall_start = Instant::now();

    // =========================================================================
    // PANEL 1: Supersingular E_0(F_{p^2}) Quaternion Algebra & Distortion MOV
    // =========================================================================
    let mut rng_ss_gen = SplitMix64::new(cfg.ss_curve_gen);
    let mut rng_ss_quat = SplitMix64::new(cfg.ss_quat_audit);
    let mut rng_ss_fp3 = SplitMix64::new(cfg.ss_fp3_audit);
    let mut rng_ss_pair = SplitMix64::new(cfg.ss_pairing_audit);
    let mut rng_ss_tgt = SplitMix64::new(cfg.ss_mov_targets);
    let mut rng_ss_mov = SplitMix64::new(cfg.ss_mov_ic);
    let mut rng_ss_rho = SplitMix64::new(cfg.ss_rho_walks);

    let mut used_ss_p: Vec<u64> = Vec::new();
    let mut p1_rows_json: Vec<String> = Vec::new();

    let mut p1_quat_total = 0u64;
    let mut p1_iota_sq_ok = 0u64;
    let mut p1_pi_sq_ok = 0u64;
    let mut p1_anticomm_ok = 0u64;
    let mut p1_anticomm_strict_ne = 0u64;
    let mut p1_norm_action_ok = 0u64;
    let mut p1_fp3_total = 0u64;
    let mut p1_fp3_nonvacuous_ok = 0u64;

    let mut p1_pair_total = 0u64;
    let mut p1_pair_nondeg_ok = 0u64;
    let mut p1_pair_order_ok = 0u64;
    let mut p1_pair_bilin_ok = 0u64;
    let mut p1_pair_scalar_annih_ok = 0u64;

    let mut p1_mov_total = 0u64;
    let mut p1_mov_verified = 0u64;
    let mut p1_rho_total = 0u64;
    let mut p1_rho_verified = 0u64;

    let mut xs_ss_n: Vec<f64> = Vec::new();
    let mut ys_ss_mov: Vec<f64> = Vec::new();
    let mut ys_ss_rho: Vec<f64> = Vec::new();
    let mut mov_beats_rho_20b_ratio = 0.0f64;
    let mut mov_20b_count = 0usize;

    for &bit_len in &cfg.ss_bit_rungs {
        for idx in 0..cfg.ss_curves_per_rung {
            let (p, n, cof, gen) = gen_supersingular_e0(bit_len, &mut rng_ss_gen, &used_ss_p);
            used_ss_p.push(p);
            let curve_fp = EcFp::new(p, 1, 0);
            let curve_fp2 = EcFp2::new(p, p - 1, 1, 0);
            let gen2 = EcFp2::from_fp_pt(gen);
            let iota_g = curve_fp2.iota_e0(gen2);

            // 1A: Exact quaternion identities on E_0(F_{p^2})
            let mut c_iota_ok = 0u64;
            let mut c_pi_ok = 0u64;
            let mut c_anti_ok = 0u64;
            let mut c_norm_ok = 0u64;
            for _ in 0..cfg.quat_points_per_curve {
                let r1 = 1 + rng_ss_quat.gen_range(n - 1);
                let r2 = 1 + rng_ss_quat.gen_range(n - 1);
                let pt = curve_fp2.add(
                    curve_fp2.mul_u128(gen2, r1 as u128),
                    curve_fp2.mul_u128(iota_g, r2 as u128),
                );
                p1_quat_total += 1;

                // iota^2(P) == -P
                let ip = curve_fp2.iota_e0(pt);
                let iip = curve_fp2.iota_e0(ip);
                if iip == curve_fp2.neg(pt) {
                    p1_iota_sq_ok += 1;
                    c_iota_ok += 1;
                }

                // pi^2(P) == [-p]P
                let pip = curve_fp2.frob(pt);
                let pipip = curve_fp2.frob(pip);
                let neg_p_pt = curve_fp2.neg(curve_fp2.mul_u128(pt, p as u128));
                if pipip == neg_p_pt {
                    p1_pi_sq_ok += 1;
                    c_pi_ok += 1;
                }

                // Strict anti-commutativity: (iota o pi)(P) == -(pi o iota)(P) and != (pi o iota)(P)
                let iota_pi_p = curve_fp2.iota_e0(pip);
                let pi_iota_p = curve_fp2.frob(ip);
                if iota_pi_p == curve_fp2.neg(pi_iota_p) {
                    p1_anticomm_ok += 1;
                    c_anti_ok += 1;
                }
                if iota_pi_p != pi_iota_p {
                    p1_anticomm_strict_ne += 1;
                }

                // Euler 4-square norm action: (alpha_bar o alpha)(P) == [a^2 + b^2 + p(c^2 + d^2)]P
                let qa = (rng_ss_quat.gen_range(19) as i64) - 9;
                let qb = 1 + (rng_ss_quat.gen_range(9) as i64);
                let qc = 1 + (rng_ss_quat.gen_range(9) as i64);
                let qd = (rng_ss_quat.gen_range(19) as i64) - 9;
                let norm_val = (qa as i128) * (qa as i128)
                    + (qb as i128) * (qb as i128)
                    + (p as i128) * ((qc as i128) * (qc as i128) + (qd as i128) * (qd as i128));
                let ap = curve_fp2.apply_quat_e0(qa, qb, qc, qd, pt);
                let ab_ap = curve_fp2.apply_quat_conj_e0(qa, qb, qc, qd, ap);
                let rhs_pt = curve_fp2.mul_u128(pt, norm_val as u128);
                if ab_ap == rhs_pt {
                    p1_norm_action_ok += 1;
                    c_norm_ok += 1;
                }
            }

            // Non-vacuous pi^2(P) == [-p]P != P on E_0(F_{p^3}) \ E_0(F_p)
            let c_irred = find_irred_cubic_c(p);
            let curve_fp3 = EcFp3E0::new(p, c_irred);
            for _ in 0..cfg.fp3_points_per_curve {
                let p3 = curve_fp3.random_point_ext(&mut rng_ss_fp3);
                p1_fp3_total += 1;
                let pi2 = curve_fp3.frob(curve_fp3.frob(p3));
                let neg_p = curve_fp3.neg(curve_fp3.mul(p3, p));
                if pi2 == neg_p && pi2 != p3 {
                    p1_fp3_nonvacuous_ok += 1;
                }
            }

            // 1B: Exact distortion self-pairing e_N(P, iota(P)) != 1 + bilinearity + scalar annihilation
            let base_weil = weil_pairing(&curve_fp2, n, gen2, iota_g, &mut rng_ss_pair)
                .expect("base Weil pairing on E_0");
            for _ in 0..cfg.pairing_points_per_curve {
                let a = 1 + rng_ss_pair.gen_range(n - 1);
                let b = 1 + rng_ss_pair.gen_range(n - 1);
                let p_a = curve_fp2.mul_u128(gen2, a as u128);
                let ip_a = curve_fp2.iota_e0(p_a);
                let q_b = curve_fp2.mul_u128(iota_g, b as u128);
                let e_self = weil_pairing(&curve_fp2, n, p_a, ip_a, &mut rng_ss_pair)
                    .expect("E_0 self pairing");
                let e_ab = weil_pairing(&curve_fp2, n, p_a, q_b, &mut rng_ss_pair)
                    .expect("E_0 bilinear pairing");
                let e_scalar = weil_pairing(
                    &curve_fp2,
                    n,
                    p_a,
                    curve_fp2.mul_u128(p_a, b as u128),
                    &mut rng_ss_pair,
                )
                .expect("E_0 scalar self pairing");
                let ab_mod = mul_mod(a, b, n);
                p1_pair_total += 1;
                if !e_self.is_one() {
                    p1_pair_nondeg_ok += 1;
                }
                if e_self.pow_u128(n as u128, p, p - 1).is_one() {
                    p1_pair_order_ok += 1;
                }
                if e_ab == base_weil.pow_u128(ab_mod as u128, p, p - 1) {
                    p1_pair_bilin_ok += 1;
                }
                if e_scalar.is_one() {
                    p1_pair_scalar_annih_ok += 1;
                }
            }

            // 1C: Live Z[i] MOV IC vs matched W=16 <-1>-Pollard rho on E_0(F_p)[N]
            let mut sum_mov_ops = 0u64;
            let mut sum_mov_rel = 0u64;
            let mut sum_mov_la = 0u64;
            let mut sum_mov_ns = 0u64;
            let mut sum_rho_ops = 0u64;
            let mut sum_rho_ns = 0u64;
            let mut fb_sz_last = 0usize;
            for _ in 0..cfg.mov_targets_per_curve {
                let k_true = 2 + rng_ss_tgt.gen_range(n - 3);
                let target_q = curve_fp.mul(gen, k_true);

                let mov = solve_e0_mov_ic(
                    &curve_fp,
                    &curve_fp2,
                    n,
                    gen,
                    target_q,
                    k_true,
                    &mut rng_ss_mov,
                );
                p1_mov_total += 1;
                if mov.verified && mov.k_rec == k_true {
                    p1_mov_verified += 1;
                }
                sum_mov_ops += mov.total_ops;
                sum_mov_rel += mov.rel_trials;
                sum_mov_la += mov.la_muls;
                sum_mov_ns += mov.wall_ns;
                fb_sz_last = mov.fb_size;

                let rh = solve_rho_neg_w16(
                    &curve_fp,
                    n,
                    gen,
                    target_q,
                    k_true,
                    cfg.rho_walk_width,
                    &mut rng_ss_rho,
                );
                p1_rho_total += 1;
                if rh.verified {
                    p1_rho_verified += 1;
                }
                sum_rho_ops += rh.ec_ops;
                sum_rho_ns += rh.wall_ns;
            }
            let t_cnt = cfg.mov_targets_per_curve as f64;
            let mean_mov_ops = (sum_mov_ops as f64) / t_cnt;
            let mean_rho_ops = (sum_rho_ops as f64) / t_cnt;
            xs_ss_n.push((n as f64).log2());
            ys_ss_mov.push(mean_mov_ops.max(1.0).log2());
            ys_ss_rho.push(mean_rho_ops.max(1.0).log2());
            if bit_len == 20 {
                mov_beats_rho_20b_ratio += mean_rho_ops / mean_mov_ops.max(1.0);
                mov_20b_count += 1;
            }

            p1_rows_json.push(format!(
                "{{\"id\":\"ss_{}b_{}\",\"bit_len\":{},\"p\":{},\"n\":{},\"cofactor\":{},\"iota_sq_ok\":{},\"pi_sq_ok\":{},\"anticomm_ok\":{},\"norm_ok\":{},\"mov_fb_size\":{},\"mov_mean_ops\":{:.2},\"mov_mean_rel_trials\":{:.2},\"mov_mean_la_muls\":{:.2},\"mov_mean_wall_us\":{:.2},\"ss_rho_mean_ops\":{:.2},\"ss_rho_mean_wall_us\":{:.2}}}",
                bit_len,
                idx,
                bit_len,
                p,
                n,
                cof,
                c_iota_ok,
                c_pi_ok,
                c_anti_ok,
                c_norm_ok,
                fb_sz_last,
                mean_mov_ops,
                (sum_mov_rel as f64) / t_cnt,
                (sum_mov_la as f64) / t_cnt,
                (sum_mov_ns as f64) / (t_cnt * 1000.0),
                mean_rho_ops,
                (sum_rho_ns as f64) / (t_cnt * 1000.0)
            ));
        }
    }

    let ols_ss_mov = ols_fit(&xs_ss_n, &ys_ss_mov);
    let ols_ss_rho = ols_fit(&xs_ss_n, &ys_ss_rho);
    let mov_speedup_20b = if mov_20b_count > 0 {
        mov_beats_rho_20b_ratio / (mov_20b_count as f64)
    } else {
        0.0
    };

    // =========================================================================
    // PANEL 2: KLPT-Style Rank-4 Quaternary Norm Solver via Cornacchia (12b..24b)
    // =========================================================================
    let mut rng_klpt_p = SplitMix64::new(cfg.klpt_prime_gen);
    let mut rng_klpt_c = SplitMix64::new(cfg.klpt_cornacchia);
    let mut rng_klpt_v = SplitMix64::new(cfg.klpt_verify_pts);

    let mut used_klpt_p: Vec<u64> = Vec::new();
    let mut p2_rows_json: Vec<String> = Vec::new();
    let mut p2_total_eqs = 0u64;
    let mut p2_solved_eqs = 0u64;
    let mut p2_exact_norm_eqs = 0u64;
    let mut p2_verify_total = 0u64;
    let mut p2_verify_ok = 0u64;
    let mut p2_total_trials = 0u64;
    let mut p2_max_trials_seen = 0usize;

    for &bit_len in &cfg.klpt_bit_rungs {
        for idx in 0..cfg.klpt_primes_per_rung {
            let p = loop {
                let cand = sample_prime(bit_len, true, &mut rng_klpt_p);
                if !used_klpt_p.contains(&cand) {
                    used_klpt_p.push(cand);
                    break cand;
                }
            };
            let curve_fp2 = EcFp2::new(p, p - 1, 1, 0);
            // Build smooth targets M > 128 * p, 4 | M
            let mut pow2 = 1u64;
            while pow2 <= 128 * p {
                pow2 <<= 1;
            }
            let mut targets: Vec<(&str, u64)> = Vec::new();
            for j in 0..cfg.klpt_pow2_targets_per_prime {
                targets.push(("pow2", pow2 << j));
            }
            for j in 0..cfg.klpt_smooth_targets_per_prime {
                let mult = if j == 0 { 15u64 } else { 45u64 };
                let shift = if j == 0 { 3u32 } else { 5u32 };
                let m_smooth = (pow2 >> shift) * mult;
                targets.push(("smooth_235", m_smooth));
            }

            let mut prime_trials_sum = 0usize;
            let mut prime_solved = 0usize;
            let mut prime_max_t = 0usize;
            for (kind, m_target) in targets {
                p2_total_eqs += 1;
                if let Some(sol) =
                    solve_klpt_quat_norm(p, m_target, &mut rng_klpt_c, cfg.klpt_max_trials)
                {
                    p2_solved_eqs += 1;
                    prime_solved += 1;
                    p2_total_trials += sol.trials as u64;
                    prime_trials_sum += sol.trials;
                    if sol.trials > p2_max_trials_seen {
                        p2_max_trials_seen = sol.trials;
                    }
                    if sol.trials > prime_max_t {
                        prime_max_t = sol.trials;
                    }
                    let check = (sol.a as u128) * (sol.a as u128)
                        + (sol.b as u128) * (sol.b as u128)
                        + (p as u128)
                            * ((sol.c as u128) * (sol.c as u128)
                                + (sol.d as u128) * (sol.d as u128));
                    if check == m_target as u128 {
                        p2_exact_norm_eqs += 1;
                    }
                    // Verify live endomorphism degree (alpha_bar o alpha)(P) == [M]P on E_0(F_{p^2})
                    for _ in 0..cfg.klpt_verify_points_per_sol {
                        let pt = curve_fp2.random_point_ext(&mut rng_klpt_v);
                        let ap = curve_fp2.apply_quat_e0(
                            sol.a as i64,
                            sol.b as i64,
                            sol.c as i64,
                            sol.d as i64,
                            pt,
                        );
                        let ab_ap = curve_fp2.apply_quat_conj_e0(
                            sol.a as i64,
                            sol.b as i64,
                            sol.c as i64,
                            sol.d as i64,
                            ap,
                        );
                        let rhs = curve_fp2.mul_u128(pt, m_target as u128);
                        p2_verify_total += 1;
                        if ab_ap == rhs {
                            p2_verify_ok += 1;
                        }
                    }
                    let _ = kind;
                }
            }

            let eq_per_p = cfg.klpt_pow2_targets_per_prime + cfg.klpt_smooth_targets_per_prime;
            p2_rows_json.push(format!(
                "{{\"id\":\"klpt_{}b_{}\",\"bit_len\":{},\"p\":{},\"solved\":{},\"total\":{},\"mean_trials\":{:.2},\"max_trials\":{}}}",
                bit_len,
                idx,
                bit_len,
                p,
                prime_solved,
                eq_per_p,
                (prime_trials_sum as f64) / (prime_solved.max(1) as f64),
                prime_max_t
            ));
        }
    }
    let p2_mean_trials = (p2_total_trials as f64) / (p2_solved_eqs.max(1) as f64);

    // =========================================================================
    // PANEL 3: Cold Ordinary Prime-Order E(F_p) Audit (12b..20b, 40 Curves)
    // =========================================================================
    let mut rng_ord_gen = SplitMix64::new(cfg.ord_curve_gen);
    let mut rng_ord_fp = SplitMix64::new(cfg.ord_frob_pairing);
    let mut rng_ord_tgt = SplitMix64::new(cfg.ord_rho_targets);
    let mut rng_ord_rho = SplitMix64::new(cfg.ord_rho_walks);
    let mut rng_ord_ict = SplitMix64::new(cfg.ord_ic_targets);
    let mut rng_ord_ic = SplitMix64::new(cfg.ord_ic_relations);

    let mut used_ord_p: Vec<u64> = Vec::new();
    let mut p3_rows_json: Vec<String> = Vec::new();

    let mut xs_ord_p: Vec<f64> = Vec::new();
    let mut ys_ord_de: Vec<f64> = Vec::new();
    let mut ys_ord_dk: Vec<f64> = Vec::new();
    let mut de_over_p_sum = 0.0f64;
    let mut de_over_p_min = f64::INFINITY;
    let mut de_over_p_max = 0.0f64;
    let mut de_gt_35_count = 0usize;

    let mut p3_below_wall_checked = 0u64;
    let mut p3_below_wall_hits = 0u64;
    let mut p3_smooth_rank2_tested = 0u64;
    let mut p3_smooth_rank2_hits = 0u64;

    let mut p3_frob_total = 0u64;
    let mut p3_frob_fixed = 0u64;
    let mut p3_distortion_curves = 0u64;
    let mut p3_pair_total = 0u64;
    let mut p3_pair_annih_ok = 0u64;

    let mut p3_rho_total = 0u64;
    let mut p3_rho_verified = 0u64;
    let mut p3_ic_curves = 0u64;
    let mut p3_ic_total = 0u64;
    let mut p3_ic_verified = 0u64;
    let mut p3_ic_s3_total = 0u64;
    let mut p3_ic_s3_verified = 0u64;
    let mut p3_ic_loses_all = true;
    let mut p3_min_ic_over_rho = f64::INFINITY;

    let mut xs_ord_rho_n: Vec<f64> = Vec::new();
    let mut ys_ord_rho_ops: Vec<f64> = Vec::new();
    let mut xs_ord_ic_n: Vec<f64> = Vec::new();
    let mut ys_ord_ic_ops: Vec<f64> = Vec::new();
    let mut ys_ord_ic_matched_rho: Vec<f64> = Vec::new();

    for &bit_len in &cfg.ord_bit_rungs {
        for idx in 0..cfg.ord_curves_per_rung {
            let (curve, n, t_e, gen) = gen_ordinary_curve(bit_len, &mut rng_ord_gen, &used_ord_p);
            used_ord_p.push(curve.p);
            let p = curve.p;
            let qnr = canonical_qnr(p);
            let curve_fp2 = EcFp2::new(p, qnr, curve.a, curve.b);

            // 3A: Exact discriminant |D_E| = 4p - t_E^2, fundamental |d_K|, and non-scalar degree wall
            let abs_d_e = 4u128 * (p as u128) - ((t_e as i128) * (t_e as i128)) as u128;
            let (abs_d_k, conductor_f) = fundamental_discriminant(abs_d_e);
            let de_ratio = (abs_d_e as f64) / (p as f64);
            de_over_p_sum += de_ratio;
            if de_ratio < de_over_p_min {
                de_over_p_min = de_ratio;
            }
            if de_ratio > de_over_p_max {
                de_over_p_max = de_ratio;
            }
            if de_ratio > 3.5 {
                de_gt_35_count += 1;
            }
            xs_ord_p.push((p as f64).log2());
            ys_ord_de.push((abs_d_e as f64).log2());
            ys_ord_dk.push((abs_d_k as f64).log2());

            // Exhaustive check below |D_E| / 4 (all M in [1, floor((|D_E|-1)/4)] -> must find 0!)
            let wall_below = (abs_d_e - 1) / 4;
            let mut c_below_hits = 0u64;
            // Check exact boundary plus dense prefix up to min(wall_below, 4096) and boundary suffix
            let prefix_hi = wall_below.min(4096);
            for m_cand in 1..=prefix_hi {
                p3_below_wall_checked += 1;
                if solve_ord_rank2_norm(abs_d_e, m_cand).is_some() {
                    c_below_hits += 1;
                }
            }
            if wall_below > prefix_hi {
                let suffix_lo = wall_below.saturating_sub(256).max(prefix_hi + 1);
                for m_cand in suffix_lo..=wall_below {
                    p3_below_wall_checked += 1;
                    if solve_ord_rank2_norm(abs_d_e, m_cand).is_some() {
                        c_below_hits += 1;
                    }
                }
            }
            p3_below_wall_hits += c_below_hits;

            // Compare rank-2 solvability on the exact same smooth targets M > 128 * p as Panel 2!
            let mut pow2 = 1u128;
            while pow2 <= 128u128 * (p as u128) {
                pow2 <<= 1;
            }
            let smooth_targets = [pow2, pow2 << 1, (pow2 >> 3) * 15, (pow2 >> 5) * 45];
            let mut c_smooth_hits = 0u64;
            for &m_t in &smooth_targets {
                p3_smooth_rank2_tested += 1;
                if solve_ord_rank2_norm(abs_d_e, m_t).is_some() {
                    c_smooth_hits += 1;
                }
            }
            p3_smooth_rank2_hits += c_smooth_hits;

            // 3B: Frob_p(P) == P, zero distortion map, and exact Weil self-pairing annihilation
            let mut c_frob_ok = 0u64;
            let mut distortion_hit_all = true;
            for _ in 0..cfg.ord_frob_points_per_curve {
                let pt = curve.random_point(&mut rng_ord_fp);
                let pt2 = EcFp2::from_fp_pt(pt);
                p3_frob_total += 1;
                if curve_fp2.frob(pt2) == pt2 {
                    p3_frob_fixed += 1;
                    c_frob_ok += 1;
                }
                // Check candidate distortion map (-x, w*y) on E
                if let PtFp::Aff(x, y) = pt {
                    let cand_pt = PtFp2::Aff(
                        Fp2::from_fp(x).neg(p),
                        Fp2::from_fp(y).mul(Fp2::IMAG, p, qnr),
                    );
                    if !curve_fp2.is_on_curve(cand_pt) {
                        distortion_hit_all = false;
                    }
                }
            }
            if distortion_hit_all {
                p3_distortion_curves += 1;
            }

            let mut c_pair_ok = 0u64;
            for _ in 0..cfg.ord_pairing_checks_per_curve {
                let r = 1 + rng_ord_fp.gen_range(n - 1);
                let lam = 2 + rng_ord_fp.gen_range(n - 3);
                let pt_p = EcFp2::from_fp_pt(curve.mul(gen, r));
                let pt_q = EcFp2::from_fp_pt(curve.mul(gen, mul_mod(r, lam, n)));
                let e_val = weil_pairing(&curve_fp2, n, pt_p, pt_q, &mut rng_ord_fp)
                    .expect("ordinary Weil self pairing");
                p3_pair_total += 1;
                if e_val.is_one() {
                    p3_pair_annih_ok += 1;
                    c_pair_ok += 1;
                }
            }

            // 3C: Live W=16 <-1>-Pollard rho (all 40 curves)
            let mut sum_rho_ops = 0u64;
            let mut sum_rho_ns = 0u64;
            let mut sum_rho_ram = 0usize;
            for _ in 0..cfg.ord_rho_targets_per_curve {
                let k_true = 2 + rng_ord_tgt.gen_range(n - 3);
                let target_q = curve.mul(gen, k_true);
                let rh = solve_rho_neg_w16(
                    &curve,
                    n,
                    gen,
                    target_q,
                    k_true,
                    cfg.rho_walk_width,
                    &mut rng_ord_rho,
                );
                p3_rho_total += 1;
                if rh.verified {
                    p3_rho_verified += 1;
                }
                sum_rho_ops += rh.ec_ops;
                sum_rho_ns += rh.wall_ns;
                sum_rho_ram += rh.ram_bytes;
            }
            let r_cnt = cfg.ord_rho_targets_per_curve as f64;
            let mean_rho_ops = (sum_rho_ops as f64) / r_cnt;
            xs_ord_rho_n.push((n as f64).log2());
            ys_ord_rho_ops.push(mean_rho_ops.max(1.0).log2());

            // Live m=2 Semaev S_3 IC on first ord_ic_curves_per_rung curves per rung
            let mut mean_ic_ops_opt: Option<f64> = None;
            let mut mean_ic_us_opt: Option<f64> = None;
            let mut ic_fb_sz_opt: Option<usize> = None;
            if idx < cfg.ord_ic_curves_per_rung {
                p3_ic_curves += 1;
                let mut sum_ic_ops = 0u64;
                let mut sum_ic_ns = 0u64;
                let mut last_fb = 0usize;
                for _ in 0..cfg.ord_ic_targets_per_curve {
                    let k_true = 2 + rng_ord_ict.gen_range(n - 3);
                    let target_q = curve.mul(gen, k_true);
                    let ic = solve_ord_semaev_s3_ic(
                        &curve,
                        n,
                        gen,
                        target_q,
                        k_true,
                        &mut rng_ord_ic,
                    );
                    p3_ic_total += 1;
                    if ic.verified {
                        p3_ic_verified += 1;
                    }
                    p3_ic_s3_total += ic.s3_relations_total;
                    p3_ic_s3_verified += ic.s3_relations_verified;
                    sum_ic_ops += ic.total_ops;
                    sum_ic_ns += ic.wall_ns;
                    last_fb = ic.fb_size;
                }
                let ic_cnt = cfg.ord_ic_targets_per_curve as f64;
                let mean_ic_ops = (sum_ic_ops as f64) / ic_cnt;
                let ratio = mean_ic_ops / mean_rho_ops.max(1.0);
                if ratio <= 1.0 {
                    p3_ic_loses_all = false;
                }
                if ratio < p3_min_ic_over_rho {
                    p3_min_ic_over_rho = ratio;
                }
                xs_ord_ic_n.push((n as f64).log2());
                ys_ord_ic_ops.push(mean_ic_ops.max(1.0).log2());
                ys_ord_ic_matched_rho.push(mean_rho_ops.max(1.0).log2());
                mean_ic_ops_opt = Some(mean_ic_ops);
                mean_ic_us_opt = Some((sum_ic_ns as f64) / (ic_cnt * 1000.0));
                ic_fb_sz_opt = Some(last_fb);
            }

            let ic_ops_str = match mean_ic_ops_opt {
                Some(v) => format!("{:.2}", v),
                None => "null".to_string(),
            };
            let ic_us_str = match mean_ic_us_opt {
                Some(v) => format!("{:.2}", v),
                None => "null".to_string(),
            };
            let ic_fb_str = match ic_fb_sz_opt {
                Some(v) => format!("{}", v),
                None => "null".to_string(),
            };

            p3_rows_json.push(format!(
                "{{\"id\":\"ord_{}b_{}\",\"bit_len\":{},\"p\":{},\"a\":{},\"b\":{},\"n\":{},\"trace_t\":{},\"abs_d_e\":{},\"abs_d_k\":{},\"conductor_f\":{},\"de_over_p\":{:.5},\"min_nonscalar_deg_lb\":{},\"below_wall_hits\":{},\"smooth_rank2_hits\":{},\"frob_fixed\":{},\"pair_annih_ok\":{},\"rho_mean_ops\":{:.2},\"rho_mean_wall_us\":{:.2},\"rho_mean_ram_bytes\":{},\"ic_fb_size\":{},\"ic_mean_ops\":{},\"ic_mean_wall_us\":{}}}",
                bit_len,
                idx,
                bit_len,
                p,
                curve.a,
                curve.b,
                n,
                t_e,
                abs_d_e,
                abs_d_k,
                conductor_f,
                de_ratio,
                abs_d_e / 4,
                c_below_hits,
                c_smooth_hits,
                c_frob_ok,
                c_pair_ok,
                mean_rho_ops,
                (sum_rho_ns as f64) / (r_cnt * 1000.0),
                sum_rho_ram / cfg.ord_rho_targets_per_curve,
                ic_fb_str,
                ic_ops_str,
                ic_us_str
            ));
        }
    }

    let n_ord = xs_ord_p.len();
    let ols_ord_de = ols_fit(&xs_ord_p, &ys_ord_de);
    let ols_ord_dk = ols_fit(&xs_ord_p, &ys_ord_dk);
    let ols_ord_rho = ols_fit(&xs_ord_rho_n, &ys_ord_rho_ops);
    let ols_ord_ic = ols_fit(&xs_ord_ic_n, &ys_ord_ic_ops);
    let ols_ord_ic_matched_rho = ols_fit(&xs_ord_ic_n, &ys_ord_ic_matched_rho);
    let mean_de_over_p = de_over_p_sum / (n_ord as f64);

    let wall_s = wall_start.elapsed().as_secs_f64();

    // Verify exact 100% sanity invariants before emitting
    assert_eq!(p1_iota_sq_ok, p1_quat_total);
    assert_eq!(p1_pi_sq_ok, p1_quat_total);
    assert_eq!(p1_anticomm_ok, p1_quat_total);
    assert_eq!(p1_anticomm_strict_ne, p1_quat_total);
    assert_eq!(p1_norm_action_ok, p1_quat_total);
    assert_eq!(p1_fp3_nonvacuous_ok, p1_fp3_total);
    assert_eq!(p1_pair_nondeg_ok, p1_pair_total);
    assert_eq!(p1_pair_order_ok, p1_pair_total);
    assert_eq!(p1_pair_bilin_ok, p1_pair_total);
    assert_eq!(p1_pair_scalar_annih_ok, p1_pair_total);
    assert_eq!(p1_mov_verified, p1_mov_total);
    assert_eq!(p1_rho_verified, p1_rho_total);
    assert_eq!(p2_solved_eqs, p2_total_eqs);
    assert_eq!(p2_exact_norm_eqs, p2_total_eqs);
    assert_eq!(p2_verify_ok, p2_verify_total);
    assert_eq!(p3_below_wall_hits, 0);
    assert_eq!(p3_frob_fixed, p3_frob_total);
    assert_eq!(p3_distortion_curves, 0);
    assert_eq!(p3_pair_annih_ok, p3_pair_total);
    assert_eq!(p3_rho_verified, p3_rho_total);
    assert_eq!(p3_ic_verified, p3_ic_total);
    assert_eq!(p3_ic_s3_verified, p3_ic_s3_total);

    format!(
        "{{\n\
  \"study_id\": \"PRIME-QUATERNION-DEURING-DISTORTION-VS-ORDINARY-FP-20261225\",\n\
  \"experiment_id\": \"EXP-PQDD-001\",\n\
  \"wall_s\": {:.6},\n\
  \"panel1_summary\": {{\n\
    \"ss_curves\": {},\n\
    \"quat_points_total\": {},\n\
    \"iota_sq_ok\": {},\n\
    \"pi_sq_ok\": {},\n\
    \"anticomm_ok\": {},\n\
    \"anticomm_strict_ne\": {},\n\
    \"norm_action_ok\": {},\n\
    \"fp3_nonvacuous_total\": {},\n\
    \"fp3_nonvacuous_ok\": {},\n\
    \"pairing_checks_total\": {},\n\
    \"pairing_nondeg_ok\": {},\n\
    \"pairing_order_ok\": {},\n\
    \"pairing_bilin_ok\": {},\n\
    \"pairing_scalar_annih_ok\": {},\n\
    \"mov_solves_total\": {},\n\
    \"mov_solves_verified\": {},\n\
    \"ss_rho_solves_total\": {},\n\
    \"ss_rho_solves_verified\": {},\n\
    \"mov_speedup_vs_ss_rho_20b\": {:.4},\n\
    \"ols_ss_mov\": {},\n\
    \"ols_ss_rho\": {}\n\
  }},\n\
  \"panel2_summary\": {{\n\
    \"klpt_primes\": {},\n\
    \"equations_total\": {},\n\
    \"equations_solved\": {},\n\
    \"exact_norm_verified\": {},\n\
    \"mean_trials\": {:.4},\n\
    \"max_trials\": {},\n\
    \"e0_degree_verify_total\": {},\n\
    \"e0_degree_verify_ok\": {}\n\
  }},\n\
  \"panel3_summary\": {{\n\
    \"ord_curves\": {},\n\
    \"ols_log2_de_vs_p\": {},\n\
    \"ols_log2_dk_vs_p\": {},\n\
    \"mean_de_over_p\": {:.5},\n\
    \"min_de_over_p\": {:.5},\n\
    \"max_de_over_p\": {:.5},\n\
    \"curves_de_over_p_gt_35\": {},\n\
    \"below_wall_targets_checked\": {},\n\
    \"below_wall_nonscalar_hits\": {},\n\
    \"smooth_rank2_targets_tested\": {},\n\
    \"smooth_rank2_hits\": {},\n\
    \"frob_points_total\": {},\n\
    \"frob_points_fixed\": {},\n\
    \"distortion_map_curves\": {},\n\
    \"pairing_checks_total\": {},\n\
    \"pairing_annih_ok\": {},\n\
    \"ord_rho_solves_total\": {},\n\
    \"ord_rho_solves_verified\": {},\n\
    \"ord_ic_curves\": {},\n\
    \"ord_ic_solves_total\": {},\n\
    \"ord_ic_solves_verified\": {},\n\
    \"ord_ic_s3_relations_total\": {},\n\
    \"ord_ic_s3_relations_verified\": {},\n\
    \"all_ic_curves_lose_to_rho\": {},\n\
    \"min_ic_over_rho_ops_ratio\": {:.4},\n\
    \"ols_ord_rho\": {},\n\
    \"ols_ord_ic\": {},\n\
    \"ols_ord_ic_matched_rho\": {}\n\
  }},\n\
  \"panel1_curves\": [\n    {}\n  ],\n\
  \"panel2_primes\": [\n    {}\n  ],\n\
  \"panel3_curves\": [\n    {}\n  ]\n\
}}\n",
        wall_s,
        used_ss_p.len(),
        p1_quat_total,
        p1_iota_sq_ok,
        p1_pi_sq_ok,
        p1_anticomm_ok,
        p1_anticomm_strict_ne,
        p1_norm_action_ok,
        p1_fp3_total,
        p1_fp3_nonvacuous_ok,
        p1_pair_total,
        p1_pair_nondeg_ok,
        p1_pair_order_ok,
        p1_pair_bilin_ok,
        p1_pair_scalar_annih_ok,
        p1_mov_total,
        p1_mov_verified,
        p1_rho_total,
        p1_rho_verified,
        mov_speedup_20b,
        ols_to_json(&ols_ss_mov),
        ols_to_json(&ols_ss_rho),
        used_klpt_p.len(),
        p2_total_eqs,
        p2_solved_eqs,
        p2_exact_norm_eqs,
        p2_mean_trials,
        p2_max_trials_seen,
        p2_verify_total,
        p2_verify_ok,
        n_ord,
        ols_to_json(&ols_ord_de),
        ols_to_json(&ols_ord_dk),
        mean_de_over_p,
        de_over_p_min,
        de_over_p_max,
        de_gt_35_count,
        p3_below_wall_checked,
        p3_below_wall_hits,
        p3_smooth_rank2_tested,
        p3_smooth_rank2_hits,
        p3_frob_total,
        p3_frob_fixed,
        p3_distortion_curves,
        p3_pair_total,
        p3_pair_annih_ok,
        p3_rho_total,
        p3_rho_verified,
        p3_ic_curves,
        p3_ic_total,
        p3_ic_verified,
        p3_ic_s3_total,
        p3_ic_s3_verified,
        p3_ic_loses_all,
        p3_min_ic_over_rho,
        ols_to_json(&ols_ord_rho),
        ols_to_json(&ols_ord_ic),
        ols_to_json(&ols_ord_ic_matched_rho),
        p1_rows_json.join(",\n    "),
        p2_rows_json.join(",\n    "),
        p3_rows_json.join(",\n    ")
    )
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
            other => panic!("unknown arg {}", other),
        }
        i += 1;
    }
    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("Usage: prime_quaternion_deuring_distortion --seeds SEEDS.json --out results.json");
        std::process::exit(2);
    }
    let cfg = parse_seeds(&seeds_path);
    let json = run_study(&cfg);
    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output dir");
        }
    }
    fs::write(&out_path, &json).expect("write results.json");
    println!("Wrote {} ({} bytes)", out_path, json.len());
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::klpt::cornacchia_prime;
    use crate::pairing::tate_pairing_e0;

    #[test]
    fn test_supersingular_quaternion_identities_and_fp3() {
        let mut rng = SplitMix64::new(42);
        let (p, n, _cof, gen) = gen_supersingular_e0(12, &mut rng, &[]);
        assert_eq!(p % 4, 3);
        let c2 = EcFp2::new(p, p - 1, 1, 0);
        let g2 = EcFp2::from_fp_pt(gen);
        let ig2 = c2.iota_e0(g2);
        let pt = c2.add(c2.mul_u128(g2, 7), c2.mul_u128(ig2, 13));
        assert!(c2.is_on_curve(pt));
        assert_eq!(c2.iota_e0(c2.iota_e0(pt)), c2.neg(pt));
        assert_eq!(c2.frob(c2.frob(pt)), c2.neg(c2.mul_u128(pt, p as u128)));
        let ipi = c2.iota_e0(c2.frob(pt));
        let pii = c2.frob(c2.iota_e0(pt));
        assert_eq!(ipi, c2.neg(pii));
        assert_ne!(ipi, pii);
        let (a, b, c, d) = (3i64, -5i64, 2i64, 7i64);
        let norm = (a * a + b * b) as u128 + (p as u128) * ((c * c + d * d) as u128);
        let ap = c2.apply_quat_e0(a, b, c, d, pt);
        let ab_ap = c2.apply_quat_conj_e0(a, b, c, d, ap);
        assert_eq!(ab_ap, c2.mul_u128(pt, norm));

        // Non-vacuous E_0(F_{p^3}) check
        let c_irred = find_irred_cubic_c(p);
        let c3 = EcFp3E0::new(p, c_irred);
        let p3 = c3.random_point_ext(&mut rng);
        let pi2 = c3.frob(c3.frob(p3));
        assert_eq!(pi2, c3.neg(c3.mul(p3, p)));
        assert_ne!(pi2, p3);
        assert!(n > 1000);
    }

    #[test]
    fn test_klpt_cornacchia_and_e0_degree() {
        let mut rng = SplitMix64::new(1337);
        assert_eq!(cornacchia_prime(5), Some((2, 1)));
        assert_eq!(cornacchia_prime(13), Some((3, 2)));
        assert_eq!(cornacchia_prime(29), Some((5, 2)));
        let p = sample_prime(16, true, &mut rng);
        let mut target = 1u64;
        while target <= 128 * p {
            target <<= 1;
        }
        let sol = solve_klpt_quat_norm(p, target, &mut rng, 50).expect("KLPT solution");
        let lhs = (sol.a as u128).pow(2)
            + (sol.b as u128).pow(2)
            + (p as u128) * ((sol.c as u128).pow(2) + (sol.d as u128).pow(2));
        assert_eq!(lhs, target as u128);
        let c2 = EcFp2::new(p, p - 1, 1, 0);
        let pt = c2.random_point_ext(&mut rng);
        let ap = c2.apply_quat_e0(sol.a as i64, sol.b as i64, sol.c as i64, sol.d as i64, pt);
        let ab_ap = c2.apply_quat_conj_e0(
            sol.a as i64,
            sol.b as i64,
            sol.c as i64,
            sol.d as i64,
            ap,
        );
        assert_eq!(ab_ap, c2.mul_u128(pt, target as u128));
    }

    #[test]
    fn test_weil_and_tate_mov_collapse_vs_ordinary_annihilation() {
        let mut rng = SplitMix64::new(9999);
        // Supersingular E_0 positive control
        let (p, n, _cof, gen) = gen_supersingular_e0(12, &mut rng, &[]);
        let c_fp = EcFp::new(p, 1, 0);
        let c2 = EcFp2::new(p, p - 1, 1, 0);
        let g2 = EcFp2::from_fp_pt(gen);
        let ig2 = c2.iota_e0(g2);
        let w = weil_pairing(&c2, n, g2, ig2, &mut rng).unwrap();
        assert!(!w.is_one());
        assert!(w.pow_u128(n as u128, p, p - 1).is_one());
        let t = tate_pairing_e0(&c2, n, g2, ig2).unwrap();
        assert!(!t.is_one());
        assert!(t.pow_u128(n as u128, p, p - 1).is_one());

        let k_true = 1234 % (n - 2) + 2;
        let q_pt = c_fp.mul(gen, k_true);
        let mov = solve_e0_mov_ic(&c_fp, &c2, n, gen, q_pt, k_true, &mut rng);
        assert!(mov.verified);
        assert_eq!(mov.k_rec, k_true);

        // Ordinary E(F_p) self-pairing annihilation & rank-2 wall
        let (ord_c, ord_n, ord_t, ord_g) = gen_ordinary_curve(12, &mut rng, &[]);
        let abs_de = 4u128 * (ord_c.p as u128) - ((ord_t as i128).pow(2)) as u128;
        for m in 1..=((abs_de - 1) / 4).min(512) {
            assert!(solve_ord_rank2_norm(abs_de, m).is_none());
        }
        let qnr = canonical_qnr(ord_c.p);
        let ord_c2 = EcFp2::new(ord_c.p, qnr, ord_c.a, ord_c.b);
        let p_pt = EcFp2::from_fp_pt(ord_g);
        let q_lam = EcFp2::from_fp_pt(ord_c.mul(ord_g, 37));
        let w_ord = weil_pairing(&ord_c2, ord_n, p_pt, q_lam, &mut rng).unwrap();
        assert!(w_ord.is_one());

        let ord_k = 777 % (ord_n - 2) + 2;
        let ord_q = ord_c.mul(ord_g, ord_k);
        let rh = solve_rho_neg_w16(&ord_c, ord_n, ord_g, ord_q, ord_k, 16, &mut rng);
        assert!(rh.verified);
        let ic = solve_ord_semaev_s3_ic(&ord_c, ord_n, ord_g, ord_q, ord_k, &mut rng);
        assert!(ic.verified);
        assert_eq!(ic.s3_relations_verified, ic.s3_relations_total);
    }

    #[test]
    fn test_eval_s3_identity() {
        let mut rng = SplitMix64::new(777);
        let (c, _n, _t, g) = gen_ordinary_curve(12, &mut rng, &[]);
        let p1 = c.mul(g, 5);
        let p2 = c.mul(g, 11);
        let p3 = c.add(p1, p2);
        if let (PtFp::Aff(x1, _), PtFp::Aff(x2, _), PtFp::Aff(x3, _)) = (p1, p2, p3) {
            assert_eq!(c.eval_s3(x1, x2, x3), 0);
        } else {
            panic!("unexpected Inf");
        }
    }
}
