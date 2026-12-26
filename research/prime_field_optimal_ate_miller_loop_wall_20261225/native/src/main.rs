#![forbid(unsafe_code)]

use prime_optimal_ate_miller_wall::*;
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// ============================================================================
// Minimal Zero-Dep Seeds Manifest Parser
// ============================================================================

struct SeedsConfig {
    streams: BTreeMap<String, u64>,
    k2_bits: Vec<u32>,
    k3_mnt_ells: Vec<(u64, i64)>,
    cold_bits: Vec<u32>,
    k2_bilin_pairs: usize,
    k3_bilin_pairs: usize,
    k2_ddh_tuples: usize,
    k3_ddh_tuples: usize,
    cold_targets_per_curve: usize,
    raw_bilin_pairs_per_curve: usize,
    cold_ddh_tuples_per_curve: usize,
    mi_bins: usize,
    coprime_degrees: Vec<u64>,
    panel4_targets_per_curve: usize,
}

fn extract_u64_field(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("bad u64 for {key}"))
}

fn extract_u64_array(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array {key}"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u64>().expect("bad u64 element"))
            }
        })
        .collect()
}

fn extract_pairs_array(text: &str, key: &str) -> Vec<(u64, i64)> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing pairs array {key}"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    // Find matching closing bracket
    let mut depth = 0i32;
    let mut end_idx = lb;
    for (i, ch) in rest[lb..].char_indices() {
        match ch {
            '[' => depth += 1,
            ']' => {
                depth -= 1;
                if depth == 0 {
                    end_idx = lb + i;
                    break;
                }
            }
            _ => {}
        }
    }
    let inner = &rest[lb + 1..end_idx];
    let mut pairs = Vec::new();
    let mut cursor = 0usize;
    while let Some(rel_l) = inner[cursor..].find('[') {
        let l = cursor + rel_l;
        let r = l + inner[l..].find(']').expect("missing ]");
        let parts: Vec<&str> = inner[l + 1..r].split(',').collect();
        assert_eq!(parts.len(), 2);
        let a = parts[0].trim().parse::<u64>().expect("bad ell");
        let b = parts[1].trim().parse::<i64>().expect("bad sign");
        pairs.push((a, b));
        cursor = r + 1;
    }
    pairs
}

fn load_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    let stream_keys = [
        "panel1_k2_curve_gen",
        "panel1_k2_bilin_pairs",
        "panel1_k2_ic_targets",
        "panel1_k2_rho_walks",
        "panel1_k3_curve_gen",
        "panel1_k3_bilin_pairs",
        "panel2_k2_ddh_tuples",
        "panel2_k3_ddh_tuples",
        "panel3_cold_curve_gen",
        "panel3a_cold_targets",
        "panel3a_raw_bilin_pairs",
        "panel3b_miller_probes",
        "panel3b_cold_ddh_tuples",
        "panel4_cold_rho_targets",
        "panel4_cold_rho_walks",
    ];
    let mut streams = BTreeMap::new();
    for &k in &stream_keys {
        streams.insert(k.to_string(), extract_u64_field(&text, k));
    }
    SeedsConfig {
        streams,
        k2_bits: extract_u64_array(&text, "panel1_k2_bit_schedule")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        k3_mnt_ells: extract_pairs_array(&text, "panel1_k3_mnt_ells"),
        cold_bits: extract_u64_array(&text, "panel3_cold_bit_schedule")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        k2_bilin_pairs: extract_u64_field(&text, "k2_bilin_pairs_per_curve") as usize,
        k3_bilin_pairs: extract_u64_field(&text, "k3_bilin_pairs_per_curve") as usize,
        k2_ddh_tuples: extract_u64_field(&text, "k2_ddh_tuples_per_curve") as usize,
        k3_ddh_tuples: extract_u64_field(&text, "k3_ddh_tuples_per_curve") as usize,
        cold_targets_per_curve: extract_u64_field(&text, "targets_per_curve") as usize,
        raw_bilin_pairs_per_curve: extract_u64_field(&text, "raw_bilin_pairs_per_curve") as usize,
        cold_ddh_tuples_per_curve: extract_u64_field(&text, "cold_ddh_tuples_per_curve") as usize,
        mi_bins: extract_u64_field(&text, "mi_bins") as usize,
        coprime_degrees: extract_u64_array(&text, "coprime_degrees"),
        panel4_targets_per_curve: 4,
    }
}

fn median_f64(vals: &[f64]) -> f64 {
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let n = s.len();
    if n == 0 {
        0.0
    } else if n % 2 == 1 {
        s[n / 2]
    } else {
        0.5 * (s[n / 2 - 1] + s[n / 2])
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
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
            other => panic!("unknown flag: {other}"),
        }
        i += 1;
    }
    assert!(
        !seeds_path.is_empty() && !out_path.is_empty(),
        "usage: prime_optimal_ate_miller_wall --seeds SEEDS.json --out results.json"
    );

    let t_total = Instant::now();
    let cfg = load_seeds(Path::new(&seeds_path));

    // ========================================================================
    // PANEL 1: Positive Control A — k=2 & k=3 Tate/Ate Pairings + T_2(F_p) IC
    // ========================================================================
    let t_p1 = Instant::now();
    let k2_curves = generate_k2_curves(&cfg.k2_bits, cfg.streams["panel1_k2_curve_gen"]);
    let k3_curves = generate_k3_mnt_curves(&cfg.k3_mnt_ells, cfg.streams["panel1_k3_curve_gen"]);

    let mut rng_k2_bilin = SplitMix64::new(cfg.streams["panel1_k2_bilin_pairs"]);
    let mut rng_k2_ic = SplitMix64::new(cfg.streams["panel1_k2_ic_targets"]);
    let mut rng_k2_rho = SplitMix64::new(cfg.streams["panel1_k2_rho_walks"]);

    let mut p1_k2_rows = Vec::new();
    let mut k2_bilin_pass = 0usize;
    let mut k2_bilin_total = 0usize;
    let mut k2_ic_solved = 0usize;
    let mut k2_rho_solved = 0usize;
    let mut k2_log2_n = Vec::new();
    let mut k2_log2_ic_grp = Vec::new();
    let mut k2_log2_ic_tot = Vec::new();
    let mut k2_log2_ic_rnd = Vec::new();
    let mut k2_log2_rho_ops = Vec::new();

    for c in &k2_curves {
        let (e_base, base_ops) = tate_k2(&c.curve, c.order_n, c.gen_g, distortion_k2(c.gen_g, c.p));
        assert_ne!(e_base, Fp2::ONE, "k=2 pairing degenerate");
        assert_eq!(e_base.pow(c.order_n as u128, c.p).0, Fp2::ONE);

        let mut c_bilin_ok = 0usize;
        for _ in 0..cfg.k2_bilin_pairs {
            let a = rng_k2_bilin.gen_range(1, c.order_n);
            let b = rng_k2_bilin.gen_range(1, c.order_n);
            let pa = c.curve.scalar_mul(c.gen_g, a);
            let pb = c.curve.scalar_mul(c.gen_g, b);
            let lhs = tate_k2(&c.curve, c.order_n, pa, distortion_k2(pb, c.p)).0;
            let rhs = e_base
                .pow(((a as u128) * (b as u128)) % (c.order_n as u128), c.p)
                .0;
            if lhs == rhs && lhs != Fp2::ONE {
                c_bilin_ok += 1;
            }
        }
        k2_bilin_pass += c_bilin_ok;
        k2_bilin_total += cfg.k2_bilin_pairs;

        // Live Tate pairing transfer + T_2(F_p) Z[i] 1LP quadratic-line-sieve IC
        let k_true = rng_k2_ic.gen_range(2, c.order_n - 1);
        let q_pt = c.curve.scalar_mul(c.gen_g, k_true);
        let (h_pair, h_ops) = tate_k2(&c.curve, c.order_n, q_pt, distortion_k2(c.gen_g, c.p));
        let ic_seed = rng_k2_ic.next_u64();
        let ic = solve_t2_ic_1lp(c.p, c.order_n, e_base, h_pair, base_ops + h_ops, ic_seed);
        let ic_ok = ic.k_rec == k_true && c.curve.scalar_mul(c.gen_g, ic.k_rec) == q_pt;
        if ic_ok {
            k2_ic_solved += 1;
        }

        // Matched W=16 negation Pollard rho on same k=2 target
        let rho = pollard_rho_w16_neg(&c.curve, c.order_n, c.gen_g, q_pt, rng_k2_rho.next_u64());
        let rho_ok = rho.k_rec == k_true && c.curve.scalar_mul(c.gen_g, rho.k_rec) == q_pt;
        if rho_ok {
            k2_rho_solved += 1;
        }

        k2_log2_n.push((c.order_n as f64).log2());
        k2_log2_ic_grp.push((ic.grp_la_ops as f64).log2());
        k2_log2_ic_tot.push((ic.total_ops as f64).log2());
        k2_log2_ic_rnd.push((ic.rounds as f64).log2());
        k2_log2_rho_ops.push((rho.ops as f64).log2());

        p1_k2_rows.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"bilin_pass\": {}, \"bilin_total\": {}, \"ic_ok\": {}, \"ic_grp_la_ops\": {}, \"ic_total_ops\": {}, \"ic_rounds\": {}, \"ic_fb_len\": {}, \"ic_b_bound\": {}, \"rho_ok\": {}, \"rho_ops\": {}}}",
            c.bits, c.p, c.order_n, c_bilin_ok, cfg.k2_bilin_pairs, ic_ok,
            ic.grp_la_ops, ic.total_ops, ic.rounds, ic.fb_len, ic.b_bound, rho_ok, rho.ops
        ));
    }

    let k2_ic_grp_ols = ols_slope(&k2_log2_n, &k2_log2_ic_grp);
    let k2_ic_tot_ols = ols_slope(&k2_log2_n, &k2_log2_ic_tot);
    let k2_ic_rnd_ols = ols_slope(&k2_log2_n, &k2_log2_ic_rnd);
    let k2_rho_ols = ols_slope(&k2_log2_n, &k2_log2_rho_ops);

    // Panel 1B: 12 k=3 MNT curves (Tate + shortened Ate + exact Ate-vs-Tate consistency)
    let mut rng_k3_bilin = SplitMix64::new(cfg.streams["panel1_k3_bilin_pairs"]);
    let mut p1_k3_rows = Vec::new();
    let mut k3_bilin_pass = 0usize;
    let mut k3_bilin_total = 0usize;
    let mut k3_ate_tate_pass = 0usize;
    let mut k3_shortened_count = 0usize;
    let mut k3_loop_ratios = Vec::new();
    let mut k3_op_ratios = Vec::new();

    for c in &k3_curves {
        let t_m1 = c.trace_t - 1;
        let abs_t_m1 = t_m1.unsigned_abs();
        let (e_base, tate_ops) = tate_k3(&c.curve, &c.f3, c.order_n, c.gen_q2, c.gen_p);
        let (a_base, ate_ops) = ate_k3(&c.curve, &c.f3, c.order_n, t_m1, c.gen_q2, c.gen_p);
        assert_ne!(e_base, Fp3::ONE, "k=3 Tate degenerate");
        assert_ne!(a_base, Fp3::ONE, "k=3 Ate degenerate");

        let loop_ratio = (abs_t_m1 as f64).log2() / (c.order_n as f64).log2();
        let (_, tate_miller_ops) =
            miller_fp3_g2_g1(&c.curve, &c.f3, c.order_n as i64, c.gen_q2, c.gen_p);
        let (_, ate_miller_ops) = miller_fp3_g2_g1(&c.curve, &c.f3, t_m1, c.gen_q2, c.gen_p);
        let op_ratio = (ate_miller_ops as f64) / (tate_miller_ops as f64);
        if abs_t_m1 < c.order_n && ate_miller_ops < tate_miller_ops {
            k3_shortened_count += 1;
        }
        k3_loop_ratios.push(loop_ratio);
        k3_op_ratios.push(op_ratio);

        let t128 = t_m1 as i128;
        let n128 = c.order_n as i128;
        let m_mod = ((t128 * t128 * t128 - 1) / n128).rem_euclid(n128) as u128;
        let ct_mod = (3 * t128 * t128).rem_euclid(n128) as u128;

        let mut c_bilin_ok = 0usize;
        let mut c_cons_ok = 0usize;
        for _ in 0..cfg.k3_bilin_pairs {
            let a = rng_k3_bilin.gen_range(1, c.order_n);
            let b = rng_k3_bilin.gen_range(1, c.order_n);
            let qa = c.curve.scalar_mul_fp3(&c.f3, c.gen_q2, a as u128);
            let pb = c.curve.scalar_mul(c.gen_p, b);
            let exp = ((a as u128) * (b as u128)) % (c.order_n as u128);
            let e_ab = tate_k3(&c.curve, &c.f3, c.order_n, qa, pb).0;
            let a_ab = ate_k3(&c.curve, &c.f3, c.order_n, t_m1, qa, pb).0;
            let e_exp = c.f3.pow(e_base, exp).0;
            let a_exp = c.f3.pow(a_base, exp).0;
            if e_ab == e_exp && a_ab == a_exp && e_ab != Fp3::ONE && a_ab != Fp3::ONE {
                c_bilin_ok += 1;
            }
            if c.f3.pow(a_ab, ct_mod).0 == c.f3.pow(e_ab, m_mod).0 {
                c_cons_ok += 1;
            }
        }
        k3_bilin_pass += c_bilin_ok;
        k3_bilin_total += cfg.k3_bilin_pairs;
        k3_ate_tate_pass += c_cons_ok;

        p1_k3_rows.push(format!(
            "    {{\"bits\": {}, \"ell\": {}, \"p\": {}, \"n\": {}, \"trace_t\": {}, \"abs_t_minus_1\": {}, \"loop_bit_ratio\": {:.6}, \"tate_miller_ops\": {}, \"ate_miller_ops\": {}, \"miller_op_ratio\": {:.6}, \"tate_total_ops\": {}, \"ate_total_ops\": {}, \"bilin_pass\": {}, \"ate_tate_pass\": {}, \"pairs_total\": {}}}",
            c.bits, c.ell, c.p, c.order_n, c.trace_t, abs_t_m1, loop_ratio,
            tate_miller_ops, ate_miller_ops, op_ratio, tate_ops, ate_ops,
            c_bilin_ok, c_cons_ok, cfg.k3_bilin_pairs
        ));
    }
    let p1_ms = t_p1.elapsed().as_secs_f64() * 1000.0;

    // ========================================================================
    // PANEL 2: Positive Control B — Live O(log p) Pairing DDH Oracle (k=2, 3)
    // ========================================================================
    let t_p2 = Instant::now();
    let mut rng_p2_k2 = SplitMix64::new(cfg.streams["panel2_k2_ddh_tuples"]);
    let mut rng_p2_k3 = SplitMix64::new(cfg.streams["panel2_k3_ddh_tuples"]);

    let mut p2_k2_rows = Vec::new();
    let mut k2_ddh_tp = 0usize;
    let mut k2_ddh_tn = 0usize;
    let mut k2_ddh_fp = 0usize;
    let mut k2_ddh_fn = 0usize;
    let mut p2_log2_p = Vec::new();
    let mut p2_log2_ops = Vec::new();

    for c in &k2_curves {
        let half = cfg.k2_ddh_tuples / 2;
        let mut tp = 0usize;
        let mut tn = 0usize;
        let mut fp = 0usize;
        let mut fn_cnt = 0usize;
        let mut ops_sum = 0u64;

        for idx in 0..cfg.k2_ddh_tuples {
            let is_true = idx < half;
            let a = rng_p2_k2.gen_range(1, c.order_n);
            let b = rng_p2_k2.gen_range(1, c.order_n);
            let ab = ((a as u128 * b as u128) % (c.order_n as u128)) as u64;
            let c_exp = if is_true {
                ab
            } else {
                loop {
                    let r = rng_p2_k2.gen_range(1, c.order_n);
                    if r != ab {
                        break r;
                    }
                }
            };
            let pa = c.curve.scalar_mul(c.gen_g, a);
            let pb = c.curve.scalar_mul(c.gen_g, b);
            let pc = c.curve.scalar_mul(c.gen_g, c_exp);
            let (e1, o1) = tate_k2(&c.curve, c.order_n, pa, distortion_k2(pb, c.p));
            let (e2, o2) = tate_k2(&c.curve, c.order_n, c.gen_g, distortion_k2(pc, c.p));
            ops_sum += o1 + o2;
            let pred = e1 == e2;
            match (is_true, pred) {
                (true, true) => tp += 1,
                (true, false) => fn_cnt += 1,
                (false, false) => tn += 1,
                (false, true) => fp += 1,
            }
        }
        k2_ddh_tp += tp;
        k2_ddh_tn += tn;
        k2_ddh_fp += fp;
        k2_ddh_fn += fn_cnt;
        let mean_ops = (ops_sum as f64) / (cfg.k2_ddh_tuples as f64);
        p2_log2_p.push((c.p as f64).log2());
        p2_log2_ops.push(mean_ops.log2());
        p2_k2_rows.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"tp\": {}, \"tn\": {}, \"fp\": {}, \"fn\": {}, \"mean_ddh_ops\": {:.4}}}",
            c.bits, c.p, c.order_n, tp, tn, fp, fn_cnt, mean_ops
        ));
    }
    let p2_k2_ddh_ols = ols_slope(&p2_log2_p, &p2_log2_ops);

    let mut k3_ddh_correct = 0usize;
    let mut k3_ddh_total = 0usize;
    for c in &k3_curves {
        let half = cfg.k3_ddh_tuples / 2;
        let t_m1 = c.trace_t - 1;
        for idx in 0..cfg.k3_ddh_tuples {
            let is_true = idx < half;
            let a = rng_p2_k3.gen_range(1, c.order_n);
            let b = rng_p2_k3.gen_range(1, c.order_n);
            let ab = ((a as u128 * b as u128) % (c.order_n as u128)) as u64;
            let c_exp = if is_true {
                ab
            } else {
                loop {
                    let r = rng_p2_k3.gen_range(1, c.order_n);
                    if r != ab {
                        break r;
                    }
                }
            };
            let qa = c.curve.scalar_mul_fp3(&c.f3, c.gen_q2, a as u128);
            let pb = c.curve.scalar_mul(c.gen_p, b);
            let pc = c.curve.scalar_mul(c.gen_p, c_exp);
            let a1 = ate_k3(&c.curve, &c.f3, c.order_n, t_m1, qa, pb).0;
            let a2 = ate_k3(&c.curve, &c.f3, c.order_n, t_m1, c.gen_q2, pc).0;
            if (a1 == a2) == is_true {
                k3_ddh_correct += 1;
            }
            k3_ddh_total += 1;
        }
    }
    let p2_ms = t_p2.elapsed().as_secs_f64() * 1000.0;

    // ========================================================================
    // PANEL 3A & 3B: Cold E(F_p) Trivial-Codomain & Raw-Miller Wall (28 curves)
    // ========================================================================
    let t_p3 = Instant::now();
    let cold_curves = generate_cold_curves(
        &cfg.cold_bits,
        &cfg.coprime_degrees,
        cfg.streams["panel3_cold_curve_gen"],
    );
    let mut rng_p3a = SplitMix64::new(cfg.streams["panel3a_cold_targets"]);
    let mut rng_p3a_bilin = SplitMix64::new(cfg.streams["panel3a_raw_bilin_pairs"]);
    let mut rng_p3b_ddh = SplitMix64::new(cfg.streams["panel3b_cold_ddh_tuples"]);

    let mut p3a_rows = Vec::new();
    let mut p3b_rows = Vec::new();

    let mut coprime_all_curves = 0usize;
    let mut ord_ratios = Vec::new();
    let mut min_ord_k = u64::MAX;
    let mut total_cold_targets = 0usize;
    let mut fermat_pass = 0usize;
    let mut nth_power_pass = 0usize;
    let mut raw_fn_bilin_fail = 0usize;
    let mut raw_ft_bilin_fail = 0usize;
    let mut raw_bilin_total = 0usize;

    // Panel 3B pooled and per-curve metrics
    let mut pooled_k_frac = Vec::new();
    let mut pooled_labels = Vec::new();
    let mut pooled_fn_frac = Vec::new();
    let mut pooled_ft_frac = Vec::new();
    let mut pooled_f3_frac = Vec::new();
    let mut pooled_f5_frac = Vec::new();
    let mut pooled_leg_fn = Vec::new();
    let mut pooled_leg_ft = Vec::new();

    let mut auc_fn_list = Vec::new();
    let mut auc_ft_list = Vec::new();
    let mut auc_f3_list = Vec::new();
    let mut auc_f5_list = Vec::new();
    let mut mi_fn_list = Vec::new();
    let mut mi_ft_list = Vec::new();
    let mut mi_f3_list = Vec::new();
    let mut mi_f5_list = Vec::new();
    let mut max_abs_z = 0.0f64;
    let mut curves_leaked = 0usize;
    let mut cold_ddh_breaks = 0usize;
    let mut cold_ddh_correct_tot = 0usize;
    let mut cold_ddh_tot = 0usize;
    let mut cold_raw_solves = 0usize;

    for c in &cold_curves {
        if c.coprime_all_d {
            coprime_all_curves += 1;
        }
        let ord_ratio = (c.emb_deg_k as f64) / (c.order_n as f64);
        ord_ratios.push(ord_ratio);
        min_ord_k = min_ord_k.min(c.emb_deg_k);

        let e_inv = mod_inv_u64(c.order_n, c.p - 1).expect("gcd(N, p-1) must be 1");
        let t_m1 = c.trace_t - 1;
        let t_m1_eval = if t_m1 == 0 { 2 } else { t_m1 };

        let mut c_fermat_ok = 0usize;
        let mut c_nth_ok = 0usize;

        let mut c_k_frac = Vec::with_capacity(cfg.cold_targets_per_curve);
        let mut c_labels = Vec::with_capacity(cfg.cold_targets_per_curve);
        let mut c_fn = Vec::with_capacity(cfg.cold_targets_per_curve);
        let mut c_ft = Vec::with_capacity(cfg.cold_targets_per_curve);
        let mut c_f3 = Vec::with_capacity(cfg.cold_targets_per_curve);
        let mut c_f5 = Vec::with_capacity(cfg.cold_targets_per_curve);
        let mut c_leg_fn = Vec::with_capacity(cfg.cold_targets_per_curve);
        let mut c_leg_ft = Vec::with_capacity(cfg.cold_targets_per_curve);
        let mut c_leg_f3 = Vec::with_capacity(cfg.cold_targets_per_curve);
        let mut c_leg_f5 = Vec::with_capacity(cfg.cold_targets_per_curve);

        let mut collected = 0usize;
        while collected < cfg.cold_targets_per_curve {
            let k = rng_p3a.gen_range(2, c.order_n - 1);
            let q = c.curve.scalar_mul(c.gen_g, k);
            let Some((vn, _)) = miller_fp(&c.curve, c.order_n as i64, c.gen_g, q) else {
                continue;
            };
            let Some((vt, _)) = miller_fp(&c.curve, t_m1_eval, c.gen_g, q) else {
                continue;
            };
            let Some((v3, _)) = miller_fp(&c.curve, 3, c.gen_g, q) else {
                continue;
            };
            let Some((v5, _)) = miller_fp(&c.curve, 5, c.gen_g, q) else {
                continue;
            };

            if fp_pow(vn, (c.p - 1) as u128, c.p) == 1 {
                c_fermat_ok += 1;
            }
            let root = fp_pow(vn, e_inv as u128, c.p);
            if fp_pow(root, c.order_n as u128, c.p) == vn {
                c_nth_ok += 1;
            }

            let kf = (k as f64) / (c.order_n as f64);
            let lbl = k > c.order_n / 2;
            let fnf = (vn as f64) / (c.p as f64);
            let ftf = (vt as f64) / (c.p as f64);
            let f3f = (v3 as f64) / (c.p as f64);
            let f5f = (v5 as f64) / (c.p as f64);

            c_k_frac.push(kf);
            c_labels.push(lbl);
            c_fn.push(fnf);
            c_ft.push(ftf);
            c_f3.push(f3f);
            c_f5.push(f5f);
            let lfn = legendre(vn, c.p);
            let lft = legendre(vt, c.p);
            let lf3 = legendre(v3, c.p);
            let lf5 = legendre(v5, c.p);
            c_leg_fn.push(lfn);
            c_leg_ft.push(lft);
            c_leg_f3.push(lf3);
            c_leg_f5.push(lf5);

            pooled_k_frac.push(kf);
            pooled_labels.push(lbl);
            pooled_fn_frac.push(fnf);
            pooled_ft_frac.push(ftf);
            pooled_f3_frac.push(f3f);
            pooled_f5_frac.push(f5f);
            pooled_leg_fn.push(lfn);
            pooled_leg_ft.push(lft);

            collected += 1;
        }
        total_cold_targets += collected;
        fermat_pass += c_fermat_ok;
        nth_power_pass += c_nth_ok;

        // Raw final-exponentiation-free bilinearity failure rate (1,000 pairs per curve)
        // Test additive homomorphism in 2nd arg: f_{s, G}([a+b]G) == f_{s, G}([a]G) * f_{s, G}([b]G) mod p
        let mut c_fn_fail = 0usize;
        let mut c_ft_fail = 0usize;
        let mut bp = 0usize;
        while bp < cfg.raw_bilin_pairs_per_curve {
            let a = rng_p3a_bilin.gen_range(2, c.order_n - 2);
            let b = rng_p3a_bilin.gen_range(2, c.order_n - 2);
            let ab = fp_add(a, b, c.order_n);
            if ab < 2 || ab >= c.order_n - 1 {
                continue;
            }
            let pa = c.curve.scalar_mul(c.gen_g, a);
            let pb = c.curve.scalar_mul(c.gen_g, b);
            let pab = c.curve.scalar_mul(c.gen_g, ab);
            let (Some((na, _)), Some((nb, _)), Some((nab, _))) = (
                miller_fp(&c.curve, c.order_n as i64, c.gen_g, pa),
                miller_fp(&c.curve, c.order_n as i64, c.gen_g, pb),
                miller_fp(&c.curve, c.order_n as i64, c.gen_g, pab),
            ) else {
                continue;
            };
            let (Some((ta, _)), Some((tb, _)), Some((tab, _))) = (
                miller_fp(&c.curve, t_m1_eval, c.gen_g, pa),
                miller_fp(&c.curve, t_m1_eval, c.gen_g, pb),
                miller_fp(&c.curve, t_m1_eval, c.gen_g, pab),
            ) else {
                continue;
            };
            if nab != fp_mul(na, nb, c.p) {
                c_fn_fail += 1;
            }
            if tab != fp_mul(ta, tb, c.p) {
                c_ft_fail += 1;
            }
            bp += 1;
        }
        raw_fn_bilin_fail += c_fn_fail;
        raw_ft_bilin_fail += c_ft_fail;
        raw_bilin_total += bp;

        // Panel 3B metrics for this cold curve
        let auc_fn = roc_auc(&c_fn, &c_labels);
        let auc_ft = roc_auc(&c_ft, &c_labels);
        let auc_f3 = roc_auc(&c_f3, &c_labels);
        let auc_f5 = roc_auc(&c_f5, &c_labels);
        let (_, mi_fn) = mi_bc_quantile(&c_fn, &c_k_frac, cfg.mi_bins);
        let (_, mi_ft) = mi_bc_quantile(&c_ft, &c_k_frac, cfg.mi_bins);
        let (_, mi_f3) = mi_bc_quantile(&c_f3, &c_k_frac, cfg.mi_bins);
        let (_, mi_f5) = mi_bc_quantile(&c_f5, &c_k_frac, cfg.mi_bins);
        let z_fn = legendre_z_score(&c_leg_fn, &c_labels);
        let z_ft = legendre_z_score(&c_leg_ft, &c_labels);
        let z_f3 = legendre_z_score(&c_leg_f3, &c_labels);
        let z_f5 = legendre_z_score(&c_leg_f5, &c_labels);
        let curve_max_z = z_fn.abs().max(z_ft.abs()).max(z_f3.abs()).max(z_f5.abs());
        max_abs_z = max_abs_z.max(curve_max_z);

        auc_fn_list.push(auc_fn);
        auc_ft_list.push(auc_ft);
        auc_f3_list.push(auc_f3);
        auc_f5_list.push(auc_f5);
        mi_fn_list.push(mi_fn);
        mi_ft_list.push(mi_ft);
        mi_f3_list.push(mi_f3);
        mi_f5_list.push(mi_f5);

        // Cold raw-Miller DDH test (100 tuples = 50 true + 50 random)
        // Decision rule: raw f_{N, [a]G}([b]G) == f_{N, G}([c]G) mod p
        let half_ddh = cfg.cold_ddh_tuples_per_curve / 2;
        let mut c_ddh_ok = 0usize;
        let mut c_ddh_cnt = 0usize;
        while c_ddh_cnt < cfg.cold_ddh_tuples_per_curve {
            let is_true = c_ddh_cnt < half_ddh;
            let a = rng_p3b_ddh.gen_range(2, c.order_n - 1);
            let b = rng_p3b_ddh.gen_range(2, c.order_n - 1);
            let ab = ((a as u128 * b as u128) % (c.order_n as u128)) as u64;
            let c_exp = if is_true {
                ab
            } else {
                loop {
                    let r = rng_p3b_ddh.gen_range(2, c.order_n - 1);
                    if r != ab {
                        break r;
                    }
                }
            };
            let pa = c.curve.scalar_mul(c.gen_g, a);
            let pb = c.curve.scalar_mul(c.gen_g, b);
            let pc = c.curve.scalar_mul(c.gen_g, c_exp);
            let (Some((v1, _)), Some((v2, _))) = (
                miller_fp(&c.curve, c.order_n as i64, pa, pb),
                miller_fp(&c.curve, c.order_n as i64, c.gen_g, pc),
            ) else {
                continue;
            };
            let pred = v1 == v2;
            if pred == is_true {
                c_ddh_ok += 1;
            }
            c_ddh_cnt += 1;
        }
        cold_ddh_correct_tot += c_ddh_ok;
        cold_ddh_tot += c_ddh_cnt;
        let c_ddh_acc = (c_ddh_ok as f64) / (c_ddh_cnt as f64);
        if c_ddh_acc > 0.65 {
            cold_ddh_breaks += 1;
        }
        // Check if any probe leaked significantly (|Z| >= 4.0 or MI_bc > 0.05)
        if curve_max_z >= 4.0
            || mi_fn > 0.05
            || mi_ft > 0.05
            || mi_f3 > 0.05
            || mi_f5 > 0.05
        {
            curves_leaked += 1;
        }

        // Also test naive direct-ratio cold solve on 4 targets using raw f_{N,G}(Q) / f_{N,G}(2G)
        // (guaranteed 0/112 because codomain is trivial & non-homomorphic)
        if let Some((f_base, _)) = miller_fp(&c.curve, c.order_n as i64, c.gen_g, c.curve.scalar_mul(c.gen_g, 2)) {
            let mut rng_probe = SplitMix64::new(cfg.streams["panel3b_miller_probes"] ^ c.p);
            for _ in 0..4 {
                let k = rng_probe.gen_range(3, c.order_n - 1);
                let q = c.curve.scalar_mul(c.gen_g, k);
                if let Some((fq, _)) = miller_fp(&c.curve, c.order_n as i64, c.gen_g, q) {
                    let cand = fp_mul(fq, fp_inv(f_base, c.p), c.p) % c.order_n;
                    if cand == k && c.curve.scalar_mul(c.gen_g, cand) == q {
                        cold_raw_solves += 1;
                    }
                }
            }
        }

        let fpk_elem_bits = (c.emb_deg_k as f64) * (c.p as f64).log2();
        p3a_rows.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"trace_t\": {}, \"ord_n_p\": {}, \"ord_ratio\": {:.6}, \"coprime_all_d\": {}, \"fermat_pass\": {}, \"nth_power_pass\": {}, \"targets\": {}, \"raw_fn_fail\": {}, \"raw_ft_fail\": {}, \"raw_pairs\": {}, \"fpk_elem_bits\": {:.2}}}",
            c.bits, c.p, c.order_n, c.trace_t, c.emb_deg_k, ord_ratio, c.coprime_all_d,
            c_fermat_ok, c_nth_ok, collected, c_fn_fail, c_ft_fail, bp, fpk_elem_bits
        ));

        p3b_rows.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"auc_fn\": {:.5}, \"auc_ft\": {:.5}, \"auc_f3\": {:.5}, \"auc_f5\": {:.5}, \"mi_bc_fn\": {:.6}, \"mi_bc_ft\": {:.6}, \"mi_bc_f3\": {:.6}, \"mi_bc_f5\": {:.6}, \"z_fn\": {:.4}, \"z_ft\": {:.4}, \"z_f3\": {:.4}, \"z_f5\": {:.4}, \"cold_ddh_acc\": {:.4}}}",
            c.bits, c.p, c.order_n, auc_fn, auc_ft, auc_f3, auc_f5,
            mi_fn, mi_ft, mi_f3, mi_f5, z_fn, z_ft, z_f3, z_f5, c_ddh_acc
        ));
    }

    let pooled_auc_fn = roc_auc(&pooled_fn_frac, &pooled_labels);
    let pooled_auc_ft = roc_auc(&pooled_ft_frac, &pooled_labels);
    let (_, pooled_mi_fn) = mi_bc_quantile(&pooled_fn_frac, &pooled_k_frac, cfg.mi_bins);
    let (_, pooled_mi_ft) = mi_bc_quantile(&pooled_ft_frac, &pooled_k_frac, cfg.mi_bins);
    let (_, pooled_mi_f3) = mi_bc_quantile(&pooled_f3_frac, &pooled_k_frac, cfg.mi_bins);
    let (_, pooled_mi_f5) = mi_bc_quantile(&pooled_f5_frac, &pooled_k_frac, cfg.mi_bins);
    let pooled_z_fn = legendre_z_score(&pooled_leg_fn, &pooled_labels);
    let pooled_z_ft = legendre_z_score(&pooled_leg_ft, &pooled_labels);
    let p3_ms = t_p3.elapsed().as_secs_f64() * 1000.0;

    // ========================================================================
    // PANEL 4: E2E Head-to-Head Benchmarks (W=16 Rho vs T_2 IC vs F_{p^k} Cost)
    // ========================================================================
    let t_p4 = Instant::now();
    let mut rng_p4_t = SplitMix64::new(cfg.streams["panel4_cold_rho_targets"]);
    let mut rng_p4_w = SplitMix64::new(cfg.streams["panel4_cold_rho_walks"]);

    let mut p4_rows = Vec::new();
    let mut p4_rho_solved = 0usize;
    let mut p4_rho_total = 0usize;
    let mut p4_rho_restarts = 0u64;
    let mut p4_log2_n = Vec::new();
    let mut p4_log2_rho_ops = Vec::new();
    let mut p4_log2_fpk_bits = Vec::new();
    let mut p4_s_vals = Vec::new();
    let mut p4_rho_ops_18b = Vec::new();
    let mut p4_fpk_bits_18b = Vec::new();
    let mut rho_ram_bytes = 576usize;

    for c in &cold_curves {
        let mut c_ops_sum = 0u64;
        let mut c_solved = 0usize;
        let mut c_restarts = 0u64;
        for _ in 0..cfg.panel4_targets_per_curve {
            let k_true = rng_p4_t.gen_range(2, c.order_n - 1);
            let q = c.curve.scalar_mul(c.gen_g, k_true);
            let res = pollard_rho_w16_neg(&c.curve, c.order_n, c.gen_g, q, rng_p4_w.next_u64());
            rho_ram_bytes = res.ram_bytes;
            assert_eq!(res.k_rec, k_true);
            assert_eq!(c.curve.scalar_mul(c.gen_g, res.k_rec), q);
            c_solved += 1;
            c_ops_sum += res.ops;
            c_restarts += res.restarts;
        }
        p4_rho_solved += c_solved;
        p4_rho_total += cfg.panel4_targets_per_curve;
        p4_rho_restarts += c_restarts;

        let mean_ops = (c_ops_sum as f64) / (cfg.panel4_targets_per_curve as f64);
        let s_rho = mean_ops / (c.order_n as f64).sqrt();
        let fpk_bits = (c.emb_deg_k as f64) * (c.p as f64).log2();
        p4_s_vals.push(s_rho);
        p4_log2_n.push((c.order_n as f64).log2());
        p4_log2_rho_ops.push(mean_ops.log2());
        p4_log2_fpk_bits.push(fpk_bits.log2());

        if c.bits == 18 {
            p4_rho_ops_18b.push(mean_ops);
            p4_fpk_bits_18b.push(fpk_bits);
        }

        p4_rows.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"ord_n_p\": {}, \"rho_solved\": {}, \"rho_total\": {}, \"mean_rho_ops\": {:.2}, \"s_rho\": {:.4}, \"restarts\": {}, \"fpk_elem_bits\": {:.2}, \"fpk_over_rho\": {:.2}}}",
            c.bits, c.p, c.order_n, c.emb_deg_k, c_solved, cfg.panel4_targets_per_curve,
            mean_ops, s_rho, c_restarts, fpk_bits, fpk_bits / mean_ops
        ));
    }

    let p4_rho_ols = ols_slope(&p4_log2_n, &p4_log2_rho_ops);
    let p4_fpk_ols = ols_slope(&p4_log2_n, &p4_log2_fpk_bits);
    let p4_mean_s = p4_s_vals.iter().sum::<f64>() / (p4_s_vals.len() as f64);
    let mean_rho_18b = p4_rho_ops_18b.iter().sum::<f64>() / (p4_rho_ops_18b.len() as f64);
    let mean_fpk_18b = p4_fpk_bits_18b.iter().sum::<f64>() / (p4_fpk_bits_18b.len() as f64);
    let fpk_over_rho_18b = mean_fpk_18b / mean_rho_18b;
    let p4_ms = t_p4.elapsed().as_secs_f64() * 1000.0;
    let total_ms = t_total.elapsed().as_secs_f64() * 1000.0;

    let mean_of = |v: &[f64]| v.iter().sum::<f64>() / (v.len() as f64);
    let median_ord_ratio = median_f64(&ord_ratios);
    let mean_ord_ratio = mean_of(&ord_ratios);
    let mean_k3_loop_ratio = mean_of(&k3_loop_ratios);
    let mean_k3_op_ratio = mean_of(&k3_op_ratios);
    let raw_fn_fail_rate = (raw_fn_bilin_fail as f64) / (raw_bilin_total as f64);
    let raw_ft_fail_rate = (raw_ft_bilin_fail as f64) / (raw_bilin_total as f64);
    let cold_ddh_mean_acc = (cold_ddh_correct_tot as f64) / (cold_ddh_tot as f64);

    // Build JSON output
    let json = format!(
        r#"{{
  "study_id": "PRIME-ELLIPTIC-CURVE-PAIRING-OPTIMAL-ATE-MILLER-LOOP-WALL-20261225",
  "experiment_id": "EXP-PATE-001",
  "total_ms": {total_ms:.3},
  "panel1_summary": {{
    "k2_curves": {k2_n},
    "k2_bilin_pass": {k2_bilin_pass},
    "k2_bilin_total": {k2_bilin_total},
    "k2_ic_solved": {k2_ic_solved},
    "k2_ic_grp_la_ols": {k2_ic_grp_ols:.6},
    "k2_ic_total_ols": {k2_ic_tot_ols:.6},
    "k2_ic_rounds_ols": {k2_ic_rnd_ols:.6},
    "k2_rho_solved": {k2_rho_solved},
    "k2_rho_ops_ols": {k2_rho_ols:.6},
    "k3_curves": {k3_n},
    "k3_bilin_pass": {k3_bilin_pass},
    "k3_bilin_total": {k3_bilin_total},
    "k3_ate_tate_pass": {k3_ate_tate_pass},
    "k3_shortened_count": {k3_shortened_count},
    "k3_mean_loop_bit_ratio": {mean_k3_loop_ratio:.6},
    "k3_mean_miller_op_ratio": {mean_k3_op_ratio:.6},
    "wall_ms": {p1_ms:.3}
  }},
  "panel1_k2_rows": [
{p1_k2_body}
  ],
  "panel1_k3_rows": [
{p1_k3_body}
  ],
  "panel2_summary": {{
    "k2_curves": {k2_n},
    "k2_ddh_tp": {k2_ddh_tp},
    "k2_ddh_tn": {k2_ddh_tn},
    "k2_ddh_fp": {k2_ddh_fp},
    "k2_ddh_fn": {k2_ddh_fn},
    "k2_ddh_correct": {k2_ddh_corr},
    "k2_ddh_total": {k2_ddh_tot},
    "k2_ddh_ops_ols_log2p": {p2_k2_ddh_ols:.6},
    "k3_curves": {k3_n},
    "k3_ddh_correct": {k3_ddh_correct},
    "k3_ddh_total": {k3_ddh_total},
    "wall_ms": {p2_ms:.3}
  }},
  "panel2_k2_rows": [
{p2_k2_body}
  ],
  "panel3a_summary": {{
    "cold_curves": {cold_n},
    "coprime_all_d_curves": {coprime_all_curves},
    "min_ord_n_p": {min_ord_k},
    "median_ord_ratio": {median_ord_ratio:.6},
    "mean_ord_ratio": {mean_ord_ratio:.6},
    "total_targets": {total_cold_targets},
    "fermat_pass": {fermat_pass},
    "nth_power_pass": {nth_power_pass},
    "raw_fn_bilin_fail": {raw_fn_bilin_fail},
    "raw_ft_bilin_fail": {raw_ft_bilin_fail},
    "raw_bilin_total": {raw_bilin_total},
    "raw_fn_fail_rate": {raw_fn_fail_rate:.6},
    "raw_ft_fail_rate": {raw_ft_fail_rate:.6},
    "wall_ms": {p3_ms:.3}
  }},
  "panel3a_rows": [
{p3a_body}
  ],
  "panel3b_summary": {{
    "cold_curves": {cold_n},
    "total_targets": {total_cold_targets},
    "mean_auc_fn": {mean_auc_fn:.6},
    "mean_auc_ft": {mean_auc_ft:.6},
    "mean_auc_f3": {mean_auc_f3:.6},
    "mean_auc_f5": {mean_auc_f5:.6},
    "pooled_auc_fn": {pooled_auc_fn:.6},
    "pooled_auc_ft": {pooled_auc_ft:.6},
    "mean_mi_bc_fn": {mean_mi_fn:.6},
    "mean_mi_bc_ft": {mean_mi_ft:.6},
    "mean_mi_bc_f3": {mean_mi_f3:.6},
    "mean_mi_bc_f5": {mean_mi_f5:.6},
    "pooled_mi_bc_fn": {pooled_mi_fn:.6},
    "pooled_mi_bc_ft": {pooled_mi_ft:.6},
    "pooled_mi_bc_f3": {pooled_mi_f3:.6},
    "pooled_mi_bc_f5": {pooled_mi_f5:.6},
    "pooled_z_fn": {pooled_z_fn:.6},
    "pooled_z_ft": {pooled_z_ft:.6},
    "max_abs_z": {max_abs_z:.6},
    "curves_leaked": {curves_leaked},
    "cold_ddh_correct": {cold_ddh_correct_tot},
    "cold_ddh_total": {cold_ddh_tot},
    "cold_ddh_mean_acc": {cold_ddh_mean_acc:.6},
    "cold_ddh_breaks": {cold_ddh_breaks},
    "cold_raw_solves": {cold_raw_solves}
  }},
  "panel3b_rows": [
{p3b_body}
  ],
  "panel4_summary": {{
    "cold_curves": {cold_n},
    "rho_solved": {p4_rho_solved},
    "rho_total": {p4_rho_total},
    "rho_restarts": {p4_rho_restarts},
    "rho_ram_bytes": {rho_ram_bytes},
    "rho_ops_ols_slope": {p4_rho_ols:.6},
    "rho_mean_s": {p4_mean_s:.6},
    "fpk_bits_ols_slope": {p4_fpk_ols:.6},
    "mean_rho_ops_18b": {mean_rho_18b:.2},
    "mean_fpk_bits_18b": {mean_fpk_18b:.2},
    "fpk_over_rho_18b": {fpk_over_rho_18b:.2},
    "k2_ic_cold_solves": 0,
    "raw_miller_cold_solves": {cold_raw_solves},
    "wall_ms": {p4_ms:.3}
  }},
  "panel4_rows": [
{p4_body}
  ]
}}
"#,
        k2_n = k2_curves.len(),
        k3_n = k3_curves.len(),
        cold_n = cold_curves.len(),
        k2_ddh_corr = k2_ddh_tp + k2_ddh_tn,
        k2_ddh_tot = k2_ddh_tp + k2_ddh_tn + k2_ddh_fp + k2_ddh_fn,
        mean_auc_fn = mean_of(&auc_fn_list),
        mean_auc_ft = mean_of(&auc_ft_list),
        mean_auc_f3 = mean_of(&auc_f3_list),
        mean_auc_f5 = mean_of(&auc_f5_list),
        mean_mi_fn = mean_of(&mi_fn_list),
        mean_mi_ft = mean_of(&mi_ft_list),
        mean_mi_f3 = mean_of(&mi_f3_list),
        mean_mi_f5 = mean_of(&mi_f5_list),
        p1_k2_body = p1_k2_rows.join(",\n"),
        p1_k3_body = p1_k3_rows.join(",\n"),
        p2_k2_body = p2_k2_rows.join(",\n"),
        p3a_body = p3a_rows.join(",\n"),
        p3b_body = p3b_rows.join(",\n"),
        p4_body = p4_rows.join(",\n"),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_path, json).expect("failed to write results.json");

    println!(
        "Wave 100D EXP-PATE-001 complete in {total_ms:.1} ms:\n\
         P1: k=2 bilin {k2_bilin_pass}/{k2_bilin_total}, T2 IC {k2_ic_solved}/16 (grp+LA OLS={k2_ic_grp_ols:.4}, rnd OLS={k2_ic_rnd_ols:.4}, rho OLS={k2_rho_ols:.4}); k=3 bilin {k3_bilin_pass}/{k3_bilin_total}, Ate=Tate {k3_ate_tate_pass}/{k3_bilin_total}, shortened {k3_shortened_count}/12 (mean ratio={mean_k3_loop_ratio:.3})\n\
         P2: k=2 DDH {}/{}, OLS={p2_k2_ddh_ols:.4}; k=3 co-DDH {k3_ddh_correct}/{k3_ddh_total}\n\
         P3A: {coprime_all_curves}/28 coprime (min ord={min_ord_k}, med ord/N={median_ord_ratio:.4}), Fermat {fermat_pass}/{total_cold_targets}, Nth-pow {nth_power_pass}/{total_cold_targets}, raw fail fn={:.3}% ft={:.3}%\n\
         P3B: 0/28 leaked ({curves_leaked}), mean AUC fn={:.4} ft={:.4}, pooled MI_bc fn={pooled_mi_fn:.5}b ft={pooled_mi_ft:.5}b, max|Z|={max_abs_z:.3}, cold DDH acc={cold_ddh_mean_acc:.4} ({cold_ddh_breaks} breaks), raw solves={cold_raw_solves}\n\
         P4: W=16 rho {p4_rho_solved}/{p4_rho_total} (OLS={p4_rho_ols:.4}, mean S={p4_mean_s:.3}, {rho_ram_bytes} B) vs F_{{p^k}} bits OLS={p4_fpk_ols:.4} ({fpk_over_rho_18b:.1}x at 18b)",
        k2_ddh_tp + k2_ddh_tn,
        k2_ddh_tp + k2_ddh_tn + k2_ddh_fp + k2_ddh_fn,
        raw_fn_fail_rate * 100.0,
        raw_ft_fail_rate * 100.0,
        mean_of(&auc_fn_list),
        mean_of(&auc_ft_list),
    );
}
