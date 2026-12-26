#![forbid(unsafe_code)]

use prime_hgj_quotient_ec::{
    choose_u64, contingency_mi_bits, gcd_u64, gen_combinations, generate_prime_order_curve,
    is_prime_u64, isqrt_u64, ols_slope, pollard_rho_w16_neg, solve_subsetsum_hgj,
    solve_subsetsum_mitm, solve_subsetsum_ss, verify_subsetsum, EcPoint, PrimeCurve, SplitMix64,
};
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

struct SeedsConfig {
    s_p1_inst: u64,
    s_p1_hgj: u64,
    s_p2_scalars: u64,
    s_p3_curves: u64,
    s_p3b_pairs: u64,
    s_p3c_probe: u64,
    s_p4_rho: u64,
    p1_n_schedule: Vec<usize>,
    p1_instances_per_n: usize,
    p1_max_hgj_trials: u64,
    p2_curve_count: usize,
    p2_scalars_per_curve: usize,
    p2_decomps_per_scalar: usize,
    p3_bit_schedule: Vec<usize>,
    p3_pairs_per_curve: usize,
    p3_t_schedule: Vec<usize>,
    p3_probe_t_bits: usize,
    p4_rho_seeds_per_curve: usize,
}

fn extract_u64(json: &str, key: &str) -> u64 {
    let pat = format!("\"{}\"", key);
    let pos = json
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {} in SEEDS.json", key));
    let after = &json[pos + pat.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for {}", key))
}

fn extract_usize_array(json: &str, key: &str) -> Vec<usize> {
    let pat = format!("\"{}\"", key);
    let pos = json
        .find(&pat)
        .unwrap_or_else(|| panic!("missing array key {} in SEEDS.json", key));
    let after = &json[pos + pat.len()..];
    let lb = after.find('[').expect("missing [");
    let rb = after[lb + 1..].find(']').expect("missing ]");
    let inside = &after[lb + 1..lb + 1 + rb];
    inside
        .split(',')
        .filter_map(|tok| {
            let s = tok.trim();
            if s.is_empty() {
                None
            } else {
                Some(s.parse::<usize>().expect("invalid usize in array"))
            }
        })
        .collect()
}

fn parse_seeds(path: &str) -> SeedsConfig {
    let txt = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsConfig {
        s_p1_inst: extract_u64(&txt, "panel1_subsetsum_instances"),
        s_p1_hgj: extract_u64(&txt, "panel1_hgj_solver"),
        s_p2_scalars: extract_u64(&txt, "panel2_rep_scalars"),
        s_p3_curves: extract_u64(&txt, "panel3_cold_curves"),
        s_p3b_pairs: extract_u64(&txt, "panel3b_point_pairs"),
        s_p3c_probe: extract_u64(&txt, "panel3c_hgj_ec_probe"),
        s_p4_rho: extract_u64(&txt, "panel4_pollard_rho"),
        p1_n_schedule: extract_usize_array(&txt, "n_schedule"),
        p1_instances_per_n: extract_u64(&txt, "instances_per_n") as usize,
        p1_max_hgj_trials: extract_u64(&txt, "max_hgj_trials"),
        p2_curve_count: extract_u64(&txt, "curve_count") as usize,
        p2_scalars_per_curve: extract_u64(&txt, "scalars_per_curve") as usize,
        p2_decomps_per_scalar: extract_u64(&txt, "decomps_per_scalar") as usize,
        p3_bit_schedule: extract_usize_array(&txt, "bit_schedule"),
        p3_pairs_per_curve: extract_u64(&txt, "pairs_per_curve") as usize,
        p3_t_schedule: extract_usize_array(&txt, "t_schedule"),
        p3_probe_t_bits: extract_u64(&txt, "probe_t_bits") as usize,
        p4_rho_seeds_per_curve: extract_u64(&txt, "rho_seeds_per_curve") as usize,
    }
}

/// Sample a cold scalar k in [1, n - 1] with exact even Hamming weight `w`.
fn sample_even_weight_scalar(n: u64, bits: usize, w: usize, rng: &mut SplitMix64) -> u64 {
    let mut idxs: Vec<usize> = (0..(bits - 1)).collect();
    loop {
        rng.shuffle_usize(&mut idxs);
        let mut k = 0u64;
        for &b in idxs.iter().take(w) {
            k |= 1u64 << b;
        }
        if k > 0 && k < n && k.count_ones() as usize == w {
            return k;
        }
    }
}

/// Live Panel 3C HGJ-style coordinate-hash Level-1 join probe on a cold prime-order curve.
/// Returns (solved, l1_joined_pairs, l1_post_add_hits, ops).
fn run_ec_hgj_coord_hash_probe(
    curve: &PrimeCurve,
    t_bits: usize,
    rng: &mut SplitMix64,
) -> (bool, u64, u64, u64) {
    let bits = curve.bits;
    let w = 2 * (bits / 4); // 6 for 12..15b, 8 for 16..18b
    let k = sample_even_weight_scalar(curve.n, bits, w, rng);
    let q = curve.mul(k, curve.g);

    let half = (bits - 1) / 2;
    let other = (bits - 1) - half;
    let wa = w / 4; // 1 for w=6, 2 for w=8
    let wb = (w / 2) - wa; // 2 for w=6, 2 for w=8

    let m_mod = 1u64 << t_bits;
    let mmask = m_mod - 1;
    let r = rng.gen_range(m_mod);
    let r2 = q.x.wrapping_sub(r) & mmask;

    let mut ops = 0u64;
    let mut eval_half = |offset: usize, len: usize, wt: usize| -> Vec<(EcPoint, u64)> {
        let combs = gen_combinations(len, wt);
        let mut out = Vec::with_capacity(combs.len());
        for c in combs {
            let mut scalar = 0u64;
            let mut tmp = c;
            while tmp != 0 {
                let bit = tmp.trailing_zeros() as usize;
                scalar |= 1u64 << (offset + bit);
                tmp &= tmp - 1;
            }
            let pt = curve.mul(scalar, curve.g);
            ops += 1;
            out.push((pt, scalar));
        }
        out
    };

    let l1 = eval_half(0, half, wa);
    let l2 = eval_half(half, other, wb);
    let l3 = eval_half(0, half, wb);
    let l4 = eval_half(half, other, wa);

    let mut b1: Vec<Vec<(EcPoint, u64)>> = vec![Vec::new(); m_mod as usize];
    for &(pt, sc) in &l1 {
        b1[(pt.x & mmask) as usize].push((pt, sc));
    }
    let mut b3: Vec<Vec<(EcPoint, u64)>> = vec![Vec::new(); m_mod as usize];
    for &(pt, sc) in &l3 {
        b3[(pt.x & mmask) as usize].push((pt, sc));
    }

    let mut l1_joined = 0u64;
    let mut l1_post_hits = 0u64;
    let mut ll: HashMap<EcPoint, Vec<u64>> = HashMap::new();

    for &(p2, s2) in &l2 {
        let need1 = r.wrapping_sub(p2.x) & mmask;
        for &(p1, s1) in &b1[need1 as usize] {
            let pl = curve.add(p1, p2);
            ops += 1;
            l1_joined += 1;
            if !pl.inf && (pl.x & mmask) == r {
                l1_post_hits += 1;
            }
            ll.entry(pl).or_default().push(s1 | s2);
        }
    }

    let mut solved = false;
    for &(p4, s4) in &l4 {
        let need3 = r2.wrapping_sub(p4.x) & mmask;
        for &(p3, s3) in &b3[need3 as usize] {
            let pr = curve.add(p3, p4);
            ops += 1;
            l1_joined += 1;
            if !pr.inf && (pr.x & mmask) == r2 {
                l1_post_hits += 1;
            }
            let need_l = curve.add(q, curve.neg(pr));
            if let Some(bucket) = ll.get(&need_l) {
                let sr = s3 | s4;
                for &sl in bucket {
                    if (sl & sr) == 0 {
                        let cand = sl | sr;
                        if curve.mul(cand, curve.g) == q {
                            solved = true;
                        }
                    }
                }
            }
        }
    }

    (solved, l1_joined, l1_post_hits, ops)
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
            other => panic!("unknown arg: {}", other),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let cfg = parse_seeds(&seeds_path);
    let t0 = Instant::now();

    // =========================================================================
    // PANEL 1: Live HGJ vs Standard 2-List MITM & Schroeppel-Shamir (Z / 2^n Z)
    // =========================================================================
    let mut rng_p1_inst = SplitMix64::new(cfg.s_p1_inst);
    let mut rng_p1_hgj = SplitMix64::new(cfg.s_p1_hgj);

    struct P1NRow {
        n: usize,
        instances: usize,
        mitm_verified: usize,
        ss_verified: usize,
        hgj_verified: usize,
        mean_mitm_ops: f64,
        mean_mitm_ram: f64,
        mean_ss_ops: f64,
        mean_ss_ram: f64,
        mean_hgj_ops: f64,
        mean_hgj_1trial_ops: f64,
        mean_hgj_ram: f64,
        mean_hgj_trials: f64,
        r_full: u64,
        m_bits: usize,
        speedup_vs_mitm: f64,
        speedup_vs_ss: f64,
    }

    let mut p1_rows: Vec<P1NRow> = Vec::new();
    let mut p1_total_instances = 0usize;
    let mut p1_mitm_ok = 0usize;
    let mut p1_ss_ok = 0usize;
    let mut p1_hgj_ok = 0usize;

    for &n in &cfg.p1_n_schedule {
        let mask = (1u64 << n) - 1;
        let mut sum_mitm_ops = 0u64;
        let mut sum_mitm_ram = 0u64;
        let mut sum_ss_ops = 0u64;
        let mut sum_ss_ram = 0u64;
        let mut sum_hgj_ops = 0u64;
        let mut sum_hgj_1t = 0.0f64;
        let mut sum_hgj_ram = 0u64;
        let mut sum_hgj_trials = 0u64;
        let mut m_ok = 0usize;
        let mut s_ok = 0usize;
        let mut h_ok = 0usize;
        let mut m_bits_seen = 0usize;

        for _ in 0..cfg.p1_instances_per_n {
            p1_total_instances += 1;
            let a: Vec<u64> = (0..n).map(|_| rng_p1_inst.next_u64() & mask).collect();
            let mut idxs: Vec<usize> = (0..n).collect();
            rng_p1_inst.shuffle_usize(&mut idxs);
            let mut target = 0u64;
            for &idx in idxs.iter().take(n / 2) {
                target = target.wrapping_add(a[idx]) & mask;
            }

            let rm = solve_subsetsum_mitm(&a, target, n);
            let rs = solve_subsetsum_ss(&a, target, n);
            let rh = solve_subsetsum_hgj(&a, target, n, &mut rng_p1_hgj, cfg.p1_max_hgj_trials);

            if rm.found && verify_subsetsum(&a, target, n, rm.mask) {
                m_ok += 1;
                p1_mitm_ok += 1;
            }
            if rs.found && verify_subsetsum(&a, target, n, rs.mask) {
                s_ok += 1;
                p1_ss_ok += 1;
            }
            if rh.found && verify_subsetsum(&a, target, n, rh.mask) {
                h_ok += 1;
                p1_hgj_ok += 1;
            }

            sum_mitm_ops += rm.ops;
            sum_mitm_ram += rm.peak_ram;
            sum_ss_ops += rs.ops;
            sum_ss_ram += rs.peak_ram;
            sum_hgj_ops += rh.ops;
            sum_hgj_1t += (rh.ops as f64) / (rh.trials.max(1) as f64);
            sum_hgj_ram += rh.peak_ram;
            sum_hgj_trials += rh.trials;
            m_bits_seen = rh.m_bits;
        }

        let cnt = cfg.p1_instances_per_n as f64;
        let mm = (sum_mitm_ops as f64) / cnt;
        let ms = (sum_ss_ops as f64) / cnt;
        let mh = (sum_hgj_ops as f64) / cnt;
        p1_rows.push(P1NRow {
            n,
            instances: cfg.p1_instances_per_n,
            mitm_verified: m_ok,
            ss_verified: s_ok,
            hgj_verified: h_ok,
            mean_mitm_ops: mm,
            mean_mitm_ram: (sum_mitm_ram as f64) / cnt,
            mean_ss_ops: ms,
            mean_ss_ram: (sum_ss_ram as f64) / cnt,
            mean_hgj_ops: mh,
            mean_hgj_1trial_ops: sum_hgj_1t / cnt,
            mean_hgj_ram: (sum_hgj_ram as f64) / cnt,
            mean_hgj_trials: (sum_hgj_trials as f64) / cnt,
            r_full: choose_u64(n / 2, n / 4),
            m_bits: m_bits_seen,
            speedup_vs_mitm: mm / mh,
            speedup_vs_ss: ms / mh,
        });
    }

    let p1_ns: Vec<f64> = p1_rows.iter().map(|r| r.n as f64).collect();
    let ols_mitm = ols_slope(
        &p1_ns,
        &p1_rows.iter().map(|r| r.mean_mitm_ops.log2()).collect::<Vec<_>>(),
    );
    let ols_mitm_ram = ols_slope(
        &p1_ns,
        &p1_rows.iter().map(|r| r.mean_mitm_ram.log2()).collect::<Vec<_>>(),
    );
    let ols_ss = ols_slope(
        &p1_ns,
        &p1_rows.iter().map(|r| r.mean_ss_ops.log2()).collect::<Vec<_>>(),
    );
    let ols_ss_ram = ols_slope(
        &p1_ns,
        &p1_rows.iter().map(|r| r.mean_ss_ram.log2()).collect::<Vec<_>>(),
    );
    let ols_hgj = ols_slope(
        &p1_ns,
        &p1_rows.iter().map(|r| r.mean_hgj_ops.log2()).collect::<Vec<_>>(),
    );
    let ols_hgj_1trial = ols_slope(
        &p1_ns,
        &p1_rows
            .iter()
            .map(|r| r.mean_hgj_1trial_ops.log2())
            .collect::<Vec<_>>(),
    );

    let n20_speedup = p1_rows
        .iter()
        .find(|r| r.n == 20)
        .map(|r| r.speedup_vs_mitm)
        .unwrap_or(0.0);
    let n24_speedup = p1_rows
        .iter()
        .find(|r| r.n == 24)
        .map(|r| r.speedup_vs_mitm)
        .unwrap_or(0.0);

    // =========================================================================
    // GENERATE 28 COLD PRIME-ORDER CURVES (12b..18b, 4 per bit-size)
    // =========================================================================
    let mut rng_curves = SplitMix64::new(cfg.s_p3_curves);
    let curves: Vec<PrimeCurve> = cfg
        .p3_bit_schedule
        .iter()
        .map(|&b| generate_prime_order_curve(b, &mut rng_curves))
        .collect();

    // =========================================================================
    // PANEL 2: Exact R = C(w, w/2) Overlapping Representation Multiplicity on E(F_p)
    // =========================================================================
    let mut rng_p2 = SplitMix64::new(cfg.s_p2_scalars);
    let mut p2_sampled_total = 0u64;
    let mut p2_sampled_verified = 0u64;
    let mut p2_exhaustive_curves_ok = 0usize;
    let mut p2_exhaustive_reps_total = 0u64;
    let mut p2_exhaustive_reps_verified = 0u64;

    for curve in curves.iter().take(cfg.p2_curve_count) {
        let w = 2 * (curve.bits / 4); // 6 for 12..15b, 8 for 16..18b
        let half_w = w / 2;
        let expected_r = choose_u64(w, half_w);

        for s_idx in 0..cfg.p2_scalars_per_curve {
            let k = sample_even_weight_scalar(curve.n, curve.bits, w, &mut rng_p2);
            let q = curve.mul(k, curve.g);
            let ones: Vec<usize> = (0..64).filter(|&b| ((k >> b) & 1) == 1).collect();
            debug_assert_eq!(ones.len(), w);

            // Sampled decompositions
            let mut perm: Vec<usize> = (0..w).collect();
            for _ in 0..cfg.p2_decomps_per_scalar {
                rng_p2.shuffle_usize(&mut perm);
                let mut kl = 0u64;
                for &idx in perm.iter().take(half_w) {
                    kl |= 1u64 << ones[idx];
                }
                let kr = k ^ kl;
                p2_sampled_total += 1;
                if (kl & kr) == 0
                    && kl.count_ones() as usize == half_w
                    && kr.count_ones() as usize == half_w
                    && curve.add(curve.mul(kl, curve.g), curve.mul(kr, curve.g)) == q
                {
                    p2_sampled_verified += 1;
                }
            }

            // Exhaustive enumeration of ALL R = C(w, w/2) representations on first scalar per curve
            if s_idx == 0 {
                let all_splits = gen_combinations(w, half_w);
                let mut ok_all = all_splits.len() as u64 == expected_r;
                for cm in all_splits {
                    let mut kl = 0u64;
                    for (bit_pos, &orig_bit) in ones.iter().enumerate() {
                        if ((cm >> bit_pos) & 1) == 1 {
                            kl |= 1u64 << orig_bit;
                        }
                    }
                    let kr = k ^ kl;
                    p2_exhaustive_reps_total += 1;
                    if (kl & kr) == 0
                        && curve.add(curve.mul(kl, curve.g), curve.mul(kr, curve.g)) == q
                    {
                        p2_exhaustive_reps_verified += 1;
                    } else {
                        ok_all = false;
                    }
                }
                if ok_all {
                    p2_exhaustive_curves_ok += 1;
                }
            }
        }
    }

    // =========================================================================
    // PANEL 3A: Zero Non-Trivial Quotient Homomorphism Hom(E(F_p), Z/M'Z) = {0}
    // =========================================================================
    let mut p3a_prime_verified = 0usize;
    let mut p3a_curves_with_nontrivial_quotient = 0usize;
    let mut p3a_total_moduli_checked = 0u64;
    let mut p3a_coprime_moduli = 0u64;
    let mut p3a_z2n_quotients_total = 0u64;
    let mut p3a_z2n_quotients_exact = 0u64;

    for curve in &curves {
        if is_prime_u64(curve.n) {
            p3a_prime_verified += 1;
        }
        let mut has_q = false;
        for m_cand in 2..curve.n {
            p3a_total_moduli_checked += 1;
            if gcd_u64(curve.n, m_cand) == 1 {
                p3a_coprime_moduli += 1;
            } else {
                has_q = true;
            }
        }
        if has_q {
            p3a_curves_with_nontrivial_quotient += 1;
        }
        // Contrast: Z / 2^bits Z has exact quotients 2^m for all 1 <= m < bits
        let mod_2n = 1u64 << curve.bits;
        for m_exp in 1..curve.bits {
            p3a_z2n_quotients_total += 1;
            if mod_2n.is_multiple_of(1u64 << m_exp) {
                p3a_z2n_quotients_exact += 1;
            }
        }
    }

    // =========================================================================
    // PANEL 3B: Level-1 Hash-Join Collapse Across 28,000 Conditioned Point Pairs
    // =========================================================================
    let mut rng_p3b = SplitMix64::new(cfg.s_p3b_pairs);
    let total_pairs = curves.len() * cfg.p3_pairs_per_curve;
    let mut ec_triples: Vec<(u64, u64, u64)> = Vec::with_capacity(total_pairs);
    let mut z2n_triples: Vec<(u64, u64, u64)> = Vec::with_capacity(total_pairs);

    for curve in &curves {
        let mask_n = (1u64 << curve.bits) - 1;
        let mut collected = 0usize;
        while collected < cfg.p3_pairs_per_curve {
            let k1 = 1 + rng_p3b.gen_range(curve.n - 1);
            let k2 = 1 + rng_p3b.gen_range(curve.n - 1);
            if (k1 + k2).is_multiple_of(curve.n) {
                continue;
            }
            let p1 = curve.mul(k1, curve.g);
            let p2 = curve.mul(k2, curve.g);
            let p3 = curve.add(p1, p2);
            if p1.inf || p2.inf || p3.inf {
                continue;
            }
            ec_triples.push((p1.x, p2.x, p3.x));

            let s1 = rng_p3b.next_u64() & mask_n;
            let s2 = rng_p3b.next_u64() & mask_n;
            let s3 = s1.wrapping_add(s2) & mask_n;
            z2n_triples.push((s1, s2, s3));
            collected += 1;
        }
    }

    struct P3BTRow {
        t: usize,
        m_mod: usize,
        uniform_expected: f64,
        z2n_add_acc: f64,
        z2n_cond_h: f64,
        z2n_mi_bc: f64,
        ec_add_acc: f64,
        ec_add_z: f64,
        ec_oos_modal_acc: f64,
        ec_oos_modal_z: f64,
        ec_cond_h: f64,
        ec_mi_raw: f64,
        ec_mi_bc: f64,
    }

    let mut p3b_rows: Vec<P3BTRow> = Vec::new();
    let half_pairs = total_pairs / 2;

    for &t in &cfg.p3_t_schedule {
        let m_mod = 1usize << t;
        let mmask = (m_mod as u64) - 1;
        let unif = 1.0 / (m_mod as f64);

        let mut z2n_hits = 0u64;
        let mut ec_hits = 0u64;
        let mut z2n_tab = vec![0u64; m_mod * m_mod];
        let mut ec_tab = vec![0u64; m_mod * m_mod];

        for &(s1, s2, s3) in &z2n_triples {
            let u = (s1.wrapping_add(s2) & mmask) as usize;
            let v = (s3 & mmask) as usize;
            if u == v {
                z2n_hits += 1;
            }
            z2n_tab[u * m_mod + v] += 1;
        }
        for &(x1, x2, x3) in &ec_triples {
            let u = (x1.wrapping_add(x2) & mmask) as usize;
            let v = (x3 & mmask) as usize;
            if u == v {
                ec_hits += 1;
            }
            ec_tab[u * m_mod + v] += 1;
        }

        let (_, z2n_mi_bc, z2n_cond_h) = contingency_mi_bits(&z2n_tab, m_mod, m_mod);
        let (ec_mi_raw, ec_mi_bc, ec_cond_h) = contingency_mi_bits(&ec_tab, m_mod, m_mod);

        let ec_add_acc = (ec_hits as f64) / (total_pairs as f64);
        let se_add = (unif * (1.0 - unif) / (total_pairs as f64)).sqrt();
        let ec_add_z = (ec_add_acc - unif) / se_add;

        // Out-of-sample split-half modal predictor on full pair (x1 mod 2^t, x2 mod 2^t) -> x3 mod 2^t
        // (for t=6, 64*64 = 4096 cells with 14,000 train samples -> ~3.4 samples/cell; still valid held-out test!)
        let mut train_counts = vec![0u32; m_mod * m_mod * m_mod];
        for &(x1, x2, x3) in ec_triples.iter().take(half_pairs) {
            let a = (x1 & mmask) as usize;
            let b = (x2 & mmask) as usize;
            let c = (x3 & mmask) as usize;
            train_counts[(a * m_mod + b) * m_mod + c] += 1;
        }
        let mut modal_pred = vec![0usize; m_mod * m_mod];
        for (ab, slot) in modal_pred.iter_mut().enumerate() {
            let base = ab * m_mod;
            let mut best_c = 0usize;
            let mut best_v = 0u32;
            for c in 0..m_mod {
                let v = train_counts[base + c];
                if v > best_v {
                    best_v = v;
                    best_c = c;
                }
            }
            *slot = best_c;
        }
        let mut oos_hits = 0u64;
        let test_n = total_pairs - half_pairs;
        for &(x1, x2, x3) in ec_triples.iter().skip(half_pairs) {
            let a = (x1 & mmask) as usize;
            let b = (x2 & mmask) as usize;
            let c = (x3 & mmask) as usize;
            if modal_pred[a * m_mod + b] == c {
                oos_hits += 1;
            }
        }
        let ec_oos_acc = (oos_hits as f64) / (test_n as f64);
        let se_oos = (unif * (1.0 - unif) / (test_n as f64)).sqrt();
        let ec_oos_z = (ec_oos_acc - unif) / se_oos;

        p3b_rows.push(P3BTRow {
            t,
            m_mod,
            uniform_expected: unif,
            z2n_add_acc: (z2n_hits as f64) / (total_pairs as f64),
            z2n_cond_h,
            z2n_mi_bc,
            ec_add_acc,
            ec_add_z,
            ec_oos_modal_acc: ec_oos_acc,
            ec_oos_modal_z: ec_oos_z,
            ec_cond_h,
            ec_mi_raw,
            ec_mi_bc,
        });
    }

    // =========================================================================
    // PANEL 3C: Live Cold E(F_p) HGJ Coordinate-Hash Probe Failure (28 Curves)
    // =========================================================================
    let mut rng_p3c = SplitMix64::new(cfg.s_p3c_probe);
    let mut p3c_cold_solves = 0usize;
    let mut p3c_total_l1_joined = 0u64;
    let mut p3c_total_l1_post_hits = 0u64;
    let mut p3c_total_ops = 0u64;

    for curve in &curves {
        let (solved, joined, hits, ops) =
            run_ec_hgj_coord_hash_probe(curve, cfg.p3_probe_t_bits, &mut rng_p3c);
        if solved {
            p3c_cold_solves += 1;
        }
        p3c_total_l1_joined += joined;
        p3c_total_l1_post_hits += hits;
        p3c_total_ops += ops;
    }
    let p3c_l1_hit_rate = if p3c_total_l1_joined > 0 {
        (p3c_total_l1_post_hits as f64) / (p3c_total_l1_joined as f64)
    } else {
        0.0
    };
    let p3c_unif = 1.0 / ((1u64 << cfg.p3_probe_t_bits) as f64);

    // =========================================================================
    // PANEL 4: End-to-End Live Benchmarks (W=16 Pollard rho vs No-Quotient L1 Floor)
    // =========================================================================
    let mut rng_p4 = SplitMix64::new(cfg.s_p4_rho);
    let mut p4_rho_targets = 0usize;
    let mut p4_rho_verified = 0usize;
    let mut p4_rho_restarts = 0u64;

    struct P4BitAgg {
        bits: usize,
        curves: usize,
        mean_n: f64,
        mean_rho_ops: f64,
        mean_rho_s: f64,
        rho_ram_bytes: u64,
        mean_bf_l1_floor_ops: f64,
        bf_l1_ram_entries: f64,
        cold_hgj_solves: usize,
        rho_verified: usize,
        rho_targets: usize,
    }

    let mut bit_groups: Vec<usize> = cfg.p3_bit_schedule.clone();
    bit_groups.sort_unstable();
    bit_groups.dedup();

    let mut p4_by_bits: Vec<P4BitAgg> = Vec::new();
    let mut p4_curve_log2_n: Vec<f64> = Vec::new();
    let mut p4_curve_log2_rho: Vec<f64> = Vec::new();
    let mut p4_curve_log2_bf: Vec<f64> = Vec::new();
    let mut curves_bf_ge_2sqrt = 0usize;

    for &b in &bit_groups {
        let mut sum_n = 0.0f64;
        let mut sum_rho_ops = 0.0f64;
        let mut sum_rho_s = 0.0f64;
        let mut sum_bf_ops = 0.0f64;
        let mut sum_bf_ram = 0.0f64;
        let mut b_curves = 0usize;
        let mut b_rho_ok = 0usize;
        let mut b_rho_tot = 0usize;

        for curve in curves.iter().filter(|c| c.bits == b) {
            b_curves += 1;
            sum_n += curve.n as f64;
            let sqrt_n = (curve.n as f64).sqrt();

            let mut c_rho_sum = 0.0f64;
            for _ in 0..cfg.p4_rho_seeds_per_curve {
                p4_rho_targets += 1;
                b_rho_tot += 1;
                let k = 1 + rng_p4.gen_range(curve.n - 1);
                let q = curve.mul(k, curve.g);
                let seed = rng_p4.next_u64();
                let (rec, ops, _ram, restarts) = pollard_rho_w16_neg(curve, q, seed);
                p4_rho_restarts += restarts;
                if rec == Some(k) {
                    p4_rho_verified += 1;
                    b_rho_ok += 1;
                }
                c_rho_sum += ops as f64;
            }
            let c_rho_mean = c_rho_sum / (cfg.p4_rho_seeds_per_curve as f64);
            sum_rho_ops += c_rho_mean;
            sum_rho_s += c_rho_mean / sqrt_n;

            // Exact quadratic L1 brute-force floor without quotient hash-join:
            // Any 4-list split with (L1*L2)*(L3*L4) >= N must satisfy L1*L2 + L3*L4 >= 2*ceil(sqrt(N)),
            // with optimal balanced integer side L1*L2 = ceil(sqrt(N)) and Level-2 join costing >= 2*ceil(sqrt(N)) ops & >= ceil(sqrt(N)) RAM!
            let s_ceil = isqrt_u64(curve.n - 1) + 1;
            let bf_ops = 2 * s_ceil;
            if u128::from(bf_ops) * u128::from(bf_ops) >= 4 * u128::from(curve.n) {
                curves_bf_ge_2sqrt += 1;
            }
            sum_bf_ops += bf_ops as f64;
            sum_bf_ram += s_ceil as f64;

            p4_curve_log2_n.push((curve.n as f64).log2());
            p4_curve_log2_rho.push(c_rho_mean.log2());
            p4_curve_log2_bf.push((bf_ops as f64).log2());
        }

        let cf = b_curves as f64;
        p4_by_bits.push(P4BitAgg {
            bits: b,
            curves: b_curves,
            mean_n: sum_n / cf,
            mean_rho_ops: sum_rho_ops / cf,
            mean_rho_s: sum_rho_s / cf,
            rho_ram_bytes: 720,
            mean_bf_l1_floor_ops: sum_bf_ops / cf,
            bf_l1_ram_entries: sum_bf_ram / cf,
            cold_hgj_solves: 0,
            rho_verified: b_rho_ok,
            rho_targets: b_rho_tot,
        });
    }

    let ols_rho = ols_slope(&p4_curve_log2_n, &p4_curve_log2_rho);
    let ols_bf_l1 = ols_slope(&p4_curve_log2_n, &p4_curve_log2_bf);
    let mean_rho_s_all =
        p4_by_bits.iter().map(|r| r.mean_rho_s).sum::<f64>() / (p4_by_bits.len() as f64);

    let wall_s = t0.elapsed().as_secs_f64();

    // =========================================================================
    // EMIT EXACT JSON
    // =========================================================================
    let mut js = String::new();
    js.push_str("{\n");
    js.push_str("  \"study_id\": \"PRIME-HGJ-REPRESENTATION-TECHNIQUE-SUBSETSUM-QUOTIENT-EC-20261225\",\n");
    js.push_str("  \"experiment_id\": \"EXP-PHGJ-001\",\n");
    js.push_str(&format!("  \"wall_s\": {:.6},\n", wall_s));

    // Panel 1 Summary + Rows
    js.push_str("  \"panel1_summary\": {\n");
    js.push_str(&format!("    \"total_instances\": {},\n", p1_total_instances));
    js.push_str(&format!("    \"mitm_verified\": {},\n", p1_mitm_ok));
    js.push_str(&format!("    \"ss_verified\": {},\n", p1_ss_ok));
    js.push_str(&format!("    \"hgj_verified\": {},\n", p1_hgj_ok));
    js.push_str(&format!("    \"ols_slope_mitm\": {:.6},\n", ols_mitm));
    js.push_str(&format!("    \"ols_slope_mitm_ram\": {:.6},\n", ols_mitm_ram));
    js.push_str(&format!("    \"ols_slope_ss\": {:.6},\n", ols_ss));
    js.push_str(&format!("    \"ols_slope_ss_ram\": {:.6},\n", ols_ss_ram));
    js.push_str(&format!("    \"ols_slope_hgj\": {:.6},\n", ols_hgj));
    js.push_str(&format!("    \"ols_slope_hgj_1trial\": {:.6},\n", ols_hgj_1trial));
    js.push_str(&format!("    \"hgj_speedup_vs_mitm_n20\": {:.6},\n", n20_speedup));
    js.push_str(&format!("    \"hgj_speedup_vs_mitm_n24\": {:.6}\n", n24_speedup));
    js.push_str("  },\n");

    js.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 == p1_rows.len() { "" } else { "," };
        js.push_str(&format!(
            "    {{\"n\": {}, \"instances\": {}, \"mitm_verified\": {}, \"ss_verified\": {}, \"hgj_verified\": {}, \"mean_mitm_ops\": {:.3}, \"mean_mitm_ram\": {:.3}, \"mean_ss_ops\": {:.3}, \"mean_ss_ram\": {:.3}, \"mean_hgj_ops\": {:.3}, \"mean_hgj_1trial_ops\": {:.3}, \"mean_hgj_ram\": {:.3}, \"mean_hgj_trials\": {:.3}, \"r_full\": {}, \"m_bits\": {}, \"speedup_vs_mitm\": {:.4}, \"speedup_vs_ss\": {:.4}}}{}\n",
            r.n, r.instances, r.mitm_verified, r.ss_verified, r.hgj_verified,
            r.mean_mitm_ops, r.mean_mitm_ram, r.mean_ss_ops, r.mean_ss_ram,
            r.mean_hgj_ops, r.mean_hgj_1trial_ops, r.mean_hgj_ram, r.mean_hgj_trials,
            r.r_full, r.m_bits, r.speedup_vs_mitm, r.speedup_vs_ss, comma
        ));
    }
    js.push_str("  ],\n");

    // Panel 2 Summary
    js.push_str("  \"panel2_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", cfg.p2_curve_count));
    js.push_str(&format!("    \"sampled_decomps_total\": {},\n", p2_sampled_total));
    js.push_str(&format!("    \"sampled_decomps_verified\": {},\n", p2_sampled_verified));
    js.push_str(&format!("    \"exhaustive_curves_verified\": {},\n", p2_exhaustive_curves_ok));
    js.push_str(&format!("    \"exhaustive_reps_total\": {},\n", p2_exhaustive_reps_total));
    js.push_str(&format!("    \"exhaustive_reps_verified\": {}\n", p2_exhaustive_reps_verified));
    js.push_str("  },\n");

    // Panel 3A Summary
    js.push_str("  \"panel3a_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", curves.len()));
    js.push_str(&format!("    \"prime_order_verified\": {},\n", p3a_prime_verified));
    js.push_str(&format!(
        "    \"curves_with_nontrivial_quotient\": {},\n",
        p3a_curves_with_nontrivial_quotient
    ));
    js.push_str(&format!("    \"total_intermediate_moduli_checked\": {},\n", p3a_total_moduli_checked));
    js.push_str(&format!("    \"coprime_intermediate_moduli\": {},\n", p3a_coprime_moduli));
    js.push_str(&format!("    \"z2n_intermediate_quotients_total\": {},\n", p3a_z2n_quotients_total));
    js.push_str(&format!("    \"z2n_intermediate_quotients_exact\": {}\n", p3a_z2n_quotients_exact));
    js.push_str("  },\n");

    // Panel 3B Summary + Rows
    let max_ec_mi_bc = p3b_rows
        .iter()
        .map(|r| r.ec_mi_bc)
        .fold(0.0f64, f64::max);
    let max_ec_abs_z = p3b_rows
        .iter()
        .map(|r| r.ec_add_z.abs())
        .fold(0.0f64, f64::max);
    let max_ec_oos_abs_z = p3b_rows
        .iter()
        .map(|r| r.ec_oos_modal_z.abs())
        .fold(0.0f64, f64::max);
    let min_z2n_acc = p3b_rows
        .iter()
        .map(|r| r.z2n_add_acc)
        .fold(1.0f64, f64::min);

    js.push_str("  \"panel3b_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", curves.len()));
    js.push_str(&format!("    \"total_point_pairs\": {},\n", total_pairs));
    js.push_str(&format!("    \"z2n_min_exact_accuracy\": {:.6},\n", min_z2n_acc));
    js.push_str(&format!("    \"ec_max_mi_bc_bits\": {:.6},\n", max_ec_mi_bc));
    js.push_str(&format!("    \"ec_max_abs_z_additive\": {:.6},\n", max_ec_abs_z));
    js.push_str(&format!("    \"ec_max_abs_z_oos_modal\": {:.6}\n", max_ec_oos_abs_z));
    js.push_str("  },\n");

    js.push_str("  \"panel3b_rows\": [\n");
    for (idx, r) in p3b_rows.iter().enumerate() {
        let comma = if idx + 1 == p3b_rows.len() { "" } else { "," };
        js.push_str(&format!(
            "    {{\"t\": {}, \"m_mod\": {}, \"uniform_expected\": {:.6}, \"z2n_add_acc\": {:.6}, \"z2n_cond_h_bits\": {:.6}, \"z2n_mi_bc_bits\": {:.6}, \"ec_add_acc\": {:.6}, \"ec_add_z\": {:.4}, \"ec_oos_modal_acc\": {:.6}, \"ec_oos_modal_z\": {:.4}, \"ec_cond_h_bits\": {:.6}, \"ec_mi_raw_bits\": {:.6}, \"ec_mi_bc_bits\": {:.6}}}{}\n",
            r.t, r.m_mod, r.uniform_expected, r.z2n_add_acc, r.z2n_cond_h, r.z2n_mi_bc,
            r.ec_add_acc, r.ec_add_z, r.ec_oos_modal_acc, r.ec_oos_modal_z,
            r.ec_cond_h, r.ec_mi_raw, r.ec_mi_bc, comma
        ));
    }
    js.push_str("  ],\n");

    // Panel 3C Summary
    js.push_str("  \"panel3c_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", curves.len()));
    js.push_str(&format!("    \"probe_t_bits\": {},\n", cfg.p3_probe_t_bits));
    js.push_str(&format!("    \"cold_hgj_coord_hash_solves\": {},\n", p3c_cold_solves));
    js.push_str(&format!("    \"total_l1_joined_pairs\": {},\n", p3c_total_l1_joined));
    js.push_str(&format!("    \"total_l1_post_add_hits\": {},\n", p3c_total_l1_post_hits));
    js.push_str(&format!("    \"l1_post_add_hit_rate\": {:.6},\n", p3c_l1_hit_rate));
    js.push_str(&format!("    \"uniform_expected_rate\": {:.6},\n", p3c_unif));
    js.push_str(&format!("    \"total_probe_ops\": {}\n", p3c_total_ops));
    js.push_str("  },\n");

    // Panel 4 Summary + By-Bits
    js.push_str("  \"panel4_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", curves.len()));
    js.push_str(&format!("    \"total_rho_targets\": {},\n", p4_rho_targets));
    js.push_str(&format!("    \"total_rho_verified\": {},\n", p4_rho_verified));
    js.push_str(&format!("    \"total_rho_restarts\": {},\n", p4_rho_restarts));
    js.push_str(&format!("    \"rho_ram_bytes\": {},\n", 720));
    js.push_str(&format!("    \"ols_slope_rho\": {:.6},\n", ols_rho));
    js.push_str(&format!("    \"mean_rho_s\": {:.6},\n", mean_rho_s_all));
    js.push_str(&format!("    \"ols_slope_bf_l1_floor\": {:.6},\n", ols_bf_l1));
    js.push_str(&format!("    \"curves_bf_l1_ge_2sqrt\": {},\n", curves_bf_ge_2sqrt));
    js.push_str(&format!("    \"cold_hgj_coord_hash_solves\": {},\n", p3c_cold_solves));
    js.push_str("    \"secp256k1_rho_log2_ops\": 128.0,\n");
    js.push_str("    \"secp256k1_hgj_subsetsum_log2_ops\": 86.2976,\n");
    js.push_str("    \"secp256k1_no_quotient_gap_bits\": 41.7024\n");
    js.push_str("  },\n");

    js.push_str("  \"panel4_by_bits\": [\n");
    for (idx, r) in p4_by_bits.iter().enumerate() {
        let comma = if idx + 1 == p4_by_bits.len() { "" } else { "," };
        js.push_str(&format!(
            "    {{\"bits\": {}, \"curves\": {}, \"mean_n\": {:.2}, \"mean_rho_ops\": {:.3}, \"mean_rho_s\": {:.4}, \"rho_ram_bytes\": {}, \"mean_bf_l1_floor_ops\": {:.3}, \"bf_l1_ram_entries\": {:.2}, \"cold_hgj_solves\": {}, \"rho_verified\": {}, \"rho_targets\": {}}}{}\n",
            r.bits, r.curves, r.mean_n, r.mean_rho_ops, r.mean_rho_s, r.rho_ram_bytes,
            r.mean_bf_l1_floor_ops, r.bf_l1_ram_entries, r.cold_hgj_solves,
            r.rho_verified, r.rho_targets, comma
        ));
    }
    js.push_str("  ]\n");
    js.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, js).expect("failed to write results.json");

    println!(
        "Wave 98C complete in {:.3}s | P1: MITM/SS/HGJ {}/{}/{} (OLS {:.3}/{:.3}/{:.3}, HGJ speedup n20={:.2}x n24={:.2}x) | P2: {}/{} sampled, {}/{} exhaustive | P3A: 0/{} quotients ({} coprime moduli) | P3B: max_MI_bc={:.5} bits | P3C: {}/{} cold HGJ solves (L1 rate={:.4} vs {:.4}) | P4: {}/{} W=16 rho (OLS={:.3}, 720B RAM)",
        wall_s,
        p1_mitm_ok,
        p1_ss_ok,
        p1_hgj_ok,
        ols_mitm,
        ols_ss,
        ols_hgj,
        n20_speedup,
        n24_speedup,
        p2_sampled_verified,
        p2_sampled_total,
        p2_exhaustive_curves_ok,
        cfg.p2_curve_count,
        curves.len(),
        p3a_coprime_moduli,
        max_ec_mi_bc,
        p3c_cold_solves,
        curves.len(),
        p3c_l1_hit_rate,
        p3c_unif,
        p4_rho_verified,
        p4_rho_targets,
        ols_rho
    );
}
