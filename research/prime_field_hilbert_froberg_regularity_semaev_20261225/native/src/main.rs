#![forbid(unsafe_code)]

use prime_hilbert_froberg_semaev::*;
use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// ============================================================================
// Minimal Exact Parser for SEEDS.json (Zero External Dependencies)
// ============================================================================

struct SeedsConfig {
    stream_p1a: u64,
    stream_p1b: u64,
    stream_p2_curve: u64,
    stream_p2_s3: u64,
    stream_p2_gen: u64,
    stream_p3_s4: u64,
    stream_p3_targets: u64,
    stream_p3_rho: u64,
    p1a_prime: u64,
    p1a_m_values: Vec<usize>,
    p1a_d_values: Vec<usize>,
    p1b_prime: u64,
    p1b_d_values: Vec<usize>,
    p1b_instances_per_d: usize,
    p1b_timeout_ms: u64,
    p2_curve_bits: Vec<u32>,
    p2_d_values: Vec<usize>,
    p2_timeout_ms: u64,
    p2_msolve_seed: u64,
    p2_workers: usize,
    p3_s4_curve_indices: Vec<usize>,
    p3_s4_raw_d_values: Vec<usize>,
    p3_s4_sym_d_values: Vec<usize>,
    p3_mitm_curve_indices: Vec<usize>,
    p3_targets_per_curve: usize,
    p3_timeout_ms: u64,
    p3_msolve_seed: u64,
}

fn find_json_u64(text: &str, key: &str) -> u64 {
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
        .unwrap_or_else(|_| panic!("bad integer for {key}"))
}

fn find_json_u64_in_block(text: &str, block_key: &str, key: &str) -> u64 {
    let needle = format!("\"{block_key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing block {block_key}"));
    find_json_u64(&text[pos..], key)
}

fn find_json_array(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key {key}"));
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
                Some(t.parse::<u64>().expect("bad array int"))
            }
        })
        .collect()
}

fn find_json_array_in_block(text: &str, block_key: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{block_key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing block {block_key}"));
    find_json_array(&text[pos..], key)
}

fn load_seeds(path: &str) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsConfig {
        stream_p1a: find_json_u64(&text, "panel1a_koszul_ci"),
        stream_p1b: find_json_u64(&text, "panel1b_reducible_ctrl"),
        stream_p2_curve: find_json_u64(&text, "panel2_curve_gen"),
        stream_p2_s3: find_json_u64(&text, "panel2_s3_instances"),
        stream_p2_gen: find_json_u64(&text, "panel2_generic_polys"),
        stream_p3_s4: find_json_u64(&text, "panel3_s4_instances"),
        stream_p3_targets: find_json_u64(&text, "panel3_mitm_rho_targets"),
        stream_p3_rho: find_json_u64(&text, "panel3_rho_walks"),
        p1a_prime: find_json_u64_in_block(&text, "panel1a_params", "prime"),
        p1a_m_values: find_json_array_in_block(&text, "panel1a_params", "m_values")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p1a_d_values: find_json_array_in_block(&text, "panel1a_params", "d_values")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p1b_prime: find_json_u64_in_block(&text, "panel1b_params", "prime"),
        p1b_d_values: find_json_array_in_block(&text, "panel1b_params", "d_values")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p1b_instances_per_d: find_json_u64_in_block(&text, "panel1b_params", "instances_per_d")
            as usize,
        p1b_timeout_ms: find_json_u64_in_block(&text, "panel1b_params", "msolve_timeout_ms"),
        p2_curve_bits: find_json_array(&text, "panel2_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        p2_d_values: find_json_array_in_block(&text, "panel2_params", "d_values")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p2_timeout_ms: find_json_u64_in_block(&text, "panel2_params", "msolve_timeout_ms"),
        p2_msolve_seed: find_json_u64_in_block(&text, "panel2_params", "msolve_random_seed"),
        p2_workers: find_json_u64_in_block(&text, "panel2_params", "msolve_workers") as usize,
        p3_s4_curve_indices: find_json_array_in_block(&text, "panel3_params", "s4_curve_indices")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p3_s4_raw_d_values: find_json_array_in_block(&text, "panel3_params", "s4_raw_d_values")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p3_s4_sym_d_values: find_json_array_in_block(&text, "panel3_params", "s4_sym_d_values")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p3_mitm_curve_indices: find_json_array_in_block(
            &text,
            "panel3_params",
            "mitm_rho_curve_indices",
        )
        .into_iter()
        .map(|v| v as usize)
        .collect(),
        p3_targets_per_curve: find_json_u64_in_block(
            &text,
            "panel3_params",
            "mitm_rho_targets_per_curve",
        ) as usize,
        p3_timeout_ms: find_json_u64_in_block(&text, "panel3_params", "msolve_timeout_ms"),
        p3_msolve_seed: find_json_u64_in_block(&text, "panel3_params", "msolve_random_seed"),
    }
}

fn random_bideg22(p: u64, rng: &mut SplitMix64) -> Poly {
    let mut g = Poly::zero(p, 2);
    for i in 0..=2u16 {
        for j in 0..=2u16 {
            g.add_term([i, j, 0], rng.gen_nonzero(p));
        }
    }
    g
}

fn random_dense_deg4(p: u64, rng: &mut SplitMix64) -> Poly {
    let mut g = Poly::zero(p, 2);
    for i in 0..=4u16 {
        for j in 0..=(4 - i) {
            g.add_term([i, j, 0], rng.gen_nonzero(p));
        }
    }
    g
}

fn random_bideg12(p: u64, rng: &mut SplitMix64) -> Poly {
    let mut h = Poly::zero(p, 2);
    for i in 0..=1u16 {
        for j in 0..=2u16 {
            h.add_term([i, j, 0], rng.gen_nonzero(p));
        }
    }
    h
}

fn distinct_roots(p: u64, count: usize, rng: &mut SplitMix64) -> Vec<u64> {
    let mut set = HashSet::with_capacity(count * 2);
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let r = rng.gen_nonzero(p);
        if set.insert(r) {
            out.push(r);
        }
    }
    out
}

fn fmt_vec_i64(v: &[i64]) -> String {
    let s: Vec<String> = v.iter().map(ToString::to_string).collect();
    format!("[{}]", s.join(","))
}

fn fmt_vec_usize(v: &[usize]) -> String {
    let s: Vec<String> = v.iter().map(ToString::to_string).collect();
    format!("[{}]", s.join(","))
}

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6},\"r2\":{:.6}}}",
        fit.n, fit.slope, fit.intercept, fit.ci_low, fit.ci_high, fit.r2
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
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let cfg = load_seeds(&seeds_path);
    let t_total = Instant::now();

    // ========================================================================
    // PANEL 1A: Exact Complete-Intersection Koszul Hilbert Series
    // ========================================================================
    let mut rng_p1a = SplitMix64::new(cfg.stream_p1a);
    let mut p1a_rows_json = Vec::new();
    let mut p1a_total_pairs = 0usize;
    let mut p1a_total_degrees = 0usize;
    let mut p1a_exact_degree_matches = 0usize;
    let mut p1a_quotient_dim_matches = 0usize;

    for &m in &cfg.p1a_m_values {
        for &big_d in &cfg.p1a_d_values {
            let roots = distinct_roots(cfg.p1a_prime, big_d, &mut rng_p1a);
            let polys: Vec<Poly> = (0..m)
                .map(|vi| Poly::from_univariate_roots(cfg.p1a_prime, m, vi, &roots))
                .collect();
            let max_d = m * big_d;
            let trace = macaulay_hilbert_incremental(&polys, m, max_d);
            let koszul = koszul_ci_series(m, big_d, max_d);
            let mut mismatches = 0usize;
            for (&m_hf, &k_hf) in trace.delta_hf.iter().zip(koszul.iter()) {
                p1a_total_degrees += 1;
                if m_hf == k_hf {
                    p1a_exact_degree_matches += 1;
                } else {
                    mismatches += 1;
                }
            }
            let expected_dim = big_d.pow(m as u32);
            let measured_dim = trace.dim_le[max_d];
            if measured_dim == expected_dim {
                p1a_quotient_dim_matches += 1;
            }
            p1a_total_pairs += 1;
            p1a_rows_json.push(format!(
                "{{\"m\":{m},\"D\":{big_d},\"max_d\":{max_d},\"expected_dim\":{expected_dim},\"measured_dim\":{measured_dim},\"mismatches\":{mismatches},\"koszul_hf\":{},\"macaulay_hf\":{}}}",
                fmt_vec_i64(&koszul),
                fmt_vec_i64(&trace.delta_hf)
            ));
        }
    }

    // ========================================================================
    // PANEL 1B: Planted Zero-Divisor, Split, Factor-Cancelled & Univariate Controls
    // ========================================================================
    let mut rng_p1b = SplitMix64::new(cfg.stream_p1b);
    struct P1bCase {
        big_d: usize,
        inst_idx: usize,
        px1: Poly,
        px2: Poly,
        g22: Poly,
        g_zd: Poly,
        g_split: Poly,
        h12: Poly,
        g_univ: Poly,
        // Macaulay metrics
        rank_drop_at_d_plus_3: bool,
        zd_rank_d3: usize,
        gen_rank_d3: usize,
        zd_quot_dim: usize,
        gen_quot_dim: usize,
        h12_below_froberg: bool,
    }
    let mut p1b_cases = Vec::new();
    for &big_d in &cfg.p1b_d_values {
        let (frob, _) = froberg_series(&[4, big_d, big_d], 2, big_d + 2);
        for inst_idx in 0..cfg.p1b_instances_per_d {
            let roots = distinct_roots(cfg.p1b_prime, big_d, &mut rng_p1b);
            let px1 = Poly::from_univariate_roots(cfg.p1b_prime, 2, 0, &roots);
            let px2 = Poly::from_univariate_roots(cfg.p1b_prime, 2, 1, &roots);
            let g22 = random_bideg22(cfg.p1b_prime, &mut rng_p1b);
            let h12 = random_bideg12(cfg.p1b_prime, &mut rng_p1b);
            let lin_x1 = Poly::from_univariate_roots(cfg.p1b_prime, 2, 0, &roots[..1]);
            let g_zd = lin_x1.mul(&h12);
            let g_split = Poly::from_univariate_roots(cfg.p1b_prime, 2, 0, &roots[..2])
                .mul(&Poly::from_univariate_roots(
                    cfg.p1b_prime,
                    2,
                    1,
                    &roots[2..4],
                ));
            let g_univ = Poly::from_univariate_roots(cfg.p1b_prime, 2, 0, &roots[..4]);

            let max_d = 2 * big_d + 2;
            let tr_gen = macaulay_hilbert_incremental(&[g22.clone(), px1.clone(), px2.clone()], 2, max_d);
            let tr_zd = macaulay_hilbert_incremental(&[g_zd.clone(), px1.clone(), px2.clone()], 2, max_d);
            let tr_h12 = macaulay_hilbert_incremental(&[h12.clone(), px1.clone(), px2.clone()], 2, big_d + 2);

            let d3 = big_d + 3;
            let zd_rank_d3 = tr_zd.ranks[d3];
            let gen_rank_d3 = tr_gen.ranks[d3];
            let rank_drop_at_d_plus_3 = zd_rank_d3 < gen_rank_d3;
            // Verify H_{1,2} delta_hf strictly drops below (4,D,D) Froberg at d=3..=D
            let h12_below_froberg = (3..=big_d).all(|d| tr_h12.delta_hf[d] < frob[d]);

            p1b_cases.push(P1bCase {
                big_d,
                inst_idx,
                px1,
                px2,
                g22,
                g_zd,
                g_split,
                h12,
                g_univ,
                rank_drop_at_d_plus_3,
                zd_rank_d3,
                gen_rank_d3,
                zd_quot_dim: tr_zd.dim_le[max_d],
                gen_quot_dim: tr_gen.dim_le[max_d],
                h12_below_froberg,
            });
        }
    }

    // Run live msolve F4 on all Panel 1B systems in parallel (5 systems x 24 = 120 calls)
    let p1b_msolve_jobs = p1b_cases.len() * 5;
    let p1b_msolve = run_msolve_batch(cfg.p2_workers, p1b_msolve_jobs, |job_id| {
        let case_idx = job_id / 5;
        let kind = job_id % 5;
        let c = &p1b_cases[case_idx];
        let poly = match kind {
            0 => &c.g22,
            1 => &c.g_zd,
            2 => &c.g_split,
            3 => &c.h12,
            _ => &c.g_univ,
        };
        run_msolve_f4(
            &[poly.clone(), c.px1.clone(), c.px2.clone()],
            &["x1", "x2"],
            cfg.p2_msolve_seed,
            cfg.p1b_timeout_ms,
        )
        .expect("msolve failed in Panel 1B")
    });

    let mut p1b_zd_detected = 0usize;
    let mut p1b_split_single_round = 0usize;
    let mut p1b_h12_drop_detected = 0usize;
    let mut p1b_univ_drop_detected = 0usize;
    let mut p1b_msolve_timeouts = 0usize;
    let mut p1b_rows_json = Vec::new();

    for (idx, c) in p1b_cases.iter().enumerate() {
        let m_gen = &p1b_msolve[idx * 5];
        let m_zd = &p1b_msolve[idx * 5 + 1];
        let m_split = &p1b_msolve[idx * 5 + 2];
        let m_h12 = &p1b_msolve[idx * 5 + 3];
        let m_univ = &p1b_msolve[idx * 5 + 4];
        for m in [m_gen, m_zd, m_split, m_h12, m_univ] {
            if m.timed_out {
                p1b_msolve_timeouts += 1;
            }
        }
        let zd_ok = c.rank_drop_at_d_plus_3
            && c.zd_quot_dim >= c.big_d
            && c.gen_quot_dim == 0
            && !m_zd.unsat
            && m_gen.unsat
            && m_zd.gb_size >= 2;
        if zd_ok {
            p1b_zd_detected += 1;
        }
        if m_split.f4_rounds == 1 && m_gen.f4_rounds >= c.big_d {
            p1b_split_single_round += 1;
        }
        if c.h12_below_froberg && m_h12.d_solv < m_gen.d_solv {
            p1b_h12_drop_detected += 1;
        }
        if m_univ.d_solv == c.big_d && m_univ.d_solv < m_gen.d_solv && m_gen.peak_cells >= 5 * m_univ.peak_cells {
            p1b_univ_drop_detected += 1;
        }
        p1b_rows_json.push(format!(
            "{{\"D\":{},\"inst\":{},\"gen_rank_d3\":{},\"zd_rank_d3\":{},\"gen_quot_dim\":{},\"zd_quot_dim\":{},\"gen_d_solv\":{},\"gen_rounds\":{},\"gen_cells\":{},\"zd_d_solv\":{},\"zd_gb_size\":{},\"split_rounds\":{},\"split_zred\":{},\"h12_d_solv\":{},\"h12_below_froberg\":{},\"univ_d_solv\":{},\"univ_cells\":{}}}",
            c.big_d, c.inst_idx, c.gen_rank_d3, c.zd_rank_d3, c.gen_quot_dim, c.zd_quot_dim,
            m_gen.d_solv, m_gen.f4_rounds, m_gen.peak_cells,
            m_zd.d_solv, m_zd.gb_size,
            m_split.f4_rounds, m_split.zero_reductions,
            m_h12.d_solv, c.h12_below_froberg,
            m_univ.d_solv, m_univ.peak_cells
        ));
    }

    // ========================================================================
    // PANEL 2: 24 Prime-Order Curves, S_3 (m=2), D in {4,6,8,10,12}
    // ========================================================================
    let mut rng_curves = SplitMix64::new(cfg.stream_p2_curve);
    let curves: Vec<Curve> = cfg
        .p2_curve_bits
        .iter()
        .map(|&bits| Curve::generate_prime_order(bits, &mut rng_curves))
        .collect();

    let mut rng_p2_s3 = SplitMix64::new(cfg.stream_p2_s3);
    let mut rng_p2_gen = SplitMix64::new(cfg.stream_p2_gen);

    struct P2Case {
        curve_idx: usize,
        bits: u32,
        p: u64,
        order: u64,
        big_d: usize,
        px1: Poly,
        px2: Poly,
        s3_sat: Poly,
        s3_unsat: Poly,
        g22: Poly,
        g4: Poly,
        unsat_vs_g22_hf_exact: bool,
        unsat_matches_froberg: bool,
        sat_vs_unsat_same_to_2d: bool,
        sat_quot_dim: usize,
        unsat_quot_dim: usize,
        sample_frob: Vec<i64>,
        sample_s3_unsat_dim: Vec<usize>,
        sample_s3_sat_dim: Vec<usize>,
        sample_g22_dim: Vec<usize>,
        sample_g4_dim: Vec<usize>,
    }

    let mut p2_cases = Vec::with_capacity(curves.len() * cfg.p2_d_values.len());
    for (curve_idx, curve) in curves.iter().enumerate() {
        let max_d_val = *cfg.p2_d_values.iter().max().unwrap();
        let pool = curve.distinct_x_points(max_d_val + 24, &mut rng_p2_s3);
        for &big_d in &cfg.p2_d_values {
            let base = &pool[..big_d];
            let roots: Vec<u64> = base.iter().map(|pt| pt.0).collect();
            let px1 = Poly::from_univariate_roots(curve.p, 2, 0, &roots);
            let px2 = Poly::from_univariate_roots(curve.p, 2, 1, &roots);

            // SAT target: P_0 + P_1
            let p0 = EcPoint::Affine(base[0].0, base[0].1);
            let p1 = EcPoint::Affine(base[1].0, base[1].1);
            let EcPoint::Affine(xq_sat, _) = curve.add(p0, p1) else {
                panic!("P0 + P1 = Inf");
            };

            // Collect all pairwise sum/difference x-coordinates in B
            let mut sum_xs = HashSet::with_capacity(big_d * big_d * 2);
            for &(bx_i, by_i) in base {
                let pi = EcPoint::Affine(bx_i, by_i);
                for &(bx_j, by_j) in base {
                    let pj = EcPoint::Affine(bx_j, by_j);
                    if let EcPoint::Affine(rx, _) = curve.add(pi, pj) {
                        sum_xs.insert(rx);
                    }
                    if let EcPoint::Affine(rx, _) = curve.add(pi, curve.neg(pj)) {
                        sum_xs.insert(rx);
                    }
                }
            }
            let xq_unsat = pool[big_d..]
                .iter()
                .map(|pt| pt.0)
                .find(|x| !sum_xs.contains(x))
                .expect("could not find UNSAT xQ");

            let s3_sat = semaev_s3(curve.p, curve.a, curve.b, xq_sat);
            let s3_unsat = semaev_s3(curve.p, curve.a, curve.b, xq_unsat);
            let s3_sat_vanish_verified =
                s3_sat.eval(&[base[0].0, base[1].0]) == 0 && s3_sat.eval(&[base[1].0, base[0].0]) == 0;
            assert!(s3_sat_vanish_verified, "S3 SAT vanishing check failed");

            // Ensure G22 and G4 are UNSAT on B x B (generic random polynomials; resample if accidental root)
            let g22 = loop {
                let cand = random_bideg22(curve.p, &mut rng_p2_gen);
                let mut hit = false;
                'outer: for &r1 in &roots {
                    for &r2 in &roots {
                        if cand.eval(&[r1, r2]) == 0 {
                            hit = true;
                            break 'outer;
                        }
                    }
                }
                if !hit {
                    break cand;
                }
            };
            let g4 = loop {
                let cand = random_dense_deg4(curve.p, &mut rng_p2_gen);
                let mut hit = false;
                'outer: for &r1 in &roots {
                    for &r2 in &roots {
                        if cand.eval(&[r1, r2]) == 0 {
                            hit = true;
                            break 'outer;
                        }
                    }
                }
                if !hit {
                    break cand;
                }
            };

            let max_d = 2 * big_d + 2;
            let tr_uns = macaulay_hilbert_incremental(&[s3_unsat.clone(), px1.clone(), px2.clone()], 2, max_d);
            let tr_sat = macaulay_hilbert_incremental(&[s3_sat.clone(), px1.clone(), px2.clone()], 2, max_d);
            let tr_g22 = macaulay_hilbert_incremental(&[g22.clone(), px1.clone(), px2.clone()], 2, max_d);
            let tr_g4 = macaulay_hilbert_incremental(&[g4.clone(), px1.clone(), px2.clone()], 2, max_d);
            let (frob, d_reg) = froberg_series(&[4, big_d, big_d], 2, max_d);
            assert_eq!(d_reg, big_d + 1);

            let unsat_vs_g22_hf_exact = tr_uns.dim_le == tr_g22.dim_le && tr_uns.delta_hf == tr_g22.delta_hf;
            let unsat_matches_froberg = (0..=d_reg).all(|d| tr_uns.delta_hf[d] == frob[d]);
            let sat_vs_unsat_same_to_2d = (0..=2 * big_d).all(|d| tr_sat.dim_le[d] == tr_uns.dim_le[d]);

            p2_cases.push(P2Case {
                curve_idx,
                bits: curve.bits,
                p: curve.p,
                order: curve.order,
                big_d,
                px1,
                px2,
                s3_sat,
                s3_unsat,
                g22,
                g4,
                unsat_vs_g22_hf_exact,
                unsat_matches_froberg,
                sat_vs_unsat_same_to_2d,
                sat_quot_dim: tr_sat.dim_le[max_d],
                unsat_quot_dim: tr_uns.dim_le[max_d],
                sample_frob: if curve_idx == 0 { frob } else { Vec::new() },
                sample_s3_unsat_dim: if curve_idx == 0 { tr_uns.dim_le } else { Vec::new() },
                sample_s3_sat_dim: if curve_idx == 0 { tr_sat.dim_le } else { Vec::new() },
                sample_g22_dim: if curve_idx == 0 { tr_g22.dim_le } else { Vec::new() },
                sample_g4_dim: if curve_idx == 0 { tr_g4.dim_le } else { Vec::new() },
            });
        }
    }

    // Run live msolve F4 on Panel 2 (120 cases x 4 systems = 480 calls in parallel)
    let p2_msolve = run_msolve_batch(cfg.p2_workers, p2_cases.len() * 4, |job_id| {
        let case_idx = job_id / 4;
        let kind = job_id % 4;
        let c = &p2_cases[case_idx];
        let poly = match kind {
            0 => &c.s3_unsat,
            1 => &c.s3_sat,
            2 => &c.g22,
            _ => &c.g4,
        };
        run_msolve_f4(
            &[poly.clone(), c.px1.clone(), c.px2.clone()],
            &["x1", "x2"],
            cfg.p2_msolve_seed,
            cfg.p2_timeout_ms,
        )
        .expect("msolve failed in Panel 2")
    });

    let mut p2_unsat_hf_parity = 0usize;
    let mut p2_froberg_exact = 0usize;
    let mut p2_sat_positive_dim = 0usize;
    let mut p2_sat_same_to_2d = 0usize;
    let mut p2_s3_unsat_dsolv_exact = 0usize;
    let mut p2_s3_sat_dsolv_exact = 0usize;
    let mut p2_s3_vs_g22_mat_exact = 0usize;
    let mut p2_msolve_unsat_ok = 0usize;
    let mut p2_msolve_sat_ok = 0usize;
    let mut p2_msolve_timeouts = 0usize;

    let mut d_xs = Vec::new();
    let mut s3_cells_ys = Vec::new();
    let mut g4_cells_ys = Vec::new();
    let mut p2_by_d_json = Vec::new();
    let mut p2_sample_profiles_json = Vec::new();

    // Aggregate per-D summary and global checks
    for &big_d in &cfg.p2_d_values {
        let mut s3_dsolv_min = usize::MAX;
        let mut s3_dsolv_max = 0usize;
        let mut s3_rows = 0usize;
        let mut s3_cols = 0usize;
        let mut s3_cells_sum = 0u64;
        let mut g22_cells_sum = 0u64;
        let mut g4_cells_sum = 0u64;
        let mut s3_ms_sum = 0.0f64;
        let mut sat_dim_sum = 0usize;
        let mut count_d = 0usize;

        for (idx, c) in p2_cases.iter().enumerate() {
            if c.big_d != big_d {
                continue;
            }
            let m_uns = &p2_msolve[idx * 4];
            let m_sat = &p2_msolve[idx * 4 + 1];
            let m_g22 = &p2_msolve[idx * 4 + 2];
            let m_g4 = &p2_msolve[idx * 4 + 3];
            for m in [m_uns, m_sat, m_g22, m_g4] {
                if m.timed_out {
                    p2_msolve_timeouts += 1;
                }
            }
            if c.unsat_vs_g22_hf_exact {
                p2_unsat_hf_parity += 1;
            }
            if c.unsat_matches_froberg {
                p2_froberg_exact += 1;
            }
            if c.sat_quot_dim >= 1 && c.unsat_quot_dim == 0 {
                p2_sat_positive_dim += 1;
            }
            if c.sat_vs_unsat_same_to_2d {
                p2_sat_same_to_2d += 1;
            }
            if m_uns.d_solv == big_d + 2 {
                p2_s3_unsat_dsolv_exact += 1;
            }
            if m_sat.d_solv == big_d + 2 {
                p2_s3_sat_dsolv_exact += 1;
            }
            if m_uns.peak_rows == m_g22.peak_rows
                && m_uns.peak_cols == m_g22.peak_cols
                && m_uns.d_solv == m_g22.d_solv
            {
                p2_s3_vs_g22_mat_exact += 1;
            }
            if m_uns.unsat && m_g22.unsat && m_g4.unsat {
                p2_msolve_unsat_ok += 1;
            }
            if !m_sat.unsat {
                p2_msolve_sat_ok += 1;
            }

            s3_dsolv_min = s3_dsolv_min.min(m_uns.d_solv);
            s3_dsolv_max = s3_dsolv_max.max(m_uns.d_solv);
            s3_rows = m_uns.peak_rows;
            s3_cols = m_uns.peak_cols;
            s3_cells_sum += m_uns.peak_cells;
            g22_cells_sum += m_g22.peak_cells;
            g4_cells_sum += m_g4.peak_cells;
            s3_ms_sum += m_uns.wall_ms;
            sat_dim_sum += c.sat_quot_dim;
            count_d += 1;

            d_xs.push(big_d as f64);
            s3_cells_ys.push(m_uns.peak_cells as f64);
            g4_cells_ys.push(m_g4.peak_cells as f64);

            if c.curve_idx == 0 {
                p2_sample_profiles_json.push(format!(
                    "{{\"D\":{big_d},\"bits\":{},\"p\":{},\"order\":{},\"froberg\":{},\"s3_unsat_dim\":{},\"s3_sat_dim\":{},\"g22_dim\":{},\"g4_dim\":{}}}",
                    c.bits,
                    c.p,
                    c.order,
                    fmt_vec_i64(&c.sample_frob),
                    fmt_vec_usize(&c.sample_s3_unsat_dim),
                    fmt_vec_usize(&c.sample_s3_sat_dim),
                    fmt_vec_usize(&c.sample_g22_dim),
                    fmt_vec_usize(&c.sample_g4_dim),
                ));
            }
        }
        p2_by_d_json.push(format!(
            "{{\"D\":{big_d},\"n\":{count_d},\"froberg_d_reg\":{},\"s3_d_solv_min\":{s3_dsolv_min},\"s3_d_solv_max\":{s3_dsolv_max},\"s3_peak_rows\":{s3_rows},\"s3_peak_cols\":{s3_cols},\"s3_mean_cells\":{:.2},\"g22_mean_cells\":{:.2},\"g4_mean_cells\":{:.2},\"s3_mean_wall_ms\":{:.2},\"sat_mean_quot_dim\":{:.3}}}",
            big_d + 1,
            (s3_cells_sum as f64) / (count_d as f64),
            (g22_cells_sum as f64) / (count_d as f64),
            (g4_cells_sum as f64) / (count_d as f64),
            s3_ms_sum / (count_d as f64),
            (sat_dim_sum as f64) / (count_d as f64)
        ));
    }

    let p2_s3_cells_ols = ols_log_log(&d_xs, &s3_cells_ys);
    let p2_g4_cells_ols = ols_log_log(&d_xs, &g4_cells_ys);

    // ========================================================================
    // PANEL 3A: S_4 (m=3) Raw vs Generic (4,4,4) vs S_3-Symmetrized I_3^sym
    // ========================================================================
    let mut rng_p3_s4 = SplitMix64::new(cfg.stream_p3_s4);

    struct P3RawCase {
        big_d: usize,
        s4: Poly,
        g444: Poly,
        px: [Poly; 3],
        sat_verified: bool,
    }
    struct P3SymCase {
        big_d: usize,
        s4_sym: Poly,
        rems: [Poly; 3],
        sat_verified: bool,
        rem_deg: usize,
        jb_sym_quot_dim: Option<usize>,
        expected_binom_d3: usize,
    }

    let mut p3_raw_cases = Vec::new();
    let mut p3_sym_cases = Vec::new();

    for &curve_idx in &cfg.p3_s4_curve_indices {
        let curve = &curves[curve_idx];
        let max_sym_d = *cfg.p3_s4_sym_d_values.iter().max().unwrap();
        let pool = curve.distinct_x_points(max_sym_d + 4, &mut rng_p3_s4);
        let p0 = EcPoint::Affine(pool[0].0, pool[0].1);
        let p1 = EcPoint::Affine(pool[1].0, pool[1].1);
        let p2 = EcPoint::Affine(pool[2].0, pool[2].1);
        let EcPoint::Affine(xq, _) = curve.add(curve.add(p0, p1), p2) else {
            panic!("P0+P1+P2 = Inf");
        };
        let s4 = semaev_s4(curve.p, curve.a, curve.b, xq);
        let s4_sym = symmetrize_3var(&s4);

        let e1 = mod_add(mod_add(pool[0].0, pool[1].0, curve.p), pool[2].0, curve.p);
        let e2 = mod_add(
            mod_add(
                mod_mul(pool[0].0, pool[1].0, curve.p),
                mod_mul(pool[0].0, pool[2].0, curve.p),
                curve.p,
            ),
            mod_mul(pool[1].0, pool[2].0, curve.p),
            curve.p,
        );
        let e3 = mod_mul(mod_mul(pool[0].0, pool[1].0, curve.p), pool[2].0, curve.p);

        let raw_vanish = s4.eval(&[pool[0].0, pool[1].0, pool[2].0]) == 0;
        let sym_vanish = s4_sym.eval(&[e1, e2, e3]) == 0;
        assert!(raw_vanish && sym_vanish, "S4/S4_sym SAT vanishing failed");

        // Matched generic (4,4,4)-support polynomial
        let mut g444 = Poly::zero(curve.p, 3);
        for &exp in s4.terms.keys() {
            g444.terms.insert(exp, rng_p3_s4.gen_nonzero(curve.p));
        }

        for &big_d in &cfg.p3_s4_raw_d_values {
            let roots: Vec<u64> = pool[..big_d].iter().map(|pt| pt.0).collect();
            let px = [
                Poly::from_univariate_roots(curve.p, 3, 0, &roots),
                Poly::from_univariate_roots(curve.p, 3, 1, &roots),
                Poly::from_univariate_roots(curve.p, 3, 2, &roots),
            ];
            p3_raw_cases.push(P3RawCase {
                big_d,
                s4: s4.clone(),
                g444: g444.clone(),
                px,
                sat_verified: raw_vanish,
            });
        }

        for &big_d in &cfg.p3_s4_sym_d_values {
            let roots: Vec<u64> = pool[..big_d].iter().map(|pt| pt.0).collect();
            let rems = sym_factor_base_remainders(curve.p, &roots);
            let rems_vanish = rems.iter().all(|r| r.eval(&[e1, e2, e3]) == 0);
            assert!(rems_vanish, "sym factor-base remainders vanishing failed");
            let rem_deg = rems[0].total_degree();
            let expected_binom_d3 = binom(big_d, 3) as usize;
            // Measure exact quotient-ring dimension of J_B^{sym} = <R0, R1, R2> via live msolve 0.11.0 on curve 0 for all D in 3..=8
            let jb_sym_quot_dim = if curve_idx == cfg.p3_s4_curve_indices[0] {
                Some(
                    run_msolve_ideal_degree(
                        &rems,
                        &["e1", "e2", "e3"],
                        cfg.p3_msolve_seed,
                        cfg.p3_timeout_ms,
                    )
                    .expect("msolve ideal degree failed for J_B^{sym}"),
                )
            } else {
                None
            };
            p3_sym_cases.push(P3SymCase {
                big_d,
                s4_sym: s4_sym.clone(),
                rems,
                sat_verified: sym_vanish && rems_vanish,
                rem_deg,
                jb_sym_quot_dim,
                expected_binom_d3,
            });
        }
    }

    // Parallel msolve F4 for Panel 3A raw (24 cases x 2 = 48 calls) and sym (48 calls)
    let p3_raw_msolve = run_msolve_batch(cfg.p2_workers, p3_raw_cases.len() * 2, |job_id| {
        let idx = job_id / 2;
        let is_gen = job_id % 2 == 1;
        let c = &p3_raw_cases[idx];
        let lead = if is_gen { &c.g444 } else { &c.s4 };
        run_msolve_f4(
            &[
                lead.clone(),
                c.px[0].clone(),
                c.px[1].clone(),
                c.px[2].clone(),
            ],
            &["x1", "x2", "x3"],
            cfg.p3_msolve_seed,
            cfg.p3_timeout_ms,
        )
        .expect("msolve failed in Panel 3A raw")
    });

    let p3_sym_msolve = run_msolve_batch(cfg.p2_workers, p3_sym_cases.len(), |idx| {
        let c = &p3_sym_cases[idx];
        run_msolve_f4(
            &[
                c.s4_sym.clone(),
                c.rems[0].clone(),
                c.rems[1].clone(),
                c.rems[2].clone(),
            ],
            &["e1", "e2", "e3"],
            cfg.p3_msolve_seed,
            cfg.p3_timeout_ms,
        )
        .expect("msolve failed in Panel 3A sym")
    });

    let mut p3_raw_parity_count = 0usize;
    let mut p3_raw_sat_verified = 0usize;
    let mut p3_sym_sat_verified = 0usize;
    let mut p3_sym_linear_floor_count = 0usize;
    let mut p3_sym_linear_floor_total = 0usize;
    let mut p3_msolve_timeouts = 0usize;
    let mut p3_jb_sym_compression_exact = 0usize;
    let mut p3_jb_sym_compression_total = 0usize;

    let mut p3_raw_by_d_json = Vec::new();
    for &big_d in &cfg.p3_s4_raw_d_values {
        let mut s4_d = 0usize;
        let mut gen_d = 0usize;
        let mut s4_rows = 0usize;
        let mut s4_cols = 0usize;
        let mut s4_cells_sum = 0u64;
        let mut gen_cells_sum = 0u64;
        let mut s4_ms_sum = 0.0f64;
        let mut cnt = 0usize;
        for (idx, c) in p3_raw_cases.iter().enumerate() {
            if c.big_d != big_d {
                continue;
            }
            let ms4 = &p3_raw_msolve[idx * 2];
            let mgen = &p3_raw_msolve[idx * 2 + 1];
            if ms4.timed_out {
                p3_msolve_timeouts += 1;
            }
            if mgen.timed_out {
                p3_msolve_timeouts += 1;
            }
            if c.sat_verified && !ms4.unsat {
                p3_raw_sat_verified += 1;
            }
            if ms4.d_solv == mgen.d_solv
                && ms4.peak_rows == mgen.peak_rows
                && ms4.peak_cols == mgen.peak_cols
            {
                p3_raw_parity_count += 1;
            }
            s4_d = ms4.d_solv;
            gen_d = mgen.d_solv;
            s4_rows = ms4.peak_rows;
            s4_cols = ms4.peak_cols;
            s4_cells_sum += ms4.peak_cells;
            gen_cells_sum += mgen.peak_cells;
            s4_ms_sum += ms4.wall_ms;
            cnt += 1;
        }
        p3_raw_by_d_json.push(format!(
            "{{\"D\":{big_d},\"n\":{cnt},\"quot_dim_jb\":{},\"s4_d_solv\":{s4_d},\"g444_d_solv\":{gen_d},\"s4_peak_rows\":{s4_rows},\"s4_peak_cols\":{s4_cols},\"s4_mean_cells\":{:.2},\"g444_mean_cells\":{:.2},\"s4_mean_wall_ms\":{:.2}}}",
            big_d.pow(3),
            (s4_cells_sum as f64) / (cnt as f64),
            (gen_cells_sum as f64) / (cnt as f64),
            s4_ms_sum / (cnt as f64)
        ));
    }

    let mut p3_sym_by_d_json = Vec::new();
    for &big_d in &cfg.p3_s4_sym_d_values {
        let mut sym_d_min = usize::MAX;
        let mut sym_d_max = 0usize;
        let mut rem_deg = 0usize;
        let mut sym_cells_sum = 0u64;
        let mut sym_ms_sum = 0.0f64;
        let mut measured_jb_sym: Option<usize> = None;
        let mut cnt = 0usize;
        for (idx, c) in p3_sym_cases.iter().enumerate() {
            if c.big_d != big_d {
                continue;
            }
            let msym = &p3_sym_msolve[idx];
            if msym.timed_out {
                p3_msolve_timeouts += 1;
            }
            if c.sat_verified && !msym.unsat {
                p3_sym_sat_verified += 1;
            }
            if big_d >= 6 {
                p3_sym_linear_floor_total += 1;
                if msym.d_solv >= big_d - 1 {
                    p3_sym_linear_floor_count += 1;
                }
            }
            if let Some(qdim) = c.jb_sym_quot_dim {
                measured_jb_sym = Some(qdim);
                p3_jb_sym_compression_total += 1;
                if qdim == c.expected_binom_d3 {
                    p3_jb_sym_compression_exact += 1;
                }
            }
            sym_d_min = sym_d_min.min(msym.d_solv);
            sym_d_max = sym_d_max.max(msym.d_solv);
            rem_deg = c.rem_deg;
            sym_cells_sum += msym.peak_cells;
            sym_ms_sum += msym.wall_ms;
            cnt += 1;
        }
        let ordered_distinct = big_d * (big_d - 1) * (big_d - 2);
        let unordered = binom(big_d, 3) as usize;
        let compression = (ordered_distinct as f64) / (unordered as f64);
        let qdim_str = measured_jb_sym.map_or("null".to_string(), |v| v.to_string());
        p3_sym_by_d_json.push(format!(
            "{{\"D\":{big_d},\"n\":{cnt},\"rem_deg\":{rem_deg},\"ordered_distinct_triples\":{ordered_distinct},\"unordered_triples_binom\":{unordered},\"measured_jb_sym_dim\":{qdim_str},\"compression_ratio\":{compression:.3},\"sym_d_solv_min\":{sym_d_min},\"sym_d_solv_max\":{sym_d_max},\"sym_mean_cells\":{:.2},\"sym_mean_wall_ms\":{:.2}}}",
            (sym_cells_sum as f64) / (cnt as f64),
            sym_ms_sum / (cnt as f64)
        ));
    }

    // ========================================================================
    // PANEL 3B: Exact MITM/BSGS & Matched W=16 Pollard Rho (64/64 Solves)
    // ========================================================================
    let mut rng_targets = SplitMix64::new(cfg.stream_p3_targets);
    let mut rng_rho = SplitMix64::new(cfg.stream_p3_rho);
    let mut mitm_total = 0usize;
    let mut mitm_verified = 0usize;
    let mut rho_total = 0usize;
    let mut rho_verified = 0usize;
    let mut max_rho_bytes = 0u64;

    let mut order_xs = Vec::new();
    let mut mitm_ops_ys = Vec::new();
    let mut rho_ops_ys = Vec::new();
    let mut macaulay_m2_cols_ys = Vec::new();
    let mut macaulay_m3_cols_ys = Vec::new();
    let mut p3b_rows_json = Vec::new();

    for &curve_idx in &cfg.p3_mitm_curve_indices {
        let curve = &curves[curve_idx];
        let mut curve_mitm_ops = 0u64;
        let mut curve_rho_ops = 0u64;
        let mut curve_mitm_bytes = 0u64;
        let mut curve_rho_bytes = 0u64;
        let mut curve_mitm_ms = 0.0f64;
        let mut curve_rho_ms = 0.0f64;

        for _ in 0..cfg.p3_targets_per_curve {
            let k = 1 + rng_targets.gen_range(curve.order - 1);
            let q = curve.scalar_mul(k, curve.generator);
            let m_st = solve_mitm_bsgs(curve, q, k);
            let r_st = solve_pollard_rho_w16(curve, q, k, &mut rng_rho);
            mitm_total += 1;
            rho_total += 1;
            if m_st.verified {
                mitm_verified += 1;
            }
            if r_st.verified {
                rho_verified += 1;
            }
            max_rho_bytes = max_rho_bytes.max(r_st.peak_bytes);
            curve_mitm_ops += m_st.group_ops;
            curve_rho_ops += r_st.group_ops;
            curve_mitm_bytes = curve_mitm_bytes.max(m_st.peak_bytes);
            curve_rho_bytes = curve_rho_bytes.max(r_st.peak_bytes);
            curve_mitm_ms += m_st.wall_ms;
            curve_rho_ms += r_st.wall_ms;
        }
        let tcnt = cfg.p3_targets_per_curve as f64;
        let mean_mitm_ops = (curve_mitm_ops as f64) / tcnt;
        let mean_rho_ops = (curve_rho_ops as f64) / tcnt;

        // Theoretical Macaulay column floor at relation balance |B|^m >= N:
        // m=2: |B| = ceil(sqrt(N)), cols >= binom(2 + |B|, 2) >= N / 2
        // m=3: |B| = ceil(N^(1/3)), cols >= binom(3 + |B|, 3) >= N / 6
        let b2 = (curve.order as f64).sqrt().ceil() as usize;
        let b3 = (curve.order as f64).cbrt().ceil() as usize;
        let mac_cols_m2 = binom(2 + b2, 2);
        let mac_cols_m3 = binom(3 + b3, 3);

        order_xs.push(curve.order as f64);
        mitm_ops_ys.push(mean_mitm_ops);
        rho_ops_ys.push(mean_rho_ops);
        macaulay_m2_cols_ys.push(mac_cols_m2 as f64);
        macaulay_m3_cols_ys.push(mac_cols_m3 as f64);

        p3b_rows_json.push(format!(
            "{{\"curve_idx\":{curve_idx},\"bits\":{},\"p\":{},\"order\":{},\"mean_mitm_ops\":{mean_mitm_ops:.2},\"mean_rho_ops\":{mean_rho_ops:.2},\"mitm_bytes\":{curve_mitm_bytes},\"rho_bytes\":{curve_rho_bytes},\"mean_mitm_ms\":{:.3},\"mean_rho_ms\":{:.3},\"bal_b_m2\":{b2},\"mac_cols_m2\":{mac_cols_m2},\"bal_b_m3\":{b3},\"mac_cols_m3\":{mac_cols_m3}}}",
            curve.bits,
            curve.p,
            curve.order,
            curve_mitm_ms / tcnt,
            curve_rho_ms / tcnt
        ));
    }

    let mitm_ols = ols_log_log(&order_xs, &mitm_ops_ys);
    let rho_ols = ols_log_log(&order_xs, &rho_ops_ys);
    let mac_m2_ols = ols_log_log(&order_xs, &macaulay_m2_cols_ys);
    let mac_m3_ols = ols_log_log(&order_xs, &macaulay_m3_cols_ys);

    let total_wall_s = t_total.elapsed().as_secs_f64();

    // ========================================================================
    // Emit Complete JSON Results
    // ========================================================================
    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-HILBERT-FROBERG-REGULARITY-SEMAEV-20261225\",\n",
            "  \"wall_s\": {wall_s:.4},\n",
            "  \"panel1a_summary\": {{\n",
            "    \"total_pairs\": {p1a_pairs},\n",
            "    \"total_degrees_checked\": {p1a_degs},\n",
            "    \"exact_degree_matches\": {p1a_matches},\n",
            "    \"quotient_dim_matches\": {p1a_qmatches}\n",
            "  }},\n",
            "  \"panel1a_rows\": [{p1a_rows}],\n",
            "  \"panel1b_summary\": {{\n",
            "    \"total_instances\": {p1b_total},\n",
            "    \"zd_syzygy_detected\": {p1b_zd},\n",
            "    \"split_single_round_detected\": {p1b_split},\n",
            "    \"h12_below_froberg_and_dsolv_drop\": {p1b_h12},\n",
            "    \"univ_dsolv_and_cell_drop\": {p1b_univ},\n",
            "    \"msolve_timeouts\": {p1b_to}\n",
            "  }},\n",
            "  \"panel1b_rows\": [{p1b_rows}],\n",
            "  \"panel2_summary\": {{\n",
            "    \"total_curves\": {p2_curves},\n",
            "    \"total_curve_d_pairs\": {p2_pairs},\n",
            "    \"unsat_vs_g22_hf_exact\": {p2_hf_par},\n",
            "    \"unsat_matches_froberg_to_dreg\": {p2_frob_ok},\n",
            "    \"sat_positive_quot_dim\": {p2_sat_pos},\n",
            "    \"sat_vs_unsat_identical_to_2d\": {p2_sat_2d},\n",
            "    \"s3_unsat_dsolv_eq_d_plus_2\": {p2_uns_d},\n",
            "    \"s3_sat_dsolv_eq_d_plus_2\": {p2_sat_d},\n",
            "    \"s3_vs_g22_msolve_mat_exact\": {p2_mat_par},\n",
            "    \"msolve_unsat_verified\": {p2_ms_uns},\n",
            "    \"msolve_sat_verified\": {p2_ms_sat},\n",
            "    \"msolve_timeouts\": {p2_to},\n",
            "    \"s3_cells_vs_d_ols\": {p2_s3_ols},\n",
            "    \"g4_cells_vs_d_ols\": {p2_g4_ols}\n",
            "  }},\n",
            "  \"panel2_by_d\": [{p2_by_d}],\n",
            "  \"panel2_sample_profiles\": [{p2_profiles}],\n",
            "  \"panel3a_summary\": {{\n",
            "    \"s4_curves\": {p3_curves},\n",
            "    \"raw_instances\": {p3_raw_n},\n",
            "    \"raw_sat_verified\": {p3_raw_sat},\n",
            "    \"raw_vs_g444_exact_parity\": {p3_raw_par},\n",
            "    \"sym_instances\": {p3_sym_n},\n",
            "    \"sym_sat_verified\": {p3_sym_sat},\n",
            "    \"sym_linear_floor_d_ge_6_count\": {p3_sym_lin},\n",
            "    \"sym_linear_floor_d_ge_6_total\": {p3_sym_lin_tot},\n",
            "    \"jb_sym_compression_exact\": {p3_jb_ok},\n",
            "    \"jb_sym_compression_total\": {p3_jb_tot},\n",
            "    \"msolve_timeouts\": {p3_to}\n",
            "  }},\n",
            "  \"panel3a_raw_by_d\": [{p3_raw_d}],\n",
            "  \"panel3a_sym_by_d\": [{p3_sym_d}],\n",
            "  \"panel3b_summary\": {{\n",
            "    \"mitm_total\": {mitm_tot},\n",
            "    \"mitm_verified\": {mitm_ver},\n",
            "    \"rho_total\": {rho_tot},\n",
            "    \"rho_verified\": {rho_ver},\n",
            "    \"max_rho_peak_bytes\": {rho_bytes},\n",
            "    \"mitm_ops_ols\": {mitm_ols},\n",
            "    \"rho_ops_ols\": {rho_ols},\n",
            "    \"macaulay_m2_cols_ols\": {mac_m2_ols},\n",
            "    \"macaulay_m3_cols_ols\": {mac_m3_ols}\n",
            "  }},\n",
            "  \"panel3b_rows\": [{p3b_rows}]\n",
            "}}\n"
        ),
        wall_s = total_wall_s,
        p1a_pairs = p1a_total_pairs,
        p1a_degs = p1a_total_degrees,
        p1a_matches = p1a_exact_degree_matches,
        p1a_qmatches = p1a_quotient_dim_matches,
        p1a_rows = p1a_rows_json.join(","),
        p1b_total = p1b_cases.len(),
        p1b_zd = p1b_zd_detected,
        p1b_split = p1b_split_single_round,
        p1b_h12 = p1b_h12_drop_detected,
        p1b_univ = p1b_univ_drop_detected,
        p1b_to = p1b_msolve_timeouts,
        p1b_rows = p1b_rows_json.join(","),
        p2_curves = curves.len(),
        p2_pairs = p2_cases.len(),
        p2_hf_par = p2_unsat_hf_parity,
        p2_frob_ok = p2_froberg_exact,
        p2_sat_pos = p2_sat_positive_dim,
        p2_sat_2d = p2_sat_same_to_2d,
        p2_uns_d = p2_s3_unsat_dsolv_exact,
        p2_sat_d = p2_s3_sat_dsolv_exact,
        p2_mat_par = p2_s3_vs_g22_mat_exact,
        p2_ms_uns = p2_msolve_unsat_ok,
        p2_ms_sat = p2_msolve_sat_ok,
        p2_to = p2_msolve_timeouts,
        p2_s3_ols = fmt_ols(&p2_s3_cells_ols),
        p2_g4_ols = fmt_ols(&p2_g4_cells_ols),
        p2_by_d = p2_by_d_json.join(","),
        p2_profiles = p2_sample_profiles_json.join(","),
        p3_curves = cfg.p3_s4_curve_indices.len(),
        p3_raw_n = p3_raw_cases.len(),
        p3_raw_sat = p3_raw_sat_verified,
        p3_raw_par = p3_raw_parity_count,
        p3_sym_n = p3_sym_cases.len(),
        p3_sym_sat = p3_sym_sat_verified,
        p3_sym_lin = p3_sym_linear_floor_count,
        p3_sym_lin_tot = p3_sym_linear_floor_total,
        p3_jb_ok = p3_jb_sym_compression_exact,
        p3_jb_tot = p3_jb_sym_compression_total,
        p3_to = p3_msolve_timeouts,
        p3_raw_d = p3_raw_by_d_json.join(","),
        p3_sym_d = p3_sym_by_d_json.join(","),
        mitm_tot = mitm_total,
        mitm_ver = mitm_verified,
        rho_tot = rho_total,
        rho_ver = rho_verified,
        rho_bytes = max_rho_bytes,
        mitm_ols = fmt_ols(&mitm_ols),
        rho_ols = fmt_ols(&rho_ols),
        mac_m2_ols = fmt_ols(&mac_m2_ols),
        mac_m3_ols = fmt_ols(&mac_m3_ols),
        p3b_rows = p3b_rows_json.join(","),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results.json");

    eprintln!(
        "Wave 64B complete in {:.3}s | P1A {}/{} degs | P1B zd={}/{} split={}/{} h12={}/{} univ={}/{} | P2 HF={}/{} d_solv={}/{} | P3A raw={}/{} sym_lin={}/{} | P3B MITM={}/{} rho={}/{}",
        total_wall_s,
        p1a_exact_degree_matches, p1a_total_degrees,
        p1b_zd_detected, p1b_cases.len(),
        p1b_split_single_round, p1b_cases.len(),
        p1b_h12_drop_detected, p1b_cases.len(),
        p1b_univ_drop_detected, p1b_cases.len(),
        p2_unsat_hf_parity, p2_cases.len(),
        p2_s3_unsat_dsolv_exact, p2_cases.len(),
        p3_raw_parity_count, p3_raw_cases.len(),
        p3_sym_linear_floor_count, p3_sym_linear_floor_total,
        mitm_verified, mitm_total,
        rho_verified, rho_total,
    );
}
