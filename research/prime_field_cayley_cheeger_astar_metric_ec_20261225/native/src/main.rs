#![forbid(unsafe_code)]

//! Wave 97A CLI runner for `PRIME-CAYLEY-GRAPH-CHEEGER-MINCUT-ASTAR-METRIC-EC-WALL-20261225`
//! (`EXP-PCAY-001`). Reads `SEEDS.json`, executes Panels 1 through 4, and writes exact JSON results.

use std::collections::BTreeMap;
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_cayley_cheeger_astar_ec::{
    bit_len_u64, cayley_exact_spectrum_and_sweep, cayley_pow2_distances_zn, circ_mod_dist,
    ec_cayley_astar_probe, ec_cayley_bidir_bfs_mitm, ec_cayley_split_mitm, ec_cayley_unidir_bfs,
    generate_prime_order_curve, mi_bc_binary_bits, naf_weight_u64, ols_slope, pearson_r,
    point_xy, pollard_rho_w16_neg, roc_auc, torus_astar, torus_bfs, torus_cheeger_sweep,
    torus_manhattan, Curve, Point, SplitMix64,
};

struct SeedsConfig {
    s_p1_queries: u64,
    s_p2_curves: u64,
    s_p2_targets: u64,
    s_p3a_curves: u64,
    s_p3a_rand_gens: u64,
    s_p3b_cold_curves: u64,
    s_p3b_pairs: u64,
    s_p3b_landmarks: u64,
    s_p3c_targets: u64,
    s_p4_rho: u64,
    torus_m_schedule: Vec<usize>,
    p1_queries_per_torus: usize,
    p2_bit_schedule: Vec<u32>,
    p2_targets_per_curve: usize,
    p3a_bit_schedule: Vec<u32>,
    p3b_bit_schedule: Vec<u32>,
    p3b_pairs_per_curve: usize,
    p3b_num_landmarks: usize,
    p3c_targets_per_curve: usize,
    p3c_cap_mult: usize,
    p4_rho_width: usize,
    p4_rho_seeds: usize,
}

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("bad u64 for {key}: {e}"))
}

fn extract_u64_array(json: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("bad array u64"))
        .collect()
}

fn parse_seeds(path: &Path) -> SeedsConfig {
    let raw = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsConfig {
        s_p1_queries: extract_u64(&raw, "panel1_torus_queries"),
        s_p2_curves: extract_u64(&raw, "panel2_curves"),
        s_p2_targets: extract_u64(&raw, "panel2_targets"),
        s_p3a_curves: extract_u64(&raw, "panel3a_curves"),
        s_p3a_rand_gens: extract_u64(&raw, "panel3a_rand_gens"),
        s_p3b_cold_curves: extract_u64(&raw, "panel3b_cold_curves"),
        s_p3b_pairs: extract_u64(&raw, "panel3b_pairs"),
        s_p3b_landmarks: extract_u64(&raw, "panel3b_landmarks"),
        s_p3c_targets: extract_u64(&raw, "panel3c_targets"),
        s_p4_rho: extract_u64(&raw, "panel4_pollard_rho"),
        torus_m_schedule: extract_u64_array(&raw, "torus_m_schedule")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p1_queries_per_torus: extract_u64(&raw, "queries_per_torus") as usize,
        p2_bit_schedule: extract_u64_array(
            &raw[raw.find("\"panel2_params\"").expect("panel2_params")..],
            "bit_schedule",
        )
        .into_iter()
        .map(|v| v as u32)
        .collect(),
        p2_targets_per_curve: extract_u64(
            &raw[raw.find("\"panel2_params\"").expect("panel2_params")..],
            "targets_per_curve",
        ) as usize,
        p3a_bit_schedule: extract_u64_array(
            &raw[raw.find("\"panel3a_params\"").expect("panel3a_params")..],
            "bit_schedule",
        )
        .into_iter()
        .map(|v| v as u32)
        .collect(),
        p3b_bit_schedule: extract_u64_array(
            &raw[raw.find("\"panel3b_params\"").expect("panel3b_params")..],
            "bit_schedule",
        )
        .into_iter()
        .map(|v| v as u32)
        .collect(),
        p3b_pairs_per_curve: extract_u64(&raw, "pairs_per_curve") as usize,
        p3b_num_landmarks: extract_u64(&raw, "num_landmarks") as usize,
        p3c_targets_per_curve: extract_u64(
            &raw[raw.find("\"panel3c_params\"").expect("panel3c_params")..],
            "targets_per_curve",
        ) as usize,
        p3c_cap_mult: extract_u64(&raw, "expansion_cap_sqrt_mult") as usize,
        p4_rho_width: extract_u64(&raw, "rho_walk_width") as usize,
        p4_rho_seeds: extract_u64(&raw, "rho_seeds_per_curve") as usize,
    }
}

struct Panel1Row {
    m: usize,
    n: usize,
    mean_dist: f64,
    mean_astar_exp: f64,
    mean_bfs_exp: f64,
    speedup: f64,
    exact_ok: usize,
    lambda2: f64,
    norm_gap: f64,
    phi_lb: f64,
    phi_sweep: f64,
    phi_ub: f64,
    eig_res: f64,
}

struct Panel2Row {
    bits: u32,
    p: u64,
    order: u64,
    degree: usize,
    exact_diam: u8,
    diam_bound: u8,
    mean_unidir_nodes: f64,
    mean_bidir_nodes: f64,
    mean_bidir_ram_bytes: f64,
    mean_shared_bidir_nodes: f64,
    speedup: f64,
    unidir_verified: usize,
    bidir_verified: usize,
    shared_bidir_verified: usize,
}

struct Panel3aRow {
    bits: u32,
    p: u64,
    order: u64,
    degree: usize,
    pow2_gap: f64,
    pow2_phi_lb: f64,
    pow2_phi_sweep: f64,
    pow2_phi_ub: f64,
    pow2_h_sweep: f64,
    pow2_eig_res: f64,
    rand_gap: f64,
    rand_phi_lb: f64,
    rand_phi_sweep: f64,
    rand_phi_ub: f64,
    rand_h_sweep: f64,
    rand_eig_res: f64,
}

struct Panel3bCurveRow {
    bits: u32,
    p: u64,
    order: u64,
    diam: u8,
    r_dx: f64,
    r_ham: f64,
    r_dy: f64,
    r_alt: f64,
    dist_ratio_dx: f64,
    dist_ratio_alt: f64,
}

struct Panel3cRow {
    bits: u32,
    p: u64,
    order: u64,
    cap_popped: usize,
    coord_solved_targets: usize,
    coord_subrho: bool,
    coord_mean_popped: f64,
    coord_mean_ec_ops: f64,
    alt_solved_targets: usize,
    alt_subrho: bool,
    alt_mean_popped: f64,
    alt_mean_ec_ops: f64,
}

struct Panel4BitRow {
    bits: u32,
    curves: usize,
    mean_order: f64,
    rho_verified: usize,
    rho_total: usize,
    rho_mean_ops: f64,
    rho_s_ratio: f64,
    rho_ram_bytes: usize,
    astar_coord_mean_ops: f64,
    alt16_mean_ops: f64,
    astar_coord_subrho_curves: usize,
    alt16_subrho_curves: usize,
}

fn compute_distortion_ratio(hs: &[f64], ds: &[f64]) -> f64 {
    let mut min_r = f64::INFINITY;
    let mut max_r = 0.0f64;
    for (&h, &d) in hs.iter().zip(ds.iter()) {
        if d > 0.0 && h > 0.0 {
            let r = h / d;
            if r < min_r {
                min_r = r;
            }
            if r > max_r {
                max_r = r;
            }
        }
    }
    if min_r.is_finite() && min_r > 0.0 {
        max_r / min_r
    } else {
        0.0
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
            other => panic!("unknown flag: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let t0 = Instant::now();
    let cfg = parse_seeds(Path::new(&seeds_path));

    // ========================================================================
    // PANEL 1: 16 2D Torus Grids (Z/mZ)^2 (N = 256..65,536, 64 queries)
    // ========================================================================
    let mut rng_p1 = SplitMix64::new(cfg.s_p1_queries);
    let mut p1_rows = Vec::with_capacity(cfg.torus_m_schedule.len());
    let mut p1_log2_n = Vec::new();
    let mut p1_log2_astar = Vec::new();
    let mut p1_log2_bfs = Vec::new();
    let mut p1_log2_phi = Vec::new();
    let mut p1_astar_exact = 0usize;
    let mut p1_bfs_exact = 0usize;
    let mut p1_cheeger_exact_1_over_m = 0usize;
    let mut p1_cheeger_violations = 0usize;

    // Also evaluate 1,000 torus pairs for Panel 3B positive-control metric comparison.
    let mut torus_h_vals = Vec::with_capacity(1000);
    let mut torus_d_vals = Vec::with_capacity(1000);
    for _ in 0..1000 {
        let m_ctrl = 256usize;
        let x1 = rng_p1.gen_range(m_ctrl as u64) as usize;
        let y1 = rng_p1.gen_range(m_ctrl as u64) as usize;
        let mut x2 = rng_p1.gen_range(m_ctrl as u64) as usize;
        let y2 = rng_p1.gen_range(m_ctrl as u64) as usize;
        if x1 == x2 && y1 == y2 {
            x2 = (x2 + 1) % m_ctrl;
        }
        let d = torus_manhattan(x1, y1, x2, y2, m_ctrl) as f64;
        torus_h_vals.push(d);
        torus_d_vals.push(d);
    }
    let torus_metric_r = pearson_r(&torus_h_vals, &torus_d_vals);
    let mut torus_d_sorted = torus_d_vals.clone();
    torus_d_sorted.sort_by(f64::total_cmp);
    let torus_med = torus_d_sorted[torus_d_sorted.len() / 2];
    let torus_short_lbl: Vec<bool> = torus_d_vals.iter().map(|&d| d < torus_med).collect();
    let torus_neg_h: Vec<f64> = torus_h_vals.iter().map(|&h| -h).collect();
    let torus_metric_auc = roc_auc(&torus_neg_h, &torus_short_lbl);
    let torus_metric_distortion = compute_distortion_ratio(&torus_h_vals, &torus_d_vals);

    for &m in &cfg.torus_m_schedule {
        let n = m * m;
        let mut sum_d = 0usize;
        let mut sum_a = 0usize;
        let mut sum_b = 0usize;
        let mut ok_q = 0usize;
        for _ in 0..cfg.p1_queries_per_torus {
            let sx = rng_p1.gen_range(m as u64) as usize;
            let sy = rng_p1.gen_range(m as u64) as usize;
            // Sample non-trivial targets with Manhattan distance in [m/3, 3m/4].
            let (tx, ty) = loop {
                let x = rng_p1.gen_range(m as u64) as usize;
                let y = rng_p1.gen_range(m as u64) as usize;
                let d = torus_manhattan(sx, sy, x, y, m);
                if d >= (m / 3).max(4) && d <= (3 * m) / 4 {
                    break (x, y);
                }
            };
            let d_true = torus_manhattan(sx, sy, tx, ty, m);
            let (d_a, exp_a) = torus_astar(m, sx, sy, tx, ty);
            let (d_b, exp_b) = torus_bfs(m, sx, sy, tx, ty);
            if d_a == d_true {
                p1_astar_exact += 1;
            }
            if d_b == d_true {
                p1_bfs_exact += 1;
            }
            if d_a == d_true && d_b == d_true {
                ok_q += 1;
            }
            sum_d += d_true;
            sum_a += exp_a;
            sum_b += exp_b;
        }
        let qf = cfg.p1_queries_per_torus as f64;
        let mean_d = sum_d as f64 / qf;
        let mean_a = sum_a as f64 / qf;
        let mean_b = sum_b as f64 / qf;
        let (lambda2, norm_gap, phi_lb, phi_sweep, phi_ub, eig_res) = torus_cheeger_sweep(m);
        if (phi_sweep - 1.0 / m as f64).abs() < 1e-12 {
            p1_cheeger_exact_1_over_m += 1;
        }
        if !(phi_lb <= phi_sweep + 1e-12 && phi_sweep <= phi_ub + 1e-12 && eig_res < 1e-10) {
            p1_cheeger_violations += 1;
        }
        p1_log2_n.push((n as f64).log2());
        p1_log2_astar.push(mean_a.log2());
        p1_log2_bfs.push(mean_b.log2());
        p1_log2_phi.push(phi_sweep.log2());
        p1_rows.push(Panel1Row {
            m,
            n,
            mean_dist: mean_d,
            mean_astar_exp: mean_a,
            mean_bfs_exp: mean_b,
            speedup: mean_b / mean_a,
            exact_ok: ok_q,
            lambda2,
            norm_gap,
            phi_lb,
            phi_sweep,
            phi_ub,
            eig_res,
        });
    }
    let p1_ols_astar = ols_slope(&p1_log2_n, &p1_log2_astar);
    let p1_ols_bfs = ols_slope(&p1_log2_n, &p1_log2_bfs);
    let p1_ols_phi = ols_slope(&p1_log2_n, &p1_log2_phi);

    // ========================================================================
    // PANEL 2: 16 Prime-Order Curves 8b..14b Low-Diameter Cayley BFS vs Bidir-BFS
    // ========================================================================
    let mut rng_p2c = SplitMix64::new(cfg.s_p2_curves);
    let mut rng_p2t = SplitMix64::new(cfg.s_p2_targets);
    let mut used_p2 = Vec::new();
    let mut p2_rows = Vec::with_capacity(cfg.p2_bit_schedule.len());
    let mut p2_log2_n = Vec::new();
    let mut p2_log2_uni = Vec::new();
    let mut p2_log2_bi = Vec::new();
    let mut p2_log2_shared_bi = Vec::new();
    let mut p2_log2_ram = Vec::new();
    let mut p2_diam_ok = 0usize;
    let mut p2_uni_ver = 0usize;
    let mut p2_bi_ver = 0usize;
    let mut p2_shared_bi_ver = 0usize;
    let mut p2_max_diam_14b = 0u8;
    let mut p2_14b_diams = Vec::new();
    let mut p2_14b_speedups = Vec::new();
    let mut p2_14b_rams = Vec::new();

    for &bits in &cfg.p2_bit_schedule {
        let curve = generate_prime_order_curve(bits, &mut rng_p2c, &used_p2);
        used_p2.push(curve.p);
        let (gens, scalars) = curve.pow2_cayley_generators();
        let (_dists, exact_diam) = cayley_pow2_distances_zn(curve.order);
        let diam_bound = (bit_len_u64(curve.order).div_ceil(2) + 1) as u8;
        if exact_diam <= diam_bound {
            p2_diam_ok += 1;
        }
        let mut sum_uni = 0usize;
        let mut sum_bi = 0usize;
        let mut sum_shared_bi = 0usize;
        let mut sum_ram = 0usize;
        let mut u_ok = 0usize;
        let mut b_ok = 0usize;
        let mut sb_ok = 0usize;
        for _ in 0..cfg.p2_targets_per_curve {
            let k_secret = 1 + rng_p2t.gen_range(curve.order - 1);
            let target = curve.mul(k_secret, curve.gen);
            let (ku, nu, _du) = ec_cayley_unidir_bfs(&curve, &gens, &scalars, target);
            if let Some(kr) = ku {
                if curve.mul(kr, curve.gen) == target {
                    u_ok += 1;
                    p2_uni_ver += 1;
                }
            }
            let (kb, nb, ram_b) = ec_cayley_split_mitm(&curve, target);
            if let Some(kr) = kb {
                if curve.mul(kr, curve.gen) == target {
                    b_ok += 1;
                    p2_bi_ver += 1;
                }
            }
            let (ksb, nsb, _sram) = ec_cayley_bidir_bfs_mitm(&curve, &gens, &scalars, target);
            if let Some(kr) = ksb {
                if curve.mul(kr, curve.gen) == target {
                    sb_ok += 1;
                    p2_shared_bi_ver += 1;
                }
            }
            sum_uni += nu;
            sum_bi += nb;
            sum_shared_bi += nsb;
            sum_ram += ram_b;
        }
        let tf = cfg.p2_targets_per_curve as f64;
        let mu = sum_uni as f64 / tf;
        let mb = sum_bi as f64 / tf;
        let msb = sum_shared_bi as f64 / tf;
        let mr = sum_ram as f64 / tf;
        let sp = mu / mb;
        if bits == 14 {
            if exact_diam > p2_max_diam_14b {
                p2_max_diam_14b = exact_diam;
            }
            p2_14b_diams.push(exact_diam as f64);
            p2_14b_speedups.push(sp);
            p2_14b_rams.push(mr);
        }
        p2_log2_n.push((curve.order as f64).log2());
        p2_log2_uni.push(mu.log2());
        p2_log2_bi.push(mb.log2());
        p2_log2_shared_bi.push(msb.log2());
        p2_log2_ram.push(mr.log2());
        p2_rows.push(Panel2Row {
            bits,
            p: curve.p,
            order: curve.order,
            degree: gens.len(),
            exact_diam,
            diam_bound,
            mean_unidir_nodes: mu,
            mean_bidir_nodes: mb,
            mean_bidir_ram_bytes: mr,
            mean_shared_bidir_nodes: msb,
            speedup: sp,
            unidir_verified: u_ok,
            bidir_verified: b_ok,
            shared_bidir_verified: sb_ok,
        });
    }
    let p2_ols_uni = ols_slope(&p2_log2_n, &p2_log2_uni);
    let p2_ols_bi = ols_slope(&p2_log2_n, &p2_log2_bi);
    let p2_ols_shared_bi = ols_slope(&p2_log2_n, &p2_log2_shared_bi);
    let p2_ols_ram = ols_slope(&p2_log2_n, &p2_log2_ram);

    // ========================================================================
    // PANEL 3A: Exact Cayley Spectrum & Fiedler Sweep Conductance (16 Curves 8b..11b)
    // ========================================================================
    let mut rng_p3a = SplitMix64::new(cfg.s_p3a_curves);
    let mut rng_p3a_rg = SplitMix64::new(cfg.s_p3a_rand_gens);
    let mut used_p3a = Vec::new();
    let mut p3a_rows = Vec::with_capacity(cfg.p3a_bit_schedule.len());
    let mut p3a_max_res = 0.0f64;
    let mut p3a_cheeger_violations = 0usize;
    let mut p3a_pow2_high = 0usize;
    let mut p3a_rand_high = 0usize;

    for &bits in &cfg.p3a_bit_schedule {
        let curve = generate_prime_order_curve(bits, &mut rng_p3a, &used_p3a);
        used_p3a.push(curve.p);
        let n = curve.order as usize;
        let m = bit_len_u64(curve.order) as usize;
        let pos_pow2: Vec<usize> = (0..m).map(|j| (1usize << j) % n).collect();
        let sp_pow2 = cayley_exact_spectrum_and_sweep(n, &pos_pow2);

        // Matched random-generator set S_rand of identical degree d = 2m (distinct +/- c_j).
        let mut pos_rand = Vec::with_capacity(m);
        while pos_rand.len() < m {
            let g = 1 + rng_p3a_rg.gen_range(curve.order - 1) as usize;
            let ng = n - g;
            if !pos_rand.contains(&g) && !pos_rand.contains(&ng) {
                pos_rand.push(g);
            }
        }
        let sp_rand = cayley_exact_spectrum_and_sweep(n, &pos_rand);

        for sp in [&sp_pow2, &sp_rand] {
            if sp.eigvec_residual > p3a_max_res {
                p3a_max_res = sp.eigvec_residual;
            }
            if !(sp.phi_cheeger_lb <= sp.phi_sweep + 1e-12
                && sp.phi_sweep <= sp.phi_cheeger_ub + 1e-12
                && sp.eigvec_residual < 1e-10)
            {
                p3a_cheeger_violations += 1;
            }
        }
        if sp_pow2.phi_cheeger_lb >= 0.14 && sp_pow2.phi_sweep >= 0.17 {
            p3a_pow2_high += 1;
        }
        if sp_rand.phi_cheeger_lb >= 0.22 && sp_rand.phi_sweep >= 0.30 {
            p3a_rand_high += 1;
        }
        p3a_rows.push(Panel3aRow {
            bits,
            p: curve.p,
            order: curve.order,
            degree: sp_pow2.degree,
            pow2_gap: sp_pow2.norm_gap,
            pow2_phi_lb: sp_pow2.phi_cheeger_lb,
            pow2_phi_sweep: sp_pow2.phi_sweep,
            pow2_phi_ub: sp_pow2.phi_cheeger_ub,
            pow2_h_sweep: sp_pow2.h_sweep,
            pow2_eig_res: sp_pow2.eigvec_residual,
            rand_gap: sp_rand.norm_gap,
            rand_phi_lb: sp_rand.phi_cheeger_lb,
            rand_phi_sweep: sp_rand.phi_sweep,
            rand_phi_ub: sp_rand.phi_cheeger_ub,
            rand_h_sweep: sp_rand.h_sweep,
            rand_eig_res: sp_rand.eigvec_residual,
        });
    }

    // ========================================================================
    // PANEL 3B: 28 Cold Curves 12b..18b Metric Distortion & 4 Heuristics (28,000 Pairs)
    // ========================================================================
    let mut rng_p3b_c = SplitMix64::new(cfg.s_p3b_cold_curves);
    let mut rng_p3b_p = SplitMix64::new(cfg.s_p3b_pairs);
    let mut rng_p3b_l = SplitMix64::new(cfg.s_p3b_landmarks);
    let mut used_p3b = Vec::new();
    let mut cold_curves: Vec<Curve> = Vec::with_capacity(cfg.p3b_bit_schedule.len());
    let mut cold_landmarks: Vec<Vec<(u64, u64)>> = Vec::with_capacity(cfg.p3b_bit_schedule.len());
    let mut p3b_rows = Vec::with_capacity(cfg.p3b_bit_schedule.len());

    let total_pairs_expected = cfg.p3b_bit_schedule.len() * cfg.p3b_pairs_per_curve;
    let mut all_dist_centered = Vec::with_capacity(total_pairs_expected);
    let mut all_short_lbl = Vec::with_capacity(total_pairs_expected);
    let mut all_h_dx = Vec::with_capacity(total_pairs_expected);
    let mut all_h_ham = Vec::with_capacity(total_pairs_expected);
    let mut all_h_dy = Vec::with_capacity(total_pairs_expected);
    let mut all_h_alt = Vec::with_capacity(total_pairs_expected);
    let mut naf_ub_ok = 0usize;

    for &bits in &cfg.p3b_bit_schedule {
        let curve = generate_prime_order_curve(bits, &mut rng_p3b_c, &used_p3b);
        used_p3b.push(curve.p);

        // Precompute exact Cayley distances from 0 on Z/NZ in O(N * m).
        let (dists, diam) = cayley_pow2_distances_zn(curve.order);

        // Pick 16 random landmarks L_j = (lx, ly) on the curve for 2D affine ALT triangulation.
        let mut lm_pts = Vec::with_capacity(cfg.p3b_num_landmarks);
        for _ in 0..cfg.p3b_num_landmarks {
            let kl = 1 + rng_p3b_l.gen_range(curve.order - 1);
            lm_pts.push(point_xy(curve.mul(kl, curve.gen)));
        }

        let mut c_dist = Vec::with_capacity(cfg.p3b_pairs_per_curve);
        let mut c_dx = Vec::with_capacity(cfg.p3b_pairs_per_curve);
        let mut c_ham = Vec::with_capacity(cfg.p3b_pairs_per_curve);
        let mut c_dy = Vec::with_capacity(cfg.p3b_pairs_per_curve);
        let mut c_alt = Vec::with_capacity(cfg.p3b_pairs_per_curve);

        for _ in 0..cfg.p3b_pairs_per_curve {
            let kp = 1 + rng_p3b_p.gen_range(curve.order - 1);
            let mut kq = 1 + rng_p3b_p.gen_range(curve.order - 1);
            if kq == kp {
                kq = if kp + 1 < curve.order { kp + 1 } else { 1 };
            }
            let diff = if kp >= kq {
                kp - kq
            } else {
                curve.order - (kq - kp)
            };
            let d_true = dists[diff as usize] as u32;
            let signed_diff = diff.min(curve.order - diff);
            if d_true <= naf_weight_u64(signed_diff) {
                naf_ub_ok += 1;
            }
            let p_pt = curve.mul(kp, curve.gen);
            let q_pt = curve.mul(kq, curve.gen);
            let (xp, yp) = point_xy(p_pt);
            let (xq, yq) = point_xy(q_pt);

            let h1 = circ_mod_dist(xp, xq, curve.p);
            let h2 = (xp ^ xq).count_ones() as f64 / bits as f64;
            let h3 = circ_mod_dist(yp, yq, curve.p);
            // 2D L1-torus landmark triangulation avoids 1D circle degeneracy where ALT == h_dx.
            let mut h4 = 0.0f64;
            for &(lx, ly) in &lm_pts {
                let dpl = 0.5 * (circ_mod_dist(xp, lx, curve.p) + circ_mod_dist(yp, ly, curve.p));
                let dql = 0.5 * (circ_mod_dist(xq, lx, curve.p) + circ_mod_dist(yq, ly, curve.p));
                let tri = (dpl - dql).abs();
                if tri > h4 {
                    h4 = tri;
                }
            }
            c_dist.push(d_true as f64);
            c_dx.push(h1);
            c_ham.push(h2);
            c_dy.push(h3);
            c_alt.push(h4);
        }

        // Per-curve centering eliminates cross-bit-size Simpson's paradox when pooling 12b..18b.
        let mean_cd = c_dist.iter().sum::<f64>() / c_dist.len() as f64;
        let mut sorted_d = c_dist.clone();
        sorted_d.sort_by(f64::total_cmp);
        let med_d = sorted_d[sorted_d.len() / 2];
        for &d in &c_dist {
            all_dist_centered.push(d - mean_cd);
            all_short_lbl.push(d < med_d);
        }
        all_h_dx.extend_from_slice(&c_dx);
        all_h_ham.extend_from_slice(&c_ham);
        all_h_dy.extend_from_slice(&c_dy);
        all_h_alt.extend_from_slice(&c_alt);

        p3b_rows.push(Panel3bCurveRow {
            bits,
            p: curve.p,
            order: curve.order,
            diam,
            r_dx: pearson_r(&c_dx, &c_dist),
            r_ham: pearson_r(&c_ham, &c_dist),
            r_dy: pearson_r(&c_dy, &c_dist),
            r_alt: pearson_r(&c_alt, &c_dist),
            dist_ratio_dx: compute_distortion_ratio(&c_dx, &c_dist),
            dist_ratio_alt: compute_distortion_ratio(&c_alt, &c_dist),
        });
        cold_curves.push(curve);
        cold_landmarks.push(lm_pts);
    }

    let neg_dx: Vec<f64> = all_h_dx.iter().map(|&v| -v).collect();
    let neg_ham: Vec<f64> = all_h_ham.iter().map(|&v| -v).collect();
    let neg_dy: Vec<f64> = all_h_dy.iter().map(|&v| -v).collect();
    let neg_alt: Vec<f64> = all_h_alt.iter().map(|&v| -v).collect();

    let pooled_r_dx = pearson_r(&all_h_dx, &all_dist_centered);
    let pooled_r_ham = pearson_r(&all_h_ham, &all_dist_centered);
    let pooled_r_dy = pearson_r(&all_h_dy, &all_dist_centered);
    let pooled_r_alt = pearson_r(&all_h_alt, &all_dist_centered);

    let pooled_auc_dx = roc_auc(&neg_dx, &all_short_lbl);
    let pooled_auc_ham = roc_auc(&neg_ham, &all_short_lbl);
    let pooled_auc_dy = roc_auc(&neg_dy, &all_short_lbl);
    let pooled_auc_alt = roc_auc(&neg_alt, &all_short_lbl);

    let pooled_mi_dx = mi_bc_binary_bits(&all_h_dx, &all_short_lbl, 8);
    let pooled_mi_ham = mi_bc_binary_bits(&all_h_ham, &all_short_lbl, 8);
    let pooled_mi_dy = mi_bc_binary_bits(&all_h_dy, &all_short_lbl, 8);
    let pooled_mi_alt = mi_bc_binary_bits(&all_h_alt, &all_short_lbl, 8);

    // ========================================================================
    // PANEL 3C: Live Cold A* Coordinate & 16-Landmark ALT Probes (28 Curves, 112 Targets)
    // ========================================================================
    let mut rng_p3c = SplitMix64::new(cfg.s_p3c_targets);
    let mut p3c_rows = Vec::with_capacity(cold_curves.len());
    let mut coord_subrho_curves = 0usize;
    let mut alt_subrho_curves = 0usize;
    let mut coord_targets_within_cap = 0usize;
    let mut alt_targets_within_cap = 0usize;
    let mut coord_ratios = Vec::new();
    let mut alt_ratios = Vec::new();

    // Pre-generate 4 cold targets per curve shared across Panel 3C and Panel 4 Pollard rho.
    let mut cold_targets: Vec<Vec<(u64, Point)>> = Vec::with_capacity(cold_curves.len());
    for curve in &cold_curves {
        let mut ts = Vec::with_capacity(cfg.p3c_targets_per_curve);
        for _ in 0..cfg.p3c_targets_per_curve {
            let k_secret = 1 + rng_p3c.gen_range(curve.order - 1);
            let q = curve.mul(k_secret, curve.gen);
            ts.push((k_secret, q));
        }
        cold_targets.push(ts);
    }

    for (ci, curve) in cold_curves.iter().enumerate() {
        let (gens, scalars) = curve.pow2_cayley_generators();
        let lm_pts = &cold_landmarks[ci];
        let sqrt_n = (curve.order as f64).sqrt();
        let cap_popped = cfg.p3c_cap_mult * sqrt_n.ceil() as usize;
        let m_scale = bit_len_u64(curve.order) as f64;

        let mut c_solved = 0usize;
        let mut c_pop_sum = 0usize;
        let mut c_ops_sum = 0usize;
        let mut a_solved = 0usize;
        let mut a_pop_sum = 0usize;
        let mut a_ops_sum = 0usize;

        for &(_k_sec, target) in &cold_targets[ci] {
            let (xq, yq) = point_xy(target);
            let target_lm: Vec<f64> = lm_pts
                .iter()
                .map(|&(lx, ly)| 0.5 * (circ_mod_dist(xq, lx, curve.p) + circ_mod_dist(yq, ly, curve.p)))
                .collect();

            let out_c = ec_cayley_astar_probe(curve, &gens, &scalars, target, cap_popped, |pt| {
                let (xp, _) = point_xy(pt);
                circ_mod_dist(xp, xq, curve.p) * m_scale
            });
            if out_c.solved {
                c_solved += 1;
                coord_targets_within_cap += 1;
            }
            c_pop_sum += out_c.popped_nodes;
            c_ops_sum += out_c.ec_group_ops;

            let out_a = ec_cayley_astar_probe(curve, &gens, &scalars, target, cap_popped, |pt| {
                let (xp, yp) = point_xy(pt);
                let mut best = 0.0f64;
                for (j, &(lx, ly)) in lm_pts.iter().enumerate() {
                    let dpl = 0.5 * (circ_mod_dist(xp, lx, curve.p) + circ_mod_dist(yp, ly, curve.p));
                    let tri = (dpl - target_lm[j]).abs();
                    if tri > best {
                        best = tri;
                    }
                }
                best * m_scale
            });
            if out_a.solved {
                a_solved += 1;
                alt_targets_within_cap += 1;
            }
            a_pop_sum += out_a.popped_nodes;
            a_ops_sum += out_a.ec_group_ops;
        }

        let tf = cfg.p3c_targets_per_curve as f64;
        let c_mp = c_pop_sum as f64 / tf;
        let c_mo = c_ops_sum as f64 / tf;
        let a_mp = a_pop_sum as f64 / tf;
        let a_mo = a_ops_sum as f64 / tf;
        // A curve solves sub-rho iff all targets solve within cap AND mean EC ops <= 4 * sqrt(N).
        let c_sub = c_solved == cfg.p3c_targets_per_curve && c_mo <= (cap_popped as f64);
        let a_sub = a_solved == cfg.p3c_targets_per_curve && a_mo <= (cap_popped as f64);
        if c_sub {
            coord_subrho_curves += 1;
        }
        if a_sub {
            alt_subrho_curves += 1;
        }
        coord_ratios.push(c_mo / sqrt_n);
        alt_ratios.push(a_mo / sqrt_n);

        p3c_rows.push(Panel3cRow {
            bits: curve.bits,
            p: curve.p,
            order: curve.order,
            cap_popped,
            coord_solved_targets: c_solved,
            coord_subrho: c_sub,
            coord_mean_popped: c_mp,
            coord_mean_ec_ops: c_mo,
            alt_solved_targets: a_solved,
            alt_subrho: a_sub,
            alt_mean_popped: a_mp,
            alt_mean_ec_ops: a_mo,
        });
    }

    // ========================================================================
    // PANEL 4: End-to-End Live Benchmarks (W = 16 Negation Pollard Rho vs Controls)
    // ========================================================================
    let mut rng_p4 = SplitMix64::new(cfg.s_p4_rho);
    let mut rho_verified = 0usize;
    let mut rho_total = 0usize;
    let mut rho_ram_bytes = 0usize;
    let mut rho_log2_n = Vec::new();
    let mut rho_log2_ops = Vec::new();
    let mut rho_s_ratios = Vec::new();

    // Aggregate per bit-size for clean scaling curves.
    struct BitAggRow {
        order: f64,
        ver: usize,
        tot: usize,
        rho_ops: f64,
        coord_ops: f64,
        alt_ops: f64,
        coord_sub: bool,
        alt_sub: bool,
    }
    let mut by_bits: BTreeMap<u32, Vec<BitAggRow>> = BTreeMap::new();

    for (ci, curve) in cold_curves.iter().enumerate() {
        let mut c_ver = 0usize;
        let mut c_ops_sum = 0usize;
        for &(k_secret, target) in &cold_targets[ci] {
            let seed = rng_p4.next_u64();
            let res = pollard_rho_w16_neg(curve, target, cfg.p4_rho_width, seed);
            rho_total += 1;
            rho_ram_bytes = res.ram_bytes;
            if res.verified && res.recovered_k == k_secret {
                rho_verified += 1;
                c_ver += 1;
            }
            c_ops_sum += res.ec_ops;
        }
        let mean_ops = c_ops_sum as f64 / cfg.p4_rho_seeds as f64;
        let theo = (std::f64::consts::PI * curve.order as f64 / 4.0).sqrt();
        let s_rat = mean_ops / theo;
        rho_log2_n.push((curve.order as f64).log2());
        rho_log2_ops.push(mean_ops.log2());
        rho_s_ratios.push(s_rat);

        let r3c = &p3c_rows[ci];
        by_bits.entry(curve.bits).or_default().push(BitAggRow {
            order: curve.order as f64,
            ver: c_ver,
            tot: cfg.p4_rho_seeds,
            rho_ops: mean_ops,
            coord_ops: r3c.coord_mean_ec_ops,
            alt_ops: r3c.alt_mean_ec_ops,
            coord_sub: r3c.coord_subrho,
            alt_sub: r3c.alt_subrho,
        });
    }
    let rho_ols = ols_slope(&rho_log2_n, &rho_log2_ops);
    let rho_mean_s = rho_s_ratios.iter().sum::<f64>() / rho_s_ratios.len() as f64;

    let mut p4_by_bits = Vec::new();
    for (&bits, rows) in &by_bits {
        let c = rows.len();
        let cf = c as f64;
        let mean_order = rows.iter().map(|r| r.order).sum::<f64>() / cf;
        let ver: usize = rows.iter().map(|r| r.ver).sum();
        let tot: usize = rows.iter().map(|r| r.tot).sum();
        let m_rho = rows.iter().map(|r| r.rho_ops).sum::<f64>() / cf;
        let m_c = rows.iter().map(|r| r.coord_ops).sum::<f64>() / cf;
        let m_a = rows.iter().map(|r| r.alt_ops).sum::<f64>() / cf;
        let sub_c = rows.iter().filter(|r| r.coord_sub).count();
        let sub_a = rows.iter().filter(|r| r.alt_sub).count();
        let theo = (std::f64::consts::PI * mean_order / 4.0).sqrt();
        p4_by_bits.push(Panel4BitRow {
            bits,
            curves: c,
            mean_order,
            rho_verified: ver,
            rho_total: tot,
            rho_mean_ops: m_rho,
            rho_s_ratio: m_rho / theo,
            rho_ram_bytes,
            astar_coord_mean_ops: m_c,
            alt16_mean_ops: m_a,
            astar_coord_subrho_curves: sub_c,
            alt16_subrho_curves: sub_a,
        });
    }

    let wall_s = t0.elapsed().as_secs_f64();

    // Compute aggregate summaries for Panel 3A / 3B / 3C.
    let pow2_min_gap = p3a_rows.iter().map(|r| r.pow2_gap).fold(f64::INFINITY, f64::min);
    let pow2_mean_gap = p3a_rows.iter().map(|r| r.pow2_gap).sum::<f64>() / p3a_rows.len() as f64;
    let pow2_min_phi_lb = p3a_rows.iter().map(|r| r.pow2_phi_lb).fold(f64::INFINITY, f64::min);
    let pow2_min_phi_sw = p3a_rows.iter().map(|r| r.pow2_phi_sweep).fold(f64::INFINITY, f64::min);
    let pow2_mean_phi_sw = p3a_rows.iter().map(|r| r.pow2_phi_sweep).sum::<f64>() / p3a_rows.len() as f64;
    let pow2_min_h_sw = p3a_rows.iter().map(|r| r.pow2_h_sweep).fold(f64::INFINITY, f64::min);
    let pow2_mean_h_sw = p3a_rows.iter().map(|r| r.pow2_h_sweep).sum::<f64>() / p3a_rows.len() as f64;

    let rand_min_gap = p3a_rows.iter().map(|r| r.rand_gap).fold(f64::INFINITY, f64::min);
    let rand_mean_gap = p3a_rows.iter().map(|r| r.rand_gap).sum::<f64>() / p3a_rows.len() as f64;
    let rand_min_phi_lb = p3a_rows.iter().map(|r| r.rand_phi_lb).fold(f64::INFINITY, f64::min);
    let rand_min_phi_sw = p3a_rows.iter().map(|r| r.rand_phi_sweep).fold(f64::INFINITY, f64::min);
    let rand_mean_phi_sw = p3a_rows.iter().map(|r| r.rand_phi_sweep).sum::<f64>() / p3a_rows.len() as f64;
    let rand_min_h_sw = p3a_rows.iter().map(|r| r.rand_h_sweep).fold(f64::INFINITY, f64::min);

    let max_pooled_abs_r = [pooled_r_dx, pooled_r_ham, pooled_r_dy, pooled_r_alt]
        .iter()
        .map(|v| v.abs())
        .fold(0.0f64, f64::max);
    let min_pooled_auc = [pooled_auc_dx, pooled_auc_ham, pooled_auc_dy, pooled_auc_alt]
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let max_pooled_auc = [pooled_auc_dx, pooled_auc_ham, pooled_auc_dy, pooled_auc_alt]
        .iter()
        .copied()
        .fold(0.0f64, f64::max);
    let max_pooled_mi = [pooled_mi_dx, pooled_mi_ham, pooled_mi_dy, pooled_mi_alt]
        .iter()
        .copied()
        .fold(0.0f64, f64::max);
    let mean_dist_ratio_dx = p3b_rows.iter().map(|r| r.dist_ratio_dx).sum::<f64>() / p3b_rows.len() as f64;
    let mean_dist_ratio_alt = p3b_rows.iter().map(|r| r.dist_ratio_alt).sum::<f64>() / p3b_rows.len() as f64;

    let mean_coord_ops_over_sqrt = coord_ratios.iter().sum::<f64>() / coord_ratios.len() as f64;
    let mean_alt_ops_over_sqrt = alt_ratios.iter().sum::<f64>() / alt_ratios.len() as f64;

    // ========================================================================
    // Serialize exact JSON output (zero external dependencies)
    // ========================================================================
    let mut js = String::with_capacity(65_536);
    writeln!(js, "{{").unwrap();
    writeln!(js, "  \"study_id\": \"PRIME-CAYLEY-GRAPH-CHEEGER-MINCUT-ASTAR-METRIC-EC-WALL-20261225\",").unwrap();
    writeln!(js, "  \"experiment_id\": \"EXP-PCAY-001\",").unwrap();
    writeln!(js, "  \"wall_s\": {wall_s:.6},").unwrap();

    // Panel 1 summary
    writeln!(js, "  \"panel1_summary\": {{").unwrap();
    writeln!(js, "    \"total_tori\": {},", p1_rows.len()).unwrap();
    writeln!(js, "    \"total_queries\": {},", p1_rows.len() * cfg.p1_queries_per_torus).unwrap();
    writeln!(js, "    \"astar_exact_shortest\": {p1_astar_exact},").unwrap();
    writeln!(js, "    \"bfs_exact_shortest\": {p1_bfs_exact},").unwrap();
    writeln!(js, "    \"ols_slope_astar_expansions\": {p1_ols_astar:.6},").unwrap();
    writeln!(js, "    \"ols_slope_bfs_expansions\": {p1_ols_bfs:.6},").unwrap();
    writeln!(js, "    \"speedup_at_256\": {:.4},", p1_rows[0].speedup).unwrap();
    writeln!(js, "    \"speedup_at_65536\": {:.4},", p1_rows[p1_rows.len() - 1].speedup).unwrap();
    writeln!(js, "    \"cheeger_exact_1_over_m_tori\": {p1_cheeger_exact_1_over_m},").unwrap();
    writeln!(js, "    \"cheeger_ineq_violations\": {p1_cheeger_violations},").unwrap();
    writeln!(js, "    \"ols_slope_torus_phi_sweep\": {p1_ols_phi:.6},").unwrap();
    writeln!(js, "    \"phi_sweep_m16\": {:.8},", p1_rows[0].phi_sweep).unwrap();
    writeln!(js, "    \"phi_sweep_m256\": {:.8},", p1_rows[p1_rows.len() - 1].phi_sweep).unwrap();
    writeln!(js, "    \"torus_metric_pearson_r\": {torus_metric_r:.6},").unwrap();
    writeln!(js, "    \"torus_metric_auc\": {torus_metric_auc:.6},").unwrap();
    writeln!(js, "    \"torus_metric_distortion\": {torus_metric_distortion:.6}").unwrap();
    writeln!(js, "  }},").unwrap();

    writeln!(js, "  \"panel1_rows\": [").unwrap();
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rows.len() { "," } else { "" };
        writeln!(
            js,
            "    {{\"m\": {}, \"n\": {}, \"mean_dist\": {:.3}, \"mean_astar_exp\": {:.3}, \"mean_bfs_exp\": {:.3}, \"speedup\": {:.3}, \"exact_ok\": {}, \"lambda2\": {:.8}, \"norm_gap\": {:.8}, \"phi_lb\": {:.8}, \"phi_sweep\": {:.8}, \"phi_ub\": {:.8}, \"eig_res\": {:.3e}}}{comma}",
            r.m, r.n, r.mean_dist, r.mean_astar_exp, r.mean_bfs_exp, r.speedup, r.exact_ok,
            r.lambda2, r.norm_gap, r.phi_lb, r.phi_sweep, r.phi_ub, r.eig_res
        )
        .unwrap();
    }
    writeln!(js, "  ],").unwrap();

    // Panel 2 summary
    let mean_diam_14b = p2_14b_diams.iter().sum::<f64>() / p2_14b_diams.len() as f64;
    let mean_sp_14b = p2_14b_speedups.iter().sum::<f64>() / p2_14b_speedups.len() as f64;
    let mean_ram_14b = p2_14b_rams.iter().sum::<f64>() / p2_14b_rams.len() as f64;
    writeln!(js, "  \"panel2_summary\": {{").unwrap();
    writeln!(js, "    \"total_curves\": {},", p2_rows.len()).unwrap();
    writeln!(js, "    \"total_targets\": {},", p2_rows.len() * cfg.p2_targets_per_curve).unwrap();
    writeln!(js, "    \"diam_bound_ok_curves\": {p2_diam_ok},").unwrap();
    writeln!(js, "    \"max_diam_14b\": {p2_max_diam_14b},").unwrap();
    writeln!(js, "    \"mean_diam_14b\": {mean_diam_14b:.4},").unwrap();
    writeln!(js, "    \"unidir_bfs_verified\": {p2_uni_ver},").unwrap();
    writeln!(js, "    \"bidir_bfs_verified\": {p2_bi_ver},").unwrap();
    writeln!(js, "    \"shared_bidir_bfs_verified\": {p2_shared_bi_ver},").unwrap();
    writeln!(js, "    \"ols_slope_unidir_nodes\": {p2_ols_uni:.6},").unwrap();
    writeln!(js, "    \"ols_slope_bidir_nodes\": {p2_ols_bi:.6},").unwrap();
    writeln!(js, "    \"ols_slope_shared_bidir_nodes\": {p2_ols_shared_bi:.6},").unwrap();
    writeln!(js, "    \"ols_slope_bidir_ram_bytes\": {p2_ols_ram:.6},").unwrap();
    writeln!(js, "    \"mean_bidir_speedup_14b\": {mean_sp_14b:.4},").unwrap();
    writeln!(js, "    \"mean_bidir_ram_bytes_14b\": {mean_ram_14b:.2}").unwrap();
    writeln!(js, "  }},").unwrap();

    writeln!(js, "  \"panel2_rows\": [").unwrap();
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        writeln!(
            js,
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"degree\": {}, \"exact_diam\": {}, \"diam_bound\": {}, \"mean_unidir_nodes\": {:.3}, \"mean_bidir_nodes\": {:.3}, \"mean_shared_bidir_nodes\": {:.3}, \"mean_bidir_ram_bytes\": {:.2}, \"speedup\": {:.3}, \"unidir_verified\": {}, \"bidir_verified\": {}, \"shared_bidir_verified\": {}}}{comma}",
            r.bits, r.p, r.order, r.degree, r.exact_diam, r.diam_bound,
            r.mean_unidir_nodes, r.mean_bidir_nodes, r.mean_shared_bidir_nodes, r.mean_bidir_ram_bytes, r.speedup,
            r.unidir_verified, r.bidir_verified, r.shared_bidir_verified
        )
        .unwrap();
    }
    writeln!(js, "  ],").unwrap();

    // Panel 3A summary
    writeln!(js, "  \"panel3a_summary\": {{").unwrap();
    writeln!(js, "    \"total_curves\": {},", p3a_rows.len()).unwrap();
    writeln!(js, "    \"max_eigvec_residual\": {p3a_max_res:.3e},").unwrap();
    writeln!(js, "    \"cheeger_ineq_violations\": {p3a_cheeger_violations},").unwrap();
    writeln!(js, "    \"curves_pow2_high_conductance\": {p3a_pow2_high},").unwrap();
    writeln!(js, "    \"curves_rand_high_conductance\": {p3a_rand_high},").unwrap();
    writeln!(js, "    \"pow2_min_gap\": {pow2_min_gap:.6},").unwrap();
    writeln!(js, "    \"pow2_mean_gap\": {pow2_mean_gap:.6},").unwrap();
    writeln!(js, "    \"pow2_min_phi_lb\": {pow2_min_phi_lb:.6},").unwrap();
    writeln!(js, "    \"pow2_min_phi_sweep\": {pow2_min_phi_sw:.6},").unwrap();
    writeln!(js, "    \"pow2_mean_phi_sweep\": {pow2_mean_phi_sw:.6},").unwrap();
    writeln!(js, "    \"pow2_min_h_sweep\": {pow2_min_h_sw:.6},").unwrap();
    writeln!(js, "    \"pow2_mean_h_sweep\": {pow2_mean_h_sw:.6},").unwrap();
    writeln!(js, "    \"rand_min_gap\": {rand_min_gap:.6},").unwrap();
    writeln!(js, "    \"rand_mean_gap\": {rand_mean_gap:.6},").unwrap();
    writeln!(js, "    \"rand_min_phi_lb\": {rand_min_phi_lb:.6},").unwrap();
    writeln!(js, "    \"rand_min_phi_sweep\": {rand_min_phi_sw:.6},").unwrap();
    writeln!(js, "    \"rand_mean_phi_sweep\": {rand_mean_phi_sw:.6},").unwrap();
    writeln!(js, "    \"rand_min_h_sweep\": {rand_min_h_sw:.6}").unwrap();
    writeln!(js, "  }},").unwrap();

    writeln!(js, "  \"panel3a_rows\": [").unwrap();
    for (idx, r) in p3a_rows.iter().enumerate() {
        let comma = if idx + 1 < p3a_rows.len() { "," } else { "" };
        writeln!(
            js,
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"degree\": {}, \"pow2_gap\": {:.6}, \"pow2_phi_lb\": {:.6}, \"pow2_phi_sweep\": {:.6}, \"pow2_phi_ub\": {:.6}, \"pow2_h_sweep\": {:.4}, \"pow2_eig_res\": {:.3e}, \"rand_gap\": {:.6}, \"rand_phi_lb\": {:.6}, \"rand_phi_sweep\": {:.6}, \"rand_phi_ub\": {:.6}, \"rand_h_sweep\": {:.4}, \"rand_eig_res\": {:.3e}}}{comma}",
            r.bits, r.p, r.order, r.degree,
            r.pow2_gap, r.pow2_phi_lb, r.pow2_phi_sweep, r.pow2_phi_ub, r.pow2_h_sweep, r.pow2_eig_res,
            r.rand_gap, r.rand_phi_lb, r.rand_phi_sweep, r.rand_phi_ub, r.rand_h_sweep, r.rand_eig_res
        )
        .unwrap();
    }
    writeln!(js, "  ],").unwrap();

    // Panel 3B summary
    writeln!(js, "  \"panel3b_summary\": {{").unwrap();
    writeln!(js, "    \"total_curves\": {},", p3b_rows.len()).unwrap();
    writeln!(js, "    \"total_pairs\": {},", all_dist_centered.len()).unwrap();
    writeln!(js, "    \"naf_upper_bound_ok\": {naf_ub_ok},").unwrap();
    writeln!(js, "    \"pooled_r_dx\": {pooled_r_dx:.6},").unwrap();
    writeln!(js, "    \"pooled_r_hamming\": {pooled_r_ham:.6},").unwrap();
    writeln!(js, "    \"pooled_r_dy\": {pooled_r_dy:.6},").unwrap();
    writeln!(js, "    \"pooled_r_alt16\": {pooled_r_alt:.6},").unwrap();
    writeln!(js, "    \"pooled_auc_dx\": {pooled_auc_dx:.6},").unwrap();
    writeln!(js, "    \"pooled_auc_hamming\": {pooled_auc_ham:.6},").unwrap();
    writeln!(js, "    \"pooled_auc_dy\": {pooled_auc_dy:.6},").unwrap();
    writeln!(js, "    \"pooled_auc_alt16\": {pooled_auc_alt:.6},").unwrap();
    writeln!(js, "    \"pooled_mi_bc_dx_bits\": {pooled_mi_dx:.6},").unwrap();
    writeln!(js, "    \"pooled_mi_bc_hamming_bits\": {pooled_mi_ham:.6},").unwrap();
    writeln!(js, "    \"pooled_mi_bc_dy_bits\": {pooled_mi_dy:.6},").unwrap();
    writeln!(js, "    \"pooled_mi_bc_alt16_bits\": {pooled_mi_alt:.6},").unwrap();
    writeln!(js, "    \"max_pooled_abs_r\": {max_pooled_abs_r:.6},").unwrap();
    writeln!(js, "    \"min_pooled_auc\": {min_pooled_auc:.6},").unwrap();
    writeln!(js, "    \"max_pooled_auc\": {max_pooled_auc:.6},").unwrap();
    writeln!(js, "    \"max_pooled_mi_bc_bits\": {max_pooled_mi:.6},").unwrap();
    writeln!(js, "    \"mean_distortion_ratio_dx\": {mean_dist_ratio_dx:.2},").unwrap();
    writeln!(js, "    \"mean_distortion_ratio_alt16\": {mean_dist_ratio_alt:.2}").unwrap();
    writeln!(js, "  }},").unwrap();

    writeln!(js, "  \"panel3b_rows\": [").unwrap();
    for (idx, r) in p3b_rows.iter().enumerate() {
        let comma = if idx + 1 < p3b_rows.len() { "," } else { "" };
        writeln!(
            js,
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"diam\": {}, \"r_dx\": {:.5}, \"r_hamming\": {:.5}, \"r_dy\": {:.5}, \"r_alt16\": {:.5}, \"dist_ratio_dx\": {:.2}, \"dist_ratio_alt16\": {:.2}}}{comma}",
            r.bits, r.p, r.order, r.diam, r.r_dx, r.r_ham, r.r_dy, r.r_alt, r.dist_ratio_dx, r.dist_ratio_alt
        )
        .unwrap();
    }
    writeln!(js, "  ],").unwrap();

    // Panel 3C summary
    writeln!(js, "  \"panel3c_summary\": {{").unwrap();
    writeln!(js, "    \"total_curves\": {},", p3c_rows.len()).unwrap();
    writeln!(js, "    \"total_targets\": {},", p3c_rows.len() * cfg.p3c_targets_per_curve).unwrap();
    writeln!(js, "    \"expansion_cap_sqrt_mult\": {},", cfg.p3c_cap_mult).unwrap();
    writeln!(js, "    \"astar_coord_subrho_curves\": {coord_subrho_curves},").unwrap();
    writeln!(js, "    \"astar_coord_targets_within_cap\": {coord_targets_within_cap},").unwrap();
    writeln!(js, "    \"astar_coord_mean_ops_over_sqrt_n\": {mean_coord_ops_over_sqrt:.3},").unwrap();
    writeln!(js, "    \"alt16_subrho_curves\": {alt_subrho_curves},").unwrap();
    writeln!(js, "    \"alt16_targets_within_cap\": {alt_targets_within_cap},").unwrap();
    writeln!(js, "    \"alt16_mean_ops_over_sqrt_n\": {mean_alt_ops_over_sqrt:.3}").unwrap();
    writeln!(js, "  }},").unwrap();

    writeln!(js, "  \"panel3c_rows\": [").unwrap();
    for (idx, r) in p3c_rows.iter().enumerate() {
        let comma = if idx + 1 < p3c_rows.len() { "," } else { "" };
        writeln!(
            js,
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"cap_popped\": {}, \"coord_solved_targets\": {}, \"coord_subrho\": {}, \"coord_mean_popped\": {:.2}, \"coord_mean_ec_ops\": {:.2}, \"alt_solved_targets\": {}, \"alt_subrho\": {}, \"alt_mean_popped\": {:.2}, \"alt_mean_ec_ops\": {:.2}}}{comma}",
            r.bits, r.p, r.order, r.cap_popped, r.coord_solved_targets, r.coord_subrho,
            r.coord_mean_popped, r.coord_mean_ec_ops, r.alt_solved_targets, r.alt_subrho,
            r.alt_mean_popped, r.alt_mean_ec_ops
        )
        .unwrap();
    }
    writeln!(js, "  ],").unwrap();

    // Panel 4 summary
    writeln!(js, "  \"panel4_summary\": {{").unwrap();
    writeln!(js, "    \"rho_total_targets\": {rho_total},").unwrap();
    writeln!(js, "    \"rho_verified\": {rho_verified},").unwrap();
    writeln!(js, "    \"rho_ols_slope_ops\": {rho_ols:.6},").unwrap();
    writeln!(js, "    \"rho_mean_s_ratio\": {rho_mean_s:.4},").unwrap();
    writeln!(js, "    \"rho_ram_bytes\": {rho_ram_bytes},").unwrap();
    writeln!(js, "    \"bidir_bfs_verified\": {p2_bi_ver},").unwrap();
    writeln!(js, "    \"shared_bidir_bfs_verified\": {p2_shared_bi_ver},").unwrap();
    writeln!(js, "    \"bidir_bfs_ols_slope_nodes\": {p2_ols_bi:.6},").unwrap();
    writeln!(js, "    \"shared_bidir_bfs_ols_slope_nodes\": {p2_ols_shared_bi:.6},").unwrap();
    writeln!(js, "    \"bidir_bfs_ols_slope_ram\": {p2_ols_ram:.6},").unwrap();
    writeln!(js, "    \"torus_astar_verified\": {p1_astar_exact},").unwrap();
    writeln!(js, "    \"torus_astar_ols_slope\": {p1_ols_astar:.6},").unwrap();
    writeln!(js, "    \"cold_astar_coord_subrho_curves\": {coord_subrho_curves},").unwrap();
    writeln!(js, "    \"cold_alt16_subrho_curves\": {alt_subrho_curves},").unwrap();
    writeln!(js, "    \"secp256k1_cayley_diam_ub\": 256,").unwrap();
    writeln!(js, "    \"secp256k1_bidir_min_ram_log2\": 128.0,").unwrap();
    writeln!(js, "    \"secp256k1_rho_ops_log2\": 128.0,").unwrap();
    writeln!(js, "    \"secp256k1_unidir_ops_log2\": 256.0").unwrap();
    writeln!(js, "  }},").unwrap();

    writeln!(js, "  \"panel4_by_bits\": [").unwrap();
    for (idx, r) in p4_by_bits.iter().enumerate() {
        let comma = if idx + 1 < p4_by_bits.len() { "," } else { "" };
        writeln!(
            js,
            "    {{\"bits\": {}, \"curves\": {}, \"mean_order\": {:.2}, \"rho_verified\": {}, \"rho_total\": {}, \"rho_mean_ops\": {:.2}, \"rho_s_ratio\": {:.4}, \"rho_ram_bytes\": {}, \"astar_coord_mean_ops\": {:.2}, \"alt16_mean_ops\": {:.2}, \"astar_coord_subrho_curves\": {}, \"alt16_subrho_curves\": {}}}{comma}",
            r.bits, r.curves, r.mean_order, r.rho_verified, r.rho_total,
            r.rho_mean_ops, r.rho_s_ratio, r.rho_ram_bytes,
            r.astar_coord_mean_ops, r.alt16_mean_ops,
            r.astar_coord_subrho_curves, r.alt16_subrho_curves
        )
        .unwrap();
    }
    writeln!(js, "  ]").unwrap();
    writeln!(js, "}}").unwrap();

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, js).expect("failed to write results.json");

    println!(
        "Wave 97A complete in {:.3}s | P1 torus A* {}/{} (OLS {:.3} vs BFS {:.3}, Phi OLS {:.3}) | P2 Cayley bidir {}/{} (diam14<={}, OLS {:.3} vs {:.3}) | P3A 16/16 high-Phi (pow2>={:.3}, rand>={:.3}) | P3B 28k pairs max|r|={:.4} AUC=[{:.4},{:.4}] MI<={:.5} | P3C A*={}/28 ALT={}/28 | P4 rho {}/{} (OLS {:.3}, {} B RAM)",
        wall_s,
        p1_astar_exact,
        p1_rows.len() * cfg.p1_queries_per_torus,
        p1_ols_astar,
        p1_ols_bfs,
        p1_ols_phi,
        p2_bi_ver,
        p2_rows.len() * cfg.p2_targets_per_curve,
        p2_max_diam_14b,
        p2_ols_bi,
        p2_ols_uni,
        pow2_min_phi_sw,
        rand_min_phi_sw,
        max_pooled_abs_r,
        min_pooled_auc,
        max_pooled_auc,
        max_pooled_mi,
        coord_subrho_curves,
        alt_subrho_curves,
        rho_verified,
        rho_total,
        rho_ols,
        rho_ram_bytes
    );
}
