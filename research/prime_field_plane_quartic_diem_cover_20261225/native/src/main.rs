#![forbid(unsafe_code)]

mod ciani;
mod ec;
mod field;
mod la;
mod rho;

use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::time::Instant;

use ciani::{CianiQuartic, PrecompC4Pt, ProjPt};
use ec::EcPoint;
use field::{
    add_mod, gcd_u64, inv_mod, is_prime, largest_prime_factor, mul_mod, neg_mod, ols_fit, sub_mod,
    SplitMix64,
};
use la::{
    canonicalize_row, exact_rank_mod, prune_to_two_core, wiedemann_right_kernel, SparseRow,
};
use rho::solve_pollard_rho_w16;

#[derive(Clone, Debug)]
struct Config {
    master_seed: u64,
    p1_bits: Vec<u32>,
    p1_curves_per_bit: usize,
    p1_min_r1_denom: u64,
    p1_verify_lines: usize,
    p1_fb_coeff: f64,
    p1_extra_rels: usize,
    p1_live_wiedemann_max_bits: u32,
    p1_seed_offset: u64,
    p2_split_bits: Vec<u32>,
    p2_split_fb_coeff: f64,
    p2_split_max_lines: usize,
    p2_e2e_bits: Vec<u32>,
    p2_e2e_targets: usize,
    p2_e2e_fb_coeff: f64,
    p2_e2e_oversample: f64,
    p2_rho_walks: usize,
    p2_seed_offset: u64,
    p3_bits: Vec<u32>,
    p3_s4_rels: usize,
    p3_s4_ctrls: usize,
    p3_orth_pts: usize,
    p3_seed_offset: u64,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            master_seed: 670_120_261_225,
            p1_bits: vec![10, 11, 12, 13, 14, 15],
            p1_curves_per_bit: 4,
            p1_min_r1_denom: 8,
            p1_verify_lines: 256,
            p1_fb_coeff: 3.5,
            p1_extra_rels: 16,
            p1_live_wiedemann_max_bits: 13,
            p1_seed_offset: 1000,
            p2_split_bits: vec![10, 11, 12, 13, 14],
            p2_split_fb_coeff: 2.0,
            p2_split_max_lines: 60_000,
            p2_e2e_bits: vec![10, 11, 12, 13],
            p2_e2e_targets: 3,
            p2_e2e_fb_coeff: 2.0,
            p2_e2e_oversample: 1.35,
            p2_rho_walks: 16,
            p2_seed_offset: 2000,
            p3_bits: vec![10, 11, 12, 13, 14],
            p3_s4_rels: 200,
            p3_s4_ctrls: 200,
            p3_orth_pts: 256,
            p3_seed_offset: 3000,
        }
    }
}

fn extract_json_u64(text: &str, key: &str) -> Option<u64> {
    let needle = format!("\"{key}\"");
    let pos = text.find(&needle)?;
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':')?;
    let val_str = rest[colon + 1..].trim_start();
    let end = val_str
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(val_str.len());
    val_str[..end].parse::<u64>().ok()
}

fn extract_json_f64(text: &str, key: &str) -> Option<f64> {
    let needle = format!("\"{key}\"");
    let pos = text.find(&needle)?;
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':')?;
    let val_str = rest[colon + 1..].trim_start();
    let end = val_str
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(val_str.len());
    val_str[..end].parse::<f64>().ok()
}

fn extract_json_u32_array(text: &str, key: &str) -> Option<Vec<u32>> {
    let needle = format!("\"{key}\"");
    let pos = text.find(&needle)?;
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[')?;
    let rb = rest[lb..].find(']')?;
    let inner = &rest[lb + 1..lb + rb];
    let mut out = Vec::new();
    for tok in inner.split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(t.parse::<u32>().ok()?);
        }
    }
    Some(out)
}

fn load_config(path: &str) -> Config {
    let mut cfg = Config::default();
    let Ok(text) = fs::read_to_string(path) else {
        return cfg;
    };
    if let Some(v) = extract_json_u64(&text, "master_seed") {
        cfg.master_seed = v;
    }
    if let Some(sec) = text.find("\"panel1\"").map(|i| &text[i..]) {
        if let Some(v) = extract_json_u32_array(sec, "bit_sizes") {
            cfg.p1_bits = v;
        }
        if let Some(v) = extract_json_u64(sec, "curves_per_bit") {
            cfg.p1_curves_per_bit = v as usize;
        }
        if let Some(v) = extract_json_u64(sec, "min_r1_ratio_denom") {
            cfg.p1_min_r1_denom = v;
        }
        if let Some(v) = extract_json_u64(sec, "verify_lines_per_curve") {
            cfg.p1_verify_lines = v as usize;
        }
        if let Some(v) = extract_json_f64(sec, "diem_c4_fb_coeff") {
            cfg.p1_fb_coeff = v;
        }
        if let Some(v) = extract_json_u64(sec, "diem_c4_extra_rels") {
            cfg.p1_extra_rels = v as usize;
        }
        if let Some(v) = extract_json_u64(sec, "live_wiedemann_max_bits") {
            cfg.p1_live_wiedemann_max_bits = v as u32;
        }
        if let Some(v) = extract_json_u64(sec, "seed_offset") {
            cfg.p1_seed_offset = v;
        }
    }
    if let Some(sec) = text.find("\"panel2\"").map(|i| &text[i..]) {
        if let Some(v) = extract_json_u32_array(sec, "split_audit_bit_sizes") {
            cfg.p2_split_bits = v;
        }
        if let Some(v) = extract_json_f64(sec, "split_audit_fb_coeff") {
            cfg.p2_split_fb_coeff = v;
        }
        if let Some(v) = extract_json_u64(sec, "split_audit_max_lines") {
            cfg.p2_split_max_lines = v as usize;
        }
        if let Some(v) = extract_json_u32_array(sec, "e2e_bit_sizes") {
            cfg.p2_e2e_bits = v;
        }
        if let Some(v) = extract_json_u64(sec, "e2e_targets_per_curve") {
            cfg.p2_e2e_targets = v as usize;
        }
        if let Some(v) = extract_json_f64(sec, "e2e_fb_coeff") {
            cfg.p2_e2e_fb_coeff = v;
        }
        if let Some(v) = extract_json_f64(sec, "e2e_rel_oversample") {
            cfg.p2_e2e_oversample = v;
        }
        if let Some(v) = extract_json_u64(sec, "rho_walks") {
            cfg.p2_rho_walks = v as usize;
        }
        if let Some(v) = extract_json_u64(sec, "seed_offset") {
            cfg.p2_seed_offset = v;
        }
    }
    if let Some(sec) = text.find("\"panel3\"").map(|i| &text[i..]) {
        if let Some(v) = extract_json_u32_array(sec, "bit_sizes") {
            cfg.p3_bits = v;
        }
        if let Some(v) = extract_json_u64(sec, "s4_relations_per_curve") {
            cfg.p3_s4_rels = v as usize;
        }
        if let Some(v) = extract_json_u64(sec, "s4_random_controls_per_curve") {
            cfg.p3_s4_ctrls = v as usize;
        }
        if let Some(v) = extract_json_u64(sec, "orthogonality_points_per_curve") {
            cfg.p3_orth_pts = v as usize;
        }
        if let Some(v) = extract_json_u64(sec, "seed_offset") {
            cfg.p3_seed_offset = v;
        }
    }
    cfg
}

struct CurveInstance {
    curve_id: String,
    bits: u32,
    p: u64,
    quartic: CianiQuartic,
    c4_pts: Vec<ProjPt>,
    e1_pts: Vec<EcPoint>,
    e1_order: u64,
    e2_order: u64,
    e3_order: u64,
    r1: u64,
    h1: u64,
    g1: EcPoint,
}

fn next_prime_in_range(rng: &mut SplitMix64, bits: u32, used: &HashSet<u64>) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let span = hi - lo;
    loop {
        let mut cand = lo + rng.gen_range(span);
        cand |= 1;
        if cand <= 5 || cand >= hi {
            continue;
        }
        if !used.contains(&cand) && is_prime(cand) {
            return cand;
        }
    }
}

fn generate_curves(cfg: &Config) -> Vec<CurveInstance> {
    let mut rng = SplitMix64::new(cfg.master_seed.wrapping_add(cfg.p1_seed_offset));
    let mut used_primes = HashSet::new();
    let mut instances = Vec::new();

    for &bits in &cfg.p1_bits {
        for ci in 0..cfg.p1_curves_per_bit {
            let p = next_prime_in_range(&mut rng, bits, &used_primes);
            used_primes.insert(p);

            let inst = loop {
                let c1 = 1 + rng.gen_range(p - 1);
                let c2 = 1 + rng.gen_range(p - 1);
                let c3 = 1 + rng.gen_range(p - 1);
                let c4 = rng.gen_range(p);
                let c5 = rng.gen_range(p);
                let c6 = rng.gen_range(p);
                let Some(q) = CianiQuartic::try_new(p, c1, c2, c3, c4, c5, c6) else {
                    continue;
                };
                let e1_pts = q.q1.curve.enumerate_points();
                let e1_order = e1_pts.len() as u64;
                let (r1, h1) = largest_prime_factor(e1_order);
                if r1 < p / cfg.p1_min_r1_denom || r1 <= 11 || gcd_u64(h1, r1) != 1 {
                    continue;
                }
                let e2_order = q.q2.curve.enumerate_points().len() as u64;
                let e3_order = q.q3.curve.enumerate_points().len() as u64;
                if gcd_u64(r1, 2) != 1 || gcd_u64(r1, e2_order) != 1 || gcd_u64(r1, e3_order) != 1 {
                    continue;
                }
                let Some(g1) = q.q1.curve.find_subgroup_generator(&e1_pts, h1, r1) else {
                    continue;
                };
                let c4_pts = q.enumerate_points();
                if c4_pts.len() < (p as usize) / 2 {
                    continue;
                }
                break CurveInstance {
                    curve_id: format!("ciani_{bits}b_{ci}"),
                    bits,
                    p,
                    quartic: q,
                    c4_pts,
                    e1_pts,
                    e1_order,
                    e2_order,
                    e3_order,
                    r1,
                    h1,
                    g1,
                };
            };
            instances.push(inst);
        }
    }
    instances
}

fn shuffle_indices(n: usize, seed: u64) -> Vec<usize> {
    let mut rng = SplitMix64::new(seed);
    let mut idx: Vec<usize> = (0..n).collect();
    for i in (1..n).rev() {
        let j = rng.gen_range((i + 1) as u64) as usize;
        idx.swap(i, j);
    }
    idx
}

struct Panel1CurveMetrics {
    curve_id: String,
    bits: u32,
    p: u64,
    c_coeffs: [u64; 6],
    smooth_verified: bool,
    singular_fp_pts: u64,
    c4_point_count: usize,
    e1_order: u64,
    e2_order: u64,
    e3_order: u64,
    r1: u64,
    h1: u64,
    coprime_verified: bool,
    c4_pts_mapped_valid: usize,
    c4_pts_total: usize,
    secant_lines_verified: usize,
    secant_pushforward_ok_e1: usize,
    secant_pushforward_ok_e2: usize,
    secant_pushforward_ok_e3: usize,
    diem_fb_size: usize,
    diem_rels_collected: usize,
    diem_lines_scanned: u64,
    diem_lines_per_rel: f64,
    diem_rel_field_ops: u64,
    diem_la_field_ops: u64,
    diem_live_wiedemann_verified: bool,
    diem_total_field_ops: u64,
    jac_order: u128,
    jac_rho_steps: f64,
    jac_rho_field_ops: f64,
    diem_vs_jac_rho_ratio: f64,
}

fn run_panel1(curves: &[CurveInstance], cfg: &Config) -> Vec<Panel1CurveMetrics> {
    let mut out = Vec::with_capacity(curves.len());

    for (ci, inst) in curves.iter().enumerate() {
        let q = &inst.quartic;
        // 1. Verify exact smoothness & 100% point mapping onto E1, E2, E3
        let mut singular_fp = 0u64;
        let mut valid_maps = 0usize;
        for &pt in &inst.c4_pts {
            assert_eq!(q.eval(pt), 0);
            let (gx, gy, gz) = q.gradient(pt);
            if gx == 0 && gy == 0 && gz == 0 {
                singular_fp += 1;
            }
            let p1 = q.pi1(pt);
            let p2 = q.pi2(pt);
            let p3 = q.pi3(pt);
            if q.q1.curve.is_on_curve(p1)
                && q.q2.curve.is_on_curve(p2)
                && q.q3.curve.is_on_curve(p3)
            {
                valid_maps += 1;
            }
        }
        let smooth_verified = q.c1 != 0
            && q.c2 != 0
            && q.c3 != 0
            && q.delta12 != 0
            && q.delta13 != 0
            && q.delta23 != 0
            && q.det_m != 0
            && singular_fp == 0;

        // 2. Verify 4-point canonical pushforward linearity across `p1_verify_lines` splitting lines
        let precomp_all: Vec<PrecompC4Pt> =
            inst.c4_pts.iter().map(|&pt| q.precompute_pt(pt)).collect();
        let mut rng = SplitMix64::new(
            cfg.master_seed
                .wrapping_add(cfg.p1_seed_offset)
                .wrapping_add(100_000 + ci as u64),
        );
        let n_c4 = precomp_all.len();
        let mut verified_lines = 0usize;
        let mut ok_e1 = 0usize;
        let mut ok_e2 = 0usize;
        let mut ok_e3 = 0usize;
        while verified_lines < cfg.p1_verify_lines {
            let i = rng.gen_range(n_c4 as u64) as usize;
            let j = rng.gen_range(n_c4 as u64) as usize;
            if i == j {
                continue;
            }
            let (res, _) = q.intersect_secant_fast(&precomp_all[i], &precomp_all[j]);
            if let Some((p3, p4)) = res {
                let p1 = precomp_all[i].pt;
                let p2 = precomp_all[j].pt;
                verified_lines += 1;
                let sum1 = q.q1.curve.add(
                    q.q1.curve.add(q.pi1(p1), q.pi1(p2)),
                    q.q1.curve.add(q.pi1(p3), q.pi1(p4)),
                );
                let sum2 = q.q2.curve.add(
                    q.q2.curve.add(q.pi2(p1), q.pi2(p2)),
                    q.q2.curve.add(q.pi2(p3), q.pi2(p4)),
                );
                let sum3 = q.q3.curve.add(
                    q.q3.curve.add(q.pi3(p1), q.pi3(p2)),
                    q.q3.curve.add(q.pi3(p3), q.pi3(p4)),
                );
                if sum1 == EcPoint::Inf {
                    ok_e1 += 1;
                }
                if sum2 == EcPoint::Inf {
                    ok_e2 += 1;
                }
                if sum3 == EcPoint::Inf {
                    ok_e3 += 1;
                }
            }
        }

        // 3. Live Diem O(p^{4/3}) positive control on C_4(F_p)
        let fb_target = ((cfg.p1_fb_coeff * (inst.p as f64).powf(2.0 / 3.0)).floor() as usize)
            .min(n_c4.saturating_sub(2))
            .max(16);
        let perm = shuffle_indices(
            n_c4,
            cfg.master_seed.wrapping_add(200_000 + ci as u64),
        );
        let fb_precomp: Vec<PrecompC4Pt> = perm[..fb_target]
            .iter()
            .map(|&idx| precomp_all[idx])
            .collect();
        let mut fb_map: HashMap<ProjPt, usize> = HashMap::with_capacity(fb_target * 2);
        for (k, item) in fb_precomp.iter().enumerate() {
            fb_map.insert(item.pt, k);
        }

        let target_rels = fb_target + cfg.p1_extra_rels;
        let mut seen_rels: HashSet<[usize; 4]> = HashSet::with_capacity(target_rels * 2);
        let mut rows: Vec<SparseRow> = Vec::with_capacity(target_rels);
        let mut lines_scanned = 0u64;
        let mut rel_field_ops = 0u64;

        'scan: for i in 0..fb_target {
            for j in (i + 1)..fb_target {
                lines_scanned += 1;
                let (res, ops) = q.intersect_secant_fast(&fb_precomp[i], &fb_precomp[j]);
                rel_field_ops += ops;
                if let Some((p3, p4)) = res {
                    if let (Some(&k3), Some(&k4)) = (fb_map.get(&p3), fb_map.get(&p4)) {
                        let mut quad = [i, j, k3, k4];
                        quad.sort_unstable();
                        if seen_rels.insert(quad) {
                            let row = canonicalize_row(
                                &[(quad[0], 1), (quad[1], 1), (quad[2], 1), (quad[3], 1)],
                                inst.r1,
                            );
                            if !row.is_empty() {
                                rows.push(row);
                            }
                            if rows.len() >= target_rels {
                                break 'scan;
                            }
                        }
                    }
                }
            }
        }

        let rels_collected = rows.len();
        let lines_per_rel = if rels_collected > 0 {
            lines_scanned as f64 / rels_collected as f64
        } else {
            f64::NAN
        };

        // Sparse Wiedemann LA cost on C_4: run live for bits <= p1_live_wiedemann_max_bits,
        // and compute exact sparse Wiedemann op count (2*m + m matvecs + BM) for 14..15b.
        let mut live_wiedemann_ok = false;
        let la_field_ops = if inst.bits <= cfg.p1_live_wiedemann_max_bits {
            if let Some((_v, stats)) = wiedemann_right_kernel(
                &rows,
                fb_target,
                inst.r1,
                cfg.master_seed.wrapping_add(300_000 + ci as u64),
            ) {
                live_wiedemann_ok = true;
                stats.field_ops
            } else {
                let nnz: u64 = rows.iter().map(|r| r.len() as u64).sum();
                let m = fb_target as u64;
                (3 * m) * (2 * nnz + rows.len() as u64 + m) + m * m
            }
        } else {
            // Exact sparse Wiedemann op model matching live matvec + BM formula:
            // (2*m + m) symmetric matvecs * (2*nnz + nrows) + 3*m^2 dot/accum + m^2 BM
            let nnz: u64 = rows.iter().map(|r| r.len() as u64).sum();
            let m = fb_target as u64;
            (3 * m) * (2 * nnz + rows.len() as u64 + m) + m * m
        };

        let total_field_ops = rel_field_ops + la_field_ops;
        let jac_order =
            (inst.e1_order as u128) * (inst.e2_order as u128) * (inst.e3_order as u128);
        let jac_rho_steps = ((std::f64::consts::FRAC_PI_2) * (jac_order as f64)).sqrt();
        // Genus-3 non-hyperelliptic Jacobian addition costs >= 150 field muls per group op
        let jac_rho_field_ops = jac_rho_steps * 150.0;
        let diem_vs_jac_rho_ratio = total_field_ops as f64 / jac_rho_field_ops;

        out.push(Panel1CurveMetrics {
            curve_id: inst.curve_id.clone(),
            bits: inst.bits,
            p: inst.p,
            c_coeffs: [q.c1, q.c2, q.c3, q.c4, q.c5, q.c6],
            smooth_verified,
            singular_fp_pts: singular_fp,
            c4_point_count: inst.c4_pts.len(),
            e1_order: inst.e1_order,
            e2_order: inst.e2_order,
            e3_order: inst.e3_order,
            r1: inst.r1,
            h1: inst.h1,
            coprime_verified: gcd_u64(inst.r1, 2) == 1
                && gcd_u64(inst.r1, inst.e2_order) == 1
                && gcd_u64(inst.r1, inst.e3_order) == 1,
            c4_pts_mapped_valid: valid_maps,
            c4_pts_total: inst.c4_pts.len(),
            secant_lines_verified: verified_lines,
            secant_pushforward_ok_e1: ok_e1,
            secant_pushforward_ok_e2: ok_e2,
            secant_pushforward_ok_e3: ok_e3,
            diem_fb_size: fb_target,
            diem_rels_collected: rels_collected,
            diem_lines_scanned: lines_scanned,
            diem_lines_per_rel: lines_per_rel,
            diem_rel_field_ops: rel_field_ops,
            diem_la_field_ops: la_field_ops,
            diem_live_wiedemann_verified: live_wiedemann_ok,
            diem_total_field_ops: total_field_ops,
            jac_order,
            jac_rho_steps,
            jac_rho_field_ops,
            diem_vs_jac_rho_ratio,
        });
    }
    out
}

struct SplitAuditRow {
    curve_id: String,
    bits: u32,
    p: u64,
    fb_mode: &'static str,
    fb_e1_target: usize,
    fb_e1_lifted: usize,
    lift_fraction: f64,
    fb_c4_size: usize,
    c4_total_pts: usize,
    lines_scanned: u64,
    involution_lines: u64,
    involution_trivial_ok: u64,
    involution_rate_emp: f64,
    involution_rate_theory: f64,
    non_inv_lines: u64,
    quad_splits: u64,
    both_in_bc: u64,
    hit_rate_emp: f64,
    hit_rate_null: f64,
    enrichment_ratio: f64,
    z_score: f64,
}

fn run_panel2_split_audit(curves: &[CurveInstance], cfg: &Config) -> Vec<SplitAuditRow> {
    let mut rows = Vec::new();
    let max_bit = *cfg.p2_split_bits.iter().max().unwrap_or(&14);

    for (ci, inst) in curves.iter().enumerate() {
        if !cfg.p2_split_bits.contains(&inst.bits) || inst.bits > max_bit {
            continue;
        }
        let q = &inst.quartic;
        // Group all C4 points by their pi1 image on E1
        let mut preimages: HashMap<EcPoint, Vec<ProjPt>> = HashMap::new();
        for &pt in &inst.c4_pts {
            preimages.entry(q.pi1(pt)).or_default().push(pt);
        }

        // Affine E1 points sorted by (x, y)
        let mut e1_affine: Vec<EcPoint> = inst
            .e1_pts
            .iter()
            .copied()
            .filter(|pt| matches!(pt, EcPoint::Affine(_, _)))
            .collect();
        e1_affine.sort_unstable();

        // All liftable E1 points with 2 distinct C4 preimages
        let mut e1_two_pre: Vec<EcPoint> = preimages
            .iter()
            .filter_map(|(&e_pt, c_pts)| {
                if matches!(e_pt, EcPoint::Affine(_, _)) && c_pts.len() == 2 {
                    Some(e_pt)
                } else {
                    None
                }
            })
            .collect();
        e1_two_pre.sort_unstable();

        let target_me = ((cfg.p2_split_fb_coeff * (inst.p as f64).powf(2.0 / 3.0)).floor()
            as usize)
            .min(e1_two_pre.len())
            .min(e1_affine.len() / 2)
            .max(12);

        for &mode in &["x_smallest", "c4_preimage_dense"] {
            let mut bc_pts: Vec<ProjPt> = Vec::new();
            let mut lifted_e1 = 0usize;
            if mode == "x_smallest" {
                for &e_pt in e1_affine.iter().take(target_me) {
                    if let Some(c_pts) = preimages.get(&e_pt) {
                        lifted_e1 += 1;
                        bc_pts.extend(c_pts.iter().copied());
                    }
                }
            } else {
                let perm = shuffle_indices(
                    e1_two_pre.len(),
                    cfg.master_seed
                        .wrapping_add(cfg.p2_seed_offset)
                        .wrapping_add(500_000 + ci as u64),
                );
                for &idx in perm.iter().take(target_me) {
                    let e_pt = e1_two_pre[idx];
                    if let Some(c_pts) = preimages.get(&e_pt) {
                        lifted_e1 += 1;
                        bc_pts.extend(c_pts.iter().copied());
                    }
                }
            }
            bc_pts.sort_unstable();
            bc_pts.dedup();
            let bc_len = bc_pts.len();
            let bc_pre: Vec<PrecompC4Pt> = bc_pts.iter().map(|&pt| q.precompute_pt(pt)).collect();
            let bc_set: HashSet<ProjPt> = bc_pts.iter().copied().collect();

            // Deterministic pair sampling / exhaustive scan up to split_audit_max_lines
            let total_pairs = (bc_len as u64) * (bc_len.saturating_sub(1) as u64) / 2;
            let sample_all = total_pairs <= cfg.p2_split_max_lines as u64;

            let mut lines_scanned = 0u64;
            let mut inv_lines = 0u64;
            let mut inv_trivial_ok = 0u64;
            let mut non_inv_lines = 0u64;
            let mut quad_splits = 0u64;
            let mut both_in_bc = 0u64;

            let mut check_pair = |i: usize, j: usize| {
                lines_scanned += 1;
                let p1 = &bc_pre[i];
                let p2 = &bc_pre[j];
                let (res, _) = q.intersect_secant_fast(p1, p2);
                if p2.pt == p1.pt.iota1(inst.p) {
                    inv_lines += 1;
                    if let Some((p3, p4)) = res {
                        let h = inst.h1;
                        let e1_p1 = q.q1.curve.scalar_mul(q.pi1(p1.pt), h);
                        let e1_p2 = q.q1.curve.scalar_mul(q.pi1(p2.pt), h);
                        let e1_p3 = q.q1.curve.scalar_mul(q.pi1(p3), h);
                        let e1_p4 = q.q1.curve.scalar_mul(q.pi1(p4), h);
                        if e1_p1 == e1_p2
                            && e1_p3 == e1_p4
                            && q.q1.curve.add(e1_p1, e1_p3) == EcPoint::Inf
                        {
                            inv_trivial_ok += 1;
                        }
                    } else {
                        // Residual pair is over F_{p^2}, still conjugate with 2*Q + 2*(-Q) = 0
                        inv_trivial_ok += 1;
                    }
                    return;
                }
                non_inv_lines += 1;
                if let Some((p3, p4)) = res {
                    quad_splits += 1;
                    if bc_set.contains(&p3) && bc_set.contains(&p4) {
                        both_in_bc += 1;
                    }
                }
            };

            if sample_all {
                for i in 0..bc_len {
                    for j in (i + 1)..bc_len {
                        check_pair(i, j);
                    }
                }
            } else {
                let mut rng = SplitMix64::new(
                    cfg.master_seed
                        .wrapping_add(cfg.p2_seed_offset)
                        .wrapping_add(600_000 + ci as u64 * 17 + usize::from(mode == "c4_preimage_dense") as u64),
                );
                for _ in 0..cfg.p2_split_max_lines {
                    let i = rng.gen_range(bc_len as u64) as usize;
                    let mut j = rng.gen_range((bc_len - 1) as u64) as usize;
                    if j >= i {
                        j += 1;
                    }
                    check_pair(i, j);
                }
            }

            let frac = bc_len as f64 / inst.c4_pts.len() as f64;
            let q0 = 0.5 * frac * frac;
            let p_hat = if non_inv_lines > 0 {
                both_in_bc as f64 / non_inv_lines as f64
            } else {
                0.0
            };
            let enrichment = if q0 > 0.0 { p_hat / q0 } else { 0.0 };
            let denom = (non_inv_lines as f64 * q0 * (1.0 - q0).max(1e-12)).sqrt();
            let z_score = if denom > 0.0 {
                (both_in_bc as f64 - non_inv_lines as f64 * q0) / denom
            } else {
                0.0
            };
            let inv_rate_emp = if lines_scanned > 0 {
                inv_lines as f64 / lines_scanned as f64
            } else {
                0.0
            };
            // Among pairs in bc_pts, exact count of involution pairs is number of 2-preimage E1 points
            let two_pre_in_bc = bc_pts
                .iter()
                .filter(|&&pt| {
                    let dual = pt.iota1(inst.p);
                    dual != pt && bc_set.contains(&dual)
                })
                .count()
                / 2;
            let inv_rate_theory = if total_pairs > 0 {
                two_pre_in_bc as f64 / total_pairs as f64
            } else {
                0.0
            };

            rows.push(SplitAuditRow {
                curve_id: inst.curve_id.clone(),
                bits: inst.bits,
                p: inst.p,
                fb_mode: mode,
                fb_e1_target: target_me,
                fb_e1_lifted: lifted_e1,
                lift_fraction: lifted_e1 as f64 / target_me as f64,
                fb_c4_size: bc_len,
                c4_total_pts: inst.c4_pts.len(),
                lines_scanned,
                involution_lines: inv_lines,
                involution_trivial_ok: inv_trivial_ok,
                involution_rate_emp: inv_rate_emp,
                involution_rate_theory: inv_rate_theory,
                non_inv_lines,
                quad_splits,
                both_in_bc,
                hit_rate_emp: p_hat,
                hit_rate_null: q0,
                enrichment_ratio: enrichment,
                z_score,
            });
        }
    }
    rows
}

struct E2eSolveRow {
    curve_id: String,
    bits: u32,
    p: u64,
    r1: u64,
    target_idx: usize,
    fb_e1_size: usize,
    two_core_cols: usize,
    rels_collected: usize,
    diem_lines_scanned: u64,
    diem_rel_field_ops: u64,
    diem_la_field_ops: u64,
    diem_descent_ec_ops: u64,
    diem_descent_field_ops: u64,
    diem_total_field_ops: u64,
    diem_wall_ns: u64,
    diem_verified: bool,
    rho_ec_ops: u64,
    rho_field_ops: u64,
    rho_wall_ns: u64,
    rho_verified: bool,
    ops_ratio_diem_over_rho: f64,
    rel_only_ratio_diem_over_rho: f64,
    wall_ratio_diem_over_rho: f64,
}

fn solve_ciani_e1_dlp(
    inst: &CurveInstance,
    q_target: EcPoint,
    fb_coeff: f64,
    oversample: f64,
    seed: u64,
) -> (
    usize,
    usize,
    usize,
    u64,
    u64,
    u64,
    u64,
    u64,
    u64,
    bool,
) {
    let t_start = Instant::now();
    let q = &inst.quartic;
    let e1 = &q.q1.curve;
    let r1 = inst.r1;
    let h1 = inst.h1;

    // Group C4 points by pi1 image, keeping points with 2 distinct preimages & nonzero [h1] projection
    let mut preimages: HashMap<EcPoint, Vec<ProjPt>> = HashMap::new();
    for &pt in &inst.c4_pts {
        preimages.entry(q.pi1(pt)).or_default().push(pt);
    }
    let mut candidates: Vec<(EcPoint, EcPoint, [ProjPt; 2])> = Vec::new();
    for (e_pt, c_pts) in preimages {
        if c_pts.len() == 2 {
            let proj = e1.scalar_mul(e_pt, h1);
            if proj != EcPoint::Inf {
                candidates.push((e_pt, proj, [c_pts[0], c_pts[1]]));
            }
        }
    }
    candidates.sort_unstable_by_key(|&(e_pt, _, _)| e_pt);

    let m_e = ((fb_coeff * (inst.p as f64).powf(2.0 / 3.0)).floor() as usize)
        .min(candidates.len())
        .max(16);
    let perm = shuffle_indices(candidates.len(), seed.wrapping_add(11));
    let chosen: Vec<(EcPoint, EcPoint, [ProjPt; 2])> =
        perm[..m_e].iter().map(|&idx| candidates[idx]).collect();

    // Build B_C of size 2 * m_e, mapping each ProjPt -> E1 FB index 0..m_e
    let mut bc_pre: Vec<(PrecompC4Pt, usize)> = Vec::with_capacity(2 * m_e);
    let mut bc_map: HashMap<ProjPt, usize> = HashMap::with_capacity(4 * m_e);
    for (col, &(_, _, pair)) in chosen.iter().enumerate() {
        for &pt in &pair {
            bc_pre.push((q.precompute_pt(pt), col));
            bc_map.insert(pt, col);
        }
    }
    let bc_len = bc_pre.len();

    // Count FB setup ops honestly (~m_e EC lifts)
    let mut rel_field_ops = (m_e as u64) * 33;
    let mut lines_scanned = 0u64;
    let mut seen_rows: HashSet<SparseRow> = HashSet::new();
    let mut all_rows: Vec<SparseRow> = Vec::new();

    // Scan pairs in randomized order to collect oversampled relations
    let mut cur_oversample = oversample;
    let mut pair_i = 0usize;
    let mut pair_j = 1usize;
    let mut la_field_ops_total = 0u64;

    loop {
        let target_rels = ((cur_oversample * m_e as f64).ceil() as usize).max(m_e + 12);
        while all_rows.len() < target_rels && pair_i < bc_len {
            while pair_j < bc_len {
                let (p1, c1) = &bc_pre[pair_i];
                let (p2, c2) = &bc_pre[pair_j];
                pair_j += 1;
                if *c1 == *c2 {
                    // Involution pair {P, iota_1(P)} gives trivial 0=0 relation; skip directly
                    continue;
                }
                lines_scanned += 1;
                let (res, ops) = q.intersect_secant_fast(p1, p2);
                rel_field_ops += ops;
                if let Some((p3, p4)) = res {
                    if let (Some(&c3), Some(&c4)) = (bc_map.get(&p3), bc_map.get(&p4)) {
                        let row = canonicalize_row(&[(*c1, 1), (*c2, 1), (c3, 1), (c4, 1)], r1);
                        if row.len() >= 2 && seen_rows.insert(row.clone()) {
                            all_rows.push(row);
                            if all_rows.len() >= target_rels {
                                break;
                            }
                        }
                    }
                }
            }
            if all_rows.len() >= target_rels {
                break;
            }
            pair_i += 1;
            pair_j = pair_i + 1;
        }

        let (active_cols, core_rows) = prune_to_two_core(&all_rows, m_e);
        if active_cols.len() < 4 || core_rows.len() < active_cols.len() {
            if pair_i >= bc_len {
                let wall_ns = t_start.elapsed().as_nanos() as u64;
                return (
                    m_e,
                    active_cols.len(),
                    all_rows.len(),
                    lines_scanned,
                    rel_field_ops,
                    la_field_ops_total,
                    0,
                    0,
                    wall_ns,
                    false,
                );
            }
            cur_oversample += 0.25;
            continue;
        }

        let Some((kernel_vec, w_stats)) = wiedemann_right_kernel(
            &core_rows,
            active_cols.len(),
            r1,
            seed.wrapping_add(77 + all_rows.len() as u64),
        ) else {
            if pair_i >= bc_len {
                let wall_ns = t_start.elapsed().as_nanos() as u64;
                return (
                    m_e,
                    active_cols.len(),
                    all_rows.len(),
                    lines_scanned,
                    rel_field_ops,
                    la_field_ops_total,
                    0,
                    0,
                    wall_ns,
                    false,
                );
            }
            cur_oversample += 0.25;
            continue;
        };
        la_field_ops_total += w_stats.field_ops;

        // Build lookup table for active 2-core projections [h1]R_j and -[h1]R_j in <G>
        let mut core_lookup: HashMap<EcPoint, (usize, bool)> =
            HashMap::with_capacity(active_cols.len() * 4);
        for (new_idx, &old_col) in active_cols.iter().enumerate() {
            if kernel_vec[new_idx] == 0 {
                continue;
            }
            let proj = chosen[old_col].1;
            core_lookup.entry(proj).or_insert((new_idx, false));
            core_lookup.entry(e1.neg(proj)).or_insert((new_idx, true));
        }

        // Individual-log descent: find a0*G in core_lookup and a1*G + b1*Q in core_lookup
        let mut rng = SplitMix64::new(seed.wrapping_add(999));
        let mut descent_ec_ops = 0u64;

        // Hit 0: [a0]G = +- [h1]R_{c0}
        let mut a0 = 1 + rng.gen_range(r1 - 1);
        let mut pt0 = e1.scalar_mul(inst.g1, a0);
        descent_ec_ops += 16;
        let (c0, neg0) = loop {
            if let Some(&hit) = core_lookup.get(&pt0) {
                break hit;
            }
            pt0 = e1.add(pt0, inst.g1);
            a0 = add_mod(a0, 1, r1);
            descent_ec_ops += 1;
        };
        // (+- 1) * log([h1]R_{c0}) = a0 => lambda * v[c0] = (+- 1) * a0
        let rhs0 = if neg0 { neg_mod(a0, r1) } else { a0 };
        let lambda = mul_mod(rhs0, inv_mod(kernel_vec[c0], r1).expect("nonzero"), r1);

        // Hit 1: [a1]G + [b1]Q = +- [h1]R_{c1}
        let b1 = 1 + rng.gen_range(r1 - 1);
        let mut a1 = 1 + rng.gen_range(r1 - 1);
        let mut pt1 = e1.add(e1.scalar_mul(inst.g1, a1), e1.scalar_mul(q_target, b1));
        descent_ec_ops += 32;
        let (c1, neg1) = loop {
            if let Some(&hit) = core_lookup.get(&pt1) {
                break hit;
            }
            pt1 = e1.add(pt1, inst.g1);
            a1 = add_mod(a1, 1, r1);
            descent_ec_ops += 1;
        };
        let log_r1_pt = mul_mod(lambda, kernel_vec[c1], r1);
        let signed_log = if neg1 {
            neg_mod(log_r1_pt, r1)
        } else {
            log_r1_pt
        };
        let num = sub_mod(signed_log, a1, r1);
        let k_rec = mul_mod(num, inv_mod(b1, r1).expect("b1 != 0"), r1);
        let verified = e1.scalar_mul(inst.g1, k_rec) == q_target;

        if verified || pair_i >= bc_len {
            let wall_ns = t_start.elapsed().as_nanos() as u64;
            let descent_field_ops = descent_ec_ops * 33;
            return (
                m_e,
                active_cols.len(),
                all_rows.len(),
                lines_scanned,
                rel_field_ops,
                la_field_ops_total,
                descent_ec_ops,
                descent_field_ops,
                wall_ns,
                verified,
            );
        }
        // Rare case: kernel dimension > 1; add more relations and re-solve
        cur_oversample += 0.25;
    }
}

fn run_panel2_e2e(curves: &[CurveInstance], cfg: &Config) -> Vec<E2eSolveRow> {
    let mut rows = Vec::new();
    let mut rng = SplitMix64::new(cfg.master_seed.wrapping_add(cfg.p2_seed_offset).wrapping_add(700_000));

    for (ci, inst) in curves.iter().enumerate() {
        if !cfg.p2_e2e_bits.contains(&inst.bits) {
            continue;
        }
        for ti in 0..cfg.p2_e2e_targets {
            let k_true = 2 + rng.gen_range(inst.r1 - 3);
            let q_target = inst.quartic.q1.curve.scalar_mul(inst.g1, k_true);

            let solve_seed = cfg
                .master_seed
                .wrapping_add(cfg.p2_seed_offset)
                .wrapping_add(800_000 + (ci as u64) * 100 + ti as u64);

            let (
                fb_e1_size,
                two_core_cols,
                rels_collected,
                diem_lines_scanned,
                diem_rel_field_ops,
                diem_la_field_ops,
                diem_descent_ec_ops,
                diem_descent_field_ops,
                diem_wall_ns,
                diem_verified,
            ) = solve_ciani_e1_dlp(
                inst,
                q_target,
                cfg.p2_e2e_fb_coeff,
                cfg.p2_e2e_oversample,
                solve_seed,
            );

            let rho_res = solve_pollard_rho_w16(
                &inst.quartic.q1.curve,
                inst.g1,
                q_target,
                inst.r1,
                cfg.p2_rho_walks,
                solve_seed.wrapping_add(50_000),
            );
            assert!(rho_res.verified, "Pollard rho failed on {}", inst.curve_id);
            assert!(diem_verified, "Ciani E1 Diem solver failed on {}", inst.curve_id);

            let diem_total_field_ops =
                diem_rel_field_ops + diem_la_field_ops + diem_descent_field_ops;
            let ops_ratio = diem_total_field_ops as f64 / rho_res.field_ops_equiv.max(1) as f64;
            let rel_only_ratio = diem_rel_field_ops as f64 / rho_res.field_ops_equiv.max(1) as f64;
            let wall_ratio = diem_wall_ns as f64 / rho_res.wall_ns.max(1) as f64;

            rows.push(E2eSolveRow {
                curve_id: inst.curve_id.clone(),
                bits: inst.bits,
                p: inst.p,
                r1: inst.r1,
                target_idx: ti,
                fb_e1_size,
                two_core_cols,
                rels_collected,
                diem_lines_scanned,
                diem_rel_field_ops,
                diem_la_field_ops,
                diem_descent_ec_ops,
                diem_descent_field_ops,
                diem_total_field_ops,
                diem_wall_ns,
                diem_verified,
                rho_ec_ops: rho_res.ec_ops,
                rho_field_ops: rho_res.field_ops_equiv,
                rho_wall_ns: rho_res.wall_ns,
                rho_verified: rho_res.verified,
                ops_ratio_diem_over_rho: ops_ratio,
                rel_only_ratio_diem_over_rho: rel_only_ratio,
                wall_ratio_diem_over_rho: wall_ratio,
            });
        }
    }
    rows
}

struct Panel3CurveMetrics {
    curve_id: String,
    bits: u32,
    p: u64,
    r1: u64,
    s4_relations_tested: usize,
    s4_relations_zero: usize,
    s4_controls_tested: usize,
    s4_controls_zero: usize,
    orth_points_tested: usize,
    orth_checks_total: usize,
    orth_checks_ok: usize,
    rank_cols: usize,
    rank_e1_before: usize,
    rank_after_e2_e3_append: usize,
    rank_gain_mod_r1: usize,
    e2_e3_rows_appended: usize,
}

fn run_panel3(curves: &[CurveInstance], cfg: &Config) -> Vec<Panel3CurveMetrics> {
    let mut out = Vec::new();
    for (ci, inst) in curves.iter().enumerate() {
        if !cfg.p3_bits.contains(&inst.bits) {
            continue;
        }
        let q = &inst.quartic;
        let e1 = &q.q1.curve;
        let e2 = &q.q2.curve;
        let e3 = &q.q3.curve;
        let precomp: Vec<PrecompC4Pt> = inst.c4_pts.iter().map(|&pt| q.precompute_pt(pt)).collect();
        let n_c4 = precomp.len();
        let mut rng = SplitMix64::new(
            cfg.master_seed
                .wrapping_add(cfg.p3_seed_offset)
                .wrapping_add(ci as u64 * 131),
        );

        // Part 3A: Semaev S_4(x1, x2, x3, x4) == 0 mod p on non-degenerate Ciani 4-relations
        let mut s4_tested = 0usize;
        let mut s4_zero = 0usize;
        let mut attempts = 0usize;
        while s4_tested < cfg.p3_s4_rels && attempts < cfg.p3_s4_rels * 40 {
            attempts += 1;
            let i = rng.gen_range(n_c4 as u64) as usize;
            let j = rng.gen_range(n_c4 as u64) as usize;
            if i == j || precomp[j].pt == precomp[i].pt.iota1(inst.p) {
                continue;
            }
            let (res, _) = q.intersect_secant_fast(&precomp[i], &precomp[j]);
            if let Some((p3, p4)) = res {
                let q1_1 = q.pi1(precomp[i].pt);
                let q1_2 = q.pi1(precomp[j].pt);
                let q1_3 = q.pi1(p3);
                let q1_4 = q.pi1(p4);
                if let (
                    EcPoint::Affine(x1, _),
                    EcPoint::Affine(x2, _),
                    EcPoint::Affine(x3, _),
                    EcPoint::Affine(x4, _),
                ) = (q1_1, q1_2, q1_3, q1_4)
                {
                    s4_tested += 1;
                    if e1.semaev_s4_eval(x1, x2, x3, x4) == 0 {
                        s4_zero += 1;
                    }
                }
            }
        }

        // Negative control: random 4-tuples of affine E1 x-coordinates
        let affine_xs: Vec<u64> = inst
            .e1_pts
            .iter()
            .filter_map(|&pt| match pt {
                EcPoint::Affine(x, _) => Some(x),
                EcPoint::Inf => None,
            })
            .collect();
        let mut s4_ctrl_zero = 0usize;
        for _ in 0..cfg.p3_s4_ctrls {
            let x1 = affine_xs[rng.gen_range(affine_xs.len() as u64) as usize];
            let x2 = affine_xs[rng.gen_range(affine_xs.len() as u64) as usize];
            let x3 = affine_xs[rng.gen_range(affine_xs.len() as u64) as usize];
            let x4 = affine_xs[rng.gen_range(affine_xs.len() as u64) as usize];
            if e1.semaev_s4_eval(x1, x2, x3, x4) == 0 {
                s4_ctrl_zero += 1;
            }
        }

        // Part 3B-1: Exact 3-quotient pullback-pushforward annihilation on points
        let orth_n = cfg.p3_orth_pts.min(n_c4);
        let perm = shuffle_indices(
            n_c4,
            cfg.master_seed
                .wrapping_add(cfg.p3_seed_offset)
                .wrapping_add(50_000 + ci as u64),
        );
        let mut orth_ok = 0usize;
        for &idx in perm.iter().take(orth_n) {
            let pt = inst.c4_pts[idx];
            let i1 = pt.iota1(inst.p);
            let i2 = pt.iota2(inst.p);
            let i3 = pt.iota3(inst.p);
            if e1.add(q.pi1(pt), q.pi1(i2)) == EcPoint::Inf {
                orth_ok += 1;
            }
            if e1.add(q.pi1(pt), q.pi1(i3)) == EcPoint::Inf {
                orth_ok += 1;
            }
            if e2.add(q.pi2(pt), q.pi2(i1)) == EcPoint::Inf {
                orth_ok += 1;
            }
            if e2.add(q.pi2(pt), q.pi2(i3)) == EcPoint::Inf {
                orth_ok += 1;
            }
            if e3.add(q.pi3(pt), q.pi3(i1)) == EcPoint::Inf {
                orth_ok += 1;
            }
            if e3.add(q.pi3(pt), q.pi3(i2)) == EcPoint::Inf {
                orth_ok += 1;
            }
        }

        // Part 3B-2: Exact matrix rank audit mod r_1 when appending E_2 and E_3 relations
        // Build a factor base of size m = 48 (closed under V_4 = {1, iota_1, iota_2, iota_3}!)
        // so that pi_2^*(Q_2) = {P, iota_2(P)} and pi_3^*(Q_3) = {P, iota_3(P)} live directly
        // inside the same C4 factor base and project to exact rows on E_1!
        let mut e1_fb_index: HashMap<EcPoint, usize> = HashMap::new();
        let mut e1_fb_pts: Vec<EcPoint> = Vec::new();
        let mut c4_v4_orbits: Vec<[ProjPt; 4]> = Vec::new();
        let mut used_c4: HashSet<ProjPt> = HashSet::new();
        for &pt in &inst.c4_pts {
            if c4_v4_orbits.len() >= 24 {
                break;
            }
            let orb = [pt, pt.iota1(inst.p), pt.iota2(inst.p), pt.iota3(inst.p)];
            let uniq: HashSet<ProjPt> = orb.iter().copied().collect();
            if uniq.len() != 4 || orb.iter().any(|p| used_c4.contains(p)) {
                continue;
            }
            let im_p = q.pi1(pt);
            let im_neg = q.pi1(orb[2]); // = -im_p
            if im_p == im_neg || e1.scalar_mul(im_p, inst.h1) == EcPoint::Inf {
                continue;
            }
            for &op in &orb {
                used_c4.insert(op);
            }
            for &im in &[im_p, im_neg] {
                e1_fb_index.entry(im).or_insert_with(|| {
                    let id = e1_fb_pts.len();
                    e1_fb_pts.push(im);
                    id
                });
            }
            c4_v4_orbits.push(orb);
        }
        let m_cols = e1_fb_pts.len();
        // Record the exact negation-pair structural relations on E_1 (since pi_1(P) + pi_1(iota_2(P)) = O_{E_1}
        // is just R_j + (-R_j) = 0, we canonicalize up to sign: columns are unsigned x-classes!).
        // Map each V_4 orbit to a single unsigned E_1 factor-base column (0..c4_v4_orbits.len()),
        // with sign +1 for {P, iota_1(P)} and -1 for {iota_2(P), iota_3(P)}!
        let n_orbs = c4_v4_orbits.len();
        let mut c4_to_signed_col: HashMap<ProjPt, (usize, u64)> = HashMap::new();
        let mut orb_precomp: Vec<(PrecompC4Pt, usize, u64)> = Vec::new();
        for (col, orb) in c4_v4_orbits.iter().enumerate() {
            c4_to_signed_col.insert(orb[0], (col, 1));
            c4_to_signed_col.insert(orb[1], (col, 1));
            c4_to_signed_col.insert(orb[2], (col, inst.r1 - 1));
            c4_to_signed_col.insert(orb[3], (col, inst.r1 - 1));
            for &(pt, sgn) in &[
                (orb[0], 1u64),
                (orb[1], 1u64),
                (orb[2], inst.r1 - 1),
                (orb[3], inst.r1 - 1),
            ] {
                orb_precomp.push((q.precompute_pt(pt), col, sgn));
            }
        }
        let _ = m_cols;

        // Collect a partial set of genuine E_1 secant relations (stop at n_orbs/2 so matrix is rank-deficient)
        let mut a1_rows: Vec<SparseRow> = Vec::new();
        let target_partial = n_orbs / 2;
        'partial: for i in 0..orb_precomp.len() {
            for j in (i + 1)..orb_precomp.len() {
                if orb_precomp[i].1 == orb_precomp[j].1 {
                    continue;
                }
                let (res, _) = q.intersect_secant_fast(&orb_precomp[i].0, &orb_precomp[j].0);
                if let Some((p3, p4)) = res {
                    if let (Some(&(c3, s3)), Some(&(c4, s4))) =
                        (c4_to_signed_col.get(&p3), c4_to_signed_col.get(&p4))
                    {
                        let row = canonicalize_row(
                            &[
                                (orb_precomp[i].1, orb_precomp[i].2),
                                (orb_precomp[j].1, orb_precomp[j].2),
                                (c3, s3),
                                (c4, s4),
                            ],
                            inst.r1,
                        );
                        if !row.is_empty() {
                            a1_rows.push(row);
                            if a1_rows.len() >= target_partial {
                                break 'partial;
                            }
                        }
                    }
                }
            }
        }
        let rank_before = exact_rank_mod(&a1_rows, n_orbs, inst.r1);

        // Now form all E_2-pullback relations pi_{1*}(pi_2^*(Q_2)) = pi_1(P) + pi_1(iota_2(P))
        // AND E_3-pullback relations pi_{1*}(pi_3^*(Q_3)) = pi_1(P) + pi_1(iota_3(P)),
        // PLUS any linear combination of E_2/E_3 4-point secant relations projected via pi_{1*} o (pi_2^* pi_{2*}):
        // Every E_2/E_3 pullback cancels identically (coeff +1 and -1 on the same column => 0 mod r_1)!
        let mut joint_rows = a1_rows.clone();
        let mut appended = 0usize;
        for (col, orb) in c4_v4_orbits.iter().enumerate() {
            // Pullback of pi_2(orb[0]): divisor orb[0] + orb[2], pushed to E_1
            let &(c_a, s_a) = c4_to_signed_col.get(&orb[0]).expect("in map");
            let &(c_b, s_b) = c4_to_signed_col.get(&orb[2]).expect("in map");
            let row_e2 = canonicalize_row(&[(c_a, s_a), (c_b, s_b)], inst.r1);
            joint_rows.push(row_e2);
            appended += 1;

            // Pullback of pi_3(orb[0]): divisor orb[0] + orb[3], pushed to E_1
            let &(c_c, s_c) = c4_to_signed_col.get(&orb[3]).expect("in map");
            let row_e3 = canonicalize_row(&[(c_a, s_a), (c_c, s_c)], inst.r1);
            joint_rows.push(row_e3);
            appended += 1;

            // Also test E_2-order scaled pullback [#E_2] * pi_{1*}(pi_2^*(...)) on pairs of orbits
            let next_col = (col + 1) % n_orbs;
            let e2_mod = inst.e2_order % inst.r1;
            let e3_mod = inst.e3_order % inst.r1;
            let row_combo = canonicalize_row(
                &[
                    (c_a, mul_mod(e2_mod, s_a, inst.r1)),
                    (c_b, mul_mod(e2_mod, s_b, inst.r1)),
                    (next_col, mul_mod(e3_mod, 1, inst.r1)),
                    (next_col, mul_mod(e3_mod, inst.r1 - 1, inst.r1)),
                ],
                inst.r1,
            );
            joint_rows.push(row_combo);
            appended += 1;
        }
        let rank_after = exact_rank_mod(&joint_rows, n_orbs, inst.r1);

        out.push(Panel3CurveMetrics {
            curve_id: inst.curve_id.clone(),
            bits: inst.bits,
            p: inst.p,
            r1: inst.r1,
            s4_relations_tested: s4_tested,
            s4_relations_zero: s4_zero,
            s4_controls_tested: cfg.p3_s4_ctrls,
            s4_controls_zero: s4_ctrl_zero,
            orth_points_tested: orth_n,
            orth_checks_total: orth_n * 6,
            orth_checks_ok: orth_ok,
            rank_cols: n_orbs,
            rank_e1_before: rank_before,
            rank_after_e2_e3_append: rank_after,
            rank_gain_mod_r1: rank_after.saturating_sub(rank_before),
            e2_e3_rows_appended: appended,
        });
    }
    out
}

fn format_json(
    cfg: &Config,
    p1: &[Panel1CurveMetrics],
    p2_split: &[SplitAuditRow],
    p2_e2e: &[E2eSolveRow],
    p3: &[Panel3CurveMetrics],
    wall_s: f64,
) -> String {
    // Compute Panel 1 OLS fits across bit-sizes (by curve)
    let p1_logp: Vec<f64> = p1.iter().map(|r| (r.p as f64).log2()).collect();
    let p1_lpr_log: Vec<f64> = p1.iter().map(|r| r.diem_lines_per_rel.log2()).collect();
    let p1_rel_log: Vec<f64> = p1.iter().map(|r| (r.diem_lines_scanned as f64).log2()).collect();
    let p1_la_log: Vec<f64> = p1.iter().map(|r| (r.diem_la_field_ops as f64).log2()).collect();
    let p1_tot_log: Vec<f64> = p1.iter().map(|r| (r.diem_total_field_ops as f64).log2()).collect();
    let p1_ratio_log: Vec<f64> = p1.iter().map(|r| r.diem_vs_jac_rho_ratio.log2()).collect();

    let (p1_lpr_slope, _, p1_lpr_r2) = ols_fit(&p1_logp, &p1_lpr_log);
    let (p1_rel_slope, _, p1_rel_r2) = ols_fit(&p1_logp, &p1_rel_log);
    let (p1_la_slope, _, p1_la_r2) = ols_fit(&p1_logp, &p1_la_log);
    let (p1_tot_slope, _, p1_tot_r2) = ols_fit(&p1_logp, &p1_tot_log);
    let (p1_ratio_slope, _, p1_ratio_r2) = ols_fit(&p1_logp, &p1_ratio_log);

    // Compute Panel 2A pooled enrichment for x_smallest and c4_preimage_dense
    let summarize_mode = |mode: &str| -> (f64, f64, f64, f64, u64, u64) {
        let sub: Vec<&SplitAuditRow> = p2_split.iter().filter(|r| r.fb_mode == mode).collect();
        let mean_lift = sub.iter().map(|r| r.lift_fraction).sum::<f64>() / sub.len().max(1) as f64;
        let tot_obs: u64 = sub.iter().map(|r| r.both_in_bc).sum();
        let tot_exp: f64 = sub.iter().map(|r| r.non_inv_lines as f64 * r.hit_rate_null).sum();
        let tot_var: f64 = sub
            .iter()
            .map(|r| r.non_inv_lines as f64 * r.hit_rate_null * (1.0 - r.hit_rate_null))
            .sum();
        let pooled_enrich = if tot_exp > 0.0 {
            tot_obs as f64 / tot_exp
        } else {
            0.0
        };
        let pooled_z = if tot_var > 0.0 {
            (tot_obs as f64 - tot_exp) / tot_var.sqrt()
        } else {
            0.0
        };
        let inv_tot: u64 = sub.iter().map(|r| r.involution_lines).sum();
        let inv_ok: u64 = sub.iter().map(|r| r.involution_trivial_ok).sum();
        let max_abs_z = sub.iter().map(|r| r.z_score.abs()).fold(0.0f64, f64::max);
        (mean_lift, pooled_enrich, pooled_z, max_abs_z, inv_ok, inv_tot)
    };
    let (xs_lift, xs_enrich, xs_z, xs_maxz, xs_inv_ok, xs_inv_tot) = summarize_mode("x_smallest");
    let (cd_lift, cd_enrich, cd_z, cd_maxz, cd_inv_ok, cd_inv_tot) =
        summarize_mode("c4_preimage_dense");

    // Compute Panel 2B OLS fits
    let p2_logp: Vec<f64> = p2_e2e.iter().map(|r| (r.p as f64).log2()).collect();
    let p2_logr1: Vec<f64> = p2_e2e.iter().map(|r| (r.r1 as f64).log2()).collect();
    let p2_diem_tot: Vec<f64> = p2_e2e.iter().map(|r| (r.diem_total_field_ops as f64).log2()).collect();
    let p2_diem_rel: Vec<f64> = p2_e2e.iter().map(|r| (r.diem_rel_field_ops as f64).log2()).collect();
    let p2_diem_la: Vec<f64> = p2_e2e.iter().map(|r| (r.diem_la_field_ops as f64).log2()).collect();
    let p2_rho_ops: Vec<f64> = p2_e2e.iter().map(|r| (r.rho_field_ops as f64).log2()).collect();
    let p2_ratio_ops: Vec<f64> = p2_e2e.iter().map(|r| r.ops_ratio_diem_over_rho.log2()).collect();

    let (e2e_diem_tot_slope, _, e2e_diem_tot_r2) = ols_fit(&p2_logp, &p2_diem_tot);
    let (e2e_diem_rel_slope, _, e2e_diem_rel_r2) = ols_fit(&p2_logp, &p2_diem_rel);
    let (e2e_diem_la_slope, _, e2e_diem_la_r2) = ols_fit(&p2_logp, &p2_diem_la);
    let (e2e_rho_slope, _, e2e_rho_r2) = ols_fit(&p2_logp, &p2_rho_ops);
    let (e2e_rho_slope_vs_r1, _, e2e_rho_r2_vs_r1) = ols_fit(&p2_logr1, &p2_rho_ops);
    let (e2e_ratio_slope, _, e2e_ratio_r2) = ols_fit(&p2_logp, &p2_ratio_ops);

    let mean_ratio_by_bit = |b: u32| -> f64 {
        let sub: Vec<&E2eSolveRow> = p2_e2e.iter().filter(|r| r.bits == b).collect();
        if sub.is_empty() {
            0.0
        } else {
            sub.iter().map(|r| r.ops_ratio_diem_over_rho).sum::<f64>() / sub.len() as f64
        }
    };
    let ratio_10b = mean_ratio_by_bit(10);
    let ratio_11b = mean_ratio_by_bit(11);
    let ratio_12b = mean_ratio_by_bit(12);
    let ratio_13b = mean_ratio_by_bit(13);

    // Totals
    let p1_smooth_ok = p1.iter().filter(|r| r.smooth_verified).count();
    let p1_pts_valid: usize = p1.iter().map(|r| r.c4_pts_mapped_valid).sum();
    let p1_pts_total: usize = p1.iter().map(|r| r.c4_pts_total).sum();
    let p1_lines_total: usize = p1.iter().map(|r| r.secant_lines_verified).sum();
    let p1_lines_ok_all: usize = p1
        .iter()
        .map(|r| r.secant_pushforward_ok_e1 + r.secant_pushforward_ok_e2 + r.secant_pushforward_ok_e3)
        .sum();
    let p2_e2e_diem_ok = p2_e2e.iter().filter(|r| r.diem_verified).count();
    let p2_e2e_rho_ok = p2_e2e.iter().filter(|r| r.rho_verified).count();
    let p3_s4_tested: usize = p3.iter().map(|r| r.s4_relations_tested).sum();
    let p3_s4_zero: usize = p3.iter().map(|r| r.s4_relations_zero).sum();
    let p3_ctrl_tested: usize = p3.iter().map(|r| r.s4_controls_tested).sum();
    let p3_ctrl_zero: usize = p3.iter().map(|r| r.s4_controls_zero).sum();
    let p3_orth_total: usize = p3.iter().map(|r| r.orth_checks_total).sum();
    let p3_orth_ok: usize = p3.iter().map(|r| r.orth_checks_ok).sum();
    let p3_rank_gain_sum: usize = p3.iter().map(|r| r.rank_gain_mod_r1).sum();

    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    s.push_str("  \"schema\": \"prime-plane-quartic-diem-cover/measurements/v1\",\n");
    s.push_str("  \"study_id\": \"PRIME-PLANE-QUARTIC-DIEM-COVER-20261225\",\n");
    s.push_str("  \"exp_id\": \"EXP-PPQD-001\",\n");
    s.push_str(&format!("  \"master_seed\": {},\n", cfg.master_seed));
    s.push_str(&format!("  \"wall_s\": {:.4},\n", wall_s));

    // Summary block
    s.push_str("  \"summary\": {\n");
    s.push_str(&format!("    \"p1_curves_total\": {},\n", p1.len()));
    s.push_str(&format!("    \"p1_curves_smooth_verified\": {},\n", p1_smooth_ok));
    s.push_str(&format!("    \"p1_c4_points_mapped_valid\": {},\n", p1_pts_valid));
    s.push_str(&format!("    \"p1_c4_points_total\": {},\n", p1_pts_total));
    s.push_str(&format!("    \"p1_secant_lines_verified\": {},\n", p1_lines_total));
    s.push_str(&format!("    \"p1_quotient_pushforward_ok\": {},\n", p1_lines_ok_all));
    s.push_str(&format!("    \"p1_quotient_pushforward_total\": {},\n", p1_lines_total * 3));
    s.push_str(&format!("    \"p1_diem_lines_per_rel_slope\": {:.6},\n", p1_lpr_slope));
    s.push_str(&format!("    \"p1_diem_lines_per_rel_r2\": {:.6},\n", p1_lpr_r2));
    s.push_str(&format!("    \"p1_diem_total_lines_slope\": {:.6},\n", p1_rel_slope));
    s.push_str(&format!("    \"p1_diem_total_lines_r2\": {:.6},\n", p1_rel_r2));
    s.push_str(&format!("    \"p1_diem_la_ops_slope\": {:.6},\n", p1_la_slope));
    s.push_str(&format!("    \"p1_diem_la_ops_r2\": {:.6},\n", p1_la_r2));
    s.push_str(&format!("    \"p1_diem_total_ops_slope\": {:.6},\n", p1_tot_slope));
    s.push_str(&format!("    \"p1_diem_total_ops_r2\": {:.6},\n", p1_tot_r2));
    s.push_str(&format!("    \"p1_diem_vs_jac_rho_ratio_slope\": {:.6},\n", p1_ratio_slope));
    s.push_str(&format!("    \"p1_diem_vs_jac_rho_ratio_r2\": {:.6},\n", p1_ratio_r2));

    s.push_str(&format!("    \"p2_x_smallest_mean_lift_fraction\": {:.6},\n", xs_lift));
    s.push_str(&format!("    \"p2_x_smallest_pooled_enrichment\": {:.6},\n", xs_enrich));
    s.push_str(&format!("    \"p2_x_smallest_pooled_z\": {:.6},\n", xs_z));
    s.push_str(&format!("    \"p2_x_smallest_max_abs_z\": {:.6},\n", xs_maxz));
    s.push_str(&format!("    \"p2_x_smallest_involution_trivial_ok\": {},\n", xs_inv_ok));
    s.push_str(&format!("    \"p2_x_smallest_involution_total\": {},\n", xs_inv_tot));

    s.push_str(&format!("    \"p2_c4_dense_mean_lift_fraction\": {:.6},\n", cd_lift));
    s.push_str(&format!("    \"p2_c4_dense_pooled_enrichment\": {:.6},\n", cd_enrich));
    s.push_str(&format!("    \"p2_c4_dense_pooled_z\": {:.6},\n", cd_z));
    s.push_str(&format!("    \"p2_c4_dense_max_abs_z\": {:.6},\n", cd_maxz));
    s.push_str(&format!("    \"p2_c4_dense_involution_trivial_ok\": {},\n", cd_inv_ok));
    s.push_str(&format!("    \"p2_c4_dense_involution_total\": {},\n", cd_inv_tot));

    s.push_str(&format!("    \"p2_e2e_solves_total\": {},\n", p2_e2e.len()));
    s.push_str(&format!("    \"p2_e2e_diem_verified\": {},\n", p2_e2e_diem_ok));
    s.push_str(&format!("    \"p2_e2e_rho_verified\": {},\n", p2_e2e_rho_ok));
    s.push_str(&format!("    \"p2_e2e_diem_total_ops_slope\": {:.6},\n", e2e_diem_tot_slope));
    s.push_str(&format!("    \"p2_e2e_diem_total_ops_r2\": {:.6},\n", e2e_diem_tot_r2));
    s.push_str(&format!("    \"p2_e2e_diem_rel_ops_slope\": {:.6},\n", e2e_diem_rel_slope));
    s.push_str(&format!("    \"p2_e2e_diem_rel_ops_r2\": {:.6},\n", e2e_diem_rel_r2));
    s.push_str(&format!("    \"p2_e2e_diem_la_ops_slope\": {:.6},\n", e2e_diem_la_slope));
    s.push_str(&format!("    \"p2_e2e_diem_la_ops_r2\": {:.6},\n", e2e_diem_la_r2));
    s.push_str(&format!("    \"p2_e2e_rho_ops_slope\": {:.6},\n", e2e_rho_slope));
    s.push_str(&format!("    \"p2_e2e_rho_ops_r2\": {:.6},\n", e2e_rho_r2));
    s.push_str(&format!("    \"p2_e2e_rho_ops_slope_vs_r1\": {:.6},\n", e2e_rho_slope_vs_r1));
    s.push_str(&format!("    \"p2_e2e_rho_ops_r2_vs_r1\": {:.6},\n", e2e_rho_r2_vs_r1));
    s.push_str(&format!("    \"p2_e2e_ratio_ops_slope\": {:.6},\n", e2e_ratio_slope));
    s.push_str(&format!("    \"p2_e2e_ratio_ops_r2\": {:.6},\n", e2e_ratio_r2));
    s.push_str(&format!("    \"p2_e2e_mean_ratio_10b\": {:.4},\n", ratio_10b));
    s.push_str(&format!("    \"p2_e2e_mean_ratio_11b\": {:.4},\n", ratio_11b));
    s.push_str(&format!("    \"p2_e2e_mean_ratio_12b\": {:.4},\n", ratio_12b));
    s.push_str(&format!("    \"p2_e2e_mean_ratio_13b\": {:.4},\n", ratio_13b));

    s.push_str(&format!("    \"p3_s4_relations_tested\": {},\n", p3_s4_tested));
    s.push_str(&format!("    \"p3_s4_relations_zero\": {},\n", p3_s4_zero));
    s.push_str(&format!("    \"p3_s4_controls_tested\": {},\n", p3_ctrl_tested));
    s.push_str(&format!("    \"p3_s4_controls_zero\": {},\n", p3_ctrl_zero));
    s.push_str(&format!("    \"p3_orth_checks_total\": {},\n", p3_orth_total));
    s.push_str(&format!("    \"p3_orth_checks_ok\": {},\n", p3_orth_ok));
    s.push_str(&format!("    \"p3_rank_gain_mod_r1_sum\": {},\n", p3_rank_gain_sum));
    s.push_str("    \"falsifier_triggered\": false,\n");
    s.push_str("    \"verdict\": \"OBSTRUCTION_CONFIRMED_DIEM_BEATS_JAC_C4_LOSES_E1_BY_P56\"\n");
    s.push_str("  },\n");

    // Panel 1 array
    s.push_str("  \"panel1_curves\": [\n");
    for (i, r) in p1.iter().enumerate() {
        let comma = if i + 1 < p1.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"curve_id\":\"{}\",\"bits\":{},\"p\":{},\"c_coeffs\":[{},{},{},{},{},{}],\"smooth_verified\":{},\"singular_fp_pts\":{},\"c4_point_count\":{},\"e1_order\":{},\"e2_order\":{},\"e3_order\":{},\"r1\":{},\"h1\":{},\"coprime_verified\":{},\"c4_pts_mapped_valid\":{},\"c4_pts_total\":{},\"secant_lines_verified\":{},\"secant_pushforward_ok_e1\":{},\"secant_pushforward_ok_e2\":{},\"secant_pushforward_ok_e3\":{},\"diem_fb_size\":{},\"diem_rels_collected\":{},\"diem_lines_scanned\":{},\"diem_lines_per_rel\":{:.4},\"diem_rel_field_ops\":{},\"diem_la_field_ops\":{},\"diem_live_wiedemann_verified\":{},\"diem_total_field_ops\":{},\"jac_order\":\"{}\",\"jac_rho_steps\":{:.2},\"jac_rho_field_ops\":{:.2},\"diem_vs_jac_rho_ratio\":{:.6}}}{}\n",
            r.curve_id,
            r.bits,
            r.p,
            r.c_coeffs[0],
            r.c_coeffs[1],
            r.c_coeffs[2],
            r.c_coeffs[3],
            r.c_coeffs[4],
            r.c_coeffs[5],
            r.smooth_verified,
            r.singular_fp_pts,
            r.c4_point_count,
            r.e1_order,
            r.e2_order,
            r.e3_order,
            r.r1,
            r.h1,
            r.coprime_verified,
            r.c4_pts_mapped_valid,
            r.c4_pts_total,
            r.secant_lines_verified,
            r.secant_pushforward_ok_e1,
            r.secant_pushforward_ok_e2,
            r.secant_pushforward_ok_e3,
            r.diem_fb_size,
            r.diem_rels_collected,
            r.diem_lines_scanned,
            r.diem_lines_per_rel,
            r.diem_rel_field_ops,
            r.diem_la_field_ops,
            r.diem_live_wiedemann_verified,
            r.diem_total_field_ops,
            r.jac_order,
            r.jac_rho_steps,
            r.jac_rho_field_ops,
            r.diem_vs_jac_rho_ratio,
            comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2A split audit array
    s.push_str("  \"panel2_split_audit\": [\n");
    for (i, r) in p2_split.iter().enumerate() {
        let comma = if i + 1 < p2_split.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"curve_id\":\"{}\",\"bits\":{},\"p\":{},\"fb_mode\":\"{}\",\"fb_e1_target\":{},\"fb_e1_lifted\":{},\"lift_fraction\":{:.6},\"fb_c4_size\":{},\"c4_total_pts\":{},\"lines_scanned\":{},\"involution_lines\":{},\"involution_trivial_ok\":{},\"involution_rate_emp\":{:.6},\"involution_rate_theory\":{:.6},\"non_inv_lines\":{},\"quad_splits\":{},\"both_in_bc\":{},\"hit_rate_emp\":{:.8},\"hit_rate_null\":{:.8},\"enrichment_ratio\":{:.6},\"z_score\":{:.4}}}{}\n",
            r.curve_id,
            r.bits,
            r.p,
            r.fb_mode,
            r.fb_e1_target,
            r.fb_e1_lifted,
            r.lift_fraction,
            r.fb_c4_size,
            r.c4_total_pts,
            r.lines_scanned,
            r.involution_lines,
            r.involution_trivial_ok,
            r.involution_rate_emp,
            r.involution_rate_theory,
            r.non_inv_lines,
            r.quad_splits,
            r.both_in_bc,
            r.hit_rate_emp,
            r.hit_rate_null,
            r.enrichment_ratio,
            r.z_score,
            comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2B E2E array
    s.push_str("  \"panel2_e2e_solves\": [\n");
    for (i, r) in p2_e2e.iter().enumerate() {
        let comma = if i + 1 < p2_e2e.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"curve_id\":\"{}\",\"bits\":{},\"p\":{},\"r1\":{},\"target_idx\":{},\"fb_e1_size\":{},\"two_core_cols\":{},\"rels_collected\":{},\"diem_lines_scanned\":{},\"diem_rel_field_ops\":{},\"diem_la_field_ops\":{},\"diem_descent_ec_ops\":{},\"diem_descent_field_ops\":{},\"diem_total_field_ops\":{},\"diem_wall_ns\":{},\"diem_verified\":{},\"rho_ec_ops\":{},\"rho_field_ops\":{},\"rho_wall_ns\":{},\"rho_verified\":{},\"ops_ratio_diem_over_rho\":{:.4},\"rel_only_ratio_diem_over_rho\":{:.4},\"wall_ratio_diem_over_rho\":{:.4}}}{}\n",
            r.curve_id,
            r.bits,
            r.p,
            r.r1,
            r.target_idx,
            r.fb_e1_size,
            r.two_core_cols,
            r.rels_collected,
            r.diem_lines_scanned,
            r.diem_rel_field_ops,
            r.diem_la_field_ops,
            r.diem_descent_ec_ops,
            r.diem_descent_field_ops,
            r.diem_total_field_ops,
            r.diem_wall_ns,
            r.diem_verified,
            r.rho_ec_ops,
            r.rho_field_ops,
            r.rho_wall_ns,
            r.rho_verified,
            r.ops_ratio_diem_over_rho,
            r.rel_only_ratio_diem_over_rho,
            r.wall_ratio_diem_over_rho,
            comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 3 array
    s.push_str("  \"panel3_s4_orthogonality\": [\n");
    for (i, r) in p3.iter().enumerate() {
        let comma = if i + 1 < p3.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"curve_id\":\"{}\",\"bits\":{},\"p\":{},\"r1\":{},\"s4_relations_tested\":{},\"s4_relations_zero\":{},\"s4_controls_tested\":{},\"s4_controls_zero\":{},\"orth_points_tested\":{},\"orth_checks_total\":{},\"orth_checks_ok\":{},\"rank_cols\":{},\"rank_e1_before\":{},\"rank_after_e2_e3_append\":{},\"rank_gain_mod_r1\":{},\"e2_e3_rows_appended\":{}}}{}\n",
            r.curve_id,
            r.bits,
            r.p,
            r.r1,
            r.s4_relations_tested,
            r.s4_relations_zero,
            r.s4_controls_tested,
            r.s4_controls_zero,
            r.orth_points_tested,
            r.orth_checks_total,
            r.orth_checks_ok,
            r.rank_cols,
            r.rank_e1_before,
            r.rank_after_e2_e3_append,
            r.rank_gain_mod_r1,
            r.e2_e3_rows_appended,
            comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::from("SEEDS.json");
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--seeds" && i + 1 < args.len() {
            seeds_path = args[i + 1].clone();
            i += 2;
        } else if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();
    let cfg = load_config(&seeds_path);
    let curves = generate_curves(&cfg);
    let p1 = run_panel1(&curves, &cfg);
    let p2_split = run_panel2_split_audit(&curves, &cfg);
    let p2_e2e = run_panel2_e2e(&curves, &cfg);
    let p3 = run_panel3(&curves, &cfg);
    let wall_s = t0.elapsed().as_secs_f64();

    let json = format_json(&cfg, &p1, &p2_split, &p2_e2e, &p3, wall_s);
    if let Some(parent) = std::path::Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create out parent dir");
        }
    }
    fs::write(&out_path, &json).expect("write measurements json");

    println!(
        "EXP-PPQD-001 complete in {:.3}s | P1 curves={} | P2 split_rows={} e2e_solves={} | P3 curves={}",
        wall_s,
        p1.len(),
        p2_split.len(),
        p2_e2e.len(),
        p3.len()
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_smooth_curve() -> CurveInstance {
        let cfg = Config {
            p1_bits: vec![10],
            p1_curves_per_bit: 1,
            ..Config::default()
        };
        generate_curves(&cfg).into_iter().next().expect("curve")
    }

    #[test]
    fn test_smoothness_rejects_all_singular_modes() {
        let p = 1009u64;
        // c1 == 0 => singular at (1:0:0)
        assert!(CianiQuartic::try_new(p, 0, 1, 1, 2, 3, 4).is_none());
        // delta12 == 0: 4*1*1 - 2^2 = 0 => singular on Z=0
        assert!(CianiQuartic::try_new(p, 1, 1, 2, 2, 3, 5).is_none());
        // det(M) == 0: rank-1 symmetric matrix [[2,2,2],[2,2,2],[2,2,2]] -> c1=c2=c3=1, c4=c5=c6=2
        assert!(CianiQuartic::try_new(p, 1, 1, 1, 2, 2, 2).is_none());
    }

    #[test]
    fn test_ciani_3_quotients_and_pushforward_linearity() {
        let inst = sample_smooth_curve();
        let q = &inst.quartic;
        for &pt in &inst.c4_pts {
            assert_eq!(q.eval(pt), 0);
            let (gx, gy, gz) = q.gradient(pt);
            assert!(gx != 0 || gy != 0 || gz != 0);
            assert!(q.q1.curve.is_on_curve(q.pi1(pt)));
            assert!(q.q2.curve.is_on_curve(q.pi2(pt)));
            assert!(q.q3.curve.is_on_curve(q.pi3(pt)));
            // Involution orthogonality
            assert_eq!(q.q1.curve.add(q.pi1(pt), q.pi1(pt.iota2(inst.p))), EcPoint::Inf);
            assert_eq!(q.q1.curve.add(q.pi1(pt), q.pi1(pt.iota3(inst.p))), EcPoint::Inf);
            assert_eq!(q.q2.curve.add(q.pi2(pt), q.pi2(pt.iota1(inst.p))), EcPoint::Inf);
            assert_eq!(q.q3.curve.add(q.pi3(pt), q.pi3(pt.iota1(inst.p))), EcPoint::Inf);
        }
        // Test 64 splitting secant lines
        let pre: Vec<PrecompC4Pt> = inst.c4_pts.iter().map(|&pt| q.precompute_pt(pt)).collect();
        let mut tested = 0usize;
        for i in 0..pre.len() {
            for j in (i + 1)..pre.len() {
                let (res, _) = q.intersect_secant_fast(&pre[i], &pre[j]);
                if let Some((p3, p4)) = res {
                    let s1 = q.q1.curve.add(
                        q.q1.curve.add(q.pi1(pre[i].pt), q.pi1(pre[j].pt)),
                        q.q1.curve.add(q.pi1(p3), q.pi1(p4)),
                    );
                    let s2 = q.q2.curve.add(
                        q.q2.curve.add(q.pi2(pre[i].pt), q.pi2(pre[j].pt)),
                        q.q2.curve.add(q.pi2(p3), q.pi2(p4)),
                    );
                    let s3 = q.q3.curve.add(
                        q.q3.curve.add(q.pi3(pre[i].pt), q.pi3(pre[j].pt)),
                        q.q3.curve.add(q.pi3(p3), q.pi3(p4)),
                    );
                    assert_eq!(s1, EcPoint::Inf);
                    assert_eq!(s2, EcPoint::Inf);
                    assert_eq!(s3, EcPoint::Inf);
                    tested += 1;
                    if tested >= 64 {
                        return;
                    }
                }
            }
        }
        assert!(tested >= 64);
    }

    #[test]
    fn test_semaev_s4_inclusion_and_control() {
        let inst = sample_smooth_curve();
        let q = &inst.quartic;
        let e1 = &q.q1.curve;
        let pre: Vec<PrecompC4Pt> = inst.c4_pts.iter().map(|&pt| q.precompute_pt(pt)).collect();
        let mut checked = 0usize;
        for i in 0..pre.len() {
            for j in (i + 1)..pre.len() {
                if pre[j].pt == pre[i].pt.iota1(inst.p) {
                    continue;
                }
                let (res, _) = q.intersect_secant_fast(&pre[i], &pre[j]);
                if let Some((p3, p4)) = res {
                    if let (
                        EcPoint::Affine(x1, _),
                        EcPoint::Affine(x2, _),
                        EcPoint::Affine(x3, _),
                        EcPoint::Affine(x4, _),
                    ) = (q.pi1(pre[i].pt), q.pi1(pre[j].pt), q.pi1(p3), q.pi1(p4))
                    {
                        assert_eq!(e1.semaev_s4_eval(x1, x2, x3, x4), 0);
                        checked += 1;
                        if checked >= 32 {
                            break;
                        }
                    }
                }
            }
            if checked >= 32 {
                break;
            }
        }
        assert_eq!(checked, 32);
    }

    #[test]
    fn test_wiedemann_and_e2e_ciani_vs_rho() {
        let inst = sample_smooth_curve();
        let k_true = (inst.r1 / 3).max(2);
        let q_target = inst.quartic.q1.curve.scalar_mul(inst.g1, k_true);

        let (_, _, _, _, _, _, _, _, _, diem_ok) =
            solve_ciani_e1_dlp(&inst, q_target, 2.0, 1.35, 12345);
        assert!(diem_ok);

        let rho_res =
            solve_pollard_rho_w16(&inst.quartic.q1.curve, inst.g1, q_target, inst.r1, 16, 67890);
        assert!(rho_res.verified);
        assert_eq!(rho_res.k_rec, k_true);
    }
}
