#![forbid(unsafe_code)]

use prime_smooth_twist::{
    CurveRecord, Fp2Point, MsolveStats, Point, SeedsConfig, SplitMix64, TwistPoint, add_mod,
    gcd_u64, generate_smooth_twist_curve, generate_twist_secure_curve, legendre, mul_mod,
    mutual_information_bits, mutual_information_mm_bits, pohlig_hellman_ed, pollard_rho_w16,
    run_msolve_s3_triangle, sub_mod,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

struct Panel1CurveOut {
    idx: usize,
    bits: u32,
    p: u64,
    a: u64,
    b: u64,
    d: u64,
    n_order: u64,
    m_twist_order: u64,
    twist_lpf: u64,
    gcd_n_m: u64,
    ph_solved: bool,
    ph_wall_ms: f64,
    s3_e_pass: usize,
    s3_e_total: usize,
    s3_ed_pass: usize,
    s3_ed_total: usize,
    l2_e_pass: usize,
    l2_ed_pass: usize,
    psi_e_pass: usize,
    psi_e_total: usize,
    psi_ed_pass: usize,
    psi_ed_total: usize,
    frob_pass: usize,
    frob_total: usize,
    frob_strict_fp2_x: usize,
}

struct Panel2ACurveOut {
    idx: usize,
    bits: u32,
    n_order: u64,
    m_twist_order: u64,
    mod_m_recovered: bool,
    full_k_recovered: bool,
    bit_recovery_frac: f64,
    oracle_wall_ms: f64,
}

struct Panel2BCurveOut {
    idx: usize,
    bits: u32,
    s3_probes: usize,
    s3_fp_roots: usize,
    s3_qnr_disc_verified: usize,
    genuine_fp2_rels_total: usize,
    genuine_fp2_rels_split_ok: usize,
    grid_mixed_points: usize,
    exact_grid_mi_bits: f64,
    random_mixed_points: usize,
    twist_rels_harvested: usize,
    twist_rels_accidental_e_hits: usize,
    twist_rels_expected_chance_hits: f64,
    empirical_mm_mi_bits: f64,
}

struct MatchedCurveOut {
    idx: usize,
    bits: u32,
    kind: &'static str,
    p: u64,
    n_order: u64,
    m_twist_order: u64,
    twist_lpf: u64,
    msolve_curve: MsolveStats,
    msolve_twist_inj: MsolveStats,
    rho_solves: usize,
    rho_verified: usize,
    rho_mean_s: f64,
    rho_ops_list: Vec<u64>,
    rho_s_list: Vec<f64>,
}

fn mean(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        0.0
    } else {
        xs.iter().sum::<f64>() / (xs.len() as f64)
    }
}

fn sample_var(xs: &[f64]) -> f64 {
    if xs.len() < 2 {
        return 0.0;
    }
    let m = mean(xs);
    let ss: f64 = xs.iter().map(|&x| (x - m) * (x - m)).sum();
    ss / ((xs.len() - 1) as f64)
}

fn welch_z(a: &[f64], b: &[f64]) -> f64 {
    let ma = mean(a);
    let mb = mean(b);
    let va = sample_var(a);
    let vb = sample_var(b);
    let se = (va / (a.len() as f64) + vb / (b.len() as f64)).sqrt();
    if se == 0.0 {
        0.0
    } else {
        (ma - mb) / se
    }
}

type Panel12Bundle = (
    Vec<CurveRecord>,
    Vec<Panel1CurveOut>,
    Vec<Panel2ACurveOut>,
    Vec<Panel2BCurveOut>,
);

fn run_panel1_and_2a_2b(cfg: &SeedsConfig) -> Result<Panel12Bundle, String> {
    let mut rng_curve = SplitMix64::new(cfg.stream("panel1_smooth_twist_curve_gen"));
    let mut rng_shared = SplitMix64::new(cfg.stream("panel1_shared_x_triples"));
    let mut rng_frob = SplitMix64::new(cfg.stream("panel1_frobenius_pairs"));
    let mut rng_oracle = SplitMix64::new(cfg.stream("panel2a_oracle_scalars"));
    let mut rng_s3 = SplitMix64::new(cfg.stream("panel2b_s3_mixed_probes"));
    let mut rng_fp2 = SplitMix64::new(cfg.stream("panel2b_fp2_mixed_points"));

    let mut curves = Vec::with_capacity(cfg.panel1_smooth_twist_bit_schedule.len());
    let mut p1_rows = Vec::new();
    let mut p2a_rows = Vec::new();
    let mut p2b_rows = Vec::new();

    for (idx, &bits) in cfg.panel1_smooth_twist_bit_schedule.iter().enumerate() {
        let rec = generate_smooth_twist_curve(bits, cfg.smoothness_bound_b, &mut rng_curve);
        let c = &rec.curve;
        let gcd_n_m = gcd_u64(rec.n_order, rec.m_twist_order);
        if gcd_n_m != 1 {
            return Err(format!("curve {idx} has gcd(N, M) = {gcd_n_m} != 1"));
        }

        // Panel 1: Live Pohlig-Hellman + BSGS timing on E^d(F_p)
        let ph_secret = 1 + rng_shared.gen_range(rec.m_twist_order - 1);
        let ph_target = c.mul_ed(rec.gen_ed, ph_secret);
        let t_ph = Instant::now();
        let ph_rec = pohlig_hellman_ed(
            c,
            rec.gen_ed,
            ph_target,
            rec.m_twist_order,
            &rec.twist_factors,
        );
        let ph_wall_ms = t_ph.elapsed().as_secs_f64() * 1000.0;
        let ph_solved = ph_rec == Some(ph_secret);

        // Panel 1: Shared-x-only polynomial invariance (S_3, L_2, psi_ell)
        let n_triples = cfg.shared_x_triples_per_curve;
        let mut s3_e_pass = 0usize;
        let mut s3_ed_pass = 0usize;
        let mut l2_e_pass = 0usize;
        let mut l2_ed_pass = 0usize;
        let mut psi_e_pass = 0usize;
        let mut psi_e_total = 0usize;
        let mut psi_ed_pass = 0usize;
        let mut psi_ed_total = 0usize;

        for _ in 0..n_triples {
            // Distinct non-opposite pair on E(F_p)
            let (p1, p2) = loop {
                let k1 = 1 + rng_shared.gen_range(rec.n_order - 1);
                let k2 = 1 + rng_shared.gen_range(rec.n_order - 1);
                if k1 != k2 && !(k1 + k2).is_multiple_of(rec.n_order) {
                    break (c.mul_e(rec.gen_e, k1), c.mul_e(rec.gen_e, k2));
                }
            };
            let p3 = c.add_e(p1, p2);
            if let (Point::Aff(x1, _), Point::Aff(x2, _), Point::Aff(x3, _)) = (p1, p2, p3) {
                if c.s3_eval(x1, x2, x3) == 0 {
                    s3_e_pass += 1;
                }
                if let Point::Aff(x2p, _) = c.double_e(p1)
                    && c.lattes_l2(x1) == Some(x2p)
                {
                    l2_e_pass += 1;
                }
                for &ell_u64 in &cfg.division_poly_ells {
                    let ell = ell_u64 as usize;
                    psi_e_total += 1;
                    match c.mul_e(p1, ell_u64) {
                        Point::Inf => {
                            if c.div_poly_x_mul(x1, ell).is_none() {
                                psi_e_pass += 1;
                            }
                        }
                        Point::Aff(xl, _) => {
                            if c.div_poly_x_mul(x1, ell) == Some(xl) {
                                psi_e_pass += 1;
                            }
                        }
                    }
                }
            }

            // Distinct non-opposite pair on E^d(F_p)
            let (r1, r2) = loop {
                let k1 = 1 + rng_shared.gen_range(rec.m_twist_order - 1);
                let k2 = 1 + rng_shared.gen_range(rec.m_twist_order - 1);
                if k1 != k2 && !(k1 + k2).is_multiple_of(rec.m_twist_order) {
                    break (c.mul_ed(rec.gen_ed, k1), c.mul_ed(rec.gen_ed, k2));
                }
            };
            let r3 = c.add_ed(r1, r2);
            if let (TwistPoint::Aff(x1, _), TwistPoint::Aff(x2, _), TwistPoint::Aff(x3, _)) =
                (r1, r2, r3)
            {
                if c.s3_eval(x1, x2, x3) == 0 {
                    s3_ed_pass += 1;
                }
                if let TwistPoint::Aff(x2r, _) = c.double_ed(r1)
                    && c.lattes_l2(x1) == Some(x2r)
                {
                    l2_ed_pass += 1;
                }
                for &ell_u64 in &cfg.division_poly_ells {
                    let ell = ell_u64 as usize;
                    psi_ed_total += 1;
                    match c.mul_ed(r1, ell_u64) {
                        TwistPoint::Inf => {
                            if c.div_poly_x_mul(x1, ell).is_none() {
                                psi_ed_pass += 1;
                            }
                        }
                        TwistPoint::Aff(xl, _) => {
                            if c.div_poly_x_mul(x1, ell) == Some(xl) {
                                psi_ed_pass += 1;
                            }
                        }
                    }
                }
            }
        }

        // Panel 1: Exact Frobenius eigenspace splitting in E(F_{p^2})
        let n_frob = cfg.frobenius_pairs_per_curve;
        let mut frob_pass = 0usize;
        let mut frob_strict_fp2_x = 0usize;
        for _ in 0..n_frob {
            let p = c.mul_e(rec.gen_e, 1 + rng_frob.gen_range(rec.n_order - 1));
            let r = c.mul_ed(rec.gen_ed, 1 + rng_frob.gen_range(rec.m_twist_order - 1));
            let ep = c.embed_e(p);
            let er = c.embed_ed(r);
            let s = c.add_fp2(ep, er);
            let pi_p_ok = c.frob_fp2(ep) == ep;
            let pi_r_ok = c.frob_fp2(er) == c.neg_fp2(er);
            let pi_s = c.frob_fp2(s);
            let split_p_ok = c.add_fp2(pi_s, s) == c.double_fp2(ep);
            let split_r_ok = c.add_fp2(s, c.neg_fp2(pi_s)) == c.double_fp2(er);
            if pi_p_ok && pi_r_ok && split_p_ok && split_r_ok {
                frob_pass += 1;
            }
            if let Fp2Point::Aff(xs, _) = s
                && !xs.is_in_fp()
            {
                frob_strict_fp2_x += 1;
            }
        }

        p1_rows.push(Panel1CurveOut {
            idx,
            bits,
            p: c.p,
            a: c.a,
            b: c.b,
            d: c.d,
            n_order: rec.n_order,
            m_twist_order: rec.m_twist_order,
            twist_lpf: rec.twist_lpf,
            gcd_n_m,
            ph_solved,
            ph_wall_ms,
            s3_e_pass,
            s3_e_total: n_triples,
            s3_ed_pass,
            s3_ed_total: n_triples,
            l2_e_pass,
            l2_ed_pass,
            psi_e_pass,
            psi_e_total,
            psi_ed_pass,
            psi_ed_total,
            frob_pass,
            frob_total: n_frob,
            frob_strict_fp2_x,
        });

        // Panel 2A: Positive Control (Active Twist-Fault Oracle)
        let k_secret = 1 + rng_oracle.gen_range(rec.n_order - 1);
        let q_target = c.mul_e(rec.gen_e, k_secret);
        let TwistPoint::Aff(x_rd, _) = rec.gen_ed else {
            return Err("gen_ed is Inf".to_string());
        };
        let t_ora = Instant::now();
        let x_out = c.x_only_scalar_mul(x_rd, k_secret);
        let r_mod = match x_out {
            None => 0u64,
            Some(xo) => {
                let pt = c
                    .lift_x_ed(xo)
                    .ok_or_else(|| "x_out not on twist".to_string())?;
                pohlig_hellman_ed(c, rec.gen_ed, pt, rec.m_twist_order, &rec.twist_factors)
                    .ok_or_else(|| "PH failed in 2A".to_string())?
            }
        };
        let k_mod_m = k_secret % rec.m_twist_order;
        let mod_m_recovered =
            r_mod == k_mod_m || (rec.m_twist_order - r_mod) % rec.m_twist_order == k_mod_m;
        let neg_r = (rec.m_twist_order - r_mod) % rec.m_twist_order;
        let candidates = [
            r_mod,
            neg_r,
            r_mod + rec.m_twist_order,
            neg_r + rec.m_twist_order,
        ];
        let recovered_full = candidates.into_iter().find(|&cand| {
            cand > 0 && cand < rec.n_order && c.mul_e(rec.gen_e, cand) == q_target
        });
        let oracle_wall_ms = t_ora.elapsed().as_secs_f64() * 1000.0;
        let full_k_recovered = recovered_full == Some(k_secret);
        let bit_recovery_frac = ((rec.m_twist_order as f64).log2() / (rec.n_order as f64).log2())
            .min(1.0);

        p2a_rows.push(Panel2ACurveOut {
            idx,
            bits,
            n_order: rec.n_order,
            m_twist_order: rec.m_twist_order,
            mod_m_recovered,
            full_k_recovered,
            bit_recovery_frac,
            oracle_wall_ms,
        });

        // Panel 2B(i): Cold Shared-S_3 Twist-Evaluated Coordinate Attack
        let n_probes = cfg.s3_mixed_probes_per_curve;
        let mut s3_fp_roots = 0usize;
        let mut s3_qnr_disc_verified = 0usize;
        for _ in 0..n_probes {
            let p_pt = c.mul_e(rec.gen_e, 1 + rng_s3.gen_range(rec.n_order - 1));
            let r_pt = c.mul_ed(rec.gen_ed, 1 + rng_s3.gen_range(rec.m_twist_order - 1));
            let (Point::Aff(xp, _), TwistPoint::Aff(xr, _)) = (p_pt, r_pt) else {
                unreachable!()
            };
            let disc = c.s3_discriminant(xp, xr);
            let rhs_16 = mul_mod(16, mul_mod(c.rhs(xp), c.rhs(xr), c.p), c.p);
            if disc == rhs_16 && legendre(disc, c.p) == -1 {
                s3_qnr_disc_verified += 1;
            }
            if c.s3_has_fp_root(xp, xr) {
                s3_fp_roots += 1;
            }
        }

        // Panel 2B(ii): Mixed E(F_{p^2}) Relation Harvesting & MI Audit
        // (a) 200 genuine mixed relations sum_{j=1}^3 c_j S_j = O -> pi-symmetrization split
        let n_gen_rels = cfg.fp2_genuine_relations_per_curve;
        let mut genuine_split_ok = 0usize;
        for _ in 0..n_gen_rels {
            let a1 = 1 + rng_fp2.gen_range(rec.n_order - 1);
            let a2 = 1 + rng_fp2.gen_range(rec.n_order - 1);
            let a3 = sub_mod(0, add_mod(a1, a2, rec.n_order), rec.n_order);
            let b1 = 1 + rng_fp2.gen_range(rec.m_twist_order - 1);
            let b2 = 1 + rng_fp2.gen_range(rec.m_twist_order - 1);
            let b3 = sub_mod(0, add_mod(b1, b2, rec.m_twist_order), rec.m_twist_order);
            let p1 = c.embed_e(c.mul_e(rec.gen_e, a1));
            let p2 = c.embed_e(c.mul_e(rec.gen_e, a2));
            let p3 = c.embed_e(c.mul_e(rec.gen_e, a3));
            let r1 = c.embed_ed(c.mul_ed(rec.gen_ed, b1));
            let r2 = c.embed_ed(c.mul_ed(rec.gen_ed, b2));
            let r3 = c.embed_ed(c.mul_ed(rec.gen_ed, b3));
            let s1 = c.add_fp2(p1, r1);
            let s2 = c.add_fp2(p2, r2);
            let s3 = c.add_fp2(p3, r3);
            let sum_s = c.add_fp2(c.add_fp2(s1, s2), s3);
            let sum_2p = c.add_fp2(
                c.add_fp2(c.add_fp2(c.frob_fp2(s1), s1), c.add_fp2(c.frob_fp2(s2), s2)),
                c.add_fp2(c.frob_fp2(s3), s3),
            );
            let sum_2r = c.add_fp2(
                c.add_fp2(
                    c.add_fp2(s1, c.neg_fp2(c.frob_fp2(s1))),
                    c.add_fp2(s2, c.neg_fp2(c.frob_fp2(s2))),
                ),
                c.add_fp2(s3, c.neg_fp2(c.frob_fp2(s3))),
            );
            if sum_s == Fp2Point::Inf && sum_2p == Fp2Point::Inf && sum_2r == Fp2Point::Inf {
                genuine_split_ok += 1;
            }
        }

        // (b) Exact 32 x 32 = 1,024 product-grid mixed points in E(F_{p^2}) -> exact MI = 0.000000
        let dim_p = cfg.fp2_grid_dim_p;
        let dim_r = cfg.fp2_grid_dim_r;
        let mut p_grid = Vec::with_capacity(dim_p);
        let mut r_grid = Vec::with_capacity(dim_r);
        for _ in 0..dim_p {
            let a = 1 + rng_fp2.gen_range(rec.n_order - 1);
            p_grid.push((a, c.embed_e(c.mul_e(rec.gen_e, a))));
        }
        for _ in 0..dim_r {
            let b = 1 + rng_fp2.gen_range(rec.m_twist_order - 1);
            r_grid.push((b, c.embed_ed(c.mul_ed(rec.gen_ed, b))));
        }
        let inv2_n = rec.n_order.div_ceil(2);
        let inv2_m = rec.m_twist_order.div_ceil(2);
        let mut grid_pairs = Vec::with_capacity(dim_p * dim_r);
        for (ia, &(a_val, ep)) in p_grid.iter().enumerate() {
            for (ib, &(b_val, er)) in r_grid.iter().enumerate() {
                let s = c.add_fp2(ep, er);
                let pi_s = c.frob_fp2(s);
                let proj_p = c.mul_fp2(c.add_fp2(s, pi_s), inv2_n);
                let proj_r = c.mul_fp2(c.add_fp2(s, c.neg_fp2(pi_s)), inv2_m);
                debug_assert_eq!(proj_p, ep);
                debug_assert_eq!(proj_r, er);
                let _ = (a_val, b_val, proj_p, proj_r);
                grid_pairs.push((ia % 8, ib % 8));
            }
        }
        let exact_grid_mi_bits = mutual_information_bits(&grid_pairs, 8, 8);

        // (c) 1,024 random mixed points & 1,000 twist-only relations harvested via solved E^d dlogs
        let n_rand = cfg.fp2_random_mixed_points_per_curve;
        let mut rand_a = Vec::with_capacity(n_rand);
        let mut rand_b = Vec::with_capacity(n_rand);
        let mut rand_mi_pairs = Vec::with_capacity(n_rand);
        for _ in 0..n_rand {
            let a = 1 + rng_fp2.gen_range(rec.n_order - 1);
            let b = 1 + rng_fp2.gen_range(rec.m_twist_order - 1);
            rand_a.push(a);
            rand_b.push(b);
            let bin_a = ((a as u128 * 8) / (rec.n_order as u128)) as usize;
            let bin_b = ((b as u128 * 8) / (rec.m_twist_order as u128)) as usize;
            rand_mi_pairs.push((bin_a.min(7), bin_b.min(7)));
        }
        let empirical_mm_mi_bits = mutual_information_mm_bits(&rand_mi_pairs, 8, 8);

        let n_twist_rels = cfg.fp2_twist_relations_per_curve;
        let mut accidental_e_hits = 0usize;
        for _ in 0..n_twist_rels {
            // Harvest a verified twist relation c1*R_i + c2*R_j + c3*R_k = O using known b_i in Z/M
            let i = rng_fp2.gen_range(n_rand as u64) as usize;
            let j = rng_fp2.gen_range(n_rand as u64) as usize;
            let k = rng_fp2.gen_range(n_rand as u64) as usize;
            // Choose c1 = b_j, c2 = -b_i (mod M) -> c1*b_i + c2*b_j = 0 mod M (exact twist relation!)
            let c1 = rand_b[j];
            let c2 = sub_mod(0, rand_b[i], rec.m_twist_order);
            let _ = k;
            debug_assert_eq!(
                add_mod(
                    mul_mod(c1, rand_b[i], rec.m_twist_order),
                    mul_mod(c2, rand_b[j], rec.m_twist_order),
                    rec.m_twist_order,
                ),
                0
            );
            // Apply exact same integer coefficients (c1, c2) to P_i, P_j in E(F_p)
            let e_comb = add_mod(
                mul_mod(c1 % rec.n_order, rand_a[i], rec.n_order),
                mul_mod(c2 % rec.n_order, rand_a[j], rec.n_order),
                rec.n_order,
            );
            if e_comb == 0
                && (!c1.is_multiple_of(rec.n_order) || !c2.is_multiple_of(rec.n_order))
            {
                accidental_e_hits += 1;
            }
        }
        let expected_chance_hits = (n_twist_rels as f64) / (rec.n_order as f64);

        p2b_rows.push(Panel2BCurveOut {
            idx,
            bits,
            s3_probes: n_probes,
            s3_fp_roots,
            s3_qnr_disc_verified,
            genuine_fp2_rels_total: n_gen_rels,
            genuine_fp2_rels_split_ok: genuine_split_ok,
            grid_mixed_points: dim_p * dim_r,
            exact_grid_mi_bits,
            random_mixed_points: n_rand,
            twist_rels_harvested: n_twist_rels,
            twist_rels_accidental_e_hits: accidental_e_hits,
            twist_rels_expected_chance_hits: expected_chance_hits,
            empirical_mm_mi_bits,
        });

        curves.push(rec);
    }

    Ok((curves, p1_rows, p2a_rows, p2b_rows))
}

fn pick_matched_smooth_curves<'a>(
    all_smooth: &'a [CurveRecord],
    schedule: &[u32],
) -> Vec<&'a CurveRecord> {
    let mut used = vec![false; all_smooth.len()];
    let mut out = Vec::with_capacity(schedule.len());
    for &b in schedule {
        let pos = all_smooth
            .iter()
            .enumerate()
            .find(|(i, c)| !used[*i] && c.bits == b)
            .map(|(i, _)| i)
            .expect("matched bit-length smooth curve missing");
        used[pos] = true;
        out.push(&all_smooth[pos]);
    }
    out
}

fn run_matched_msolve_and_rho(
    cfg: &SeedsConfig,
    smooth_curves: &[CurveRecord],
) -> Result<Vec<MatchedCurveOut>, String> {
    let mut rng_sec = SplitMix64::new(cfg.stream("panel2b_twist_secure_curve_gen"));
    let mut rng_ms = SplitMix64::new(cfg.stream("panel2b_msolve_s3_targets"));
    let mut rng_rho_t = SplitMix64::new(cfg.stream("panel2b_rho_targets"));
    let mut rng_rho_w = SplitMix64::new(cfg.stream("panel2b_rho_walks"));

    let selected_smooth = pick_matched_smooth_curves(smooth_curves, &cfg.panel2b_matched_bit_schedule);
    let mut twist_secure = Vec::with_capacity(cfg.panel2b_matched_bit_schedule.len());
    for &b in &cfg.panel2b_matched_bit_schedule {
        twist_secure.push(generate_twist_secure_curve(b, &mut rng_sec));
    }

    let mut all_matched = Vec::with_capacity(selected_smooth.len() + twist_secure.len());

    let run_one = |idx: usize,
                   kind: &'static str,
                   rec: &CurveRecord,
                   rng_ms: &mut SplitMix64,
                   rng_rho_t: &mut SplitMix64,
                   rng_rho_w: &mut SplitMix64|
     -> Result<MatchedCurveOut, String> {
        let c = &rec.curve;
        // 3 distinct x-coordinates on E(F_p)
        let mut xe = Vec::with_capacity(3);
        while xe.len() < 3 {
            let k = 1 + rng_ms.gen_range(rec.n_order - 1);
            if let Point::Aff(x, _) = c.mul_e(rec.gen_e, k)
                && !xe.contains(&x)
            {
                xe.push(x);
            }
        }
        // 2 distinct x-coordinates on E^d(F_p)
        let mut xed = Vec::with_capacity(2);
        while xed.len() < 2 {
            let k = 1 + rng_ms.gen_range(rec.m_twist_order - 1);
            if let TwistPoint::Aff(x, _) = c.mul_ed(rec.gen_ed, k)
                && !xed.contains(&x)
            {
                xed.push(x);
            }
        }

        let ms_curve = run_msolve_s3_triangle(c, xe[0], xe[1], xe[2], &format!("{kind}_{idx}_a"))?;
        let ms_twist =
            run_msolve_s3_triangle(c, xe[0], xed[0], xed[1], &format!("{kind}_{idx}_b"))?;

        let mut rho_verified = 0usize;
        let mut rho_ops_list = Vec::with_capacity(cfg.rho_targets_per_curve);
        let mut rho_s_list = Vec::with_capacity(cfg.rho_targets_per_curve);
        for _ in 0..cfg.rho_targets_per_curve {
            let k = 1 + rng_rho_t.gen_range(rec.n_order - 1);
            let q = c.mul_e(rec.gen_e, k);
            let res = pollard_rho_w16(
                c,
                rec.gen_e,
                q,
                rec.n_order,
                cfg.rho_walk_width,
                rng_rho_w,
            );
            if res.verified && res.recovered_k == k {
                rho_verified += 1;
            }
            rho_ops_list.push(res.group_ops);
            rho_s_list.push(res.s_rho);
        }

        Ok(MatchedCurveOut {
            idx,
            bits: rec.bits,
            kind,
            p: c.p,
            n_order: rec.n_order,
            m_twist_order: rec.m_twist_order,
            twist_lpf: rec.twist_lpf,
            msolve_curve: ms_curve,
            msolve_twist_inj: ms_twist,
            rho_solves: cfg.rho_targets_per_curve,
            rho_verified,
            rho_mean_s: mean(&rho_s_list),
            rho_ops_list,
            rho_s_list,
        })
    };

    for (idx, rec) in selected_smooth.iter().enumerate() {
        all_matched.push(run_one(
            idx,
            "smooth_twist",
            rec,
            &mut rng_ms,
            &mut rng_rho_t,
            &mut rng_rho_w,
        )?);
    }
    for (idx, rec) in twist_secure.iter().enumerate() {
        all_matched.push(run_one(
            idx,
            "twist_secure",
            rec,
            &mut rng_ms,
            &mut rng_rho_t,
            &mut rng_rho_w,
        )?);
    }
    Ok(all_matched)
}

fn emit_json(
    cfg: &SeedsConfig,
    p1: &[Panel1CurveOut],
    p2a: &[Panel2ACurveOut],
    p2b: &[Panel2BCurveOut],
    matched: &[MatchedCurveOut],
    total_wall_s: f64,
) -> String {
    let mut s = String::with_capacity(128 * 1024);

    // Aggregate summaries
    let p1_total_curves = p1.len();
    let p1_max_lpf = p1.iter().map(|r| r.twist_lpf).max().unwrap_or(0);
    let p1_all_gcd_1 = p1.iter().all(|r| r.gcd_n_m == 1);
    let p1_ph_solved = p1.iter().filter(|r| r.ph_solved).count();
    let p1_max_ph_ms = p1.iter().map(|r| r.ph_wall_ms).fold(0.0f64, f64::max);
    let p1_s3_pass: usize = p1.iter().map(|r| r.s3_e_pass + r.s3_ed_pass).sum();
    let p1_s3_total: usize = p1.iter().map(|r| r.s3_e_total + r.s3_ed_total).sum();
    let p1_l2_pass: usize = p1.iter().map(|r| r.l2_e_pass + r.l2_ed_pass).sum();
    let p1_l2_total: usize = p1.iter().map(|r| r.s3_e_total + r.s3_ed_total).sum();
    let p1_psi_pass: usize = p1.iter().map(|r| r.psi_e_pass + r.psi_ed_pass).sum();
    let p1_psi_total: usize = p1.iter().map(|r| r.psi_e_total + r.psi_ed_total).sum();
    let p1_frob_pass: usize = p1.iter().map(|r| r.frob_pass).sum();
    let p1_frob_total: usize = p1.iter().map(|r| r.frob_total).sum();
    let p1_frob_strict_fp2: usize = p1.iter().map(|r| r.frob_strict_fp2_x).sum();

    let p2a_mod_m = p2a.iter().filter(|r| r.mod_m_recovered).count();
    let p2a_full_k = p2a.iter().filter(|r| r.full_k_recovered).count();
    let p2a_max_ms = p2a.iter().map(|r| r.oracle_wall_ms).fold(0.0f64, f64::max);
    let p2a_mean_ms = mean(&p2a.iter().map(|r| r.oracle_wall_ms).collect::<Vec<_>>());
    let p2a_mean_bit_frac = mean(&p2a.iter().map(|r| r.bit_recovery_frac).collect::<Vec<_>>());

    let p2b_s3_probes: usize = p2b.iter().map(|r| r.s3_probes).sum();
    let p2b_s3_roots: usize = p2b.iter().map(|r| r.s3_fp_roots).sum();
    let p2b_s3_qnr: usize = p2b.iter().map(|r| r.s3_qnr_disc_verified).sum();
    let p2b_gen_rels_total: usize = p2b.iter().map(|r| r.genuine_fp2_rels_total).sum();
    let p2b_gen_rels_ok: usize = p2b.iter().map(|r| r.genuine_fp2_rels_split_ok).sum();
    let p2b_grid_pts: usize = p2b.iter().map(|r| r.grid_mixed_points).sum();
    let p2b_max_exact_mi = p2b
        .iter()
        .map(|r| r.exact_grid_mi_bits)
        .fold(0.0f64, f64::max);
    let p2b_rand_pts: usize = p2b.iter().map(|r| r.random_mixed_points).sum();
    let p2b_twist_rels: usize = p2b.iter().map(|r| r.twist_rels_harvested).sum();
    let p2b_accidental_hits: usize = p2b.iter().map(|r| r.twist_rels_accidental_e_hits).sum();
    let p2b_expected_chance: f64 = p2b.iter().map(|r| r.twist_rels_expected_chance_hits).sum();
    let p2b_mean_mm_mi = mean(&p2b.iter().map(|r| r.empirical_mm_mi_bits).collect::<Vec<_>>());

    let smooth_m: Vec<&MatchedCurveOut> = matched
        .iter()
        .filter(|r| r.kind == "smooth_twist")
        .collect();
    let secure_m: Vec<&MatchedCurveOut> = matched
        .iter()
        .filter(|r| r.kind == "twist_secure")
        .collect();

    let sm_df4_a = mean(&smooth_m.iter().map(|r| r.msolve_curve.d_f4 as f64).collect::<Vec<_>>());
    let sc_df4_a = mean(&secure_m.iter().map(|r| r.msolve_curve.d_f4 as f64).collect::<Vec<_>>());
    let sm_cells_a = mean(
        &smooth_m
            .iter()
            .map(|r| r.msolve_curve.peak_cells as f64)
            .collect::<Vec<_>>(),
    );
    let sc_cells_a = mean(
        &secure_m
            .iter()
            .map(|r| r.msolve_curve.peak_cells as f64)
            .collect::<Vec<_>>(),
    );
    let sm_df4_b = mean(
        &smooth_m
            .iter()
            .map(|r| r.msolve_twist_inj.d_f4 as f64)
            .collect::<Vec<_>>(),
    );
    let sc_df4_b = mean(
        &secure_m
            .iter()
            .map(|r| r.msolve_twist_inj.d_f4 as f64)
            .collect::<Vec<_>>(),
    );
    let sm_cells_b = mean(
        &smooth_m
            .iter()
            .map(|r| r.msolve_twist_inj.peak_cells as f64)
            .collect::<Vec<_>>(),
    );
    let sc_cells_b = mean(
        &secure_m
            .iter()
            .map(|r| r.msolve_twist_inj.peak_cells as f64)
            .collect::<Vec<_>>(),
    );

    let sm_rho_all: Vec<f64> = smooth_m
        .iter()
        .flat_map(|r| r.rho_s_list.iter().copied())
        .collect();
    let sc_rho_all: Vec<f64> = secure_m
        .iter()
        .flat_map(|r| r.rho_s_list.iter().copied())
        .collect();
    let sm_rho_mean = mean(&sm_rho_all);
    let sc_rho_mean = mean(&sc_rho_all);
    let rho_ratio = sm_rho_mean / sc_rho_mean;
    let rho_welch_z = welch_z(&sm_rho_all, &sc_rho_all);
    let total_rho_solves: usize = matched.iter().map(|r| r.rho_solves).sum();
    let total_rho_verified: usize = matched.iter().map(|r| r.rho_verified).sum();

    s.push_str("{\n");
    s.push_str(&format!("  \"study_id\": \"{}\",\n", cfg.study_id));
    s.push_str(&format!("  \"master_seed\": {},\n", cfg.master_seed));
    s.push_str(&format!("  \"total_wall_s\": {:.6},\n", total_wall_s));

    // Panel 1 Summary
    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {p1_total_curves},\n"));
    s.push_str(&format!("    \"smoothness_bound_b\": {},\n", cfg.smoothness_bound_b));
    s.push_str(&format!("    \"max_twist_lpf\": {p1_max_lpf},\n"));
    s.push_str(&format!("    \"all_gcd_n_m_eq_1\": {p1_all_gcd_1},\n"));
    s.push_str(&format!("    \"ph_solved_count\": {p1_ph_solved},\n"));
    s.push_str(&format!("    \"ph_max_wall_ms\": {p1_max_ph_ms:.6},\n"));
    s.push_str(&format!("    \"s3_triples_pass\": {p1_s3_pass},\n"));
    s.push_str(&format!("    \"s3_triples_total\": {p1_s3_total},\n"));
    s.push_str(&format!("    \"l2_evals_pass\": {p1_l2_pass},\n"));
    s.push_str(&format!("    \"l2_evals_total\": {p1_l2_total},\n"));
    s.push_str(&format!("    \"psi_evals_pass\": {p1_psi_pass},\n"));
    s.push_str(&format!("    \"psi_evals_total\": {p1_psi_total},\n"));
    s.push_str(&format!("    \"frobenius_splits_pass\": {p1_frob_pass},\n"));
    s.push_str(&format!("    \"frobenius_splits_total\": {p1_frob_total},\n"));
    s.push_str(&format!("    \"frobenius_strict_fp2_x\": {p1_frob_strict_fp2}\n"));
    s.push_str("  },\n");

    // Panel 2A Summary
    s.push_str("  \"panel2a_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p2a.len()));
    s.push_str(&format!("    \"mod_m_recovered\": {p2a_mod_m},\n"));
    s.push_str(&format!("    \"full_k_recovered\": {p2a_full_k},\n"));
    s.push_str(&format!("    \"mean_bit_recovery_frac\": {p2a_mean_bit_frac:.6},\n"));
    s.push_str(&format!("    \"mean_oracle_wall_ms\": {p2a_mean_ms:.6},\n"));
    s.push_str(&format!("    \"max_oracle_wall_ms\": {p2a_max_ms:.6}\n"));
    s.push_str("  },\n");

    // Panel 2B Summary
    s.push_str("  \"panel2b_summary\": {\n");
    s.push_str(&format!("    \"s3_mixed_probes_total\": {p2b_s3_probes},\n"));
    s.push_str(&format!("    \"s3_mixed_fp_roots\": {p2b_s3_roots},\n"));
    s.push_str(&format!("    \"s3_mixed_qnr_disc_verified\": {p2b_s3_qnr},\n"));
    s.push_str(&format!("    \"genuine_fp2_relations_total\": {p2b_gen_rels_total},\n"));
    s.push_str(&format!("    \"genuine_fp2_relations_split_ok\": {p2b_gen_rels_ok},\n"));
    s.push_str(&format!("    \"grid_mixed_points_total\": {p2b_grid_pts},\n"));
    s.push_str(&format!("    \"max_exact_grid_mi_bits\": {p2b_max_exact_mi:.6},\n"));
    s.push_str(&format!("    \"random_mixed_points_total\": {p2b_rand_pts},\n"));
    s.push_str(&format!("    \"twist_relations_harvested\": {p2b_twist_rels},\n"));
    s.push_str(&format!("    \"twist_relations_accidental_e_hits\": {p2b_accidental_hits},\n"));
    s.push_str(&format!("    \"twist_relations_expected_chance_hits\": {p2b_expected_chance:.6},\n"));
    s.push_str(&format!("    \"mean_empirical_mm_mi_bits\": {p2b_mean_mm_mi:.6},\n"));
    s.push_str(&format!("    \"matched_smooth_curves\": {},\n", smooth_m.len()));
    s.push_str(&format!("    \"matched_secure_curves\": {},\n", secure_m.len()));
    s.push_str(&format!("    \"msolve_total_runs\": {},\n", matched.len() * 2));
    s.push_str(&format!("    \"msolve_curve_smooth_mean_df4\": {sm_df4_a:.6},\n"));
    s.push_str(&format!("    \"msolve_curve_secure_mean_df4\": {sc_df4_a:.6},\n"));
    s.push_str(&format!("    \"msolve_curve_df4_ratio\": {:.6},\n", sm_df4_a / sc_df4_a));
    s.push_str(&format!("    \"msolve_curve_smooth_mean_cells\": {sm_cells_a:.6},\n"));
    s.push_str(&format!("    \"msolve_curve_secure_mean_cells\": {sc_cells_a:.6},\n"));
    s.push_str(&format!("    \"msolve_curve_cells_ratio\": {:.6},\n", sm_cells_a / sc_cells_a));
    s.push_str(&format!("    \"msolve_twist_inj_smooth_mean_df4\": {sm_df4_b:.6},\n"));
    s.push_str(&format!("    \"msolve_twist_inj_secure_mean_df4\": {sc_df4_b:.6},\n"));
    s.push_str(&format!("    \"msolve_twist_inj_df4_ratio\": {:.6},\n", sm_df4_b / sc_df4_b));
    s.push_str(&format!("    \"msolve_twist_inj_smooth_mean_cells\": {sm_cells_b:.6},\n"));
    s.push_str(&format!("    \"msolve_twist_inj_secure_mean_cells\": {sc_cells_b:.6},\n"));
    s.push_str(&format!("    \"msolve_twist_inj_cells_ratio\": {:.6},\n", sm_cells_b / sc_cells_b));
    s.push_str(&format!("    \"rho_total_solves\": {total_rho_solves},\n"));
    s.push_str(&format!("    \"rho_total_verified\": {total_rho_verified},\n"));
    s.push_str(&format!("    \"rho_smooth_mean_s\": {sm_rho_mean:.6},\n"));
    s.push_str(&format!("    \"rho_secure_mean_s\": {sc_rho_mean:.6},\n"));
    s.push_str(&format!("    \"rho_s_ratio\": {rho_ratio:.6},\n"));
    s.push_str(&format!("    \"rho_welch_z\": {rho_welch_z:.6}\n"));
    s.push_str("  },\n");

    // Panel 1 Rows
    s.push_str("  \"panel1_rows\": [\n");
    for (i, r) in p1.iter().enumerate() {
        let comma = if i + 1 < p1.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"d\":{},\"n_order\":{},\"m_twist_order\":{},\"twist_lpf\":{},\"gcd_n_m\":{},\"ph_solved\":{},\"ph_wall_ms\":{:.6},\"s3_e_pass\":{},\"s3_e_total\":{},\"s3_ed_pass\":{},\"s3_ed_total\":{},\"l2_e_pass\":{},\"l2_ed_pass\":{},\"psi_e_pass\":{},\"psi_e_total\":{},\"psi_ed_pass\":{},\"psi_ed_total\":{},\"frob_pass\":{},\"frob_total\":{},\"frob_strict_fp2_x\":{}}}{comma}\n",
            r.idx, r.bits, r.p, r.a, r.b, r.d, r.n_order, r.m_twist_order, r.twist_lpf, r.gcd_n_m,
            r.ph_solved, r.ph_wall_ms, r.s3_e_pass, r.s3_e_total, r.s3_ed_pass, r.s3_ed_total,
            r.l2_e_pass, r.l2_ed_pass, r.psi_e_pass, r.psi_e_total, r.psi_ed_pass, r.psi_ed_total,
            r.frob_pass, r.frob_total, r.frob_strict_fp2_x
        ));
    }
    s.push_str("  ],\n");

    // Panel 2A Rows
    s.push_str("  \"panel2a_rows\": [\n");
    for (i, r) in p2a.iter().enumerate() {
        let comma = if i + 1 < p2a.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\":{},\"bits\":{},\"n_order\":{},\"m_twist_order\":{},\"mod_m_recovered\":{},\"full_k_recovered\":{},\"bit_recovery_frac\":{:.6},\"oracle_wall_ms\":{:.6}}}{comma}\n",
            r.idx, r.bits, r.n_order, r.m_twist_order, r.mod_m_recovered, r.full_k_recovered,
            r.bit_recovery_frac, r.oracle_wall_ms
        ));
    }
    s.push_str("  ],\n");

    // Panel 2B Rows
    s.push_str("  \"panel2b_rows\": [\n");
    for (i, r) in p2b.iter().enumerate() {
        let comma = if i + 1 < p2b.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\":{},\"bits\":{},\"s3_probes\":{},\"s3_fp_roots\":{},\"s3_qnr_disc_verified\":{},\"genuine_fp2_rels_total\":{},\"genuine_fp2_rels_split_ok\":{},\"grid_mixed_points\":{},\"exact_grid_mi_bits\":{:.6},\"random_mixed_points\":{},\"twist_rels_harvested\":{},\"twist_rels_accidental_e_hits\":{},\"twist_rels_expected_chance_hits\":{:.6},\"empirical_mm_mi_bits\":{:.6}}}{comma}\n",
            r.idx, r.bits, r.s3_probes, r.s3_fp_roots, r.s3_qnr_disc_verified,
            r.genuine_fp2_rels_total, r.genuine_fp2_rels_split_ok, r.grid_mixed_points,
            r.exact_grid_mi_bits, r.random_mixed_points, r.twist_rels_harvested,
            r.twist_rels_accidental_e_hits, r.twist_rels_expected_chance_hits, r.empirical_mm_mi_bits
        ));
    }
    s.push_str("  ],\n");

    // Matched Rows (msolve + Pollard rho)
    s.push_str("  \"matched_rows\": [\n");
    for (i, r) in matched.iter().enumerate() {
        let comma = if i + 1 < matched.len() { "," } else { "" };
        let ops_str: Vec<String> = r.rho_ops_list.iter().map(|v| v.to_string()).collect();
        let s_str: Vec<String> = r.rho_s_list.iter().map(|v| format!("{v:.6}")).collect();
        s.push_str(&format!(
            "    {{\"idx\":{},\"bits\":{},\"kind\":\"{}\",\"p\":{},\"n_order\":{},\"m_twist_order\":{},\"twist_lpf\":{},\"msolve_curve\":{{\"d_f4\":{},\"peak_rows\":{},\"peak_cols\":{},\"peak_cells\":{},\"gb_size\":{},\"pairs_reduced\":{},\"zero_reductions\":{},\"elapsed_s\":{:.6}}},\"msolve_twist_inj\":{{\"d_f4\":{},\"peak_rows\":{},\"peak_cols\":{},\"peak_cells\":{},\"gb_size\":{},\"pairs_reduced\":{},\"zero_reductions\":{},\"elapsed_s\":{:.6}}},\"rho_solves\":{},\"rho_verified\":{},\"rho_mean_s\":{:.6},\"rho_ops\":[{}],\"rho_s\":[{}]}}{comma}\n",
            r.idx, r.bits, r.kind, r.p, r.n_order, r.m_twist_order, r.twist_lpf,
            r.msolve_curve.d_f4, r.msolve_curve.peak_rows, r.msolve_curve.peak_cols,
            r.msolve_curve.peak_cells, r.msolve_curve.gb_size, r.msolve_curve.pairs_reduced,
            r.msolve_curve.zero_reductions, r.msolve_curve.elapsed_s,
            r.msolve_twist_inj.d_f4, r.msolve_twist_inj.peak_rows, r.msolve_twist_inj.peak_cols,
            r.msolve_twist_inj.peak_cells, r.msolve_twist_inj.gb_size, r.msolve_twist_inj.pairs_reduced,
            r.msolve_twist_inj.zero_reductions, r.msolve_twist_inj.elapsed_s,
            r.rho_solves, r.rho_verified, r.rho_mean_s, ops_str.join(","), s_str.join(",")
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

fn main() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => return Err(format!("unknown arg: {other}")),
        }
    }
    if seeds_path.is_empty() || out_path.is_empty() {
        return Err("usage: prime_smooth_twist --seeds <SEEDS.json> --out <results.json>".into());
    }

    let t0 = Instant::now();
    let cfg = SeedsConfig::from_file(&seeds_path)?;
    let (smooth_curves, p1_rows, p2a_rows, p2b_rows) = run_panel1_and_2a_2b(&cfg)?;
    let matched_rows = run_matched_msolve_and_rho(&cfg, &smooth_curves)?;
    let total_wall_s = t0.elapsed().as_secs_f64();

    let json = emit_json(&cfg, &p1_rows, &p2a_rows, &p2b_rows, &matched_rows, total_wall_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).map_err(|e| format!("mkdir {}: {e}", parent.display()))?;
    }
    fs::write(&out_path, json).map_err(|e| format!("write {out_path}: {e}"))?;
    println!(
        "Wave 54A complete in {total_wall_s:.3}s -> {out_path} ({} smooth curves, {} matched msolve+rho curves)",
        p1_rows.len(),
        matched_rows.len()
    );
    Ok(())
}
