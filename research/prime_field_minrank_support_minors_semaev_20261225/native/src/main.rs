#![forbid(unsafe_code)]

use prime_minrank_semaev::{
    add_mod, basis_vanishes_at, det3_mod_p, find_prime_order_curve_for_p, format_s3_poly,
    format_univariate, generate_planted_minrank, generate_prime_order_curve, inv_mod, m3_matrix,
    m3_quad_eval, m4_5x5_eval, m4_6x6_eval, m4_matrix_5x5, m4_matrix_6x6_sym, mul_mod, neg_mod,
    pollard_rho_w_brent, poly_coeffs_from_roots, psi4_reduced, rank_mod_p, run_msolve_f4, s3_eval,
    s4_eval_resultant, solve_ks_minrank_msolve, solve_support_minors_b1, sub_mod, Curve, EcPoint,
    MsolveRun, SeedsConfig, SplitMix64,
};
use std::collections::{BTreeSet, HashMap};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn mean(vals: &[f64]) -> f64 {
    if vals.is_empty() {
        0.0
    } else {
        vals.iter().sum::<f64>() / (vals.len() as f64)
    }
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let mx = mean(xs);
    let my = mean(ys);
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den == 0.0 {
        0.0
    } else {
        num / den
    }
}

fn collect_distinct_x_points(c: &Curve) -> Vec<(u64, u64)> {
    let mut out = Vec::new();
    for x in 0..c.p {
        if let Some(EcPoint::Affine(xx, yy)) = c.lift_x(x) {
            if yy != 0 {
                out.push((xx, yy));
            }
        }
    }
    out
}

/// Exact hash-table MITM for distinct-abscissa decompositions P_1 + P_2 = ±Q in B x B.
fn solve_mitm_distinct(
    c: &Curve,
    fb: &[(u64, u64)],
    q: EcPoint,
) -> (BTreeSet<(u64, u64)>, u64, f64) {
    let t0 = Instant::now();
    let mut table: HashMap<u64, Vec<EcPoint>> = HashMap::with_capacity(fb.len() * 2);
    for &(x, y) in fb {
        table
            .entry(x)
            .or_default()
            .push(EcPoint::Affine(x, y));
        table
            .entry(x)
            .or_default()
            .push(EcPoint::Affine(x, neg_mod(y, c.p)));
    }
    let mut sols = BTreeSet::new();
    let mut ec_ops = 0u64;
    for &(x1, y1) in fb {
        for y1_s in [y1, neg_mod(y1, c.p)] {
            let p1 = EcPoint::Affine(x1, y1_s);
            let rem = c.add(q, c.neg(p1));
            ec_ops += 1;
            if let EcPoint::Affine(x2, y2) = rem {
                if x2 != x1 {
                    if let Some(cands) = table.get(&x2) {
                        if cands.contains(&EcPoint::Affine(x2, y2)) {
                            sols.insert((x1, x2));
                            sols.insert((x2, x1));
                        }
                    }
                }
            }
        }
    }
    let wall_us = t0.elapsed().as_secs_f64() * 1e6;
    (sols, ec_ops, wall_us)
}

/// Check that for every genuine solution (x1, x2) in `sols`, the secant line through (x1, y1), (x2, y2), (xQ, -yQ)
/// has nonzero constant term (k0 != 0 for KS chart `[1, k1, k2]`) and nonzero SM affine chart `c0 + 2*c1 + 3*c2 != 0`.
fn secant_charts_nondegenerate(
    c: &Curve,
    fb_map: &HashMap<u64, u64>,
    q: EcPoint,
    sols: &BTreeSet<(u64, u64)>,
) -> bool {
    let EcPoint::Affine(xq, yq) = q else {
        return false;
    };
    let neg_yq = neg_mod(yq, c.p);
    // Also reject any doubling hit [2]P = ±Q for P in B so S_3 has no x1 == x2 root.
    for (&x, &y) in fb_map {
        let p1 = EcPoint::Affine(x, y);
        let d = c.add(p1, p1);
        if d == q || d == c.neg(q) {
            return false;
        }
    }
    for &(x1, x2) in sols {
        let y1_abs = fb_map[&x1];
        let y2_abs = fb_map[&x2];
        let mut found_plus_q = false;
        for y1 in [y1_abs, neg_mod(y1_abs, c.p)] {
            for y2 in [y2_abs, neg_mod(y2_abs, c.p)] {
                if c.add(EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) == q {
                    found_plus_q = true;
                    // Right-kernel vector of [[1, x1, y1], [1, xQ, -yQ]]:
                    // c0 = x1*(-yQ) - y1*xQ, c1 = (-yQ) - y1, c2 = xQ - x1
                    // Wait: row_i · [c0, -c1, c2] = c0 - x_i*c1 + y_i*c2:
                    // Check: c0 - x1*c1 + y1*c2 = (x1*(-yQ) - y1*xQ) - x1*(-yQ - y1) + y1*(xQ - x1) = 0!
                    //        c0 - xQ*c1 + (-yQ)*c2 = (x1*(-yQ) - y1*xQ) - xQ*(-yQ - y1) - yQ*(xQ - x1) = 0!
                    let c0 = sub_mod(mul_mod(x1, neg_yq, c.p), mul_mod(y1, xq, c.p), c.p);
                    let c1 = sub_mod(neg_yq, y1, c.p);
                    let c2 = sub_mod(xq, x1, c.p);
                    if c0 == 0 {
                        return false;
                    }
                    let chart = add_mod(
                        add_mod(c0, mul_mod(2, c1, c.p), c.p),
                        mul_mod(3, c2, c.p),
                        c.p,
                    );
                    if chart == 0 {
                        return false;
                    }
                }
            }
        }
        if !found_plus_q {
            return false;
        }
    }
    true
}

fn recover_set_s3(run: &MsolveRun, fb_xs: &[u64]) -> BTreeSet<(u64, u64)> {
    let mut out = BTreeSet::new();
    for &x1 in fb_xs {
        for &x2 in fb_xs {
            if x1 != x2 && basis_vanishes_at(run, &[x1, x2]) {
                out.insert((x1, x2));
            }
        }
    }
    out
}

fn recover_set_ks(
    c: &Curve,
    run: &MsolveRun,
    fb: &[(u64, u64)],
    xq: u64,
    yq: u64,
) -> BTreeSet<(u64, u64)> {
    let mut out = BTreeSet::new();
    let neg_yq = neg_mod(yq, c.p);
    for &(x1, y1a) in fb {
        for &(x2, y2a) in fb {
            if x1 == x2 {
                continue;
            }
            let w = inv_mod(sub_mod(x1, x2, c.p), c.p);
            'signs: for y1 in [y1a, neg_mod(y1a, c.p)] {
                let c0 = sub_mod(mul_mod(x1, neg_yq, c.p), mul_mod(y1, xq, c.p), c.p);
                if c0 == 0 {
                    continue;
                }
                let c1 = sub_mod(neg_yq, y1, c.p);
                let c2 = sub_mod(xq, x1, c.p);
                // 1 + k1*x + k2*y = 0 <=> c0 - c1*x + c2*y = 0 => k1 = -c1/c0, k2 = c2/c0
                let inv_c0 = inv_mod(c0, c.p);
                let k1 = mul_mod(neg_mod(c1, c.p), inv_c0, c.p);
                let k2 = mul_mod(c2, inv_c0, c.p);
                for y2 in [y2a, neg_mod(y2a, c.p)] {
                    if basis_vanishes_at(run, &[x1, y1, x2, y2, k1, k2, w]) {
                        out.insert((x1, x2));
                        break 'signs;
                    }
                }
            }
        }
    }
    out
}

fn recover_set_sm(
    c: &Curve,
    run: &MsolveRun,
    fb: &[(u64, u64)],
    xq: u64,
    yq: u64,
) -> BTreeSet<(u64, u64)> {
    let mut out = BTreeSet::new();
    let neg_yq = neg_mod(yq, c.p);
    for &(x1, y1a) in fb {
        for &(x2, y2a) in fb {
            if x1 == x2 {
                continue;
            }
            let w = inv_mod(sub_mod(x1, x2, c.p), c.p);
            'signs: for y1 in [y1a, neg_mod(y1a, c.p)] {
                let c0_raw = sub_mod(mul_mod(x1, neg_yq, c.p), mul_mod(y1, xq, c.p), c.p);
                let c1_raw = sub_mod(neg_yq, y1, c.p);
                let c2_raw = sub_mod(xq, x1, c.p);
                let chart = add_mod(
                    add_mod(c0_raw, mul_mod(2, c1_raw, c.p), c.p),
                    mul_mod(3, c2_raw, c.p),
                    c.p,
                );
                if chart == 0 {
                    continue;
                }
                let inv_ch = inv_mod(chart, c.p);
                let c0 = mul_mod(c0_raw, inv_ch, c.p);
                let c1 = mul_mod(c1_raw, inv_ch, c.p);
                let c2 = mul_mod(c2_raw, inv_ch, c.p);
                for y2 in [y2a, neg_mod(y2a, c.p)] {
                    if basis_vanishes_at(run, &[x1, y1, x2, y2, c0, c1, c2, w]) {
                        out.insert((x1, x2));
                        break 'signs;
                    }
                }
            }
        }
    }
    out
}

fn recover_set_sylvester(
    c: &Curve,
    run: &MsolveRun,
    fb_xs: &[u64],
) -> BTreeSet<(u64, u64)> {
    let mut out = BTreeSet::new();
    let bsize = fb_xs.len();
    let mut vals = vec![0u64; bsize + 3];
    for &x1 in fb_xs {
        for &x2 in fb_xs {
            if x1 == x2 {
                continue;
            }
            vals[0] = x2;
            vals[1] = mul_mod(x2, x2, c.p);
            let mut pow_x1 = 1u64;
            for j in 1..=(bsize + 1) {
                pow_x1 = mul_mod(pow_x1, x1, c.p);
                vals[1 + j] = pow_x1;
            }
            if basis_vanishes_at(run, &vals) {
                out.insert((x1, x2));
            }
        }
    }
    out
}

fn build_sylvester_msolve_system(
    c: &Curve,
    xq: u64,
    bc: &[u64],
    pb2: &str,
) -> (Vec<String>, Vec<String>) {
    let p = c.p;
    let bsize = bc.len() - 1;
    let m3 = m3_matrix(c.a, c.b, xq, p);
    let mut vars = Vec::with_capacity(bsize + 3);
    vars.push("x2".to_string());
    vars.push("s2".to_string());
    for i in 1..=(bsize + 1) {
        vars.push(format!("u{i}"));
    }

    let mut polys = Vec::with_capacity(bsize + 4);
    polys.push(format!("s2 + {}*x2^2", p - 1));
    polys.push(pb2.to_string());

    let u_tok = |j: usize| -> String {
        if j == 0 {
            "1".to_string()
        } else {
            format!("u{j}")
        }
    };
    let push_term = |terms: &mut Vec<String>, coeff: u64, expr: String| {
        let coeff = coeff % p;
        if coeff == 0 {
            return;
        }
        if expr == "1" {
            terms.push(format!("{coeff}"));
        } else {
            terms.push(format!("{coeff}*{expr}"));
        }
    };

    for i in 0..bsize {
        let mut terms = Vec::new();
        let u_i2 = u_tok(i + 2);
        let u_i1 = u_tok(i + 1);
        let u_i0 = u_tok(i);
        // c2(x2) = s2 + m12*x2 + m02
        push_term(&mut terms, 1, format!("s2*{u_i2}"));
        push_term(&mut terms, m3[1][2], format!("x2*{u_i2}"));
        push_term(&mut terms, m3[0][2], u_i2);
        // c1(x2) = m12*s2 + m11*x2 + m01
        push_term(&mut terms, m3[1][2], format!("s2*{u_i1}"));
        push_term(&mut terms, m3[1][1], format!("x2*{u_i1}"));
        push_term(&mut terms, m3[0][1], u_i1);
        // c0(x2) = m02*s2 + m01*x2 + m00
        let s2_u0 = if i == 0 {
            "s2".to_string()
        } else {
            format!("s2*{u_i0}")
        };
        let x2_u0 = if i == 0 {
            "x2".to_string()
        } else {
            format!("x2*{u_i0}")
        };
        push_term(&mut terms, m3[0][2], s2_u0);
        push_term(&mut terms, m3[0][1], x2_u0);
        push_term(&mut terms, m3[0][0], u_i0);
        polys.push(terms.join(" + "));
    }

    for sh in [0usize, 1usize] {
        let mut terms = Vec::new();
        for (j, &coeff) in bc.iter().enumerate() {
            push_term(&mut terms, coeff, u_tok(j + sh));
        }
        polys.push(terms.join(" + "));
    }

    (vars, polys)
}

fn main() -> Result<(), String> {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1usize;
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
            other => return Err(format!("unknown arg: {other}")),
        }
        i += 1;
    }
    let seeds_path = seeds_path.ok_or("missing --seeds")?;
    let out_path = out_path.ok_or("missing --out")?;
    let cfg = SeedsConfig::load(&seeds_path)?;
    let t_total = Instant::now();

    // ========================================================================
    // PANEL 1A: Planted F_p MinRank Positive Control (SM b=1 + live msolve KS)
    // ========================================================================
    let mut rng_mr = SplitMix64::new(cfg.stream("panel1a_planted_minrank"));
    let mut p1a_cfg_rows = Vec::new();
    let mut p1a_total = 0usize;
    let mut p1a_sm_ok = 0usize;
    let mut p1a_ks_ok = 0usize;
    let mut p1a_ks_censored = 0usize;

    for &(m, n, r, k_vars) in &cfg.minrank_configs {
        let mut sm_ok = 0usize;
        let mut ks_ok = 0usize;
        let mut sm_ms = Vec::new();
        let mut ks_ms = Vec::new();
        let mut ks_df4 = Vec::new();
        let mut ks_cells = Vec::new();
        let mut sm_rows = 0usize;
        let mut sm_cols = 0usize;
        for _ in 0..cfg.minrank_instances_per_config {
            let inst = generate_planted_minrank(m, n, r, k_vars, cfg.minrank_prime, &mut rng_mr);
            let sm = solve_support_minors_b1(&inst);
            sm_rows = sm.rows;
            sm_cols = sm.cols;
            sm_ms.push(sm.wall_ms);
            if sm.exact_match {
                sm_ok += 1;
                p1a_sm_ok += 1;
            }
            let (ks_run, _ks_rec, ok) = solve_ks_minrank_msolve(&inst, cfg.msolve_timeout_ms);
            if ks_run.censored {
                p1a_ks_censored += 1;
            }
            ks_ms.push(ks_run.wall_ms);
            ks_df4.push(f64::from(ks_run.max_f4_degree));
            ks_cells.push(ks_run.peak_f4_cells as f64);
            if ok {
                ks_ok += 1;
                p1a_ks_ok += 1;
            }
            p1a_total += 1;
        }
        p1a_cfg_rows.push(format!(
            "    {{\"m\": {m}, \"n\": {n}, \"r\": {r}, \"K\": {k_vars}, \"instances\": {}, \"sm_rows\": {sm_rows}, \"sm_cols\": {sm_cols}, \"sm_recovered\": {sm_ok}, \"sm_mean_ms\": {:.4}, \"ks_recovered\": {ks_ok}, \"ks_mean_df4\": {:.2}, \"ks_mean_peak_cells\": {:.1}, \"ks_mean_ms\": {:.2}}}",
            cfg.minrank_instances_per_config,
            mean(&sm_ms),
            mean(&ks_df4),
            mean(&ks_cells),
            mean(&ks_ms),
        ));
    }

    // Underdetermined boundary check (6, 6, 2, 8)
    let (um, un, ur, uk) = cfg.minrank_underdet_config;
    let mut ud_ker_dims = Vec::new();
    let mut ud_sm_rows = 0usize;
    let mut ud_sm_cols = 0usize;
    for _ in 0..cfg.minrank_instances_per_config {
        let inst = generate_planted_minrank(um, un, ur, uk, cfg.minrank_prime, &mut rng_mr);
        let sm = solve_support_minors_b1(&inst);
        ud_sm_rows = sm.rows;
        ud_sm_cols = sm.cols;
        ud_ker_dims.push(sm.ker_dim);
    }
    let ud_all_gt1 = ud_ker_dims.iter().all(|&d| d > 1);
    let ud_mean_ker = mean(&ud_ker_dims.iter().map(|&d| d as f64).collect::<Vec<_>>());

    // ========================================================================
    // PANEL 1B: Planted E(F_p) Collinear-Triple 3x3 Rank-2 Control
    // ========================================================================
    let mut rng_c1b = SplitMix64::new(cfg.stream("panel1b_curve_gen"));
    let mut rng_t1b = SplitMix64::new(cfg.stream("panel1b_collinear_triples"));
    let mut p1b_curves = 0usize;
    let mut p1b_rel_total = 0usize;
    let mut p1b_rel_rank2 = 0usize;
    let mut p1b_non_total = 0usize;
    let mut p1b_non_rank3 = 0usize;
    for &bits in &cfg.collinear_bit_lengths {
        for ci in 0..cfg.collinear_curves_per_bit {
            let curve = generate_prime_order_curve(bits, ci == 2, &mut rng_c1b);
            p1b_curves += 1;
            let mut rel_done = 0usize;
            while rel_done < cfg.collinear_relations_per_curve {
                let p1 = curve.random_point(&mut rng_t1b);
                let p2 = curve.random_point(&mut rng_t1b);
                let q = curve.add(p1, p2);
                if let (
                    EcPoint::Affine(x1, y1),
                    EcPoint::Affine(x2, y2),
                    EcPoint::Affine(xq, yq),
                ) = (p1, p2, q)
                {
                    if x1 != x2 && x1 != xq && x2 != xq {
                        let mat = vec![
                            vec![1, x1, y1],
                            vec![1, x2, y2],
                            vec![1, xq, neg_mod(yq, curve.p)],
                        ];
                        if rank_mod_p(mat, curve.p) == 2 {
                            p1b_rel_rank2 += 1;
                        }
                        p1b_rel_total += 1;
                        rel_done += 1;
                    }
                }
            }
            let mut non_done = 0usize;
            while non_done < cfg.collinear_nonrelations_per_curve {
                let p1 = curve.random_point(&mut rng_t1b);
                let p2 = curve.random_point(&mut rng_t1b);
                let r = curve.random_point(&mut rng_t1b);
                let sum = curve.add(p1, p2);
                if r == sum || r == curve.neg(sum) {
                    continue;
                }
                if let (
                    EcPoint::Affine(x1, y1),
                    EcPoint::Affine(x2, y2),
                    EcPoint::Affine(xr, yr),
                ) = (p1, p2, r)
                {
                    if x1 != x2 && x1 != xr && x2 != xr {
                        let mat = vec![
                            vec![1, x1, y1],
                            vec![1, x2, y2],
                            vec![1, xr, neg_mod(yr, curve.p)],
                        ];
                        if rank_mod_p(mat, curve.p) == 3 {
                            p1b_non_rank3 += 1;
                        }
                        p1b_non_total += 1;
                        non_done += 1;
                    }
                }
            }
        }
    }

    // ========================================================================
    // PANEL 2: Exact Rank & Determinant Spectrum of M_3(x_Q) and S_4 Slices
    // ========================================================================
    let mut rng_c2 = SplitMix64::new(cfg.stream("panel2_curve_gen"));
    let mut rng_m3 = SplitMix64::new(cfg.stream("panel2_m3_samples"));
    let mut rng_s4 = SplitMix64::new(cfg.stream("panel2_s4_pairs"));

    let mut p2_curves_vec = Vec::new();
    let mut p2_curve_rows = Vec::new();

    let mut m3_curve_pts_total = 0usize;
    let mut m3_curve_pts_rank3 = 0usize;
    let mut m3_field_x_total = 0usize;
    let mut m3_field_x_rank3 = 0usize;
    let mut m3_field_x_rank2_on_twist = 0usize;
    let mut m3_det_id_checks = 0usize;
    let mut m3_det_id_ok = 0usize;
    let mut m3_quad_checks = 0usize;
    let mut m3_quad_ok = 0usize;
    let mut m3_exh_curves = 0usize;
    let mut m3_exh_max_roots = 0usize;
    let mut m3_exh_on_curve_roots = 0usize;

    let mut s4_pairs_total = 0usize;
    let mut s4_5x5_eval_ok = 0usize;
    let mut s4_6x6_eval_ok = 0usize;
    let mut s4_5x5_full_rank = 0usize;
    let mut s4_6x6_full_rank = 0usize;
    let mut s4_5x5_rank_hist: [usize; 6] = [0; 6];
    let mut s4_6x6_rank_hist: [usize; 7] = [0; 7];

    for &bits in &cfg.panel2_bit_lengths {
        for ci in 0..cfg.panel2_curves_per_bit {
            let curve = generate_prime_order_curve(bits, ci == 3, &mut rng_c2);
            let p = curve.p;
            let mut c_m3_rk3 = 0usize;
            let mut f_m3_rk3 = 0usize;
            let mut c_s4_5_full = 0usize;
            let mut c_s4_6_full = 0usize;

            // Sample affine curve points Q in E(F_p)
            for _ in 0..cfg.m3_curve_points_per_curve {
                let EcPoint::Affine(xq, _) = curve.random_point(&mut rng_m3) else {
                    unreachable!()
                };
                let m3 = m3_matrix(curve.a, curve.b, xq, p);
                let det = det3_mod_p(&m3, p);
                let psi4 = psi4_reduced(curve.a, curve.b, xq, p);
                m3_det_id_checks += 1;
                if det == psi4 {
                    m3_det_id_ok += 1;
                }
                let x1 = rng_m3.range(p);
                let x2 = rng_m3.range(p);
                m3_quad_checks += 1;
                if s3_eval(curve.a, curve.b, x1, x2, xq, p) == m3_quad_eval(&m3, x1, x2, p) {
                    m3_quad_ok += 1;
                }
                let rk = rank_mod_p(m3.iter().map(|r| r.to_vec()).collect(), p);
                m3_curve_pts_total += 1;
                if rk == 3 {
                    m3_curve_pts_rank3 += 1;
                    c_m3_rk3 += 1;
                }
            }

            // Sample uniform field abscissas x in F_p (includes twist abscissas)
            for _ in 0..cfg.m3_field_abscissas_per_curve {
                let x = rng_m3.range(p);
                let m3 = m3_matrix(curve.a, curve.b, x, p);
                let det = det3_mod_p(&m3, p);
                let psi4 = psi4_reduced(curve.a, curve.b, x, p);
                m3_det_id_checks += 1;
                if det == psi4 {
                    m3_det_id_ok += 1;
                }
                let rk = rank_mod_p(m3.iter().map(|r| r.to_vec()).collect(), p);
                m3_field_x_total += 1;
                if rk == 3 {
                    m3_field_x_rank3 += 1;
                    f_m3_rk3 += 1;
                } else if rk == 2 && curve.lift_x(x).is_none() {
                    m3_field_x_rank2_on_twist += 1;
                }
            }

            // Exhaustive root count of psi4_reduced over F_p for b <= 15
            let mut exh_roots = -1i64;
            if bits <= cfg.m3_exhaustive_max_bits {
                m3_exh_curves += 1;
                let mut cnt = 0usize;
                for x in 0..p {
                    if psi4_reduced(curve.a, curve.b, x, p) == 0 {
                        cnt += 1;
                        if curve.lift_x(x).is_some() {
                            m3_exh_on_curve_roots += 1;
                        }
                    }
                }
                m3_exh_max_roots = m3_exh_max_roots.max(cnt);
                exh_roots = cnt as i64;
            }

            // S_4 matrix slices: 5x5 unique bilinear & 6x6 symmetric Gram
            for _ in 0..cfg.s4_pairs_per_curve {
                let EcPoint::Affine(x3, _) = curve.random_point(&mut rng_s4) else {
                    unreachable!()
                };
                let EcPoint::Affine(xq, _) = curve.random_point(&mut rng_s4) else {
                    unreachable!()
                };
                let x1 = rng_s4.range(p);
                let x2 = rng_s4.range(p);
                let direct = s4_eval_resultant(curve.a, curve.b, x1, x2, x3, xq, p);

                let m5 = m4_matrix_5x5(curve.a, curve.b, x3, xq, p);
                if m4_5x5_eval(&m5, x1, x2, p) == direct {
                    s4_5x5_eval_ok += 1;
                }
                let r5 = rank_mod_p(m5.iter().map(|r| r.to_vec()).collect(), p);
                s4_5x5_rank_hist[r5] += 1;
                if r5 == 5 {
                    s4_5x5_full_rank += 1;
                    c_s4_5_full += 1;
                }

                let m6 = m4_matrix_6x6_sym(curve.a, curve.b, x3, xq, p);
                if m4_6x6_eval(&m6, x1, x2, p) == direct {
                    s4_6x6_eval_ok += 1;
                }
                let r6 = rank_mod_p(m6.iter().map(|r| r.to_vec()).collect(), p);
                s4_6x6_rank_hist[r6] += 1;
                if r6 == 6 {
                    s4_6x6_full_rank += 1;
                    c_s4_6_full += 1;
                }
                s4_pairs_total += 1;
            }

            p2_curve_rows.push(format!(
                "    {{\"bits\": {bits}, \"p\": {p}, \"A\": {}, \"B\": {}, \"N\": {}, \"is_j0\": {}, \"m3_curve_rk3\": {c_m3_rk3}, \"m3_field_rk3\": {f_m3_rk3}, \"exh_psi4_roots\": {exh_roots}, \"s4_5x5_full\": {c_s4_5_full}, \"s4_6x6_full\": {c_s4_6_full}}}",
                curve.a, curve.b, curve.order, curve.is_j0
            ));
            p2_curves_vec.push(curve);
        }
    }

    // ========================================================================
    // PANEL 3: Live msolve 0.11.0 F4 Comparison + MITM + Matched W=16 Rho
    // ========================================================================
    let mut rng_c3 = SplitMix64::new(cfg.stream("panel3_curve_gen"));
    let mut rng_t3 = SplitMix64::new(cfg.stream("panel3_targets"));
    let mut rng_rho = SplitMix64::new(cfg.stream("panel3_rho_walks"));

    let mut p3_instance_rows = Vec::new();
    let mut p3_raw_ks_diag_rows = Vec::new();
    let mut p3_total_instances = 0usize;
    let mut p3_total_msolve_runs = 0usize;
    let mut p3_parity_ok = 0usize;
    let mut p3_censored_runs = 0usize;
    let mut p3_rho_small_solves = 0usize;
    let mut p3_rho_small_verified = 0usize;
    let mut p3_small_curves_json = Vec::new();

    struct FbRow {
        s3_c: f64,
        ks_c: f64,
        sm_c: f64,
        sy_c: f64,
        s3_d: u32,
        ks_d: u32,
        sm_d: u32,
        sy_d: u32,
        s3_ms: f64,
        ks_ms: f64,
        sm_ms: f64,
        sy_ms: f64,
        mitm_us: f64,
    }
    // Aggregate per-|B| metrics
    let mut by_fb: HashMap<usize, Vec<FbRow>> = HashMap::new();

    for &p in &cfg.panel3_primes {
        let curve = find_prime_order_curve_for_p(p, false, &mut rng_c3);
        let all_pts = collect_distinct_x_points(&curve);

        // Matched W=16 Pollard rho on this small prime curve
        let mut rho_ops_c = Vec::new();
        let mut rho_us_c = Vec::new();
        for _ in 0..cfg.rho_targets_per_small_curve {
            let k = rng_rho.range_nonzero(curve.order);
            let q = curve.mul(curve.gen, k);
            let res = pollard_rho_w_brent(&curve, q, k, cfg.rho_walk_width, &mut rng_rho);
            p3_rho_small_solves += 1;
            if res.verified {
                p3_rho_small_verified += 1;
            }
            rho_ops_c.push(res.group_ops as f64);
            rho_us_c.push(res.wall_us);
        }
        p3_small_curves_json.push(format!(
            "    {{\"p\": {p}, \"A\": {}, \"B\": {}, \"N\": {}, \"rho_mean_ops\": {:.2}, \"rho_mean_us\": {:.2}}}",
            curve.a, curve.b, curve.order, mean(&rho_ops_c), mean(&rho_us_c)
        ));

        for &bsize in &cfg.panel3_fb_sizes {
            let fb: Vec<(u64, u64)> = all_pts[..bsize].to_vec();
            let fb_xs: Vec<u64> = fb.iter().map(|&(x, _)| x).collect();
            let fb_map: HashMap<u64, u64> = fb.iter().copied().collect();
            let bc = poly_coeffs_from_roots(&fb_xs, p);
            let pb1 = format_univariate(&bc, "x1", p);
            let pb2 = format_univariate(&bc, "x2", p);

            let mut done = 0usize;
            let mut used_q = BTreeSet::new();
            while done < cfg.panel3_instances_per_cell {
                let i1 = rng_t3.range(bsize as u64) as usize;
                let i2 = rng_t3.range(bsize as u64) as usize;
                if i1 == i2 {
                    continue;
                }
                let p1 = EcPoint::Affine(
                    fb[i1].0,
                    if rng_t3.next_u64() & 1 == 0 {
                        fb[i1].1
                    } else {
                        neg_mod(fb[i1].1, p)
                    },
                );
                let p2 = EcPoint::Affine(
                    fb[i2].0,
                    if rng_t3.next_u64() & 1 == 0 {
                        fb[i2].1
                    } else {
                        neg_mod(fb[i2].1, p)
                    },
                );
                let q = curve.add(p1, p2);
                let EcPoint::Affine(xq, yq) = q else {
                    continue;
                };
                if used_q.contains(&xq) || yq == 0 {
                    continue;
                }
                let (mitm_sols, mitm_ops, mitm_us) = solve_mitm_distinct(&curve, &fb, q);
                if mitm_sols.is_empty() || !secant_charts_nondegenerate(&curve, &fb_map, q, &mitm_sols)
                {
                    continue;
                }
                used_q.insert(xq);

                // 1. Direct S_3 (2 vars)
                let s3_vars = vec!["x1".to_string(), "x2".to_string()];
                let s3_polys = vec![format_s3_poly(curve.a, curve.b, xq, p), pb1.clone(), pb2.clone()];
                let r_s3 = run_msolve_f4(&s3_vars, p, &s3_polys, cfg.msolve_timeout_ms);

                // 2. KS Collinear-Secant MinRank (7 vars: x1, y1, x2, y2, k1, k2, w)
                let ks_vars: Vec<String> = ["x1", "y1", "x2", "y2", "k1", "k2", "w"]
                    .iter()
                    .map(|s| s.to_string())
                    .collect();
                let ks_polys = vec![
                    "k1*x1 + k2*y1 + 1".to_string(),
                    "k1*x2 + k2*y2 + 1".to_string(),
                    format!("{xq}*k1 + {}*k2 + 1", neg_mod(yq, p)),
                    format!("y1^2 + {}*x1^3 + {}*x1 + {}", p - 1, neg_mod(curve.a, p), neg_mod(curve.b, p)),
                    format!("y2^2 + {}*x2^3 + {}*x2 + {}", p - 1, neg_mod(curve.a, p), neg_mod(curve.b, p)),
                    format!("w*x1 + {}*w*x2 + {}", p - 1, p - 1),
                    pb1.clone(),
                    pb2.clone(),
                ];
                let r_ks = run_msolve_f4(&ks_vars, p, &ks_polys, cfg.msolve_timeout_ms);

                // 3. SM Collinear-Secant MinRank (8 vars: x1, y1, x2, y2, c0, c1, c2, w)
                let sm_vars: Vec<String> = ["x1", "y1", "x2", "y2", "c0", "c1", "c2", "w"]
                    .iter()
                    .map(|s| s.to_string())
                    .collect();
                let sm_polys = vec![
                    format!("c0 + {}*x1*c1 + y1*c2", p - 1),
                    format!("c0 + {}*x2*c1 + y2*c2", p - 1),
                    format!("c0 + {}*c1 + {}*c2", neg_mod(xq, p), neg_mod(yq, p)),
                    format!("c0 + 2*c1 + 3*c2 + {}", p - 1),
                    format!("y1^2 + {}*x1^3 + {}*x1 + {}", p - 1, neg_mod(curve.a, p), neg_mod(curve.b, p)),
                    format!("y2^2 + {}*x2^3 + {}*x2 + {}", p - 1, neg_mod(curve.a, p), neg_mod(curve.b, p)),
                    format!("w*x1 + {}*w*x2 + {}", p - 1, p - 1),
                    pb1.clone(),
                    pb2.clone(),
                ];
                let r_sm = run_msolve_f4(&sm_vars, p, &sm_polys, cfg.msolve_timeout_ms);

                // 4. Sylvester-Resultant MinRank (|B| + 3 vars)
                let (sylv_vars, sylv_polys) = build_sylvester_msolve_system(&curve, xq, &bc, &pb2);
                let r_sylv = run_msolve_f4(&sylv_vars, p, &sylv_polys, cfg.msolve_timeout_ms);

                p3_total_msolve_runs += 4;
                for r in [&r_s3, &r_ks, &r_sm, &r_sylv] {
                    if r.censored {
                        p3_censored_runs += 1;
                    }
                }

                // Exact solution-set parity check across all uncensored solvers
                let s3_ok = r_s3.censored || recover_set_s3(&r_s3, &fb_xs) == mitm_sols;
                let ks_ok = r_ks.censored || recover_set_ks(&curve, &r_ks, &fb, xq, yq) == mitm_sols;
                let sm_ok = r_sm.censored || recover_set_sm(&curve, &r_sm, &fb, xq, yq) == mitm_sols;
                let sylv_ok = r_sylv.censored || recover_set_sylvester(&curve, &r_sylv, &fb_xs) == mitm_sols;
                let all_parity = s3_ok && ks_ok && sm_ok && sylv_ok;
                if all_parity {
                    p3_parity_ok += 1;
                }

                // Raw unfiltered KS diagnostic (6 vars, no w*(x1-x2)-1) on first instance at p=307
                if p == 307 && done == 0 {
                    let raw_vars: Vec<String> = ["x1", "y1", "x2", "y2", "k1", "k2"]
                        .iter()
                        .map(|s| s.to_string())
                        .collect();
                    let raw_polys = vec![
                        "k1*x1 + k2*y1 + 1".to_string(),
                        "k1*x2 + k2*y2 + 1".to_string(),
                        format!("{xq}*k1 + {}*k2 + 1", neg_mod(yq, p)),
                        format!("y1^2 + {}*x1^3 + {}*x1 + {}", p - 1, neg_mod(curve.a, p), neg_mod(curve.b, p)),
                        format!("y2^2 + {}*x2^3 + {}*x2 + {}", p - 1, neg_mod(curve.a, p), neg_mod(curve.b, p)),
                        pb1.clone(),
                        pb2.clone(),
                    ];
                    let r_raw = run_msolve_f4(&raw_vars, p, &raw_polys, cfg.msolve_timeout_ms);
                    // Count how many diagonal points P1 == P2 in B vanish on raw KS basis!
                    let mut spurious_diag = 0usize;
                    let neg_yq = neg_mod(yq, p);
                    for &(xd, yda) in &fb {
                        for yd in [yda, neg_mod(yda, p)] {
                            let c0 = sub_mod(mul_mod(xd, neg_yq, p), mul_mod(yd, xq, p), p);
                            if c0 == 0 {
                                continue;
                            }
                            let c1 = sub_mod(neg_yq, yd, p);
                            let c2 = sub_mod(xq, xd, p);
                            let inv_c0 = inv_mod(c0, p);
                            let k1 = mul_mod(neg_mod(c1, p), inv_c0, p);
                            let k2 = mul_mod(c2, inv_c0, p);
                            if basis_vanishes_at(&r_raw, &[xd, yd, xd, yd, k1, k2]) {
                                spurious_diag += 1;
                            }
                        }
                    }
                    p3_raw_ks_diag_rows.push(format!(
                        "    {{\"p\": {p}, \"fb_size\": {bsize}, \"d_f4\": {}, \"peak_cells\": {}, \"wall_ms\": {:.2}, \"spurious_diag_hits\": {spurious_diag}, \"expected_diag_max\": {}}}",
                        r_raw.max_f4_degree, r_raw.peak_f4_cells, r_raw.wall_ms, 2 * bsize
                    ));
                }

                by_fb.entry(bsize).or_default().push(FbRow {
                    s3_c: r_s3.peak_f4_cells as f64,
                    ks_c: r_ks.peak_f4_cells as f64,
                    sm_c: r_sm.peak_f4_cells as f64,
                    sy_c: r_sylv.peak_f4_cells as f64,
                    s3_d: r_s3.max_f4_degree,
                    ks_d: r_ks.max_f4_degree,
                    sm_d: r_sm.max_f4_degree,
                    sy_d: r_sylv.max_f4_degree,
                    s3_ms: r_s3.wall_ms,
                    ks_ms: r_ks.wall_ms,
                    sm_ms: r_sm.wall_ms,
                    sy_ms: r_sylv.wall_ms,
                    mitm_us,
                });

                p3_instance_rows.push(format!(
                    "    {{\"p\": {p}, \"fb_size\": {bsize}, \"idx\": {done}, \"xQ\": {xq}, \"n_sols\": {}, \"parity_ok\": {all_parity}, \"s3\": {{\"d_f4\": {}, \"peak_cells\": {}, \"wall_ms\": {:.2}, \"censored\": {}}}, \"ks\": {{\"d_f4\": {}, \"peak_cells\": {}, \"wall_ms\": {:.2}, \"censored\": {}}}, \"sm\": {{\"d_f4\": {}, \"peak_cells\": {}, \"wall_ms\": {:.2}, \"censored\": {}}}, \"sylv\": {{\"d_f4\": {}, \"peak_cells\": {}, \"wall_ms\": {:.2}, \"censored\": {}}}, \"mitm\": {{\"ec_ops\": {mitm_ops}, \"wall_us\": {:.2}}}}}",
                    mitm_sols.len(),
                    r_s3.max_f4_degree, r_s3.peak_f4_cells, r_s3.wall_ms, r_s3.censored,
                    r_ks.max_f4_degree, r_ks.peak_f4_cells, r_ks.wall_ms, r_ks.censored,
                    r_sm.max_f4_degree, r_sm.peak_f4_cells, r_sm.wall_ms, r_sm.censored,
                    r_sylv.max_f4_degree, r_sylv.peak_f4_cells, r_sylv.wall_ms, r_sylv.censored,
                    mitm_us,
                ));
                p3_total_instances += 1;
                done += 1;
            }
        }
    }

    // Matched W=16 Pollard rho scaling across the 32 prime-order 12..20b curves from Panel 2
    let mut rho_12_20_by_bits: HashMap<u32, Vec<(f64, f64, f64)>> = HashMap::new();
    let mut rho_12_20_total = 0usize;
    let mut rho_12_20_verified = 0usize;
    let mut rho_12_20_restarts = 0u64;
    for curve in &p2_curves_vec {
        let k = rng_rho.range_nonzero(curve.order);
        let q = curve.mul(curve.gen, k);
        let res = pollard_rho_w_brent(curve, q, k, cfg.rho_walk_width, &mut rng_rho);
        rho_12_20_total += 1;
        if res.verified {
            rho_12_20_verified += 1;
        }
        rho_12_20_restarts += res.restarts;
        rho_12_20_by_bits
            .entry(curve.bits)
            .or_default()
            .push((res.group_ops as f64, res.s_rho, res.wall_us));
    }

    let mut rho_bits_xs = Vec::new();
    let mut rho_bits_ys = Vec::new();
    let mut rho_bits_rows = Vec::new();
    for &bits in &cfg.panel2_bit_lengths {
        let v = &rho_12_20_by_bits[&bits];
        let ops_m = mean(&v.iter().map(|x| x.0).collect::<Vec<_>>());
        let s_m = mean(&v.iter().map(|x| x.1).collect::<Vec<_>>());
        let us_m = mean(&v.iter().map(|x| x.2).collect::<Vec<_>>());
        rho_bits_xs.push(f64::from(bits));
        rho_bits_ys.push(ops_m.log2());
        rho_bits_rows.push(format!(
            "    {{\"bits\": {bits}, \"curves\": {}, \"mean_ops\": {:.2}, \"mean_s_rho\": {:.4}, \"mean_wall_us\": {:.2}}}",
            v.len(), ops_m, s_m, us_m
        ));
    }
    let rho_ols_slope = ols_slope(&rho_bits_xs, &rho_bits_ys);

    let mut fb_summary_rows = Vec::new();
    let mut ks_blowup_b10 = 0.0;
    let mut sm_blowup_b10 = 0.0;
    let mut sylv_blowup_b10 = 0.0;
    for &bsize in &cfg.panel3_fb_sizes {
        let rows = &by_fb[&bsize];
        let s3_c = mean(&rows.iter().map(|x| x.s3_c).collect::<Vec<_>>());
        let ks_c = mean(&rows.iter().map(|x| x.ks_c).collect::<Vec<_>>());
        let sm_c = mean(&rows.iter().map(|x| x.sm_c).collect::<Vec<_>>());
        let sy_c = mean(&rows.iter().map(|x| x.sy_c).collect::<Vec<_>>());
        let s3_d = mean(&rows.iter().map(|x| f64::from(x.s3_d)).collect::<Vec<_>>());
        let ks_d = mean(&rows.iter().map(|x| f64::from(x.ks_d)).collect::<Vec<_>>());
        let sm_d = mean(&rows.iter().map(|x| f64::from(x.sm_d)).collect::<Vec<_>>());
        let sy_d = mean(&rows.iter().map(|x| f64::from(x.sy_d)).collect::<Vec<_>>());
        let s3_ms = mean(&rows.iter().map(|x| x.s3_ms).collect::<Vec<_>>());
        let ks_ms = mean(&rows.iter().map(|x| x.ks_ms).collect::<Vec<_>>());
        let sm_ms = mean(&rows.iter().map(|x| x.sm_ms).collect::<Vec<_>>());
        let sy_ms = mean(&rows.iter().map(|x| x.sy_ms).collect::<Vec<_>>());
        let mitm_us = mean(&rows.iter().map(|x| x.mitm_us).collect::<Vec<_>>());
        let ks_ratio = ks_c / s3_c;
        let sm_ratio = sm_c / s3_c;
        let sy_ratio = sy_c / s3_c;
        if bsize == 10 {
            ks_blowup_b10 = ks_ratio;
            sm_blowup_b10 = sm_ratio;
            sylv_blowup_b10 = sy_ratio;
        }
        fb_summary_rows.push(format!(
            "    {{\"fb_size\": {bsize}, \"instances\": {}, \"s3_mean_df4\": {s3_d:.2}, \"ks_mean_df4\": {ks_d:.2}, \"sm_mean_df4\": {sm_d:.2}, \"sylv_mean_df4\": {sy_d:.2}, \"s3_mean_cells\": {s3_c:.1}, \"ks_mean_cells\": {ks_c:.1}, \"sm_mean_cells\": {sm_c:.1}, \"sylv_mean_cells\": {sy_c:.1}, \"ks_over_s3_cells\": {ks_ratio:.2}, \"sm_over_s3_cells\": {sm_ratio:.2}, \"sylv_over_s3_cells\": {sy_ratio:.2}, \"s3_mean_ms\": {s3_ms:.2}, \"ks_mean_ms\": {ks_ms:.2}, \"sm_mean_ms\": {sm_ms:.2}, \"sylv_mean_ms\": {sy_ms:.2}, \"mitm_mean_us\": {mitm_us:.2}}}",
            rows.len()
        ));
    }

    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Emit clean deterministic JSON
    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-MINRANK-SUPPORT-MINORS-SEMAEV-20261225\",\n");
    json.push_str("  \"expspec_id\": \"EXP-PMSM-001\",\n");
    json.push_str(&format!("  \"total_wall_s\": {total_wall_s:.4},\n"));

    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!("    \"planted_minrank_total\": {p1a_total},\n"));
    json.push_str(&format!("    \"planted_sm_recovered\": {p1a_sm_ok},\n"));
    json.push_str(&format!("    \"planted_ks_recovered\": {p1a_ks_ok},\n"));
    json.push_str(&format!("    \"planted_ks_censored\": {p1a_ks_censored},\n"));
    json.push_str(&format!("    \"underdet_config\": [{um}, {un}, {ur}, {uk}],\n"));
    json.push_str(&format!("    \"underdet_sm_rows\": {ud_sm_rows},\n"));
    json.push_str(&format!("    \"underdet_sm_cols\": {ud_sm_cols},\n"));
    json.push_str(&format!("    \"underdet_all_ker_gt1\": {ud_all_gt1},\n"));
    json.push_str(&format!("    \"underdet_mean_ker_dim\": {ud_mean_ker:.2},\n"));
    json.push_str(&format!("    \"collinear_curves\": {p1b_curves},\n"));
    json.push_str(&format!("    \"collinear_relations_total\": {p1b_rel_total},\n"));
    json.push_str(&format!("    \"collinear_relations_rank2\": {p1b_rel_rank2},\n"));
    json.push_str(&format!("    \"collinear_nonrelations_total\": {p1b_non_total},\n"));
    json.push_str(&format!("    \"collinear_nonrelations_rank3\": {p1b_non_rank3}\n"));
    json.push_str("  },\n");
    json.push_str("  \"panel1a_configs\": [\n");
    json.push_str(&p1a_cfg_rows.join(",\n"));
    json.push_str("\n  ],\n");

    let m3_curve_rate = (m3_curve_pts_rank3 as f64) / (m3_curve_pts_total as f64);
    let m3_field_rate = (m3_field_x_rank3 as f64) / (m3_field_x_total as f64);
    let s4_5_rate = (s4_5x5_full_rank as f64) / (s4_pairs_total as f64);
    let s4_6_rate = (s4_6x6_full_rank as f64) / (s4_pairs_total as f64);
    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p2_curves_vec.len()));
    json.push_str(&format!("    \"m3_det_identity_checks\": {m3_det_id_checks},\n"));
    json.push_str(&format!("    \"m3_det_identity_ok\": {m3_det_id_ok},\n"));
    json.push_str(&format!("    \"m3_quad_identity_checks\": {m3_quad_checks},\n"));
    json.push_str(&format!("    \"m3_quad_identity_ok\": {m3_quad_ok},\n"));
    json.push_str(&format!("    \"m3_curve_points_total\": {m3_curve_pts_total},\n"));
    json.push_str(&format!("    \"m3_curve_points_rank3\": {m3_curve_pts_rank3},\n"));
    json.push_str(&format!("    \"m3_curve_rank3_rate\": {m3_curve_rate:.6},\n"));
    json.push_str(&format!("    \"m3_field_abscissas_total\": {m3_field_x_total},\n"));
    json.push_str(&format!("    \"m3_field_abscissas_rank3\": {m3_field_x_rank3},\n"));
    json.push_str(&format!("    \"m3_field_rank3_rate\": {m3_field_rate:.6},\n"));
    json.push_str(&format!("    \"m3_field_rank2_on_twist\": {m3_field_x_rank2_on_twist},\n"));
    json.push_str(&format!("    \"m3_exhaustive_curves\": {m3_exh_curves},\n"));
    json.push_str(&format!("    \"m3_exhaustive_max_roots\": {m3_exh_max_roots},\n"));
    json.push_str(&format!("    \"m3_exhaustive_on_curve_roots\": {m3_exh_on_curve_roots},\n"));
    json.push_str(&format!("    \"s4_pairs_total\": {s4_pairs_total},\n"));
    json.push_str(&format!("    \"s4_5x5_eval_ok\": {s4_5x5_eval_ok},\n"));
    json.push_str(&format!("    \"s4_6x6_eval_ok\": {s4_6x6_eval_ok},\n"));
    json.push_str(&format!("    \"s4_5x5_full_rank\": {s4_5x5_full_rank},\n"));
    json.push_str(&format!("    \"s4_5x5_full_rank_rate\": {s4_5_rate:.6},\n"));
    json.push_str(&format!("    \"s4_6x6_full_rank\": {s4_6x6_full_rank},\n"));
    json.push_str(&format!("    \"s4_6x6_full_rank_rate\": {s4_6_rate:.6},\n"));
    json.push_str(&format!("    \"s4_5x5_rank_hist\": {:?},\n", s4_5x5_rank_hist));
    json.push_str(&format!("    \"s4_6x6_rank_hist\": {:?}\n", s4_6x6_rank_hist));
    json.push_str("  },\n");
    json.push_str("  \"panel2_curves\": [\n");
    json.push_str(&p2_curve_rows.join(",\n"));
    json.push_str("\n  ],\n");

    json.push_str("  \"panel3_summary\": {\n");
    json.push_str(&format!("    \"total_instances\": {p3_total_instances},\n"));
    json.push_str(&format!("    \"total_msolve_runs\": {p3_total_msolve_runs},\n"));
    json.push_str(&format!("    \"censored_runs\": {p3_censored_runs},\n"));
    json.push_str(&format!("    \"parity_ok\": {p3_parity_ok},\n"));
    json.push_str(&format!("    \"ks_over_s3_cells_b10\": {ks_blowup_b10:.2},\n"));
    json.push_str(&format!("    \"sm_over_s3_cells_b10\": {sm_blowup_b10:.2},\n"));
    json.push_str(&format!("    \"sylv_over_s3_cells_b10\": {sylv_blowup_b10:.2},\n"));
    json.push_str(&format!("    \"rho_small_solves\": {p3_rho_small_solves},\n"));
    json.push_str(&format!("    \"rho_small_verified\": {p3_rho_small_verified},\n"));
    json.push_str(&format!("    \"rho_12_20_solves\": {rho_12_20_total},\n"));
    json.push_str(&format!("    \"rho_12_20_verified\": {rho_12_20_verified},\n"));
    json.push_str(&format!("    \"rho_12_20_restarts\": {rho_12_20_restarts},\n"));
    json.push_str(&format!("    \"rho_total_solves\": {},\n", p3_rho_small_solves + rho_12_20_total));
    json.push_str(&format!("    \"rho_total_verified\": {},\n", p3_rho_small_verified + rho_12_20_verified));
    json.push_str(&format!("    \"rho_12_20_ols_slope\": {rho_ols_slope:.4}\n"));
    json.push_str("  },\n");
    json.push_str("  \"panel3_by_fb_size\": [\n");
    json.push_str(&fb_summary_rows.join(",\n"));
    json.push_str("\n  ],\n");
    json.push_str("  \"panel3_small_curves\": [\n");
    json.push_str(&p3_small_curves_json.join(",\n"));
    json.push_str("\n  ],\n");
    json.push_str("  \"panel3_raw_ks_diag\": [\n");
    json.push_str(&p3_raw_ks_diag_rows.join(",\n"));
    json.push_str("\n  ],\n");
    json.push_str("  \"panel3_rho_12_20_by_bits\": [\n");
    json.push_str(&rho_bits_rows.join(",\n"));
    json.push_str("\n  ],\n");
    json.push_str("  \"panel3_instances\": [\n");
    json.push_str(&p3_instance_rows.join(",\n"));
    json.push_str("\n  ]\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).map_err(|e| format!("mkdir: {e}"))?;
    }
    fs::write(&out_path, json).map_err(|e| format!("write {out_path}: {e}"))?;
    println!(
        "Wave 62A complete in {total_wall_s:.2}s | P1A SM={p1a_sm_ok}/{p1a_total} KS={p1a_ks_ok}/{p1a_total} | P1B rel={p1b_rel_rank2}/{p1b_rel_total} non={p1b_non_rank3}/{p1b_non_total} | P2 M3_curve={m3_curve_pts_rank3}/{m3_curve_pts_total} M3_field={m3_field_x_rank3}/{m3_field_x_total} S4_5x5={s4_5x5_full_rank}/{s4_pairs_total} S4_6x6={s4_6x6_full_rank}/{s4_pairs_total} | P3 parity={p3_parity_ok}/{p3_total_instances} censored={p3_censored_runs} KS/S3(B=10)={ks_blowup_b10:.1}x SM/S3(B=10)={sm_blowup_b10:.1}x Sylv/S3(B=10)={sylv_blowup_b10:.1}x | rho={}/{}",
        p3_rho_small_verified + rho_12_20_verified,
        p3_rho_small_solves + rho_12_20_total
    );
    Ok(())
}
