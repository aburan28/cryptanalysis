#![forbid(unsafe_code)]

mod arith;
mod curve;
mod poly;
mod resultant;

use std::collections::{BTreeMap, HashMap, HashSet};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use arith::{
    add_mod, gen_prime_bits, is_prime, mul_mod, neg_mod, ols_fit, rank_mod,
    solve_linear_mod_prime, sub_mod, OpCounter, SplitMix64,
};
use curve::{build_s3_pair_table, pollard_rho_negation_w16, Curve, Point};
use poly::{BiPoly, Poly};
use resultant::{
    bezout_resultant_y, dixon_resultant_2var, sylvester_resultant_y, ParamBiPoly,
};

fn parse_seed_streams(json_text: &str) -> BTreeMap<String, u64> {
    let mut map = BTreeMap::new();
    for line in json_text.lines() {
        let trimmed = line.trim().trim_end_matches(',');
        if let Some((k_part, v_part)) = trimmed.split_once(':') {
            let k = k_part.trim().trim_matches('"');
            let v_str = v_part.trim();
            if let Ok(v) = v_str.parse::<u64>() {
                map.insert(k.to_string(), v);
            }
        }
    }
    map
}

fn get_seed(streams: &BTreeMap<String, u64>, key: &str) -> u64 {
    *streams
        .get(key)
        .unwrap_or_else(|| panic!("missing seed stream '{}'", key))
}

fn ceil_nth_root(p: u64, m: u32) -> usize {
    let mut r = (p as f64).powf(1.0 / (m as f64)).floor() as u64;
    while r.saturating_pow(m) < p {
        r += 1;
    }
    while r > 1 && (r - 1).saturating_pow(m) >= p {
        r -= 1;
    }
    r as usize
}

/// Generate a random bivariate polynomial `f(x, y)` of exact bidegree `(dx, dy)` with
/// nonzero `y^dy` leading coefficient at all tested points, shifted to vanish at `(x0, y0)`.
fn random_bipoly_with_root(
    dx: usize,
    dy: usize,
    x0: u64,
    y0: u64,
    p: u64,
    rng: &mut SplitMix64,
) -> BiPoly {
    let mut grid = vec![vec![0u64; dx + 1]; dy + 1];
    for (iy, row) in grid.iter_mut().enumerate().take(dy + 1) {
        for slot in row.iter_mut().take(dx + 1) {
            *slot = rng.gen_range(p);
        }
        // Ensure exact degree in x on top y-row and nonzero leading y term.
        if iy == dy {
            row[dx] = 1 + rng.gen_range(p - 1);
            row[0] = 1 + rng.gen_range(p - 1);
        }
    }
    let tmp = BiPoly::from_grid(&grid, p);
    let val = tmp.eval_xy(x0, y0);
    grid[0][0] = sub_mod(grid[0][0], val, p);
    let res = BiPoly::from_grid(&grid, p);
    debug_assert_eq!(res.eval_xy(x0, y0), 0);
    res
}

fn json_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{:.6}", v)
    } else {
        "null".to_string()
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
            other => panic!("unknown arg: {}", other),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t_start = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let streams = parse_seed_streams(&seeds_text);

    // =========================================================================
    // PANEL 1A: Positive Control A - 48 random bivariate systems (2,2),(3,3),(4,4)
    // =========================================================================
    let mut rng_p1a_p = SplitMix64::new(get_seed(&streams, "panel1a_bivariate_primes"));
    let mut rng_p1a_f = SplitMix64::new(get_seed(&streams, "panel1a_bivariate_polys"));
    let p1a_bits = [12u32, 14, 16, 18];
    let p1a_degs = [(2usize, 2usize), (3, 3), (4, 4)];
    let mut p1a_rows = Vec::new();
    let mut p1a_recovered = 0usize;
    let mut p1a_syl_bez_agree = 0usize;
    let mut p1a_all_roots_valid = true;
    let mut p1a_logp_d3 = Vec::new();
    let mut p1a_logops_d3 = Vec::new();
    let mut p1a_logp_all = Vec::new();
    let mut p1a_logops_all = Vec::new();

    for &bits in &p1a_bits {
        for pidx in 0..4usize {
            let p = gen_prime_bits(&mut rng_p1a_p, bits);
            for &(dx, dy) in &p1a_degs {
                let x_star = rng_p1a_f.gen_range(p);
                let y_star = rng_p1a_f.gen_range(p);
                let (f, g, syl_res, bez_res, syl_dim, bez_dim, syl_ops, bez_ops) = loop {
                    let f = random_bipoly_with_root(dx, dy, x_star, y_star, p, &mut rng_p1a_f);
                    let g = random_bipoly_with_root(dx, dy, x_star, y_star, p, &mut rng_p1a_f);
                    let mut s_ops = OpCounter::default();
                    let (s_res, s_dim) = sylvester_resultant_y(&f, &g, &mut s_ops);
                    if s_res.is_zero() {
                        continue;
                    }
                    let mut b_ops = OpCounter::default();
                    let (b_res, b_dim) = bezout_resultant_y(&f, &g, &mut b_ops);
                    break (f, g, s_res, b_res, s_dim, b_dim, s_ops, b_ops);
                };
                let agree = syl_res.proportional_eq(&bez_res);
                if agree {
                    p1a_syl_bez_agree += 1;
                }
                let mut root_ops = OpCounter::default();
                let x_roots = syl_res.find_roots_fp(&mut rng_p1a_f, &mut root_ops);
                let mut recovered_star = false;
                let mut total_common_roots = 0usize;
                for &xr in &x_roots {
                    let fx = f.eval_x(xr, &mut root_ops);
                    let gx = g.eval_x(xr, &mut root_ops);
                    let gy = Poly::gcd(&fx, &gx, &mut root_ops);
                    let y_roots = gy.find_roots_fp(&mut rng_p1a_f, &mut root_ops);
                    for &yr in &y_roots {
                        if f.eval_xy(xr, yr) != 0 || g.eval_xy(xr, yr) != 0 {
                            p1a_all_roots_valid = false;
                        }
                        total_common_roots += 1;
                        if xr == x_star && yr == y_star {
                            recovered_star = true;
                        }
                    }
                }
                if recovered_star {
                    p1a_recovered += 1;
                }
                let total_ops = syl_ops.total() + root_ops.total();
                p1a_logp_all.push((p as f64).log2());
                p1a_logops_all.push((total_ops as f64).log2());
                if dx == 3 {
                    p1a_logp_d3.push((p as f64).log2());
                    p1a_logops_d3.push((total_ops as f64).log2());
                }
                p1a_rows.push(format!(
                    "{{\"bits\":{},\"prime_idx\":{},\"p\":{},\"deg\":{},\"syl_dim\":{},\"bez_dim\":{},\"res_deg\":{},\"syl_bez_agree\":{},\"recovered\":{},\"common_roots\":{},\"syl_ops\":{},\"bez_ops\":{},\"root_ops\":{},\"total_ops\":{}}}",
                    bits,
                    pidx,
                    p,
                    dx,
                    syl_dim,
                    bez_dim,
                    syl_res.deg_or_zero(),
                    agree,
                    recovered_star,
                    total_common_roots,
                    syl_ops.total(),
                    bez_ops.total(),
                    root_ops.total(),
                    total_ops
                ));
            }
        }
    }
    let (p1a_slope_all, _, p1a_r2_all, _) = ols_fit(&p1a_logp_all, &p1a_logops_all);
    let (p1a_slope_d3, _, p1a_r2_d3, _) = ols_fit(&p1a_logp_d3, &p1a_logops_d3);

    // =========================================================================
    // PANEL 1B: Small-Scalar S_3 Sylvester Elimination ([2]P = Q, [3]P = Q) on 24 curves
    // =========================================================================
    let mut rng_p1b_c = SplitMix64::new(get_seed(&streams, "panel1b_s3_curves"));
    let mut rng_p1b_pt = SplitMix64::new(get_seed(&streams, "panel1b_s3_points"));
    let mut p1b_rows = Vec::new();
    let mut p1b_rec2 = 0usize;
    let mut p1b_rec3 = 0usize;
    for &bits in &[12u32, 14, 16, 18] {
        for cidx in 0..6usize {
            let p = gen_prime_bits(&mut rng_p1b_c, bits);
            let curve = Curve::find_prime_order_curve(p, &mut rng_p1b_c);
            let k_pt = 2 + rng_p1b_pt.gen_range(curve.order - 4);
            let pt = curve.scalar_mul(k_pt, curve.gen);
            let q2 = curve.scalar_mul(2, pt);
            let q3 = curve.scalar_mul(3, pt);
            let (Point::Affine(xp, _), Point::Affine(xq2, _), Point::Affine(xq3, _)) = (pt, q2, q3)
            else {
                panic!("prime order affine points");
            };

            // [2]P = Q2: S_3(x, x, x_Q2) = 0 (degree 4 univariate in x)
            let mut ops2 = OpCounter::default();
            let f_dbl = curve.s3_double_bipoly();
            let poly2_coeffs: Vec<u64> = (0..=4)
                .map(|ix| {
                    let c0 = f_dbl.y_coeffs[0].coeff(ix);
                    let c1 = f_dbl.y_coeffs[1].coeff(ix);
                    add_mod(c0, mul_mod(c1, xq2, p), p)
                })
                .collect();
            let poly2 = Poly::new(poly2_coeffs, p);
            let roots2 = poly2.find_roots_fp(&mut rng_p1b_pt, &mut ops2);
            let ok2 = roots2.contains(&xp);
            if ok2 {
                p1b_rec2 += 1;
            }

            // [3]P = Q3: Res_t(S_3(x, x, t), S_3(x, t, x_Q3)) = 0 (exact 3x3 Sylvester -> deg 9)
            let mut ops3 = OpCounter::default();
            let f_s3 = curve.s3_bipoly_fixed(xq3);
            let (res3, syl_dim3) = sylvester_resultant_y(&f_dbl, &f_s3, &mut ops3);
            let roots3 = res3.find_roots_fp(&mut rng_p1b_pt, &mut ops3);
            let ok3 = roots3.contains(&xp);
            if ok3 {
                p1b_rec3 += 1;
            }
            p1b_rows.push(format!(
                "{{\"bits\":{},\"curve_idx\":{},\"p\":{},\"order\":{},\"deg2\":{},\"rec2\":{},\"syl_dim3\":{},\"deg3\":{},\"rec3\":{},\"ops3\":{}}}",
                bits,
                cidx,
                p,
                curve.order,
                poly2.deg_or_zero(),
                ok2,
                syl_dim3,
                res3.deg_or_zero(),
                ok3,
                ops3.total()
            ));
        }
    }

    // =========================================================================
    // PANEL 2A: Positive Control B - Exact 2-variable Dixon Resultant (24 systems)
    // =========================================================================
    let mut rng_p2a_p = SplitMix64::new(get_seed(&streams, "panel2a_dixon_primes"));
    let mut rng_p2a_s = SplitMix64::new(get_seed(&streams, "panel2a_dixon_systems"));
    let p2a_bits = [12u32, 14, 16, 18];
    let p2a_bidegs = [(1usize, 1usize), (2, 1), (2, 2)];
    let mut p2a_rows = Vec::new();
    let mut p2a_z_recovered = 0usize;
    let mut p2a_xy_recovered = 0usize;
    let mut p2a_logp_all = Vec::new();
    let mut p2a_logops_all = Vec::new();
    let mut p2a_logp_21 = Vec::new();
    let mut p2a_logops_21 = Vec::new();

    for &bits in &p2a_bits {
        for pidx in 0..2usize {
            let p = gen_prime_bits(&mut rng_p2a_p, bits);
            for &(dx, dy) in &p2a_bidegs {
                let x_star = rng_p2a_s.gen_range(p);
                let y_star = rng_p2a_s.gen_range(p);
                let z_star = rng_p2a_s.gen_range(p);

                let (pf, pg, ph, res_z, dixon_dim, dixon_ops) = loop {
                    // f(x, y), g(x, y) independent of z; h(x, y; z) = h0(x, y) + z * h1(x, y)
                    // with planted common root (x_star, y_star) at z = z_star.
                    let make_const_param = |rng: &mut SplitMix64| -> ParamBiPoly {
                        let bp = random_bipoly_with_root(dx, dy, x_star, y_star, p, rng);
                        let mut coeffs = vec![vec![Poly::zero(p); dy + 1]; dx + 1];
                        for (ix, row) in coeffs.iter_mut().enumerate().take(dx + 1) {
                            for (iy, slot) in row.iter_mut().enumerate().take(dy + 1) {
                                let c = if iy < bp.y_coeffs.len() {
                                    bp.y_coeffs[iy].coeff(ix)
                                } else {
                                    0
                                };
                                *slot = Poly::constant(c, p);
                            }
                        }
                        ParamBiPoly { dx, dy, coeffs, p }
                    };
                    let pf = make_const_param(&mut rng_p2a_s);
                    let pg = make_const_param(&mut rng_p2a_s);

                    // Build h(x, y; z) = h0(x, y) + z * h1(x, y) such that h(x*, y*; z*) = 0.
                    let mut h0 = vec![vec![0u64; dy + 1]; dx + 1];
                    let mut h1 = vec![vec![0u64; dy + 1]; dx + 1];
                    for ix in 0..=dx {
                        for iy in 0..=dy {
                            h0[ix][iy] = rng_p2a_s.gen_range(p);
                            h1[ix][iy] = rng_p2a_s.gen_range(p);
                        }
                    }
                    h0[dx][dy] = 1 + rng_p2a_s.gen_range(p - 1);
                    h1[0][0] = 1 + rng_p2a_s.gen_range(p - 1);
                    // Evaluate h0(x*, y*) + z* * h1(x*, y*)
                    let mut v0 = 0u64;
                    let mut v1 = 0u64;
                    let mut xp = 1u64;
                    for ix in 0..=dx {
                        let mut yp = 1u64;
                        for iy in 0..=dy {
                            let mon = mul_mod(xp, yp, p);
                            v0 = add_mod(v0, mul_mod(h0[ix][iy], mon, p), p);
                            v1 = add_mod(v1, mul_mod(h1[ix][iy], mon, p), p);
                            yp = mul_mod(yp, y_star, p);
                        }
                        xp = mul_mod(xp, x_star, p);
                    }
                    let tot = add_mod(v0, mul_mod(z_star, v1, p), p);
                    h0[0][0] = sub_mod(h0[0][0], tot, p);
                    let mut h_coeffs = vec![vec![Poly::zero(p); dy + 1]; dx + 1];
                    for ix in 0..=dx {
                        for iy in 0..=dy {
                            h_coeffs[ix][iy] = Poly::new(vec![h0[ix][iy], h1[ix][iy]], p);
                        }
                    }
                    let ph = ParamBiPoly {
                        dx,
                        dy,
                        coeffs: h_coeffs,
                        p,
                    };
                    let mut d_ops = OpCounter::default();
                    let (rz, ddim) = dixon_resultant_2var(&pf, &pg, &ph, &mut d_ops);
                    if !rz.is_zero() && rz.deg_or_zero() >= 1 {
                        break (pf, pg, ph, rz, ddim, d_ops);
                    }
                };

                let mut r_ops = OpCounter::default();
                let z_roots = res_z.find_roots_fp(&mut rng_p2a_s, &mut r_ops);
                let z_ok = z_roots.contains(&z_star);
                if z_ok {
                    p2a_z_recovered += 1;
                }
                // Recover (x*, y*) by substituting z* and running Sylvester Res_y(f, g)
                let fb = pf.eval_z_bipoly(z_star, &mut r_ops);
                let gb = pg.eval_z_bipoly(z_star, &mut r_ops);
                let hb = ph.eval_z_bipoly(z_star, &mut r_ops);
                let (rx, _) = sylvester_resultant_y(&fb, &gb, &mut r_ops);
                let x_roots = rx.find_roots_fp(&mut rng_p2a_s, &mut r_ops);
                let mut xy_ok = false;
                for &xr in &x_roots {
                    let fx = fb.eval_x(xr, &mut r_ops);
                    let gx = gb.eval_x(xr, &mut r_ops);
                    let hx = hb.eval_x(xr, &mut r_ops);
                    let g1 = Poly::gcd(&fx, &gx, &mut r_ops);
                    let g2 = Poly::gcd(&g1, &hx, &mut r_ops);
                    let y_roots = g2.find_roots_fp(&mut rng_p2a_s, &mut r_ops);
                    if xr == x_star && y_roots.contains(&y_star) {
                        xy_ok = true;
                    }
                }
                if xy_ok {
                    p2a_xy_recovered += 1;
                }
                let total_ops = dixon_ops.total() + r_ops.total();
                p2a_logp_all.push((p as f64).log2());
                p2a_logops_all.push((total_ops as f64).log2());
                if dx == 2 && dy == 1 {
                    p2a_logp_21.push((p as f64).log2());
                    p2a_logops_21.push((total_ops as f64).log2());
                }
                p2a_rows.push(format!(
                    "{{\"bits\":{},\"prime_idx\":{},\"p\":{},\"dx\":{},\"dy\":{},\"dixon_dim\":{},\"res_z_deg\":{},\"z_recovered\":{},\"xy_recovered\":{},\"dixon_ops\":{},\"total_ops\":{}}}",
                    bits,
                    pidx,
                    p,
                    dx,
                    dy,
                    dixon_dim,
                    res_z.deg_or_zero(),
                    z_ok,
                    xy_ok,
                    dixon_ops.total(),
                    total_ops
                ));
            }
        }
    }
    let (p2a_slope_all, _, p2a_r2_all, _) = ols_fit(&p2a_logp_all, &p2a_logops_all);
    let (p2a_slope_21, _, p2a_r2_21, _) = ols_fit(&p2a_logp_21, &p2a_logops_21);

    // =========================================================================
    // PANEL 2B: Exact Semaev S_4 = Res_t(S_3, S_3) on 16 curves (1,600 true 4-tuples)
    // =========================================================================
    let mut rng_p2b_c = SplitMix64::new(get_seed(&streams, "panel2b_s4_curves"));
    let mut rng_p2b_t = SplitMix64::new(get_seed(&streams, "panel2b_s4_tuples"));
    let mut p2b_rows = Vec::new();
    let mut p2b_true_vanish = 0usize;
    let mut p2b_true_total = 0usize;
    let mut p2b_false_vanish = 0usize;
    let mut p2b_false_total = 0usize;
    let mut p2b_formula_parity_ok = 0usize;
    let mut p2b_deg4_ok = 0usize;

    for &bits in &[12u32, 14, 16, 18] {
        for cidx in 0..4usize {
            let p = gen_prime_bits(&mut rng_p2b_c, bits);
            let curve = Curve::find_prime_order_curve(p, &mut rng_p2b_c);
            let mut c_true_vanish = 0usize;
            let mut c_false_vanish = 0usize;
            let mut c_parity = true;
            let mut ops_s4 = OpCounter::default();

            // Check exact partial degree 4 in x4 on a generic triple (x1, x2, x3).
            let deg4_poly = {
                let mut d_deg = 0usize;
                for _ in 0..20 {
                    let k1 = 1 + rng_p2b_t.gen_range(curve.order - 1);
                    let k2 = 1 + rng_p2b_t.gen_range(curve.order - 1);
                    let k3 = 1 + rng_p2b_t.gen_range(curve.order - 1);
                    if let (
                        Point::Affine(x1, _),
                        Point::Affine(x2, _),
                        Point::Affine(x3, _),
                    ) = (
                        curve.scalar_mul(k1, curve.gen),
                        curve.scalar_mul(k2, curve.gen),
                        curve.scalar_mul(k3, curve.gen),
                    ) {
                        if x1 != x2 && x2 != x3 && x1 != x3 && curve.s3_eval(x1, x2, x3) != 0 {
                            let poly4 = curve.s4_poly_in_x4(x1, x2, x3, &mut ops_s4);
                            d_deg = poly4.deg_or_zero();
                            break;
                        }
                    }
                }
                d_deg
            };
            if deg4_poly == 4 {
                p2b_deg4_ok += 1;
            }

            // 100 true 4-tuples P1 + P2 + P3 + P4 = O
            let mut t_count = 0usize;
            while t_count < 100 {
                let k1 = 1 + rng_p2b_t.gen_range(curve.order - 1);
                let k2 = 1 + rng_p2b_t.gen_range(curve.order - 1);
                let k3 = 1 + rng_p2b_t.gen_range(curve.order - 1);
                let s123 = add_mod(add_mod(k1, k2, curve.order), k3, curve.order);
                if s123 == 0 {
                    continue;
                }
                let k4 = neg_mod(s123, curve.order);
                let p1 = curve.scalar_mul(k1, curve.gen);
                let p2 = curve.scalar_mul(k2, curve.gen);
                let p3 = curve.scalar_mul(k3, curve.gen);
                let p4 = curve.scalar_mul(k4, curve.gen);
                if let (
                    Point::Affine(x1, _),
                    Point::Affine(x2, _),
                    Point::Affine(x3, _),
                    Point::Affine(x4, _),
                ) = (p1, p2, p3, p4)
                {
                    let v_syl = curve.s4_eval_sylvester(x1, x2, x3, x4, &mut ops_s4);
                    let v_frm = curve.s4_eval_formula(x1, x2, x3, x4);
                    if v_syl != v_frm {
                        c_parity = false;
                    }
                    if v_syl == 0 {
                        c_true_vanish += 1;
                    }
                    t_count += 1;
                }
            }
            // 100 random false 4-tuples (where P1 + P2 + P3 + P4 != O for all sign combinations)
            let mut f_count = 0usize;
            while f_count < 100 {
                let k1 = 1 + rng_p2b_t.gen_range(curve.order - 1);
                let k2 = 1 + rng_p2b_t.gen_range(curve.order - 1);
                let k3 = 1 + rng_p2b_t.gen_range(curve.order - 1);
                let k4 = 1 + rng_p2b_t.gen_range(curve.order - 1);
                // Ensure none of +-k1 +-k2 +-k3 +-k4 == 0 (mod order)
                let mut any_zero = false;
                for mask in 0..8u8 {
                    let s2 = if (mask & 1) == 0 { k2 } else { neg_mod(k2, curve.order) };
                    let s3 = if (mask & 2) == 0 { k3 } else { neg_mod(k3, curve.order) };
                    let s4 = if (mask & 4) == 0 { k4 } else { neg_mod(k4, curve.order) };
                    let tot = add_mod(
                        add_mod(k1, s2, curve.order),
                        add_mod(s3, s4, curve.order),
                        curve.order,
                    );
                    if tot == 0 {
                        any_zero = true;
                        break;
                    }
                }
                if any_zero {
                    continue;
                }
                if let (
                    Point::Affine(x1, _),
                    Point::Affine(x2, _),
                    Point::Affine(x3, _),
                    Point::Affine(x4, _),
                ) = (
                    curve.scalar_mul(k1, curve.gen),
                    curve.scalar_mul(k2, curve.gen),
                    curve.scalar_mul(k3, curve.gen),
                    curve.scalar_mul(k4, curve.gen),
                ) {
                    let v_syl = curve.s4_eval_sylvester(x1, x2, x3, x4, &mut ops_s4);
                    let v_frm = curve.s4_eval_formula(x1, x2, x3, x4);
                    if v_syl != v_frm {
                        c_parity = false;
                    }
                    if v_syl == 0 {
                        c_false_vanish += 1;
                    }
                    f_count += 1;
                }
            }
            p2b_true_vanish += c_true_vanish;
            p2b_true_total += 100;
            p2b_false_vanish += c_false_vanish;
            p2b_false_total += 100;
            if c_parity {
                p2b_formula_parity_ok += 1;
            }
            p2b_rows.push(format!(
                "{{\"bits\":{},\"curve_idx\":{},\"p\":{},\"order\":{},\"true_vanish\":{},\"false_vanish\":{},\"deg_x4\":{},\"syl_formula_parity\":{}}}",
                bits, cidx, p, curve.order, c_true_vanish, c_false_vanish, deg4_poly, c_parity
            ));
        }
    }

    // =========================================================================
    // PANEL 3A: Prime-Field Factor-Base Defining-Polynomial & Resultant Degree Wall
    //           16 small prime curves p in [101, 509], B in [ceil(p^{1/3}), ceil(p^{1/2})]
    // =========================================================================
    let mut rng_p3a_c = SplitMix64::new(get_seed(&streams, "panel3a_small_curves"));
    let mut rng_p3a_fb = SplitMix64::new(get_seed(&streams, "panel3a_factor_bases"));
    let small_primes_pool: Vec<u64> = (101u64..=509).filter(|&p| is_prime(p)).collect();
    // Deterministically pick 16 evenly spaced primes spanning [101, 509].
    let mut p3a_primes = Vec::with_capacity(16);
    for idx in 0..16usize {
        let pos = idx * (small_primes_pool.len() - 1) / 15;
        p3a_primes.push(small_primes_pool[pos]);
    }
    let mut p3a_rows = Vec::new();
    let mut p3a_vand_full_rank = 0usize;
    let mut p3a_s3_exact_deg = 0usize;
    let mut p3a_syl_bez_agree = 0usize;
    let mut p3a_s3_sqrt_exact_deg = 0usize;
    let mut p3a_s4_exact_deg = 0usize;
    let mut p3a_s4_ge_4p23 = 0usize;

    for (cidx, &p) in p3a_primes.iter().enumerate() {
        let curve = Curve::find_prime_order_curve(p, &mut rng_p3a_c);
        let b_cbrt = ceil_nth_root(p, 3);
        let b_sqrt = ceil_nth_root(p, 2);

        // Collect b_sqrt distinct factor-base x-coordinates on E(F_p).
        let mut fb_x = Vec::with_capacity(b_sqrt);
        let mut fb_set = HashSet::new();
        while fb_x.len() < b_sqrt {
            let k = 1 + rng_p3a_fb.gen_range(curve.order - 1);
            if let Point::Affine(x, _) = curve.scalar_mul(k, curve.gen) {
                if fb_set.insert(x) {
                    fb_x.push(x);
                }
            }
        }
        let fb_cbrt = &fb_x[..b_cbrt];

        // Choose a generic target x_Q not in fb_x and with no S_3(b1, b2, x_Q) == 0 on fb_cbrt^2.
        let x_q = loop {
            let kq = 1 + rng_p3a_fb.gen_range(curve.order - 1);
            if let Point::Affine(xq, _) = curve.scalar_mul(kq, curve.gen) {
                if fb_set.contains(&xq) {
                    continue;
                }
                let mut ok = true;
                'outer: for &b1 in fb_cbrt {
                    for &b2 in fb_cbrt {
                        if curve.s3_eval(b1, b2, xq) == 0 {
                            ok = false;
                            break 'outer;
                        }
                    }
                }
                if ok {
                    break xq;
                }
            }
        };

        // 1. Vandermonde rank check for B_sqrt (proves no nonzero poly of deg < B vanishes on F_B)
        let mut vand = vec![vec![0u64; b_sqrt]; b_sqrt];
        for (r, &bx) in fb_x.iter().enumerate() {
            let mut pow = 1u64;
            for slot in vand[r].iter_mut().take(b_sqrt) {
                *slot = pow;
                pow = mul_mod(pow, bx, p);
            }
        }
        let v_rank = rank_mod(&vand, p);
        if v_rank == b_sqrt {
            p3a_vand_full_rank += 1;
        }

        // 2. Exact S_3 Sylvester & Bezout resultants at B_cbrt and B_sqrt
        let mut ops_3a = OpCounter::default();
        let phi_cbrt = Poly::from_roots(fb_cbrt, p, &mut ops_3a);
        let phi_cbrt_bi = BiPoly::new(
            phi_cbrt
                .coeffs
                .iter()
                .map(|&c| Poly::constant(c, p))
                .collect(),
            p,
        );
        let s3_bi = curve.s3_bipoly_fixed(x_q);
        let (res_syl_c, syl_dim_c) = sylvester_resultant_y(&s3_bi, &phi_cbrt_bi, &mut ops_3a);
        let (res_bez_c, bez_dim_c) = bezout_resultant_y(&s3_bi, &phi_cbrt_bi, &mut ops_3a);
        let deg_s3_c = res_syl_c.deg_or_zero();
        let agree_c = res_syl_c.proportional_eq(&res_bez_c);
        if deg_s3_c == 2 * b_cbrt && syl_dim_c == 2 + b_cbrt && bez_dim_c == b_cbrt {
            p3a_s3_exact_deg += 1;
        }
        if agree_c {
            p3a_syl_bez_agree += 1;
        }

        // Also at B_sqrt:
        let phi_sqrt = Poly::from_roots(&fb_x, p, &mut ops_3a);
        let phi_sqrt_bi = BiPoly::new(
            phi_sqrt
                .coeffs
                .iter()
                .map(|&c| Poly::constant(c, p))
                .collect(),
            p,
        );
        let (res_syl_s, syl_dim_s) = sylvester_resultant_y(&s3_bi, &phi_sqrt_bi, &mut ops_3a);
        let (res_bez_s, bez_dim_s) = bezout_resultant_y(&s3_bi, &phi_sqrt_bi, &mut ops_3a);
        let deg_s3_s = res_syl_s.deg_or_zero();
        let agree_s = res_syl_s.proportional_eq(&res_bez_s);
        if deg_s3_s == 2 * b_sqrt && syl_dim_s == 2 + b_sqrt && bez_dim_s == b_sqrt && agree_s {
            p3a_s3_sqrt_exact_deg += 1;
        }

        // 3. Exact S_4 two-step resultant degree:
        // Res_{x2}(Res_{x1}(S_4(x1, x2, x3, x_Q), Phi_B(x1)), Phi_B(x2)) = prod_{b1, b2 in F_B} S_4(b1, b2, x3, x_Q)
        // Compute exact univariate polynomial in F_p[x3] and verify degree == 4 * B_cbrt^2!
        let mut s4_elim = Poly::constant(1, p);
        for &b1 in fb_cbrt {
            for &b2 in fb_cbrt {
                let f_x3 = curve.s4_poly_in_x4(b1, b2, x_q, &mut ops_3a);
                s4_elim = s4_elim.mul(&f_x3, &mut ops_3a);
            }
        }
        let deg_s4_c = s4_elim.deg_or_zero();
        let expected_s4_deg = 4 * b_cbrt * b_cbrt;
        if deg_s4_c == expected_s4_deg {
            p3a_s4_exact_deg += 1;
        }
        let p23_bound = 4.0 * (p as f64).powf(2.0 / 3.0);
        if (deg_s4_c as f64) + 1e-9 >= p23_bound {
            p3a_s4_ge_4p23 += 1;
        }

        p3a_rows.push(format!(
            "{{\"curve_idx\":{},\"p\":{},\"order\":{},\"b_cbrt\":{},\"b_sqrt\":{},\"vand_rank_sqrt\":{},\"deg_phi_cbrt\":{},\"deg_phi_sqrt\":{},\"syl_dim_cbrt\":{},\"bez_dim_cbrt\":{},\"s3_deg_cbrt\":{},\"syl_bez_agree_cbrt\":{},\"syl_dim_sqrt\":{},\"bez_dim_sqrt\":{},\"s3_deg_sqrt\":{},\"syl_bez_agree_sqrt\":{},\"s4_two_step_deg_cbrt\":{},\"s4_expected_deg\":{},\"four_p_two_thirds\":{}}}",
            cidx,
            p,
            curve.order,
            b_cbrt,
            b_sqrt,
            v_rank,
            phi_cbrt.deg_or_zero(),
            phi_sqrt.deg_or_zero(),
            syl_dim_c,
            bez_dim_c,
            deg_s3_c,
            agree_c,
            syl_dim_s,
            bez_dim_s,
            deg_s3_s,
            agree_s,
            deg_s4_c,
            expected_s4_deg,
            fmt_f64(p23_bound)
        ));
    }

    // Universal m >= 2 Semaev resultant degree blowup table (including secp256k1, log2 N = 256)
    let mut sm_table = Vec::new();
    for m in 2u32..=6 {
        let deg_i = 1u64 << (m - 2);
        let exp_num = m - 1;
        let exp_den = m;
        let secp_log2_deg = (m as f64 - 2.0) + 256.0 * (exp_num as f64) / (exp_den as f64);
        let gap_vs_rho_bits = secp_log2_deg - 128.0;
        sm_table.push(format!(
            "{{\"m\":{},\"deg_i_sm\":{},\"exponent_num\":{},\"exponent_den\":{},\"exponent_float\":{},\"secp256k1_log2_res_deg\":{},\"secp256k1_bits_above_rho\":{}}}",
            m,
            deg_i,
            exp_num,
            exp_den,
            fmt_f64((exp_num as f64) / (exp_den as f64)),
            fmt_f64(secp_log2_deg),
            fmt_f64(gap_vs_rho_bits)
        ));
    }

    // =========================================================================
    // PANEL 3B & PANEL 4: 28 Cold Prime-Order Curves (12..18b, 4 curves/bit)
    // =========================================================================
    let mut rng_cold_c = SplitMix64::new(get_seed(&streams, "panel3b_cold_curves"));
    let mut rng_cold_fb = SplitMix64::new(get_seed(&streams, "panel3b_factor_bases"));
    let mut rng_cold_t = SplitMix64::new(get_seed(&streams, "panel3b_targets"));
    let mut rng_rho_t = SplitMix64::new(get_seed(&streams, "panel4_rho_targets"));
    let mut rng_rho_w = SplitMix64::new(get_seed(&streams, "panel4_rho_walks"));
    let mut rng_ic_t = SplitMix64::new(get_seed(&streams, "panel4_ic_targets"));

    let cold_bits = [12u32, 13, 14, 15, 16, 17, 18];
    let s3_targets_per_curve = 512usize;
    let s4_targets_per_curve = 256usize;
    let rho_targets_per_curve = 4usize;

    let mut p3b_rows = Vec::new();
    let mut p4_rows = Vec::new();

    let mut p3b_s3_fixed_obs_tot = 0u64;
    let mut p3b_s3_fixed_exp_tot = 0.0f64;
    let mut p3b_s3_full_obs_tot = 0u64;
    let mut p3b_s3_full_exp_tot = 0.0f64;
    let mut p3b_s4_fixed_obs_tot = 0u64;
    let mut p3b_s4_fixed_exp_tot = 0.0f64;
    let mut p3b_s4_full_obs_tot = 0u64;
    let mut p3b_s4_full_exp_tot = 0.0f64;
    let mut p3b_anomalous_curves = 0usize;
    let mut p3b_deg_drops = 0usize;
    let mut p3b_res_parity_ok = 0usize;

    let mut p4_rho_total = 0usize;
    let mut p4_rho_verified = 0usize;
    let mut p4_s3_e2e_verified = 0usize;
    let mut p4_rho_wins_ideal_s3 = 0usize;
    let mut p4_rho_wins_syl_s3 = 0usize;
    let mut p4_rho_wins_ideal_s4 = 0usize;

    // OLS vectors across the 28 cold curves
    let mut xs_logn = Vec::new();
    let mut ys_rho_ops = Vec::new();
    let mut ys_rho_ns = Vec::new();
    let mut ys_s3_single_deg_work = Vec::new();
    let mut ys_s4_single_deg_work = Vec::new();
    let mut ys_s3_full_deg_work = Vec::new();
    let mut ys_s4_full_deg_work = Vec::new();
    let mut ys_s3_full_syl_ops = Vec::new();
    let mut ys_s3_full_bez_ops = Vec::new();

    let mut ratio_18b_ideal_s3 = Vec::new();
    let mut ratio_18b_syl_s3 = Vec::new();
    let mut ratio_18b_ideal_s4 = Vec::new();

    for &bits in &cold_bits {
        for cidx in 0..4usize {
            let p = gen_prime_bits(&mut rng_cold_c, bits);
            let curve = Curve::find_prime_order_curve(p, &mut rng_cold_c);
            let n = curve.order;
            let b3 = ceil_nth_root(p, 3);
            let b4 = ceil_nth_root(p, 4);

            // Deterministic factor base F_{B3} (first b4 elements form F_{B4}) with distinct abscissas.
            let mut fb_pts = Vec::with_capacity(b3);
            let mut fb_xs = Vec::with_capacity(b3);
            let mut fb_ks = Vec::with_capacity(b3);
            let mut fb_xset = HashSet::new();
            while fb_pts.len() < b3 {
                let k = 1 + rng_cold_fb.gen_range(n - 1);
                let pt = curve.scalar_mul(k, curve.gen);
                if let Point::Affine(x, _) = pt {
                    if fb_xset.insert(x) {
                        fb_pts.push(pt);
                        fb_xs.push(x);
                        fb_ks.push(k);
                    }
                }
            }

            // Build S_3 pair table (fixed-sign and full x-only)
            let s3_full_table = build_s3_pair_table(&curve, &fb_pts);
            let mut s3_fixed_table: HashMap<Point, usize> = HashMap::new();
            for i in 0..b3 {
                for j in (i + 1)..b3 {
                    let s = curve.add(fb_pts[i], fb_pts[j]);
                    *s3_fixed_table.entry(s).or_insert(0) += 1;
                }
            }

            // Build S_4 triple table on first b4 points (b4 <= 23 -> C(23, 3) = 1771 triples)
            let mut s4_fixed_table: HashMap<Point, usize> = HashMap::new();
            let mut s4_full_x_table: HashMap<u64, usize> = HashMap::new();
            for i in 0..b4 {
                for j in (i + 1)..b4 {
                    let pij = curve.add(fb_pts[i], fb_pts[j]);
                    let mij = curve.add(fb_pts[i], curve.neg(fb_pts[j]));
                    for &pk in fb_pts.iter().take(b4).skip(j + 1) {
                        let s_ppp = curve.add(pij, pk);
                        *s4_fixed_table.entry(s_ppp).or_insert(0) += 1;
                        let s_ppm = curve.add(pij, curve.neg(pk));
                        let s_pmp = curve.add(mij, pk);
                        let s_pmm = curve.add(mij, curve.neg(pk));
                        for pt in [s_ppp, s_ppm, s_pmp, s_pmm] {
                            if let Point::Affine(x, _) = pt {
                                *s4_full_x_table.entry(x).or_insert(0) += 1;
                            }
                        }
                    }
                }
            }

            // Sample S_3 targets (512)
            let mut s3_fixed_hits = 0u64;
            let mut s3_full_hits = 0u64;
            let mut sample_xq = 0u64;
            for t in 0..s3_targets_per_curve {
                let kt = 1 + rng_cold_t.gen_range(n - 1);
                let rt = curve.scalar_mul(kt, curve.gen);
                if let Point::Affine(xr, _) = rt {
                    if (t == 0 || sample_xq == 0) && !fb_xset.contains(&xr) {
                        sample_xq = xr;
                    }
                    if let Some(&cnt) = s3_fixed_table.get(&rt) {
                        s3_fixed_hits += cnt as u64;
                    }
                    if let Some(v) = s3_full_table.get(&xr) {
                        s3_full_hits += v.len() as u64;
                    }
                }
            }

            // Sample S_4 targets (256)
            let mut s4_fixed_hits = 0u64;
            let mut s4_full_hits = 0u64;
            for _ in 0..s4_targets_per_curve {
                let kt = 1 + rng_cold_t.gen_range(n - 1);
                let rt = curve.scalar_mul(kt, curve.gen);
                if let Point::Affine(xr, _) = rt {
                    if let Some(&cnt) = s4_fixed_table.get(&rt) {
                        s4_fixed_hits += cnt as u64;
                    }
                    if let Some(&cnt) = s4_full_x_table.get(&xr) {
                        s4_full_hits += cnt as u64;
                    }
                }
            }

            // Exact Poisson expectations
            let pairs_b3 = (b3 * (b3 - 1) / 2) as f64;
            let triples_b4 = (b4 * (b4 - 1) * (b4 - 2) / 6) as f64;
            let s3_fixed_exp = (s3_targets_per_curve as f64) * pairs_b3 / (n as f64);
            let s3_full_exp = (s3_targets_per_curve as f64) * 4.0 * pairs_b3 / ((n - 1) as f64);
            let s4_fixed_exp = (s4_targets_per_curve as f64) * triples_b4 / (n as f64);
            let s4_full_exp = (s4_targets_per_curve as f64) * 8.0 * triples_b4 / ((n - 1) as f64);

            p3b_s3_fixed_obs_tot += s3_fixed_hits;
            p3b_s3_fixed_exp_tot += s3_fixed_exp;
            p3b_s3_full_obs_tot += s3_full_hits;
            p3b_s3_full_exp_tot += s3_full_exp;
            p3b_s4_fixed_obs_tot += s4_fixed_hits;
            p3b_s4_fixed_exp_tot += s4_fixed_exp;
            p3b_s4_full_obs_tot += s4_full_hits;
            p3b_s4_full_exp_tot += s4_full_exp;

            let z_s3 = if s3_full_exp > 0.0 {
                (s3_full_hits as f64 - s3_full_exp) / s3_full_exp.sqrt()
            } else {
                0.0
            };
            let z_s4 = if s4_full_exp > 0.0 {
                (s4_full_hits as f64 - s4_full_exp) / s4_full_exp.sqrt()
            } else {
                0.0
            };
            if z_s3.abs() >= 3.5 || z_s4.abs() >= 3.5 {
                p3b_anomalous_curves += 1;
            }

            // Live exact Sylvester & Bezout resultant elimination of S_3(x1, x2, sample_xq) against Phi_{B3}(x1)
            let mut ops_phi = OpCounter::default();
            let phi_b3 = Poly::from_roots(&fb_xs, p, &mut ops_phi);
            let phi_b3_bi = BiPoly::new(
                phi_b3
                    .coeffs
                    .iter()
                    .map(|&c| Poly::constant(c, p))
                    .collect(),
                p,
            );
            let s3_bi_sample = curve.s3_bipoly_fixed(sample_xq);
            let mut ops_syl = OpCounter::default();
            let (res_syl, _sdim) = sylvester_resultant_y(&s3_bi_sample, &phi_b3_bi, &mut ops_syl);
            let mut ops_bez = OpCounter::default();
            let (res_bez, _bdim) = bezout_resultant_y(&s3_bi_sample, &phi_b3_bi, &mut ops_bez);
            let live_s3_deg = res_syl.deg_or_zero();
            if live_s3_deg != 2 * b3 {
                p3b_deg_drops += 1;
            }
            // Verify exact root-matching parity: res_syl(b_j) == 0 iff (i, j) is an S_3 relation for sample_xq
            let mut parity_match = res_syl.proportional_eq(&res_bez);
            for (j_idx, &bj) in fb_xs.iter().enumerate() {
                let eval_zero = res_syl.eval(bj) == 0;
                let has_rel = (0..b3).any(|i_idx| curve.s3_eval(fb_xs[i_idx], fb_xs[j_idx], sample_xq) == 0);
                if eval_zero != has_rel {
                    parity_match = false;
                }
            }
            if parity_match {
                p3b_res_parity_ok += 1;
            }

            // Resultant work metrics on this cold curve:
            let p_hit_s3_full = 4.0 * pairs_b3 / ((n - 1) as f64);
            let p_hit_s4_full = 8.0 * triples_b4 / ((n - 1) as f64);
            let s3_deg = (2 * b3) as f64;
            let s4_deg = (4 * b4 * b4) as f64;
            let s3_single_deg_work = s3_deg / p_hit_s3_full;
            let s4_single_deg_work = s4_deg / p_hit_s4_full;
            let s3_full_deg_work_exp = (b3 as f64) * s3_single_deg_work;
            let s4_full_deg_work_exp = (b4 as f64) * s4_single_deg_work;

            p3b_rows.push(format!(
                "{{\"bits\":{},\"curve_idx\":{},\"p\":{},\"order\":{},\"b3\":{},\"b4\":{},\"s3_fixed_obs\":{},\"s3_fixed_exp\":{},\"s3_full_obs\":{},\"s3_full_exp\":{},\"z_s3\":{},\"s4_fixed_obs\":{},\"s4_fixed_exp\":{},\"s4_full_obs\":{},\"s4_full_exp\":{},\"z_s4\":{},\"live_s3_res_deg\":{},\"live_s3_res_parity\":{},\"syl_ops_per_target\":{},\"bez_ops_per_target\":{},\"s3_single_deg_work\":{},\"s4_single_deg_work\":{},\"s3_full_deg_work_exp\":{},\"s4_full_deg_work_exp\":{}}}",
                bits,
                cidx,
                p,
                n,
                b3,
                b4,
                s3_fixed_hits,
                fmt_f64(s3_fixed_exp),
                s3_full_hits,
                fmt_f64(s3_full_exp),
                fmt_f64(z_s3),
                s4_fixed_hits,
                fmt_f64(s4_fixed_exp),
                s4_full_hits,
                fmt_f64(s4_full_exp),
                fmt_f64(z_s4),
                live_s3_deg,
                parity_match,
                ops_syl.total(),
                ops_bez.total(),
                fmt_f64(s3_single_deg_work),
                fmt_f64(s4_single_deg_work),
                fmt_f64(s3_full_deg_work_exp),
                fmt_f64(s4_full_deg_work_exp)
            ));

            // -----------------------------------------------------------------
            // PANEL 4A: W = 16 Negation Pollard Rho (4 cold targets / curve -> 112 solves)
            // -----------------------------------------------------------------
            let mut rho_adds_sum = 0u64;
            let mut rho_steps_sum = 0u64;
            let mut rho_ns_sum = 0u128;
            let mut rho_ram_bytes = 0usize;
            let mut rho_restarts_sum = 0u64;
            let mut curve_rho_verified = 0usize;
            for _ in 0..rho_targets_per_curve {
                let k_true = 1 + rng_rho_t.gen_range(n - 1);
                let q_pt = curve.scalar_mul(k_true, curve.gen);
                let tr = Instant::now();
                let res = pollard_rho_negation_w16(&curve, q_pt, &mut rng_rho_w);
                let elapsed_ns = tr.elapsed().as_nanos();
                p4_rho_total += 1;
                if res.verified && res.k_recovered == k_true {
                    p4_rho_verified += 1;
                    curve_rho_verified += 1;
                }
                rho_adds_sum += res.ec_adds;
                rho_steps_sum += res.steps;
                rho_ns_sum += elapsed_ns;
                rho_ram_bytes = res.ram_bytes;
                rho_restarts_sum += res.restarts;
            }
            let rho_mean_adds = (rho_adds_sum as f64) / (rho_targets_per_curve as f64);
            let rho_mean_steps = (rho_steps_sum as f64) / (rho_targets_per_curve as f64);
            let rho_mean_ns = (rho_ns_sum as f64) / (rho_targets_per_curve as f64);

            // -----------------------------------------------------------------
            // PANEL 4B: Live E2E S_3 Index-Calculus Solve (relation collection + Z/NZ LA)
            //           priced with exact live Sylvester/Bezout resultant cost per target
            // -----------------------------------------------------------------
            let k_ic_true = 1 + rng_ic_t.gen_range(n - 1);
            let q_ic = curve.scalar_mul(k_ic_true, curve.gen);
            // Collect linear relations over Z/NZ in unknowns (dlog(P_0), ..., dlog(P_{b3-1}), dlog(Q))
            // using P_0 = G as pinned reference? Better: unknowns are (l_0, ..., l_{b3-1}, k_Q),
            // where each relation a_t + b_t * k_Q == s_i * l_i + s_j * l_j (mod N),
            // i.e. s_i * l_i + s_j * l_j - b_t * k_Q == a_t (mod N) (b3 + 1 unknowns!).
            let num_vars = b3 + 1;
            let mut mat_a: Vec<Vec<u64>> = Vec::new();
            let mut vec_b: Vec<u64> = Vec::new();
            let mut ic_targets_used = 0u64;
            let mut ic_solved = false;
            let mut ic_k_rec = 0u64;
            let mut fb_seen = vec![false; b3];
            let mut seen_count = 0usize;

            while !ic_solved {
                // Target R = [a_t]G + [b_t]Q
                let a_t = 1 + rng_ic_t.gen_range(n - 1);
                let b_t = 1 + rng_ic_t.gen_range(n - 1);
                let rt = curve.add(curve.scalar_mul(a_t, curve.gen), curve.scalar_mul(b_t, q_ic));
                ic_targets_used += 1;
                if let Point::Affine(xr, yr) = rt {
                    if let Some(entries) = s3_full_table.get(&xr) {
                        for &(idx_i, idx_j, si, sj) in entries {
                            let pi = if si > 0 { fb_pts[idx_i] } else { curve.neg(fb_pts[idx_i]) };
                            let pj = if sj > 0 { fb_pts[idx_j] } else { curve.neg(fb_pts[idx_j]) };
                            let sum_pt = curve.add(pi, pj);
                            let rhs_sign: i8 = match sum_pt {
                                Point::Affine(xs, ys) if xs == xr && ys == yr => 1,
                                Point::Affine(xs, ys) if xs == xr && add_mod(ys, yr, p) == 0 => -1,
                                _ => 0,
                            };
                            if rhs_sign == 0 {
                                continue;
                            }
                            // sum_pt = rhs_sign * (a_t * G + b_t * Q)
                            // => si * l_i + sj * l_j - rhs_sign * b_t * k_Q == rhs_sign * a_t (mod N)
                            let mut row = vec![0u64; num_vars];
                            row[idx_i] = if si > 0 { 1 } else { n - 1 };
                            row[idx_j] = if sj > 0 { 1 } else { n - 1 };
                            let signed_bt = if rhs_sign > 0 { b_t } else { neg_mod(b_t, n) };
                            let signed_at = if rhs_sign > 0 { a_t } else { neg_mod(a_t, n) };
                            row[b3] = neg_mod(signed_bt, n);
                            mat_a.push(row);
                            vec_b.push(signed_at);
                            if !fb_seen[idx_i] {
                                fb_seen[idx_i] = true;
                                seen_count += 1;
                            }
                            if !fb_seen[idx_j] {
                                fb_seen[idx_j] = true;
                                seen_count += 1;
                            }
                            break;
                        }
                    }
                }
                if seen_count == b3 && mat_a.len() >= num_vars + 4 && mat_a.len().is_multiple_of(4) {
                    if let Some(sol) = solve_linear_mod_prime(&mat_a, &vec_b, n) {
                        let k_cand = sol[b3];
                        if curve.scalar_mul(k_cand, curve.gen) == q_ic {
                            ic_solved = true;
                            ic_k_rec = k_cand;
                        }
                    }
                }
            }
            let ic_verified = ic_solved && ic_k_rec == k_ic_true;
            if ic_verified {
                p4_s3_e2e_verified += 1;
            }

            // Live measured S_3 E2E work:
            let s3_live_ideal_deg_work = (ic_targets_used as f64) * s3_deg;
            let s3_live_syl_ops = (ic_targets_used as f64) * (ops_syl.total() as f64);
            let s3_live_bez_ops = (ic_targets_used as f64) * (ops_bez.total() as f64);
            // Rho field ops (~12 field ops per affine EC addition)
            let rho_field_ops_est = rho_mean_adds * 12.0;

            if rho_mean_adds < s3_live_ideal_deg_work {
                p4_rho_wins_ideal_s3 += 1;
            }
            if rho_field_ops_est < s3_live_syl_ops {
                p4_rho_wins_syl_s3 += 1;
            }
            if rho_mean_adds < s4_full_deg_work_exp {
                p4_rho_wins_ideal_s4 += 1;
            }

            let logn = (n as f64).log2();
            xs_logn.push(logn);
            ys_rho_ops.push(rho_mean_adds.log2());
            ys_rho_ns.push(rho_mean_ns.max(1.0).log2());
            ys_s3_single_deg_work.push(s3_single_deg_work.log2());
            ys_s4_single_deg_work.push(s4_single_deg_work.log2());
            ys_s3_full_deg_work.push(s3_live_ideal_deg_work.log2());
            ys_s4_full_deg_work.push(s4_full_deg_work_exp.log2());
            ys_s3_full_syl_ops.push(s3_live_syl_ops.log2());
            ys_s3_full_bez_ops.push(s3_live_bez_ops.log2());

            if bits == 18 {
                ratio_18b_ideal_s3.push(s3_live_ideal_deg_work / rho_mean_adds);
                ratio_18b_syl_s3.push(s3_live_syl_ops / rho_field_ops_est);
                ratio_18b_ideal_s4.push(s4_full_deg_work_exp / rho_mean_adds);
            }

            p4_rows.push(format!(
                "{{\"bits\":{},\"curve_idx\":{},\"p\":{},\"order\":{},\"rho_verified\":{},\"rho_mean_steps\":{},\"rho_mean_adds\":{},\"rho_field_ops_est\":{},\"rho_mean_ns\":{},\"rho_ram_bytes\":{},\"rho_restarts\":{},\"s3_e2e_verified\":{},\"s3_rels_collected\":{},\"s3_targets_used\":{},\"s3_live_ideal_deg_work\":{},\"s3_live_syl_ops\":{},\"s3_live_bez_ops\":{},\"s4_full_deg_work_exp\":{}}}",
                bits,
                cidx,
                p,
                n,
                curve_rho_verified,
                fmt_f64(rho_mean_steps),
                fmt_f64(rho_mean_adds),
                fmt_f64(rho_field_ops_est),
                fmt_f64(rho_mean_ns),
                rho_ram_bytes,
                rho_restarts_sum,
                ic_verified,
                mat_a.len(),
                ic_targets_used,
                fmt_f64(s3_live_ideal_deg_work),
                fmt_f64(s3_live_syl_ops),
                fmt_f64(s3_live_bez_ops),
                fmt_f64(s4_full_deg_work_exp)
            ));
        }
    }

    let (alpha_rho, _, r2_rho, se_rho) = ols_fit(&xs_logn, &ys_rho_ops);
    let (alpha_rho_ns, _, _, _) = ols_fit(&xs_logn, &ys_rho_ns);
    let (alpha_s3_single, _, r2_s3_single, se_s3_single) =
        ols_fit(&xs_logn, &ys_s3_single_deg_work);
    let (alpha_s4_single, _, r2_s4_single, se_s4_single) =
        ols_fit(&xs_logn, &ys_s4_single_deg_work);
    let (alpha_s3_full_deg, _, r2_s3_full_deg, se_s3_full_deg) =
        ols_fit(&xs_logn, &ys_s3_full_deg_work);
    let (alpha_s4_full_deg, _, r2_s4_full_deg, se_s4_full_deg) =
        ols_fit(&xs_logn, &ys_s4_full_deg_work);
    let (alpha_s3_syl, _, r2_s3_syl, se_s3_syl) = ols_fit(&xs_logn, &ys_s3_full_syl_ops);
    let (alpha_s3_bez, _, r2_s3_bez, se_s3_bez) = ols_fit(&xs_logn, &ys_s3_full_bez_ops);

    let mean_vec = |v: &[f64]| v.iter().sum::<f64>() / (v.len().max(1) as f64);
    let wall_s = t_start.elapsed().as_secs_f64();

    let s3_fixed_ratio = (p3b_s3_fixed_obs_tot as f64) / p3b_s3_fixed_exp_tot;
    let s3_full_ratio = (p3b_s3_full_obs_tot as f64) / p3b_s3_full_exp_tot;
    let s4_fixed_ratio = (p3b_s4_fixed_obs_tot as f64) / p3b_s4_fixed_exp_tot;
    let s4_full_ratio = (p3b_s4_full_obs_tot as f64) / p3b_s4_full_exp_tot;

    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-MULTIVARIATE-DIXON-SYLVESTER-RESULTANT-ELIM-SEMAEV-20261225\",\n\
  \"expspec_id\": \"EXP-PDIX-001\",\n\
  \"wall_s\": {},\n\
  \"panel1a_summary\": {{\n\
    \"total_systems\": 48,\n\
    \"recovered\": {},\n\
    \"syl_bez_agree\": {},\n\
    \"all_roots_valid\": {},\n\
    \"ols_slope_all\": {},\n\
    \"ols_r2_all\": {},\n\
    \"ols_slope_deg3\": {},\n\
    \"ols_r2_deg3\": {}\n\
  }},\n\
  \"panel1b_summary\": {{\n\
    \"total_curves\": 24,\n\
    \"rec_2p\": {},\n\
    \"rec_3p\": {},\n\
    \"total_recovered\": {}\n\
  }},\n\
  \"panel2a_summary\": {{\n\
    \"total_systems\": 24,\n\
    \"z_recovered\": {},\n\
    \"xy_recovered\": {},\n\
    \"ols_slope_all\": {},\n\
    \"ols_r2_all\": {},\n\
    \"ols_slope_21\": {},\n\
    \"ols_r2_21\": {}\n\
  }},\n\
  \"panel2b_summary\": {{\n\
    \"total_curves\": 16,\n\
    \"true_vanish\": {},\n\
    \"true_total\": {},\n\
    \"false_vanish\": {},\n\
    \"false_total\": {},\n\
    \"syl_formula_parity_curves\": {},\n\
    \"exact_deg4_curves\": {}\n\
  }},\n\
  \"panel3a_summary\": {{\n\
    \"total_curves\": 16,\n\
    \"vandermonde_full_rank\": {},\n\
    \"s3_cbrt_exact_deg\": {},\n\
    \"s3_cbrt_syl_bez_agree\": {},\n\
    \"s3_sqrt_exact_deg\": {},\n\
    \"s4_two_step_exact_deg\": {},\n\
    \"s4_ge_4p_two_thirds\": {},\n\
    \"degree_drops\": {}\n\
  }},\n\
  \"panel3b_summary\": {{\n\
    \"total_curves\": 28,\n\
    \"s3_fixed_obs\": {},\n\
    \"s3_fixed_exp\": {},\n\
    \"s3_fixed_ratio\": {},\n\
    \"s3_full_obs\": {},\n\
    \"s3_full_exp\": {},\n\
    \"s3_full_ratio\": {},\n\
    \"s4_fixed_obs\": {},\n\
    \"s4_fixed_exp\": {},\n\
    \"s4_fixed_ratio\": {},\n\
    \"s4_full_obs\": {},\n\
    \"s4_full_exp\": {},\n\
    \"s4_full_ratio\": {},\n\
    \"anomalous_curves\": {},\n\
    \"degree_drops\": {},\n\
    \"live_res_parity_curves\": {},\n\
    \"alpha_s3_single_deg\": {},\n\
    \"r2_s3_single_deg\": {},\n\
    \"se_s3_single_deg\": {},\n\
    \"alpha_s4_single_deg\": {},\n\
    \"r2_s4_single_deg\": {},\n\
    \"se_s4_single_deg\": {}\n\
  }},\n\
  \"panel4_summary\": {{\n\
    \"total_curves\": 28,\n\
    \"rho_total\": {},\n\
    \"rho_verified\": {},\n\
    \"s3_e2e_verified\": {},\n\
    \"rho_wins_ideal_s3\": {},\n\
    \"rho_wins_syl_s3\": {},\n\
    \"rho_wins_ideal_s4\": {},\n\
    \"alpha_rho_adds\": {},\n\
    \"r2_rho_adds\": {},\n\
    \"se_rho_adds\": {},\n\
    \"alpha_rho_ns\": {},\n\
    \"alpha_s3_full_deg\": {},\n\
    \"r2_s3_full_deg\": {},\n\
    \"se_s3_full_deg\": {},\n\
    \"alpha_s4_full_deg\": {},\n\
    \"r2_s4_full_deg\": {},\n\
    \"se_s4_full_deg\": {},\n\
    \"alpha_s3_syl_ops\": {},\n\
    \"r2_s3_syl_ops\": {},\n\
    \"se_s3_syl_ops\": {},\n\
    \"alpha_s3_bez_ops\": {},\n\
    \"r2_s3_bez_ops\": {},\n\
    \"se_s3_bez_ops\": {},\n\
    \"ratio_18b_ideal_s3_vs_rho\": {},\n\
    \"ratio_18b_syl_s3_vs_rho_fops\": {},\n\
    \"ratio_18b_ideal_s4_vs_rho\": {}\n\
  }},\n\
  \"semaev_blowup_table\": [\n    {}\n  ],\n\
  \"panel1a_rows\": [\n    {}\n  ],\n\
  \"panel1b_rows\": [\n    {}\n  ],\n\
  \"panel2a_rows\": [\n    {}\n  ],\n\
  \"panel2b_rows\": [\n    {}\n  ],\n\
  \"panel3a_rows\": [\n    {}\n  ],\n\
  \"panel3b_rows\": [\n    {}\n  ],\n\
  \"panel4_rows\": [\n    {}\n  ],\n\
  \"seeds_path\": \"{}\"\n\
}}\n",
        fmt_f64(wall_s),
        p1a_recovered,
        p1a_syl_bez_agree,
        p1a_all_roots_valid,
        fmt_f64(p1a_slope_all),
        fmt_f64(p1a_r2_all),
        fmt_f64(p1a_slope_d3),
        fmt_f64(p1a_r2_d3),
        p1b_rec2,
        p1b_rec3,
        p1b_rec2 + p1b_rec3,
        p2a_z_recovered,
        p2a_xy_recovered,
        fmt_f64(p2a_slope_all),
        fmt_f64(p2a_r2_all),
        fmt_f64(p2a_slope_21),
        fmt_f64(p2a_r2_21),
        p2b_true_vanish,
        p2b_true_total,
        p2b_false_vanish,
        p2b_false_total,
        p2b_formula_parity_ok,
        p2b_deg4_ok,
        p3a_vand_full_rank,
        p3a_s3_exact_deg,
        p3a_syl_bez_agree,
        p3a_s3_sqrt_exact_deg,
        p3a_s4_exact_deg,
        p3a_s4_ge_4p23,
        16 - p3a_s3_exact_deg,
        p3b_s3_fixed_obs_tot,
        fmt_f64(p3b_s3_fixed_exp_tot),
        fmt_f64(s3_fixed_ratio),
        p3b_s3_full_obs_tot,
        fmt_f64(p3b_s3_full_exp_tot),
        fmt_f64(s3_full_ratio),
        p3b_s4_fixed_obs_tot,
        fmt_f64(p3b_s4_fixed_exp_tot),
        fmt_f64(s4_fixed_ratio),
        p3b_s4_full_obs_tot,
        fmt_f64(p3b_s4_full_exp_tot),
        fmt_f64(s4_full_ratio),
        p3b_anomalous_curves,
        p3b_deg_drops,
        p3b_res_parity_ok,
        fmt_f64(alpha_s3_single),
        fmt_f64(r2_s3_single),
        fmt_f64(se_s3_single),
        fmt_f64(alpha_s4_single),
        fmt_f64(r2_s4_single),
        fmt_f64(se_s4_single),
        p4_rho_total,
        p4_rho_verified,
        p4_s3_e2e_verified,
        p4_rho_wins_ideal_s3,
        p4_rho_wins_syl_s3,
        p4_rho_wins_ideal_s4,
        fmt_f64(alpha_rho),
        fmt_f64(r2_rho),
        fmt_f64(se_rho),
        fmt_f64(alpha_rho_ns),
        fmt_f64(alpha_s3_full_deg),
        fmt_f64(r2_s3_full_deg),
        fmt_f64(se_s3_full_deg),
        fmt_f64(alpha_s4_full_deg),
        fmt_f64(r2_s4_full_deg),
        fmt_f64(se_s4_full_deg),
        fmt_f64(alpha_s3_syl),
        fmt_f64(r2_s3_syl),
        fmt_f64(se_s3_syl),
        fmt_f64(alpha_s3_bez),
        fmt_f64(r2_s3_bez),
        fmt_f64(se_s3_bez),
        fmt_f64(mean_vec(&ratio_18b_ideal_s3)),
        fmt_f64(mean_vec(&ratio_18b_syl_s3)),
        fmt_f64(mean_vec(&ratio_18b_ideal_s4)),
        sm_table.join(",\n    "),
        p1a_rows.join(",\n    "),
        p1b_rows.join(",\n    "),
        p2a_rows.join(",\n    "),
        p2b_rows.join(",\n    "),
        p3a_rows.join(",\n    "),
        p3b_rows.join(",\n    "),
        p4_rows.join(",\n    "),
        json_escape(&seeds_path)
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, &json).expect("write results.json");

    println!(
        "Wave 99A complete in {:.3}s | P1A: {}/48 (agree {}/48, OLS={:.4}) | P1B: {}/24 [2]P & {}/24 [3]P | P2A Dixon: {}/24 (OLS={:.4}) | P2B S4: {}/1600 | P3A: {}/16 S3=2B, {}/16 S4=4B^2 | P3B: S3_ratio={:.3}, S4_ratio={:.3}, anom={}/28 | P4: Rho {}/112 (OLS={:.4}) vs S3_E2E {}/28 (OLS_deg={:.4}, OLS_syl={:.4})",
        wall_s,
        p1a_recovered,
        p1a_syl_bez_agree,
        p1a_slope_d3,
        p1b_rec2,
        p1b_rec3,
        p2a_z_recovered,
        p2a_slope_21,
        p2b_true_vanish,
        p3a_s3_exact_deg,
        p3a_s4_exact_deg,
        s3_full_ratio,
        s4_full_ratio,
        p3b_anomalous_curves,
        p4_rho_verified,
        alpha_rho,
        p4_s3_e2e_verified,
        alpha_s3_full_deg,
        alpha_s3_syl
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::resultant::{bezout_det_fixed_deg, sylvester_det_fixed_deg};

    #[test]
    fn test_sylvester_equals_bezout_up_to_sign() {
        let p = 1009u64;
        let mut rng = SplitMix64::new(42);
        let mut ops = OpCounter::default();
        for d in 1usize..=5 {
            let a = Poly::new((0..=d).map(|_| 1 + rng.gen_range(p - 1)).collect(), p);
            let b = Poly::new((0..=d).map(|_| 1 + rng.gen_range(p - 1)).collect(), p);
            let s = sylvester_det_fixed_deg(&a, d, &b, d, p, &mut ops);
            let bz = bezout_det_fixed_deg(&a, d, &b, d, p, &mut ops);
            let sign_neg = (d * (d - 1) / 2) % 2 == 1;
            let expected = if sign_neg { neg_mod(s, p) } else { s };
            assert_eq!(bz, expected, "deg={} mismatch", d);
        }
    }

    #[test]
    fn test_sylvester_bezout_bivariate_root_recovery() {
        let p = 4099u64;
        let mut rng = SplitMix64::new(1337);
        let f = random_bipoly_with_root(3, 3, 123, 456, p, &mut rng);
        let g = random_bipoly_with_root(3, 3, 123, 456, p, &mut rng);
        let mut ops = OpCounter::default();
        let (rs, sdim) = sylvester_resultant_y(&f, &g, &mut ops);
        let (rb, bdim) = bezout_resultant_y(&f, &g, &mut ops);
        assert_eq!(sdim, 6);
        assert_eq!(bdim, 3);
        assert!(rs.proportional_eq(&rb));
        assert_eq!(rs.eval(123), 0);
        let roots = rs.find_roots_fp(&mut rng, &mut ops);
        assert!(roots.contains(&123));
    }

    #[test]
    fn test_dixon_2var_parameter_recovery() {
        let p = 4099u64;
        let mut rng = SplitMix64::new(777);
        let (x0, y0, z0) = (77u64, 88u64, 99u64);
        let make_p = |rng: &mut SplitMix64| {
            let bp = random_bipoly_with_root(2, 1, x0, y0, p, rng);
            let mut coeffs = vec![vec![Poly::zero(p); 2]; 3];
            for (ix, row) in coeffs.iter_mut().enumerate() {
                for (iy, slot) in row.iter_mut().enumerate() {
                    let c = if iy < bp.y_coeffs.len() {
                        bp.y_coeffs[iy].coeff(ix)
                    } else {
                        0
                    };
                    *slot = Poly::constant(c, p);
                }
            }
            ParamBiPoly {
                dx: 2,
                dy: 1,
                coeffs,
                p,
            }
        };
        let pf = make_p(&mut rng);
        let pg = make_p(&mut rng);
        // h(x, y; z) = (x + 2y + 3) - z * 1 shifted so h(x0, y0; z0) = 0
        let c0 = sub_mod(
            z0,
            add_mod(x0, add_mod(mul_mod(2, y0, p), 3, p), p),
            p,
        );
        let mut hc = vec![vec![Poly::zero(p); 2]; 3];
        hc[0][0] = Poly::new(vec![add_mod(3, c0, p), neg_mod(1, p)], p);
        hc[1][0] = Poly::constant(1, p);
        hc[0][1] = Poly::constant(2, p);
        let ph = ParamBiPoly {
            dx: 2,
            dy: 1,
            coeffs: hc,
            p,
        };
        let mut ops = OpCounter::default();
        let (rz, dim) = dixon_resultant_2var(&pf, &pg, &ph, &mut ops);
        assert_eq!(dim, 4);
        assert!(!rz.is_zero());
        assert_eq!(rz.eval(z0), 0);
        let roots = rz.find_roots_fp(&mut rng, &mut ops);
        assert!(roots.contains(&z0));
    }

    #[test]
    fn test_s3_s4_vanishing_and_leading_coeff_identity() {
        let p = 509u64;
        let mut rng = SplitMix64::new(999);
        let curve = Curve::find_prime_order_curve(p, &mut rng);
        let p1 = curve.scalar_mul(5, curve.gen);
        let p2 = curve.scalar_mul(11, curve.gen);
        let p3 = curve.scalar_mul(17, curve.gen);
        let p4 = curve.neg(curve.add(curve.add(p1, p2), p3));
        if let (
            Point::Affine(x1, _),
            Point::Affine(x2, _),
            Point::Affine(x3, _),
            Point::Affine(x4, _),
        ) = (p1, p2, p3, p4)
        {
            let mut ops = OpCounter::default();
            let s4_syl = curve.s4_eval_sylvester(x1, x2, x3, x4, &mut ops);
            let s4_frm = curve.s4_eval_formula(x1, x2, x3, x4);
            assert_eq!(s4_syl, 0);
            assert_eq!(s4_frm, 0);
            // Leading x4^4 coefficient of S_4(x1, x2, x3, x) equals S_3(x1, x2, x3)^2!
            let poly4 = curve.s4_poly_in_x4(x1, x2, x3, &mut ops);
            let s3v = curve.s3_eval(x1, x2, x3);
            assert_eq!(poly4.coeff(4), mul_mod(s3v, s3v, p));
        } else {
            panic!("affine points");
        }
    }

    #[test]
    fn test_pollard_rho_and_linear_solver() {
        let p = 1009u64;
        let mut rng = SplitMix64::new(12345);
        let curve = Curve::find_prime_order_curve(p, &mut rng);
        let k = 421 % curve.order;
        let q = curve.scalar_mul(k, curve.gen);
        let res = pollard_rho_negation_w16(&curve, q, &mut rng);
        assert!(res.verified);
        assert_eq!(res.k_recovered, k);

        let a = vec![vec![2, 3], vec![5, 7], vec![1, 4]];
        let b = vec![
            add_mod(mul_mod(2, 11, p), mul_mod(3, 19, p), p),
            add_mod(mul_mod(5, 11, p), mul_mod(7, 19, p), p),
            add_mod(11, mul_mod(4, 19, p), p),
        ];
        let sol = solve_linear_mod_prime(&a, &b, p).expect("unique sol");
        assert_eq!(sol, vec![11, 19]);
    }
}
