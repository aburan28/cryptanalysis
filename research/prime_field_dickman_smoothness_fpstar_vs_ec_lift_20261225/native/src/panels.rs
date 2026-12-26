#![forbid(unsafe_code)]

use std::collections::BTreeMap;

use crate::arith::{
    add_mod, dickman_rho_exact, factor_complete, find_safe_prime_group, gcd_u64,
    largest_prime_factor, mul_mod, pow_mod, sqrt_mod, SafePrimeGroup,
};
use crate::ec::{find_prime_order_curve, Curve, Point};
use crate::ec_solvers::{ec_ic_m2, ec_rho_w16};
use crate::fpstar_solvers::{fpstar_ic_direct, fpstar_ic_ratrec, fpstar_rho_w16};
use crate::prng::{ols_fit, SeedsConfig, SplitMix64};

#[derive(Clone, Debug)]
#[allow(dead_code)]
pub struct GroupPair {
    pub bits: u32,
    pub fpstar: SafePrimeGroup,
    pub ec: Curve,
}

pub fn build_group_registry(bits_list: &[u32], cfg: &SeedsConfig) -> BTreeMap<u32, GroupPair> {
    let mut rng_p = SplitMix64::new(cfg.stream("safe_prime_gen"));
    let mut rng_e = SplitMix64::new(cfg.stream("curve_gen"));
    let mut reg = BTreeMap::new();
    for &b in bits_list {
        let fpstar = find_safe_prime_group(b, &mut rng_p);
        let ec = find_prime_order_curve(fpstar.p, &mut rng_e);
        assert_eq!(fpstar.p, ec.p);
        assert!(ec.is_on_curve(ec.g));
        assert!(ec.mul(ec.order, ec.g).inf);
        reg.insert(b, GroupPair { bits: b, fpstar, ec });
    }
    reg
}

#[derive(Clone, Debug)]
pub struct Panel1BitRow {
    pub bits: u32,
    pub p: u64,
    pub q: u64,
    pub targets: usize,
    pub direct_verified: usize,
    pub ratrec_verified: usize,
    pub rho_verified: usize,
    pub direct_fb_size: usize,
    pub ratrec_fb_size: usize,
    pub direct_mean_ops: f64,
    pub direct_mean_ops30: f64,
    pub direct_mean_wall_us: f64,
    pub ratrec_mean_ops: f64,
    pub ratrec_mean_ops30: f64,
    pub ratrec_mean_wall_us: f64,
    pub rho_mean_ops: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_us: f64,
    pub speedup_direct_vs_rho_ops: f64,
    pub speedup_ratrec_vs_rho_ops: f64,
    pub speedup_ratrec_vs_rho_wall: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub rows: Vec<Panel1BitRow>,
    pub total_targets: usize,
    pub direct_verified: usize,
    pub ratrec_verified: usize,
    pub rho_verified: usize,
    pub direct_ols_slope: f64,
    pub direct_ols_se: f64,
    pub ratrec_ols_slope: f64,
    pub ratrec_ols_se: f64,
    pub ratrec_late_slope_26_34: f64,
    pub rho_ols_slope: f64,
    pub rho_ols_se: f64,
    pub speedup_30b_direct: f64,
    pub speedup_34b_direct: f64,
    pub speedup_30b_ratrec: f64,
    pub speedup_34b_ratrec: f64,
    pub speedup_34b_ratrec_wall: f64,
}

pub fn run_panel1(reg: &BTreeMap<u32, GroupPair>, cfg: &SeedsConfig) -> Panel1Report {
    let mut rng_t = SplitMix64::new(cfg.stream("panel1_targets"));
    let mut rng_dir = SplitMix64::new(cfg.stream("panel1_ic_direct"));
    let mut rng_rat = SplitMix64::new(cfg.stream("panel1_ic_ratrec"));
    let mut rng_rho = SplitMix64::new(cfg.stream("panel1_rho_fpstar"));

    let mut rows = Vec::new();
    let mut total_targets = 0usize;
    let mut total_dir_v = 0usize;
    let mut total_rat_v = 0usize;
    let mut total_rho_v = 0usize;

    for &b in &cfg.panel1_bits {
        let gp = &reg[&b];
        let p = gp.fpstar.p;
        let q = gp.fpstar.q;
        let g = gp.fpstar.g;
        let nt = cfg.panel1_targets;
        total_targets += nt;

        let mut dir_ops = 0.0;
        let mut dir_ops30 = 0.0;
        let mut dir_us = 0.0;
        let mut dir_v = 0usize;
        let mut dir_fb = 0usize;

        let mut rat_ops = 0.0;
        let mut rat_ops30 = 0.0;
        let mut rat_us = 0.0;
        let mut rat_v = 0usize;
        let mut rat_fb = 0usize;

        let mut rho_ops = 0.0;
        let mut rho_ops30 = 0.0;
        let mut rho_us = 0.0;
        let mut rho_v = 0usize;

        for _ in 0..nt {
            let k_true = rng_t.gen_range_inclusive(2, q - 2);
            let h = pow_mod(g, k_true, p);

            let rd = fpstar_ic_direct(b, p, q, g, h, &mut rng_dir);
            assert!(rd.verified, "Panel 1 direct IC failed verification at {b}b");
            dir_ops += rd.total_ops as f64;
            dir_ops30 += rd.ops30 as f64;
            dir_us += rd.wall_us as f64;
            dir_fb = rd.fb_size;
            if rd.verified {
                dir_v += 1;
            }

            let rr = fpstar_ic_ratrec(b, p, q, g, h, &mut rng_rat);
            assert!(rr.verified, "Panel 1 ratrec IC failed verification at {b}b");
            rat_ops += rr.total_ops as f64;
            rat_ops30 += rr.ops30 as f64;
            rat_us += rr.wall_us as f64;
            rat_fb = rr.fb_size;
            if rr.verified {
                rat_v += 1;
            }

            let rrho = fpstar_rho_w16(p, q, g, h, &mut rng_rho);
            assert!(rrho.verified, "Panel 1 F_p* rho failed verification at {b}b");
            rho_ops += rrho.total_ops as f64;
            rho_ops30 += rrho.ops30 as f64;
            rho_us += rrho.wall_us as f64;
            if rrho.verified {
                rho_v += 1;
            }
        }

        total_dir_v += dir_v;
        total_rat_v += rat_v;
        total_rho_v += rho_v;

        let nf = nt as f64;
        let dm = dir_ops / nf;
        let rm = rat_ops / nf;
        let rhom = rho_ops / nf;
        let rat_us_m = rat_us / nf;
        let rho_us_m = rho_us / nf;

        rows.push(Panel1BitRow {
            bits: b,
            p,
            q,
            targets: nt,
            direct_verified: dir_v,
            ratrec_verified: rat_v,
            rho_verified: rho_v,
            direct_fb_size: dir_fb,
            ratrec_fb_size: rat_fb,
            direct_mean_ops: dm,
            direct_mean_ops30: dir_ops30 / nf,
            direct_mean_wall_us: dir_us / nf,
            ratrec_mean_ops: rm,
            ratrec_mean_ops30: rat_ops30 / nf,
            ratrec_mean_wall_us: rat_us_m,
            rho_mean_ops: rhom,
            rho_mean_ops30: rho_ops30 / nf,
            rho_mean_wall_us: rho_us_m,
            speedup_direct_vs_rho_ops: rhom / dm,
            speedup_ratrec_vs_rho_ops: rhom / rm,
            speedup_ratrec_vs_rho_wall: if rat_us_m > 0.0 {
                rho_us_m / rat_us_m
            } else {
                0.0
            },
        });
    }

    let xs: Vec<f64> = rows.iter().map(|r| (r.q as f64).log2()).collect();
    let y_dir: Vec<f64> = rows.iter().map(|r| r.direct_mean_ops.log2()).collect();
    let y_rat: Vec<f64> = rows.iter().map(|r| r.ratrec_mean_ops.log2()).collect();
    let y_rho: Vec<f64> = rows.iter().map(|r| r.rho_mean_ops.log2()).collect();

    let fit_dir = ols_fit(&xs, &y_dir);
    let fit_rat = ols_fit(&xs, &y_rat);
    let fit_rho = ols_fit(&xs, &y_rho);

    let late_xs: Vec<f64> = rows
        .iter()
        .filter(|r| r.bits >= 26)
        .map(|r| (r.q as f64).log2())
        .collect();
    let late_y_rat: Vec<f64> = rows
        .iter()
        .filter(|r| r.bits >= 26)
        .map(|r| r.ratrec_mean_ops.log2())
        .collect();
    let fit_rat_late = ols_fit(&late_xs, &late_y_rat);

    let r30 = rows.iter().find(|r| r.bits == 30).unwrap();
    let r34 = rows.iter().find(|r| r.bits == 34).unwrap();

    Panel1Report {
        rows: rows.clone(),
        total_targets,
        direct_verified: total_dir_v,
        ratrec_verified: total_rat_v,
        rho_verified: total_rho_v,
        direct_ols_slope: fit_dir.slope,
        direct_ols_se: fit_dir.se_slope,
        ratrec_ols_slope: fit_rat.slope,
        ratrec_ols_se: fit_rat.se_slope,
        ratrec_late_slope_26_34: fit_rat_late.slope,
        rho_ols_slope: fit_rho.slope,
        rho_ols_se: fit_rho.se_slope,
        speedup_30b_direct: r30.speedup_direct_vs_rho_ops,
        speedup_34b_direct: r34.speedup_direct_vs_rho_ops,
        speedup_30b_ratrec: r30.speedup_ratrec_vs_rho_ops,
        speedup_34b_ratrec: r34.speedup_ratrec_vs_rho_ops,
        speedup_34b_ratrec_wall: r34.speedup_ratrec_vs_rho_wall,
    }
}

#[derive(Clone, Debug)]
pub struct Panel2SmoothCell {
    pub bits: u32,
    pub p: u64,
    pub u: u32,
    pub b_bound: u64,
    pub dickman_rho: f64,
    pub fpstar_rate: f64,
    pub ec_coord_rate: f64,
    pub coord_vs_fpstar_ratio: f64,
    pub coord_vs_fpstar_z: f64,
    pub ec_fb_points: usize,
    pub ec_m2_existential_emp: f64,
    pub ec_m2_existential_theory: f64,
    pub ec_m2_random_pair_density: f64,
    pub ec_m2_random_pair_theory: f64,
    pub dickman_over_ec_m2_existential: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2HomRow {
    pub bits: u32,
    pub p: u64,
    pub n_order: u64,
    pub triples: usize,
    pub fpstar_mul_hom_hits: usize,
    pub fpstar_smooth_lift_checked: usize,
    pub fpstar_smooth_lift_valid: usize,
    pub ec_mul_hom_hits: usize,
    pub ec_add_hom_hits: usize,
    pub ec_gcd2_cond_total: usize,
    pub ec_gcd2_cond_hits: usize,
    pub ec_gcd3_cond_total: usize,
    pub ec_gcd3_cond_hits: usize,
    pub ec_gcd5_cond_total: usize,
    pub ec_gcd5_cond_hits: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub smooth_cells: Vec<Panel2SmoothCell>,
    pub hom_rows: Vec<Panel2HomRow>,
    pub total_hom_triples: usize,
    pub total_fpstar_hom_hits: usize,
    pub total_ec_mul_hits: usize,
    pub total_ec_add_hits: usize,
    pub max_abs_z_coord_vs_fpstar: f64,
    pub mean_ratio_coord_vs_fpstar: f64,
    pub fpstar_slope_u2: f64,
    pub fpstar_slope_u3: f64,
    pub fpstar_slope_u4: f64,
    pub ec_coord_slope_u2: f64,
    pub ec_coord_slope_u3: f64,
    pub ec_coord_slope_u4: f64,
    pub ec_m2_exist_slope_u3: f64,
    pub ec_m2_exist_slope_u4: f64,
    pub ec_m2_pair_slope_u2: f64,
    pub ec_m2_pair_slope_u3: f64,
    pub ec_m2_pair_slope_u4: f64,
    pub ec_gcd2_rate: f64,
    pub ec_gcd3_rate: f64,
    pub ec_gcd5_rate: f64,
    pub matched_lp_fb_ec_m2_28b: f64,
}

/// Count all points P = (x, +/- y) on E(F_p) with 1 <= x <= b_bound and collect them.
fn collect_ec_fb_points_up_to_x(curve: &Curve, b_bound: u64) -> Vec<Point> {
    let p = curve.p;
    let mut pts = Vec::with_capacity((b_bound as usize).min(65536) + 16);
    for x in 1..=b_bound.min(p - 1) {
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(
            add_mod(mul_mod(x2, x, p), mul_mod(curve.a, x, p), p),
            curve.b,
            p,
        );
        if let Some(y) = sqrt_mod(rhs, p) {
            pts.push(Point::new(x, y));
            if y != 0 {
                pts.push(Point::new(x, p - y));
            }
        }
    }
    pts
}

/// Test whether target P is representable as P = P_1 + P_2 with P_1, P_2 in fb_pts (x <= b_bound).
/// Uses Montgomery batch inversion across fb_pts chunks for speed!
fn is_ec_m2_decomposable(curve: &Curve, target: Point, fb_pts: &[Point], b_bound: u64) -> bool {
    const CHUNK: usize = 64;
    let mut a_buf = [Point::INF; CHUNK];
    let mut b_buf = [Point::INF; CHUNK];
    let mut out_buf = [Point::INF; CHUNK];

    let mut idx = 0usize;
    while idx < fb_pts.len() {
        let len = (fb_pts.len() - idx).min(CHUNK);
        for j in 0..len {
            a_buf[j] = target;
            b_buf[j] = curve.neg(fb_pts[idx + j]);
        }
        curve.batch_add(&a_buf[..len], &b_buf[..len], &mut out_buf[..len]);
        for pt in &out_buf[..len] {
            if !pt.inf && pt.x >= 1 && pt.x <= b_bound {
                return true;
            }
        }
        idx += len;
    }
    false
}

pub fn run_panel2(reg: &BTreeMap<u32, GroupPair>, cfg: &SeedsConfig) -> Panel2Report {
    let mut rng_fp = SplitMix64::new(cfg.stream("panel2_fpstar_smooth"));
    let mut rng_ec = SplitMix64::new(cfg.stream("panel2_ec_coord_smooth"));
    let mut rng_hom = SplitMix64::new(cfg.stream("panel2_homomorphism_audit"));
    let mut rng_m2 = SplitMix64::new(cfg.stream("panel2_ec_m2_group_smooth"));

    let mut smooth_cells = Vec::new();
    let mut hom_rows = Vec::new();
    let mut matched_lp_fb_ec_m2_28b = 0.0;

    for &b in &cfg.panel2_bits {
        let gp = &reg[&b];
        let p = gp.fpstar.p;
        let q = gp.fpstar.q;
        let g = gp.fpstar.g;
        let curve = &gp.ec;
        let n_ord = curve.order;
        let m_samples = cfg.panel2_smooth_samples;

        let b_bounds: Vec<u64> = cfg
            .panel2_u_grid
            .iter()
            .map(|&u| (p as f64).powf(1.0 / (u as f64)).floor() as u64)
            .collect();

        // 1. F_p^* Z-smoothness across u in {2, 3, 4} in one exact P^+(v) pass
        let mut fp_hits = vec![0usize; cfg.panel2_u_grid.len()];
        let mut fp_lift_checked = 0usize;
        let mut fp_lift_valid = 0usize;
        let b_u3 = b_bounds[1]; // check exact factorization lift on all u=3 smooth hits

        let mut v_cur = pow_mod(g, rng_fp.gen_range_inclusive(1, q - 1), p);
        for _ in 0..m_samples {
            // Mix random jump every 64 steps so samples are completely independent in G_q
            let step_e = rng_fp.gen_range_inclusive(1, q - 1);
            let _ = v_cur;
            v_cur = pow_mod(g, step_e, p);
            let lpf = largest_prime_factor(v_cur);
            for (ui, &bb) in b_bounds.iter().enumerate() {
                if lpf <= bb {
                    fp_hits[ui] += 1;
                }
            }
            if lpf <= b_u3 {
                fp_lift_checked += 1;
                let facs = factor_complete(v_cur);
                let mut prod = 1u64;
                for (pr, e) in facs {
                    prod = mul_mod(prod, pow_mod(pr % p, e as u64, p), p);
                }
                if prod == v_cur {
                    fp_lift_valid += 1;
                }
            }
        }

        // 2. E(F_p) Coordinate-Factoring Mirage: exact P^+(x([k]G)) via W=32 batched random walks
        let mut ec_hits = vec![0usize; cfg.panel2_u_grid.len()];
        const WB: usize = 32;
        let mut pts = [Point::INF; WB];
        let mut step_pts = [Point::INF; WB];
        let mut out_pts = [Point::INF; WB];
        for i in 0..WB {
            let k = rng_ec.gen_range_inclusive(1, n_ord - 1);
            pts[i] = curve.mul(k, curve.g);
            let s = rng_ec.gen_range_inclusive(1, n_ord - 1);
            step_pts[i] = curve.mul(s, curve.g);
        }
        let mut done = 0usize;
        while done < m_samples {
            curve.batch_add(&pts, &step_pts, &mut out_pts);
            pts = out_pts;
            for pt in &pts {
                if done >= m_samples {
                    break;
                }
                if !pt.inf && pt.x > 0 {
                    let lpf = largest_prime_factor(pt.x);
                    for (ui, &bb) in b_bounds.iter().enumerate() {
                        if lpf <= bb {
                            ec_hits[ui] += 1;
                        }
                    }
                    done += 1;
                }
            }
        }

        // 3. Homomorphism & Prime-Divisor Inheritance Audit (20,000 triples per b)
        let n_triples = cfg.panel2_hom_triples;
        let mut fp_mul_hom = 0usize;
        let mut ec_mul_hom = 0usize;
        let mut ec_add_hom = 0usize;
        let mut gcd2_tot = 0usize;
        let mut gcd2_hit = 0usize;
        let mut gcd3_tot = 0usize;
        let mut gcd3_hit = 0usize;
        let mut gcd5_tot = 0usize;
        let mut gcd5_hit = 0usize;

        // Generate pairs (P, Q) and P+Q in batches of 32
        let mut p_lanes = [Point::INF; WB];
        let mut q_lanes = [Point::INF; WB];
        let mut sp_lanes = [Point::INF; WB];
        let mut sq_lanes = [Point::INF; WB];
        let mut sum_lanes = [Point::INF; WB];
        for i in 0..WB {
            p_lanes[i] = curve.mul(rng_hom.gen_range_inclusive(1, n_ord - 1), curve.g);
            q_lanes[i] = curve.mul(rng_hom.gen_range_inclusive(1, n_ord - 1), curve.g);
            sp_lanes[i] = curve.mul(rng_hom.gen_range_inclusive(1, n_ord - 1), curve.g);
            sq_lanes[i] = curve.mul(rng_hom.gen_range_inclusive(1, n_ord - 1), curve.g);
        }
        let mut t_done = 0usize;
        while t_done < n_triples {
            curve.batch_add(&p_lanes, &sp_lanes, &mut out_pts);
            p_lanes = out_pts;
            curve.batch_add(&q_lanes, &sq_lanes, &mut out_pts);
            q_lanes = out_pts;
            curve.batch_add(&p_lanes, &q_lanes, &mut sum_lanes);

            for i in 0..WB {
                if t_done >= n_triples {
                    break;
                }
                // E(F_p) coordinate homomorphism checks on (P, Q, P+Q)
                let pp = p_lanes[i];
                let qq = q_lanes[i];
                let pq = sum_lanes[i];
                if !pp.inf && !qq.inf && !pq.inf {
                    // Matched F_p* multiplicative homomorphism check on random (a, b)
                    let a = rng_hom.gen_range_inclusive(1, q - 1);
                    let bb = rng_hom.gen_range_inclusive(1, q - 1);
                    let ga = pow_mod(g, a, p);
                    let gb = pow_mod(g, bb, p);
                    let gab = pow_mod(g, add_mod(a, bb, q), p);
                    if mul_mod(ga, gb, p) == gab {
                        fp_mul_hom += 1;
                    }
                    if pq.x == mul_mod(pp.x, qq.x, p) {
                        ec_mul_hom += 1;
                    }
                    if pq.x == add_mod(pp.x, qq.x, p) {
                        ec_add_hom += 1;
                    }
                    let g_xy = gcd_u64(pp.x, qq.x);
                    if g_xy.is_multiple_of(2) {
                        gcd2_tot += 1;
                        if pq.x.is_multiple_of(2) {
                            gcd2_hit += 1;
                        }
                    }
                    if g_xy.is_multiple_of(3) {
                        gcd3_tot += 1;
                        if pq.x.is_multiple_of(3) {
                            gcd3_hit += 1;
                        }
                    }
                    if g_xy.is_multiple_of(5) {
                        gcd5_tot += 1;
                        if pq.x.is_multiple_of(5) {
                            gcd5_hit += 1;
                        }
                    }
                    t_done += 1;
                }
            }
        }

        hom_rows.push(Panel2HomRow {
            bits: b,
            p,
            n_order: n_ord,
            triples: n_triples,
            fpstar_mul_hom_hits: fp_mul_hom,
            fpstar_smooth_lift_checked: fp_lift_checked,
            fpstar_smooth_lift_valid: fp_lift_valid,
            ec_mul_hom_hits: ec_mul_hom,
            ec_add_hom_hits: ec_add_hom,
            ec_gcd2_cond_total: gcd2_tot,
            ec_gcd2_cond_hits: gcd2_hit,
            ec_gcd3_cond_total: gcd3_tot,
            ec_gcd3_cond_hits: gcd3_hit,
            ec_gcd5_cond_total: gcd5_tot,
            ec_gcd5_cond_hits: gcd5_hit,
        });

        // 4. True E(F_p) m=2 Group Smoothness across u in {2, 3, 4}
        for (ui, &u) in cfg.panel2_u_grid.iter().enumerate() {
            let bb = b_bounds[ui];
            let rho = dickman_rho_exact(u);
            let fp_rate = (fp_hits[ui] as f64) / (m_samples as f64);
            let ec_rate = (ec_hits[ui] as f64) / (m_samples as f64);
            let ratio = if fp_rate > 0.0 {
                ec_rate / fp_rate
            } else {
                1.0
            };
            let pooled = ((fp_hits[ui] + ec_hits[ui]) as f64) / ((2 * m_samples) as f64);
            let se = (2.0 * pooled * (1.0 - pooled) / (m_samples as f64)).sqrt();
            let z = if se > 0.0 {
                (ec_rate - fp_rate) / se
            } else {
                0.0
            };

            let fb_pts = collect_ec_fb_points_up_to_x(curve, bb);
            let fb_cnt = fb_pts.len();
            let nf = n_ord as f64;
            let fb_f = fb_cnt as f64;

            // Exact existential m=2 density via Monte Carlo lookup (P - P_1 in FB)
            // Keep sample budget bounded so total wall time stays < 10 s even at 28b!
            let n_exist_samples = if u == 2 {
                if b >= 26 {
                    100
                } else {
                    cfg.panel2_ec_m2_u2
                }
            } else {
                cfg.panel2_ec_m2_u34
            };
            let mut exist_hits = 0usize;
            for _ in 0..n_exist_samples {
                let k = rng_m2.gen_range_inclusive(1, n_ord - 1);
                let target = curve.mul(k, curve.g);
                if is_ec_m2_decomposable(curve, target, &fb_pts, bb) {
                    exist_hits += 1;
                }
            }
            let exist_emp = (exist_hits as f64) / (n_exist_samples as f64);
            let lambda = (fb_f * (fb_f + 1.0) / 2.0) / nf;
            let exist_theory = 1.0 - (-lambda).exp();

            // Exact unordered random-pair m=2 split density: (|FB|/N)^2 / 2 ~ p^{2/u - 2} / 2
            let pair_density = 0.5 * (fb_f / nf) * (fb_f / nf);
            let pair_theory = 0.5 * (p as f64).powf(2.0 / (u as f64) - 2.0);
            let ratio_dickman_over_m2 = if exist_theory > 0.0 {
                rho / exist_theory
            } else {
                0.0
            };

            smooth_cells.push(Panel2SmoothCell {
                bits: b,
                p,
                u,
                b_bound: bb,
                dickman_rho: rho,
                fpstar_rate: fp_rate,
                ec_coord_rate: ec_rate,
                coord_vs_fpstar_ratio: ratio,
                coord_vs_fpstar_z: z,
                ec_fb_points: fb_cnt,
                ec_m2_existential_emp: exist_emp,
                ec_m2_existential_theory: exist_theory,
                ec_m2_random_pair_density: pair_density,
                ec_m2_random_pair_theory: pair_theory,
                dickman_over_ec_m2_existential: ratio_dickman_over_m2,
            });
        }

        if b == 28 {
            // Matched L_p[1/2] factor base size at 28b (~ 46 points -> 92 signed points)
            let matched_fb = 92.0f64;
            matched_lp_fb_ec_m2_28b = (matched_fb * matched_fb) / (2.0 * (n_ord as f64));
        }
    }

    let slope_for = |u_target: u32, extractor: fn(&Panel2SmoothCell) -> f64| -> f64 {
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for c in &smooth_cells {
            if c.u == u_target {
                let v = extractor(c);
                if v > 0.0 {
                    xs.push((c.p as f64).log2());
                    ys.push(v.log2());
                }
            }
        }
        ols_fit(&xs, &ys).slope
    };

    let total_hom_triples: usize = hom_rows.iter().map(|r| r.triples).sum();
    let total_fpstar_hom_hits: usize = hom_rows.iter().map(|r| r.fpstar_mul_hom_hits).sum();
    let total_ec_mul_hits: usize = hom_rows.iter().map(|r| r.ec_mul_hom_hits).sum();
    let total_ec_add_hits: usize = hom_rows.iter().map(|r| r.ec_add_hom_hits).sum();

    let max_abs_z = smooth_cells
        .iter()
        .map(|c| c.coord_vs_fpstar_z.abs())
        .fold(0.0f64, f64::max);
    let mean_ratio = smooth_cells
        .iter()
        .map(|c| c.coord_vs_fpstar_ratio)
        .sum::<f64>()
        / (smooth_cells.len() as f64);

    let g2t: usize = hom_rows.iter().map(|r| r.ec_gcd2_cond_total).sum();
    let g2h: usize = hom_rows.iter().map(|r| r.ec_gcd2_cond_hits).sum();
    let g3t: usize = hom_rows.iter().map(|r| r.ec_gcd3_cond_total).sum();
    let g3h: usize = hom_rows.iter().map(|r| r.ec_gcd3_cond_hits).sum();
    let g5t: usize = hom_rows.iter().map(|r| r.ec_gcd5_cond_total).sum();
    let g5h: usize = hom_rows.iter().map(|r| r.ec_gcd5_cond_hits).sum();

    Panel2Report {
        fpstar_slope_u2: slope_for(2, |c| c.fpstar_rate),
        fpstar_slope_u3: slope_for(3, |c| c.fpstar_rate),
        fpstar_slope_u4: slope_for(4, |c| c.fpstar_rate),
        ec_coord_slope_u2: slope_for(2, |c| c.ec_coord_rate),
        ec_coord_slope_u3: slope_for(3, |c| c.ec_coord_rate),
        ec_coord_slope_u4: slope_for(4, |c| c.ec_coord_rate),
        ec_m2_exist_slope_u3: slope_for(3, |c| c.ec_m2_existential_theory),
        ec_m2_exist_slope_u4: slope_for(4, |c| c.ec_m2_existential_theory),
        ec_m2_pair_slope_u2: slope_for(2, |c| c.ec_m2_random_pair_density),
        ec_m2_pair_slope_u3: slope_for(3, |c| c.ec_m2_random_pair_density),
        ec_m2_pair_slope_u4: slope_for(4, |c| c.ec_m2_random_pair_density),
        smooth_cells,
        hom_rows,
        total_hom_triples,
        total_fpstar_hom_hits,
        total_ec_mul_hits,
        total_ec_add_hits,
        max_abs_z_coord_vs_fpstar: max_abs_z,
        mean_ratio_coord_vs_fpstar: mean_ratio,
        ec_gcd2_rate: (g2h as f64) / (g2t as f64),
        ec_gcd3_rate: (g3h as f64) / (g3t as f64),
        ec_gcd5_rate: (g5h as f64) / (g5t as f64),
        matched_lp_fb_ec_m2_28b,
    }
}

#[derive(Clone, Debug)]
pub struct Panel3BitRow {
    pub bits: u32,
    pub p: u64,
    pub q_fpstar: u64,
    pub n_ec: u64,
    pub targets: usize,
    pub fpstar_ic_direct_ops: f64,
    pub fpstar_ic_direct_ops30: f64,
    pub fpstar_ic_direct_us: f64,
    pub fpstar_ic_ratrec_ops: f64,
    pub fpstar_ic_ratrec_ops30: f64,
    pub fpstar_ic_ratrec_us: f64,
    pub fpstar_rho_ops: f64,
    pub fpstar_rho_ops30: f64,
    pub fpstar_rho_us: f64,
    pub ec_rho_group_ops: f64,
    pub ec_rho_ops30: f64,
    pub ec_rho_us: f64,
    pub ec_ic_m2_group_ops: Option<f64>,
    pub ec_ic_m2_ops30: Option<f64>,
    pub ec_ic_m2_us: Option<f64>,
    pub ec_ic_m2_over_ec_rho_ops: Option<f64>,
    pub all_verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub rows: Vec<Panel3BitRow>,
    pub total_solves: usize,
    pub total_verified: usize,
    pub slope_fpstar_ic_direct_ops30: f64,
    pub slope_fpstar_ic_ratrec_ops30: f64,
    pub slope_fpstar_rho_ops30: f64,
    pub slope_ec_rho_group_ops: f64,
    pub slope_ec_rho_ops30: f64,
    pub slope_ec_ic_m2_group_ops: f64,
    pub slope_ec_ic_m2_ops30: f64,
    pub ec_ic_m2_over_rho_30b_ops: f64,
    pub ec_ic_m2_over_rho_30b_ops30: f64,
    pub fpstar_ic_ratrec_vs_rho_34b_ops30: f64,
}

pub fn run_panel3(reg: &BTreeMap<u32, GroupPair>, cfg: &SeedsConfig) -> Panel3Report {
    let mut rng_t = SplitMix64::new(cfg.stream("panel3_targets"));
    let mut rng_dir = SplitMix64::new(cfg.stream("panel3_ic_direct"));
    let mut rng_rat = SplitMix64::new(cfg.stream("panel3_ic_ratrec"));
    let mut rng_frho = SplitMix64::new(cfg.stream("panel3_rho_fpstar"));
    let mut rng_erho = SplitMix64::new(cfg.stream("panel3_rho_ec"));
    let mut rng_em2 = SplitMix64::new(cfg.stream("panel3_ec_m2_ic"));

    let mut rows = Vec::new();
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;

    for &b in &cfg.panel3_bits {
        let gp = &reg[&b];
        let p = gp.fpstar.p;
        let q = gp.fpstar.q;
        let g = gp.fpstar.g;
        let ec = &gp.ec;
        let n_ec = ec.order;
        let nt = cfg.panel3_targets;

        let mut dir_ops = 0.0;
        let mut dir_o30 = 0.0;
        let mut dir_us = 0.0;
        let mut rat_ops = 0.0;
        let mut rat_o30 = 0.0;
        let mut rat_us = 0.0;
        let mut fr_ops = 0.0;
        let mut fr_o30 = 0.0;
        let mut fr_us = 0.0;
        let mut er_ops = 0.0;
        let mut er_o30 = 0.0;
        let mut er_us = 0.0;
        let mut em2_ops = 0.0;
        let mut em2_o30 = 0.0;
        let mut em2_us = 0.0;
        let mut all_ok = true;
        let run_m2 = b <= cfg.panel3_ec_m2_max_bits;

        for _ in 0..nt {
            let kf = rng_t.gen_range_inclusive(2, q - 2);
            let h = pow_mod(g, kf, p);
            let ke = rng_t.gen_range_inclusive(2, n_ec - 2);
            let q_pt = ec.mul(ke, ec.g);

            let rd = fpstar_ic_direct(b, p, q, g, h, &mut rng_dir);
            total_solves += 1;
            if rd.verified {
                total_verified += 1;
            } else {
                all_ok = false;
            }
            dir_ops += rd.total_ops as f64;
            dir_o30 += rd.ops30 as f64;
            dir_us += rd.wall_us as f64;

            let rr = fpstar_ic_ratrec(b, p, q, g, h, &mut rng_rat);
            total_solves += 1;
            if rr.verified {
                total_verified += 1;
            } else {
                all_ok = false;
            }
            rat_ops += rr.total_ops as f64;
            rat_o30 += rr.ops30 as f64;
            rat_us += rr.wall_us as f64;

            let rfr = fpstar_rho_w16(p, q, g, h, &mut rng_frho);
            total_solves += 1;
            if rfr.verified {
                total_verified += 1;
            } else {
                all_ok = false;
            }
            fr_ops += rfr.total_ops as f64;
            fr_o30 += rfr.ops30 as f64;
            fr_us += rfr.wall_us as f64;

            let rer = ec_rho_w16(ec, q_pt, &mut rng_erho);
            total_solves += 1;
            if rer.verified {
                total_verified += 1;
            } else {
                all_ok = false;
            }
            er_ops += rer.total_group_ops as f64;
            er_o30 += rer.ops30 as f64;
            er_us += rer.wall_us as f64;

            if run_m2 {
                let rm2 = ec_ic_m2(ec, q_pt, &mut rng_em2);
                total_solves += 1;
                if rm2.verified {
                    total_verified += 1;
                } else {
                    all_ok = false;
                }
                em2_ops += rm2.total_group_ops as f64;
                em2_o30 += rm2.ops30 as f64;
                em2_us += rm2.wall_us as f64;
            }
        }

        let nf = nt as f64;
        let er_ops_m = er_ops / nf;
        let (m2_ops_opt, m2_o30_opt, m2_us_opt, m2_ratio_opt) = if run_m2 {
            let m2_m = em2_ops / nf;
            (
                Some(m2_m),
                Some(em2_o30 / nf),
                Some(em2_us / nf),
                Some(m2_m / er_ops_m),
            )
        } else {
            (None, None, None, None)
        };

        assert!(all_ok, "Panel 3 solve verification failed at {b}b");
        rows.push(Panel3BitRow {
            bits: b,
            p,
            q_fpstar: q,
            n_ec,
            targets: nt,
            fpstar_ic_direct_ops: dir_ops / nf,
            fpstar_ic_direct_ops30: dir_o30 / nf,
            fpstar_ic_direct_us: dir_us / nf,
            fpstar_ic_ratrec_ops: rat_ops / nf,
            fpstar_ic_ratrec_ops30: rat_o30 / nf,
            fpstar_ic_ratrec_us: rat_us / nf,
            fpstar_rho_ops: fr_ops / nf,
            fpstar_rho_ops30: fr_o30 / nf,
            fpstar_rho_us: fr_us / nf,
            ec_rho_group_ops: er_ops_m,
            ec_rho_ops30: er_o30 / nf,
            ec_rho_us: er_us / nf,
            ec_ic_m2_group_ops: m2_ops_opt,
            ec_ic_m2_ops30: m2_o30_opt,
            ec_ic_m2_us: m2_us_opt,
            ec_ic_m2_over_ec_rho_ops: m2_ratio_opt,
            all_verified: all_ok,
        });
    }

    let x_q: Vec<f64> = rows.iter().map(|r| (r.q_fpstar as f64).log2()).collect();
    let x_n: Vec<f64> = rows.iter().map(|r| (r.n_ec as f64).log2()).collect();

    let slope_dir = ols_fit(
        &x_q,
        &rows
            .iter()
            .map(|r| r.fpstar_ic_direct_ops30.log2())
            .collect::<Vec<_>>(),
    )
    .slope;
    let slope_rat = ols_fit(
        &x_q,
        &rows
            .iter()
            .map(|r| r.fpstar_ic_ratrec_ops30.log2())
            .collect::<Vec<_>>(),
    )
    .slope;
    let slope_frho = ols_fit(
        &x_q,
        &rows
            .iter()
            .map(|r| r.fpstar_rho_ops30.log2())
            .collect::<Vec<_>>(),
    )
    .slope;
    let slope_erho_g = ols_fit(
        &x_n,
        &rows
            .iter()
            .map(|r| r.ec_rho_group_ops.log2())
            .collect::<Vec<_>>(),
    )
    .slope;
    let slope_erho_o30 = ols_fit(
        &x_n,
        &rows
            .iter()
            .map(|r| r.ec_rho_ops30.log2())
            .collect::<Vec<_>>(),
    )
    .slope;

    let m2_x: Vec<f64> = rows
        .iter()
        .filter(|r| r.ec_ic_m2_group_ops.is_some())
        .map(|r| (r.n_ec as f64).log2())
        .collect();
    let m2_yg: Vec<f64> = rows
        .iter()
        .filter_map(|r| r.ec_ic_m2_group_ops.map(|v| v.log2()))
        .collect();
    let m2_yo30: Vec<f64> = rows
        .iter()
        .filter_map(|r| r.ec_ic_m2_ops30.map(|v| v.log2()))
        .collect();

    let slope_em2_g = ols_fit(&m2_x, &m2_yg).slope;
    let slope_em2_o30 = ols_fit(&m2_x, &m2_yo30).slope;

    let r30 = rows.iter().find(|r| r.bits == 30).unwrap();
    let r34 = rows.iter().find(|r| r.bits == 34).unwrap();
    let m2_over_rho_30_g = r30.ec_ic_m2_over_ec_rho_ops.unwrap();
    let m2_over_rho_30_o30 = r30.ec_ic_m2_ops30.unwrap() / r30.ec_rho_ops30;
    let fp_rat_vs_rho_34 = r34.fpstar_rho_ops30 / r34.fpstar_ic_ratrec_ops30;

    Panel3Report {
        rows,
        total_solves,
        total_verified,
        slope_fpstar_ic_direct_ops30: slope_dir,
        slope_fpstar_ic_ratrec_ops30: slope_rat,
        slope_fpstar_rho_ops30: slope_frho,
        slope_ec_rho_group_ops: slope_erho_g,
        slope_ec_rho_ops30: slope_erho_o30,
        slope_ec_ic_m2_group_ops: slope_em2_g,
        slope_ec_ic_m2_ops30: slope_em2_o30,
        ec_ic_m2_over_rho_30b_ops: m2_over_rho_30_g,
        ec_ic_m2_over_rho_30b_ops30: m2_over_rho_30_o30,
        fpstar_ic_ratrec_vs_rho_34b_ops30: fp_rat_vs_rho_34,
    }
}
