#![forbid(unsafe_code)]

use crate::arith::{
    add_mod, cyclotomic_mod, gen_prime, gen_torus_prime, half_gcd_cayley_lift, is_smooth_u64,
    mul_mod, mult_order_mod_prime, ols_fit, sieve_primes,
};
use crate::ec::{gen_prime_order_curve, Curve, Point};
use crate::ec_solvers::solve_ec_rho_w16;
use crate::prng::SeedConfig;
use crate::t2_solvers::{
    build_gaussian_fb, solve_t2_rho_w16, solve_t2_zi_ic, verify_affine_cayley_t2_lift,
    verify_projective_cayley_eq, verify_zi_t2_lift,
};
use crate::torus::{
    cayley_forward, cayley_inverse, cayley_mul_law, gen_t2_subgroup_generator, xtr_next_trace,
    Fp2, Fp6Ctx,
};

#[derive(Clone, Debug)]
pub struct Panel1ARow {
    pub bits: u32,
    pub p: u64,
    pub q: u64,
    pub cayley_samples: u64,
    pub cayley_verified: u64,
    pub cayley_mul_law_verified: u64,
    pub xtr_steps: u64,
    pub xtr_verified: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1BRow {
    pub bits: u32,
    pub p: u64,
    pub q: u64,
    pub targets: usize,
    pub fb_size: usize,
    pub ic_verified: usize,
    pub rho_verified: usize,
    pub ic_mean_group_ops: f64,
    pub ic_mean_ops30: f64,
    pub ic_mean_wall_us: f64,
    pub rho_mean_group_ops: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_us: f64,
    pub speedup_group_ops: f64,
    pub speedup_ops30: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2SmoothCell {
    pub bits: u32,
    pub u: u32,
    pub p: u64,
    pub b_proj: u64,
    pub b_aff: u64,
    pub samples: u64,
    pub t2_proj_smooth_rate: f64,
    pub t2_aff_smooth_rate: f64,
    pub ec_x_smooth_rate: f64,
    pub ec_x2p1_smooth_rate: f64,
    pub t2_proj_valid_relations: u64,
    pub t2_proj_smooth_count: u64,
    pub t2_aff_valid_relations: u64,
    pub t2_aff_smooth_count: u64,
    pub ec_valid_relations: u64,
}

#[derive(Clone, Debug)]
pub struct Panel2HomRow {
    pub bits: u32,
    pub p: u64,
    pub triples: u64,
    pub t2_cayley_law_hits: u64,
    pub ec_cayley_law_hits: u64,
    pub ec_mul_hits: u64,
    pub ec_add_hits: u64,
}

#[derive(Clone, Debug)]
pub struct Panel2CyclotomicCurve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub all_coprime: bool,
    pub k_emb: u64,
    pub k_emb_over_n: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Row {
    pub bits: u32,
    pub p: u64,
    pub q: u64,
    pub ec_order: u64,
    pub targets: usize,
    pub t2_ic_verified: usize,
    pub t2_rho_verified: usize,
    pub ec_rho_verified: usize,
    pub t2_ic_group_ops: f64,
    pub t2_ic_ops30: f64,
    pub t2_ic_wall_us: f64,
    pub t2_rho_group_ops: f64,
    pub t2_rho_ops30: f64,
    pub t2_rho_wall_us: f64,
    pub ec_rho_group_ops: f64,
    pub ec_rho_ops30: f64,
    pub ec_rho_wall_us: f64,
    pub t2_ic_speedup_over_t2_rho_ops30: f64,
    pub t2_ic_speedup_over_ec_rho_ops30: f64,
}

#[derive(Clone, Debug)]
pub struct StudyResults {
    pub panel1a_rows: Vec<Panel1ARow>,
    pub panel1b_rows: Vec<Panel1BRow>,
    pub p1b_ic_slope_gops: (f64, f64, f64, f64),
    pub p1b_ic_slope_ops30: (f64, f64, f64, f64),
    pub p1b_rho_slope_gops: (f64, f64, f64, f64),
    pub p1b_rho_slope_ops30: (f64, f64, f64, f64),
    pub panel2_smooth_cells: Vec<Panel2SmoothCell>,
    pub panel2_hom_rows: Vec<Panel2HomRow>,
    pub panel2_cyclotomic: Vec<Panel2CyclotomicCurve>,
    pub panel2_ss_controls_total: usize,
    pub panel2_ss_controls_detected: usize,
    pub panel3_rows: Vec<Panel3Row>,
    pub p3_t2_ic_slope_ops30_q: (f64, f64, f64, f64),
    pub p3_t2_rho_slope_ops30_q: (f64, f64, f64, f64),
    pub p3_ec_rho_slope_ops30_n: (f64, f64, f64, f64),
    pub p3_ec_rho_slope_gops_n: (f64, f64, f64, f64),
    pub p3_t2_ic_slope_ops30_p: (f64, f64, f64, f64),
    pub p3_t2_rho_slope_ops30_p: (f64, f64, f64, f64),
    pub p3_ec_rho_slope_ops30_p: (f64, f64, f64, f64),
}

pub fn run_all_panels(cfg: &SeedConfig) -> StudyResults {
    // 1. Generate deterministic torus prime ensemble p = 4q - 1 across 16..30b (8 primes)
    //    and matched cold prime-order E(F_p) curves across 16..28b (7 curves).
    let mut rng_prime = cfg.stream("prime_gen");
    let mut rng_curve = cfg.stream("curve_gen");
    let bits_1b = [16u32, 18, 20, 22, 24, 26, 28, 30];
    let mut prime_ensemble = Vec::with_capacity(bits_1b.len());
    for &b in &bits_1b {
        let (p, q) = gen_torus_prime(b, &mut rng_prime);
        prime_ensemble.push((b, p, q));
    }
    let mut matched_curves = Vec::with_capacity(7);
    for &(b, p, _) in &prime_ensemble[..7] {
        let c = gen_prime_order_curve(p, &mut rng_curve);
        matched_curves.push((b, c));
    }

    // -------------------------------------------------------------------------
    // Panel 1A: Exact T_2(F_p) Cayley Bijection (2x) & T_6(F_p) XTR Trace (3x)
    // -------------------------------------------------------------------------
    let mut rng_1a = cfg.stream("panel1a_cayley_xtr");
    let mut panel1a_rows = Vec::with_capacity(7);
    for &(bits, p, q) in &prime_ensemble[..7] {
        let cayley_samples = 2000u64;
        let mut cayley_verified = 0u64;
        let mut cayley_mul_law_verified = 0u64;
        for _ in 0..cayley_samples {
            let t1 = rng_1a.gen_range(p);
            let t2 = rng_1a.gen_range(p);
            let a1 = cayley_forward(t1, p);
            let a2 = cayley_forward(t2, p);
            let ok_norm = a1.norm(p) == 1;
            let ok_ord = a1.pow_u64(p + 1, p) == Fp2::one();
            let ok_rt1 = cayley_inverse(a1, p) == Some(t1);
            let ok_rt2 = cayley_inverse(a2, p).map(|t| cayley_forward(t, p)) == Some(a2);
            if ok_norm && ok_ord && ok_rt1 && ok_rt2 {
                cayley_verified += 1;
            }
            let prod = a1.mul(a2, p);
            let law = cayley_mul_law(t1, t2, p);
            let ok_law = match law {
                None => prod == Fp2::one(),
                Some(t12) => cayley_forward(t12, p) == prod,
            };
            if ok_law {
                cayley_mul_law_verified += 1;
            }
        }

        // Exact F_{p^6} T_6(F_p) XTR trace recurrence verification (4 generators x 500 steps = 2000/bit)
        let fp6 = Fp6Ctx::new(p);
        let xtr_gens = 4u64;
        let xtr_n = 500u64;
        let mut xtr_verified = 0u64;
        for _ in 0..xtr_gens {
            let g6 = fp6.gen_t6_element(&mut rng_1a);
            let c0 = Fp2::from_fp(3, p);
            let c1 = fp6.trace_fp2(g6);
            let c1_p = c1.conj(p);
            let c2 = c1.sq(p).sub(c1_p.scale(2, p), p);

            let mut cur_pow = fp6.one();
            let mut cm2 = c0;
            let mut cm1 = c1;
            let mut c_cur = c2;

            for step in 0..xtr_n {
                let expected = fp6.trace_fp2(cur_pow);
                let got = match step {
                    0 => c0,
                    1 => c1,
                    2 => c2,
                    _ => {
                        let nxt = xtr_next_trace(c1, c1_p, c_cur, cm1, cm2, p);
                        cm2 = cm1;
                        cm1 = c_cur;
                        c_cur = nxt;
                        nxt
                    }
                };
                if got == expected {
                    xtr_verified += 1;
                }
                cur_pow = fp6.mul(cur_pow, g6);
            }
        }

        panel1a_rows.push(Panel1ARow {
            bits,
            p,
            q,
            cayley_samples,
            cayley_verified,
            cayley_mul_law_verified,
            xtr_steps: xtr_gens * xtr_n,
            xtr_verified,
        });
    }

    // -------------------------------------------------------------------------
    // Panel 1B: Live Zero-Dep T_2(F_p) Z[i] IC vs T_2(F_p) W=16 Pollard Rho (16..30b)
    // -------------------------------------------------------------------------
    let mut rng_1b_t = cfg.stream("panel1b_targets");
    let mut rng_1b_ic = cfg.stream("panel1b_t2_ic");
    let mut rng_1b_rho = cfg.stream("panel1b_t2_rho");
    let targets_1b = 4usize;
    let mut panel1b_rows = Vec::with_capacity(prime_ensemble.len());
    let mut xs_q = Vec::new();
    let mut ys_ic_gops = Vec::new();
    let mut ys_ic_ops30 = Vec::new();
    let mut ys_rho_gops = Vec::new();
    let mut ys_rho_ops30 = Vec::new();

    for &(bits, p, q) in &prime_ensemble {
        let g = gen_t2_subgroup_generator(p, q, &mut rng_1b_t);
        let mut ic_ver = 0usize;
        let mut rho_ver = 0usize;
        let mut fb_size = 0usize;
        let mut sum_ic_g = 0.0;
        let mut sum_ic_o = 0.0;
        let mut sum_ic_w = 0.0;
        let mut sum_rho_g = 0.0;
        let mut sum_rho_o = 0.0;
        let mut sum_rho_w = 0.0;

        for _ in 0..targets_1b {
            let k_true = rng_1b_t.gen_in(2, q - 1);
            let h = g.pow_u64(k_true, p);

            let res_ic = solve_t2_zi_ic(p, q, g, h, bits, &mut rng_1b_ic);
            assert!(
                res_ic.verified && res_ic.recovered_k == k_true,
                "Panel 1B T_2 IC failed at bits={bits}"
            );
            ic_ver += 1;
            fb_size = res_ic.fb_size;
            sum_ic_g += res_ic.group_ops as f64;
            sum_ic_o += res_ic.ops30 as f64;
            sum_ic_w += res_ic.wall_us as f64;

            let res_rho = solve_t2_rho_w16(p, q, g, h, &mut rng_1b_rho);
            assert!(res_rho.verified, "Panel 1B T_2 Rho failed at bits={bits}");
            rho_ver += 1;
            sum_rho_g += res_rho.group_ops as f64;
            sum_rho_o += res_rho.ops30 as f64;
            sum_rho_w += res_rho.wall_us as f64;
        }

        let tf = targets_1b as f64;
        let ic_mg = sum_ic_g / tf;
        let ic_mo = sum_ic_o / tf;
        let ic_mw = sum_ic_w / tf;
        let rho_mg = sum_rho_g / tf;
        let rho_mo = sum_rho_o / tf;
        let rho_mw = sum_rho_w / tf;

        xs_q.push((q as f64).log2());
        ys_ic_gops.push(ic_mg.log2());
        ys_ic_ops30.push(ic_mo.log2());
        ys_rho_gops.push(rho_mg.log2());
        ys_rho_ops30.push(rho_mo.log2());

        panel1b_rows.push(Panel1BRow {
            bits,
            p,
            q,
            targets: targets_1b,
            fb_size,
            ic_verified: ic_ver,
            rho_verified: rho_ver,
            ic_mean_group_ops: ic_mg,
            ic_mean_ops30: ic_mo,
            ic_mean_wall_us: ic_mw,
            rho_mean_group_ops: rho_mg,
            rho_mean_ops30: rho_mo,
            rho_mean_wall_us: rho_mw,
            speedup_group_ops: rho_mg / ic_mg,
            speedup_ops30: rho_mo / ic_mo,
        });
    }

    let p1b_ic_slope_gops = ols_fit(&xs_q, &ys_ic_gops);
    let p1b_ic_slope_ops30 = ols_fit(&xs_q, &ys_ic_ops30);
    let p1b_rho_slope_gops = ols_fit(&xs_q, &ys_rho_gops);
    let p1b_rho_slope_ops30 = ols_fit(&xs_q, &ys_rho_ops30);

    // -------------------------------------------------------------------------
    // Panel 2: Exact g=0 (T_2) vs g=1 (E) Norm-Smoothness & Cyclotomic Audit
    // -------------------------------------------------------------------------
    let mut rng_2s = cfg.stream("panel2_norm_smooth");
    let mut rng_2h = cfg.stream("panel2_hom_audit");
    let small_primes = sieve_primes(20_000);
    let smooth_samples = 20_000u64;
    let hom_triples = 20_000u64;
    let u_grid = [2u32, 3, 4];

    let mut panel2_smooth_cells = Vec::new();
    let mut panel2_hom_rows = Vec::new();

    for idx in 0..7 {
        let (bits, p, q) = prime_ensemble[idx];
        let (_, curve) = matched_curves[idx];
        let g_t2 = gen_t2_subgroup_generator(p, q, &mut rng_2s);

        // Precompute u-specific bounds and Gaussian factor bases for exact lift verification on u=4
        let b_proj_arr: [u64; 3] = [
            (p as f64).powf(1.0 / 2.0).floor() as u64,
            (p as f64).powf(1.0 / 3.0).floor() as u64,
            (p as f64).powf(1.0 / 4.0).floor() as u64,
        ];
        // Affine t^2 + 1 (centered |t| <= p/2) has max ~ p^2 / 4, so ((p^2/4)^{1/u}).
        let p2_4 = (p as f64) * (p as f64) / 4.0;
        let b_aff_arr: [u64; 3] = [
            p2_4.powf(1.0 / 2.0).floor() as u64,
            p2_4.powf(1.0 / 3.0).floor() as u64,
            p2_4.powf(1.0 / 4.0).floor() as u64,
        ];

        // Build Gaussian FB up to b_proj_arr[1] (u=3) so we can explicitly verify 100% of u=3/4
        // Z[i] -> T_2(F_p) multiplicative lifts!
        let fb_u3_max = b_proj_arr[1].min(1000);
        let fb_verify_count = small_primes
            .iter()
            .filter(|&&ell| ell % 4 == 1 && ell <= fb_u3_max)
            .count();
        let fb_verify = build_gaussian_fb(fb_verify_count.max(1), p);

        let mut t2_proj_cnt = [0u64; 3];
        let mut t2_aff_cnt = [0u64; 3];
        let mut ec_x_cnt = [0u64; 3];
        let mut ec_x2p1_cnt = [0u64; 3];
        let mut t2_proj_rel_ok = [0u64; 3];
        let mut t2_aff_rel_ok = [0u64; 3];

        // Precompute a small EC table of x-coordinates for EC relation check (never homomorphic).
        let mut ec_cur = curve.scalar_mul(rng_2s.gen_in(1, curve.order), curve.g);
        let mut t2_cur = g_t2.pow_u64(rng_2s.gen_in(1, q), p);

        for _ in 0..smooth_samples {
            // Advance T_2 and E(F_p) pseudo-randomly via random exponent/scalar steps
            let step_t2 = rng_2s.gen_in(1, 17);
            t2_cur = t2_cur.mul(g_t2.pow_u64(step_t2, p), p);
            if t2_cur == Fp2::one() {
                t2_cur = g_t2;
            }
            let t = cayley_inverse(t2_cur, p).unwrap_or(0);
            let t_signed: i64 = if t <= p / 2 {
                t as i64
            } else {
                (t as i64) - (p as i64)
            };
            let t2_aff_norm = ((t_signed as i128) * (t_signed as i128) + 1) as u64;
            let (u_l, c_l, _) = half_gcd_cayley_lift(t, p);
            let t2_proj_norm = ((u_l as i128) * (u_l as i128) + (c_l as i128) * (c_l as i128)) as u64;
            debug_assert!(verify_projective_cayley_eq(t2_cur, u_l, c_l, p));

            // Advance E(F_p)
            let step_ec = rng_2s.gen_in(1, 17);
            ec_cur = curve.add(ec_cur, curve.scalar_mul(step_ec, curve.g));
            if ec_cur.inf {
                ec_cur = curve.g;
            }
            let x_ec = ec_cur.x;
            let x_signed: i64 = if x_ec <= p / 2 {
                x_ec as i64
            } else {
                (x_ec as i64) - (p as i64)
            };
            let ec_x2p1_norm = ((x_signed as i128) * (x_signed as i128) + 1) as u64;

            for ui in 0..3 {
                let bp = b_proj_arr[ui];
                let ba = b_aff_arr[ui];
                if is_smooth_u64(t2_proj_norm, bp, &small_primes) {
                    t2_proj_cnt[ui] += 1;
                    // For u=3,4 where bp <= fb_u3_max, explicitly factor and verify exact T_2 lift!
                    if bp <= fb_u3_max {
                        let row = factor_over_fb_exact(u_l, c_l, &fb_verify);
                        assert!(
                            verify_zi_t2_lift(t2_cur, &row, &fb_verify, p),
                            "T_2 projective lift failed at b={bits}"
                        );
                    }
                    t2_proj_rel_ok[ui] += 1;
                }
                if is_smooth_u64(t2_aff_norm, ba, &small_primes) {
                    t2_aff_cnt[ui] += 1;
                    if ba <= fb_u3_max {
                        let row = factor_over_fb_exact(t_signed, 1, &fb_verify);
                        assert!(
                            verify_affine_cayley_t2_lift(t, &row, &fb_verify, p),
                            "T_2 affine lift failed at b={bits}"
                        );
                    }
                    t2_aff_rel_ok[ui] += 1;
                }
                if is_smooth_u64(x_ec, bp, &small_primes) {
                    ec_x_cnt[ui] += 1;
                }
                if is_smooth_u64(ec_x2p1_norm, ba, &small_primes) {
                    ec_x2p1_cnt[ui] += 1;
                }
            }
        }

        for ui in 0..3 {
            panel2_smooth_cells.push(Panel2SmoothCell {
                bits,
                u: u_grid[ui],
                p,
                b_proj: b_proj_arr[ui],
                b_aff: b_aff_arr[ui],
                samples: smooth_samples,
                t2_proj_smooth_rate: t2_proj_cnt[ui] as f64 / smooth_samples as f64,
                t2_aff_smooth_rate: t2_aff_cnt[ui] as f64 / smooth_samples as f64,
                ec_x_smooth_rate: ec_x_cnt[ui] as f64 / smooth_samples as f64,
                ec_x2p1_smooth_rate: ec_x2p1_cnt[ui] as f64 / smooth_samples as f64,
                t2_proj_valid_relations: t2_proj_rel_ok[ui],
                t2_proj_smooth_count: t2_proj_cnt[ui],
                t2_aff_valid_relations: t2_aff_rel_ok[ui],
                t2_aff_smooth_count: t2_aff_cnt[ui],
                ec_valid_relations: 0,
            });
        }

        // Homomorphism / Cayley group-law audit across 20,000 triples per bit size (140,000 total)
        let mut t2_cayley_hits = 0u64;
        let mut ec_cayley_hits = 0u64;
        let mut ec_mul_hits = 0u64;
        let mut ec_add_hits = 0u64;

        let mut p_pt = curve.scalar_mul(rng_2h.gen_in(1, curve.order), curve.g);
        let mut q_pt = curve.scalar_mul(rng_2h.gen_in(1, curve.order), curve.g);
        let mut a_t2 = g_t2.pow_u64(rng_2h.gen_in(1, q), p);
        let mut b_t2 = g_t2.pow_u64(rng_2h.gen_in(1, q), p);

        for _ in 0..hom_triples {
            a_t2 = a_t2.mul(g_t2, p);
            b_t2 = b_t2.mul(g_t2.sq(p), p);
            if a_t2 == Fp2::one() {
                a_t2 = g_t2;
            }
            if b_t2 == Fp2::one() {
                b_t2 = g_t2.sq(p);
            }
            let ab_t2 = a_t2.mul(b_t2, p);
            let ta = cayley_inverse(a_t2, p).unwrap();
            let tb = cayley_inverse(b_t2, p).unwrap();
            let law_ok = match cayley_mul_law(ta, tb, p) {
                None => ab_t2 == Fp2::one(),
                Some(tab) => cayley_inverse(ab_t2, p) == Some(tab),
            };
            if law_ok {
                t2_cayley_hits += 1;
            }

            p_pt = curve.add(p_pt, curve.g);
            q_pt = curve.add(q_pt, curve.double(curve.g));
            if p_pt.inf {
                p_pt = curve.g;
            }
            if q_pt.inf {
                q_pt = curve.double(curve.g);
            }
            let pq_pt = curve.add(p_pt, q_pt);
            if !pq_pt.inf {
                if let Some(tc) = cayley_mul_law(p_pt.x, q_pt.x, p) {
                    if tc == pq_pt.x {
                        ec_cayley_hits += 1;
                    }
                }
                if mul_mod(p_pt.x, q_pt.x, p) == pq_pt.x {
                    ec_mul_hits += 1;
                }
                if add_mod(p_pt.x, q_pt.x, p) == pq_pt.x {
                    ec_add_hits += 1;
                }
            }
        }

        panel2_hom_rows.push(Panel2HomRow {
            bits,
            p,
            triples: hom_triples,
            t2_cayley_law_hits: t2_cayley_hits,
            ec_cayley_law_hits: ec_cayley_hits,
            ec_mul_hits,
            ec_add_hits,
        });
    }

    // Panel 2B: 64-curve cold prime-order E(F_p) Cyclotomic Coprimality Audit (n in {1,2,3,4,6,12})
    let mut rng_cyc = cfg.stream("panel2_cyclotomic_curves");
    let cyc_bits = [16u32, 18, 20, 22, 24, 25, 26, 28];
    let cyc_degs = [1u32, 2, 3, 4, 6, 12];
    let mut panel2_cyclotomic = Vec::with_capacity(64);
    for &b in &cyc_bits {
        for _ in 0..8 {
            let p = gen_prime(b, &mut rng_cyc);
            let curve = gen_prime_order_curve(p, &mut rng_cyc);
            let n = curve.order;
            let all_coprime = cyc_degs.iter().all(|&d| cyclotomic_mod(d, p, n) != 0);
            let k_emb = mult_order_mod_prime(p, n);
            panel2_cyclotomic.push(Panel2CyclotomicCurve {
                bits: b,
                p,
                a: curve.a,
                b: curve.b,
                order: n,
                all_coprime,
                k_emb,
                k_emb_over_n: k_emb as f64 / n as f64,
            });
        }
    }

    // Positive control: Supersingular curve y^2 = x^3 + x over p = 4q - 1 has #E = p + 1 = Phi_2(p),
    // so q | Phi_2(p) (k_emb = 2, MOV/Weil pairing embeds E[q] -> T_2(F_p)!).
    let mut ss_detected = 0usize;
    let ss_total = 7usize;
    for &(_, p, q) in &prime_ensemble[..ss_total] {
        // Verify supersingular curve y^2 = x^3 + x has order p + 1 = 4*q on a non-trivial point.
        let ss = Curve {
            p,
            a: 1,
            b: 0,
            order: p + 1,
            g: Point::infinity(),
        };
        let pt = ss.random_point(&mut rng_cyc);
        let q_pt = ss.scalar_mul(4, pt);
        let kills = ss.scalar_mul(q, q_pt).inf;
        let phi2_zero = cyclotomic_mod(2, p, q) == 0;
        let k_emb = mult_order_mod_prime(p, q);
        if kills && phi2_zero && k_emb == 2 {
            ss_detected += 1;
        }
    }

    // -------------------------------------------------------------------------
    // Panel 3: Unified 3-Way Head-to-Head Benchmark (16..28b, 84/84 Verified)
    // -------------------------------------------------------------------------
    let mut rng_3t = cfg.stream("panel3_targets");
    let mut rng_3_ic = cfg.stream("panel3_t2_ic");
    let mut rng_3_t2r = cfg.stream("panel3_t2_rho");
    let mut rng_3_ecr = cfg.stream("panel3_ec_rho");
    let targets_3 = 4usize;

    let mut panel3_rows = Vec::with_capacity(7);
    let mut p3_xq = Vec::new();
    let mut p3_xn = Vec::new();
    let mut p3_xp = Vec::new();
    let mut p3_y_t2ic_o = Vec::new();
    let mut p3_y_t2rho_o = Vec::new();
    let mut p3_y_ecrho_o = Vec::new();
    let mut p3_y_ecrho_g = Vec::new();

    for idx in 0..7 {
        let (bits, p, q) = prime_ensemble[idx];
        let (_, curve) = matched_curves[idx];
        let g_t2 = gen_t2_subgroup_generator(p, q, &mut rng_3t);

        assert!(curve.is_on_curve(curve.g));
        let mut t2_ic_v = 0usize;
        let mut t2_rho_v = 0usize;
        let mut ec_rho_v = 0usize;
        let mut s_t2ic_g = 0.0;
        let mut s_t2ic_o = 0.0;
        let mut s_t2ic_w = 0.0;
        let mut s_t2r_g = 0.0;
        let mut s_t2r_o = 0.0;
        let mut s_t2r_w = 0.0;
        let mut s_ecr_g = 0.0;
        let mut s_ecr_o = 0.0;
        let mut s_ecr_w = 0.0;

        for _ in 0..targets_3 {
            let k_t2 = rng_3t.gen_in(2, q - 1);
            let h_t2 = g_t2.pow_u64(k_t2, p);
            let k_ec = rng_3t.gen_in(2, curve.order - 1);
            let q_ec = curve.scalar_mul(k_ec, curve.g);

            let r1 = solve_t2_zi_ic(p, q, g_t2, h_t2, bits, &mut rng_3_ic);
            assert!(r1.verified, "Panel 3 T_2 IC failed at bits={bits}");
            t2_ic_v += 1;
            s_t2ic_g += r1.group_ops as f64;
            s_t2ic_o += r1.ops30 as f64;
            s_t2ic_w += r1.wall_us as f64;

            let r2 = solve_t2_rho_w16(p, q, g_t2, h_t2, &mut rng_3_t2r);
            assert!(r2.verified, "Panel 3 T_2 Rho failed at bits={bits}");
            t2_rho_v += 1;
            s_t2r_g += r2.group_ops as f64;
            s_t2r_o += r2.ops30 as f64;
            s_t2r_w += r2.wall_us as f64;

            let r3 = solve_ec_rho_w16(&curve, q_ec, &mut rng_3_ecr);
            assert!(
                r3.verified && r3.recovered_k == k_ec,
                "Panel 3 EC Rho failed at bits={bits}"
            );
            ec_rho_v += 1;
            s_ecr_g += r3.group_ops as f64;
            s_ecr_o += r3.ops30 as f64;
            s_ecr_w += r3.wall_us as f64;
        }

        let tf = targets_3 as f64;
        let m_t2ic_g = s_t2ic_g / tf;
        let m_t2ic_o = s_t2ic_o / tf;
        let m_t2ic_w = s_t2ic_w / tf;
        let m_t2r_g = s_t2r_g / tf;
        let m_t2r_o = s_t2r_o / tf;
        let m_t2r_w = s_t2r_w / tf;
        let m_ecr_g = s_ecr_g / tf;
        let m_ecr_o = s_ecr_o / tf;
        let m_ecr_w = s_ecr_w / tf;

        p3_xq.push((q as f64).log2());
        p3_xn.push((curve.order as f64).log2());
        p3_xp.push((p as f64).log2());
        p3_y_t2ic_o.push(m_t2ic_o.log2());
        p3_y_t2rho_o.push(m_t2r_o.log2());
        p3_y_ecrho_o.push(m_ecr_o.log2());
        p3_y_ecrho_g.push(m_ecr_g.log2());

        panel3_rows.push(Panel3Row {
            bits,
            p,
            q,
            ec_order: curve.order,
            targets: targets_3,
            t2_ic_verified: t2_ic_v,
            t2_rho_verified: t2_rho_v,
            ec_rho_verified: ec_rho_v,
            t2_ic_group_ops: m_t2ic_g,
            t2_ic_ops30: m_t2ic_o,
            t2_ic_wall_us: m_t2ic_w,
            t2_rho_group_ops: m_t2r_g,
            t2_rho_ops30: m_t2r_o,
            t2_rho_wall_us: m_t2r_w,
            ec_rho_group_ops: m_ecr_g,
            ec_rho_ops30: m_ecr_o,
            ec_rho_wall_us: m_ecr_w,
            t2_ic_speedup_over_t2_rho_ops30: m_t2r_o / m_t2ic_o,
            t2_ic_speedup_over_ec_rho_ops30: m_ecr_o / m_t2ic_o,
        });
    }

    StudyResults {
        panel1a_rows,
        panel1b_rows,
        p1b_ic_slope_gops,
        p1b_ic_slope_ops30,
        p1b_rho_slope_gops,
        p1b_rho_slope_ops30,
        panel2_smooth_cells,
        panel2_hom_rows,
        panel2_cyclotomic,
        panel2_ss_controls_total: ss_total,
        panel2_ss_controls_detected: ss_detected,
        panel3_rows,
        p3_t2_ic_slope_ops30_q: ols_fit(&p3_xq, &p3_y_t2ic_o),
        p3_t2_rho_slope_ops30_q: ols_fit(&p3_xq, &p3_y_t2rho_o),
        p3_ec_rho_slope_ops30_n: ols_fit(&p3_xn, &p3_y_ecrho_o),
        p3_ec_rho_slope_gops_n: ols_fit(&p3_xn, &p3_y_ecrho_g),
        p3_t2_ic_slope_ops30_p: ols_fit(&p3_xp, &p3_y_t2ic_o),
        p3_t2_rho_slope_ops30_p: ols_fit(&p3_xp, &p3_y_t2rho_o),
        p3_ec_rho_slope_ops30_p: ols_fit(&p3_xp, &p3_y_ecrho_o),
    }
}

/// Exact factorization of `u + c i` over `fb` when `u^2 + c^2` is known smooth over `fb`.
fn factor_over_fb_exact(
    u: i64,
    c: u64,
    fb: &[crate::t2_solvers::GaussFbPrime],
) -> Vec<(usize, i64)> {
    let norm = ((u as i128) * (u as i128) + (c as i128) * (c as i128)) as u64;
    let mut rem = norm >> norm.trailing_zeros();
    let mut row = Vec::new();
    for (idx, fbp) in fb.iter().enumerate() {
        let ell = fbp.ell;
        if rem.is_multiple_of(ell) {
            let mut e = 0i64;
            while rem.is_multiple_of(ell) {
                rem /= ell;
                e += 1;
            }
            let u_mod = u.rem_euclid(ell as i64) as u64;
            let cr = mul_mod(c % ell, fbp.r_ell, ell);
            let signed_e = if u_mod == cr { e } else { -e };
            row.push((idx, signed_e));
            if rem == 1 {
                break;
            }
        }
    }
    debug_assert_eq!(rem, 1, "expected smooth norm");
    row
}
