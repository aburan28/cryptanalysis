#![forbid(unsafe_code)]

//! Wave 77C (`PRIME-TWO-DESCENT-KUMMER-HALVING-TREE-20261225`) zero-dep research library.

pub mod bigint;
pub mod ec;
pub mod fp;
pub mod poly;
pub mod prng;
pub mod solvers;
pub mod stats;

use bigint::{BigInt, BigRat};
use ec::{
    Point, generate_even_cyclic_curve, generate_full_two_torsion_curve, generate_prime_order_curve,
    halve_point_oracle, halve_unique_prime_order, next_prime_of_bits, random_point,
};
use fp::{OpCounters, inv_mod_opt, legendre, mul_mod};
use prng::{SeedConfig, SplitMix64};
use solvers::{
    DlpInstance, SolveOutcome, solve_even_kummer_2sylow_ph, solve_halving_chain_bsgs,
    solve_halving_step_rho, solve_neg_rho_w16,
};
use stats::{LeakageMetric, OlsFit, compute_leakage, ols_fit};

#[derive(Clone, Debug)]
pub struct EvenCurveReport {
    pub e: u32,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub e1: u64,
    pub hom_pass: usize,
    pub hom_total: usize,
    pub lsb_pass: usize,
    pub lsb_total: usize,
    pub lsb_mi_bits: f64,
    pub mult_zero_count: usize,
    pub mult_two_count: usize,
    pub mult_mismatch: usize,
    pub ph_verified: usize,
    pub ph_total: usize,
    pub ph_k0_exact: usize,
    pub rho_verified: usize,
    pub ph_mean_gops: f64,
    pub rho_mean_gops: f64,
    pub ph_mean_fmul: f64,
    pub rho_mean_fmul: f64,
    pub ph_mean_fmul_eq: f64,
    pub rho_mean_fmul_eq: f64,
    pub ph_mean_wall_ns: f64,
    pub rho_mean_wall_ns: f64,
    pub gops_speedup: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub curves: Vec<EvenCurveReport>,
    pub full2tor_queries: usize,
    pub full2tor_zero_halves: usize,
    pub full2tor_four_halves: usize,
    pub full2tor_other_halves: usize,
    pub total_hom_pass: usize,
    pub total_hom_total: usize,
    pub total_lsb_pass: usize,
    pub total_lsb_total: usize,
    pub pooled_lsb_mi_bits: f64,
    pub pooled_lsb_auc: f64,
    pub total_mult_queries: usize,
    pub total_mult_zero: usize,
    pub total_mult_two: usize,
    pub total_mult_mismatch: usize,
    pub total_ph_verified: usize,
    pub total_ph_k0_exact: usize,
    pub total_rho_verified: usize,
    pub total_solves_per_arm: usize,
    pub speedup_by_e: Vec<(u32, f64, f64)>, // (e, mean_gops_speedup, theory_2_pow_e_over_2)
}

#[derive(Clone, Debug)]
pub struct Char0Instance {
    pub idx: usize,
    pub d: i64,
    pub a: i64,
    pub c: i64,
    pub b: i64,
    pub u_num: i64,
    pub u_den: i64,
    pub w_num: i64,
    pub pi_d_ok: bool,
    pub phi_ok: bool,
    pub double_ok: bool,
    pub h_u: f64,
    pub h_x_p: f64,
    pub h_x_phi: f64,
    pub h_x_2p: f64,
    pub ratio_p_over_u: f64,
    pub ratio_phi_over_u: f64,
    pub ratio_2p_over_p: f64,
    pub mod_p: u64,
    pub mod_p_bit_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub instances: Vec<Char0Instance>,
    pub all_pi_d_ok: usize,
    pub all_phi_ok: usize,
    pub all_double_ok: usize,
    pub mean_ratio_p_over_u: f64,
    pub mean_ratio_phi_over_u: f64,
    pub mean_ratio_2p_over_p: f64,
    pub mean_mod_p_bit_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct PrimeCurveReport {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub two_torsion_roots: usize,
    pub oracle_queries: usize,
    pub oracle_exact_pass: usize,
    pub oracle_unique_half: usize,
    pub oracle_rem_cubic_roots: usize,
    pub oracle_disc_qr_count: usize,
    pub chain_targets: usize,
    pub chain_steps_verified: usize,
}

#[derive(Clone, Debug)]
pub struct ObsTargetCell {
    pub observable: String,
    pub target: String,
    pub metric: LeakageMetric,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub curves: Vec<PrimeCurveReport>,
    pub total_curves: usize,
    pub curves_with_two_torsion: usize,
    pub total_oracle_queries: usize,
    pub total_oracle_pass: usize,
    pub total_oracle_unique: usize,
    pub total_oracle_rem_cubic_roots: usize,
    pub total_oracle_disc_qr: usize,
    pub total_chain_targets: usize,
    pub total_chain_steps_verified: usize,
    pub leakage_cells: Vec<ObsTargetCell>,
    pub per_step_lsb_max_abs_z: f64,
    pub max_mi_bc_bits: f64,
    pub min_auc: f64,
    pub max_auc: f64,
    pub max_abs_z: f64,
}

#[derive(Clone, Debug)]
pub struct ArmBitSummary {
    pub bits: u32,
    pub solves: usize,
    pub verified: usize,
    pub mean_gops: f64,
    pub mean_fmul: f64,
    pub mean_finv: f64,
    pub mean_fmul_eq: f64,
    pub mean_wall_ns: f64,
    pub mean_table_entries: f64,
    pub mean_halving_steps: f64,
}

#[derive(Clone, Debug)]
pub struct ArmReport {
    pub name: String,
    pub total_solves: usize,
    pub total_verified: usize,
    pub by_bit: Vec<ArmBitSummary>,
    pub ols_gops: OlsFit,
    pub ols_fmul: OlsFit,
    pub ols_fmul_eq: OlsFit,
}

#[derive(Clone, Debug)]
pub struct Panel4Report {
    pub neg_rho_w16: ArmReport,
    pub halving_step_rho: ArmReport,
    pub halving_chain_bsgs: ArmReport,
    pub fmul_ratio_halving_rho_vs_neg_rho: f64,
    pub fmul_eq_ratio_halving_rho_vs_neg_rho: f64,
    pub wall_ratio_halving_rho_vs_neg_rho: f64,
    pub fmul_ratio_halving_bsgs_vs_neg_rho: f64,
    pub fmul_eq_ratio_halving_bsgs_vs_neg_rho: f64,
    pub total_all_verified_solves: usize,
    pub total_all_solves: usize,
}

#[derive(Clone, Debug)]
pub struct FullStudyReport {
    pub study_id: String,
    pub panel1: Panel1Report,
    pub panel2: Panel2Report,
    pub panel3: Panel3Report,
    pub panel4: Panel4Report,
}

pub fn run_panel1(cfg: &SeedConfig) -> Panel1Report {
    let mut rng_curve = SplitMix64::new(cfg.stream("panel1_even_curve_gen"));
    let mut rng_full = SplitMix64::new(cfg.stream("panel1_full2tor_curve_gen"));
    let mut rng_pairs = SplitMix64::new(cfg.stream("panel1_kummer_pairs"));
    let mut rng_lsb = SplitMix64::new(cfg.stream("panel1_kummer_lsb"));
    let mut rng_ph = SplitMix64::new(cfg.stream("panel1_ph_targets"));

    let mut curves = Vec::new();
    let mut pooled_obs = Vec::new();
    let mut pooled_tgt = Vec::new();

    for spec in &cfg.panel1_even_schedule {
        let gc = generate_even_cyclic_curve(spec.bits, spec.e, &mut rng_curve);
        let e1 = gc.e1_two_torsion.expect("even curve has e1");

        // 1. Homomorphism delta(P + Q) == delta(P) * delta(Q)
        let mut hom_pass = 0usize;
        for _ in 0..cfg.hom_pairs_per_curve {
            let k1 = rng_pairs.gen_range(gc.order);
            let k2 = rng_pairs.gen_range(gc.order);
            let p1 = gc.curve.mul(gc.generator, k1);
            let p2 = gc.curve.mul(gc.generator, k2);
            let p3 = gc.curve.add(p1, p2);
            let d1 = gc.curve.kummer_delta(e1, p1);
            let d2 = gc.curve.kummer_delta(e1, p2);
            let d3 = gc.curve.kummer_delta(e1, p3);
            if d1 * d2 == d3 {
                hom_pass += 1;
            }
        }

        // 2. O(1) LSB(k) extraction
        let mut lsb_pass = 0usize;
        let mut obs_c = Vec::with_capacity(cfg.lsb_targets_per_curve);
        let mut tgt_c = Vec::with_capacity(cfg.lsb_targets_per_curve);
        for _ in 0..cfg.lsb_targets_per_curve {
            let k = rng_lsb.gen_range_1(gc.order);
            let q = gc.curve.mul(gc.generator, k);
            let d = gc.curve.kummer_delta(e1, q);
            let pred = usize::from(d == -1);
            let truth = (k & 1) as usize;
            if pred == truth {
                lsb_pass += 1;
            }
            obs_c.push(pred);
            tgt_c.push(truth);
            pooled_obs.push(pred);
            pooled_tgt.push(truth);
        }
        let lsb_metric = compute_leakage(&obs_c, &tgt_c, 2, 2);

        // 3. Halving multiplicity check (0 halves when delta=-1, 2 halves when delta=+1)
        let mut mult_zero = 0usize;
        let mut mult_two = 0usize;
        let mut mult_mismatch = 0usize;
        let mut dummy_c = OpCounters::default();
        for _ in 0..cfg.halving_mult_queries_per_curve {
            let k = rng_pairs.gen_range_1(gc.order);
            let pt = gc.curve.mul(gc.generator, k);
            let d = gc.curve.kummer_delta(e1, pt);
            let h = halve_point_oracle(&gc.curve, pt, &mut rng_pairs, &mut dummy_c, false);
            if d == -1 {
                if h.halves.is_empty() {
                    mult_zero += 1;
                } else {
                    mult_mismatch += 1;
                }
            } else if h.halves.len() == 2 && h.halves.iter().all(|&r| gc.curve.double(r) == pt) {
                mult_two += 1;
            } else {
                mult_mismatch += 1;
            }
        }

        // 4. Live 2^e-Sylow Halving Pohlig--Hellman vs Matched <-1>-Rho
        let mut ph_outs: Vec<SolveOutcome> = Vec::new();
        let mut rho_outs: Vec<SolveOutcome> = Vec::new();
        let mut ph_k0_exact = 0usize;
        let mask = (1u64 << spec.e) - 1;
        for _ in 0..cfg.ph_targets_per_curve {
            let k = rng_ph.gen_range_1(gc.order);
            let q = gc.curve.mul(gc.generator, k);
            let inst = DlpInstance {
                curve: &gc.curve,
                g: gc.generator,
                q,
                order: gc.order,
            };
            let (ph_out, k0) =
                solve_even_kummer_2sylow_ph(&inst, e1, spec.e, cfg.rho_walk_width, &mut rng_ph);
            if k0 == (k & mask) {
                ph_k0_exact += 1;
            }
            let rho_out = solve_neg_rho_w16(
                &gc.curve,
                gc.generator,
                q,
                gc.order,
                cfg.rho_walk_width,
                &mut rng_ph,
            );
            ph_outs.push(ph_out);
            rho_outs.push(rho_out);
        }

        let m = cfg.ph_targets_per_curve as f64;
        let ph_mean_gops = ph_outs.iter().map(|o| o.group_ops as f64).sum::<f64>() / m;
        let rho_mean_gops = rho_outs.iter().map(|o| o.group_ops as f64).sum::<f64>() / m;
        let ph_mean_fmul = ph_outs.iter().map(|o| o.fmul as f64).sum::<f64>() / m;
        let rho_mean_fmul = rho_outs.iter().map(|o| o.fmul as f64).sum::<f64>() / m;
        let ph_mean_fmul_eq = ph_outs.iter().map(|o| o.fmul_eq as f64).sum::<f64>() / m;
        let rho_mean_fmul_eq = rho_outs.iter().map(|o| o.fmul_eq as f64).sum::<f64>() / m;
        let ph_mean_wall_ns = ph_outs.iter().map(|o| o.wall_ns as f64).sum::<f64>() / m;
        let rho_mean_wall_ns = rho_outs.iter().map(|o| o.wall_ns as f64).sum::<f64>() / m;

        curves.push(EvenCurveReport {
            e: spec.e,
            bits: spec.bits,
            p: gc.curve.p,
            a: gc.curve.a,
            b: gc.curve.b,
            order: gc.order,
            e1,
            hom_pass,
            hom_total: cfg.hom_pairs_per_curve,
            lsb_pass,
            lsb_total: cfg.lsb_targets_per_curve,
            lsb_mi_bits: lsb_metric.mi_raw_bits,
            mult_zero_count: mult_zero,
            mult_two_count: mult_two,
            mult_mismatch,
            ph_verified: ph_outs.iter().filter(|o| o.verified).count(),
            ph_total: ph_outs.len(),
            ph_k0_exact,
            rho_verified: rho_outs.iter().filter(|o| o.verified).count(),
            ph_mean_gops,
            rho_mean_gops,
            ph_mean_fmul,
            rho_mean_fmul,
            ph_mean_fmul_eq,
            rho_mean_fmul_eq,
            ph_mean_wall_ns,
            rho_mean_wall_ns,
            gops_speedup: rho_mean_gops / ph_mean_gops.max(1.0),
        });
    }

    // Full 2-torsion Z/2 x Z/2 halving multiplicity control (0 or 4 halves).
    let mut full2tor_queries = 0usize;
    let mut full2tor_zero_halves = 0usize;
    let mut full2tor_four_halves = 0usize;
    let mut full2tor_other_halves = 0usize;
    let mut dummy_c = OpCounters::default();
    for &bits in &cfg.panel1_full2tor_bits {
        let (curve, _order, _roots) = generate_full_two_torsion_curve(bits, &mut rng_full);
        for _ in 0..cfg.halving_mult_queries_per_curve {
            let pt = random_point(&curve, &mut rng_full);
            let h = halve_point_oracle(&curve, pt, &mut rng_full, &mut dummy_c, false);
            full2tor_queries += 1;
            match h.halves.len() {
                0 => full2tor_zero_halves += 1,
                4 if h.halves.iter().all(|&r| curve.double(r) == pt) => full2tor_four_halves += 1,
                _ => full2tor_other_halves += 1,
            }
        }
    }

    let pooled = compute_leakage(&pooled_obs, &pooled_tgt, 2, 2);
    let mut speedup_by_e = Vec::new();
    for e in 1..=6u32 {
        let sub: Vec<&EvenCurveReport> = curves.iter().filter(|c| c.e == e).collect();
        let sum_rho: f64 = sub.iter().map(|c| c.rho_mean_gops).sum();
        let sum_ph: f64 = sub.iter().map(|c| c.ph_mean_gops).sum();
        let theory = 2.0f64.powf((e as f64) / 2.0);
        speedup_by_e.push((e, sum_rho / sum_ph.max(1.0), theory));
    }

    let total_hom_pass = curves.iter().map(|c| c.hom_pass).sum();
    let total_hom_total = curves.iter().map(|c| c.hom_total).sum();
    let total_lsb_pass = curves.iter().map(|c| c.lsb_pass).sum();
    let total_lsb_total = curves.iter().map(|c| c.lsb_total).sum();
    let total_mult_zero = curves.iter().map(|c| c.mult_zero_count).sum();
    let total_mult_two = curves.iter().map(|c| c.mult_two_count).sum();
    let total_mult_mismatch = curves.iter().map(|c| c.mult_mismatch).sum();
    let total_mult_queries = total_mult_zero + total_mult_two + total_mult_mismatch;
    let total_ph_verified = curves.iter().map(|c| c.ph_verified).sum();
    let total_ph_k0_exact = curves.iter().map(|c| c.ph_k0_exact).sum();
    let total_rho_verified = curves.iter().map(|c| c.rho_verified).sum();
    let total_solves_per_arm = curves.iter().map(|c| c.ph_total).sum();

    Panel1Report {
        curves,
        full2tor_queries,
        full2tor_zero_halves,
        full2tor_four_halves,
        full2tor_other_halves,
        total_hom_pass,
        total_hom_total,
        total_lsb_pass,
        total_lsb_total,
        pooled_lsb_mi_bits: pooled.mi_raw_bits,
        pooled_lsb_auc: pooled.auc.unwrap_or(0.5),
        total_mult_queries,
        total_mult_zero,
        total_mult_two,
        total_mult_mismatch,
        total_ph_verified,
        total_ph_k0_exact,
        total_rho_verified,
        total_solves_per_arm,
        speedup_by_e,
    }
}

/// Extended GCD returning `(g, x, y)` such that `a*x + b*y = g`.
fn egcd_i128(a: i128, b: i128) -> (i128, i128, i128) {
    if b == 0 {
        return (a.abs(), if a < 0 { -1 } else { 1 }, 0);
    }
    let (g, x1, y1) = egcd_i128(b, a % b);
    (g, y1, x1 - (a / b) * y1)
}

/// Construct an exact char-0 `2`-descent instance `(d, A, c, U, V, W)` satisfying
/// `W^2 = d U^4 + A U^2 V^2 + c V^4`, `B = d c != 0`, `A^2 != 4 B`, `d^2 U^4 != B V^4`.
fn build_char0_instance(d: i64, u: i64, v: i64) -> (i64, i64, i64, i64, i64, i64) {
    let u2 = i128::from(u) * i128::from(u);
    let v2 = i128::from(v) * i128::from(v);
    let u4 = u2 * u2;
    let v4 = v2 * v2;
    let (g, x0, y0) = egcd_i128(u2, v2);
    assert_eq!(g, 1, "U and V must be coprime");

    let mut w: i128 = 1;
    loop {
        let diff = w * w - i128::from(d) * u4;
        if diff % v2 == 0 {
            let t = diff / v2;
            // Base solution: A0 * u2 + c0 * v2 = t
            let a0 = x0 * t;
            let c0 = y0 * t;
            // Shift by k: A = a0 - k * v2, c = c0 + k * u2 to keep A and c compact.
            let k_center = a0.div_euclid(v2);
            for dk in -4..=4i128 {
                let k = k_center + dk;
                let a = a0 - k * v2;
                let c = c0 + k * u2;
                let b = i128::from(d) * c;
                if a != 0
                    && c != 0
                    && b != 0
                    && a * a != 4 * b
                    && i128::from(d) * i128::from(d) * u4 != b * v4
                    && a.abs() < 10_000_000
                    && c.abs() < 10_000_000
                {
                    assert_eq!(
                        w * w,
                        i128::from(d) * u4 + a * u2 * v2 + c * v4,
                        "exact quartic check"
                    );
                    return (d, a as i64, c as i64, u, v, w as i64);
                }
            }
        }
        w += 1;
    }
}

pub fn run_panel2(cfg: &SeedConfig) -> Panel2Report {
    let mut rng_p = SplitMix64::new(cfg.stream("panel2_char0_modp_primes"));

    // 12 genuine squarefree non-square d values with coprime (U, V) where d is QR mod V^2.
    let specs: [(i64, i64, i64); 12] = [
        (2, 11, 7),
        (3, 17, 11),
        (5, 19, 11),
        (6, 23, 5),
        (7, 25, 3),
        (10, 29, 3),
        (11, 31, 5),
        (13, 37, 3),
        (14, 41, 5),
        (15, 43, 7),
        (17, 47, 13),
        (19, 53, 5),
    ];
    assert_eq!(specs.len(), cfg.num_char0_curves);

    let mut instances = Vec::with_capacity(specs.len());
    for (idx, &(d, u, v)) in specs.iter().enumerate() {
        let (d, a, c, u_num, u_den, w_num) = build_char0_instance(d, u, v);
        let b = d.checked_mul(c).expect("b fits i64");

        let d_r = BigRat::from_i64(d);
        let a_r = BigRat::from_i64(a);
        let b_r = BigRat::from_i64(b);
        let u_r = BigRat::from_frac(u_num, u_den);
        let w_r = BigRat::new(BigInt::from_i64(w_num), BigInt::from_i64(u_den * u_den));

        // 1. pi_d(u, w) = (d u^2, d u w) in E(Q): y^2 = x(x^2 + A x + B)
        let x_p = d_r.mul(&u_r).mul(&u_r);
        let y_p = d_r.mul(&u_r).mul(&w_r);
        let lhs_e = y_p.mul(&y_p);
        let rhs_e = x_p.mul(&x_p.mul(&x_p).add(&a_r.mul(&x_p)).add(&b_r));
        let pi_d_ok = lhs_e == rhs_e;

        // 2. 2-isogeny phi(x, y) = (y^2 / x^2, y (x^2 - B) / x^2) in E'(Q): Y^2 = X(X^2 - 2 A X + A^2 - 4 B)
        let x_p2 = x_p.mul(&x_p);
        let x_phi = y_p.mul(&y_p).div(&x_p2);
        let y_phi = y_p.mul(&x_p2.sub(&b_r)).div(&x_p2);
        let a_prime = BigRat::from_i64(-2).mul(&a_r);
        let b_prime = a_r.mul(&a_r).sub(&BigRat::from_i64(4).mul(&b_r));
        let lhs_ep = y_phi.mul(&y_phi);
        let rhs_ep = x_phi.mul(&x_phi.mul(&x_phi).add(&a_prime.mul(&x_phi)).add(&b_prime));
        let phi_ok = lhs_ep == rhs_ep;

        // 3. [2]P on E(Q): lambda = (3 x^2 + 2 A x + B) / (2 y)
        let num_lam = BigRat::from_i64(3)
            .mul(&x_p2)
            .add(&BigRat::from_i64(2).mul(&a_r).mul(&x_p))
            .add(&b_r);
        let den_lam = BigRat::from_i64(2).mul(&y_p);
        let lam = num_lam.div(&den_lam);
        let x_2p = lam.mul(&lam).sub(&a_r).sub(&BigRat::from_i64(2).mul(&x_p));
        let y_2p = lam.mul(&x_p.sub(&x_2p)).sub(&y_p);
        let lhs_2e = y_2p.mul(&y_2p);
        let rhs_2e = x_2p.mul(&x_2p.mul(&x_2p).add(&a_r.mul(&x_2p)).add(&b_r));
        let double_ok = lhs_2e == rhs_2e;

        let h_u = u_r.naive_height();
        let h_x_p = x_p.naive_height();
        let h_x_phi = x_phi.naive_height();
        let h_x_2p = x_2p.naive_height();

        // 4. Modular reduction contrast across good-reduction primes
        let p_bits = cfg.good_reduction_prime_bits[idx];
        let mut mod_p = 0u64;
        let mut mod_ratio_acc = 0.0f64;
        let mod_trials = 16usize;
        for t in 0..mod_trials {
            loop {
                let p = next_prime_of_bits(p_bits, &mut rng_p);
                if let (Some(um), Some(xm), Some(xphim)) =
                    (u_r.reduce_mod(p), x_p.reduce_mod(p), x_phi.reduce_mod(p))
                    && um > 1
                    && xm > 1
                    && xphim > 1
                {
                    if t == 0 {
                        mod_p = p;
                    }
                    let bu = (um as f64).log2();
                    let bphi = (xphim as f64).log2();
                    mod_ratio_acc += bphi / bu;
                    break;
                }
            }
        }
        let mod_p_bit_ratio = mod_ratio_acc / (mod_trials as f64);

        instances.push(Char0Instance {
            idx,
            d,
            a,
            c,
            b,
            u_num,
            u_den,
            w_num,
            pi_d_ok,
            phi_ok,
            double_ok,
            h_u,
            h_x_p,
            h_x_phi,
            h_x_2p,
            ratio_p_over_u: h_x_p / h_u,
            ratio_phi_over_u: h_x_phi / h_u,
            ratio_2p_over_p: h_x_2p / h_x_p,
            mod_p,
            mod_p_bit_ratio,
        });
    }

    let n = instances.len() as f64;
    let all_pi_d_ok = instances.iter().filter(|i| i.pi_d_ok).count();
    let all_phi_ok = instances.iter().filter(|i| i.phi_ok).count();
    let all_double_ok = instances.iter().filter(|i| i.double_ok).count();
    let mean_ratio_p_over_u = instances.iter().map(|i| i.ratio_p_over_u).sum::<f64>() / n;
    let mean_ratio_phi_over_u = instances.iter().map(|i| i.ratio_phi_over_u).sum::<f64>() / n;
    let mean_ratio_2p_over_p = instances.iter().map(|i| i.ratio_2p_over_p).sum::<f64>() / n;
    let mean_mod_p_bit_ratio = instances.iter().map(|i| i.mod_p_bit_ratio).sum::<f64>() / n;

    Panel2Report {
        instances,
        all_pi_d_ok,
        all_phi_ok,
        all_double_ok,
        mean_ratio_p_over_u,
        mean_ratio_phi_over_u,
        mean_ratio_2p_over_p,
        mean_mod_p_bit_ratio,
    }
}

pub fn run_panel3_and_panel4(cfg: &SeedConfig, panel1: &Panel1Report) -> (Panel3Report, Panel4Report) {
    let mut rng_curve = SplitMix64::new(cfg.stream("panel3_prime_curve_gen"));
    let mut rng_oracle = SplitMix64::new(cfg.stream("panel3_halving_oracle"));
    let mut rng_chain = SplitMix64::new(cfg.stream("panel3_chain_targets"));
    let mut rng_tgt = SplitMix64::new(cfg.stream("panel4_ecdlp_targets"));
    let mut rng_walk = SplitMix64::new(cfg.stream("panel4_rho_walks"));

    let mut gen_curves = Vec::with_capacity(cfg.panel3_prime_bit_schedule.len());
    for &bits in &cfg.panel3_prime_bit_schedule {
        gen_curves.push(generate_prime_order_curve(bits, &mut rng_curve));
    }

    let mut curve_reports = Vec::with_capacity(gen_curves.len());

    // Pooled observable & target vectors across all 18,000 cold targets
    let total_targets = gen_curves.len() * cfg.chain_targets_per_curve;
    let mut obs_x_q1_parity = Vec::with_capacity(total_targets);
    let mut obs_leg_x_q1 = Vec::with_capacity(total_targets);
    let mut obs_y_q1_half = Vec::with_capacity(total_targets);
    let mut obs_rem_cubic = Vec::with_capacity(total_targets);
    let mut obs_disc_leg = Vec::with_capacity(total_targets);
    let mut obs_chain_par8 = Vec::with_capacity(total_targets);
    let mut obs_step_par: Vec<Vec<usize>> = (0..cfg.chain_depth)
        .map(|_| Vec::with_capacity(total_targets))
        .collect();

    let mut tgt_lsb = Vec::with_capacity(total_targets);
    let mut tgt_mod4 = Vec::with_capacity(total_targets);
    let mut tgt_mod8 = Vec::with_capacity(total_targets);
    let mut tgt_msb = Vec::with_capacity(total_targets);

    let mut dummy_c = OpCounters::default();

    for gc in &gen_curves {
        let two_torsion_roots = gc.curve.two_torsion_x(&mut rng_oracle).len();

        // 3B: Exact Coordinate-Only Algebraic Point-Halving Oracle (300 queries/curve)
        let mut oracle_exact_pass = 0usize;
        let mut oracle_unique_half = 0usize;
        let mut oracle_rem_cubic_roots = 0usize;
        let mut oracle_disc_qr_count = 0usize;
        for _ in 0..cfg.halving_oracle_queries_per_curve {
            let k = rng_oracle.gen_range_1(gc.order);
            let pt = gc.curve.mul(gc.generator, k);
            let h = halve_point_oracle(&gc.curve, pt, &mut rng_oracle, &mut dummy_c, true);
            if h.halves.len() == 1 {
                oracle_unique_half += 1;
                if gc.curve.double(h.halves[0]) == pt {
                    oracle_exact_pass += 1;
                }
            }
            oracle_rem_cubic_roots += h.rem_cubic_fp_roots;
            if h.quartic_disc_leg == 1 {
                oracle_disc_qr_count += 1;
            }
        }

        // 3C: Multi-Step Halving Chain Statistical Leakage Audit (j = 1..16)
        let mut chain_steps_verified = 0usize;
        let half_p = gc.curve.p >> 1;
        let half_n = gc.order >> 1;
        for _ in 0..cfg.chain_targets_per_curve {
            let k = rng_chain.gen_range_1(gc.order);
            let q0 = gc.curve.mul(gc.generator, k);

            // Step 1 with full algebraic invariants
            let h1 = halve_point_oracle(&gc.curve, q0, &mut rng_chain, &mut dummy_c, true);
            assert_eq!(h1.halves.len(), 1);
            let mut cur = h1.halves[0];
            if gc.curve.double(cur) == q0 {
                chain_steps_verified += 1;
            }

            let (x1, y1) = match cur {
                Point::Aff(x, y) => (x, y),
                Point::Inf => unreachable!("k in [1, N-1]"),
            };
            obs_x_q1_parity.push((x1 & 1) as usize);
            obs_leg_x_q1.push(usize::from(legendre(x1, gc.curve.p) == 1));
            obs_y_q1_half.push(usize::from(y1 <= half_p));
            obs_rem_cubic.push(h1.rem_cubic_fp_roots.min(3));
            obs_disc_leg.push(usize::from(h1.quartic_disc_leg == 1));

            let mut par8 = (x1 & 1) as usize;
            obs_step_par[0].push((x1 & 1) as usize);

            for (step, slot) in obs_step_par
                .iter_mut()
                .enumerate()
                .take(cfg.chain_depth)
                .skip(1)
            {
                let prev = cur;
                cur = halve_unique_prime_order(&gc.curve, prev, &mut rng_chain, &mut dummy_c);
                if gc.curve.double(cur) == prev {
                    chain_steps_verified += 1;
                }
                let xj = match cur {
                    Point::Aff(x, _) => x,
                    Point::Inf => unreachable!("nonzero point"),
                };
                let bit = (xj & 1) as usize;
                slot.push(bit);
                if step < 8 {
                    par8 |= bit << step;
                }
            }
            obs_chain_par8.push(par8);

            tgt_lsb.push((k & 1) as usize);
            tgt_mod4.push((k & 3) as usize);
            tgt_mod8.push((k & 7) as usize);
            tgt_msb.push(usize::from(k > half_n));
        }

        curve_reports.push(PrimeCurveReport {
            bits: gc.bits,
            p: gc.curve.p,
            a: gc.curve.a,
            b: gc.curve.b,
            order: gc.order,
            two_torsion_roots,
            oracle_queries: cfg.halving_oracle_queries_per_curve,
            oracle_exact_pass,
            oracle_unique_half,
            oracle_rem_cubic_roots,
            oracle_disc_qr_count,
            chain_targets: cfg.chain_targets_per_curve,
            chain_steps_verified,
        });
    }

    // Evaluate all 6 observables x 4 targets = 24 cells
    let observables: [(&str, &[usize], usize); 6] = [
        ("x_q1_parity", &obs_x_q1_parity, 2),
        ("legendre_x_q1", &obs_leg_x_q1, 2),
        ("y_q1_half_range", &obs_y_q1_half, 2),
        ("rem_cubic_root_count", &obs_rem_cubic, 4),
        ("quartic_disc_leg", &obs_disc_leg, 2),
        ("chain_parity_8", &obs_chain_par8, 256),
    ];
    let targets: [(&str, &[usize], usize); 4] = [
        ("LSB(k)", &tgt_lsb, 2),
        ("k mod 4", &tgt_mod4, 4),
        ("k mod 8", &tgt_mod8, 8),
        ("MSB(k)", &tgt_msb, 2),
    ];

    let mut leakage_cells = Vec::with_capacity(24);
    for &(oname, ovec, obins) in &observables {
        for &(tname, tvec, tbins) in &targets {
            let metric = compute_leakage(ovec, tvec, obins, tbins);
            leakage_cells.push(ObsTargetCell {
                observable: oname.to_string(),
                target: tname.to_string(),
                metric,
            });
        }
    }

    let mut per_step_lsb_max_abs_z = 0.0f64;
    for step_vec in &obs_step_par {
        let m = compute_leakage(step_vec, &tgt_lsb, 2, 2);
        per_step_lsb_max_abs_z = per_step_lsb_max_abs_z.max(m.z_score.abs());
    }

    let max_mi_bc_bits = leakage_cells
        .iter()
        .map(|c| c.metric.mi_bc_bits)
        .fold(0.0f64, f64::max);
    let min_auc = leakage_cells
        .iter()
        .filter_map(|c| c.metric.auc)
        .fold(1.0f64, f64::min);
    let max_auc = leakage_cells
        .iter()
        .filter_map(|c| c.metric.auc)
        .fold(0.0f64, f64::max);
    let max_abs_z = leakage_cells
        .iter()
        .map(|c| c.metric.z_score.abs())
        .fold(0.0f64, f64::max);

    let panel3 = Panel3Report {
        total_curves: curve_reports.len(),
        curves_with_two_torsion: curve_reports.iter().filter(|c| c.two_torsion_roots > 0).count(),
        total_oracle_queries: curve_reports.iter().map(|c| c.oracle_queries).sum(),
        total_oracle_pass: curve_reports.iter().map(|c| c.oracle_exact_pass).sum(),
        total_oracle_unique: curve_reports.iter().map(|c| c.oracle_unique_half).sum(),
        total_oracle_rem_cubic_roots: curve_reports.iter().map(|c| c.oracle_rem_cubic_roots).sum(),
        total_oracle_disc_qr: curve_reports.iter().map(|c| c.oracle_disc_qr_count).sum(),
        total_chain_targets: curve_reports.iter().map(|c| c.chain_targets).sum(),
        total_chain_steps_verified: curve_reports.iter().map(|c| c.chain_steps_verified).sum(),
        curves: curve_reports,
        leakage_cells,
        per_step_lsb_max_abs_z,
        max_mi_bc_bits,
        min_auc,
        max_auc,
        max_abs_z,
    };

    // Panel 4: End-to-End Live ECDLP Benchmarks on 16 prime-order curves (12, 14, 16, 18b)
    let mut rho_rows: Vec<(u32, u64, SolveOutcome)> = Vec::new();
    let mut hrho_rows: Vec<(u32, u64, SolveOutcome)> = Vec::new();
    let mut hbsgs_rows: Vec<(u32, u64, SolveOutcome)> = Vec::new();

    for &bits in &cfg.benchmark_bits {
        let mut taken = 0usize;
        for gc in &gen_curves {
            if gc.bits != bits {
                continue;
            }
            if taken >= cfg.curves_per_bit {
                break;
            }
            taken += 1;
            for _ in 0..cfg.targets_per_curve {
                let k = rng_tgt.gen_range_1(gc.order);
                let q = gc.curve.mul(gc.generator, k);

                let out_rho = solve_neg_rho_w16(
                    &gc.curve,
                    gc.generator,
                    q,
                    gc.order,
                    cfg.rho_walk_width,
                    &mut rng_walk,
                );
                let out_hrho = solve_halving_step_rho(
                    &gc.curve,
                    gc.generator,
                    q,
                    gc.order,
                    cfg.rho_walk_width,
                    cfg.halving_rho_half_partitions,
                    &mut rng_walk,
                );
                let out_hbsgs =
                    solve_halving_chain_bsgs(&gc.curve, gc.generator, q, gc.order, &mut rng_walk);

                rho_rows.push((bits, gc.order, out_rho));
                hrho_rows.push((bits, gc.order, out_hrho));
                hbsgs_rows.push((bits, gc.order, out_hbsgs));
            }
        }
    }

    let neg_rho_w16 = summarize_arm("neg_rho_w16", &cfg.benchmark_bits, &rho_rows);
    let halving_step_rho = summarize_arm("halving_step_rho", &cfg.benchmark_bits, &hrho_rows);
    let halving_chain_bsgs = summarize_arm("halving_chain_bsgs", &cfg.benchmark_bits, &hbsgs_rows);

    let sum_rho_fmul: f64 = rho_rows.iter().map(|(_, _, o)| o.fmul as f64).sum();
    let sum_hrho_fmul: f64 = hrho_rows.iter().map(|(_, _, o)| o.fmul as f64).sum();
    let sum_hbsgs_fmul: f64 = hbsgs_rows.iter().map(|(_, _, o)| o.fmul as f64).sum();
    let sum_rho_fmul_eq: f64 = rho_rows.iter().map(|(_, _, o)| o.fmul_eq as f64).sum();
    let sum_hrho_fmul_eq: f64 = hrho_rows.iter().map(|(_, _, o)| o.fmul_eq as f64).sum();
    let sum_hbsgs_fmul_eq: f64 = hbsgs_rows.iter().map(|(_, _, o)| o.fmul_eq as f64).sum();
    let sum_rho_wall: f64 = rho_rows.iter().map(|(_, _, o)| o.wall_ns as f64).sum();
    let sum_hrho_wall: f64 = hrho_rows.iter().map(|(_, _, o)| o.wall_ns as f64).sum();

    let total_all_verified_solves = neg_rho_w16.total_verified
        + halving_step_rho.total_verified
        + halving_chain_bsgs.total_verified
        + panel1.total_ph_verified
        + panel1.total_rho_verified;
    let total_all_solves = neg_rho_w16.total_solves
        + halving_step_rho.total_solves
        + halving_chain_bsgs.total_solves
        + 2 * panel1.total_solves_per_arm;

    let panel4 = Panel4Report {
        neg_rho_w16,
        halving_step_rho,
        halving_chain_bsgs,
        fmul_ratio_halving_rho_vs_neg_rho: sum_hrho_fmul / sum_rho_fmul.max(1.0),
        fmul_eq_ratio_halving_rho_vs_neg_rho: sum_hrho_fmul_eq / sum_rho_fmul_eq.max(1.0),
        wall_ratio_halving_rho_vs_neg_rho: sum_hrho_wall / sum_rho_wall.max(1.0),
        fmul_ratio_halving_bsgs_vs_neg_rho: sum_hbsgs_fmul / sum_rho_fmul.max(1.0),
        fmul_eq_ratio_halving_bsgs_vs_neg_rho: sum_hbsgs_fmul_eq / sum_rho_fmul_eq.max(1.0),
        total_all_verified_solves,
        total_all_solves,
    };

    (panel3, panel4)
}

fn summarize_arm(name: &str, bits_list: &[u32], rows: &[(u32, u64, SolveOutcome)]) -> ArmReport {
    let mut by_bit = Vec::new();
    for &b in bits_list {
        let sub: Vec<&SolveOutcome> = rows
            .iter()
            .filter(|(rb, _, _)| *rb == b)
            .map(|(_, _, o)| o)
            .collect();
        let m = sub.len() as f64;
        by_bit.push(ArmBitSummary {
            bits: b,
            solves: sub.len(),
            verified: sub.iter().filter(|o| o.verified).count(),
            mean_gops: sub.iter().map(|o| o.group_ops as f64).sum::<f64>() / m,
            mean_fmul: sub.iter().map(|o| o.fmul as f64).sum::<f64>() / m,
            mean_finv: sub.iter().map(|o| o.finv as f64).sum::<f64>() / m,
            mean_fmul_eq: sub.iter().map(|o| o.fmul_eq as f64).sum::<f64>() / m,
            mean_wall_ns: sub.iter().map(|o| o.wall_ns as f64).sum::<f64>() / m,
            mean_table_entries: sub.iter().map(|o| o.table_entries as f64).sum::<f64>() / m,
            mean_halving_steps: sub.iter().map(|o| o.halving_steps as f64).sum::<f64>() / m,
        });
    }

    let xs: Vec<f64> = rows.iter().map(|(_, n, _)| (*n as f64).log2()).collect();
    let ys_gops: Vec<f64> = rows
        .iter()
        .map(|(_, _, o)| (o.group_ops.max(1) as f64).log2())
        .collect();
    let ys_fmul: Vec<f64> = rows
        .iter()
        .map(|(_, _, o)| (o.fmul.max(1) as f64).log2())
        .collect();
    let ys_fmul_eq: Vec<f64> = rows
        .iter()
        .map(|(_, _, o)| (o.fmul_eq.max(1) as f64).log2())
        .collect();

    ArmReport {
        name: name.to_string(),
        total_solves: rows.len(),
        total_verified: rows.iter().filter(|(_, _, o)| o.verified).count(),
        by_bit,
        ols_gops: ols_fit(&xs, &ys_gops),
        ols_fmul: ols_fit(&xs, &ys_fmul),
        ols_fmul_eq: ols_fit(&xs, &ys_fmul_eq),
    }
}

pub fn run_full_study(cfg: &SeedConfig) -> FullStudyReport {
    let panel1 = run_panel1(cfg);
    let panel2 = run_panel2(cfg);
    let (panel3, panel4) = run_panel3_and_panel4(cfg, &panel1);
    FullStudyReport {
        study_id: cfg.study_id.clone(),
        panel1,
        panel2,
        panel3,
        panel4,
    }
}

// Keep inv_mod_opt and mul_mod referenced for public exports.
#[must_use]
pub fn verify_kummer_legendre_product(x1: u64, x2: u64, x3: u64, e1: u64, p: u64) -> i8 {
    let _ = inv_mod_opt(1, p);
    let d1 = legendre((x1 + p - e1) % p, p);
    let d2 = legendre((x2 + p - e1) % p, p);
    let d3 = legendre((x3 + p - e1) % p, p);
    let _ = mul_mod(x1, x2, p);
    d1 * d2 * d3
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{Curve, count_points_exact, count_points_exhaustive};
    use crate::fp::{inv_mod, is_prime, sqrt_mod};
    use crate::poly::{monic_quartic_disc_mod, poly_eval, poly_roots_fp};

    #[test]
    fn test_field_sqrt_and_inv() {
        let p = 65537u64;
        assert!(is_prime(p));
        for a in [2u64, 3, 17, 1024, 65536] {
            let inv = inv_mod(a, p);
            assert_eq!(mul_mod(a, inv, p), 1);
            let sq = mul_mod(a, a, p);
            let r = sqrt_mod(sq, p).expect("square has sqrt");
            assert_eq!(mul_mod(r, r, p), sq);
        }
    }

    #[test]
    fn test_cantor_zassenhaus_and_quartic_disc() {
        let p = 10007u64;
        let mut rng = SplitMix64::new(42);
        let mut c = OpCounters::default();
        let roots_true = [3u64, 17, 501, 4099];
        // Expand (x - r0)(x - r1)(x - r2)(x - r3)
        let mut poly = vec![1u64];
        for &r in &roots_true {
            let mut nxt = vec![0u64; poly.len() + 1];
            let nr = (p - r) % p;
            for (i, &coeff) in poly.iter().enumerate() {
                nxt[i] = (nxt[i] + mul_mod(coeff, nr, p)) % p;
                nxt[i + 1] = (nxt[i + 1] + coeff) % p;
            }
            poly = nxt;
        }
        let found = poly_roots_fp(&poly, p, &mut rng, &mut c);
        assert_eq!(found, roots_true);
        for &r in &found {
            assert_eq!(poly_eval(&poly, r, p, &mut c), 0);
        }
        // Check quartic discriminant == prod_{i<j} (r_i - r_j)^2 mod p
        let disc_formula = monic_quartic_disc_mod(poly[3], poly[2], poly[1], poly[0], p);
        let mut prod = 1u64;
        for i in 0..4 {
            for j in (i + 1)..4 {
                let d = (roots_true[j] + p - roots_true[i]) % p;
                prod = mul_mod(prod, mul_mod(d, d, p), p);
            }
        }
        assert_eq!(disc_formula, prod);
    }

    #[test]
    fn test_bsgs_order_matches_exhaustive() {
        let mut rng = SplitMix64::new(777);
        for &p in &[1009u64, 4099, 12289] {
            let curve = Curve { p, a: 7, b: 19 };
            assert!(curve.is_nonsingular());
            let exact_ex = count_points_exhaustive(&curve);
            let exact_bsgs = count_points_exact(&curve, &mut rng);
            assert_eq!(exact_ex, exact_bsgs);
        }
    }

    #[test]
    fn test_even_kummer_and_2sylow_ph() {
        let mut rng = SplitMix64::new(12345);
        let gc = generate_even_cyclic_curve(14, 4, &mut rng);
        let e1 = gc.e1_two_torsion.expect("e1");
        assert_eq!(gc.order % 16, 0);
        for k in 1..40u64 {
            let q = gc.curve.mul(gc.generator, k);
            let d = gc.curve.kummer_delta(e1, q);
            assert_eq!(d == -1, k % 2 == 1);
        }
        let k = 12345 % (gc.order - 1) + 1;
        let q = gc.curve.mul(gc.generator, k);
        let inst = DlpInstance {
            curve: &gc.curve,
            g: gc.generator,
            q,
            order: gc.order,
        };
        let (out, k0) = solve_even_kummer_2sylow_ph(&inst, e1, 4, 16, &mut rng);
        assert!(out.verified);
        assert_eq!(out.k_rec, k);
        assert_eq!(k0, k & 15);
    }

    #[test]
    fn test_prime_halving_oracle_and_all_prime_solvers() {
        let mut rng = SplitMix64::new(98765);
        let gc = generate_prime_order_curve(12, &mut rng);
        assert!(gc.curve.two_torsion_x(&mut rng).is_empty());
        let mut c = OpCounters::default();
        for _ in 0..32 {
            let k = rng.gen_range_1(gc.order);
            let pt = gc.curve.mul(gc.generator, k);
            let h = halve_point_oracle(&gc.curve, pt, &mut rng, &mut c, true);
            assert_eq!(h.halves.len(), 1);
            assert_eq!(h.rem_cubic_fp_roots, 0);
            assert_eq!(h.quartic_disc_leg, 1);
            assert_eq!(gc.curve.double(h.halves[0]), pt);
        }
        let k = rng.gen_range_1(gc.order);
        let q = gc.curve.mul(gc.generator, k);
        let o1 = solve_neg_rho_w16(&gc.curve, gc.generator, q, gc.order, 16, &mut rng);
        let o2 = solve_halving_step_rho(&gc.curve, gc.generator, q, gc.order, 16, 8, &mut rng);
        let o3 = solve_halving_chain_bsgs(&gc.curve, gc.generator, q, gc.order, &mut rng);
        assert!(o1.verified && o1.k_rec == k);
        assert!(o2.verified && o2.k_rec == k);
        assert!(o3.verified && o3.k_rec == k);
    }

    #[test]
    fn test_char0_bigint_two_descent_exact() {
        let (d, a, c, u, v, w) = build_char0_instance(5, 19, 11);
        let b = d * c;
        let d_r = BigRat::from_i64(d);
        let a_r = BigRat::from_i64(a);
        let b_r = BigRat::from_i64(b);
        let u_r = BigRat::from_frac(u, v);
        let w_r = BigRat::new(BigInt::from_i64(w), BigInt::from_i64(v * v));
        let x_p = d_r.mul(&u_r).mul(&u_r);
        let y_p = d_r.mul(&u_r).mul(&w_r);
        assert_eq!(
            y_p.mul(&y_p),
            x_p.mul(&x_p.mul(&x_p).add(&a_r.mul(&x_p)).add(&b_r))
        );
        assert!(x_p.naive_height() / u_r.naive_height() > 1.7);
    }
}
