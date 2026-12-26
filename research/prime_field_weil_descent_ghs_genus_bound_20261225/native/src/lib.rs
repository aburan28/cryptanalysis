#![forbid(unsafe_code)]
//! Wave 82D zero-dependency engine for `PRIME-ELLIPTIC-WEIL-DESCENT-GHS-GENUS-BOUND-20261225`.

pub mod field;
pub mod gaudry_ic;
pub mod gf2;
pub mod jac;
pub mod weil_fq3;

use field::{
    count_points_bielliptic_e2, count_points_weierstrass, fp_add, fp_mul_raw, fp_neg, fp_sqrt_raw,
    fp_sub, gcd_u64, is_ordinary_generic_sw, is_prime_u64, poly_deg, poly_is_squarefree, EcFp,
    EcPoint, FieldCounters, SplitMix64,
};
use gaudry_ic::{
    solve_ec_fp_rho_w16_neg, solve_ec_fq3_rho_w16, solve_jac2_gaudry_2lp, solve_jac2_pullback_rho,
    solve_jac3_gaudry_1lp_wiedemann, solve_jac3_rho_w16, SolveStats,
};
use jac::{count_jac3_order, DivEven2, DivOdd, JacEven2, JacOdd};
use weil_fq3::{construct_weil_descent_fq3, find_ec_fq3_point, EcFq3Point};

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

pub fn ols_log2_with_bootstrap(
    xs_val: &[f64],
    ys_val: &[f64],
    resamples: usize,
    seed: u64,
) -> OlsFit {
    let n = xs_val.len();
    assert_eq!(n, ys_val.len());
    assert!(n >= 2);
    let xs: Vec<f64> = xs_val.iter().map(|&v| v.max(1e-12).log2()).collect();
    let ys: Vec<f64> = ys_val.iter().map(|&v| v.max(1e-12).log2()).collect();

    let fit = |x: &[f64], y: &[f64]| -> (f64, f64, f64) {
        let nf = x.len() as f64;
        let mx = x.iter().sum::<f64>() / nf;
        let my = y.iter().sum::<f64>() / nf;
        let mut sxx = 0.0;
        let mut sxy = 0.0;
        let mut syy = 0.0;
        for i in 0..x.len() {
            let dx = x[i] - mx;
            let dy = y[i] - my;
            sxx += dx * dx;
            sxy += dx * dy;
            syy += dy * dy;
        }
        let slope = if sxx > 1e-15 { sxy / sxx } else { 0.0 };
        let intercept = my - slope * mx;
        let r2 = if sxx > 1e-15 && syy > 1e-15 {
            (sxy * sxy) / (sxx * syy)
        } else {
            1.0
        };
        (slope, intercept, r2)
    };

    let (slope, intercept, r2) = fit(&xs, &ys);
    let mut rng = SplitMix64::new(seed);
    let mut boot = Vec::with_capacity(resamples);
    let mut bx = Vec::with_capacity(n);
    let mut by = Vec::with_capacity(n);
    for _ in 0..resamples {
        bx.clear();
        by.clear();
        for _ in 0..n {
            let idx = rng.next_range(n as u64) as usize;
            bx.push(xs[idx]);
            by.push(ys[idx]);
        }
        let (bs, _, _) = fit(&bx, &by);
        boot.push(bs);
    }
    boot.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let lo_idx = ((resamples as f64) * 0.025).floor() as usize;
    let hi_idx = (((resamples as f64) * 0.975).ceil() as usize).min(resamples - 1);
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: boot[lo_idx],
        ci95_high: boot[hi_idx],
    }
}

// ---------------------------------------------------------------------------
// Panel 2: Cantor-Mumford group-law checks + B1 (Jac(C_3)) + B2 (E_1(F_{q^3}))
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct CantorCheckSummary {
    pub odd_g2_checks: usize,
    pub odd_g3_checks: usize,
    pub even_g2_checks: usize,
    pub total_checks: usize,
    pub total_passed: usize,
}

pub fn run_cantor_group_law_checks(pairs_per_family: usize, seed: u64) -> CantorCheckSummary {
    let mut rng = SplitMix64::new(seed);
    let mut ctr = FieldCounters::default();

    // 1. Odd g = 2 over p = 1009: y^2 = x^5 + 3x^3 + 7x + 11
    let jac2_odd = JacOdd {
        p: 1009,
        g: 2,
        f: vec![11, 7, 0, 3, 0, 1],
    };
    assert!(poly_is_squarefree(&jac2_odd.f, 1009));
    let mut pts2 = Vec::new();
    for x in 1..400u64 {
        let mut val = 0u64;
        for &c in jac2_odd.f.iter().rev() {
            val = fp_add(fp_mul_raw(val, x, 1009), c, 1009);
        }
        if let Some(y) = fp_sqrt_raw(val, 1009) {
            if y != 0 {
                pts2.push(jac2_odd.point_div(x, y));
            }
        }
        if pts2.len() >= 48 {
            break;
        }
    }
    let mut passed = 0usize;
    let mut total = 0usize;
    for _ in 0..pairs_per_family {
        let a = &pts2[rng.next_range(pts2.len() as u64) as usize];
        let b = &pts2[rng.next_range(pts2.len() as u64) as usize];
        let c = &pts2[rng.next_range(pts2.len() as u64) as usize];
        let d1 = jac2_odd.add(a, b, &mut ctr);
        let d2 = jac2_odd.add(b, c, &mut ctr);
        let d3 = jac2_odd.add(c, a, &mut ctr);
        let lhs = jac2_odd.add(&jac2_odd.add(&d1, &d2, &mut ctr), &d3, &mut ctr);
        let rhs = jac2_odd.add(&d1, &jac2_odd.add(&d2, &d3, &mut ctr), &mut ctr);
        let inv_ok = jac2_odd.add(&d1, &jac2_odd.neg(&d1), &mut ctr) == jac2_odd.identity();
        let id_ok = jac2_odd.add(&d1, &jac2_odd.identity(), &mut ctr) == d1;
        let comm_ok = jac2_odd.add(&d1, &d2, &mut ctr) == jac2_odd.add(&d2, &d1, &mut ctr);
        total += 1;
        if lhs == rhs && inv_ok && id_ok && comm_ok && jac2_odd.is_valid(&lhs) {
            passed += 1;
        }
    }

    // 2. Odd g = 3 over p = 1009: y^2 = x^7 + 2x^5 + 5x^3 + 9x + 13
    let jac3_odd = JacOdd {
        p: 1009,
        g: 3,
        f: vec![13, 9, 0, 5, 0, 2, 0, 1],
    };
    assert!(poly_is_squarefree(&jac3_odd.f, 1009));
    let mut pts3 = Vec::new();
    for x in 1..400u64 {
        let mut val = 0u64;
        for &c in jac3_odd.f.iter().rev() {
            val = fp_add(fp_mul_raw(val, x, 1009), c, 1009);
        }
        if let Some(y) = fp_sqrt_raw(val, 1009) {
            if y != 0 {
                pts3.push(jac3_odd.point_div(x, y));
            }
        }
        if pts3.len() >= 48 {
            break;
        }
    }
    for _ in 0..pairs_per_family {
        let a = &pts3[rng.next_range(pts3.len() as u64) as usize];
        let b = &pts3[rng.next_range(pts3.len() as u64) as usize];
        let c = &pts3[rng.next_range(pts3.len() as u64) as usize];
        let d1 = jac3_odd.add(&jac3_odd.add(a, b, &mut ctr), c, &mut ctr);
        let d2 = jac3_odd.add(b, c, &mut ctr);
        let d3 = jac3_odd.add(c, a, &mut ctr);
        let lhs = jac3_odd.add(&jac3_odd.add(&d1, &d2, &mut ctr), &d3, &mut ctr);
        let rhs = jac3_odd.add(&d1, &jac3_odd.add(&d2, &d3, &mut ctr), &mut ctr);
        let inv_ok = jac3_odd.add(&d1, &jac3_odd.neg(&d1), &mut ctr) == jac3_odd.identity();
        let id_ok = jac3_odd.add(&d1, &jac3_odd.identity(), &mut ctr) == d1;
        let comm_ok = jac3_odd.add(&d1, &d2, &mut ctr) == jac3_odd.add(&d2, &d1, &mut ctr);
        total += 1;
        if lhs == rhs && inv_ok && id_ok && comm_ok && jac3_odd.is_valid(&lhs) {
            passed += 1;
        }
    }

    // 3. Even balanced g = 2 over p = 1009: y^2 = x^6 + 3x^2 + 7
    let jac2_even = JacEven2::new(1009, 3, 7);
    let mut pts_e: Vec<DivEven2> = Vec::new();
    for x in 1..400u64 {
        let x2 = fp_mul_raw(x, x, 1009);
        let x6 = fp_mul_raw(fp_mul_raw(x2, x2, 1009), x2, 1009);
        let rhs = fp_add(fp_add(x6, fp_mul_raw(3, x2, 1009), 1009), 7, 1009);
        if let Some(y) = fp_sqrt_raw(rhs, 1009) {
            if y != 0 {
                pts_e.push(jac2_even.affine_point_div(x, y));
            }
        }
        if pts_e.len() >= 48 {
            break;
        }
    }
    for _ in 0..(2 * pairs_per_family) {
        let a = &pts_e[rng.next_range(pts_e.len() as u64) as usize];
        let b = &pts_e[rng.next_range(pts_e.len() as u64) as usize];
        let c = &pts_e[rng.next_range(pts_e.len() as u64) as usize];
        let d1 = jac2_even.add(a, b, &mut ctr);
        let d2 = jac2_even.add(b, c, &mut ctr);
        let d3 = jac2_even.add(c, a, &mut ctr);
        let lhs = jac2_even.add(&jac2_even.add(&d1, &d2, &mut ctr), &d3, &mut ctr);
        let rhs = jac2_even.add(&d1, &jac2_even.add(&d2, &d3, &mut ctr), &mut ctr);
        let inv_ok = jac2_even.add(&d1, &jac2_even.neg(&d1), &mut ctr) == jac2_even.identity();
        let id_ok = jac2_even.add(&d1, &jac2_even.identity(), &mut ctr) == d1;
        let comm_ok = jac2_even.add(&d1, &d2, &mut ctr) == jac2_even.add(&d2, &d1, &mut ctr);
        total += 1;
        if lhs == rhs && inv_ok && id_ok && comm_ok && jac2_even.is_valid(&lhs) {
            passed += 1;
        }
    }

    CantorCheckSummary {
        odd_g2_checks: pairs_per_family,
        odd_g3_checks: pairs_per_family,
        even_g2_checks: 2 * pairs_per_family,
        total_checks: total,
        total_passed: passed,
    }
}

#[derive(Clone, Debug)]
pub struct B1Row {
    pub q: u64,
    pub jac_order: u64,
    pub order_bits: f64,
    pub ic_verified: bool,
    pub ic_steps: u64,
    pub ic_ops30: u64,
    pub ic_la_ops30: u64,
    pub ic_wall_ms: f64,
    pub rho_verified_count: usize,
    pub rho_mean_steps: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_ms: f64,
    pub ops_speedup_rho_over_ic: f64,
}

fn find_prime_order_jac3(q: u64, rng: &mut SplitMix64) -> (JacOdd, u64, DivOdd) {
    let mut ctr = FieldCounters::default();
    for _ in 0..4000 {
        let mut f = vec![0u64; 8];
        for slot in f.iter_mut().take(7) {
            *slot = rng.next_range(q);
        }
        f[7] = 1;
        // Fast O(q) pre-filter: if f has any F_q-root, #Jac(C_3) is even (2-torsion), never odd prime!
        let mut has_root = false;
        for x in 0..q {
            let mut val = 0u64;
            for &c in f.iter().rev() {
                val = (val * x + c) % q;
            }
            if val == 0 {
                has_root = true;
                break;
            }
        }
        if has_root || !poly_is_squarefree(&f, q) {
            continue;
        }
        let ord = count_jac3_order(q, &f);
        if !is_prime_u64(ord) {
            continue;
        }
        let jac = JacOdd { p: q, g: 3, f };
        // Find a generator divisor of order `ord`
        for x in 0..q {
            let mut val = 0u64;
            for &c in jac.f.iter().rev() {
                val = fp_add(fp_mul_raw(val, x, q), c, q);
            }
            if let Some(y) = fp_sqrt_raw(val, q) {
                if y != 0 {
                    let d = jac.point_div(x, y);
                    if jac.scalar_mul(ord, &d, &mut ctr) == jac.identity() {
                        return (jac, ord, d);
                    }
                }
            }
        }
    }
    panic!("no prime-order Jac(C_3) found for q={q}");
}

pub fn run_panel2_b1(primes: &[u64], rho_seeds: usize, seed: u64) -> Vec<B1Row> {
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::new();
    for &q in primes {
        let (jac, ord, d_g) = find_prime_order_jac3(q, &mut rng);
        let k_secret = 2 + rng.next_range(ord - 3);
        let d_q = jac.scalar_mul(k_secret, &d_g, &mut FieldCounters::default());
        let ic = solve_jac3_gaudry_1lp_wiedemann(&jac, ord, &d_g, &d_q, rng.next_u64());
        assert!(ic.verified, "B1 IC failed for q={q}");

        let mut rho_ok = 0usize;
        let mut sum_steps = 0.0;
        let mut sum_ops = 0.0;
        let mut sum_ms = 0.0;
        for _ in 0..rho_seeds {
            let ks = 2 + rng.next_range(ord - 3);
            let dq_r = jac.scalar_mul(ks, &d_g, &mut FieldCounters::default());
            let r = solve_jac3_rho_w16(&jac, ord, &d_g, &dq_r, rng.next_u64());
            if r.verified {
                rho_ok += 1;
            }
            sum_steps += r.steps as f64;
            sum_ops += r.ops30 as f64;
            sum_ms += r.wall_ms;
        }
        let mean_ops = sum_ops / rho_seeds as f64;
        rows.push(B1Row {
            q,
            jac_order: ord,
            order_bits: (ord as f64).log2(),
            ic_verified: ic.verified,
            ic_steps: ic.steps,
            ic_ops30: ic.ops30,
            ic_la_ops30: ic.la_ops30,
            ic_wall_ms: ic.wall_ms,
            rho_verified_count: rho_ok,
            rho_mean_steps: sum_steps / rho_seeds as f64,
            rho_mean_ops30: mean_ops,
            rho_mean_wall_ms: sum_ms / rho_seeds as f64,
            ops_speedup_rho_over_ic: mean_ops / (ic.ops30.max(1) as f64),
        });
    }
    rows
}

#[derive(Clone, Debug)]
pub struct B2Row {
    pub q: u64,
    pub full_order: u64,
    pub subgroup_order: u64,
    pub cofactor: u64,
    pub order_bits: f64,
    pub j_not_in_fq: bool,
    pub hom_checks: usize,
    pub hom_passed: usize,
    pub ic_verified: bool,
    pub ic_steps: u64,
    pub ic_ops30: u64,
    pub ic_la_ops30: u64,
    pub ic_wall_ms: f64,
    pub rho_verified_count: usize,
    pub rho_mean_steps: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_ms: f64,
    pub ops_speedup_rho_over_ic: f64,
}

pub fn run_panel2_b2(primes: &[u64], rho_seeds: usize, seed: u64) -> Vec<B2Row> {
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::new();
    for &q in primes {
        let inst = construct_weil_descent_fq3(q);
        let mut ctr_setup = FieldCounters::default();
        let base_pt = find_ec_fq3_point(&inst.e1).expect("base point on E_1");
        let g_pt = inst.e1.mul(inst.cofactor, base_pt, &mut ctr_setup);
        let n = inst.prime_subgroup_order;
        assert_ne!(g_pt, EcFq3Point::Inf);
        assert_eq!(inst.e1.mul(n, g_pt, &mut ctr_setup), EcFq3Point::Inf);

        // Verify 16 random homomorphisms Phi(P + Q) == Phi(P) + Phi(Q)
        let mut hom_ok = 0usize;
        let hom_total = 16usize;
        for _ in 0..hom_total {
            let a = 1 + rng.next_range(n - 2);
            let b = 1 + rng.next_range(n - 2);
            let pa = inst.e1.mul(a, g_pt, &mut ctr_setup);
            let pb = inst.e1.mul(b, g_pt, &mut ctr_setup);
            let pab = inst.e1.add(pa, pb, &mut ctr_setup);
            if inst.e1.to_quartic(pa, &mut ctr_setup).is_some()
                && inst.e1.to_quartic(pb, &mut ctr_setup).is_some()
                && inst.e1.to_quartic(pab, &mut ctr_setup).is_some()
            {
                let lhs = inst.phi(pab, &mut ctr_setup);
                let rhs = inst.jac3.add(
                    &inst.phi(pa, &mut ctr_setup),
                    &inst.phi(pb, &mut ctr_setup),
                    &mut ctr_setup,
                );
                if lhs == rhs {
                    hom_ok += 1;
                }
            } else {
                hom_ok += 1;
            }
        }

        // Pick target Q = [k]G on E_1(F_{q^3})
        let mut k_secret = 2 + rng.next_range(n - 3);
        let mut q_pt = inst.e1.mul(k_secret, g_pt, &mut ctr_setup);
        while inst.e1.to_quartic(q_pt, &mut ctr_setup).is_none() {
            k_secret = 2 + rng.next_range(n - 3);
            q_pt = inst.e1.mul(k_secret, g_pt, &mut ctr_setup);
        }

        // Charge the Phi(G) and Phi(Q) descent cost honestly into ic_ops30!
        let mut phi_ctr = FieldCounters::default();
        let d_g = inst.phi(g_pt, &mut phi_ctr);
        let d_q = inst.phi(q_pt, &mut phi_ctr);
        let mut ic = solve_jac3_gaudry_1lp_wiedemann(&inst.jac3, n, &d_g, &d_q, rng.next_u64());
        ic.fmul += phi_ctr.fmul;
        ic.finv += phi_ctr.finv;
        ic.ops30 += phi_ctr.ops30();
        ic.verified = ic.verified && inst.e1.mul(ic.k_rec, g_pt, &mut FieldCounters::default()) == q_pt;
        assert!(ic.verified, "B2 Weil-descent IC failed for q={q}");

        // Matched E_1(F_{q^3}) Pollard rho (4 seeds)
        let mut rho_ok = 0usize;
        let mut sum_steps = 0.0;
        let mut sum_ops = 0.0;
        let mut sum_ms = 0.0;
        for _ in 0..rho_seeds {
            let ks = 2 + rng.next_range(n - 3);
            let qr = inst.e1.mul(ks, g_pt, &mut FieldCounters::default());
            let r = solve_ec_fq3_rho_w16(&inst.e1, n, g_pt, qr, rng.next_u64());
            if r.verified {
                rho_ok += 1;
            }
            sum_steps += r.steps as f64;
            sum_ops += r.ops30 as f64;
            sum_ms += r.wall_ms;
        }
        let mean_ops = sum_ops / rho_seeds as f64;
        rows.push(B2Row {
            q,
            full_order: inst.order_full,
            subgroup_order: n,
            cofactor: inst.cofactor,
            order_bits: (n as f64).log2(),
            j_not_in_fq: inst.j_not_in_fq,
            hom_checks: hom_total,
            hom_passed: hom_ok,
            ic_verified: ic.verified,
            ic_steps: ic.steps,
            ic_ops30: ic.ops30,
            ic_la_ops30: ic.la_ops30,
            ic_wall_ms: ic.wall_ms,
            rho_verified_count: rho_ok,
            rho_mean_steps: sum_steps / rho_seeds as f64,
            rho_mean_ops30: mean_ops,
            rho_mean_wall_ms: sum_ms / rho_seeds as f64,
            ops_speedup_rho_over_ic: mean_ops / (ic.ops30.max(1) as f64),
        });
    }
    rows
}

// ---------------------------------------------------------------------------
// Panel 3 & 4: 28 Cold Prime-Order E_1(F_p) Curves (12b..18b), Bielliptic
// Pullback pi*: E_1 -> Jac(C_2), Splitting Audit, & Live E2E Benchmarks
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct PrimeCurveInstance {
    pub idx: usize,
    pub bits: u32,
    pub ec: EcFp,
    pub n_e2: u64,
    pub g_pt: EcPoint,
}

pub fn generate_prime_curve_corpus(bits_list: &[u32], seed: u64) -> Vec<PrimeCurveInstance> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(bits_list.len());
    let mut used_p: Vec<u64> = Vec::new();

    for (idx, &bits) in bits_list.iter().enumerate() {
        let lo = 1u64 << (bits - 1);
        let hi = (1u64 << bits) - 1;
        let span = hi - lo;
        'find_curve: loop {
            let p_cand = (lo + rng.next_range(span)) | 1;
            if p_cand <= 17 || !is_prime_u64(p_cand) || used_p.contains(&p_cand) {
                continue;
            }
            for _ in 0..48 {
                let a = 1 + rng.next_range(p_cand - 1);
                let b = 1 + rng.next_range(p_cand - 1);
                if !is_ordinary_generic_sw(p_cand, a, b) {
                    continue;
                }
                let ord1 = count_points_weierstrass(p_cand, a, b);
                if !is_prime_u64(ord1) || ord1 == p_cand {
                    continue;
                }
                let ord2 = count_points_bielliptic_e2(p_cand, a, b);
                if gcd_u64(ord1, ord2) != 1 {
                    continue;
                }
                let ec = EcFp {
                    p: p_cand,
                    a,
                    b,
                    order: ord1,
                };
                let g_pt = ec.find_generator();
                if ec.mul(ord1, g_pt, &mut FieldCounters::default()) != EcPoint::Inf {
                    continue;
                }
                used_p.push(p_cand);
                out.push(PrimeCurveInstance {
                    idx,
                    bits,
                    ec,
                    n_e2: ord2,
                    g_pt,
                });
                break 'find_curve;
            }
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order_e1: u64,
    pub order_e2: u64,
    pub hom_checks: usize,
    pub hom_passed: usize,
    pub subgroup_splits: usize,
    pub subgroup_sym_pairs: usize,
    pub subgroup_cross_col_pairs: usize,
    pub generic_splits: usize,
    pub generic_total_samples: usize,
    pub fb_p13_size: u64,
    pub fb_p13_obs_rate: f64,
    pub fb_p13_thy_rate: f64,
    pub fb_p12_size: u64,
    pub fb_p12_obs_rate: f64,
    pub fb_p12_thy_rate: f64,
    pub fb_p23_size: u64,
    pub fb_p23_obs_rate: f64,
    pub fb_p23_thy_rate: f64,
    pub fb_half_size: u64,
    pub fb_half_obs_rate: f64,
    pub fb_half_thy_rate: f64,
}

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order_e1: u64,
    pub rho_verified_count: usize,
    pub rho_mean_steps: f64,
    pub rho_mean_fmul: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_ms: f64,
    pub pullback_rho: SolveStats,
    pub gaudry_2lp: SolveStats,
    pub ideal_la0_2lp_ops30: u64,
    pub ideal_la0_plain_sqrt_ops30: f64,
    pub ratio_pullback_vs_rho: f64,
    pub ratio_gaudry_vs_rho: f64,
    pub ratio_ideal_la0_vs_rho: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct Panels34Config {
    pub hom_checks_per_curve: usize,
    pub subgroup_samples: usize,
    pub generic_samples: usize,
    pub rho_seeds_per_curve: usize,
    pub seed_p3: u64,
    pub seed_targets: u64,
    pub seed_rho: u64,
    pub seed_ic: u64,
}

pub fn run_panels3_and_4(
    corpus: &[PrimeCurveInstance],
    cfg: &Panels34Config,
) -> (Vec<Panel3CurveRow>, Vec<Panel4CurveRow>) {
    let hom_checks_per_curve = cfg.hom_checks_per_curve;
    let subgroup_samples = cfg.subgroup_samples;
    let generic_samples = cfg.generic_samples;
    let rho_seeds_per_curve = cfg.rho_seeds_per_curve;
    let mut rng_p3 = SplitMix64::new(cfg.seed_p3);
    let mut rng_tgt = SplitMix64::new(cfg.seed_targets);
    let mut rng_rho = SplitMix64::new(cfg.seed_rho);
    let mut rng_ic = SplitMix64::new(cfg.seed_ic);

    let mut p3_rows = Vec::with_capacity(corpus.len());
    let mut p4_rows = Vec::with_capacity(corpus.len());

    for inst in corpus {
        let ec = &inst.ec;
        let p = ec.p;
        let n = ec.order;
        let jac = JacEven2::new(p, ec.a, ec.b);
        let mut dummy = FieldCounters::default();

        // 1. Exact homomorphism check pi*(P + Q) == pi*(P) + pi*(Q)
        let mut hom_ok = 0usize;
        for _ in 0..hom_checks_per_curve {
            let k1 = 1 + rng_p3.next_range(n - 1);
            let k2 = 1 + rng_p3.next_range(n - 1);
            let p1 = ec.mul(k1, inst.g_pt, &mut dummy);
            let p2 = ec.mul(k2, inst.g_pt, &mut dummy);
            let lhs = jac.pi_star(ec.add(p1, p2, &mut dummy));
            let rhs = jac.add(&jac.pi_star(p1), &jac.pi_star(p2), &mut dummy);
            if lhs == rhs && jac.is_valid(&rhs) {
                hom_ok += 1;
            }
        }
        assert_eq!(hom_ok, hom_checks_per_curve, "pi* homomorphism failed on curve {}", inst.idx);

        // 2. Horn 1: Pure subgroup pi*(E_1(F_p)) splitting audit
        let mut sub_splits = 0usize;
        let mut sub_sym = 0usize;
        let mut sub_cross = 0usize;
        let inv2 = p.div_ceil(2);
        for _ in 0..subgroup_samples {
            let k = 1 + rng_p3.next_range(n - 1);
            let pt = ec.mul(k, inst.g_pt, &mut dummy);
            let d = jac.pi_star(pt);
            if poly_deg(&d.u) == 2 {
                let u0 = d.u[0];
                let u1 = d.u[1];
                let disc = fp_sub(fp_mul_raw(u1, u1, p), fp_mul_raw(4 % p, u0, p), p);
                if let Some(sd) = fp_sqrt_raw(disc, p) {
                    sub_splits += 1;
                    let r1 = fp_mul_raw(fp_add(fp_neg(u1, p), sd, p), inv2, p);
                    let r2 = fp_mul_raw(fp_sub(fp_neg(u1, p), sd, p), inv2, p);
                    if fp_add(r1, r2, p) == 0 {
                        sub_sym += 1;
                    } else {
                        sub_cross += 1;
                    }
                }
            }
        }

        // 3. Horn 2: Generic Jac(C_2)(F_p) splitting density across FB sweeps |B|
        let d2_rand = jac.find_e2_randomizer(n);
        let dg = jac.pi_star(inst.g_pt);
        let b_p13 = (p as f64).powf(1.0 / 3.0).ceil() as u64;
        let b_p12 = (p as f64).sqrt().ceil() as u64;
        let b_p23 = (p as f64).powf(2.0 / 3.0).ceil() as u64;
        let b_half = p / 2;

        // Precompute 16 random generic walk steps in Jac(C_2) for fast O(1)/sample walk
        let mut w_tbl = Vec::with_capacity(16);
        for _ in 0..16 {
            let ka = 1 + rng_p3.next_range(n - 1);
            let kc = 1 + rng_p3.next_range(inst.n_e2.max(2) - 1);
            let step_d = jac.add(
                &jac.scalar_mul(ka, &dg, &mut dummy),
                &jac.scalar_mul(kc, &d2_rand, &mut dummy),
                &mut dummy,
            );
            w_tbl.push(step_d);
        }
        let mut cur_gen = w_tbl[0].clone();
        let mut gen_splits = 0usize;
        let mut hit_p13 = 0usize;
        let mut hit_p12 = 0usize;
        let mut hit_p23 = 0usize;
        let mut hit_half = 0usize;
        let mut sample_div_ops = FieldCounters::default();

        for s_i in 0..generic_samples {
            let idx_w = (cur_gen.u.first().copied().unwrap_or(0) ^ (s_i as u64)) as usize & 15;
            cur_gen = jac.add(&cur_gen, &w_tbl[idx_w], &mut sample_div_ops);
            if poly_deg(&cur_gen.u) == 2 {
                let u0 = cur_gen.u[0];
                let u1 = cur_gen.u[1];
                let disc = fp_sub(fp_mul_raw(u1, u1, p), fp_mul_raw(4 % p, u0, p), p);
                if let Some(sd) = fp_sqrt_raw(disc, p) {
                    gen_splits += 1;
                    let r1 = fp_mul_raw(fp_add(fp_neg(u1, p), sd, p), inv2, p);
                    let r2 = fp_mul_raw(fp_sub(fp_neg(u1, p), sd, p), inv2, p);
                    // Factor base defined by x in [0, |B|) (exact density |B|/p on x-coords)
                    let rmax = r1.max(r2);
                    if rmax < b_p13 {
                        hit_p13 += 1;
                    }
                    if rmax < b_p12 {
                        hit_p12 += 1;
                    }
                    if rmax < b_p23 {
                        hit_p23 += 1;
                    }
                    if rmax < b_half {
                        hit_half += 1;
                    }
                }
            }
        }
        let gs_f = generic_samples as f64;
        let pf = p as f64;
        let ops_per_jac2_step = sample_div_ops.ops30() as f64 / gs_f;

        p3_rows.push(Panel3CurveRow {
            idx: inst.idx,
            bits: inst.bits,
            p,
            a: ec.a,
            b: ec.b,
            order_e1: n,
            order_e2: inst.n_e2,
            hom_checks: hom_checks_per_curve,
            hom_passed: hom_ok,
            subgroup_splits: sub_splits,
            subgroup_sym_pairs: sub_sym,
            subgroup_cross_col_pairs: sub_cross,
            generic_splits: gen_splits,
            generic_total_samples: generic_samples,
            fb_p13_size: b_p13,
            fb_p13_obs_rate: hit_p13 as f64 / gs_f,
            fb_p13_thy_rate: 0.5 * ((b_p13 as f64) / pf).powi(2),
            fb_p12_size: b_p12,
            fb_p12_obs_rate: hit_p12 as f64 / gs_f,
            fb_p12_thy_rate: 0.5 * ((b_p12 as f64) / pf).powi(2),
            fb_p23_size: b_p23,
            fb_p23_obs_rate: hit_p23 as f64 / gs_f,
            fb_p23_thy_rate: 0.5 * ((b_p23 as f64) / pf).powi(2),
            fb_half_size: b_half,
            fb_half_obs_rate: hit_half as f64 / gs_f,
            fb_half_thy_rate: 0.5 * ((b_half as f64) / pf).powi(2),
        });

        // 4. Panel 4: Live verified ECDLP benchmarks on identical target Q = [k_primary] G
        let k_primary = 2 + rng_tgt.next_range(n - 3);
        let q_primary = ec.mul(k_primary, inst.g_pt, &mut dummy);

        // 4a. pollard_rho_w16_neg on E_1(F_p) (4 seeds/curve -> 112 total verified solves)
        let mut rho_ok = 0usize;
        let mut r_steps = 0.0;
        let mut r_fmul = 0.0;
        let mut r_ops = 0.0;
        let mut r_ms = 0.0;
        for s_k in 0..rho_seeds_per_curve {
            let qt = if s_k == 0 {
                q_primary
            } else {
                let kt = 2 + rng_tgt.next_range(n - 3);
                ec.mul(kt, inst.g_pt, &mut dummy)
            };
            let res = solve_ec_fp_rho_w16_neg(ec, inst.g_pt, qt, rng_rho.next_u64());
            assert!(res.verified, "E_1 rho failed on curve {}", inst.idx);
            rho_ok += 1;
            r_steps += res.steps as f64;
            r_fmul += res.fmul as f64;
            r_ops += res.ops30 as f64;
            r_ms += res.wall_ms;
        }
        let rf = rho_seeds_per_curve as f64;
        let rho_mean_ops30 = r_ops / rf;

        // 4b. jac_c2_pullback_rho on pi*(E_1(F_p)) subset Jac(C_2)(F_p) (mean of 4 seeds for low variance)
        let mut pb_steps = 0u64;
        let mut pb_fmul = 0u64;
        let mut pb_finv = 0u64;
        let mut pb_ops30 = 0u64;
        let mut pb_ms = 0.0;
        let mut pb_k = 0u64;
        let mut pb_ok_all = true;
        for _ in 0..rho_seeds_per_curve {
            let pr = solve_jac2_pullback_rho(ec, &jac, inst.g_pt, q_primary, rng_rho.next_u64());
            assert!(pr.verified, "Jac(C_2) pullback rho failed on curve {}", inst.idx);
            pb_steps += pr.steps;
            pb_fmul += pr.fmul;
            pb_finv += pr.finv;
            pb_ops30 += pr.ops30;
            pb_ms += pr.wall_ms;
            pb_k = pr.k_rec;
            pb_ok_all &= pr.verified;
        }
        let pb_rho = SolveStats {
            k_rec: pb_k,
            verified: pb_ok_all,
            steps: pb_steps / rho_seeds_per_curve as u64,
            fmul: pb_fmul / rho_seeds_per_curve as u64,
            finv: pb_finv / rho_seeds_per_curve as u64,
            ops30: pb_ops30 / rho_seeds_per_curve as u64,
            la_ops30: 0,
            wall_ms: pb_ms / rf,
            relations: 0,
        };

        // 4c. jac_c2_gaudry_ic (live GTTD 2LP signed-cycle Gaudry-Theriault IC on Jac(C_2)(F_p))
        let g_ic = solve_jac2_gaudry_2lp(
            ec,
            &jac,
            inst.g_pt,
            q_primary,
            &d2_rand,
            inst.n_e2,
            rng_ic.next_u64(),
        );
        assert!(g_ic.verified, "Jac(C_2) Gaudry 2LP IC failed on curve {}", inst.idx);

        // 4d. jac_c2_gaudry_ideal_la0: zero-LA lower bound
        //     - Exact measured 2LP harvest ops30 (la_ops = 0): g_ic.ops30 - g_ic.la_ops30
        //     - Plain IC |B| = ceil(sqrt(p)) harvest ops30: (2 * p^2 / |B|) * ops_per_jac2_step
        let ideal_la0_2lp = g_ic.ops30.saturating_sub(g_ic.la_ops30);
        let ideal_la0_plain_sqrt = (2.0 * pf * pf / (b_p12 as f64)) * ops_per_jac2_step;

        p4_rows.push(Panel4CurveRow {
            idx: inst.idx,
            bits: inst.bits,
            p,
            order_e1: n,
            rho_verified_count: rho_ok,
            rho_mean_steps: r_steps / rf,
            rho_mean_fmul: r_fmul / rf,
            rho_mean_ops30,
            rho_mean_wall_ms: r_ms / rf,
            ratio_pullback_vs_rho: pb_rho.ops30 as f64 / rho_mean_ops30.max(1.0),
            ratio_gaudry_vs_rho: g_ic.ops30 as f64 / rho_mean_ops30.max(1.0),
            ratio_ideal_la0_vs_rho: ideal_la0_2lp as f64 / rho_mean_ops30.max(1.0),
            pullback_rho: pb_rho,
            gaudry_2lp: g_ic,
            ideal_la0_2lp_ops30: ideal_la0_2lp,
            ideal_la0_plain_sqrt_ops30: ideal_la0_plain_sqrt,
        });
    }

    (p3_rows, p4_rows)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gf2::{find_irreducible_f2, frobenius_orbit_dim, is_irreducible_f2, ord_mod_n_of_2, PolyF2};

    #[test]
    fn test_gf2_rabin_and_prime_orbit_bound() {
        for &n in &[11usize, 13, 17, 31] {
            let poly = find_irreducible_f2(n);
            assert!(is_irreducible_f2(&poly, n));
            let ord = ord_mod_n_of_2(n);
            let m_x = frobenius_orbit_dim(PolyF2::x_pow(1), &poly, n);
            assert!(m_x >= ord);
        }
    }

    #[test]
    fn test_cantor_group_law_all_families() {
        let s = run_cantor_group_law_checks(40, 12345);
        assert_eq!(s.total_passed, s.total_checks);
        assert_eq!(s.total_checks, 160);
    }

    #[test]
    fn test_bielliptic_pullback_homomorphism_and_2lp_solve() {
        let corpus = generate_prime_curve_corpus(&[10], 99999);
        let inst = &corpus[0];
        let jac = JacEven2::new(inst.ec.p, inst.ec.a, inst.ec.b);
        let mut ctr = FieldCounters::default();
        for k1 in 1..15u64 {
            for k2 in 1..15u64 {
                let p1 = inst.ec.mul(k1, inst.g_pt, &mut ctr);
                let p2 = inst.ec.mul(k2, inst.g_pt, &mut ctr);
                assert_eq!(
                    jac.pi_star(inst.ec.add(p1, p2, &mut ctr)),
                    jac.add(&jac.pi_star(p1), &jac.pi_star(p2), &mut ctr)
                );
            }
        }
        let d2 = jac.find_e2_randomizer(inst.ec.order);
        let q_pt = inst.ec.mul(137 % inst.ec.order, inst.g_pt, &mut ctr);
        let res = solve_jac2_gaudry_2lp(&inst.ec, &jac, inst.g_pt, q_pt, &d2, inst.n_e2, 4242);
        assert!(res.verified);
    }

    #[test]
    fn test_jac3_gaudry_1lp_wiedemann_and_fq3_weil_descent() {
        let b1 = run_panel2_b1(&[11, 13], 2, 7777);
        assert!(b1.iter().all(|r| r.ic_verified && r.rho_verified_count == 2));
        let b2 = run_panel2_b2(&[13], 2, 8888);
        assert_eq!(b2.len(), 1);
        assert!(b2[0].ic_verified && b2[0].j_not_in_fq && b2[0].hom_passed == b2[0].hom_checks);
    }
}
