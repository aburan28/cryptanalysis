//! Experimental Panels 1, 2, and 3 for Wave 74A (`PRIME-PAIRING-BN-BLS12-EXTNFS-CLIFF-20261225`).

use std::time::Instant;

use crate::arith::{
    is_prime_u64, median_f64, mul_mod, ols_fit, ord_mod_prime, verify_exact_embedding_degree,
    OlsFit,
};
use crate::ec::{gen_cold_prime_order_curve, pollard_rho_w16, CurveFp, PtFp};
use crate::pairing::{
    distortion_k2, ec_fp3_mul, ec_fp4_mul, ec_fp6_mul, sample_g2_k3, sample_g2_k4, sample_g2_k6,
    solve_mov_k2_zi_ic, solve_mov_k3_bsgs, solve_mov_k4_bsgs, solve_mov_k6_bsgs, tate_pairing_k2,
    tate_pairing_k3, tate_pairing_k4, tate_pairing_k6,
};
use crate::prng::{SeedsManifest, SplitMix64};
use crate::tower::{Fp2Ctx, Fp3Ctx, Fp4Ctx, Fp6Ctx};

// ================================ Panel 1 ================================

#[derive(Clone, Debug)]
pub struct Panel1CurveRow {
    pub k: u32,
    pub family: &'static str,
    pub target_bits: u32,
    pub p: u64,
    pub r: u64,
    pub trace: i64,
    pub a: u64,
    pub b: u64,
    pub exact_k_verified: bool,
    pub non_degenerate: bool,
    pub order_r_in_gt: bool,
    pub bilinearity_checked: usize,
    pub bilinearity_passed: usize,
    pub mov_targets: usize,
    pub mov_verified: usize,
    pub mov_solver: &'static str,
    pub mean_mov_ops: f64,
    pub mean_mov_wall_us: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub rows: Vec<Panel1CurveRow>,
    pub curves_total: usize,
    pub curves_exact_k: usize,
    pub curves_non_degenerate: usize,
    pub bilinearity_total: usize,
    pub bilinearity_passed: usize,
    pub mov_total: usize,
    pub mov_verified: usize,
    pub k2_zi_ic_verified: usize,
    pub k2_zi_ic_total: usize,
}

fn find_curve_of_prime_order(p: u64, r: u64, rng: &mut SplitMix64) -> (CurveFp, PtFp) {
    // Since r is prime in the Hasse interval and r > (p + 1 + 2*sqrt(p))/2 for all p >= 64,
    // a non-identity point P with [r]P == O guarantees #E(F_p) == r identically.
    loop {
        let a = rng.gen_range(1, p);
        let b = rng.gen_range(1, p);
        let Some(curve) = CurveFp::new(p, a, b) else {
            continue;
        };
        let pt = curve.random_point(rng);
        if pt == PtFp::Inf {
            continue;
        }
        if curve.mul(pt, r) == PtFp::Inf {
            // Double-check with a second independent random point to rule out tiny edge cases.
            let pt2 = curve.random_point(rng);
            if curve.mul(pt2, r) == PtFp::Inf {
                return (curve, pt);
            }
        }
    }
}

fn find_k2_supersingular(bits: u32, rng: &mut SplitMix64) -> (u64, u64, CurveFp, PtFp) {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let r_cand = rng.gen_range(lo / 4 + 1, hi / 4) | 1;
        if r_cand > 5 && is_prime_u64(r_cand) {
            let p = 4 * r_cand - 1;
            if p >= lo && p < hi && is_prime_u64(p) {
                let curve = CurveFp::new(p, 1, 0).unwrap();
                loop {
                    let pt = curve.random_point(rng);
                    let g = curve.mul(pt, 4);
                    if g != PtFp::Inf && curve.mul(g, r_cand) == PtFp::Inf {
                        return (p, r_cand, curve, g);
                    }
                }
            }
        }
    }
}

fn find_mnt3(bits: u32, rng: &mut SplitMix64) -> (u64, u64, i64, CurveFp, PtFp) {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let l_lo = (((lo as f64) / 12.0).sqrt().ceil() as u64).max(2);
    let l_hi = (((hi as f64) / 12.0).sqrt().floor() as u64).max(l_lo + 1);
    for l in l_lo..=l_hi {
        let p = 12 * l * l - 1;
        if p < lo || p >= hi || !is_prime_u64(p) {
            continue;
        }
        let r = 12 * l * l - 6 * l + 1;
        let t = (6 * l - 1) as i64;
        if is_prime_u64(r) {
            let (curve, g) = find_curve_of_prime_order(p, r, rng);
            return (p, r, t, curve, g);
        }
        let r2 = 12 * l * l + 6 * l + 1;
        let t2 = -(6 * l as i64 + 1);
        if is_prime_u64(r2) {
            let (curve, g) = find_curve_of_prime_order(p, r2, rng);
            return (p, r2, t2, curve, g);
        }
    }
    panic!("no MNT3 prime found in {bits}-bit range");
}

fn find_mnt4(bits: u32, rng: &mut SplitMix64) -> (u64, u64, i64, CurveFp, PtFp) {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let l_lo = ((lo as f64).sqrt().ceil() as u64).max(4);
    let l_hi = ((hi as f64).sqrt().floor() as u64).max(l_lo + 2);
    for l in l_lo..=l_hi {
        if l % 2 != 0 {
            continue;
        }
        let p = l * l + l + 1;
        if p < lo || p >= hi || !is_prime_u64(p) {
            continue;
        }
        let r = l * l + 1;
        let t = (l + 1) as i64;
        if is_prime_u64(r) {
            let (curve, g) = find_curve_of_prime_order(p, r, rng);
            return (p, r, t, curve, g);
        }
    }
    panic!("no MNT4 prime found in {bits}-bit range");
}

fn find_mnt6(bits: u32, rng: &mut SplitMix64) -> (u64, u64, i64, CurveFp, PtFp) {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let l_lo = (((lo as f64) / 4.0).sqrt().ceil() as u64).max(3);
    let l_hi = (((hi as f64) / 4.0).sqrt().floor() as u64).max(l_lo + 2);
    for l in l_lo..=l_hi {
        let p = 4 * l * l + 1;
        if p < lo || p >= hi || !is_prime_u64(p) {
            continue;
        }
        let r = 4 * l * l - 2 * l + 1;
        let t = (2 * l + 1) as i64;
        if is_prime_u64(r) {
            let (curve, g) = find_curve_of_prime_order(p, r, rng);
            return (p, r, t, curve, g);
        }
        let r2 = 4 * l * l + 2 * l + 1;
        let t2 = 1 - 2 * (l as i64);
        if is_prime_u64(r2) {
            let (curve, g) = find_curve_of_prime_order(p, r2, rng);
            return (p, r2, t2, curve, g);
        }
    }
    panic!("no MNT6 prime found in {bits}-bit range");
}

pub fn run_panel1(seeds: &SeedsManifest) -> Panel1Output {
    let mut rng_k2 = SplitMix64::new(seeds.stream("panel1_k2_curves"));
    let mut rng_k3 = SplitMix64::new(seeds.stream("panel1_k3_curves"));
    let mut rng_k4 = SplitMix64::new(seeds.stream("panel1_k4_curves"));
    let mut rng_k6 = SplitMix64::new(seeds.stream("panel1_k6_curves"));
    let mut rng_bil = SplitMix64::new(seeds.stream("panel1_bilinearity"));
    let mut rng_mov = SplitMix64::new(seeds.stream("panel1_mov_targets"));
    let mut rng_ic = SplitMix64::new(seeds.stream("panel1_k2_ic"));

    let n_bil = seeds.bilinearity_pairs_per_curve;
    let n_mov = seeds.mov_targets_per_curve;
    let mut rows = Vec::new();
    let mut k2_zi_ic_verified = 0usize;
    let mut k2_zi_ic_total = 0usize;

    // ---- k = 2: Supersingular y^2 = x^3 + x (p = 4*r - 1 == 3 mod 4) ----
    for &bits in &seeds.k2_bits {
        let (p, r, curve, g) = find_k2_supersingular(bits, &mut rng_k2);
        let (exact_k, _) = verify_exact_embedding_degree(p, r, 2);
        let ctx = Fp2Ctx::new(p);
        let q_g2 = distortion_k2(p, g);
        let base_e = tate_pairing_k2(&curve, &ctx, r, g, q_g2);
        let non_deg = base_e != ctx.one();
        let ord_ok = ctx.pow(base_e, u128::from(r)) == ctx.one();

        let mut bil_pass = 0usize;
        for _ in 0..n_bil {
            let a = rng_bil.gen_range(1, r);
            let b = rng_bil.gen_range(1, r);
            let ap = curve.mul(g, a);
            let bq = distortion_k2(p, curve.mul(g, b));
            let lhs = tate_pairing_k2(&curve, &ctx, r, ap, bq);
            let rhs = ctx.pow(base_e, u128::from(mul_mod(a, b, r)));
            if lhs == rhs {
                bil_pass += 1;
            }
        }

        let mut mov_ok = 0usize;
        let mut ops_sum = 0.0;
        let mut us_sum = 0.0;
        for _ in 0..n_mov {
            let k_secret = rng_mov.gen_range(2, r - 1);
            let q_tgt = curve.mul(g, k_secret);
            let h_mu = tate_pairing_k2(&curve, &ctx, r, q_tgt, q_g2);
            let res = solve_mov_k2_zi_ic(&ctx, r, base_e, h_mu, &mut rng_ic);
            let ec_ok = curve.mul(g, res.k_rec) == q_tgt;
            k2_zi_ic_total += 1;
            if res.verified_fpk && ec_ok {
                mov_ok += 1;
                k2_zi_ic_verified += 1;
            }
            ops_sum += res.solver_ops as f64;
            us_sum += res.wall_us;
        }

        rows.push(Panel1CurveRow {
            k: 2,
            family: "supersingular_k2",
            target_bits: bits,
            p,
            r,
            trace: 0,
            a: curve.a,
            b: curve.b,
            exact_k_verified: exact_k,
            non_degenerate: non_deg,
            order_r_in_gt: ord_ok,
            bilinearity_checked: n_bil,
            bilinearity_passed: bil_pass,
            mov_targets: n_mov,
            mov_verified: mov_ok,
            mov_solver: "zi_index_calculus_fp2",
            mean_mov_ops: ops_sum / n_mov as f64,
            mean_mov_wall_us: us_sum / n_mov as f64,
        });
    }

    // ---- k = 3: MNT3 ----
    for &bits in &seeds.k3_bits {
        let (p, r, trace, curve, g) = find_mnt3(bits, &mut rng_k3);
        let (exact_k, _) = verify_exact_embedding_degree(p, r, 3);
        let ctx = Fp3Ctx::new(p);
        let a3 = ctx.embed_fp(curve.a);
        let q_g2 = sample_g2_k3(&curve, &ctx, r, trace, &mut rng_k3);
        let base_e = tate_pairing_k3(&curve, &ctx, r, g, q_g2);
        let non_deg = base_e != ctx.one();
        let ord_ok = ctx.pow(base_e, u128::from(r)) == ctx.one();

        let mut bil_pass = 0usize;
        for _ in 0..n_bil {
            let a = rng_bil.gen_range(1, r);
            let b = rng_bil.gen_range(1, r);
            let ap = curve.mul(g, a);
            let bq = ec_fp3_mul(&ctx, a3, q_g2, u128::from(b));
            let lhs = tate_pairing_k3(&curve, &ctx, r, ap, bq);
            let rhs = ctx.pow(base_e, u128::from(mul_mod(a, b, r)));
            if lhs == rhs {
                bil_pass += 1;
            }
        }

        let mut mov_ok = 0usize;
        let mut ops_sum = 0.0;
        let mut us_sum = 0.0;
        for _ in 0..n_mov {
            let k_secret = rng_mov.gen_range(2, r - 1);
            let q_tgt = curve.mul(g, k_secret);
            let h_mu = tate_pairing_k3(&curve, &ctx, r, q_tgt, q_g2);
            let res = solve_mov_k3_bsgs(&ctx, r, base_e, h_mu);
            let ec_ok = curve.mul(g, res.k_rec) == q_tgt;
            if res.verified_fpk && ec_ok {
                mov_ok += 1;
            }
            ops_sum += res.solver_ops as f64;
            us_sum += res.wall_us;
        }

        rows.push(Panel1CurveRow {
            k: 3,
            family: "mnt3_k3",
            target_bits: bits,
            p,
            r,
            trace,
            a: curve.a,
            b: curve.b,
            exact_k_verified: exact_k,
            non_degenerate: non_deg,
            order_r_in_gt: ord_ok,
            bilinearity_checked: n_bil,
            bilinearity_passed: bil_pass,
            mov_targets: n_mov,
            mov_verified: mov_ok,
            mov_solver: "bsgs_fp3",
            mean_mov_ops: ops_sum / n_mov as f64,
            mean_mov_wall_us: us_sum / n_mov as f64,
        });
    }

    // ---- k = 4: MNT4 ----
    for &bits in &seeds.k4_bits {
        let (p, r, trace, curve, g) = find_mnt4(bits, &mut rng_k4);
        let (exact_k, _) = verify_exact_embedding_degree(p, r, 4);
        let ctx = Fp4Ctx::new(p);
        let q_g2 = sample_g2_k4(&curve, &ctx, r, trace, &mut rng_k4);
        let base_e = tate_pairing_k4(&curve, &ctx, r, g, q_g2);
        let non_deg = base_e != ctx.one();
        let ord_ok = ctx.pow(base_e, u128::from(r)) == ctx.one();

        let mut bil_pass = 0usize;
        for _ in 0..n_bil {
            let a = rng_bil.gen_range(1, r);
            let b = rng_bil.gen_range(1, r);
            let ap = curve.mul(g, a);
            let bq = ec_fp4_mul(&ctx, curve.a, q_g2, b);
            let lhs = tate_pairing_k4(&curve, &ctx, r, ap, bq);
            let rhs = ctx.pow(base_e, u128::from(mul_mod(a, b, r)));
            if lhs == rhs {
                bil_pass += 1;
            }
        }

        let mut mov_ok = 0usize;
        let mut ops_sum = 0.0;
        let mut us_sum = 0.0;
        for _ in 0..n_mov {
            let k_secret = rng_mov.gen_range(2, r - 1);
            let q_tgt = curve.mul(g, k_secret);
            let h_mu = tate_pairing_k4(&curve, &ctx, r, q_tgt, q_g2);
            let res = solve_mov_k4_bsgs(&ctx, r, base_e, h_mu);
            let ec_ok = curve.mul(g, res.k_rec) == q_tgt;
            if res.verified_fpk && ec_ok {
                mov_ok += 1;
            }
            ops_sum += res.solver_ops as f64;
            us_sum += res.wall_us;
        }

        rows.push(Panel1CurveRow {
            k: 4,
            family: "mnt4_k4",
            target_bits: bits,
            p,
            r,
            trace,
            a: curve.a,
            b: curve.b,
            exact_k_verified: exact_k,
            non_degenerate: non_deg,
            order_r_in_gt: ord_ok,
            bilinearity_checked: n_bil,
            bilinearity_passed: bil_pass,
            mov_targets: n_mov,
            mov_verified: mov_ok,
            mov_solver: "bsgs_fp4",
            mean_mov_ops: ops_sum / n_mov as f64,
            mean_mov_wall_us: us_sum / n_mov as f64,
        });
    }

    // ---- k = 6: MNT6 ----
    for &bits in &seeds.k6_bits {
        let (p, r, trace, curve, g) = find_mnt6(bits, &mut rng_k6);
        let (exact_k, _) = verify_exact_embedding_degree(p, r, 6);
        let ctx = Fp6Ctx::new(p);
        let q_g2 = sample_g2_k6(&curve, &ctx, r, trace, &mut rng_k6);
        let base_e = tate_pairing_k6(&curve, &ctx, r, g, q_g2);
        let non_deg = base_e != ctx.one();
        let ord_ok = ctx.pow(base_e, u128::from(r)) == ctx.one();

        let mut bil_pass = 0usize;
        for _ in 0..n_bil {
            let a = rng_bil.gen_range(1, r);
            let b = rng_bil.gen_range(1, r);
            let ap = curve.mul(g, a);
            let bq = ec_fp6_mul(&ctx, curve.a, q_g2, b);
            let lhs = tate_pairing_k6(&curve, &ctx, r, ap, bq);
            let rhs = ctx.pow(base_e, u128::from(mul_mod(a, b, r)));
            if lhs == rhs {
                bil_pass += 1;
            }
        }

        let mut mov_ok = 0usize;
        let mut ops_sum = 0.0;
        let mut us_sum = 0.0;
        for _ in 0..n_mov {
            let k_secret = rng_mov.gen_range(2, r - 1);
            let q_tgt = curve.mul(g, k_secret);
            let h_mu = tate_pairing_k6(&curve, &ctx, r, q_tgt, q_g2);
            let res = solve_mov_k6_bsgs(&ctx, r, base_e, h_mu);
            let ec_ok = curve.mul(g, res.k_rec) == q_tgt;
            if res.verified_fpk && ec_ok {
                mov_ok += 1;
            }
            ops_sum += res.solver_ops as f64;
            us_sum += res.wall_us;
        }

        rows.push(Panel1CurveRow {
            k: 6,
            family: "mnt6_k6",
            target_bits: bits,
            p,
            r,
            trace,
            a: curve.a,
            b: curve.b,
            exact_k_verified: exact_k,
            non_degenerate: non_deg,
            order_r_in_gt: ord_ok,
            bilinearity_checked: n_bil,
            bilinearity_passed: bil_pass,
            mov_targets: n_mov,
            mov_verified: mov_ok,
            mov_solver: "bsgs_fp6",
            mean_mov_ops: ops_sum / n_mov as f64,
            mean_mov_wall_us: us_sum / n_mov as f64,
        });
    }

    let curves_total = rows.len();
    let curves_exact_k = rows.iter().filter(|r| r.exact_k_verified).count();
    let curves_non_degenerate = rows
        .iter()
        .filter(|r| r.non_degenerate && r.order_r_in_gt)
        .count();
    let bilinearity_total = rows.iter().map(|r| r.bilinearity_checked).sum();
    let bilinearity_passed = rows.iter().map(|r| r.bilinearity_passed).sum();
    let mov_total = rows.iter().map(|r| r.mov_targets).sum();
    let mov_verified = rows.iter().map(|r| r.mov_verified).sum();

    Panel1Output {
        rows,
        curves_total,
        curves_exact_k,
        curves_non_degenerate,
        bilinearity_total,
        bilinearity_passed,
        mov_total,
        mov_verified,
        k2_zi_ic_verified,
        k2_zi_ic_total,
    }
}

// ================================ Panel 2 ================================

#[derive(Clone, Debug)]
pub struct K12CurveRow {
    pub family: &'static str,
    pub target_bits: u32,
    pub u_param: i64,
    pub p: u64,
    pub r: u64,
    pub cofactor: u64,
    pub trace: i64,
    pub b_curve: u64,
    pub p_bits: u32,
    pub r_bits: u32,
    pub rho_val: f64,
    pub phi12_divides: bool,
    pub proper_divisor_hits: usize,
    pub exact_k12: bool,
    pub generator_verified: bool,
}

#[derive(Clone, Debug)]
pub struct CliffCell {
    pub log2_p: u32,
    pub k: u32,
    pub rho_bits: f64,
    pub extnfs_bits: f64,
    pub sextnfs_bits: f64,
    pub nfs_bits: f64,
    pub extnfs_beats_rho: bool,
    pub sextnfs_beats_rho: bool,
}

#[derive(Clone, Debug)]
pub struct CliffRow {
    pub log2_p: u32,
    pub rho_bits: f64,
    pub k_crit_extnfs: f64,
    pub k_crit_sextnfs: f64,
    pub k_crit_nfs: f64,
}

#[derive(Clone, Debug)]
pub struct NamedCurveCliff {
    pub name: &'static str,
    pub log2_p: f64,
    pub log2_r: f64,
    pub k_desc: &'static str,
    pub rho_bits: f64,
    pub extnfs_bits: f64,
    pub sextnfs_bits: f64,
    pub nfs_bits: f64,
    pub extnfs_beats_rho: bool,
    pub sextnfs_beats_rho: bool,
}

#[derive(Clone, Debug)]
pub struct Panel2Output {
    pub bn_rows: Vec<K12CurveRow>,
    pub bls12_rows: Vec<K12CurveRow>,
    pub bn_exact_k12: usize,
    pub bls12_exact_k12: usize,
    pub total_proper_divisor_checks: usize,
    pub total_proper_divisor_hits: usize,
    pub cliff_rows: Vec<CliffRow>,
    pub cliff_grid: Vec<CliffCell>,
    pub named_curves: Vec<NamedCurveCliff>,
    pub k_crit_256_extnfs: f64,
    pub k_crit_256_sextnfs: f64,
    pub k_crit_256_nfs: f64,
}

fn l_one_third_bits(log2_p: f64, k: f64, c: f64) -> f64 {
    let ln2 = std::f64::consts::LN_2;
    let ln_q = k * log2_p * ln2;
    (c / ln2) * ln_q.cbrt() * ln_q.ln().powf(2.0 / 3.0)
}

fn solve_k_crit(log2_p: f64, target_bits: f64, c: f64) -> f64 {
    let mut lo = 0.01f64;
    let mut hi = 10_000.0f64;
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if l_one_third_bits(log2_p, mid, c) < target_bits {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

fn find_j0_curve_for_order(p: u64, cofactor: u64, r: u64, rng: &mut SplitMix64) -> (u64, bool) {
    let order = u128::from(cofactor) * u128::from(r);
    for b in 1..200u64 {
        let Some(curve) = CurveFp::new(p, 0, b) else {
            continue;
        };
        let mut verified = true;
        let mut found_gen = false;
        for _ in 0..4 {
            let pt = curve.random_point(rng);
            if pt == PtFp::Inf {
                continue;
            }
            // Check [cofactor * r] pt == O
            let g = if cofactor == 1 {
                pt
            } else {
                curve.mul(pt, cofactor)
            };
            let full = curve.mul(g, r);
            if full != PtFp::Inf {
                verified = false;
                break;
            }
            if g != PtFp::Inf {
                found_gen = true;
            }
        }
        if verified && found_gen && order > 0 {
            return (b, true);
        }
    }
    panic!("failed to find j=0 twist for p={p}, r={r}");
}

fn eval_bn(u: i128) -> (i128, i128, i128) {
    let u2 = u * u;
    let u3 = u2 * u;
    let u4 = u2 * u2;
    let p = 36 * u4 + 36 * u3 + 24 * u2 + 6 * u + 1;
    let t = 6 * u2 + 1;
    let r = 36 * u4 + 36 * u3 + 18 * u2 + 6 * u + 1;
    (p, r, t)
}

fn find_bn_curve(bits: u32, used_u: &mut Vec<i64>, rng: &mut SplitMix64) -> K12CurveRow {
    let target_mid = 1.5 * ((1u64 << (bits - 1)) as f64);
    let u_center = (target_mid / 36.0).powf(0.25).round() as i64;
    let max_delta = (u_center / 2).max(200);
    for delta in 0..=max_delta {
        for mag in [u_center + delta, u_center - delta] {
            if mag < 1 {
                continue;
            }
            for sign in [1i64, -1i64] {
                let u = sign * mag;
                if used_u.contains(&u) {
                    continue;
                }
                let (p128, r128, t128) = eval_bn(i128::from(u));
                if !((1i128 << 19)..(1i128 << 61)).contains(&p128) || r128 <= 3 {
                    continue;
                }
                let p = p128 as u64;
                let r = r128 as u64;
                if is_prime_u64(p) && is_prime_u64(r) {
                    used_u.push(u);
                    let (exact_k12, prop_hits) = verify_exact_embedding_degree(p, r, 12);
                    let hits = prop_hits.iter().filter(|&&(_, h)| h).count();
                    let (b_curve, gen_ok) = find_j0_curve_for_order(p, 1, r, rng);
                    let p_bits = 64 - p.leading_zeros();
                    let r_bits = 64 - r.leading_zeros();
                    return K12CurveRow {
                        family: "BN",
                        target_bits: bits,
                        u_param: u,
                        p,
                        r,
                        cofactor: 1,
                        trace: t128 as i64,
                        b_curve,
                        p_bits,
                        r_bits,
                        rho_val: (p as f64).log2() / (r as f64).log2(),
                        phi12_divides: crate::arith::phi_k_mod(12, p, r) == 0,
                        proper_divisor_hits: hits,
                        exact_k12,
                        generator_verified: gen_ok,
                    };
                }
            }
        }
    }
    panic!("no BN(u) curve found near {bits}-bit range");
}

fn find_bls12_curve(bits: u32, used_u: &mut Vec<i64>, rng: &mut SplitMix64) -> K12CurveRow {
    let target_mid = 1.5 * ((1u64 << (bits - 1)) as f64);
    let u_center = (3.0 * target_mid).powf(1.0 / 6.0).round() as i64;
    let v_center = (u_center / 3).max(2);
    let max_delta = (v_center / 2).max(200);
    for delta in 0..=max_delta {
        for mag in [v_center + delta, v_center - delta] {
            if mag < 1 {
                continue;
            }
            for sign in [1i64, -1i64] {
                let v = sign * mag;
                let u = 3 * v + 1;
                if used_u.contains(&u) {
                    continue;
                }
                let u128 = i128::from(u);
                let r128 = u128.pow(4) - u128 * u128 + 1;
                let h128 = 3 * i128::from(v) * i128::from(v);
                let p128 = h128 * r128 + u128;
                if !((1i128 << 19)..(1i128 << 61)).contains(&p128) || r128 <= 3 {
                    continue;
                }
                let p = p128 as u64;
                let r = r128 as u64;
                let h = h128 as u64;
                if is_prime_u64(p) && is_prime_u64(r) {
                    used_u.push(u);
                    let (exact_k12, prop_hits) = verify_exact_embedding_degree(p, r, 12);
                    let hits = prop_hits.iter().filter(|&&(_, h)| h).count();
                    let (b_curve, gen_ok) = find_j0_curve_for_order(p, h, r, rng);
                    let p_bits = 64 - p.leading_zeros();
                    let r_bits = 64 - r.leading_zeros();
                    return K12CurveRow {
                        family: "BLS12",
                        target_bits: bits,
                        u_param: u,
                        p,
                        r,
                        cofactor: h,
                        trace: u + 1,
                        b_curve,
                        p_bits,
                        r_bits,
                        rho_val: (p as f64).log2() / (r as f64).log2(),
                        phi12_divides: crate::arith::phi_k_mod(12, p, r) == 0,
                        proper_divisor_hits: hits,
                        exact_k12,
                        generator_verified: gen_ok,
                    };
                }
            }
        }
    }
    panic!("no BLS12(u) curve found near {bits}-bit range");
}

pub fn run_panel2(seeds: &SeedsManifest) -> Panel2Output {
    let mut rng_bn = SplitMix64::new(seeds.stream("panel2_bn_curves"));
    let mut rng_bls = SplitMix64::new(seeds.stream("panel2_bls12_curves"));
    let mut used_bn = Vec::new();
    let mut used_bls = Vec::new();

    let bn_rows: Vec<K12CurveRow> = seeds
        .bn_bits
        .iter()
        .map(|&b| find_bn_curve(b, &mut used_bn, &mut rng_bn))
        .collect();
    let bls12_rows: Vec<K12CurveRow> = seeds
        .bls12_bits
        .iter()
        .map(|&b| find_bls12_curve(b, &mut used_bls, &mut rng_bls))
        .collect();

    let bn_exact_k12 = bn_rows
        .iter()
        .filter(|r| r.exact_k12 && r.generator_verified)
        .count();
    let bls12_exact_k12 = bls12_rows
        .iter()
        .filter(|r| r.exact_k12 && r.generator_verified)
        .count();
    let total_proper_divisor_checks = (bn_rows.len() + bls12_rows.len()) * 5;
    let total_proper_divisor_hits: usize = bn_rows
        .iter()
        .chain(bls12_rows.iter())
        .map(|r| r.proper_divisor_hits)
        .sum();

    let c_extnfs = (48.0f64 / 9.0).cbrt();
    let c_sextnfs = (32.0f64 / 9.0).cbrt();
    let c_nfs = (64.0f64 / 9.0).cbrt();

    let mut cliff_rows = Vec::new();
    let mut cliff_grid = Vec::new();
    for &b in &seeds.cliff_log2p_grid {
        let bf = f64::from(b);
        let rho = 0.5 * bf;
        cliff_rows.push(CliffRow {
            log2_p: b,
            rho_bits: rho,
            k_crit_extnfs: solve_k_crit(bf, rho, c_extnfs),
            k_crit_sextnfs: solve_k_crit(bf, rho, c_sextnfs),
            k_crit_nfs: solve_k_crit(bf, rho, c_nfs),
        });
        for &k in &seeds.cliff_k_grid {
            let kf = f64::from(k);
            let ex = l_one_third_bits(bf, kf, c_extnfs);
            let sex = l_one_third_bits(bf, kf, c_sextnfs);
            let nfs = l_one_third_bits(bf, kf, c_nfs);
            cliff_grid.push(CliffCell {
                log2_p: b,
                k,
                rho_bits: rho,
                extnfs_bits: ex,
                sextnfs_bits: sex,
                nfs_bits: nfs,
                extnfs_beats_rho: ex < rho,
                sextnfs_beats_rho: sex < rho,
            });
        }
    }

    let k_crit_256_extnfs = solve_k_crit(256.0, 128.0, c_extnfs);
    let k_crit_256_sextnfs = solve_k_crit(256.0, 128.0, c_sextnfs);
    let k_crit_256_nfs = solve_k_crit(256.0, 128.0, c_nfs);

    let named_curves = vec![
        {
            let ex = l_one_third_bits(254.0, 12.0, c_extnfs);
            let sex = l_one_third_bits(254.0, 12.0, c_sextnfs);
            let nfs = l_one_third_bits(254.0, 12.0, c_nfs);
            NamedCurveCliff {
                name: "BN254 (k=12, rho=1.00)",
                log2_p: 254.0,
                log2_r: 254.0,
                k_desc: "12",
                rho_bits: 127.0,
                extnfs_bits: ex,
                sextnfs_bits: sex,
                nfs_bits: nfs,
                extnfs_beats_rho: ex < 127.0,
                sextnfs_beats_rho: sex < 127.0,
            }
        },
        {
            let ex = l_one_third_bits(381.0, 12.0, c_extnfs);
            let sex = l_one_third_bits(381.0, 12.0, c_sextnfs);
            let nfs = l_one_third_bits(381.0, 12.0, c_nfs);
            NamedCurveCliff {
                name: "BLS12-381 (k=12, rho=1.49)",
                log2_p: 381.0,
                log2_r: 255.0,
                k_desc: "12",
                rho_bits: 127.5,
                extnfs_bits: ex,
                sextnfs_bits: sex,
                nfs_bits: nfs,
                extnfs_beats_rho: ex < 127.5,
                sextnfs_beats_rho: sex < 127.5,
            }
        },
        {
            let ex = l_one_third_bits(256.0, 24.0, c_extnfs);
            let sex = l_one_third_bits(256.0, 24.0, c_sextnfs);
            let nfs = l_one_third_bits(256.0, 24.0, c_nfs);
            NamedCurveCliff {
                name: "BLS24-256 (k=24, rho=1.00)",
                log2_p: 256.0,
                log2_r: 256.0,
                k_desc: "24",
                rho_bits: 128.0,
                extnfs_bits: ex,
                sextnfs_bits: sex,
                nfs_bits: nfs,
                extnfs_beats_rho: ex < 128.0,
                sextnfs_beats_rho: sex < 128.0,
            }
        },
        {
            // Generic 256-bit curve: k ~ 2^255 => ln(p^k) = 2^255 * 256 * ln 2 ~ 10^79
            // log2(L_Q[1/3]) ~ 10^27 bits!
            let ln_q = 256.0 * std::f64::consts::LN_2 * (2.0f64).powi(255);
            let ln2 = std::f64::consts::LN_2;
            let ex = (c_extnfs / ln2) * ln_q.cbrt() * ln_q.ln().powf(2.0 / 3.0);
            let sex = (c_sextnfs / ln2) * ln_q.cbrt() * ln_q.ln().powf(2.0 / 3.0);
            let nfs = (c_nfs / ln2) * ln_q.cbrt() * ln_q.ln().powf(2.0 / 3.0);
            NamedCurveCliff {
                name: "Generic 256b E(F_p) (secp256k1/P-256)",
                log2_p: 256.0,
                log2_r: 256.0,
                k_desc: "~2^255",
                rho_bits: 128.0,
                extnfs_bits: ex,
                sextnfs_bits: sex,
                nfs_bits: nfs,
                extnfs_beats_rho: false,
                sextnfs_beats_rho: false,
            }
        },
    ];

    Panel2Output {
        bn_rows,
        bls12_rows,
        bn_exact_k12,
        bls12_exact_k12,
        total_proper_divisor_checks,
        total_proper_divisor_hits,
        cliff_rows,
        cliff_grid,
        named_curves,
        k_crit_256_extnfs,
        k_crit_256_sextnfs,
        k_crit_256_nfs,
    }
}

// ================================ Panel 3 ================================

#[derive(Clone, Debug)]
pub struct Panel3BitRow {
    pub bits: u32,
    pub curves: usize,
    pub hits_k_le_12: usize,
    pub hits_k_le_24: usize,
    pub min_k: u64,
    pub median_k: u64,
    pub max_k: u64,
    pub median_k_over_nm1: f64,
    pub rho_targets: usize,
    pub rho_verified: usize,
    pub rho_mean_gops: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_s: f64,
    pub rho_mean_wall_us: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Output {
    pub bit_rows: Vec<Panel3BitRow>,
    pub curves_total: usize,
    pub hits_k_le_12: usize,
    pub curves_ge_18b: usize,
    pub hits_k_le_24_ge_18b: usize,
    pub hits_k_le_24_all: usize,
    pub min_k_overall: u64,
    pub max_k_overall: u64,
    pub median_k_over_nm1: f64,
    pub mean_k_over_nm1: f64,
    pub ols_log2k_vs_log2n: OlsFit,
    pub rho_total: usize,
    pub rho_verified: usize,
    pub rho_ols_gops: OlsFit,
    pub rho_ols_ops30: OlsFit,
    pub rho_mean_s: f64,
    pub rho_walk_ram_bytes: usize,
    pub rho_total_restarts: u32,
    pub scatter_log2_n: Vec<f64>,
    pub scatter_log2_k: Vec<f64>,
}

pub fn run_panel3(seeds: &SeedsManifest) -> Panel3Output {
    let mut rng_curves = SplitMix64::new(seeds.stream("panel3_cold_curves"));
    let mut rng_targets = SplitMix64::new(seeds.stream("panel3_rho_targets"));
    let mut rng_rho = SplitMix64::new(seeds.stream("panel3_rho_solver"));

    let mut bit_rows = Vec::new();
    let mut all_ratios = Vec::new();
    let mut all_log2_n = Vec::new();
    let mut all_log2_k = Vec::new();
    let mut rho_log2_n = Vec::new();
    let mut rho_log2_gops = Vec::new();
    let mut rho_log2_ops30 = Vec::new();
    let mut all_rho_s = Vec::new();

    let mut curves_total = 0usize;
    let mut hits_k_le_12 = 0usize;
    let mut curves_ge_18b = 0usize;
    let mut hits_k_le_24_ge_18b = 0usize;
    let mut hits_k_le_24_all = 0usize;
    let mut min_k_overall = u64::MAX;
    let mut max_k_overall = 0u64;
    let mut rho_total = 0usize;
    let mut rho_verified = 0usize;
    let mut rho_walk_ram_bytes = 0usize;
    let mut rho_total_restarts = 0u32;

    for &bits in &seeds.p3_bits {
        let mut ks = Vec::with_capacity(seeds.p3_curves_per_bit);
        let mut ratios = Vec::with_capacity(seeds.p3_curves_per_bit);
        let mut b_le12 = 0usize;
        let mut b_le24 = 0usize;
        let mut b_rho_ver = 0usize;
        let mut b_gops = 0.0;
        let mut b_ops30 = 0.0;
        let mut b_s = 0.0;
        let mut b_us = 0.0;

        for idx in 0..seeds.p3_curves_per_bit {
            let (curve, n, g) = gen_cold_prime_order_curve(bits, &mut rng_curves);
            let k = ord_mod_prime(curve.p, n);
            let ratio = (k as f64) / ((n - 1) as f64);
            ks.push(k);
            ratios.push(ratio);
            all_ratios.push(ratio);
            all_log2_n.push((n as f64).log2());
            all_log2_k.push((k as f64).log2());

            curves_total += 1;
            if k <= 12 {
                b_le12 += 1;
                hits_k_le_12 += 1;
            }
            if k <= 24 {
                b_le24 += 1;
                hits_k_le_24_all += 1;
            }
            if bits >= 18 {
                curves_ge_18b += 1;
                if k <= 24 {
                    hits_k_le_24_ge_18b += 1;
                }
            }
            if k < min_k_overall {
                min_k_overall = k;
            }
            if k > max_k_overall {
                max_k_overall = k;
            }

            if idx < seeds.p3_rho_targets_per_bit {
                let k_secret = rng_targets.gen_range(2, n - 1);
                let q = curve.mul(g, k_secret);
                let res = pollard_rho_w16(
                    &curve,
                    n,
                    g,
                    q,
                    seeds.p3_rho_walk_width,
                    seeds.p3_rho_table_size,
                    &mut rng_rho,
                );
                rho_total += 1;
                if res.verified {
                    b_rho_ver += 1;
                    rho_verified += 1;
                }
                rho_walk_ram_bytes = res.walk_ram_bytes;
                rho_total_restarts += res.restarts;
                let s_val = (res.group_ops as f64) / (n as f64).sqrt();
                b_gops += res.group_ops as f64;
                b_ops30 += res.ops30 as f64;
                b_s += s_val;
                b_us += res.wall_us;
                all_rho_s.push(s_val);
                rho_log2_n.push((n as f64).log2());
                rho_log2_gops.push((res.group_ops as f64).log2());
                rho_log2_ops30.push((res.ops30 as f64).log2());
            }
        }

        ks.sort_unstable();
        let nt = seeds.p3_rho_targets_per_bit as f64;
        bit_rows.push(Panel3BitRow {
            bits,
            curves: seeds.p3_curves_per_bit,
            hits_k_le_12: b_le12,
            hits_k_le_24: b_le24,
            min_k: ks[0],
            median_k: ks[ks.len() / 2],
            max_k: *ks.last().unwrap(),
            median_k_over_nm1: median_f64(&ratios),
            rho_targets: seeds.p3_rho_targets_per_bit,
            rho_verified: b_rho_ver,
            rho_mean_gops: b_gops / nt,
            rho_mean_ops30: b_ops30 / nt,
            rho_mean_s: b_s / nt,
            rho_mean_wall_us: b_us / nt,
        });
    }

    let ols_log2k_vs_log2n = ols_fit(&all_log2_n, &all_log2_k);
    let rho_ols_gops = ols_fit(&rho_log2_n, &rho_log2_gops);
    let rho_ols_ops30 = ols_fit(&rho_log2_n, &rho_log2_ops30);
    let rho_mean_s = all_rho_s.iter().sum::<f64>() / all_rho_s.len() as f64;
    let median_k_over_nm1 = median_f64(&all_ratios);
    let mean_k_over_nm1 = all_ratios.iter().sum::<f64>() / all_ratios.len() as f64;

    Panel3Output {
        bit_rows,
        curves_total,
        hits_k_le_12,
        curves_ge_18b,
        hits_k_le_24_ge_18b,
        hits_k_le_24_all,
        min_k_overall,
        max_k_overall,
        median_k_over_nm1,
        mean_k_over_nm1,
        ols_log2k_vs_log2n,
        rho_total,
        rho_verified,
        rho_ols_gops,
        rho_ols_ops30,
        rho_mean_s,
        rho_walk_ram_bytes,
        rho_total_restarts,
        scatter_log2_n: all_log2_n,
        scatter_log2_k: all_log2_k,
    }
}

pub struct FullRunOutput {
    pub wall_s: f64,
    pub panel1: Panel1Output,
    pub panel2: Panel2Output,
    pub panel3: Panel3Output,
}

pub fn run_all_panels(seeds: &SeedsManifest) -> FullRunOutput {
    let t0 = Instant::now();
    let panel1 = run_panel1(seeds);
    let panel2 = run_panel2(seeds);
    let panel3 = run_panel3(seeds);
    FullRunOutput {
        wall_s: t0.elapsed().as_secs_f64(),
        panel1,
        panel2,
        panel3,
    }
}
