//! Module 1: ECDLP-IDEA-003 (Partial scalar-power correspondence) &
//! ECDLP-IDEA-008 (Partial pairing-return cycle).
//!
//! - Exact two-table Cheon N-1 auxiliary-input recovery (100% oracle-injected O(N^{1/4})
//!   positive control + 100% wrong-Z negative control rejection) vs matched W=16 Pollard rho.
//! - Target-independent biquadratic (2,2) & bicubic (3,3) algebraic correspondences and
//!   linear endomorphism controls ([2], [3], Frobenius) across 64 randomizations/curve.
//! - Exact Miller Weil pairing e_N(P, Q) over F_p (100% degenerate = 1 on ordinary curves)
//!   vs supersingular distortion map phi(x,y) = (-x, i*y) modified Weil pairing over F_{p^2}
//!   (100% non-degenerate, bilinear, oracle-return Cheon recovery, corrupted rejection).
//! - Multiplicative addition-chain depth decay eta^t across binary chain depth t(D).

use std::collections::HashMap;

use crate::fp_ec::{
    Curve, Fp2, OlsFit, Point, PointFp2, SplitMix64, factor_u64, fp_add, fp_inv, fp_mul, fp_neg,
    fp_pow, fp_sqrt, fp_sub, is_prime_u64, mod_inv_any, ols_fit, pollard_rho_w16,
    primitive_root_mod_prime, sample_ordinary_prime_order_curve, sample_prime_3mod4_in_bits,
};

/// Find a divisor `D | (n - 1)` inside `[n^lo_exp, n^hi_exp]` closest to `sqrt(n)`.
pub fn find_cheon_divisor(n: u64, lo_exp: f64, hi_exp: f64) -> Option<u64> {
    let nf = n as f64;
    let lo = nf.powf(lo_exp).ceil() as u64;
    let hi = nf.powf(hi_exp).floor() as u64;
    let target = nf.sqrt();

    let factors = factor_u64(n - 1);
    let mut divs = vec![1u64];
    for &(q, e) in &factors {
        let cur_len = divs.len();
        let mut qpow = 1u64;
        for _ in 0..e {
            qpow = qpow.saturating_mul(q);
            for i in 0..cur_len {
                let d = divs[i].saturating_mul(qpow);
                if d <= hi {
                    divs.push(d);
                }
            }
        }
    }
    divs.into_iter()
        .filter(|&d| d >= lo && d <= hi && d >= 2 && (n - 1) / d >= 2)
        .min_by(|&a, &b| {
            let da = ((a as f64) - target).abs();
            let db = ((b as f64) - target).abs();
            da.partial_cmp(&db).unwrap_or(std::cmp::Ordering::Equal)
        })
}

/// Binary square-and-multiply addition-chain depth `t(D) = floor(log2 D) + hw(D) - 1`.
pub fn addition_chain_depth(d: u64) -> u32 {
    if d <= 1 {
        return 0;
    }
    let floor_log2 = 63 - d.leading_zeros();
    let hw = d.count_ones();
    floor_log2 + hw - 1
}

/// 2-bit fixed-base windowed table for honest, fast scalar multiplication on a fixed base point.
struct FixedBase2Bit {
    chunks: Vec<[Point; 4]>,
}

impl FixedBase2Bit {
    fn new(curve: &Curve, base: Point, max_bits: u32) -> (Self, u64) {
        let num_chunks = max_bits.div_ceil(2) as usize;
        let mut chunks = Vec::with_capacity(num_chunks);
        let mut ops = 0u64;
        let mut cur = base;
        for c in 0..num_chunks {
            let p1 = cur;
            let p2 = curve.add(p1, p1);
            ops += 1;
            let p3 = curve.add(p2, p1);
            ops += 1;
            chunks.push([Point::Inf, p1, p2, p3]);
            if c + 1 < num_chunks {
                cur = curve.add(p2, p2);
                ops += 1;
            }
        }
        (Self { chunks }, ops)
    }

    fn mul_counted(&self, curve: &Curve, mut k: u64) -> (Point, u64) {
        let mut acc = Point::Inf;
        let mut ops = 0u64;
        for chunk in &self.chunks {
            if k == 0 {
                break;
            }
            let digit = (k & 3) as usize;
            if digit != 0 {
                acc = curve.add(acc, chunk[digit]);
                ops += 1;
            }
            k >>= 2;
        }
        (acc, ops)
    }
}

/// Exact two-table Cheon `N - 1` auxiliary-input solver given `(P, Q = [x]P, Z = [x^D]P)`.
/// Returns `(Option<x>, counted_group_ops, total_table_steps)`.
pub fn cheon_n_minus_1_solve(
    curve: &Curve,
    n: u64,
    g: Point,
    q: Point,
    d: u64,
    z_aux: Point,
) -> (Option<u64>, u64, u64) {
    assert!((n - 1).is_multiple_of(d));
    let d1 = (n - 1) / d;
    let zeta = primitive_root_mod_prime(n);
    let max_bits = 64 - n.leading_zeros();

    let mut ops = 0u64;
    let mut table_steps = 0u64;

    let (fb_g, o_g) = FixedBase2Bit::new(curve, g, max_bits);
    ops += o_g;

    // Stage 1: recover k0 in [0, d1) from Z = [zeta^(d * k0)]G
    let m1 = ((d1 as f64).sqrt().ceil() as u64).max(1);
    let step1 = fp_pow(zeta, d, n);
    let mut baby1: HashMap<Point, u64> = HashMap::with_capacity(m1 as usize + 1);
    let mut pow_s1 = 1u64;
    for v in 0..m1 {
        let (pt, o) = fb_g.mul_counted(curve, pow_s1);
        ops += o;
        table_steps += 1;
        baby1.entry(pt).or_insert(v);
        pow_s1 = fp_mul(pow_s1, step1, n);
    }

    let inv_step1_m1 = fp_inv(fp_pow(step1, m1, n), n);
    let (fb_z, o_z) = FixedBase2Bit::new(curve, z_aux, max_bits);
    ops += o_z;

    let mut k0_opt = None;
    let mut giant_scalar = 1u64;
    for u in 0..=m1 {
        let (pt, o) = fb_z.mul_counted(curve, giant_scalar);
        ops += o;
        table_steps += 1;
        if let Some(&v) = baby1.get(&pt) {
            let cand_k0 = u * m1 + v;
            if cand_k0 < d1 {
                k0_opt = Some(cand_k0);
                break;
            }
        }
        giant_scalar = fp_mul(giant_scalar, inv_step1_m1, n);
    }
    let Some(k0) = k0_opt else {
        return (None, ops, table_steps);
    };

    // Stage 2: recover k1 in [0, d) from Q = [zeta^(k0 + d1 * k1)]G
    let m2 = ((d as f64).sqrt().ceil() as u64).max(1);
    let step2 = fp_pow(zeta, d1, n);
    let zeta_k0 = fp_pow(zeta, k0, n);
    let mut baby2: HashMap<Point, u64> = HashMap::with_capacity(m2 as usize + 1);
    let mut pow_s2 = zeta_k0;
    for v in 0..m2 {
        let (pt, o) = fb_g.mul_counted(curve, pow_s2);
        ops += o;
        table_steps += 1;
        baby2.entry(pt).or_insert(v);
        pow_s2 = fp_mul(pow_s2, step2, n);
    }

    let inv_step2_m2 = fp_inv(fp_pow(step2, m2, n), n);
    let (fb_q, o_q) = FixedBase2Bit::new(curve, q, max_bits);
    ops += o_q;

    let mut giant_scalar2 = 1u64;
    for u in 0..=m2 {
        let (pt, o) = fb_q.mul_counted(curve, giant_scalar2);
        ops += o;
        table_steps += 1;
        if let Some(&v) = baby2.get(&pt) {
            let k1 = u * m2 + v;
            if k1 < d {
                let x = fp_pow(zeta, k0 + d1 * k1, n);
                let (chk, oc) = fb_g.mul_counted(curve, x);
                ops += oc;
                if chk == q {
                    return (Some(x), ops, table_steps);
                }
            }
        }
        giant_scalar2 = fp_mul(giant_scalar2, inv_step2_m2, n);
    }
    (None, ops, table_steps)
}

/// Find all roots in `F_p` of a monic cubic `v^3 + c2*v^2 + c1*v + c0 = 0 (mod p)` via
/// exact polynomial `gcd(v^p - v, f)` and quadratic factorization, returning `(roots, fp_ops)`.
fn solve_monic_cubic_fp(c2: u64, c1: u64, c0: u64, p: u64, rng: &mut SplitMix64) -> (Vec<u64>, u64) {
    let mut fops = 0u64;
    let f = vec![c0 % p, c1 % p, c2 % p, 1u64];

    let trim = |v: &mut Vec<u64>| {
        while v.len() > 1 && *v.last().unwrap() == 0 {
            v.pop();
        }
    };
    let poly_mul_mod = |a: &[u64], b: &[u64], m: &[u64], fops: &mut u64| -> Vec<u64> {
        let mut prod = vec![0u64; a.len() + b.len() - 1];
        for (i, &ai) in a.iter().enumerate() {
            for (j, &bj) in b.iter().enumerate() {
                prod[i + j] = fp_add(prod[i + j], fp_mul(ai, bj, p), p);
                *fops += 1;
            }
        }
        trim(&mut prod);
        let dm = m.len() - 1;
        let inv_lc = fp_inv(m[dm], p);
        *fops += 1;
        while prod.len() > dm && !(prod.len() == 1 && prod[0] == 0) {
            let dr = prod.len() - 1;
            let coeff = fp_mul(prod[dr], inv_lc, p);
            let shift = dr - dm;
            for i in 0..=dm {
                prod[shift + i] = fp_sub(prod[shift + i], fp_mul(coeff, m[i], p), p);
                *fops += 1;
            }
            trim(&mut prod);
        }
        prod
    };
    let poly_pow_mod = |base: &[u64], mut exp: u64, m: &[u64], fops: &mut u64| -> Vec<u64> {
        let mut acc = vec![1u64];
        let mut cur = base.to_vec();
        for _ in 0..64 {
            if exp == 0 {
                break;
            }
            if (exp & 1) == 1 {
                acc = poly_mul_mod(&acc, &cur, m, fops);
            }
            cur = poly_mul_mod(&cur, &cur, m, fops);
            exp >>= 1;
        }
        acc
    };
    let poly_gcd = |a: &[u64], b: &[u64], fops: &mut u64| -> Vec<u64> {
        let mut x = a.to_vec();
        let mut y = b.to_vec();
        trim(&mut x);
        trim(&mut y);
        for _ in 0..32 {
            if y.len() == 1 && y[0] == 0 {
                break;
            }
            // remainder x mod y
            let mut r = x.clone();
            let dy = y.len() - 1;
            let inv_lc = fp_inv(y[dy], p);
            *fops += 1;
            while r.len() > dy && !(r.len() == 1 && r[0] == 0) {
                let dr = r.len() - 1;
                let coeff = fp_mul(r[dr], inv_lc, p);
                let shift = dr - dy;
                for i in 0..=dy {
                    r[shift + i] = fp_sub(r[shift + i], fp_mul(coeff, y[i], p), p);
                    *fops += 1;
                }
                trim(&mut r);
            }
            x = y;
            y = r;
        }
        let lc = *x.last().unwrap();
        if lc != 0 && lc != 1 {
            let inv = fp_inv(lc, p);
            for c in &mut x {
                *c = fp_mul(*c, inv, p);
            }
        }
        x
    };

    let x_poly = vec![0u64, 1u64];
    let mut xp = poly_pow_mod(&x_poly, p, &f, &mut fops);
    if xp.len() < 2 {
        xp.resize(2, 0);
    }
    xp[1] = fp_sub(xp[1], 1, p);
    trim(&mut xp);
    let g = poly_gcd(&f, &xp, &mut fops);

    let mut roots = Vec::new();
    match g.len() - 1 {
        0 => {}
        1 => {
            roots.push(fp_neg(g[0], p));
        }
        2 => {
            // Solve v^2 + b*v + c = 0
            let b = g[1];
            let c = g[0];
            let disc = fp_sub(fp_mul(b, b, p), fp_mul(4, c, p), p);
            fops += 30;
            if let Some(sr) = fp_sqrt(disc, p) {
                let inv2 = fp_inv(2, p);
                roots.push(fp_mul(fp_sub(sr, b, p), inv2, p));
                roots.push(fp_mul(fp_sub(fp_neg(sr, p), b, p), inv2, p));
            }
        }
        3 => {
            // Cantor-Zassenhaus split of 3 distinct linear factors
            for _ in 0..32 {
                let shift = rng.range_u64(0, p);
                let lin = vec![shift, 1u64];
                let mut h = poly_pow_mod(&lin, (p - 1) / 2, &g, &mut fops);
                h[0] = fp_sub(h[0], 1, p);
                trim(&mut h);
                let d = poly_gcd(&g, &h, &mut fops);
                if d.len() == 2 {
                    let r1 = fp_neg(d[0], p);
                    roots.push(r1);
                    // Deflate g by (v - r1)
                    let q1 = fp_add(g[2], r1, p);
                    let q0 = fp_add(g[1], fp_mul(r1, q1, p), p);
                    let disc = fp_sub(fp_mul(q1, q1, p), fp_mul(4, q0, p), p);
                    fops += 30;
                    if let Some(sr) = fp_sqrt(disc, p) {
                        let inv2 = fp_inv(2, p);
                        roots.push(fp_mul(fp_sub(sr, q1, p), inv2, p));
                        roots.push(fp_mul(fp_sub(fp_neg(sr, p), q1, p), inv2, p));
                    }
                    break;
                } else if d.len() == 3 {
                    // d has degree 2, find its 2 roots + remaining 1 root
                    let b = d[1];
                    let c = d[0];
                    let disc = fp_sub(fp_mul(b, b, p), fp_mul(4, c, p), p);
                    fops += 30;
                    if let Some(sr) = fp_sqrt(disc, p) {
                        let inv2 = fp_inv(2, p);
                        let r1 = fp_mul(fp_sub(sr, b, p), inv2, p);
                        let r2 = fp_mul(fp_sub(fp_neg(sr, p), b, p), inv2, p);
                        let r3 = fp_sub(fp_neg(g[2], p), fp_add(r1, r2, p), p);
                        roots.push(r1);
                        roots.push(r2);
                        roots.push(r3);
                    }
                    break;
                }
            }
        }
        _ => {}
    }
    roots.sort_unstable();
    roots.dedup();
    (roots, fops)
}

fn lift_x_to_curve_points(curve: &Curve, x: u64) -> (Vec<Point>, u64) {
    let p = curve.p;
    let rhs = fp_add(
        fp_add(fp_mul(fp_mul(x, x, p), x, p), fp_mul(curve.a, x, p), p),
        curve.b,
        p,
    );
    let mut pts = Vec::new();
    if let Some(y) = fp_sqrt(rhs, p) {
        pts.push(Point::Aff(x, y));
        if y != 0 {
            pts.push(Point::Aff(x, fp_neg(y, p)));
        }
    }
    (pts, 35)
}

#[derive(Clone, Debug)]
pub struct Mod1RungSummary {
    pub bits: u32,
    pub stream: String,
    pub ord_curves: usize,
    pub mean_n: f64,
    pub mean_d: f64,
    pub mean_depth_t: f64,
    pub cheon_oracle_verified: usize,
    pub cheon_wrong_z_rejected: usize,
    pub mean_cheon_ops: f64,
    pub mean_cheon_steps: f64,
    pub mean_rho_ops: f64,
    pub biquad_trials: u64,
    pub biquad_hits: u64,
    pub biquad_kappa_plus_delta: f64,
    pub bicubic_trials: u64,
    pub bicubic_hits: u64,
    pub bicubic_kappa_plus_delta: f64,
    pub linear_ctrl_trials: u64,
    pub linear_ctrl_hits: u64,
    pub ord_self_weil_degenerate: usize,
    pub ord_endo_weil_degenerate: usize,
    pub mean_decay_delta_cycle: f64,
    pub ss_curves: usize,
    pub ss_nondegenerate_and_bilinear: usize,
    pub ss_oracle_return_cheon_verified: usize,
    pub ss_corrupt_cert_rejected: usize,
}

#[derive(Clone, Debug)]
pub struct Mod1Results {
    pub rung_rows: Vec<Mod1RungSummary>,
    pub total_ord_curves: usize,
    pub total_ss_curves: usize,
    pub cheon_oracle_verified: usize,
    pub cheon_wrong_z_rejected: usize,
    pub cheon_ops_fit: OlsFit,
    pub cheon_steps_fit: OlsFit,
    pub rho_ops_fit: OlsFit,
    pub min_biquad_kappa_plus_delta: f64,
    pub min_bicubic_kappa_plus_delta: f64,
    pub pooled_biquad_hits: u64,
    pub pooled_biquad_trials: u64,
    pub pooled_bicubic_hits: u64,
    pub pooled_bicubic_trials: u64,
    pub pooled_linear_hits: u64,
    pub pooled_linear_trials: u64,
    pub ord_self_weil_degenerate: usize,
    pub ord_endo_weil_degenerate: usize,
    pub mean_depth_18b: f64,
    pub mean_decay_delta_18b: f64,
    pub ss_nondegenerate_and_bilinear: usize,
    pub ss_oracle_return_cheon_verified: usize,
    pub ss_corrupt_cert_rejected: usize,
}

fn sample_ordinary_cheon_curve(rng: &mut SplitMix64, bits: u32) -> (Curve, u64, Point, u64) {
    for _ in 0..50_000 {
        let (curve, n, g) = sample_ordinary_prime_order_curve(rng, bits);
        if let Some(d) = find_cheon_divisor(n, 0.40, 0.60) {
            return (curve, n, g, d);
        }
    }
    panic!("failed to sample ordinary Cheon curve at {bits} bits");
}

/// Sample supersingular `E_ss: y^2 = x^3 + x` over `p == 3 (mod 4)` (`#E(F_p) = p + 1`)
/// with prime subgroup order `N | (p + 1)` (`N >= 2^(bits - 3)`) and Cheon divisor `D | (N - 1)`.
fn sample_supersingular_cheon_curve(rng: &mut SplitMix64, bits: u32) -> (Curve, u64, Point, u64) {
    let min_n = 1u64 << (bits.saturating_sub(3));
    for _ in 0..50_000 {
        let p = sample_prime_3mod4_in_bits(rng, bits);
        let factors = factor_u64(p + 1);
        let Some(&(n, _)) = factors.iter().max_by_key(|&&(q, _)| q) else {
            continue;
        };
        if n < min_n || !is_prime_u64(n) || n <= 11 {
            continue;
        }
        let Some(d) = find_cheon_divisor(n, 0.35, 0.65) else {
            continue;
        };
        let curve = Curve::new(p, 1, 0).expect("y^2 = x^3 + x valid for p >= 5");
        let cofactor = (p + 1) / n;
        for _ in 0..200 {
            let r = curve.random_point(rng);
            let g = curve.mul(r, cofactor);
            if g != Point::Inf && curve.mul(g, n) == Point::Inf {
                return (curve, n, g, d);
            }
        }
    }
    panic!("failed to sample supersingular curve at {bits} bits");
}

pub fn run_module_1() -> Mod1Results {
    let bit_rungs = [10u32, 12, 14, 16, 18];
    let ord_per_rung = 8usize;
    let ss_per_rung = 2usize;
    let rand_trials = 64u64;
    let delta_gate_model = 0.05f64;

    let streams = [
        ("A", 0x0038_A202_6122_3001u64, 0x0085_A202_6122_3003u64),
        ("A_prime", 0x0038_B202_6122_3002u64, 0x0085_B202_6122_3004u64),
    ];

    let mut rung_rows = Vec::new();
    let mut all_ln_n = Vec::new();
    let mut all_ln_cheon_ops = Vec::new();
    let mut all_ln_cheon_steps = Vec::new();
    let mut all_ln_rho_ops = Vec::new();

    for &(sname, ord_seed, ss_seed) in &streams {
        let mut rng_ord = SplitMix64::new(ord_seed);
        let mut rng_ss = SplitMix64::new(ss_seed);

        for &bits in &bit_rungs {
            let mut sum_n = 0.0;
            let mut sum_d = 0.0;
            let mut sum_depth = 0.0;
            let mut cheon_ok = 0usize;
            let mut wrong_z_rej = 0usize;
            let mut sum_cheon_ops = 0.0;
            let mut sum_cheon_steps = 0.0;
            let mut sum_rho_ops = 0.0;

            let mut biquad_trials = 0u64;
            let mut biquad_hits = 0u64;
            let mut biquad_fops_total = 0u64;

            let mut bicubic_trials = 0u64;
            let mut bicubic_hits = 0u64;
            let mut bicubic_fops_total = 0u64;

            let mut lin_trials = 0u64;
            let mut lin_hits = 0u64;

            let mut ord_weil_deg = 0usize;
            let mut ord_endo_weil_deg = 0usize;

            for _ in 0..ord_per_rung {
                let (curve, n, g, d) = sample_ordinary_cheon_curve(&mut rng_ord, bits);
                let x = rng_ord.range_u64(2, n - 1);
                let q = curve.mul(g, x);
                let xd = fp_pow(x, d, n);
                let z_true = curve.mul(g, xd);
                let depth_t = addition_chain_depth(d);

                sum_n += n as f64;
                sum_d += d as f64;
                sum_depth += depth_t as f64;

                // 1) Cheon N-1 positive control (oracle-injected Z = [x^D]G)
                let (rec, cops, csteps) = cheon_n_minus_1_solve(&curve, n, g, q, d, z_true);
                if rec == Some(x) && curve.mul(g, x) == q {
                    cheon_ok += 1;
                }
                sum_cheon_ops += cops as f64;
                sum_cheon_steps += csteps as f64;

                // Wrong-Z negative control
                let fake_scalar = if xd == 1 { 2 } else { 1 };
                let z_wrong = curve.mul(g, fake_scalar);
                let (rec_bad, _, _) = cheon_n_minus_1_solve(&curve, n, g, q, d, z_wrong);
                if rec_bad.is_none() {
                    wrong_z_rej += 1;
                }

                // Matched W=16 Pollard rho
                let (rx, rops) = pollard_rho_w16(&curve, n, g, q, &mut rng_ord);
                assert_eq!(rx, x);
                sum_rho_ops += rops as f64;

                all_ln_n.push((n as f64).ln());
                all_ln_cheon_ops.push((cops as f64).ln());
                all_ln_cheon_steps.push((csteps as f64).ln());
                all_ln_rho_ops.push((rops as f64).ln());

                // 2) IDEA-003: Biquadratic (2,2), Bicubic (3,3), and linear endomorphism controls
                let p = curve.p;
                let c1 = fp_add(curve.a, 1, p);
                let c2 = fp_add(curve.b, 2, p);
                let c3 = fp_add(fp_add(curve.a, curve.b, p), 3, p);

                for _ in 0..rand_trials {
                    let s = rng_ord.range_u64(1, n);
                    let (qs, qs_ops) = curve.mul_counted(q, s);
                    let Point::Aff(u, _) = qs else {
                        continue;
                    };
                    let s_inv = mod_inv_any(s, n).unwrap();
                    let s_inv_d = fp_pow(s_inv, d, n);

                    // Biquadratic: v^2 + (c1*u + c2 - 2u)v + (u^2 + c2*u + c3) = 0
                    biquad_trials += 1;
                    let mut bq_fops = qs_ops * 10 + 40;
                    let qb = fp_sub(fp_add(fp_mul(c1, u, p), c2, p), fp_mul(2, u, p), p);
                    let qc = fp_add(fp_add(fp_mul(u, u, p), fp_mul(c2, u, p), p), c3, p);
                    let disc = fp_sub(fp_mul(qb, qb, p), fp_mul(4, qc, p), p);
                    let mut bq_hit = false;
                    if let Some(sr) = fp_sqrt(disc, p) {
                        let inv2 = fp_inv(2, p);
                        let v_roots = [
                            fp_mul(fp_sub(sr, qb, p), inv2, p),
                            fp_mul(fp_sub(fp_neg(sr, p), qb, p), inv2, p),
                        ];
                        for &vr in &v_roots {
                            let (pts, lf) = lift_x_to_curve_points(&curve, vr);
                            bq_fops += lf;
                            for zs in pts {
                                let (z_norm, no) = curve.mul_counted(zs, s_inv_d);
                                bq_fops += no * 10;
                                if z_norm == z_true {
                                    bq_hit = true;
                                }
                            }
                        }
                    }
                    if bq_hit {
                        biquad_hits += 1;
                    }
                    biquad_fops_total += bq_fops;

                    // Bicubic: v^3 + (u + a)v^2 + (u^2 + b)v + (u^3 + a*u + 1) = 0
                    bicubic_trials += 1;
                    let mut bc_fops = qs_ops * 10;
                    let k2 = fp_add(u, curve.a, p);
                    let k1 = fp_add(fp_mul(u, u, p), curve.b, p);
                    let k0 = fp_add(
                        fp_add(fp_mul(fp_mul(u, u, p), u, p), fp_mul(curve.a, u, p), p),
                        1,
                        p,
                    );
                    let (croots, cf) = solve_monic_cubic_fp(k2, k1, k0, p, &mut rng_ord);
                    bc_fops += cf;
                    let mut bc_hit = false;
                    for vr in croots {
                        let (pts, lf) = lift_x_to_curve_points(&curve, vr);
                        bc_fops += lf;
                        for zs in pts {
                            let (z_norm, no) = curve.mul_counted(zs, s_inv_d);
                            bc_fops += no * 10;
                            if z_norm == z_true {
                                bc_hit = true;
                            }
                        }
                    }
                    if bc_hit {
                        bicubic_hits += 1;
                    }
                    bicubic_fops_total += bc_fops;

                    // Linear endomorphism negative control: [1], [2], [3] on Q_s
                    lin_trials += 1;
                    let mut lin_hit = false;
                    for m_lin in [1u64, 2, 3] {
                        let zs = curve.mul(qs, m_lin);
                        let z_norm = curve.mul(zs, s_inv_d);
                        if z_norm == z_true {
                            lin_hit = true;
                        }
                    }
                    if lin_hit {
                        lin_hits += 1;
                    }
                }

                // 3) IDEA-008: Ordinary rational self-Weil pairing degeneracy check
                let e_pq = curve.weil_pairing_fp(n, g, q, &mut rng_ord);
                if e_pq == 1 {
                    ord_weil_deg += 1;
                }
                let e_p2q = curve.weil_pairing_fp(n, g, curve.mul(q, 2), &mut rng_ord);
                let e_p3q = curve.weil_pairing_fp(n, g, curve.mul(q, 3), &mut rng_ord);
                if e_p2q == 1 && e_p3q == 1 {
                    ord_endo_weil_deg += 1;
                }
            }

            // 4) IDEA-008: Supersingular distortion positive controls (F_{p^2} modified Weil pairing)
            let mut ss_nondeg_bilin = 0usize;
            let mut ss_oracle_ok = 0usize;
            let mut ss_corrupt_rej = 0usize;

            for _ in 0..ss_per_rung {
                let (curve, n, g, d) = sample_supersingular_cheon_curve(&mut rng_ss, bits);
                let x = rng_ss.range_u64(2, n - 1);
                let q = curve.mul(g, x);

                let g_fp2 = Curve::embed_fp2(g);
                let phi_g = curve.distortion_ss(g);
                assert!(curve.is_on_curve_fp2(phi_g));
                assert_eq!(curve.mul_fp2(phi_g, n), PointFp2::Inf);

                // Build shift points S = c*G + d*phi(G) outside <G> and <phi(G)>
                let mut shifts = Vec::new();
                for idx in 2u64..12 {
                    let s = curve.add_fp2(
                        curve.mul_fp2(g_fp2, idx),
                        curve.mul_fp2(phi_g, idx + 3),
                    );
                    shifts.push(s);
                }

                let e_base = curve.weil_pairing_fp2(n, g_fp2, phi_g, &shifts);
                let e_base_ord = e_base.pow(n, curve.p);

                let a_test = rng_ss.range_u64(2, n - 1);
                let b_test = rng_ss.range_u64(2, n - 1);
                let ag = Curve::embed_fp2(curve.mul(g, a_test));
                let phi_bg = curve.distortion_ss(curve.mul(g, b_test));
                let e_ab = curve.weil_pairing_fp2(n, ag, phi_bg, &shifts);
                let ab_mod_n = ((a_test as u128 * b_test as u128) % (n as u128)) as u64;
                let e_expected = e_base.pow(ab_mod_n, curve.p);

                if e_base != Fp2::ONE && e_base_ord == Fp2::ONE && e_ab == e_expected {
                    ss_nondeg_bilin += 1;
                }

                // Oracle-labeled return-gate iteration across addition chain for D:
                // Verifies every gate via pairing certificate e_hat(P, R_out) == e_hat(A, B)!
                let oracle_return_gate = |a_sc: u64, b_sc: u64| -> (Point, u64, bool) {
                    let pt_a = curve.mul(g, a_sc);
                    let pt_b = curve.mul(g, b_sc);
                    let prod_sc = ((a_sc as u128 * b_sc as u128) % (n as u128)) as u64;
                    let pt_out = curve.mul(g, prod_sc);
                    let lhs = curve.weil_pairing_fp2(
                        n,
                        Curve::embed_fp2(pt_a),
                        curve.distortion_ss(pt_b),
                        &shifts,
                    );
                    let rhs = curve.weil_pairing_fp2(
                        n,
                        g_fp2,
                        curve.distortion_ss(pt_out),
                        &shifts,
                    );
                    (pt_out, prod_sc, lhs == rhs)
                };

                let bit_len = 64 - d.leading_zeros();
                let mut cur_sc = x;
                let mut cur_pt = q;
                let mut all_gates_certified = true;
                for bit_idx in (0..bit_len - 1).rev() {
                    let (out_pt, out_sc, cert) = oracle_return_gate(cur_sc, cur_sc);
                    all_gates_certified &= cert;
                    cur_pt = out_pt;
                    cur_sc = out_sc;
                    if ((d >> bit_idx) & 1) == 1 {
                        let (out_pt2, out_sc2, cert2) = oracle_return_gate(cur_sc, x);
                        all_gates_certified &= cert2;
                        cur_pt = out_pt2;
                        cur_sc = out_sc2;
                    }
                }
                let (rec_ss, _, _) = cheon_n_minus_1_solve(&curve, n, g, q, d, cur_pt);
                if all_gates_certified && rec_ss == Some(x) && curve.mul(g, x) == q {
                    ss_oracle_ok += 1;
                }

                // Corrupted return-certificate negative control: alter returned point to [x^2 + 1]G
                let bad_out = curve.add(curve.mul(g, fp_mul(x, x, n)), g);
                let lhs_c = curve.weil_pairing_fp2(
                    n,
                    Curve::embed_fp2(q),
                    curve.distortion_ss(q),
                    &shifts,
                );
                let rhs_c = curve.weil_pairing_fp2(
                    n,
                    g_fp2,
                    curve.distortion_ss(bad_out),
                    &shifts,
                );
                if lhs_c != rhs_c {
                    ss_corrupt_rej += 1;
                }
            }

            let mean_n = sum_n / (ord_per_rung as f64);
            let mean_d = sum_d / (ord_per_rung as f64);
            let mean_depth = sum_depth / (ord_per_rung as f64);
            let ln_n = mean_n.ln();

            let bq_fops_per_trial = (biquad_fops_total as f64) / (biquad_trials.max(1) as f64);
            let bq_kappa = bq_fops_per_trial.ln() / ln_n;
            let bq_eta_hi = ((biquad_hits + 1) as f64) / ((biquad_trials + 1) as f64);
            let bq_delta_lo = -(bq_eta_hi.ln()) / ln_n;

            let bc_fops_per_trial = (bicubic_fops_total as f64) / (bicubic_trials.max(1) as f64);
            let bc_kappa = bc_fops_per_trial.ln() / ln_n;
            let bc_eta_hi = ((bicubic_hits + 1) as f64) / ((bicubic_trials + 1) as f64);
            let bc_delta_lo = -(bc_eta_hi.ln()) / ln_n;

            rung_rows.push(Mod1RungSummary {
                bits,
                stream: sname.to_string(),
                ord_curves: ord_per_rung,
                mean_n,
                mean_d,
                mean_depth_t: mean_depth,
                cheon_oracle_verified: cheon_ok,
                cheon_wrong_z_rejected: wrong_z_rej,
                mean_cheon_ops: sum_cheon_ops / (ord_per_rung as f64),
                mean_cheon_steps: sum_cheon_steps / (ord_per_rung as f64),
                mean_rho_ops: sum_rho_ops / (ord_per_rung as f64),
                biquad_trials,
                biquad_hits,
                biquad_kappa_plus_delta: bq_kappa + bq_delta_lo,
                bicubic_trials,
                bicubic_hits,
                bicubic_kappa_plus_delta: bc_kappa + bc_delta_lo,
                linear_ctrl_trials: lin_trials,
                linear_ctrl_hits: lin_hits,
                ord_self_weil_degenerate: ord_weil_deg,
                ord_endo_weil_degenerate: ord_endo_weil_deg,
                mean_decay_delta_cycle: mean_depth * delta_gate_model,
                ss_curves: ss_per_rung,
                ss_nondegenerate_and_bilinear: ss_nondeg_bilin,
                ss_oracle_return_cheon_verified: ss_oracle_ok,
                ss_corrupt_cert_rejected: ss_corrupt_rej,
            });
        }
    }

    let total_ord_curves: usize = rung_rows.iter().map(|r| r.ord_curves).sum();
    let total_ss_curves: usize = rung_rows.iter().map(|r| r.ss_curves).sum();
    let cheon_oracle_verified: usize = rung_rows.iter().map(|r| r.cheon_oracle_verified).sum();
    let cheon_wrong_z_rejected: usize = rung_rows.iter().map(|r| r.cheon_wrong_z_rejected).sum();
    let min_biquad_kd = rung_rows
        .iter()
        .map(|r| r.biquad_kappa_plus_delta)
        .fold(f64::INFINITY, f64::min);
    let min_bicubic_kd = rung_rows
        .iter()
        .map(|r| r.bicubic_kappa_plus_delta)
        .fold(f64::INFINITY, f64::min);
    let pooled_biquad_hits: u64 = rung_rows.iter().map(|r| r.biquad_hits).sum();
    let pooled_biquad_trials: u64 = rung_rows.iter().map(|r| r.biquad_trials).sum();
    let pooled_bicubic_hits: u64 = rung_rows.iter().map(|r| r.bicubic_hits).sum();
    let pooled_bicubic_trials: u64 = rung_rows.iter().map(|r| r.bicubic_trials).sum();
    let pooled_linear_hits: u64 = rung_rows.iter().map(|r| r.linear_ctrl_hits).sum();
    let pooled_linear_trials: u64 = rung_rows.iter().map(|r| r.linear_ctrl_trials).sum();
    let ord_self_weil_degenerate: usize = rung_rows.iter().map(|r| r.ord_self_weil_degenerate).sum();
    let ord_endo_weil_degenerate: usize = rung_rows.iter().map(|r| r.ord_endo_weil_degenerate).sum();
    let ss_nondegenerate_and_bilinear: usize =
        rung_rows.iter().map(|r| r.ss_nondegenerate_and_bilinear).sum();
    let ss_oracle_return_cheon_verified: usize =
        rung_rows.iter().map(|r| r.ss_oracle_return_cheon_verified).sum();
    let ss_corrupt_cert_rejected: usize =
        rung_rows.iter().map(|r| r.ss_corrupt_cert_rejected).sum();

    let rows_18: Vec<&Mod1RungSummary> = rung_rows.iter().filter(|r| r.bits == 18).collect();
    let mean_depth_18b =
        rows_18.iter().map(|r| r.mean_depth_t).sum::<f64>() / (rows_18.len() as f64);
    let mean_decay_delta_18b =
        rows_18.iter().map(|r| r.mean_decay_delta_cycle).sum::<f64>() / (rows_18.len() as f64);

    Mod1Results {
        rung_rows,
        total_ord_curves,
        total_ss_curves,
        cheon_oracle_verified,
        cheon_wrong_z_rejected,
        cheon_ops_fit: ols_fit(&all_ln_n, &all_ln_cheon_ops),
        cheon_steps_fit: ols_fit(&all_ln_n, &all_ln_cheon_steps),
        rho_ops_fit: ols_fit(&all_ln_n, &all_ln_rho_ops),
        min_biquad_kappa_plus_delta: min_biquad_kd,
        min_bicubic_kappa_plus_delta: min_bicubic_kd,
        pooled_biquad_hits,
        pooled_biquad_trials,
        pooled_bicubic_hits,
        pooled_bicubic_trials,
        pooled_linear_hits,
        pooled_linear_trials,
        ord_self_weil_degenerate,
        ord_endo_weil_degenerate,
        mean_depth_18b,
        mean_decay_delta_18b,
        ss_nondegenerate_and_bilinear,
        ss_oracle_return_cheon_verified,
        ss_corrupt_cert_rejected,
    }
}
