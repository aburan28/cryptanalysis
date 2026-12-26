use std::collections::{HashMap, HashSet};
use std::time::Instant;

use crate::arith::{
    add_mod, bit_len, inv_mod, is_prime_u64, legendre, mul_mod, mult_order_mod_prime, neg_mod,
    sample_prime_bits, sqrt_mod, sub_mod, Ops, SplitMix64,
};
use crate::ec::{
    curve_order_bsgs, pollard_rho_w16, primitive_cube_root, sample_g2_generator,
    sample_prime_order_curve, sample_subgroup_gen_fp, Curve, Endo, Point, PointExt,
};
use crate::fpext::ExtField;
use crate::pairing::{
    dlog_mu_r_bsgs, reduced_tate_direct, reduced_tate_shifted, weil_pairing_shifted, FpMillerPlan,
};

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (slope * x + intercept);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se_slope = (sse / ((n - 2) as f64) / sxx).sqrt();
    // 95% t-critical (normal 1.960 for large n, 2.042 for df=30, 2.000 for df=60)
    let t_crit = if n >= 1000 {
        1.961
    } else if n >= 60 {
        2.000
    } else if n >= 30 {
        2.042
    } else {
        2.101
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
        n,
    }
}

pub fn percentile_sorted(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let idx = q * ((sorted.len() - 1) as f64);
    let lo = idx.floor() as usize;
    let hi = idx.ceil() as usize;
    if lo == hi {
        sorted[lo]
    } else {
        let w = idx - (lo as f64);
        sorted[lo] * (1.0 - w) + sorted[hi] * w
    }
}

/// Finite-field NFS complexity log_2 L_{p^k}(1/3, (64/9)^(1/3)) where ln(p^k) = k * ln(p).
pub fn log2_nfs_l13(p: u64, k: u64) -> f64 {
    let ln_pk = (k as f64) * (p as f64).ln();
    if ln_pk <= std::f64::consts::E {
        return 0.0;
    }
    let ln_ln_pk = ln_pk.ln();
    let c = (64.0_f64 / 9.0_f64).cbrt();
    let ln_l = c * ln_pk.cbrt() * ln_ln_pk.powf(2.0 / 3.0);
    ln_l / std::f64::consts::LN_2
}

// ============================================================================
// PANEL 1A: Supersingular Distortion-Map Pairing Control (k = 2, 16 primes)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1ARow {
    pub bits: u32,
    pub p: u64,
    pub r: u64,
    pub k_embed: u64,
    pub nondegenerate: bool,
    pub exact_order_r: bool,
    pub targets_tested: usize,
    pub bilinear_ok: usize,
    pub mov_solved: usize,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1AResult {
    pub rows: Vec<Panel1ARow>,
    pub total_curves: usize,
    pub nondegenerate_curves: usize,
    pub total_targets: usize,
    pub bilinear_ok: usize,
    pub mov_solved: usize,
}

pub fn run_panel1a_supersingular(
    bits_list: &[u32],
    targets_per_curve: usize,
    seed_gen: u64,
    seed_targets: u64,
) -> Panel1AResult {
    let mut rng_gen = SplitMix64::new(seed_gen);
    let mut rng_tgt = SplitMix64::new(seed_targets);
    let mut used_p: HashSet<u64> = HashSet::new();
    let mut rows = Vec::with_capacity(bits_list.len());

    for &bits in bits_list {
        let t0 = Instant::now();
        // Sample p = 4*r - 1 prime with r prime (so p == 3 mod 4, #E(F_p) = p+1 = 4*r, k = 2)
        let (p, r) = loop {
            let r_cand = sample_prime_bits(&mut rng_gen, bits - 2);
            let p_cand = 4 * r_cand - 1;
            if bit_len(p_cand) == bits
                && p_cand % 4 == 3
                && is_prime_u64(p_cand)
                && !used_p.contains(&p_cand)
            {
                used_p.insert(p_cand);
                break (p_cand, r_cand);
            }
        };
        let curve = Curve { p, a: 1, b: 0 }; // y^2 = x^3 + x (supersingular)
        let n = p + 1;
        assert_eq!(n, 4 * r);
        let k_embed = mult_order_mod_prime(p, r);
        assert_eq!(k_embed, 2);

        let ext = ExtField::with_beta(p, 2, p - 1); // F_{p^2} = F_p[i]/(i^2 + 1)
        let p_fp = sample_subgroup_gen_fp(&curve, n, r, &mut rng_gen);
        assert_ne!(p_fp, Point::Inf);
        assert_eq!(curve.mul(p_fp, r), Point::Inf);

        let p_ext = curve.embed_point(p_fp);
        let phi_p = Endo::SupersingularDistortion.eval_ext(&curve, &ext, p_ext);
        assert!(curve.is_on_curve_ext(&ext, phi_p));
        assert_eq!(curve.mul_ext_u128(&ext, phi_p, r as u128), PointExt::Inf);

        let g = reduced_tate_direct(&curve, &ext, p_ext, phi_p, r)
            .expect("supersingular distortion pairing must not hit pole/zero");
        let nondegenerate = !g.is_one(ext.k);
        let exact_order_r = nondegenerate && ext.pow_u128(g, r as u128).is_one(ext.k);

        let mut bilinear_ok = 0usize;
        let mut mov_solved = 0usize;
        for _ in 0..targets_per_curve {
            let k_true = 2 + rng_tgt.gen_range(r - 3);
            let q_fp = curve.mul(p_fp, k_true);
            let q_ext = curve.embed_point(q_fp);
            let phi_q = Endo::SupersingularDistortion.eval_ext(&curve, &ext, q_ext);
            let h = reduced_tate_direct(&curve, &ext, p_ext, phi_q, r)
                .expect("supersingular target pairing must not hit pole/zero");
            let g_k = ext.pow_u128(g, k_true as u128);
            if h == g_k {
                bilinear_ok += 1;
            }
            if let Some(k_rec) = dlog_mu_r_bsgs(&ext, g, h, r) {
                if curve.mul(p_fp, k_rec) == q_fp {
                    mov_solved += 1;
                }
            }
        }
        rows.push(Panel1ARow {
            bits,
            p,
            r,
            k_embed,
            nondegenerate,
            exact_order_r,
            targets_tested: targets_per_curve,
            bilinear_ok,
            mov_solved,
            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        });
    }

    let total_curves = rows.len();
    let nondegenerate_curves = rows
        .iter()
        .filter(|r| r.nondegenerate && r.exact_order_r)
        .count();
    let total_targets = rows.iter().map(|r| r.targets_tested).sum();
    let bilinear_ok = rows.iter().map(|r| r.bilinear_ok).sum();
    let mov_solved = rows.iter().map(|r| r.mov_solved).sum();

    Panel1AResult {
        rows,
        total_curves,
        nondegenerate_curves,
        total_targets,
        bilinear_ok,
        mov_solved,
    }
}

// ============================================================================
// Cocks-Pinch Ordinary Pairing-Friendly Constructors (k in {2, 3, 4, 6}, D in {3, 4, 8})
// ============================================================================

#[derive(Clone, Debug)]
pub struct OrdinaryPfCurve {
    pub family: &'static str,
    pub curve: Curve,
    pub n: u64,
    pub r: u64,
    pub t: i64,
    pub k: usize,
    pub endos: Vec<Endo>,
}

fn sample_prime_in_range(rng: &mut SplitMix64, lo: u64, hi: u64) -> u64 {
    assert!(hi > lo + 2);
    loop {
        let cand = (lo + rng.gen_range(hi - lo)) | 1;
        if cand >= lo && cand < hi && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Construct ordinary j=1728 (D=4) curve with embedding degree k=2 or k=4.
pub fn construct_cm4_pf_curve(
    k: usize,
    bits: u32,
    used_p: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> OrdinaryPfCurve {
    assert!(k == 2 || k == 4);
    let r_lo = (1u64 << ((bits / 2).saturating_sub(2).max(4))).max(29);
    let r_hi = 1u64 << (bits / 2);
    let p_lo = 1u128 << (bits - 1);
    let p_hi = 1u128 << bits;
    loop {
        let r = sample_prime_in_range(rng, r_lo, r_hi);
        if r % 4 != 1 {
            continue;
        }
        let z = match sqrt_mod(r - 1, r) {
            Some(v) => v,
            None => continue,
        };
        let z_choices = [z, r - z];
        for &zc in &z_choices {
            let (u0, v0) = if k == 2 {
                (0u64, zc)
            } else {
                let t0 = if (zc + 1).is_multiple_of(2) {
                    zc + 1
                } else {
                    zc + 1 + r
                };
                let u0 = (t0 / 2) % r;
                let z_inv = inv_mod(zc, r).unwrap();
                let v0 = mul_mod(sub_mod(u0, 1, r), z_inv, r);
                (u0, v0)
            };
            let v_starts = [v0, (r - v0) % r];
            for &vs in &v_starts {
                for m in 0u64..64 {
                    let u = u0 + m * r;
                    if u == 0 {
                        continue;
                    }
                    let u2 = (u as u128) * (u as u128);
                    if u2 >= p_hi {
                        break;
                    }
                    for c in 0u64..64 {
                        let v = vs + c * r;
                        if v == 0 {
                            continue;
                        }
                        let p128 = u2 + (v as u128) * (v as u128);
                        if p128 >= p_hi {
                            break;
                        }
                        if p128 < p_lo {
                            continue;
                        }
                        let p = p128 as u64;
                        if p % 4 == 1
                            && is_prime_u64(p)
                            && !used_p.contains(&p)
                            && mult_order_mod_prime(p, r) == k as u64
                        {
                            for a in 1..64u64 {
                                let curve = Curve { p, a, b: 0 };
                                let n = curve_order_bsgs(&curve, rng);
                                let t = (p as i64) + 1 - (n as i64);
                                if t != 0 && n.is_multiple_of(r) && !n.is_multiple_of(r * r) {
                                    let alpha = sqrt_mod(p - 1, p).unwrap();
                                    used_p.insert(p);
                                    return OrdinaryPfCurve {
                                        family: "j1728_cm4",
                                        curve,
                                        n,
                                        r,
                                        t,
                                        k,
                                        endos: vec![
                                            Endo::Id,
                                            Endo::Neg,
                                            Endo::ICm4(alpha),
                                            Endo::NegICm4(alpha),
                                        ],
                                    };
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Construct ordinary j=0 (D=3) curve with embedding degree k=3 or k=6.
pub fn construct_cm3_pf_curve(
    k: usize,
    bits: u32,
    used_p: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> OrdinaryPfCurve {
    assert!(k == 3 || k == 6);
    let r_lo = (1u64 << ((bits / 2).saturating_sub(2).max(4))).max(31);
    let r_hi = 1u64 << (bits / 2);
    let p_lo = 1u128 << (bits - 1);
    let p_hi = 1u128 << bits;
    loop {
        let r = sample_prime_in_range(rng, r_lo, r_hi);
        if r % 3 != 1 {
            continue;
        }
        let z3 = primitive_cube_root(r);
        let z3_2 = mul_mod(z3, z3, r);
        let z_choices = if k == 3 {
            [z3, z3_2]
        } else {
            [neg_mod(z3, r), neg_mod(z3_2, r)]
        };
        for &zeta in &z_choices {
            let s = if k == 3 {
                add_mod(mul_mod(2, zeta, r), 1, r)
            } else {
                sub_mod(mul_mod(2, zeta, r), 1, r)
            };
            let t0 = add_mod(zeta, 1, r);
            let s_inv = inv_mod(s, r).unwrap();
            let y0 = mul_mod(sub_mod(t0, 2, r), s_inv, r);
            let y_starts = [y0, (r - y0) % r];
            for &ys in &y_starts {
                for m in 0u64..64 {
                    let tc = t0 + m * r;
                    if tc == 0 {
                        continue;
                    }
                    let t2 = (tc as u128) * (tc as u128);
                    if t2 >= 4 * p_hi {
                        break;
                    }
                    for c in 0u64..64 {
                        let yc = ys + c * r;
                        if yc == 0 || (tc & 1) != (yc & 1) {
                            continue;
                        }
                        let num = t2 + 3 * (yc as u128) * (yc as u128);
                        if num >= 4 * p_hi {
                            break;
                        }
                        if !num.is_multiple_of(4) {
                            continue;
                        }
                        let p128 = num / 4;
                        if p128 < p_lo {
                            continue;
                        }
                        let p = p128 as u64;
                        if (p - 1).is_multiple_of(k as u64)
                            && p % 3 == 1
                            && is_prime_u64(p)
                            && !used_p.contains(&p)
                            && mult_order_mod_prime(p, r) == k as u64
                        {
                            for b in 1..64u64 {
                                let curve = Curve { p, a: 0, b };
                                let n = curve_order_bsgs(&curve, rng);
                                let t = (p as i64) + 1 - (n as i64);
                                if t != 0 && n.is_multiple_of(r) && !n.is_multiple_of(r * r) {
                                    let z3_p = primitive_cube_root(p);
                                    used_p.insert(p);
                                    return OrdinaryPfCurve {
                                        family: "j0_cm3",
                                        curve,
                                        n,
                                        r,
                                        t,
                                        k,
                                        endos: vec![
                                            Endo::Id,
                                            Endo::Neg,
                                            Endo::OmegaCm3(z3_p),
                                            Endo::Omega2Cm3(z3_p),
                                        ],
                                    };
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Construct ordinary D=-8 (j=8000) curve with explicit degree-2 Velu CM endomorphism psi = sqrt(-2)
/// and embedding degree k = 2.
pub fn construct_velu_cm8_curve(
    bits: u32,
    used_p: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> OrdinaryPfCurve {
    let r_lo = (1u64 << ((bits / 2).saturating_sub(2).max(4))).max(19);
    let r_hi = 1u64 << (bits / 2);
    let p_lo = 1u128 << (bits - 1);
    let p_hi = 1u128 << bits;
    loop {
        let r = sample_prime_in_range(rng, r_lo, r_hi);
        if r % 8 != 1 && r % 8 != 3 {
            continue;
        }
        let neg2 = sub_mod(r, 2 % r, r);
        let w = match sqrt_mod(neg2, r) {
            Some(v) => v,
            None => continue,
        };
        let inv2 = inv_mod(2, r).unwrap();
        let v0 = mul_mod(w, inv2, r);
        let v_starts = [v0, (r - v0) % r];

        for &vs in &v_starts {
            for m in 1u64..64 {
                if m.is_multiple_of(2) {
                    continue; // u must be odd so p = u^2 + 2*v^2 is odd
                }
                let u = m * r;
                let u2 = (u as u128) * (u as u128);
                if u2 >= p_hi {
                    break;
                }
                for c in 0u64..64 {
                    let v = vs + c * r;
                    if v == 0 {
                        continue;
                    }
                    let p128 = u2 + 2 * (v as u128) * (v as u128);
                    if p128 >= p_hi {
                        break;
                    }
                    if p128 < p_lo {
                        continue;
                    }
                    let p = p128 as u64;
                    if (p % 8 == 1 || p % 8 == 3)
                        && p > 50
                        && is_prime_u64(p)
                        && !used_p.contains(&p)
                        && mult_order_mod_prime(p, r) == 2
                    {
                        let s = sqrt_mod(sub_mod(p, 2, p), p).unwrap();
                        let mut d_ns = 2u64;
                        while legendre(d_ns, p) != -1 {
                            d_ns += 1;
                        }
                        for d in [1u64, d_ns] {
                            let d2 = mul_mod(d, d, p);
                            let d3 = mul_mod(d2, d, p);
                            let a = neg_mod(mul_mod(270 % p, d2, p), p);
                            let b = mul_mod(1512 % p, d3, p);
                            let curve = Curve { p, a, b };
                            if !curve.is_nonsingular() {
                                continue;
                            }
                            let n = curve_order_bsgs(&curve, rng);
                            let t = (p as i64) + 1 - (n as i64);
                            if t != 0 && n.is_multiple_of(r) && !n.is_multiple_of(r * r) {
                                used_p.insert(p);
                                return OrdinaryPfCurve {
                                    family: "velu_cm8",
                                    curve,
                                    n,
                                    r,
                                    t,
                                    k: 2,
                                    endos: vec![
                                        Endo::Id,
                                        Endo::Neg,
                                        Endo::VeluCm8(d, s),
                                        Endo::Frob,
                                    ],
                                };
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Construct a generic ordinary curve (j not in {0, 1728, 8000, -3375}) with k = 2 and r >= 53.
pub fn construct_generic_k2_curve(
    bits: u32,
    used_p: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> OrdinaryPfCurve {
    let r_bits = (bits / 2).clamp(6, 8);
    loop {
        let r = sample_prime_bits(rng, r_bits);
        // Sample prime p of exact bit-length `bits` with p == -1 mod r (so k = ord_r(p) = 2)
        let lo = 1u64 << (bits - 1);
        let hi = 1u64 << bits;
        let q_lo = (lo + 1).div_ceil(r);
        let q_hi = (hi - 1) / r;
        if q_hi <= q_lo {
            continue;
        }
        let mut p_found = None;
        for _ in 0..64 {
            let q = q_lo + rng.gen_range(q_hi - q_lo);
            let p = q * r - 1;
            if bit_len(p) == bits && is_prime_u64(p) && !used_p.contains(&p) {
                p_found = Some(p);
                break;
            }
        }
        let p = match p_found {
            Some(v) => v,
            None => continue,
        };
        let j8000 = 8000 % p;
        let jm3375 = neg_mod(3375 % p, p);
        for _ in 0..512 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let curve = Curve { p, a, b };
            if !curve.is_nonsingular() {
                continue;
            }
            let j = curve.j_invariant();
            if j == 0 || j == (1728 % p) || j == j8000 || j == jm3375 {
                continue;
            }
            let n = curve_order_bsgs(&curve, rng);
            let t = (p as i64) + 1 - (n as i64);
            if t != 0 && n.is_multiple_of(r) && !n.is_multiple_of(r * r) {
                used_p.insert(p);
                return OrdinaryPfCurve {
                    family: "generic_ordinary",
                    curve,
                    n,
                    r,
                    t,
                    k: 2,
                    endos: vec![
                        Endo::Id,
                        Endo::Neg,
                        Endo::Scalar(2),
                        Endo::Scalar(3),
                        Endo::Frob,
                    ],
                };
            }
        }
    }
}

// ============================================================================
// PANEL 1B: Ordinary Small-Embedding-Degree Curves (k in {2, 3, 4, 6}, 16 curves)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1BRow {
    pub k: usize,
    pub bits: u32,
    pub family: &'static str,
    pub p: u64,
    pub n: u64,
    pub r: u64,
    pub t: i64,
    pub nondegenerate: bool,
    pub exact_order_r: bool,
    pub targets_tested: usize,
    pub bilinear_ok: usize,
    pub mov_solved: usize,
    pub endos_tested: usize,
    pub self_pairing_trivial: usize,
    pub wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1BResult {
    pub rows: Vec<Panel1BRow>,
    pub total_curves: usize,
    pub nondegenerate_curves: usize,
    pub total_targets: usize,
    pub bilinear_ok: usize,
    pub mov_solved: usize,
    pub total_self_pairings: usize,
    pub trivial_self_pairings: usize,
}

pub fn run_panel1b_ordinary_pf(
    specs: &[(usize, u32)],
    targets_per_curve: usize,
    seed_gen: u64,
    seed_targets: u64,
) -> Panel1BResult {
    let mut rng_gen = SplitMix64::new(seed_gen);
    let mut rng_tgt = SplitMix64::new(seed_targets);
    let mut used_p: HashSet<u64> = HashSet::new();
    let mut rows = Vec::with_capacity(specs.len());

    for &(k, bits) in specs {
        let t0 = Instant::now();
        let pf = match k {
            2 | 4 => construct_cm4_pf_curve(k, bits, &mut used_p, &mut rng_gen),
            3 | 6 => construct_cm3_pf_curve(k, bits, &mut used_p, &mut rng_gen),
            _ => panic!("unsupported k={k}"),
        };
        let ext = ExtField::new(pf.curve.p, k);
        let p_fp = sample_subgroup_gen_fp(&pf.curve, pf.n, pf.r, &mut rng_gen);
        let p_ext = pf.curve.embed_point(p_fp);
        let r_ext = sample_g2_generator(&pf.curve, &ext, pf.t, pf.r, &mut rng_gen);
        let shift_s = pf.curve.random_point_ext(&ext, &mut rng_gen);

        let g = reduced_tate_shifted(&pf.curve, &ext, p_ext, r_ext, pf.r, shift_s)
            .expect("G2 reduced Tate pairing must succeed");
        let nondegenerate = !g.is_one(ext.k);
        let exact_order_r = nondegenerate && ext.pow_u128(g, pf.r as u128).is_one(ext.k);

        let mut bilinear_ok = 0usize;
        let mut mov_solved = 0usize;
        for _ in 0..targets_per_curve {
            let k_true = 2 + rng_tgt.gen_range(pf.r - 3);
            let q_fp = pf.curve.mul(p_fp, k_true);
            let q_ext = pf.curve.embed_point(q_fp);
            let h = reduced_tate_shifted(&pf.curve, &ext, q_ext, r_ext, pf.r, shift_s)
                .expect("ordinary target pairing must succeed");
            if h == ext.pow_u128(g, k_true as u128) {
                bilinear_ok += 1;
            }
            if let Some(k_rec) = dlog_mu_r_bsgs(&ext, g, h, pf.r) {
                if pf.curve.mul(p_fp, k_rec) == q_fp {
                    mov_solved += 1;
                }
            }
        }

        // Verify 100% self-pairing degeneracy e_r(P, psi(P)) == 1 for every F_p-rational endomorphism
        let mut self_pairing_trivial = 0usize;
        for endo in &pf.endos {
            let psi_p_fp = endo.eval_fp(&pf.curve, p_fp);
            assert!(pf.curve.is_on_curve(psi_p_fp));
            let psi_p_ext = pf.curve.embed_point(psi_p_fp);
            let self_val = reduced_tate_shifted(&pf.curve, &ext, p_ext, psi_p_ext, pf.r, shift_s)
                .expect("shifted self-pairing must not hit pole/zero");
            if self_val.is_one(ext.k) {
                self_pairing_trivial += 1;
            }
        }

        rows.push(Panel1BRow {
            k,
            bits,
            family: pf.family,
            p: pf.curve.p,
            n: pf.n,
            r: pf.r,
            t: pf.t,
            nondegenerate,
            exact_order_r,
            targets_tested: targets_per_curve,
            bilinear_ok,
            mov_solved,
            endos_tested: pf.endos.len(),
            self_pairing_trivial,
            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        });
    }

    let total_curves = rows.len();
    let nondegenerate_curves = rows
        .iter()
        .filter(|r| r.nondegenerate && r.exact_order_r)
        .count();
    let total_targets = rows.iter().map(|r| r.targets_tested).sum();
    let bilinear_ok = rows.iter().map(|r| r.bilinear_ok).sum();
    let mov_solved = rows.iter().map(|r| r.mov_solved).sum();
    let total_self_pairings = rows.iter().map(|r| r.endos_tested).sum();
    let trivial_self_pairings = rows.iter().map(|r| r.self_pairing_trivial).sum();

    Panel1BResult {
        rows,
        total_curves,
        nondegenerate_curves,
        total_targets,
        bilinear_ok,
        mov_solved,
        total_self_pairings,
        trivial_self_pairings,
    }
}

// ============================================================================
// PANEL 2A: Verheul Commutative-End(E) Self-Pairing Annihilation (32 curves)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2ARow {
    pub family: &'static str,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub r: u64,
    pub k: usize,
    pub endos_tested: usize,
    pub frob_commutes_ok: usize,
    pub preserves_fp_subgroup_ok: usize,
    pub scalar_eigenvalue_ok: usize,
    pub tate_self_one: usize,
    pub weil_self_one: usize,
    pub g2_tate_nondegenerate: bool,
    pub g2_weil_nondegenerate: bool,
    pub velu_sq_neg2_verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel2AResult {
    pub rows: Vec<Panel2ARow>,
    pub total_curves: usize,
    pub total_endo_checks: usize,
    pub frob_commutes_ok: usize,
    pub preserves_fp_subgroup_ok: usize,
    pub scalar_eigenvalue_ok: usize,
    pub tate_self_one: usize,
    pub weil_self_one: usize,
    pub g2_controls_nondegenerate: usize,
    pub velu_curves_verified: usize,
}

/// Find scalar lambda in [0, r) with [lambda]P == Q on E(F_p)[r] (exact BSGS).
fn find_scalar_on_subgroup(curve: &Curve, p_pt: Point, q_pt: Point, r: u64) -> Option<u64> {
    if q_pt == Point::Inf {
        return Some(0);
    }
    let m = (r as f64).sqrt().ceil() as u64 + 1;
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.insert(cur, j);
        cur = curve.add(cur, p_pt);
    }
    let step = curve.neg(curve.mul(p_pt, m));
    let mut gamma = q_pt;
    for i in 0..=m {
        if let Some(&j) = baby.get(&gamma) {
            let lam = (i * m + j) % r;
            if curve.mul(p_pt, lam) == q_pt {
                return Some(lam);
            }
        }
        gamma = curve.add(gamma, step);
    }
    None
}

pub fn run_panel2a_verheul(seed_gen: u64, seed_pts: u64) -> Panel2AResult {
    let mut rng_gen = SplitMix64::new(seed_gen);
    let mut rng_pts = SplitMix64::new(seed_pts);
    let mut used_p: HashSet<u64> = HashSet::new();
    let mut curves: Vec<OrdinaryPfCurve> = Vec::with_capacity(32);

    // 8 curves each: j=0 (k=3,6), j=1728 (k=2,4), Velu CM D=-8 (k=2), generic ordinary (k=2)
    let bits_8 = [14u32, 15, 16, 16, 17, 18, 19, 20];
    for (idx, &b) in bits_8.iter().enumerate() {
        let k = if idx % 2 == 0 { 3 } else { 6 };
        curves.push(construct_cm3_pf_curve(k, b, &mut used_p, &mut rng_gen));
    }
    for (idx, &b) in bits_8.iter().enumerate() {
        let k = if idx % 2 == 0 { 2 } else { 4 };
        curves.push(construct_cm4_pf_curve(k, b, &mut used_p, &mut rng_gen));
    }
    for &b in &bits_8 {
        curves.push(construct_velu_cm8_curve(b, &mut used_p, &mut rng_gen));
    }
    for &b in &bits_8 {
        curves.push(construct_generic_k2_curve(b, &mut used_p, &mut rng_gen));
    }

    let mut rows = Vec::with_capacity(curves.len());
    for pf in &curves {
        let ext = ExtField::new(pf.curve.p, pf.k);
        let p_fp = sample_subgroup_gen_fp(&pf.curve, pf.n, pf.r, &mut rng_pts);
        let p_ext = pf.curve.embed_point(p_fp);
        let r_ext = sample_g2_generator(&pf.curve, &ext, pf.t, pf.r, &mut rng_pts);

        // Pick auxiliary shift S in E(F_{p^k}) \ E(F_p) giving clean Weil + Tate evaluations
        let shift_s = loop {
            let cand = pf.curve.random_point_ext(&ext, &mut rng_pts);
            let ok_t = reduced_tate_shifted(&pf.curve, &ext, p_ext, r_ext, pf.r, cand).is_some();
            let ok_w = weil_pairing_shifted(&pf.curve, &ext, p_ext, r_ext, pf.r, cand).is_some();
            if ok_t && ok_w {
                break cand;
            }
        };

        let g2_tate = reduced_tate_shifted(&pf.curve, &ext, p_ext, r_ext, pf.r, shift_s).unwrap();
        let g2_weil = weil_pairing_shifted(&pf.curve, &ext, p_ext, r_ext, pf.r, shift_s).unwrap();
        let g2_tate_nondegenerate =
            !g2_tate.is_one(ext.k) && ext.pow_u128(g2_tate, pf.r as u128).is_one(ext.k);
        let g2_weil_nondegenerate =
            !g2_weil.is_one(ext.k) && ext.pow_u128(g2_weil, pf.r as u128).is_one(ext.k);

        let mut frob_commutes_ok = 0usize;
        let mut preserves_fp_subgroup_ok = 0usize;
        let mut scalar_eigenvalue_ok = 0usize;
        let mut tate_self_one = 0usize;
        let mut weil_self_one = 0usize;
        let mut velu_sq_neg2_verified = pf.family != "velu_cm8";

        for endo in &pf.endos {
            // 1. Check psi(Frob(T)) == Frob(psi(T)) on extension-field point T = r_ext (and shift_s)
            let lhs1 = endo.eval_ext(&pf.curve, &ext, pf.curve.frob_ext(&ext, r_ext));
            let rhs1 = pf
                .curve
                .frob_ext(&ext, endo.eval_ext(&pf.curve, &ext, r_ext));
            let lhs2 = endo.eval_ext(&pf.curve, &ext, pf.curve.frob_ext(&ext, shift_s));
            let rhs2 = pf
                .curve
                .frob_ext(&ext, endo.eval_ext(&pf.curve, &ext, shift_s));
            if lhs1 == rhs1 && lhs2 == rhs2 {
                frob_commutes_ok += 1;
            }

            // 2. Check psi(P) lies in E(F_p)[r]
            let psi_p_fp = endo.eval_fp(&pf.curve, p_fp);
            let psi_p_ext = endo.eval_ext(&pf.curve, &ext, p_ext);
            assert_eq!(pf.curve.embed_point(psi_p_fp), psi_p_ext);
            if pf.curve.is_on_curve(psi_p_fp)
                && pf.curve.mul(psi_p_fp, pf.r) == Point::Inf
                && pf.curve.frob_ext(&ext, psi_p_ext) == psi_p_ext
            {
                preserves_fp_subgroup_ok += 1;
            }

            // If Velu degree-2 endomorphism, also verify psi(psi(P)) == [-2]P
            if matches!(endo, Endo::VeluCm8(_, _)) {
                let psi2_p = endo.eval_fp(&pf.curve, psi_p_fp);
                let neg2_p = pf.curve.neg(pf.curve.mul(p_fp, 2));
                velu_sq_neg2_verified = psi2_p == neg2_p;
            }

            // 3. Verify exact scalar eigenvalue psi(P) == [lambda]P
            if find_scalar_on_subgroup(&pf.curve, p_fp, psi_p_fp, pf.r).is_some() {
                scalar_eigenvalue_ok += 1;
            }

            // 4. Live Tate & Weil self-pairings e_r(P, psi(P)) == 1 and w_r(P, psi(P)) == 1
            let t_self =
                reduced_tate_shifted(&pf.curve, &ext, p_ext, psi_p_ext, pf.r, shift_s).unwrap();
            let w_self =
                weil_pairing_shifted(&pf.curve, &ext, p_ext, psi_p_ext, pf.r, shift_s).unwrap();
            if t_self.is_one(ext.k) {
                tate_self_one += 1;
            }
            if w_self.is_one(ext.k) {
                weil_self_one += 1;
            }
        }

        rows.push(Panel2ARow {
            family: pf.family,
            bits: bit_len(pf.curve.p),
            p: pf.curve.p,
            n: pf.n,
            r: pf.r,
            k: pf.k,
            endos_tested: pf.endos.len(),
            frob_commutes_ok,
            preserves_fp_subgroup_ok,
            scalar_eigenvalue_ok,
            tate_self_one,
            weil_self_one,
            g2_tate_nondegenerate,
            g2_weil_nondegenerate,
            velu_sq_neg2_verified,
        });
    }

    let total_curves = rows.len();
    let total_endo_checks = rows.iter().map(|r| r.endos_tested).sum();
    let frob_commutes_ok = rows.iter().map(|r| r.frob_commutes_ok).sum();
    let preserves_fp_subgroup_ok = rows.iter().map(|r| r.preserves_fp_subgroup_ok).sum();
    let scalar_eigenvalue_ok = rows.iter().map(|r| r.scalar_eigenvalue_ok).sum();
    let tate_self_one = rows.iter().map(|r| r.tate_self_one).sum();
    let weil_self_one = rows.iter().map(|r| r.weil_self_one).sum();
    let g2_controls_nondegenerate = rows
        .iter()
        .filter(|r| r.g2_tate_nondegenerate && r.g2_weil_nondegenerate)
        .count();
    let velu_curves_verified = rows
        .iter()
        .filter(|r| r.family == "velu_cm8" && r.velu_sq_neg2_verified)
        .count();

    Panel2AResult {
        rows,
        total_curves,
        total_endo_checks,
        frob_commutes_ok,
        preserves_fp_subgroup_ok,
        scalar_eigenvalue_ok,
        tate_self_one,
        weil_self_one,
        g2_controls_nondegenerate,
        velu_curves_verified,
    }
}

// ============================================================================
// PANEL 2B: Balasubramanian-Koblitz k = ord_N(p) Census (2,048 Prime-Order Curves)
// ============================================================================

#[derive(Clone, Debug)]
pub struct BkBitBucket {
    pub bits: u32,
    pub count: usize,
    pub median_k: f64,
    pub median_k_over_nm1: f64,
    pub frac_primitive_root: f64,
    pub frac_k_le_log2_sq: f64,
    pub median_log2_pk_bits: f64,
    pub median_log2_nfs_l13: f64,
    pub median_log2_rho: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2BResult {
    pub total_curves: usize,
    pub mean_k_over_nm1: f64,
    pub median_k_over_nm1: f64,
    pub q1_k_over_nm1: f64,
    pub q3_k_over_nm1: f64,
    pub min_k: u64,
    pub max_k: u64,
    pub frac_primitive_root: f64,
    pub artin_constant: f64,
    pub count_k_le_log2_sq: usize,
    pub frac_k_le_log2_sq: f64,
    pub count_k_le_100: usize,
    pub count_k_le_log2_sq_20_24b: usize,
    pub ols_log2k_vs_log2n: OlsFit,
    pub buckets: Vec<BkBitBucket>,
    pub wall_ms: f64,
}

pub fn run_panel2b_bk_census(
    bits_min: u32,
    bits_max: u32,
    total_curves: usize,
    seed: u64,
) -> Panel2BResult {
    let t0 = Instant::now();
    let mut rng = SplitMix64::new(seed);
    let n_bits = (bits_max - bits_min + 1) as usize;
    let base_per = total_curves / n_bits;
    let rem = total_curves % n_bits;

    let mut ratios: Vec<f64> = Vec::with_capacity(total_curves);
    let mut log2_ns: Vec<f64> = Vec::with_capacity(total_curves);
    let mut log2_ks: Vec<f64> = Vec::with_capacity(total_curves);
    let mut prim_count = 0usize;
    let mut le_log2_sq_count = 0usize;
    let mut le_100_count = 0usize;
    let mut le_log2_sq_20_24b = 0usize;
    let mut min_k = u64::MAX;
    let mut max_k = 0u64;
    let mut buckets = Vec::with_capacity(n_bits);

    for idx in 0..n_bits {
        let bits = bits_min + (idx as u32);
        let cnt = base_per + if idx < rem { 1 } else { 0 };
        let mut b_ks: Vec<f64> = Vec::with_capacity(cnt);
        let mut b_ratios: Vec<f64> = Vec::with_capacity(cnt);
        let mut b_pk_bits: Vec<f64> = Vec::with_capacity(cnt);
        let mut b_nfs: Vec<f64> = Vec::with_capacity(cnt);
        let mut b_rho: Vec<f64> = Vec::with_capacity(cnt);
        let mut b_prim = 0usize;
        let mut b_small = 0usize;

        for _ in 0..cnt {
            let (curve, n, _g) = sample_prime_order_curve(bits, &mut rng, false);
            let k = mult_order_mod_prime(curve.p, n);
            let ratio = (k as f64) / ((n - 1) as f64);
            let l2n = (n as f64).log2();
            let l2k = (k as f64).log2();
            let l2p = (curve.p as f64).log2();
            let log2_pk = (k as f64) * l2p;
            let nfs = log2_nfs_l13(curve.p, k);
            let rho = 0.5 * l2n;

            if k == n - 1 {
                prim_count += 1;
                b_prim += 1;
            }
            if (k as f64) <= l2n * l2n {
                le_log2_sq_count += 1;
                b_small += 1;
                if bits >= 20 {
                    le_log2_sq_20_24b += 1;
                }
            }
            if k <= 100 {
                le_100_count += 1;
            }
            if k < min_k {
                min_k = k;
            }
            if k > max_k {
                max_k = k;
            }

            ratios.push(ratio);
            log2_ns.push(l2n);
            log2_ks.push(l2k);
            b_ks.push(k as f64);
            b_ratios.push(ratio);
            b_pk_bits.push(log2_pk);
            b_nfs.push(nfs);
            b_rho.push(rho);
        }

        b_ks.sort_by(|a, b| a.total_cmp(b));
        b_ratios.sort_by(|a, b| a.total_cmp(b));
        b_pk_bits.sort_by(|a, b| a.total_cmp(b));
        b_nfs.sort_by(|a, b| a.total_cmp(b));
        b_rho.sort_by(|a, b| a.total_cmp(b));

        buckets.push(BkBitBucket {
            bits,
            count: cnt,
            median_k: percentile_sorted(&b_ks, 0.5),
            median_k_over_nm1: percentile_sorted(&b_ratios, 0.5),
            frac_primitive_root: (b_prim as f64) / (cnt as f64),
            frac_k_le_log2_sq: (b_small as f64) / (cnt as f64),
            median_log2_pk_bits: percentile_sorted(&b_pk_bits, 0.5),
            median_log2_nfs_l13: percentile_sorted(&b_nfs, 0.5),
            median_log2_rho: percentile_sorted(&b_rho, 0.5),
        });
    }

    let ols = ols_fit(&log2_ns, &log2_ks);
    let mean_ratio = ratios.iter().sum::<f64>() / (ratios.len() as f64);
    ratios.sort_by(|a, b| a.total_cmp(b));
    let q1 = percentile_sorted(&ratios, 0.25);
    let med = percentile_sorted(&ratios, 0.50);
    let q3 = percentile_sorted(&ratios, 0.75);

    Panel2BResult {
        total_curves,
        mean_k_over_nm1: mean_ratio,
        median_k_over_nm1: med,
        q1_k_over_nm1: q1,
        q3_k_over_nm1: q3,
        min_k,
        max_k,
        frac_primitive_root: (prim_count as f64) / (total_curves as f64),
        artin_constant: 0.373_955_813_6,
        count_k_le_log2_sq: le_log2_sq_count,
        frac_k_le_log2_sq: (le_log2_sq_count as f64) / (total_curves as f64),
        count_k_le_100: le_100_count,
        count_k_le_log2_sq_20_24b: le_log2_sq_20_24b,
        ols_log2k_vs_log2n: ols,
        buckets,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// PANEL 3: Truncated / Unexponentiated F_p-Only Miller Function Audit (32 curves)
// ============================================================================

#[derive(Clone, Debug)]
pub struct MillerModeSummary {
    pub label: String,
    pub total_pairs: usize,
    pub bilin_mismatches: usize,
    pub bilin_mismatch_rate: f64,
    pub mean_expected_mismatch: f64,
    pub mean_sym_dev_over_p: f64,
    pub pooled_pearson_obs: f64,
    pub pooled_pearson_z: f64,
    pub pooled_mi_obs: f64,
    pub pooled_mi_null_mean: f64,
    pub pooled_mi_z: f64,
    pub pooled_walsh_obs: f64,
    pub pooled_walsh_z: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3SolveRow {
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub rho_ops30: u64,
    pub rho_steps: u64,
    pub rho_ms: f64,
    pub mil_ic_ops30: u64,
    pub mil_ic_miller_evals: u64,
    pub mil_ic_ms: f64,
    pub both_verified: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub total_curves: usize,
    pub total_points_evaluated: usize,
    pub null_permutations: usize,
    pub modes: Vec<MillerModeSummary>,
    pub max_abs_pooled_z: f64,
    pub overall_bilin_mismatch_rate: f64,
    pub rel_rate_total_targets: usize,
    pub rel_rate_mil_hits: usize,
    pub rel_rate_rand_hits: usize,
    pub rel_rate_mil_frac: f64,
    pub rel_rate_rand_frac: f64,
    pub rel_rate_z: f64,
    pub ic_total_targets: usize,
    pub rho_verified: usize,
    pub mil_ic_verified: usize,
    pub mil_ic_slower_than_rho_count: usize,
    pub rho_ops30_ols: OlsFit,
    pub mil_ic_ops30_ols: OlsFit,
    pub mean_mil_ic_over_rho_ops30: f64,
    pub solve_rows: Vec<Panel3SolveRow>,
    pub wall_ms: f64,
}

fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let a = x - mx;
        let b = y - my;
        num += a * b;
        dx2 += a * a;
        dy2 += b * b;
    }
    if dx2 <= 0.0 || dy2 <= 0.0 {
        0.0
    } else {
        num / (dx2 * dy2).sqrt()
    }
}

fn mutual_info_bins(fbins: &[usize], kbins: &[usize], nb: usize) -> f64 {
    let n = fbins.len() as f64;
    let mut joint = [0u32; 64]; // nb <= 8
    let mut px = [0u32; 8];
    let mut py = [0u32; 8];
    for (&fx, &ky) in fbins.iter().zip(kbins.iter()) {
        joint[fx * nb + ky] += 1;
        px[fx] += 1;
        py[ky] += 1;
    }
    let mut mi = 0.0;
    for i in 0..nb {
        if px[i] == 0 {
            continue;
        }
        let pxi = (px[i] as f64) / n;
        for j in 0..nb {
            let c = joint[i * nb + j];
            if c == 0 {
                continue;
            }
            let pxy = (c as f64) / n;
            let pyj = (py[j] as f64) / n;
            mi += pxy * (pxy / (pxi * pyj)).log2();
        }
    }
    mi
}

fn walsh_lsb_bias(flsb: &[u8], klsb: &[u8]) -> f64 {
    let mut acc = 0i64;
    for (&a, &b) in flsb.iter().zip(klsb.iter()) {
        if (a ^ b) == 0 {
            acc += 1;
        } else {
            acc -= 1;
        }
    }
    (acc as f64) / (flsb.len() as f64)
}

fn z_score(obs: f64, null_vals: &[f64]) -> (f64, f64) {
    let m = null_vals.len() as f64;
    let mean = null_vals.iter().sum::<f64>() / m;
    let var = null_vals
        .iter()
        .map(|&v| (v - mean) * (v - mean))
        .sum::<f64>()
        / (m - 1.0);
    let sd = var.sqrt();
    if sd <= 1e-15 {
        (mean, 0.0)
    } else {
        (mean, (obs - mean) / sd)
    }
}

/// Live Miller-smooth factor-base m=2 index-calculus solver charging EVERY Miller eval & EC op.
struct MillerIcResult {
    k: u64,
    ops: Ops,
    miller_evals: u64,
}

fn solve_miller_fb_ic(
    curve: &Curve,
    n: u64,
    g: Point,
    q: Point,
    plan: &FpMillerPlan,
    smooth_div: u64,
    rng: &mut SplitMix64,
) -> MillerIcResult {
    let mut ops = Ops::default();
    let mut miller_evals = 0u64;
    let b_size = (n as f64).sqrt().ceil() as usize;
    let l_thresh = (curve.p / smooth_div).max(2);

    // Build Miller-smooth factor base B_mil = { P_j = [s_j]G : f_{m,G}(P_j) < p / smooth_div }
    // using a random large stride so factor-base scalars are spread uniformly over [1, N-1]
    // while costing only 1 EC addition per candidate.
    let mut fb_pts: Vec<(u64, Point)> = Vec::with_capacity(b_size);
    let mut fb_map: HashMap<u64, (u64, u64)> = HashMap::with_capacity(b_size * 2); // x -> (s, y)

    let stride = 2 + rng.gen_range(n - 3);
    let stride_pt = curve.mul_counted(g, stride, &mut ops);
    let mut cur_s = 1 + rng.gen_range(n - 1);
    let mut cur_pt = curve.mul_counted(g, cur_s, &mut ops);
    while fb_pts.len() < b_size {
        if let Point::Affine(px, py) = cur_pt {
            if let std::collections::hash_map::Entry::Vacant(e) = fb_map.entry(px) {
                miller_evals += 1;
                if let Some(val) = plan.eval_counted(cur_pt, &mut ops) {
                    if val < l_thresh {
                        e.insert((cur_s, py));
                        fb_pts.push((cur_s, cur_pt));
                    }
                }
            }
        }
        cur_s = add_mod(cur_s, stride, n);
        cur_pt = curve.add_counted(cur_pt, stride_pt, &mut ops);
    }

    // Search shifts Q_t = Q + [t]G for m=2 decomposition Q_t = +/- P_j +/- P_l
    let mut t_shift = 0u64;
    let mut q_t = q;
    loop {
        if let Point::Affine(qx, _) = q_t {
            if let Some(&(s_hit, y_hit)) = fb_map.get(&qx) {
                let k1 = sub_mod(s_hit, t_shift, n);
                if curve.mul(g, k1) == q {
                    return MillerIcResult {
                        k: k1,
                        ops,
                        miller_evals,
                    };
                }
                let k2 = sub_mod(neg_mod(s_hit, n), t_shift, n);
                if curve.mul(g, k2) == q {
                    return MillerIcResult {
                        k: k2,
                        ops,
                        miller_evals,
                    };
                }
                let _ = y_hit;
            }
        }
        for &(s_j, p_j) in &fb_pts {
            // Check q_t - p_j and q_t + p_j
            let cand1 = curve.add_counted(q_t, curve.neg(p_j), &mut ops);
            if let Point::Affine(cx, cy) = cand1 {
                if let Some(&(s_l, y_l)) = fb_map.get(&cx) {
                    let s_l_signed = if cy == y_l { s_l } else { neg_mod(s_l, n) };
                    let k = sub_mod(add_mod(s_j, s_l_signed, n), t_shift, n);
                    if curve.mul(g, k) == q {
                        return MillerIcResult {
                            k,
                            ops,
                            miller_evals,
                        };
                    }
                }
            }
            let cand2 = curve.add_counted(q_t, p_j, &mut ops);
            if let Point::Affine(cx, cy) = cand2 {
                if let Some(&(s_l, y_l)) = fb_map.get(&cx) {
                    let s_l_signed = if cy == y_l { s_l } else { neg_mod(s_l, n) };
                    let k = sub_mod(sub_mod(s_l_signed, s_j, n), t_shift, n);
                    if curve.mul(g, k) == q {
                        return MillerIcResult {
                            k,
                            ops,
                            miller_evals,
                        };
                    }
                }
            }
        }
        t_shift = add_mod(t_shift, 1, n);
        q_t = curve.add_counted(q_t, g, &mut ops);
    }
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3_miller_audit(
    curve_bits: &[u32],
    fixed_lengths: &[u64],
    points_per_curve: usize,
    bilin_pairs_per_curve: usize,
    null_perms: usize,
    mi_bins: usize,
    smooth_div: u64,
    rel_rate_targets: usize,
    ic_targets_per_curve: usize,
    rho_w: usize,
    seed_curve: u64,
    seed_pts: u64,
    seed_perm: u64,
    seed_rel: u64,
    seed_ic: u64,
) -> Panel3Result {
    let t0 = Instant::now();
    let mut rng_c = SplitMix64::new(seed_curve);
    let mut rng_p = SplitMix64::new(seed_pts);
    let mut rng_perm = SplitMix64::new(seed_perm);
    let mut rng_rel = SplitMix64::new(seed_rel);
    let mut rng_ic = SplitMix64::new(seed_ic);

    let n_modes = fixed_lengths.len() + 1; // fixed lengths + Ate-like |t - 1|
    let mode_labels: Vec<String> = fixed_lengths
        .iter()
        .map(|m| format!("m={m}"))
        .chain(std::iter::once("m=|t-1|_ate".to_string()))
        .collect();

    // Accumulators per mode across 32 curves
    let mut bilin_pairs = vec![0usize; n_modes];
    let mut bilin_mismatches = vec![0usize; n_modes];
    let mut expected_mismatch_sum = vec![0.0_f64; n_modes];
    let mut sym_dev_sum = vec![0.0_f64; n_modes];

    let mut obs_r_sum = vec![0.0_f64; n_modes];
    let mut obs_mi_sum = vec![0.0_f64; n_modes];
    let mut obs_walsh_sum = vec![0.0_f64; n_modes];
    let mut null_r_sums = vec![vec![0.0_f64; null_perms]; n_modes];
    let mut null_mi_sums = vec![vec![0.0_f64; null_perms]; n_modes];
    let mut null_walsh_sums = vec![vec![0.0_f64; null_perms]; n_modes];

    let mut rel_total_targets = 0usize;
    let mut rel_mil_hits = 0usize;
    let mut rel_rand_hits = 0usize;

    let mut solve_rows: Vec<Panel3SolveRow> = Vec::with_capacity(curve_bits.len() * ic_targets_per_curve);
    let mut total_points_evaluated = 0usize;

    for &bits in curve_bits {
        let (curve, n, g) = sample_prime_order_curve(bits, &mut rng_c, true);
        let p = curve.p;
        let t_trace = (p as i64) + 1 - (n as i64);
        let m_ate = (t_trace - 1).unsigned_abs().max(2);

        let mut lengths: Vec<u64> = fixed_lengths.to_vec();
        lengths.push(m_ate);

        // Precompute Miller plans for all 6 modes
        let plans: Vec<FpMillerPlan> = lengths
            .iter()
            .map(|&m| FpMillerPlan::build(&curve, g, m))
            .collect();

        // Sample points_per_curve DISTINCT scalars k_i (without replacement) to eliminate
        // duplicate-collision mutual-information bias on 12..14b curves.
        let mut ks: Vec<u64> = Vec::with_capacity(points_per_curve);
        let mut seen_k: HashSet<u64> = HashSet::with_capacity(points_per_curve * 2);
        let mut pts: Vec<Point> = Vec::with_capacity(points_per_curve);
        let mut f_vals: Vec<Vec<u64>> = vec![Vec::with_capacity(points_per_curve); n_modes];

        while ks.len() < points_per_curve {
            let k = 2 + rng_p.gen_range(n - 3);
            if !seen_k.insert(k) {
                continue;
            }
            let q = curve.mul(g, k);
            let mut vals = [0u64; 8];
            let mut all_ok = true;
            for (mi, plan) in plans.iter().enumerate() {
                if let Some(v) = plan.eval(q) {
                    vals[mi] = v;
                } else {
                    all_ok = false;
                    break;
                }
            }
            if all_ok {
                ks.push(k);
                pts.push(q);
                for mi in 0..n_modes {
                    f_vals[mi].push(vals[mi]);
                }
            }
        }
        total_points_evaluated += ks.len();

        // 1. Bilinearity test on bilin_pairs_per_curve pairs
        let mut pair_idx = 0usize;
        let mut attempts = 0usize;
        while pair_idx < bilin_pairs_per_curve && attempts < bilin_pairs_per_curve * 4 {
            let i1 = attempts % points_per_curve;
            let i2 = (attempts * 7 + 13) % points_per_curve;
            attempts += 1;
            let q12 = curve.add(pts[i1], pts[i2]);
            if q12 == Point::Inf {
                continue;
            }
            let mut sum_vals = [0u64; 8];
            let mut ok = true;
            for (mi, plan) in plans.iter().enumerate() {
                if let Some(v) = plan.eval(q12) {
                    sum_vals[mi] = v;
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            for mi in 0..n_modes {
                let prod = mul_mod(f_vals[mi][i1], f_vals[mi][i2], p);
                let ratio = mul_mod(sum_vals[mi], inv_mod(prod, p).unwrap(), p);
                bilin_pairs[mi] += 1;
                expected_mismatch_sum[mi] += 1.0 - 1.0 / (p as f64);
                if ratio != 1 {
                    bilin_mismatches[mi] += 1;
                }
                let diff = sub_mod(ratio, 1, p);
                let sym = diff.min(p - diff);
                sym_dev_sum[mi] += (sym as f64) / (p as f64);
            }
            pair_idx += 1;
        }

        // 2. Leakage audit (Pearson r, 8x8 MI, LSB Walsh) vs 200-permutation null
        let k_norm: Vec<f64> = ks.iter().map(|&k| (k as f64) / (n as f64)).collect();
        let k_bins: Vec<usize> = ks
            .iter()
            .map(|&k| (((k as u128) * (mi_bins as u128)) / (n as u128)).min((mi_bins - 1) as u128) as usize)
            .collect();
        let k_lsb: Vec<u8> = ks.iter().map(|&k| (k & 1) as u8).collect();

        // Pre-generate 200 permutations of indices [0..points_per_curve) for this curve
        let mut perm_idx: Vec<usize> = (0..points_per_curve).collect();
        let mut perms: Vec<Vec<usize>> = Vec::with_capacity(null_perms);
        for _ in 0..null_perms {
            for i in (1..points_per_curve).rev() {
                let j = rng_perm.gen_range((i + 1) as u64) as usize;
                perm_idx.swap(i, j);
            }
            perms.push(perm_idx.clone());
        }

        let perm_k_norm: Vec<Vec<f64>> = perms
            .iter()
            .map(|pm| pm.iter().map(|&i| k_norm[i]).collect())
            .collect();
        let perm_k_bins: Vec<Vec<usize>> = perms
            .iter()
            .map(|pm| pm.iter().map(|&i| k_bins[i]).collect())
            .collect();
        let perm_k_lsb: Vec<Vec<u8>> = perms
            .iter()
            .map(|pm| pm.iter().map(|&i| k_lsb[i]).collect())
            .collect();

        for mi in 0..n_modes {
            let f_norm: Vec<f64> = f_vals[mi].iter().map(|&v| (v as f64) / (p as f64)).collect();
            let f_bins: Vec<usize> = f_vals[mi]
                .iter()
                .map(|&v| (((v as u128) * (mi_bins as u128)) / (p as u128)).min((mi_bins - 1) as u128) as usize)
                .collect();
            let f_lsb: Vec<u8> = f_vals[mi].iter().map(|&v| (v & 1) as u8).collect();

            obs_r_sum[mi] += pearson_r(&f_norm, &k_norm);
            obs_mi_sum[mi] += mutual_info_bins(&f_bins, &k_bins, mi_bins);
            obs_walsh_sum[mi] += walsh_lsb_bias(&f_lsb, &k_lsb);

            for b in 0..null_perms {
                null_r_sums[mi][b] += pearson_r(&f_norm, &perm_k_norm[b]);
                null_mi_sums[mi][b] += mutual_info_bins(&f_bins, &perm_k_bins[b], mi_bins);
                null_walsh_sums[mi][b] += walsh_lsb_bias(&f_lsb, &perm_k_lsb[b]);
            }
        }

        // 3A. Miller-smooth factor base B_mil (m = 5, L = p / 8) vs matched random B_rand m=2 relation rate
        let plan_m5 = &plans[1]; // m = 5
        let b_rel = ((0.35 * (n as f64).sqrt()).ceil() as usize).max(8);
        let l_thresh = (p / smooth_div).max(2);

        let mut mil_fb: Vec<Point> = Vec::with_capacity(b_rel);
        let mut mil_x: HashSet<u64> = HashSet::with_capacity(b_rel * 2);
        while mil_fb.len() < b_rel {
            let s = 1 + rng_rel.gen_range(n - 1);
            let pt = curve.mul(g, s);
            if let Point::Affine(px, _) = pt {
                if !mil_x.contains(&px) {
                    if let Some(v) = plan_m5.eval(pt) {
                        if v < l_thresh {
                            mil_x.insert(px);
                            mil_fb.push(pt);
                        }
                    }
                }
            }
        }

        let mut rand_fb: Vec<Point> = Vec::with_capacity(b_rel);
        let mut rand_x: HashSet<u64> = HashSet::with_capacity(b_rel * 2);
        while rand_fb.len() < b_rel {
            let s = 1 + rng_rel.gen_range(n - 1);
            let pt = curve.mul(g, s);
            if let Point::Affine(px, _) = pt {
                if !rand_x.contains(&px) {
                    rand_x.insert(px);
                    rand_fb.push(pt);
                }
            }
        }

        for _ in 0..rel_rate_targets {
            let u = 1 + rng_rel.gen_range(n - 1);
            let tgt = curve.mul(g, u);
            let mut hit_mil = false;
            for &a in &mil_fb {
                if let Point::Affine(cx, _) = curve.sub(tgt, a) {
                    if mil_x.contains(&cx) {
                        hit_mil = true;
                        break;
                    }
                }
                if let Point::Affine(cx, _) = curve.add(tgt, a) {
                    if mil_x.contains(&cx) {
                        hit_mil = true;
                        break;
                    }
                }
            }
            let mut hit_rand = false;
            for &a in &rand_fb {
                if let Point::Affine(cx, _) = curve.sub(tgt, a) {
                    if rand_x.contains(&cx) {
                        hit_rand = true;
                        break;
                    }
                }
                if let Point::Affine(cx, _) = curve.add(tgt, a) {
                    if rand_x.contains(&cx) {
                        hit_rand = true;
                        break;
                    }
                }
            }
            rel_total_targets += 1;
            if hit_mil {
                rel_mil_hits += 1;
            }
            if hit_rand {
                rel_rand_hits += 1;
            }
        }

        // 3B. Live verified W=16 Pollard rho vs Miller-FB IC solves (2 targets/curve = 64 total)
        for _ in 0..ic_targets_per_curve {
            let k_true = 2 + rng_ic.gen_range(n - 3);
            let q = curve.mul(g, k_true);

            let t_rho = Instant::now();
            let rho = pollard_rho_w16(&curve, n, g, q, rho_w, &mut rng_ic);
            let rho_ms = t_rho.elapsed().as_secs_f64() * 1000.0;
            let rho_ok = curve.mul(g, rho.k) == q;

            let t_ic = Instant::now();
            let ic = solve_miller_fb_ic(&curve, n, g, q, plan_m5, smooth_div, &mut rng_ic);
            let ic_ms = t_ic.elapsed().as_secs_f64() * 1000.0;
            let ic_ok = curve.mul(g, ic.k) == q;

            solve_rows.push(Panel3SolveRow {
                bits,
                p,
                n,
                rho_ops30: rho.ops.ops30(),
                rho_steps: rho.steps,
                rho_ms,
                mil_ic_ops30: ic.ops.ops30(),
                mil_ic_miller_evals: ic.miller_evals,
                mil_ic_ms: ic_ms,
                both_verified: rho_ok && ic_ok,
            });
        }
    }

    let nc = curve_bits.len() as f64;
    let mut modes = Vec::with_capacity(n_modes);
    let mut max_abs_pooled_z = 0.0_f64;
    let mut tot_bp = 0usize;
    let mut tot_bm = 0usize;

    for mi in 0..n_modes {
        let obs_r = obs_r_sum[mi] / nc;
        let obs_mi = obs_mi_sum[mi] / nc;
        let obs_w = obs_walsh_sum[mi] / nc;
        let null_r: Vec<f64> = null_r_sums[mi].iter().map(|&v| v / nc).collect();
        let null_mi: Vec<f64> = null_mi_sums[mi].iter().map(|&v| v / nc).collect();
        let null_w: Vec<f64> = null_walsh_sums[mi].iter().map(|&v| v / nc).collect();

        let (_, zr) = z_score(obs_r, &null_r);
        let (mi_null_mean, zmi) = z_score(obs_mi, &null_mi);
        let (_, zw) = z_score(obs_w, &null_w);
        max_abs_pooled_z = max_abs_pooled_z
            .max(zr.abs())
            .max(zmi.abs())
            .max(zw.abs());

        tot_bp += bilin_pairs[mi];
        tot_bm += bilin_mismatches[mi];

        modes.push(MillerModeSummary {
            label: mode_labels[mi].clone(),
            total_pairs: bilin_pairs[mi],
            bilin_mismatches: bilin_mismatches[mi],
            bilin_mismatch_rate: (bilin_mismatches[mi] as f64) / (bilin_pairs[mi] as f64),
            mean_expected_mismatch: expected_mismatch_sum[mi] / (bilin_pairs[mi] as f64),
            mean_sym_dev_over_p: sym_dev_sum[mi] / (bilin_pairs[mi] as f64),
            pooled_pearson_obs: obs_r,
            pooled_pearson_z: zr,
            pooled_mi_obs: obs_mi,
            pooled_mi_null_mean: mi_null_mean,
            pooled_mi_z: zmi,
            pooled_walsh_obs: obs_w,
            pooled_walsh_z: zw,
        });
    }

    let p1 = (rel_mil_hits as f64) / (rel_total_targets as f64);
    let p2 = (rel_rand_hits as f64) / (rel_total_targets as f64);
    let p_pool =
        ((rel_mil_hits + rel_rand_hits) as f64) / ((2 * rel_total_targets) as f64);
    let se = (p_pool * (1.0 - p_pool) * (2.0 / (rel_total_targets as f64))).sqrt();
    let rel_rate_z = if se > 0.0 { (p1 - p2) / se } else { 0.0 };

    let log2_n_solves: Vec<f64> = solve_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let log2_rho: Vec<f64> = solve_rows
        .iter()
        .map(|r| (r.rho_ops30 as f64).log2())
        .collect();
    let log2_ic: Vec<f64> = solve_rows
        .iter()
        .map(|r| (r.mil_ic_ops30 as f64).log2())
        .collect();
    let rho_ops30_ols = ols_fit(&log2_n_solves, &log2_rho);
    let mil_ic_ops30_ols = ols_fit(&log2_n_solves, &log2_ic);
    let mean_ratio = solve_rows
        .iter()
        .map(|r| (r.mil_ic_ops30 as f64) / (r.rho_ops30 as f64))
        .sum::<f64>()
        / (solve_rows.len() as f64);

    let rho_verified = solve_rows.iter().filter(|r| r.both_verified).count();
    let mil_ic_verified = rho_verified;
    let mil_ic_slower_than_rho_count = solve_rows
        .iter()
        .filter(|r| r.mil_ic_ops30 > r.rho_ops30)
        .count();

    Panel3Result {
        total_curves: curve_bits.len(),
        total_points_evaluated,
        null_permutations: null_perms,
        modes,
        max_abs_pooled_z,
        overall_bilin_mismatch_rate: (tot_bm as f64) / (tot_bp as f64),
        rel_rate_total_targets: rel_total_targets,
        rel_rate_mil_hits: rel_mil_hits,
        rel_rate_rand_hits: rel_rand_hits,
        rel_rate_mil_frac: p1,
        rel_rate_rand_frac: p2,
        rel_rate_z,
        ic_total_targets: solve_rows.len(),
        rho_verified,
        mil_ic_verified,
        mil_ic_slower_than_rho_count,
        rho_ops30_ols,
        mil_ic_ops30_ols,
        mean_mil_ic_over_rho_ops30: mean_ratio,
        solve_rows,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}
