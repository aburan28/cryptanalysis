use crate::bigint::{BigInt, hg_certified_exact, hg_norm_ratio};
use crate::ec::{Curve, Point, add_mod, gcd_u64, mul_mod, pow_mod, sub_mod};
use crate::lll::{LllStats, lll_reduce};
use crate::roots::{eval_bivar_bigint, eval_univariate_bigint, find_bivar_roots_resultant, find_int_roots_univariate};

fn poly_mul_big(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let mut out = vec![BigInt::zero(); a.len() + b.len() - 1];
    for (i, av) in a.iter().enumerate() {
        if av.is_zero() {
            continue;
        }
        for (j, bv) in b.iter().enumerate() {
            if !bv.is_zero() {
                out[i + j] = out[i + j].add(&av.mul(bv));
            }
        }
    }
    out
}

fn poly_pow_big(base: &[BigInt], k: usize) -> Vec<BigInt> {
    let mut acc = vec![BigInt::one()];
    for _ in 0..k {
        acc = poly_mul_big(&acc, base);
    }
    acc
}

fn unscale_univariate(row: &[BigInt], x_bound: u64) -> Vec<BigInt> {
    let mut out = Vec::with_capacity(row.len());
    for (deg, val) in row.iter().enumerate() {
        let mut cur = val.clone();
        for _ in 0..deg {
            cur = cur.div_exact_u64(x_bound);
        }
        out.push(cur);
    }
    out
}

#[derive(Clone, Debug)]
pub struct RsaE3Result {
    pub bits: u32,
    pub modulus: u64,
    pub x_bound: u64,
    pub x0_true: u64,
    pub x0_rec: Option<u64>,
    pub verified: bool,
    pub hg_ratio: f64,
    pub hg_certified: bool,
    pub h_vanishes_over_z: bool,
    pub lll: LllStats,
    pub wall_us: f64,
    pub naive_box_ops: u64,
    pub naive_sqrt_ops: u64,
}

/// Panel 1 A1: Stereotyped e=3 RSA Coppersmith LLL (f(x) = (m0 + x)^3 - C mod M, m=3, t=2, w=11).
#[allow(clippy::too_many_arguments)]
pub fn solve_rsa_e3_coppersmith(
    modulus: u64,
    m0: u64,
    c_ct: u64,
    x_bound: u64,
    x0_true: u64,
    m_pow: usize,
    t_extra: usize,
    delta: f64,
    max_swaps: usize,
) -> RsaE3Result {
    let t0 = std::time::Instant::now();
    let d = 3usize;
    let w = d * m_pow + t_extra;

    // f(x) = (m0^3 - C mod M) + (3 m0^2 mod M) x + (3 m0 mod M) x^2 + x^3
    let m0_2 = mul_mod(m0, m0, modulus);
    let m0_3 = mul_mod(m0_2, m0, modulus);
    let f = vec![
        BigInt::from_u64(sub_mod(m0_3, c_ct, modulus)),
        BigInt::from_u64(mul_mod(3, m0_2, modulus)),
        BigInt::from_u64(mul_mod(3, m0, modulus)),
        BigInt::one(),
    ];

    let m_big = BigInt::from_u64(modulus);
    let xb = BigInt::from_u64(x_bound);
    let mut x_pows = vec![BigInt::one(); w];
    for k in 1..w {
        x_pows[k] = x_pows[k - 1].mul(&xb);
    }

    let mut basis = Vec::with_capacity(w);
    for j in 0..m_pow {
        let fj = poly_pow_big(&f, j);
        let mp = m_big.pow_u32((m_pow - j) as u32);
        for i in 0..d {
            let mut row = vec![BigInt::zero(); w];
            for (deg, c) in fj.iter().enumerate() {
                if deg + i < w && !c.is_zero() {
                    row[deg + i] = c.mul(&mp).mul(&x_pows[deg + i]);
                }
            }
            basis.push(row);
        }
    }
    let fm = poly_pow_big(&f, m_pow);
    for i in 0..t_extra {
        let mut row = vec![BigInt::zero(); w];
        for (deg, c) in fm.iter().enumerate() {
            if deg + i < w && !c.is_zero() {
                row[deg + i] = c.mul(&x_pows[deg + i]);
            }
        }
        basis.push(row);
    }

    let lll = lll_reduce(&mut basis, delta, max_swaps);
    let bound = m_big.pow_u32(m_pow as u32);
    let hg_ratio = hg_norm_ratio(&basis[0], &bound, w);
    let hg_certified = hg_certified_exact(&basis[0], &bound, w);

    let h = unscale_univariate(&basis[0], x_bound);
    let h_vanishes_over_z = eval_univariate_bigint(&h, x0_true as i64).is_zero();

    let mut x0_rec = None;
    for row in basis.iter().take(3) {
        let poly = unscale_univariate(row, x_bound);
        let roots = find_int_roots_univariate(&poly, x_bound as i64);
        for r in roots {
            if r >= 0 {
                let ru = r as u64;
                if pow_mod(add_mod(m0, ru, modulus), 3, modulus) == c_ct {
                    x0_rec = Some(ru);
                    break;
                }
            }
        }
        if x0_rec.is_some() {
            break;
        }
    }

    let verified = x0_rec == Some(x0_true)
        && pow_mod(add_mod(m0, x0_true, modulus), 3, modulus) == c_ct;
    let wall_us = t0.elapsed().as_secs_f64() * 1e6;
    let bits = 64 - modulus.leading_zeros();
    let naive_box_ops = x0_true.max(1) * 2;
    let naive_sqrt_ops = ((modulus as f64).sqrt() as u64) / 2;

    RsaE3Result {
        bits,
        modulus,
        x_bound,
        x0_true,
        x0_rec,
        verified,
        hg_ratio,
        hg_certified,
        h_vanishes_over_z,
        lll,
        wall_us,
        naive_box_ops,
        naive_sqrt_ops,
    }
}

#[derive(Clone, Debug)]
pub struct RsaPartialPResult {
    pub bits: u32,
    pub modulus: u64,
    pub p_true: u64,
    pub q_true: u64,
    pub x_bound: u64,
    pub x0_true: u64,
    pub p_rec: Option<u64>,
    pub verified: bool,
    pub hg_ratio: f64,
    pub hg_certified: bool,
    pub h_vanishes_over_z: bool,
    pub lll: LllStats,
    pub wall_us: f64,
    pub naive_box_ops: u64,
    pub naive_sqrt_ops: u64,
}

/// Panel 1 A2: Partial-Key RSA Factoring Coppersmith LLL (f(x) = x + p0 mod p, m=6, t=6, w=12).
#[allow(clippy::too_many_arguments)]
pub fn solve_rsa_partial_p_coppersmith(
    modulus: u64,
    p_true: u64,
    q_true: u64,
    p0: u64,
    x_bound: u64,
    m_pow: usize,
    t_extra: usize,
    delta: f64,
    max_swaps: usize,
) -> RsaPartialPResult {
    let t0 = std::time::Instant::now();
    let x0_true = p_true - p0;
    let w = m_pow + t_extra;
    let f = vec![BigInt::from_u64(p0), BigInt::one()];
    let m_big = BigInt::from_u64(modulus);
    let xb = BigInt::from_u64(x_bound);
    let mut x_pows = vec![BigInt::one(); w];
    for k in 1..w {
        x_pows[k] = x_pows[k - 1].mul(&xb);
    }

    let mut basis = Vec::with_capacity(w);
    for k in 0..m_pow {
        let fk = poly_pow_big(&f, k);
        let mp = m_big.pow_u32((m_pow - k) as u32);
        let mut row = vec![BigInt::zero(); w];
        for (deg, c) in fk.iter().enumerate() {
            row[deg] = c.mul(&mp).mul(&x_pows[deg]);
        }
        basis.push(row);
    }
    let fm = poly_pow_big(&f, m_pow);
    for i in 0..t_extra {
        let mut row = vec![BigInt::zero(); w];
        for (deg, c) in fm.iter().enumerate() {
            row[deg + i] = c.mul(&x_pows[deg + i]);
        }
        basis.push(row);
    }

    let lll = lll_reduce(&mut basis, delta, max_swaps);
    let p_bound = BigInt::from_u64(p_true).pow_u32(m_pow as u32);
    let hg_ratio = hg_norm_ratio(&basis[0], &p_bound, w);
    let hg_certified = hg_certified_exact(&basis[0], &p_bound, w);

    let h = unscale_univariate(&basis[0], x_bound);
    let h_vanishes_over_z = eval_univariate_bigint(&h, x0_true as i64).is_zero();

    let mut p_rec = None;
    for row in basis.iter().take(3) {
        let poly = unscale_univariate(row, x_bound);
        let roots = find_int_roots_univariate(&poly, x_bound as i64);
        for r in roots {
            if r >= 0 {
                let cand = p0.wrapping_add(r as u64);
                let g = gcd_u64(cand, modulus);
                if g > 1 && g < modulus {
                    p_rec = Some(g.max(modulus / g));
                    break;
                }
            }
        }
        if p_rec.is_some() {
            break;
        }
    }

    let verified = match p_rec {
        Some(pr) => pr == p_true && modulus.is_multiple_of(pr) && (modulus / pr) == q_true,
        None => false,
    };
    let wall_us = t0.elapsed().as_secs_f64() * 1e6;
    let bits = 64 - modulus.leading_zeros();
    let naive_box_ops = x0_true.max(1);
    let naive_sqrt_ops = q_true / 2;

    RsaPartialPResult {
        bits,
        modulus,
        p_true,
        q_true,
        x_bound,
        x0_true,
        p_rec,
        verified,
        hg_ratio,
        hg_certified,
        h_vanishes_over_z,
        lll,
        wall_us,
        naive_box_ops,
        naive_sqrt_ops,
    }
}

// ============================================================================
// Panel 2 & 3: Centered Bivariate S_3^sym(u_1, u_2, x_Q) = 0 mod p Coppersmith
// ============================================================================

fn bivar_mons_deg(max_deg: usize) -> Vec<(usize, usize)> {
    let mut mons = Vec::new();
    for d in 0..=max_deg {
        for b in 0..=d {
            let a = d - b;
            mons.push((a, b));
        }
    }
    mons
}

fn bivar_mul_mod_p(
    a: &[(usize, usize, u64)],
    b: &[(usize, usize, u64)],
    p: u64,
) -> Vec<(usize, usize, u64)> {
    let mut map = std::collections::BTreeMap::<(usize, usize), u64>::new();
    for &(i1, j1, v1) in a {
        for &(i2, j2, v2) in b {
            let e = map.entry((i1 + i2, j1 + j2)).or_insert(0);
            *e = add_mod(*e, mul_mod(v1, v2, p), p);
        }
    }
    map.into_iter().map(|((i, j), v)| (i, j, v)).collect()
}

fn bivar_mul_big(
    a: &[(usize, usize, BigInt)],
    b: &[(usize, usize, BigInt)],
) -> Vec<(usize, usize, BigInt)> {
    let mut map = std::collections::BTreeMap::<(usize, usize), BigInt>::new();
    for (i1, j1, v1) in a {
        if v1.is_zero() {
            continue;
        }
        for (i2, j2, v2) in b {
            if v2.is_zero() {
                continue;
            }
            let prod = v1.mul(v2);
            let e = map.entry((i1 + i2, j1 + j2)).or_insert_with(BigInt::zero);
            *e = e.add(&prod);
        }
    }
    map.into_iter().map(|((i, j), v)| (i, j, v)).collect()
}

fn build_centered_s3_sym_mod_p(curve: &Curve, xq: u64, c1: u64, c2: u64) -> Vec<(usize, usize, u64)> {
    let p = curve.p;
    let xq2 = mul_mod(xq, xq, p);
    let raw = vec![
        (0usize, 2usize, 1u64),
        (1, 1, sub_mod(0, mul_mod(2, xq, p), p)),
        (2, 0, xq2),
        (0, 1, sub_mod(0, add_mod(mul_mod(4, xq2, p), mul_mod(2, curve.a, p), p), p)),
        (1, 0, sub_mod(0, add_mod(mul_mod(2, mul_mod(curve.a, xq, p), p), mul_mod(4, curve.b, p), p), p)),
        (0, 0, sub_mod(mul_mod(curve.a, curve.a, p), mul_mod(4, mul_mod(curve.b, xq, p), p), p)),
    ];

    let c1m = c1 % p;
    let c2m = c2 % p;
    let lin1 = vec![(1usize, 0usize, 1u64), (0, 0, c1m)];
    let lin2 = vec![(0usize, 1usize, 1u64), (0, 0, c2m)];

    let mut map = std::collections::BTreeMap::<(usize, usize), u64>::new();
    for (a, b, coeff) in raw {
        let mut term = vec![(0usize, 0usize, coeff)];
        for _ in 0..a {
            term = bivar_mul_mod_p(&term, &lin1, p);
        }
        for _ in 0..b {
            term = bivar_mul_mod_p(&term, &lin2, p);
        }
        for (i, j, v) in term {
            let e = map.entry((i, j)).or_insert(0);
            *e = add_mod(*e, v, p);
        }
    }
    map.into_iter().map(|((i, j), v)| (i, j, v)).collect()
}

fn unscale_bivar(row: &[BigInt], mons: &[(usize, usize)], e1: u64, e2: u64) -> Vec<BigInt> {
    let mut out = Vec::with_capacity(row.len());
    for (val, &(a, b)) in row.iter().zip(mons.iter()) {
        let mut cur = val.clone();
        for _ in 0..a {
            cur = cur.div_exact_u64(e1);
        }
        for _ in 0..b {
            cur = cur.div_exact_u64(e2);
        }
        out.push(cur);
    }
    out
}

fn isqrt_i128(v: i128) -> Option<i128> {
    if v < 0 {
        return None;
    }
    let s = (v as f64).sqrt().round() as i128;
    for d in -2..=2 {
        let c = s + d;
        if c >= 0 && c * c == v {
            return Some(c);
        }
    }
    None
}

#[derive(Clone, Debug)]
pub struct BivarS3Result {
    pub r_hg_1: f64,
    pub r_hg_2: f64,
    pub hg_cert_1: bool,
    pub hg_cert_2: bool,
    pub h1_vanishes_planted: bool,
    pub h2_vanishes_planted: bool,
    pub recovered_pair: Option<(u64, u64)>,
    pub verified_ec: bool,
    pub lll: LllStats,
    pub wall_us: f64,
}

/// Centered bivariate S_3^sym(u_1, u_2, x_Q) = 0 mod p Coppersmith LLL (m=2, w=15)
/// with exact Howgrave-Graham certification + exact Sylvester resultant root extraction.
pub fn run_bivar_s3_coppersmith(
    curve: &Curve,
    q_pt: Point,
    x_bound: u64,
    planted_pair: Option<(u64, u64)>,
    extract_roots: bool,
    delta: f64,
    max_swaps: usize,
) -> BivarS3Result {
    let t0 = std::time::Instant::now();
    let xq = match q_pt {
        Point::Affine(x, _) => x,
        Point::Inf => 0,
    };
    let m_pow = 2usize;
    let mons = bivar_mons_deg(2 * m_pow);
    let w = mons.len(); // 15
    let mut mon_idx = std::collections::HashMap::with_capacity(w);
    for (idx, &m) in mons.iter().enumerate() {
        mon_idx.insert(m, idx);
    }

    let c1 = x_bound;
    let c2 = (x_bound as u128 * x_bound as u128 / 2) as u64;
    let e1 = x_bound.max(1);
    let e2 = (x_bound as u128 * x_bound as u128).div_ceil(2).max(1) as u64;

    let poly_mod = build_centered_s3_sym_mod_p(curve, xq, c1, c2);
    let poly_big: Vec<(usize, usize, BigInt)> = poly_mod
        .into_iter()
        .map(|(a, b, v)| (a, b, BigInt::from_u64(v)))
        .collect();
    let poly_sq = bivar_mul_big(&poly_big, &poly_big);

    let p_big = BigInt::from_u64(curve.p);
    let p_pows = [BigInt::one(), p_big.clone(), p_big.mul(&p_big)];

    let e1_b = BigInt::from_u64(e1);
    let e2_b = BigInt::from_u64(e2);
    let mut e1_pows = vec![BigInt::one(); 2 * m_pow + 1];
    let mut e2_pows = vec![BigInt::one(); 2 * m_pow + 1];
    for i in 1..=(2 * m_pow) {
        e1_pows[i] = e1_pows[i - 1].mul(&e1_b);
        e2_pows[i] = e2_pows[i - 1].mul(&e2_b);
    }

    let mut basis = Vec::with_capacity(w);
    for &(i, j) in &mons {
        let k = (j / 2).min(m_pow);
        let j_rem = j - 2 * k;
        let mp = &p_pows[m_pow - k];
        let base_shift = vec![(i, j_rem, mp.clone())];
        let shifted = match k {
            0 => base_shift,
            1 => bivar_mul_big(&base_shift, &poly_big),
            _ => bivar_mul_big(&base_shift, &poly_sq),
        };
        let mut row = vec![BigInt::zero(); w];
        for (a, b, v) in shifted {
            let idx = mon_idx[&(a, b)];
            row[idx] = v.mul(&e1_pows[a]).mul(&e2_pows[b]);
        }
        basis.push(row);
    }

    let lll = lll_reduce(&mut basis, delta, max_swaps);
    let hg_bound = &p_pows[m_pow];
    let r_hg_1 = hg_norm_ratio(&basis[0], hg_bound, w);
    let r_hg_2 = hg_norm_ratio(&basis[1], hg_bound, w);
    let hg_cert_1 = hg_certified_exact(&basis[0], hg_bound, w);
    let hg_cert_2 = hg_certified_exact(&basis[1], hg_bound, w);

    let top_k = 4.min(basis.len());
    let unscaled: Vec<Vec<BigInt>> = basis
        .iter()
        .take(top_k)
        .map(|row| unscale_bivar(row, &mons, e1, e2))
        .collect();

    let (h1_vanishes_planted, h2_vanishes_planted) = if let Some((px1, px2)) = planted_pair {
        let u1 = (px1 as i64 + px2 as i64) - (c1 as i64);
        let u2 = ((px1 as i128 * px2 as i128) - (c2 as i128)) as i64;
        (
            eval_bivar_bigint(&unscaled[0], &mons, u1, u2).is_zero(),
            eval_bivar_bigint(&unscaled[1], &mons, u1, u2).is_zero(),
        )
    } else {
        (false, false)
    };

    let mut recovered_pair = None;
    let mut verified_ec = false;

    if extract_roots {
        // Only run resultant extraction on pairs where the shortest vector is non-trivial (non-constant)
        // or across top pairs (0,1), (0,2), (1,2), (0,3)
        let pairs = [(0usize, 1usize), (0, 2), (1, 2), (0, 3)];
        'pair_loop: for &(i, j) in &pairs {
            if j >= unscaled.len() {
                continue;
            }
            // Skip trivial constant vector (only constant term nonzero)
            let is_const = |poly: &[BigInt]| poly[1..].iter().all(|c| c.is_zero());
            if is_const(&unscaled[i]) || is_const(&unscaled[j]) {
                continue;
            }
            let roots = find_bivar_roots_resultant(
                &unscaled[i],
                &unscaled[j],
                &mons,
                e1 as i64,
                e2 as i64,
            );
            for (u1, u2) in roots {
                let e1_val = (u1 as i128) + (c1 as i128);
                let e2_val = (u2 as i128) + (c2 as i128);
                if e1_val < 0 || e2_val < 0 {
                    continue;
                }
                let disc = e1_val * e1_val - 4 * e2_val;
                if let Some(s) = isqrt_i128(disc) {
                    if (e1_val - s) % 2 == 0 && (e1_val + s) % 2 == 0 {
                        let rx1 = (e1_val - s) / 2;
                        let rx2 = (e1_val + s) / 2;
                        if rx1 >= 0 && rx2 >= 0 && (rx2 as u64) <= x_bound {
                            let x1u = rx1 as u64;
                            let x2u = rx2 as u64;
                            if let (Some(p1), Some(p2)) = (curve.lift_x(x1u), curve.lift_x(x2u)) {
                                let sum1 = curve.add(p1, p2);
                                let sum2 = curve.add(p1, curve.neg(p2));
                                let qn = curve.neg(q_pt);
                                if sum1 == q_pt || sum1 == qn || sum2 == q_pt || sum2 == qn {
                                    recovered_pair = Some((x1u, x2u));
                                    verified_ec = true;
                                    break 'pair_loop;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    BivarS3Result {
        r_hg_1,
        r_hg_2,
        hg_cert_1,
        hg_cert_2,
        h1_vanishes_planted,
        h2_vanishes_planted,
        recovered_pair,
        verified_ec,
        lll,
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
    }
}
