//! Exact odd-degree genus-3 hyperelliptic curve arithmetic C_3: Y^2 = F(X) (deg F = 7, monic)
//! over small prime fields F_q (q in [13, 67]), exact zeta-function Jacobian order computation,
//! live Gaudry-Theriault O(q^(4/3)) index calculus (reduced factor base + 1-LP graph merging +
//! exact sparse Gaussian elimination mod N), and matched Jac(C_3)(F_q) Pollard rho baseline.

use std::collections::HashMap;

use crate::fp::{
    add_mod, factor_u64, inv_mod, legendre, mul_mod, neg_mod, sqrt_mod, sub_mod, Poly, Rng,
};

type SparseRelation = (Vec<(usize, u64)>, u64, u64);

#[derive(Clone, Debug)]
pub struct CurveG3 {
    pub q: u64,
    pub f: Poly,
    pub jac_order: u64,
    pub subgroup_order: u64, // large prime N | jac_order
    pub gen: DivG3,
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct DivG3 {
    pub u: Poly,
    pub v: Poly,
}

impl CurveG3 {
    pub fn zero(q: u64) -> DivG3 {
        DivG3 {
            u: Poly::constant(1, q),
            v: Poly::zero(),
        }
    }

    pub fn neg(&self, d: &DivG3) -> DivG3 {
        DivG3 {
            u: d.u.clone(),
            v: d.v.neg(self.q).rem(&d.u, self.q),
        }
    }

    pub fn canonical_neg(&self, d: &DivG3) -> (DivG3, bool) {
        let nd = self.neg(d);
        if (nd.u.c.as_slice(), nd.v.c.as_slice()) < (d.u.c.as_slice(), d.v.c.as_slice()) {
            (nd, true)
        } else {
            (d.clone(), false)
        }
    }

    /// Standard Cantor composition + reduction for odd-degree genus-3 imaginary model (deg u <= 3).
    pub fn add(&self, d1: &DivG3, d2: &DivG3) -> DivG3 {
        let q = self.q;
        let (d1_g, e1, e2) = d1.u.xgcd(&d2.u, q);
        let v_sum = d1.v.add(&d2.v, q);
        let (d_g, c1, c2) = d1_g.xgcd(&v_sum, q);
        let s1 = c1.mul(&e1, q);
        let s2 = c1.mul(&e2, q);
        let s3 = c2;

        let d_sq = d_g.mul(&d_g, q);
        let mut u = d1.u.mul(&d2.u, q).div_exact(&d_sq, q).monic(q);
        let num_v = s1
            .mul(&d1.u, q)
            .mul(&d2.v, q)
            .add(&s2.mul(&d2.u, q).mul(&d1.v, q), q)
            .add(&s3.mul(&d1.v.mul(&d2.v, q).add(&self.f, q), q), q);
        let mut v = num_v.div_exact(&d_g, q).rem(&u, q);

        while u.deg() > 3 {
            let num = self.f.sub(&v.mul(&v, q), q);
            let u_new = num.div_exact(&u, q).monic(q);
            let v_new = v.neg(q).rem(&u_new, q);
            u = u_new;
            v = v_new;
        }
        DivG3 { u, v }
    }

    pub fn scalar_mul(&self, d: &DivG3, mut k: u64) -> DivG3 {
        let mut acc = Self::zero(self.q);
        let mut base = d.clone();
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(&acc, &base);
            }
            base = self.add(&base, &base);
            k >>= 1;
        }
        acc
    }

    pub fn random_divisor(&self, rng: &mut Rng) -> DivG3 {
        let mut acc = Self::zero(self.q);
        for _ in 0..3 {
            let x = loop {
                let cx = rng.range(0, self.q);
                if legendre(self.f.eval(cx, self.q), self.q) >= 0 {
                    break cx;
                }
            };
            let fx = self.f.eval(x, self.q);
            let mut y = sqrt_mod(fx, self.q).unwrap_or(0);
            if y != 0 && (rng.next_u64() & 1) == 1 {
                y = neg_mod(y, self.q);
            }
            let pt = DivG3 {
                u: Poly::from_coeffs(vec![neg_mod(x, self.q), 1], self.q),
                v: Poly::constant(y, self.q),
            };
            acc = self.add(&acc, &pt);
        }
        acc
    }
}

/// Exact Jacobian order of odd-degree genus-3 curve Y^2 = F(X) over F_q (q <= 67)
/// via Frobenius zeta function point counts N_1 = #C(F_q), N_2 = #C(F_{q^2}), N_3 = #C(F_{q^3}).
fn compute_jac_g3_order(q: u64, f: &Poly) -> u64 {
    // 1. N_1 over F_q
    let mut n1 = 1i64; // point at infinity
    for x in 0..q {
        let l = legendre(f.eval(x, q), q);
        n1 += (1 + l) as i64;
    }

    // 2. N_2 over F_{q^2} = F_q[t]/(t^2 - nr) where nr is a quadratic non-residue
    let mut nr = 2u64;
    while legendre(nr, q) != -1 {
        nr += 1;
    }
    let f_coeffs: [u64; 8] = std::array::from_fn(|i| f.coeff(i));

    let mul2 = |a: (u64, u64), b: (u64, u64)| -> (u64, u64) {
        let c0 = add_mod(mul_mod(a.0, b.0, q), mul_mod(nr, mul_mod(a.1, b.1, q), q), q);
        let c1 = add_mod(mul_mod(a.0, b.1, q), mul_mod(a.1, b.0, q), q);
        (c0, c1)
    };
    let mut n2 = 1i64;
    for x0 in 0..q {
        for x1 in 0..q {
            let x = (x0, x1);
            // Horner evaluation of F(x) in F_{q^2}
            let mut y = (f_coeffs[7], 0u64);
            for &c in f_coeffs[..7].iter().rev() {
                y = mul2(y, x);
                y.0 = add_mod(y.0, c, q);
            }
            if y.0 == 0 && y.1 == 0 {
                n2 += 1;
            } else {
                // Element y in F_{q^2}^* is a square iff Norm(y) = y0^2 - nr*y1^2 is a QR in F_q!
                let norm = sub_mod(
                    mul_mod(y.0, y.0, q),
                    mul_mod(nr, mul_mod(y.1, y.1, q), q),
                    q,
                );
                if legendre(norm, q) == 1 {
                    n2 += 2;
                }
            }
        }
    }

    // 3. N_3 over F_{q^3} = F_q[t]/(t^3 + c1*t + c0) irreducible cubic (fast u64 arithmetic for q <= 67)
    let (c1_ir, c0_ir) = find_irreducible_cubic(q);
    let mul3 = |a: [u64; 3], b: [u64; 3]| -> [u64; 3] {
        let d0 = a[0] * b[0];
        let d1 = a[0] * b[1] + a[1] * b[0];
        let d2 = a[0] * b[2] + a[1] * b[1] + a[2] * b[0];
        let d3 = (a[1] * b[2] + a[2] * b[1]) % q;
        let d4 = (a[2] * b[2]) % q;

        let r0 = (d0 + q * q - d3 * c0_ir) % q;
        let r1 = (d1 + 2 * q * q - d3 * c1_ir - d4 * c0_ir) % q;
        let r2 = (d2 + q * q - d4 * c1_ir) % q;
        [r0, r1, r2]
    };

    let norm3 = |y: [u64; 3]| -> u64 {
        let col0 = y;
        let col1 = mul3(y, [0, 1, 0]);
        let col2 = mul3(y, [0, 0, 1]);
        let m0 = (col1[1] * col2[2] + q * q - col1[2] * col2[1]) % q;
        let m1 = (col1[0] * col2[2] + q * q - col1[2] * col2[0]) % q;
        let m2 = (col1[0] * col2[1] + q * q - col1[1] * col2[0]) % q;
        (col0[0] * m0 + q * q - col0[1] * m1 + col0[2] * m2) % q
    };

    let mut leg_tab = vec![0i8; q as usize];
    for (v, slot) in leg_tab.iter_mut().enumerate().skip(1) {
        *slot = legendre(v as u64, q) as i8;
    }

    let mut n3 = 1i64;
    for x0 in 0..q {
        for x1 in 0..q {
            for x2 in 0..q {
                let x = [x0, x1, x2];
                let mut y = [f_coeffs[7], 0, 0];
                for &c in f_coeffs[..7].iter().rev() {
                    y = mul3(y, x);
                    let s = y[0] + c;
                    y[0] = if s >= q { s - q } else { s };
                }
                if y[0] == 0 && y[1] == 0 && y[2] == 0 {
                    n3 += 1;
                } else {
                    let nm = norm3(y) as usize;
                    if leg_tab[nm] == 1 {
                        n3 += 2;
                    }
                }
            }
        }
    }

    let qi = q as i128;
    let s1 = (n1 as i128) - (qi + 1);
    let s2 = (n2 as i128) - (qi * qi + 1);
    let s3 = (n3 as i128) - (qi * qi * qi + 1);
    let a1 = s1;
    let a2 = (s1 * s1 + s2) / 2;
    let a3 = (s1 * s1 * s1 + 3 * s1 * s2 + 2 * s3) / 6;
    let ord = 1 + a1 + a2 + a3 + qi * a2 + qi * qi * a1 + qi * qi * qi;
    ord as u64
}

fn find_irreducible_cubic(q: u64) -> (u64, u64) {
    for c1 in 0..q {
        for c0 in 1..q {
            let mut has_root = false;
            for x in 0..q {
                let val = add_mod(
                    add_mod(mul_mod(mul_mod(x, x, q), x, q), mul_mod(c1, x, q), q),
                    c0,
                    q,
                );
                if val == 0 {
                    has_root = true;
                    break;
                }
            }
            if !has_root {
                return (c1, c0);
            }
        }
    }
    unreachable!("every F_q has an irreducible cubic");
}

/// Generate a smooth odd-degree genus-3 curve over F_q with verified Jacobian order and
/// a large prime-order subgroup N > q^3 / 4.
pub fn generate_genus3_curve(q: u64, rng: &mut Rng) -> CurveG3 {
    loop {
        let coeffs = vec![
            rng.range(1, q),
            rng.range(0, q),
            rng.range(0, q),
            rng.range(0, q),
            rng.range(0, q),
            rng.range(0, q),
            0,
            1,
        ];
        let f = Poly::from_coeffs(coeffs, q);
        if !f.is_squarefree(q) {
            continue;
        }
        let jac_order = compute_jac_g3_order(q, &f);
        let factors = factor_u64(jac_order);
        let largest_prime = factors.iter().map(|&(pr, _)| pr).max().unwrap_or(1);
        if largest_prime <= (q * q * q) / 2 {
            continue;
        }
        let cofactor = jac_order / largest_prime;
        let tmp = CurveG3 {
            q,
            f: f.clone(),
            jac_order,
            subgroup_order: largest_prime,
            gen: CurveG3::zero(q),
        };
        // Verify exact Jacobian order on 3 random divisors and find a generator of order largest_prime
        let mut order_ok = true;
        let mut found_gen = None;
        for _ in 0..8 {
            let d = tmp.random_divisor(rng);
            if tmp.scalar_mul(&d, jac_order) != CurveG3::zero(q) {
                order_ok = false;
                break;
            }
            let g_cand = tmp.scalar_mul(&d, cofactor);
            if g_cand != CurveG3::zero(q)
                && tmp.scalar_mul(&g_cand, largest_prime) == CurveG3::zero(q)
                && found_gen.is_none()
            {
                found_gen = Some(g_cand);
            }
        }
        if order_ok {
            if let Some(gen) = found_gen {
                return CurveG3 {
                    q,
                    f,
                    jac_order,
                    subgroup_order: largest_prime,
                    gen,
                };
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct GtResult {
    pub fb_size: usize,
    pub full_fb_size: usize,
    pub direct_smooth: usize,
    pub lp_merged: usize,
    pub cantor_ops: u64,
    pub la_ops: u64,
    pub total_gae: f64,
    pub recovered_k: u64,
    pub verified: bool,
}

/// Sparse Gaussian elimination over F_N on rows `(sparse_vec: Vec<(usize, u64)>, a: u64, b: u64)`.
/// Finds a nontrivial linear combination with zero factor-base vector and nonzero `b_comb`,
/// returning `Some((k, la_ops))` where `k = -a_comb / b_comb mod N`.
fn solve_sparse_relations_mod_n(
    rows: &[SparseRelation],
    n: u64,
    curve: &CurveG3,
    target_q: &DivG3,
) -> Option<(u64, u64)> {
    // Pivot table: col -> (normalized sparse row with pivot col = 1, a, b)
    let mut pivots: HashMap<usize, SparseRelation> = HashMap::new();
    let mut la_ops = 0u64;

    for (raw_vec, raw_a, raw_b) in rows {
        let mut row: HashMap<usize, u64> = HashMap::new();
        for &(col, val) in raw_vec {
            let v = val % n;
            if v != 0 {
                let entry = row.entry(col).or_insert(0);
                *entry = add_mod(*entry, v, n);
                if *entry == 0 {
                    row.remove(&col);
                }
            }
        }
        let mut a = *raw_a % n;
        let mut b = *raw_b % n;

        while let Some(&pivot_col) = row.keys().min() {
            let coeff = row[&pivot_col];
            if let Some((prow, pa, pb)) = pivots.get(&pivot_col) {
                for &(c, pv) in prow {
                    let prod = mul_mod(coeff, pv, n);
                    la_ops += 1;
                    let entry = row.entry(c).or_insert(0);
                    *entry = sub_mod(*entry, prod, n);
                    if *entry == 0 {
                        row.remove(&c);
                    }
                }
                a = sub_mod(a, mul_mod(coeff, *pa, n), n);
                b = sub_mod(b, mul_mod(coeff, *pb, n), n);
                la_ops += 2;
            } else {
                // Insert normalized pivot row
                let inv = inv_mod(coeff, n)?;
                let mut norm: Vec<(usize, u64)> = row
                    .into_iter()
                    .map(|(c, v)| {
                        la_ops += 1;
                        (c, mul_mod(v, inv, n))
                    })
                    .collect();
                norm.sort_unstable_by_key(|&(c, _)| c);
                a = mul_mod(a, inv, n);
                b = mul_mod(b, inv, n);
                la_ops += 2;
                pivots.insert(pivot_col, (norm, a, b));
                row = HashMap::new();
                break;
            }
        }

        if row.is_empty() && b != 0 {
            if let Some(inv_b) = inv_mod(b, n) {
                let k = mul_mod(neg_mod(a, n), inv_b, n);
                if curve.scalar_mul(&curve.gen, k) == *target_q {
                    return Some((k, la_ops));
                }
            }
        }
    }
    None
}

/// Live Gaudry-Theriault O(q^(4/3)) index calculus on odd-degree genus-3 Jac(C_3)(F_q):
/// reduced factor base F_B (size ~ q^(2/3)) + 1-large-prime graph merging + exact sparse LA mod N.
pub fn gaudry_theriault_g3(curve: &CurveG3, target_q: &DivG3, seed: u64) -> GtResult {
    let q = curve.q;
    let n = curve.subgroup_order;
    let half_q = (q - 1) >> 1;

    // Enumerate all canonical degree-1 points (x, y_canon) on C_3(F_q) with y != 0 (Weierstrass points
    // are 2-torsion and drop out mod odd prime N!).
    let mut all_x: Vec<(u64, u64)> = Vec::new();
    for x in 0..q {
        let fx = curve.f.eval(x, q);
        if fx == 0 {
            continue;
        }
        if let Some(mut y) = sqrt_mod(fx, q) {
            if y > half_q {
                y = neg_mod(y, q);
            }
            all_x.push((x, y));
        }
    }
    let full_fb_size = all_x.len();
    // Theriault reduced factor base: B ~ ceil(1.25 * q^(2/3)) capped below full_fb_size
    let b_target = ((1.25 * (q as f64).powf(2.0 / 3.0)).ceil() as usize)
        .max(4)
        .min(full_fb_size.saturating_sub(2).max(4));
    let mut fb_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(b_target);
    let mut lp_canon: HashMap<u64, u64> = HashMap::with_capacity(full_fb_size);
    for (i, &(x, yc)) in all_x.iter().enumerate() {
        if i < b_target {
            fb_map.insert(x, (i, yc));
        } else {
            lp_canon.insert(x, yc);
        }
    }
    let fb_size = fb_map.len();

    let mut rng = Rng::new(seed);
    let mut relations: Vec<SparseRelation> = Vec::with_capacity(fb_size + 16);
    // 1-LP graph: large_prime_x -> (canonical_sign_rel: sparse_vec, a, b)
    let mut lp_table: HashMap<u64, SparseRelation> = HashMap::new();

    let mut cantor_ops = 0u64;
    let mut direct_smooth = 0usize;
    let mut lp_merged = 0usize;

    // Precompute W=16 random walk steps for fast incremental Cantor stepping
    const W: usize = 16;
    let mut step_d = Vec::with_capacity(W);
    let mut step_a = [0u64; W];
    let mut step_b = [0u64; W];
    for i in 0..W {
        let ai = rng.range(1, n);
        let bi = rng.range(1, n);
        let di = curve.add(
            &curve.scalar_mul(&curve.gen, ai),
            &curve.scalar_mul(target_q, bi),
        );
        step_d.push(di);
        step_a[i] = ai;
        step_b[i] = bi;
    }

    let mut cur_a = rng.range(1, n);
    let mut cur_b = rng.range(1, n);
    let mut cur_d = curve.add(
        &curve.scalar_mul(&curve.gen, cur_a),
        &curve.scalar_mul(target_q, cur_b),
    );
    let mut batch_target = fb_size + 4;

    loop {
        if cur_d.u.deg() >= 1 {
            if let Some(roots) = cur_d.u.split_roots_complete(q, &mut rng) {
                let mut vec_fb: Vec<(usize, u64)> = Vec::with_capacity(3);
                let mut lps: Vec<(u64, bool)> = Vec::with_capacity(3);
                for &rx in &roots {
                    let yr = cur_d.v.eval(rx, q);
                    if yr == 0 {
                        // Weierstrass 2-torsion point: 2*[P - inf] = 0, so in odd prime order N
                        // subgroup, multiply relation by 2 or note its log mod N is 0!
                        continue;
                    }
                    if let Some(&(idx, yc)) = fb_map.get(&rx) {
                        let coeff = if yr == yc { 1u64 } else { n - 1 };
                        vec_fb.push((idx, coeff));
                    } else if let Some(&yc) = lp_canon.get(&rx) {
                        lps.push((rx, yr == yc));
                    }
                }
                if lps.is_empty() && !vec_fb.is_empty() {
                    // Direct full smooth relation! Multiply by 2 mod N to absorb any 2-torsion Weierstrass pts
                    let v2: Vec<(usize, u64)> =
                        vec_fb.iter().map(|&(i, c)| (i, mul_mod(2, c, n))).collect();
                    relations.push((v2, mul_mod(2, cur_a, n), mul_mod(2, cur_b, n)));
                    direct_smooth += 1;
                } else if lps.len() == 1 {
                    // 1-Large-Prime partial relation! Normalize sign so LP has coefficient +2 mod N
                    let (lx, lpos) = lps[0];
                    let mult = if lpos { 2u64 } else { n - 2 };
                    let v_norm: Vec<(usize, u64)> =
                        vec_fb.iter().map(|&(i, c)| (i, mul_mod(mult, c, n))).collect();
                    let a_norm = mul_mod(mult, cur_a, n);
                    let b_norm = mul_mod(mult, cur_b, n);
                    if let Some((prev_v, prev_a, prev_b)) = lp_table.get(&lx) {
                        // Subtract previous partial to eliminate the large prime lx!
                        let mut merged = v_norm;
                        for &(i, c) in prev_v {
                            merged.push((i, neg_mod(c, n)));
                        }
                        let ma = sub_mod(a_norm, *prev_a, n);
                        let mb = sub_mod(b_norm, *prev_b, n);
                        if !merged.is_empty() || mb != 0 {
                            relations.push((merged, ma, mb));
                            lp_merged += 1;
                        }
                    } else {
                        lp_table.insert(lx, (v_norm, a_norm, b_norm));
                    }
                }
            }
        }

        if relations.len() >= batch_target {
            if let Some((k, la_ops)) = solve_sparse_relations_mod_n(&relations, n, curve, target_q) {
                let verified = curve.scalar_mul(&curve.gen, k) == *target_q;
                // Count total GAE: 1 Cantor op + (la_ops / 30.0) in group-addition equivalents
                let total_gae = cantor_ops as f64 + (la_ops as f64) / 30.0;
                return GtResult {
                    fb_size,
                    full_fb_size,
                    direct_smooth,
                    lp_merged,
                    cantor_ops,
                    la_ops,
                    total_gae,
                    recovered_k: k,
                    verified,
                };
            }
            batch_target += 4;
        }

        let idx = (rng.next_u64() as usize) & (W - 1);
        cur_d = curve.add(&cur_d, &step_d[idx]);
        cur_a = add_mod(cur_a, step_a[idx], n);
        cur_b = add_mod(cur_b, step_b[idx], n);
        cantor_ops += 1;
    }
}

#[derive(Clone, Debug)]
pub struct G3RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub cantor_ops: u64,
}

/// Matched cycle-free W=16 negation Pollard rho on Jac(C_3)(F_q) subgroup of prime order N.
pub fn pollard_rho_g3(curve: &CurveG3, target_q: &DivG3, seed: u64) -> G3RhoResult {
    const W: usize = 16;
    let n = curve.subgroup_order;
    let mut rng = Rng::new(seed);
    let mut total_ops = 0u64;

    loop {
        let mut r_divs = Vec::with_capacity(W);
        let mut r_a = [0u64; W];
        let mut r_b = [0u64; W];
        for i in 0..W {
            let ai = rng.range(1, n);
            let bi = rng.range(1, n);
            let di = curve.add(
                &curve.scalar_mul(&curve.gen, ai),
                &curve.scalar_mul(target_q, bi),
            );
            r_divs.push(di);
            r_a[i] = ai;
            r_b[i] = bi;
        }

        let bucket = |d: &DivG3| -> usize { (d.u.coeff(0) as usize) & (W - 1) };

        let step = |d: &DivG3, a: u64, b: u64, ops: &mut u64| -> (DivG3, u64, u64) {
            let (cd, fl) = curve.canonical_neg(d);
            let (ca, cb) = if fl {
                (neg_mod(a, n), neg_mod(b, n))
            } else {
                (a, b)
            };
            let idx = bucket(&cd);
            let nd = curve.add(&cd, &r_divs[idx]);
            *ops += 1;
            let (ncd, nfl) = curve.canonical_neg(&nd);
            if nfl && bucket(&ncd) == idx {
                let dd = curve.add(&cd, &cd);
                *ops += 1;
                let da = add_mod(ca, ca, n);
                let db = add_mod(cb, cb, n);
                let (dcd, dfl) = curve.canonical_neg(&dd);
                if dfl {
                    (dcd, neg_mod(da, n), neg_mod(db, n))
                } else {
                    (dcd, da, db)
                }
            } else {
                let na = add_mod(ca, r_a[idx], n);
                let nb = add_mod(cb, r_b[idx], n);
                if nfl {
                    (ncd, neg_mod(na, n), neg_mod(nb, n))
                } else {
                    (ncd, na, nb)
                }
            }
        };

        let a0 = rng.range(1, n);
        let b0 = rng.range(1, n);
        let d0 = curve.add(
            &curve.scalar_mul(&curve.gen, a0),
            &curve.scalar_mul(target_q, b0),
        );
        let (mut tx, mut ta, mut tb) = {
            let (cd, fl) = curve.canonical_neg(&d0);
            if fl {
                (cd, neg_mod(a0, n), neg_mod(b0, n))
            } else {
                (cd, a0, b0)
            }
        };
        let (mut hx, mut ha, mut hb) = step(&tx, ta, tb, &mut total_ops);

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = (8.0 * (n as f64).sqrt()).ceil() as u64 + 64;
        let mut iter_steps = 0u64;
        let mut hit = false;
        while iter_steps < max_steps {
            if tx == hx {
                hit = true;
                break;
            }
            if power == lam {
                tx = hx.clone();
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let next = step(&hx, ha, hb, &mut total_ops);
            hx = next.0;
            ha = next.1;
            hb = next.2;
            lam += 1;
            iter_steps += 1;
        }

        if hit {
            for sign in [1u64, n - 1] {
                let da = sub_mod(ta, mul_mod(sign, ha, n), n);
                let db = sub_mod(mul_mod(sign, hb, n), tb, n);
                if db != 0 {
                    if let Some(inv_db) = inv_mod(db, n) {
                        let k = mul_mod(da, inv_db, n);
                        if curve.scalar_mul(&curve.gen, k) == *target_q {
                            return G3RhoResult {
                                recovered_k: k,
                                verified: true,
                                cantor_ops: total_ops,
                            };
                        }
                    }
                }
            }
        }
    }
}
