/// Genus-3 imaginary hyperelliptic curves C_3: y^2 = f_7(x) over F_p:
/// exact Cantor Mumford arithmetic, Weil-bounded order certification,
/// genus-3 Riemann-Roch dimension / Weierstrass gap verification,
/// live Gaudry-Theriault Mumford index calculus (with Markowitz sparse Gauss over F_N),
/// and matched Jac(C_3) Pollard rho.
use std::collections::HashMap;
use std::time::Instant;

use crate::fp::{
    add_mod, inv_mod, is_prime_u64, isqrt_u64, legendre, mul_mod, neg_mod, poly_add, poly_deg,
    poly_deriv, poly_div_rem, poly_eval, poly_ext_gcd, poly_gcd, poly_make_monic, poly_mul,
    poly_neg, poly_rem, poly_split_roots, poly_splits_distinct_fp, poly_sub, sqrt_mod, sub_mod,
    SplitMix64,
};

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct MumfordDiv {
    pub u: Vec<u64>,
    pub v: Vec<u64>,
}

impl MumfordDiv {
    pub fn zero() -> Self {
        Self {
            u: vec![1u64],
            v: Vec::new(),
        }
    }

    pub fn is_zero(&self) -> bool {
        self.u.len() == 1 && self.u[0] == 1 && self.v.is_empty()
    }
}

#[derive(Clone, Debug)]
pub struct Hyp3Curve {
    pub p: u64,
    pub f7: Vec<u64>,
    pub n: u64,
    pub g: MumfordDiv,
}

impl Hyp3Curve {
    pub fn is_valid_div(&self, d: &MumfordDiv) -> bool {
        let deg_u = poly_deg(&d.u);
        if !(0..=3).contains(&deg_u) {
            return false;
        }
        if *d.u.last().unwrap_or(&0) != 1 {
            return false;
        }
        if poly_deg(&d.v) >= deg_u {
            return false;
        }
        let mut ops = 0u64;
        let v2 = poly_mul(&d.v, &d.v, self.p, &mut ops);
        let diff = poly_sub(&v2, &self.f7, self.p, &mut ops);
        poly_rem(&diff, &d.u, self.p, &mut ops).is_empty()
    }

    pub fn neg(&self, d: &MumfordDiv, field_ops: &mut u64) -> MumfordDiv {
        if d.is_zero() {
            return d.clone();
        }
        let nv = poly_neg(&d.v, self.p, field_ops);
        let rv = poly_rem(&nv, &d.u, self.p, field_ops);
        MumfordDiv {
            u: d.u.clone(),
            v: rv,
        }
    }

    /// Cantor's composition + reduction algorithm for genus g = 3 (y^2 = f_7(x)).
    pub fn add(
        &self,
        d1: &MumfordDiv,
        d2: &MumfordDiv,
        cantor_ops: &mut u64,
        field_ops: &mut u64,
    ) -> MumfordDiv {
        if d1.is_zero() {
            return d2.clone();
        }
        if d2.is_zero() {
            return d1.clone();
        }
        *cantor_ops += 1;
        let p = self.p;

        // 1. Extended GCD(u1, u2)
        let (g1, e1, e2) = poly_ext_gcd(&d1.u, &d2.u, p, field_ops);
        // 2. Extended GCD(g1, v1 + v2)
        let v_sum = poly_add(&d1.v, &d2.v, p, field_ops);
        let (d, c1, c2) = poly_ext_gcd(&g1, &v_sum, p, field_ops);

        let s1 = poly_mul(&c1, &e1, p, field_ops);
        let s2 = poly_mul(&c1, &e2, p, field_ops);
        let s3 = c2;

        // 3. Composition
        let u12 = poly_mul(&d1.u, &d2.u, p, field_ops);
        let d2_poly = poly_mul(&d, &d, p, field_ops);
        let (mut u, rem_u) = poly_div_rem(&u12, &d2_poly, p, field_ops);
        debug_assert!(rem_u.is_empty());
        u = poly_make_monic(&u, p, field_ops);

        let term1 = poly_mul(&poly_mul(&s1, &d1.u, p, field_ops), &d2.v, p, field_ops);
        let term2 = poly_mul(&poly_mul(&s2, &d2.u, p, field_ops), &d1.v, p, field_ops);
        let v1v2_f = poly_add(&poly_mul(&d1.v, &d2.v, p, field_ops), &self.f7, p, field_ops);
        let term3 = poly_mul(&s3, &v1v2_f, p, field_ops);
        let num_v = poly_add(&poly_add(&term1, &term2, p, field_ops), &term3, p, field_ops);
        let (v_div, rem_v) = poly_div_rem(&num_v, &d, p, field_ops);
        debug_assert!(rem_v.is_empty());
        let mut v = poly_rem(&v_div, &u, p, field_ops);

        // 4. Reduction while deg(u) > 3
        while poly_deg(&u) > 3 {
            let v2 = poly_mul(&v, &v, p, field_ops);
            let num = poly_sub(&self.f7, &v2, p, field_ops);
            let (u_next_raw, rem) = poly_div_rem(&num, &u, p, field_ops);
            debug_assert!(rem.is_empty());
            let u_next = poly_make_monic(&u_next_raw, p, field_ops);
            let nv = poly_neg(&v, p, field_ops);
            let v_next = poly_rem(&nv, &u_next, p, field_ops);
            u = u_next;
            v = v_next;
        }
        MumfordDiv { u, v }
    }

    pub fn mul(
        &self,
        mut k: u64,
        base: &MumfordDiv,
        cantor_ops: &mut u64,
        field_ops: &mut u64,
    ) -> MumfordDiv {
        let mut acc = MumfordDiv::zero();
        let mut cur = base.clone();
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(&acc, &cur, cantor_ops, field_ops);
            }
            cur = self.add(&cur, &cur, cantor_ops, field_ops);
            k >>= 1;
        }
        acc
    }

    /// Exact genus-3 Riemann-Roch dimension check for L(m(O)), m = 0..=10.
    /// Basis monomials x^a (pole 2a) and x^b y (pole 2b + 7) have strictly distinct pole orders.
    pub fn verify_rr_dims_and_gaps(&self) -> (bool, Vec<usize>, Vec<usize>) {
        let mut dims = Vec::with_capacity(11);
        let mut gaps = Vec::new();
        for m in 0..=10usize {
            let mut count = 0usize;
            for a in 0..=5 {
                if 2 * a <= m {
                    count += 1;
                }
            }
            for b in 0..=3 {
                if 2 * b + 7 <= m {
                    count += 1;
                }
            }
            if m > 0 && count == dims[m - 1] {
                gaps.push(m);
            }
            dims.push(count);
        }
        let expected_dims = vec![1, 1, 2, 2, 3, 3, 4, 5, 6, 7, 8];
        let expected_gaps = vec![1, 3, 5];
        let mut ok = dims == expected_dims && gaps == expected_gaps;
        // Also verify L(m(O)) formula dim = m + 1 - 3 for m >= 6
        for (m, &d) in dims.iter().enumerate().skip(6) {
            if d != m + 1 - 3 {
                ok = false;
            }
        }
        (ok, dims, gaps)
    }
}

/// Evaluate f7(x) in F_{p^2} = F_p[w]/(w^2 - non_res) and return its norm in F_p.
fn eval_f7_fp2_norm(f7: &[u64], x0: u64, x1: u64, d_nr: u64, p: u64) -> u64 {
    let mut r0 = 0u64;
    let mut r1 = 0u64;
    for &c in f7.iter().rev() {
        // (r0 + r1 w) * (x0 + x1 w) + c
        let nr0 = add_mod(
            add_mod(
                mul_mod(r0, x0, p),
                mul_mod(d_nr, mul_mod(r1, x1, p), p),
                p,
            ),
            c,
            p,
        );
        let nr1 = add_mod(mul_mod(r0, x1, p), mul_mod(r1, x0, p), p);
        r0 = nr0;
        r1 = nr1;
    }
    // Norm = r0^2 - d_nr * r1^2
    sub_mod(mul_mod(r0, r0, p), mul_mod(d_nr, mul_mod(r1, r1, p), p), p)
}

/// Exact point counts #C_3(F_p) and #C_3(F_{p^2}) for y^2 = f7(x).
fn count_c3_fp_fp2(f7: &[u64], p: u64) -> (i64, i64) {
    let mut dummy = 0u64;
    let mut m1 = 1i64; // point at infinity
    for x in 0..p {
        let fx = poly_eval(f7, x, p, &mut dummy);
        m1 += 1 + i64::from(legendre(fx, p));
    }
    let mut d_nr = 2u64;
    while legendre(d_nr, p) != -1 {
        d_nr += 1;
    }
    // Precompute Legendre table mod p
    let mut leg_tab = vec![0i8; p as usize];
    for x in 1..p {
        leg_tab[x as usize] = legendre(x, p);
    }
    let mut m2 = 1i64;
    for x0 in 0..p {
        for x1 in 0..p {
            let norm = eval_f7_fp2_norm(f7, x0, x1, d_nr, p);
            if norm == 0 {
                // In F_{p^2}, norm == 0 iff value == 0
                m2 += 1;
            } else {
                // Element in F_{p^2}^* is a square iff its norm in F_p^* is a square
                m2 += 1 + i64::from(leg_tab[norm as usize]);
            }
        }
    }
    (m1, m2)
}

/// Construct a random non-identity reduced divisor on C_3(F_p) as sum of <= 3 F_p-points.
fn random_divisor(curve: &Hyp3Curve, rng: &mut SplitMix64) -> Option<MumfordDiv> {
    let p = curve.p;
    let mut c_ops = 0u64;
    let mut f_ops = 0u64;
    let mut pts = Vec::new();
    for x in 0..p {
        let fx = poly_eval(&curve.f7, x, p, &mut f_ops);
        if fx != 0 && legendre(fx, p) == 1 {
            if let Some(y) = sqrt_mod(fx, p) {
                pts.push((x, y));
            }
        }
    }
    if pts.len() < 3 {
        return None;
    }
    let mut acc = MumfordDiv::zero();
    for _ in 0..3 {
        let (x, y) = pts[rng.gen_range(pts.len() as u64) as usize];
        let y_signed = if rng.next_u64() & 1 == 0 { y } else { p - y };
        let d1 = MumfordDiv {
            u: vec![neg_mod(x, p), 1u64],
            v: vec![y_signed],
        };
        acc = curve.add(&acc, &d1, &mut c_ops, &mut f_ops);
    }
    if acc.is_zero() {
        None
    } else {
        Some(acc)
    }
}

/// Certify prime order N = |Jac(C_3)(F_p)| via exact (e1, e2) + Weil-bounded BSGS on e3.
fn certify_hyp3_prime_order(
    p: u64,
    f7: &[u64],
    rng: &mut SplitMix64,
) -> Option<Hyp3Curve> {
    let mut ops = 0u64;
    // Reject if f7 has any F_p root (2-torsion => even order) or is not squarefree
    for x in 0..p {
        if poly_eval(f7, x, p, &mut ops) == 0 {
            return None;
        }
    }
    let df7 = poly_deriv(f7, p, &mut ops);
    if poly_deg(&poly_gcd(f7, &df7, p, &mut ops)) > 0 {
        return None;
    }

    let (m1, m2) = count_c3_fp_fp2(f7, p);
    let p_i = i64::try_from(p).unwrap();
    let e1 = p_i + 1 - m1;
    let t2 = p_i * p_i + 1 - m2;
    let num_e2 = e1 * e1 - t2;
    if num_e2 % 2 != 0 {
        return None;
    }
    let e2 = num_e2 / 2;
    let n0 = (i128::from(p) * i128::from(p) * i128::from(p) + 1)
        - i128::from(e1) * (i128::from(p) * i128::from(p) + 1)
        + i128::from(e2) * (i128::from(p) + 1);
    let b3 = (20.0 * (p as f64).powf(1.5)).ceil() as i128 + 2;
    if n0 <= b3 + 2 {
        return None;
    }

    let tmp = Hyp3Curve {
        p,
        f7: f7.to_vec(),
        n: 0,
        g: MumfordDiv::zero(),
    };
    let g_div = random_divisor(&tmp, rng)?;
    let mut c_ops = 0u64;
    let mut f_ops = 0u64;
    let m = isqrt_u64((2 * b3) as u64) + 1;
    let mut baby: HashMap<MumfordDiv, u64> = HashMap::with_capacity((m + 1) as usize);
    let mut cur = MumfordDiv::zero();
    for j in 0..=m {
        baby.entry(cur.clone()).or_insert(j);
        cur = tmp.add(&cur, &g_div, &mut c_ops, &mut f_ops);
    }
    let step = tmp.mul(m, &g_div, &mut c_ops, &mut f_ops);
    let low = (n0 - b3) as u64;
    let mut gamma = tmp.mul(low, &g_div, &mut c_ops, &mut f_ops);
    let max_i = ((2 * b3) as u64) / m + 2;
    for i in 0..=max_i {
        let target = tmp.neg(&gamma, &mut f_ops);
        if let Some(&j) = baby.get(&target) {
            let cand = low + i * m + j;
            if i128::from(cand) >= n0 - b3
                && i128::from(cand) <= n0 + b3
                && i128::from(cand) > 2 * b3
                && is_prime_u64(cand)
                && tmp.mul(cand, &g_div, &mut c_ops, &mut f_ops).is_zero()
            {
                return Some(Hyp3Curve {
                    p,
                    f7: f7.to_vec(),
                    n: cand,
                    g: g_div,
                });
            }
        }
        gamma = tmp.add(&gamma, &step, &mut c_ops, &mut f_ops);
    }
    None
}

/// Generate a prime-order genus-3 hyperelliptic curve C_3: y^2 = x^7 + c5 x^5 + ... + c0 over F_p.
pub fn generate_prime_order_hyp3(p: u64, rng: &mut SplitMix64) -> Hyp3Curve {
    loop {
        let mut f7 = vec![0u64; 8];
        for slot in f7.iter_mut().take(6) {
            *slot = rng.gen_range(p);
        }
        f7[6] = 0; // depress x^6 term
        f7[7] = 1;
        if let Some(curve) = certify_hyp3_prime_order(p, &f7, rng) {
            return curve;
        }
    }
}

#[derive(Clone, Debug)]
pub struct Hyp3DlpResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub relations_collected: usize,
    pub walk_steps: u64,
    pub cantor_ops: u64,
    pub field_ops: u64,
    pub linalg_ops: u64,
    pub total_ops: u64,
    pub wall_ns: u64,
}

type SparseAugRow = (Vec<(usize, u64)>, u64, u64);

/// Markowitz sparse Gaussian elimination over F_N on augmented sparse rows (FB cols | a, b)
/// to find a zero-FB row with b != 0 and recover k = (-a) * b^{-1} mod N.
fn markowitz_sparse_recover(
    mut rows: Vec<SparseAugRow>,
    n_cols: usize,
    n_mod: u64,
    curve: &Hyp3Curve,
    q: &MumfordDiv,
) -> (Option<u64>, u64) {
    let mut ops = 0u64;
    let n_rows = rows.len();
    let mut used_row = vec![false; n_rows];
    let mut active_col = vec![true; n_cols];
    let mut col_weight = vec![0usize; n_cols];
    for (r_entries, _, _) in &rows {
        for &(c, v) in r_entries {
            if v != 0 {
                col_weight[c] += 1;
            }
        }
    }

    for _step in 0..n_cols {
        // Pick active column with smallest nonzero weight (> 0)
        let mut best_col = None;
        let mut best_w = usize::MAX;
        for (c, &w) in col_weight.iter().enumerate() {
            if active_col[c] && w > 0 && w < best_w {
                best_w = w;
                best_col = Some(c);
                if w == 1 {
                    break;
                }
            }
        }
        let Some(pcol) = best_col else {
            break;
        };
        active_col[pcol] = false;

        // Pick sparsest unused row containing pcol
        let mut pivot_row = None;
        let mut pivot_len = usize::MAX;
        for (r, (entries, _, _)) in rows.iter().enumerate() {
            if used_row[r] {
                continue;
            }
            if entries.binary_search_by_key(&pcol, |&(c, _)| c).is_ok()
                && entries.len() < pivot_len
            {
                pivot_len = entries.len();
                pivot_row = Some(r);
            }
        }
        let Some(pr) = pivot_row else {
            continue;
        };
        used_row[pr] = true;
        // Decrement column weights for pivot row
        for &(c, _) in &rows[pr].0 {
            col_weight[c] = col_weight[c].saturating_sub(1);
        }
        if best_w == 1 {
            // Singleton column: no other row touches pcol, just drop pivot row!
            continue;
        }

        let pv_val = {
            let idx = rows[pr].0.binary_search_by_key(&pcol, |&(c, _)| c).unwrap();
            rows[pr].0[idx].1
        };
        let inv_pv = inv_mod(pv_val, n_mod).unwrap();
        ops += 10;
        let pivot_entries = rows[pr].0.clone();
        let pivot_a = rows[pr].1;
        let pivot_b = rows[pr].2;

        // Eliminate pcol from all remaining unused rows
        for r in 0..n_rows {
            if used_row[r] {
                continue;
            }
            let Ok(pos) = rows[r].0.binary_search_by_key(&pcol, |&(c, _)| c) else {
                continue;
            };
            let rv = rows[r].0[pos].1;
            let factor = mul_mod(rv, inv_pv, n_mod);
            ops += 1;

            // Update column weights before replacing rows[r].0
            for &(c, _) in &rows[r].0 {
                col_weight[c] = col_weight[c].saturating_sub(1);
            }

            // Sparse sorted merge: rows[r].0 - factor * pivot_entries
            let mut merged = Vec::with_capacity(rows[r].0.len() + pivot_entries.len());
            let mut i = 0usize;
            let mut j = 0usize;
            let old = &rows[r].0;
            while i < old.len() && j < pivot_entries.len() {
                let (ci, vi) = old[i];
                let (cj, vj) = pivot_entries[j];
                if ci < cj {
                    merged.push((ci, vi));
                    i += 1;
                } else if cj < ci {
                    let nv = neg_mod(mul_mod(factor, vj, n_mod), n_mod);
                    ops += 2;
                    if nv != 0 {
                        merged.push((cj, nv));
                    }
                    j += 1;
                } else {
                    let nv = sub_mod(vi, mul_mod(factor, vj, n_mod), n_mod);
                    ops += 2;
                    if nv != 0 {
                        merged.push((ci, nv));
                    }
                    i += 1;
                    j += 1;
                }
            }
            while i < old.len() {
                merged.push(old[i]);
                i += 1;
            }
            while j < pivot_entries.len() {
                let (cj, vj) = pivot_entries[j];
                let nv = neg_mod(mul_mod(factor, vj, n_mod), n_mod);
                ops += 2;
                if nv != 0 {
                    merged.push((cj, nv));
                }
                j += 1;
            }

            for &(c, _) in &merged {
                col_weight[c] += 1;
            }
            rows[r].0 = merged;
            rows[r].1 = sub_mod(rows[r].1, mul_mod(factor, pivot_a, n_mod), n_mod);
            rows[r].2 = sub_mod(rows[r].2, mul_mod(factor, pivot_b, n_mod), n_mod);
            ops += 4;

            // Early exit as soon as a zero-FB row yields a verified DLP!
            if rows[r].0.is_empty() && rows[r].2 != 0 {
                if let Some(inv_b) = inv_mod(rows[r].2, n_mod) {
                    let k_cand = mul_mod(neg_mod(rows[r].1, n_mod), inv_b, n_mod);
                    let mut c_chk = 0u64;
                    let mut f_chk = 0u64;
                    if curve.mul(k_cand, &curve.g, &mut c_chk, &mut f_chk) == *q {
                        return (Some(k_cand), ops);
                    }
                }
            }
        }
    }

    // Final scan of all remaining empty rows
    for (r, (entries, a_val, b_val)) in rows.iter().enumerate() {
        if !used_row[r] && entries.is_empty() && *b_val != 0 {
            if let Some(inv_b) = inv_mod(*b_val, n_mod) {
                let k_cand = mul_mod(neg_mod(*a_val, n_mod), inv_b, n_mod);
                let mut c_chk = 0u64;
                let mut f_chk = 0u64;
                if curve.mul(k_cand, &curve.g, &mut c_chk, &mut f_chk) == *q {
                    return (Some(k_cand), ops);
                }
            }
        }
    }
    (None, ops)
}

fn hash_mumford(d: &MumfordDiv) -> usize {
    let mut h = 0x517c_c1b7_2722_0a95u64;
    for &c in &d.u {
        h = h.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ c;
    }
    for &c in &d.v {
        h = h.wrapping_mul(0xbf58_476d_1ce4_e5b9) ^ c;
    }
    ((h ^ (h >> 32)) as usize) & 15
}

/// Build W=16 Teske step table T_j = [a_j]G + [b_j]Q in O(W) Cantor additions (16 additions total).
fn build_teske_table_fast(
    curve: &Hyp3Curve,
    q: &MumfordDiv,
    cantor_ops: &mut u64,
    field_ops: &mut u64,
    rng: &mut SplitMix64,
) -> Vec<(MumfordDiv, u64, u64)> {
    let n = curve.n;
    let mut tab: Vec<(MumfordDiv, u64, u64)> = Vec::with_capacity(16);
    tab.push((curve.g.clone(), 1u64, 0u64));
    tab.push((q.clone(), 0u64, 1u64));
    while tab.len() < 16 {
        let i = rng.gen_range(tab.len() as u64) as usize;
        let j = rng.gen_range(tab.len() as u64) as usize;
        let d = curve.add(&tab[i].0, &tab[j].0, cantor_ops, field_ops);
        let a = add_mod(tab[i].1, tab[j].1, n);
        let b = add_mod(tab[i].2, tab[j].2, n);
        tab.push((d, a, b));
    }
    tab
}

/// Live Gaudry-Theriault Mumford index calculus on Jac(C_3)(F_p).
pub fn hyp3_gaudry_dlp(
    curve: &Hyp3Curve,
    q: &MumfordDiv,
    excess_relations: usize,
    rng: &mut SplitMix64,
) -> Hyp3DlpResult {
    let t0 = Instant::now();
    let p = curve.p;
    let n = curve.n;

    // Build factor base: canonical (x, min(y, p-y)) for each x with f7(x) a square.
    let mut x_to_col: Vec<Option<(usize, u64)>> = vec![None; p as usize];
    let mut fb_size = 0usize;
    let mut setup_ops = 0u64;
    for x in 0..p {
        let fx = poly_eval(&curve.f7, x, p, &mut setup_ops);
        if fx != 0 && legendre(fx, p) == 1 {
            if let Some(y) = sqrt_mod(fx, p) {
                let y_lo = y.min(p - y);
                x_to_col[x as usize] = Some((fb_size, y_lo));
                fb_size += 1;
            }
        }
    }

    // Precompute W=16 Teske walk steps in 14 additions (O(1) setup!)
    let mut cantor_ops = 0u64;
    let mut field_ops = 0u64;
    let steps_tab = build_teske_table_fast(curve, q, &mut cantor_ops, &mut field_ops, rng);

    let mut target_rels = fb_size + excess_relations;
    let mut relations: Vec<SparseAugRow> = Vec::with_capacity(target_rels + 16);
    let mut walk_steps = 0u64;
    let mut a_cur = 1 + rng.gen_range(n - 1);
    let mut b_cur = 1 + rng.gen_range(n - 1);
    let mut cur = {
        let p1 = curve.mul(a_cur, &curve.g, &mut cantor_ops, &mut field_ops);
        let p2 = curve.mul(b_cur, q, &mut cantor_ops, &mut field_ops);
        curve.add(&p1, &p2, &mut cantor_ops, &mut field_ops)
    };

    for _round in 0..4 {
        while relations.len() < target_rels {
            let idx = hash_mumford(&cur);
            let (ref step_d, sa, sb) = steps_tab[idx];
            cur = curve.add(&cur, step_d, &mut cantor_ops, &mut field_ops);
            a_cur = add_mod(a_cur, sa, n);
            b_cur = add_mod(b_cur, sb, n);
            walk_steps += 1;

            if cur.is_zero() {
                if b_cur != 0 {
                    if let Some(inv_b) = inv_mod(b_cur, n) {
                        let k_cand = mul_mod(neg_mod(a_cur, n), inv_b, n);
                        let mut cc = 0u64;
                        let mut fc = 0u64;
                        if curve.mul(k_cand, &curve.g, &mut cc, &mut fc) == *q {
                            let wall_ns = t0.elapsed().as_nanos() as u64;
                            return Hyp3DlpResult {
                                k_recovered: k_cand,
                                verified: true,
                                fb_size,
                                relations_collected: relations.len(),
                                walk_steps,
                                cantor_ops,
                                field_ops,
                                linalg_ops: 0,
                                total_ops: field_ops,
                                wall_ns,
                            };
                        }
                    }
                }
                continue;
            }

            if poly_splits_distinct_fp(&cur.u, p, &mut field_ops) {
                let roots = poly_split_roots(&cur.u, p, rng, &mut field_ops);
                if roots.len() == poly_deg(&cur.u) as usize {
                    let mut row_entries: Vec<(usize, u64)> = Vec::with_capacity(roots.len());
                    let mut all_in_fb = true;
                    for &rx in &roots {
                        let Some((col, y_lo)) = x_to_col[rx as usize] else {
                            all_in_fb = false;
                            break;
                        };
                        let vy = poly_eval(&cur.v, rx, p, &mut field_ops);
                        let coeff = if vy == y_lo { 1u64 } else { n - 1 };
                        row_entries.push((col, coeff));
                    }
                    if all_in_fb {
                        row_entries.sort_unstable_by_key(|&(c, _)| c);
                        // Collapse any duplicate columns (cannot occur for distinct roots, safety)
                        let mut dedup: Vec<(usize, u64)> = Vec::with_capacity(row_entries.len());
                        for (c, v) in row_entries {
                            if let Some(last) = dedup.last_mut() {
                                if last.0 == c {
                                    last.1 = add_mod(last.1, v, n);
                                    continue;
                                }
                            }
                            dedup.push((c, v));
                        }
                        dedup.retain(|&(_, v)| v != 0);
                        if !dedup.is_empty() {
                            relations.push((dedup, a_cur, b_cur));
                        }
                    }
                }
            }
        }

        let (k_opt, la_ops) = markowitz_sparse_recover(relations.clone(), fb_size, n, curve, q);
        if let Some(k_rec) = k_opt {
            let wall_ns = t0.elapsed().as_nanos() as u64;
            return Hyp3DlpResult {
                k_recovered: k_rec,
                verified: true,
                fb_size,
                relations_collected: relations.len(),
                walk_steps,
                cantor_ops,
                field_ops,
                linalg_ops: la_ops,
                total_ops: field_ops + la_ops,
                wall_ns,
            };
        }
        target_rels += 12;
    }

    let wall_ns = t0.elapsed().as_nanos() as u64;
    Hyp3DlpResult {
        k_recovered: 0,
        verified: false,
        fb_size,
        relations_collected: relations.len(),
        walk_steps,
        cantor_ops,
        field_ops,
        linalg_ops: 0,
        total_ops: field_ops,
        wall_ns,
    }
}

/// Matched W=16 Teske Pollard rho on Jac(C_3)(F_p) using Brent cycle detection.
pub fn hyp3_pollard_rho(
    curve: &Hyp3Curve,
    q: &MumfordDiv,
    rng: &mut SplitMix64,
) -> Hyp3DlpResult {
    let t0 = Instant::now();
    let n = curve.n;
    let mut cantor_ops = 0u64;
    let mut field_ops = 0u64;
    let mut walk_steps = 0u64;

    for _attempt in 0..16 {
        // Standard Teske mixed walk: 4 doubling buckets + 12 random adding buckets (O(1) setup, exact sqrt(N) mixing)
        let table = build_teske_table_fast(curve, q, &mut cantor_ops, &mut field_ops, rng);

        let step = |st: &(MumfordDiv, u64, u64),
                    c_ops: &mut u64,
                    f_ops: &mut u64|
         -> (MumfordDiv, u64, u64) {
            let idx = hash_mumford(&st.0);
            if idx < 4 {
                let nd = curve.add(&st.0, &st.0, c_ops, f_ops);
                (nd, add_mod(st.1, st.1, n), add_mod(st.2, st.2, n))
            } else {
                let (ref td, ta, tb) = table[idx];
                let nd = curve.add(&st.0, td, c_ops, f_ops);
                (nd, add_mod(st.1, ta, n), add_mod(st.2, tb, n))
            }
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let d0 = curve.add(
            &curve.mul(a0, &curve.g, &mut cantor_ops, &mut field_ops),
            &curve.mul(b0, q, &mut cantor_ops, &mut field_ops),
            &mut cantor_ops,
            &mut field_ops,
        );
        let init = (d0, a0, b0);

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tortoise = init.clone();
        let mut hare = step(&init, &mut cantor_ops, &mut field_ops);
        walk_steps += 1;
        let max_steps = 30 * isqrt_u64(n) + 256;
        let mut s = 0u64;
        while tortoise.0 != hare.0 && s < max_steps {
            if power == lam {
                tortoise = hare.clone();
                power <<= 1;
                lam = 0;
            }
            hare = step(&hare, &mut cantor_ops, &mut field_ops);
            lam += 1;
            walk_steps += 1;
            s += 1;
        }
        if tortoise.0 == hare.0 {
            let db = sub_mod(hare.2, tortoise.2, n);
            if db != 0 {
                if let Some(inv_db) = inv_mod(db, n) {
                    let da = sub_mod(tortoise.1, hare.1, n);
                    let k_cand = mul_mod(da, inv_db, n);
                    let mut cc = 0u64;
                    let mut fc = 0u64;
                    if curve.mul(k_cand, &curve.g, &mut cc, &mut fc) == *q {
                        let wall_ns = t0.elapsed().as_nanos() as u64;
                        return Hyp3DlpResult {
                            k_recovered: k_cand,
                            verified: true,
                            fb_size: 0,
                            relations_collected: 0,
                            walk_steps,
                            cantor_ops,
                            field_ops,
                            linalg_ops: 0,
                            total_ops: field_ops,
                            wall_ns,
                        };
                    }
                }
            }
        }
    }

    let wall_ns = t0.elapsed().as_nanos() as u64;
    Hyp3DlpResult {
        k_recovered: 0,
        verified: false,
        fb_size: 0,
        relations_collected: 0,
        walk_steps,
        cantor_ops,
        field_ops,
        linalg_ops: 0,
        total_ops: field_ops,
        wall_ns,
    }
}
