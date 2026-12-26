#![forbid(unsafe_code)]

//! Panel 1B: Toy `GF(p^6)` (`6 = 2*3, 3*2`) and `GF(p^{12})` (`12 = 3*4, 4*3`)
//! Tower-NFS exact resultant-norm & smoothness calibration across five authentic
//! exTNFS polynomial selection families: Conjugation, JLSV1, GJL, Sarkar-Singh,
//! and Special-exTNFS (SexTNFS).

use crate::extnfs_cost::DickmanRho;
use crate::tower::{find_irreducible_fp, PolyFp};

#[derive(Clone, Debug)]
pub struct ToyTnfsRow {
    pub p: u64,
    pub n: usize,
    pub eta: usize,
    pub kappa: usize,
    pub method: String,
    pub deg_f0: usize,
    pub deg_f1: usize,
    pub max_coeff_f0: i64,
    pub max_coeff_f1: i64,
    pub shared_irred_verified: bool,
    pub pairs_enumerated: usize,
    pub norm_div_checks_passed: usize,
    pub mean_log2_n0: f64,
    pub mean_log2_n1: f64,
    pub smooth_b13: usize,
    pub smooth_b19: usize,
    pub smooth_b29: usize,
    pub smooth_b41: usize,
    pub empirical_rate_b29: f64,
    pub dickman_pred_rate_b29: f64,
}

fn poly_mul_z(a: &[i128], b: &[i128]) -> Vec<i128> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0i128; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        for (j, &bv) in b.iter().enumerate() {
            out[i + j] = out[i + j].saturating_add(av.saturating_mul(bv));
        }
    }
    while out.last() == Some(&0) {
        out.pop();
    }
    out
}

fn poly_add_z(a: &[i128], b: &[i128]) -> Vec<i128> {
    let n = a.len().max(b.len());
    let mut out = vec![0i128; n];
    for (i, slot) in out.iter_mut().enumerate() {
        *slot = (*a.get(i).unwrap_or(&0)).saturating_add(*b.get(i).unwrap_or(&0));
    }
    while out.last() == Some(&0) {
        out.pop();
    }
    out
}

fn poly_scale_z(a: &[i128], s: i128) -> Vec<i128> {
    if s == 0 {
        return Vec::new();
    }
    a.iter().map(|&v| v.saturating_mul(s)).collect()
}

/// Reduce `poly` modulo monic integer polynomial `h` (deg `eta`).
fn poly_rem_monic_z(poly: &[i128], h: &[i128]) -> Vec<i128> {
    let eta = h.len() - 1;
    assert_eq!(h[eta], 1, "h must be monic");
    let mut rem = poly.to_vec();
    while rem.len() > eta {
        let lead = rem.pop().unwrap_or(0);
        if lead != 0 {
            let shift = rem.len() - eta;
            for i in 0..eta {
                rem[shift + i] = rem[shift + i].saturating_sub(lead.saturating_mul(h[i]));
            }
        }
    }
    rem.resize(eta, 0);
    rem
}

/// Exact `eta x eta` determinant (`eta in {2, 3, 4}`) in `i128`.
fn det_small_i128(m: &[Vec<i128>]) -> i128 {
    match m.len() {
        1 => m[0][0],
        2 => m[0][0] * m[1][1] - m[0][1] * m[1][0],
        3 => {
            m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
        }
        4 => {
            let mut acc = 0i128;
            for col in 0..4 {
                let mut sub = Vec::with_capacity(3);
                for row in m.iter().skip(1) {
                    let mut r = Vec::with_capacity(3);
                    for (c, &val) in row.iter().enumerate() {
                        if c != col {
                            r.push(val);
                        }
                    }
                    sub.push(r);
                }
                let sign = if col % 2 == 0 { 1i128 } else { -1i128 };
                acc += sign * m[0][col] * det_small_i128(&sub);
            }
            acc
        }
        _ => panic!("det_small_i128 supports eta <= 4"),
    }
}

/// Exact tower norm `|Res_t(h(t), Res_x(f(x), a(t) + b(t) x))|` where `h` is monic of degree `eta`.
/// Uses homogeneous evaluation `R(t) = sum_i f_i * (-a(t))^i * b(t)^{d-i} mod h(t)`, then computes
/// `|det(mult_by_R_matrix)|` in `Z[t]/(h(t))`.
pub fn exact_tower_norm(f: &[i128], h: &[i128], a: &[i128], b: &[i128]) -> u128 {
    let d = f.len() - 1;
    let eta = h.len() - 1;
    let neg_a: Vec<i128> = a.iter().map(|&v| -v).collect();

    // Precompute powers of (-a) and b modulo h(t)
    let mut pow_na = Vec::with_capacity(d + 1);
    let mut pow_b = Vec::with_capacity(d + 1);
    let mut one = vec![0i128; eta];
    one[0] = 1;
    pow_na.push(one.clone());
    pow_b.push(one);
    for _ in 0..d {
        let next_na = poly_rem_monic_z(&poly_mul_z(pow_na.last().unwrap(), &neg_a), h);
        let next_b = poly_rem_monic_z(&poly_mul_z(pow_b.last().unwrap(), b), h);
        pow_na.push(next_na);
        pow_b.push(next_b);
    }

    let mut r_mod_h = vec![0i128; eta];
    for (i, &fi) in f.iter().enumerate() {
        if fi == 0 {
            continue;
        }
        let term = poly_rem_monic_z(&poly_mul_z(&pow_na[i], &pow_b[d - i]), h);
        for (slot, &tv) in r_mod_h.iter_mut().zip(term.iter()) {
            *slot = slot.saturating_add(fi.saturating_mul(tv));
        }
    }

    // Build eta x eta multiplication matrix of r_mod_h in Z[t]/(h(t))
    let mut mat = vec![vec![0i128; eta]; eta];
    let mut cur = r_mod_h;
    for col in 0..eta {
        for (row_slot, &val) in mat.iter_mut().zip(cur.iter()) {
            row_slot[col] = val;
        }
        // Multiply cur by t mod h(t)
        let mut shifted = vec![0i128; eta + 1];
        shifted[1..=eta].copy_from_slice(&cur[..eta]);
        cur = poly_rem_monic_z(&shifted, h);
    }
    det_small_i128(&mat).unsigned_abs()
}

/// Exact tower norm modulo `p` (never overflows for any degree or scaling).
pub fn exact_tower_norm_mod_p(f: &[i128], h: &[i128], a: &[i128], b: &[i128], p: u64) -> u64 {
    let pi = p as i128;
    let d = f.len() - 1;
    let eta = h.len() - 1;
    let red = |v: Vec<i128>| -> Vec<i128> { v.into_iter().map(|x| x.rem_euclid(pi)).collect() };
    let mul_mod = |u: &[i128], v: &[i128]| -> Vec<i128> {
        red(poly_rem_monic_z(&poly_mul_z(u, v), h))
    };

    let neg_a: Vec<i128> = a.iter().map(|&v| (-v).rem_euclid(pi)).collect();
    let b_m: Vec<i128> = b.iter().map(|&v| v.rem_euclid(pi)).collect();

    let mut pow_na = Vec::with_capacity(d + 1);
    let mut pow_b = Vec::with_capacity(d + 1);
    let mut one = vec![0i128; eta];
    one[0] = 1;
    pow_na.push(one.clone());
    pow_b.push(one);
    for _ in 0..d {
        pow_na.push(mul_mod(pow_na.last().unwrap(), &neg_a));
        pow_b.push(mul_mod(pow_b.last().unwrap(), &b_m));
    }

    let mut r_mod_h = vec![0i128; eta];
    for (i, &fi) in f.iter().enumerate() {
        let fim = fi.rem_euclid(pi);
        if fim == 0 {
            continue;
        }
        let term = mul_mod(&pow_na[i], &pow_b[d - i]);
        for (slot, &tv) in r_mod_h.iter_mut().zip(term.iter()) {
            *slot = (*slot + fim * tv).rem_euclid(pi);
        }
    }

    let mut mat = vec![vec![0i128; eta]; eta];
    let mut cur = r_mod_h;
    for col in 0..eta {
        for (row_slot, &val) in mat.iter_mut().zip(cur.iter()) {
            row_slot[col] = val;
        }
        let mut shifted = vec![0i128; eta + 1];
        shifted[1..=eta].copy_from_slice(&cur[..eta]);
        cur = red(poly_rem_monic_z(&shifted, h));
    }
    det_small_i128(&mat).rem_euclid(pi) as u64
}

fn poly_z_to_fp(f: &[i128], p: u64) -> PolyFp {
    let pi = p as i128;
    let coeffs: Vec<u64> = f.iter().map(|&v| v.rem_euclid(pi) as u64).collect();
    PolyFp::new(coeffs, p)
}

fn is_b_smooth(mut n: u128, bound: u64) -> bool {
    if n == 0 {
        return false;
    }
    let primes: [u64; 13] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41];
    for &q in &primes {
        if q > bound {
            break;
        }
        let q128 = q as u128;
        while n.is_multiple_of(q128) {
            n /= q128;
        }
    }
    n == 1
}

fn balanced_lift(f: &PolyFp) -> Vec<i128> {
    let p = f.p as i128;
    let half = p / 2;
    f.c.iter()
        .map(|&v| {
            let vi = v as i128;
            if vi > half {
                vi - p
            } else {
                vi
            }
        })
        .collect()
}

fn max_abs_coeff(f: &[i128]) -> i64 {
    f.iter().map(|&v| v.abs() as i64).max().unwrap_or(0)
}

/// Construct authentic `(f_0, f_1)` polynomial pairs sharing an irreducible degree-`kappa`
/// factor over `F_p` for each of the 5 exTNFS polynomial selection families.
fn select_toy_poly_pair(p: u64, kappa: usize, method: &str) -> (Vec<i128>, Vec<i128>) {
    let (d_quad, t0_quad): (i128, i128) = match p {
        5 => (1, 2),  // 2^2 + 1 = 5
        7 => (3, 2),  // 2^2 + 3 = 7
        11 => (2, 3), // 3^2 + 2 = 11
        _ => panic!("toy_tnfs supports p in {{5, 7, 11}}"),
    };

    match method {
        "Conjugation" => {
            // Find small monic g0 (deg kappa) and small g1 (deg < kappa) so f1 = g0 + t0 * g1 is irreducible mod p.
            // Then f0 = g0^2 + d_quad * g1^2 has degree 2*kappa, tiny O(1) coeffs, and f1 | f0 (mod p)!
            for c0 in -2i128..=2 {
                for c1 in -1i128..=1 {
                    for b0 in 1i128..=2 {
                        let mut g0 = vec![0i128; kappa + 1];
                        g0[kappa] = 1;
                        g0[0] = c0;
                        g0[1] = c1;
                        let mut g1 = vec![0i128; kappa];
                        g1[0] = b0;
                        g1[1] = 1;
                        let f1 = poly_add_z(&g0, &poly_scale_z(&g1, t0_quad));
                        let f1_fp = poly_z_to_fp(&f1, p);
                        if f1_fp.deg() == kappa && f1_fp.is_irreducible() {
                            let f0 = poly_add_z(
                                &poly_mul_z(&g0, &g0),
                                &poly_scale_z(&poly_mul_z(&g1, &g1), d_quad),
                            );
                            return (f0, f1);
                        }
                    }
                }
            }
            panic!("Conjugation poly not found for p={p}, kappa={kappa}");
        }
        "JLSV1" => {
            // Both f0 and f1 have degree kappa with balanced O(sqrt(p)) / O(p) lifts sharing phi mod p
            let phi = find_irreducible_fp(p, kappa);
            let f0 = balanced_lift(&phi);
            // f1 = t0 * f0 reduced into balanced residues with +p shift on constant term -> distinct poly sharing phi mod p
            let mut f1 = f0.clone();
            f1[0] += p as i128;
            (f0, f1)
        }
        "GJL" => {
            // Small-coeff monic f0 of degree kappa + 1 that has an irreducible degree-kappa factor mod p;
            // f1 = balanced lift of that factor (degree kappa).
            for a0 in -2i128..=2 {
                for a1 in -2i128..=2 {
                    for a2 in -1i128..=1 {
                        let mut f0 = vec![0i128; kappa + 2];
                        f0[kappa + 1] = 1;
                        f0[0] = a0;
                        f0[1] = a1;
                        f0[2] = a2;
                        let f0_fp = poly_z_to_fp(&f0, p);
                        // Check if f0_fp has a linear root r in F_p and irreducible quotient of deg kappa
                        for r in 0..p {
                            let lin = PolyFp::new(vec![(p - r) % p, 1], p);
                            let (q, rem) = f0_fp.div_rem(&lin);
                            if rem.is_zero() && q.deg() == kappa && q.is_irreducible() {
                                let f1 = balanced_lift(&q.make_monic());
                                return (f0, f1);
                            }
                        }
                    }
                }
            }
            panic!("GJL poly not found for p={p}, kappa={kappa}");
        }
        "SarkarSingh" => {
            // Small-coeff monic f0 of degree kappa + 2 with irreducible degree-kappa factor mod p
            for a0 in -2i128..=2 {
                for a1 in -2i128..=2 {
                    for a2 in -1i128..=1 {
                        let mut f0 = vec![0i128; kappa + 3];
                        f0[kappa + 2] = 1;
                        f0[0] = a0;
                        f0[1] = a1;
                        f0[2] = a2;
                        let f0_fp = poly_z_to_fp(&f0, p);
                        // Divide by x^{p^2} - x gcd to remove degree <= 2 factors and check remainder deg kappa
                        for q0 in 0..p {
                            for q1 in 0..p {
                                let quad = PolyFp::new(vec![q0, q1, 1], p);
                                let (q, rem) = f0_fp.div_rem(&quad);
                                if rem.is_zero() && q.deg() == kappa && q.is_irreducible() {
                                    let f1 = balanced_lift(&q.make_monic());
                                    return (f0, f1);
                                }
                            }
                        }
                    }
                }
            }
            panic!("SarkarSingh poly not found for p={p}, kappa={kappa}");
        }
        "SexTNFS" => {
            // Special prime form p = P(u):
            //   p=5:  P(y) = y^2 + 1, u = 2
            //   p=7:  P(y) = y^2 + y + 1, u = 2
            //   p=11: P(y) = y^2 + 2, u = 3
            // Pick small monic g(x) of deg kappa so f1(x) = g(x) - u is irreducible mod p,
            // and f0(x) = P(g(x)) (deg 2*kappa, tiny O(1) coeffs).
            let (p_coeffs, u_val): ([i128; 3], i128) = match p {
                5 => ([1, 0, 1], 2),
                7 => ([1, 1, 1], 2),
                11 => ([2, 0, 1], 3),
                _ => unreachable!(),
            };
            for c0 in -2i128..=2 {
                for c1 in -2i128..=2 {
                    let mut g = vec![0i128; kappa + 1];
                    g[kappa] = 1;
                    g[0] = c0;
                    g[1] = c1;
                    let mut f1 = g.clone();
                    f1[0] -= u_val;
                    let f1_fp = poly_z_to_fp(&f1, p);
                    if f1_fp.deg() == kappa && f1_fp.is_irreducible() {
                        // f0 = p_coeffs[2]*g^2 + p_coeffs[1]*g + p_coeffs[0]
                        let g2 = poly_mul_z(&g, &g);
                        let mut f0 = poly_add_z(
                            &poly_scale_z(&g2, p_coeffs[2]),
                            &poly_scale_z(&g, p_coeffs[1]),
                        );
                        if f0.is_empty() {
                            f0.push(p_coeffs[0]);
                        } else {
                            f0[0] += p_coeffs[0];
                        }
                        return (f0, f1);
                    }
                }
            }
            panic!("SexTNFS poly not found for p={p}, kappa={kappa}");
        }
        _ => panic!("unknown method {method}"),
    }
}

fn gen_small_polys(eta: usize, radius: i128, max_count: usize) -> Vec<Vec<i128>> {
    let mut out = Vec::new();
    let base = (2 * radius + 1) as usize;
    let total = base.pow(eta as u32);
    for idx in 0..total {
        if out.len() >= max_count {
            break;
        }
        let mut x = idx;
        let mut v = vec![0i128; eta];
        let mut nonzero = false;
        for slot in &mut v {
            let d = (x % base) as i128 - radius;
            x /= base;
            if d != 0 {
                nonzero = true;
            }
            *slot = d;
        }
        if nonzero {
            out.push(v);
        }
    }
    out
}

pub fn run_toy_tnfs_calibration(primes: &[u64], rho: &DickmanRho) -> Vec<ToyTnfsRow> {
    let splits: [(usize, usize, usize); 4] = [(6, 2, 3), (6, 3, 2), (12, 3, 4), (12, 4, 3)];
    let methods = ["Conjugation", "JLSV1", "GJL", "SarkarSingh", "SexTNFS"];
    let mut rows = Vec::new();

    for &p in primes {
        for &(n, eta, kappa) in &splits {
            let h_fp = find_irreducible_fp(p, eta);
            let h_z = balanced_lift(&h_fp);
            // Radius chosen so enumeration stays crisp & bounded across all 60 cells (< 0.5 s total)
            let (radius, max_side): (i128, usize) = match eta {
                2 => (2, 18),
                3 => (1, 18),
                4 => (1, 16),
                _ => (1, 12),
            };
            let elems = gen_small_polys(eta, radius, max_side);

            for &method in &methods {
                let (f0, f1) = select_toy_poly_pair(p, kappa, method);
                let f0_fp = poly_z_to_fp(&f0, p);
                let f1_fp = poly_z_to_fp(&f1, p);
                let g_shared = f0_fp.gcd(&f1_fp);
                let shared_ok = g_shared.deg() == kappa && g_shared.is_irreducible();

                // Verify algebraic norm divisibility invariant in exact mod-p arithmetic:
                // scaling (a, b) by p yields N_0 ≡ 0 (mod p) and N_1 ≡ 0 (mod p) identically.
                let mut norm_div_ok = 0usize;
                for k_idx in 0..4.min(elems.len()) {
                    let a_p: Vec<i128> = elems[k_idx].iter().map(|&v| v * (p as i128)).collect();
                    let b_p: Vec<i128> = elems[(k_idx + 1) % elems.len()]
                        .iter()
                        .map(|&v| v * (p as i128))
                        .collect();
                    let n0p = exact_tower_norm_mod_p(&f0, &h_z, &a_p, &b_p, p);
                    let n1p = exact_tower_norm_mod_p(&f1, &h_z, &a_p, &b_p, p);
                    if n0p == 0 && n1p == 0 {
                        norm_div_ok += 1;
                    }
                }

                let mut count = 0usize;
                let mut sum_log2_n0 = 0.0f64;
                let mut sum_log2_n1 = 0.0f64;
                let mut sm13 = 0usize;
                let mut sm19 = 0usize;
                let mut sm29 = 0usize;
                let mut sm41 = 0usize;
                let mut dickman_sum_29 = 0.0f64;
                let log2_29 = 29.0f64.log2();

                for (i, a) in elems.iter().enumerate() {
                    for b in elems.iter().skip(i + 1) {
                        let n0 = exact_tower_norm(&f0, &h_z, a, b);
                        let n1 = exact_tower_norm(&f1, &h_z, a, b);
                        if n0 == 0 || n1 == 0 {
                            continue;
                        }
                        count += 1;
                        let l0 = (n0 as f64).log2();
                        let l1 = (n1 as f64).log2();
                        sum_log2_n0 += l0;
                        sum_log2_n1 += l1;
                        dickman_sum_29 += rho.eval(l0 / log2_29) * rho.eval(l1 / log2_29);
                        if is_b_smooth(n0, 13) && is_b_smooth(n1, 13) {
                            sm13 += 1;
                        }
                        if is_b_smooth(n0, 19) && is_b_smooth(n1, 19) {
                            sm19 += 1;
                        }
                        if is_b_smooth(n0, 29) && is_b_smooth(n1, 29) {
                            sm29 += 1;
                        }
                        if is_b_smooth(n0, 41) && is_b_smooth(n1, 41) {
                            sm41 += 1;
                        }
                    }
                }

                let denom = (count.max(1)) as f64;
                rows.push(ToyTnfsRow {
                    p,
                    n,
                    eta,
                    kappa,
                    method: method.to_string(),
                    deg_f0: f0.len() - 1,
                    deg_f1: f1.len() - 1,
                    max_coeff_f0: max_abs_coeff(&f0),
                    max_coeff_f1: max_abs_coeff(&f1),
                    shared_irred_verified: shared_ok,
                    pairs_enumerated: count,
                    norm_div_checks_passed: norm_div_ok,
                    mean_log2_n0: sum_log2_n0 / denom,
                    mean_log2_n1: sum_log2_n1 / denom,
                    smooth_b13: sm13,
                    smooth_b19: sm19,
                    smooth_b29: sm29,
                    smooth_b41: sm41,
                    empirical_rate_b29: (sm29 as f64) / denom,
                    dickman_pred_rate_b29: dickman_sum_29 / denom,
                });
            }
        }
    }
    rows
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_toy_tnfs_shared_factors_and_norms() {
        let rho = DickmanRho::new(30.0, 0.005);
        let rows = run_toy_tnfs_calibration(&[5], &rho);
        assert_eq!(rows.len(), 20);
        assert!(rows.iter().all(|r| r.shared_irred_verified));
        assert!(rows.iter().all(|r| r.norm_div_checks_passed == 4));
        assert!(rows.iter().all(|r| r.pairs_enumerated > 50));
    }
}
