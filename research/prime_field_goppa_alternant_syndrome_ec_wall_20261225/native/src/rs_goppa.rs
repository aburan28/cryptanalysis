//! Panel 1 & Panel 3B: Exact F_p[z] Generalized Reed-Solomon / Alternant
//! syndrome computation, Sugiyama-EEA key-equation solver, Chien search, and Forney formula.

use crate::field::{add_mod, inv_mod, mul_mod, neg_mod, OpCounter, Poly};

/// Compute GRS / Alternant syndrome polynomial S(z) = sum_{j=0}^{2t-1} S_j z^j mod p,
/// where S_j = sum_{i=0}^{n-1} e_i * v_i * alpha_i^j mod p.
pub fn compute_grs_syndrome(
    alpha: &[u64],
    v: &[u64],
    e: &[u64],
    two_t: usize,
    p: u64,
    ops: &mut OpCounter,
) -> Poly {
    let n = alpha.len();
    let mut s = vec![0u64; two_t];
    for i in 0..n {
        if e[i] == 0 {
            continue;
        }
        let mut term = mul_mod(e[i], v[i], p);
        ops.muls += 1;
        for sj in s.iter_mut() {
            *sj = add_mod(*sj, term, p);
            ops.adds += 1;
            term = mul_mod(term, alpha[i], p);
            ops.muls += 1;
        }
    }
    Poly::from_coeffs(s, p)
}

#[derive(Clone, Debug)]
pub struct SugiyamaOutput {
    pub sigma: Poly,
    pub omega: Poly,
    pub deg_sigma: usize,
    pub normalized: bool,
}

/// Exact Sugiyama Extended Euclidean Algorithm for key equation
///   omega(z) = sigma(z) * S(z) mod z^{2t}
/// halting at first remainder r_k with deg(r_k) < t.
pub fn sugiyama_eea(syndrome: &Poly, t: usize, p: u64, ops: &mut OpCounter) -> SugiyamaOutput {
    if syndrome.is_zero() {
        return SugiyamaOutput {
            sigma: Poly::from_coeffs(vec![1], p),
            omega: Poly::zero(),
            deg_sigma: 0,
            normalized: true,
        };
    }
    let mut r_prev = Poly::monomial(2 * t, 1, p);
    let mut r_curr = syndrome.mod_zk(2 * t);
    let mut t_prev = Poly::zero();
    let mut t_curr = Poly::from_coeffs(vec![1], p);

    while let Some(d) = r_curr.deg() {
        if d < t {
            break;
        }
        let (q, r_next) = r_prev.div_rem(&r_curr, p, ops);
        let qt = q.mul(&t_curr, p, ops);
        let t_next = t_prev.sub(&qt, p, ops);
        r_prev = r_curr;
        r_curr = r_next;
        t_prev = t_curr;
        t_curr = t_next;
    }

    let c0 = t_curr.coeff(0);
    if let Some(inv_c0) = inv_mod(c0, p) {
        ops.invs += 1;
        let sigma = t_curr.scale(inv_c0, p, ops);
        let omega = r_curr.scale(inv_c0, p, ops);
        let deg_sigma = sigma.deg().unwrap_or(0);
        SugiyamaOutput {
            sigma,
            omega,
            deg_sigma,
            normalized: true,
        }
    } else {
        let deg_sigma = t_curr.deg().unwrap_or(0);
        SugiyamaOutput {
            sigma: t_curr,
            omega: r_curr,
            deg_sigma,
            normalized: false,
        }
    }
}

/// Verify exact key equation: (sigma(z) * S(z) - omega(z)) mod z^{2t} == 0.
pub fn verify_key_equation(sigma: &Poly, omega: &Poly, syndrome: &Poly, two_t: usize, p: u64) -> bool {
    let mut scratch = OpCounter::default();
    let prod = sigma.mul(syndrome, p, &mut scratch).mod_zk(two_t);
    let diff = prod.sub(&omega.mod_zk(two_t), p, &mut scratch);
    diff.is_zero()
}

/// Chien search: locate all indices i such that sigma(alpha_i^{-1}) == 0 mod p.
pub fn chien_search(sigma: &Poly, alpha_inv: &[u64], p: u64, ops: &mut OpCounter) -> Vec<usize> {
    let mut locs = Vec::new();
    for (i, &ainv) in alpha_inv.iter().enumerate() {
        if sigma.eval(ainv, p, ops) == 0 {
            locs.push(i);
        }
    }
    locs
}

/// Forney formula for GRS / Alternant error magnitudes:
///   e_i = - alpha_i * omega(alpha_i^{-1}) / (v_i * sigma'(alpha_i^{-1})) mod p.
#[allow(clippy::too_many_arguments)]
pub fn forney_magnitudes(
    sigma: &Poly,
    omega: &Poly,
    alpha: &[u64],
    alpha_inv: &[u64],
    v: &[u64],
    locs: &[usize],
    p: u64,
    ops: &mut OpCounter,
) -> Option<Vec<(usize, u64)>> {
    let sigma_prime = sigma.formal_deriv(p, ops);
    let mut out = Vec::with_capacity(locs.len());
    for &i in locs {
        let x_inv = alpha_inv[i];
        let num = neg_mod(mul_mod(alpha[i], omega.eval(x_inv, p, ops), p), p);
        ops.muls += 1;
        let sp_val = sigma_prime.eval(x_inv, p, ops);
        let den = mul_mod(v[i], sp_val, p);
        ops.muls += 1;
        let inv_den = inv_mod(den, p)?;
        ops.invs += 1;
        let mag = mul_mod(num, inv_den, p);
        ops.muls += 1;
        out.push((i, mag));
    }
    Some(out)
}

/// Exact log2(C(n, t)) for brute-force syndrome search comparison.
pub fn log2_binom(n: usize, t: usize) -> f64 {
    if t > n {
        return 0.0;
    }
    let k = t.min(n - t);
    let mut acc = 0.0f64;
    for i in 1..=k {
        acc += ((n - k + i) as f64).log2() - (i as f64).log2();
    }
    acc
}
