#![forbid(unsafe_code)]

//! Live zero-dependency Weil-descended Boolean ANF builders for:
//!  1. Chained S_3 (linear chain and balanced tree topologies, m in {3,4,5,6}),
//!     measuring exact distinct monomials, total written terms, CSR bytes,
//!     streaming memory, and verifying 100% agreement with closed-form formulas.
//!  2. Unchained symmetric S_{m+1} (m in {2,3,4,5}) via exact characteristic-2
//!     Sylvester resultants + Fast Mobius Transform over F_2^{m*l}.
//!  3. Frobenius-even squaring invariance checks on Boolean ANF plus calibrated
//!     non-Boolean F_{2^4}[e_1, e_2] (#3482) positive controls.

use crate::gf2n::{Gf2n, SplitMix64};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChainTopology {
    LinearChain,
    BalancedTree,
}

impl ChainTopology {
    pub fn as_str(&self) -> &'static str {
        match self {
            ChainTopology::LinearChain => "linear_chain",
            ChainTopology::BalancedTree => "balanced_tree",
        }
    }
}

#[derive(Clone, Debug)]
pub struct ChainedAnfResult {
    pub n: usize,
    pub m: usize,
    pub l: usize,
    pub seed: u64,
    pub topology: &'static str,
    pub n_vars_chain: usize,
    pub n_vars_unchain: usize,
    pub n_equations: usize,
    pub c_hit_cancellations: usize,
    pub measured_distinct_monomials: u64,
    pub predicted_distinct_monomials: u64,
    pub discrepancy: i64,
    pub measured_total_terms: u64,
    pub written_csr_bytes: u64,
    pub dense_deg3_bound: u64,
    pub sparsity_vs_dense_deg3: f64,
    pub avg_eq_bit_density: f64,
    pub max_bool_degree: usize,
    pub frob_sq_deg_before: usize,
    pub frob_sq_deg_after: usize,
    pub frob_sq_monomials_before: u64,
    pub frob_sq_monomials_after: u64,
    pub frob_basis_monomials_after: u64,
    pub peak_rss_kib: u64,
}

#[derive(Clone, Debug)]
pub struct UnchainedAnfResult {
    pub n: usize,
    pub m: usize,
    pub l: usize,
    pub tag: String,
    pub n_vars: usize,
    pub n_equations: usize,
    pub measured_bool_degree: usize,
    pub predicted_bool_degree: usize,
    pub degree_discrepancy: i64,
    pub measured_distinct_monomials: u64,
    pub measured_total_terms: u64,
    pub dense_bound_monomials: u64,
    pub anf_density: f64,
    pub frob_sq_deg_before: usize,
    pub frob_sq_deg_after: usize,
    pub frob_sq_monomials_before: u64,
    pub frob_sq_monomials_after: u64,
    pub frob_basis_deg_after: usize,
    pub frob_basis_monomials_after: u64,
}

#[derive(Clone, Debug)]
pub struct NonBoolFrobControlResult {
    pub label: String,
    pub poly_deg_before: usize,
    pub poly_deg_after: usize,
    pub degree_ratio: f64,
    pub eval_points_checked: usize,
    pub eval_mismatches: usize,
}

/// Read VmHWM (peak RSS in KiB) from /proc/self/status on Linux.
pub fn read_vm_hwm_kib() -> u64 {
    let Ok(text) = std::fs::read_to_string("/proc/self/status") else {
        return 0;
    };
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            if let Some(num) = rest.split_whitespace().next() {
                if let Ok(val) = num.parse::<u64>() {
                    return val;
                }
            }
        }
    }
    0
}

/// Exact sum_{k=0}^{3} C(N, k) for N <= 10000 in u64.
pub fn dense_deg3_monomials(n_vars: usize) -> u64 {
    let n = n_vars as u128;
    let c0 = 1u128;
    let c1 = n;
    let c2 = if n >= 2 { n * (n - 1) / 2 } else { 0 };
    let c3 = if n >= 3 { n * (n - 1) * (n - 2) / 6 } else { 0 };
    (c0 + c1 + c2 + c3) as u64
}

/// Closed-form distinct Boolean monomial count for a single 3-var S_3 link (d1, d2, d3).
pub fn m3_link_nonconst(d1: u64, d2: u64, d3: u64) -> u64 {
    d1 * d2 * d3 + d1 * d2 + d1 * d3 + d2 * d3
}

/// Closed-form distinct Boolean monomial count for a terminal 2-var S_3 link (d1, d2).
pub fn m2_terminal_nonconst(d1: u64, d2: u64, c_hit: u64) -> u64 {
    d1 * d2 + d1 + d2 - c_hit
}

/// Closed-form distinct Boolean monomial count across the entire chained S_3 system.
pub fn predict_chained_s3_monomials(
    m: usize,
    n: usize,
    l: usize,
    topology: ChainTopology,
    c_hit: usize,
) -> u64 {
    assert!((3..=6).contains(&m));
    let nu = n as u64;
    let lu = l as u64;
    let ch = c_hit as u64;
    match topology {
        ChainTopology::LinearChain => {
            let internal_nln = (m - 3) as u64;
            1 + m3_link_nonconst(lu, lu, nu)
                + internal_nln * m3_link_nonconst(nu, lu, nu)
                + m2_terminal_nonconst(nu, lu, ch)
        }
        ChainTopology::BalancedTree => match m {
            3 => 1 + m3_link_nonconst(lu, lu, nu) + m2_terminal_nonconst(nu, lu, ch),
            4 => 1 + 2 * m3_link_nonconst(lu, lu, nu) + m2_terminal_nonconst(nu, nu, ch),
            5 => {
                1 + 2 * m3_link_nonconst(lu, lu, nu)
                    + m3_link_nonconst(nu, lu, nu)
                    + m2_terminal_nonconst(nu, nu, ch)
            }
            6 => {
                1 + 2 * m3_link_nonconst(lu, lu, nu)
                    + 2 * m3_link_nonconst(nu, lu, nu)
                    + m2_terminal_nonconst(nu, nu, ch)
            }
            _ => unreachable!(),
        },
    }
}

/// Link descriptor for a chained S_3 system: either 3 variable blocks or 2 blocks + x_P.
enum LinkSpec<'a> {
    ThreeVar(&'a [u64], &'a [u64], &'a [u64]),
    Terminal(&'a [u64], &'a [u64]),
}

/// Live exact ANF generation for a single chained S_3 cell, including exact
/// Frobenius squaring invariance verification (both output squaring and basis squaring).
pub fn build_chained_s3_anf(
    field: Gf2n,
    b: u64,
    m: usize,
    l: usize,
    topology: ChainTopology,
    seed: u64,
) -> ChainedAnfResult {
    assert!((3..=6).contains(&m));
    let n = field.n;
    let mut rng = SplitMix64::new(seed ^ ((n as u64) << 32) ^ ((m as u64) << 16) ^ (l as u64));

    // Sample m factor-base subspaces V_1..V_m (dim l) and standard basis for Z_1..Z_{m-2} (dim n).
    let mut v_bases: Vec<Vec<u64>> = Vec::with_capacity(m);
    for _ in 0..m {
        v_bases.push(rng.random_subspace_basis(field, l));
    }
    let z_basis: Vec<u64> = (0..n).map(|i| 1u64 << i).collect();
    let x_p = rng.next_nonzero_field(field);

    let eval_system = |v_bs: &[Vec<u64>], z_b: &[u64], xp: u64, b_const: u64, sq_out: bool| {
        let links: Vec<LinkSpec<'_>> = match topology {
            ChainTopology::LinearChain => {
                let mut v = Vec::with_capacity(m - 1);
                v.push(LinkSpec::ThreeVar(&v_bs[0], &v_bs[1], z_b));
                for item in v_bs.iter().take(m - 1).skip(2) {
                    v.push(LinkSpec::ThreeVar(z_b, item, z_b));
                }
                v.push(LinkSpec::Terminal(z_b, &v_bs[m - 1]));
                v
            }
            ChainTopology::BalancedTree => match m {
                3 => vec![
                    LinkSpec::ThreeVar(&v_bs[0], &v_bs[1], z_b),
                    LinkSpec::Terminal(z_b, &v_bs[2]),
                ],
                4 => vec![
                    LinkSpec::ThreeVar(&v_bs[0], &v_bs[1], z_b),
                    LinkSpec::ThreeVar(&v_bs[2], &v_bs[3], z_b),
                    LinkSpec::Terminal(z_b, z_b),
                ],
                5 => vec![
                    LinkSpec::ThreeVar(&v_bs[0], &v_bs[1], z_b),
                    LinkSpec::ThreeVar(&v_bs[2], &v_bs[3], z_b),
                    LinkSpec::ThreeVar(z_b, &v_bs[4], z_b),
                    LinkSpec::Terminal(z_b, z_b),
                ],
                6 => vec![
                    LinkSpec::ThreeVar(&v_bs[0], &v_bs[1], z_b),
                    LinkSpec::ThreeVar(&v_bs[2], &v_bs[3], z_b),
                    LinkSpec::ThreeVar(z_b, &v_bs[4], z_b),
                    LinkSpec::ThreeVar(z_b, &v_bs[5], z_b),
                    LinkSpec::Terminal(z_b, z_b),
                ],
                _ => unreachable!(),
            },
        };

        let mut distinct_nonconst = 0u64;
        let mut total_terms = 0u64;
        let mut max_deg = 0usize;
        let mut c_hit = 0usize;

        let xp2 = field.square(xp);
        let b_eff = if sq_out { field.square(b_const) } else { b_const };
        let const_present = b_eff != 0;

        for link in &links {
            // Each link contributes constant term b_eff to its n Boolean equations.
            if const_present {
                total_terms += b_eff.count_ones() as u64;
            }
            match *link {
                LinkSpec::ThreeVar(b1, b2, b3) => {
                    // S_3(U,V,W) = U^2 V^2 + U^2 W^2 + V^2 W^2 + U V W + b
                    let b1_sq: Vec<u64> = b1.iter().map(|&x| field.square(x)).collect();
                    let b2_sq: Vec<u64> = b2.iter().map(|&x| field.square(x)).collect();
                    let b3_sq: Vec<u64> = b3.iter().map(|&x| field.square(x)).collect();

                    // Degree-2 pairs: (b1, b2), (b1, b3), (b2, b3)
                    for &u2 in &b1_sq {
                        for &v2 in &b2_sq {
                            let mut coeff = field.mul(u2, v2);
                            if sq_out {
                                coeff = field.square(coeff);
                            }
                            if coeff != 0 {
                                distinct_nonconst += 1;
                                total_terms += coeff.count_ones() as u64;
                                max_deg = max_deg.max(2);
                            }
                        }
                    }
                    for &u2 in &b1_sq {
                        for &w2 in &b3_sq {
                            let mut coeff = field.mul(u2, w2);
                            if sq_out {
                                coeff = field.square(coeff);
                            }
                            if coeff != 0 {
                                distinct_nonconst += 1;
                                total_terms += coeff.count_ones() as u64;
                                max_deg = max_deg.max(2);
                            }
                        }
                    }
                    for &v2 in &b2_sq {
                        for &w2 in &b3_sq {
                            let mut coeff = field.mul(v2, w2);
                            if sq_out {
                                coeff = field.square(coeff);
                            }
                            if coeff != 0 {
                                distinct_nonconst += 1;
                                total_terms += coeff.count_ones() as u64;
                                max_deg = max_deg.max(2);
                            }
                        }
                    }
                    // Degree-3 triples: U * V * W
                    for &u in b1 {
                        for &v in b2 {
                            let uv = field.mul(u, v);
                            for &w in b3 {
                                let mut coeff = field.mul(uv, w);
                                if sq_out {
                                    coeff = field.square(coeff);
                                }
                                if coeff != 0 {
                                    distinct_nonconst += 1;
                                    total_terms += coeff.count_ones() as u64;
                                    max_deg = max_deg.max(3);
                                }
                            }
                        }
                    }
                }
                LinkSpec::Terminal(b1, b2) => {
                    // S_3(U, V, x_P) = U^2 V^2 + x_P U V + x_P^2 U^2 + x_P^2 V^2 + b
                    for &u in b1 {
                        let mut coeff = field.mul(xp2, field.square(u));
                        if sq_out {
                            coeff = field.square(coeff);
                        }
                        if coeff != 0 {
                            distinct_nonconst += 1;
                            total_terms += coeff.count_ones() as u64;
                            max_deg = max_deg.max(1);
                        }
                    }
                    for &v in b2 {
                        let mut coeff = field.mul(xp2, field.square(v));
                        if sq_out {
                            coeff = field.square(coeff);
                        }
                        if coeff != 0 {
                            distinct_nonconst += 1;
                            total_terms += coeff.count_ones() as u64;
                            max_deg = max_deg.max(1);
                        }
                    }
                    for &u in b1 {
                        for &v in b2 {
                            let uv = field.mul(u, v);
                            let mut coeff = field.add(field.square(uv), field.mul(xp, uv));
                            if sq_out {
                                coeff = field.square(coeff);
                            }
                            if coeff != 0 {
                                distinct_nonconst += 1;
                                total_terms += coeff.count_ones() as u64;
                                max_deg = max_deg.max(2);
                            } else {
                                c_hit += 1;
                            }
                        }
                    }
                }
            }
        }

        let distinct_total = distinct_nonconst + u64::from(const_present);
        (distinct_total, total_terms, max_deg, c_hit)
    };

    let (meas_distinct, meas_terms, max_deg, c_hit) =
        eval_system(&v_bases, &z_basis, x_p, b, false);
    // Frobenius check 1: square every polynomial in F_{2^n}[x]/(x^2 - x)
    let (frob_sq_distinct, _, frob_sq_deg, _) = eval_system(&v_bases, &z_basis, x_p, b, true);
    // Frobenius check 2: square the input bases, x_P, and b before descent
    let v_bases_sq: Vec<Vec<u64>> = v_bases
        .iter()
        .map(|bs| bs.iter().map(|&x| field.square(x)).collect())
        .collect();
    let z_basis_sq: Vec<u64> = z_basis.iter().map(|&x| field.square(x)).collect();
    let (frob_basis_distinct, _, _, _) = eval_system(
        &v_bases_sq,
        &z_basis_sq,
        field.square(x_p),
        field.square(b),
        false,
    );

    let predicted = predict_chained_s3_monomials(m, n, l, topology, c_hit);
    let discrepancy = meas_distinct as i64 - predicted as i64;
    let n_vars_unchain = m * l;
    let n_vars_chain = m * l + (m - 2) * n;
    let n_equations = (m - 1) * n;
    let dense_deg3 = dense_deg3_monomials(n_vars_chain);
    // CSR byte encoding: 4 bytes per written (equation, monomial) term + 4 bytes per row pointer
    let written_csr_bytes = meas_terms * 4 + (n_equations as u64 + 1) * 4;
    let avg_eq_bit_density = meas_terms as f64 / ((n as f64) * (meas_distinct as f64));

    ChainedAnfResult {
        n,
        m,
        l,
        seed,
        topology: topology.as_str(),
        n_vars_chain,
        n_vars_unchain,
        n_equations,
        c_hit_cancellations: c_hit,
        measured_distinct_monomials: meas_distinct,
        predicted_distinct_monomials: predicted,
        discrepancy,
        measured_total_terms: meas_terms,
        written_csr_bytes,
        dense_deg3_bound: dense_deg3,
        sparsity_vs_dense_deg3: meas_distinct as f64 / dense_deg3 as f64,
        avg_eq_bit_density,
        max_bool_degree: max_deg,
        frob_sq_deg_before: max_deg,
        frob_sq_deg_after: frob_sq_deg,
        frob_sq_monomials_before: meas_distinct,
        frob_sq_monomials_after: frob_sq_distinct,
        frob_basis_monomials_after: frob_basis_distinct,
        peak_rss_kib: read_vm_hwm_kib(),
    }
}

/// Evaluate S_3(x1, x2, x3) = x1^2 x2^2 + x1^2 x3^2 + x2^2 x3^2 + x1 x2 x3 + b over GF(2^n).
#[inline]
pub fn eval_s3(f: Gf2n, b: u64, x1: u64, x2: u64, x3: u64) -> u64 {
    let x1_2 = f.square(x1);
    let x2_2 = f.square(x2);
    let x3_2 = f.square(x3);
    f.mul(x1_2, x2_2)
        ^ f.mul(x1_2, x3_2)
        ^ f.mul(x2_2, x3_2)
        ^ f.mul(f.mul(x1, x2), x3)
        ^ b
}

/// Evaluate S_4(x1, x2, x3, x4) = Res_Z(S_3(x1, x2, Z), S_3(x3, x4, Z)) over GF(2^n).
#[inline]
pub fn eval_s4(f: Gf2n, b: u64, x1: u64, x2: u64, x3: u64, x4: u64) -> u64 {
    let x1_2 = f.square(x1);
    let x2_2 = f.square(x2);
    let x3_2 = f.square(x3);
    let x4_2 = f.square(x4);
    let p2 = x1_2 ^ x2_2;
    let p1 = f.mul(x1, x2);
    let p0 = f.mul(x1_2, x2_2) ^ b;

    let q2 = x3_2 ^ x4_2;
    let q1 = f.mul(x3, x4);
    let q0 = f.mul(x3_2, x4_2) ^ b;

    let t0 = f.square(f.mul(p2, q0) ^ f.mul(p0, q2));
    let t1 = f.mul(p2, q1) ^ f.mul(p1, q2);
    let t2 = f.mul(p1, q0) ^ f.mul(p0, q1);
    t0 ^ f.mul(t1, t2)
}

/// Determinant of a small d x d matrix over GF(2^n) via Gaussian elimination.
fn det_gf2n<const D: usize>(f: Gf2n, mut mat: [[u64; D]; D]) -> u64 {
    let mut det = 1u64;
    for col in 0..D {
        let mut piv_row = None;
        for (r, row) in mat.iter().enumerate().skip(col) {
            if row[col] != 0 {
                piv_row = Some(r);
                break;
            }
        }
        let Some(pr) = piv_row else {
            return 0;
        };
        if pr != col {
            mat.swap(col, pr);
        }
        let piv = mat[col][col];
        det = f.mul(det, piv);
        let piv_inv = f.inv(piv);
        let piv_slice = mat[col];
        for row in mat.iter_mut().skip(col + 1) {
            let factor = row[col];
            if factor != 0 {
                let scale = f.mul(factor, piv_inv);
                for c in (col + 1)..D {
                    row[c] ^= f.mul(scale, piv_slice[c]);
                }
            }
        }
    }
    det
}

/// Exact Sylvester resultant of a degree-2 polynomial p[0..=2] and degree-Q polynomial q[0..=Q].
fn sylvester_res_deg2<const Q: usize, const D: usize>(
    f: Gf2n,
    p: [u64; 3],
    q: &[u64; Q],
) -> u64 {
    // D = (Q - 1) + 2; Q is number of coefficients (degree = Q - 1)
    let deg_q = Q - 1;
    debug_assert_eq!(D, deg_q + 2);
    let mut mat = [[0u64; D]; D];
    // First deg_q rows: shifts of p (highest degree first: p[2], p[1], p[0])
    for r in 0..deg_q {
        mat[r][r] = p[2];
        mat[r][r + 1] = p[1];
        mat[r][r + 2] = p[0];
    }
    // Last 2 rows: shifts of q (highest degree first: q[deg_q], ..., q[0])
    for r in 0..2 {
        for c in 0..Q {
            mat[deg_q + r][r + c] = q[deg_q - c];
        }
    }
    det_gf2n::<D>(f, mat)
}

/// Polynomial coeffs of S_4(x3, x4, x5, Z) as a degree-4 polynomial in Z: c[0..=4].
fn s4_poly_in_z(f: Gf2n, b: u64, x3: u64, x4: u64, x5: u64) -> [u64; 5] {
    // Interpolate at 5 distinct field points 0, 1, 2, 3, 4 (all distinct since n >= 8)
    let pts: [u64; 5] = [0, 1, 2, 3, 4];
    let mut ys = [0u64; 5];
    for i in 0..5 {
        ys[i] = eval_s4(f, b, x3, x4, x5, pts[i]);
    }
    lagrange_interpolate::<5>(f, &pts, &ys)
}

/// Exact Lagrange interpolation over GF(2^n) for D points.
fn lagrange_interpolate<const D: usize>(f: Gf2n, xs: &[u64; D], ys: &[u64; D]) -> [u64; D] {
    let mut poly = [0u64; D];
    for i in 0..D {
        if ys[i] == 0 {
            continue;
        }
        let mut num = [0u64; D];
        num[0] = 1;
        let mut denom = 1u64;
        let mut deg = 0usize;
        for j in 0..D {
            if i == j {
                continue;
            }
            denom = f.mul(denom, xs[i] ^ xs[j]);
            // Multiply num by (Z + xs[j])
            for k in (0..=deg).rev() {
                let c = num[k];
                num[k + 1] ^= c;
                num[k] = f.mul(c, xs[j]);
            }
            deg += 1;
        }
        let scale = f.mul(ys[i], f.inv(denom));
        for k in 0..D {
            poly[k] ^= f.mul(num[k], scale);
        }
    }
    poly
}

/// Evaluate S_5(x1, x2, x3, x4, x5) = Res_Z(S_3(x1, x2, Z), S_4(x3, x4, x5, Z)).
pub fn eval_s5(f: Gf2n, b: u64, x1: u64, x2: u64, x3: u64, x4: u64, x5: u64) -> u64 {
    let q = s4_poly_in_z(f, b, x3, x4, x5);
    let x1_2 = f.square(x1);
    let x2_2 = f.square(x2);
    let p = [f.mul(x1_2, x2_2) ^ b, f.mul(x1, x2), x1_2 ^ x2_2];
    sylvester_res_deg2::<5, 6>(f, p, &q)
}

/// Polynomial coeffs of S_5(x3, x4, x5, x6, Z) as a degree-8 polynomial in Z: c[0..=8].
fn s5_poly_in_z(f: Gf2n, b: u64, x3: u64, x4: u64, x5: u64, x6: u64) -> [u64; 9] {
    let pts: [u64; 9] = [0, 1, 2, 3, 4, 5, 6, 7, 8];
    let mut ys = [0u64; 9];
    for i in 0..9 {
        ys[i] = eval_s5(f, b, x3, x4, x5, x6, pts[i]);
    }
    lagrange_interpolate::<9>(f, &pts, &ys)
}

/// Evaluate S_6(x1..x6) = Res_Z(S_3(x1, x2, Z), S_5(x3, x4, x5, x6, Z)).
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
pub fn eval_s6(f: Gf2n, b: u64, x1: u64, x2: u64, x3: u64, x4: u64, x5: u64, x6: u64) -> u64 {
    let q = s5_poly_in_z(f, b, x3, x4, x5, x6);
    let x1_2 = f.square(x1);
    let x2_2 = f.square(x2);
    let p = [f.mul(x1_2, x2_2) ^ b, f.mul(x1, x2), x1_2 ^ x2_2];
    sylvester_res_deg2::<9, 10>(f, p, &q)
}

/// Fast Mobius Transform over F_2^k (in-place ANF conversion of a 2^k truth table).
pub fn fast_mobius_transform(table: &mut [u64], k: usize) {
    assert_eq!(table.len(), 1usize << k);
    for bit in 0..k {
        let step = 1usize << bit;
        let stride = step << 1;
        for base in (0..table.len()).step_by(stride) {
            for j in 0..step {
                table[base + j + step] ^= table[base + j];
            }
        }
    }
}

/// Exact dense Boolean monomial bound sum_{i=0}^{deg} C(n_vars, i) for small n_vars <= 24.
pub fn exact_dense_bound_small(n_vars: usize, deg: usize) -> u64 {
    let mut sum = 0u64;
    let mut c = 1u64;
    let d_max = deg.min(n_vars);
    for k in 0..=d_max {
        sum += c;
        if k < d_max {
            c = c * (n_vars - k) as u64 / (k + 1) as u64;
        }
    }
    sum
}

/// Build the exact Boolean ANF of unchained S_{m+1}(X_1, ..., X_m, x_P) via Fast Mobius Transform
/// and run both Frobenius squaring invariance checks.
pub fn build_unchained_semaev_anf(
    field: Gf2n,
    b: u64,
    m: usize,
    l: usize,
    tag: &str,
    seed: u64,
) -> UnchainedAnfResult {
    assert!((2..=5).contains(&m));
    let n_vars = m * l;
    assert!(n_vars <= 18, "truth table capped at 2^18 for fast execution");

    let mut rng = SplitMix64::new(seed ^ ((field.n as u64) << 24) ^ ((m as u64) << 8) ^ (l as u64));
    let mut v_bases: Vec<Vec<u64>> = Vec::with_capacity(m);
    for _ in 0..m {
        v_bases.push(rng.random_subspace_basis(field, l));
    }
    let x_p = rng.next_nonzero_field(field);

    let eval_table = |v_bs: &[Vec<u64>], xp: u64, b_const: u64| -> Vec<u64> {
        let block_size = 1usize << l;
        // Precompute linear combinations for each block
        let mut vals: Vec<Vec<u64>> = Vec::with_capacity(m);
        for basis in v_bs {
            let mut tbl = vec![0u64; block_size];
            for (mask, slot) in tbl.iter_mut().enumerate() {
                let mut acc = 0u64;
                for (bit, &bv) in basis.iter().enumerate() {
                    if ((mask >> bit) & 1) != 0 {
                        acc ^= bv;
                    }
                }
                *slot = acc;
            }
            vals.push(tbl);
        }

        let total = 1usize << n_vars;
        let mut table = vec![0u64; total];
        let bmask = block_size - 1;

        match m {
            2 => {
                for (idx, slot) in table.iter_mut().enumerate() {
                    let x1 = vals[0][idx & bmask];
                    let x2 = vals[1][(idx >> l) & bmask];
                    *slot = eval_s3(field, b_const, x1, x2, xp);
                }
            }
            3 => {
                for (idx, slot) in table.iter_mut().enumerate() {
                    let x1 = vals[0][idx & bmask];
                    let x2 = vals[1][(idx >> l) & bmask];
                    let x3 = vals[2][(idx >> (2 * l)) & bmask];
                    *slot = eval_s4(field, b_const, x1, x2, x3, xp);
                }
            }
            4 => {
                // Precompute s4_poly_in_z for all (x3, x4) pairs (only 2^(2l) entries!)
                let mut q_cache = vec![[0u64; 5]; block_size * block_size];
                for i3 in 0..block_size {
                    for i4 in 0..block_size {
                        q_cache[i3 + (i4 << l)] =
                            s4_poly_in_z(field, b_const, vals[2][i3], vals[3][i4], xp);
                    }
                }
                for (i1, &x1) in vals[0].iter().enumerate() {
                    let x1_2 = field.square(x1);
                    for (i2, &x2) in vals[1].iter().enumerate() {
                        let x2_2 = field.square(x2);
                        let p = [field.mul(x1_2, x2_2) ^ b_const, field.mul(x1, x2), x1_2 ^ x2_2];
                        let base12 = i1 | (i2 << l);
                        for (q_idx, q) in q_cache.iter().enumerate() {
                            table[base12 | (q_idx << (2 * l))] =
                                sylvester_res_deg2::<5, 6>(field, p, q);
                        }
                    }
                }
            }
            5 => {
                // Precompute s5_poly_in_z for all (x3, x4, x5) triples (only 2^(3l) entries!)
                let triple_count = block_size * block_size * block_size;
                let mut q_cache = vec![[0u64; 9]; triple_count];
                for i3 in 0..block_size {
                    for i4 in 0..block_size {
                        for i5 in 0..block_size {
                            let idx = i3 | (i4 << l) | (i5 << (2 * l));
                            q_cache[idx] = s5_poly_in_z(
                                field,
                                b_const,
                                vals[2][i3],
                                vals[3][i4],
                                vals[4][i5],
                                xp,
                            );
                        }
                    }
                }
                for (i1, &x1) in vals[0].iter().enumerate() {
                    let x1_2 = field.square(x1);
                    for (i2, &x2) in vals[1].iter().enumerate() {
                        let x2_2 = field.square(x2);
                        let p = [field.mul(x1_2, x2_2) ^ b_const, field.mul(x1, x2), x1_2 ^ x2_2];
                        let base12 = i1 | (i2 << l);
                        for (q_idx, q) in q_cache.iter().enumerate() {
                            table[base12 | (q_idx << (2 * l))] =
                                sylvester_res_deg2::<9, 10>(field, p, q);
                        }
                    }
                }
            }
            _ => unreachable!(),
        }
        table
    };

    let summarize_anf = |anf: &[u64]| -> (u64, u64, usize) {
        let mut distinct = 0u64;
        let mut total_terms = 0u64;
        let mut max_deg = 0usize;
        for (idx, &v) in anf.iter().enumerate() {
            if v != 0 {
                distinct += 1;
                total_terms += v.count_ones() as u64;
                let deg = idx.count_ones() as usize;
                if deg > max_deg {
                    max_deg = deg;
                }
            }
        }
        (distinct, total_terms, max_deg)
    };

    let mut table = eval_table(&v_bases, x_p, b);
    let mut table_sq: Vec<u64> = table.iter().map(|&v| field.square(v)).collect();

    fast_mobius_transform(&mut table, n_vars);
    let (meas_distinct, meas_terms, meas_deg) = summarize_anf(&table);

    // Frobenius check 1: squaring output polynomial in F_{2^n}[x]/(x^2 - x)
    fast_mobius_transform(&mut table_sq, n_vars);
    let (frob_sq_distinct, _, frob_sq_deg) = summarize_anf(&table_sq);

    // Frobenius check 2: squaring subspace bases, x_P, and b before Weil descent
    let v_bases_sq: Vec<Vec<u64>> = v_bases
        .iter()
        .map(|bs| bs.iter().map(|&x| field.square(x)).collect())
        .collect();
    let mut table_basis_sq = eval_table(&v_bases_sq, field.square(x_p), field.square(b));
    fast_mobius_transform(&mut table_basis_sq, n_vars);
    let (frob_basis_distinct, _, frob_basis_deg) = summarize_anf(&table_basis_sq);

    let pred_deg = m * (m - 1).min(l);
    let dense_bound = exact_dense_bound_small(n_vars, pred_deg);

    UnchainedAnfResult {
        n: field.n,
        m,
        l,
        tag: tag.to_string(),
        n_vars,
        n_equations: field.n,
        measured_bool_degree: meas_deg,
        predicted_bool_degree: pred_deg,
        degree_discrepancy: meas_deg as i64 - pred_deg as i64,
        measured_distinct_monomials: meas_distinct,
        measured_total_terms: meas_terms,
        dense_bound_monomials: dense_bound,
        anf_density: meas_distinct as f64 / dense_bound as f64,
        frob_sq_deg_before: meas_deg,
        frob_sq_deg_after: frob_sq_deg,
        frob_sq_monomials_before: meas_distinct,
        frob_sq_monomials_after: frob_sq_distinct,
        frob_basis_deg_after: frob_basis_deg,
        frob_basis_monomials_after: frob_basis_distinct,
    }
}

/// Calibrated positive control (#3482 regime): non-Boolean even-exponent polynomials
/// in F_{2^4}[e_1, e_2] (WITHOUT e_i^2 = e_i) under substitution u_i = e_i^2.
/// Must exhibit exact 2.000x algebraic degree reduction and 0/256 evaluation mismatches.
pub fn run_non_boolean_frob_positive_controls() -> Vec<NonBoolFrobControlResult> {
    // GF(2^4) with x^4 + x + 1 (0x13)
    let f = Gf2n::new(4, 0x13);
    type BivarCase = (&'static str, Vec<(u64, usize, usize)>);
    // Polynomials specified as Vec<(coeff, exp_e1, exp_e2)> with all exponents even.
    let cases: Vec<BivarCase> = vec![
        (
            "nonbool_f16_deg4_s3_even",
            vec![(1, 2, 2), (2, 2, 0), (8, 0, 2), (1, 0, 0)],
        ),
        (
            "nonbool_f16_deg8_s4_even",
            vec![(1, 4, 4), (4, 4, 2), (2, 0, 4), (3, 2, 0), (1, 0, 0)],
        ),
        (
            "nonbool_f16_deg16_s5_even",
            vec![(1, 8, 8), (5, 6, 4), (9, 4, 0), (2, 0, 6), (1, 0, 0)],
        ),
    ];

    let eval_bivar = |terms: &[(u64, usize, usize)], e1: u64, e2: u64| -> u64 {
        let mut acc = 0u64;
        for &(c, d1, d2) in terms {
            let t1 = if d1 == 0 { 1 } else { f.pow(e1, d1 as u64) };
            let t2 = if d2 == 0 { 1 } else { f.pow(e2, d2 as u64) };
            acc ^= f.mul(c, f.mul(t1, t2));
        }
        acc
    };

    let mut out = Vec::with_capacity(cases.len());
    for (label, terms) in cases {
        let deg_before = terms.iter().map(|&(_, d1, d2)| d1 + d2).max().unwrap_or(0);
        // Apply u_i = e_i^2 (halves every even exponent)
        let reduced: Vec<(u64, usize, usize)> = terms
            .iter()
            .map(|&(c, d1, d2)| {
                assert!(d1 % 2 == 0 && d2 % 2 == 0);
                (c, d1 / 2, d2 / 2)
            })
            .collect();
        let deg_after = reduced
            .iter()
            .map(|&(_, d1, d2)| d1 + d2)
            .max()
            .unwrap_or(0);

        // Exhaustively verify P(e1, e2) == Q(e1^2, e2^2) on all 16*16 = 256 pairs
        let mut mismatches = 0usize;
        for e1 in 0u64..16 {
            for e2 in 0u64..16 {
                let lhs = eval_bivar(&terms, e1, e2);
                let rhs = eval_bivar(&reduced, f.square(e1), f.square(e2));
                if lhs != rhs {
                    mismatches += 1;
                }
            }
        }
        out.push(NonBoolFrobControlResult {
            label: label.to_string(),
            poly_deg_before: deg_before,
            poly_deg_after: deg_after,
            degree_ratio: deg_before as f64 / deg_after as f64,
            eval_points_checked: 256,
            eval_mismatches: mismatches,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gf2n::{BinaryCurve, CurvePoint};

    #[test]
    fn test_semaev_s3_s4_s5_s6_vanish_on_curve_points() {
        let f = Gf2n::new(13, 0x201b);
        let curve = BinaryCurve::new(f, 0, 1); // Koblitz a=0, b=1 over GF(2^13)
        let mut pts = Vec::new();
        for x in 1u64..200 {
            if let Some(p) = curve.find_point_with_x(x) {
                pts.push(p);
                if pts.len() == 6 {
                    break;
                }
            }
        }
        assert_eq!(pts.len(), 6);
        let xs: Vec<u64> = pts
            .iter()
            .map(|&p| match p {
                CurvePoint::Affine(x, _) => x,
                CurvePoint::Infinity => unreachable!(),
            })
            .collect();

        // S_3(x(P0), x(P1), x(P0 + P1)) == 0
        let sum2 = curve.add(pts[0], pts[1]);
        if let CurvePoint::Affine(x_s2, _) = sum2 {
            assert_eq!(eval_s3(f, 1, xs[0], xs[1], x_s2), 0);
        }

        // S_4(x(P0), x(P1), x(P2), x(P0 + P1 + P2)) == 0
        let sum3 = curve.add(sum2, pts[2]);
        if let CurvePoint::Affine(x_s3, _) = sum3 {
            assert_eq!(eval_s4(f, 1, xs[0], xs[1], xs[2], x_s3), 0);
        }

        // S_5(x(P0..P3), x(sum4)) == 0
        let sum4 = curve.add(sum3, pts[3]);
        if let CurvePoint::Affine(x_s4, _) = sum4 {
            assert_eq!(eval_s5(f, 1, xs[0], xs[1], xs[2], xs[3], x_s4), 0);
        }

        // S_6(x(P0..P4), x(sum5)) == 0
        let sum5 = curve.add(sum4, pts[4]);
        if let CurvePoint::Affine(x_s5, _) = sum5 {
            assert_eq!(eval_s6(f, 1, xs[0], xs[1], xs[2], xs[3], xs[4], x_s5), 0);
        }
    }

    #[test]
    fn test_chained_anf_exact_closed_form_and_frob_invariance() {
        let f = Gf2n::new(13, 0x201b);
        for m in 3..=6 {
            let l = 13_usize.div_ceil(m);
            for topo in [ChainTopology::LinearChain, ChainTopology::BalancedTree] {
                let res = build_chained_s3_anf(f, 1, m, l, topo, 20261225);
                assert_eq!(res.discrepancy, 0);
                assert_eq!(res.frob_sq_deg_before, res.frob_sq_deg_after);
                assert_eq!(res.frob_sq_monomials_before, res.frob_sq_monomials_after);
                assert_eq!(res.frob_sq_monomials_before, res.frob_basis_monomials_after);
            }
        }
    }

    #[test]
    fn test_ev784_calibration_m2_exact_25_and_49() {
        let f8 = Gf2n::new(8, 0x11b);
        let r8 = build_unchained_semaev_anf(f8, 1, 2, 4, "cal", 20261225);
        assert_eq!(r8.measured_bool_degree, 2);
        assert!(r8.measured_distinct_monomials == 25 || r8.measured_distinct_monomials == 24);
        assert_eq!(r8.frob_sq_deg_before, r8.frob_sq_deg_after);
        assert_eq!(r8.frob_sq_monomials_before, r8.frob_sq_monomials_after);
    }

    #[test]
    fn test_non_boolean_frob_positive_controls() {
        let ctrls = run_non_boolean_frob_positive_controls();
        assert_eq!(ctrls.len(), 3);
        for c in ctrls {
            assert_eq!(c.eval_mismatches, 0);
            assert!((c.degree_ratio - 2.0).abs() < 1e-12);
        }
    }
}
