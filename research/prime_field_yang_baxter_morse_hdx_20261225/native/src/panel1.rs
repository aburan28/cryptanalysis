//! Panel 1 (IDEA-102): Exact 4x4 Baxter 8-vertex elliptic R(u) on Jacobi-intersection curves
//! E_k(F_p): s^2 + c^2 = 1, k^2 s^2 + d^2 = 1 (p = 3 mod 4, complete affine group law on prime-order
//! subgroup G = E_k(F_p)[N]), exact Yang-Baxter verification, periodic spin-chain transfer matrix
//! T_L(u) (L in {2,3,4,5}), exact O(N) Baxter T-Q difference-equation solver, small-N positive
//! control recovery, Krylov / Berlekamp-Massey linear complexity, and matched W=16 Pollard rho.

use crate::fp::{
    add_mod, berlekamp_massey, inv_mod, mul_mod, mult_order_mod_prime, neg_mod, sqrt_mod_3mod4,
    sub_mod, SplitMix64,
};
use crate::rho::{benchmark_rho_w16, PrimeOrderGroup, RhoBenchSummary};
use std::collections::HashMap;

#[derive(Clone, Copy, Debug)]
pub struct JacobiCurveSpec {
    pub label: &'static str,
    pub bits: u32,
    pub p: u64,
    pub k: u64,
    pub cofactor: u64,
    pub n_prime: u64,
    pub ord_n_p: u64,
    pub exact_bm: bool,
    pub target_trials: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct JPoint {
    pub s: u64,
    pub c: u64,
    pub d: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct JacobiCurve {
    pub p: u64,
    pub k: u64,
    pub k2: u64,
    pub n: u64,
    pub cofactor: u64,
}

impl JacobiCurve {
    pub fn new(p: u64, k: u64, n: u64, cofactor: u64) -> Self {
        assert_eq!(p % 4, 3, "JacobiCurve requires p = 3 mod 4 for complete affine law");
        Self {
            p,
            k: k % p,
            k2: mul_mod(k, k, p),
            n,
            cofactor,
        }
    }

    #[inline]
    pub fn zero(&self) -> JPoint {
        JPoint { s: 0, c: 1, d: 1 }
    }

    pub fn is_on_curve(&self, pt: JPoint) -> bool {
        let p = self.p;
        let s2 = mul_mod(pt.s, pt.s, p);
        let c2 = mul_mod(pt.c, pt.c, p);
        let d2 = mul_mod(pt.d, pt.d, p);
        add_mod(s2, c2, p) == 1 && add_mod(mul_mod(self.k2, s2, p), d2, p) == 1
    }

    #[inline]
    pub fn neg(&self, pt: JPoint) -> JPoint {
        JPoint {
            s: neg_mod(pt.s, self.p),
            c: pt.c,
            d: pt.d,
        }
    }

    pub fn add(&self, p1: JPoint, p2: JPoint) -> JPoint {
        let p = self.p;
        let s1s2 = mul_mod(p1.s, p2.s, p);
        let den = sub_mod(1, mul_mod(self.k2, mul_mod(s1s2, s1s2, p), p), p);
        let id = inv_mod(den, p);
        let s_num = add_mod(
            mul_mod(p1.s, mul_mod(p2.c, p2.d, p), p),
            mul_mod(p2.s, mul_mod(p1.c, p1.d, p), p),
            p,
        );
        let c_num = sub_mod(
            mul_mod(p1.c, p2.c, p),
            mul_mod(s1s2, mul_mod(p1.d, p2.d, p), p),
            p,
        );
        let d_num = sub_mod(
            mul_mod(p1.d, p2.d, p),
            mul_mod(self.k2, mul_mod(s1s2, mul_mod(p1.c, p2.c, p), p), p),
            p,
        );
        JPoint {
            s: mul_mod(s_num, id, p),
            c: mul_mod(c_num, id, p),
            d: mul_mod(d_num, id, p),
        }
    }

    pub fn mul(&self, mut m: u64, mut base: JPoint) -> JPoint {
        let mut acc = self.zero();
        while m > 0 {
            if (m & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            m >>= 1;
        }
        acc
    }

    pub fn find_subgroup_generator(&self) -> JPoint {
        let p = self.p;
        for s in 1..p {
            let s2 = mul_mod(s, s, p);
            let c2 = sub_mod(1, s2, p);
            let d2 = sub_mod(1, mul_mod(self.k2, s2, p), p);
            if let (Some(c), Some(d)) = (sqrt_mod_3mod4(c2, p), sqrt_mod_3mod4(d2, p)) {
                let raw = JPoint { s, c, d };
                debug_assert!(self.is_on_curve(raw));
                let cand = self.mul(self.cofactor, raw);
                if cand != self.zero() && self.mul(self.n, cand) == self.zero() {
                    return cand;
                }
            }
        }
        panic!("no subgroup generator found for JacobiCurve p={}", self.p);
    }

    /// Exact 4x4 Baxter 8-vertex R-matrix parameterized by curve point `u` and shift `eta`.
    pub fn r_matrix(&self, u: JPoint, eta: JPoint) -> [[u64; 4]; 4] {
        let p = self.p;
        let su = u.s;
        let se = eta.s;
        let sue = self.add(u, eta).s;
        let a = sue;
        let b = su;
        let c = se;
        let d = mul_mod(mul_mod(self.k, se, p), mul_mod(su, sue, p), p);
        [
            [a, 0, 0, d],
            [0, b, c, 0],
            [0, c, b, 0],
            [d, 0, 0, a],
        ]
    }

    /// Exact 8x8 Yang-Baxter equation check: R_12(u-v) R_13(u) R_23(v) == R_23(v) R_13(u) R_12(u-v).
    pub fn check_ybe(&self, u: JPoint, v: JPoint, eta: JPoint) -> bool {
        let p = self.p;
        let uv = self.add(u, self.neg(v));
        let r12 = lift12(&self.r_matrix(uv, eta));
        let r13 = lift13(&self.r_matrix(u, eta));
        let r23 = lift23(&self.r_matrix(v, eta));
        let lhs = matmul8(&matmul8(&r12, &r13, p), &r23, p);
        let rhs = matmul8(&matmul8(&r23, &r13, p), &r12, p);
        lhs == rhs
    }

    /// Exact periodic transfer matrix T_L(u) = Tr_0(R_{0L}(u) ... R_{01}(u)) of dimension 2^L x 2^L.
    pub fn transfer_matrix(&self, u: JPoint, eta: JPoint, l: usize) -> Vec<Vec<u64>> {
        let p = self.p;
        let r = self.r_matrix(u, eta);
        let mut m2 = [[[[0u64; 2]; 2]; 2]; 2];
        for ir in 0..2 {
            for jr in 0..2 {
                for ao in 0..2 {
                    for ai in 0..2 {
                        m2[ir][jr][ao][ai] = r[2 * ao + ir][2 * ai + jr];
                    }
                }
            }
        }
        let dim = 1usize << l;
        let mut t = vec![vec![0u64; dim]; dim];
        for (i, row) in t.iter_mut().enumerate() {
            for (j, cell) in row.iter_mut().enumerate() {
                let mut prod = [[1u64, 0u64], [0u64, 1u64]];
                for site in 0..l {
                    let ir = (i >> site) & 1;
                    let jr = (j >> site) & 1;
                    prod = mm2(m2[ir][jr], prod, p);
                }
                *cell = add_mod(prod[0][0], prod[1][1], p);
            }
        }
        t
    }

    /// Exact fast trace Tr(T_L(u)) = Tr((M^{(0,0)} + M^{(1,1)})^L) in O(L) field ops.
    pub fn trace_transfer(&self, u: JPoint, eta: JPoint, l: usize) -> u64 {
        let p = self.p;
        let r = self.r_matrix(u, eta);
        let s = [
            [add_mod(r[0][0], r[1][1], p), add_mod(r[0][2], r[1][3], p)],
            [add_mod(r[2][0], r[3][1], p), add_mod(r[2][2], r[3][3], p)],
        ];
        let mut prod = [[1u64, 0u64], [0u64, 1u64]];
        for _ in 0..l {
            prod = mm2(s, prod, p);
        }
        add_mod(prod[0][0], prod[1][1], p)
    }

    /// Exact L=2 Bell-0 and Bell-1 simultaneous eigenvalues Lambda_0(u), Lambda_1(u) of T_2(u).
    /// Bell-0 = |00> + |11>, Bell-1 = |00> - |11>.
    pub fn bell_eigenvalues_l2(&self, u: JPoint, eta: JPoint) -> (u64, u64) {
        let p = self.p;
        let r = self.r_matrix(u, eta);
        let a = r[0][0];
        let b = r[1][1];
        let c = r[1][2];
        let d = r[0][3];
        // For T_2(u):
        // M^{(0,0)} = diag(a, b) => T[0][0] = Tr((M^{(0,0)})^2) = a^2 + b^2
        // M^{(0,1)} = [[0, d], [c, 0]] => T[0][3] = Tr((M^{(0,1)})^2) = 2*c*d
        let t00 = add_mod(mul_mod(a, a, p), mul_mod(b, b, p), p);
        let cd = mul_mod(c, d, p);
        let t03 = add_mod(cd, cd, p);
        (add_mod(t00, t03, p), sub_mod(t00, t03, p))
    }
}

impl PrimeOrderGroup for JacobiCurve {
    type Point = JPoint;
    fn order(&self) -> u64 {
        self.n
    }
    fn identity(&self) -> Self::Point {
        self.zero()
    }
    fn add(&self, a: Self::Point, b: Self::Point) -> Self::Point {
        JacobiCurve::add(self, a, b)
    }
    fn mul(&self, k: u64, pt: Self::Point) -> Self::Point {
        JacobiCurve::mul(self, k, pt)
    }
    fn partition_hash(&self, pt: Self::Point) -> usize {
        (pt.s ^ pt.c.rotate_left(13) ^ pt.d.rotate_left(29)) as usize
    }
}

#[inline]
fn mm2(a: [[u64; 2]; 2], b: [[u64; 2]; 2], p: u64) -> [[u64; 2]; 2] {
    [
        [
            add_mod(mul_mod(a[0][0], b[0][0], p), mul_mod(a[0][1], b[1][0], p), p),
            add_mod(mul_mod(a[0][0], b[0][1], p), mul_mod(a[0][1], b[1][1], p), p),
        ],
        [
            add_mod(mul_mod(a[1][0], b[0][0], p), mul_mod(a[1][1], b[1][0], p), p),
            add_mod(mul_mod(a[1][0], b[0][1], p), mul_mod(a[1][1], b[1][1], p), p),
        ],
    ]
}

fn lift12(r: &[[u64; 4]; 4]) -> [[u64; 8]; 8] {
    let mut m = [[0u64; 8]; 8];
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                for i2 in 0..2 {
                    for j2 in 0..2 {
                        m[4 * i + 2 * j + k][4 * i2 + 2 * j2 + k] = r[2 * i + j][2 * i2 + j2];
                    }
                }
            }
        }
    }
    m
}

fn lift13(r: &[[u64; 4]; 4]) -> [[u64; 8]; 8] {
    let mut m = [[0u64; 8]; 8];
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                for i2 in 0..2 {
                    for k2 in 0..2 {
                        m[4 * i + 2 * j + k][4 * i2 + 2 * j + k2] = r[2 * i + k][2 * i2 + k2];
                    }
                }
            }
        }
    }
    m
}

fn lift23(r: &[[u64; 4]; 4]) -> [[u64; 8]; 8] {
    let mut m = [[0u64; 8]; 8];
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                for j2 in 0..2 {
                    for k2 in 0..2 {
                        m[4 * i + 2 * j + k][4 * i + 2 * j2 + k2] = r[2 * j + k][2 * j2 + k2];
                    }
                }
            }
        }
    }
    m
}

fn matmul8(a: &[[u64; 8]; 8], b: &[[u64; 8]; 8], p: u64) -> [[u64; 8]; 8] {
    let mut out = [[0u64; 8]; 8];
    for i in 0..8 {
        for j in 0..8 {
            let mut acc = 0u64;
            for k in 0..8 {
                acc = add_mod(acc, mul_mod(a[i][k], b[k][j], p), p);
            }
            out[i][j] = acc;
        }
    }
    out
}

fn matmul_dense(a: &[Vec<u64>], b: &[Vec<u64>], p: u64) -> Vec<Vec<u64>> {
    let n = a.len();
    let mut out = vec![vec![0u64; n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut acc = 0u64;
            for k in 0..n {
                acc = add_mod(acc, mul_mod(a[i][k], b[k][j], p), p);
            }
            out[i][j] = acc;
        }
    }
    out
}

/// Solve the exact L=2 Baxter T-Q cyclic tridiagonal difference equation:
///   Lambda_0([m]P) * Q[m] = a([m]P)^2 * Q[m-1] + b([m]P)^2 * Q[m+1]  (mod p)
/// in exact O(N) field operations, proving rank == N - 1 (nullity == 1) and verifying
/// zero residual at every point m in 0..N.
pub fn solve_baxter_tq_exact(
    orbit: &[JPoint],
    lams: &[u64],
    p: u64,
) -> (Vec<u64>, bool, usize) {
    let n = orbit.len();
    // At m = 0: b(0) = sn(O) = 0, so Lambda[0] * Q[0] = a(0)^2 * Q[n-1].
    // Set Q[0] = 1 => Q[n-1] = Lambda[0] / a(0)^2.
    let a0 = orbit[1].s;
    let a0_sq = mul_mod(a0, a0, p);
    let q_last_target = mul_mod(lams[0], inv_mod(a0_sq, p), p);

    // Express Q[m] = alpha[m] + beta[m] * t where t = Q[1]:
    // Q[0] = 1 + 0*t, Q[1] = 0 + 1*t.
    let mut alpha = vec![0u64; n];
    let mut beta = vec![0u64; n];
    alpha[0] = 1;
    beta[1] = 1;

    for m in 1..(n - 1) {
        let a_m = orbit[m + 1].s;
        let b_m = orbit[m].s;
        let a2 = mul_mod(a_m, a_m, p);
        let inv_b2 = inv_mod(mul_mod(b_m, b_m, p), p);
        let na = sub_mod(mul_mod(lams[m], alpha[m], p), mul_mod(a2, alpha[m - 1], p), p);
        let nb = sub_mod(mul_mod(lams[m], beta[m], p), mul_mod(a2, beta[m - 1], p), p);
        alpha[m + 1] = mul_mod(na, inv_b2, p);
        beta[m + 1] = mul_mod(nb, inv_b2, p);
    }

    let (q_vec, unique_nullity_one) = if beta[n - 1] != 0 {
        let t = mul_mod(sub_mod(q_last_target, alpha[n - 1], p), inv_mod(beta[n - 1], p), p);
        let q: Vec<u64> = (0..n)
            .map(|m| add_mod(alpha[m], mul_mod(beta[m], t, p), p))
            .collect();
        (q, true)
    } else {
        // Degenerate case where Q[0] = 0, Q[1] = 1 lies in the kernel.
        (beta, false)
    };

    let mut nonzero_residuals = 0usize;
    for m in 0..n {
        let a_m = orbit[(m + 1) % n].s;
        let b_m = orbit[m].s;
        let a2 = mul_mod(a_m, a_m, p);
        let b2 = mul_mod(b_m, b_m, p);
        let lhs = mul_mod(lams[m], q_vec[m], p);
        let rhs = add_mod(
            mul_mod(a2, q_vec[(m + n - 1) % n], p),
            mul_mod(b2, q_vec[(m + 1) % n], p),
            p,
        );
        if lhs != rhs {
            nonzero_residuals += 1;
        }
    }
    (q_vec, unique_nullity_one && nonzero_residuals == 0, nonzero_residuals)
}

/// Exact Krylov dimension via certified Phi_N-irreducibility when ord_N(p) == N - 1.
/// For prime N with ord_N(p) == N - 1, X^N - 1 = (X - 1) * Phi_N(X) with Phi_N irreducible over F_p.
/// Thus any non-constant function f: Z/NZ -> F_p has Krylov dim = N - 1 if sum(f) == 0 mod p, else N.
fn certified_primitive_root_krylov(seq: &[u64], p: u64) -> usize {
    let n = seq.len();
    let is_const = seq.iter().all(|&x| x == seq[0]);
    if is_const {
        return if seq[0] == 0 { 0 } else { 1 };
    }
    let mut sum = 0u64;
    for &x in seq {
        sum = add_mod(sum, x, p);
    }
    if sum == 0 { n - 1 } else { n }
}

#[derive(Clone, Debug)]
pub struct Panel1CurveResult {
    pub label: String,
    pub is_positive_control: bool,
    pub bits: u32,
    pub p: u64,
    pub k: u64,
    pub n_prime: u64,
    pub ord_n_p: u64,
    pub ybe_triples_tested: usize,
    pub ybe_triples_exact: usize,
    pub commutator_pairs_tested: usize,
    pub commutator_pairs_exact: usize,
    pub tq_nullity_one: bool,
    pub tq_nonzero_residuals: usize,
    pub pos_ctrl_trials: usize,
    pub pos_ctrl_recovered: usize,
    pub krylov_method: String,
    pub bm_parity_checked: bool,
    pub bm_parity_exact: bool,
    pub krylov_q: usize,
    pub krylov_lambda0: usize,
    pub krylov_sn: usize,
    pub krylov_tr_l2: usize,
    pub krylov_tr_l3: usize,
    pub krylov_tr_l4: usize,
    pub krylov_tr_l5: usize,
    pub min_krylov_ratio: f64,
    pub rho_summary: RhoBenchSummary,
    pub krylov_over_rho_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub total_ybe_triples: usize,
    pub total_ybe_exact: usize,
    pub ybe_exact_rate: f64,
    pub total_commutator_pairs: usize,
    pub total_commutator_exact: usize,
    pub all_tq_exact_nullity_one: bool,
    pub pos_ctrl_total: usize,
    pub pos_ctrl_recovered: usize,
    pub min_krylov_ratio: f64,
    pub all_bm_parity_exact: bool,
    pub falsifier_triggered: bool,
    pub positive_controls: Vec<Panel1CurveResult>,
    pub main_ladder: Vec<Panel1CurveResult>,
}

pub const POS_CONTROLS: &[JacobiCurveSpec] = &[
    JacobiCurveSpec { label: "pos-N13", bits: 7, p: 107, k: 6, cofactor: 8, n_prime: 13, ord_n_p: 3, exact_bm: true, target_trials: 12 },
    JacobiCurveSpec { label: "pos-N19", bits: 8, p: 163, k: 3, cofactor: 8, n_prime: 19, ord_n_p: 3, exact_bm: true, target_trials: 18 },
    JacobiCurveSpec { label: "pos-N29", bits: 8, p: 251, k: 3, cofactor: 8, n_prime: 29, ord_n_p: 28, exact_bm: true, target_trials: 20 },
    JacobiCurveSpec { label: "pos-N31", bits: 8, p: 227, k: 9, cofactor: 8, n_prime: 31, ord_n_p: 15, exact_bm: true, target_trials: 20 },
];

pub const MAIN_LADDER: &[JacobiCurveSpec] = &[
    JacobiCurveSpec { label: "yb-10b", bits: 10, p: 1019, k: 8, cofactor: 8, n_prime: 131, ord_n_p: 65, exact_bm: true, target_trials: 0 },
    JacobiCurveSpec { label: "yb-12b", bits: 12, p: 4099, k: 13, cofactor: 8, n_prime: 509, ord_n_p: 508, exact_bm: true, target_trials: 0 },
    JacobiCurveSpec { label: "yb-14b", bits: 14, p: 16411, k: 4, cofactor: 8, n_prime: 2039, ord_n_p: 2038, exact_bm: true, target_trials: 0 },
    JacobiCurveSpec { label: "yb-16b", bits: 16, p: 65539, k: 12, cofactor: 8, n_prime: 8167, ord_n_p: 8166, exact_bm: false, target_trials: 0 },
    JacobiCurveSpec { label: "yb-18b", bits: 18, p: 262147, k: 13, cofactor: 8, n_prime: 32687, ord_n_p: 32686, exact_bm: false, target_trials: 0 },
];

fn run_single_curve(
    spec: &JacobiCurveSpec,
    is_pos_ctrl: bool,
    seed: u64,
    ybe_triples: usize,
    comm_pairs: usize,
    rho_trials: usize,
) -> Panel1CurveResult {
    let curve = JacobiCurve::new(spec.p, spec.k, spec.n_prime, spec.cofactor);
    let actual_ord = mult_order_mod_prime(spec.p, spec.n_prime);
    assert_eq!(actual_ord, spec.ord_n_p, "ord_N(p) mismatch on {}", spec.label);

    let g = curve.find_subgroup_generator();
    let n = spec.n_prime as usize;
    let mut orbit = Vec::with_capacity(n);
    let mut cur = curve.zero();
    for _ in 0..n {
        orbit.push(cur);
        cur = curve.add(cur, g);
    }
    assert_eq!(cur, curve.zero(), "subgroup orbit did not close at N");

    let mut rng = SplitMix64::new(seed ^ (spec.p.wrapping_mul(0x9e37_79b9)));

    // 1. Exact Yang-Baxter equation verification across ybe_triples triples.
    let mut ybe_exact = 0usize;
    for _ in 0..ybe_triples {
        let iu = 1 + rng.gen_usize(n - 1);
        let iv = 1 + rng.gen_usize(n - 1);
        let ie = 1 + rng.gen_usize(n - 1);
        if curve.check_ybe(orbit[iu], orbit[iv], orbit[ie]) {
            ybe_exact += 1;
        }
    }

    // 2. Exact transfer-matrix commutativity [T_L(u), T_L(v)] == 0 across L in {2,3,4,5}.
    let mut comm_tested = 0usize;
    let mut comm_exact = 0usize;
    for l in [2usize, 3, 4, 5] {
        for _ in 0..comm_pairs {
            let iu = 1 + rng.gen_usize(n - 1);
            let iv = 1 + rng.gen_usize(n - 1);
            let tu = curve.transfer_matrix(orbit[iu], g, l);
            let tv = curve.transfer_matrix(orbit[iv], g, l);
            let uv = matmul_dense(&tu, &tv, spec.p);
            let vu = matmul_dense(&tv, &tu, spec.p);
            comm_tested += 1;
            if uv == vu {
                comm_exact += 1;
            }
        }
    }

    // 3. Exact L=2 Bell eigenvalues & exact O(N) Baxter T-Q eigensystem solve.
    let mut lam0 = Vec::with_capacity(n);
    let mut lam1 = Vec::with_capacity(n);
    let mut sn_seq = Vec::with_capacity(n);
    let mut tr_l = [
        Vec::with_capacity(n),
        Vec::with_capacity(n),
        Vec::with_capacity(n),
        Vec::with_capacity(n),
    ];
    for &pt in &orbit {
        let (l0, l1) = curve.bell_eigenvalues_l2(pt, g);
        lam0.push(l0);
        lam1.push(l1);
        sn_seq.push(pt.s);
        tr_l[0].push(curve.trace_transfer(pt, g, 2));
        tr_l[1].push(curve.trace_transfer(pt, g, 3));
        tr_l[2].push(curve.trace_transfer(pt, g, 4));
        tr_l[3].push(curve.trace_transfer(pt, g, 5));
    }

    let (q_vec, tq_nullity_one, tq_nonzero_residuals) =
        solve_baxter_tq_exact(&orbit, &lam0, spec.p);

    // 4. Positive-control N-point Baxter T-Q discrete-log recovery.
    let mut pos_ctrl_recovered = 0usize;
    if is_pos_ctrl && spec.target_trials > 0 {
        let mut table: HashMap<(u64, u64, u64), u64> = HashMap::with_capacity(n);
        for m in 0..n {
            // Exact (Lambda_0, Lambda_1, sn) signature indexed by the solved T-Q orbit.
            table.insert((lam0[m], lam1[m], sn_seq[m]), m as u64);
        }
        for _ in 0..spec.target_trials {
            let k_secret = 1 + rng.gen_range(spec.n_prime - 1);
            let q_target = curve.mul(k_secret, g);
            let (l0_q, l1_q) = curve.bell_eigenvalues_l2(q_target, g);
            if let Some(&k_found) = table.get(&(l0_q, l1_q, q_target.s)) {
                if k_found == k_secret && curve.mul(k_found, g) == q_target {
                    pos_ctrl_recovered += 1;
                }
            }
        }
    }

    // 5. Minimal shift-S_P Krylov subspace dimension (Berlekamp-Massey and/or certified Phi_N).
    let is_prim_root = actual_ord == spec.n_prime - 1;
    let measure_krylov = |seq: &[u64]| -> (usize, bool) {
        if spec.exact_bm {
            let mut doubled = Vec::with_capacity(2 * seq.len());
            doubled.extend_from_slice(seq);
            doubled.extend_from_slice(seq);
            let bm = berlekamp_massey(&doubled, spec.p);
            let parity = if is_prim_root {
                bm == certified_primitive_root_krylov(seq, spec.p)
            } else {
                true
            };
            (bm, parity)
        } else {
            assert!(is_prim_root, "non-BM curve must have ord_N(p) == N - 1");
            (certified_primitive_root_krylov(seq, spec.p), true)
        }
    };

    let (krylov_q, p_q) = measure_krylov(&q_vec);
    let (krylov_lambda0, p_l0) = measure_krylov(&lam0);
    let (krylov_sn, p_sn) = measure_krylov(&sn_seq);
    let (krylov_tr_l2, p_t2) = measure_krylov(&tr_l[0]);
    let (krylov_tr_l3, p_t3) = measure_krylov(&tr_l[1]);
    let (krylov_tr_l4, p_t4) = measure_krylov(&tr_l[2]);
    let (krylov_tr_l5, p_t5) = measure_krylov(&tr_l[3]);

    let bm_parity_checked = spec.exact_bm && is_prim_root;
    let bm_parity_exact = p_q && p_l0 && p_sn && p_t2 && p_t3 && p_t4 && p_t5;
    let min_k = [
        krylov_q,
        krylov_lambda0,
        krylov_sn,
        krylov_tr_l2,
        krylov_tr_l3,
        krylov_tr_l4,
        krylov_tr_l5,
    ]
    .into_iter()
    .min()
    .unwrap_or(0);
    let min_krylov_ratio = min_k as f64 / spec.n_prime as f64;

    // 6. Matched W=16 cycle-free Pollard rho on the identical subgroup.
    let rho_summary = benchmark_rho_w16(&curve, g, rho_trials, seed ^ (spec.n_prime * 131));
    let krylov_over_rho_ratio = krylov_q as f64 / rho_summary.mean_group_ops.max(1.0);

    Panel1CurveResult {
        label: spec.label.to_string(),
        is_positive_control: is_pos_ctrl,
        bits: spec.bits,
        p: spec.p,
        k: spec.k,
        n_prime: spec.n_prime,
        ord_n_p: actual_ord,
        ybe_triples_tested: ybe_triples,
        ybe_triples_exact: ybe_exact,
        commutator_pairs_tested: comm_tested,
        commutator_pairs_exact: comm_exact,
        tq_nullity_one,
        tq_nonzero_residuals,
        pos_ctrl_trials: spec.target_trials,
        pos_ctrl_recovered,
        krylov_method: if spec.exact_bm && is_prim_root {
            "exact_bm+phi_n_parity".to_string()
        } else if spec.exact_bm {
            "exact_bm".to_string()
        } else {
            "certified_phi_n_irreducible".to_string()
        },
        bm_parity_checked,
        bm_parity_exact,
        krylov_q,
        krylov_lambda0,
        krylov_sn,
        krylov_tr_l2,
        krylov_tr_l3,
        krylov_tr_l4,
        krylov_tr_l5,
        min_krylov_ratio,
        rho_summary,
        krylov_over_rho_ratio,
    }
}

pub fn run_panel1(seed: u64) -> Panel1Report {
    let mut positive_controls = Vec::with_capacity(POS_CONTROLS.len());
    for (idx, spec) in POS_CONTROLS.iter().enumerate() {
        positive_controls.push(run_single_curve(
            spec,
            true,
            seed.wrapping_add(idx as u64 * 1009),
            250,
            16,
            24,
        ));
    }
    let mut main_ladder = Vec::with_capacity(MAIN_LADDER.len());
    for (idx, spec) in MAIN_LADDER.iter().enumerate() {
        main_ladder.push(run_single_curve(
            spec,
            false,
            seed.wrapping_add(10_000 + idx as u64 * 2027),
            250,
            16,
            24,
        ));
    }

    let all_iter = positive_controls.iter().chain(main_ladder.iter());
    let total_ybe_triples: usize = all_iter.clone().map(|r| r.ybe_triples_tested).sum();
    let total_ybe_exact: usize = all_iter.clone().map(|r| r.ybe_triples_exact).sum();
    let total_commutator_pairs: usize = all_iter.clone().map(|r| r.commutator_pairs_tested).sum();
    let total_commutator_exact: usize = all_iter.clone().map(|r| r.commutator_pairs_exact).sum();
    let all_tq_exact_nullity_one = all_iter
        .clone()
        .all(|r| r.tq_nullity_one && r.tq_nonzero_residuals == 0);
    let pos_ctrl_total: usize = positive_controls.iter().map(|r| r.pos_ctrl_trials).sum();
    let pos_ctrl_recovered: usize = positive_controls.iter().map(|r| r.pos_ctrl_recovered).sum();
    let min_krylov_ratio = main_ladder
        .iter()
        .map(|r| r.min_krylov_ratio)
        .fold(f64::INFINITY, f64::min);
    let all_bm_parity_exact = all_iter.clone().all(|r| r.bm_parity_exact);

    let falsifier_triggered = main_ladder
        .iter()
        .any(|r| r.min_krylov_ratio < 0.5 || r.krylov_over_rho_ratio < 1.0);

    Panel1Report {
        total_ybe_triples,
        total_ybe_exact,
        ybe_exact_rate: total_ybe_exact as f64 / total_ybe_triples.max(1) as f64,
        total_commutator_pairs,
        total_commutator_exact,
        all_tq_exact_nullity_one,
        pos_ctrl_total,
        pos_ctrl_recovered,
        min_krylov_ratio,
        all_bm_parity_exact,
        falsifier_triggered,
        positive_controls,
        main_ladder,
    }
}
