#![forbid(unsafe_code)]

use crate::curve::{Curve, Point};
use crate::field::{
    add_mod, mul_c, mul_mod, neg_mod, rank_mod, right_nullspace_mod, solve_unique_mod, sub_mod,
    OpCounter,
};

/// Canonical pole-ordered Riemann-Roch basis element of `L(k * O)` on `E(F_p)`.
/// Index 0: `1` (pole 0); for `idx >= 1`, pole order is `idx + 1`:
/// even pole `2j` -> `x^j`, odd pole `2j + 3` -> `x^j * y`.
#[allow(dead_code)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Monomial {
    pub x_pow: usize,
    pub has_y: bool,
    pub pole_order: usize,
}

#[allow(dead_code)]
pub fn rr_basis(k: usize) -> Vec<Monomial> {
    let mut out = Vec::with_capacity(k);
    if k == 0 {
        return out;
    }
    out.push(Monomial {
        x_pow: 0,
        has_y: false,
        pole_order: 0,
    });
    for pole in 2..=k {
        if pole % 2 == 0 {
            out.push(Monomial {
                x_pow: pole / 2,
                has_y: false,
                pole_order: pole,
            });
        } else {
            out.push(Monomial {
                x_pow: (pole - 3) / 2,
                has_y: true,
                pole_order: pole,
            });
        }
    }
    out
}

/// Evaluate all `k` canonical basis functions of `L(k * O)` at affine point `(x, y)`.
pub fn eval_basis_at(x: u64, y: u64, k: usize, p: u64, ops: &mut OpCounter) -> Vec<u64> {
    let mut vals = Vec::with_capacity(k);
    if k == 0 {
        return vals;
    }
    vals.push(1u64);
    if k == 1 {
        return vals;
    }
    let max_x_pow = k / 2;
    let mut x_pows = Vec::with_capacity(max_x_pow + 1);
    x_pows.push(1u64);
    if max_x_pow >= 1 {
        x_pows.push(x);
    }
    for _ in 2..=max_x_pow {
        let prev = *x_pows.last().expect("nonempty");
        x_pows.push(mul_c(prev, x, p, ops));
    }
    for pole in 2..=k {
        if pole % 2 == 0 {
            vals.push(x_pows[pole / 2]);
        } else {
            let xp = x_pows[(pole - 3) / 2];
            vals.push(if xp == 1 { y } else { mul_c(xp, y, p, ops) });
        }
    }
    vals
}

pub fn eval_fn_at(coeffs: &[u64], x: u64, y: u64, p: u64, ops: &mut OpCounter) -> u64 {
    let basis = eval_basis_at(x, y, coeffs.len(), p, ops);
    let mut acc = 0u64;
    for (&c, &b) in coeffs.iter().zip(basis.iter()) {
        if c != 0 && b != 0 {
            acc = add_mod(acc, mul_c(c, b, p, ops), p);
        }
    }
    acc
}

/// Explicit `[n, k]` elliptic AG evaluation code `C_L(B, k * O)`.
#[derive(Clone, Debug)]
pub struct AgCode {
    pub p: u64,
    pub n: usize,
    pub k: usize,
    pub points: Vec<(u64, u64)>,
    pub gen: Vec<Vec<u64>>,    // k x n
    pub parity: Vec<Vec<u64>>, // (n - k) x n
}

impl AgCode {
    pub fn new(curve: &Curve, points: &[Point], k: usize, ops: &mut OpCounter) -> Self {
        let n = points.len();
        assert!(k >= 1 && k < n, "require 1 <= k < n");
        let mut aff = Vec::with_capacity(n);
        for &pt in points {
            match pt {
                Point::Aff(x, y) => aff.push((x, y)),
                Point::Inf => panic!("evaluation set B must consist of affine points"),
            }
        }
        let mut gen = vec![vec![0u64; n]; k];
        for (col, &(x, y)) in aff.iter().enumerate() {
            let vals = eval_basis_at(x, y, k, curve.p, ops);
            for row in 0..k {
                gen[row][col] = vals[row];
            }
        }
        let parity = right_nullspace_mod(&gen, curve.p, ops);
        assert_eq!(parity.len(), n - k, "AG generator matrix must have full rank k");
        Self {
            p: curve.p,
            n,
            k,
            points: aff,
            gen,
            parity,
        }
    }

    pub fn encode(&self, msg: &[u64], ops: &mut OpCounter) -> Vec<u64> {
        assert_eq!(msg.len(), self.k);
        let mut cw = vec![0u64; self.n];
        for (r, &m) in msg.iter().enumerate() {
            if m != 0 {
                for (cw_c, &g) in cw.iter_mut().zip(self.gen[r].iter()) {
                    if g != 0 {
                        *cw_c = add_mod(*cw_c, mul_c(m, g, self.p, ops), self.p);
                    }
                }
            }
        }
        cw
    }

    /// Verify exact orthogonality `H * G^T == 0 mod p`.
    pub fn check_orthogonality(&self) -> bool {
        for h_row in &self.parity {
            for g_row in &self.gen {
                let mut dot = 0u64;
                for (&hv, &gv) in h_row.iter().zip(g_row.iter()) {
                    dot = add_mod(dot, mul_mod(hv, gv, self.p), self.p);
                }
                if dot != 0 {
                    return false;
                }
            }
        }
        true
    }

    /// Compute syndrome `s = H * r^T mod p`.
    pub fn syndrome(&self, r: &[u64], ops: &mut OpCounter) -> Vec<u64> {
        let mut s = Vec::with_capacity(self.parity.len());
        for h_row in &self.parity {
            let mut acc = 0u64;
            for (&hv, &rv) in h_row.iter().zip(r.iter()) {
                if hv != 0 && rv != 0 {
                    acc = add_mod(acc, mul_c(hv, rv, self.p, ops), self.p);
                }
            }
            s.push(acc);
        }
        s
    }
}

pub fn hamming_weight(v: &[u64]) -> usize {
    v.iter().filter(|&&x| x != 0).count()
}

pub fn hamming_distance(a: &[u64], b: &[u64]) -> usize {
    a.iter().zip(b.iter()).filter(|&(x, y)| x != y).count()
}

/// Exhaustively certify exact minimum distance `d in {n - k, n - k + 1}` on small `[n, k]` codes.
/// Returns `(exact_d, zero_sum_k_subset_found, verified_exact)`.
pub fn certify_exact_near_mds_distance(curve: &Curve, code: &AgCode) -> (usize, bool, bool) {
    let n = code.n;
    let k = code.k;
    struct DfsState<'a> {
        curve: &'a Curve,
        code: &'a AgCode,
        idxs: Vec<usize>,
        zero_sum_subset: Option<Vec<usize>>,
        all_minors_full_rank: bool,
        ops: OpCounter,
    }

    fn dfs(start: usize, st: &mut DfsState<'_>) {
        let k = st.code.k;
        let n = st.code.n;
        if st.idxs.len() == k {
            let mut sum = Point::Inf;
            for &i in &st.idxs {
                let (x, y) = st.code.points[i];
                sum = st.curve.add(sum, Point::Aff(x, y));
            }
            if sum == Point::Inf {
                if st.zero_sum_subset.is_none() {
                    st.zero_sum_subset = Some(st.idxs.clone());
                }
                st.all_minors_full_rank = false;
            } else if st.zero_sum_subset.is_none() {
                let mut sub = vec![vec![0u64; k]; k];
                for (r, &pt_i) in st.idxs.iter().enumerate() {
                    for (c, g_row) in st.code.gen.iter().enumerate() {
                        sub[r][c] = g_row[pt_i];
                    }
                }
                if rank_mod(&sub, st.curve.p, &mut st.ops) != k {
                    st.all_minors_full_rank = false;
                }
            }
            return;
        }
        let rem = k - st.idxs.len();
        for i in start..=(n - rem) {
            st.idxs.push(i);
            dfs(i + 1, st);
            st.idxs.pop();
        }
    }

    let mut st = DfsState {
        curve,
        code,
        idxs: Vec::with_capacity(k),
        zero_sum_subset: None,
        all_minors_full_rank: true,
        ops: OpCounter::default(),
    };
    dfs(0, &mut st);
    let mut ops = st.ops;

    if let Some(sub_idxs) = st.zero_sum_subset {
        let mut mat = vec![vec![0u64; k]; k];
        for (r, &pt_i) in sub_idxs.iter().enumerate() {
            for (c, g_row) in code.gen.iter().enumerate() {
                mat[r][c] = g_row[pt_i];
            }
        }
        let ns = right_nullspace_mod(&mat, curve.p, &mut ops);
        let ok = if let Some(msg) = ns.first() {
            let cw = code.encode(msg, &mut ops);
            hamming_weight(&cw) == n - k
        } else {
            false
        };
        (n - k, true, ok)
    } else {
        (n - k + 1, false, st.all_minors_full_rank)
    }
}

/// Try to recover message `f in L(k * O)` from a candidate error-locator `e_coeffs in L(t_e * O)`
/// by interpolating on `U = { i : E(P_i) != 0 }` and checking `wt(r - ev(f)) <= t_limit`.
fn try_recover_from_locator(
    code: &AgCode,
    received: &[u64],
    e_coeffs: &[u64],
    t_limit: usize,
    ops: &mut OpCounter,
) -> Option<(Vec<u64>, Vec<u64>)> {
    if e_coeffs.iter().all(|&c| c == 0) {
        return None;
    }
    let mut a_rows = Vec::new();
    let mut b_vals = Vec::new();
    for (i, &ri) in received.iter().enumerate().take(code.n) {
        let (x, y) = code.points[i];
        let ev = eval_fn_at(e_coeffs, x, y, code.p, ops);
        if ev != 0 {
            let mut row = Vec::with_capacity(code.k);
            for r in 0..code.k {
                row.push(code.gen[r][i]);
            }
            a_rows.push(row);
            b_vals.push(ri);
        }
    }
    if a_rows.len() < code.k {
        return None;
    }
    let msg = solve_unique_mod(&a_rows, &b_vals, code.p, ops)?;
    let cw = code.encode(&msg, ops);
    if hamming_distance(&cw, received) <= t_limit {
        Some((msg, cw))
    } else {
        None
    }
}

/// Exact polynomial-time Berlekamp-Welch / Skorobogatov-Vladut elliptic-AG error-locator decoder.
/// Recovers `(msg, codeword)` for any error of Hamming weight `t <= t_max <= floor((n - k - 1) / 2)`.
pub fn berlekamp_welch_decode(
    code: &AgCode,
    received: &[u64],
    t_max: usize,
    ops: &mut OpCounter,
) -> Option<(Vec<u64>, Vec<u64>)> {
    assert_eq!(received.len(), code.n);
    // Fast path: t = 0 (zero syndrome).
    let syn = code.syndrome(received, ops);
    if syn.iter().all(|&s| s == 0) {
        let mut a_rows = Vec::with_capacity(code.k + 1);
        let mut b_vals = Vec::with_capacity(code.k + 1);
        let take = (code.k + 1).min(code.n);
        for (i, &ri) in received.iter().enumerate().take(take) {
            let mut row = Vec::with_capacity(code.k);
            for r in 0..code.k {
                row.push(code.gen[r][i]);
            }
            a_rows.push(row);
            b_vals.push(ri);
        }
        let msg = solve_unique_mod(&a_rows, &b_vals, code.p, ops)?;
        let cw = code.encode(&msg, ops);
        if cw == received {
            return Some((msg, cw));
        }
    }
    if t_max == 0 {
        return None;
    }

    // Solve E(P_i) * r_i - N(P_i) = 0 with E in L(t_e * O), N in L((k + t_e) * O).
    // For genus-1 elliptic curves, dim L((t + 1) * O) = t + 1 > t guarantees a nonzero locator.
    // We first try the direct single solve at t = t_max (O(n^3)), and if the boundary 2D-kernel
    // case (2*t_max = n - k - 1 with sum_{B\S} P = O) occurs, resolve it deterministically in
    // polynomial time via basis combinations vanishing at each coordinate P_i.
    let try_at_t = |t: usize, ops: &mut OpCounter| -> Option<(Vec<u64>, Vec<u64>)> {
        let t_e = t + 1;
        let dim_e = t_e;
        let dim_n = code.k + t_e;
        let total_cols = dim_e + dim_n;
        let mut mat = vec![vec![0u64; total_cols]; code.n];
        for i in 0..code.n {
            let (x, y) = code.points[i];
            let basis_n = eval_basis_at(x, y, dim_n, code.p, ops);
            let ri = received[i];
            for j in 0..dim_e {
                mat[i][j] = mul_c(basis_n[j], ri, code.p, ops);
            }
            for j in 0..dim_n {
                mat[i][dim_e + j] = neg_mod(basis_n[j], code.p);
            }
        }
        let kernel = right_nullspace_mod(&mat, code.p, ops);
        for kv in &kernel {
            if let Some(sol) = try_recover_from_locator(code, received, &kv[..dim_e], t_max, ops) {
                return Some(sol);
            }
        }
        // Deterministic polynomial-time resolution for rare 2D boundary kernel (2t = n - k - 1).
        if kernel.len() == 2 {
            let e1 = &kernel[0][..dim_e];
            let e2 = &kernel[1][..dim_e];
            for i in 0..code.n {
                let (x, y) = code.points[i];
                let v1 = eval_fn_at(e1, x, y, code.p, ops);
                let v2 = eval_fn_at(e2, x, y, code.p, ops);
                if v2 != 0 {
                    // Form v2 * e1 - v1 * e2 which vanishes at P_i.
                    let mut comb = vec![0u64; dim_e];
                    for j in 0..dim_e {
                        let a = mul_c(v2, e1[j], code.p, ops);
                        let b = mul_c(v1, e2[j], code.p, ops);
                        comb[j] = sub_mod(a, b, code.p);
                    }
                    if let Some(sol) = try_recover_from_locator(code, received, &comb, t_max, ops) {
                        return Some(sol);
                    }
                }
            }
        }
        None
    };

    if let Some(sol) = try_at_t(t_max, ops) {
        return Some(sol);
    }
    // Fallback for smaller actual error weights when 2*t_max = n - k - 1 had extra kernel freedom.
    for t in 1..t_max {
        if let Some(sol) = try_at_t(t, ops) {
            return Some(sol);
        }
    }
    None
}

/// Outcome of checking Abel-Jacobi equivalence for a `w`-subset of `B` against target `Q`.
#[derive(Clone, Copy, Debug)]
pub struct AbelJacobiCheck {
    pub is_group_relation: bool,
    pub primal_min_weight_match: bool,
    pub dual_zero_syndrome_match: bool,
}

/// Verify exact Abel-Jacobi equivalence on `S = B \cup {-Q}` (length `n + 1`, `n = |B|`):
/// - Group relation: `sum_{i in subset} B[i] == Q` (i.e. `sum + (-Q) == O`)
/// - Primal AG codeword: exists nonzero `f in L((w + 1) * O)` vanishing on `subset \cup {-Q}`
///   yielding an exact weight `n - w` codeword in `C_L(B \cup {-Q}, (w + 1) * O)`
/// - Dual AG parity check: exists nonzero weight `(w + 1)` vector `e` supported on `subset \cup {-Q}`
///   satisfying `G_{w+1} * e^T == 0 mod p` (zero syndrome in `C_L(B \cup {-Q}, (w + 1) * O)^perp`).
pub fn check_abel_jacobi_equivalence(
    curve: &Curve,
    code: &AgCode, // C_L(B \cup {-Q}, (w + 1) * O) with -Q at index n
    subset_indices: &[usize],
    q: Point,
    ops: &mut OpCounter,
) -> AbelJacobiCheck {
    let w = subset_indices.len();
    assert_eq!(code.k, w + 1);
    let n = code.n - 1; // |B|, with -Q at index n
    let mut sum = Point::Inf;
    for &idx in subset_indices {
        let (x, y) = code.points[idx];
        sum = curve.add(sum, Point::Aff(x, y));
    }
    let is_group_relation = sum == q;

    // Build (w + 1) x (w + 1) evaluation submatrix M on T = subset \cup {-Q}.
    let mut t_indices = subset_indices.to_vec();
    t_indices.push(n); // index of -Q
    let mut eval_mat = vec![vec![0u64; w + 1]; w + 1];
    for (row, &pt_idx) in t_indices.iter().enumerate() {
        for (col, g_row) in code.gen.iter().enumerate().take(w + 1) {
            eval_mat[row][col] = g_row[pt_idx];
        }
    }

    // 1. Primal check: right nullspace of eval_mat gives f in L((w + 1)*O) vanishing on T.
    let primal_ns = right_nullspace_mod(&eval_mat, curve.p, ops);
    let primal_has_min_cw = if let Some(msg) = primal_ns.first() {
        let cw = code.encode(msg, ops);
        let zeros_on_t = t_indices.iter().all(|&idx| cw[idx] == 0);
        zeros_on_t && hamming_weight(&cw) == n - w
    } else {
        false
    };

    // 2. Dual check: right nullspace of eval_mat^T gives weight-(w+1) vector e on T with G_{w+1} e^T = 0.
    let mut dual_sub = vec![vec![0u64; w + 1]; w + 1];
    for r in 0..(w + 1) {
        for c in 0..(w + 1) {
            dual_sub[r][c] = eval_mat[c][r];
        }
    }
    let dual_ns = right_nullspace_mod(&dual_sub, curve.p, ops);
    let dual_has_zero_syn = if let Some(e_local) = dual_ns.first() {
        // Must have exact support size w + 1 (all entries nonzero) and satisfy full G_{w+1} e^T = 0.
        let full_weight = e_local.iter().all(|&v| v != 0);
        let mut zero_syn = true;
        for row in 0..(w + 1) {
            let mut acc = 0u64;
            for (local_i, &pt_idx) in t_indices.iter().enumerate() {
                acc = add_mod(acc, mul_mod(code.gen[row][pt_idx], e_local[local_i], curve.p), curve.p);
            }
            if acc != 0 {
                zero_syn = false;
                break;
            }
        }
        full_weight && zero_syn
    } else {
        false
    };

    AbelJacobiCheck {
        is_group_relation,
        primal_min_weight_match: primal_has_min_cw == is_group_relation,
        dual_zero_syndrome_match: dual_has_zero_syn == is_group_relation,
    }
}
