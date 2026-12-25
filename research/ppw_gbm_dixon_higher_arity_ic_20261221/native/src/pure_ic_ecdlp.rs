//! End-to-End Cold Higher-Arity (`m in {4, 5}`) Pure Index Calculus ECDLP Solver.
//!
//! Starts cold from `(curve, gen_g, target_q)` with zero offline precomputation,
//! zero BSGS/Pollard-rho/Kangaroo/MITM subroutines, enforces `|B| < 0.48 * sqrt(n)`,
//! seeds Relation #0 with the free Abel-Jacobi principal-divisor relation
//! `sum_{i=1}^B log_G(P_i) == 0 (mod n)`, records BOTH pure elimination-stage ops
//! AND complete cold ops (factor-base construction + walk + system build + elimination
//! + `Z/nZ` linear algebra + `[x]G == Q` verification), records an ordered walk-stream
//! FNV-1a digest (`ordered_stream_fnv64`) and wall-clock microseconds, and verifies
//! `[x]G == Q` directly on-curve.

use std::time::Instant;

use crate::fp_curve::{
    addmod, invmod, mulmod, negmod, submod, with_op_counting, CertifiedOrdinaryCurveFp,
    FieldOpCounts,
};
use crate::rr_pade_system::{build_rr_pade_higher_system, build_small_x_principal_base};
use crate::solvers::{ppw_gbm_solve, ug_f4_solve};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PureIcBackend {
    UnweightedGrevlexF4,
    PpwGbm,
}

impl PureIcBackend {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::UnweightedGrevlexF4 => "UG-F4",
            Self::PpwGbm => "PPW-GBM",
        }
    }
}

#[derive(Clone, Debug)]
pub struct ColdHigherAritySolveReceipt {
    pub backend: &'static str,
    pub arity_m: usize,
    pub p: u64,
    pub n: u64,
    pub j_invariant: u64,
    pub b_size: usize,
    pub trials: usize,
    pub relations_collected: usize,
    pub ordered_stream_fnv64: u64,
    pub decomp_unit_inv_ops: u64,
    pub decomp_fermat_ops: u64,
    pub total_cold_unit_ops: u64,
    pub total_cold_fermat_ops: u64,
    pub linear_algebra_zn_ops: u64,
    pub wall_time_us: u64,
    pub recovered_x: u64,
    pub verified_xg_eq_q: bool,
}

#[inline]
fn fnv64_mix(mut h: u64, v: u64) -> u64 {
    for byte in v.to_le_bytes() {
        h ^= byte as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01B3);
    }
    h
}

fn try_solve_dlog_mod_n(
    rows: &[(Vec<(usize, u64)>, u64)],
    n_unknowns: usize,
    q_col: usize,
    n_mod: u64,
) -> (Option<u64>, u64) {
    if rows.len() < n_unknowns {
        return (None, 0);
    }
    let mut mat = vec![vec![0u64; n_unknowns + 1]; rows.len()];
    for (r_idx, (sparse, rhs)) in rows.iter().enumerate() {
        for &(c, v) in sparse {
            mat[r_idx][c] = (mat[r_idx][c] + v) % n_mod;
        }
        mat[r_idx][n_unknowns] = rhs % n_mod;
    }

    let mut zn_ops = 0u64;
    let mut piv_row_for_col = vec![None; n_unknowns];
    let mut r = 0usize;
    let m_rows = mat.len();

    for c in 0..n_unknowns {
        let Some(piv) = (r..m_rows).find(|&i| mat[i][c] != 0) else {
            continue;
        };
        mat.swap(r, piv);
        let inv_p = invmod(mat[r][c], n_mod);
        zn_ops += 1;
        for j in c..=n_unknowns {
            if mat[r][j] != 0 {
                mat[r][j] = mulmod(mat[r][j], inv_p, n_mod);
                zn_ops += 1;
            }
        }
        let prow = mat[r].clone();
        for (i, row) in mat.iter_mut().enumerate() {
            if i != r && row[c] != 0 {
                let fac = row[c];
                for j in c..=n_unknowns {
                    if prow[j] != 0 {
                        row[j] = submod(row[j], mulmod(fac, prow[j], n_mod), n_mod);
                        zn_ops += 2;
                    }
                }
            }
        }
        piv_row_for_col[c] = Some(r);
        r += 1;
    }

    for row in &mat[r..m_rows] {
        if row[..n_unknowns].iter().all(|&v| v == 0) && row[n_unknowns] != 0 {
            return (None, zn_ops);
        }
    }
    let Some(qr) = piv_row_for_col[q_col] else {
        return (None, zn_ops);
    };
    for c in 0..n_unknowns {
        if c != q_col && mat[qr][c] != 0 {
            return (None, zn_ops);
        }
    }
    (Some(mat[qr][n_unknowns] % n_mod), zn_ops)
}

pub fn solve_cold_higher_arity_pure_ic(
    curve: &CertifiedOrdinaryCurveFp,
    gen_g: (u64, u64),
    target_q: (u64, u64),
    b_size: usize,
    arity_m: usize,
    backend: PureIcBackend,
    seed: u64,
) -> Result<ColdHigherAritySolveReceipt, String> {
    assert!(arity_m == 4 || arity_m == 5);
    curve.assert_pure_ic_fb_bound(b_size);
    assert!(curve.on_curve(Some(gen_g)) && curve.on_curve(Some(target_q)));

    let t0 = Instant::now();
    let (base, base_counts) = with_op_counting(|| build_small_x_principal_base(curve, b_size));
    let mut total_cold_counts: FieldOpCounts = base_counts;

    let n_mod = curve.n;
    let q_col = b_size;
    let n_unknowns = b_size + 1;

    let mut rows: Vec<(Vec<(usize, u64)>, u64)> = Vec::new();
    let aj_row: Vec<(usize, u64)> = (0..b_size).map(|i| (i, 1u64)).collect();
    rows.push((aj_row, 0u64));

    let mut rng = seed ^ 0x9E37_79B9_7F4A_7C15u64 ^ ((arity_m as u64) << 24);
    let mut next_u64 = || -> u64 {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        rng
    };

    let mut trials = 0usize;
    let mut decomp_unit_ops = 0u64;
    let mut decomp_fermat_ops = 0u64;
    let mut la_ops_total = 0u64;
    let mut stream_hash = 0xcbf2_9ce4_8422_2325u64;
    let target_rows = b_size + 3;

    let mut a_t = (next_u64() % (n_mod - 1)) + 1;
    let mut b_t = (next_u64() % (n_mod - 1)) + 1;
    let step_a1 = (next_u64() % (n_mod - 2)) + 1;
    let step_b1 = (next_u64() % (n_mod - 2)) + 1;
    let ((mut cur_pt, step_pt), init_walk_counts) = with_op_counting(|| {
        let c0 = curve.add(
            curve.scalar_mul(Some(gen_g), a_t),
            curve.scalar_mul(Some(target_q), b_t),
        );
        let sp = curve
            .add(
                curve.scalar_mul(Some(gen_g), step_a1),
                curve.scalar_mul(Some(target_q), step_b1),
            )
            .expect("nonzero step point");
        (c0, sp)
    });
    total_cold_counts = total_cold_counts.plus(init_walk_counts);

    let max_trials = 25_000usize;
    while trials < max_trials {
        let cand_opt = cur_pt;
        let ca = a_t;
        let cb = b_t;
        let (next_pt, step_counts) = with_op_counting(|| curve.add(cur_pt, Some(step_pt)));
        cur_pt = next_pt;
        total_cold_counts = total_cold_counts.plus(step_counts);
        a_t = (a_t + step_a1) % n_mod;
        b_t = (b_t + step_b1) % n_mod;

        let Some(r_pt) = cand_opt else {
            continue;
        };
        if r_pt.1 == 0 || base.index_by_x.contains_key(&r_pt.0) {
            continue;
        }
        stream_hash = fnv64_mix(fnv64_mix(stream_hash, r_pt.0), r_pt.1);
        trials += 1;

        let (sys, sys_counts) =
            with_op_counting(|| build_rr_pade_higher_system(curve, &base, r_pt, arity_m));
        total_cold_counts = total_cold_counts.plus(sys_counts);

        let out = match backend {
            PureIcBackend::UnweightedGrevlexF4 => ug_f4_solve(curve, &base, &sys),
            PureIcBackend::PpwGbm => ppw_gbm_solve(curve, &base, &sys),
        };
        decomp_unit_ops += out.op_counts.unit_inv_total();
        decomp_fermat_ops += out.op_counts.fermat_total(curve.p);
        total_cold_counts = total_cold_counts.plus(out.op_counts);

        for tuple in out.fb_witness_tuples {
            let (_, row_counts) = with_op_counting(|| {
                let mut coeff_map = vec![0u64; n_unknowns];
                for idx in tuple {
                    coeff_map[idx] = addmod(coeff_map[idx], 1, n_mod);
                }
                coeff_map[q_col] = negmod(cb, n_mod);
                let sparse: Vec<(usize, u64)> = coeff_map
                    .into_iter()
                    .enumerate()
                    .filter(|&(_, v)| v != 0)
                    .collect();
                rows.push((sparse, ca));
            });
            total_cold_counts = total_cold_counts.plus(row_counts);
        }

        if rows.len() >= target_rows {
            let (sol_opt, la_ops) = try_solve_dlog_mod_n(&rows, n_unknowns, q_col, n_mod);
            la_ops_total += la_ops;
            if let Some(x_rec) = sol_opt {
                let (verified, ver_counts) =
                    with_op_counting(|| curve.scalar_mul(Some(gen_g), x_rec) == Some(target_q));
                total_cold_counts = total_cold_counts.plus(ver_counts);
                assert!(verified, "Pure-IC `[x]G == Q` verification failed!");
                let wall_time_us = (t0.elapsed().as_micros() as u64).max(1);
                return Ok(ColdHigherAritySolveReceipt {
                    backend: backend.as_str(),
                    arity_m,
                    p: curve.p,
                    n: curve.n,
                    j_invariant: curve.j_invariant,
                    b_size,
                    trials,
                    relations_collected: rows.len(),
                    ordered_stream_fnv64: stream_hash,
                    decomp_unit_inv_ops: decomp_unit_ops,
                    decomp_fermat_ops,
                    total_cold_unit_ops: total_cold_counts.unit_inv_total() + la_ops_total,
                    total_cold_fermat_ops: total_cold_counts.fermat_total(curve.p) + la_ops_total,
                    linear_algebra_zn_ops: la_ops_total,
                    wall_time_us,
                    recovered_x: x_rec,
                    verified_xg_eq_q: verified,
                });
            }
        }
    }
    Err(format!(
        "Pure-IC solver exhausted {max_trials} trials without full rank"
    ))
}
