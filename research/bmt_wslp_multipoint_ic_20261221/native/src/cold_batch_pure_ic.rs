//! Paired Cold End-to-End Unified Higher-Arity (`m in {3, 4, 5}`, `S_4` / `S_5` / `S_6`)
//! Pure Index Calculus ECDLP Solver comparing `UG-F4`, `PPW-GBM`, and Cold-Compiled
//! Batched Multi-Target `BMT-SL-WSLP` (`|B| < 0.48 * sqrt(n)`, zero BSGS / Pollard-rho /
//! Kangaroo / MITM / `0..p` scans, free Abel-Jacobi Row #0, modular LA over `Z/nZ`,
//! and direct on-curve `[x]G == Q` verification).

use crate::bmt_wslp::{bmt_wslp_solve_batch, compile_bmt_wslp};
use crate::f4_and_resultant::ug_f4_solve;
use crate::fp_curve::{
    invmod, mulmod, negmod, submod, with_op_counting, AffinePoint, FieldOpCounts,
    VerifiedOrdinaryCurveFp,
};
use crate::ppw_gbm::ppw_gbm_solve;
use crate::rr_pade_unified::{build_rr_pade_unified_system, build_small_x_principal_base};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PureIcBackend {
    UnweightedGrevlexF4,
    PpwGbm,
    BmtSlWslp,
}

impl PureIcBackend {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::UnweightedGrevlexF4 => "UG-F4",
            Self::PpwGbm => "PPW-GBM",
            Self::BmtSlWslp => "BMT-SL-WSLP",
        }
    }
}

#[derive(Clone, Debug)]
pub struct ColdUnifiedPureIcReceipt {
    pub backend: &'static str,
    pub arity_m: usize,
    pub p: u64,
    pub n: u64,
    pub j_invariant: u64,
    pub b_size: usize,
    pub batch_size: usize,
    pub trials: usize,
    pub relations_collected: usize,
    pub decomp_counts: FieldOpCounts,
    pub decomp_unit_inv_ops: u64,
    pub decomp_fermat_ops: u64,
    pub decomp_f256_equiv_ops: u64,
    pub linear_algebra_zn_ops: u64,
    pub recovered_x: u64,
    pub verified_xg_eq_q: bool,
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

    for (c, piv_slot) in piv_row_for_col.iter_mut().enumerate().take(n_unknowns) {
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
                for (j, &pj) in prow.iter().enumerate().skip(c) {
                    if pj != 0 {
                        row[j] = submod(row[j], mulmod(fac, pj, n_mod), n_mod);
                        zn_ops += 2;
                    }
                }
            }
        }
        *piv_slot = Some(r);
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

/// Solve cold ECDLP `(curve, gen_g, target_q)` at arity `arity_m in {3, 4, 5}` using
/// `batch_width` parallel deterministic walk lanes `R_{l, k} = [a_{l, k}]G + [b_{l, k}]Q`
/// so all three backends (`UG-F4`, `PPW-GBM`, `BMT-SL-WSLP`) traverse the exact same
/// sequence of batch-walk targets!
pub fn solve_cold_pure_ic_m345(
    curve: &VerifiedOrdinaryCurveFp,
    gen_g: (u64, u64),
    target_q: (u64, u64),
    b_size: usize,
    arity_m: usize,
    backend: PureIcBackend,
    batch_width: usize,
    seed: u64,
) -> Result<ColdUnifiedPureIcReceipt, String> {
    assert!(matches!(arity_m, 3..=5));
    assert!(batch_width >= 1);
    curve.assert_pure_ic_fb_bound(b_size);
    assert!(curve.on_curve(Some(gen_g)) && curve.on_curve(Some(target_q)));

    let base = build_small_x_principal_base(curve, b_size);
    let n_mod = curve.n;
    let q_col = b_size;
    let n_unknowns = b_size + 1;

    // Free Abel-Jacobi principal-divisor relation #0: `sum_{i=0}^{B-1} log_G(P_i) == 0 (mod n)`.
    let mut rows: Vec<(Vec<(usize, u64)>, u64)> = Vec::new();
    rows.push(((0..b_size).map(|i| (i, 1u64)).collect(), 0u64));

    let mut decomp_counts = FieldOpCounts::default();
    // Cold online 2-probe compilation is 100% charged to `BMT-SL-WSLP`'s cold ledger!
    let compiled_wslp = if backend == PureIcBackend::BmtSlWslp {
        let w = compile_bmt_wslp(curve, &base, b_size, arity_m);
        decomp_counts = decomp_counts.plus(w.compile_counts);
        Some(w)
    } else {
        None
    };

    let mut rng = seed ^ 0x9E37_79B9_7F4A_7C15u64 ^ ((arity_m as u64) << 24);
    let mut next_u64 = || -> u64 {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        rng
    };

    let step_a = (next_u64() % (n_mod - 2)) + 1;
    let step_b = (next_u64() % (n_mod - 2)) + 1;
    let step_pt = curve
        .add(
            curve.scalar_mul(Some(gen_g), step_a),
            curve.scalar_mul(Some(target_q), step_b),
        )
        .expect("non-identity walk step");

    let mut lane_a = Vec::with_capacity(batch_width);
    let mut lane_b = Vec::with_capacity(batch_width);
    let mut lane_pts: Vec<AffinePoint> = Vec::with_capacity(batch_width);
    for _ in 0..batch_width {
        let a0 = (next_u64() % (n_mod - 1)) + 1;
        let b0 = (next_u64() % (n_mod - 1)) + 1;
        let p0 = curve.add(
            curve.scalar_mul(Some(gen_g), a0),
            curve.scalar_mul(Some(target_q), b0),
        );
        lane_a.push(a0);
        lane_b.push(b0);
        lane_pts.push(p0);
    }

    let mut trials = 0usize;
    let mut la_ops_total = 0u64;
    let min_rows_to_check = b_size + 2;
    let max_batches = 600usize;

    for _batch_round in 0..max_batches {
        // Collect valid candidate targets in the current batch slice.
        let mut cand_meta: Vec<((u64, u64), u64, u64)> = Vec::with_capacity(batch_width);
        for l in 0..batch_width {
            if let Some(pt) = lane_pts[l] {
                if pt.1 != 0 && !base.index_by_x.contains_key(&pt.0) {
                    cand_meta.push((pt, lane_a[l], lane_b[l]));
                }
            }
        }

        if !cand_meta.is_empty() {
            trials += cand_meta.len();
            let (systems, sys_build_counts) = with_op_counting(|| {
                cand_meta
                    .iter()
                    .map(|&(pt, _, _)| build_rr_pade_unified_system(curve, &base, pt, arity_m))
                    .collect::<Vec<_>>()
            });
            decomp_counts = decomp_counts.plus(sys_build_counts);

            let witness_batches: Vec<Vec<Vec<usize>>> = match backend {
                PureIcBackend::UnweightedGrevlexF4 => systems
                    .iter()
                    .map(|sys| {
                        let o = ug_f4_solve(curve, &base, sys);
                        decomp_counts = decomp_counts.plus(o.op_counts);
                        o.fb_witness_tuples
                    })
                    .collect(),
                PureIcBackend::PpwGbm => systems
                    .iter()
                    .map(|sys| {
                        let o = ppw_gbm_solve(curve, &base, sys);
                        decomp_counts = decomp_counts.plus(o.op_counts);
                        o.fb_witness_tuples
                    })
                    .collect(),
                PureIcBackend::BmtSlWslp => {
                    let rep = bmt_wslp_solve_batch(
                        curve,
                        &base,
                        compiled_wslp.as_ref().unwrap(),
                        &systems,
                    );
                    decomp_counts = decomp_counts.plus(rep.batch_op_counts);
                    rep.witness_tuples_per_target
                }
            };

            let mut added_any = false;
            for ((_pt, a_val, b_val), tuples) in cand_meta.iter().zip(witness_batches.into_iter()) {
                for tup in tuples {
                    // `sum_{k=1}^m log_G(P_{tup[k]}) - b_val * x == a_val (mod n)`
                    let mut counts_by_col = vec![0u64; n_unknowns];
                    for idx in tup {
                        counts_by_col[idx] = (counts_by_col[idx] + 1) % n_mod;
                    }
                    counts_by_col[q_col] = negmod(*b_val, n_mod);
                    let sparse_row: Vec<(usize, u64)> = counts_by_col
                        .into_iter()
                        .enumerate()
                        .filter(|&(_, v)| v != 0)
                        .collect();
                    rows.push((sparse_row, *a_val % n_mod));
                    added_any = true;
                }
            }

            if added_any && rows.len() >= min_rows_to_check {
                let (maybe_x, zn_ops) = try_solve_dlog_mod_n(&rows, n_unknowns, q_col, n_mod);
                la_ops_total += zn_ops;
                if let Some(x_rec) = maybe_x {
                    let check_pt = curve.scalar_mul(Some(gen_g), x_rec);
                    let ok = check_pt == Some(target_q);
                    if !ok {
                        return Err(format!(
                            "recovered scalar x={x_rec} failed [x]G == Q verification"
                        ));
                    }
                    return Ok(ColdUnifiedPureIcReceipt {
                        backend: backend.as_str(),
                        arity_m,
                        p: curve.p,
                        n: curve.n,
                        j_invariant: curve.j_invariant,
                        b_size,
                        batch_size: batch_width,
                        trials,
                        relations_collected: rows.len(),
                        decomp_counts,
                        decomp_unit_inv_ops: decomp_counts.unit_inv_total(),
                        decomp_fermat_ops: decomp_counts.fermat_total(curve.p),
                        decomp_f256_equiv_ops: decomp_counts.fermat_256_equiv(),
                        linear_algebra_zn_ops: la_ops_total,
                        recovered_x: x_rec,
                        verified_xg_eq_q: true,
                    });
                }
            }
        }

        // Advance all `batch_width` lanes (`BMT-SL-WSLP` uses Montgomery batch affine addition!).
        let (_, walk_counts) = with_op_counting(|| {
            if backend == PureIcBackend::BmtSlWslp && batch_width > 1 {
                curve.batch_add_constant(&mut lane_pts, step_pt);
            } else {
                for slot in &mut lane_pts {
                    *slot = curve.add(*slot, Some(step_pt));
                }
            }
        });
        decomp_counts = decomp_counts.plus(walk_counts);
        for l in 0..batch_width {
            lane_a[l] = (lane_a[l] + step_a) % n_mod;
            lane_b[l] = (lane_b[l] + step_b) % n_mod;
        }
    }

    Err(format!(
        "exceeded max_batches={max_batches} without full rank (rows={}/{n_unknowns})",
        rows.len()
    ))
}
