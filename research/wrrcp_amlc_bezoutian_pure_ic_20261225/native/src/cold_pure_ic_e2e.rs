//! Paired Scalar-Blind Coordinate-Only Cold End-to-End Pure Index Calculus ECDLP Solver
//! (`m in {3, 4, 5}`, `|B| < 0.48 * sqrt(n)`, zero BSGS / Pollard-rho / Kangaroo / MITM /
//! solver `0..p` scans) comparing:
//! 1. `UG-F4` (Unweighted F4 baseline)
//! 2. `PPW-GBM` (PR #3259 pole-deficit weighted Gebauer-Möller baseline)
//! 3. `BMT-SL-WSLP` (PR #3285 2-probe straight-line syzygy DAG baseline)
//! 4. `WRRCP-AMLC` (Same-walk `+R_t` chained Weierstrass Riemann-Roch Cotangent Precompilation
//!    + Reverse-Mode Adjoint Monomial Liveness Cone + 1D Scalar Witness Verification)
//! 5. `WRRCP-AMLC-DualPM` (Chained Dual-Orientation `+-R_t` Cotangent Butterfly capturing both
//!    `+++..+` and `---..-` full-point branches from each walked abscissa `x_t`).

use std::time::Instant;

use crate::amlc_wslp::{compile_wrrcp_amlc, wrrcp_amlc_solve_targets, WrrcpEvalMode};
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
    WrrcpAmlcSameWalk,
    WrrcpAmlcDualPm,
}

impl PureIcBackend {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::UnweightedGrevlexF4 => "UG-F4",
            Self::PpwGbm => "PPW-GBM",
            Self::BmtSlWslp => "BMT-SL-WSLP",
            Self::WrrcpAmlcSameWalk => "WRRCP-AMLC",
            Self::WrrcpAmlcDualPm => "WRRCP-AMLC-DualPM",
        }
    }
}

#[derive(Clone, Debug)]
pub struct ColdPureIcReceipt {
    pub backend: &'static str,
    pub arity_m: usize,
    pub p: u64,
    pub curve_a: u64,
    pub curve_b: u64,
    pub n: u64,
    pub j_invariant: u64,
    pub b_size: usize,
    pub batch_size: usize,
    pub walk_points_tested: usize,
    pub oriented_queries_evaluated: usize,
    pub relations_collected: usize,
    pub ordered_stream_fnv64: u64,
    pub decomp_counts: FieldOpCounts,
    pub decomp_fermat_ops: u64,
    pub total_cold_counts: FieldOpCounts,
    pub total_cold_fermat_ops: u64,
    pub total_cold_f256_equiv_ops: u64,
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

pub fn solve_cold_pure_ic_m345(
    curve: &VerifiedOrdinaryCurveFp,
    gen_g: (u64, u64),
    target_q: (u64, u64),
    b_size: usize,
    arity_m: usize,
    backend: PureIcBackend,
    batch_width: usize,
    seed: u64,
) -> Result<ColdPureIcReceipt, String> {
    assert!(matches!(arity_m, 3..=5));
    assert!(batch_width >= 1);
    curve.assert_pure_ic_fb_bound(b_size);
    assert!(curve.on_curve(Some(gen_g)) && curve.on_curve(Some(target_q)));

    let t0 = Instant::now();
    let (base, setup_base_counts) =
        with_op_counting(|| build_small_x_principal_base(curve, b_size));
    let mut total_cold_counts = setup_base_counts;
    let n_mod = curve.n;
    let q_col = b_size;
    let n_unknowns = b_size + 1;

    // Free Abel-Jacobi principal-divisor relation #0: `sum_{i=0}^{B-1} log_G(P_i) == 0 (mod n)`.
    let mut rows: Vec<(Vec<(usize, u64)>, u64)> = Vec::new();
    rows.push(((0..b_size).map(|i| (i, 1u64)).collect(), 0u64));

    let mut decomp_counts = FieldOpCounts::default();
    let compiled_bmt = if backend == PureIcBackend::BmtSlWslp {
        let w = compile_bmt_wslp(curve, &base, b_size, arity_m);
        decomp_counts = decomp_counts.plus(w.compile_counts);
        total_cold_counts = total_cold_counts.plus(w.compile_counts);
        Some(w)
    } else {
        None
    };

    let compiled_amlc = if matches!(
        backend,
        PureIcBackend::WrrcpAmlcSameWalk | PureIcBackend::WrrcpAmlcDualPm
    ) {
        let w = compile_wrrcp_amlc(curve, &base, b_size, arity_m);
        decomp_counts = decomp_counts.plus(w.total_compile_counts);
        total_cold_counts = total_cold_counts.plus(w.total_compile_counts);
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
    let ((step_pt, mut lane_a, mut lane_b, mut lane_pts), walk_init_counts) =
        with_op_counting(|| {
            let s_pt = curve
                .add(
                    curve.scalar_mul(Some(gen_g), step_a),
                    curve.scalar_mul(Some(target_q), step_b),
                )
                .expect("non-identity walk step");
            let mut la = Vec::with_capacity(batch_width);
            let mut lb = Vec::with_capacity(batch_width);
            let mut lpts: Vec<AffinePoint> = Vec::with_capacity(batch_width);
            for _ in 0..batch_width {
                let a0 = (next_u64() % (n_mod - 1)) + 1;
                let b0 = (next_u64() % (n_mod - 1)) + 1;
                let p0 = curve.add(
                    curve.scalar_mul(Some(gen_g), a0),
                    curve.scalar_mul(Some(target_q), b0),
                );
                la.push(a0);
                lb.push(b0);
                lpts.push(p0);
            }
            (s_pt, la, lb, lpts)
        });
    total_cold_counts = total_cold_counts.plus(walk_init_counts);

    let mut walk_points_tested = 0usize;
    let mut oriented_queries = 0usize;
    let mut la_ops_total = 0u64;
    let mut stream_hash = 0xcbf2_9ce4_8422_2325u64;
    let min_rows_to_check = n_unknowns;
    let max_batches = 600usize;

    for _batch_round in 0..max_batches {
        let mut cand_meta: Vec<((u64, u64), u64, u64)> = Vec::with_capacity(batch_width);
        for l in 0..batch_width {
            if let Some(pt) = lane_pts[l] {
                if pt.1 != 0 && !base.index_by_x.contains_key(&pt.0) {
                    stream_hash = fnv64_mix(fnv64_mix(stream_hash, pt.0), pt.1);
                    cand_meta.push((pt, lane_a[l], lane_b[l]));
                }
            }
        }

        if !cand_meta.is_empty() {
            let mut added_any = false;

            match backend {
                PureIcBackend::UnweightedGrevlexF4
                | PureIcBackend::PpwGbm
                | PureIcBackend::BmtSlWslp => {
                    walk_points_tested += cand_meta.len();
                    oriented_queries += cand_meta.len();
                    let (systems, sys_build_counts) = with_op_counting(|| {
                        cand_meta
                            .iter()
                            .map(|&(pt, _, _)| {
                                build_rr_pade_unified_system(curve, &base, pt, arity_m)
                            })
                            .collect::<Vec<_>>()
                    });
                    decomp_counts = decomp_counts.plus(sys_build_counts);
                    total_cold_counts = total_cold_counts.plus(sys_build_counts);

                    let witness_batches: Vec<Vec<Vec<usize>>> = match backend {
                        PureIcBackend::UnweightedGrevlexF4 => systems
                            .iter()
                            .map(|sys| {
                                let o = ug_f4_solve(curve, &base, sys);
                                decomp_counts = decomp_counts.plus(o.op_counts);
                                total_cold_counts = total_cold_counts.plus(o.op_counts);
                                o.fb_witness_tuples
                            })
                            .collect(),
                        PureIcBackend::PpwGbm => systems
                            .iter()
                            .map(|sys| {
                                let o = ppw_gbm_solve(curve, &base, sys);
                                decomp_counts = decomp_counts.plus(o.op_counts);
                                total_cold_counts = total_cold_counts.plus(o.op_counts);
                                o.fb_witness_tuples
                            })
                            .collect(),
                        PureIcBackend::BmtSlWslp => {
                            let rep = bmt_wslp_solve_batch(
                                curve,
                                &base,
                                compiled_bmt.as_ref().unwrap(),
                                &systems,
                            );
                            decomp_counts = decomp_counts.plus(rep.batch_op_counts);
                            total_cold_counts = total_cold_counts.plus(rep.batch_op_counts);
                            rep.witness_tuples_per_target
                        }
                        _ => unreachable!(),
                    };

                    for ((_pt, a_val, b_val), tuples) in cand_meta.iter().zip(witness_batches) {
                        for tup in tuples {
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
                }
                PureIcBackend::WrrcpAmlcSameWalk => {
                    walk_points_tested += cand_meta.len();
                    let pts_only: Vec<(u64, u64)> =
                        cand_meta.iter().map(|&(pt, _, _)| pt).collect();
                    let rep = wrrcp_amlc_solve_targets(
                        curve,
                        &base,
                        compiled_amlc.as_ref().unwrap(),
                        &pts_only,
                        WrrcpEvalMode::TriangularPowerBasis,
                        false,
                    );
                    decomp_counts = decomp_counts.plus(rep.batch_op_counts);
                    total_cold_counts = total_cold_counts.plus(rep.batch_op_counts);
                    oriented_queries += rep.witness_tuples_per_target.len();

                    for ((_pt, a_val, b_val), tuples) in
                        cand_meta.iter().zip(rep.witness_tuples_per_target)
                    {
                        for tup in tuples {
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
                }
                PureIcBackend::WrrcpAmlcDualPm => {
                    // Match exact solver batch width `batch_width` (`2 * sub_chunk == batch_width` oriented queries)!
                    let sub_chunk = (batch_width / 2).max(1);
                    for chunk in cand_meta.chunks(sub_chunk) {
                        walk_points_tested += chunk.len();
                        let pts_only: Vec<(u64, u64)> =
                            chunk.iter().map(|&(pt, _, _)| pt).collect();
                        let rep = wrrcp_amlc_solve_targets(
                            curve,
                            &base,
                            compiled_amlc.as_ref().unwrap(),
                            &pts_only,
                            WrrcpEvalMode::TriangularPowerBasis,
                            true,
                        );
                        decomp_counts = decomp_counts.plus(rep.batch_op_counts);
                        total_cold_counts = total_cold_counts.plus(rep.batch_op_counts);
                        oriented_queries += rep.witness_tuples_per_target.len();

                        let mut chunk_added = false;
                        for (t_i, &(_pt, a_val, b_val)) in chunk.iter().enumerate() {
                            for tup in &rep.witness_tuples_per_target[2 * t_i] {
                                let mut counts_by_col = vec![0u64; n_unknowns];
                                for &idx in tup {
                                    counts_by_col[idx] = (counts_by_col[idx] + 1) % n_mod;
                                }
                                counts_by_col[q_col] = negmod(b_val, n_mod);
                                let sparse_row: Vec<(usize, u64)> = counts_by_col
                                    .into_iter()
                                    .enumerate()
                                    .filter(|&(_, v)| v != 0)
                                    .collect();
                                rows.push((sparse_row, a_val % n_mod));
                                chunk_added = true;
                            }
                            let neg_a = negmod(a_val, n_mod);
                            let neg_b = negmod(b_val, n_mod);
                            for tup in &rep.witness_tuples_per_target[2 * t_i + 1] {
                                let mut counts_by_col = vec![0u64; n_unknowns];
                                for &idx in tup {
                                    counts_by_col[idx] = (counts_by_col[idx] + 1) % n_mod;
                                }
                                counts_by_col[q_col] = negmod(neg_b, n_mod);
                                let sparse_row: Vec<(usize, u64)> = counts_by_col
                                    .into_iter()
                                    .enumerate()
                                    .filter(|&(_, v)| v != 0)
                                    .collect();
                                rows.push((sparse_row, neg_a));
                                chunk_added = true;
                            }
                        }
                        if chunk_added && rows.len() >= min_rows_to_check {
                            let (maybe_x, zn_ops) =
                                try_solve_dlog_mod_n(&rows, n_unknowns, q_col, n_mod);
                            la_ops_total += zn_ops;
                            if let Some(x_rec) = maybe_x {
                                let (check_pt, verify_counts) =
                                    with_op_counting(|| curve.scalar_mul(Some(gen_g), x_rec));
                                total_cold_counts = total_cold_counts.plus(verify_counts);
                                if check_pt != Some(target_q) {
                                    return Err(format!(
                                        "recovered scalar x={x_rec} failed [x]G == Q verification"
                                    ));
                                }
                                let wall_time_us = (t0.elapsed().as_micros() as u64).max(1);
                                return Ok(ColdPureIcReceipt {
                                    backend: backend.as_str(),
                                    arity_m,
                                    p: curve.p,
                                    curve_a: curve.a,
                                    curve_b: curve.b,
                                    n: curve.n,
                                    j_invariant: curve.j_invariant,
                                    b_size,
                                    batch_size: batch_width,
                                    walk_points_tested,
                                    oriented_queries_evaluated: oriented_queries,
                                    relations_collected: rows.len(),
                                    ordered_stream_fnv64: stream_hash,
                                    decomp_counts,
                                    decomp_fermat_ops: decomp_counts.fermat_total(curve.p),
                                    total_cold_counts,
                                    total_cold_fermat_ops: total_cold_counts.fermat_total(curve.p)
                                        + la_ops_total,
                                    total_cold_f256_equiv_ops: total_cold_counts.fermat_256_equiv()
                                        + la_ops_total,
                                    linear_algebra_zn_ops: la_ops_total,
                                    wall_time_us,
                                    recovered_x: x_rec,
                                    verified_xg_eq_q: true,
                                });
                            }
                        }
                    }
                    // Already checked `try_solve_dlog_mod_n` after each sub-chunk above
                }
            }

            if added_any && rows.len() >= min_rows_to_check {
                let (maybe_x, zn_ops) = try_solve_dlog_mod_n(&rows, n_unknowns, q_col, n_mod);
                la_ops_total += zn_ops;
                if let Some(x_rec) = maybe_x {
                    let (check_pt, verify_counts) =
                        with_op_counting(|| curve.scalar_mul(Some(gen_g), x_rec));
                    total_cold_counts = total_cold_counts.plus(verify_counts);
                    if check_pt != Some(target_q) {
                        return Err(format!(
                            "recovered scalar x={x_rec} failed [x]G == Q verification"
                        ));
                    }
                    let wall_time_us = (t0.elapsed().as_micros() as u64).max(1);
                    return Ok(ColdPureIcReceipt {
                        backend: backend.as_str(),
                        arity_m,
                        p: curve.p,
                        curve_a: curve.a,
                        curve_b: curve.b,
                        n: curve.n,
                        j_invariant: curve.j_invariant,
                        b_size,
                        batch_size: batch_width,
                        walk_points_tested,
                        oriented_queries_evaluated: oriented_queries,
                        relations_collected: rows.len(),
                        ordered_stream_fnv64: stream_hash,
                        decomp_counts,
                        decomp_fermat_ops: decomp_counts.fermat_total(curve.p),
                        total_cold_counts,
                        total_cold_fermat_ops: total_cold_counts.fermat_total(curve.p)
                            + la_ops_total,
                        total_cold_f256_equiv_ops: total_cold_counts.fermat_256_equiv()
                            + la_ops_total,
                        linear_algebra_zn_ops: la_ops_total,
                        wall_time_us,
                        recovered_x: x_rec,
                        verified_xg_eq_q: true,
                    });
                }
            }
        }

        let (_, walk_counts) = with_op_counting(|| {
            if batch_width > 1 {
                curve.batch_add_constant(&mut lane_pts, step_pt);
            } else {
                for slot in &mut lane_pts {
                    *slot = curve.add(*slot, Some(step_pt));
                }
            }
        });
        decomp_counts = decomp_counts.plus(walk_counts);
        total_cold_counts = total_cold_counts.plus(walk_counts);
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
