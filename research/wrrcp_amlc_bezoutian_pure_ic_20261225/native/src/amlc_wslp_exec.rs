//! Shift-Inlined Flat SoA Register-Tape Executor (`wrrcp_amlc_solve_targets`) for `CompiledWrrcpAmlc`,
//! supporting Triangular Power-Basis Evaluation (`WRRCP-TriMat`), Shared Binary Subproduct-Tree
//! Fast Multipoint Evaluation (`WRRCP-FME`), Dual-Orientation `+-R_t` Butterfly, First-Touch
//! Scalar Negation (`0` adds on first-touch column writes), Unnormalized Single-Consumer & Terminal
//! Generator Fusion, and `O(m * B)` 1D Scalar Univariate Witness Verification.

use crate::amlc_wslp::{AmlcRealOp, CompiledWrrcpAmlc, WrrcpEvalMode};
use crate::bmt_wslp::BatchEliminationReport;
use crate::fp_curve::{
    addmod, montgomery_batch_invert_in_place, mulmod, negmod, submod, with_op_counting,
    FieldOpCounts, VerifiedOrdinaryCurveFp,
};
use crate::ppw_gbm::ppw_gbm_solve;
use crate::rr_pade_unified::PrincipalPadeBase;
use crate::wrrcp_cotangent::{verify_and_lift_1d_scalar_witness, Scalar1dWitnessOutcome};

pub fn wrrcp_amlc_solve_targets(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    compiled: &CompiledWrrcpAmlc,
    targets: &[(u64, u64)],
    eval_mode: WrrcpEvalMode,
    dual_pm: bool,
) -> BatchEliminationReport {
    let p = curve.p;
    let oriented_targets: Vec<(u64, u64)> = if dual_pm {
        let mut v = Vec::with_capacity(2 * targets.len());
        for &(x, y) in targets {
            v.push((x, y));
            v.push((x, if y == 0 { 0 } else { p - y }));
        }
        v
    } else {
        targets.to_vec()
    };

    if compiled.always_fallback {
        let mut out = Vec::with_capacity(oriented_targets.len());
        let mut counts = FieldOpCounts::default();
        for &pt in &oriented_targets {
            let (sys, c_sys) =
                with_op_counting(|| compiled.wrrcp.eval_full_system_at_target(curve, pt));
            let fb = ppw_gbm_solve(curve, base, &sys);
            counts = counts.plus(c_sys).plus(fb.op_counts);
            out.push(fb.fb_witness_tuples);
        }
        return BatchEliminationReport {
            witness_tuples_per_target: out,
            batch_op_counts: counts,
            fast_unsat_count: 0,
            fast_sat_count: 0,
            fallback_count: oriented_targets.len(),
        };
    }

    let t_batch = oriented_targets.len();
    let n_cols = compiled.n_cols;
    let n_vars = compiled.n_vars;
    let n_real = compiled.real_ops.len();

    let ((fast_outcomes, fast_unsat, fast_sat), mut total_counts) = with_op_counting(|| {
        // 1. Evaluate ONLY live input monomials via WRRCP Triangular Power Basis or Subproduct-Tree FME
        let live_vals =
            match eval_mode {
                WrrcpEvalMode::TriangularPowerBasis => compiled
                    .wrrcp
                    .eval_live_inputs_trimat_batch(targets, &compiled.live_input_specs, dual_pm, p),
                WrrcpEvalMode::SubproductTreeFme => compiled.wrrcp.eval_live_inputs_fme_batch(
                    targets,
                    &compiled.live_input_specs,
                    dual_pm,
                    p,
                ),
            };

        // 2. Flat zero-allocation target-major register tape + lazy `gen_inv_scale` table
        let mut gen_offsets = Vec::with_capacity(n_real);
        let mut gen_strides = Vec::with_capacity(n_real);
        let mut total_tape_words = 0usize;
        for op in &compiled.real_ops {
            let len = match op {
                AmlcRealOp::Input { live_tail_cols, .. }
                | AmlcRealOp::Spoly { live_tail_cols, .. } => live_tail_cols.len(),
            };
            gen_offsets.push(total_tape_words);
            gen_strides.push(len);
            total_tape_words += len * t_batch;
        }
        let mut tape = vec![0u64; total_tape_words];
        let mut gen_inv_scale = vec![1u64; n_real * t_batch];
        let mut alive_t = vec![true; t_batch];
        let mut work_buf = vec![0u64; n_cols];
        let mut touched_cols: Vec<usize> = Vec::with_capacity(n_cols);
        let mut lead_vals = vec![1u64; t_batch];
        let mut to_inv = Vec::with_capacity(t_batch);

        for (g_idx, op) in compiled.real_ops.iter().enumerate() {
            to_inv.clear();
            let g_off = gen_offsets[g_idx];
            let g_stride = gen_strides[g_idx];
            let g_scale_base = g_idx * t_batch;

            match op {
                AmlcRealOp::Input {
                    input_loads,
                    reducers,
                    guard_zero_cols,
                    expected_lm_col,
                    live_tail_cols,
                    normalize_tail,
                    is_unit,
                } => {
                    for t in 0..t_batch {
                        if !alive_t[t] {
                            continue;
                        }
                        touched_cols.clear();
                        let row_in = &live_vals[t];
                        for &(spec_i, dc) in input_loads {
                            let v = row_in[spec_i];
                            if v != 0 {
                                work_buf[dc] = v;
                                touched_cols.push(dc);
                            }
                        }
                        for red in reducers {
                            let lv = work_buf[red.pivot_col];
                            if lv != 0 {
                                work_buf[red.pivot_col] = 0;
                                let r_inv = gen_inv_scale[red.real_gen_idx * t_batch + t];
                                let scaled_lv = if r_inv == 1 { lv } else { mulmod(lv, r_inv, p) };
                                let neg_lv = negmod(scaled_lv, p);
                                let r_base = gen_offsets[red.real_gen_idx]
                                    + t * gen_strides[red.real_gen_idx];
                                for &(src_pos, dc) in &red.tail_pairs {
                                    let rv = tape[r_base + src_pos];
                                    if rv != 0 {
                                        let prod = mulmod(neg_lv, rv, p);
                                        if work_buf[dc] == 0 {
                                            touched_cols.push(dc);
                                            work_buf[dc] = prod;
                                        } else {
                                            work_buf[dc] = addmod(work_buf[dc], prod, p);
                                        }
                                    }
                                }
                            }
                        }
                        let mut guards_ok = true;
                        for &gc in guard_zero_cols {
                            if work_buf[gc] != 0 {
                                guards_ok = false;
                                break;
                            }
                        }
                        let lv = work_buf[*expected_lm_col];
                        if !guards_ok || lv == 0 {
                            alive_t[t] = false;
                        } else {
                            lead_vals[t] = lv;
                            if !*is_unit && lv != 1 && g_stride > 0 {
                                to_inv.push(t);
                            }
                            if g_stride > 0 {
                                let dst_base = g_off + t * g_stride;
                                for (pos, &col_c) in live_tail_cols.iter().enumerate() {
                                    tape[dst_base + pos] = work_buf[col_c];
                                }
                            }
                        }
                        for &c in &touched_cols {
                            work_buf[c] = 0;
                        }
                    }

                    if !to_inv.is_empty() {
                        montgomery_batch_invert_in_place(&mut lead_vals, &to_inv, p);
                        if *normalize_tail {
                            for &t in &to_inv {
                                let iv = lead_vals[t];
                                let dst_base = g_off + t * g_stride;
                                for slot in &mut tape[dst_base..dst_base + g_stride] {
                                    if *slot != 0 {
                                        *slot = mulmod(*slot, iv, p);
                                    }
                                }
                            }
                        } else {
                            for &t in &to_inv {
                                gen_inv_scale[g_scale_base + t] = lead_vals[t];
                            }
                        }
                    }
                }
                AmlcRealOp::Spoly {
                    gen_i_idx,
                    load_i_pairs,
                    gen_j_idx,
                    sub_j_pairs,
                    reducers,
                    guard_zero_cols,
                    expected_lm_col,
                    live_tail_cols,
                    normalize_tail,
                    is_unit,
                } => {
                    for t in 0..t_batch {
                        if !alive_t[t] {
                            continue;
                        }
                        touched_cols.clear();
                        let sci = gen_inv_scale[*gen_i_idx * t_batch + t];
                        let i_base = gen_offsets[*gen_i_idx] + t * gen_strides[*gen_i_idx];
                        for &(src_pos, dc) in load_i_pairs {
                            let v = tape[i_base + src_pos];
                            if v != 0 {
                                work_buf[dc] = if sci == 1 { v } else { mulmod(v, sci, p) };
                                touched_cols.push(dc);
                            }
                        }
                        let scj = gen_inv_scale[*gen_j_idx * t_batch + t];
                        let neg_scj = if scj == 1 { 0 } else { negmod(scj, p) };
                        let j_base = gen_offsets[*gen_j_idx] + t * gen_strides[*gen_j_idx];
                        for &(src_pos, dc) in sub_j_pairs {
                            let v = tape[j_base + src_pos];
                            if v != 0 {
                                if work_buf[dc] == 0 {
                                    touched_cols.push(dc);
                                    work_buf[dc] = if scj == 1 {
                                        negmod(v, p)
                                    } else {
                                        mulmod(v, neg_scj, p)
                                    };
                                } else {
                                    work_buf[dc] = if scj == 1 {
                                        submod(work_buf[dc], v, p)
                                    } else {
                                        addmod(work_buf[dc], mulmod(v, neg_scj, p), p)
                                    };
                                }
                            }
                        }
                        for red in reducers {
                            let lv = work_buf[red.pivot_col];
                            if lv != 0 {
                                work_buf[red.pivot_col] = 0;
                                let r_inv = gen_inv_scale[red.real_gen_idx * t_batch + t];
                                let scaled_lv = if r_inv == 1 { lv } else { mulmod(lv, r_inv, p) };
                                let neg_lv = negmod(scaled_lv, p);
                                let r_base = gen_offsets[red.real_gen_idx]
                                    + t * gen_strides[red.real_gen_idx];
                                for &(src_pos, dc) in &red.tail_pairs {
                                    let rv = tape[r_base + src_pos];
                                    if rv != 0 {
                                        let prod = mulmod(neg_lv, rv, p);
                                        if work_buf[dc] == 0 {
                                            touched_cols.push(dc);
                                            work_buf[dc] = prod;
                                        } else {
                                            work_buf[dc] = addmod(work_buf[dc], prod, p);
                                        }
                                    }
                                }
                            }
                        }
                        let mut guards_ok = true;
                        for &gc in guard_zero_cols {
                            if work_buf[gc] != 0 {
                                guards_ok = false;
                                break;
                            }
                        }
                        let lv = work_buf[*expected_lm_col];
                        if !guards_ok || lv == 0 {
                            alive_t[t] = false;
                        } else {
                            lead_vals[t] = lv;
                            if !*is_unit && lv != 1 && g_stride > 0 {
                                to_inv.push(t);
                            }
                            if g_stride > 0 {
                                let dst_base = g_off + t * g_stride;
                                for (pos, &col_c) in live_tail_cols.iter().enumerate() {
                                    tape[dst_base + pos] = work_buf[col_c];
                                }
                            }
                        }
                        for &c in &touched_cols {
                            work_buf[c] = 0;
                        }
                    }

                    if !to_inv.is_empty() {
                        montgomery_batch_invert_in_place(&mut lead_vals, &to_inv, p);
                        if *normalize_tail {
                            for &t in &to_inv {
                                let iv = lead_vals[t];
                                let dst_base = g_off + t * g_stride;
                                for slot in &mut tape[dst_base..dst_base + g_stride] {
                                    if *slot != 0 {
                                        *slot = mulmod(*slot, iv, p);
                                    }
                                }
                            }
                        } else {
                            for &t in &to_inv {
                                gen_inv_scale[g_scale_base + t] = lead_vals[t];
                            }
                        }
                    }
                }
            }
        }

        // 3. Extract triangular candidate `w_star` and verify in `O(m * B)` 1D scalar arithmetic
        let mut outcomes: Vec<Option<Vec<Vec<usize>>>> = vec![None; t_batch];
        let mut f_unsat = 0usize;
        let mut f_sat = 0usize;

        if let Some(ref extractors) = compiled.linear_var_extractors {
            let mut w_star = vec![0u64; n_vars];
            for t in 0..t_batch {
                if !alive_t[t] {
                    continue;
                }
                let mut tri_ok = true;
                for v in (0..n_vars).rev() {
                    let (rg, ref pairs) = extractors[v];
                    let base_off = gen_offsets[rg] + t * gen_strides[rg];
                    let mut acc = 0u64;
                    for &(pos, tm) in pairs {
                        let tval = tape[base_off + pos];
                        if tval == 0 {
                            continue;
                        }
                        for &exp_le in &tm[..=v] {
                            if exp_le != 0 {
                                tri_ok = false;
                                break;
                            }
                        }
                        if !tri_ok {
                            break;
                        }
                        let mut prod = tval;
                        for idx in (v + 1)..n_vars {
                            for _ in 0..tm[idx] {
                                prod = mulmod(prod, w_star[idx], p);
                            }
                        }
                        acc = if acc == 0 { prod } else { addmod(acc, prod, p) };
                    }
                    if !tri_ok {
                        break;
                    }
                    let g_inv = gen_inv_scale[rg * t_batch + t];
                    let scaled_acc = if g_inv == 1 || acc == 0 {
                        acc
                    } else {
                        mulmod(acc, g_inv, p)
                    };
                    w_star[v] = negmod(scaled_acc, p);
                }
                if !tri_ok {
                    continue;
                }
                match verify_and_lift_1d_scalar_witness(
                    curve,
                    base,
                    oriented_targets[t],
                    compiled.arity_m,
                    &w_star,
                ) {
                    Scalar1dWitnessOutcome::Unsat => {
                        f_unsat += 1;
                        outcomes[t] = Some(Vec::new());
                    }
                    Scalar1dWitnessOutcome::SatTuple(tup) => {
                        f_sat += 1;
                        outcomes[t] = Some(vec![tup]);
                    }
                    Scalar1dWitnessOutcome::NeedsFallback => {}
                }
            }
        } else if compiled.unit_real_gen.is_some() {
            for t in 0..t_batch {
                if alive_t[t] {
                    f_unsat += 1;
                    outcomes[t] = Some(Vec::new());
                }
            }
        }

        (outcomes, f_unsat, f_sat)
    });

    // 4. Lossless `ppw_gbm_solve` fallback on multi-witness (`s >= 2`) or pivot-vanishing targets
    let mut out = Vec::with_capacity(t_batch);
    let mut fb_calls = 0usize;
    for (t, opt) in fast_outcomes.into_iter().enumerate() {
        if let Some(res) = opt {
            out.push(res);
        } else {
            fb_calls += 1;
            let (sys, c_sys) = with_op_counting(|| {
                compiled
                    .wrrcp
                    .eval_full_system_at_target(curve, oriented_targets[t])
            });
            let fb_res = ppw_gbm_solve(curve, base, &sys);
            total_counts = total_counts.plus(c_sys).plus(fb_res.op_counts);
            out.push(fb_res.fb_witness_tuples);
        }
    }

    BatchEliminationReport {
        witness_tuples_per_target: out,
        batch_op_counts: total_counts,
        fast_unsat_count: fast_unsat,
        fast_sat_count: fast_sat,
        fallback_count: fb_calls,
    }
}
