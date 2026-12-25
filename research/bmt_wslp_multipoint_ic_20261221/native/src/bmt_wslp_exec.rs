//! Batched Multi-Target Straight-Line Syzygy Executor (`bmt_wslp_solve_batch`):
//! executes `CompiledSlWslp` across `T` targets simultaneously using flat pre-mapped
//! monomial shift tables (`0` field ops per `ShiftGenerator`), Montgomery Simultaneous
//! Batch Pivot Inversion across all active targets at every normalization step,
//! Inline Maximal-Ideal Triangular Linear Short-Circuit (resolving both UNSAT and
//! 1-witness SAT directly with `0` fallbacks), and exact op-counted `ppw_gbm_solve`
//! fallback on multi-witness collisions (`s >= 2`) or degenerate rank-drops.

use crate::bmt_wslp::{BatchEliminationReport, CompiledSlWslp, SlSlpOp};
use crate::f4_and_resultant::lift_witness_vector_to_fb_tuple;
use crate::fp_curve::{
    addmod, montgomery_batch_invert_in_place, mulmod, negmod, submod, with_op_counting,
    VerifiedOrdinaryCurveFp,
};
use crate::ppw_gbm::ppw_gbm_solve;
use crate::rr_pade_unified::{mmap_eval, PrincipalPadeBase, RrPadeUnifiedSystem};

pub fn bmt_wslp_solve_batch(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    wslp: &CompiledSlWslp,
    systems: &[RrPadeUnifiedSystem],
) -> BatchEliminationReport {
    if wslp.always_fallback {
        let mut out = Vec::with_capacity(systems.len());
        let mut counts = Default::default();
        for sys in systems {
            let fb = ppw_gbm_solve(curve, base, sys);
            counts = fb.op_counts.plus(counts);
            out.push(fb.fb_witness_tuples);
        }
        return BatchEliminationReport {
            witness_tuples_per_target: out,
            batch_op_counts: counts,
            fast_unsat_count: 0,
            fast_sat_count: 0,
            fallback_count: systems.len(),
        };
    }
    let p = curve.p;
    let t_batch = systems.len();
    let n_slots = wslp.ops.len();
    let n_cols = wslp.cols.len();
    let n_vars = wslp.n_vars;

    let ((fast_outcomes, fast_unsat, fast_sat), mut total_counts) = with_op_counting(|| {
        let mut slots: Vec<Vec<Option<Vec<(usize, u64)>>>> =
            (0..n_slots).map(|_| vec![None; t_batch]).collect();
        let mut alive_t = vec![true; t_batch];
        let mut work_bufs: Vec<Vec<u64>> = (0..t_batch).map(|_| vec![0u64; n_cols]).collect();
        let mut lead_vals = vec![1u64; t_batch];

        for (s_idx, op) in wslp.ops.iter().enumerate() {
            match op {
                SlSlpOp::ShiftGenerator {
                    gen_slot, shift_id, ..
                } => {
                    let smap = &wslp.shift_maps[*shift_id];
                    for t in 0..t_batch {
                        if !alive_t[t] {
                            continue;
                        }
                        let base_vec = slots[*gen_slot][t].as_ref().unwrap();
                        let mut out = Vec::with_capacity(base_vec.len());
                        let mut ok = true;
                        for &(sc, val) in base_vec {
                            let dc = smap[sc];
                            if dc != usize::MAX {
                                out.push((dc, val));
                            } else {
                                ok = false;
                                break;
                            }
                        }
                        if ok {
                            slots[s_idx][t] = Some(out);
                        } else {
                            alive_t[t] = false;
                        }
                    }
                }
                SlSlpOp::LoadInput {
                    eq_idx,
                    reducers,
                    expected_lm_col,
                } => {
                    let mut to_inv = Vec::with_capacity(t_batch);
                    let mut min_col_t = vec![n_cols; t_batch];
                    let mut max_col_t = vec![0usize; t_batch];
                    for t in 0..t_batch {
                        if !alive_t[t] {
                            continue;
                        }
                        let buf = &mut work_bufs[t];
                        let mut ok = true;
                        for (&m, &c) in &systems[t].remainders_asc[*eq_idx] {
                            if c != 0 {
                                if let Some(&ci) = wslp.col_of.get(&m) {
                                    buf[ci] = c;
                                    if ci < min_col_t[t] {
                                        min_col_t[t] = ci;
                                    }
                                    if ci > max_col_t[t] {
                                        max_col_t[t] = ci;
                                    }
                                } else {
                                    ok = false;
                                    break;
                                }
                            }
                        }
                        if !ok {
                            if min_col_t[t] <= max_col_t[t] {
                                for item in &mut buf[min_col_t[t]..=max_col_t[t]] {
                                    *item = 0;
                                }
                            }
                            alive_t[t] = false;
                            continue;
                        }
                        for &(pcol, rslot) in reducers {
                            let lv = buf[pcol];
                            if lv != 0 {
                                buf[pcol] = 0;
                                let rvec = slots[rslot][t].as_ref().unwrap();
                                for &(rc, rv) in &rvec[1..] {
                                    buf[rc] = submod(buf[rc], mulmod(lv, rv, p), p);
                                    if rc > max_col_t[t] {
                                        max_col_t[t] = rc;
                                    }
                                }
                            }
                        }
                        let lo = min_col_t[t].min(*expected_lm_col);
                        let hi = max_col_t[t].max(*expected_lm_col);
                        let first_nz = (lo..=hi).find(|&c| buf[c] != 0);
                        if first_nz == Some(*expected_lm_col) {
                            let lv = buf[*expected_lm_col];
                            lead_vals[t] = lv;
                            if Some(s_idx) != wslp.unit_slot && lv != 1 {
                                to_inv.push(t);
                            }
                        } else {
                            if min_col_t[t] <= max_col_t[t] {
                                for item in &mut buf[lo..=hi] {
                                    *item = 0;
                                }
                            }
                            alive_t[t] = false;
                        }
                    }

                    montgomery_batch_invert_in_place(&mut lead_vals, &to_inv, p);

                    for t in 0..t_batch {
                        if !alive_t[t] {
                            continue;
                        }
                        let buf = &mut work_bufs[t];
                        let lc = *expected_lm_col;
                        if Some(s_idx) == wslp.unit_slot {
                            buf[lc] = 0;
                            slots[s_idx][t] = Some(vec![(lc, 1u64)]);
                        } else {
                            let iv = if buf[lc] == 1 { 1 } else { lead_vals[t] };
                            buf[lc] = 0;
                            let mut pvec = vec![(lc, 1u64)];
                            for (c, slot_val) in buf
                                .iter_mut()
                                .enumerate()
                                .take(max_col_t[t] + 1)
                                .skip(lc + 1)
                            {
                                let v = *slot_val;
                                if v != 0 {
                                    *slot_val = 0;
                                    pvec.push((c, if iv == 1 { v } else { mulmod(v, iv, p) }));
                                }
                            }
                            slots[s_idx][t] = Some(pvec);
                        }
                    }
                }
                SlSlpOp::SpolyGenerator {
                    gen_i_slot,
                    shift_i_id,
                    gen_j_slot,
                    shift_j_id,
                    reducers,
                    expected_lm_col,
                } => {
                    let mut to_inv = Vec::with_capacity(t_batch);
                    let mut min_col_t = vec![n_cols; t_batch];
                    let mut max_col_t = vec![0usize; t_batch];
                    let smapi = &wslp.shift_maps[*shift_i_id];
                    let smapj = &wslp.shift_maps[*shift_j_id];

                    for t in 0..t_batch {
                        if !alive_t[t] {
                            continue;
                        }
                        let buf = &mut work_bufs[t];
                        let gi = slots[*gen_i_slot][t].as_ref().unwrap();
                        let gj = slots[*gen_j_slot][t].as_ref().unwrap();
                        let mut ok = true;
                        for &(sc, val) in &gi[1..] {
                            let dc = smapi[sc];
                            if dc != usize::MAX {
                                buf[dc] = val;
                                if dc < min_col_t[t] {
                                    min_col_t[t] = dc;
                                }
                                if dc > max_col_t[t] {
                                    max_col_t[t] = dc;
                                }
                            } else {
                                ok = false;
                                break;
                            }
                        }
                        if ok {
                            for &(sc, val) in &gj[1..] {
                                let dc = smapj[sc];
                                if dc != usize::MAX {
                                    buf[dc] = submod(buf[dc], val, p);
                                    if dc < min_col_t[t] {
                                        min_col_t[t] = dc;
                                    }
                                    if dc > max_col_t[t] {
                                        max_col_t[t] = dc;
                                    }
                                } else {
                                    ok = false;
                                    break;
                                }
                            }
                        }
                        if !ok {
                            if min_col_t[t] <= max_col_t[t] {
                                for item in &mut buf[min_col_t[t]..=max_col_t[t]] {
                                    *item = 0;
                                }
                            }
                            alive_t[t] = false;
                            continue;
                        }
                        for &(pcol, rslot) in reducers {
                            let lv = buf[pcol];
                            if lv != 0 {
                                buf[pcol] = 0;
                                let rvec = slots[rslot][t].as_ref().unwrap();
                                for &(rc, rv) in &rvec[1..] {
                                    buf[rc] = submod(buf[rc], mulmod(lv, rv, p), p);
                                    if rc > max_col_t[t] {
                                        max_col_t[t] = rc;
                                    }
                                }
                            }
                        }
                        let lo = min_col_t[t].min(*expected_lm_col);
                        let hi = max_col_t[t].max(*expected_lm_col);
                        let first_nz = (lo..=hi).find(|&c| buf[c] != 0);
                        if first_nz == Some(*expected_lm_col) {
                            let lv = buf[*expected_lm_col];
                            lead_vals[t] = lv;
                            if Some(s_idx) != wslp.unit_slot && lv != 1 {
                                to_inv.push(t);
                            }
                        } else {
                            if min_col_t[t] <= max_col_t[t] {
                                for item in &mut buf[lo..=hi] {
                                    *item = 0;
                                }
                            }
                            alive_t[t] = false;
                        }
                    }

                    montgomery_batch_invert_in_place(&mut lead_vals, &to_inv, p);

                    for t in 0..t_batch {
                        if !alive_t[t] {
                            continue;
                        }
                        let buf = &mut work_bufs[t];
                        let lc = *expected_lm_col;
                        if Some(s_idx) == wslp.unit_slot {
                            buf[lc] = 0;
                            slots[s_idx][t] = Some(vec![(lc, 1u64)]);
                        } else {
                            let iv = if buf[lc] == 1 { 1 } else { lead_vals[t] };
                            buf[lc] = 0;
                            let mut pvec = vec![(lc, 1u64)];
                            for (c, slot_val) in buf
                                .iter_mut()
                                .enumerate()
                                .take(max_col_t[t] + 1)
                                .skip(lc + 1)
                            {
                                let v = *slot_val;
                                if v != 0 {
                                    *slot_val = 0;
                                    pvec.push((c, if iv == 1 { v } else { mulmod(v, iv, p) }));
                                }
                            }
                            slots[s_idx][t] = Some(pvec);
                        }
                    }
                }
            }
        }

        let mut outcomes: Vec<Option<Vec<Vec<usize>>>> = vec![None; t_batch];
        let mut f_unsat = 0usize;
        let mut f_sat = 0usize;

        if let Some(ref lslots) = wslp.linear_var_slots {
            for t in 0..t_batch {
                if !alive_t[t] {
                    continue;
                }
                let mut w_star = vec![0u64; n_vars];
                let mut triangular_ok = true;
                for v in (0..n_vars).rev() {
                    let gvec = slots[lslots[v]][t].as_ref().unwrap();
                    let mut acc = 0u64;
                    for &(tc_idx, tval) in &gvec[1..] {
                        let tm = wslp.cols[tc_idx];
                        for &exp_le in &tm[..=v] {
                            if exp_le != 0 {
                                triangular_ok = false;
                                break;
                            }
                        }
                        if !triangular_ok {
                            break;
                        }
                        let mut prod = tval;
                        for idx in (v + 1)..n_vars {
                            for _ in 0..tm[idx] {
                                prod = mulmod(prod, w_star[idx], p);
                            }
                        }
                        acc = addmod(acc, prod, p);
                    }
                    if !triangular_ok {
                        break;
                    }
                    w_star[v] = negmod(acc, p);
                }
                if !triangular_ok {
                    continue;
                }
                let mut all_vanish = true;
                for inp in &systems[t].remainders_asc {
                    if mmap_eval(inp, &w_star, p) != 0 {
                        all_vanish = false;
                        break;
                    }
                }
                if !all_vanish {
                    f_unsat += 1;
                    outcomes[t] = Some(Vec::new());
                } else {
                    f_sat += 1;
                    let mut tuples = Vec::new();
                    if let Some(tup) =
                        lift_witness_vector_to_fb_tuple(curve, base, &systems[t], &w_star)
                    {
                        tuples.push(tup);
                    }
                    outcomes[t] = Some(tuples);
                }
            }
        } else if let Some(uslot) = wslp.unit_slot {
            for t in 0..t_batch {
                if alive_t[t] && slots[uslot][t].as_deref() == Some(&[(wslp.one_col, 1u64)]) {
                    f_unsat += 1;
                    outcomes[t] = Some(Vec::new());
                }
            }
        }
        (outcomes, f_unsat, f_sat)
    });

    let mut out = Vec::with_capacity(t_batch);
    let mut fb_calls = 0usize;
    for (t, opt) in fast_outcomes.into_iter().enumerate() {
        if let Some(res) = opt {
            out.push(res);
        } else {
            fb_calls += 1;
            let fb_res = ppw_gbm_solve(curve, base, &systems[t]);
            total_counts = total_counts.plus(fb_res.op_counts);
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
