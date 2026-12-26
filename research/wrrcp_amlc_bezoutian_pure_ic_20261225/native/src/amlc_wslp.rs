//! Reverse-Mode Adjoint Monomial Liveness Cone, Pole-Ascending Weighted Tie-Breaking,
//! Unnormalized Reducer/Terminal Fusion, and Shift-Inlined Syzygy Compiler (`AMLC-WSLP`),
//! chained directly with Weierstrass Riemann-Roch Cotangent Precompilation (`WRRCP`).

use std::collections::{BTreeMap, BTreeSet, HashMap};

pub use crate::amlc_wslp_exec::wrrcp_amlc_solve_targets;
use crate::bmt_wslp::{try_compile_bmt_wslp_with_probes_pa, CompiledSlWslp, SlSlpOp};
use crate::fp_curve::{with_op_counting, FieldOpCounts, VerifiedOrdinaryCurveFp};
use crate::rr_pade_unified::{Mono, PrincipalPadeBase, RrPadeUnifiedSystem};
use crate::wrrcp_cotangent::{compile_wrrcp_cotangent, CompiledWrrcpCotangent, LiveInputSpec};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WrrcpEvalMode {
    TriangularPowerBasis,
    SubproductTreeFme,
}

#[derive(Clone, Debug)]
pub struct InlinedReducer {
    pub pivot_col: usize,
    pub real_gen_idx: usize,
    /// Pairs `(pos_in_real_gen_live_tail, dst_col_in_buf)`.
    pub tail_pairs: Vec<(usize, usize)>,
}

#[derive(Clone, Debug)]
pub enum AmlcRealOp {
    Input {
        /// Pairs `(live_input_spec_idx, dst_col_in_buf)`.
        input_loads: Vec<(usize, usize)>,
        reducers: Vec<InlinedReducer>,
        guard_zero_cols: Vec<usize>,
        expected_lm_col: usize,
        live_tail_cols: Vec<usize>,
        normalize_tail: bool,
        is_unit: bool,
    },
    Spoly {
        gen_i_idx: usize,
        /// Pairs `(pos_in_gen_i_live_tail, dst_col_in_buf)`.
        load_i_pairs: Vec<(usize, usize)>,
        gen_j_idx: usize,
        /// Pairs `(pos_in_gen_j_live_tail, dst_col_in_buf)`.
        sub_j_pairs: Vec<(usize, usize)>,
        reducers: Vec<InlinedReducer>,
        guard_zero_cols: Vec<usize>,
        expected_lm_col: usize,
        live_tail_cols: Vec<usize>,
        normalize_tail: bool,
        is_unit: bool,
    },
}

#[derive(Clone, Debug)]
pub struct CompiledWrrcpAmlc {
    pub arity_m: usize,
    pub n_vars: usize,
    pub b_size: usize,
    pub always_fallback: bool,
    pub wrrcp: CompiledWrrcpCotangent,
    pub base_wslp: CompiledSlWslp,
    pub cols: Vec<Mono>,
    pub n_cols: usize,
    pub live_input_specs: Vec<LiveInputSpec>,
    pub real_ops: Vec<AmlcRealOp>,
    /// For each variable `v in 0..n_vars`, `(real_gen_idx, Vec<(pos_in_live_tail, Mono)>)`.
    pub linear_var_extractors: Option<Vec<(usize, Vec<(usize, Mono)>)>>,
    pub unit_real_gen: Option<usize>,
    pub raw_input_monos: usize,
    pub amlc_live_input_monos: usize,
    pub raw_tail_norm_entries: usize,
    pub amlc_live_tail_norm_entries: usize,
    pub raw_reducer_sub_entries: usize,
    pub amlc_live_reducer_sub_entries: usize,
    pub inlined_shifts_eliminated: usize,
    pub total_compile_counts: FieldOpCounts,
}

fn compile_fast_wslp_from_wrrcp(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    wrrcp: &CompiledWrrcpCotangent,
    b_size: usize,
    arity_m: usize,
) -> CompiledSlWslp {
    let head_only = matches!(arity_m, 3 | 5);
    let pa_mode = arity_m == 5;
    let mut used_pts: Vec<(u64, u64)> = Vec::new();
    let mut step = 1u64;

    let (opt_wslp, probe_counts) = with_op_counting(|| {
        for _retry in 0..8 {
            let mut pair_sys: Vec<RrPadeUnifiedSystem> = Vec::with_capacity(2);
            while pair_sys.len() < 2 && step <= 4096 {
                let scalar = (b_size as u64) * 19 + step * 41;
                step += 1;
                if let Some(pt) = curve.scalar_mul(Some(base.points[0]), scalar) {
                    if pt.1 != 0 && !base.index_by_x.contains_key(&pt.0) && !used_pts.contains(&pt)
                    {
                        used_pts.push(pt);
                        pair_sys.push(wrrcp.eval_full_system_at_target(curve, pt));
                    }
                }
            }
            if pair_sys.len() < 2 {
                break;
            }
            if let Ok(w) = try_compile_bmt_wslp_with_probes_pa(
                curve,
                &pair_sys[0],
                &pair_sys[1],
                head_only,
                pa_mode,
            ) {
                return Some(w);
            }
        }
        None
    });

    if let Some(mut w) = opt_wslp {
        w.compile_counts = probe_counts;
        w
    } else {
        CompiledSlWslp {
            arity_m,
            n_vars: arity_m - 1,
            head_only_intermediate: head_only,
            always_fallback: true,
            probe_retries_used: 8,
            cols: vec![[0u8; 4]],
            col_of: HashMap::from([([0u8; 4], 0usize)]),
            shift_maps: Vec::new(),
            ops: Vec::new(),
            slot_tail_cols: Vec::new(),
            linear_var_slots: None,
            unit_slot: None,
            one_col: 0,
            total_probe_spolys: 0,
            kept_spolys: 0,
            total_probe_pivs: 0,
            kept_shifts: 0,
            compile_counts: probe_counts,
        }
    }
}

pub fn compile_wrrcp_amlc(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    b_size: usize,
    arity_m: usize,
) -> CompiledWrrcpAmlc {
    let wrrcp = compile_wrrcp_cotangent(curve, base, arity_m);
    let wslp = compile_fast_wslp_from_wrrcp(curve, base, &wrrcp, b_size, arity_m);
    let total_compile_counts = wrrcp.compile_counts.plus(wslp.compile_counts);
    let raw_input_monos: usize = wrrcp.remainders_curve_asc.iter().map(|m| m.len()).sum();

    if wslp.always_fallback {
        return CompiledWrrcpAmlc {
            arity_m,
            n_vars: wrrcp.n_vars,
            b_size,
            always_fallback: true,
            wrrcp,
            cols: wslp.cols.clone(),
            n_cols: wslp.cols.len(),
            base_wslp: wslp,
            live_input_specs: Vec::new(),
            real_ops: Vec::new(),
            linear_var_extractors: None,
            unit_real_gen: None,
            raw_input_monos,
            amlc_live_input_monos: 0,
            raw_tail_norm_entries: 0,
            amlc_live_tail_norm_entries: 0,
            raw_reducer_sub_entries: 0,
            amlc_live_reducer_sub_entries: 0,
            inlined_shifts_eliminated: 0,
            total_compile_counts,
        };
    }

    let n_slots = wslp.ops.len();
    let n_cols = wslp.cols.len();

    // Zero-Field-Op Forward Pass: read exact 2-probe `slot_tail_cols` from `wslp` & compose shift maps!
    let univ_tail = &wslp.slot_tail_cols;
    let mut slot_origin: Vec<(usize, Option<Vec<usize>>)> = Vec::with_capacity(n_slots);
    let mut fallback_needed = false;
    let mut raw_tail_norm = 0usize;
    let mut raw_red_subs = 0usize;
    let mut shifts_eliminated = 0usize;

    for (s, op) in wslp.ops.iter().enumerate() {
        match op {
            SlSlpOp::ShiftGenerator {
                gen_slot,
                shift_id,
                expected_lm_col,
            } => {
                shifts_eliminated += 1;
                let smap = &wslp.shift_maps[*shift_id];
                let (orig_real, ref prev_map) = slot_origin[*gen_slot];
                let composed_map: Vec<usize> = match prev_map {
                    None => smap.clone(),
                    Some(pm) => pm
                        .iter()
                        .map(|&mc| {
                            if mc == usize::MAX {
                                usize::MAX
                            } else {
                                smap[mc]
                            }
                        })
                        .collect(),
                };
                let orig_lm = match wslp.ops[*gen_slot] {
                    SlSlpOp::LoadInput {
                        expected_lm_col: l, ..
                    }
                    | SlSlpOp::ShiftGenerator {
                        expected_lm_col: l, ..
                    }
                    | SlSlpOp::SpolyGenerator {
                        expected_lm_col: l, ..
                    } => l,
                };
                if smap[orig_lm] != *expected_lm_col {
                    fallback_needed = true;
                }
                slot_origin.push((orig_real, Some(composed_map)));
            }
            SlSlpOp::LoadInput {
                eq_idx, reducers, ..
            } => {
                for (&m, cp) in &wrrcp.remainders_curve_asc[*eq_idx] {
                    if !cp.is_zero() && !wslp.col_of.contains_key(&m) {
                        fallback_needed = true;
                    }
                }
                for &(_, rslot) in reducers {
                    raw_red_subs += univ_tail[rslot].len();
                }
                if Some(s) != wslp.unit_slot {
                    raw_tail_norm += univ_tail[s].len();
                }
                slot_origin.push((s, None));
            }
            SlSlpOp::SpolyGenerator { reducers, .. } => {
                for &(_, rslot) in reducers {
                    raw_red_subs += univ_tail[rslot].len();
                }
                if Some(s) != wslp.unit_slot {
                    raw_tail_norm += univ_tail[s].len();
                }
                slot_origin.push((s, None));
            }
        }
    }

    if fallback_needed {
        return CompiledWrrcpAmlc {
            arity_m,
            n_vars: wrrcp.n_vars,
            b_size,
            always_fallback: true,
            wrrcp,
            cols: wslp.cols.clone(),
            n_cols,
            base_wslp: wslp,
            live_input_specs: Vec::new(),
            real_ops: Vec::new(),
            linear_var_extractors: None,
            unit_real_gen: None,
            raw_input_monos,
            amlc_live_input_monos: 0,
            raw_tail_norm_entries: raw_tail_norm,
            amlc_live_tail_norm_entries: 0,
            raw_reducer_sub_entries: raw_red_subs,
            amlc_live_reducer_sub_entries: 0,
            inlined_shifts_eliminated: shifts_eliminated,
            total_compile_counts,
        };
    }

    // Backward Pass: Reverse-Mode Adjoint Monomial Liveness Cone (`AMLC`) & Spoly/Reducer Use Counts
    let mut live_tail_sets: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); n_slots];
    let mut slot_alive_real = vec![false; n_slots];
    let mut slot_spoly_uses = vec![0usize; n_slots];
    let mut slot_reducer_uses = vec![0usize; n_slots];

    if let Some(ref lslots) = wslp.linear_var_slots {
        for &ls in lslots {
            slot_alive_real[ls] = true;
            for &c in &univ_tail[ls] {
                live_tail_sets[ls].insert(c);
            }
        }
    } else if let Some(us) = wslp.unit_slot {
        slot_alive_real[us] = true;
    }

    let mut kept_reducers_for_slot: Vec<Vec<(usize, usize, Vec<(usize, usize)>)>> =
        vec![Vec::new(); n_slots];
    let mut needed_input_cols: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); n_slots];
    let mut needed_spoly_i: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n_slots];
    let mut needed_spoly_j: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n_slots];

    for s in (0..n_slots).rev() {
        match &wslp.ops[s] {
            SlSlpOp::ShiftGenerator { .. } => {}
            SlSlpOp::LoadInput {
                reducers,
                expected_lm_col,
                ..
            } => {
                if !slot_alive_real[s] && live_tail_sets[s].is_empty() {
                    continue;
                }
                slot_alive_real[s] = true;
                let mut buf_needed: BTreeSet<usize> = live_tail_sets[s].clone();
                buf_needed.insert(*expected_lm_col);

                let mut rev_kept = Vec::new();
                for &(pcol, rslot) in reducers.iter().rev() {
                    let (orig_real, ref opt_map) = slot_origin[rslot];
                    buf_needed.remove(&pcol);
                    let mut pairs_orig_to_dst = Vec::new();
                    for &orig_c in &univ_tail[orig_real] {
                        let dc = match opt_map {
                            None => orig_c,
                            Some(m) => m[orig_c],
                        };
                        if buf_needed.contains(&dc) {
                            pairs_orig_to_dst.push((orig_c, dc));
                        }
                    }
                    if !pairs_orig_to_dst.is_empty() {
                        buf_needed.insert(pcol);
                        slot_alive_real[orig_real] = true;
                        slot_reducer_uses[orig_real] += 1;
                        for &(orig_c, _) in &pairs_orig_to_dst {
                            live_tail_sets[orig_real].insert(orig_c);
                        }
                        rev_kept.push((pcol, orig_real, pairs_orig_to_dst));
                    }
                }
                rev_kept.reverse();
                kept_reducers_for_slot[s] = rev_kept;
                needed_input_cols[s] = buf_needed;
            }
            SlSlpOp::SpolyGenerator {
                gen_i_slot,
                shift_i_id,
                gen_j_slot,
                shift_j_id,
                reducers,
                expected_lm_col,
            } => {
                if !slot_alive_real[s] && live_tail_sets[s].is_empty() {
                    continue;
                }
                slot_alive_real[s] = true;
                let mut buf_needed: BTreeSet<usize> = live_tail_sets[s].clone();
                buf_needed.insert(*expected_lm_col);

                let mut rev_kept = Vec::new();
                for &(pcol, rslot) in reducers.iter().rev() {
                    let (orig_real, ref opt_map) = slot_origin[rslot];
                    buf_needed.remove(&pcol);
                    let mut pairs_orig_to_dst = Vec::new();
                    for &orig_c in &univ_tail[orig_real] {
                        let dc = match opt_map {
                            None => orig_c,
                            Some(m) => m[orig_c],
                        };
                        if buf_needed.contains(&dc) {
                            pairs_orig_to_dst.push((orig_c, dc));
                        }
                    }
                    if !pairs_orig_to_dst.is_empty() {
                        buf_needed.insert(pcol);
                        slot_alive_real[orig_real] = true;
                        slot_reducer_uses[orig_real] += 1;
                        for &(orig_c, _) in &pairs_orig_to_dst {
                            live_tail_sets[orig_real].insert(orig_c);
                        }
                        rev_kept.push((pcol, orig_real, pairs_orig_to_dst));
                    }
                }
                rev_kept.reverse();
                kept_reducers_for_slot[s] = rev_kept;

                let smapi = &wslp.shift_maps[*shift_i_id];
                let (orig_i, ref map_i) = slot_origin[*gen_i_slot];
                slot_alive_real[orig_i] = true;
                slot_spoly_uses[orig_i] += 1;
                let mut pi = Vec::new();
                for &orig_c in &univ_tail[orig_i] {
                    let mid_c = match map_i {
                        None => orig_c,
                        Some(m) => m[orig_c],
                    };
                    let dc = smapi[mid_c];
                    if buf_needed.contains(&dc) {
                        live_tail_sets[orig_i].insert(orig_c);
                        pi.push((orig_c, dc));
                    }
                }
                needed_spoly_i[s] = pi;

                let smapj = &wslp.shift_maps[*shift_j_id];
                let (orig_j, ref map_j) = slot_origin[*gen_j_slot];
                slot_alive_real[orig_j] = true;
                slot_spoly_uses[orig_j] += 1;
                let mut pj = Vec::new();
                for &orig_c in &univ_tail[orig_j] {
                    let mid_c = match map_j {
                        None => orig_c,
                        Some(m) => m[orig_c],
                    };
                    let dc = smapj[mid_c];
                    if buf_needed.contains(&dc) {
                        live_tail_sets[orig_j].insert(orig_c);
                        pj.push((orig_c, dc));
                    }
                }
                needed_spoly_j[s] = pj;
            }
        }
    }

    let mut slot_to_real = vec![usize::MAX; n_slots];
    let mut live_tail_vecs: Vec<Vec<usize>> = Vec::new();
    let mut live_pos_maps: Vec<BTreeMap<usize, usize>> = Vec::new();

    for s in 0..n_slots {
        if !slot_alive_real[s] || matches!(wslp.ops[s], SlSlpOp::ShiftGenerator { .. }) {
            continue;
        }
        let r_idx = live_tail_vecs.len();
        slot_to_real[s] = r_idx;
        let lvec: Vec<usize> = live_tail_sets[s].iter().copied().collect();
        let lmap: BTreeMap<usize, usize> = lvec
            .iter()
            .copied()
            .enumerate()
            .map(|(i, c)| (c, i))
            .collect();
        live_tail_vecs.push(lvec);
        live_pos_maps.push(lmap);
    }

    let mut input_spec_map: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    let mut live_input_specs: Vec<LiveInputSpec> = Vec::new();
    let mut real_ops: Vec<AmlcRealOp> = Vec::with_capacity(live_tail_vecs.len());
    let mut amlc_live_tail_norm = 0usize;
    let mut amlc_live_red_subs = 0usize;

    for s in 0..n_slots {
        let r_idx = slot_to_real[s];
        if r_idx == usize::MAX {
            continue;
        }
        let is_unit = Some(s) == wslp.unit_slot;
        let live_tail_cols = live_tail_vecs[r_idx].clone();
        let l_len = live_tail_cols.len();
        // Exact cost comparison: normalizing `l_len` tail entries upfront costs `l_len` muls;
        // deferring `inv(lv)` costs `spoly_uses * l_len + reducer_uses * 1` muls (+1 mul if linear extractor)!
        let is_lin_ext = wslp
            .linear_var_slots
            .as_ref()
            .is_some_and(|ls| ls.contains(&s));
        let unnorm_cost =
            slot_spoly_uses[s] * l_len + slot_reducer_uses[s] + usize::from(is_lin_ext);
        let normalize_tail = !is_unit && l_len > 0 && l_len < unnorm_cost;
        if normalize_tail {
            amlc_live_tail_norm += l_len;
        }
        let mut reducers = Vec::with_capacity(kept_reducers_for_slot[s].len());
        for (pcol, orig_slot, ref pairs) in &kept_reducers_for_slot[s] {
            let rg = slot_to_real[*orig_slot];
            let rmap = &live_pos_maps[rg];
            let tail_pairs: Vec<(usize, usize)> =
                pairs.iter().map(|&(oc, dc)| (rmap[&oc], dc)).collect();
            amlc_live_red_subs += tail_pairs.len();
            reducers.push(InlinedReducer {
                pivot_col: *pcol,
                real_gen_idx: rg,
                tail_pairs,
            });
        }

        match &wslp.ops[s] {
            SlSlpOp::LoadInput {
                eq_idx,
                expected_lm_col,
                ..
            } => {
                let mut input_loads = Vec::new();
                for (&m, cp) in &wrrcp.remainders_curve_asc[*eq_idx] {
                    if cp.is_zero() {
                        continue;
                    }
                    let ci = wslp.col_of[&m];
                    if needed_input_cols[s].contains(&ci) {
                        let spec_idx = *input_spec_map.entry((*eq_idx, ci)).or_insert_with(|| {
                            let idx = live_input_specs.len();
                            live_input_specs.push(LiveInputSpec {
                                eq_idx: *eq_idx,
                                col_idx: ci,
                                mono: m,
                                poly: cp.clone(),
                            });
                            idx
                        });
                        input_loads.push((spec_idx, ci));
                    }
                }
                real_ops.push(AmlcRealOp::Input {
                    input_loads,
                    reducers,
                    guard_zero_cols: Vec::new(),
                    expected_lm_col: *expected_lm_col,
                    live_tail_cols,
                    normalize_tail,
                    is_unit,
                });
            }
            SlSlpOp::SpolyGenerator {
                gen_i_slot,
                gen_j_slot,
                expected_lm_col,
                ..
            } => {
                let orig_i = slot_origin[*gen_i_slot].0;
                let rg_i = slot_to_real[orig_i];
                let map_i = &live_pos_maps[rg_i];
                let load_i_pairs: Vec<(usize, usize)> = needed_spoly_i[s]
                    .iter()
                    .map(|&(oc, dc)| (map_i[&oc], dc))
                    .collect();

                let orig_j = slot_origin[*gen_j_slot].0;
                let rg_j = slot_to_real[orig_j];
                let map_j = &live_pos_maps[rg_j];
                let sub_j_pairs: Vec<(usize, usize)> = needed_spoly_j[s]
                    .iter()
                    .map(|&(oc, dc)| (map_j[&oc], dc))
                    .collect();

                real_ops.push(AmlcRealOp::Spoly {
                    gen_i_idx: rg_i,
                    load_i_pairs,
                    gen_j_idx: rg_j,
                    sub_j_pairs,
                    reducers,
                    guard_zero_cols: Vec::new(),
                    expected_lm_col: *expected_lm_col,
                    live_tail_cols,
                    normalize_tail,
                    is_unit,
                });
            }
            SlSlpOp::ShiftGenerator { .. } => unreachable!(),
        }
    }

    let linear_var_extractors = wslp.linear_var_slots.as_ref().map(|lslots| {
        lslots
            .iter()
            .map(|&ls| {
                let rg = slot_to_real[ls];
                let pairs: Vec<(usize, Mono)> = live_tail_vecs[rg]
                    .iter()
                    .copied()
                    .enumerate()
                    .map(|(pos, col)| (pos, wslp.cols[col]))
                    .collect();
                (rg, pairs)
            })
            .collect()
    });
    let unit_real_gen = wslp.unit_slot.map(|us| slot_to_real[us]);

    CompiledWrrcpAmlc {
        arity_m,
        n_vars: wrrcp.n_vars,
        b_size,
        always_fallback: false,
        wrrcp,
        cols: wslp.cols.clone(),
        n_cols,
        base_wslp: wslp,
        amlc_live_input_monos: live_input_specs.len(),
        live_input_specs,
        real_ops,
        linear_var_extractors,
        unit_real_gen,
        raw_input_monos,
        raw_tail_norm_entries: raw_tail_norm,
        amlc_live_tail_norm_entries: amlc_live_tail_norm,
        raw_reducer_sub_entries: raw_red_subs,
        amlc_live_reducer_sub_entries: amlc_live_red_subs,
        inlined_shifts_eliminated: shifts_eliminated,
        total_compile_counts,
    }
}
