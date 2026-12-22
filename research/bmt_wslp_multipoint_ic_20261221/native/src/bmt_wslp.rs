//! Batched Multi-Target Selective-Linear Weighted Syzygy Straight-Line DAG (`BMT-SL-WSLP`):
//! 1. 2-Probe `F_p x F_p` Exact Syzygy-Cancellation Compiler (`compile_bmt_wslp`)
//!    with sparse un-tail-reduced shifted pivots (`0` field ops per shift!), adaptive
//!    selective linear-only tail-reduction (`head_only_intermediate` on `m in {3, 5}`),
//!    and backward ancestor pruning from the degree-1 Maximal-Ideal Linear Short-Circuit.
//! 2. Batched Multi-Target Executor (`bmt_wslp_solve_batch`) with flat pre-mapped shift
//!    tables, Montgomery Simultaneous Batch Pivot Inversion across `T` targets, inline
//!    triangular linear witness resolution (handling both UNSAT and 1-witness SAT with `0`
//!    fallbacks!), and exact op-counted `ppw_gbm_solve` fallback on multi-witness collisions.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap};

pub use crate::bmt_wslp_exec::bmt_wslp_solve_batch;
use crate::f4_and_resultant::{
    cmp_weighted_grevlex, mono_coprime, mono_divides, mono_is_pure_var, mono_lcm, mono_quo,
};
use crate::fp_curve::{
    invmod, mulmod, submod, with_op_counting, FieldOpCounts, VerifiedOrdinaryCurveFp,
};
use crate::ppw_gbm::ppw_gbm_solve;
use crate::rr_pade_unified::{
    build_rr_pade_unified_system, mono_add, mono_wt_deg, Mono, PrincipalPadeBase,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct WKey {
    wdeg: u32,
    mono: Mono,
    n_vars: u8,
}

impl Ord for WKey {
    fn cmp(&self, other: &Self) -> Ordering {
        if self.wdeg != other.wdeg {
            return other.wdeg.cmp(&self.wdeg);
        }
        for k in (0..(self.n_vars as usize)).rev() {
            if self.mono[k] != other.mono[k] {
                return self.mono[k].cmp(&other.mono[k]);
            }
        }
        Ordering::Equal
    }
}

impl PartialOrd for WKey {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

type Val2 = [u64; 2];

#[inline]
fn v2_zero(v: Val2) -> bool {
    v[0] == 0 && v[1] == 0
}
#[inline]
fn v2_both_nz(v: Val2) -> bool {
    v[0] != 0 && v[1] != 0
}
#[inline]
fn v2_sub(a: Val2, b: Val2, p: u64) -> Val2 {
    [submod(a[0], b[0], p), submod(a[1], b[1], p)]
}
#[inline]
fn v2_mul(a: Val2, b: Val2, p: u64) -> Val2 {
    [mulmod(a[0], b[0], p), mulmod(a[1], b[1], p)]
}
#[inline]
fn v2_inv(a: Val2, p: u64) -> Val2 {
    [invmod(a[0], p), invmod(a[1], p)]
}

#[derive(Clone, Debug)]
pub enum SlSlpOp {
    LoadInput {
        eq_idx: usize,
        reducers: Vec<(usize, usize)>,
        expected_lm_col: usize,
    },
    ShiftGenerator {
        gen_slot: usize,
        shift_id: usize,
        expected_lm_col: usize,
    },
    SpolyGenerator {
        gen_i_slot: usize,
        shift_i_id: usize,
        gen_j_slot: usize,
        shift_j_id: usize,
        reducers: Vec<(usize, usize)>,
        expected_lm_col: usize,
    },
}

#[derive(Clone, Debug)]
pub struct CompiledSlWslp {
    pub arity_m: usize,
    pub n_vars: usize,
    pub head_only_intermediate: bool,
    pub cols: Vec<Mono>,
    pub col_of: HashMap<Mono, usize>,
    pub shift_maps: Vec<Vec<usize>>,
    pub ops: Vec<SlSlpOp>,
    pub linear_var_slots: Option<Vec<usize>>,
    pub unit_slot: Option<usize>,
    pub one_col: usize,
    pub total_probe_spolys: usize,
    pub kept_spolys: usize,
    pub total_probe_pivs: usize,
    pub kept_shifts: usize,
    pub compile_counts: FieldOpCounts,
}

#[derive(Clone, Debug)]
pub struct BatchEliminationReport {
    pub witness_tuples_per_target: Vec<Vec<Vec<usize>>>,
    pub batch_op_counts: FieldOpCounts,
    pub fast_unsat_count: usize,
    pub fast_sat_count: usize,
    pub fallback_count: usize,
}

/// Compile the 2-probe `F_p x F_p` syzygy-cancellation straight-line DAG for `(curve, base, arity_m)`.
/// Adaptive tail-reduction schedule:
/// - `m in {3, 5}`: `head_only_intermediate = true` (head-only intermediate S-polys + tail-reduced linear generators)
/// - `m = 4`: `head_only_intermediate = false` (un-tail-reduced sparse shifts + tail-reduced new generators)
pub fn compile_bmt_wslp(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    b_size: usize,
    arity_m: usize,
) -> CompiledSlWslp {
    let head_only_intermediate = matches!(arity_m, 3 | 5);
    compile_bmt_wslp_with_mode(curve, base, b_size, arity_m, head_only_intermediate)
}

pub fn compile_bmt_wslp_with_mode(
    curve: &VerifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    b_size: usize,
    arity_m: usize,
    head_only_intermediate: bool,
) -> CompiledSlWslp {
    let p = curve.p;

    let (
        (
            n_vars,
            cols,
            col_of,
            shift_maps,
            ops,
            lin_slots,
            unit_slot,
            one_col,
            tot_sp,
            kept_sp,
            tot_pv,
            kept_sh,
        ),
        compile_counts,
    ) = with_op_counting(|| {
        let mut probe_pts = Vec::with_capacity(2);
        let mut step = 1u64;
        while probe_pts.len() < 2 {
            if let Some(pt) =
                curve.scalar_mul(Some(base.points[0]), (b_size as u64) * 17 + step * 37)
            {
                if pt.1 != 0 && !base.index_by_x.contains_key(&pt.0) {
                    let stry = build_rr_pade_unified_system(curve, base, pt, arity_m);
                    if ppw_gbm_solve(curve, base, &stry).inconsistent {
                        probe_pts.push(pt);
                    }
                }
            }
            step += 1;
        }

        let sys0 = build_rr_pade_unified_system(curve, base, probe_pts[0], arity_m);
        let sys1 = build_rr_pade_unified_system(curve, base, probe_pts[1], arity_m);
        let n_vars = sys0.n_vars;
        let weights = sys0.pole_deficit_weights.clone();
        let max_var_wt = weights[0];
        let mk_key = |m: Mono| WKey {
            wdeg: mono_wt_deg(m, &weights),
            mono: m,
            n_vars: n_vars as u8,
        };
        let zero_m = [0u8; 4];

        #[derive(Clone)]
        enum RawNode {
            Input {
                eq_idx: usize,
                used_pivs: Vec<usize>,
                lm: Mono,
            },
            Shift {
                gen_node: usize,
                sh: Mono,
                lm: Mono,
            },
            Spoly {
                gi_node: usize,
                shi: Mono,
                gj_node: usize,
                shj: Mono,
                used_pivs: Vec<usize>,
                lm: Mono,
            },
        }

        let mut raw_nodes: Vec<RawNode> = Vec::new();
        let mut g_list: Vec<(Mono, Vec<(Mono, Val2)>, usize)> = Vec::new();
        let mut sparse_piv: HashMap<Mono, (Vec<(Mono, Val2)>, usize)> = HashMap::new();
        let mut linear_var_gen: Vec<Option<usize>> = vec![None; n_vars];
        let mut pairs: Vec<(u32, Mono, usize, usize)> = Vec::new();

        let get_or_make_shift_piv = |target_m: Mono,
                                     g_list: &[(Mono, Vec<(Mono, Val2)>, usize)],
                                     sparse_piv: &mut HashMap<Mono, (Vec<(Mono, Val2)>, usize)>,
                                     raw_nodes: &mut Vec<RawNode>|
         -> Option<usize> {
            if let Some((_, nid)) = sparse_piv.get(&target_m) {
                return Some(*nid);
            }
            let mut best_k: Option<usize> = None;
            let mut best_len = usize::MAX;
            for (k, (lm_k, terms_k, _)) in g_list.iter().enumerate() {
                if mono_divides(*lm_k, target_m) && terms_k.len() < best_len {
                    best_k = Some(k);
                    best_len = terms_k.len();
                }
            }
            let k = best_k?;
            let (lm_k, terms_k, gen_nid) = &g_list[k];
            let sh = mono_quo(target_m, *lm_k);
            let shifted_terms: Vec<(Mono, Val2)> = terms_k
                .iter()
                .map(|&(gm, gc)| (mono_add(sh, gm), gc))
                .collect();
            let nid = raw_nodes.len();
            raw_nodes.push(RawNode::Shift {
                gen_node: *gen_nid,
                sh,
                lm: target_m,
            });
            sparse_piv.insert(target_m, (shifted_terms, nid));
            Some(nid)
        };

        let reduce_v2 = |poly: &mut BTreeMap<WKey, Val2>,
                         head_only: bool,
                         g_list: &[(Mono, Vec<(Mono, Val2)>, usize)],
                         sparse_piv: &mut HashMap<Mono, (Vec<(Mono, Val2)>, usize)>,
                         raw_nodes: &mut Vec<RawNode>|
         -> Vec<usize> {
            let mut used = Vec::new();
            loop {
                let pick = if head_only {
                    poly.keys().next().copied().filter(|km| {
                        sparse_piv.contains_key(&km.mono)
                            || g_list
                                .iter()
                                .any(|(lm_i, _, _)| mono_divides(*lm_i, km.mono))
                    })
                } else {
                    poly.keys().copied().find(|km| {
                        sparse_piv.contains_key(&km.mono)
                            || g_list
                                .iter()
                                .any(|(lm_i, _, _)| mono_divides(*lm_i, km.mono))
                    })
                };
                let Some(rk) = pick else {
                    break;
                };
                let pnid = get_or_make_shift_piv(rk.mono, g_list, sparse_piv, raw_nodes).unwrap();
                used.push(pnid);
                let lv = poly.remove(&rk).unwrap();
                let pterms = &sparse_piv[&rk.mono].0;
                for &(pm, pv) in &pterms[1..] {
                    let pk = mk_key(pm);
                    let cur = poly.get(&pk).copied().unwrap_or([0, 0]);
                    let nv = v2_sub(cur, v2_mul(lv, pv, p), p);
                    if v2_zero(nv) {
                        poly.remove(&pk);
                    } else {
                        poly.insert(pk, nv);
                    }
                }
            }
            used
        };

        let check_triangular_linear = |g_list: &[(Mono, Vec<(Mono, Val2)>, usize)],
                                       linear_var_gen: &[Option<usize>]|
         -> Option<Vec<usize>> {
            if !linear_var_gen.iter().all(|s| s.is_some()) {
                return None;
            }
            let mut nids = Vec::with_capacity(n_vars);
            for (v, slot) in linear_var_gen.iter().enumerate().take(n_vars) {
                let g_idx = slot.unwrap();
                let (_, terms, gnid) = &g_list[g_idx];
                for &(tm, _) in &terms[1..] {
                    for &exp_le in &tm[..=v] {
                        if exp_le != 0 {
                            return None;
                        }
                    }
                }
                nids.push(*gnid);
            }
            Some(nids)
        };

        let add_gen = |mut terms: Vec<(Mono, Val2)>,
                       nid: usize,
                       g_list: &mut Vec<(Mono, Vec<(Mono, Val2)>, usize)>,
                       sparse_piv: &mut HashMap<Mono, (Vec<(Mono, Val2)>, usize)>,
                       linear_var_gen: &mut [Option<usize>],
                       pairs: &mut Vec<(u32, Mono, usize, usize)>| {
            let lc = terms[0].1;
            let iv = v2_inv(lc, p);
            terms[0].1 = [1, 1];
            for (_, c) in &mut terms[1..] {
                *c = v2_mul(*c, iv, p);
            }
            let lm_g = terms[0].0;
            sparse_piv.insert(lm_g, (terms.clone(), nid));
            let idx = g_list.len();
            for (v, slot) in linear_var_gen.iter_mut().enumerate().take(n_vars) {
                if mono_is_pure_var(lm_g, v, n_vars) == Some(1) {
                    *slot = Some(idx);
                }
            }
            let new_lms: Vec<Mono> = g_list
                .iter()
                .map(|(lm_i, _, _)| mono_lcm(*lm_i, lm_g))
                .collect();
            pairs.retain(|&(_, lij, i, j)| {
                !(mono_divides(lm_g, lij) && lij != new_lms[i] && lij != new_lms[j])
            });
            let mut cand: Vec<(u32, Mono, usize)> = (0..idx)
                .map(|i| (mono_wt_deg(new_lms[i], &weights), new_lms[i], i))
                .collect();
            cand.sort_by(|a, b| {
                a.0.cmp(&b.0)
                    .then_with(|| cmp_weighted_grevlex(a.1, b.1, &weights, n_vars))
            });
            let mut accepted: Vec<(Mono, usize, bool)> = Vec::new();
            for (_, lik, i) in cand {
                if mono_coprime(g_list[i].0, lm_g) {
                    accepted.push((lik, i, true));
                    continue;
                }
                if accepted.iter().any(|&(lak, _, _)| mono_divides(lak, lik)) {
                    continue;
                }
                accepted.push((lik, i, false));
            }
            for (lik, i, is_cop) in accepted {
                if !is_cop {
                    pairs.push((mono_wt_deg(lik, &weights), lik, i, idx));
                }
            }
            g_list.push((lm_g, terms, nid));
        };

        let mut init_polys: Vec<(usize, BTreeMap<WKey, Val2>)> = Vec::with_capacity(arity_m);
        for q in 0..arity_m {
            let mut mp: BTreeMap<WKey, Val2> = BTreeMap::new();
            for (&m, &c0) in &sys0.remainders_asc[q] {
                if c0 != 0 {
                    mp.entry(mk_key(m)).or_insert([0, 0])[0] = c0;
                }
            }
            for (&m, &c1) in &sys1.remainders_asc[q] {
                if c1 != 0 {
                    mp.entry(mk_key(m)).or_insert([0, 0])[1] = c1;
                }
            }
            init_polys.push((q, mp));
        }
        init_polys.sort_by(|a, b| {
            let la = a.1.keys().next().unwrap().mono;
            let lb = b.1.keys().next().unwrap().mono;
            cmp_weighted_grevlex(la, lb, &weights, n_vars)
        });

        let mut lin_root_nids: Option<Vec<usize>> = None;
        let mut unit_nid: Option<usize> = None;

        for (eq_idx, mut wm) in init_polys {
            let used = reduce_v2(
                &mut wm,
                head_only_intermediate,
                &g_list,
                &mut sparse_piv,
                &mut raw_nodes,
            );
            if !wm.is_empty() {
                let (&lm_k, &lc) = wm.iter().next().unwrap();
                assert!(v2_both_nz(lc));
                let lm = lm_k.mono;
                let nid = raw_nodes.len();
                raw_nodes.push(RawNode::Input {
                    eq_idx,
                    used_pivs: used,
                    lm,
                });
                if lm == zero_m {
                    unit_nid = Some(nid);
                    break;
                }
                let terms: Vec<(Mono, Val2)> = wm.into_iter().map(|(k, v)| (k.mono, v)).collect();
                add_gen(
                    terms,
                    nid,
                    &mut g_list,
                    &mut sparse_piv,
                    &mut linear_var_gen,
                    &mut pairs,
                );
                if let Some(lnids) = check_triangular_linear(&g_list, &linear_var_gen) {
                    lin_root_nids = Some(lnids);
                    break;
                }
            }
        }

        let mut total_probe_spolys = 0usize;
        while lin_root_nids.is_none() && unit_nid.is_none() && !pairs.is_empty() {
            let mut best_idx = 0usize;
            for k in 1..pairs.len() {
                let ord = pairs[k].0.cmp(&pairs[best_idx].0).then_with(|| {
                    cmp_weighted_grevlex(pairs[k].1, pairs[best_idx].1, &weights, n_vars)
                });
                if ord == Ordering::Less {
                    best_idx = k;
                }
            }
            let (_wd, lij, i, j) = pairs.swap_remove(best_idx);
            total_probe_spolys += 1;

            let shi = mono_quo(lij, g_list[i].0);
            let shj = mono_quo(lij, g_list[j].0);
            let mut sp: BTreeMap<WKey, Val2> = BTreeMap::new();
            for &(m, c) in &g_list[i].1[1..] {
                sp.insert(mk_key(mono_add(shi, m)), c);
            }
            for &(m, c) in &g_list[j].1[1..] {
                let kk = mk_key(mono_add(shj, m));
                let nv = v2_sub(sp.get(&kk).copied().unwrap_or([0, 0]), c, p);
                if v2_zero(nv) {
                    sp.remove(&kk);
                } else {
                    sp.insert(kk, nv);
                }
            }

            let mut used = reduce_v2(&mut sp, true, &g_list, &mut sparse_piv, &mut raw_nodes);
            if sp.is_empty() {
                continue;
            }
            let cur_lm_k = *sp.keys().next().unwrap();
            if cur_lm_k.mono == zero_m {
                let nid = raw_nodes.len();
                raw_nodes.push(RawNode::Spoly {
                    gi_node: g_list[i].2,
                    shi,
                    gj_node: g_list[j].2,
                    shj,
                    used_pivs: used,
                    lm: zero_m,
                });
                unit_nid = Some(nid);
                break;
            }
            if !head_only_intermediate || cur_lm_k.wdeg <= max_var_wt {
                let mut tail_used =
                    reduce_v2(&mut sp, false, &g_list, &mut sparse_piv, &mut raw_nodes);
                used.append(&mut tail_used);
            }
            if !sp.is_empty() {
                let (&lm_k, &lc) = sp.iter().next().unwrap();
                if !v2_both_nz(lc) {
                    continue;
                }
                let lm = lm_k.mono;
                let nid = raw_nodes.len();
                raw_nodes.push(RawNode::Spoly {
                    gi_node: g_list[i].2,
                    shi,
                    gj_node: g_list[j].2,
                    shj,
                    used_pivs: used,
                    lm,
                });
                if lm == zero_m {
                    unit_nid = Some(nid);
                    break;
                }
                let terms: Vec<(Mono, Val2)> = sp.into_iter().map(|(k, v)| (k.mono, v)).collect();
                add_gen(
                    terms,
                    nid,
                    &mut g_list,
                    &mut sparse_piv,
                    &mut linear_var_gen,
                    &mut pairs,
                );
                if let Some(lnids) = check_triangular_linear(&g_list, &linear_var_gen) {
                    lin_root_nids = Some(lnids);
                    break;
                }
            }
        }

        let mut alive = vec![false; raw_nodes.len()];
        let mut stack = Vec::new();
        if let Some(ref lnids) = lin_root_nids {
            for &id in lnids {
                if !alive[id] {
                    alive[id] = true;
                    stack.push(id);
                }
            }
        } else if let Some(unid) = unit_nid {
            alive[unid] = true;
            stack.push(unid);
        } else {
            panic!("2-probe compiler must terminate via triangular linear short-circuit or unit");
        }

        while let Some(u) = stack.pop() {
            match &raw_nodes[u] {
                RawNode::Input { used_pivs, .. } => {
                    for &pid in used_pivs {
                        if !alive[pid] {
                            alive[pid] = true;
                            stack.push(pid);
                        }
                    }
                }
                RawNode::Shift { gen_node, .. } => {
                    if !alive[*gen_node] {
                        alive[*gen_node] = true;
                        stack.push(*gen_node);
                    }
                }
                RawNode::Spoly {
                    gi_node,
                    gj_node,
                    used_pivs,
                    ..
                } => {
                    for &dep in [*gi_node, *gj_node].iter().chain(used_pivs.iter()) {
                        if !alive[dep] {
                            alive[dep] = true;
                            stack.push(dep);
                        }
                    }
                }
            }
        }

        let max_w_seen = sparse_piv
            .values()
            .flat_map(|(terms, _)| terms.iter().map(|&(m, _)| mono_wt_deg(m, &weights)))
            .max()
            .unwrap_or(20)
            + 4;
        let mut all_monos: Vec<WKey> = Vec::new();
        fn enum_w(
            idx: usize,
            nv: usize,
            cur: Mono,
            cw: u32,
            mw: u32,
            wts: &[u32],
            out: &mut Vec<WKey>,
        ) {
            if idx == nv {
                out.push(WKey {
                    wdeg: cw,
                    mono: cur,
                    n_vars: nv as u8,
                });
                return;
            }
            let mut e = 0u8;
            while cw + (e as u32) * wts[idx] <= mw {
                let mut nxt = cur;
                nxt[idx] = e;
                enum_w(idx + 1, nv, nxt, cw + (e as u32) * wts[idx], mw, wts, out);
                e += 1;
            }
        }
        enum_w(0, n_vars, [0u8; 4], 0, max_w_seen, &weights, &mut all_monos);
        all_monos.sort();
        let cols: Vec<Mono> = all_monos.iter().map(|k| k.mono).collect();
        let col_of: HashMap<Mono, usize> = cols
            .iter()
            .copied()
            .enumerate()
            .map(|(i, m)| (m, i))
            .collect();
        let one_col = col_of[&zero_m];

        let mut shift_id_of: HashMap<Mono, usize> = HashMap::new();
        let mut shift_maps: Vec<Vec<usize>> = Vec::new();
        let mut get_shift_id = |sh: Mono| -> usize {
            if let Some(&id) = shift_id_of.get(&sh) {
                return id;
            }
            let id = shift_maps.len();
            let map_vec: Vec<usize> = cols
                .iter()
                .map(|&cm| col_of.get(&mono_add(sh, cm)).copied().unwrap_or(usize::MAX))
                .collect();
            shift_maps.push(map_vec);
            shift_id_of.insert(sh, id);
            id
        };

        let mut old_to_slot = vec![usize::MAX; raw_nodes.len()];
        let mut ops = Vec::new();
        let mut kept_spolys = 0usize;
        let mut kept_shifts = 0usize;

        let map_reducers =
            |used_pivs: &[usize], old_to_slot: &[usize], ops: &[SlSlpOp]| -> Vec<(usize, usize)> {
                let mut seen_c = BTreeSet::new();
                let mut reducers = Vec::new();
                for &pnid in used_pivs {
                    let ps = old_to_slot[pnid];
                    let plc = match &ops[ps] {
                        SlSlpOp::LoadInput {
                            expected_lm_col, ..
                        }
                        | SlSlpOp::ShiftGenerator {
                            expected_lm_col, ..
                        }
                        | SlSlpOp::SpolyGenerator {
                            expected_lm_col, ..
                        } => *expected_lm_col,
                    };
                    if seen_c.insert(plc) {
                        reducers.push((plc, ps));
                    }
                }
                reducers.sort_by_key(|x| x.0);
                reducers
            };

        for (nid, node) in raw_nodes.iter().enumerate() {
            if !alive[nid] {
                continue;
            }
            let slot = ops.len();
            old_to_slot[nid] = slot;
            match node {
                RawNode::Input {
                    eq_idx,
                    used_pivs,
                    lm,
                } => {
                    let reducers = map_reducers(used_pivs, &old_to_slot, &ops);
                    ops.push(SlSlpOp::LoadInput {
                        eq_idx: *eq_idx,
                        reducers,
                        expected_lm_col: col_of[lm],
                    });
                }
                RawNode::Shift { gen_node, sh, lm } => {
                    kept_shifts += 1;
                    let sid = get_shift_id(*sh);
                    ops.push(SlSlpOp::ShiftGenerator {
                        gen_slot: old_to_slot[*gen_node],
                        shift_id: sid,
                        expected_lm_col: col_of[lm],
                    });
                }
                RawNode::Spoly {
                    gi_node,
                    shi,
                    gj_node,
                    shj,
                    used_pivs,
                    lm,
                } => {
                    kept_spolys += 1;
                    let sidi = get_shift_id(*shi);
                    let sidj = get_shift_id(*shj);
                    let reducers = map_reducers(used_pivs, &old_to_slot, &ops);
                    ops.push(SlSlpOp::SpolyGenerator {
                        gen_i_slot: old_to_slot[*gi_node],
                        shift_i_id: sidi,
                        gen_j_slot: old_to_slot[*gj_node],
                        shift_j_id: sidj,
                        reducers,
                        expected_lm_col: col_of[lm],
                    });
                }
            }
        }

        let lin_slots = lin_root_nids.map(|v| v.into_iter().map(|id| old_to_slot[id]).collect());
        let u_slot = unit_nid.map(|id| old_to_slot[id]);
        (
            n_vars,
            cols,
            col_of,
            shift_maps,
            ops,
            lin_slots,
            u_slot,
            one_col,
            total_probe_spolys,
            kept_spolys,
            sparse_piv.len(),
            kept_shifts,
        )
    });

    CompiledSlWslp {
        arity_m,
        n_vars,
        head_only_intermediate,
        cols,
        col_of,
        shift_maps,
        ops,
        linear_var_slots: lin_slots,
        unit_slot,
        one_col,
        total_probe_spolys: tot_sp,
        kept_spolys: kept_sp,
        total_probe_pivs: tot_pv,
        kept_shifts: kept_sh,
        compile_counts,
    }
}
