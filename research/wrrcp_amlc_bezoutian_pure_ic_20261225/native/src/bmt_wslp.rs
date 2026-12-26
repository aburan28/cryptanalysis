//! Batched Multi-Target Selective-Linear Weighted Syzygy Straight-Line DAG (`BMT-SL-WSLP`):
//! 2-probe `F_p x F_p` syzygy-cancellation compiler and batched Montgomery-inversion executor.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap};

pub use crate::bmt_wslp_exec::bmt_wslp_solve_batch;
use crate::f4_and_resultant::{mono_coprime, mono_divides, mono_is_pure_var, mono_lcm, mono_quo};
use crate::fp_curve::{
    invmod, mulmod, submod, with_op_counting, FieldOpCounts, VerifiedOrdinaryCurveFp,
};
use crate::ppw_gbm::ppw_gbm_solve;
use crate::rr_pade_unified::{
    build_rr_pade_unified_system, mono_add, mono_wt_deg, Mono, PrincipalPadeBase,
    RrPadeUnifiedSystem,
};

const MAX_PROBE_CANDIDATE_STEPS: u64 = 4096;
const MAX_PROBE_PAIR_RETRIES: usize = 8;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProbeCompileFailure {
    DuplicateProbes,
    EmptyInputEquation,
    SingleProbeLeadingZero,
    DidNotReachShortCircuit,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct WKey {
    wdeg: u32,
    mono: Mono,
    n_vars: u8,
    pa_mode: bool,
}

impl Ord for WKey {
    fn cmp(&self, other: &Self) -> Ordering {
        if self.wdeg != other.wdeg {
            return other.wdeg.cmp(&self.wdeg);
        }
        if self.pa_mode {
            for k in 0..(self.n_vars as usize) {
                if self.mono[k] != other.mono[k] {
                    return self.mono[k].cmp(&other.mono[k]);
                }
            }
        } else {
            for k in (0..(self.n_vars as usize)).rev() {
                if self.mono[k] != other.mono[k] {
                    return self.mono[k].cmp(&other.mono[k]);
                }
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
    pub always_fallback: bool,
    pub probe_retries_used: usize,
    pub cols: Vec<Mono>,
    pub col_of: HashMap<Mono, usize>,
    pub shift_maps: Vec<Vec<usize>>,
    pub ops: Vec<SlSlpOp>,
    pub slot_tail_cols: Vec<Vec<usize>>,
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

type CoreCompileTuple = (
    usize,
    Vec<Mono>,
    HashMap<Mono, usize>,
    Vec<Vec<usize>>,
    Vec<SlSlpOp>,
    Vec<Vec<usize>>,
    Option<Vec<usize>>,
    Option<usize>,
    usize,
    usize,
    usize,
    usize,
    usize,
);

fn compile_core_on_two_systems(
    p: u64,
    sys0: &RrPadeUnifiedSystem,
    sys1: &RrPadeUnifiedSystem,
    head_only_intermediate: bool,
    pa_mode: bool,
) -> Result<CoreCompileTuple, ProbeCompileFailure> {
    if sys0.target_r == sys1.target_r {
        return Err(ProbeCompileFailure::DuplicateProbes);
    }
    let arity_m = sys0.arity_m;
    let n_vars = sys0.n_vars;
    let weights = sys0.pole_deficit_weights.clone();
    let max_var_wt = weights[0];
    let mk_key = |m: Mono| WKey {
        wdeg: mono_wt_deg(m, &weights),
        mono: m,
        n_vars: n_vars as u8,
        pa_mode,
    };
    let zero_m = [0u8; 4];

    let mut raw_nodes: Vec<RawNode> = Vec::new();
    let mut g_list: Vec<(Mono, Vec<(Mono, Val2)>, usize)> = Vec::new();
    let mut sparse_piv: HashMap<Mono, (Vec<(Mono, Val2)>, usize)> = HashMap::new();
    let mut node_terms: Vec<Vec<Mono>> = Vec::new();
    let mut linear_var_gen: Vec<Option<usize>> = vec![None; n_vars];
    let mut pairs: Vec<(u32, Mono, usize, usize)> = Vec::new();

    let get_or_make_shift_piv = |target_m: Mono,
                                 g_list: &[(Mono, Vec<(Mono, Val2)>, usize)],
                                 sparse_piv: &mut HashMap<Mono, (Vec<(Mono, Val2)>, usize)>,
                                 raw_nodes: &mut Vec<RawNode>,
                                 node_terms: &mut Vec<Vec<Mono>>|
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
        node_terms.push(shifted_terms.iter().map(|&(m, _)| m).collect());
        sparse_piv.insert(target_m, (shifted_terms, nid));
        Some(nid)
    };

    let reduce_v2 = |poly: &mut BTreeMap<WKey, Val2>,
                     head_only: bool,
                     g_list: &[(Mono, Vec<(Mono, Val2)>, usize)],
                     sparse_piv: &mut HashMap<Mono, (Vec<(Mono, Val2)>, usize)>,
                     raw_nodes: &mut Vec<RawNode>,
                     node_terms: &mut Vec<Vec<Mono>>|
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
            let Some(pnid) =
                get_or_make_shift_piv(rk.mono, g_list, sparse_piv, raw_nodes, node_terms)
            else {
                break;
            };
            used.push(pnid);
            let Some(lv) = poly.remove(&rk) else {
                break;
            };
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
            let g_idx = (*slot)?;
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
        cand.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| mk_key(a.1).cmp(&mk_key(b.1))));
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

    let mut max_w_seen = max_var_wt;
    let mut init_polys: Vec<(usize, BTreeMap<WKey, Val2>)> = Vec::with_capacity(arity_m);
    for q in 0..arity_m {
        let mut mp: BTreeMap<WKey, Val2> = BTreeMap::new();
        for (&m, &c0) in &sys0.remainders_asc[q] {
            if c0 != 0 {
                let k = mk_key(m);
                max_w_seen = max_w_seen.max(k.wdeg);
                mp.entry(k).or_insert([0, 0])[0] = c0;
            }
        }
        for (&m, &c1) in &sys1.remainders_asc[q] {
            if c1 != 0 {
                let k = mk_key(m);
                max_w_seen = max_w_seen.max(k.wdeg);
                mp.entry(k).or_insert([0, 0])[1] = c1;
            }
        }
        let Some((_, &lead_v)) = mp.iter().next() else {
            return Err(ProbeCompileFailure::EmptyInputEquation);
        };
        if !v2_both_nz(lead_v) {
            return Err(ProbeCompileFailure::SingleProbeLeadingZero);
        }
        init_polys.push((q, mp));
    }
    init_polys.sort_by(|a, b| {
        let la = a.1.keys().next().unwrap();
        let lb = b.1.keys().next().unwrap();
        la.cmp(lb)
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
            &mut node_terms,
        );
        if let Some((&lm_k, &lc)) = wm.iter().next() {
            if !v2_both_nz(lc) {
                return Err(ProbeCompileFailure::SingleProbeLeadingZero);
            }
            let lm = lm_k.mono;
            let nid = raw_nodes.len();
            raw_nodes.push(RawNode::Input {
                eq_idx,
                used_pivs: used,
                lm,
            });
            let terms: Vec<(Mono, Val2)> = wm.into_iter().map(|(k, v)| (k.mono, v)).collect();
            node_terms.push(terms.iter().map(|&(m, _)| m).collect());
            if lm == zero_m {
                unit_nid = Some(nid);
                break;
            }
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
            let ord = pairs[k]
                .0
                .cmp(&pairs[best_idx].0)
                .then_with(|| mk_key(pairs[k].1).cmp(&mk_key(pairs[best_idx].1)));
            if ord == Ordering::Less {
                best_idx = k;
            }
        }
        let (wd_lcm, lij, i, j) = pairs.swap_remove(best_idx);
        max_w_seen = max_w_seen.max(wd_lcm);
        total_probe_spolys += 1;

        let shi = mono_quo(lij, g_list[i].0);
        let shj = mono_quo(lij, g_list[j].0);
        let mut sp: BTreeMap<WKey, Val2> = BTreeMap::new();
        for &(m, c) in &g_list[i].1[1..] {
            let kk = mk_key(mono_add(shi, m));
            max_w_seen = max_w_seen.max(kk.wdeg);
            sp.insert(kk, c);
        }
        for &(m, c) in &g_list[j].1[1..] {
            let kk = mk_key(mono_add(shj, m));
            max_w_seen = max_w_seen.max(kk.wdeg);
            let nv = v2_sub(sp.get(&kk).copied().unwrap_or([0, 0]), c, p);
            if v2_zero(nv) {
                sp.remove(&kk);
            } else {
                sp.insert(kk, nv);
            }
        }

        let mut used = reduce_v2(
            &mut sp,
            true,
            &g_list,
            &mut sparse_piv,
            &mut raw_nodes,
            &mut node_terms,
        );
        let Some((&cur_lm_k, &cur_lc)) = sp.iter().next() else {
            continue;
        };
        if cur_lm_k.mono == zero_m {
            if !v2_both_nz(cur_lc) {
                return Err(ProbeCompileFailure::SingleProbeLeadingZero);
            }
            let nid = raw_nodes.len();
            raw_nodes.push(RawNode::Spoly {
                gi_node: g_list[i].2,
                shi,
                gj_node: g_list[j].2,
                shj,
                used_pivs: used,
                lm: zero_m,
            });
            node_terms.push(vec![zero_m]);
            unit_nid = Some(nid);
            break;
        }
        if !head_only_intermediate || cur_lm_k.wdeg <= max_var_wt {
            let mut tail_used = reduce_v2(
                &mut sp,
                false,
                &g_list,
                &mut sparse_piv,
                &mut raw_nodes,
                &mut node_terms,
            );
            used.append(&mut tail_used);
        }
        if let Some((&lm_k, &lc)) = sp.iter().next() {
            // Never drop an S-polynomial when a single probe hits an accidental leading zero:
            // abort this probe pair so the outer compiler retries with fresh distinct probes!
            if !v2_both_nz(lc) {
                return Err(ProbeCompileFailure::SingleProbeLeadingZero);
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
            let terms: Vec<(Mono, Val2)> = sp.into_iter().map(|(k, v)| (k.mono, v)).collect();
            node_terms.push(terms.iter().map(|&(m, _)| m).collect());
            if lm == zero_m {
                unit_nid = Some(nid);
                break;
            }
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
        return Err(ProbeCompileFailure::DidNotReachShortCircuit);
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

    // Compute exact weight ceiling covering ALL inputs, ALL pivots, and ALL alive shifted supports.
    for (terms, _) in sparse_piv.values() {
        for &(m, _) in terms {
            max_w_seen = max_w_seen.max(mono_wt_deg(m, &weights));
        }
    }
    for (nid, node) in raw_nodes.iter().enumerate() {
        if !alive[nid] {
            continue;
        }
        for &m in &node_terms[nid] {
            max_w_seen = max_w_seen.max(mono_wt_deg(m, &weights));
        }
        match node {
            RawNode::Shift { gen_node, sh, .. } => {
                for &gm in &node_terms[*gen_node] {
                    max_w_seen = max_w_seen.max(mono_wt_deg(mono_add(*sh, gm), &weights));
                }
            }
            RawNode::Spoly {
                gi_node,
                shi,
                gj_node,
                shj,
                ..
            } => {
                for &gm in &node_terms[*gi_node] {
                    max_w_seen = max_w_seen.max(mono_wt_deg(mono_add(*shi, gm), &weights));
                }
                for &gm in &node_terms[*gj_node] {
                    max_w_seen = max_w_seen.max(mono_wt_deg(mono_add(*shj, gm), &weights));
                }
            }
            RawNode::Input { .. } => {}
        }
    }
    max_w_seen += max_var_wt;

    let mut all_monos: Vec<WKey> = Vec::new();
    fn enum_w(
        idx: usize,
        nv: usize,
        pa: bool,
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
                pa_mode: pa,
            });
            return;
        }
        let mut e = 0u8;
        while cw + (e as u32) * wts[idx] <= mw {
            let mut nxt = cur;
            nxt[idx] = e;
            enum_w(
                idx + 1,
                nv,
                pa,
                nxt,
                cw + (e as u32) * wts[idx],
                mw,
                wts,
                out,
            );
            e += 1;
        }
    }
    enum_w(
        0,
        n_vars,
        pa_mode,
        [0u8; 4],
        0,
        max_w_seen,
        &weights,
        &mut all_monos,
    );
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
    let get_shift_id = |sh: Mono,
                        shift_id_of: &mut HashMap<Mono, usize>,
                        shift_maps: &mut Vec<Vec<usize>>|
     -> usize {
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
    let mut slot_tail_cols: Vec<Vec<usize>> = Vec::new();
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
        let mut stail: Vec<usize> = node_terms[nid].iter().skip(1).map(|m| col_of[m]).collect();
        stail.sort_unstable();
        slot_tail_cols.push(stail);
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
                let sid = get_shift_id(*sh, &mut shift_id_of, &mut shift_maps);
                for &gm in &node_terms[*gen_node] {
                    let c_src = col_of[&gm];
                    assert_ne!(shift_maps[sid][c_src], usize::MAX);
                }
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
                let sidi = get_shift_id(*shi, &mut shift_id_of, &mut shift_maps);
                let sidj = get_shift_id(*shj, &mut shift_id_of, &mut shift_maps);
                for &gm in &node_terms[*gi_node][1..] {
                    assert_ne!(shift_maps[sidi][col_of[&gm]], usize::MAX);
                }
                for &gm in &node_terms[*gj_node][1..] {
                    assert_ne!(shift_maps[sidj][col_of[&gm]], usize::MAX);
                }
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
    Ok((
        n_vars,
        cols,
        col_of,
        shift_maps,
        ops,
        slot_tail_cols,
        lin_slots,
        u_slot,
        one_col,
        total_probe_spolys,
        kept_spolys,
        sparse_piv.len(),
        kept_shifts,
    ))
}

/// Explicitly try compiling `CompiledSlWslp` from two caller-supplied probe systems.
/// Exposed so unit tests can directly verify `Err(DuplicateProbes)` and `Err(SingleProbeLeadingZero)`.
pub fn try_compile_bmt_wslp_with_probes(
    curve: &VerifiedOrdinaryCurveFp,
    sys0: &RrPadeUnifiedSystem,
    sys1: &RrPadeUnifiedSystem,
    head_only_intermediate: bool,
) -> Result<CompiledSlWslp, ProbeCompileFailure> {
    try_compile_bmt_wslp_with_probes_pa(curve, sys0, sys1, head_only_intermediate, false)
}

pub fn try_compile_bmt_wslp_with_probes_pa(
    curve: &VerifiedOrdinaryCurveFp,
    sys0: &RrPadeUnifiedSystem,
    sys1: &RrPadeUnifiedSystem,
    head_only_intermediate: bool,
    pa_mode: bool,
) -> Result<CompiledSlWslp, ProbeCompileFailure> {
    let (res, compile_counts) = with_op_counting(|| {
        compile_core_on_two_systems(curve.p, sys0, sys1, head_only_intermediate, pa_mode)
    });
    let (
        n_vars,
        cols,
        col_of,
        shift_maps,
        ops,
        slot_tail_cols,
        lin_slots,
        unit_slot,
        one_col,
        tot_sp,
        kept_sp,
        tot_pv,
        kept_sh,
    ) = res?;
    Ok(CompiledSlWslp {
        arity_m: sys0.arity_m,
        n_vars,
        head_only_intermediate,
        always_fallback: false,
        probe_retries_used: 0,
        cols,
        col_of,
        shift_maps,
        ops,
        slot_tail_cols,
        linear_var_slots: lin_slots,
        unit_slot,
        one_col,
        total_probe_spolys: tot_sp,
        kept_spolys: kept_sp,
        total_probe_pivs: tot_pv,
        kept_shifts: kept_sh,
        compile_counts,
    })
}

/// Compile the 2-probe `F_p x F_p` syzygy-cancellation straight-line DAG for `(curve, base, arity_m)`.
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
    let (compiled_opt, compile_counts) = with_op_counting(|| {
        let mut used_probe_pts: Vec<(u64, u64)> = Vec::new();
        let mut step = 1u64;
        for retry_idx in 0..MAX_PROBE_PAIR_RETRIES {
            let mut pair_sys: Vec<RrPadeUnifiedSystem> = Vec::with_capacity(2);
            while pair_sys.len() < 2 && step <= MAX_PROBE_CANDIDATE_STEPS {
                let scalar = (b_size as u64) * 17 + step * 37;
                step += 1;
                if let Some(pt) = curve.scalar_mul(Some(base.points[0]), scalar) {
                    if pt.1 != 0
                        && !base.index_by_x.contains_key(&pt.0)
                        && !used_probe_pts.contains(&pt)
                    {
                        let stry = build_rr_pade_unified_system(curve, base, pt, arity_m);
                        if ppw_gbm_solve(curve, base, &stry).inconsistent {
                            used_probe_pts.push(pt);
                            pair_sys.push(stry);
                        }
                    }
                }
            }
            if pair_sys.len() < 2 {
                break;
            }
            if let Ok(core) = compile_core_on_two_systems(
                curve.p,
                &pair_sys[0],
                &pair_sys[1],
                head_only_intermediate,
                false,
            ) {
                return Some((retry_idx, core));
            }
        }
        None
    });

    if let Some((
        retries,
        (
            n_vars,
            cols,
            col_of,
            shift_maps,
            ops,
            slot_tail_cols,
            lin_slots,
            unit_slot,
            one_col,
            tot_sp,
            kept_sp,
            tot_pv,
            kept_sh,
        ),
    )) = compiled_opt
    {
        CompiledSlWslp {
            arity_m,
            n_vars,
            head_only_intermediate,
            always_fallback: false,
            probe_retries_used: retries,
            cols,
            col_of,
            shift_maps,
            ops,
            slot_tail_cols,
            linear_var_slots: lin_slots,
            unit_slot,
            one_col,
            total_probe_spolys: tot_sp,
            kept_spolys: kept_sp,
            total_probe_pivs: tot_pv,
            kept_shifts: kept_sh,
            compile_counts,
        }
    } else {
        CompiledSlWslp {
            arity_m,
            n_vars: arity_m - 1,
            head_only_intermediate,
            always_fallback: true,
            probe_retries_used: MAX_PROBE_PAIR_RETRIES,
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
            compile_counts,
        }
    }
}
