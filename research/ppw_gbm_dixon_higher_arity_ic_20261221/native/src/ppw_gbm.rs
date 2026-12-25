//! Solver 4: Persistent Pole-Deficit Weighted Gebauer-Möller Echelon (`PPW-GBM`)
//! with global shifted-reducer memoization (`global_piv`) and Theorem 5's
//! Maximal-Ideal Linear Witness Short-Circuit.

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap};

use crate::fp_curve::{addmod, mulmod, negmod, submod, with_op_counting, CertifiedOrdinaryCurveFp};
use crate::rr_pade_system::{
    mmap_eval, mono_add, mono_wt_deg, Mono, MultiMap, PrincipalPadeBase, RrPadeHigherSystem,
};
use crate::solvers::{
    cmp_weighted_grevlex, extract_fp_solutions_from_gb, lift_witness_vector_to_fb_tuple,
    mono_coprime, mono_divides, mono_is_pure_var, mono_lcm, mono_quo, EliminationOutcome,
    OrderedPoly,
};

/// Monomial wrapper ordered descending by weighted grevlex (`first` entry in `BTreeMap` = leading term).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct WMonoKey {
    wdeg: u32,
    mono: Mono,
    n_vars: u8,
}

impl Ord for WMonoKey {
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

impl PartialOrd for WMonoKey {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

type WPolyMap = BTreeMap<WMonoKey, u64>;

pub(crate) fn ppw_gbm_core(
    input_maps: &[MultiMap],
    weights: &[u32],
    n_vars: usize,
    p: u64,
) -> (bool, u32, usize, usize, Vec<OrderedPoly>) {
    let mk_key = |m: Mono| WMonoKey {
        wdeg: mono_wt_deg(m, weights),
        mono: m,
        n_vars: n_vars as u8,
    };
    let zero_m = [0u8; 4];
    let zero_key = mk_key(zero_m);

    let mut g_list: Vec<OrderedPoly> = Vec::new();
    let mut pairs: Vec<(u32, Mono, usize, usize)> = Vec::new();
    let mut global_piv: HashMap<Mono, Vec<(Mono, u64)>> = HashMap::new();
    let mut linear_var_poly: Vec<Option<usize>> = vec![None; n_vars];
    let mut max_wdeg = 0u32;
    let mut spoly_count = 0usize;

    fn get_or_build_reducer(
        target_m: Mono,
        g_list: &[OrderedPoly],
        global_piv: &mut HashMap<Mono, Vec<(Mono, u64)>>,
        weights: &[u32],
        n_vars: usize,
        p: u64,
    ) -> Option<Vec<(Mono, u64)>> {
        if let Some(cached) = global_piv.get(&target_m) {
            return Some(cached.clone());
        }
        let mut best_k: Option<usize> = None;
        let mut best_len = usize::MAX;
        for (k, gk) in g_list.iter().enumerate() {
            if mono_divides(gk.lm(), target_m) && gk.terms.len() < best_len {
                best_k = Some(k);
                best_len = gk.terms.len();
            }
        }
        let k = best_k?;
        let sh = mono_quo(target_m, g_list[k].lm());
        let mut row: WPolyMap = BTreeMap::new();
        for &(gm, gc) in &g_list[k].terms {
            let mm = mono_add(sh, gm);
            row.insert(
                WMonoKey {
                    wdeg: mono_wt_deg(mm, weights),
                    mono: mm,
                    n_vars: n_vars as u8,
                },
                gc,
            );
        }
        // Tail-reduce recursively against global_piv so cached reducer stays maximally sparse.
        loop {
            let red_pick = row.keys().copied().find(|k_m| {
                k_m.mono != target_m
                    && (global_piv.contains_key(&k_m.mono)
                        || g_list.iter().any(|gk| mono_divides(gk.lm(), k_m.mono)))
            });
            let Some(rk) = red_pick else {
                break;
            };
            let prow =
                get_or_build_reducer(rk.mono, g_list, global_piv, weights, n_vars, p).unwrap();
            let lv = row.remove(&rk).unwrap();
            for &(pm, pv) in &prow[1..] {
                let pk = WMonoKey {
                    wdeg: mono_wt_deg(pm, weights),
                    mono: pm,
                    n_vars: n_vars as u8,
                };
                let cur = row.get(&pk).copied().unwrap_or(0);
                let nv = submod(cur, mulmod(lv, pv, p), p);
                if nv == 0 {
                    row.remove(&pk);
                } else {
                    row.insert(pk, nv);
                }
            }
        }
        let vec_out: Vec<(Mono, u64)> = row.into_iter().map(|(k_m, v)| (k_m.mono, v)).collect();
        global_piv.insert(target_m, vec_out.clone());
        Some(vec_out)
    }

    let reduce_full = |row: &mut WPolyMap,
                       g_list: &[OrderedPoly],
                       global_piv: &mut HashMap<Mono, Vec<(Mono, u64)>>| {
        loop {
            let red_pick = row.keys().copied().find(|k_m| {
                global_piv.contains_key(&k_m.mono)
                    || g_list.iter().any(|gk| mono_divides(gk.lm(), k_m.mono))
            });
            let Some(rk) = red_pick else {
                break;
            };
            let prow =
                get_or_build_reducer(rk.mono, g_list, global_piv, weights, n_vars, p).unwrap();
            let lv = row.remove(&rk).unwrap();
            for &(pm, pv) in &prow[1..] {
                let pk = mk_key(pm);
                let cur = row.get(&pk).copied().unwrap_or(0);
                let nv = submod(cur, mulmod(lv, pv, p), p);
                if nv == 0 {
                    row.remove(&pk);
                } else {
                    row.insert(pk, nv);
                }
            }
        }
    };

    let add_gen = |mut g: OrderedPoly,
                   g_list: &mut Vec<OrderedPoly>,
                   pairs: &mut Vec<(u32, Mono, usize, usize)>,
                   global_piv: &mut HashMap<Mono, Vec<(Mono, u64)>>,
                   linear_var_poly: &mut [Option<usize>],
                   max_wdeg: &mut u32| {
        g.make_monic(p);
        let lm_g = g.lm();
        let wd = mono_wt_deg(lm_g, weights);
        if wd > *max_wdeg {
            *max_wdeg = wd;
        }
        global_piv.insert(lm_g, g.terms.clone());
        let idx = g_list.len();
        for (v, slot) in linear_var_poly.iter_mut().enumerate().take(n_vars) {
            if mono_is_pure_var(lm_g, v, n_vars) == Some(1) {
                *slot = Some(idx);
            }
        }
        let new_lms: Vec<Mono> = g_list.iter().map(|gi| mono_lcm(gi.lm(), lm_g)).collect();
        pairs.retain(|&(_, lij, i, j)| {
            !(mono_divides(lm_g, lij) && lij != new_lms[i] && lij != new_lms[j])
        });
        let mut cand: Vec<(u32, Mono, usize)> = (0..idx)
            .map(|i| (mono_wt_deg(new_lms[i], weights), new_lms[i], i))
            .collect();
        cand.sort_by(|a, b| {
            a.0.cmp(&b.0)
                .then_with(|| cmp_weighted_grevlex(a.1, b.1, weights, n_vars))
        });
        let mut accepted: Vec<(Mono, usize, bool)> = Vec::new();
        for (_, lik, i) in cand {
            if mono_coprime(g_list[i].lm(), lm_g) {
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
                pairs.push((mono_wt_deg(lik, weights), lik, i, idx));
            }
        }
        g_list.push(g);
    };

    // Theorem 5 Maximal-Ideal Linear Short-Circuit check:
    // Whenever every variable `x_0, ..., x_{n-1}` has a degree-1 leading-monomial generator in `G`
    // whose tail depends only on strictly smaller variables `> v`, solve the triangular subsystem
    // for `w^*` and evaluate `input_maps` at `w^*`.
    let check_maximal_ideal_short_circuit = |g_list: &[OrderedPoly],
                                             linear_var_poly: &[Option<usize>]|
     -> Option<(bool, Vec<OrderedPoly>)> {
        if !linear_var_poly.iter().all(|s| s.is_some()) {
            return None;
        }
        let mut w_star = vec![0u64; n_vars];
        for v in (0..n_vars).rev() {
            let g = &g_list[linear_var_poly[v].unwrap()];
            let mut acc = 0u64;
            for &(tm, tc) in &g.terms[1..] {
                for idx in 0..=v {
                    if tm[idx] != 0 {
                        return None;
                    }
                }
                let mut prod = tc;
                for idx in (v + 1)..n_vars {
                    for _ in 0..tm[idx] {
                        prod = mulmod(prod, w_star[idx], p);
                    }
                }
                acc = addmod(acc, prod, p);
            }
            w_star[v] = negmod(acc, p);
        }
        for inp in input_maps {
            if mmap_eval(inp, &w_star, p) != 0 {
                let unit_poly = OrderedPoly {
                    terms: vec![(zero_m, 1)],
                };
                return Some((true, vec![unit_poly]));
            }
        }
        let mut exact_linear_gb = Vec::with_capacity(n_vars);
        for (v, &wv) in w_star.iter().enumerate() {
            let mut m_v = [0u8; 4];
            m_v[v] = 1;
            let mut terms = vec![(m_v, 1u64)];
            let c0 = negmod(wv, p);
            if c0 != 0 {
                terms.push((zero_m, c0));
            }
            exact_linear_gb.push(OrderedPoly { terms });
        }
        Some((false, exact_linear_gb))
    };

    let mut init_list: Vec<WPolyMap> = input_maps
        .iter()
        .map(|mp| {
            mp.iter()
                .filter(|(_, &c)| c != 0)
                .map(|(&m, &c)| (mk_key(m), c))
                .collect::<WPolyMap>()
        })
        .filter(|wm| !wm.is_empty())
        .collect();
    init_list.sort_by(|a, b| {
        let la = a.keys().next().unwrap().mono;
        let lb = b.keys().next().unwrap().mono;
        cmp_weighted_grevlex(la, lb, weights, n_vars)
    });

    for mut wm in init_list {
        reduce_full(&mut wm, &g_list, &mut global_piv);
        if !wm.is_empty() {
            if wm.keys().next() == Some(&zero_key) {
                let unit_poly = OrderedPoly {
                    terms: vec![(zero_m, 1)],
                };
                return (
                    true,
                    max_wdeg,
                    global_piv.len() + 1,
                    spoly_count,
                    vec![unit_poly],
                );
            }
            let terms: Vec<(Mono, u64)> = wm.into_iter().map(|(k, v)| (k.mono, v)).collect();
            add_gen(
                OrderedPoly { terms },
                &mut g_list,
                &mut pairs,
                &mut global_piv,
                &mut linear_var_poly,
                &mut max_wdeg,
            );
            if let Some((inc, short_gb)) =
                check_maximal_ideal_short_circuit(&g_list, &linear_var_poly)
            {
                return (inc, max_wdeg, global_piv.len(), spoly_count, short_gb);
            }
        }
    }

    while !pairs.is_empty() {
        let mut best_idx = 0usize;
        for k in 1..pairs.len() {
            let ord = pairs[k]
                .0
                .cmp(&pairs[best_idx].0)
                .then_with(|| cmp_weighted_grevlex(pairs[k].1, pairs[best_idx].1, weights, n_vars));
            if ord == Ordering::Less {
                best_idx = k;
            }
        }
        let (wd, lij, i, j) = pairs.swap_remove(best_idx);
        if wd > max_wdeg {
            max_wdeg = wd;
        }
        spoly_count += 1;

        let shi = mono_quo(lij, g_list[i].lm());
        let shj = mono_quo(lij, g_list[j].lm());
        let mut sp: WPolyMap = BTreeMap::new();
        for &(m, c) in &g_list[i].terms[1..] {
            sp.insert(mk_key(mono_add(shi, m)), c);
        }
        for &(m, c) in &g_list[j].terms[1..] {
            let kk = mk_key(mono_add(shj, m));
            let nv = submod(sp.get(&kk).copied().unwrap_or(0), c, p);
            if nv == 0 {
                sp.remove(&kk);
            } else {
                sp.insert(kk, nv);
            }
        }

        // Head-reduce against cached `global_piv` first so zero-reducing S-polys never pay tail-reduction.
        while let Some(&lead_k) = sp.keys().next() {
            if global_piv.contains_key(&lead_k.mono)
                || g_list.iter().any(|gk| mono_divides(gk.lm(), lead_k.mono))
            {
                let prow =
                    get_or_build_reducer(lead_k.mono, &g_list, &mut global_piv, weights, n_vars, p)
                        .unwrap();
                let lv = sp.remove(&lead_k).unwrap();
                for &(pm, pv) in &prow[1..] {
                    let pk = mk_key(pm);
                    let cur = sp.get(&pk).copied().unwrap_or(0);
                    let nv = submod(cur, mulmod(lv, pv, p), p);
                    if nv == 0 {
                        sp.remove(&pk);
                    } else {
                        sp.insert(pk, nv);
                    }
                }
            } else {
                break;
            }
        }

        if !sp.is_empty() {
            if sp.keys().next() == Some(&zero_key) {
                let unit_poly = OrderedPoly {
                    terms: vec![(zero_m, 1)],
                };
                return (
                    true,
                    max_wdeg,
                    global_piv.len() + 1,
                    spoly_count,
                    vec![unit_poly],
                );
            }
            reduce_full(&mut sp, &g_list, &mut global_piv);
            if !sp.is_empty() {
                if sp.keys().next() == Some(&zero_key) {
                    let unit_poly = OrderedPoly {
                        terms: vec![(zero_m, 1)],
                    };
                    return (
                        true,
                        max_wdeg,
                        global_piv.len() + 1,
                        spoly_count,
                        vec![unit_poly],
                    );
                }
                let terms: Vec<(Mono, u64)> = sp.into_iter().map(|(k, v)| (k.mono, v)).collect();
                add_gen(
                    OrderedPoly { terms },
                    &mut g_list,
                    &mut pairs,
                    &mut global_piv,
                    &mut linear_var_poly,
                    &mut max_wdeg,
                );
                if let Some((inc, short_gb)) =
                    check_maximal_ideal_short_circuit(&g_list, &linear_var_poly)
                {
                    return (inc, max_wdeg, global_piv.len(), spoly_count, short_gb);
                }
            }
        }
    }

    let inc = g_list.iter().any(|g| !g.is_empty() && g.lm() == zero_m);
    (inc, max_wdeg, global_piv.len(), spoly_count, g_list)
}

pub fn ppw_gbm_solve(
    curve: &CertifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    sys: &RrPadeHigherSystem,
) -> EliminationOutcome {
    let weights = &sys.pole_deficit_weights;
    let ((inc, max_w, npiv, nsp, tuples), counts) = with_op_counting(|| {
        let (inc, max_w, npiv, nsp, gb) =
            ppw_gbm_core(&sys.remainders_asc, weights, sys.n_vars, curve.p);
        let mut tuples = Vec::new();
        if !inc {
            let sols = extract_fp_solutions_from_gb(&gb, weights, sys.n_vars, curve.p);
            for w in sols {
                if let Some(t) = lift_witness_vector_to_fb_tuple(curve, base, sys, &w) {
                    if !tuples.contains(&t) {
                        tuples.push(t);
                    }
                }
            }
        }
        tuples.sort();
        (inc, max_w, npiv, nsp, tuples)
    });
    EliminationOutcome {
        solver_name: "PPW-GBM",
        inconsistent: inc,
        max_degree_metric: max_w,
        max_cols_or_pivots: npiv,
        steps_or_nodes: nsp,
        fb_witness_tuples: tuples,
        op_counts: counts,
    }
}
