//! Shared monomial order, 0-dimensional Gröbner staircase witness lifting,
//! and multi-step Gebauer-Möller F4 baselines (`ug_f4_solve`, `wp_f4_solve`),
//! plus re-exports of `cayley_dixon_m4_solve` and `ppw_gbm_solve`.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap};

pub use crate::cayley_dixon::cayley_dixon_m4_solve;
use crate::fp_curve::{
    addmod, cz_rational_roots, invmod, mulmod, negmod, submod, with_op_counting, AffinePoint,
    CertifiedOrdinaryCurveFp, FieldOpCounts,
};
use crate::ppw_gbm::ppw_gbm_core;
pub use crate::ppw_gbm::ppw_gbm_solve;
use crate::rr_pade_system::{
    mmap_eval, mono_add, mono_wt_deg, Mono, MultiMap, PrincipalPadeBase, RrPadeHigherSystem,
};

#[derive(Clone, Debug)]
pub struct EliminationOutcome {
    pub solver_name: &'static str,
    pub inconsistent: bool,
    pub max_degree_metric: u32,
    pub max_cols_or_pivots: usize,
    pub steps_or_nodes: usize,
    pub fb_witness_tuples: Vec<Vec<usize>>,
    pub op_counts: FieldOpCounts,
}

// ── Monomial Comparison & Division Helpers ──

#[inline]
pub(crate) fn cmp_weighted_grevlex(a: Mono, b: Mono, weights: &[u32], n_vars: usize) -> Ordering {
    let wa = mono_wt_deg(a, weights);
    let wb = mono_wt_deg(b, weights);
    if wa != wb {
        return wa.cmp(&wb);
    }
    for k in (0..n_vars).rev() {
        if a[k] != b[k] {
            return b[k].cmp(&a[k]);
        }
    }
    Ordering::Equal
}

#[inline]
pub(crate) fn mono_lcm(a: Mono, b: Mono) -> Mono {
    [
        a[0].max(b[0]),
        a[1].max(b[1]),
        a[2].max(b[2]),
        a[3].max(b[3]),
    ]
}

#[inline]
pub(crate) fn mono_divides(divisor: Mono, target: Mono) -> bool {
    divisor[0] <= target[0]
        && divisor[1] <= target[1]
        && divisor[2] <= target[2]
        && divisor[3] <= target[3]
}

#[inline]
pub(crate) fn mono_quo(target: Mono, divisor: Mono) -> Mono {
    [
        target[0] - divisor[0],
        target[1] - divisor[1],
        target[2] - divisor[2],
        target[3] - divisor[3],
    ]
}

#[inline]
pub(crate) fn mono_coprime(a: Mono, b: Mono) -> bool {
    a[0].min(b[0]) == 0 && a[1].min(b[1]) == 0 && a[2].min(b[2]) == 0 && a[3].min(b[3]) == 0
}

#[inline]
pub(crate) fn mono_is_pure_var(m: Mono, var_idx: usize, n_vars: usize) -> Option<u8> {
    if m[var_idx] == 0 {
        return None;
    }
    for k in 0..n_vars {
        if k != var_idx && m[k] != 0 {
            return None;
        }
    }
    Some(m[var_idx])
}

/// Polynomial stored in descending monomial order under a fixed weight vector.
#[derive(Clone, Debug)]
pub(crate) struct OrderedPoly {
    pub(crate) terms: Vec<(Mono, u64)>,
}

impl OrderedPoly {
    pub(crate) fn from_map(map: &MultiMap, weights: &[u32], n_vars: usize) -> Self {
        let mut terms: Vec<(Mono, u64)> = map
            .iter()
            .filter(|(_, &c)| c != 0)
            .map(|(&m, &c)| (m, c))
            .collect();
        terms.sort_by(|(a, _), (b, _)| cmp_weighted_grevlex(*b, *a, weights, n_vars));
        Self { terms }
    }

    #[inline]
    pub(crate) fn is_empty(&self) -> bool {
        self.terms.is_empty()
    }

    #[inline]
    pub(crate) fn lm(&self) -> Mono {
        self.terms[0].0
    }

    pub(crate) fn make_monic(&mut self, p: u64) {
        if self.terms.is_empty() {
            return;
        }
        let lc = self.terms[0].1;
        if lc == 1 {
            return;
        }
        let iv = invmod(lc, p);
        self.terms[0].1 = 1;
        for (_, c) in &mut self.terms[1..] {
            *c = mulmod(*c, iv, p);
        }
    }
}

// ── Witness Lifting from `w^* in F_p^{m-1}` to Exact `B`-Point Indices ──

pub fn lift_witness_vector_to_fb_tuple(
    curve: &CertifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    sys: &RrPadeHigherSystem,
    w_sol: &[u64],
) -> Option<Vec<usize>> {
    let p = curve.p;
    for rm in &sys.remainders_asc {
        if mmap_eval(rm, w_sol, p) != 0 {
            return None;
        }
    }
    let mut norm_poly = Vec::with_capacity(sys.arity_m + 1);
    for cj in &sys.norm_low_coeffs {
        norm_poly.push(mmap_eval(cj, w_sol, p));
    }
    norm_poly.push(1u64);

    let z_roots = cz_rational_roots(&norm_poly, p);
    if z_roots.len() != sys.arity_m {
        return None;
    }
    let u_coeffs: Vec<u64> = sys
        .u_z_maps
        .iter()
        .map(|m| mmap_eval(m, w_sol, p))
        .collect();
    let v_coeffs: Vec<u64> = sys
        .v_z_maps
        .iter()
        .map(|m| mmap_eval(m, w_sol, p))
        .collect();

    let mut indices = Vec::with_capacity(sys.arity_m);
    let mut acc_pt: AffinePoint = None;
    for &zk in &z_roots {
        let mut uz = 0u64;
        for &c in u_coeffs.iter().rev() {
            uz = addmod(mulmod(uz, zk, p), c, p);
        }
        let mut vz = 0u64;
        for &c in v_coeffs.iter().rev() {
            vz = addmod(mulmod(vz, zk, p), c, p);
        }
        if vz == 0 {
            return None;
        }
        let yk = mulmod(uz, invmod(vz, p), p);
        let xk = addmod(zk, sys.target_r.0, p);
        let &fb_idx = base.index_by_x.get(&xk)?;
        if base.points[fb_idx].1 != yk {
            return None;
        }
        indices.push(fb_idx);
        acc_pt = curve.add(acc_pt, Some((xk, yk)));
    }
    if acc_pt != Some(sys.target_r) {
        return None;
    }
    indices.sort_unstable();
    Some(indices)
}

/// Extract all `F_p`-rational common zeros of a 0-dimensional Gröbner basis `basis`
/// (handling both `s = 1` linear bases and `s >= 2` multi-witness ideals via recursive
/// univariate quotient-staircase Krylov elimination + Cantor-Zassenhaus).
pub(crate) fn extract_fp_solutions_from_gb(
    basis: &[OrderedPoly],
    weights: &[u32],
    n_vars: usize,
    p: u64,
) -> Vec<Vec<u64>> {
    let zero_m = [0u8; 4];
    if basis.iter().any(|g| !g.is_empty() && g.lm() == zero_m) {
        return Vec::new();
    }
    if n_vars == 0 {
        return vec![Vec::new()];
    }

    let mut lin_vals = vec![None; n_vars];
    for g in basis {
        if g.is_empty() {
            continue;
        }
        if let Some(1) = (0..n_vars).find_map(|v| {
            mono_is_pure_var(g.lm(), v, n_vars).map(|exp| {
                if exp == 1 && g.terms.iter().skip(1).all(|(m, _)| *m == zero_m) {
                    let c0 = g.terms.get(1).map(|&(_, c)| c).unwrap_or(0);
                    lin_vals[v] = Some(negmod(c0, p));
                }
                exp
            })
        }) {}
    }
    if lin_vals.iter().all(|v| v.is_some()) {
        let cand: Vec<u64> = lin_vals.into_iter().map(|v| v.unwrap()).collect();
        return vec![cand];
    }

    let lms: Vec<Mono> = basis
        .iter()
        .filter(|g| !g.is_empty())
        .map(|g| g.lm())
        .collect();
    let mut max_exp = [0u8; 4];
    for (v, slot) in max_exp.iter_mut().enumerate().take(n_vars) {
        let bound = lms
            .iter()
            .filter_map(|&lm| mono_is_pure_var(lm, v, n_vars))
            .min()
            .unwrap_or(6);
        *slot = bound.saturating_sub(1);
    }
    let mut staircase = Vec::new();
    fn enum_stair(
        idx: usize,
        n_vars: usize,
        max_e: [u8; 4],
        cur: Mono,
        lms: &[Mono],
        out: &mut Vec<Mono>,
    ) {
        if idx == n_vars {
            if !lms.iter().any(|&lm| mono_divides(lm, cur)) {
                out.push(cur);
            }
            return;
        }
        for e in 0..=max_e[idx] {
            let mut nxt = cur;
            nxt[idx] = e;
            enum_stair(idx + 1, n_vars, max_e, nxt, lms, out);
        }
    }
    enum_stair(0, n_vars, max_exp, [0u8; 4], &lms, &mut staircase);
    if staircase.is_empty() || staircase.len() > 254 {
        return Vec::new();
    }
    let s_dim = staircase.len();
    let s_idx: HashMap<Mono, usize> = staircase
        .iter()
        .copied()
        .enumerate()
        .map(|(i, m)| (m, i))
        .collect();

    let normal_form = |start: Mono| -> Vec<u64> {
        let mut poly: MultiMap = BTreeMap::new();
        poly.insert(start, 1);
        loop {
            let mut red_pick: Option<(Mono, u64, usize)> = None;
            for (&m, &c) in &poly {
                if c == 0 {
                    continue;
                }
                if let Some((g_idx, _)) = basis
                    .iter()
                    .enumerate()
                    .find(|(_, g)| !g.is_empty() && mono_divides(g.lm(), m))
                {
                    let replace = match red_pick {
                        None => true,
                        Some((best_m, _, _)) => {
                            cmp_weighted_grevlex(m, best_m, weights, n_vars) == Ordering::Greater
                        }
                    };
                    if replace {
                        red_pick = Some((m, c, g_idx));
                    }
                }
            }
            let Some((m, coeff, g_idx)) = red_pick else {
                break;
            };
            poly.remove(&m);
            let g = &basis[g_idx];
            let sh = mono_quo(m, g.lm());
            for &(gm, gc) in &g.terms[1..] {
                let mm = mono_add(sh, gm);
                let nv = submod(poly.get(&mm).copied().unwrap_or(0), mulmod(coeff, gc, p), p);
                if nv == 0 {
                    poly.remove(&mm);
                } else {
                    poly.insert(mm, nv);
                }
            }
        }
        let mut vec_s = vec![0u64; s_dim];
        for (m, c) in poly {
            if let Some(&si) = s_idx.get(&m) {
                vec_s[si] = c;
            }
        }
        vec_s
    };

    let last_var = n_vars - 1;
    let mut piv_rows: BTreeMap<usize, (Vec<u64>, Vec<u64>)> = BTreeMap::new();
    let mut min_poly = Vec::new();
    for deg in 0..=s_dim {
        let mut m_pow = [0u8; 4];
        m_pow[last_var] = deg as u8;
        let mut nf_vec = normal_form(m_pow);
        let mut comb = vec![0u64; deg + 1];
        comb[deg] = 1;
        for (&pcol, (prow, pcomb)) in &piv_rows {
            let lv = nf_vec[pcol];
            if lv != 0 {
                for c in pcol..s_dim {
                    if prow[c] != 0 {
                        nf_vec[c] = submod(nf_vec[c], mulmod(lv, prow[c], p), p);
                    }
                }
                for (d_i, &pc_v) in pcomb.iter().enumerate() {
                    if pc_v != 0 {
                        comb[d_i] = submod(comb[d_i], mulmod(lv, pc_v, p), p);
                    }
                }
            }
        }
        if let Some(lead_c) = (0..s_dim).find(|&c| nf_vec[c] != 0) {
            let iv = invmod(nf_vec[lead_c], p);
            for v in &mut nf_vec[lead_c..] {
                if *v != 0 {
                    *v = mulmod(*v, iv, p);
                }
            }
            for v in &mut comb {
                if *v != 0 {
                    *v = mulmod(*v, iv, p);
                }
            }
            piv_rows.insert(lead_c, (nf_vec, comb));
        } else {
            min_poly = comb;
            break;
        }
    }
    if min_poly.len() <= 1 {
        return Vec::new();
    }
    let last_roots = cz_rational_roots(&min_poly, p);
    if n_vars == 1 {
        return last_roots.into_iter().map(|r| vec![r]).collect();
    }

    let mut all_sols = Vec::new();
    let sub_weights = &weights[..n_vars - 1];
    for r_val in last_roots {
        let mut sub_maps = Vec::with_capacity(basis.len());
        for g in basis {
            let mut sm = MultiMap::new();
            for &(m, c) in &g.terms {
                let mut m_sub = m;
                let e_last = m_sub[last_var];
                m_sub[last_var] = 0;
                let term = if e_last == 0 {
                    c
                } else {
                    let mut pw = 1u64;
                    for _ in 0..e_last {
                        pw = mulmod(pw, r_val, p);
                    }
                    mulmod(c, pw, p)
                };
                let nv = addmod(sm.get(&m_sub).copied().unwrap_or(0), term, p);
                if nv == 0 {
                    sm.remove(&m_sub);
                } else {
                    sm.insert(m_sub, nv);
                }
            }
            if !sm.is_empty() {
                sub_maps.push(sm);
            }
        }
        let (inc, _, _, _, sub_gb) = ppw_gbm_core(&sub_maps, sub_weights, n_vars - 1, p);
        if !inc {
            for mut prefix in extract_fp_solutions_from_gb(&sub_gb, sub_weights, n_vars - 1, p) {
                prefix.push(r_val);
                all_sols.push(prefix);
            }
        }
    }
    all_sols
}

// ── Solver 1 & Solver 2: Multi-Step Gebauer-Möller F4 (Unweighted & Pole-Deficit Weighted) ──

fn f4_core(
    input_maps: &[MultiMap],
    weights: &[u32],
    n_vars: usize,
    p: u64,
) -> (bool, u32, usize, usize, Vec<OrderedPoly>) {
    let zero_m = [0u8; 4];
    let mut g_list: Vec<OrderedPoly> = Vec::new();
    let mut pairs: Vec<(u32, Mono, usize, usize)> = Vec::new();

    let add_gen = |mut g: OrderedPoly,
                   g_list: &mut Vec<OrderedPoly>,
                   pairs: &mut Vec<(u32, Mono, usize, usize)>| {
        g.make_monic(p);
        let lm_g = g.lm();
        let idx = g_list.len();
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

    let mut init_polys: Vec<OrderedPoly> = input_maps
        .iter()
        .map(|m| OrderedPoly::from_map(m, weights, n_vars))
        .filter(|op| !op.is_empty())
        .collect();
    init_polys.sort_by(|a, b| cmp_weighted_grevlex(a.lm(), b.lm(), weights, n_vars));
    for op in init_polys {
        add_gen(op, &mut g_list, &mut pairs);
    }

    let mut max_wdeg = g_list
        .iter()
        .map(|g| mono_wt_deg(g.lm(), weights))
        .max()
        .unwrap_or(0);
    let mut max_cols = 0usize;
    let mut steps = 0usize;

    while !pairs.is_empty() {
        if g_list.iter().any(|g| g.lm() == zero_m) {
            break;
        }
        steps += 1;
        let min_w = pairs.iter().map(|p| p.0).min().unwrap();
        if min_w > max_wdeg {
            max_wdeg = min_w;
        }
        let mut batch = Vec::new();
        let mut rest = Vec::new();
        for pr in pairs.drain(..) {
            if pr.0 == min_w {
                batch.push(pr);
            } else {
                rest.push(pr);
            }
        }
        pairs = rest;

        let mut piv_monos: BTreeSet<Mono> = BTreeSet::new();
        let mut todo: BTreeSet<Mono> = BTreeSet::new();
        let mut seen_shift_g: BTreeSet<(Mono, usize)> = BTreeSet::new();
        let mut shifted_rows: Vec<Vec<(Mono, u64)>> = Vec::new();

        let push_shifted = |sh: Mono,
                            g_idx: usize,
                            seen: &mut BTreeSet<(Mono, usize)>,
                            rows: &mut Vec<Vec<(Mono, u64)>>,
                            todo_set: &mut BTreeSet<Mono>| {
            if !seen.insert((sh, g_idx)) {
                return;
            }
            let g = &g_list[g_idx];
            let mut r = Vec::with_capacity(g.terms.len());
            for &(m, c) in &g.terms {
                let mm = mono_add(sh, m);
                todo_set.insert(mm);
                r.push((mm, c));
            }
            rows.push(r);
        };

        for &(_, lij, i, j) in &batch {
            piv_monos.insert(lij);
            push_shifted(
                mono_quo(lij, g_list[i].lm()),
                i,
                &mut seen_shift_g,
                &mut shifted_rows,
                &mut todo,
            );
            push_shifted(
                mono_quo(lij, g_list[j].lm()),
                j,
                &mut seen_shift_g,
                &mut shifted_rows,
                &mut todo,
            );
        }

        let mut processed: BTreeSet<Mono> = piv_monos.clone();
        let mut queue: Vec<Mono> = todo.difference(&processed).copied().collect();
        while let Some(m) = queue.pop() {
            if !processed.insert(m) {
                continue;
            }
            let mut best_k: Option<usize> = None;
            let mut best_len = usize::MAX;
            for (k, gk) in g_list.iter().enumerate() {
                if mono_divides(gk.lm(), m) && gk.terms.len() < best_len {
                    best_k = Some(k);
                    best_len = gk.terms.len();
                }
            }
            if let Some(k) = best_k {
                piv_monos.insert(m);
                let sh = mono_quo(m, g_list[k].lm());
                for &(gm, _) in &g_list[k].terms {
                    let mm = mono_add(sh, gm);
                    if !processed.contains(&mm) {
                        queue.push(mm);
                    }
                }
                push_shifted(sh, k, &mut seen_shift_g, &mut shifted_rows, &mut todo);
            }
        }

        let mut all_cols: Vec<Mono> = processed.into_iter().collect();
        all_cols.sort_by(|a, b| cmp_weighted_grevlex(*b, *a, weights, n_vars));
        max_cols = max_cols.max(all_cols.len());
        let c_idx: HashMap<Mono, usize> = all_cols
            .iter()
            .copied()
            .enumerate()
            .map(|(i, m)| (m, i))
            .collect();
        let existing_piv_cols: BTreeSet<usize> = piv_monos.iter().map(|m| c_idx[m]).collect();

        let mut piv_table: BTreeMap<usize, BTreeMap<usize, u64>> = BTreeMap::new();
        let mut new_piv_cols: Vec<usize> = Vec::new();

        for r_terms in shifted_rows {
            let mut row: BTreeMap<usize, u64> =
                r_terms.into_iter().map(|(m, c)| (c_idx[&m], c)).collect();
            while let Some((&lead, &lv)) = row.iter().next() {
                if let Some(prow) = piv_table.get(&lead) {
                    row.remove(&lead);
                    for (&c, &pv) in prow {
                        if c == lead {
                            continue;
                        }
                        let cur = row.get(&c).copied().unwrap_or(0);
                        let nv = submod(cur, mulmod(lv, pv, p), p);
                        if nv == 0 {
                            row.remove(&c);
                        } else {
                            row.insert(c, nv);
                        }
                    }
                } else {
                    let iv = invmod(lv, p);
                    for (&c, val) in row.iter_mut() {
                        if c == lead {
                            *val = 1;
                        } else {
                            *val = mulmod(*val, iv, p);
                        }
                    }
                    if !existing_piv_cols.contains(&lead) {
                        new_piv_cols.push(lead);
                    }
                    piv_table.insert(lead, row);
                    break;
                }
            }
        }

        new_piv_cols.sort_unstable();
        let mut new_polys = Vec::with_capacity(new_piv_cols.len());
        for npc in new_piv_cols {
            let mut row = piv_table[&npc].clone();
            loop {
                let red_opt = row
                    .keys()
                    .copied()
                    .find(|&c| c != npc && piv_table.contains_key(&c));
                let Some(red_c) = red_opt else {
                    break;
                };
                let lv = row.remove(&red_c).unwrap();
                for (&c, &pv) in &piv_table[&red_c] {
                    if c == red_c {
                        continue;
                    }
                    let cur = row.get(&c).copied().unwrap_or(0);
                    let nv = submod(cur, mulmod(lv, pv, p), p);
                    if nv == 0 {
                        row.remove(&c);
                    } else {
                        row.insert(c, nv);
                    }
                }
            }
            let terms: Vec<(Mono, u64)> = row.into_iter().map(|(c, v)| (all_cols[c], v)).collect();
            let is_unit = terms.len() == 1 && terms[0].0 == zero_m;
            new_polys.push(OrderedPoly { terms });
            if is_unit {
                break;
            }
        }

        new_polys.sort_by(|a, b| cmp_weighted_grevlex(a.lm(), b.lm(), weights, n_vars));
        for np in new_polys {
            let is_unit = np.lm() == zero_m;
            add_gen(np, &mut g_list, &mut pairs);
            if is_unit {
                break;
            }
        }
    }

    let inconsistent = g_list.iter().any(|g| !g.is_empty() && g.lm() == zero_m);
    (inconsistent, max_wdeg, max_cols, steps, g_list)
}

pub fn ug_f4_solve(
    curve: &CertifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    sys: &RrPadeHigherSystem,
) -> EliminationOutcome {
    let unit_weights = vec![1u32; sys.n_vars];
    let ((inc, max_d, max_c, steps, gb), counts) = with_op_counting(|| {
        let (inc, max_d, max_c, steps, gb) =
            f4_core(&sys.remainders_asc, &unit_weights, sys.n_vars, curve.p);
        let mut tuples = Vec::new();
        if !inc {
            let sols = extract_fp_solutions_from_gb(&gb, &unit_weights, sys.n_vars, curve.p);
            for w in sols {
                if let Some(t) = lift_witness_vector_to_fb_tuple(curve, base, sys, &w) {
                    if !tuples.contains(&t) {
                        tuples.push(t);
                    }
                }
            }
        }
        tuples.sort();
        (inc, max_d, max_c, steps, tuples)
    });
    EliminationOutcome {
        solver_name: "UG-F4",
        inconsistent: inc,
        max_degree_metric: max_d,
        max_cols_or_pivots: max_c,
        steps_or_nodes: steps,
        fb_witness_tuples: gb,
        op_counts: counts,
    }
}

pub fn wp_f4_solve(
    curve: &CertifiedOrdinaryCurveFp,
    base: &PrincipalPadeBase,
    sys: &RrPadeHigherSystem,
) -> EliminationOutcome {
    let weights = &sys.pole_deficit_weights;
    let ((inc, max_w, max_c, steps, tuples), counts) = with_op_counting(|| {
        let (inc, max_w, max_c, steps, gb) =
            f4_core(&sys.remainders_asc, weights, sys.n_vars, curve.p);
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
        (inc, max_w, max_c, steps, tuples)
    });
    EliminationOutcome {
        solver_name: "WP-F4",
        inconsistent: inc,
        max_degree_metric: max_w,
        max_cols_or_pivots: max_c,
        steps_or_nodes: steps,
        fb_witness_tuples: tuples,
        op_counts: counts,
    }
}
