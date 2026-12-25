//! General `m`-arity (`m in {4, 5, 6}`) wide prime-field ECDLP index calculus
//! with explicit separation of:
//! - table-build cost (`tb_counters`, `tb_wall_ns`),
//! - relation-search cost (`sr_counters`, `sr_wall_ns`),
//! - linear-algebra cost (`la_counters`, `la_wall_ns`),
//! - table memory footprint (`table_left_entries`, `table_right_entries`,
//!   `lp_table_entries`, `table_bytes_est`, `peak_rss_kb`).

use std::collections::{HashMap, HashSet, VecDeque};
use std::mem::size_of;
use std::time::Instant;

use crate::ec::{
    batch_inv_fp, fp_mul_c, fp_sqr_c, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, peak_rss_kb,
    Curve, OpCounters, Point, SplitMix64,
};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Relation {
    pub coeffs: Vec<(usize, u64)>,
    pub a: u64,
    pub b: u64,
}

impl Relation {
    pub fn from_signed_terms(terms: &[(usize, i64)], a: u64, b: u64, r: u64) -> Self {
        let mut coeffs: Vec<(usize, u64)> = Vec::with_capacity(terms.len());
        for &(idx, s) in terms {
            if s == 0 {
                continue;
            }
            let c = if s > 0 {
                (s as u64) % r
            } else {
                mod_neg(((-s) as u64) % r, r)
            };
            if c != 0 {
                coeffs.push((idx, c));
            }
        }
        coeffs.sort_unstable_by_key(|(idx, _)| *idx);
        let mut merged: Vec<(usize, u64)> = Vec::with_capacity(coeffs.len());
        for (idx, c) in coeffs {
            if let Some(last) = merged.last_mut() {
                if last.0 == idx {
                    last.1 = mod_add(last.1, c, r);
                    if last.1 == 0 {
                        merged.pop();
                    }
                    continue;
                }
            }
            merged.push((idx, c));
        }
        Self {
            coeffs: merged,
            a: a % r,
            b: b % r,
        }
    }

    pub fn combine(
        r1: &Relation,
        s1: u64,
        r2: &Relation,
        s2: u64,
        r: u64,
        counters: &mut OpCounters,
    ) -> Relation {
        let mut out = Vec::with_capacity(r1.coeffs.len() + r2.coeffs.len());
        let mut i = 0usize;
        let mut j = 0usize;
        while i < r1.coeffs.len() && j < r2.coeffs.len() {
            let (i1, c1) = r1.coeffs[i];
            let (i2, c2) = r2.coeffs[j];
            if i1 < i2 {
                counters.fr_mul += 1;
                let v = mod_mul(c1, s1, r);
                if v != 0 {
                    out.push((i1, v));
                }
                i += 1;
            } else if i2 < i1 {
                counters.fr_mul += 1;
                let v = mod_mul(c2, s2, r);
                if v != 0 {
                    out.push((i2, v));
                }
                j += 1;
            } else {
                counters.fr_mul += 2;
                let v = mod_add(mod_mul(c1, s1, r), mod_mul(c2, s2, r), r);
                if v != 0 {
                    out.push((i1, v));
                }
                i += 1;
                j += 1;
            }
        }
        while i < r1.coeffs.len() {
            let (i1, c1) = r1.coeffs[i];
            counters.fr_mul += 1;
            let v = mod_mul(c1, s1, r);
            if v != 0 {
                out.push((i1, v));
            }
            i += 1;
        }
        while j < r2.coeffs.len() {
            let (i2, c2) = r2.coeffs[j];
            counters.fr_mul += 1;
            let v = mod_mul(c2, s2, r);
            if v != 0 {
                out.push((i2, v));
            }
            j += 1;
        }
        counters.fr_mul += 4;
        let a = mod_add(mod_mul(r1.a, s1, r), mod_mul(r2.a, s2, r), r);
        let b = mod_add(mod_mul(r1.b, s1, r), mod_mul(r2.b, s2, r), r);
        Relation { coeffs: out, a, b }
    }

    pub fn try_extract_scalar(&self, r: u64, counters: &mut OpCounters) -> Option<u64> {
        if self.coeffs.is_empty() && self.b != 0 {
            counters.fr_inv += 1;
            counters.fr_mul += 1;
            let inv_b = mod_inv(self.b, r);
            Some(mod_mul(mod_neg(self.a, r), inv_b, r))
        } else {
            None
        }
    }
}

#[derive(Clone, Debug)]
struct SparseEchelon {
    r: u64,
    pivots: HashMap<usize, Relation>,
}

impl SparseEchelon {
    fn new(r: u64) -> Self {
        Self {
            r,
            pivots: HashMap::new(),
        }
    }

    fn insert(&mut self, mut row: Relation, counters: &mut OpCounters) -> Option<u64> {
        let r = self.r;
        loop {
            let Some(&(col, coeff)) = row.coeffs.first() else {
                return row.try_extract_scalar(r, counters);
            };
            if let Some(piv) = self.pivots.get(&col) {
                counters.fr_mul += 1;
                let neg_c = mod_neg(coeff, r);
                row = Relation::combine(&row, 1, piv, neg_c, r, counters);
                continue;
            }
            counters.fr_inv += 1;
            let inv_c = mod_inv(coeff, r);
            for (_, v) in &mut row.coeffs {
                counters.fr_mul += 1;
                *v = mod_mul(*v, inv_c, r);
            }
            counters.fr_mul += 2;
            row.a = mod_mul(row.a, inv_c, r);
            row.b = mod_mul(row.b, inv_c, r);
            self.pivots.insert(col, row);
            return None;
        }
    }

    #[inline]
    fn rank(&self) -> usize {
        self.pivots.len()
    }
}

struct TwoCoreSolver {
    r: u64,
    echelon: SparseEchelon,
    rows: Vec<Option<Relation>>,
    adj: Vec<HashSet<usize>>,
    deg: Vec<usize>,
    in_core: Vec<bool>,
}

impl TwoCoreSolver {
    fn new(r: u64, fb_size: usize) -> Self {
        Self {
            r,
            echelon: SparseEchelon::new(r),
            rows: Vec::new(),
            adj: vec![HashSet::new(); fb_size],
            deg: vec![0; fb_size],
            in_core: vec![false; fb_size],
        }
    }

    fn push_relation(&mut self, rel: Relation, counters: &mut OpCounters) -> Option<u64> {
        if rel.coeffs.is_empty() {
            return rel.try_extract_scalar(self.r, counters);
        }
        let row_id = self.rows.len();
        let mut newly_core = Vec::new();
        let mut all_ge2 = true;
        for &(col, _) in &rel.coeffs {
            self.adj[col].insert(row_id);
            self.deg[col] += 1;
            counters.table_ops += 1;
            if self.deg[col] == 2 && !self.in_core[col] {
                newly_core.push(col);
            }
            if self.deg[col] < 2 {
                all_ge2 = false;
            }
        }

        if all_ge2 {
            self.rows.push(None);
            if let Some(x) = self.echelon.insert(rel, counters) {
                return Some(x);
            }
        } else {
            self.rows.push(Some(rel));
        }

        if !newly_core.is_empty() {
            let mut queue: VecDeque<usize> = newly_core.into_iter().collect();
            let mut promoted_rows = Vec::new();
            while let Some(v) = queue.pop_front() {
                if self.in_core[v] || self.deg[v] < 2 {
                    continue;
                }
                self.in_core[v] = true;
                for &rid in &self.adj[v] {
                    if let Some(ref candidate) = self.rows[rid] {
                        if candidate.coeffs.iter().all(|&(c, _)| self.deg[c] >= 2) {
                            promoted_rows.push(rid);
                        }
                    }
                }
            }
            for rid in promoted_rows {
                if let Some(r_take) = self.rows[rid].take() {
                    if let Some(x) = self.echelon.insert(r_take, counters) {
                        return Some(x);
                    }
                }
            }
        }
        None
    }
}

struct Lp1Table {
    r: u64,
    entries: HashMap<usize, (Relation, bool)>,
}

impl Lp1Table {
    fn new(r: u64) -> Self {
        Self {
            r,
            entries: HashMap::new(),
        }
    }

    fn insert_or_merge(
        &mut self,
        lp_idx: usize,
        rel: Relation,
        positive: bool,
        counters: &mut OpCounters,
    ) -> Option<Relation> {
        counters.table_ops += 1;
        if let Some((prev_rel, prev_pos)) = self.entries.get(&lp_idx) {
            let s2 = if *prev_pos == positive {
                mod_neg(1, self.r)
            } else {
                1
            };
            let merged = Relation::combine(&rel, 1, prev_rel, s2, self.r, counters);
            if merged.coeffs.is_empty() && merged.a == 0 && merged.b == 0 {
                return None;
            }
            Some(merged)
        } else {
            self.entries.insert(lp_idx, (rel, positive));
            None
        }
    }
}

/// Compact representation of a signed sum of up to 3 factor-base points.
#[derive(Clone, Copy, Debug)]
struct SumEntry {
    x: u64,
    y: u64,
    terms: [(usize, i8); 3],
    len: u8,
}

fn build_ksum_list(
    curve: &Curve,
    fb: &[(u64, u64)],
    k: usize,
    counters: &mut OpCounters,
) -> Vec<SumEntry> {
    let b = fb.len();
    let mut out = Vec::new();
    match k {
        1 => {
            out.reserve(b);
            for (i, &(x, y)) in fb.iter().enumerate() {
                counters.table_ops += 1;
                out.push(SumEntry {
                    x,
                    y,
                    terms: [(i, 1), (0, 0), (0, 0)],
                    len: 1,
                });
            }
        }
        2 => {
            out.reserve(b * b);
            for (i, &(x_i, y_i)) in fb.iter().enumerate() {
                let pi = Point::Affine { x: x_i, y: y_i };
                for (j, &(x_j, y_j)) in fb.iter().enumerate().skip(i) {
                    let pj = Point::Affine { x: x_j, y: y_j };
                    if let Point::Affine { x, y } = curve.add_counted(pi, pj, counters) {
                        out.push(SumEntry {
                            x,
                            y,
                            terms: [(i, 1), (j, 1), (0, 0)],
                            len: 2,
                        });
                    }
                    if j > i {
                        let neg_pj = curve.neg(pj);
                        if let Point::Affine { x, y } = curve.add_counted(pi, neg_pj, counters) {
                            out.push(SumEntry {
                                x,
                                y,
                                terms: [(i, 1), (j, -1), (0, 0)],
                                len: 2,
                            });
                        }
                    }
                }
            }
        }
        3 => {
            for (i, &(x_i, y_i)) in fb.iter().enumerate() {
                let pi = Point::Affine { x: x_i, y: y_i };
                for (j, &(x_j, y_j)) in fb.iter().enumerate().skip(i) {
                    let pj = Point::Affine { x: x_j, y: y_j };
                    let p_pp = curve.add_counted(pi, pj, counters);
                    for (kk, &(x_k, y_k)) in fb.iter().enumerate().skip(j) {
                        let pk = Point::Affine { x: x_k, y: y_k };
                        if let Point::Affine { x, y } = curve.add_counted(p_pp, pk, counters) {
                            out.push(SumEntry {
                                x,
                                y,
                                terms: [(i, 1), (j, 1), (kk, 1)],
                                len: 3,
                            });
                        }
                        if kk > j {
                            let neg_pk = curve.neg(pk);
                            if let Point::Affine { x, y } =
                                curve.add_counted(p_pp, neg_pk, counters)
                            {
                                out.push(SumEntry {
                                    x,
                                    y,
                                    terms: [(i, 1), (j, 1), (kk, -1)],
                                    len: 3,
                                });
                            }
                        }
                    }
                    if j > i {
                        let p_pm = curve.add_counted(pi, curve.neg(pj), counters);
                        for (kk, &(x_k, y_k)) in fb.iter().enumerate().skip(j) {
                            let pk = Point::Affine { x: x_k, y: y_k };
                            if let Point::Affine { x, y } = curve.add_counted(p_pm, pk, counters) {
                                out.push(SumEntry {
                                    x,
                                    y,
                                    terms: [(i, 1), (j, -1), (kk, 1)],
                                    len: 3,
                                });
                            }
                            if kk > j {
                                let neg_pk = curve.neg(pk);
                                if let Point::Affine { x, y } =
                                    curve.add_counted(p_pm, neg_pk, counters)
                                {
                                    out.push(SumEntry {
                                        x,
                                        y,
                                        terms: [(i, 1), (j, -1), (kk, -1)],
                                        len: 3,
                                    });
                                }
                            }
                        }
                    }
                }
            }
        }
        _ => panic!("unsupported k-sum arity: {k}"),
    }
    out
}

fn push_entry_terms(entry: &SumEntry, sign: i64, out: &mut Vec<(usize, i64)>) {
    for t in 0..(entry.len as usize) {
        let (idx, s) = entry.terms[t];
        out.push((idx, sign * (s as i64)));
    }
}

#[derive(Clone, Debug, Default)]
pub struct IcOutcome {
    pub recovered_x: Option<u64>,
    pub trials: u64,
    pub full_relations: u64,
    pub lp1_partials: u64,
    pub lp1_merges: u64,
    pub table_left_entries: usize,
    pub table_right_entries: usize,
    pub lp_table_entries: usize,
    pub table_bytes_est: usize,
    pub peak_rss_kb: u64,
    pub tb_counters: OpCounters,
    pub sr_counters: OpCounters,
    pub la_counters: OpCounters,
    pub tb_wall_ns: u64,
    pub sr_wall_ns: u64,
    pub la_wall_ns: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IcMode {
    PlainMitm,
    TwoCoreLp1,
}

pub fn fb_size_for(p: u64, m: usize, width: &str) -> usize {
    let pf = p as f64;
    let exp = match width {
        "narrow" => 1.0 / ((m + 2) as f64),
        "balanced" => 1.0 / ((m + 1) as f64),
        "wide" => 1.0 / (m as f64),
        other => panic!("unknown width: {other}"),
    };
    let b = pf.powf(exp).round() as usize;
    b.max(4)
}

pub fn solve_ic(
    curve: &Curve,
    q: Point,
    m: usize,
    fb_b: usize,
    lp1_mult: usize,
    seed: u64,
    mode: IcMode,
) -> IcOutcome {
    let p = curve.p;
    let r = curve.r;
    let l_split = m.div_ceil(2);
    let r_split = m - l_split;

    let mut out = IcOutcome::default();
    let t_tb0 = Instant::now();

    let total_pts = if mode == IcMode::TwoCoreLp1 {
        fb_b + lp1_mult * fb_b
    } else {
        fb_b
    };
    let all_pts = curve.canonical_points(total_pts);
    let fb = &all_pts[..fb_b];
    let lp_pts = if mode == IcMode::TwoCoreLp1 {
        &all_pts[fb_b..]
    } else {
        &[]
    };

    let left_list = build_ksum_list(curve, fb, l_split, &mut out.tb_counters);
    let right_list = if r_split == l_split {
        left_list.clone()
    } else {
        build_ksum_list(curve, fb, r_split, &mut out.tb_counters)
    };

    let mut left_table: HashMap<u64, SumEntry> = HashMap::with_capacity(left_list.len());
    for entry in left_list {
        out.tb_counters.table_ops += 1;
        left_table.entry(entry.x).or_insert(entry);
    }

    let mut lp_table: HashMap<u64, (usize, u64)> = HashMap::new();
    if mode == IcMode::TwoCoreLp1 {
        lp_table.reserve(lp_pts.len());
        for (idx, &(x, y)) in lp_pts.iter().enumerate() {
            out.tb_counters.table_ops += 1;
            lp_table.entry(x).or_insert((idx, y));
        }
    }

    out.table_left_entries = left_table.len();
    out.table_right_entries = right_list.len();
    out.lp_table_entries = lp_table.len();
    out.table_bytes_est = left_table.capacity() * (size_of::<u64>() + size_of::<SumEntry>() + 1)
        + right_list.capacity() * size_of::<SumEntry>()
        + lp_table.capacity() * (size_of::<u64>() + size_of::<(usize, u64)>() + 1);
    out.tb_wall_ns = t_tb0.elapsed().as_nanos() as u64;

    let mut plain_echelon = SparseEchelon::new(r);
    let mut two_core = TwoCoreSolver::new(r, fb_b);
    let mut lp1_pool = Lp1Table::new(r);
    let mut rng = SplitMix64::new(seed);

    let chunk_size = 64usize;
    let mut dens = vec![0u64; chunk_size];
    let mut prefix = vec![0u64; chunk_size];
    let mut invs = vec![0u64; chunk_size];
    let mut terms_buf: Vec<(usize, i64)> = Vec::with_capacity(8);

    let max_trials = 250_000u64;
    for _ in 0..max_trials {
        let t_trial = Instant::now();
        out.trials += 1;
        let a = rng.next_range(r - 1) + 1;
        let b_sc = rng.next_range(r - 1) + 1;
        let r_pt = curve.add_counted(
            curve.scalar_mul_counted(a, curve.g, &mut out.sr_counters),
            curve.scalar_mul_counted(b_sc, q, &mut out.sr_counters),
            &mut out.sr_counters,
        );
        let Point::Affine { x: rx, y: ry } = r_pt else {
            out.sr_wall_ns += t_trial.elapsed().as_nanos() as u64;
            continue;
        };
        let mut trial_sr_ns = t_trial.elapsed().as_nanos() as u64;

        let mut start = 0usize;
        let mut found_full_in_trial = false;
        while start < right_list.len() && !found_full_in_trial {
            let t_chunk = Instant::now();
            let end = (start + chunk_size).min(right_list.len());
            let len = end - start;
            for idx in 0..len {
                dens[idx] = mod_sub(right_list[start + idx].x, rx, p);
            }
            batch_inv_fp(
                &dens[..len],
                &mut prefix[..len],
                &mut invs[..len],
                p,
                &mut out.sr_counters,
            );
            trial_sr_ns += t_chunk.elapsed().as_nanos() as u64;

            for idx in 0..len {
                let t_step = Instant::now();
                let u = &right_list[start + idx];
                if dens[idx] == 0 {
                    terms_buf.clear();
                    if u.y == ry {
                        push_entry_terms(u, -1, &mut terms_buf);
                    } else {
                        push_entry_terms(u, 1, &mut terms_buf);
                    }
                    let rel = Relation::from_signed_terms(&terms_buf, a, b_sc, r);
                    out.full_relations += 1;
                    trial_sr_ns += t_step.elapsed().as_nanos() as u64;

                    let t_la = Instant::now();
                    let solved = match mode {
                        IcMode::PlainMitm => {
                            let s = plain_echelon.insert(rel, &mut out.la_counters);
                            if plain_echelon.rank() >= fb_b {
                                s
                            } else {
                                None
                            }
                        }
                        IcMode::TwoCoreLp1 => two_core.push_relation(rel, &mut out.la_counters),
                    };
                    out.la_wall_ns += t_la.elapsed().as_nanos() as u64;
                    if let Some(x) = solved {
                        out.sr_wall_ns += trial_sr_ns;
                        out.recovered_x = Some(x);
                        out.peak_rss_kb = peak_rss_kb();
                        return out;
                    }
                    found_full_in_trial = true;
                    break;
                }

                let neg_uy = mod_neg(u.y, p);
                let lam = fp_mul_c(
                    mod_sub(neg_uy, ry, p),
                    invs[idx],
                    p,
                    &mut out.sr_counters,
                );
                let dx = mod_sub(
                    mod_sub(fp_sqr_c(lam, p, &mut out.sr_counters), rx, p),
                    u.x,
                    p,
                );
                out.sr_counters.table_ops += 1;
                if let Some(l_entry) = left_table.get(&dx) {
                    let dy = mod_sub(
                        fp_mul_c(lam, mod_sub(rx, dx, p), p, &mut out.sr_counters),
                        ry,
                        p,
                    );
                    let l_sign = if dy == l_entry.y { -1 } else { 1 };
                    terms_buf.clear();
                    push_entry_terms(u, -1, &mut terms_buf);
                    push_entry_terms(l_entry, l_sign, &mut terms_buf);
                    let rel = Relation::from_signed_terms(&terms_buf, a, b_sc, r);
                    out.full_relations += 1;
                    trial_sr_ns += t_step.elapsed().as_nanos() as u64;

                    let t_la = Instant::now();
                    let solved = match mode {
                        IcMode::PlainMitm => {
                            let s = plain_echelon.insert(rel, &mut out.la_counters);
                            if plain_echelon.rank() >= fb_b {
                                s
                            } else {
                                None
                            }
                        }
                        IcMode::TwoCoreLp1 => two_core.push_relation(rel, &mut out.la_counters),
                    };
                    out.la_wall_ns += t_la.elapsed().as_nanos() as u64;
                    if let Some(x) = solved {
                        out.sr_wall_ns += trial_sr_ns;
                        out.recovered_x = Some(x);
                        out.peak_rss_kb = peak_rss_kb();
                        return out;
                    }
                    found_full_in_trial = true;
                    break;
                }

                if mode == IcMode::TwoCoreLp1 {
                    out.sr_counters.table_ops += 1;
                    if let Some(&(lp_idx, lp_y)) = lp_table.get(&dx) {
                        let dy = mod_sub(
                            fp_mul_c(lam, mod_sub(rx, dx, p), p, &mut out.sr_counters),
                            ry,
                            p,
                        );
                        let positive = dy != lp_y;
                        terms_buf.clear();
                        push_entry_terms(u, -1, &mut terms_buf);
                        let partial = Relation::from_signed_terms(&terms_buf, a, b_sc, r);
                        out.lp1_partials += 1;
                        let maybe_merged = lp1_pool.insert_or_merge(
                            lp_idx,
                            partial,
                            positive,
                            &mut out.sr_counters,
                        );
                        trial_sr_ns += t_step.elapsed().as_nanos() as u64;

                        if let Some(merged) = maybe_merged {
                            out.lp1_merges += 1;
                            let t_la = Instant::now();
                            let solved = two_core.push_relation(merged, &mut out.la_counters);
                            out.la_wall_ns += t_la.elapsed().as_nanos() as u64;
                            if let Some(x) = solved {
                                out.sr_wall_ns += trial_sr_ns;
                                out.recovered_x = Some(x);
                                out.peak_rss_kb = peak_rss_kb();
                                return out;
                            }
                        }
                        continue;
                    }
                }
                trial_sr_ns += t_step.elapsed().as_nanos() as u64;
            }
            start = end;
        }
        out.sr_wall_ns += trial_sr_ns;
    }
    out.peak_rss_kb = peak_rss_kb();
    out
}
