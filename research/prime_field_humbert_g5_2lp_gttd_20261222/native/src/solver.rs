//! Exact `Z/rZ` linear algebra (dense sparse-row Gaussian elimination + Montgomery
//! scalar Lanczos), 1-LP `2`-core collision table, and GTTD 2-LP signed gain-graph
//! union-find with potentials and root anchors.

use crate::ec::{invr, mulr};
use crate::field::Rng;
use std::collections::HashMap;

#[inline(always)]
pub fn addr(a: u64, b: u64, r: u64) -> u64 {
    let s = a + b;
    if s >= r { s - r } else { s }
}

#[inline(always)]
pub fn subr(a: u64, b: u64, r: u64) -> u64 {
    if a >= b { a - b } else { a + r - b }
}

#[inline(always)]
pub fn negr(a: u64, r: u64) -> u64 {
    if a == 0 { 0 } else { r - a }
}

#[inline]
pub fn sign_to_r(s: i8, r: u64) -> u64 {
    if s >= 0 { 1 } else { r - 1 }
}

pub fn merge_row(mut row: Vec<(usize, u64)>, r: u64) -> Vec<(usize, u64)> {
    row.sort_unstable_by_key(|e| e.0);
    let mut out: Vec<(usize, u64)> = Vec::with_capacity(row.len());
    for (c, v) in row {
        let vm = v % r;
        if vm == 0 {
            continue;
        }
        match out.last_mut() {
            Some(last) if last.0 == c => {
                last.1 = addr(last.1, vm, r);
            }
            _ => out.push((c, vm)),
        }
    }
    out.retain(|e| e.1 != 0);
    out
}

/// Computes `fa * a + fb * b (mod r)` on sorted sparse vectors, advancing `ops`.
pub fn combine_rows(
    a: &[(usize, u64)],
    fa: u64,
    b: &[(usize, u64)],
    fb: u64,
    r: u64,
    ops: &mut u64,
) -> Vec<(usize, u64)> {
    let mut i = 0;
    let mut j = 0;
    let mut out = Vec::with_capacity(a.len() + b.len());
    while i < a.len() || j < b.len() {
        let (c, v) = if j >= b.len() || (i < a.len() && a[i].0 < b[j].0) {
            *ops += 1;
            let e = (a[i].0, mulr(a[i].1, fa, r));
            i += 1;
            e
        } else if i >= a.len() || b[j].0 < a[i].0 {
            *ops += 1;
            let e = (b[j].0, mulr(b[j].1, fb, r));
            j += 1;
            e
        } else {
            *ops += 2;
            let e = (a[i].0, addr(mulr(a[i].1, fa, r), mulr(b[j].1, fb, r), r));
            i += 1;
            j += 1;
            e
        };
        if v != 0 {
            out.push((c, v));
        }
    }
    out
}

pub fn scale_row(a: &[(usize, u64)], s: i8, r: u64) -> Vec<(usize, u64)> {
    if s >= 0 {
        a.to_vec()
    } else {
        a.iter().map(|&(k, v)| (k, negr(v, r))).collect()
    }
}

/// 1-LP partial-relation collision table with `2`-core leaf statistics and back-substitution.
pub struct OneLp2Core {
    pub r: u64,
    /// Maps large-prime key `k` -> `(coef_k, full_big_row)` where `coef_k * Y_k + fb == 0`.
    partials: HashMap<usize, (u64, Vec<(usize, u64)>)>,
    hits: HashMap<usize, usize>,
    pub collisions: u64,
}

impl OneLp2Core {
    pub fn new(r: u64) -> Self {
        Self {
            r,
            partials: HashMap::new(),
            hits: HashMap::new(),
            collisions: 0,
        }
    }

    pub fn insert_or_collide(
        &mut self,
        lp_key: usize,
        lp_coef: u64,
        full_big: &[(usize, u64)],
        ops: &mut u64,
    ) -> Option<Vec<(usize, u64)>> {
        *self.hits.entry(lp_key).or_insert(0) += 1;
        let r = self.r;
        if let Some((prev_coef, prev_row)) = self.partials.get(&lp_key) {
            self.collisions += 1;
            // full_big * prev_coef - prev_row * lp_coef cancels lp_key
            let comb = combine_rows(full_big, *prev_coef, prev_row, negr(lp_coef, r), r, ops);
            debug_assert!(comb.iter().all(|&(k, _)| k != lp_key));
            return if comb.is_empty() { None } else { Some(comb) };
        }
        self.partials.insert(lp_key, (lp_coef, full_big.to_vec()));
        None
    }

    pub fn vertices_seen(&self) -> usize {
        self.partials.len()
    }

    pub fn leaves_pruned(&self) -> usize {
        self.hits.values().filter(|&&c| c <= 1).count()
    }

    /// 1-step back-substitution of all stored 1-LP pivots once `B`-logs are known.
    pub fn backsub_known(
        &self,
        yv: &mut [Option<u64>],
        eval_fb: &dyn Fn(usize, &[Option<u64>]) -> u64,
        ops: &mut u64,
    ) {
        let r = self.r;
        for (&k, (coef, row)) in &self.partials {
            if yv[k].is_some() {
                continue;
            }
            let mut acc = 0u64;
            for &(col, val) in row {
                if col != k {
                    *ops += 1;
                    acc = addr(acc, mulr(val, eval_fb(col, yv), r), r);
                }
            }
            *ops += 31;
            yv[k] = Some(mulr(negr(acc, r), invr(*coef, r), r));
        }
    }
}

/// GTTD 2-LP signed gain-graph union-find on `L` with sparse `B`-potentials and root anchors.
///
/// Tree invariant: for every `u`,
///   `Y_u == mult[u] * Y_{parent[u]} + pot[u] (mod r)`
/// where `mult[u] in {+1, -1}` and `pot[u]` is supported on `B union {c, D_inf}`.
/// Anchor invariant: if `anchor[root] == Some(anc)`, then `Y_root == anc (mod r)`.
pub struct SignedGainGraph2Lp {
    pub r: u64,
    key_to_id: HashMap<usize, usize>,
    id_to_key: Vec<usize>,
    parent: Vec<usize>,
    mult: Vec<i8>,
    pot: Vec<Vec<(usize, u64)>>,
    anchor: Vec<Option<Vec<(usize, u64)>>>,
    degree: Vec<usize>,
    pub edges_1lp: u64,
    pub edges_2lp: u64,
    /// Pure balanced cycles inside `L` (`ru == rv` and `c1 + c2 == 0`, cancelling `Y_ru` over `Z`).
    pub balanced_cycles: u64,
    /// Odd-gain cycles inside `L` (`ru == rv` and `c1 == c2`, pinning `2 * Y_ru`).
    pub odd_cycles: u64,
    /// Total full relations emitted by `2LP` edges (pure balanced + odd-anchor + 2-anchor bridges).
    pub closed_2lp_cycles: u64,
    /// Full relations emitted by `1LP` edges colliding with an existing tree anchor.
    pub closed_1lp_anchors: u64,
}

impl SignedGainGraph2Lp {
    pub fn new(r: u64) -> Self {
        Self {
            r,
            key_to_id: HashMap::new(),
            id_to_key: Vec::new(),
            parent: Vec::new(),
            mult: Vec::new(),
            pot: Vec::new(),
            anchor: Vec::new(),
            degree: Vec::new(),
            edges_1lp: 0,
            edges_2lp: 0,
            balanced_cycles: 0,
            odd_cycles: 0,
            closed_2lp_cycles: 0,
            closed_1lp_anchors: 0,
        }
    }

    pub fn vertices_seen(&self) -> usize {
        self.id_to_key.len()
    }

    pub fn leaves_pruned(&self) -> usize {
        self.degree.iter().filter(|&&d| d <= 1).count()
    }

    fn get_or_insert(&mut self, key: usize) -> usize {
        if let Some(&id) = self.key_to_id.get(&key) {
            return id;
        }
        let id = self.parent.len();
        self.key_to_id.insert(key, id);
        self.id_to_key.push(key);
        self.parent.push(id);
        self.mult.push(1);
        self.pot.push(Vec::new());
        self.anchor.push(None);
        self.degree.push(0);
        id
    }

    /// Path-compressing find: returns `(root, m, pot)` such that `Y_u = m * Y_root + pot`.
    fn find(&mut self, u: usize, ops: &mut u64) -> (usize, i8, Vec<(usize, u64)>) {
        if self.parent[u] == u {
            return (u, 1, Vec::new());
        }
        let p = self.parent[u];
        let (root, mp, potp) = self.find(p, ops);
        let mu = self.mult[u];
        let new_m = mu * mp;
        let new_pot = combine_rows(
            &self.pot[u],
            1,
            &potp,
            sign_to_r(mu, self.r),
            self.r,
            ops,
        );
        self.parent[u] = root;
        self.mult[u] = new_m;
        self.pot[u] = new_pot.clone();
        (root, new_m, new_pot)
    }

    /// Process a 1-LP relation `s1 * Y_{k1} + fb_part == 0 (mod r)` (`s1 in {+1, -1}`).
    pub fn add_1lp(
        &mut self,
        k1: usize,
        s1: i8,
        fb_part: &[(usize, u64)],
        ops: &mut u64,
    ) -> Option<Vec<(usize, u64)>> {
        let u = self.get_or_insert(k1);
        self.edges_1lp += 1;
        self.degree[u] += 1;
        let r = self.r;

        let (ru, mu, potu) = self.find(u, ops);
        let c1 = s1 * mu;
        // c1 * Y_ru + (s1 * potu + fb_part) = 0 => Y_ru = -c1 * (s1 * potu + fb_part)
        let rhs = combine_rows(&potu, sign_to_r(s1, r), fb_part, 1, r, ops);
        let cand_anchor = scale_row(&rhs, -c1, r);

        if let Some(prev_anc) = &self.anchor[ru] {
            self.closed_1lp_anchors += 1;
            let diff = combine_rows(&cand_anchor, 1, prev_anc, r - 1, r, ops);
            return if diff.is_empty() { None } else { Some(diff) };
        }
        self.anchor[ru] = Some(cand_anchor);
        None
    }

    /// Process a 2-LP relation `s1 * Y_{k1} + s2 * Y_{k2} + fb_part == 0 (mod r)` (`s1, s2 in {+1, -1}`).
    pub fn add_2lp(
        &mut self,
        ep1: (usize, i8),
        ep2: (usize, i8),
        fb_part: &[(usize, u64)],
        ops: &mut u64,
    ) -> Option<Vec<(usize, u64)>> {
        let (k1, s1) = ep1;
        let (k2, s2) = ep2;
        let u = self.get_or_insert(k1);
        let v = self.get_or_insert(k2);
        self.edges_2lp += 1;
        self.degree[u] += 1;
        self.degree[v] += 1;
        let r = self.r;

        let (ru, mu, potu) = self.find(u, ops);
        let (rv, mv, potv) = self.find(v, ops);
        let c1 = s1 * mu;
        let c2 = s2 * mv;

        let uv_pot = combine_rows(&potu, sign_to_r(s1, r), &potv, sign_to_r(s2, r), r, ops);
        let fb_tot = combine_rows(&uv_pot, 1, fb_part, 1, r, ops);

        if ru == rv {
            if c1 + c2 == 0 {
                // Pure balanced 2LP cycle: Y_ru cancels identically over Z!
                self.balanced_cycles += 1;
                self.closed_2lp_cycles += 1;
                return if fb_tot.is_empty() {
                    None
                } else {
                    Some(fb_tot)
                };
            }
            // Odd-gain cycle: 2 * c1 * Y_ru + fb_tot == 0 (mod r)
            self.odd_cycles += 1;
            let inv2 = r.div_ceil(2);
            let factor = if c1 == 1 { negr(inv2, r) } else { inv2 };
            let cand_anchor = combine_rows(&fb_tot, factor, &[], 0, r, ops);
            if let Some(prev_anc) = &self.anchor[ru] {
                self.closed_2lp_cycles += 1;
                let diff = combine_rows(&cand_anchor, 1, prev_anc, r - 1, r, ops);
                return if diff.is_empty() { None } else { Some(diff) };
            }
            self.anchor[ru] = Some(cand_anchor);
            return None;
        }

        // Union ru -> rv: Y_ru = (-c1 * c2) * Y_rv + (-c1) * fb_tot
        let rel_m = -c1 * c2;
        let rel_pot = scale_row(&fb_tot, -c1, r);
        self.parent[ru] = rv;
        self.mult[ru] = rel_m;
        self.pot[ru] = rel_pot.clone();

        if let Some(anc_u) = self.anchor[ru].take() {
            // Y_rv = rel_m * (anc_u - rel_pot)
            let diff_u = combine_rows(&anc_u, 1, &rel_pot, r - 1, r, ops);
            let transported = scale_row(&diff_u, rel_m, r);
            if let Some(anc_v) = &self.anchor[rv] {
                self.closed_2lp_cycles += 1;
                let full_rel = combine_rows(&transported, 1, anc_v, r - 1, r, ops);
                return if full_rel.is_empty() {
                    None
                } else {
                    Some(full_rel)
                };
            }
            self.anchor[rv] = Some(transported);
        }
        None
    }

    /// 1-pass exact back-substitution of all anchored tree components after LA.
    pub fn backsub_known(
        &mut self,
        yv: &mut [Option<u64>],
        eval_fb: &dyn Fn(usize, &[Option<u64>]) -> u64,
        ops: &mut u64,
    ) {
        let r = self.r;
        let n = self.id_to_key.len();
        let mut root_val: Vec<Option<u64>> = vec![None; n];
        for (id, rv_slot) in root_val.iter_mut().enumerate() {
            if self.parent[id] == id {
                if let Some(anc) = &self.anchor[id] {
                    let mut acc = 0u64;
                    for &(col, val) in anc {
                        *ops += 1;
                        acc = addr(acc, mulr(val, eval_fb(col, yv), r), r);
                    }
                    *rv_slot = Some(acc);
                }
            }
        }
        for id in 0..n {
            let key = self.id_to_key[id];
            if yv[key].is_some() {
                continue;
            }
            let (ru, mu, potu) = self.find(id, ops);
            if let Some(rv) = root_val[ru] {
                let mut acc = if mu >= 0 { rv } else { negr(rv, r) };
                for &(col, val) in &potu {
                    *ops += 1;
                    acc = addr(acc, mulr(val, eval_fb(col, yv), r), r);
                }
                yv[key] = Some(acc);
            }
        }
    }
}

// ---- Z/rZ Kernel Solvers (Dense Sparse-Pivot Gaussian + Montgomery Scalar Lanczos) ----

pub struct LaSolve {
    pub kernel_dim: usize,
    pub x: Option<Vec<u64>>,
    pub rank: usize,
    pub mulmods: u64,
}

pub fn kernel_dense_mod_r(rows: &[Vec<(usize, u64)>], ncols: usize, r: u64) -> LaSolve {
    let mut m: Vec<Vec<u64>> = rows
        .iter()
        .map(|row| {
            let mut v = vec![0u64; ncols];
            for &(c, a) in row {
                v[c] = addr(v[c], a % r, r);
            }
            v
        })
        .collect();
    let mut mulmods = 0u64;
    let mut piv_col = Vec::with_capacity(ncols);
    let mut rk = 0;
    for c in 0..ncols {
        let Some(pr) = (rk..m.len()).find(|&i| m[i][c] != 0) else {
            continue;
        };
        m.swap(rk, pr);
        let inv = invr(m[rk][c], r);
        mulmods += 30;
        let nz: Vec<usize> = (c..ncols).filter(|&j| m[rk][j] != 0).collect();
        for &j in &nz {
            m[rk][j] = mulr(m[rk][j], inv, r);
        }
        mulmods += nz.len() as u64;
        let pivot_row: Vec<(usize, u64)> = nz.iter().map(|&j| (j, m[rk][j])).collect();
        for (i, row_i) in m.iter_mut().enumerate() {
            if i == rk || row_i[c] == 0 {
                continue;
            }
            let f = row_i[c];
            for &(j, pv) in &pivot_row {
                row_i[j] = subr(row_i[j], mulr(f, pv, r), r);
            }
            mulmods += pivot_row.len() as u64;
        }
        piv_col.push(c);
        rk += 1;
        if rk == m.len() {
            break;
        }
    }
    let free: Vec<usize> = (0..ncols).filter(|c| !piv_col.contains(c)).collect();
    let kernel_dim = free.len();
    let x = if kernel_dim == 1 {
        let f = free[0];
        let mut v = vec![0u64; ncols];
        v[f] = 1;
        for (ri, &pc) in piv_col.iter().enumerate() {
            v[pc] = negr(m[ri][f], r);
        }
        Some(v)
    } else {
        None
    };
    LaSolve {
        kernel_dim,
        x,
        rank: rk,
        mulmods,
    }
}

/// Montgomery arithmetic mod odd prime `3 <= r < 2^62` for fast sparse Lanczos.
#[derive(Clone, Copy, Debug)]
struct Mont {
    r: u64,
    ninv: u64,
    r1: u64,
    r2: u64,
}

impl Mont {
    fn new(r: u64) -> Self {
        assert!(r >= 3 && (r & 1) == 1 && r < (1u64 << 62));
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(r.wrapping_mul(inv)));
        }
        debug_assert_eq!(r.wrapping_mul(inv), 1);
        let r1 = ((1u128 << 64) % r as u128) as u64;
        Self {
            r,
            ninv: inv.wrapping_neg(),
            r1,
            r2: mulr(r1, r1, r),
        }
    }

    #[inline(always)]
    fn redc(&self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.ninv);
        let u = ((t + m as u128 * self.r as u128) >> 64) as u64;
        u.min(u.wrapping_sub(self.r))
    }

    #[inline(always)]
    fn fold(&self, t: u128) -> u64 {
        let mut hi = (t >> 64) as u64;
        hi = hi.min(hi.wrapping_sub(2 * self.r));
        hi = hi.min(hi.wrapping_sub(self.r));
        self.redc(((hi as u128) << 64) | (t as u64) as u128)
    }

    #[inline]
    fn to_mont(self, a: u64) -> u64 {
        mulr(a % self.r, self.r1, self.r)
    }

    #[inline(always)]
    fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        s.min(s.wrapping_sub(self.r))
    }

    #[inline(always)]
    fn sub(&self, a: u64, b: u64) -> u64 {
        let d = a.wrapping_sub(b);
        d.min(d.wrapping_add(self.r))
    }

    #[inline(always)]
    fn row_dot<G: Fn(usize) -> u64>(&self, row: &[(usize, u64)], x: G) -> u64 {
        let mut s = 0u64;
        for ch in row.chunks(16) {
            let mut t = 0u128;
            for &(c, a) in ch {
                t += a as u128 * x(c) as u128;
            }
            s = self.add(s, self.fold(t));
        }
        s
    }

    fn dot(&self, a: &[u64], b: &[u64]) -> u64 {
        let mut s = 0u64;
        for (ca, cb) in a.chunks(16).zip(b.chunks(16)) {
            let mut t = 0u128;
            for (&x, &y) in ca.iter().zip(cb) {
                t += x as u128 * y as u128;
            }
            s = self.add(s, self.fold(t));
        }
        self.redc(s as u128 * self.r2 as u128)
    }

    #[inline]
    fn shoup(&self, k: u64) -> (u64, u64) {
        let k = k % self.r;
        (k, (((k as u128) << 64) / self.r as u128) as u64)
    }

    #[inline(always)]
    fn smul_lazy(&self, kk: (u64, u64), w: u64) -> u64 {
        let q = ((kk.1 as u128 * w as u128) >> 64) as u64;
        kk.0.wrapping_mul(w).wrapping_sub(q.wrapping_mul(self.r))
    }

    #[inline(always)]
    fn smul(&self, kk: (u64, u64), w: u64) -> u64 {
        let p = self.smul_lazy(kk, w);
        p.min(p.wrapping_sub(self.r))
    }
}

fn to_csc(mp: &[Vec<(usize, u64)>], ncols: usize) -> (Vec<usize>, Vec<(usize, u64)>) {
    let mut col_ptr = vec![0usize; ncols + 1];
    for row in mp {
        for &(c, _) in row {
            col_ptr[c + 1] += 1;
        }
    }
    for c in 0..ncols {
        col_ptr[c + 1] += col_ptr[c];
    }
    let mut fill = col_ptr.clone();
    let mut col_ent = vec![(0usize, 0u64); col_ptr[ncols]];
    for (i, row) in mp.iter().enumerate() {
        for &(c, a) in row {
            col_ent[fill[c]] = (i, a);
            fill[c] += 1;
        }
    }
    (col_ptr, col_ent)
}

pub fn kernel_lanczos_one(
    rows_in: &[Vec<(usize, u64)>],
    ncols: usize,
    r: u64,
    seed: u64,
) -> LaSolve {
    let fm = Mont::new(r);
    let mut rng = Rng(seed);
    let mut cnt = 0u64;

    let dscale: Vec<u64> = (0..ncols).map(|_| 1 + rng.below(r - 1)).collect();
    let scaled: Vec<Vec<(usize, u64)>> = rows_in
        .iter()
        .map(|row| row.iter().map(|&(c, a)| (c, mulr(a, dscale[c], r))).collect())
        .collect();
    cnt += scaled.iter().map(|x| x.len() as u64).sum::<u64>();

    for fixed in (0..ncols).rev().take(4) {
        let mut mp: Vec<Vec<(usize, u64)>> = Vec::with_capacity(scaled.len());
        let mut y = vec![0u64; scaled.len()];
        for (i, row) in scaled.iter().enumerate() {
            let mut nr = Vec::with_capacity(row.len());
            for &(c, a) in row {
                if c == fixed {
                    y[i] = negr(a % r, r);
                } else {
                    nr.push((if c > fixed { c - 1 } else { c }, a));
                }
            }
            mp.push(nr);
        }
        let n = ncols - 1;
        // Sample random initial guess y0 so any nontrivial ker(M') component is exposed
        let y0: Vec<u64> = (0..n).map(|_| rng.below(r)).collect();
        for (i, row) in mp.iter().enumerate() {
            let mut m_y0 = 0u64;
            for &(c, a) in row {
                m_y0 = addr(m_y0, mulr(a, y0[c], r), r);
            }
            cnt += row.len() as u64;
            y[i] = subr(y[i], m_y0, r);
        }
        let mut b = vec![0u64; n];
        for (row, &yi) in mp.iter().zip(&y) {
            if yi == 0 {
                continue;
            }
            for &(c, a) in row {
                b[c] = addr(b[c], mulr(a, yi, r), r);
            }
            cnt += row.len() as u64;
        }
        let rm: Vec<Vec<(usize, u64)>> = mp
            .iter()
            .map(|row| row.iter().map(|&(c, a)| (c, fm.to_mont(a))).collect())
            .collect();
        let csc = to_csc(&rm, n);

        let mut x = y0;
        let mut w = b.clone();
        let mut w_prev = vec![0u64; n];
        let mut v_prev = vec![0u64; n];
        let mut d_prev = 0u64;
        let mut ok_run = false;

        for _ in 0..(n + 10) {
            if w.iter().all(|&e| e == 0) {
                ok_run = true;
                break;
            }
            let mv: Vec<u64> = rm
                .iter()
                .map(|row| {
                    cnt += row.len() as u64;
                    fm.row_dot(row, |c| w[c])
                })
                .collect();
            let (cp, ce) = &csc;
            let mut nzc = 0u64;
            let v: Vec<u64> = (0..n)
                .map(|c| {
                    let col = &ce[cp[c]..cp[c + 1]];
                    nzc += col.iter().filter(|&&(i, _)| mv[i] != 0).count() as u64;
                    fm.row_dot(col, |i| mv[i])
                })
                .collect();
            cnt += nzc;

            cnt += n as u64;
            let d = fm.dot(&w, &v);
            if d == 0 {
                break;
            }
            let dinv = invr(d, r);
            cnt += 30 + 2 * n as u64 + 2;
            let s = mulr(fm.dot(&w, &b), dinv, r);
            let a = mulr(fm.dot(&v, &v), dinv, r);
            let c = if d_prev == 0 {
                0
            } else {
                cnt += n as u64 + 31;
                mulr(fm.dot(&v, &v_prev), invr(d_prev, r), r)
            };
            let (ss, aa, cc) = (fm.shoup(s), fm.shoup(a), fm.shoup(c));
            let mut w_next = vec![0u64; n];
            for i in 0..n {
                x[i] = fm.add(x[i], fm.smul(ss, w[i]));
                let mut t = fm.smul_lazy(aa, w[i]) + fm.smul_lazy(cc, w_prev[i]);
                t = t.min(t.wrapping_sub(2 * r));
                t = t.min(t.wrapping_sub(r));
                w_next[i] = fm.sub(v[i], t);
            }
            cnt += 3 * n as u64;
            w_prev = std::mem::replace(&mut w, w_next);
            v_prev = v;
            d_prev = d;
        }
        if !ok_run {
            continue;
        }
        let mut full = vec![0u64; ncols];
        for c in 0..ncols {
            full[c] = if c == fixed {
                1
            } else {
                x[if c > fixed { c - 1 } else { c }]
            };
            full[c] = mulr(full[c], dscale[c], r);
        }
        cnt += ncols as u64 + rows_in.iter().map(|x| x.len() as u64).sum::<u64>();
        let ok = rows_in.iter().all(|row| {
            row.iter()
                .fold(0u64, |acc, &(c, a)| addr(acc, mulr(a, full[c], r), r))
                == 0
        });
        if ok {
            return LaSolve {
                kernel_dim: 1,
                x: Some(full),
                rank: n,
                mulmods: cnt,
            };
        }
    }
    LaSolve {
        kernel_dim: 0,
        x: None,
        rank: 0,
        mulmods: cnt,
    }
}

/// Verified `O(ncols^2)` sparse kernel solver: uses `kernel_dense_mod_r` for `ncols <= 80`,
/// and two independent Montgomery-Lanczos solves compared projectively for `ncols > 80`
/// (with dense fallback only on rare Lanczos breakdown), guaranteeing `kernel_dim == 1`.
pub fn solve_kernel_mod_r(
    rows: &[Vec<(usize, u64)>],
    ncols: usize,
    inf_col: usize,
    r: u64,
    seed: u64,
) -> LaSolve {
    let mut used = vec![false; ncols];
    for row in rows {
        for &(c, _) in row {
            used[c] = true;
        }
    }
    let empty = used.iter().filter(|u| !**u).count();
    if empty > 0 {
        return LaSolve {
            kernel_dim: 1 + empty,
            x: None,
            rank: ncols - empty,
            mulmods: 0,
        };
    }

    if ncols <= 80 || r < 10_000 {
        return kernel_dense_mod_r(rows, ncols, r);
    }

    let a = kernel_lanczos_one(rows, ncols, r, seed ^ 0xA5A5_1234);
    let b = kernel_lanczos_one(rows, ncols, r, seed ^ 0x5A5A_9876);
    let mut total_muls = a.mulmods + b.mulmods;
    if let (Some(xa), Some(xb)) = (&a.x, &b.x) {
        if xa[inf_col] != 0 && xb[inf_col] != 0 {
            let ia = invr(xa[inf_col], r);
            let ib = invr(xb[inf_col], r);
            total_muls += 60 + 2 * ncols as u64;
            let same = xa
                .iter()
                .zip(xb)
                .all(|(&u, &v)| mulr(u, ia, r) == mulr(v, ib, r));
            return LaSolve {
                kernel_dim: if same { 1 } else { 2 },
                x: if same { a.x } else { None },
                rank: if same { ncols - 1 } else { ncols - 2 },
                mulmods: total_muls,
            };
        }
    }
    // Rare Lanczos breakdown fallback
    let d = kernel_dense_mod_r(rows, ncols, r);
    LaSolve {
        kernel_dim: d.kernel_dim,
        x: d.x,
        rank: d.rank,
        mulmods: total_muls + d.mulmods,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signed_gain_graph_2lp_preserves_planted_solution_and_closes_cycles() {
        let r = 1_000_003u64;
        let mut rng = Rng(0x2468_ACE0);
        // Columns 0..6 are B, 6..26 are L
        let y_true: Vec<u64> = (0..26).map(|_| 1 + rng.below(r - 1)).collect();
        let mut g2 = SignedGainGraph2Lp::new(r);
        let mut ops = 0u64;
        let mut emitted = Vec::new();

        for step in 0..80 {
            let lp1 = 6 + (rng.below(20) as usize);
            let s1: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
            if step % 5 == 0 {
                // 1LP relation: s1 * Y_{lp1} + fb == 0
                let b0 = (rng.below(5) as usize) + 1;
                let c0 = 1 + rng.below(r - 1);
                let sum = addr(
                    mulr(sign_to_r(s1, r), y_true[lp1], r),
                    mulr(c0, y_true[b0], r),
                    r,
                );
                let fix0 = mulr(negr(sum, r), invr(y_true[0], r), r);
                let fb = merge_row(vec![(0, fix0), (b0, c0)], r);
                if let Some(rel) = g2.add_1lp(lp1, s1, &fb, &mut ops) {
                    emitted.push(rel);
                }
            } else {
                let mut lp2 = 6 + (rng.below(20) as usize);
                while lp2 == lp1 {
                    lp2 = 6 + (rng.below(20) as usize);
                }
                let s2: i8 = if rng.next_u64() & 1 == 0 { 1 } else { -1 };
                let b0 = (rng.below(5) as usize) + 1;
                let c0 = 1 + rng.below(r - 1);
                let sum_lp = addr(
                    mulr(sign_to_r(s1, r), y_true[lp1], r),
                    mulr(sign_to_r(s2, r), y_true[lp2], r),
                    r,
                );
                let sum = addr(sum_lp, mulr(c0, y_true[b0], r), r);
                let fix0 = mulr(negr(sum, r), invr(y_true[0], r), r);
                let fb = merge_row(vec![(0, fix0), (b0, c0)], r);
                if let Some(rel) = g2.add_2lp((lp1, s1), (lp2, s2), &fb, &mut ops) {
                    emitted.push(rel);
                }
            }
        }

        assert!(
            g2.balanced_cycles > 0,
            "expected > 0 pure balanced 2LP cycles"
        );
        assert!(emitted.len() >= 40, "expected >= 40 emitted B-relations");
        for rel in &emitted {
            let mut acc = 0u64;
            for &(col, val) in rel {
                assert!(col < 6, "emitted relation must only reference B columns");
                acc = addr(acc, mulr(val, y_true[col], r), r);
            }
            assert_eq!(acc, 0, "emitted relation violated planted solution");
        }

        let mut yv: Vec<Option<u64>> = vec![None; 26];
        for i in 0..6 {
            yv[i] = Some(y_true[i]);
        }
        g2.backsub_known(&mut yv, &|col, arr| arr[col].unwrap(), &mut ops);
        let resolved = (6..26).filter(|&k| yv[k].is_some()).count();
        assert!(resolved >= 15, "expected most L vertices back-substituted");
        for k in 6..26 {
            if let Some(val) = yv[k] {
                assert_eq!(val, y_true[k], "back-substituted Y_{k} mismatch");
            }
        }
    }
}
