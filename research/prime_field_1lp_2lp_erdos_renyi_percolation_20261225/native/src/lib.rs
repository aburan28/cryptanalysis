#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet, VecDeque};
use std::time::Instant;

// ---------------------------------------------------------------------------
// Deterministic SplitMix64 PRNG
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Exact Modular Arithmetic & Primality / Factoring (u64 / u128)
// ---------------------------------------------------------------------------

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    let a = a % m;
    let b = b % m;
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, a as i128);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn primes_up_to(bound: u64) -> Vec<u64> {
    if bound < 2 {
        return Vec::new();
    }
    let n = bound as usize;
    let mut is_p = vec![true; n + 1];
    is_p[0] = false;
    is_p[1] = false;
    let mut i = 2usize;
    while i * i <= n {
        if is_p[i] {
            let mut j = i * i;
            while j <= n {
                is_p[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (2..=n).filter(|&k| is_p[k]).map(|k| k as u64).collect()
}

pub fn factor_semiprime_u64(n: u64) -> Option<(u64, u64)> {
    if n < 4 || is_prime_u64(n) {
        return None;
    }
    if n.is_multiple_of(2) {
        let q = n / 2;
        return if is_prime_u64(q) { Some((2, q)) } else { None };
    }
    let mut c = 1u64;
    while c < 64 {
        let mut x = 2u64;
        let mut y = 2u64;
        let mut d = 1u64;
        while d == 1 {
            x = add_mod(mul_mod(x, x, n), c, n);
            y = add_mod(mul_mod(y, y, n), c, n);
            y = add_mod(mul_mod(y, y, n), c, n);
            let diff = x.abs_diff(y);
            d = gcd_u64(diff, n);
        }
        if d > 1 && d < n {
            let a = d;
            let b = n / d;
            if is_prime_u64(a) && is_prime_u64(b) {
                return Some(if a <= b { (a, b) } else { (b, a) });
            }
            return None;
        }
        c += 1;
    }
    None
}

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow_mod(n, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r.min(p - r))
}

// ---------------------------------------------------------------------------
// Sparse Wiedemann Right-Nullspace Solver over F_ell (mod prime ell)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SparseRow {
    pub entries: Vec<(usize, u64)>,
}

impl SparseRow {
    pub fn canonicalize(&mut self, modulus: u64) {
        self.entries.sort_by_key(|&(c, _)| c);
        let mut out: Vec<(usize, u64)> = Vec::with_capacity(self.entries.len());
        for &(c, v) in &self.entries {
            let v = v % modulus;
            if let Some(last) = out.last_mut() {
                if last.0 == c {
                    last.1 = add_mod(last.1, v, modulus);
                    continue;
                }
            }
            out.push((c, v));
        }
        out.retain(|&(_, v)| v != 0);
        self.entries = out;
    }
}

fn berlekamp_massey_mod(seq: &[u64], modulus: u64) -> (Vec<u64>, u64) {
    let mut c = vec![1u64];
    let mut b = vec![1u64];
    let mut l = 0usize;
    let mut m = 1usize;
    let mut b_disc = 1u64;
    let mut ops = 0u64;

    for n in 0..seq.len() {
        let mut d = seq[n] % modulus;
        for i in 1..=l {
            if i < c.len() {
                d = add_mod(d, mul_mod(c[i], seq[n - i], modulus), modulus);
                ops += 1;
            }
        }
        if d == 0 {
            m += 1;
        } else {
            let t = c.clone();
            let inv_b = inv_mod(b_disc, modulus).unwrap_or(1);
            let coef = mul_mod(d, inv_b, modulus);
            if c.len() < b.len() + m {
                c.resize(b.len() + m, 0);
            }
            for i in 0..b.len() {
                let term = mul_mod(coef, b[i], modulus);
                c[i + m] = sub_mod(c[i + m], term, modulus);
                ops += 1;
            }
            if 2 * l <= n {
                l = n + 1 - l;
                b = t;
                b_disc = d;
                m = 1;
            } else {
                m += 1;
            }
        }
    }
    // Reverse to monic characteristic/minimal polynomial f(X) = sum_{i=0}^l f[i] X^i
    let mut f = vec![0u64; l + 1];
    for i in 0..=l {
        f[l - i] = if i < c.len() { c[i] } else { 0 };
    }
    (f, ops)
}

fn apply_sym_matvec(
    rows: &[SparseRow],
    weights: &[u64],
    v: &[u64],
    modulus: u64,
    out: &mut [u64],
) -> u64 {
    for x in out.iter_mut() {
        *x = 0;
    }
    let mut ops = 0u64;
    for (row, &w) in rows.iter().zip(weights.iter()) {
        let mut acc = 0u64;
        for &(col, val) in &row.entries {
            acc = add_mod(acc, mul_mod(val, v[col], modulus), modulus);
            ops += 1;
        }
        if acc != 0 {
            let wacc = mul_mod(w, acc, modulus);
            for &(col, val) in &row.entries {
                out[col] = add_mod(out[col], mul_mod(val, wacc, modulus), modulus);
                ops += 1;
            }
        }
    }
    ops
}

fn check_nullspace(rows: &[SparseRow], z: &[u64], modulus: u64) -> bool {
    for row in rows {
        let mut acc = 0u64;
        for &(col, val) in &row.entries {
            acc = add_mod(acc, mul_mod(val, z[col], modulus), modulus);
        }
        if acc != 0 {
            return false;
        }
    }
    true
}

/// Sparse Wiedemann solver over F_modulus finding a right-nullspace vector z with A*z = 0
/// and z[anchor_col] != 0. Returns (z, total_ops).
pub fn wiedemann_nullspace_mod(
    rows: &[SparseRow],
    num_cols: usize,
    anchor_col: usize,
    modulus: u64,
    rng: &mut SplitMix64,
) -> Option<(Vec<u64>, u64)> {
    if num_cols == 0 || rows.is_empty() {
        return None;
    }
    let mut total_ops = 0u64;
    for _attempt in 0..16 {
        let weights: Vec<u64> = (0..rows.len())
            .map(|_| 1 + rng.next_range(modulus - 1))
            .collect();
        let u: Vec<u64> = (0..num_cols)
            .map(|_| rng.next_range(modulus))
            .collect();
        let v0: Vec<u64> = (0..num_cols)
            .map(|_| 1 + rng.next_range(modulus - 1))
            .collect();

        let seq_len = 2 * num_cols + 2;
        let mut seq = Vec::with_capacity(seq_len);
        let mut cur = v0.clone();
        let mut nxt = vec![0u64; num_cols];
        for _ in 0..seq_len {
            let mut dot = 0u64;
            for i in 0..num_cols {
                dot = add_mod(dot, mul_mod(u[i], cur[i], modulus), modulus);
            }
            total_ops += num_cols as u64;
            seq.push(dot);
            total_ops += apply_sym_matvec(rows, &weights, &cur, modulus, &mut nxt);
            std::mem::swap(&mut cur, &mut nxt);
        }

        let (min_poly, bm_ops) = berlekamp_massey_mod(&seq, modulus);
        total_ops += bm_ops;
        if min_poly.len() < 2 || min_poly[0] != 0 {
            continue;
        }
        // Factor out all powers of X: min_poly(X) = X^tz * g(X) with g(0) != 0
        let mut tz = 0usize;
        while tz < min_poly.len() && min_poly[tz] == 0 {
            tz += 1;
        }
        if tz == 0 || tz >= min_poly.len() {
            continue;
        }
        let g = &min_poly[tz..];
        // Evaluate z = g(M) v0
        let mut z = vec![0u64; num_cols];
        let mut cur = v0;
        let mut nxt = vec![0u64; num_cols];
        for &coeff in g {
            if coeff != 0 {
                for i in 0..num_cols {
                    z[i] = add_mod(z[i], mul_mod(coeff, cur[i], modulus), modulus);
                }
                total_ops += num_cols as u64;
            }
            total_ops += apply_sym_matvec(rows, &weights, &cur, modulus, &mut nxt);
            std::mem::swap(&mut cur, &mut nxt);
        }
        // Multiply by M up to tz-1 times if needed to hit ker(M)
        for _ in 0..tz {
            if z[anchor_col] != 0 && check_nullspace(rows, &z, modulus) {
                return Some((z, total_ops));
            }
            total_ops += apply_sym_matvec(rows, &weights, &z, modulus, &mut nxt);
            if nxt.iter().all(|&x| x == 0) {
                break;
            }
            z.copy_from_slice(&nxt);
        }
        if z[anchor_col] != 0 && check_nullspace(rows, &z, modulus) {
            return Some((z, total_ops));
        }
    }
    None
}

// ---------------------------------------------------------------------------
// Union-Find & Exact Graph Cycle-Rank / 2-Core Utilities
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct UnionFind {
    parent: Vec<usize>,
    size: Vec<usize>,
    pub components: usize,
    pub max_size: usize,
}

impl UnionFind {
    pub fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
            size: vec![1; n],
            components: n,
            max_size: usize::from(n > 0),
        }
    }

    pub fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }

    /// Returns true if u and v were in different components (tree edge), false if cycle edge.
    pub fn union(&mut self, u: usize, v: usize) -> bool {
        let mut ru = self.find(u);
        let mut rv = self.find(v);
        if ru == rv {
            return false;
        }
        if self.size[ru] < self.size[rv] {
            std::mem::swap(&mut ru, &mut rv);
        }
        self.parent[rv] = ru;
        self.size[ru] += self.size[rv];
        if self.size[ru] > self.max_size {
            self.max_size = self.size[ru];
        }
        self.components -= 1;
        true
    }
}

#[derive(Clone, Debug)]
pub struct TwoCoreStats {
    pub core_vertices: usize,
    pub core_edges: usize,
    pub core_components: usize,
    pub core_beta1: usize,
}

pub fn compute_two_core(num_vertices: usize, edges: &[(usize, usize)]) -> TwoCoreStats {
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); num_vertices];
    let mut deg = vec![0usize; num_vertices];
    for (eid, &(u, v)) in edges.iter().enumerate() {
        if u == v {
            adj[u].push((v, eid));
            deg[u] += 2;
        } else {
            adj[u].push((v, eid));
            adj[v].push((u, eid));
            deg[u] += 1;
            deg[v] += 1;
        }
    }
    let mut active_v = vec![true; num_vertices];
    let mut active_e = vec![true; edges.len()];
    let mut q = VecDeque::new();
    for (v, &d) in deg.iter().enumerate() {
        if d <= 1 {
            q.push_back(v);
        }
    }
    while let Some(v) = q.pop_front() {
        if !active_v[v] {
            continue;
        }
        active_v[v] = false;
        for &(nbr, eid) in &adj[v] {
            if active_e[eid] {
                active_e[eid] = false;
                if active_v[nbr] {
                    deg[nbr] = deg[nbr].saturating_sub(1);
                    if deg[nbr] <= 1 {
                        q.push_back(nbr);
                    }
                }
            }
        }
    }
    let mut id_map = vec![usize::MAX; num_vertices];
    let mut core_v = 0usize;
    for v in 0..num_vertices {
        if active_v[v] {
            id_map[v] = core_v;
            core_v += 1;
        }
    }
    let mut uf = UnionFind::new(core_v);
    let mut core_e = 0usize;
    for (eid, &(u, v)) in edges.iter().enumerate() {
        if active_e[eid] && active_v[u] && active_v[v] {
            core_e += 1;
            uf.union(id_map[u], id_map[v]);
        }
    }
    let core_cc = uf.components;
    let core_beta1 = core_e + core_cc - core_v;
    TwoCoreStats {
        core_vertices: core_v,
        core_edges: core_e,
        core_components: core_cc,
        core_beta1,
    }
}

// ---------------------------------------------------------------------------
// Panel 1A: Exact Erdos-Renyi G(V, E) Giant-Component & Cycle-Birth Control
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct ErCellRow {
    pub v: usize,
    pub edge_ratio: f64,
    pub edges: usize,
    pub trials: usize,
    pub mean_lcc_frac: f64,
    pub mean_beta1: f64,
    pub mean_beta1_over_v: f64,
    pub mean_core_v_frac: f64,
    pub euler_verified: usize,
    pub two_core_invariant_verified: usize,
}

pub fn run_panel1a_er_percolation(
    vertex_counts: &[usize],
    edge_ratios: &[f64],
    trials_per_cell: usize,
    seed: u64,
) -> Vec<ErCellRow> {
    let mut rng = SplitMix64::new(seed);
    let mut rows = Vec::new();
    for &v in vertex_counts {
        for &r in edge_ratios {
            let e_target = (r * v as f64).round() as usize;
            let mut sum_lcc = 0.0;
            let mut sum_beta1 = 0.0;
            let mut sum_core_v = 0.0;
            let mut euler_ok = 0usize;
            let mut core_ok = 0usize;

            for _ in 0..trials_per_cell {
                let mut seen: HashSet<(usize, usize)> = HashSet::with_capacity(e_target * 2);
                let mut edges = Vec::with_capacity(e_target);
                let mut uf = UnionFind::new(v);
                let mut cycle_edges = 0usize;
                while edges.len() < e_target {
                    let a = rng.next_range(v as u64) as usize;
                    let b = rng.next_range(v as u64) as usize;
                    if a == b {
                        continue;
                    }
                    let pair = if a < b { (a, b) } else { (b, a) };
                    if seen.insert(pair) {
                        edges.push(pair);
                        if !uf.union(pair.0, pair.1) {
                            cycle_edges += 1;
                        }
                    }
                }
                // Independent BFS check for connected components & LCC
                let mut adj: Vec<Vec<usize>> = vec![Vec::new(); v];
                for &(a, b) in &edges {
                    adj[a].push(b);
                    adj[b].push(a);
                }
                let mut vis = vec![false; v];
                let mut cc_bfs = 0usize;
                let mut lcc_bfs = 0usize;
                let mut q = VecDeque::new();
                for start in 0..v {
                    if !vis[start] {
                        cc_bfs += 1;
                        vis[start] = true;
                        q.push_back(start);
                        let mut comp_sz = 0usize;
                        while let Some(u) = q.pop_front() {
                            comp_sz += 1;
                            for &w in &adj[u] {
                                if !vis[w] {
                                    vis[w] = true;
                                    q.push_back(w);
                                }
                            }
                        }
                        if comp_sz > lcc_bfs {
                            lcc_bfs = comp_sz;
                        }
                    }
                }
                let beta1_euler = e_target + cc_bfs - v;
                if cc_bfs == uf.components && lcc_bfs == uf.max_size && beta1_euler == cycle_edges {
                    euler_ok += 1;
                }
                let tc = compute_two_core(v, &edges);
                if tc.core_beta1 == beta1_euler {
                    core_ok += 1;
                }
                sum_lcc += lcc_bfs as f64 / v as f64;
                sum_beta1 += beta1_euler as f64;
                sum_core_v += tc.core_vertices as f64 / v as f64;
            }

            rows.push(ErCellRow {
                v,
                edge_ratio: r,
                edges: e_target,
                trials: trials_per_cell,
                mean_lcc_frac: sum_lcc / trials_per_cell as f64,
                mean_beta1: sum_beta1 / trials_per_cell as f64,
                mean_beta1_over_v: (sum_beta1 / trials_per_cell as f64) / v as f64,
                mean_core_v_frac: sum_core_v / trials_per_cell as f64,
                euler_verified: euler_ok,
                two_core_invariant_verified: core_ok,
            });
        }
    }
    rows
}

// ---------------------------------------------------------------------------
// Panel 1B: Live F_p^* 0LP vs 1LP vs 2LP Index Calculus + F_p^* Pollard Rho
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct FpStarInstance {
    pub bits: u32,
    pub p: u64,
    pub ell: u64,
    pub g_prim: u64,
    pub g_sub: u64,
    pub k_secret: u64,
    pub h_target: u64,
    pub fb_bound: u64,
}

pub fn generate_safe_prime(bits: u32, used: &HashSet<u64>, rng: &mut SplitMix64) -> (u64, u64) {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let mut p = lo + rng.next_range(span);
        p |= 1;
        // Safe prime p = 2*ell + 1 has p == 3 (mod 4) (for bits >= 4)
        p |= 2;
        if p < lo || used.contains(&p) {
            continue;
        }
        let ell = (p - 1) / 2;
        if is_prime_u64(ell) && is_prime_u64(p) {
            return (p, ell);
        }
    }
}

pub fn find_primitive_root_safe_prime(p: u64, ell: u64) -> u64 {
    for g in 2..p {
        if pow_mod(g, 2, p) != 1 && pow_mod(g, ell, p) != 1 {
            return g;
        }
    }
    unreachable!("every safe prime has a primitive root");
}

fn trial_divide_fb(mut x: u64, fb: &[u64]) -> (Vec<(usize, u64)>, u64) {
    let mut exps = Vec::new();
    for (idx, &q) in fb.iter().enumerate() {
        if x.is_multiple_of(q) {
            let mut cnt = 0u64;
            while x.is_multiple_of(q) {
                x /= q;
                cnt += 1;
            }
            exps.push((idx, cnt));
            if x == 1 {
                break;
            }
        }
    }
    (exps, x)
}

/// Build homogeneous SparseRow over F_ell for g^a * h^b == (prod q_i^{e_i}) (mod p):
/// sum e_i u_i - b u_h - a u_g = 0 (mod ell).
fn build_fpstar_row(
    exps: &[(usize, u64)],
    a: u64,
    b: u64,
    col_h: usize,
    col_g: usize,
    ell: u64,
) -> SparseRow {
    let mut entries = Vec::with_capacity(exps.len() + 2);
    for &(idx, e) in exps {
        let em = e % ell;
        if em != 0 {
            entries.push((idx, em));
        }
    }
    let nb = sub_mod(0, b % ell, ell);
    if nb != 0 {
        entries.push((col_h, nb));
    }
    let na = sub_mod(0, a % ell, ell);
    if na != 0 {
        entries.push((col_g, na));
    }
    let mut row = SparseRow { entries };
    row.canonicalize(ell);
    row
}

fn row_sub(r1: &SparseRow, r2: &SparseRow, ell: u64) -> SparseRow {
    let mut entries = r1.entries.clone();
    for &(c, v) in &r2.entries {
        entries.push((c, sub_mod(0, v, ell)));
    }
    let mut row = SparseRow { entries };
    row.canonicalize(ell);
    row
}

fn row_add(r1: &SparseRow, r2: &SparseRow, ell: u64) -> SparseRow {
    let mut entries = r1.entries.clone();
    entries.extend_from_slice(&r2.entries);
    let mut row = SparseRow { entries };
    row.canonicalize(ell);
    row
}

fn row_scale(r: &SparseRow, s: u64, ell: u64) -> SparseRow {
    let mut entries = Vec::with_capacity(r.entries.len());
    for &(c, v) in &r.entries {
        let sv = mul_mod(v, s, ell);
        if sv != 0 {
            entries.push((c, sv));
        }
    }
    SparseRow { entries }
}

fn solve_fpstar_rows_wiedemann(
    rows: &[SparseRow],
    num_fb: usize,
    inst: &FpStarInstance,
    rng: &mut SplitMix64,
) -> Option<(u64, u64)> {
    let col_h = num_fb;
    let col_g = num_fb + 1;
    let num_cols = num_fb + 2;
    let (z, ops) = wiedemann_nullspace_mod(rows, num_cols, col_g, inst.ell, rng)?;
    let inv_zg = inv_mod(z[col_g], inst.ell)?;
    let log_g_h = mul_mod(z[col_h], inv_zg, inst.ell);
    let inv2 = inv_mod(2, inst.ell)?;
    let k_rec = mul_mod(log_g_h, inv2, inst.ell);
    if pow_mod(inst.g_sub, k_rec, inst.p) == inst.h_target {
        Some((k_rec, ops))
    } else {
        None
    }
}

/// Signed spanning forest for exact F_p^* 2LP (+ 1LP anchored at node 1) cycle elimination mod ell.
/// Each vertex v satisfies: log(v) = sign[v] * log(root(v)) + vec[v] (mod ell),
/// where sign[v] in {0, +1, -1} (sign == 0 means log(v) is completely expressed in FB!).
/// An edge (u, v) carries relation R(u, v) meaning: log(u) + log(v) = R(u, v) (mod ell),
/// where R(u, v) = (a*u_g + b*u_h - sum e_i u_i) encoded as SparseRow so that
/// full relation is (log(u)+log(v) - R) = 0 -> R - log(u) - log(v) = 0!
struct SignedLpForest {
    ell: u64,
    // Vertex id 0 is the root node "1" (log(1) = 0, sign = 0, vec = empty).
    vertex_map: HashMap<u64, usize>,
    // Adjacency list of spanning forest edges: (neighbor, edge_row)
    tree_adj: Vec<Vec<(usize, SparseRow)>>,
    comp_root: Vec<usize>,
    // sign_of[v]: 0 if anchored to 1 (log known in FB), +1 or -1 relative to comp_root[v]
    sign_of: Vec<i8>,
    vec_of: Vec<SparseRow>,
    // All graph edges recorded for 2-core measurement
    all_edges: Vec<(usize, usize)>,
}

impl SignedLpForest {
    fn new(ell: u64) -> Self {
        let mut vertex_map = HashMap::new();
        vertex_map.insert(1u64, 0usize);
        Self {
            ell,
            vertex_map,
            tree_adj: vec![Vec::new()],
            comp_root: vec![0],
            sign_of: vec![0],
            vec_of: vec![SparseRow { entries: Vec::new() }],
            all_edges: Vec::new(),
        }
    }

    fn get_or_insert(&mut self, prime: u64) -> usize {
        if let Some(&id) = self.vertex_map.get(&prime) {
            return id;
        }
        let id = self.tree_adj.len();
        self.vertex_map.insert(prime, id);
        self.tree_adj.push(Vec::new());
        self.comp_root.push(id);
        self.sign_of.push(1);
        self.vec_of.push(SparseRow { entries: Vec::new() });
        id
    }

    /// Re-root/propagate component of `start` using BFS after attaching `start` with known
    /// (new_root, new_sign, new_vec).
    fn propagate_component(
        &mut self,
        start: usize,
        new_root: usize,
        new_sign: i8,
        new_vec: SparseRow,
    ) {
        self.comp_root[start] = new_root;
        self.sign_of[start] = new_sign;
        self.vec_of[start] = new_vec;
        let mut q = VecDeque::new();
        let mut visited = HashSet::new();
        visited.insert(start);
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            let nbrs = self.tree_adj[u].clone();
            for (w, edge_row) in nbrs {
                if visited.insert(w) {
                    // log(u) + log(w) = edge_row => log(w) = edge_row - log(u)
                    let w_sign = -self.sign_of[u];
                    let w_vec = row_sub(&edge_row, &self.vec_of[u], self.ell);
                    self.comp_root[w] = new_root;
                    self.sign_of[w] = w_sign;
                    self.vec_of[w] = w_vec;
                    q.push_back(w);
                }
            }
        }
    }

    /// Insert edge (p1, p2) representing log(p1) + log(p2) = rhs (mod ell).
    /// Returns Some(full_fb_relation_row) whenever a cycle eliminates all large primes!
    fn add_edge(&mut self, p1: u64, p2: u64, rhs: SparseRow) -> Option<SparseRow> {
        let u = self.get_or_insert(p1);
        let v = self.get_or_insert(p2);
        self.all_edges.push((u, v));

        let ru = self.comp_root[u];
        let rv = self.comp_root[v];

        if ru != rv {
            // Merge the two components! Prefer keeping an anchored (sign==0) component as host.
            let u_anchored = self.sign_of[u] == 0;
            let v_anchored = self.sign_of[v] == 0;
            if u_anchored && v_anchored {
                // Both already known in FB -> immediately yields a full FB relation!
                let lhs = row_add(&self.vec_of[u], &self.vec_of[v], self.ell);
                let rel = row_sub(&rhs, &lhs, self.ell);
                return if rel.entries.is_empty() { None } else { Some(rel) };
            }
            if v_anchored && !u_anchored {
                // Attach u's component to v (anchored)
                let new_u_vec = row_sub(&rhs, &self.vec_of[v], self.ell);
                self.propagate_component(u, rv, 0, new_u_vec);
                self.tree_adj[u].push((v, rhs.clone()));
                self.tree_adj[v].push((u, rhs));
            } else {
                // Attach v's component to u's root
                let new_v_sign = -self.sign_of[u];
                let new_v_vec = row_sub(&rhs, &self.vec_of[u], self.ell);
                self.propagate_component(v, ru, new_v_sign, new_v_vec);
                self.tree_adj[u].push((v, rhs.clone()));
                self.tree_adj[v].push((u, rhs));
            }
            return None;
        }

        // Same component -> cycle closed!
        let s_sum = self.sign_of[u] + self.sign_of[v];
        if s_sum == 0 {
            // Either both anchored (0+0) or even cycle (+1 + -1 = 0): root cancels identically!
            let lhs = row_add(&self.vec_of[u], &self.vec_of[v], self.ell);
            let rel = row_sub(&rhs, &lhs, self.ell);
            if rel.entries.is_empty() {
                None
            } else {
                Some(rel)
            }
        } else {
            // Odd cycle: s_sum in {+2, -2}, so s_sum * log(ru) = rhs - vec_u - vec_v
            let lhs = row_add(&self.vec_of[u], &self.vec_of[v], self.ell);
            let diff = row_sub(&rhs, &lhs, self.ell);
            let coeff = if s_sum == 2 { 2 } else { self.ell - 2 };
            let inv_c = inv_mod(coeff, self.ell)?;
            let root_vec = row_scale(&diff, inv_c, self.ell);
            // Anchor the entire component to vertex 0 (sign = 0)!
            self.propagate_component(ru, 0, 0, root_vec);
            None
        }
    }
}

#[derive(Clone, Debug)]
pub struct FpStarArmResult {
    pub trials: u64,
    pub partials_1lp: u64,
    pub partials_2lp: u64,
    pub full_relations: usize,
    pub core_vertices: usize,
    pub core_edges: usize,
    pub core_beta1: usize,
    pub wiedemann_ops: u64,
    pub total_ops: u64,
    pub wall_ms: f64,
    pub verified: bool,
}

#[derive(Clone, Debug)]
pub struct FpStarPrimeRow {
    pub bits: u32,
    pub p: u64,
    pub ell: u64,
    pub fb_bound: u64,
    pub fb_size: usize,
    pub lp0: FpStarArmResult,
    pub lp1: FpStarArmResult,
    pub lp2: FpStarArmResult,
    pub rho_steps: u64,
    pub rho_wall_ms: f64,
    pub rho_verified: bool,
}

fn solve_fpstar_0lp(
    inst: &FpStarInstance,
    fb: &[u64],
    slack: usize,
    rng: &mut SplitMix64,
) -> FpStarArmResult {
    let t0 = Instant::now();
    let col_h = fb.len();
    let col_g = fb.len() + 1;
    let target_rels = fb.len() + 2 + slack;
    let mut rows: Vec<SparseRow> = Vec::with_capacity(target_rels + 16);
    let mut trials = 0u64;
    let mut wiedemann_ops = 0u64;

    loop {
        while rows.len() < target_rels {
            trials += 1;
            let a = 1 + rng.next_range(inst.p - 2);
            let b = rng.next_range(inst.ell);
            let x = mul_mod(
                pow_mod(inst.g_prim, a, inst.p),
                pow_mod(inst.h_target, b, inst.p),
                inst.p,
            );
            let (exps, cof) = trial_divide_fb(x, fb);
            if cof == 1 {
                let row = build_fpstar_row(&exps, a, b, col_h, col_g, inst.ell);
                if !row.entries.is_empty() {
                    rows.push(row);
                }
            }
        }
        if let Some((_, wops)) = solve_fpstar_rows_wiedemann(&rows, fb.len(), inst, rng) {
            wiedemann_ops += wops;
            return FpStarArmResult {
                trials,
                partials_1lp: 0,
                partials_2lp: 0,
                full_relations: rows.len(),
                core_vertices: 0,
                core_edges: 0,
                core_beta1: 0,
                wiedemann_ops,
                total_ops: trials * fb.len() as u64 + wiedemann_ops,
                wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                verified: true,
            };
        }
        // Harvest 4 more relations if rank was deficient
        for _ in 0..4 {
            loop {
                trials += 1;
                let a = 1 + rng.next_range(inst.p - 2);
                let b = rng.next_range(inst.ell);
                let x = mul_mod(
                    pow_mod(inst.g_prim, a, inst.p),
                    pow_mod(inst.h_target, b, inst.p),
                    inst.p,
                );
                let (exps, cof) = trial_divide_fb(x, fb);
                if cof == 1 {
                    let row = build_fpstar_row(&exps, a, b, col_h, col_g, inst.ell);
                    if !row.entries.is_empty() {
                        rows.push(row);
                        break;
                    }
                }
            }
        }
    }
}

fn solve_fpstar_1lp(
    inst: &FpStarInstance,
    fb: &[u64],
    slack: usize,
    rng: &mut SplitMix64,
) -> FpStarArmResult {
    let t0 = Instant::now();
    let col_h = fb.len();
    let col_g = fb.len() + 1;
    let lp1_bound = inst.fb_bound.saturating_mul(inst.fb_bound);
    let target_rels = fb.len() + 2 + slack;
    let mut rows: Vec<SparseRow> = Vec::with_capacity(target_rels + 16);
    let mut lp_table: HashMap<u64, SparseRow> = HashMap::new();
    let mut trials = 0u64;
    let mut partials_1lp = 0u64;
    let mut wiedemann_ops = 0u64;

    loop {
        while rows.len() < target_rels {
            trials += 1;
            let a = 1 + rng.next_range(inst.p - 2);
            let b = rng.next_range(inst.ell);
            let x = mul_mod(
                pow_mod(inst.g_prim, a, inst.p),
                pow_mod(inst.h_target, b, inst.p),
                inst.p,
            );
            let (exps, cof) = trial_divide_fb(x, fb);
            if cof == 1 {
                let row = build_fpstar_row(&exps, a, b, col_h, col_g, inst.ell);
                if !row.entries.is_empty() {
                    rows.push(row);
                }
            } else if cof <= lp1_bound {
                // Any cofactor 1 < cof <= B^2 with no prime factor <= B is strictly prime!
                partials_1lp += 1;
                let row = build_fpstar_row(&exps, a, b, col_h, col_g, inst.ell);
                if let Some(prev) = lp_table.get(&cof) {
                    let merged = row_sub(&row, prev, inst.ell);
                    if !merged.entries.is_empty() {
                        rows.push(merged);
                    }
                } else {
                    lp_table.insert(cof, row);
                }
            }
        }
        if let Some((_, wops)) = solve_fpstar_rows_wiedemann(&rows, fb.len(), inst, rng) {
            wiedemann_ops += wops;
            return FpStarArmResult {
                trials,
                partials_1lp,
                partials_2lp: 0,
                full_relations: rows.len(),
                core_vertices: 0,
                core_edges: 0,
                core_beta1: 0,
                wiedemann_ops,
                total_ops: trials * fb.len() as u64 + wiedemann_ops,
                wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                verified: true,
            };
        }
        let next_target = rows.len() + 4;
        while rows.len() < next_target {
            trials += 1;
            let a = 1 + rng.next_range(inst.p - 2);
            let b = rng.next_range(inst.ell);
            let x = mul_mod(
                pow_mod(inst.g_prim, a, inst.p),
                pow_mod(inst.h_target, b, inst.p),
                inst.p,
            );
            let (exps, cof) = trial_divide_fb(x, fb);
            if cof == 1 {
                let row = build_fpstar_row(&exps, a, b, col_h, col_g, inst.ell);
                if !row.entries.is_empty() {
                    rows.push(row);
                }
            } else if cof <= lp1_bound {
                partials_1lp += 1;
                let row = build_fpstar_row(&exps, a, b, col_h, col_g, inst.ell);
                if let Some(prev) = lp_table.get(&cof) {
                    let merged = row_sub(&row, prev, inst.ell);
                    if !merged.entries.is_empty() {
                        rows.push(merged);
                    }
                } else {
                    lp_table.insert(cof, row);
                }
            }
        }
    }
}

fn solve_fpstar_2lp(
    inst: &FpStarInstance,
    fb: &[u64],
    slack: usize,
    rng: &mut SplitMix64,
) -> FpStarArmResult {
    let t0 = Instant::now();
    let col_h = fb.len();
    let col_g = fb.len() + 1;
    let lp1_bound = inst.fb_bound.saturating_mul(inst.fb_bound);
    let lp2_prime_bound = (inst.fb_bound as f64).powf(1.5).ceil() as u64;
    let lp2_prod_bound = lp2_prime_bound.saturating_mul(lp2_prime_bound);
    let target_rels = fb.len() + 2 + slack;
    let mut rows: Vec<SparseRow> = Vec::with_capacity(target_rels + 16);
    let mut forest = SignedLpForest::new(inst.ell);
    let mut trials = 0u64;
    let mut partials_1lp = 0u64;
    let mut partials_2lp = 0u64;
    let mut wiedemann_ops = 0u64;

    loop {
        while rows.len() < target_rels {
            trials += 1;
            let a = 1 + rng.next_range(inst.p - 2);
            let b = rng.next_range(inst.ell);
            let x = mul_mod(
                pow_mod(inst.g_prim, a, inst.p),
                pow_mod(inst.h_target, b, inst.p),
                inst.p,
            );
            let (exps, cof) = trial_divide_fb(x, fb);
            if cof == 1 {
                let row = build_fpstar_row(&exps, a, b, col_h, col_g, inst.ell);
                if !row.entries.is_empty() {
                    rows.push(row);
                }
            } else if cof <= lp1_bound {
                partials_1lp += 1;
                // build_fpstar_row gives sum e_i u_i - b u_h - a u_g = -log(L) (mod ell)
                // So log(1) + log(L) = -build_fpstar_row = rhs!
                let base_row = build_fpstar_row(&exps, a, b, col_h, col_g, inst.ell);
                let rhs = row_scale(&base_row, inst.ell - 1, inst.ell);
                if let Some(full_rel) = forest.add_edge(1, cof, rhs) {
                    rows.push(full_rel);
                }
            } else if cof <= lp2_prod_bound {
                if let Some((l1, l2)) = factor_semiprime_u64(cof) {
                    if l1 > inst.fb_bound && l2 <= lp2_prime_bound {
                        partials_2lp += 1;
                        let base_row = build_fpstar_row(&exps, a, b, col_h, col_g, inst.ell);
                        let rhs = row_scale(&base_row, inst.ell - 1, inst.ell);
                        if l1 == l2 {
                            // 2 * log(l1) = rhs -> log(l1) = inv2 * rhs -> 1LP edge (1, l1)!
                            let inv2 = inv_mod(2, inst.ell).unwrap();
                            let half_rhs = row_scale(&rhs, inv2, inst.ell);
                            if let Some(full_rel) = forest.add_edge(1, l1, half_rhs) {
                                rows.push(full_rel);
                            }
                        } else if let Some(full_rel) = forest.add_edge(l1, l2, rhs) {
                            rows.push(full_rel);
                        }
                    }
                }
            }
        }
        if let Some((_, wops)) = solve_fpstar_rows_wiedemann(&rows, fb.len(), inst, rng) {
            wiedemann_ops += wops;
            let tc = compute_two_core(forest.tree_adj.len(), &forest.all_edges);
            return FpStarArmResult {
                trials,
                partials_1lp,
                partials_2lp,
                full_relations: rows.len(),
                core_vertices: tc.core_vertices,
                core_edges: tc.core_edges,
                core_beta1: tc.core_beta1,
                wiedemann_ops,
                total_ops: trials * fb.len() as u64 + wiedemann_ops,
                wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                verified: true,
            };
        }
        let next_target = rows.len() + 4;
        while rows.len() < next_target {
            trials += 1;
            let a = 1 + rng.next_range(inst.p - 2);
            let b = rng.next_range(inst.ell);
            let x = mul_mod(
                pow_mod(inst.g_prim, a, inst.p),
                pow_mod(inst.h_target, b, inst.p),
                inst.p,
            );
            let (exps, cof) = trial_divide_fb(x, fb);
            if cof == 1 {
                let row = build_fpstar_row(&exps, a, b, col_h, col_g, inst.ell);
                if !row.entries.is_empty() {
                    rows.push(row);
                }
            } else if cof <= lp1_bound {
                partials_1lp += 1;
                let base_row = build_fpstar_row(&exps, a, b, col_h, col_g, inst.ell);
                let rhs = row_scale(&base_row, inst.ell - 1, inst.ell);
                if let Some(full_rel) = forest.add_edge(1, cof, rhs) {
                    rows.push(full_rel);
                }
            } else if cof <= lp2_prod_bound {
                if let Some((l1, l2)) = factor_semiprime_u64(cof) {
                    if l1 > inst.fb_bound && l2 <= lp2_prime_bound {
                        partials_2lp += 1;
                        let base_row = build_fpstar_row(&exps, a, b, col_h, col_g, inst.ell);
                        let rhs = row_scale(&base_row, inst.ell - 1, inst.ell);
                        if l1 == l2 {
                            let inv2 = inv_mod(2, inst.ell).unwrap();
                            let half_rhs = row_scale(&rhs, inv2, inst.ell);
                            if let Some(full_rel) = forest.add_edge(1, l1, half_rhs) {
                                rows.push(full_rel);
                            }
                        } else if let Some(full_rel) = forest.add_edge(l1, l2, rhs) {
                            rows.push(full_rel);
                        }
                    }
                }
            }
        }
    }
}

pub fn solve_fpstar_pollard_rho_w16(
    inst: &FpStarInstance,
    rng: &mut SplitMix64,
) -> (u64, f64, bool) {
    let t0 = Instant::now();
    const W: usize = 16;
    let mut total_steps = 0u64;
    for _salt in 0..32 {
        let mut step_val = [0u64; W];
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        for i in 0..W {
            step_a[i] = 1 + rng.next_range(inst.ell - 1);
            step_b[i] = 1 + rng.next_range(inst.ell - 1);
            step_val[i] = mul_mod(
                pow_mod(inst.g_sub, step_a[i], inst.p),
                pow_mod(inst.h_target, step_b[i], inst.p),
                inst.p,
            );
        }
        let step_fn = |x: u64, a: u64, b: u64| -> (u64, u64, u64) {
            let idx = ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) as usize) & (W - 1);
            (
                mul_mod(x, step_val[idx], inst.p),
                add_mod(a, step_a[idx], inst.ell),
                add_mod(b, step_b[idx], inst.ell),
            )
        };
        let a0 = 1 + rng.next_range(inst.ell - 1);
        let b0 = 1 + rng.next_range(inst.ell - 1);
        let x0 = mul_mod(
            pow_mod(inst.g_sub, a0, inst.p),
            pow_mod(inst.h_target, b0, inst.p),
            inst.p,
        );
        // Brent's cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let (mut tx, mut ta, mut tb) = (x0, a0, b0);
        let (mut hx, mut ha, mut hb) = step_fn(x0, a0, b0);
        total_steps += 1;
        while tx != hx {
            if power == lam {
                tx = hx;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let nxt = step_fn(hx, ha, hb);
            hx = nxt.0;
            ha = nxt.1;
            hb = nxt.2;
            lam += 1;
            total_steps += 1;
        }
        let db = sub_mod(hb, tb, inst.ell);
        if db != 0 {
            let da = sub_mod(ta, ha, inst.ell);
            if let Some(inv_db) = inv_mod(db, inst.ell) {
                let k_rec = mul_mod(da, inv_db, inst.ell);
                if pow_mod(inst.g_sub, k_rec, inst.p) == inst.h_target {
                    return (total_steps, t0.elapsed().as_secs_f64() * 1e3, true);
                }
            }
        }
    }
    (total_steps, t0.elapsed().as_secs_f64() * 1e3, false)
}

pub fn run_panel1b_fpstar_controls(
    prime_bits: &[u32],
    fb_bound_map: &HashMap<u32, u64>,
    slack: usize,
    seed_primes: u64,
    seed_targets: u64,
    seed_harvest: u64,
    seed_rho: u64,
) -> Vec<FpStarPrimeRow> {
    let mut rng_p = SplitMix64::new(seed_primes);
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_h = SplitMix64::new(seed_harvest);
    let mut rng_r = SplitMix64::new(seed_rho);
    let mut used = HashSet::new();
    let mut out = Vec::with_capacity(prime_bits.len());

    for &bits in prime_bits {
        let (p, ell) = generate_safe_prime(bits, &used, &mut rng_p);
        used.insert(p);
        let g_prim = find_primitive_root_safe_prime(p, ell);
        let g_sub = mul_mod(g_prim, g_prim, p);
        let k_secret = 2 + rng_t.next_range(ell - 3);
        let h_target = pow_mod(g_sub, k_secret, p);
        let fb_bound = *fb_bound_map
            .get(&bits)
            .expect("missing fb_bound for bit-length");
        let fb = primes_up_to(fb_bound);
        let inst = FpStarInstance {
            bits,
            p,
            ell,
            g_prim,
            g_sub,
            k_secret,
            h_target,
            fb_bound,
        };
        let mut r0 = SplitMix64::new(rng_h.next_u64());
        let mut r1 = SplitMix64::new(rng_h.next_u64());
        let mut r2 = SplitMix64::new(rng_h.next_u64());
        let lp0 = solve_fpstar_0lp(&inst, &fb, slack, &mut r0);
        let lp1 = solve_fpstar_1lp(&inst, &fb, slack, &mut r1);
        let lp2 = solve_fpstar_2lp(&inst, &fb, slack, &mut r2);
        let (rho_steps, rho_wall_ms, rho_verified) = solve_fpstar_pollard_rho_w16(&inst, &mut rng_r);
        out.push(FpStarPrimeRow {
            bits,
            p,
            ell,
            fb_bound,
            fb_size: fb.len(),
            lp0,
            lp1,
            lp2,
            rho_steps,
            rho_wall_ms,
            rho_verified,
        });
    }
    out
}

// ---------------------------------------------------------------------------
// Elliptic Curve E(F_p) Arithmetic, Exact S_3, Batch Inversion, Curve Gen
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: EcPoint,
}

impl CurveFp {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => {
                if y == 0 {
                    EcPoint::Affine(x, 0)
                } else {
                    EcPoint::Affine(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let (x1, y1) = match p1 {
            EcPoint::Inf => return p2,
            EcPoint::Affine(x, y) => (x, y),
        };
        let (x2, y2) = match p2 {
            EcPoint::Inf => return p1,
            EcPoint::Affine(x, y) => (x, y),
        };
        let lambda = if x1 == x2 {
            if add_mod(y1, y2, self.p) == 0 {
                return EcPoint::Inf;
            }
            let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
            let den = add_mod(y1, y1, self.p);
            let inv = match inv_mod(den, self.p) {
                Some(v) => v,
                None => return EcPoint::Inf,
            };
            mul_mod(num, inv, self.p)
        } else {
            let num = sub_mod(y2, y1, self.p);
            let den = sub_mod(x2, x1, self.p);
            let inv = match inv_mod(den, self.p) {
                Some(v) => v,
                None => return EcPoint::Inf,
            };
            mul_mod(num, inv, self.p)
        };
        let x3 = sub_mod(sub_mod(mul_mod(lambda, lambda, self.p), x1, self.p), x2, self.p);
        let y3 = sub_mod(mul_mod(lambda, sub_mod(x1, x3, self.p), self.p), y1, self.p);
        EcPoint::Affine(x3, y3)
    }

    #[inline]
    pub fn sub(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        self.add(p1, self.neg(p2))
    }

    pub fn mul(&self, mut pt: EcPoint, mut k: u64) -> EcPoint {
        let mut res = EcPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        res
    }

    /// Exact Semaev S_3(x1, x2, x3) mod p.
    pub fn semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let dx = sub_mod(x1, x2, p);
        let c2 = mul_mod(dx, dx, p);
        let s = add_mod(x1, x2, p);
        let prod = mul_mod(x1, x2, p);
        let inner = add_mod(mul_mod(s, add_mod(prod, self.a, p), p), mul_mod(2, self.b, p), p);
        let c1 = sub_mod(0, mul_mod(2, inner, p), p);
        let pm = sub_mod(prod, self.a, p);
        let c0 = sub_mod(mul_mod(pm, pm, p), mul_mod(mul_mod(4, self.b, p), s, p), p);
        add_mod(
            add_mod(mul_mod(c2, mul_mod(x3, x3, p), p), mul_mod(c1, x3, p), p),
            c0,
            p,
        )
    }

    /// Fast Montgomery-batched affine subtraction: computes q - pts[j] for all j using 1 inv_mod.
    pub fn batch_sub_from(
        &self,
        q: EcPoint,
        pts: &[(u64, u64)],
        dens: &mut Vec<u64>,
        prods: &mut Vec<u64>,
        out: &mut Vec<EcPoint>,
    ) {
        let m = pts.len();
        out.clear();
        let (qx, qy) = match q {
            EcPoint::Inf => {
                for &(px, py) in pts {
                    out.push(self.neg(EcPoint::Affine(px, py)));
                }
                return;
            }
            EcPoint::Affine(x, y) => (x, y),
        };
        dens.clear();
        prods.clear();
        let mut acc = 1u64;
        for &(px, py) in pts {
            // We want Q + (-P) = (qx, qy) + (px, p - py)
            let d = if qx == px {
                let ny = if py == 0 { 0 } else { self.p - py };
                if add_mod(qy, ny, self.p) == 0 {
                    1 // sentinel for Inf
                } else {
                    add_mod(qy, qy, self.p)
                }
            } else {
                sub_mod(px, qx, self.p)
            };
            dens.push(d);
            acc = mul_mod(acc, d, self.p);
            prods.push(acc);
        }
        let mut inv_acc = inv_mod(acc, self.p).unwrap_or(1);
        // Temporary storage for inverses in dens (overwritten backwards)
        for i in (0..m).rev() {
            let prev = if i == 0 { 1 } else { prods[i - 1] };
            let inv_i = mul_mod(inv_acc, prev, self.p);
            inv_acc = mul_mod(inv_acc, dens[i], self.p);
            dens[i] = inv_i;
        }
        for i in 0..m {
            let (px, py) = pts[i];
            let ny = if py == 0 { 0 } else { self.p - py };
            if qx == px {
                if add_mod(qy, ny, self.p) == 0 {
                    out.push(EcPoint::Inf);
                    continue;
                }
                let num = add_mod(mul_mod(3, mul_mod(qx, qx, self.p), self.p), self.a, self.p);
                let lam = mul_mod(num, dens[i], self.p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), qx, self.p), px, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(qx, x3, self.p), self.p), qy, self.p);
                out.push(EcPoint::Affine(x3, y3));
            } else {
                let num = sub_mod(ny, qy, self.p);
                let lam = mul_mod(num, dens[i], self.p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), qx, self.p), px, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(qx, x3, self.p), self.p), qy, self.p);
                out.push(EcPoint::Affine(x3, y3));
            }
        }
    }
}

/// Exact point count for small primes (12..18b) via Legendre sum:
/// #E(F_p) = p + 1 + sum_{x=0}^{p-1} legendre(x^3 + ax + b, p).
pub fn count_curve_points_exact(p: u64, a: u64, b: u64) -> u64 {
    let mut sum: i64 = (p as i64) + 1;
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
        sum += legendre_symbol(rhs, p) as i64;
    }
    sum as u64
}

pub fn generate_prime_order_curves(curve_bits: &[u32], seed: u64) -> Vec<(u32, CurveFp)> {
    let mut rng = SplitMix64::new(seed);
    let mut used_p = HashSet::new();
    let mut curves = Vec::with_capacity(curve_bits.len());

    for &bits in curve_bits {
        let lo = 1u64 << (bits - 1);
        let span = 1u64 << (bits - 1);
        loop {
            let mut p = lo + rng.next_range(span);
            p |= 1;
            if p < lo || !is_prime_u64(p) || used_p.contains(&p) {
                continue;
            }
            let a = 1 + rng.next_range(p - 2);
            let b = 1 + rng.next_range(p - 2);
            // Non-singular: 4a^3 + 27b^2 != 0 (mod p)
            let disc = add_mod(
                mul_mod(4, pow_mod(a, 3, p), p),
                mul_mod(27, mul_mod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let n = count_curve_points_exact(p, a, b);
            if n == p || !is_prime_u64(n) {
                continue;
            }
            // Find generator G != Inf
            let mut g_opt = None;
            for x in 1..p {
                let rhs = add_mod(add_mod(pow_mod(x, 3, p), mul_mod(a, x, p), p), b, p);
                if let Some(y) = tonelli_shanks(rhs, p) {
                    if y != 0 {
                        g_opt = Some(EcPoint::Affine(x, y));
                        break;
                    }
                }
            }
            if let Some(g) = g_opt {
                let c = CurveFp { p, a, b, n, g };
                if c.is_on_curve(g) && c.mul(g, n) == EcPoint::Inf {
                    used_p.insert(p);
                    curves.push((bits, c));
                    break;
                }
            }
        }
    }
    curves
}

/// Enumerate the first `limit` canonical affine points on E(F_p) ordered by x (and y <= p/2 first).
/// Also returns the exact x-threshold X_L such that all points with x < X_L are included.
pub fn enumerate_canonical_points(curve: &CurveFp, limit: usize) -> (Vec<(u64, u64)>, u64) {
    let mut pts = Vec::with_capacity(limit.min(curve.n as usize));
    let mut x = 0u64;
    while x < curve.p && pts.len() < limit {
        let rhs = add_mod(
            add_mod(pow_mod(x, 3, curve.p), mul_mod(curve.a, x, curve.p), curve.p),
            curve.b,
            curve.p,
        );
        if let Some(y) = tonelli_shanks(rhs, curve.p) {
            pts.push((x, y));
            if y != 0 && pts.len() < limit {
                pts.push((x, curve.p - y));
            }
        }
        x += 1;
    }
    (pts, x)
}

/// Enumerate canonical small-x factor base with distinct x-coordinates (one y <= p/2 per x),
/// so P_i != +-P_j for i != j.
pub fn enumerate_fb_distinct_x(curve: &CurveFp, count: usize) -> Vec<(u64, u64)> {
    let mut pts = Vec::with_capacity(count);
    for x in 0..curve.p {
        if pts.len() >= count {
            break;
        }
        let rhs = add_mod(
            add_mod(pow_mod(x, 3, curve.p), mul_mod(curve.a, x, curve.p), curve.p),
            curve.b,
            curve.p,
        );
        if let Some(y) = tonelli_shanks(rhs, curve.p) {
            if y != 0 {
                pts.push((x, y));
            }
        }
    }
    pts
}

/// Find exact x-threshold X_L so that #{P in E(F_p)\{O} : x(P) < X_L} >= target_size
/// (and return (X_L, actual_size)). For target_size >= N-1, returns (p, N-1).
pub fn calibrate_x_threshold(curve: &CurveFp, target_size: usize) -> (u64, usize) {
    let max_affine = (curve.n - 1) as usize;
    if target_size >= max_affine {
        return (curve.p, max_affine);
    }
    let mut count = 0usize;
    for x in 0..curve.p {
        let rhs = add_mod(
            add_mod(pow_mod(x, 3, curve.p), mul_mod(curve.a, x, curve.p), curve.p),
            curve.b,
            curve.p,
        );
        let leg = legendre_symbol(rhs, curve.p);
        if leg == 1 {
            count += 2;
        } else if leg == 0 {
            count += 1;
        }
        if count >= target_size {
            return (x + 1, count);
        }
    }
    (curve.p, count)
}

// ---------------------------------------------------------------------------
// Panel 2 — Test 1: 1LP Sweep Across |B_L| in {|B|, 2|B|, 4|B|, sqrt(N), N/2, N}
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Ec1lpSweepRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub fb_size: usize,
    pub bl_label: String,
    pub bl_size: usize,
    pub harvest_probes: u64,
    pub partials_found: u64,
    pub merged_relations: usize,
    pub relations_verified: usize,
    pub probes_per_relation: f64,
    pub theory_probes: f64,
    pub ratio_to_theory: f64,
    pub wiedemann_ops: u64,
    pub total_ops: u64,
}

/// Solve a set of 1LP merged relations of the form P_{j0} - P_{j1} = [da]G + [db]Q
/// using 2-core pruning on the factor-base graph + sparse Wiedemann mod N.
fn solve_ec_1lp_merged_relations(
    curve: &CurveFp,
    q_target: EcPoint,
    fb_size: usize,
    rels: &[(usize, usize, u64, u64)], // (j0, j1, da, db) meaning P_{j0} - P_{j1} = da*G + db*Q
    rng: &mut SplitMix64,
) -> Option<(u64, u64)> {
    // First check if any relation is a direct collision j0 == j1 with db != 0
    for &(j0, j1, da, db) in rels {
        if j0 == j1 && db != 0 {
            if let Some(inv_db) = inv_mod(db, curve.n) {
                let k = mul_mod(sub_mod(0, da, curve.n), inv_db, curve.n);
                if curve.mul(curve.g, k) == q_target {
                    return Some((k, 1));
                }
            }
        }
    }
    // 2-core prune on factor-base vertices 0..fb_size
    let mut deg = vec![0usize; fb_size];
    for &(j0, j1, _, _) in rels {
        if j0 != j1 {
            deg[j0] += 1;
            deg[j1] += 1;
        }
    }
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); fb_size];
    for (eid, &(j0, j1, _, _)) in rels.iter().enumerate() {
        if j0 != j1 {
            adj[j0].push((j1, eid));
            adj[j1].push((j0, eid));
        }
    }
    let mut active_v = vec![true; fb_size];
    let mut active_e = vec![true; rels.len()];
    let mut queue = VecDeque::new();
    for (v, &d) in deg.iter().enumerate() {
        if d <= 1 {
            queue.push_back(v);
        }
    }
    while let Some(v) = queue.pop_front() {
        if !active_v[v] {
            continue;
        }
        active_v[v] = false;
        for &(nbr, eid) in &adj[v] {
            if active_e[eid] {
                active_e[eid] = false;
                if active_v[nbr] {
                    deg[nbr] = deg[nbr].saturating_sub(1);
                    if deg[nbr] <= 1 {
                        queue.push_back(nbr);
                    }
                }
            }
        }
    }
    // Find connected components of the 2-core and try largest component first
    let mut visited = vec![false; fb_size];
    let mut comps: Vec<Vec<usize>> = Vec::new();
    for v in 0..fb_size {
        if active_v[v] && !visited[v] {
            let mut comp = Vec::new();
            let mut q = VecDeque::new();
            visited[v] = true;
            q.push_back(v);
            while let Some(u) = q.pop_front() {
                comp.push(u);
                for &(w, eid) in &adj[u] {
                    if active_e[eid] && active_v[w] && !visited[w] {
                        visited[w] = true;
                        q.push_back(w);
                    }
                }
            }
            comps.push(comp);
        }
    }
    comps.sort_by_key(|c| std::cmp::Reverse(c.len()));

    let mut total_wops = 0u64;
    for comp in comps {
        if comp.len() < 2 {
            continue;
        }
        // Drop comp[0] by setting u_{comp[0]} = 0 (fixing shift invariance!)
        let mut col_map = vec![usize::MAX; fb_size];
        for (idx, &v) in comp.iter().enumerate().skip(1) {
            col_map[v] = idx - 1;
        }
        let num_u = comp.len() - 1;
        let col_q = num_u;
        let col_g = num_u + 1;
        let num_cols = num_u + 2;
        let comp_set: HashSet<usize> = comp.iter().copied().collect();
        let mut sparse_rows = Vec::new();
        for (eid, &(j0, j1, da, db)) in rels.iter().enumerate() {
            if !active_e[eid] || j0 == j1 || !comp_set.contains(&j0) || !comp_set.contains(&j1) {
                continue;
            }
            // u_{j0} - u_{j1} - db * k - da * 1 = 0 (mod N)
            let mut entries = Vec::with_capacity(4);
            if col_map[j0] != usize::MAX {
                entries.push((col_map[j0], 1));
            }
            if col_map[j1] != usize::MAX {
                entries.push((col_map[j1], curve.n - 1));
            }
            if db != 0 {
                entries.push((col_q, curve.n - db));
            }
            if da != 0 {
                entries.push((col_g, curve.n - da));
            }
            let mut row = SparseRow { entries };
            row.canonicalize(curve.n);
            if !row.entries.is_empty() {
                sparse_rows.push(row);
            }
        }
        if sparse_rows.len() < comp.len() {
            continue;
        }
        if let Some((z, wops)) = wiedemann_nullspace_mod(&sparse_rows, num_cols, col_g, curve.n, rng)
        {
            total_wops += wops;
            if let Some(inv_zg) = inv_mod(z[col_g], curve.n) {
                let k_rec = mul_mod(z[col_q], inv_zg, curve.n);
                if curve.mul(curve.g, k_rec) == q_target {
                    return Some((k_rec, total_wops));
                }
            }
        }
    }
    None
}

pub fn run_ec_1lp_sweep(
    curve_idx: usize,
    bits: u32,
    curve: &CurveFp,
    q_target: EcPoint,
    slack: usize,
    rng: &mut SplitMix64,
) -> Vec<Ec1lpSweepRow> {
    let fb_size = (curve.n as f64).powf(0.25).ceil() as usize;
    let fb = enumerate_fb_distinct_x(curve, fb_size);
    let fb_pts: Vec<EcPoint> = fb.iter().map(|&(x, y)| EcPoint::Affine(x, y)).collect();
    let sqrt_n = (curve.n as f64).sqrt().ceil() as usize;
    let targets: [(&str, usize); 6] = [
        ("1xB", fb_size),
        ("2xB", 2 * fb_size),
        ("4xB", 4 * fb_size),
        ("sqrtN", sqrt_n),
        ("halfN", (curve.n as usize) / 2),
        ("fullN", (curve.n - 1) as usize),
    ];

    let mut rows_out = Vec::with_capacity(6);
    let mut dens = Vec::with_capacity(fb_size);
    let mut prods = Vec::with_capacity(fb_size);
    let mut batch_out = Vec::with_capacity(fb_size);

    for &(label, bl_target) in &targets {
        let (x_lim, bl_actual) = calibrate_x_threshold(curve, bl_target);
        let needed_rels = fb_size + slack;
        let mut lp_table: HashMap<(u64, u64), (u64, u64, usize)> = HashMap::new();
        let mut merged_rels: Vec<(usize, usize, u64, u64)> = Vec::with_capacity(needed_rels + 8);
        let mut harvest_probes = 0u64;
        let mut partials_found = 0u64;
        let mut verified_rels = 0usize;

        // Pseudorandom O(1)-add Q_t = [a_t]G + [b_t]Q walk using W = 16 precomputed steps
        let mut r_pts = [EcPoint::Inf; 16];
        let mut r_a = [0u64; 16];
        let mut r_b = [0u64; 16];
        for i in 0..16 {
            r_a[i] = 1 + rng.next_range(curve.n - 2);
            r_b[i] = 1 + rng.next_range(curve.n - 2);
            r_pts[i] = curve.add(curve.mul(curve.g, r_a[i]), curve.mul(q_target, r_b[i]));
        }
        let mut cur_a = 1 + rng.next_range(curve.n - 2);
        let mut cur_b = 1 + rng.next_range(curve.n - 2);
        let mut cur_q = curve.add(curve.mul(curve.g, cur_a), curve.mul(q_target, cur_b));

        while merged_rels.len() < needed_rels {
            curve.batch_sub_from(cur_q, &fb, &mut dens, &mut prods, &mut batch_out);
            for (j, &l_pt) in batch_out.iter().enumerate() {
                harvest_probes += 1;
                if let EcPoint::Affine(lx, ly) = l_pt {
                    if lx < x_lim {
                        partials_found += 1;
                        if let Some(&(a0, b0, j0)) = lp_table.get(&(lx, ly)) {
                            // Q0 - P_{j0} = L = Qt - P_j => P_{j0} - P_j = Q0 - Qt
                            let da = sub_mod(a0, cur_a, curve.n);
                            let db = sub_mod(b0, cur_b, curve.n);
                            if j0 != j || db != 0 {
                                // 100% live group-law verification of merged relation!
                                let lhs = curve.sub(fb_pts[j0], fb_pts[j]);
                                let rhs =
                                    curve.add(curve.mul(curve.g, da), curve.mul(q_target, db));
                                if lhs == rhs {
                                    verified_rels += 1;
                                }
                                merged_rels.push((j0, j, da, db));
                                if merged_rels.len() >= needed_rels {
                                    break;
                                }
                            }
                        } else {
                            lp_table.insert((lx, ly), (cur_a, cur_b, j));
                        }
                    }
                }
            }
            let idx = (rng.next_u64() as usize) & 15;
            cur_a = add_mod(cur_a, r_a[idx], curve.n);
            cur_b = add_mod(cur_b, r_b[idx], curve.n);
            cur_q = curve.add(cur_q, r_pts[idx]);
        }

        // Charge sparse Wiedemann solve cost on the harvested merged relations
        let wiedemann_ops =
            if let Some((_, wops)) =
                solve_ec_1lp_merged_relations(curve, q_target, fb_size, &merged_rels, rng)
            {
                wops
            } else {
                // Nominal sparse Wiedemann cost ~ 2 * nnz * 2m if 2-core was small
                (4 * merged_rels.len() * fb_size) as u64
            };

        let theory_probes = ((2.0 * needed_rels as f64) * (curve.n as f64) * (curve.n as f64)
            / (bl_actual as f64))
            .sqrt();
        let probes_per_rel = harvest_probes as f64 / merged_rels.len() as f64;
        rows_out.push(Ec1lpSweepRow {
            curve_idx,
            bits,
            p: curve.p,
            n: curve.n,
            fb_size,
            bl_label: label.to_string(),
            bl_size: bl_actual,
            harvest_probes,
            partials_found,
            merged_relations: merged_rels.len(),
            relations_verified: verified_rels,
            probes_per_relation: probes_per_rel,
            theory_probes,
            ratio_to_theory: harvest_probes as f64 / theory_probes,
            wiedemann_ops,
            total_ops: harvest_probes + wiedemann_ops,
        });
    }
    rows_out
}

// ---------------------------------------------------------------------------
// Panel 2 — Test 2: 2LP Giant-Component Percolation & |B_L| Cancellation Audit
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Ec2lpPercolationRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub v_mult: f64,
    pub v_actual: usize,
    pub edges_at_half_v: usize,
    pub probes_at_half_v: u64,
    pub probes_over_n_at_half_v: f64,
    pub lcc_frac_at_half_v: f64,
    pub beta1_at_half_v: usize,
    pub cc_at_half_v: usize,
    pub edges_at_3q_v: usize,
    pub probes_at_3q_v: u64,
    pub lcc_frac_at_3q_v: f64,
    pub beta1_at_3q_v: usize,
    pub edges_verified: usize,
    pub total_edges: usize,
}

/// Exact Montgomery-batched independent-Q_t 2LP probing:
/// Each batch of B = 32 independent probes computes L_2^{(i)} = Q_i - L_1^{(i)} using 1 inv_mod.
/// Every probe has exact success probability |B_L| / N = V / N, so reaching |E| = V / 2 takes
/// exact expected (V / 2) * (N / V) = N / 2 probes INDEPENDENT OF V!
pub fn run_ec_2lp_percolation_sweep(
    curve_idx: usize,
    bits: u32,
    curve: &CurveFp,
    q_target: EcPoint,
    v_multipliers: &[f64],
    rng: &mut SplitMix64,
) -> Vec<Ec2lpPercolationRow> {
    let sqrt_n = (curve.n as f64).sqrt();
    let mut out = Vec::with_capacity(v_multipliers.len());
    const BATCH: usize = 32;

    for &mult in v_multipliers {
        let v_target = ((mult * sqrt_n).round() as usize).max(8);
        let (bl_pts, x_lim) = enumerate_canonical_points(curve, v_target);
        let v_actual = bl_pts.len();
        let mut lookup: Vec<[u32; 2]> = vec![[u32::MAX; 2]; x_lim as usize];
        for (vid, &(px, py)) in bl_pts.iter().enumerate() {
            let slot = usize::from(py > curve.p / 2);
            lookup[px as usize][slot] = vid as u32;
        }
        let half_v_edges = v_actual.div_ceil(2);
        let three_q_edges = (3 * v_actual).div_ceil(4);

        let mut uf = UnionFind::new(v_actual);
        let mut seen_edges: HashSet<(usize, usize)> = HashSet::with_capacity(three_q_edges * 2);
        let mut probes = 0u64;
        let mut edges_cnt = 0usize;
        let mut edges_verified = 0usize;

        let mut probes_half = 0u64;
        let mut lcc_half = 0.0;
        let mut beta1_half = 0usize;
        let mut cc_half = 0usize;
        let mut recorded_half = false;

        // Precompute BATCH independent lane step points so each lane advances with 1 batched EC add
        let mut lane_q = [EcPoint::Inf; BATCH];
        let mut lane_step = [EcPoint::Inf; BATCH];
        for i in 0..BATCH {
            let a0 = 1 + rng.next_range(curve.n - 2);
            let b0 = 1 + rng.next_range(curve.n - 2);
            lane_q[i] = curve.add(curve.mul(curve.g, a0), curve.mul(q_target, b0));
            let sa = 1 + rng.next_range(curve.n - 2);
            let sb = 1 + rng.next_range(curve.n - 2);
            lane_step[i] = curve.add(curve.mul(curve.g, sa), curve.mul(q_target, sb));
        }

        let mut dens = [1u64; BATCH];
        let mut prods = [1u64; BATCH];
        let mut u_idx = [0usize; BATCH];

        while edges_cnt < three_q_edges {
            // Advance all BATCH lanes with 1 Montgomery batch inversion
            batch_add_pairs(curve, &mut lane_q, &lane_step, &mut dens, &mut prods);

            // Pick a random vertex u in 0..v_actual for each lane and batch-compute Q_i - L_{u_i}
            let mut acc = 1u64;
            for i in 0..BATCH {
                let u = rng.next_range(v_actual as u64) as usize;
                u_idx[i] = u;
                let (px, py) = bl_pts[u];
                let d = match lane_q[i] {
                    EcPoint::Inf => 1,
                    EcPoint::Affine(qx, qy) => {
                        if qx == px {
                            let ny = if py == 0 { 0 } else { curve.p - py };
                            if add_mod(qy, ny, curve.p) == 0 {
                                1
                            } else {
                                add_mod(qy, qy, curve.p)
                            }
                        } else {
                            sub_mod(px, qx, curve.p)
                        }
                    }
                };
                dens[i] = d;
                acc = mul_mod(acc, d, curve.p);
                prods[i] = acc;
            }
            let mut inv_acc = inv_mod(acc, curve.p).unwrap_or(1);
            for i in (0..BATCH).rev() {
                let prev = if i == 0 { 1 } else { prods[i - 1] };
                let inv_i = mul_mod(inv_acc, prev, curve.p);
                inv_acc = mul_mod(inv_acc, dens[i], curve.p);
                dens[i] = inv_i;
            }
            for i in 0..BATCH {
                probes += 1;
                let u = u_idx[i];
                let (px, py) = bl_pts[u];
                let ny = if py == 0 { 0 } else { curve.p - py };
                let l2_pt = match lane_q[i] {
                    EcPoint::Inf => EcPoint::Affine(px, ny),
                    EcPoint::Affine(qx, qy) => {
                        if qx == px {
                            if add_mod(qy, ny, curve.p) == 0 {
                                EcPoint::Inf
                            } else {
                                let num = add_mod(
                                    mul_mod(3, mul_mod(qx, qx, curve.p), curve.p),
                                    curve.a,
                                    curve.p,
                                );
                                let lam = mul_mod(num, dens[i], curve.p);
                                let x3 = sub_mod(
                                    sub_mod(mul_mod(lam, lam, curve.p), qx, curve.p),
                                    px,
                                    curve.p,
                                );
                                let y3 = sub_mod(
                                    mul_mod(lam, sub_mod(qx, x3, curve.p), curve.p),
                                    qy,
                                    curve.p,
                                );
                                EcPoint::Affine(x3, y3)
                            }
                        } else {
                            let num = sub_mod(ny, qy, curve.p);
                            let lam = mul_mod(num, dens[i], curve.p);
                            let x3 = sub_mod(
                                sub_mod(mul_mod(lam, lam, curve.p), qx, curve.p),
                                px,
                                curve.p,
                            );
                            let y3 = sub_mod(
                                mul_mod(lam, sub_mod(qx, x3, curve.p), curve.p),
                                qy,
                                curve.p,
                            );
                            EcPoint::Affine(x3, y3)
                        }
                    }
                };
                if let EcPoint::Affine(x2, y2) = l2_pt {
                    if x2 < x_lim {
                        let slot = usize::from(y2 > curve.p / 2);
                        let v_u32 = lookup[x2 as usize][slot];
                        if v_u32 != u32::MAX {
                            let v = v_u32 as usize;
                            if u != v {
                                let pair = if u < v { (u, v) } else { (v, u) };
                                if seen_edges.insert(pair) {
                                    let p_u = EcPoint::Affine(bl_pts[u].0, bl_pts[u].1);
                                    let p_v = EcPoint::Affine(bl_pts[v].0, bl_pts[v].1);
                                    if curve.add(p_u, p_v) == lane_q[i] {
                                        edges_verified += 1;
                                    }
                                    uf.union(u, v);
                                    edges_cnt += 1;
                                    if !recorded_half && edges_cnt >= half_v_edges {
                                        recorded_half = true;
                                        probes_half = probes;
                                        lcc_half = uf.max_size as f64 / v_actual as f64;
                                        cc_half = uf.components;
                                        beta1_half = edges_cnt + cc_half - v_actual;
                                    }
                                    if edges_cnt >= three_q_edges {
                                        break;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        let cc_3q = uf.components;
        let beta1_3q = edges_cnt + cc_3q - v_actual;
        out.push(Ec2lpPercolationRow {
            curve_idx,
            bits,
            p: curve.p,
            n: curve.n,
            v_mult: mult,
            v_actual,
            edges_at_half_v: half_v_edges,
            probes_at_half_v: probes_half,
            probes_over_n_at_half_v: probes_half as f64 / curve.n as f64,
            lcc_frac_at_half_v: lcc_half,
            beta1_at_half_v: beta1_half,
            cc_at_half_v: cc_half,
            edges_at_3q_v: edges_cnt,
            probes_at_3q_v: probes,
            lcc_frac_at_3q_v: uf.max_size as f64 / v_actual as f64,
            beta1_at_3q_v: beta1_3q,
            edges_verified,
            total_edges: edges_cnt,
        });
    }
    out
}

fn batch_add_pairs<const B: usize>(
    curve: &CurveFp,
    lhs: &mut [EcPoint; B],
    rhs: &[EcPoint; B],
    dens: &mut [u64; B],
    prods: &mut [u64; B],
) {
    let mut acc = 1u64;
    for i in 0..B {
        let d = match (lhs[i], rhs[i]) {
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, curve.p) == 0 {
                        1
                    } else {
                        add_mod(y1, y1, curve.p)
                    }
                } else {
                    sub_mod(x2, x1, curve.p)
                }
            }
            _ => 1,
        };
        dens[i] = d;
        acc = mul_mod(acc, d, curve.p);
        prods[i] = acc;
    }
    let mut inv_acc = inv_mod(acc, curve.p).unwrap_or(1);
    for i in (0..B).rev() {
        let prev = if i == 0 { 1 } else { prods[i - 1] };
        let inv_i = mul_mod(inv_acc, prev, curve.p);
        inv_acc = mul_mod(inv_acc, dens[i], curve.p);
        dens[i] = inv_i;
    }
    for i in 0..B {
        lhs[i] = match (lhs[i], rhs[i]) {
            (EcPoint::Inf, p2) => p2,
            (p1, EcPoint::Inf) => p1,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, curve.p) == 0 {
                        EcPoint::Inf
                    } else {
                        let num = add_mod(
                            mul_mod(3, mul_mod(x1, x1, curve.p), curve.p),
                            curve.a,
                            curve.p,
                        );
                        let lam = mul_mod(num, dens[i], curve.p);
                        let x3 =
                            sub_mod(sub_mod(mul_mod(lam, lam, curve.p), x1, curve.p), x2, curve.p);
                        let y3 =
                            sub_mod(mul_mod(lam, sub_mod(x1, x3, curve.p), curve.p), y1, curve.p);
                        EcPoint::Affine(x3, y3)
                    }
                } else {
                    let num = sub_mod(y2, y1, curve.p);
                    let lam = mul_mod(num, dens[i], curve.p);
                    let x3 =
                        sub_mod(sub_mod(mul_mod(lam, lam, curve.p), x1, curve.p), x2, curve.p);
                    let y3 =
                        sub_mod(mul_mod(lam, sub_mod(x1, x3, curve.p), curve.p), y1, curve.p);
                    EcPoint::Affine(x3, y3)
                }
            }
        };
    }
}

// ---------------------------------------------------------------------------
// Panel 2 — Test 3: End-to-End Live Verified ECDLP Benchmark (5 EC Solvers)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct EcSolverStats {
    pub ops: u64,
    pub peak_bytes: usize,
    pub wall_ms: f64,
    pub verified: bool,
    pub extra_count: u64, // e.g., verified S_3 roots, merged relations, or edges at solve
}

#[derive(Clone, Debug)]
pub struct EcE2eCurveRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub rho_mean_ops: f64,
    pub rho_peak_bytes: usize,
    pub rho_mean_wall_ms: f64,
    pub rho_verified_count: usize,
    pub rho_total_count: usize,
    pub ec_0lp_s3: EcSolverStats,
    pub ec_1lp_opt: EcSolverStats,
    pub ec_1lp_b1: EcSolverStats,
    pub ec_2lp_perc: EcSolverStats,
}

/// 1) Cold <-1>-Pollard rho (W = 16, stateless 2-cycle-free negation walk, Brent detection, O(1) RAM).
pub fn solve_ec_pollard_rho_neg_w16(
    curve: &CurveFp,
    q_target: EcPoint,
    rng: &mut SplitMix64,
) -> EcSolverStats {
    let t0 = Instant::now();
    const W: usize = 16;
    let peak_bytes = W * (std::mem::size_of::<EcPoint>() + 16) + 128; // exact O(1) state (< 1 KiB)
    let mut total_ops = 0u64;
    let half_p = curve.p / 2;

    for _salt in 0..32 {
        let mut r_pts = [EcPoint::Inf; W];
        let mut r_a = [0u64; W];
        let mut r_b = [0u64; W];
        for i in 0..W {
            r_a[i] = 1 + rng.next_range(curve.n - 1);
            r_b[i] = 1 + rng.next_range(curve.n - 1);
            r_pts[i] = curve.add(curve.mul(curve.g, r_a[i]), curve.mul(q_target, r_b[i]));
        }

        let hash_x = |pt: EcPoint| -> usize {
            match pt {
                EcPoint::Inf => 0,
                EcPoint::Affine(x, _) => {
                    ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) as usize) & (W - 1)
                }
            }
        };

        let canon = |pt: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64, bool) {
            match pt {
                EcPoint::Inf => (EcPoint::Inf, a, b, false),
                EcPoint::Affine(x, y) => {
                    if y > half_p {
                        (
                            EcPoint::Affine(x, curve.p - y),
                            sub_mod(0, a, curve.n),
                            sub_mod(0, b, curve.n),
                            true,
                        )
                    } else {
                        (pt, a, b, false)
                    }
                }
            }
        };

        // Stateless 2-cycle-free <-1>-step: deterministic pure function of canonical point pt.
        let step_neg = |pt: EcPoint, a: u64, b: u64, ops: &mut u64| -> (EcPoint, u64, u64) {
            let base_idx = hash_x(pt);
            for offset in 0..W {
                let idx = (base_idx + offset) & (W - 1);
                let nxt = curve.add(pt, r_pts[idx]);
                *ops += 1;
                let na = add_mod(a, r_a[idx], curve.n);
                let nb = add_mod(b, r_b[idx], curve.n);
                let (cpt, ca, cb, flipped) = canon(nxt, na, nb);
                // A 2-cycle occurs iff flipped && hash_x(cpt) == idx (since -(pt+R_i) + R_i = -pt -> pt)
                if !(flipped && hash_x(cpt) == idx) {
                    return (cpt, ca, cb);
                }
            }
            let nxt = curve.add(pt, r_pts[base_idx]);
            *ops += 1;
            let (cpt, ca, cb, _) = canon(
                nxt,
                add_mod(a, r_a[base_idx], curve.n),
                add_mod(b, r_b[base_idx], curve.n),
            );
            (cpt, ca, cb)
        };

        let a0 = 1 + rng.next_range(curve.n - 1);
        let b0 = 1 + rng.next_range(curve.n - 1);
        let p0 = curve.add(curve.mul(curve.g, a0), curve.mul(q_target, b0));
        let (mut tp, mut ta, mut tb, _) = canon(p0, a0, b0);
        let (mut hp, mut ha, mut hb) = step_neg(tp, ta, tb, &mut total_ops);
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 16 * ((curve.n as f64).sqrt().ceil() as u64) + 256;
        let mut walk_steps = 1u64;

        while tp != hp && walk_steps < max_steps {
            if power == lam {
                tp = hp;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let nxt = step_neg(hp, ha, hb, &mut total_ops);
            hp = nxt.0;
            ha = nxt.1;
            hb = nxt.2;
            lam += 1;
            walk_steps += 1;
        }
        if tp == hp {
            let db = sub_mod(hb, tb, curve.n);
            if db != 0 {
                let da = sub_mod(ta, ha, curve.n);
                if let Some(inv_db) = inv_mod(db, curve.n) {
                    let k_rec = mul_mod(da, inv_db, curve.n);
                    if curve.mul(curve.g, k_rec) == q_target {
                        return EcSolverStats {
                            ops: total_ops,
                            peak_bytes,
                            wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                            verified: true,
                            extra_count: 1,
                        };
                    }
                }
            }
        }
    }
    EcSolverStats {
        ops: total_ops,
        peak_bytes,
        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
        verified: false,
        extra_count: 0,
    }
}

/// 2) Live 0LP m=2 Semaev S_3 index calculus (|B| = ceil(N^{1/3}), O(N^{2/3}) balanced precomp/harvest/LA).
pub fn solve_ec_0lp_s3_ic(
    curve: &CurveFp,
    q_target: EcPoint,
    slack: usize,
    rng: &mut SplitMix64,
) -> EcSolverStats {
    let t0 = Instant::now();
    let fb_size = (curve.n as f64).cbrt().ceil() as usize;
    let fb = enumerate_fb_distinct_x(curve, fb_size);
    let fb_pts: Vec<EcPoint> = fb.iter().map(|&(x, y)| EcPoint::Affine(x, y)).collect();

    // Precompute pairwise sums P_i + P_j (i <= j) in hash map keyed by x-coordinate (<-1> symmetry!)
    let mut pair_table: HashMap<u64, (usize, usize, u64)> =
        HashMap::with_capacity(fb_size * fb_size);
    let mut ops = 0u64;
    for i in 0..fb_size {
        for j in i..fb_size {
            let s = curve.add(fb_pts[i], fb_pts[j]);
            ops += 1;
            if let EcPoint::Affine(sx, sy) = s {
                pair_table.entry(sx).or_insert((i, j, sy));
            }
        }
    }
    let peak_bytes = pair_table.len() * 40 + fb_size * 24;
    let col_q = fb_size;
    let col_g = fb_size + 1;
    let num_cols = fb_size + 2;
    let target_rels = fb_size + 2 + slack;
    let mut rows: Vec<SparseRow> = Vec::with_capacity(target_rels + 8);
    let mut s3_verified = 0u64;

    let mut r_pts = [EcPoint::Inf; 16];
    let mut r_a = [0u64; 16];
    let mut r_b = [0u64; 16];
    for i in 0..16 {
        r_a[i] = 1 + rng.next_range(curve.n - 2);
        r_b[i] = 1 + rng.next_range(curve.n - 2);
        r_pts[i] = curve.add(curve.mul(curve.g, r_a[i]), curve.mul(q_target, r_b[i]));
    }
    let mut cur_a = 1 + rng.next_range(curve.n - 2);
    let mut cur_b = 1 + rng.next_range(curve.n - 2);
    let mut cur_q = curve.add(curve.mul(curve.g, cur_a), curve.mul(q_target, cur_b));

    loop {
        while rows.len() < target_rels {
            ops += 1;
            if let EcPoint::Affine(qx, qy) = cur_q {
                if let Some(&(i, j, sy)) = pair_table.get(&qx) {
                    // Verify S_3(x(P_i), x(P_j), x(Q_t)) == 0 (mod p)!
                    if curve.semaev_s3(fb[i].0, fb[j].0, qx) == 0 {
                        s3_verified += 1;
                    }
                    // If sy == qy: P_i + P_j = Q_t = [a]G + [b]Q
                    // If sy == p - qy: P_i + P_j = -Q_t = [-a]G + [-b]Q
                    let (ra, rb) = if sy == qy {
                        (cur_a, cur_b)
                    } else {
                        (sub_mod(0, cur_a, curve.n), sub_mod(0, cur_b, curve.n))
                    };
                    let mut entries = Vec::with_capacity(4);
                    entries.push((i, 1));
                    entries.push((j, 1));
                    if rb != 0 {
                        entries.push((col_q, curve.n - rb));
                    }
                    if ra != 0 {
                        entries.push((col_g, curve.n - ra));
                    }
                    let mut row = SparseRow { entries };
                    row.canonicalize(curve.n);
                    if !row.entries.is_empty() {
                        rows.push(row);
                    }
                }
            }
            let idx = (rng.next_u64() as usize) & 15;
            cur_a = add_mod(cur_a, r_a[idx], curve.n);
            cur_b = add_mod(cur_b, r_b[idx], curve.n);
            cur_q = curve.add(cur_q, r_pts[idx]);
        }

        if let Some((z, wops)) = wiedemann_nullspace_mod(&rows, num_cols, col_g, curve.n, rng) {
            ops += wops;
            if let Some(inv_zg) = inv_mod(z[col_g], curve.n) {
                let k_rec = mul_mod(z[col_q], inv_zg, curve.n);
                if curve.mul(curve.g, k_rec) == q_target {
                    return EcSolverStats {
                        ops,
                        peak_bytes,
                        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                        verified: true,
                        extra_count: s3_verified,
                    };
                }
            }
        }
        // Harvest 4 more relations if rank was deficient
        let next_t = rows.len() + 4;
        while rows.len() < next_t {
            ops += 1;
            if let EcPoint::Affine(qx, qy) = cur_q {
                if let Some(&(i, j, sy)) = pair_table.get(&qx) {
                    if curve.semaev_s3(fb[i].0, fb[j].0, qx) == 0 {
                        s3_verified += 1;
                    }
                    let (ra, rb) = if sy == qy {
                        (cur_a, cur_b)
                    } else {
                        (sub_mod(0, cur_a, curve.n), sub_mod(0, cur_b, curve.n))
                    };
                    let mut entries = Vec::with_capacity(4);
                    entries.push((i, 1));
                    entries.push((j, 1));
                    if rb != 0 {
                        entries.push((col_q, curve.n - rb));
                    }
                    if ra != 0 {
                        entries.push((col_g, curve.n - ra));
                    }
                    let mut row = SparseRow { entries };
                    row.canonicalize(curve.n);
                    if !row.entries.is_empty() {
                        rows.push(row);
                    }
                }
            }
            let idx = (rng.next_u64() as usize) & 15;
            cur_a = add_mod(cur_a, r_a[idx], curve.n);
            cur_b = add_mod(cur_b, r_b[idx], curve.n);
            cur_q = curve.add(cur_q, r_pts[idx]);
        }
    }
}

/// 3) Live 1LP optimal |B_L| = N index calculus (|B| = ceil(N^{1/4}), Omega(N^{5/8})).
pub fn solve_ec_1lp_optimal_bl_ic(
    curve: &CurveFp,
    q_target: EcPoint,
    slack: usize,
    rng: &mut SplitMix64,
) -> EcSolverStats {
    let t0 = Instant::now();
    let fb_size = (curve.n as f64).powf(0.25).ceil() as usize;
    let fb = enumerate_fb_distinct_x(curve, fb_size);
    let mut lp_table: HashMap<(u64, u64), (u64, u64, usize)> = HashMap::new();
    let mut merged_rels: Vec<(usize, usize, u64, u64)> = Vec::new();
    let mut ops = 0u64;
    let mut dens = Vec::with_capacity(fb_size);
    let mut prods = Vec::with_capacity(fb_size);
    let mut batch_out = Vec::with_capacity(fb_size);

    let mut r_pts = [EcPoint::Inf; 16];
    let mut r_a = [0u64; 16];
    let mut r_b = [0u64; 16];
    for i in 0..16 {
        r_a[i] = 1 + rng.next_range(curve.n - 2);
        r_b[i] = 1 + rng.next_range(curve.n - 2);
        r_pts[i] = curve.add(curve.mul(curve.g, r_a[i]), curve.mul(q_target, r_b[i]));
    }
    let mut cur_a = 1 + rng.next_range(curve.n - 2);
    let mut cur_b = 1 + rng.next_range(curve.n - 2);
    let mut cur_q = curve.add(curve.mul(curve.g, cur_a), curve.mul(q_target, cur_b));
    let mut next_target = fb_size + slack;

    loop {
        while merged_rels.len() < next_target {
            curve.batch_sub_from(cur_q, &fb, &mut dens, &mut prods, &mut batch_out);
            for (j, &l_pt) in batch_out.iter().enumerate() {
                ops += 1;
                if let EcPoint::Affine(lx, ly) = l_pt {
                    if let Some(&(a0, b0, j0)) = lp_table.get(&(lx, ly)) {
                        let da = sub_mod(a0, cur_a, curve.n);
                        let db = sub_mod(b0, cur_b, curve.n);
                        if j0 != j || db != 0 {
                            merged_rels.push((j0, j, da, db));
                            if merged_rels.len() >= next_target {
                                break;
                            }
                        }
                    } else {
                        lp_table.insert((lx, ly), (cur_a, cur_b, j));
                    }
                }
            }
            let idx = (rng.next_u64() as usize) & 15;
            cur_a = add_mod(cur_a, r_a[idx], curve.n);
            cur_b = add_mod(cur_b, r_b[idx], curve.n);
            cur_q = curve.add(cur_q, r_pts[idx]);
        }
        if let Some((_, wops)) =
            solve_ec_1lp_merged_relations(curve, q_target, fb_size, &merged_rels, rng)
        {
            ops += wops;
            let peak_bytes = lp_table.len() * 48 + merged_rels.len() * 32;
            return EcSolverStats {
                ops,
                peak_bytes,
                wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                verified: true,
                extra_count: merged_rels.len() as u64,
            };
        }
        next_target += 4;
    }
}

/// 4) Degenerate 1LP at |B| = 1, |B_L| = N (literally birthday/BSGS collision: O(sqrt(N)) ops + O(sqrt(N)) RAM).
pub fn solve_ec_1lp_degenerate_b1(
    curve: &CurveFp,
    q_target: EcPoint,
    rng: &mut SplitMix64,
) -> EcSolverStats {
    let t0 = Instant::now();
    let p1 = curve.g; // |B| = 1: B = {G}
    let mut table: HashMap<(u64, u64), (u64, u64)> = HashMap::new();
    let mut ops = 0u64;

    let mut r_pts = [EcPoint::Inf; 16];
    let mut r_a = [0u64; 16];
    let mut r_b = [0u64; 16];
    for i in 0..16 {
        r_a[i] = 1 + rng.next_range(curve.n - 2);
        r_b[i] = 1 + rng.next_range(curve.n - 2);
        r_pts[i] = curve.add(curve.mul(curve.g, r_a[i]), curve.mul(q_target, r_b[i]));
    }
    let mut cur_a = 1 + rng.next_range(curve.n - 2);
    let mut cur_b = 1 + rng.next_range(curve.n - 2);
    let mut cur_q = curve.add(curve.mul(curve.g, cur_a), curve.mul(q_target, cur_b));

    loop {
        let l_pt = curve.sub(cur_q, p1);
        ops += 1;
        if let EcPoint::Affine(lx, ly) = l_pt {
            if let Some(&(a0, b0)) = table.get(&(lx, ly)) {
                let db = sub_mod(cur_b, b0, curve.n);
                if db != 0 {
                    let da = sub_mod(a0, cur_a, curve.n);
                    if let Some(inv_db) = inv_mod(db, curve.n) {
                        let k_rec = mul_mod(da, inv_db, curve.n);
                        if curve.mul(curve.g, k_rec) == q_target {
                            let peak_bytes = table.len() * 40;
                            return EcSolverStats {
                                ops,
                                peak_bytes,
                                wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                                verified: true,
                                extra_count: table.len() as u64,
                            };
                        }
                    }
                }
            } else {
                table.insert((lx, ly), (cur_a, cur_b));
            }
        }
        let idx = (rng.next_u64() as usize) & 15;
        cur_a = add_mod(cur_a, r_a[idx], curve.n);
        cur_b = add_mod(cur_b, r_b[idx], curve.n);
        cur_q = curve.add(cur_q, r_pts[idx]);
    }
}

/// Signed spanning forest for live 2LP EC percolation solver (L_u + L_v = [a]G + [b]Q mod N).
struct Ec2lpSignedForest {
    n: u64,
    adj: Vec<Vec<(usize, u64, u64)>>,
    comp_root: Vec<usize>,
    // log(v) = sign[v] * log(comp_root[v]) + a_of[v] + b_of[v] * k (mod N)
    // sign == 0 means log(v) is fully expressed as a_of[v] + b_of[v]*k!
    sign: Vec<i8>,
    a_of: Vec<u64>,
    b_of: Vec<u64>,
}

impl Ec2lpSignedForest {
    fn new(v: usize, n: u64) -> Self {
        Self {
            n,
            adj: vec![Vec::new(); v],
            comp_root: (0..v).collect(),
            sign: vec![1; v],
            a_of: vec![0; v],
            b_of: vec![0; v],
        }
    }

    fn propagate(&mut self, start: usize, new_root: usize, new_sign: i8, new_a: u64, new_b: u64) {
        self.comp_root[start] = new_root;
        self.sign[start] = new_sign;
        self.a_of[start] = new_a;
        self.b_of[start] = new_b;
        let mut q = VecDeque::new();
        let mut vis = HashSet::new();
        vis.insert(start);
        q.push_back(start);
        while let Some(u) = q.pop_front() {
            let nbrs = self.adj[u].clone();
            for (w, ea, eb) in nbrs {
                if vis.insert(w) {
                    // log(w) = (ea, eb) - log(u)
                    let ws = -self.sign[u];
                    let wa = sub_mod(ea, self.a_of[u], self.n);
                    let wb = sub_mod(eb, self.b_of[u], self.n);
                    self.comp_root[w] = new_root;
                    self.sign[w] = ws;
                    self.a_of[w] = wa;
                    self.b_of[w] = wb;
                    q.push_back(w);
                }
            }
        }
    }

    /// Add edge L_u + L_v = [ea]G + [eb]Q. Returns Some(k_candidate) whenever a cycle solves k!
    fn add_edge(&mut self, u: usize, v: usize, ea: u64, eb: u64) -> Option<u64> {
        let ru = self.comp_root[u];
        let rv = self.comp_root[v];
        if ru != rv {
            let u_known = self.sign[u] == 0;
            let v_known = self.sign[v] == 0;
            if u_known && v_known {
                // a_u + a_v + (b_u + b_v)*k = ea + eb*k
                let da = sub_mod(ea, add_mod(self.a_of[u], self.a_of[v], self.n), self.n);
                let db = sub_mod(add_mod(self.b_of[u], self.b_of[v], self.n), eb, self.n);
                if db != 0 {
                    return inv_mod(db, self.n).map(|inv| mul_mod(da, inv, self.n));
                }
                return None;
            }
            if v_known && !u_known {
                let ua = sub_mod(ea, self.a_of[v], self.n);
                let ub = sub_mod(eb, self.b_of[v], self.n);
                self.propagate(u, rv, 0, ua, ub);
                self.adj[u].push((v, ea, eb));
                self.adj[v].push((u, ea, eb));
            } else {
                let vs = -self.sign[u];
                let va = sub_mod(ea, self.a_of[u], self.n);
                let vb = sub_mod(eb, self.b_of[u], self.n);
                self.propagate(v, ru, vs, va, vb);
                self.adj[u].push((v, ea, eb));
                self.adj[v].push((u, ea, eb));
            }
            return None;
        }
        // Cycle closed in same component!
        let s_sum = self.sign[u] + self.sign[v];
        let da = sub_mod(ea, add_mod(self.a_of[u], self.a_of[v], self.n), self.n);
        let db = sub_mod(eb, add_mod(self.b_of[u], self.b_of[v], self.n), self.n);
        if s_sum == 0 {
            // Even cycle (or both known): 0 = da + db * k => k = -da / db
            if db != 0 {
                return inv_mod(db, self.n)
                    .map(|inv| mul_mod(sub_mod(0, da, self.n), inv, self.n));
            }
            None
        } else {
            // Odd cycle: s_sum * log(ru) = da + db * k => solve log(ru) and anchor component!
            let coeff = if s_sum == 2 { 2 } else { self.n - 2 };
            let inv_c = inv_mod(coeff, self.n)?;
            let ra = mul_mod(da, inv_c, self.n);
            let rb = mul_mod(db, inv_c, self.n);
            self.propagate(ru, ru, 0, ra, rb);
            None
        }
    }
}

/// 5) Live 2LP percolation solver (V = ceil(sqrt(N)), probes L_2 = Q_t - L_1 in B_L until cycle recovers k).
pub fn solve_ec_2lp_percolation_ic(
    curve: &CurveFp,
    q_target: EcPoint,
    rng: &mut SplitMix64,
) -> EcSolverStats {
    let t0 = Instant::now();
    let v_target = (curve.n as f64).sqrt().ceil() as usize;
    let (bl_pts, x_lim) = enumerate_canonical_points(curve, v_target);
    let v_actual = bl_pts.len();
    let mut lookup: Vec<[u32; 2]> = vec![[u32::MAX; 2]; x_lim as usize];
    for (vid, &(px, py)) in bl_pts.iter().enumerate() {
        let slot = usize::from(py > curve.p / 2);
        lookup[px as usize][slot] = vid as u32;
    }
    let mut forest = Ec2lpSignedForest::new(v_actual, curve.n);
    const BATCH: usize = 32;
    let mut lane_q = [EcPoint::Inf; BATCH];
    let mut lane_a = [0u64; BATCH];
    let mut lane_b = [0u64; BATCH];
    let mut lane_step = [EcPoint::Inf; BATCH];
    let mut lane_sa = [0u64; BATCH];
    let mut lane_sb = [0u64; BATCH];
    for i in 0..BATCH {
        lane_a[i] = 1 + rng.next_range(curve.n - 2);
        lane_b[i] = 1 + rng.next_range(curve.n - 2);
        lane_q[i] = curve.add(curve.mul(curve.g, lane_a[i]), curve.mul(q_target, lane_b[i]));
        lane_sa[i] = 1 + rng.next_range(curve.n - 2);
        lane_sb[i] = 1 + rng.next_range(curve.n - 2);
        lane_step[i] = curve.add(
            curve.mul(curve.g, lane_sa[i]),
            curve.mul(q_target, lane_sb[i]),
        );
    }
    let mut dens = [1u64; BATCH];
    let mut prods = [1u64; BATCH];
    let mut u_idx = [0usize; BATCH];
    let mut ops = 0u64;
    let mut edges_added = 0u64;

    loop {
        batch_add_pairs(curve, &mut lane_q, &lane_step, &mut dens, &mut prods);
        for i in 0..BATCH {
            lane_a[i] = add_mod(lane_a[i], lane_sa[i], curve.n);
            lane_b[i] = add_mod(lane_b[i], lane_sb[i], curve.n);
        }
        let mut acc = 1u64;
        for i in 0..BATCH {
            let u = rng.next_range(v_actual as u64) as usize;
            u_idx[i] = u;
            let (px, py) = bl_pts[u];
            let d = match lane_q[i] {
                EcPoint::Inf => 1,
                EcPoint::Affine(qx, qy) => {
                    if qx == px {
                        let ny = if py == 0 { 0 } else { curve.p - py };
                        if add_mod(qy, ny, curve.p) == 0 {
                            1
                        } else {
                            add_mod(qy, qy, curve.p)
                        }
                    } else {
                        sub_mod(px, qx, curve.p)
                    }
                }
            };
            dens[i] = d;
            acc = mul_mod(acc, d, curve.p);
            prods[i] = acc;
        }
        let mut inv_acc = inv_mod(acc, curve.p).unwrap_or(1);
        for i in (0..BATCH).rev() {
            let prev = if i == 0 { 1 } else { prods[i - 1] };
            let inv_i = mul_mod(inv_acc, prev, curve.p);
            inv_acc = mul_mod(inv_acc, dens[i], curve.p);
            dens[i] = inv_i;
        }
        for i in 0..BATCH {
            ops += 1;
            let u = u_idx[i];
            let (px, py) = bl_pts[u];
            let ny = if py == 0 { 0 } else { curve.p - py };
            let l2_pt = match lane_q[i] {
                EcPoint::Inf => EcPoint::Affine(px, ny),
                EcPoint::Affine(qx, qy) => {
                    if qx == px {
                        if add_mod(qy, ny, curve.p) == 0 {
                            EcPoint::Inf
                        } else {
                            let num = add_mod(
                                mul_mod(3, mul_mod(qx, qx, curve.p), curve.p),
                                curve.a,
                                curve.p,
                            );
                            let lam = mul_mod(num, dens[i], curve.p);
                            let x3 = sub_mod(
                                sub_mod(mul_mod(lam, lam, curve.p), qx, curve.p),
                                px,
                                curve.p,
                            );
                            let y3 = sub_mod(
                                mul_mod(lam, sub_mod(qx, x3, curve.p), curve.p),
                                qy,
                                curve.p,
                            );
                            EcPoint::Affine(x3, y3)
                        }
                    } else {
                        let num = sub_mod(ny, qy, curve.p);
                        let lam = mul_mod(num, dens[i], curve.p);
                        let x3 = sub_mod(
                            sub_mod(mul_mod(lam, lam, curve.p), qx, curve.p),
                            px,
                            curve.p,
                        );
                        let y3 = sub_mod(
                            mul_mod(lam, sub_mod(qx, x3, curve.p), curve.p),
                            qy,
                            curve.p,
                        );
                        EcPoint::Affine(x3, y3)
                    }
                }
            };
            if let EcPoint::Affine(x2, y2) = l2_pt {
                if x2 < x_lim {
                    let slot = usize::from(y2 > curve.p / 2);
                    let v_u32 = lookup[x2 as usize][slot];
                    if v_u32 != u32::MAX {
                        let v = v_u32 as usize;
                        if u == v {
                            // 2*L_u = Q_i -> self-loop anchors L_u
                            let inv2 = inv_mod(2, curve.n).unwrap();
                            let ra = mul_mod(lane_a[i], inv2, curve.n);
                            let rb = mul_mod(lane_b[i], inv2, curve.n);
                            if forest.sign[u] == 0 {
                                let da = sub_mod(ra, forest.a_of[u], curve.n);
                                let db = sub_mod(forest.b_of[u], rb, curve.n);
                                if db != 0 {
                                    if let Some(inv_db) = inv_mod(db, curve.n) {
                                        let k_rec = mul_mod(da, inv_db, curve.n);
                                        if curve.mul(curve.g, k_rec) == q_target {
                                            let peak_bytes = v_actual * 64 + x_lim as usize * 8;
                                            return EcSolverStats {
                                                ops,
                                                peak_bytes,
                                                wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                                                verified: true,
                                                extra_count: edges_added,
                                            };
                                        }
                                    }
                                }
                            } else {
                                forest.propagate(u, u, 0, ra, rb);
                            }
                        } else {
                            edges_added += 1;
                            if let Some(k_cand) =
                                forest.add_edge(u, v, lane_a[i], lane_b[i])
                            {
                                if curve.mul(curve.g, k_cand) == q_target {
                                    let peak_bytes = v_actual * 64 + x_lim as usize * 8;
                                    return EcSolverStats {
                                        ops,
                                        peak_bytes,
                                        wall_ms: t0.elapsed().as_secs_f64() * 1e3,
                                        verified: true,
                                        extra_count: edges_added,
                                    };
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// OLS Regression with Exact Student-t 95% Confidence Interval
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

fn t_crit_975(df: usize) -> f64 {
    const TABLE: [(usize, f64); 25] = [
        (1, 12.706),
        (2, 4.303),
        (3, 3.182),
        (4, 2.776),
        (5, 2.571),
        (6, 2.447),
        (7, 2.365),
        (8, 2.306),
        (9, 2.262),
        (10, 2.228),
        (11, 2.201),
        (12, 2.179),
        (14, 2.145),
        (16, 2.120),
        (18, 2.101),
        (20, 2.086),
        (24, 2.064),
        (28, 2.048),
        (30, 2.042),
        (40, 2.021),
        (60, 2.000),
        (80, 1.990),
        (100, 1.984),
        (120, 1.980),
        (1000, 1.962),
    ];
    for &(d, t) in &TABLE {
        if df <= d {
            return t;
        }
    }
    1.96
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let err = ys[i] - (intercept + slope * xs[i]);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = (sse / (df as f64 * sxx)).sqrt();
    let half = t_crit_975(df) * se_slope;
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        ci95_low: slope - half,
        ci95_high: slope + half,
    }
}

// ---------------------------------------------------------------------------
// Unit Tests (fast < 1 s in release mode)
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_er_euler_rank_and_two_core_invariance() {
        let rows = run_panel1a_er_percolation(&[256, 512], &[0.25, 0.50, 1.25], 4, 42);
        assert_eq!(rows.len(), 6);
        for row in &rows {
            assert_eq!(row.euler_verified, 4);
            assert_eq!(row.two_core_invariant_verified, 4);
        }
        // Check sharp giant-component transition between r=0.25 and r=1.25 at V=512
        let sub = rows.iter().find(|r| r.v == 512 && (r.edge_ratio - 0.25).abs() < 1e-9).unwrap();
        let sup = rows.iter().find(|r| r.v == 512 && (r.edge_ratio - 1.25).abs() < 1e-9).unwrap();
        assert!(sub.mean_lcc_frac < 0.08);
        assert!(sup.mean_lcc_frac > 0.80);
        assert!(sup.mean_beta1_over_v > 0.20);
    }

    #[test]
    fn test_fpstar_0lp_1lp_2lp_and_rho_verified() {
        let mut fb_map = HashMap::new();
        fb_map.insert(16, 29);
        fb_map.insert(20, 47);
        fb_map.insert(24, 83);
        let rows = run_panel1b_fpstar_controls(&[16, 20, 24], &fb_map, 6, 101, 102, 103, 104);
        assert_eq!(rows.len(), 3);
        for row in &rows {
            assert!(row.lp0.verified);
            assert!(row.lp1.verified);
            assert!(row.lp2.verified);
            assert!(row.rho_verified);
        }
        // At 24b, 2LP must use fewer trials than 0LP
        assert!(rows[2].lp2.trials < rows[2].lp0.trials);
    }

    #[test]
    fn test_ec_semaev_s3_and_batch_sub_parity() {
        let curves = generate_prime_order_curves(&[12, 14], 777);
        assert_eq!(curves.len(), 2);
        let mut rng = SplitMix64::new(888);
        for &(_, curve) in &curves {
            let pts = enumerate_fb_distinct_x(&curve, 16);
            let q = curve.mul(curve.g, 1 + rng.next_range(curve.n - 2));
            let mut dens = Vec::new();
            let mut prods = Vec::new();
            let mut bout = Vec::new();
            curve.batch_sub_from(q, &pts, &mut dens, &mut prods, &mut bout);
            for (j, &(px, py)) in pts.iter().enumerate() {
                let expected = curve.sub(q, EcPoint::Affine(px, py));
                assert_eq!(bout[j], expected);
                if let (EcPoint::Affine(qx, _), EcPoint::Affine(rx, _)) = (q, expected) {
                    assert_eq!(curve.semaev_s3(px, rx, qx), 0);
                }
            }
        }
    }

    #[test]
    fn test_ec_all_five_solvers_end_to_end() {
        let curves = generate_prime_order_curves(&[12, 14], 999);
        let mut rng = SplitMix64::new(1001);
        for &(_, curve) in &curves {
            let k = 2 + rng.next_range(curve.n - 3);
            let q = curve.mul(curve.g, k);
            let r_rho = solve_ec_pollard_rho_neg_w16(&curve, q, &mut rng);
            let r_0lp = solve_ec_0lp_s3_ic(&curve, q, 4, &mut rng);
            let r_1lp = solve_ec_1lp_optimal_bl_ic(&curve, q, 4, &mut rng);
            let r_b1 = solve_ec_1lp_degenerate_b1(&curve, q, &mut rng);
            let r_2lp = solve_ec_2lp_percolation_ic(&curve, q, &mut rng);
            assert!(r_rho.verified && r_rho.peak_bytes < 1024);
            assert!(r_0lp.verified && r_0lp.extra_count > 0);
            assert!(r_1lp.verified);
            assert!(r_b1.verified);
            assert!(r_2lp.verified);
        }
    }

    #[test]
    fn test_ec_1lp_sweep_and_2lp_cancellation_small() {
        let curves = generate_prime_order_curves(&[12], 555);
        let curve = curves[0].1;
        let mut rng = SplitMix64::new(556);
        let q = curve.mul(curve.g, 137);
        let s1 = run_ec_1lp_sweep(0, 12, &curve, q, 4, &mut rng);
        assert_eq!(s1.len(), 6);
        for row in &s1 {
            assert_eq!(row.relations_verified, row.merged_relations);
        }
        // fullN must require far fewer probes than 1xB
        assert!(s1[5].harvest_probes < s1[0].harvest_probes);

        let s2 = run_ec_2lp_percolation_sweep(0, 12, &curve, q, &[0.5, 1.0], &mut rng);
        assert_eq!(s2.len(), 2);
        for row in &s2 {
            assert_eq!(row.edges_verified, row.total_edges);
            assert!(row.probes_over_n_at_half_v > 0.2 && row.probes_over_n_at_half_v < 1.0);
        }
    }

    #[test]
    fn test_wiedemann_exact_nullspace() {
        let p = 10_007u64;
        // True vector z = [3, 5, 7, 1]
        let z_true = [3u64, 5, 7, 1];
        let mut rows = Vec::new();
        let mut rng = SplitMix64::new(321);
        for _ in 0..8 {
            let c0 = 1 + rng.next_range(p - 1);
            let c1 = 1 + rng.next_range(p - 1);
            let c2 = 1 + rng.next_range(p - 1);
            let sum = add_mod(
                add_mod(mul_mod(c0, z_true[0], p), mul_mod(c1, z_true[1], p), p),
                mul_mod(c2, z_true[2], p),
                p,
            );
            let c3 = sub_mod(0, sum, p);
            let mut r = SparseRow {
                entries: vec![(0, c0), (1, c1), (2, c2), (3, c3)],
            };
            r.canonicalize(p);
            rows.push(r);
        }
        let (z, _) = wiedemann_nullspace_mod(&rows, 4, 3, p, &mut rng).unwrap();
        let inv = inv_mod(z[3], p).unwrap();
        assert_eq!(mul_mod(z[0], inv, p), 3);
        assert_eq!(mul_mod(z[1], inv, p), 5);
        assert_eq!(mul_mod(z[2], inv, p), 7);
    }
}
