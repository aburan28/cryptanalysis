#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet, VecDeque};
use std::time::Instant;

/// Deterministic SplitMix64 PRNG matching `splitmix64-v1` in `SEEDS.json`.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn next_usize(&mut self, bound: usize) -> usize {
        debug_assert!(bound > 0);
        let b = bound as u64;
        let zone = u64::MAX - (u64::MAX % b);
        loop {
            let v = self.next_u64();
            if v < zone {
                return (v % b) as usize;
            }
        }
    }

    #[inline]
    pub fn next_u64_range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(hi_excl > lo);
        let span = hi_excl - lo;
        let zone = u64::MAX - (u64::MAX % span);
        loop {
            let v = self.next_u64();
            if v < zone {
                return lo + (v % span);
            }
        }
    }

    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

/// Exact counted field-operation meter (`ops30 = fmul + 30 * finv`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounter {
    #[inline]
    pub fn ops30(self) -> u64 {
        self.fmul + 30 * self.finv
    }

    #[inline]
    pub fn add_assign(&mut self, other: OpCounter) {
        self.fmul += other.fmul;
        self.finv += other.finv;
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + (m - b)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

#[inline]
pub fn mul_mod_counted(a: u64, b: u64, m: u64, c: &mut OpCounter) -> u64 {
    c.fmul += 1;
    mul_mod(a, b, m)
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = a as i128;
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

#[inline]
pub fn inv_mod_counted(a: u64, m: u64, c: &mut OpCounter) -> Option<u64> {
    c.finv += 1;
    inv_mod(a, m)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for a in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = pow_mod(a % n, d, n);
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

/// Jacobi symbol (a / n) for odd positive n.
pub fn jacobi(mut a: u64, mut n: u64) -> i32 {
    a %= n;
    let mut result = 1i32;
    while a != 0 {
        while (a & 1) == 0 {
            a >>= 1;
            let r = n & 7;
            if r == 3 || r == 5 {
                result = -result;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            result = -result;
        }
        a %= n;
    }
    if n == 1 {
        result
    } else {
        0
    }
}

/// Tonelli-Shanks square root modulo odd prime p.
pub fn sqrt_mod_prime(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if jacobi(n, p) != 1 {
        return None;
    }
    if (p & 3) == 3 {
        return Some(pow_mod(n, (p + 1) >> 2, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while jacobi(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, (q + 1) >> 1, p);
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
    Some(r)
}

/// Affine point on short-Weierstrass curve `y^2 = x^3 + a*x + b (mod p)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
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
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    pub fn canonical_neg(&self, pt: Point) -> (Point, i8) {
        match pt {
            Point::Inf => (Point::Inf, 1),
            Point::Affine(x, y) => {
                if y <= self.p / 2 {
                    (Point::Affine(x, y), 1)
                } else {
                    (Point::Affine(x, self.p - y), -1)
                }
            }
        }
    }

    pub fn add_counted(&self, p1: Point, p2: Point, c: &mut OpCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let x1_sq = mul_mod_counted(x1, x1, self.p, c);
                    let num = add_mod(
                        add_mod(add_mod(x1_sq, x1_sq, self.p), x1_sq, self.p),
                        self.a,
                        self.p,
                    );
                    let den = add_mod(y1, y1, self.p);
                    let Some(inv) = inv_mod_counted(den, self.p, c) else {
                        return Point::Inf;
                    };
                    let lam = mul_mod_counted(num, inv, self.p, c);
                    let lam2 = mul_mod_counted(lam, lam, self.p, c);
                    let x3 = sub_mod(lam2, add_mod(x1, x1, self.p), self.p);
                    let dx = sub_mod(x1, x3, self.p);
                    let y3 = sub_mod(mul_mod_counted(lam, dx, self.p, c), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let Some(inv) = inv_mod_counted(den, self.p, c) else {
                        return Point::Inf;
                    };
                    let lam = mul_mod_counted(num, inv, self.p, c);
                    let lam2 = mul_mod_counted(lam, lam, self.p, c);
                    let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                    let dx = sub_mod(x1, x3, self.p);
                    let y3 = sub_mod(mul_mod_counted(lam, dx, self.p, c), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = OpCounter::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn scalar_mul_counted(&self, pt: Point, mut k: u64, c: &mut OpCounter) -> Point {
        let mut acc = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_counted(acc, base, c);
            }
            base = self.add_counted(base, base, c);
            k >>= 1;
        }
        acc
    }

    pub fn scalar_mul(&self, pt: Point, k: u64) -> Point {
        let mut dummy = OpCounter::default();
        self.scalar_mul_counted(pt, k, &mut dummy)
    }

    /// Coordinate-only factor base `B_x = { P : x(P) < M, y(P) <= p/2 }` of exact size `size`.
    pub fn coordinate_factor_base(&self, size: usize) -> (Vec<Point>, u64) {
        let mut fb = Vec::with_capacity(size);
        let mut max_x = 0u64;
        for x in 0..self.p {
            let x2 = mul_mod(x, x, self.p);
            let x3 = mul_mod(x2, x, self.p);
            let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(r) = sqrt_mod_prime(rhs, self.p) {
                if r == 0 {
                    continue; // skip 2-torsion (none on prime order anyway)
                }
                let y = r.min(self.p - r);
                fb.push(Point::Affine(x, y));
                max_x = x;
                if fb.len() == size {
                    break;
                }
            }
        }
        (fb, max_x + 1)
    }
}

/// Exact order of `E: y^2 = x^3 + a*x + b (mod p)` via BSGS inside the Hasse interval.
pub fn curve_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    // Find a random affine point on the curve
    let temp = Curve {
        p,
        a,
        b,
        order: 0,
        g: Point::Inf,
    };
    let mut pt = Point::Inf;
    for _ in 0..200 {
        let x = rng.next_u64_range(0, p);
        let rhs = add_mod(
            add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(a, x, p), p),
            b,
            p,
        );
        if let Some(y) = sqrt_mod_prime(rhs, p) {
            if y != 0 {
                pt = Point::Affine(x, y.min(p - y));
                break;
            }
        }
    }
    if pt == Point::Inf {
        return None;
    }
    let hasse = (2.0 * (p as f64).sqrt()).ceil() as u64 + 1;
    let lo = (p + 1).saturating_sub(hasse);
    let hi = p + 1 + hasse;
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt().ceil() as u64).max(1);

    // Baby steps: j*pt for j in 0..m
    let mut baby: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        if let Point::Affine(x, y) = cur {
            baby.entry(x).or_default().push((y, j));
        } else {
            baby.entry(u64::MAX).or_default().push((0, j));
        }
        cur = temp.add(cur, pt);
    }
    let step = temp.scalar_mul(pt, m);
    let mut giant = temp.scalar_mul(pt, lo);
    let mut candidates = Vec::new();
    let max_i = span / m + 2;
    for i in 0..=max_i {
        let base_k = lo + i * m;
        match giant {
            Point::Inf => {
                if base_k >= lo && base_k <= hi {
                    candidates.push(base_k);
                }
            }
            Point::Affine(x, y) => {
                if let Some(list) = baby.get(&x) {
                    for &(by, j) in list {
                        if by == y {
                            let cand = base_k.saturating_sub(j);
                            if cand >= lo && cand <= hi && temp.scalar_mul(pt, cand) == Point::Inf {
                                candidates.push(cand);
                            }
                        } else if add_mod(by, y, p) == 0 {
                            let cand = base_k + j;
                            if cand >= lo && cand <= hi && temp.scalar_mul(pt, cand) == Point::Inf {
                                candidates.push(cand);
                            }
                        }
                    }
                }
            }
        }
        giant = temp.add(giant, step);
    }
    candidates.sort_unstable();
    candidates.dedup();
    // Keep only primes in Hasse interval where [cand]pt == Inf; for p >= 2048,
    // a prime N in [p+1-2sqrt(p), p+1+2sqrt(p)] has 2*N > hi, so N is uniquely the group order!
    for n in candidates {
        if n > 4 * hasse && is_prime_u64(n) && n != p {
            return Some((n, pt));
        }
    }
    None
}

/// Generate a deterministic non-anomalous, non-CM (`j != 0, 1728`) prime-order curve of exact bit-length `bits`.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let p = rng.next_u64_range(lo, hi) | 1;
        if !is_prime_u64(p) {
            continue;
        }
        for _ in 0..64 {
            let a = rng.next_u64_range(1, p);
            let b = rng.next_u64_range(1, p);
            // Discriminant: 4 a^3 + 27 b^2 != 0 (mod p); since a != 0 and b != 0, j != 0 and j != 1728
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            if let Some((order, g)) = curve_order_bsgs(p, a, b, rng) {
                let c = Curve { p, a, b, order, g };
                if c.is_on_curve(g) && c.scalar_mul(g, order) == Point::Inf {
                    return c;
                }
            }
        }
    }
}

/// Simple `k`-uniform signed hyperedge (`k in {2, 3, 4}`) with strictly sorted vertices.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct HyperEdge {
    pub k: usize,
    pub verts: [usize; 4],
    pub signs: [i8; 4],
}

impl HyperEdge {
    pub fn key(&self) -> [usize; 4] {
        let mut out = [usize::MAX; 4];
        out[..self.k].copy_from_slice(&self.verts[..self.k]);
        out
    }

    pub fn to_sparse_row(&self, modulus: u64) -> Vec<(u32, u64)> {
        let mut row = Vec::with_capacity(self.k);
        for i in 0..self.k {
            let val = if self.signs[i] >= 0 { 1 } else { modulus - 1 };
            row.push((self.verts[i] as u32, val));
        }
        row
    }
}

#[derive(Clone, Debug)]
pub struct TwoCoreResult {
    pub n: usize,
    pub m: usize,
    pub core_verts: usize,
    pub core_edges: usize,
    pub v_frac: f64,
    pub e_frac: f64,
    pub peeled_edges: usize,
    pub core_edge_indices: Vec<usize>,
}

/// Exact `2`-core leaf peeling (`SGE` degree-`1` singleton elimination).
pub fn two_core_peel(n: usize, edges: &[HyperEdge]) -> TwoCoreResult {
    let m = edges.len();
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut deg = vec![0usize; n];
    for (ei, e) in edges.iter().enumerate() {
        for &v in &e.verts[..e.k] {
            adj[v].push(ei);
            deg[v] += 1;
        }
    }
    let mut vert_alive = vec![true; n];
    let mut edge_alive = vec![true; m];
    let mut queue = VecDeque::new();
    for v in 0..n {
        if deg[v] == 0 {
            vert_alive[v] = false;
        } else if deg[v] == 1 {
            queue.push_back(v);
        }
    }
    let mut peeled_edges = 0usize;
    while let Some(v) = queue.pop_front() {
        if !vert_alive[v] || deg[v] != 1 {
            continue;
        }
        vert_alive[v] = false;
        deg[v] = 0;
        let mut found_edge = None;
        for &ei in &adj[v] {
            if edge_alive[ei] {
                found_edge = Some(ei);
                break;
            }
        }
        if let Some(ei) = found_edge {
            edge_alive[ei] = false;
            peeled_edges += 1;
            let e = &edges[ei];
            for &u in &e.verts[..e.k] {
                if u != v && vert_alive[u] {
                    deg[u] -= 1;
                    if deg[u] == 1 {
                        queue.push_back(u);
                    } else if deg[u] == 0 {
                        vert_alive[u] = false;
                    }
                }
            }
        }
    }
    let core_verts = vert_alive.iter().filter(|&&a| a).count();
    let core_edge_indices: Vec<usize> = (0..m).filter(|&ei| edge_alive[ei]).collect();
    let core_edges = core_edge_indices.len();
    TwoCoreResult {
        n,
        m,
        core_verts,
        core_edges,
        v_frac: if n > 0 { core_verts as f64 / n as f64 } else { 0.0 },
        e_frac: if m > 0 { core_edges as f64 / m as f64 } else { 0.0 },
        peeled_edges,
        core_edge_indices,
    }
}

type PivotEntry = (Vec<(u32, u64)>, Vec<(usize, u64)>);

/// Fast exact sparse-pivot Gaussian elimination over prime field `F_N`.
/// Returns `(rank, row_kernel_witnesses, la_op_counter)`.
pub fn exact_fn_rank_and_kernel(
    n_cols: usize,
    rows: &[Vec<(u32, u64)>],
    modulus: u64,
    track_kernel: bool,
) -> (usize, Vec<Vec<(usize, u64)>>, OpCounter) {
    let mut counter = OpCounter::default();
    if rows.is_empty() || n_cols == 0 {
        return (0, Vec::new(), counter);
    }
    let mut pivots: Vec<Option<PivotEntry>> = vec![None; n_cols];
    let mut work = vec![0u64; n_cols];
    let mut touched: Vec<u32> = Vec::with_capacity(64);
    let mut comb_work: Vec<u64> = if track_kernel {
        vec![0u64; rows.len()]
    } else {
        Vec::new()
    };
    let mut comb_touched: Vec<usize> = Vec::new();
    let mut rank = 0usize;
    let mut kernels: Vec<Vec<(usize, u64)>> = Vec::new();

    for (ri, row) in rows.iter().enumerate() {
        touched.clear();
        for &(col, val) in row {
            let c = col as usize;
            let v = val % modulus;
            if v != 0 {
                if work[c] == 0 {
                    touched.push(col);
                }
                work[c] = add_mod(work[c], v, modulus);
            }
        }
        if track_kernel {
            comb_touched.clear();
            comb_work[ri] = 1;
            comb_touched.push(ri);
        }

        // Process minimum nonzero column repeatedly
        let mut pivot_col: Option<usize> = None;
        loop {
            let mut min_col = u32::MAX;
            for &col in &touched {
                if work[col as usize] != 0 && col < min_col {
                    min_col = col;
                }
            }
            if min_col == u32::MAX {
                break;
            }
            let mc = min_col as usize;
            if let Some((ref piv_row, ref piv_comb)) = pivots[mc] {
                let factor = work[mc];
                work[mc] = 0;
                for &(pc, pv) in piv_row {
                    let pcu = pc as usize;
                    let prod = mul_mod_counted(factor, pv, modulus, &mut counter);
                    let was_zero = work[pcu] == 0;
                    work[pcu] = sub_mod(work[pcu], prod, modulus);
                    if was_zero && work[pcu] != 0 {
                        touched.push(pc);
                    }
                }
                if track_kernel {
                    for &(pri, prv) in piv_comb {
                        let prod = mul_mod_counted(factor, prv, modulus, &mut counter);
                        let was_zero = comb_work[pri] == 0;
                        comb_work[pri] = sub_mod(comb_work[pri], prod, modulus);
                        if was_zero && comb_work[pri] != 0 {
                            comb_touched.push(pri);
                        }
                    }
                }
            } else {
                pivot_col = Some(mc);
                break;
            }
        }

        if let Some(mc) = pivot_col {
            let lead = work[mc];
            let inv = inv_mod_counted(lead, modulus, &mut counter).expect("prime modulus");
            work[mc] = 0;
            let mut norm_row = Vec::new();
            touched.sort_unstable();
            touched.dedup();
            for &col in &touched {
                let c = col as usize;
                let v = work[c];
                if v != 0 {
                    let nv = mul_mod_counted(v, inv, modulus, &mut counter);
                    norm_row.push((col, nv));
                    work[c] = 0;
                }
            }
            let norm_comb = if track_kernel {
                let mut nc = Vec::new();
                comb_touched.sort_unstable();
                comb_touched.dedup();
                for &idx in &comb_touched {
                    let v = comb_work[idx];
                    if v != 0 {
                        nc.push((idx, mul_mod_counted(v, inv, modulus, &mut counter)));
                        comb_work[idx] = 0;
                    }
                }
                nc
            } else {
                Vec::new()
            };
            pivots[mc] = Some((norm_row, norm_comb));
            rank += 1;
        } else {
            for &col in &touched {
                work[col as usize] = 0;
            }
            if track_kernel {
                let mut wit = Vec::new();
                comb_touched.sort_unstable();
                comb_touched.dedup();
                for &idx in &comb_touched {
                    let v = comb_work[idx];
                    if v != 0 {
                        wit.push((idx, v));
                        comb_work[idx] = 0;
                    }
                }
                if !wit.is_empty() {
                    kernels.push(wit);
                }
            }
        }
    }

    (rank, kernels, counter)
}

/// Exact row-nullity via `2`-core peeling followed by sparse-pivot `F_N`-rank on `H_core`.
pub fn two_core_fn_nullity(
    n: usize,
    edges: &[HyperEdge],
    modulus: u64,
) -> (TwoCoreResult, usize, usize, OpCounter) {
    let tc = two_core_peel(n, edges);
    if tc.core_edges == 0 {
        return (tc, edges.len(), 0, OpCounter::default());
    }
    // Remap active core vertices densely into 0..core_verts
    let mut vmap = vec![u32::MAX; n];
    let mut next_id = 0u32;
    let mut core_rows = Vec::with_capacity(tc.core_edges);
    for &ei in &tc.core_edge_indices {
        let e = &edges[ei];
        let mut row = Vec::with_capacity(e.k);
        for i in 0..e.k {
            let v = e.verts[i];
            if vmap[v] == u32::MAX {
                vmap[v] = next_id;
                next_id += 1;
            }
            let val = if e.signs[i] >= 0 { 1 } else { modulus - 1 };
            row.push((vmap[v], val));
        }
        row.sort_unstable_by_key(|&(c, _)| c);
        core_rows.push(row);
    }
    let (core_rank, _, la_ops) = exact_fn_rank_and_kernel(next_id as usize, &core_rows, modulus, false);
    let total_rank = tc.peeled_edges + core_rank;
    let row_nullity = tc.core_edges - core_rank;
    (tc, total_rank, row_nullity, la_ops)
}

/// Degree-distribution and top-15% clique-overlap concentration statistics.
#[derive(Clone, Copy, Debug)]
pub struct DegreeCliqueStats {
    pub mean_deg: f64,
    pub var_deg: f64,
    pub fano: f64,
    pub max_deg: usize,
    pub f15_clique_conc: f64,
}

pub fn degree_and_clique_stats(n: usize, k: usize, edges: &[HyperEdge]) -> DegreeCliqueStats {
    let mut deg = vec![0usize; n];
    for e in edges {
        for &v in &e.verts[..e.k] {
            deg[v] += 1;
        }
    }
    let mean_deg = deg.iter().sum::<usize>() as f64 / n as f64;
    let var_deg = deg
        .iter()
        .map(|&d| {
            let diff = d as f64 - mean_deg;
            diff * diff
        })
        .sum::<f64>()
        / n as f64;
    let fano = if mean_deg > 0.0 {
        var_deg / mean_deg
    } else {
        0.0
    };
    let max_deg = deg.iter().copied().max().unwrap_or(0);

    // Top 15% highest-degree vertices
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_unstable_by(|&a, &b| deg[b].cmp(&deg[a]).then_with(|| a.cmp(&b)));
    let c15 = ((0.15 * n as f64).floor() as usize).max(k);
    let mut in_top = vec![false; n];
    for &v in &order[..c15.min(n)] {
        in_top[v] = true;
    }
    let inside = edges
        .iter()
        .filter(|e| e.verts[..e.k].iter().all(|&v| in_top[v]))
        .count();
    let f15_clique_conc = if !edges.is_empty() {
        inside as f64 / edges.len() as f64
    } else {
        0.0
    };
    DegreeCliqueStats {
        mean_deg,
        var_deg,
        fano,
        max_deg,
        f15_clique_conc,
    }
}

/// Sample a uniform random simple `k`-uniform signed hypergraph `H_k(n, m)`.
pub fn sample_uniform_hypergraph(
    n: usize,
    m: usize,
    k: usize,
    rng: &mut SplitMix64,
) -> Vec<HyperEdge> {
    let mut seen: HashSet<[usize; 4]> = HashSet::with_capacity(m * 2);
    let mut edges = Vec::with_capacity(m);
    while edges.len() < m {
        let mut verts = [0usize; 4];
        for i in 0..k {
            loop {
                let v = rng.next_usize(n);
                if !verts[..i].contains(&v) {
                    verts[i] = v;
                    break;
                }
            }
        }
        verts[..k].sort_unstable();
        let mut key = [usize::MAX; 4];
        key[..k].copy_from_slice(&verts[..k]);
        if seen.insert(key) {
            let mut signs = [1i8; 4];
            for s in &mut signs[..k] {
                *s = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
            }
            edges.push(HyperEdge { k, verts, signs });
        }
    }
    edges
}

/// Sample a planted subgroup-clique `k`-uniform signed hypergraph:
/// fraction `clique_edge_prob` of edges lie entirely inside `C = 0..c_size`.
pub fn sample_planted_clique_hypergraph(
    n: usize,
    m: usize,
    k: usize,
    clique_size: usize,
    clique_edge_prob: f64,
    rng: &mut SplitMix64,
) -> Vec<HyperEdge> {
    let mut seen: HashSet<[usize; 4]> = HashSet::with_capacity(m * 2);
    let mut edges = Vec::with_capacity(m);
    while edges.len() < m {
        let in_clique = rng.next_f64() < clique_edge_prob;
        let pool = if in_clique { clique_size } else { n };
        let mut verts = [0usize; 4];
        for i in 0..k {
            loop {
                let v = rng.next_usize(pool);
                if !verts[..i].contains(&v) {
                    verts[i] = v;
                    break;
                }
            }
        }
        verts[..k].sort_unstable();
        let mut key = [usize::MAX; 4];
        key[..k].copy_from_slice(&verts[..k]);
        if seen.insert(key) {
            let mut signs = [1i8; 4];
            for s in &mut signs[..k] {
                *s = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
            }
            edges.push(HyperEdge { k, verts, signs });
        }
    }
    edges
}

/// Lossless chained multi-map `T_2` storing ALL `2 * C(|B|, 2)` pairwise sums `P_u ± P_v`
/// keyed by canonical `x`-abscissa so relation harvesting has ZERO vertex-index bias.
#[derive(Clone, Copy, Debug)]
struct PairEntry {
    u: u16,
    v: u16,
    sign_v: i8,   // +1 for P_u + P_v, -1 for P_u - P_v
    canon_y: u64, // y of (P_u + sign_v * P_v)
}

pub struct PairSumTable {
    buckets: HashMap<u64, Vec<PairEntry>>,
    pub total_entries: usize,
    pub peak_bytes: usize,
}

impl PairSumTable {
    pub fn build(curve: &Curve, fb: &[Point], ops: &mut OpCounter) -> Self {
        let n = fb.len();
        let cap = n * n;
        let mut buckets: HashMap<u64, Vec<PairEntry>> = HashMap::with_capacity(cap / 2 + 16);
        let mut total_entries = 0usize;
        for u in 0..n {
            for v in (u + 1)..n {
                for sign_v in [1i8, -1i8] {
                    let pv = if sign_v > 0 {
                        fb[v]
                    } else {
                        curve.neg(fb[v])
                    };
                    let sum = curve.add_counted(fb[u], pv, ops);
                    if let Point::Affine(x, y) = sum {
                        buckets.entry(x).or_default().push(PairEntry {
                            u: u as u16,
                            v: v as u16,
                            sign_v,
                            canon_y: y,
                        });
                        total_entries += 1;
                    }
                }
            }
        }
        let peak_bytes = buckets.len() * (std::mem::size_of::<u64>() + std::mem::size_of::<Vec<PairEntry>>())
            + total_entries * std::mem::size_of::<PairEntry>();
        Self {
            buckets,
            total_entries,
            peak_bytes,
        }
    }
}

/// Verify that a signed relation `sum_j signs[j] * fb[verts[j]] == target` holds identically on `E(F_p)`.
pub fn verify_curve_relation(curve: &Curve, fb: &[Point], edge: &HyperEdge, target: Point) -> bool {
    // Verify strictly sorted distinct vertices
    for i in 1..edge.k {
        if edge.verts[i] <= edge.verts[i - 1] {
            return false;
        }
    }
    let mut acc = Point::Inf;
    for i in 0..edge.k {
        let p = if edge.signs[i] > 0 {
            fb[edge.verts[i]]
        } else {
            curve.neg(fb[edge.verts[i]])
        };
        acc = curve.add(acc, p);
    }
    acc == target
}

/// Harvest `target_edges` genuine, 100%-verified, unbiased simple `k = 3` (`S_4`) relations on `E(F_p)`.
pub fn harvest_live_k3_relations(
    curve: &Curve,
    q_target: Point,
    fb: &[Point],
    t2: &PairSumTable,
    target_edges: usize,
    rng: &mut SplitMix64,
) -> (Vec<HyperEdge>, usize) {
    let n = fb.len();
    let mut edges = Vec::with_capacity(target_edges);
    let mut seen: HashSet<[usize; 4]> = HashSet::with_capacity(target_edges * 2);
    let mut verified_count = 0usize;
    let mut perm: Vec<usize> = (0..n).collect();

    while edges.len() < target_edges {
        let a = rng.next_u64_range(1, curve.order);
        let b = rng.next_u64_range(1, curve.order);
        let qi = curve.add(curve.scalar_mul(curve.g, a), curve.scalar_mul(q_target, b));
        if qi == Point::Inf {
            continue;
        }
        // Random starting offset & stride coprime to n (or Fisher-Yates prefix) for unbiased vertex choice
        let mut found: Option<HyperEdge> = None;
        for step in 0..n {
            let swap_idx = step + rng.next_usize(n - step);
            perm.swap(step, swap_idx);
            let w = perm[step];
            let first_sign = if (rng.next_u64() & 1) == 0 { 1i8 } else { -1i8 };
            for sign_w in [first_sign, -first_sign] {
                // Want: sigma_u P_u + sigma_v P_v + sign_w P_w = Q_i  =>  sigma_u P_u + sigma_v P_v = Q_i - sign_w P_w
                let sub_pw = if sign_w > 0 {
                    curve.neg(fb[w])
                } else {
                    fb[w]
                };
                let rem = curve.add(qi, sub_pw);
                let Point::Affine(rx, ry) = rem else {
                    continue;
                };
                if let Some(list) = t2.buckets.get(&rx) {
                    // Collect all disjoint candidates in this bucket and pick uniformly at random
                    let mut cands: Vec<HyperEdge> = Vec::new();
                    for ent in list {
                        let u = ent.u as usize;
                        let v = ent.v as usize;
                        if u == w || v == w {
                            continue;
                        }
                        let flip = if ent.canon_y == ry {
                            1i8
                        } else if add_mod(ent.canon_y, ry, curve.p) == 0 {
                            -1i8
                        } else {
                            continue;
                        };
                        let mut pairs = [(u, flip), (v, flip * ent.sign_v), (w, sign_w)];
                        pairs.sort_unstable_by_key(|&(idx, _)| idx);
                        let edge = HyperEdge {
                            k: 3,
                            verts: [pairs[0].0, pairs[1].0, pairs[2].0, 0],
                            signs: [pairs[0].1, pairs[1].1, pairs[2].1, 0],
                        };
                        if !seen.contains(&edge.key()) {
                            cands.push(edge);
                        }
                    }
                    if !cands.is_empty() {
                        let pick = cands[rng.next_usize(cands.len())];
                        assert!(
                            verify_curve_relation(curve, fb, &pick, qi),
                            "k=3 relation curve verification failed"
                        );
                        verified_count += 1;
                        found = Some(pick);
                        break;
                    }
                }
            }
            if found.is_some() {
                break;
            }
        }
        if let Some(e) = found {
            seen.insert(e.key());
            edges.push(e);
        }
    }
    (edges, verified_count)
}

/// Harvest `target_edges` genuine, 100%-verified, unbiased simple `k = 4` (`S_5`) relations on `E(F_p)`.
pub fn harvest_live_k4_relations(
    curve: &Curve,
    q_target: Point,
    fb: &[Point],
    t2: &PairSumTable,
    target_edges: usize,
    rng: &mut SplitMix64,
) -> (Vec<HyperEdge>, usize) {
    let n = fb.len();
    let mut edges = Vec::with_capacity(target_edges);
    let mut seen: HashSet<[usize; 4]> = HashSet::with_capacity(target_edges * 2);
    let mut verified_count = 0usize;

    while edges.len() < target_edges {
        let a = rng.next_u64_range(1, curve.order);
        let b = rng.next_u64_range(1, curve.order);
        let qi = curve.add(curve.scalar_mul(curve.g, a), curve.scalar_mul(q_target, b));
        if qi == Point::Inf {
            continue;
        }
        let mut found: Option<HyperEdge> = None;
        for _ in 0..64 {
            let v3 = rng.next_usize(n);
            let mut v4 = rng.next_usize(n - 1);
            if v4 >= v3 {
                v4 += 1;
            }
            let s3 = if (rng.next_u64() & 1) == 0 { 1i8 } else { -1i8 };
            let s4 = if (rng.next_u64() & 1) == 0 { 1i8 } else { -1i8 };
            let sub3 = if s3 > 0 { curve.neg(fb[v3]) } else { fb[v3] };
            let sub4 = if s4 > 0 { curve.neg(fb[v4]) } else { fb[v4] };
            let rem = curve.add(curve.add(qi, sub3), sub4);
            let Point::Affine(rx, ry) = rem else {
                continue;
            };
            if let Some(list) = t2.buckets.get(&rx) {
                let mut cands: Vec<HyperEdge> = Vec::new();
                for ent in list {
                    let u = ent.u as usize;
                    let v = ent.v as usize;
                    if u == v3 || u == v4 || v == v3 || v == v4 {
                        continue;
                    }
                    let flip = if ent.canon_y == ry {
                        1i8
                    } else if add_mod(ent.canon_y, ry, curve.p) == 0 {
                        -1i8
                    } else {
                        continue;
                    };
                    let mut quad = [
                        (u, flip),
                        (v, flip * ent.sign_v),
                        (v3, s3),
                        (v4, s4),
                    ];
                    quad.sort_unstable_by_key(|&(idx, _)| idx);
                    let edge = HyperEdge {
                        k: 4,
                        verts: [quad[0].0, quad[1].0, quad[2].0, quad[3].0],
                        signs: [quad[0].1, quad[1].1, quad[2].1, quad[3].1],
                    };
                    if !seen.contains(&edge.key()) {
                        cands.push(edge);
                    }
                }
                if !cands.is_empty() {
                    let pick = cands[rng.next_usize(cands.len())];
                    assert!(
                        verify_curve_relation(curve, fb, &pick, qi),
                        "k=4 relation curve verification failed"
                    );
                    verified_count += 1;
                    found = Some(pick);
                    break;
                }
            }
        }
        if let Some(e) = found {
            seen.insert(e.key());
            edges.push(e);
        }
    }
    (edges, verified_count)
}

#[derive(Clone, Debug)]
pub struct IcSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub rels_at_solve: usize,
    pub r_solve: f64,
    pub r_full: f64,
    pub core_v_frac_at_solve: f64,
    pub core_e_frac_at_solve: f64,
    pub harvest_ops: OpCounter,
    pub la_ops: OpCounter,
    pub total_ops: OpCounter,
    pub wall_ms: f64,
    pub peak_bytes: usize,
}

/// Try to recover `k` from `edges` (with `a_vec`, `b_vec`) via `2`-core peeling + `F_N` row kernel.
fn try_solve_from_relations(
    curve: &Curve,
    q_target: Point,
    fb_size: usize,
    edges: &[HyperEdge],
    a_vec: &[u64],
    b_vec: &[u64],
) -> (Option<u64>, TwoCoreResult, usize, OpCounter) {
    let tc = two_core_peel(fb_size, edges);
    if tc.core_edges == 0 {
        return (None, tc, edges.len(), OpCounter::default());
    }
    let mut vmap = vec![u32::MAX; fb_size];
    let mut next_id = 0u32;
    let mut core_rows = Vec::with_capacity(tc.core_edges);
    for &ei in &tc.core_edge_indices {
        let e = &edges[ei];
        let mut row = Vec::with_capacity(e.k);
        for i in 0..e.k {
            let v = e.verts[i];
            if vmap[v] == u32::MAX {
                vmap[v] = next_id;
                next_id += 1;
            }
            let val = if e.signs[i] >= 0 { 1 } else { curve.order - 1 };
            row.push((vmap[v], val));
        }
        row.sort_unstable_by_key(|&(c, _)| c);
        core_rows.push(row);
    }
    let (core_rank, kernels, la_ops) =
        exact_fn_rank_and_kernel(next_id as usize, &core_rows, curve.order, true);
    let total_rank = tc.peeled_edges + core_rank;
    for wit in &kernels {
        let mut sum_a = 0u64;
        let mut sum_b = 0u64;
        for &(local_idx, coeff) in wit {
            let orig_ei = tc.core_edge_indices[local_idx];
            sum_a = add_mod(sum_a, mul_mod(coeff, a_vec[orig_ei], curve.order), curve.order);
            sum_b = add_mod(sum_b, mul_mod(coeff, b_vec[orig_ei], curve.order), curve.order);
        }
        if sum_b != 0 {
            let inv_b = inv_mod(sum_b, curve.order).expect("prime order");
            let neg_a = if sum_a == 0 { 0 } else { curve.order - sum_a };
            let k_rec = mul_mod(neg_a, inv_b, curve.order);
            if curve.scalar_mul(curve.g, k_rec) == q_target {
                return (Some(k_rec), tc, total_rank, la_ops);
            }
        }
    }
    (None, tc, total_rank, la_ops)
}

/// Live `m = 3` (`S_4`) MITM Index Calculus ECDLP solver (100% counted `ops30`, verified `[k_rec]G == Q`).
pub fn solve_ecdlp_s4_ic_m3(
    curve: &Curve,
    q_target: Point,
    fb_size: usize,
    rng: &mut SplitMix64,
) -> IcSolveResult {
    let t0 = Instant::now();
    let mut harvest_ops = OpCounter::default();
    let (fb, _) = curve.coordinate_factor_base(fb_size);
    let n = fb.len();
    let t2 = PairSumTable::build(curve, &fb, &mut harvest_ops);

    let mut edges: Vec<HyperEdge> = Vec::with_capacity(n + 32);
    let mut a_vec: Vec<u64> = Vec::with_capacity(n + 32);
    let mut b_vec: Vec<u64> = Vec::with_capacity(n + 32);
    let mut seen: HashSet<[usize; 4]> = HashSet::with_capacity(n * 2);
    let mut perm: Vec<usize> = (0..n).collect();

    let mut solved: Option<(u64, usize, TwoCoreResult, OpCounter, OpCounter)> = None;
    let mut total_la_ops = OpCounter::default();
    let mut full_rels = 0usize;

    // Incremental randomized target generator (1 EC add per trial, matching s3_ic_m2)
    let mut cur_a = rng.next_u64_range(1, curve.order);
    let mut cur_b = rng.next_u64_range(1, curve.order);
    let mut cur_q = curve.add_counted(
        curve.scalar_mul_counted(curve.g, cur_a, &mut harvest_ops),
        curve.scalar_mul_counted(q_target, cur_b, &mut harvest_ops),
        &mut harvest_ops,
    );
    let step_a1 = rng.next_u64_range(1, curve.order);
    let step_b1 = rng.next_u64_range(1, curve.order);
    let step_pt1 = curve.add_counted(
        curve.scalar_mul_counted(curve.g, step_a1, &mut harvest_ops),
        curve.scalar_mul_counted(q_target, step_b1, &mut harvest_ops),
        &mut harvest_ops,
    );
    let step_a2 = rng.next_u64_range(1, curve.order);
    let step_b2 = rng.next_u64_range(1, curve.order);
    let step_pt2 = curve.add_counted(
        curve.scalar_mul_counted(curve.g, step_a2, &mut harvest_ops),
        curve.scalar_mul_counted(q_target, step_b2, &mut harvest_ops),
        &mut harvest_ops,
    );

    // Harvest relations until both ECDLP solved AND full rank `n` (all |B| factor-base logs) achieved
    let max_rels = (n as f64 * 1.45).ceil() as usize + 16;
    while edges.len() < max_rels {
        if (rng.next_u64() & 1) == 0 {
            cur_a = add_mod(cur_a, step_a1, curve.order);
            cur_b = add_mod(cur_b, step_b1, curve.order);
            cur_q = curve.add_counted(cur_q, step_pt1, &mut harvest_ops);
        } else {
            cur_a = add_mod(cur_a, step_a2, curve.order);
            cur_b = add_mod(cur_b, step_b2, curve.order);
            cur_q = curve.add_counted(cur_q, step_pt2, &mut harvest_ops);
        }
        let a = cur_a;
        let b = cur_b;
        let qi = cur_q;
        if qi == Point::Inf {
            continue;
        }
        let mut found: Option<HyperEdge> = None;
        for step in 0..n {
            let swap_idx = step + rng.next_usize(n - step);
            perm.swap(step, swap_idx);
            let w = perm[step];
            let first_sign = if (rng.next_u64() & 1) == 0 { 1i8 } else { -1i8 };
            for sign_w in [first_sign, -first_sign] {
                let sub_pw = if sign_w > 0 {
                    curve.neg(fb[w])
                } else {
                    fb[w]
                };
                let rem = curve.add_counted(qi, sub_pw, &mut harvest_ops);
                let Point::Affine(rx, ry) = rem else {
                    continue;
                };
                if let Some(list) = t2.buckets.get(&rx) {
                    for ent in list {
                        let u = ent.u as usize;
                        let v = ent.v as usize;
                        if u == w || v == w {
                            continue;
                        }
                        let flip = if ent.canon_y == ry {
                            1i8
                        } else if add_mod(ent.canon_y, ry, curve.p) == 0 {
                            -1i8
                        } else {
                            continue;
                        };
                        let mut pairs = [(u, flip), (v, flip * ent.sign_v), (w, sign_w)];
                        pairs.sort_unstable_by_key(|&(idx, _)| idx);
                        let edge = HyperEdge {
                            k: 3,
                            verts: [pairs[0].0, pairs[1].0, pairs[2].0, 0],
                            signs: [pairs[0].1, pairs[1].1, pairs[2].1, 0],
                        };
                        if !seen.contains(&edge.key()) {
                            assert!(verify_curve_relation(curve, &fb, &edge, qi));
                            found = Some(edge);
                            break;
                        }
                    }
                }
                if found.is_some() {
                    break;
                }
            }
            if found.is_some() {
                break;
            }
        }
        if let Some(e) = found {
            seen.insert(e.key());
            edges.push(e);
            a_vec.push(a);
            b_vec.push(b);

            let m_now = edges.len();
            // Check for kernel birth once past 0.80*n (or every 4 edges above 0.80*n, and every edge above 0.88*n)
            if solved.is_none() && (m_now * 100 >= n * 82) {
                let (k_opt, tc, rank, la_ops) =
                    try_solve_from_relations(curve, q_target, n, &edges, &a_vec, &b_vec);
                if let Some(k_rec) = k_opt {
                    total_la_ops = la_ops;
                    solved = Some((k_rec, m_now, tc, harvest_ops, la_ops));
                    if rank >= n {
                        full_rels = m_now;
                        break;
                    }
                }
            } else if solved.is_some() && m_now >= n {
                // Check full |B|-log recovery rank
                let (_, rank, _, _) = two_core_fn_nullity(n, &edges, curve.order);
                if rank >= n {
                    full_rels = m_now;
                    break;
                }
            }
        }
    }

    let (k_rec, rels_at_solve, tc_solve, solve_harvest_ops, solve_la_ops) =
        solved.expect("s4_ic_m3 must recover k");
    let verified = curve.scalar_mul(curve.g, k_rec) == q_target;
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let mut total_ops = solve_harvest_ops;
    total_ops.add_assign(solve_la_ops);
    let _ = total_la_ops;
    let r_full = if full_rels > 0 {
        full_rels as f64 / n as f64
    } else {
        edges.len() as f64 / n as f64
    };
    let peak_bytes = t2.peak_bytes
        + n * std::mem::size_of::<Point>()
        + edges.len() * std::mem::size_of::<HyperEdge>();

    IcSolveResult {
        k_rec,
        verified,
        fb_size: n,
        rels_at_solve,
        r_solve: rels_at_solve as f64 / n as f64,
        r_full,
        core_v_frac_at_solve: tc_solve.v_frac,
        core_e_frac_at_solve: tc_solve.e_frac,
        harvest_ops: solve_harvest_ops,
        la_ops: solve_la_ops,
        total_ops,
        wall_ms,
        peak_bytes,
    }
}

/// Live `m = 2` (`S_3`) Index Calculus ECDLP solver (`1 + 1` lookup in `B_x`, verified `[k_rec]G == Q`).
pub fn solve_ecdlp_s3_ic_m2(
    curve: &Curve,
    q_target: Point,
    fb_size: usize,
    rng: &mut SplitMix64,
) -> IcSolveResult {
    let t0 = Instant::now();
    let mut harvest_ops = OpCounter::default();
    let (fb, _) = curve.coordinate_factor_base(fb_size);
    let n = fb.len();
    let mut fb_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(n * 2);
    for (idx, &pt) in fb.iter().enumerate() {
        if let Point::Affine(x, y) = pt {
            fb_map.insert(x, (idx, y));
        }
    }

    let mut edges: Vec<HyperEdge> = Vec::with_capacity(n + 32);
    let mut a_vec: Vec<u64> = Vec::with_capacity(n + 32);
    let mut b_vec: Vec<u64> = Vec::with_capacity(n + 32);
    let mut seen: HashSet<[usize; 4]> = HashSet::with_capacity(n * 2);

    // Precompute Q_i via incremental step `Q_i <- Q_i + G` / random re-seed to avoid scalar_mul overhead
    // while keeping genuine random `(a_i, b_i)` linear combinations!
    let mut cur_a = rng.next_u64_range(1, curve.order);
    let mut cur_b = rng.next_u64_range(1, curve.order);
    let mut cur_q = curve.add_counted(
        curve.scalar_mul_counted(curve.g, cur_a, &mut harvest_ops),
        curve.scalar_mul_counted(q_target, cur_b, &mut harvest_ops),
        &mut harvest_ops,
    );
    let step_a1 = rng.next_u64_range(1, curve.order);
    let step_b1 = rng.next_u64_range(1, curve.order);
    let step_pt1 = curve.add_counted(
        curve.scalar_mul_counted(curve.g, step_a1, &mut harvest_ops),
        curve.scalar_mul_counted(q_target, step_b1, &mut harvest_ops),
        &mut harvest_ops,
    );
    let step_a2 = rng.next_u64_range(1, curve.order);
    let step_b2 = rng.next_u64_range(1, curve.order);
    let step_pt2 = curve.add_counted(
        curve.scalar_mul_counted(curve.g, step_a2, &mut harvest_ops),
        curve.scalar_mul_counted(q_target, step_b2, &mut harvest_ops),
        &mut harvest_ops,
    );

    let mut solved: Option<(u64, usize, TwoCoreResult, OpCounter)> = None;
    while solved.is_none() {
        if (rng.next_u64() & 1) == 0 {
            cur_a = add_mod(cur_a, step_a1, curve.order);
            cur_b = add_mod(cur_b, step_b1, curve.order);
            cur_q = curve.add_counted(cur_q, step_pt1, &mut harvest_ops);
        } else {
            cur_a = add_mod(cur_a, step_a2, curve.order);
            cur_b = add_mod(cur_b, step_b2, curve.order);
            cur_q = curve.add_counted(cur_q, step_pt2, &mut harvest_ops);
        }
        if cur_q == Point::Inf {
            continue;
        }
        // Probe cur_q ± P_u in fb_map
        let start = rng.next_usize(n);
        let mut found: Option<HyperEdge> = None;
        for off in 0..n {
            let u = (start + off) % n;
            for sign_u in [1i8, -1i8] {
                let sub_pu = if sign_u > 0 {
                    curve.neg(fb[u])
                } else {
                    fb[u]
                };
                let rem = curve.add_counted(cur_q, sub_pu, &mut harvest_ops);
                let Point::Affine(rx, ry) = rem else {
                    continue;
                };
                if let Some(&(v, vy)) = fb_map.get(&rx) {
                    if v == u {
                        continue;
                    }
                    let sign_v = if vy == ry {
                        1i8
                    } else if add_mod(vy, ry, curve.p) == 0 {
                        -1i8
                    } else {
                        continue;
                    };
                    let (v0, s0, v1, s1) = if u < v {
                        (u, sign_u, v, sign_v)
                    } else {
                        (v, sign_v, u, sign_u)
                    };
                    let edge = HyperEdge {
                        k: 2,
                        verts: [v0, v1, 0, 0],
                        signs: [s0, s1, 0, 0],
                    };
                    if !seen.contains(&edge.key()) {
                        assert!(verify_curve_relation(curve, &fb, &edge, cur_q));
                        found = Some(edge);
                        break;
                    }
                }
            }
            if found.is_some() {
                break;
            }
        }
        if let Some(e) = found {
            seen.insert(e.key());
            edges.push(e);
            a_vec.push(cur_a);
            b_vec.push(cur_b);
            if edges.len() >= 3 {
                let (k_opt, tc, _, la_ops) =
                    try_solve_from_relations(curve, q_target, n, &edges, &a_vec, &b_vec);
                if let Some(k_rec) = k_opt {
                    solved = Some((k_rec, edges.len(), tc, la_ops));
                }
            }
        }
    }

    let (k_rec, rels_at_solve, tc_solve, la_ops) = solved.expect("s3_ic_m2 must recover k");
    let verified = curve.scalar_mul(curve.g, k_rec) == q_target;
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let mut total_ops = harvest_ops;
    total_ops.add_assign(la_ops);
    let peak_bytes = n * (std::mem::size_of::<Point>() + 24)
        + edges.len() * std::mem::size_of::<HyperEdge>();

    IcSolveResult {
        k_rec,
        verified,
        fb_size: n,
        rels_at_solve,
        r_solve: rels_at_solve as f64 / n as f64,
        r_full: 1.0,
        core_v_frac_at_solve: tc_solve.v_frac,
        core_e_frac_at_solve: tc_solve.e_frac,
        harvest_ops,
        la_ops,
        total_ops,
        wall_ms,
        peak_bytes,
    }
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub ops: OpCounter,
    pub wall_ms: f64,
    pub peak_bytes: usize,
}

/// Matched cold `W = 16` `<-1>`-negation-map Pollard `rho` with Brent cycle detection (`O(1)` RAM).
pub fn solve_ecdlp_pollard_rho_w16_neg(
    curve: &Curve,
    q_target: Point,
    rng: &mut SplitMix64,
) -> RhoSolveResult {
    let t0 = Instant::now();
    let mut ops = OpCounter::default();
    const W: usize = 16;
    let mut steps_total = 0u64;

    loop {
        // Build W = 16 full-width pseudorandom Teske step vectors in 2 scalar_muls + 2*W EC adds
        // (cur_p <- 2*cur_p + G/Q yields exponentially separated (a_w, b_w) mod N with zero small-step 4-cycles)
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        let mut step_p = [Point::Inf; W];
        let mut cur_a = rng.next_u64_range(1, curve.order);
        let mut cur_b = rng.next_u64_range(1, curve.order);
        let mut cur_p = curve.add_counted(
            curve.scalar_mul_counted(curve.g, cur_a, &mut ops),
            curve.scalar_mul_counted(q_target, cur_b, &mut ops),
            &mut ops,
        );
        for w in 0..W {
            cur_a = add_mod(cur_a, cur_a, curve.order);
            cur_b = add_mod(cur_b, cur_b, curve.order);
            cur_p = curve.add_counted(cur_p, cur_p, &mut ops);
            if (rng.next_u64() & 1) == 0 {
                cur_a = add_mod(cur_a, 1, curve.order);
                cur_p = curve.add_counted(cur_p, curve.g, &mut ops);
            } else {
                cur_b = add_mod(cur_b, 1, curve.order);
                cur_p = curve.add_counted(cur_p, q_target, &mut ops);
            }
            step_a[w] = cur_a;
            step_b[w] = cur_b;
            step_p[w] = cur_p;
        }

        let hash_idx = |pt: Point| -> usize {
            match pt {
                Point::Inf => 0,
                Point::Affine(x, _) => {
                    ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 60) as usize & (W - 1)
                }
            }
        };

        // Pure deterministic negation-quotient step with 2-cycle fruitless-loop escape
        let step_fn = |pt: Point, a: u64, b: u64, ops: &mut OpCounter| -> (Point, u64, u64) {
            let base_idx = hash_idx(pt);
            for d in 0..W {
                let idx = (base_idx + d) & (W - 1);
                let next_raw = curve.add_counted(pt, step_p[idx], ops);
                let na = add_mod(a, step_a[idx], curve.order);
                let nb = add_mod(b, step_b[idx], curve.order);
                let (canon, sgn) = curve.canonical_neg(next_raw);
                if sgn < 0 && hash_idx(canon) == idx && d + 1 < W {
                    continue;
                }
                if sgn > 0 {
                    return (canon, na, nb);
                } else {
                    let ca = if na == 0 { 0 } else { curve.order - na };
                    let cb = if nb == 0 { 0 } else { curve.order - nb };
                    return (canon, ca, cb);
                }
            }
            (pt, a, b)
        };

        // Random start built from 2 table entries (O(1) EC additions)
        let s1 = rng.next_usize(W);
        let s2 = rng.next_usize(W);
        let a0 = add_mod(step_a[s1], step_a[s2], curve.order);
        let b0 = add_mod(step_b[s1], step_b[s2], curve.order);
        let p0_raw = curve.add_counted(step_p[s1], step_p[s2], &mut ops);
        let (p0, s0) = curve.canonical_neg(p0_raw);
        let a0 = if s0 > 0 || a0 == 0 { a0 } else { curve.order - a0 };
        let b0 = if s0 > 0 || b0 == 0 { b0 } else { curve.order - b0 };

        let (mut tort_p, mut tort_a, mut tort_b) = (p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = step_fn(p0, a0, b0, &mut ops);
        steps_total += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_walk = (20.0 * (curve.order as f64).sqrt()).ceil() as u64 + 256;
        let mut restart = false;

        while tort_p != hare_p {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = step_fn(hare_p, hare_a, hare_b, &mut ops);
            hare_p = np;
            hare_a = na;
            hare_b = nb;
            lam += 1;
            steps_total += 1;
            if lam > max_walk {
                restart = true;
                break;
            }
        }
        if restart {
            continue;
        }
        for sign in [1i8, -1i8] {
            let (ta, tb) = if sign > 0 {
                (tort_a, tort_b)
            } else {
                (
                    if tort_a == 0 { 0 } else { curve.order - tort_a },
                    if tort_b == 0 { 0 } else { curve.order - tort_b },
                )
            };
            let da = sub_mod(hare_a, ta, curve.order);
            let db = sub_mod(tb, hare_b, curve.order);
            if db != 0 {
                let inv_db = inv_mod(db, curve.order).expect("prime order");
                let k_rec = mul_mod(da, inv_db, curve.order);
                if curve.scalar_mul(curve.g, k_rec) == q_target {
                    let peak_bytes = W * (std::mem::size_of::<Point>() + 16) + 128;
                    return RhoSolveResult {
                        k_rec,
                        verified: true,
                        steps: steps_total,
                        ops,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                        peak_bytes,
                    };
                }
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

/// Ordinary least squares linear regression with exact 95% confidence interval (`t_crit` supplied).
pub fn ols_fit(xs: &[f64], ys: &[f64], t_crit: f64) -> OlsFit {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (slope * x + intercept);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (xs.len().saturating_sub(2)).max(1) as f64;
    let se_slope = (sse / df / sxx).sqrt();
    OlsFit {
        slope,
        intercept,
        r2,
        se_slope,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
    }
}

/// Interpolate the ratio `r` where `ys` first crosses `target` upward.
pub fn interpolate_crossing(rs: &[f64], ys: &[f64], target: f64) -> f64 {
    for i in 1..rs.len() {
        if ys[i - 1] < target && ys[i] >= target {
            let frac = (target - ys[i - 1]) / (ys[i] - ys[i - 1]).max(1e-12);
            return rs[i - 1] + frac * (rs[i] - rs[i - 1]);
        }
    }
    if ys.first().copied().unwrap_or(0.0) >= target {
        rs[0]
    } else {
        *rs.last().unwrap_or(&1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_two_core_peel_preserves_fn_nullity_and_min_deg() {
        let modulus = 2_147_483_647u64;
        let mut rng = SplitMix64::new(123456789);
        for &k in &[2usize, 3, 4] {
            for &r in &[0.55, 0.78, 0.85, 0.93, 1.02] {
                let n = 64usize;
                let m = (r * n as f64).round() as usize;
                let edges = sample_uniform_hypergraph(n, m, k, &mut rng);
                let (tc, core_total_rank, core_nullity, _) = two_core_fn_nullity(n, &edges, modulus);
                // Cross-check against full unpeeled F_N rank
                let full_rows: Vec<Vec<(u32, u64)>> =
                    edges.iter().map(|e| e.to_sparse_row(modulus)).collect();
                let (full_rank, _, _) = exact_fn_rank_and_kernel(n, &full_rows, modulus, false);
                assert_eq!(full_rank, core_total_rank);
                assert_eq!(m - full_rank, core_nullity);
                if tc.core_edges == 0 {
                    assert_eq!(core_nullity, 0);
                }
                // Verify every surviving vertex in 2-core has core degree >= 2
                let mut cdeg = vec![0usize; n];
                for &ei in &tc.core_edge_indices {
                    for &v in &edges[ei].verts[..k] {
                        cdeg[v] += 1;
                    }
                }
                let active_v = cdeg.iter().filter(|&&d| d > 0).count();
                assert_eq!(active_v, tc.core_verts);
                for &d in &cdeg {
                    assert!(d == 0 || d >= 2);
                }
            }
        }
    }

    #[test]
    fn test_exact_kernel_witness_vanishes_mod_n() {
        let modulus = 2_147_483_647u64;
        let mut rng = SplitMix64::new(987654321);
        let n = 48usize;
        let m = 54usize;
        let edges = sample_uniform_hypergraph(n, m, 3, &mut rng);
        let rows: Vec<Vec<(u32, u64)>> = edges.iter().map(|e| e.to_sparse_row(modulus)).collect();
        let (rank, kernels, _) = exact_fn_rank_and_kernel(n, &rows, modulus, true);
        assert!(rank <= n);
        let wit = kernels.first().expect("overdetermined matrix must yield kernel witness");
        assert!(!wit.is_empty());
        let mut col_sum = vec![0u64; n];
        for &(ri, coeff) in wit {
            for &(col, val) in &rows[ri] {
                col_sum[col as usize] =
                    add_mod(col_sum[col as usize], mul_mod(coeff, val, modulus), modulus);
            }
        }
        assert!(col_sum.iter().all(|&v| v == 0));
    }

    #[test]
    fn test_planted_clique_triggers_early_kernel_birth() {
        let modulus = 2_147_483_647u64;
        let mut rng = SplitMix64::new(55555);
        let n = 128usize;
        let m = 45usize; // r = 0.351
        let edges = sample_planted_clique_hypergraph(n, m, 3, 19, 0.70, &mut rng);
        let (tc, _, nullity, _) = two_core_fn_nullity(n, &edges, modulus);
        assert!(tc.core_verts >= 14);
        assert!(nullity >= 1);
        let stats = degree_and_clique_stats(n, 3, &edges);
        assert!(stats.f15_clique_conc > 0.50);
    }

    #[test]
    fn test_live_curve_k3_k4_harvest_and_e2e_solvers() {
        let mut rng = SplitMix64::new(424242);
        let curve = generate_prime_order_curve(13, &mut rng);
        assert!(is_prime_u64(curve.p));
        assert!(is_prime_u64(curve.order));
        assert_ne!(curve.p, curve.order);

        let k_secret = rng.next_u64_range(2, curve.order - 1);
        let q = curve.scalar_mul(curve.g, k_secret);

        let (fb, _) = curve.coordinate_factor_base(64);
        assert_eq!(fb.len(), 64);
        let mut ops = OpCounter::default();
        let t2 = PairSumTable::build(&curve, &fb, &mut ops);
        let (e3, v3) = harvest_live_k3_relations(&curve, q, &fb, &t2, 68, &mut rng);
        assert_eq!(e3.len(), 68);
        assert_eq!(v3, 68);
        let (e4, v4) = harvest_live_k4_relations(&curve, q, &fb, &t2, 68, &mut rng);
        assert_eq!(e4.len(), 68);
        assert_eq!(v4, 68);

        let r_s4 = solve_ecdlp_s4_ic_m3(&curve, q, 28, &mut rng);
        assert!(r_s4.verified && r_s4.k_rec == k_secret);
        let r_s3 = solve_ecdlp_s3_ic_m2(&curve, q, 28, &mut rng);
        assert!(r_s3.verified && r_s3.k_rec == k_secret);
        let r_rho = solve_ecdlp_pollard_rho_w16_neg(&curve, q, &mut rng);
        assert!(r_rho.verified && r_rho.k_rec == k_secret);
    }

    #[test]
    fn test_handshaking_and_degree_stats() {
        let mut rng = SplitMix64::new(777);
        let n = 80usize;
        let m = 72usize;
        for &k in &[2usize, 3, 4] {
            let edges = sample_uniform_hypergraph(n, m, k, &mut rng);
            let stats = degree_and_clique_stats(n, k, &edges);
            let total_deg = (stats.mean_deg * n as f64).round() as usize;
            assert_eq!(total_deg, k * m);
        }
    }
}
